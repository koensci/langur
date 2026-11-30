use clap::Args;
use langur_core::delta::{
    build_design_from_table, build_two_group_design, process_dge_files_glm,
    process_psi_files_glm_with_dge, resolve_glob_or_list, resolve_glob_or_list_with_suffix,
    CohortReadOptions, DgeOptions, GlmOptions,
};
use langur_core::{LangurError, Result};
use std::path::PathBuf;
use std::time::Instant;

#[derive(Args)]
pub struct DeltaArgs {
    /// Replicates for Group A — comma-delimited paths/basenames or pattern matching *<pat>*.psi* (2-group mode)
    #[arg(short = 'a', long = "a")]
    pub a: Option<String>,

    /// Replicates for Group B — same rules as -a (2-group mode; DeltaPsi = Psi_A - Psi_B)
    #[arg(short = 'b', long = "b")]
    pub b: Option<String>,

    /// Path to a CSV/TSV sample metadata table for covariate-aware GLM modeling
    #[arg(long = "design")]
    pub design: Option<PathBuf>,

    /// Column name in --design containing paths to .psi/.psi.gz files
    #[arg(long = "file-col", default_value = "file")]
    pub file_col: String,

    /// DESeq2-style model formula for --design mode (e.g. "~ batch + donor + condition" or "~ batch * condition")
    #[arg(short = 'f', long = "formula")]
    pub formula: Option<String>,

    /// Term or contrast to test (e.g. "condition", "condition:treated_vs_ctrl", or continuous column "age"; defaults to last term)
    #[arg(long = "test", default_value = "")]
    pub test: String,

    /// Output file prefix (writes <out>.diff.gz)
    #[arg(short = 'o', long = "out", default_value = "./output")]
    pub out: PathBuf,

    /// Directory used to resolve relative file paths or -a/-b patterns
    #[arg(short = 'd', long = "directory", default_value = ".")]
    pub directory: PathBuf,

    /// Minimum raw Total_Reads for an event in a sample to be included
    #[arg(short = 'r', long = "min-reads", default_value_t = 5)]
    pub min_reads: u32,

    /// Minimum valid samples (per group in 2-group/contrast mode, or total in general GLM mode)
    #[arg(short = 's', long = "min-samples", default_value_t = 1)]
    pub min_samples: usize,

    /// Disable Empirical Bayes dispersion shrinkage (use per-event Cox-Reid MLE)
    #[arg(long = "no-shrink", conflicts_with = "fixed_dispersion")]
    pub no_shrink: bool,

    /// Disable Spliced vs. Tandem UTR (TS/TE) stratification of the Empirical Bayes dispersion prior
    #[arg(long = "no-stratify-eb")]
    pub no_stratify_eb: bool,

    /// Fixed Beta-Binomial overdispersion phi in (0, 1) (disables estimation; uses Chi-squared LRT)
    #[arg(long = "fixed-dispersion", conflicts_with = "no_shrink")]
    pub fixed_dispersion: Option<f64>,

    /// Ignore column 15 Inf_Var inferential variance scaling (use raw Total_Reads as in Whippet2)
    #[arg(long = "ignore-inf-var")]
    pub ignore_inf_var: bool,

    /// Include circular back-splicing (BS) events in differential analysis
    #[arg(long = "include-circ")]
    pub include_circ: bool,

    /// Include exploratory tandem UTR (TS/TE) events in a separate stratified EB/BH stratum
    #[arg(long = "include-utr")]
    pub include_utr: bool,

    /// Compute opt-in Empirical Bayes effect-size posteriors (Post_DeltaPsi, Post_SD, LFSR, Svalue, Prob_Dpsi)
    #[arg(long = "eb-posterior")]
    pub eb_posterior: bool,

    /// Effect-size threshold delta (> 0; strictly in (0, 1) for 2-group contrasts) for P(|DeltaPsi| >= delta | data)
    #[arg(long = "delta-thresh", default_value_t = 0.10)]
    pub delta_thresh: f64,

    /// Write companion gene-level Simes differential splicing summary (<out>.gene.diff.gz)
    #[arg(long = "gene-summary", conflicts_with = "dge_only")]
    pub gene_summary: bool,

    /// Run NB-QLF differential gene expression alongside splicing using sibling .gene.tpm.gz files (<out>.dge.diff.gz)
    #[arg(long = "dge", conflicts_with = "dge_only")]
    pub dge: bool,

    /// Run NB-QLF differential gene expression only (skip splicing .diff.gz; writes <out>.dge.diff.gz)
    #[arg(long = "dge-only", conflicts_with = "dge")]
    pub dge_only: bool,

    /// Minimum normalized count in >= min-samples for a gene to be tested in --dge / --dge-only
    #[arg(long = "dge-min-count", default_value_t = 10.0)]
    pub dge_min_count: f64,

    /// Effect-size threshold |Log2FC| >= thresh for Prob_LFC when combining --dge with --eb-posterior
    #[arg(long = "lfc-thresh", default_value_t = 0.5)]
    pub lfc_thresh: f64,
}

pub fn run(args: DeltaArgs) -> Result<()> {
    let t0 = Instant::now();
    let has_design = args.design.is_some();
    let has_ab = args.a.is_some() || args.b.is_some();

    if has_design && has_ab {
        return Err(LangurError::InvalidParam(
            "specify either --design (with --formula) OR -a/-b, not both".into(),
        ));
    }
    if !has_design && !has_ab {
        return Err(LangurError::InvalidParam(
            "must specify either -a and -b (2-group mode) OR --design and --formula (covariate GLM)".into(),
        ));
    }

    let design = if let Some(ref design_path) = args.design {
        let formula = args.formula.as_deref().ok_or_else(|| {
            LangurError::InvalidParam(
                "--formula is required with --design (e.g. --formula '~ batch + condition')".into(),
            )
        })?;
        let d = build_design_from_table(
            design_path,
            formula,
            &args.test,
            &args.directory,
            &args.file_col,
        )?;
        let tcols: Vec<&str> = d.test_cols.iter().map(|&c| d.col_names[c].as_str()).collect();
        eprintln!(
            "langur delta: design '{}' ({} samples), formula '{}', testing '{}' (cols: {})",
            design_path.display(),
            d.files.len(),
            formula,
            d.test_label,
            tcols.join(", ")
        );
        d
    } else {
        let pa = args
            .a
            .as_deref()
            .ok_or_else(|| LangurError::InvalidParam("both -a and -b are required".into()))?;
        let pb = args
            .b
            .as_deref()
            .ok_or_else(|| LangurError::InvalidParam("both -a and -b are required".into()))?;
        let resolve_group = |pat: &str| -> Result<Vec<PathBuf>> {
            if args.dge_only {
                let tpm = resolve_glob_or_list_with_suffix(pat, &args.directory, ".gene.tpm")?;
                if !tpm.is_empty() {
                    return Ok(tpm);
                }
            }
            resolve_glob_or_list(pat, &args.directory)
        };
        let list_a = resolve_group(pa)?;
        let list_b = resolve_group(pb)?;
        if list_a.is_empty() || list_b.is_empty() {
            let kind = if args.dge_only {
                "gene.tpm or PSI"
            } else {
                "PSI"
            };
            return Err(LangurError::InvalidParam(format!(
                "unable to match {kind} files (matched {} for -a, {} for -b in {})",
                list_a.len(),
                list_b.len(),
                args.directory.display()
            )));
        }
        eprintln!(
            "langur delta: 2-group mode ({} samples in A vs {} samples in B)",
            list_a.len(),
            list_b.len()
        );
        build_two_group_design(list_a, list_b, "A", "B")?
    };

    let out_str = args.out.to_string_lossy();
    let base_prefix = out_str
        .strip_suffix(".dge.diff.gz")
        .or_else(|| out_str.strip_suffix(".diff.gz"))
        .unwrap_or(&out_str);
    let outfile = if out_str.ends_with(".diff.gz") {
        args.out.clone()
    } else {
        PathBuf::from(format!("{base_prefix}.diff.gz"))
    };
    let dge_outfile = if out_str.ends_with(".dge.diff.gz") {
        args.out.clone()
    } else {
        PathBuf::from(format!("{base_prefix}.dge.diff.gz"))
    };

    let run_dge = args.dge || args.dge_only;
    if run_dge {
        if !args.dge_min_count.is_finite() || args.dge_min_count < 0.0 {
            return Err(LangurError::InvalidParam(format!(
                "--dge-min-count must be finite and >= 0, got {}",
                args.dge_min_count
            )));
        }
        if args.eb_posterior && (!args.lfc_thresh.is_finite() || args.lfc_thresh <= 0.0) {
            return Err(LangurError::InvalidParam(format!(
                "--lfc-thresh must be strictly positive and finite, got {}",
                args.lfc_thresh
            )));
        }
    }

    if let Some(phi) = args.fixed_dispersion {
        if !phi.is_finite() || phi <= 0.0 || phi >= 1.0 {
            return Err(LangurError::InvalidParam(format!(
                "--fixed-dispersion must be strictly in (0, 1), got {phi}"
            )));
        }
    }

    if !args.dge_only && args.eb_posterior {
        let invalid_thresh = !args.delta_thresh.is_finite()
            || args.delta_thresh <= 0.0
            || (design.is_two_group && args.delta_thresh >= 1.0);
        if invalid_thresh {
            let range_msg = if design.is_two_group {
                "strictly in (0, 1)"
            } else {
                "strictly positive and finite"
            };
            return Err(LangurError::InvalidParam(format!(
                "--delta-thresh must be {range_msg}, got {}",
                args.delta_thresh
            )));
        }
    }

    let dge_results = if run_dge {
        let t_dge = Instant::now();
        let dge_min_samples = if args.min_samples > 1 {
            args.min_samples
        } else {
            2usize.min(design.files.len())
        };
        let dge_opts = DgeOptions {
            min_count: args.dge_min_count,
            min_total_count: (args.dge_min_count * 1.5).max(15.0),
            min_samples: dge_min_samples,
            shrink_dispersion: !args.no_shrink,
            ridge: 1e-4,
            eb_posterior: args.eb_posterior,
            lfc_thresh: args.lfc_thresh,
        };
        let (dge_res, dge_sum, dge_eb) = process_dge_files_glm(&dge_outfile, &design, &dge_opts)?;
        eprintln!(
            "  NB-QLF DGE ({} genes tested, {} significant at FDR <= 0.05): median NB disp = {:.4}, QL d0 = {:.2} -> {} ({:.2}s)",
            dge_sum.n_tested,
            dge_sum.n_sig,
            dge_sum.median_nb_disp,
            dge_sum.ql_prior.df_prior,
            dge_outfile.display(),
            t_dge.elapsed().as_secs_f64()
        );
        if let Some((ref posts, ref eff_prior)) = dge_eb {
            let n_sval05 = posts
                .iter()
                .filter(|p| p.svalue.is_finite() && p.svalue <= 0.05)
                .count();
            let n_lfsr05 = posts
                .iter()
                .filter(|p| p.lfsr.is_finite() && p.lfsr <= 0.05)
                .count();
            let n_prob90 = posts
                .iter()
                .filter(|p| p.prob_dpsi.is_finite() && p.prob_dpsi >= 0.90)
                .count();
            eprintln!(
                "  EB DGE posterior (n={}): pi0 = {:.3} | Svalue<=0.05: {}, LFSR<=0.05: {}, P(|Log2FC|>={:.2})>=0.90: {}",
                eff_prior.n_events, eff_prior.pi0(), n_sval05, n_lfsr05, args.lfc_thresh, n_prob90
            );
        }
        Some(dge_res)
    } else {
        None
    };

    if args.dge_only {
        eprintln!(
            "langur delta (--dge-only): completed in {:.2}s.",
            t0.elapsed().as_secs_f64()
        );
        return Ok(());
    }

    let opts = GlmOptions {
        cohort: CohortReadOptions {
            min_reads: args.min_reads,
            min_samples: args.min_samples,
            include_circ: args.include_circ,
            include_utr: args.include_utr,
            ignore_inf_var: args.ignore_inf_var,
        },
        shrink_dispersion: !args.no_shrink,
        stratify_eb: !args.no_stratify_eb,
        fixed_phi: args.fixed_dispersion,
        ridge: 1e-4,
        eb_posterior: args.eb_posterior,
        delta_thresh: args.delta_thresh,
        gene_summary: args.gene_summary,
    };

    let (events, results, fdr, prior) =
        process_psi_files_glm_with_dge(&outfile, &design, &opts, dge_results.as_deref())?;
    let n_tested = results.iter().filter(|r| r.tested).count();
    let n_sig = results
        .iter()
        .zip(fdr.iter())
        .filter(|(r, &q)| r.tested && q.is_finite() && q <= 0.05)
        .count();

    if prior.prior_mu.is_finite() && prior.n_prior_events > 0 {
        let prior_phi = 1.0 / (1.0 + prior.prior_mu.exp());
        if let Some(u) = prior.utr_prior {
            let u_phi = 1.0 / (1.0 + u.prior_mu.exp());
            eprintln!(
                "  EB dispersion prior [spliced] ({} events): median phi = {:.4}, sd(log M) = {:.3}, d0 = {:.2}",
                prior.n_prior_events,
                prior_phi,
                prior.prior_var.sqrt(),
                prior.df_prior
            );
            eprintln!(
                "  EB dispersion prior [TS/TE]   ({} events): median phi = {:.4}, sd(log M) = {:.3}, d0 = {:.2}",
                u.n_prior_events,
                u_phi,
                u.prior_var.sqrt(),
                u.df_prior
            );
        } else {
            eprintln!(
                "  EB dispersion prior ({} events): median phi = {:.4}, sd(log M) = {:.3}, d0 = {:.2}",
                prior.n_prior_events,
                prior_phi,
                prior.prior_var.sqrt(),
                prior.df_prior
            );
        }
    }
    eprintln!(
        "langur delta: wrote {} in {:.2}s — {} loaded, {} tested, {} significant (FDR <= 0.05).",
        outfile.display(),
        t0.elapsed().as_secs_f64(),
        events.len(),
        n_tested,
        n_sig
    );
    Ok(())
}
