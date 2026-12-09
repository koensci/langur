use clap::Args;
use langur_core::delta::{
    build_design_from_table_with_exts, build_two_group_design, process_apa_files_glm,
    process_dge_files_glm_with_names, process_psi_files_glm_full, relative_path_string,
    resolve_glob_or_list, resolve_glob_or_list_with_suffix, strip_delta_output_suffix,
    try_resolve_apa_paths, ApaDeltaOptions, CohortReadOptions, DeltaManifest, DesignSpec,
    DgeOptions, GlmOptions, ManifestDesign, ManifestFiles, ManifestModalities, ManifestSample,
    ManifestSummary, MANIFEST_SCHEMA_VERSION,
};
use langur_core::index::MmapIndex;
use langur_core::{LangurError, Result};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::time::Instant;

#[derive(Args)]
pub struct DeltaArgs {
    /// Path to a CSV/TSV sample metadata table (or `cohort_qc.tsv`) for covariate-aware GLM modeling
    #[arg(long = "design", help_heading = "Design & Inputs")]
    pub design: Option<PathBuf>,

    /// DESeq2-style model formula for --design mode (e.g. "~ batch + donor + condition" or "~ batch * condition")
    #[arg(short = 'f', long = "formula", help_heading = "Design & Inputs")]
    pub formula: Option<String>,

    /// Term or contrast to test (e.g. "condition", "condition:treated_vs_ctrl", or continuous column "age"; defaults to last term)
    #[arg(long = "test", default_value = "", help_heading = "Design & Inputs")]
    pub test: String,

    /// Column in --design with .psi/.psi.gz paths or Out_Prefix stems (default: auto-detect 'file' or 'Out_Prefix')
    #[arg(long = "file-col", help_heading = "Design & Inputs")]
    pub file_col: Option<String>,

    /// Replicates for Group A — comma-delimited paths/basenames or pattern matching *<pat>*.psi* (2-group mode)
    #[arg(short = 'a', long = "a", help_heading = "Design & Inputs")]
    pub a: Option<String>,

    /// Replicates for Group B — same rules as -a (2-group mode; DeltaPsi = Psi_A - Psi_B)
    #[arg(short = 'b', long = "b", help_heading = "Design & Inputs")]
    pub b: Option<String>,

    /// Directory used to resolve relative file paths or -a/-b patterns
    #[arg(short = 'd', long = "directory", default_value = ".", help_heading = "Design & Inputs")]
    pub directory: PathBuf,

    /// Optional .lidx splice-graph index (< 1 ms mmap) to resolve Gene_Name symbols in .gene.diff.gz, .dge.diff.gz, and .apa.diff.gz
    #[arg(short = 'x', long = "index", help_heading = "Design & Inputs")]
    pub index: Option<PathBuf>,

    /// Optional cohort_qc.tsv path to link in <out>.manifest.json (auto-linked when --design is cohort_qc.tsv)
    #[arg(long = "qc", help_heading = "Design & Inputs")]
    pub qc: Option<PathBuf>,

    /// Output file prefix (writes <out>.diff.gz and <out>.manifest.json)
    #[arg(short = 'o', long = "out", default_value = "./output", help_heading = "Outputs")]
    pub out: PathBuf,

    /// Enable the complete multi-modal suite (--dge --eb-posterior --gene-summary, plus --apa if sibling .apa.gz exist)
    #[arg(long = "all", conflicts_with_all = ["dge_only", "apa_only"], help_heading = "Modalities")]
    pub all: bool,

    /// Run NB-QLF differential gene expression alongside splicing using sibling .gene.tpm.gz files (<out>.dge.diff.gz)
    #[arg(long = "dge", conflicts_with_all = ["dge_only", "apa_only"], help_heading = "Modalities")]
    pub dge: bool,

    /// Run NB-QLF differential gene expression only (skip splicing .diff.gz; writes <out>.dge.diff.gz)
    #[arg(long = "dge-only", conflicts_with_all = ["dge", "all", "apa", "apa_only"], help_heading = "Modalities")]
    pub dge_only: bool,

    /// Run BB-QLF differential Alternative Polyadenylation alongside splicing using sibling .apa.gz files (<out>.apa.diff.gz)
    #[arg(long = "apa", conflicts_with_all = ["dge_only", "apa_only"], help_heading = "Modalities")]
    pub apa: bool,

    /// Run BB-QLF differential Alternative Polyadenylation only (skip splicing/DGE; writes <out>.apa.diff.gz)
    #[arg(long = "apa-only", conflicts_with_all = ["apa", "dge", "dge_only", "gene_summary", "all"], help_heading = "Modalities")]
    pub apa_only: bool,

    /// Write companion gene-level Simes differential splicing summary (<out>.gene.diff.gz)
    #[arg(long = "gene-summary", conflicts_with_all = ["dge_only", "apa_only"], help_heading = "Modalities")]
    pub gene_summary: bool,

    /// Compute Empirical Bayes effect-size posteriors (Post_DeltaPsi, Post_SD, LFSR, Svalue, Prob_Dpsi)
    #[arg(long = "eb-posterior", help_heading = "Modalities")]
    pub eb_posterior: bool,

    /// Include circular back-splicing (BS) events in differential analysis
    #[arg(long = "include-circ", help_heading = "Modalities")]
    pub include_circ: bool,

    /// Include exploratory tandem UTR (TS/TE) events in a separate stratified EB/BH stratum
    #[arg(long = "include-utr", help_heading = "Modalities")]
    pub include_utr: bool,

    /// Minimum raw Total_Reads for an event in a sample to be included
    #[arg(short = 'r', long = "min-reads", default_value_t = 5, help_heading = "Filtering & Thresholds")]
    pub min_reads: u32,

    /// Minimum valid samples (per group in 2-group/contrast mode, or total in general GLM mode)
    #[arg(short = 's', long = "min-samples", default_value_t = 1, help_heading = "Filtering & Thresholds")]
    pub min_samples: usize,

    /// Minimum normalized count in >= min-samples for a gene to be tested in --dge / --dge-only
    #[arg(long = "dge-min-count", default_value_t = 10.0, help_heading = "Filtering & Thresholds")]
    pub dge_min_count: f64,

    /// Minimum raw terminal-3'-UTR Total_Reads per sample for differential APA (--apa / --apa-only)
    #[arg(long = "apa-min-reads", default_value_t = 20, help_heading = "Filtering & Thresholds")]
    pub apa_min_reads: u32,

    /// Effect-size threshold delta (> 0; strictly in (0, 1) for 2-group contrasts) for P(|DeltaPsi| >= delta | data)
    #[arg(long = "delta-thresh", default_value_t = 0.10, help_heading = "Filtering & Thresholds")]
    pub delta_thresh: f64,

    /// Effect-size threshold |Log2FC| >= thresh for Prob_LFC when combining --dge with --eb-posterior
    #[arg(long = "lfc-thresh", default_value_t = 0.5, help_heading = "Filtering & Thresholds")]
    pub lfc_thresh: f64,
}

fn file_looks_like_cohort_qc(path: &Path) -> bool {
    let Ok(f) = File::open(path) else {
        return false;
    };
    let mut r = BufReader::new(f);
    let mut first = String::new();
    if r.read_line(&mut first).is_err() {
        return false;
    }
    let h = first.strip_prefix('\u{FEFF}').unwrap_or(&first);
    h.contains("Decay_3p_5p") && h.contains("Median_RI_Psi") && h.contains("Mapped_Pct")
}

fn rel_to_manifest_dir(manifest_dir: &Path, target: &Path) -> String {
    let abs_dir = manifest_dir
        .canonicalize()
        .unwrap_or_else(|_| manifest_dir.to_path_buf());
    let abs_target = target
        .canonicalize()
        .unwrap_or_else(|_| target.to_path_buf());
    relative_path_string(&abs_dir, &abs_target)
}

fn build_manifest_design(
    design: &DesignSpec,
    formula: Option<&str>,
    manifest_dir: &Path,
) -> ManifestDesign {
    let mode = if formula.is_some() { "glm" } else { "two_group" }.to_owned();
    let is_omnibus = design.test_cols.len() > 1;
    let samples: Vec<ManifestSample> = (0..design.files.len())
        .map(|i| {
            let group = if design.is_two_group
                && i < design.group_a_mask.len()
                && i < design.group_b_mask.len()
            {
                if design.group_a_mask[i] {
                    design.group_a_label.clone()
                } else if design.group_b_mask[i] {
                    design.group_b_label.clone()
                } else {
                    "other".to_owned()
                }
            } else {
                "all".to_owned()
            };
            ManifestSample {
                sample: design.sample_names[i].clone(),
                group,
                psi_file: rel_to_manifest_dir(manifest_dir, &design.files[i]),
            }
        })
        .collect();
    ManifestDesign {
        mode,
        formula: formula.map(str::to_owned),
        test_label: design.test_label.clone(),
        is_omnibus,
        n_samples: design.files.len(),
        samples,
    }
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

    let enable_eb = args.eb_posterior || args.all;
    let enable_gene_summary = args.gene_summary || args.all;
    let enable_dge = args.dge || args.all || args.dge_only;

    if let Some(ref qc_p) = args.qc {
        if !qc_p.is_file() {
            return Err(LangurError::InvalidParam(format!(
                "--qc file not found or not a regular file: '{}'",
                qc_p.display()
            )));
        }
    }

    // Optional `< 1 ms` mmap load of `.lidx` for real `Gene_Name` symbols
    let gene_names = if let Some(ref idx_p) = args.index {
        let resolved_idx = {
            let s = idx_p.to_string_lossy();
            if s.ends_with(".lidx") || s.ends_with(".w3idx") || idx_p.exists() {
                idx_p.clone()
            } else {
                PathBuf::from(format!("{s}.lidx"))
            }
        };
        let idx = MmapIndex::open_no_decoys(&resolved_idx)?;
        let map = idx.gene_name_map();
        eprintln!(
            "langur delta: loaded {} gene symbols from '{}'",
            map.len(),
            resolved_idx.display()
        );
        Some(map)
    } else {
        None
    };

    let design = if let Some(ref design_path) = args.design {
        let formula = args.formula.as_deref().ok_or_else(|| {
            LangurError::InvalidParam(
                "--formula is required with --design (e.g. --formula '~ batch + condition')".into(),
            )
        })?;
        let prefix_exts: &[&str] = if args.dge_only {
            &[".gene.tpm.gz", ".gene.tpm", ".psi.gz", ".psi"]
        } else if args.apa_only {
            &[".apa.gz", ".apa", ".psi.gz", ".psi"]
        } else {
            &[".psi.gz", ".psi"]
        };
        let d = build_design_from_table_with_exts(
            design_path,
            formula,
            &args.test,
            &args.directory,
            args.file_col.as_deref().unwrap_or(""),
            prefix_exts,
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
            } else if args.apa_only {
                let apa = resolve_glob_or_list_with_suffix(pat, &args.directory, ".apa")?;
                if !apa.is_empty() {
                    return Ok(apa);
                }
            }
            resolve_glob_or_list(pat, &args.directory)
        };
        let list_a = resolve_group(pa)?;
        let list_b = resolve_group(pb)?;
        if list_a.is_empty() || list_b.is_empty() {
            let kind = if args.dge_only {
                "gene.tpm or PSI"
            } else if args.apa_only {
                "APA or PSI"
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

    // Strip any differential output suffix upfront to prevent clobbering across companion outputs
    let base_prefix = strip_delta_output_suffix(&args.out);
    let outfile = PathBuf::from(format!("{base_prefix}.diff.gz"));
    let gene_outfile = PathBuf::from(format!("{base_prefix}.gene.diff.gz"));
    let dge_outfile = PathBuf::from(format!("{base_prefix}.dge.diff.gz"));
    let apa_outfile = PathBuf::from(format!("{base_prefix}.apa.diff.gz"));
    let manifest_outfile = PathBuf::from(format!("{base_prefix}.manifest.json"));

    if let Some(parent) = outfile.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|source| LangurError::IoPath {
                path: parent.to_path_buf(),
                source,
            })?;
        }
    }

    if enable_dge {
        if !args.dge_min_count.is_finite() || args.dge_min_count < 0.0 {
            return Err(LangurError::InvalidParam(format!(
                "--dge-min-count must be finite and >= 0, got {}",
                args.dge_min_count
            )));
        }
        if enable_eb && (!args.lfc_thresh.is_finite() || args.lfc_thresh <= 0.0) {
            return Err(LangurError::InvalidParam(format!(
                "--lfc-thresh must be strictly positive and finite, got {}",
                args.lfc_thresh
            )));
        }
    }

    if !args.dge_only && enable_eb {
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

    // Resolve optional cohort_qc.tsv link (explicit --qc, or auto-detect when --design IS cohort_qc.tsv)
    let resolved_qc_path: Option<PathBuf> = args.qc.clone().or_else(|| {
        args.design
            .as_ref()
            .filter(|p| file_looks_like_cohort_qc(p))
            .cloned()
    });

    let manifest_dir = manifest_outfile
        .parent()
        .filter(|d| !d.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));

    let mut summary = ManifestSummary::default();

    let dge_results = if enable_dge {
        let t_dge = Instant::now();
        let dge_min_samples = if args.min_samples > 1 {
            args.min_samples
        } else {
            2usize.min(design.files.len())
        };
        let dge_opts = DgeOptions {
            min_count: args.dge_min_count,
            min_total_count: if args.dge_min_count == 0.0 {
                0.0
            } else {
                (args.dge_min_count * 1.5).max(15.0)
            },
            min_samples: dge_min_samples,
            shrink_dispersion: true,
            ridge: 1e-4,
            eb_posterior: enable_eb,
            lfc_thresh: args.lfc_thresh,
        };
        let (dge_res, dge_sum, dge_eb) = process_dge_files_glm_with_names(
            &dge_outfile,
            &design,
            &dge_opts,
            gene_names.as_ref(),
        )?;
        summary.genes_tested_dge = dge_sum.n_tested;
        summary.genes_dge_fdr_05 = dge_sum.n_sig;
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
        let manifest = DeltaManifest {
            schema_version: MANIFEST_SCHEMA_VERSION,
            langur_version: env!("CARGO_PKG_VERSION").to_owned(),
            design: build_manifest_design(&design, args.formula.as_deref(), manifest_dir),
            files: ManifestFiles {
                diff: None,
                gene: None,
                dge: Some(rel_to_manifest_dir(manifest_dir, &dge_outfile)),
                annotated: None,
                qc: resolved_qc_path
                    .as_ref()
                    .map(|p| rel_to_manifest_dir(manifest_dir, p)),
                apa: None,
            },
            modalities: ManifestModalities {
                splicing: false,
                eb_posterior: enable_eb,
                gene_summary: false,
                dge: true,
                annotated: false,
                qc: resolved_qc_path.is_some(),
                apa: false,
            },
            summary,
        };
        manifest.write_atomic(&manifest_outfile)?;
        eprintln!(
            "langur delta (--dge-only): completed in {:.2}s (manifest -> {}).",
            t0.elapsed().as_secs_f64(),
            manifest_outfile.display()
        );
        return Ok(());
    }

    let enable_apa = args.apa
        || args.apa_only
        || (args.all && try_resolve_apa_paths(&design.files).is_some());

    if enable_apa {
        let t_apa = Instant::now();
        let apa_opts = ApaDeltaOptions {
            min_reads: args.apa_min_reads,
            min_samples: args.min_samples,
            ignore_inf_var: false,
            shrink_dispersion: true,
            fixed_phi: None,
            ridge: 1e-4,
            eb_posterior: enable_eb,
            delta_thresh: args.delta_thresh,
        };
        let (apa_metas, apa_res, apa_fdr, apa_prior, apa_eb) =
            process_apa_files_glm(&apa_outfile, &design, &apa_opts, gene_names.as_ref())?;
        let apa_tested = apa_res.iter().filter(|r| r.tested).count();
        let apa_sig = apa_res
            .iter()
            .zip(apa_fdr.iter())
            .filter(|(r, &q)| r.tested && q.is_finite() && q <= 0.05)
            .count();
        summary.apa_tested = apa_tested;
        summary.apa_fdr_05 = apa_sig;
        let prior_phi_str = if apa_prior.prior_mu.is_finite() && apa_prior.n_prior_events > 0 {
            format!(
                "median phi = {:.4}, d0 = {:.2}",
                1.0 / (1.0 + apa_prior.prior_mu.exp()),
                apa_prior.df_prior
            )
        } else {
            "unshrunk".to_owned()
        };
        eprintln!(
            "  BB-QLF APA ({} loaded, {} tested, {} significant at FDR <= 0.05; {prior_phi_str}) -> {} ({:.2}s)",
            apa_metas.len(),
            apa_tested,
            apa_sig,
            apa_outfile.display(),
            t_apa.elapsed().as_secs_f64()
        );
        if let Some((ref posts, ref eff_prior)) = apa_eb {
            let n_sval05 = posts
                .iter()
                .filter(|p| p.svalue.is_finite() && p.svalue <= 0.05)
                .count();
            eprintln!(
                "  EB APA posterior (n={}): pi0 = {:.3} | Svalue<=0.05: {}",
                eff_prior.n_events,
                eff_prior.pi0(),
                n_sval05
            );
        }
    }

    if args.apa_only {
        let manifest = DeltaManifest {
            schema_version: MANIFEST_SCHEMA_VERSION,
            langur_version: env!("CARGO_PKG_VERSION").to_owned(),
            design: build_manifest_design(&design, args.formula.as_deref(), manifest_dir),
            files: ManifestFiles {
                diff: None,
                gene: None,
                dge: None,
                annotated: None,
                qc: resolved_qc_path
                    .as_ref()
                    .map(|p| rel_to_manifest_dir(manifest_dir, p)),
                apa: Some(rel_to_manifest_dir(manifest_dir, &apa_outfile)),
            },
            modalities: ManifestModalities {
                splicing: false,
                eb_posterior: enable_eb,
                gene_summary: false,
                dge: false,
                annotated: false,
                qc: resolved_qc_path.is_some(),
                apa: true,
            },
            summary,
        };
        manifest.write_atomic(&manifest_outfile)?;
        eprintln!(
            "langur delta (--apa-only): completed in {:.2}s (manifest -> {}).",
            t0.elapsed().as_secs_f64(),
            manifest_outfile.display()
        );
        return Ok(());
    }

    let opts = GlmOptions {
        cohort: CohortReadOptions {
            min_reads: args.min_reads,
            min_samples: args.min_samples,
            include_circ: args.include_circ,
            include_utr: args.include_utr,
            ignore_inf_var: false,
        },
        shrink_dispersion: true,
        stratify_eb: true,
        fixed_phi: None,
        ridge: 1e-4,
        eb_posterior: enable_eb,
        delta_thresh: args.delta_thresh,
        gene_summary: enable_gene_summary,
    };

    let ((events, results, fdr, prior), n_sig_genes) = process_psi_files_glm_full(
        &outfile,
        &design,
        &opts,
        dge_results.as_deref(),
        gene_names.as_ref(),
    )?;
    let n_tested = results.iter().filter(|r| r.tested).count();
    let n_sig = results
        .iter()
        .zip(fdr.iter())
        .filter(|(r, &q)| r.tested && q.is_finite() && q <= 0.05)
        .count();

    summary.events_tested = n_tested;
    summary.events_fdr_05 = n_sig;
    summary.genes_splicing_fdr_05 = n_sig_genes;

    let manifest = DeltaManifest {
        schema_version: MANIFEST_SCHEMA_VERSION,
        langur_version: env!("CARGO_PKG_VERSION").to_owned(),
        design: build_manifest_design(&design, args.formula.as_deref(), manifest_dir),
        files: ManifestFiles {
            diff: Some(rel_to_manifest_dir(manifest_dir, &outfile)),
            gene: if enable_gene_summary {
                Some(rel_to_manifest_dir(manifest_dir, &gene_outfile))
            } else {
                None
            },
            dge: if enable_dge {
                Some(rel_to_manifest_dir(manifest_dir, &dge_outfile))
            } else {
                None
            },
            annotated: None,
            qc: resolved_qc_path
                .as_ref()
                .map(|p| rel_to_manifest_dir(manifest_dir, p)),
            apa: if enable_apa {
                Some(rel_to_manifest_dir(manifest_dir, &apa_outfile))
            } else {
                None
            },
        },
        modalities: ManifestModalities {
            splicing: true,
            eb_posterior: enable_eb,
            gene_summary: enable_gene_summary,
            dge: enable_dge,
            annotated: false,
            qc: resolved_qc_path.is_some(),
            apa: enable_apa,
        },
        summary,
    };
    manifest.write_atomic(&manifest_outfile)?;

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
        "langur delta: wrote {} in {:.2}s — {} loaded, {} tested, {} significant (FDR <= 0.05); manifest -> {}.",
        outfile.display(),
        t0.elapsed().as_secs_f64(),
        events.len(),
        n_tested,
        n_sig,
        manifest_outfile.display()
    );
    Ok(())
}
