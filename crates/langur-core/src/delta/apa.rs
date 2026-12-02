//! Covariate-aware Beta-Binomial Quasi-Likelihood F-test (`BB-QLF`) differential
//! Alternative Polyadenylation engine (`langur delta --apa` / `--apa-only`),
//! consuming per-sample `<out>.apa.gz` files emitted by `langur quant --apa` / `--pas`.
//!
//! - Reuses `DesignSpec`, `Inf_Var` effective-depth scaling, 3-pass Cox-Reid EB
//!   dispersion shrinkage (`fit_glm_cohort`), and optional Student-`t_2` EB effect-size
//!   shrinkage (`compute_eb_posteriors`) in a completely independent EB prior and
//!   Benjamini-Hochberg FDR stratum (zero cross-contamination with spliced exon events).

use crate::delta::cohort::{CohortReadOptions, GlmEventData};
use crate::delta::design::DesignSpec;
use crate::delta::eb_posterior::{compute_eb_posteriors, EbEffectPrior, EbPosteriorResult};
use crate::delta::glm::{
    fit_glm_cohort, is_polymorphic_event, EbPriorSummary, GlmOptions, GlmResult,
};
use crate::error::{LangurError, Result};
use crate::events::psi::beta_posterior_var;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::collections::BTreeMap;
use std::fmt::Write as FmtWrite;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

/// Options controlling differential APA testing (`langur delta --apa` / `--apa-only`).
#[derive(Clone, Debug)]
pub struct ApaDeltaOptions {
    /// Minimum raw `Total_Reads` in a gene's terminal 3'-UTR for a sample to be included (default `20`).
    pub min_reads: u32,
    /// Minimum valid samples (per group in 2-group/contrast mode, or total in general GLM mode; default `1`).
    pub min_samples: usize,
    /// Disable `Inf_Var` effective-depth scaling (default `false`).
    pub ignore_inf_var: bool,
    /// Enable Empirical Bayes dispersion shrinkage (default `true`).
    pub shrink_dispersion: bool,
    /// Optional fixed Beta-Binomial overdispersion `phi` in `(0, 1)`.
    pub fixed_phi: Option<f64>,
    /// Light ridge penalty on non-intercept GLM coefficients (default `1e-4`).
    pub ridge: f64,
    /// Compute opt-in Student-`t_2` EB posteriors (`Post_DeltaPsi_Distal`, `Post_SD`, `LFSR`, `Svalue`, `Prob_Dpsi`).
    pub eb_posterior: bool,
    /// Effect-size threshold `|DeltaPsi_Distal| >= delta_thresh` for `Prob_Dpsi` (default `0.10`).
    pub delta_thresh: f64,
}

impl Default for ApaDeltaOptions {
    fn default() -> Self {
        Self {
            min_reads: 20,
            min_samples: 1,
            ignore_inf_var: false,
            shrink_dispersion: true,
            fixed_phi: None,
            ridge: 1e-4,
            eb_posterior: false,
            delta_thresh: 0.10,
        }
    }
}

/// Per-gene APA genomic metadata carried into `<out>.apa.diff.gz`.
#[derive(Clone, Debug)]
pub struct ApaMeta {
    pub gene: String,
    pub gene_name: String,
    pub coord: String,
    pub strand: String,
    pub num_pas: usize,
    pub proximal_pas: u32,
    pub distal_pas: u32,
    pub utr_span_bp: u32,
}

/// Derive sibling `.apa.gz` (or `.apa`) file paths from a `DesignSpec`'s sample files
/// (accepting direct `.apa.gz` / `.apa` paths unchanged).
pub fn resolve_apa_paths(files: &[PathBuf]) -> Result<Vec<PathBuf>> {
    let mut out = Vec::with_capacity(files.len());
    for p in files {
        let s = p.to_string_lossy();
        if s.ends_with(".apa.gz") || s.ends_with(".apa") {
            if !p.is_file() {
                return Err(LangurError::InvalidParam(format!(
                    "APA file not found: '{}'",
                    p.display()
                )));
            }
            out.push(p.clone());
            continue;
        }
        let stem = s
            .strip_suffix(".psi.gz")
            .or_else(|| s.strip_suffix(".psi"))
            .or_else(|| s.strip_suffix(".gene.tpm.gz"))
            .or_else(|| s.strip_suffix(".gene.tpm"))
            .unwrap_or(&s);
        let cand_gz = PathBuf::from(format!("{stem}.apa.gz"));
        let cand_plain = PathBuf::from(format!("{stem}.apa"));
        if cand_gz.is_file() {
            out.push(cand_gz);
        } else if cand_plain.is_file() {
            out.push(cand_plain);
        } else {
            return Err(LangurError::InvalidParam(format!(
                "cannot locate sibling .apa.gz for '{}' (checked '{}')",
                p.display(),
                cand_gz.display()
            )));
        }
    }
    Ok(out)
}

/// Non-failing probe used by `langur delta --all` to auto-enable APA only when every
/// sample in the design already has a sibling `.apa.gz` (or `.apa`) file on disk.
pub fn try_resolve_apa_paths(files: &[PathBuf]) -> Option<Vec<PathBuf>> {
    if files.is_empty() {
        return None;
    }
    resolve_apa_paths(files).ok()
}

fn open_text_or_gz(path: &Path) -> Result<BufReader<Box<dyn Read>>> {
    let mut f = File::open(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    drop(f);
    let f2 = File::open(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    if n == 2 && magic == [0x1F, 0x8B] {
        let dec = MultiGzDecoder::new(BufReader::with_capacity(256 * 1024, f2));
        Ok(BufReader::with_capacity(256 * 1024, Box::new(dec)))
    } else {
        Ok(BufReader::with_capacity(256 * 1024, Box::new(f2)))
    }
}

#[derive(Clone)]
struct SampleApaRow {
    meta: ApaMeta,
    psi_distal: f64,
    total_reads: f64,
    inf_var: f64,
}

/// Load `N` `.apa(.gz)` files in parallel and assemble testable `GlmEventData` + `ApaMeta`
/// arrays filtered by `min_reads` and `min_samples`, with `Inf_Var` effective-depth scaling.
pub fn read_apa_cohort(
    paths: &[PathBuf],
    design: &DesignSpec,
    opts: &ApaDeltaOptions,
) -> Result<(Vec<GlmEventData>, Vec<ApaMeta>)> {
    if paths.len() != design.files.len() {
        return Err(LangurError::InvalidParam(format!(
            "APA file count ({}) does not match design sample count ({})",
            paths.len(),
            design.files.len()
        )));
    }
    let n_samples = paths.len();
    let per_sample: Result<Vec<Vec<SampleApaRow>>> = paths
        .par_iter()
        .map(|path| {
            let mut reader = open_text_or_gz(path)?;
            let mut line = String::new();
            if reader.read_line(&mut line)? == 0 {
                return Err(LangurError::InvalidParam(format!(
                    "empty .apa file '{}'",
                    path.display()
                )));
            }
            let hdr_cols: FxHashMap<String, usize> = line
                .trim_end_matches(['\r', '\n'])
                .strip_prefix('\u{FEFF}')
                .unwrap_or_else(|| line.trim_end_matches(['\r', '\n']))
                .split('\t')
                .enumerate()
                .map(|(i, c)| (c.trim().to_owned(), i))
                .collect();
            let req_col = |name: &str| -> Result<usize> {
                hdr_cols.get(name).copied().ok_or_else(|| {
                    LangurError::InvalidParam(format!(
                        "APA file '{}' missing required header column '{name}'",
                        path.display()
                    ))
                })
            };
            let c_gene = req_col("Gene")?;
            let c_gname = hdr_cols.get("Gene_Name").copied();
            let c_coord = req_col("Coord")?;
            let c_strand = req_col("Strand")?;
            let c_num_pas = req_col("Num_PAS")?;
            let c_prox = req_col("Proximal_PAS")?;
            let c_dist = req_col("Distal_PAS")?;
            let c_span = req_col("UTR_Span_bp")?;
            let c_psi = req_col("Psi_Distal")?;
            let c_tot = req_col("Total_Reads")?;
            let c_iv = req_col("Inf_Var")?;
            let min_cols = [
                c_gene, c_coord, c_strand, c_num_pas, c_prox, c_dist, c_span, c_psi, c_tot, c_iv,
            ]
            .into_iter()
            .max()
            .unwrap_or(0)
                + 1;

            let mut rows = Vec::with_capacity(8192);
            loop {
                line.clear();
                let nb = reader.read_line(&mut line)?;
                if nb == 0 {
                    break;
                }
                let trimmed = line.trim_end_matches(['\r', '\n']);
                if trimmed.is_empty() {
                    continue;
                }
                let cols: Vec<&str> = trimmed.split('\t').collect();
                if cols.len() < min_cols {
                    continue;
                }
                let gene = cols[c_gene].to_owned();
                let gene_name = c_gname
                    .and_then(|ci| cols.get(ci).copied())
                    .filter(|s| !s.is_empty())
                    .map(str::to_owned)
                    .unwrap_or_else(|| gene.clone());
                let coord = cols[c_coord].to_owned();
                let strand = cols[c_strand].to_owned();
                let num_pas = cols[c_num_pas].parse::<usize>().unwrap_or(2);
                let proximal_pas = cols[c_prox].parse::<u32>().unwrap_or(0);
                let distal_pas = cols[c_dist].parse::<u32>().unwrap_or(0);
                let utr_span_bp = cols[c_span].parse::<u32>().unwrap_or(0);
                let psi_distal = cols[c_psi].parse::<f64>().unwrap_or(f64::NAN);
                let total_reads = cols[c_tot].parse::<f64>().unwrap_or(0.0);
                let inf_var = cols[c_iv].parse::<f64>().unwrap_or(f64::NAN);
                rows.push(SampleApaRow {
                    meta: ApaMeta {
                        gene,
                        gene_name,
                        coord,
                        strand,
                        num_pas,
                        proximal_pas,
                        distal_pas,
                        utr_span_bp,
                    },
                    psi_distal,
                    total_reads,
                    inf_var,
                });
            }
            Ok(rows)
        })
        .collect();
    let per_sample = per_sample?;

    // Join across samples deterministically by Gene ID
    type ApaGeneObs = (ApaMeta, Vec<Option<(f64, f64, f64)>>);
    let mut by_gene: BTreeMap<String, ApaGeneObs> = BTreeMap::new();
    for (j, rows) in per_sample.into_iter().enumerate() {
        for r in rows {
            let entry = by_gene
                .entry(r.meta.gene.clone())
                .or_insert_with(|| (r.meta, vec![None; n_samples]));
            entry.1[j] = Some((r.psi_distal, r.total_reads, r.inf_var));
        }
    }

    let min_reads_f = opts.min_reads as f64;
    let mut events = Vec::with_capacity(by_gene.len());
    let mut metas = Vec::with_capacity(by_gene.len());

    for (_gene, (meta, obs)) in by_gene {
        let mut valid_idx = Vec::with_capacity(n_samples);
        let mut psi = Vec::with_capacity(n_samples);
        let mut eff_reads = Vec::with_capacity(n_samples);
        let mut samp_a = 0usize;
        let mut samp_b = 0usize;
        let mut reads_a_sum = 0.0f64;
        let mut reads_b_sum = 0.0f64;
        let mut reads_all_sum = 0.0f64;

        for (j, slot) in obs.into_iter().enumerate() {
            let Some((p, raw_r, iv)) = slot else {
                continue;
            };
            if !p.is_finite() || !raw_r.is_finite() || raw_r < min_reads_f || raw_r <= 0.0 {
                continue;
            }
            let p_clamped = p.clamp(0.0, 1.0);
            let scale = if !opts.ignore_inf_var && iv.is_finite() && iv > 0.0 {
                let v_nom = beta_posterior_var(p_clamped, raw_r);
                if iv > v_nom {
                    (v_nom / iv).clamp(0.1, 1.0)
                } else {
                    1.0
                }
            } else {
                1.0
            };
            let n_eff = (raw_r * scale).max(1.0);
            valid_idx.push(j);
            psi.push(p_clamped);
            eff_reads.push(n_eff);
            reads_all_sum += raw_r;
            if design.is_two_group {
                if design.group_a_mask.get(j).copied().unwrap_or(false) {
                    samp_a += 1;
                    reads_a_sum += raw_r;
                } else if design.group_b_mask.get(j).copied().unwrap_or(false) {
                    samp_b += 1;
                    reads_b_sum += raw_r;
                }
            }
        }

        let passes = if design.is_two_group {
            samp_a >= opts.min_samples && samp_b >= opts.min_samples
        } else {
            valid_idx.len() >= opts.min_samples
        };
        if !passes {
            continue;
        }

        let (mean_reads_a, mean_reads_b) = if design.is_two_group {
            (
                if samp_a > 0 { reads_a_sum / (samp_a as f64) } else { 0.0 },
                if samp_b > 0 { reads_b_sum / (samp_b as f64) } else { 0.0 },
            )
        } else {
            (
                if !valid_idx.is_empty() {
                    reads_all_sum / (valid_idx.len() as f64)
                } else {
                    0.0
                },
                0.0,
            )
        };

        let node_label = format!("PAS:{}-{}", meta.proximal_pas, meta.distal_pas);
        events.push(GlmEventData {
            gene: meta.gene.clone(),
            node: node_label,
            coord: meta.coord.clone(),
            strand: meta.strand.clone(),
            etype: "APA".to_owned(),
            complexity: meta.num_pas,
            entropy: 0.0,
            valid_idx,
            psi,
            eff_reads,
            samp_a,
            samp_b,
            mean_reads_a,
            mean_reads_b,
        });
        metas.push(meta);
    }

    Ok((events, metas))
}

#[inline]
fn fmt_f(v: f64, prec: usize) -> String {
    if v.is_finite() {
        format!("{v:.prec$}")
    } else {
        "NA".to_owned()
    }
}

#[inline]
fn fmt_e(v: f64) -> String {
    if v.is_finite() {
        if v == 0.0 {
            "0.000000".to_owned()
        } else if v.abs() < 1e-4 || v.abs() >= 1e5 {
            format!("{v:.4e}")
        } else {
            format!("{v:.6}")
        }
    } else {
        "NA".to_owned()
    }
}

#[inline]
fn classify_apa_shift(res: &GlmResult, fdr: f64, is_two_group: bool, is_omnibus: bool) -> &'static str {
    if !res.tested || !fdr.is_finite() || fdr > 0.05 {
        return "Unchanged";
    }
    if is_omnibus {
        return "Changed";
    }
    if is_two_group {
        if !res.delta_psi.is_finite() {
            return "Unchanged";
        }
        if res.delta_psi >= 0.05 {
            "Lengthening"
        } else if res.delta_psi <= -0.05 {
            "Shortening"
        } else {
            "Unchanged"
        }
    } else if res.log_odds.is_finite() && res.log_odds != 0.0 {
        // 1-df continuous covariate or 1-df interaction: classify direction by LogOddsRatio sign
        if res.log_odds > 0.0 {
            "Lengthening"
        } else {
            "Shortening"
        }
    } else {
        "Changed"
    }
}

/// Write `<out>.apa.diff.gz` sorted deterministically by gene order.
#[allow(clippy::too_many_arguments)]
pub fn write_apa_diff_gz(
    outfile: &Path,
    events: &[GlmEventData],
    metas: &[ApaMeta],
    results: &[GlmResult],
    fdr: &[f64],
    design: &DesignSpec,
    posteriors: Option<&[EbPosteriorResult]>,
    gene_names: Option<&FxHashMap<String, String>>,
) -> Result<()> {
    let f = File::create(outfile).map_err(|source| LangurError::IoPath {
        path: outfile.to_path_buf(),
        source,
    })?;
    let mut gz = GzEncoder::new(BufWriter::with_capacity(256 * 1024, f), Compression::fast());
    let is_omnibus = design.test_cols.len() > 1;
    let emit_eb = posteriors.is_some() && !is_omnibus;

    if design.is_two_group {
        gz.write_all(
            b"Gene\tGene_Name\tCoord\tStrand\tNum_PAS\tProximal_PAS\tDistal_PAS\tUTR_Span_bp\tPsi_Distal_A\tPsi_Distal_B\tDeltaPsi_Distal\tLogOddsRatio\tSE\tDispersion\tF_Stat\tDF\tPvalue\tFDR\tAPA_Shift\tSamples_A\tSamples_B\tMean_Reads_A\tMean_Reads_B",
        )?;
    } else if is_omnibus {
        gz.write_all(
            b"Gene\tGene_Name\tCoord\tStrand\tNum_PAS\tProximal_PAS\tDistal_PAS\tUTR_Span_bp\tMean_Psi_Distal\tDispersion\tF_Stat\tDF\tPvalue\tFDR\tAPA_Shift\tSamples\tMean_Reads",
        )?;
    } else {
        gz.write_all(
            b"Gene\tGene_Name\tCoord\tStrand\tNum_PAS\tProximal_PAS\tDistal_PAS\tUTR_Span_bp\tMean_Psi_Distal\tEffect\tLogOddsRatio\tSE\tDispersion\tF_Stat\tDF\tPvalue\tFDR\tAPA_Shift\tSamples\tMean_Reads",
        )?;
    }
    if emit_eb {
        gz.write_all(b"\tPost_DeltaPsi_Distal\tPost_SD\tLFSR\tSvalue\tProb_Dpsi")?;
    }
    gz.write_all(b"\n")?;

    let mut buf = String::with_capacity(256);
    for i in 0..events.len() {
        buf.clear();
        let ev = &events[i];
        let m = &metas[i];
        let r = &results[i];
        let q = fdr[i];
        let gname = gene_names
            .and_then(|map| map.get(&m.gene))
            .filter(|s| !s.is_empty())
            .map(String::as_str)
            .unwrap_or(m.gene_name.as_str());
        let shift = classify_apa_shift(r, q, design.is_two_group, is_omnibus);
        let f_stat = if r.df > 0 && r.lrt.is_finite() {
            r.lrt / (r.df as f64)
        } else {
            f64::NAN
        };

        if design.is_two_group {
            let _ = write!(
                buf,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{:.1}",
                m.gene,
                gname,
                m.coord,
                m.strand,
                m.num_pas,
                m.proximal_pas,
                m.distal_pas,
                m.utr_span_bp,
                fmt_f(r.psi_a, 5),
                fmt_f(r.psi_b, 5),
                fmt_f(r.delta_psi, 5),
                fmt_f(r.log_odds, 4),
                fmt_f(r.se, 4),
                fmt_f(r.dispersion, 5),
                fmt_f(f_stat, 4),
                r.df,
                fmt_e(r.pvalue),
                fmt_e(q),
                shift,
                ev.samp_a,
                ev.samp_b,
                ev.mean_reads_a,
                ev.mean_reads_b,
            );
        } else if is_omnibus {
            let _ = write!(
                buf,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}",
                m.gene,
                gname,
                m.coord,
                m.strand,
                m.num_pas,
                m.proximal_pas,
                m.distal_pas,
                m.utr_span_bp,
                fmt_f(r.psi_a, 5),
                fmt_f(r.dispersion, 5),
                fmt_f(f_stat, 4),
                r.df,
                fmt_e(r.pvalue),
                fmt_e(q),
                shift,
                ev.valid_idx.len(),
                ev.mean_reads_a,
            );
        } else {
            let _ = write!(
                buf,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}",
                m.gene,
                gname,
                m.coord,
                m.strand,
                m.num_pas,
                m.proximal_pas,
                m.distal_pas,
                m.utr_span_bp,
                fmt_f(r.psi_a, 5),
                fmt_f(r.delta_psi, 5),
                fmt_f(r.log_odds, 4),
                fmt_f(r.se, 4),
                fmt_f(r.dispersion, 5),
                fmt_f(f_stat, 4),
                r.df,
                fmt_e(r.pvalue),
                fmt_e(q),
                shift,
                ev.valid_idx.len(),
                ev.mean_reads_a,
            );
        }

        if emit_eb {
            let post = &posteriors.unwrap()[i];
            let _ = write!(
                buf,
                "\t{}\t{}\t{}\t{}\t{}",
                fmt_f(post.post_delta_psi, 5),
                fmt_f(post.post_sd, 5),
                fmt_e(post.lfsr),
                fmt_e(post.svalue),
                fmt_f(post.prob_dpsi, 4),
            );
        }
        buf.push('\n');
        gz.write_all(buf.as_bytes())?;
    }

    let mut bw = gz.finish()?;
    bw.flush()?;
    Ok(())
}

/// Complete differential APA result bundle returned by [`process_apa_files_glm`].
pub type ApaDeltaOutput = (
    Vec<ApaMeta>,
    Vec<GlmResult>,
    Vec<f64>,
    EbPriorSummary,
    Option<(Vec<EbPosteriorResult>, EbEffectPrior)>,
);

/// End-to-end differential APA driver: resolves sibling `.apa.gz` files, fits an
/// independent `BB-QLF` Empirical Bayes GLM (plus optional Student-`t_2` EB posteriors),
/// and writes `<out>.apa.diff.gz`.
pub fn process_apa_files_glm(
    outfile: &Path,
    design: &DesignSpec,
    opts: &ApaDeltaOptions,
    gene_names: Option<&FxHashMap<String, String>>,
) -> Result<ApaDeltaOutput> {
    let apa_paths = resolve_apa_paths(&design.files)?;
    let (events, metas) = read_apa_cohort(&apa_paths, design, opts)?;

    let glm_opts = GlmOptions {
        cohort: CohortReadOptions {
            min_reads: opts.min_reads,
            min_samples: opts.min_samples,
            include_circ: false,
            include_utr: false,
            ignore_inf_var: opts.ignore_inf_var,
        },
        shrink_dispersion: opts.shrink_dispersion,
        stratify_eb: false,
        fixed_phi: opts.fixed_phi,
        ridge: opts.ridge,
        eb_posterior: opts.eb_posterior,
        delta_thresh: opts.delta_thresh,
        gene_summary: false,
    };

    let (results, fdr, prior) = fit_glm_cohort(&events, design, &glm_opts);

    let eb_bundle = if opts.eb_posterior && design.test_cols.len() == 1 {
        let is_poly: Vec<bool> = events.iter().map(is_polymorphic_event).collect();
        let (posts, eff_prior, _) = compute_eb_posteriors(
            &events,
            &results,
            &is_poly,
            design.is_two_group,
            false,
            opts.delta_thresh,
        );
        Some((posts, eff_prior))
    } else {
        None
    };

    write_apa_diff_gz(
        outfile,
        &events,
        &metas,
        &results,
        &fdr,
        design,
        eb_bundle.as_ref().map(|(p, _)| p.as_slice()),
        gene_names,
    )?;

    Ok((metas, results, fdr, prior, eb_bundle))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::delta::design::build_two_group_design;

    fn write_gz(path: &Path, text: &str) {
        let mut gz = GzEncoder::new(File::create(path).unwrap(), Compression::fast());
        gz.write_all(text.as_bytes()).unwrap();
        gz.finish().unwrap();
    }

    #[test]
    fn test_delta_apa_lengthening_shortening_null_and_eb_posterior() {
        let dir = tempfile::tempdir().unwrap();
        let header = "Gene\tGene_Name\tCoord\tStrand\tNum_PAS\tProximal_PAS\tDistal_PAS\tUTR_Span_bp\tPsi_Distal\tPAU_Proximal\tPAU_Distal\tTotal_Reads\tSeg_Reads\tInf_Var\tPAS_Coords\tPAS_PAUs\n";

        let mut group_a = Vec::new();
        let mut group_b = Vec::new();
        for rep in 0..4usize {
            let mut body_a = String::from(header);
            let mut body_b = String::from(header);
            // G_LEN: lengthening in A (0.85 vs 0.15)
            body_a.push_str(&format!(
                "G_LEN\tLenGene\tchr1:1001-2500\t+\t2\t1500\t2500\t1000\t{:.5}\t0.15000\t0.85000\t200.0\t80.0,120.0\t0.000800\t1500,2500\t0.15,0.85\n",
                0.84 + 0.01 * (rep as f64)
            ));
            body_b.push_str(&format!(
                "G_LEN\tLenGene\tchr1:1001-2500\t+\t2\t1500\t2500\t1000\t{:.5}\t0.85000\t0.15000\t200.0\t170.0,30.0\t0.000800\t1500,2500\t0.85,0.15\n",
                0.14 + 0.01 * (rep as f64)
            ));
            // G_SHORT: shortening in A (0.12 vs 0.88)
            body_a.push_str(&format!(
                "G_SHORT\tShortGene\tchr1:3001-4500\t-\t2\t4001\t3001\t1000\t{:.5}\t0.88000\t0.12000\t220.0\t190.0,30.0\t0.000700\t4001,3001\t0.88,0.12\n",
                0.11 + 0.01 * (rep as f64)
            ));
            body_b.push_str(&format!(
                "G_SHORT\tShortGene\tchr1:3001-4500\t-\t2\t4001\t3001\t1000\t{:.5}\t0.12000\t0.88000\t220.0\t80.0,140.0\t0.000700\t4001,3001\t0.12,0.88\n",
                0.87 + 0.01 * (rep as f64)
            ));
            // 25 null background genes around 0.50
            for k in 0..25usize {
                let jitter = ((rep + k) % 3) as f64 * 0.01 - 0.01;
                let pa = (0.50 + jitter).clamp(0.05, 0.95);
                let pb = (0.50 - jitter).clamp(0.05, 0.95);
                body_a.push_str(&format!(
                    "G_NULL_{k:02}\tNull{k:02}\tchr1:5000-6500\t+\t2\t5500\t6500\t1000\t{pa:.5}\t{:.5}\t{pa:.5}\t180.0\t90.0,90.0\t0.001000\t5500,6500\t0.5,0.5\n",
                    1.0 - pa
                ));
                body_b.push_str(&format!(
                    "G_NULL_{k:02}\tNull{k:02}\tchr1:5000-6500\t+\t2\t5500\t6500\t1000\t{pb:.5}\t{:.5}\t{pb:.5}\t180.0\t90.0,90.0\t0.001000\t5500,6500\t0.5,0.5\n",
                    1.0 - pb
                ));
            }
            let pa = dir.path().join(format!("A{rep}.apa.gz"));
            let pb = dir.path().join(format!("B{rep}.apa.gz"));
            write_gz(&pa, &body_a);
            write_gz(&pb, &body_b);
            group_a.push(pa);
            group_b.push(pb);
        }

        let design = build_two_group_design(group_a, group_b, "A", "B").unwrap();
        let out = dir.path().join("out.apa.diff.gz");
        let opts = ApaDeltaOptions {
            eb_posterior: true,
            ..Default::default()
        };
        let (metas, results, fdr, _prior, eb) =
            process_apa_files_glm(&out, &design, &opts, None).unwrap();
        assert_eq!(metas.len(), 27);
        assert!(eb.is_some());

        let gz = MultiGzDecoder::new(File::open(&out).unwrap());
        let lines: Vec<String> = BufReader::new(gz).lines().map(|l| l.unwrap()).collect();
        assert_eq!(lines.len(), 28);
        assert!(lines[0].contains("DeltaPsi_Distal"));
        assert!(lines[0].contains("APA_Shift"));
        assert!(lines[0].contains("Post_DeltaPsi_Distal"));

        let mut saw_len = false;
        let mut saw_short = false;
        let mut null_sig = 0usize;
        for (i, m) in metas.iter().enumerate() {
            if m.gene == "G_LEN" {
                saw_len = true;
                assert!(results[i].delta_psi > 0.60);
                assert!(fdr[i] < 0.01);
                assert_eq!(classify_apa_shift(&results[i], fdr[i], true, false), "Lengthening");
            } else if m.gene == "G_SHORT" {
                saw_short = true;
                assert!(results[i].delta_psi < -0.60);
                assert!(fdr[i] < 0.01);
                assert_eq!(classify_apa_shift(&results[i], fdr[i], true, false), "Shortening");
            } else if fdr[i] <= 0.05 {
                null_sig += 1;
            }
        }
        assert!(saw_len && saw_short);
        assert_eq!(null_sig, 0, "unexpected false positives among null APA genes");
    }

    #[test]
    fn test_apa_audit_h3_glob_excludes_diff_and_m8_m9_shift_fstat_and_header_check() {
        use crate::delta::design::resolve_glob_or_list_with_suffix;

        let dir = tempfile::tempdir().unwrap();
        // H3 regression: `.apa.diff.gz` output in same directory MUST NOT match `.apa` glob!
        std::fs::write(dir.path().join("grpA_1.apa.gz"), "x").unwrap();
        std::fs::write(dir.path().join("grpA_out.apa.diff.gz"), "x").unwrap();
        let matched = resolve_glob_or_list_with_suffix("grpA", dir.path(), ".apa").unwrap();
        assert_eq!(matched.len(), 1);
        assert!(matched[0].to_string_lossy().ends_with("grpA_1.apa.gz"));

        // M8 regression: 1-df interaction (`delta_psi = NaN`, `log_odds > 0`) and continuous slope (`< 0.05`)
        let r_inter = GlmResult {
            tested: true,
            psi_a: 0.5,
            psi_b: f64::NAN,
            delta_psi: f64::NAN,
            log_odds: 1.25,
            se: 0.2,
            dispersion: 0.01,
            lrt: 25.0,
            df: 1,
            pvalue: 1e-6,
        };
        assert_eq!(classify_apa_shift(&r_inter, 0.001, false, false), "Lengthening");
        let r_cont_neg = GlmResult {
            delta_psi: -0.008,
            log_odds: -0.04,
            ..r_inter.clone()
        };
        assert_eq!(classify_apa_shift(&r_cont_neg, 0.001, false, false), "Shortening");
        assert_eq!(classify_apa_shift(&r_inter, 0.001, false, true), "Changed");

        // Header validation regression: malformed .apa.gz missing Psi_Distal returns Err
        let bad = dir.path().join("bad.apa.gz");
        write_gz(&bad, "Gene\tWrongCol\nG1\t0.5\n");
        let d = build_two_group_design(vec![bad.clone()], vec![bad], "A", "B").unwrap();
        assert!(read_apa_cohort(&d.files, &d, &ApaDeltaOptions::default()).is_err());
    }
}
