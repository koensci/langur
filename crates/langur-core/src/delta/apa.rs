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
use crate::quant::apa::{build_apa_eff_len_matrix, estimate_apa_inf_var};
use flate2::read::MultiGzDecoder;
use flate2::Compression;
use genomics_core::io::bgzf::BgzfWriter;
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
    pub apa_type: String,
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
    seg_reads: Vec<f64>,
    pas_coords: Vec<u32>,
    pas_paus: Vec<f64>,
}

fn parse_csv_f64(s: &str) -> Vec<f64> {
    if s.is_empty() || s == "NA" {
        return Vec::new();
    }
    s.split(',')
        .map(|tok| tok.trim().parse::<f64>().unwrap_or(f64::NAN))
        .collect()
}

fn parse_csv_u32(s: &str) -> Vec<u32> {
    if s.is_empty() || s == "NA" {
        return Vec::new();
    }
    s.split(',')
        .map(|tok| tok.trim().parse::<u32>().ok())
        .collect::<Option<Vec<u32>>>()
        .unwrap_or_default()
}

fn parse_coord_span(coord: &str) -> Option<(u32, u32)> {
    let (_, span) = coord.rsplit_once(':')?;
    let (s, e) = span.split_once('-')?;
    let gs = s.parse::<u32>().ok()?;
    let ge = e.parse::<u32>().ok()?;
    (gs <= ge).then_some((gs, ge))
}

#[inline]
fn fnv1a_hash_str(s: &str) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for b in s.as_bytes() {
        h ^= *b as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    h
}

/// Invert `beta_posterior_var(p, n_eff) == iv` monotonically on `[raw_r * 0.02, raw_r]`.
/// Exact across `[0, 1]`, including near `0`/`1` where `beta_posterior_var` scales as `1 / n^2`.
#[inline]
fn invert_beta_posterior_n_eff(p_clamped: f64, raw_r: f64, iv: f64) -> f64 {
    let hi = raw_r;
    let lo = raw_r * 0.02;
    let v_hi = beta_posterior_var(p_clamped, hi);
    if !v_hi.is_finite() || iv <= v_hi {
        return hi;
    }
    let v_lo = beta_posterior_var(p_clamped, lo);
    if !v_lo.is_finite() || iv >= v_lo {
        return lo;
    }
    let mut a = lo;
    let mut b = hi;
    for _ in 0..24 {
        let mid = 0.5 * (a + b);
        if beta_posterior_var(p_clamped, mid) > iv {
            a = mid;
        } else {
            b = mid;
        }
    }
    0.5 * (a + b)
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
            let c_seg = hdr_cols.get("Seg_Reads").copied();
            let c_coords = hdr_cols.get("PAS_Coords").copied();
            let c_paus = hdr_cols.get("PAS_PAUs").copied();
            let c_type = hdr_cols.get("APA_Type").copied();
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
                let (seg_reads, pas_coords, pas_paus) = if num_pas >= 3 {
                    (
                        c_seg
                            .and_then(|ci| cols.get(ci).copied())
                            .map(parse_csv_f64)
                            .unwrap_or_default(),
                        c_coords
                            .and_then(|ci| cols.get(ci).copied())
                            .map(parse_csv_u32)
                            .unwrap_or_default(),
                        c_paus
                            .and_then(|ci| cols.get(ci).copied())
                            .map(parse_csv_f64)
                            .unwrap_or_default(),
                    )
                } else {
                    (Vec::new(), Vec::new(), Vec::new())
                };
                let apa_type = c_type
                    .and_then(|ci| cols.get(ci).copied())
                    .filter(|s| !s.is_empty())
                    .unwrap_or("TUTR")
                    .to_owned();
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
                        apa_type,
                    },
                    psi_distal,
                    total_reads,
                    inf_var,
                    seg_reads,
                    pas_coords,
                    pas_paus,
                });
            }
            Ok(rows)
        })
        .collect();
    let per_sample = per_sample?;

    // Join across samples deterministically by Gene ID
    #[derive(Clone)]
    struct SampleApaVal {
        apa_type: String,
        psi_distal: f64,
        total_reads: f64,
        inf_var: f64,
        seg_reads: Vec<f64>,
        pas_coords: Vec<u32>,
        pas_paus: Vec<f64>,
    }
    let min_reads_f = opts.min_reads as f64;
    let is_valid_vals = |psi_distal: f64, total_reads: f64| -> bool {
        psi_distal.is_finite()
            && (-1e-6..=1.0 + 1e-6).contains(&psi_distal)
            && total_reads.is_finite()
            && total_reads >= min_reads_f
            && total_reads > 0.0
    };
    let is_valid_sample = |v: &SampleApaVal| -> bool { is_valid_vals(v.psi_distal, v.total_reads) };

    // H3: Track the sample index supplying `ApaMeta` so an invalid/filtered-out sample 0
    // (or an overwritten duplicate row) never freezes stale metadata for downstream trimming/output.
    type ApaGeneObs = (ApaMeta, Option<usize>, Vec<Option<SampleApaVal>>);
    let mut by_gene: BTreeMap<String, ApaGeneObs> = BTreeMap::new();
    for (j, rows) in per_sample.into_iter().enumerate() {
        for r in rows {
            let apa_type = r.meta.apa_type.clone();
            let row_valid = is_valid_vals(r.psi_distal, r.total_reads);
            let val = SampleApaVal {
                apa_type,
                psi_distal: r.psi_distal,
                total_reads: r.total_reads,
                inf_var: r.inf_var,
                seg_reads: r.seg_reads,
                pas_coords: r.pas_coords,
                pas_paus: r.pas_paus,
            };
            match by_gene.get_mut(&r.meta.gene) {
                Some(entry) => {
                    if row_valid && (entry.1.is_none() || entry.1 == Some(j)) {
                        entry.0 = r.meta;
                        entry.1 = Some(j);
                    }
                    entry.2[j] = Some(val);
                }
                None => {
                    let key = r.meta.gene.clone();
                    let mut slots = vec![None; n_samples];
                    slots[j] = Some(val);
                    by_gene.insert(key, (r.meta, row_valid.then_some(j), slots));
                }
            }
        }
    }

    let mut events = Vec::with_capacity(by_gene.len());
    let mut metas = Vec::with_capacity(by_gene.len());

    for (_gene, (mut meta, _meta_src, mut obs)) in by_gene {
        // D3: Bidirectional cohort-wide active-span trimming (strictly cross-sample consistent,
        // TUTR only where genomic PAS distances equal exact exonic distances without introns):
        // - Dead proximal heads: PASs 0..first_active with PAU <= 1e-4 in EVERY valid sample
        //   (upstream CDS/noise sites anchoring w=0.0 and squashing Psi_Distal toward 1.0).
        // - Dead distal tails: PASs (last_active+1)..K with 0 reads AND PAU <= 1e-4 in EVERY
        //   valid sample (unexpressed 3'-UTR extensions stretching the denominator).
        // Rescales WUI onto [first_active..=last_active], merges upstream prefix reads
        // seg_reads[0..=first_active] into active segment 0 (exact Poisson likelihood), and
        // re-estimates trimmed Inf_Var directly on the active TUTR segments.
        if meta.apa_type == "TUTR" && meta.num_pas >= 3 {
            let k = meta.num_pas;
            let mut ref_coords: Option<&[u32]> = None;
            let mut can_trim = true;
            let mut first_active = k;
            let mut last_active = 0usize;
            for v in obs.iter().flatten() {
                if !is_valid_sample(v) {
                    continue;
                }
                if v.apa_type != "TUTR"
                    || v.pas_coords.len() != k
                    || v.seg_reads.len() != k
                    || v.pas_paus.len() != k
                    || !v.seg_reads.iter().all(|&x| x.is_finite() && x >= 0.0)
                    || !v.pas_paus.iter().all(|&x| x.is_finite() && x >= 0.0)
                {
                    can_trim = false;
                    break;
                }
                if let Some(rc) = ref_coords {
                    if rc != v.pas_coords.as_slice() {
                        can_trim = false;
                        break;
                    }
                } else {
                    let is_inc = v.pas_coords.windows(2).all(|w| w[1] > w[0]);
                    let is_dec = v.pas_coords.windows(2).all(|w| w[1] < w[0]);
                    let strand_ok = match meta.strand.as_str() {
                        "+" => is_inc,
                        "-" => is_dec,
                        _ => is_inc || is_dec,
                    };
                    if !strand_ok {
                        can_trim = false;
                        break;
                    }
                    ref_coords = Some(v.pas_coords.as_slice());
                }
                for (m, &pau) in v.pas_paus.iter().enumerate().take(k) {
                    if pau > 1e-4 {
                        if m < first_active {
                            first_active = m;
                        }
                        break;
                    }
                }
                for m in (0..k).rev() {
                    if v.seg_reads[m] > 0.0 || v.pas_paus[m] > 1e-4 {
                        if m > last_active {
                            last_active = m;
                        }
                        break;
                    }
                }
            }
            if can_trim
                && first_active < last_active
                && (first_active > 0 || last_active + 1 < k)
            {
                if let Some(rc) = ref_coords.map(|s| s.to_vec()) {
                    let all_active_pos = obs.iter().flatten().filter(|v| is_valid_sample(v)).all(|v| {
                        v.pas_paus[first_active..=last_active].iter().sum::<f64>() > 0.0
                    });
                    let full_span = rc[k - 1].abs_diff(rc[0]) as f64;
                    let active_span = rc[last_active].abs_diff(rc[first_active]) as f64;
                    if all_active_pos && active_span >= 1.0 && full_span > active_span {
                        let is_inc = rc[1] > rc[0];
                        let seg0_len = parse_coord_span(&meta.coord)
                            .and_then(|(gs, ge)| {
                                if is_inc && gs <= rc[0] && rc[last_active] <= ge {
                                    Some(rc[0].saturating_sub(gs).saturating_add(1).max(1))
                                } else if !is_inc && gs <= rc[last_active] && rc[0] <= ge {
                                    Some(ge.saturating_sub(rc[0]).saturating_add(1).max(1))
                                } else {
                                    None
                                }
                            })
                            .unwrap_or(200);
                        let active_k = last_active - first_active + 1;
                        let active_offsets: Vec<u32> = (first_active..=last_active)
                            .map(|m| seg0_len.saturating_add(rc[m].abs_diff(rc[0])))
                            .collect();
                        let active_eff_len = if !opts.ignore_inf_var {
                            build_apa_eff_len_matrix(&active_offsets, 0.0, 1000, None)
                        } else {
                            Vec::new()
                        };
                        let gene_hash = fnv1a_hash_str(&meta.gene);
                        let mut active_seg_reads = vec![0.0f64; active_k];

                        for (j, slot) in obs.iter_mut().enumerate() {
                            let Some(v) = slot.as_mut() else {
                                continue;
                            };
                            if !is_valid_sample(v) {
                                continue;
                            }
                            let sum_p: f64 = v.pas_paus[first_active..=last_active].iter().sum();
                            let mut wui = 0.0f64;
                            for m in first_active..=last_active {
                                let w = (rc[m].abs_diff(rc[first_active]) as f64) / active_span;
                                wui += w * (v.pas_paus[m] / sum_p);
                            }
                            v.psi_distal = wui.clamp(0.0, 1.0);
                            if !opts.ignore_inf_var {
                                active_seg_reads[0] = v.seg_reads[..=first_active].iter().sum();
                                for (dst, &src) in active_seg_reads[1..]
                                    .iter_mut()
                                    .zip(v.seg_reads[first_active + 1..=last_active].iter())
                                {
                                    *dst = src;
                                }
                                let active_seg_sum: f64 = active_seg_reads.iter().sum();
                                if active_seg_sum >= 1.0 {
                                    v.inf_var = estimate_apa_inf_var(
                                        &active_seg_reads,
                                        &active_eff_len,
                                        &active_offsets,
                                        0xA5A5_1337u64 ^ (j as u64),
                                        gene_hash as u32,
                                    );
                                } else {
                                    v.inf_var = 0.25;
                                }
                            }
                        }
                        meta.num_pas = active_k;
                        meta.proximal_pas = rc[first_active];
                        meta.distal_pas = rc[last_active];
                        meta.utr_span_bp = rc[last_active].abs_diff(rc[first_active]);
                    }
                }
            }
        }

        let mut valid_idx = Vec::with_capacity(n_samples);
        let mut psi = Vec::with_capacity(n_samples);
        let mut eff_reads = Vec::with_capacity(n_samples);
        let mut samp_a = 0usize;
        let mut samp_b = 0usize;
        let mut reads_a_sum = 0.0f64;
        let mut reads_b_sum = 0.0f64;
        let mut reads_all_sum = 0.0f64;

        // First collect valid samples + per-sample exact beta_posterior_var-inverted scale factors.
        // Boundary replicates (Psi == 0 or 1 with Inf_Var == 0 from clipped bootstrap draws) inherit
        // the gene's median positive peer scale to prevent artificial 50x leverage over interior replicates.
        let mut staged: Vec<(usize, f64, f64, Option<f64>)> = Vec::with_capacity(n_samples);
        let mut peer_scales: Vec<f64> = Vec::with_capacity(n_samples);
        for (j, slot) in obs.into_iter().enumerate() {
            let Some(v) = slot else {
                continue;
            };
            if !is_valid_sample(&v) {
                continue;
            }
            let p_clamped = v.psi_distal.clamp(0.0, 1.0);
            let raw_r = v.total_reads;
            let iv = v.inf_var;
            let scale_opt = if opts.ignore_inf_var {
                Some(1.0)
            } else if iv.is_finite() && iv > 1e-12 && iv <= 0.26 {
                let n_inv = invert_beta_posterior_n_eff(p_clamped, raw_r, iv);
                let s = (n_inv / raw_r).clamp(0.02, 1.0);
                peer_scales.push(s);
                Some(s)
            } else if (p_clamped <= 1e-4 || p_clamped >= 1.0 - 1e-4)
                && iv.is_finite()
                && (0.0..=1e-12).contains(&iv)
            {
                None
            } else {
                Some(1.0)
            };
            staged.push((j, p_clamped, raw_r, scale_opt));
        }

        let median_peer_scale = if peer_scales.is_empty() {
            1.0
        } else {
            peer_scales.sort_by(|a, b| a.total_cmp(b));
            let m = peer_scales.len();
            if m % 2 == 1 {
                peer_scales[m / 2]
            } else {
                0.5 * (peer_scales[m / 2 - 1] + peer_scales[m / 2])
            }
        };

        for (j, p_clamped, raw_r, scale_opt) in staged {
            let scale = scale_opt.unwrap_or(median_peer_scale);
            let n_eff = (raw_r * scale).max(raw_r.min(1.0));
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
            let req = opts.min_samples.max(1);
            samp_a >= req && samp_b >= req
        } else {
            valid_idx.len() >= opts.min_samples.max(2)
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
    let mut gz = BgzfWriter::new(BufWriter::with_capacity(256 * 1024, f), Compression::fast());
    let max_df = results
        .iter()
        .filter(|r| r.tested)
        .map(|r| r.df)
        .max()
        .unwrap_or(design.test_cols.len());
    let is_omnibus = max_df > 1;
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
    gz.write_all(b"\tAPA_Type\n")?;

    let mut buf = String::with_capacity(256);
    for i in 0..events.len() {
        let r = &results[i];
        if !r.tested {
            continue;
        }
        buf.clear();
        let ev = &events[i];
        let m = &metas[i];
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
        let _ = write!(buf, "\t{}", m.apa_type);
        buf.push('\n');
        gz.write_all(buf.as_bytes())?;
    }

    let _ = gz.finish()?;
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

    let max_df = results
        .iter()
        .filter(|r| r.tested)
        .map(|r| r.df)
        .max()
        .unwrap_or(design.test_cols.len());
    let eb_bundle = if opts.eb_posterior && max_df == 1 {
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
        let mut gz = flate2::write::GzEncoder::new(File::create(path).unwrap(), Compression::fast());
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

    #[test]
    fn test_apa_audit_fixes_dh1_dh2_dh3_dm1_dm2_dl1() {
        // 1. D-L1: strict parse_csv_u32 rejects partial corruption rather than shifting indices
        assert_eq!(parse_csv_u32("100,200,300"), vec![100, 200, 300]);
        assert!(parse_csv_u32("100,bad,300").is_empty());

        // 2. D-H2: exact beta_posterior_var inversion at both interior (p=0.5) and boundary (p=0.99)
        for &p in &[0.5f64, 0.99] {
            let raw_r = 500.0;
            let target_n = 120.0;
            let target_iv = beta_posterior_var(p, target_n);
            let inv_n = invert_beta_posterior_n_eff(p, raw_r, target_iv);
            assert!(
                (inv_n - target_n).abs() < 0.05,
                "D-H2 inversion error at p={p}: expected {target_n}, got {inv_n}"
            );
        }

        // 3. End-to-end cohort checks for D-H1 (re-estimated dead-tail Inf_Var),
        //    D-H2 (boundary Psi=1.0 peer-scale matching + Popoviciu guard),
        //    D-H3/D-M1 (mixed APA_Type, NaN seg_reads, and non-monotonic PAS_Coords abort trimming).
        let dir = tempfile::tempdir().unwrap();
        let hdr = "Gene\tGene_Name\tCoord\tStrand\tNum_PAS\tProximal_PAS\tDistal_PAS\tUTR_Span_bp\tPsi_Distal\tPAU_Proximal\tPAU_Distal\tTotal_Reads\tSeg_Reads\tInf_Var\tPAS_Coords\tPAS_PAUs\tAPA_Type\n";

        // G_TRIM: 3-PAS TUTR at 1000, 1500, 11000 (alpha = 20!). Segment 2 is dead (0 reads, 0 PAU).
        //   Old code multiplied Inf_Var (0.002) * 400 -> 0.25 -> collapsed n_eff to 0.02 * 200 = 4.0!
        //   D-H1 re-estimates Inf_Var on active [100, 100] over 500bp -> small Inf_Var -> high n_eff!
        // G_BOUND: 2-PAS gene where rep 0 has Psi=1.0, Inf_Var=0.0 while rep 1..3 have interior Psi=0.80
        //   with large Inf_Var=0.01 (n_eff ~ 16, scale ~ 0.08). Rep 0 MUST inherit peer scale (~0.08), NOT 1.0!
        // G_BADTYPE: rep 0 is TUTR, rep 1 is Composite -> D-M1 must abort trimming (Num_PAS stays 3).
        // G_NANSEG: rep 1 has NaN in Seg_Reads -> D-H3 must abort trimming (Num_PAS stays 3).
        // G_POPOV: Inf_Var = 9.0 (> 0.26) -> D-M2 Popoviciu guard treats as invalid (scale = 1.0, n_eff = 100.0).
        let mut ga = Vec::new();
        let mut gb = Vec::new();
        for rep in 0..4usize {
            let mut body = String::from(hdr);
            body.push_str(
                "G_TRIM\tTrimG\tchr1:801-11000\t+\t3\t1000\t11000\t10000\t0.02500\t0.50000\t0.00000\t200.0\t100.0,100.0,0.0\t0.002000\t1000,1500,11000\t0.5,0.5,0.0\tTUTR\n",
            );
            if rep == 0 {
                body.push_str(
                    "G_BOUND\tBoundG\tchr1:2001-3000\t+\t2\t2500\t3000\t500\t1.00000\t0.00000\t1.00000\t200.0\t100.0,100.0\t0.000000\t2500,3000\t0.0,1.0\tTUTR\n",
                );
            } else {
                body.push_str(
                    "G_BOUND\tBoundG\tchr1:2001-3000\t+\t2\t2500\t3000\t500\t0.80000\t0.20000\t0.80000\t200.0\t120.0,80.0\t0.010000\t2500,3000\t0.2,0.8\tTUTR\n",
                );
            }
            let bt = if rep == 1 { "Composite" } else { "TUTR" };
            body.push_str(&format!(
                "G_BADTYPE\tBadT\tchr1:4001-6000\t+\t3\t4500\t6000\t1500\t0.20000\t0.50000\t0.00000\t100.0\t50.0,50.0,0.0\t0.002000\t4500,5000,6000\t0.5,0.5,0.0\t{bt}\n"
            ));
            let ns = if rep == 1 { "50.0,50.0,NaN" } else { "50.0,50.0,0.0" };
            body.push_str(&format!(
                "G_NANSEG\tNanS\tchr1:7001-9000\t+\t3\t7500\t9000\t1500\t0.20000\t0.50000\t0.00000\t100.0\t{ns}\t0.002000\t7500,8000,9000\t0.5,0.5,0.0\tTUTR\n"
            ));
            body.push_str(
                "G_POPOV\tPopG\tchr1:9101-9600\t+\t2\t9300\t9600\t300\t0.50000\t0.50000\t0.50000\t100.0\t50.0,50.0\t9.000000\t9300,9600\t0.5,0.5\tTUTR\n",
            );
            let p = dir.path().join(format!("S{rep}.apa.gz"));
            write_gz(&p, &body);
            if rep < 2 {
                ga.push(p);
            } else {
                gb.push(p);
            }
        }

        let design = build_two_group_design(ga, gb, "A", "B").unwrap();
        let (events, metas) = read_apa_cohort(&design.files, &design, &ApaDeltaOptions::default()).unwrap();

        let idx_of = |g: &str| metas.iter().position(|m| m.gene == g).unwrap();

        // D-H1: G_TRIM trimmed cleanly to 2 PAS without alpha^2 n_eff collapse
        let i_trim = idx_of("G_TRIM");
        assert_eq!(metas[i_trim].num_pas, 2);
        assert_eq!(metas[i_trim].proximal_pas, 1000);
        assert_eq!(metas[i_trim].distal_pas, 1500);
        assert_eq!(metas[i_trim].utr_span_bp, 500);
        assert!((events[i_trim].psi[0] - 0.5).abs() < 1e-6);
        assert!(
            events[i_trim].eff_reads[0] > 40.0,
            "D-H1 regression: trimmed n_eff collapsed to {}",
            events[i_trim].eff_reads[0]
        );

        // D-H2: G_BOUND rep 0 (Psi=1.0, Inf_Var=0.0) inherits peer scale matching rep 1..3
        let i_bnd = idx_of("G_BOUND");
        assert!(
            (events[i_bnd].eff_reads[0] - events[i_bnd].eff_reads[1]).abs() < 1e-3,
            "D-H2 regression: boundary rep got n_eff={} vs peer {}",
            events[i_bnd].eff_reads[0],
            events[i_bnd].eff_reads[1]
        );

        // D-M1 & D-H3: mixed APA_Type and NaN seg_reads must abort trimming
        assert_eq!(metas[idx_of("G_BADTYPE")].num_pas, 3);
        assert_eq!(metas[idx_of("G_NANSEG")].num_pas, 3);

        // D-M2: Popoviciu guard (> 0.26) falls back to full depth 100.0
        assert!((events[idx_of("G_POPOV")].eff_reads[0] - 100.0).abs() < 1e-6);

        // D3: Bidirectional dead-proximal-head + dead-distal-tail trimming on 4-PAS TUTR
        // PAS coords [1000, 1500, 2500, 4500] where PAS 0 has PAU=0.0 (head dead) and PAS 3 has 0 reads/0 PAU (tail dead).
        // Active span must trim to [1500, 2500] (Num_PAS=2, span=1000), rescaling PAUs [0, 0.2, 0.8, 0] -> Psi=0.80!
        let mut ga2 = Vec::new();
        let mut gb2 = Vec::new();
        for rep in 0..4usize {
            let mut body = String::from(hdr);
            let (p1, p2, s2) = if rep < 2 { (0.8, 0.2, 40.0) } else { (0.2, 0.8, 160.0) };
            body.push_str(&format!(
                "G_BIDIR\tBidirG\tchr1:801-4500\t+\t4\t1000\t4500\t3500\t0.30000\t0.00000\t0.00000\t300.0\t50.0,100.0,{s2:.1},0.0\t0.001000\t1000,1500,2500,4500\t0.0,{p1:.5},{p2:.5},0.0\tTUTR\n"
            ));
            let p = dir.path().join(format!("B{rep}.apa.gz"));
            write_gz(&p, &body);
            if rep < 2 { ga2.push(p); } else { gb2.push(p); }
        }
        let d2 = build_two_group_design(ga2, gb2, "A", "B").unwrap();
        let (ev2, meta2) = read_apa_cohort(&d2.files, &d2, &ApaDeltaOptions::default()).unwrap();
        assert_eq!(meta2[0].num_pas, 2);
        assert_eq!(meta2[0].proximal_pas, 1500);
        assert_eq!(meta2[0].distal_pas, 2500);
        assert_eq!(meta2[0].utr_span_bp, 1000);
        assert!((ev2[0].psi[0] - 0.2).abs() < 1e-6 && (ev2[0].psi[2] - 0.8).abs() < 1e-6);
    }

    #[test]
    fn test_apa_audit2_h3_m8_m9_m10_neg_strand_trim_and_range_guard() {
        let dir = tempfile::tempdir().unwrap();
        let hdr = "Gene\tGene_Name\tCoord\tStrand\tNum_PAS\tProximal_PAS\tDistal_PAS\tUTR_Span_bp\tPsi_Distal\tPAU_Proximal\tPAU_Distal\tTotal_Reads\tSeg_Reads\tInf_Var\tPAS_Coords\tPAS_PAUs\tAPA_Type\n";

        // Test H3 (stale meta from invalid sample 0), M8 (near-boundary 0.99999 & negative Inf_Var),
        // M9 (active_seg_sum < 1.0 sets Inf_Var=0.25, ignore_inf_var skips scaling),
        // M10 (min_samples=0 still enforces >=1/group), - strand bidirectional trimming, and Psi range guard.
        let mut ga = Vec::new();
        let mut gb = Vec::new();
        for rep in 0..4usize {
            let mut body = String::from(hdr);
            // G_H3_NEG: sample 0 is invalid (0 reads, bogus Composite / WrongName), samples 1..3 are valid
            //   minus-strand TUTR with dead proximal head (4500) and dead distal tail (1000)!
            if rep == 0 {
                body.push_str(
                    "G_H3_NEG\tWrongName\tchr1:1001-4700\t-\t3\t4500\t1000\t3500\tNA\tNA\tNA\t0.0\t0.0,0.0,0.0\t0.25\t4500,2500,1000\t0.0,0.0,0.0\tComposite\n",
                );
            } else {
                let (p1, p2, s2) = if rep == 1 { (0.8, 0.2, 40.0) } else { (0.2, 0.8, 160.0) };
                body.push_str(&format!(
                    "G_H3_NEG\tRealNeg\tchr1:1001-4700\t-\t4\t4500\t1000\t3500\t0.40000\t0.00000\t0.00000\t200.0\t40.0,80.0,{s2:.1},0.0\t0.002000\t4500,2500,1500,1000\t0.0,{p1:.5},{p2:.5},0.0\tTUTR\n"
                ));
            }
            // G_M8: rep 0 has near-boundary Psi=0.99999 & Inf_Var=0.0 (must inherit peer scale);
            //   rep 1 has negative Inf_Var=-0.001 (must NOT inherit peer scale -> full depth 200.0);
            //   rep 2..3 have interior Psi=0.80 & Inf_Var=0.01 (peer scale ~ 0.08).
            let m8_row = match rep {
                0 => "G_M8\tM8G\tchr1:5001-6000\t+\t2\t5500\t6000\t500\t0.99999\t0.00001\t0.99999\t200.0\t100.0,100.0\t0.000000\t5500,6000\t0.00001,0.99999\tTUTR\n",
                1 => "G_M8\tM8G\tchr1:5001-6000\t+\t2\t5500\t6000\t500\t0.99999\t0.00001\t0.99999\t200.0\t100.0,100.0\t-0.001000\t5500,6000\t0.00001,0.99999\tTUTR\n",
                _ => "G_M8\tM8G\tchr1:5001-6000\t+\t2\t5500\t6000\t500\t0.80000\t0.20000\t0.80000\t200.0\t120.0,80.0\t0.010000\t5500,6000\t0.2,0.8\tTUTR\n",
            };
            body.push_str(m8_row);
            // G_OOR: out-of-range Psi=1.5 in group A (must be filtered out even when min_samples=0 -> M10 rejects gene!)
            let oor_psi = if rep < 2 { "1.50000" } else { "0.50000" };
            body.push_str(&format!(
                "G_OOR\tOorG\tchr1:7001-8000\t+\t2\t7500\t8000\t500\t{oor_psi}\t0.5\t0.5\t200.0\t100.0,100.0\t0.001\t7500,8000\t0.5,0.5\tTUTR\n"
            ));
            // G_M9_LOW: trimmed 3-PAS TUTR where active_seg_sum < 1.0 -> M9 sets Inf_Var=0.25 -> eff_reads collapses to 0.02 * 200 = 4.0!
            body.push_str(
                "G_M9_LOW\tM9Low\tchr1:8001-9500\t+\t3\t8500\t9500\t1000\t0.25000\t0.5\t0.0\t200.0\t0.2,0.2,0.0\t0.000100\t8500,9000,9500\t0.5,0.5,0.0\tTUTR\n",
            );
            let p = dir.path().join(format!("U{rep}.apa.gz"));
            write_gz(&p, &body);
            if rep < 2 { ga.push(p); } else { gb.push(p); }
        }

        let design = build_two_group_design(ga, gb, "A", "B").unwrap();
        let opts = ApaDeltaOptions {
            min_samples: 0, // M10: must still enforce >= 1 per group!
            ..Default::default()
        };
        let (events, metas) = read_apa_cohort(&design.files, &design, &opts).unwrap();

        // G_OOR must be dropped (0 valid samples in group A, M10 enforces >=1/group)
        assert!(metas.iter().all(|m| m.gene != "G_OOR"), "M10/range guard failed: G_OOR leaked");

        let i_h3 = metas.iter().position(|m| m.gene == "G_H3_NEG").expect("G_H3_NEG missing");
        assert_eq!(metas[i_h3].gene_name, "RealNeg", "H3: stale Gene_Name from invalid sample 0");
        assert_eq!(metas[i_h3].apa_type, "TUTR", "H3: stale APA_Type from invalid sample 0");
        assert_eq!(metas[i_h3].num_pas, 2, "H3 + minus-strand D3 trimming must run");
        assert_eq!((metas[i_h3].proximal_pas, metas[i_h3].distal_pas, metas[i_h3].utr_span_bp), (2500, 1500, 1000));
        assert!((events[i_h3].psi[0] - 0.2).abs() < 1e-6 && (events[i_h3].psi[1] - 0.8).abs() < 1e-6);

        let i_m8 = metas.iter().position(|m| m.gene == "G_M8").expect("G_M8 missing");
        assert!(
            (events[i_m8].eff_reads[0] - events[i_m8].eff_reads[2]).abs() < 1e-3,
            "M8: near-boundary 0.99999 rep must inherit peer scale ({} vs {})",
            events[i_m8].eff_reads[0],
            events[i_m8].eff_reads[2]
        );
        assert!(
            (events[i_m8].eff_reads[1] - 200.0).abs() < 1e-6,
            "M8: negative Inf_Var must fall back to full depth, got {}",
            events[i_m8].eff_reads[1]
        );

        // M9: active_seg_sum < 1.0 sets Inf_Var=0.25 -> eff_reads hits 0.02 floor (4.0)
        let i_m9 = metas.iter().position(|m| m.gene == "G_M9_LOW").expect("G_M9_LOW missing");
        assert!(
            (events[i_m9].eff_reads[0] - 4.0).abs() < 1e-3,
            "M9: active_seg_sum < 1.0 must set Inf_Var=0.25 (eff_reads=4.0), got {}",
            events[i_m9].eff_reads[0]
        );

        // M9: ignore_inf_var skips bootstrap & keeps raw depth 200.0
        let opts_ign = ApaDeltaOptions {
            ignore_inf_var: true,
            ..Default::default()
        };
        let (ev_ign, _) = read_apa_cohort(&design.files, &design, &opts_ign).unwrap();
        assert!((ev_ign[i_m8].eff_reads[0] - 200.0).abs() < 1e-6);
        assert!((ev_ign[i_m9].eff_reads[0] - 200.0).abs() < 1e-6);
    }

    #[test]
    fn test_apa_audit3_nonmono_coords_and_omnibus_continuous_apa_type_schema() {
        use crate::delta::design::build_design_from_table_with_exts;

        let dir = tempfile::tempdir().unwrap();
        let hdr = "Gene\tGene_Name\tCoord\tStrand\tNum_PAS\tProximal_PAS\tDistal_PAS\tUTR_Span_bp\tPsi_Distal\tPAU_Proximal\tPAU_Distal\tTotal_Reads\tSeg_Reads\tInf_Var\tPAS_Coords\tPAS_PAUs\tAPA_Type\n";
        let mut table = String::from("sample\tfile\tdose\tgrp\n");
        let doses = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0];
        let grps = ["G0", "G0", "G1", "G1", "G2", "G2"];
        for (i, (&d, &g)) in doses.iter().zip(grps.iter()).enumerate() {
            let p_nm = 0.2 + 0.1 * d;
            let p_ale = 0.8 - 0.1 * d;
            let mut body = String::from(hdr);
            // Non-monotonic PAS_Coords (4500,6000,5000 on +) must abort D3 trimming (stays 3 PAS)
            body.push_str(&format!(
                "G_NONMONO\tNonMono\tchr1:4001-6000\t+\t3\t4500\t5000\t1500\t{p_nm:.5}\t{:.5}\t0.00000\t200.0\t100.0,100.0,0.0\t0.001000\t4500,6000,5000\t{:.5},{:.5},0.00000\tTUTR\n",
                1.0 - p_nm,
                1.0 - p_nm,
                p_nm
            ));
            body.push_str(&format!(
                "G_ALE\tAleGene\tchr1:7001-9000\t+\t2\t7500\t9000\t1500\t{p_ale:.5}\t{:.5}\t{p_ale:.5}\t180.0\t90.0,90.0\t0.001000\t7500,9000\t{:.5},{p_ale:.5}\tALE\n",
                1.0 - p_ale,
                1.0 - p_ale
            ));
            // Single-valid-sample gene must be rejected by general GLM min_samples.max(2) even with min_samples=0
            if i == 0 {
                body.push_str("G_ONE\tOneSamp\tchr1:10001-12000\t+\t2\t10500\t12000\t1500\t0.50000\t0.50000\t0.50000\t200.0\t100.0,100.0\t0.001000\t10500,12000\t0.50000,0.50000\tComposite\n");
            }
            let fp = dir.path().join(format!("s{i}.apa.gz"));
            write_gz(&fp, &body);
            table.push_str(&format!("s{i}\t{}\t{d}\t{g}\n", fp.display()));
        }
        let design_tsv = dir.path().join("design.tsv");
        std::fs::write(&design_tsv, &table).unwrap();

        // 1) Continuous 1-df design + EB posterior
        let d_cont = build_design_from_table_with_exts(
            &design_tsv,
            "~ dose",
            "",
            dir.path(),
            "file",
            &[".apa.gz"],
        )
        .unwrap();
        let out_cont = dir.path().join("cont.apa.diff.gz");
        let opts = ApaDeltaOptions {
            min_samples: 0,
            eb_posterior: true,
            ..Default::default()
        };
        let (metas_c, _, _, _, _) = process_apa_files_glm(&out_cont, &d_cont, &opts, None).unwrap();
        assert_eq!(metas_c.len(), 2, "general GLM must reject 1-sample G_ONE via min_samples.max(2)");
        let nm_meta = metas_c.iter().find(|m| m.gene == "G_NONMONO").unwrap();
        assert_eq!(nm_meta.num_pas, 3, "non-monotonic PAS_Coords must abort D3 trimming");
        let lines_c: Vec<String> = BufReader::new(MultiGzDecoder::new(File::open(&out_cont).unwrap()))
            .lines()
            .map(|l| l.unwrap())
            .collect();
        let h_cols_c = lines_c[0].split('\t').count();
        assert!(lines_c[0].ends_with("\tAPA_Type"));
        for row in &lines_c[1..] {
            assert_eq!(row.split('\t').count(), h_cols_c, "continuous column mismatch:\n{row}");
        }
        assert!(lines_c.iter().any(|l| l.starts_with("G_ALE\t") && l.ends_with("\tALE")));

        // 2) Multi-df omnibus design (`~ grp`, 3 levels -> 2 test cols)
        let d_omni = build_design_from_table_with_exts(
            &design_tsv,
            "~ grp",
            "",
            dir.path(),
            "file",
            &[".apa.gz"],
        )
        .unwrap();
        let out_omni = dir.path().join("omni.apa.diff.gz");
        let _ = process_apa_files_glm(&out_omni, &d_omni, &opts, None).unwrap();
        let lines_o: Vec<String> = BufReader::new(MultiGzDecoder::new(File::open(&out_omni).unwrap()))
            .lines()
            .map(|l| l.unwrap())
            .collect();
        let h_cols_o = lines_o[0].split('\t').count();
        assert!(lines_o[0].ends_with("\tAPA_Type"));
        for row in &lines_o[1..] {
            assert_eq!(row.split('\t').count(), h_cols_o, "omnibus column mismatch:\n{row}");
        }
        assert!(lines_o.iter().any(|l| l.starts_with("G_ALE\t") && l.ends_with("\tALE")));
    }

    #[test]
    fn test_apa_untested_rows_omitted_and_dup_invalid_row_preserves_valid_meta() {
        use crate::delta::design::build_design_from_table_with_exts;

        let dir = tempfile::tempdir().unwrap();
        let hdr = "Gene\tGene_Name\tCoord\tStrand\tNum_PAS\tProximal_PAS\tDistal_PAS\tUTR_Span_bp\tPsi_Distal\tPAU_Proximal\tPAU_Distal\tTotal_Reads\tSeg_Reads\tInf_Var\tPAS_Coords\tPAS_PAUs\tAPA_Type\n";

        // 2x2 factorial design `~ batch + condition` with 8 samples:
        //   B1+Ctrl (0,1), B1+KD (2,3), B2+Ctrl (4,5), B2+KD (6,7).
        // - G_TESTED is valid in all 8 samples (with trailing invalid duplicate in sample 0).
        // - G_CONFOUNDED is valid ONLY in B1+Ctrl (0,1) and B2+KD (6,7), so `condition` is
        //   collinear with `batch` -> `build_event_matrices_detailed` returns None -> `!r.tested`!
        let specs = [
            ("s0", "B1", "Ctrl", 0.20, true),
            ("s1", "B1", "Ctrl", 0.20, true),
            ("s2", "B1", "KD", 0.80, false),
            ("s3", "B1", "KD", 0.80, false),
            ("s4", "B2", "Ctrl", 0.20, false),
            ("s5", "B2", "Ctrl", 0.20, false),
            ("s6", "B2", "KD", 0.80, true),
            ("s7", "B2", "KD", 0.80, true),
        ];
        let mut table = String::from("sample\tfile\tbatch\tcondition\n");
        for (rep, &(sname, batch, cond, psi, has_conf)) in specs.iter().enumerate() {
            let mut body = String::from(hdr);
            body.push_str(&format!(
                "G_TESTED\tREAL_GENE\tchr1:1001-2000\t+\t2\t1500\t2000\t500\t{psi:.5}\t{:.5}\t{psi:.5}\t200.0\t100.0,100.0\t0.001\t1500,2000\t{:.5},{psi:.5}\tTUTR\n",
                1.0 - psi,
                1.0 - psi
            ));
            if rep == 0 {
                body.push_str(
                    "G_TESTED\tBOGUS_DUP\tchr1:1001-2000\t+\t2\t1500\t2000\t500\tNA\tNA\tNA\t0.0\t0.0,0.0\t0.25\t1500,2000\t0.0,0.0\tComposite\n",
                );
            }
            if has_conf {
                body.push_str(&format!(
                    "G_CONFOUNDED\tConfG\tchr1:3001-4000\t+\t2\t3500\t4000\t500\t{psi:.5}\t{:.5}\t{psi:.5}\t200.0\t100.0,100.0\t0.001\t3500,4000\t{:.5},{psi:.5}\tTUTR\n",
                    1.0 - psi,
                    1.0 - psi
                ));
            }
            let p = dir.path().join(format!("{sname}.apa.gz"));
            write_gz(&p, &body);
            table.push_str(&format!("{sname}\t{}\t{batch}\t{cond}\n", p.display()));
        }
        let design_tsv = dir.path().join("design.tsv");
        std::fs::write(&design_tsv, table).unwrap();

        let design = build_design_from_table_with_exts(
            &design_tsv,
            "~ batch + condition",
            "condition:KD_vs_Ctrl",
            dir.path(),
            "file",
            &[".apa.gz"],
        )
        .unwrap();
        let out_p = dir.path().join("m0.apa.diff.gz");
        let (metas, results, _, _, _) =
            process_apa_files_glm(&out_p, &design, &ApaDeltaOptions::default(), None).unwrap();

        assert_eq!(metas.len(), 2, "expected both G_TESTED and G_CONFOUNDED read into cohort");
        let tested_cnt = results.iter().filter(|r| r.tested).count();
        assert_eq!(tested_cnt, 1, "G_CONFOUNDED must have tested == false");
        let g_meta = metas.iter().find(|m| m.gene == "G_TESTED").unwrap();
        assert_eq!(g_meta.gene_name, "REAL_GENE", "trailing invalid duplicate overwrote valid meta");

        let lines: Vec<String> = BufReader::new(MultiGzDecoder::new(File::open(&out_p).unwrap()))
            .lines()
            .map(|l| l.unwrap())
            .collect();
        assert_eq!(
            lines.len(),
            1 + tested_cnt,
            "untested rows leaked into .apa.diff.gz:\n{}",
            lines.join("\n")
        );
        assert!(lines[1].starts_with("G_TESTED\tREAL_GENE\t"));
    }
}
