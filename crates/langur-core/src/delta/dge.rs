//! Covariate-aware Negative Binomial Quasi-Likelihood F-test (`NB-QLF`) differential gene
//! expression engine (`langur delta --dge` / `--dge-only`), matching `edgeR::glmQLFTest` +
//! `tximport` effective-length offsets + optional Student-`t_2` EB `Log2FC` shrinkage.
//!
//! - Derives `tximport`-exact abundance-weighted gene effective-length offsets directly from
//!   existing `.gene.tpm.gz` files (`Read_Counts / TpM = (R_j / 1e6) * L_eff(g, j)`), eliminating
//!   isoform-length-switching artifacts retroactively without changing `.gene.tpm.gz` format.
//! - Uses DESeq2 geometric median-of-ratios size factors (with `poscounts` and library-size
//!   fallbacks) on length-adjusted counts.
//! - Runs a 3-pass Cox-Reid Adjusted Profile Likelihood + mean-expression-trended Empirical Bayes
//!   dispersion shrinkage + Lun-Smyth zero-boundary `d_eff = n_active - rank(X_active)` + Smyth
//!   `d_0` quasi-likelihood F-test (`NB-QLF`), sharing `DesignSpec` verbatim with `langur delta`.

use crate::delta::design::{build_event_matrices_scaled, DesignSpec};
use crate::delta::eb_posterior::{
    compute_eb_posteriors_unbounded, EbEffectPrior, EbPosteriorResult,
};
use crate::delta::math::{
    bh_fdr, cholesky_decompose, cholesky_logdet, cholesky_solve, fit_ql_dispersion_prior,
    matrix_rank_pivoted_qr, maximize_theta, median_in_place, Matrix, QlDispersionPrior,
};
use crate::error::{LangurError, Result};
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use statrs::distribution::{ChiSquared, ContinuousCDF, FisherSnedecor};
use statrs::function::gamma::ln_gamma;
use std::fmt::Write as FmtWrite;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

/// Lower/upper bounds on `theta = log(alpha) = -log(phi)` for NB dispersion (`phi in [1.2e-4, 54.6]`).
const NB_THETA_MIN: f64 = -4.0;
const NB_THETA_MAX: f64 = 9.0;
const INV_LN2: f64 = std::f64::consts::LOG2_E;

/// Options controlling `NB-QLF` differential gene expression (`langur delta --dge`).
#[derive(Clone, Debug)]
pub struct DgeOptions {
    /// Minimum normalized count in at least `min_samples` samples to test a gene (default `10.0`).
    pub min_count: f64,
    /// Minimum total raw read count summed across all samples to test a gene (default `15.0`).
    pub min_total_count: f64,
    /// Minimum number of samples meeting `min_count` (default `2`, clamped to `<= n_samples`).
    pub min_samples: usize,
    /// Enable Empirical Bayes QL dispersion moderation (`NB-QLF`, default `true`).
    pub shrink_dispersion: bool,
    /// Ridge regularization on non-intercept GLM coefficients (default `1e-4`).
    pub ridge: f64,
    /// Compute Student-`t_2` EB posteriors (`Post_Log2FC`, `Post_SD`, `LFSR`, `Svalue`, `Prob_LFC`).
    pub eb_posterior: bool,
    /// Effect-size threshold `|Log2FC| >= lfc_thresh` for `Prob_LFC` (default `0.5`).
    pub lfc_thresh: f64,
}

impl Default for DgeOptions {
    fn default() -> Self {
        Self {
            min_count: 10.0,
            min_total_count: 15.0,
            min_samples: 2,
            shrink_dispersion: true,
            ridge: 1e-4,
            eb_posterior: false,
            lfc_thresh: 0.5,
        }
    }
}

/// Loaded gene expression cohort matrix (`G x N`) with `tximport`-exact log-offsets.
#[derive(Clone, Debug)]
pub struct DgeCohortData {
    pub genes: Vec<String>,
    pub n_samples: usize,
    /// Row-major `G x N` raw VBEM read counts (`counts[g * N + j]`).
    pub counts: Vec<f64>,
    /// Row-major `G x N` TPM values (`tpms[g * N + j]`).
    pub tpms: Vec<f64>,
    /// Row-major `G x N` exact GLM log-offsets `ln(s_j * L_rel[g, j])`.
    pub log_offsets: Vec<f64>,
    /// Per-sample library normalization size factors (geometric mean = 1.0).
    pub size_factors: Vec<f64>,
}

/// Differential gene expression result for one gene.
#[derive(Clone, Debug)]
pub struct DgeResult {
    pub gene: String,
    pub tested: bool,
    pub base_mean: f64,
    pub mean_tpm_a: f64,
    pub mean_tpm_b: f64,
    pub log2_fc: f64,
    pub se: f64,
    pub nb_disp: f64,
    pub ql_disp: f64,
    pub f_stat: f64,
    pub df: usize,
    pub pvalue: f64,
    pub fdr: f64,
}

/// Parametric asymptotic NB dispersion trend `phi(mu) = phi_asymp + a1 / mu`
/// fitted on uncensored expression bins so high-expression genes converge to the true
/// biological asymptote `phi_asymp` without log-linear extrapolation collapse.
#[derive(Copy, Clone, Debug)]
pub struct NbDispersionTrend {
    pub phi_asymp: f64,
    pub a1: f64,
    pub n_bins: usize,
}

impl NbDispersionTrend {
    #[inline]
    pub fn eval_phi(&self, base_mean: f64) -> f64 {
        let phi_min = (-NB_THETA_MAX).exp();
        let phi_max = (-NB_THETA_MIN).exp();
        (self.phi_asymp + self.a1 / base_mean.max(1.0)).clamp(phi_min, phi_max)
    }

    #[inline]
    pub fn eval_theta(&self, base_mean: f64) -> f64 {
        (-self.eval_phi(base_mean).ln()).clamp(NB_THETA_MIN, NB_THETA_MAX)
    }
}

fn fit_nb_asymptotic_trend(base_means: &[f64], thetas: &[f64]) -> NbDispersionTrend {
    let mut pairs: Vec<(f64, f64)> = base_means
        .iter()
        .zip(thetas.iter())
        .filter(|(&m, &th)| m.is_finite() && m > 0.0 && th.is_finite())
        .map(|(&m, &th)| (m, th))
        .collect();
    if pairs.is_empty() {
        return NbDispersionTrend {
            phi_asymp: 0.05,
            a1: 0.0,
            n_bins: 0,
        };
    }
    if pairs.len() < 30 {
        let mut ths: Vec<f64> = pairs.iter().map(|&(_, th)| th).collect();
        let med_phi = (-median_in_place(&mut ths)).exp().clamp(1e-4, 10.0);
        return NbDispersionTrend {
            phi_asymp: med_phi,
            a1: 0.0,
            n_bins: 1,
        };
    }
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n = pairs.len();
    let n_bins = (n / 30).clamp(4, 16);
    let mut bin_x = Vec::with_capacity(n_bins);
    let mut bin_phi = Vec::with_capacity(n_bins);
    for b in 0..n_bins {
        let lo = b * n / n_bins;
        let hi = ((b + 1) * n / n_bins).min(n);
        if hi <= lo {
            continue;
        }
        let mut mus: Vec<f64> = pairs[lo..hi].iter().map(|&(m, _)| m).collect();
        let mut ths: Vec<f64> = pairs[lo..hi].iter().map(|&(_, th)| th).collect();
        let m_med = median_in_place(&mut mus).max(1.0);
        let p_med = (-median_in_place(&mut ths)).exp().clamp(1e-4, 10.0);
        bin_x.push(1.0 / m_med);
        bin_phi.push(p_med);
    }
    // Anchor asymptote floor on the top expression quartile (highest-expression bins)
    let top_start = bin_phi.len() * 3 / 4;
    let mut top_phis: Vec<f64> = bin_phi[top_start..].to_vec();
    let top_med = median_in_place(&mut top_phis).max(1e-4);

    // 3-step centered relative-error IRLS fit for `phi = alpha_0 + alpha_1 * (1 / mu)`
    // with `alpha_0 > 0, alpha_1 >= 0`, using centered variance to prevent IEEE-754 cancellation.
    let mut phi_asymp = top_med;
    let mut a1 = 0.0f64;
    for _ in 0..3 {
        let mut ws = Vec::with_capacity(bin_x.len());
        let (mut sw, mut sx, mut sy, mut sxx, mut sxy) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for (&x, &y) in bin_x.iter().zip(bin_phi.iter()) {
            let pred = (phi_asymp + a1 * x).max(1e-4);
            let w = 1.0 / (pred * pred);
            ws.push(w);
            sw += w;
            sx += w * x;
            sy += w * y;
            sxx += w * x * x;
            sxy += w * x * y;
        }
        if sw <= 0.0 {
            break;
        }
        let x_bar = sx / sw;
        let y_bar = sy / sw;
        let (mut sxx_c, mut sxy_c) = (0.0, 0.0);
        for ((&x, &y), &w) in bin_x.iter().zip(bin_phi.iter()).zip(ws.iter()) {
            let dx = x - x_bar;
            sxx_c += w * dx * dx;
            sxy_c += w * dx * (y - y_bar);
        }
        if sxx_c > 1e-10 * sxx.max(1e-30) {
            let cand_a1 = sxy_c / sxx_c;
            let cand_a0 = y_bar - cand_a1 * x_bar;
            if cand_a1 < 0.0 {
                a1 = 0.0;
                phi_asymp = y_bar.max(1e-4);
            } else {
                let floored = cand_a0.max(0.5 * top_med).max(1e-4);
                phi_asymp = floored;
                a1 = if floored > cand_a0 {
                    ((sxy - phi_asymp * sx) / sxx.max(1e-30)).max(0.0)
                } else {
                    cand_a1
                };
            }
        } else {
            a1 = 0.0;
            phi_asymp = y_bar.max(1e-4);
        }
    }

    NbDispersionTrend {
        phi_asymp: phi_asymp.clamp(1e-4, 10.0),
        a1: a1.max(0.0),
        n_bins: bin_x.len(),
    }
}

/// Summary of fitted `NB-QLF` Empirical Bayes dispersion priors.
#[derive(Clone, Debug)]
pub struct DgePriorSummary {
    pub nb_trend: NbDispersionTrend,
    pub ql_prior: QlDispersionPrior,
    pub median_nb_disp: f64,
    pub n_tested: usize,
    pub n_sig: usize,
}

/// Derive sibling `.gene.tpm.gz` (or `.gene.tpm`) file paths from a `DesignSpec`'s sample files
/// (accepting direct `.gene.tpm.gz` / `.gene.tpm` paths unchanged).
pub fn resolve_gene_tpm_paths(files: &[PathBuf]) -> Result<Vec<PathBuf>> {
    let mut out = Vec::with_capacity(files.len());
    for p in files {
        let s = p.to_string_lossy();
        if s.ends_with(".gene.tpm.gz") || s.ends_with(".gene.tpm") {
            if !p.is_file() {
                return Err(LangurError::InvalidParam(format!(
                    "DGE gene TPM file not found: '{}'",
                    p.display()
                )));
            }
            out.push(p.clone());
            continue;
        }
        let stem = s
            .strip_suffix(".psi.gz")
            .or_else(|| s.strip_suffix(".psi"))
            .unwrap_or(&s);
        let cand_gz = PathBuf::from(format!("{stem}.gene.tpm.gz"));
        let cand_plain = PathBuf::from(format!("{stem}.gene.tpm"));
        if cand_gz.is_file() {
            out.push(cand_gz);
        } else if cand_plain.is_file() {
            out.push(cand_plain);
        } else {
            return Err(LangurError::InvalidParam(format!(
                "cannot locate sibling .gene.tpm.gz for '{}' (checked '{}')",
                p.display(),
                cand_gz.display()
            )));
        }
    }
    Ok(out)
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

/// Load `N` `.gene.tpm(.gz)` files in parallel and compute `tximport`-exact effective-length
/// log-offsets + DESeq2/edgeR median-of-ratios size factors.
pub fn read_gene_tpm_cohort(paths: &[PathBuf]) -> Result<DgeCohortData> {
    if paths.is_empty() {
        return Err(LangurError::InvalidParam(
            "DGE cohort requires at least one .gene.tpm.gz file".into(),
        ));
    }
    let n_samples = paths.len();

    // Parse all samples in parallel
    let per_sample: Result<Vec<Vec<(String, f64, f64)>>> = paths
        .par_iter()
        .map(|path| {
            let mut reader = open_text_or_gz(path)?;
            let mut line = String::new();
            // Skip header
            if reader.read_line(&mut line)? == 0 {
                return Err(LangurError::InvalidParam(format!(
                    "empty .gene.tpm file '{}'",
                    path.display()
                )));
            }
            let mut rows = Vec::with_capacity(65_536);
            loop {
                line.clear();
                let nb = reader.read_line(&mut line)?;
                if nb == 0 {
                    break;
                }
                let trimmed = line.trim();
                if trimmed.is_empty() {
                    continue;
                }
                let mut parts = trimmed.split('\t');
                let Some(gene) = parts.next() else { continue };
                let Some(tpm_s) = parts.next() else { continue };
                let Some(cnt_s) = parts.next() else { continue };
                let tpm = tpm_s.parse::<f64>().unwrap_or(0.0);
                let cnt = cnt_s.parse::<f64>().unwrap_or(0.0);
                rows.push((
                    gene.to_owned(),
                    if tpm.is_finite() && tpm > 0.0 { tpm } else { 0.0 },
                    if cnt.is_finite() && cnt > 0.0 { cnt } else { 0.0 },
                ));
            }
            Ok(rows)
        })
        .collect();
    let per_sample = per_sample?;

    // Collect union of genes in deterministic sorted order
    let mut gene_map: FxHashMap<String, usize> = FxHashMap::default();
    let mut genes: Vec<String> = Vec::with_capacity(per_sample[0].len());
    for sample_rows in &per_sample {
        for (g, _, _) in sample_rows {
            if !gene_map.contains_key(g) {
                let id = genes.len();
                gene_map.insert(g.clone(), id);
                genes.push(g.clone());
            }
        }
    }
    // Sort genes deterministically and remap indices
    let mut perm: Vec<usize> = (0..genes.len()).collect();
    perm.sort_by(|&a, &b| genes[a].cmp(&genes[b]));
    let sorted_genes: Vec<String> = perm.iter().map(|&i| genes[i].clone()).collect();
    gene_map.clear();
    for (new_idx, g) in sorted_genes.iter().enumerate() {
        gene_map.insert(g.clone(), new_idx);
    }

    let n_genes = sorted_genes.len();
    let mut counts = vec![0.0f64; n_genes * n_samples];
    let mut tpms = vec![0.0f64; n_genes * n_samples];

    for (j, sample_rows) in per_sample.iter().enumerate() {
        for (g, tpm, cnt) in sample_rows {
            if let Some(&gi) = gene_map.get(g) {
                counts[gi * n_samples + j] = *cnt;
                tpms[gi * n_samples + j] = *tpm;
            }
        }
    }

    // 1. Derive tximport-exact dimensionless relative effective lengths `L_rel[g, j]` from
    //    `Read_Counts / TpM = (R_j / 1e6) * L_eff(g, j)`: normalize each sample by its median
    //    expressed ratio so `R_j / 1e6` cancels cleanly, impute zeros by gene median, and center
    //    each gene's geometric mean to 1.0 (exact `edgeR::scaleOffset`!).
    let mut sample_med_ratio = vec![1.0f64; n_samples];
    for j in 0..n_samples {
        let mut ratios = Vec::new();
        for g in 0..n_genes {
            let c = counts[g * n_samples + j];
            let t = tpms[g * n_samples + j];
            if c >= 5.0 && t > 1e-6 {
                ratios.push(c / t);
            }
        }
        if !ratios.is_empty() {
            let med = median_in_place(&mut ratios);
            if med.is_finite() && med > 0.0 {
                sample_med_ratio[j] = med;
            }
        }
    }

    let mut l_rel = vec![1.0f64; n_genes * n_samples];
    for g in 0..n_genes {
        let row_off = g * n_samples;
        let mut obs_vals = Vec::new();
        for j in 0..n_samples {
            let c = counts[row_off + j];
            let t = tpms[row_off + j];
            // Require c >= 1.0 && t >= 1e-3 so {:.2}/{:.4} text quantization never distorts c/t
            if c >= 1.0 && t >= 1e-3 {
                let r = (c / t) / sample_med_ratio[j];
                if r.is_finite() && r > 1e-6 {
                    l_rel[row_off + j] = r;
                    obs_vals.push(r);
                } else {
                    l_rel[row_off + j] = 0.0;
                }
            } else {
                l_rel[row_off + j] = 0.0;
            }
        }
        if obs_vals.is_empty() {
            for j in 0..n_samples {
                l_rel[row_off + j] = 1.0;
            }
            continue;
        }
        let gene_med = median_in_place(&mut obs_vals).max(1e-6);
        let mut log_sum = 0.0;
        for j in 0..n_samples {
            if l_rel[row_off + j] <= 0.0 {
                l_rel[row_off + j] = gene_med;
            }
            // Clamp extreme low-count length ratio noise to [0.1, 10]x gene median
            let clamped = l_rel[row_off + j].clamp(0.1 * gene_med, 10.0 * gene_med);
            l_rel[row_off + j] = clamped;
            log_sum += clamped.ln();
        }
        let inv_geom = (-log_sum / (n_samples as f64)).exp();
        for j in 0..n_samples {
            l_rel[row_off + j] *= inv_geom;
        }
    }

    // 2. DESeq2 median-of-ratios size factors on length-adjusted counts
    //    `c_adj[g, j] = counts[g, j] / l_rel[g, j]`, with DESeq2 `poscounts` fallback for
    //    large/sparse cohorts (preserving exact `M_j` cancellation on `l_rel`).
    let mut ref_gmean = Vec::new();
    let mut pos_genes = Vec::new();
    for g in 0..n_genes {
        let row_off = g * n_samples;
        let mut all_pos = true;
        let mut lsum = 0.0;
        for j in 0..n_samples {
            let v = counts[row_off + j] / l_rel[row_off + j];
            if v <= 0.0 || !v.is_finite() {
                all_pos = false;
                break;
            }
            lsum += v.ln();
        }
        if all_pos {
            pos_genes.push(g);
            ref_gmean.push((lsum / (n_samples as f64)).exp());
        }
    }

    let mut size_factors = vec![1.0f64; n_samples];
    if pos_genes.len() >= 20 {
        for j in 0..n_samples {
            let mut ratios: Vec<f64> = pos_genes
                .iter()
                .zip(ref_gmean.iter())
                .map(|(&g, &gm)| (counts[g * n_samples + j] / l_rel[g * n_samples + j]) / gm)
                .filter(|v| v.is_finite() && *v > 0.0)
                .collect();
            if !ratios.is_empty() {
                size_factors[j] = median_in_place(&mut ratios).max(1e-6);
            }
        }
    } else {
        // DESeq2 `poscounts` fallback: geometric mean over positive entries for genes present
        // in >= max(2, N/4) samples, then per-sample median ratio over positive genes.
        let min_pos_s = (n_samples / 4).max(2).min(n_samples);
        let mut pc_genes = Vec::new();
        let mut pc_gm = Vec::new();
        for g in 0..n_genes {
            let row_off = g * n_samples;
            let mut lsum = 0.0;
            let mut cnt_pos = 0usize;
            for j in 0..n_samples {
                let v = counts[row_off + j] / l_rel[row_off + j];
                if v > 0.0 && v.is_finite() {
                    lsum += v.ln();
                    cnt_pos += 1;
                }
            }
            if cnt_pos >= min_pos_s {
                pc_genes.push(g);
                pc_gm.push((lsum / (cnt_pos as f64)).exp());
            }
        }

        if pc_genes.len() >= 5 {
            for j in 0..n_samples {
                let mut ratios: Vec<f64> = pc_genes
                    .iter()
                    .zip(pc_gm.iter())
                    .filter_map(|(&g, &gm)| {
                        let v = counts[g * n_samples + j] / l_rel[g * n_samples + j];
                        if v > 0.0 && v.is_finite() {
                            Some(v / gm)
                        } else {
                            None
                        }
                    })
                    .collect();
                if !ratios.is_empty() {
                    size_factors[j] = median_in_place(&mut ratios).max(1e-6);
                }
            }
        } else {
            // Final fallback: length-adjusted library totals (still cancels M_j cleanly!)
            let mut lib_sums = vec![0.0f64; n_samples];
            for g in 0..n_genes {
                let row_off = g * n_samples;
                for j in 0..n_samples {
                    lib_sums[j] += counts[row_off + j] / l_rel[row_off + j];
                }
            }
            let mean_lib = (lib_sums.iter().sum::<f64>() / (n_samples as f64)).max(1.0);
            for j in 0..n_samples {
                size_factors[j] = (lib_sums[j] / mean_lib).max(1e-6);
            }
        }
    }
    // Center size factors to unit geometric mean
    let sf_log_mean = size_factors.iter().map(|s| s.ln()).sum::<f64>() / (n_samples as f64);
    let sf_scale = (-sf_log_mean).exp();
    for s in &mut size_factors {
        *s = (*s * sf_scale).max(1e-6);
    }

    let mut log_offsets = vec![0.0f64; n_genes * n_samples];
    for g in 0..n_genes {
        let row_off = g * n_samples;
        for j in 0..n_samples {
            log_offsets[row_off + j] = (size_factors[j] * l_rel[row_off + j]).ln();
        }
    }

    Ok(DgeCohortData {
        genes: sorted_genes,
        n_samples,
        counts,
        tpms,
        log_offsets,
        size_factors,
    })
}

/// Exact Negative Binomial log-likelihood (excluding `ln Gamma(y_j + 1)` constant)
/// for `mu_j = exp(X_j * beta + offset_j)` and precision `alpha = 1 / phi`.
#[inline]
pub fn nb_loglik(y: &[f64], log_off: &[f64], x: &Matrix, beta: &[f64], alpha: f64) -> f64 {
    let m = y.len();
    let p = x.cols;
    let lg_a = ln_gamma(alpha);
    let ln_a = alpha.ln();
    let mut ll = 0.0;
    for j in 0..m {
        let row_off = j * p;
        let mut eta = log_off[j];
        for c in 0..p {
            eta += x.data[row_off + c] * beta[c];
        }
        let eta_c = eta.clamp(-30.0, 30.0);
        let mu = eta_c.exp();
        let yj = y[j];
        let denom_ln = (mu + alpha).ln();
        ll += ln_gamma(yj + alpha) - lg_a + alpha * (ln_a - denom_ln);
        if yj > 0.0 {
            ll += yj * (eta_c - denom_ln);
        }
    }
    ll
}

/// Exact Negative Binomial unit deviance `2 * sum_j [ y_j ln(y_j / mu_j) - (y_j + alpha) ln((y_j + alpha)/(mu_j + alpha)) ]`.
#[inline]
pub fn nb_deviance(y: &[f64], log_off: &[f64], x: &Matrix, beta: &[f64], alpha: f64) -> f64 {
    let m = y.len();
    let p = x.cols;
    let mut dev = 0.0;
    for j in 0..m {
        let row_off = j * p;
        let mut eta = log_off[j];
        for c in 0..p {
            eta += x.data[row_off + c] * beta[c];
        }
        let mu = eta.clamp(-30.0, 30.0).exp();
        let yj = y[j];
        let term = if yj > 0.0 {
            yj * (yj / mu).ln() - (yj + alpha) * ((yj + alpha) / (mu + alpha)).ln()
        } else {
            -alpha * (alpha / (mu + alpha)).ln()
        };
        if term.is_finite() && term > 0.0 {
            dev += 2.0 * term;
        }
    }
    dev.max(0.0)
}

struct NbBetaFit {
    beta: Vec<f64>,
    loglik: f64,
    fisher_info: Matrix,
    converged: bool,
}

/// Fit Negative Binomial log-link GLM regression coefficients `beta` via safeguarded Fisher-scoring
/// IRLS with line search and tiny ridge penalty on non-intercept columns.
#[allow(clippy::too_many_arguments)]
fn fit_nb_beta(
    y: &[f64],
    log_off: &[f64],
    x: &Matrix,
    alpha: f64,
    beta_init: Option<&[f64]>,
    ridge: f64,
    max_iter: usize,
    tol: f64,
) -> NbBetaFit {
    let m = y.len();
    let p = x.cols;
    let phi = 1.0 / alpha;

    let mut beta = if let Some(b0) = beta_init {
        b0.to_vec()
    } else {
        // Initialize intercept at log(mean normalized count)
        let mut mean_norm = 0.0;
        for j in 0..m {
            mean_norm += y[j] / log_off[j].exp();
        }
        mean_norm = (mean_norm / (m.max(1) as f64)).max(1e-4);
        let mut b = vec![0.0; p];
        if p > 0 {
            b[0] = mean_norm.ln().clamp(-15.0, 20.0);
        }
        b
    };

    let pen_ll = |b: &[f64]| -> f64 {
        let mut ll = nb_loglik(y, log_off, x, b, alpha);
        for (c, &bc) in b.iter().enumerate() {
            let r = if c == 0 { ridge * 0.01 } else { ridge };
            ll -= 0.5 * r * bc * bc;
        }
        ll
    };

    let mut ll_cur = pen_ll(&beta);
    let mut converged = false;
    let mut grad = vec![0.0; p];
    let mut h = Matrix::zeros(p, p);
    let mut cand = vec![0.0; p];

    for _ in 0..max_iter {
        grad.fill(0.0);
        h.data.fill(0.0);

        for j in 0..m {
            let row_off = j * p;
            let mut eta = log_off[j];
            for c in 0..p {
                eta += x.data[row_off + c] * beta[c];
            }
            let mu = eta.clamp(-25.0, 25.0).exp();
            let inv_v = 1.0 / (1.0 + phi * mu);
            let score_j = (y[j] - mu) * inv_v;
            let w_j = (mu * inv_v).max(1e-12);
            for c in 0..p {
                let xjc = x.data[row_off + c];
                grad[c] += score_j * xjc;
                let wx = w_j * xjc;
                for d in c..p {
                    h.add_assign(c, d, wx * x.data[row_off + d]);
                }
            }
        }
        for c in 0..p {
            let r = if c == 0 { ridge * 0.01 } else { ridge };
            grad[c] -= r * beta[c];
            h.add_assign(c, c, r + 1e-10);
            for d in (c + 1)..p {
                let v = h.get(c, d);
                h.set(d, c, v);
            }
        }

        let step = if let Some(l) = cholesky_decompose(&h) {
            cholesky_solve(&l, &grad)
        } else {
            let mut h_reg = h.clone();
            let mut solved = None;
            let mut bump = 1e-6;
            for _ in 0..8 {
                for c in 0..p {
                    h_reg.set(c, c, h.get(c, c) + bump);
                }
                if let Some(l) = cholesky_decompose(&h_reg) {
                    solved = Some(cholesky_solve(&l, &grad));
                    break;
                }
                bump *= 10.0;
            }
            match solved {
                Some(s) => s,
                None => break,
            }
        };

        let mut max_step = 0.0f64;
        for &s in &step {
            if s.abs() > max_step {
                max_step = s.abs();
            }
        }
        if !max_step.is_finite() {
            break;
        }
        if max_step < tol {
            converged = true;
            break;
        }

        let init_scale = if max_step > 5.0 { 5.0 / max_step } else { 1.0 };
        let mut scale = init_scale;
        let mut accepted = false;
        for _ in 0..16 {
            for c in 0..p {
                cand[c] = (beta[c] + scale * step[c]).clamp(-25.0, 25.0);
            }
            let ll_new = pen_ll(&cand);
            if ll_new.is_finite() && ll_new >= ll_cur - 1e-12 {
                let d_ll = ll_new - ll_cur;
                beta.copy_from_slice(&cand);
                ll_cur = ll_new;
                accepted = true;
                if d_ll.abs() < 1e-10 && (scale * max_step) < tol * 10.0 {
                    converged = true;
                }
                break;
            }
            scale *= 0.5;
        }
        if !accepted || converged {
            break;
        }
    }

    // Recompute exact unpenalized Fisher information at converged beta
    h.data.fill(0.0);
    for (j, &lo_j) in log_off.iter().enumerate().take(m) {
        let row_off = j * p;
        let mut eta = lo_j;
        for c in 0..p {
            eta += x.data[row_off + c] * beta[c];
        }
        let mu = eta.clamp(-25.0, 25.0).exp();
        let w_j = (mu / (1.0 + phi * mu)).max(1e-12);
        for c in 0..p {
            let wx = w_j * x.data[row_off + c];
            for d in c..p {
                h.add_assign(c, d, wx * x.data[row_off + d]);
            }
        }
    }
    for c in 0..p {
        for d in (c + 1)..p {
            let v = h.get(c, d);
            h.set(d, c, v);
        }
    }

    let ll_final = nb_loglik(y, log_off, x, &beta, alpha);
    NbBetaFit {
        beta,
        loglik: ll_final,
        fisher_info: h,
        converged,
    }
}

/// Cox-Reid Adjusted Profile Log-Likelihood for NB at `theta = log(alpha) = -log(phi)`.
fn nb_cox_reid_apl(
    y: &[f64],
    log_off: &[f64],
    x: &Matrix,
    theta: f64,
    beta_init: Option<&[f64]>,
    ridge: f64,
) -> (f64, Vec<f64>) {
    let alpha = theta.exp();
    let fit = fit_nb_beta(y, log_off, x, alpha, beta_init, ridge, 35, 1e-7);
    let p = x.cols;
    let mut h_cr = fit.fisher_info;
    for c in 0..p {
        h_cr.add_assign(c, c, 1e-8);
    }
    let cr_pen = match cholesky_decompose(&h_cr) {
        Some(l) => 0.5 * cholesky_logdet(&l),
        None => 0.0,
    };
    (fit.loglik - cr_pen, fit.beta)
}

/// Estimate raw per-gene Cox-Reid NB precision `theta_hat = -log(phi_hat)`.
fn estimate_raw_nb_theta(y: &[f64], log_off: &[f64], x: &Matrix, ridge: f64) -> (f64, bool) {
    let mut warm: Option<Vec<f64>> = None;
    let mut eval = |th: f64| -> f64 {
        let (val, b) = nb_cox_reid_apl(y, log_off, x, th, warm.as_deref(), ridge);
        if b.iter().all(|v| v.is_finite() && v.abs() < 20.0) {
            warm = Some(b);
        } else {
            warm = None;
        }
        val
    };
    let (th_hat, _) = maximize_theta(&mut eval, NB_THETA_MIN, NB_THETA_MAX, 9, 5e-3);
    let is_interior = th_hat > (NB_THETA_MIN + 0.05) && th_hat < (NB_THETA_MAX - 0.05);
    (th_hat, is_interior)
}

/// Return bundle for [`fit_dge_cohort`] and [`process_dge_files_glm`].
pub type DgeFitOutput = (
    Vec<DgeResult>,
    DgePriorSummary,
    Option<(Vec<EbPosteriorResult>, EbEffectPrior)>,
);

/// Run the 3-pass trended Negative Binomial Quasi-Likelihood F-test (`NB-QLF`) across all genes
/// in `cohort` under `design`, returning `(results, prior_summary, optional_eb_posteriors)`.
pub fn fit_dge_cohort(
    cohort: &DgeCohortData,
    design: &DesignSpec,
    opts: &DgeOptions,
) -> Result<DgeFitOutput> {
    let n_genes = cohort.genes.len();
    let n_samp = cohort.n_samples;
    if n_samp != design.files.len() {
        return Err(LangurError::InvalidParam(format!(
            "DGE sample count ({n_samp}) != design sample count ({})",
            design.files.len()
        )));
    }
    let all_idx: Vec<usize> = (0..n_samp).collect();
    let Some((x_full, x_null, p0, _, col_scales)) =
        build_event_matrices_scaled(&design.x, &all_idx, &design.test_cols)
    else {
        return Err(LangurError::InvalidParam(
            "design matrix is rank-deficient for DGE testing".into(),
        ));
    };
    let p_full = x_full.cols;
    let df = p_full.saturating_sub(p0);
    if df < 1 {
        return Err(LangurError::InvalidParam(
            "no testable columns in design matrix for DGE".into(),
        ));
    }
    let test_scale = col_scales.last().copied().unwrap_or(1.0);
    let min_s = opts.min_samples.clamp(1, n_samp);

    // Pre-screen expressed genes (condition-blind filter matching `edgeR::filterByExpr`)
    let mut is_expressed = vec![false; n_genes];
    let mut base_means = vec![0.0f64; n_genes];
    let mut mean_tpm_a = vec![f64::NAN; n_genes];
    let mut mean_tpm_b = vec![f64::NAN; n_genes];

    for g in 0..n_genes {
        let off = g * n_samp;
        let mut raw_sum = 0.0;
        let mut norm_sum = 0.0;
        let mut n_pass = 0usize;
        for j in 0..n_samp {
            let c = cohort.counts[off + j];
            raw_sum += c;
            let nc = c / cohort.log_offsets[off + j].exp();
            norm_sum += nc;
            if nc >= opts.min_count {
                n_pass += 1;
            }
        }
        base_means[g] = norm_sum / (n_samp as f64);
        is_expressed[g] = raw_sum > 0.0 && raw_sum >= opts.min_total_count && n_pass >= min_s;

        if design.is_two_group {
            let (mut sa, mut ca, mut sb, mut cb) = (0.0, 0usize, 0.0, 0usize);
            for j in 0..n_samp {
                if design.group_a_mask[j] {
                    sa += cohort.tpms[off + j];
                    ca += 1;
                } else if design.group_b_mask[j] {
                    sb += cohort.tpms[off + j];
                    cb += 1;
                }
            }
            if ca > 0 {
                mean_tpm_a[g] = sa / (ca as f64);
            }
            if cb > 0 {
                mean_tpm_b[g] = sb / (cb as f64);
            }
        } else {
            let s_all: f64 = cohort.tpms[off..off + n_samp].iter().sum();
            mean_tpm_a[g] = s_all / (n_samp as f64);
        }
    }

    // Pass 1: Cox-Reid per-gene NB dispersion estimates on expressed genes
    let pass1: Vec<(f64, bool)> = (0..n_genes)
        .into_par_iter()
        .map(|g| {
            if !is_expressed[g] {
                return (f64::NAN, false);
            }
            let off = g * n_samp;
            estimate_raw_nb_theta(
                &cohort.counts[off..off + n_samp],
                &cohort.log_offsets[off..off + n_samp],
                &x_full,
                opts.ridge,
            )
        })
        .collect();

    // Fit uncensored parametric asymptotic NB dispersion trend `phi(mu) = phi_asymp + a1 / mu`
    // across all finite expressed genes (never censoring low-dispersion NB_THETA_MAX boundary genes).
    let mut tr_mu = Vec::new();
    let mut tr_th = Vec::new();
    for g in 0..n_genes {
        if !is_expressed[g] {
            continue;
        }
        let (th, _) = pass1[g];
        if th.is_finite() {
            tr_mu.push(base_means[g].max(1.0));
            tr_th.push(th);
        }
    }
    let nb_trend = fit_nb_asymptotic_trend(&tr_mu, &tr_th);
    let median_nb_disp = if !tr_th.is_empty() {
        let mut v = tr_th;
        (-median_in_place(&mut v)).exp()
    } else {
        nb_trend.phi_asymp
    };

    // Pass 2: Fit nested null & full NB GLMs at trended NB dispersion `phi_trend(base_mean)`
    //         and collect per-gene LRT, exact NB deviance `s_g^2 = D_g / d_eff`, and Wald SE.
    struct Pass2Gene {
        tested: bool,
        log2_fc: f64,
        se: f64,
        nb_disp: f64,
        lrt: f64,
        ql_s2: f64,
        d_eff: usize,
    }

    let d_res_raw = n_samp.saturating_sub(p_full);
    let pass2: Vec<Pass2Gene> = (0..n_genes)
        .into_par_iter()
        .map(|g| {
            if !is_expressed[g] {
                return Pass2Gene {
                    tested: false,
                    log2_fc: f64::NAN,
                    se: f64::NAN,
                    nb_disp: f64::NAN,
                    lrt: f64::NAN,
                    ql_s2: f64::NAN,
                    d_eff: 0,
                };
            }
            let off = g * n_samp;
            let y = &cohort.counts[off..off + n_samp];
            let lo = &cohort.log_offsets[off..off + n_samp];
            let th_use = if opts.shrink_dispersion {
                nb_trend.eval_theta(base_means[g])
            } else if pass1[g].0.is_finite() {
                pass1[g].0.clamp(NB_THETA_MIN, NB_THETA_MAX)
            } else {
                nb_trend.eval_theta(base_means[g])
            };
            let alpha = th_use.exp();
            let phi = 1.0 / alpha;

            let (ll_null, init_full_opt) = if p0 > 0 {
                let fit_null = fit_nb_beta(y, lo, &x_null, alpha, None, opts.ridge, 50, 1e-8);
                let mut init = vec![0.0; p_full];
                init[..p0].copy_from_slice(&fit_null.beta);
                (fit_null.loglik, Some(init))
            } else {
                (nb_loglik(y, lo, &Matrix::zeros(n_samp, 1), &[0.0], alpha), None)
            };

            let mut fit_full = fit_nb_beta(
                y,
                lo,
                &x_full,
                alpha,
                init_full_opt.as_deref(),
                opts.ridge,
                60,
                1e-8,
            );
            if init_full_opt.is_some()
                && (!fit_full.converged || fit_full.loglik < ll_null - 1e-6)
            {
                let cold = fit_nb_beta(y, lo, &x_full, alpha, None, opts.ridge, 60, 1e-8);
                if cold.loglik > fit_full.loglik {
                    fit_full = cold;
                }
            }

            let lrt = (2.0 * (fit_full.loglik - ll_null)).max(0.0);

            // Exact Lun-Smyth zero-boundary effective residual df for NB: only exclude true
            // boundary zeros (`y == 0` with `mu * n_samp < 0.05`, scaling cleanly to large cohorts).
            let mut active_rows = Vec::with_capacity(n_samp);
            let mut has_boundary_zero = false;
            let mu_bound = 0.05 / (n_samp.max(1) as f64);
            for j in 0..n_samp {
                let row_off = j * p_full;
                let mut eta = lo[j];
                for c in 0..p_full {
                    eta += x_full.data[row_off + c] * fit_full.beta[c];
                }
                let mu = eta.clamp(-25.0, 25.0).exp();
                if y[j] <= 1e-6 && mu < mu_bound {
                    has_boundary_zero = true;
                } else {
                    active_rows.push(j);
                }
            }
            let d_eff = if active_rows.len() == n_samp {
                d_res_raw
            } else if active_rows.is_empty() {
                0
            } else {
                let mut x_act = Matrix::zeros(active_rows.len(), p_full);
                for (ai, &j) in active_rows.iter().enumerate() {
                    let src_off = j * p_full;
                    let dst_off = ai * p_full;
                    x_act.data[dst_off..dst_off + p_full]
                        .copy_from_slice(&x_full.data[src_off..src_off + p_full]);
                }
                let r_act = matrix_rank_pivoted_qr(&x_act);
                active_rows.len().saturating_sub(r_act)
            };

            let ql_s2 = if d_eff > 0 {
                let dev = nb_deviance(y, lo, &x_full, &fit_full.beta, alpha);
                dev / (d_eff as f64)
            } else {
                f64::NAN
            };

            let mut log2_fc = f64::NAN;
            let mut se = f64::NAN;
            if df == 1 {
                let t_pos = p_full - 1;
                let sc = if test_scale.is_finite() && test_scale > 0.0 {
                    test_scale
                } else {
                    1.0
                };
                let raw_lfc = (fit_full.beta[t_pos] / sc) * INV_LN2;
                let std_lfc_abs = (fit_full.beta[t_pos] * INV_LN2).abs();
                // Under complete separation (boundary zeros or standardized |LFC| > 8),
                // stabilize reported Log2FC & SE with edgeR::predFC-style offset-scaled prior count
                // (0.125) while keeping the exact unpenalized LRT for Pvalue/FDR!
                let (eff_fit, use_predfc) = if has_boundary_zero || std_lfc_abs > 8.0 {
                    let y_prior: Vec<f64> = y
                        .iter()
                        .zip(lo.iter())
                        .map(|(&yi, &loi)| yi + 0.125 * loi.exp())
                        .collect();
                    (
                        fit_nb_beta(&y_prior, lo, &x_full, alpha, None, opts.ridge, 50, 1e-8),
                        true,
                    )
                } else {
                    (fit_full, false)
                };
                log2_fc = if use_predfc {
                    (eff_fit.beta[t_pos] / sc) * INV_LN2
                } else {
                    raw_lfc
                };
                let mut h_inv = eff_fit.fisher_info.clone();
                for c in 0..p_full {
                    h_inv.add_assign(c, c, if c == 0 { opts.ridge * 0.01 } else { opts.ridge });
                }
                if let Some(l) = cholesky_decompose(&h_inv) {
                    let mut e_vec = vec![0.0; p_full];
                    e_vec[t_pos] = 1.0;
                    let col = cholesky_solve(&l, &e_vec);
                    if col[t_pos].is_finite() && col[t_pos] > 0.0 {
                        se = (col[t_pos].sqrt() / sc) * INV_LN2;
                    }
                }
            }

            Pass2Gene {
                tested: true,
                log2_fc,
                se,
                nb_disp: phi,
                lrt,
                ql_s2,
                d_eff,
            }
        })
        .collect();

    // Pass 2b: Fit Smyth / Lun-Smyth Empirical Bayes Quasi-Likelihood prior `(s0^2(ln_mu), d0)`
    let mut ql_ln_mu = Vec::new();
    let mut ql_s2s = Vec::new();
    let mut ql_dfs: Vec<usize> = Vec::new();
    for g in 0..n_genes {
        let p2 = &pass2[g];
        if p2.tested && p2.d_eff > 0 && p2.ql_s2.is_finite() && p2.ql_s2 > 1e-8 {
            ql_ln_mu.push(base_means[g].max(1.0).ln());
            ql_s2s.push(p2.ql_s2);
            ql_dfs.push(p2.d_eff);
        }
    }
    let ql_prior = fit_ql_dispersion_prior(&ql_ln_mu, &ql_s2s, &ql_dfs);

    // Pass 3: Moderated QL F-test + Benjamini-Hochberg FDR
    let mut results: Vec<DgeResult> = (0..n_genes)
        .into_par_iter()
        .map(|g| {
            let p2 = &pass2[g];
            if !p2.tested {
                return DgeResult {
                    gene: cohort.genes[g].clone(),
                    tested: false,
                    base_mean: base_means[g],
                    mean_tpm_a: mean_tpm_a[g],
                    mean_tpm_b: mean_tpm_b[g],
                    log2_fc: f64::NAN,
                    se: f64::NAN,
                    nb_disp: f64::NAN,
                    ql_disp: f64::NAN,
                    f_stat: f64::NAN,
                    df,
                    pvalue: f64::NAN,
                    fdr: f64::NAN,
                };
            }
            let ln_mu = base_means[g].max(1.0).ln();
            let (ql_tilde, f_stat, se_ql, pvalue) = if opts.shrink_dispersion && ql_prior.n_used >= 20
            {
                let s0_sq = ql_prior.eval_s0_sq(ln_mu);
                let d0 = ql_prior.df_prior;
                let (tilde, df_denom) = if p2.d_eff > 0 && p2.ql_s2.is_finite() {
                    let de = p2.d_eff as f64;
                    let mut d0_cur = d0;
                    if p2.ql_s2 > s0_sq {
                        if let Ok(fdist) = FisherSnedecor::new(de, d0) {
                            let p_var = fdist.sf(p2.ql_s2 / s0_sq.max(1e-12));
                            if p_var < 0.01 {
                                d0_cur = d0 * (p_var / 0.01);
                            }
                        }
                    }
                    let post = ((d0_cur * s0_sq + de * p2.ql_s2) / (d0_cur + de)).max(s0_sq);
                    (post, d0_cur + de)
                } else {
                    (s0_sq, d0)
                };
                let tilde_safe = tilde.max(1e-8);
                let f_val = (p2.lrt / (df as f64)) / tilde_safe;
                let se_adj = if p2.se.is_finite() {
                    p2.se * tilde_safe.sqrt()
                } else {
                    f64::NAN
                };
                let pv = if f_val.is_finite() && df_denom > 0.0 {
                    FisherSnedecor::new(df as f64, df_denom)
                        .map(|dist| dist.sf(f_val.max(0.0)))
                        .unwrap_or(f64::NAN)
                } else {
                    f64::NAN
                };
                (tilde_safe, f_val, se_adj, pv)
            } else {
                let pv = if p2.lrt.is_finite() {
                    ChiSquared::new(df as f64)
                        .map(|dist| dist.sf(p2.lrt.max(0.0)))
                        .unwrap_or(f64::NAN)
                } else {
                    f64::NAN
                };
                (p2.ql_s2, p2.lrt / (df as f64), p2.se, pv)
            };

            DgeResult {
                gene: cohort.genes[g].clone(),
                tested: true,
                base_mean: base_means[g],
                mean_tpm_a: mean_tpm_a[g],
                mean_tpm_b: mean_tpm_b[g],
                log2_fc: p2.log2_fc,
                se: se_ql,
                nb_disp: p2.nb_disp,
                ql_disp: ql_tilde,
                f_stat,
                df,
                pvalue,
                fdr: f64::NAN,
            }
        })
        .collect();

    // Benjamini-Hochberg over all tested genes
    let mut tested_idx = Vec::new();
    let mut tested_pvals = Vec::new();
    for (i, r) in results.iter().enumerate() {
        if r.tested && r.pvalue.is_finite() {
            tested_idx.push(i);
            tested_pvals.push(r.pvalue);
        }
    }
    let adj = bh_fdr(&tested_pvals);
    let mut n_sig = 0usize;
    for (&i, q) in tested_idx.iter().zip(adj) {
        results[i].fdr = q;
        if q.is_finite() && q <= 0.05 {
            n_sig += 1;
        }
    }

    let eb_out = if opts.eb_posterior && df == 1 {
        let effects: Vec<f64> = results.iter().map(|r| r.log2_fc).collect();
        let pvals: Vec<f64> = results.iter().map(|r| r.pvalue).collect();
        let ses: Vec<f64> = results.iter().map(|r| r.se).collect();
        let tested: Vec<bool> = results.iter().map(|r| r.tested).collect();
        let dfs: Vec<usize> = results.iter().map(|r| r.df).collect();
        Some(compute_eb_posteriors_unbounded(
            &effects,
            &pvals,
            &ses,
            &tested,
            &dfs,
            opts.lfc_thresh,
        ))
    } else {
        None
    };

    let summary = DgePriorSummary {
        nb_trend,
        ql_prior,
        median_nb_disp,
        n_tested: tested_idx.len(),
        n_sig,
    };

    Ok((results, summary, eb_out))
}

#[inline]
fn fmt_num(x: f64, digits: usize) -> String {
    if x.is_finite() {
        format!("{x:.digits$}")
    } else {
        "NA".into()
    }
}

#[inline]
fn fmt_pval(x: f64) -> String {
    if !x.is_finite() {
        "NA".into()
    } else if x == 0.0 {
        "0.0".into()
    } else if x < 1e-4 {
        format!("{x:.4e}")
    } else {
        format!("{x:.6}")
    }
}

/// Write differential gene expression results to `<out>.dge.diff.gz`.
pub fn write_dge_diff_gz(
    outfile: &Path,
    results: &[DgeResult],
    is_two_group: bool,
    posteriors: Option<&[EbPosteriorResult]>,
) -> Result<()> {
    write_dge_diff_gz_with_names(outfile, results, is_two_group, posteriors, None)
}

/// Write differential gene expression results to `<out>.dge.diff.gz` with `Gene_Name`
/// resolved from an optional `.lidx` `gene_id -> gene_name` map (falling back to `Gene`).
pub fn write_dge_diff_gz_with_names(
    outfile: &Path,
    results: &[DgeResult],
    is_two_group: bool,
    posteriors: Option<&[EbPosteriorResult]>,
    gene_names: Option<&FxHashMap<String, String>>,
) -> Result<()> {
    let file = File::create(outfile).map_err(|source| LangurError::IoPath {
        path: outfile.to_path_buf(),
        source,
    })?;
    let bw = BufWriter::with_capacity(512 * 1024, file);
    let mut enc = GzEncoder::new(bw, Compression::fast());

    let header: &[u8] = match (is_two_group, posteriors.is_some()) {
        (true, false) => b"Gene\tGene_Name\tBaseMean\tMean_TPM_A\tMean_TPM_B\tLog2FC\tSE\tNB_Disp\tQL_Disp\tF_Stat\tDF\tPvalue\tFDR\n",
        (true, true) => b"Gene\tGene_Name\tBaseMean\tMean_TPM_A\tMean_TPM_B\tLog2FC\tSE\tNB_Disp\tQL_Disp\tF_Stat\tDF\tPvalue\tFDR\tPost_Log2FC\tPost_SD\tLFSR\tSvalue\tProb_LFC\n",
        (false, false) => b"Gene\tGene_Name\tBaseMean\tMean_TPM\tLog2FC\tSE\tNB_Disp\tQL_Disp\tF_Stat\tDF\tPvalue\tFDR\n",
        (false, true) => b"Gene\tGene_Name\tBaseMean\tMean_TPM\tLog2FC\tSE\tNB_Disp\tQL_Disp\tF_Stat\tDF\tPvalue\tFDR\tPost_Log2FC\tPost_SD\tLFSR\tSvalue\tProb_LFC\n",
    };
    enc.write_all(header)?;

    let mut line = String::with_capacity(256);
    for (i, r) in results.iter().enumerate() {
        if !r.tested {
            continue;
        }
        line.clear();
        let gsym = gene_names
            .and_then(|m| m.get(r.gene.as_str()))
            .filter(|s| !s.is_empty() && *s != "_")
            .map(String::as_str)
            .unwrap_or(r.gene.as_str());
        if is_two_group {
            let _ = write!(
                line,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                r.gene,
                gsym,
                fmt_num(r.base_mean, 3),
                fmt_num(r.mean_tpm_a, 4),
                fmt_num(r.mean_tpm_b, 4),
                fmt_num(r.log2_fc, 5),
                fmt_num(r.se, 5),
                fmt_num(r.nb_disp, 5),
                fmt_num(r.ql_disp, 5),
                fmt_num(r.f_stat, 4),
                r.df,
                fmt_pval(r.pvalue),
                fmt_pval(r.fdr),
            );
        } else {
            let _ = write!(
                line,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                r.gene,
                gsym,
                fmt_num(r.base_mean, 3),
                fmt_num(r.mean_tpm_a, 4),
                fmt_num(r.log2_fc, 5),
                fmt_num(r.se, 5),
                fmt_num(r.nb_disp, 5),
                fmt_num(r.ql_disp, 5),
                fmt_num(r.f_stat, 4),
                r.df,
                fmt_pval(r.pvalue),
                fmt_pval(r.fdr),
            );
        }
        if let Some(posts) = posteriors {
            let p = posts[i];
            let _ = write!(
                line,
                "\t{}\t{}\t{}\t{}\t{}",
                fmt_num(p.post_delta_psi, 5),
                fmt_num(p.post_sd, 5),
                fmt_pval(p.lfsr),
                fmt_pval(p.svalue),
                fmt_num(p.prob_dpsi, 5),
            );
        }
        line.push('\n');
        enc.write_all(line.as_bytes())?;
    }
    let mut bw = enc.finish()?;
    bw.flush()?;
    Ok(())
}

/// End-to-end helper: resolve sibling `.gene.tpm(.gz)` files from `design.files`, fit `NB-QLF`,
/// write `<out>.dge.diff.gz`, and return `(results, summary, eb_posteriors)`.
pub fn process_dge_files_glm(
    outfile: &Path,
    design: &DesignSpec,
    opts: &DgeOptions,
) -> Result<DgeFitOutput> {
    process_dge_files_glm_with_names(outfile, design, opts, None)
}

/// Same as `process_dge_files_glm`, resolving `Gene_Name` from an optional `.lidx` map.
pub fn process_dge_files_glm_with_names(
    outfile: &Path,
    design: &DesignSpec,
    opts: &DgeOptions,
    gene_names: Option<&FxHashMap<String, String>>,
) -> Result<DgeFitOutput> {
    let tpm_paths = resolve_gene_tpm_paths(&design.files)?;
    let cohort = read_gene_tpm_cohort(&tpm_paths)?;
    let (results, summary, eb_out) = fit_dge_cohort(&cohort, design, opts)?;
    write_dge_diff_gz_with_names(
        outfile,
        &results,
        design.is_two_group,
        eb_out.as_ref().map(|(p, _)| p.as_slice()),
        gene_names,
    )?;
    Ok((results, summary, eb_out))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::delta::design::build_two_group_design;

    fn write_tpm_gz(path: &Path, rows: &[(&str, f64, f64)]) {
        let f = File::create(path).unwrap();
        let mut enc = GzEncoder::new(BufWriter::new(f), Compression::fast());
        enc.write_all(b"Gene\tTpM\tRead_Counts\n").unwrap();
        for &(g, tpm, cnt) in rows {
            writeln!(enc, "{g}\t{tpm:.4}\t{cnt:.2}").unwrap();
        }
        let mut bw = enc.finish().unwrap();
        bw.flush().unwrap();
    }

    #[test]
    fn test_nb_qlf_dge_recovers_true_de_genes_and_is_invariant_to_isoform_length_switching() {
        let dir = tempfile::tempdir().unwrap();
        // 3 vs 3 cohort with 120 genes:
        // - G000..G004: true 4x upregulated (Log2FC ≈ +2.0) in A vs B
        // - G005..G009: true 4x downregulated (Log2FC ≈ -2.0) in A vs B
        // - G010: ISOFORM-LENGTH-SWITCHING NULL (3x longer isoform in A -> 3x Read_Counts but SAME TpM!)
        //   tximport-exact effective-length offset MUST keep G010 non-significant (Log2FC ≈ 0.0)!
        // - G011..G119: background null genes with realistic NB biological noise
        let mut rng: u64 = 0xDEAD_BEEF_1234_5678;
        let mut next_u = || -> f64 {
            rng = rng
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (((rng >> 11) as f64) + 0.5) / ((1u64 << 53) as f64)
        };
        let mut next_n = || -> f64 {
            let u1 = next_u().max(1e-12);
            let u2 = next_u();
            (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
        };

        let mut fa = Vec::new();
        let mut fb = Vec::new();
        for s in 0..6usize {
            let is_a = s < 3;
            let lib_scale = if s % 2 == 0 { 1.0 } else { 1.6 };
            let mut rows = Vec::new();
            for g in 0..120usize {
                let gname = format!("G{g:03}");
                let base_tpm = 20.0 + ((g % 10) as f64) * 15.0;
                let noise = (0.08 * next_n()).exp();
                let (tpm, len_factor) = if g < 5 {
                    (base_tpm * if is_a { 4.0 } else { 1.0 } * noise, 1.0)
                } else if g < 10 {
                    (base_tpm * if is_a { 0.25 } else { 1.0 } * noise, 1.0)
                } else if g == 10 {
                    // Pure 3x isoform lengthening in A: identical molar TPM, 3x raw Read_Counts!
                    (base_tpm * noise, if is_a { 3.0 } else { 1.0 })
                } else {
                    (base_tpm * noise, 1.0)
                };
                let cnt = (tpm * 4.0 * lib_scale * len_factor).max(1.0);
                rows.push((gname, tpm, cnt));
            }
            let p = dir.path().join(format!("s{s}.gene.tpm.gz"));
            let refs: Vec<(&str, f64, f64)> = rows.iter().map(|(g, t, c)| (g.as_str(), *t, *c)).collect();
            write_tpm_gz(&p, &refs);
            if is_a {
                fa.push(p);
            } else {
                fb.push(p);
            }
        }

        let design = build_two_group_design(fa, fb, "A", "B").unwrap();
        let out_p = dir.path().join("test.dge.diff.gz");
        let opts = DgeOptions {
            eb_posterior: true,
            lfc_thresh: 0.5,
            ..Default::default()
        };
        let (results, summary, eb_opt) = process_dge_files_glm(&out_p, &design, &opts).unwrap();
        assert_eq!(summary.n_tested, 120);
        let (posts, _) = eb_opt.expect("expected EB posteriors");

        // All 10 true DE genes recovered with accurate Log2FC sign & magnitude
        for g in 0..5 {
            assert!(
                results[g].fdr < 0.01 && (results[g].log2_fc - 2.0).abs() < 0.4,
                "missed up gene G{g:03}: {:?}",
                results[g]
            );
            assert!(posts[g].post_delta_psi > 1.2 && posts[g].svalue < 0.01);
        }
        for g in 5..10 {
            assert!(
                results[g].fdr < 0.01 && (results[g].log2_fc + 2.0).abs() < 0.4,
                "missed down gene G{g:03}: {:?}",
                results[g]
            );
            assert!(posts[g].post_delta_psi < -1.2 && posts[g].svalue < 0.01);
        }

        // G010 (3x isoform-length switch at constant TPM) MUST have Log2FC ≈ 0 and FDR > 0.2!
        assert!(
            results[10].log2_fc.abs() < 0.25 && results[10].fdr > 0.20,
            "tximport effective-length offset failed on G010: {:?}",
            results[10]
        );

        // Background null genes must remain well-controlled
        let bg_fps = results[11..].iter().filter(|r| r.fdr <= 0.05).count();
        assert!(bg_fps <= 2, "too many background FPs: {bg_fps}");
        assert!(out_p.is_file());
    }

    #[test]
    fn test_asymptotic_nb_trend_no_high_expr_collapse_and_poscounts_fallback() {
        // 1. Asymptotic dispersion trend: phi(mu) = 0.05 + 1.2 / mu across 5 orders of magnitude
        let mut mus = Vec::new();
        let mut ths = Vec::new();
        for i in 0..400usize {
            let mu = 10.0_f64 * (100_000.0_f64).powf((i as f64) / 399.0);
            let phi = 0.05 + 1.2 / mu;
            mus.push(mu);
            ths.push(-phi.ln());
        }
        let tr = fit_nb_asymptotic_trend(&mus, &ths);
        assert!(
            (tr.phi_asymp - 0.05).abs() < 0.015,
            "phi_asymp drifted: {tr:?}"
        );
        // At mu = 1e6, trend must stay near biological asymptote 0.05 (NOT collapse to 0.001!)
        let phi_hi = tr.eval_phi(1_000_000.0);
        assert!(
            (phi_hi - 0.05).abs() < 0.015,
            "high-expression dispersion collapsed: {phi_hi}"
        );
        // At mu = 15, trend must lift smoothly above phi_asymp
        assert!(tr.eval_phi(15.0) > phi_hi + 0.03);

        // 1b. Flat/narrow expression must NOT suffer IEEE-754 cancellation blowup in a1!
        let flat_mus = vec![500.0; 400];
        let flat_ths = vec![-(0.05_f64.ln()); 400];
        let tr_flat = fit_nb_asymptotic_trend(&flat_mus, &flat_ths);
        assert!(
            tr_flat.a1 < 1e-6 && (tr_flat.phi_asymp - 0.05).abs() < 1e-3,
            "flat trend blew up: {tr_flat:?}"
        );

        // 2. DESeq2 poscounts fallback: 10 samples where EVERY gene has 1 dropout sample (0 all-positive genes!)
        let dir = tempfile::tempdir().unwrap();
        let mut paths = Vec::new();
        let true_sf = [0.5, 1.0, 2.0, 0.8, 1.5, 0.5, 1.0, 2.0, 0.8, 1.5];
        for (j, &sf) in true_sf.iter().enumerate() {
            let mut rows = Vec::new();
            for g in 0..50usize {
                let gname = format!("G{g:03}");
                if g % 10 == j {
                    rows.push((gname, 0.0, 0.0));
                } else {
                    let base = 50.0 + (g as f64) * 2.0;
                    rows.push((gname, base, base * 4.0 * sf));
                }
            }
            let p = dir.path().join(format!("s{j}.gene.tpm.gz"));
            let refs: Vec<(&str, f64, f64)> =
                rows.iter().map(|(g, t, c)| (g.as_str(), *t, *c)).collect();
            write_tpm_gz(&p, &refs);
            paths.push(p);
        }
        let cohort = read_gene_tpm_cohort(&paths).unwrap();
        // Size factor ratios must match true_sf ratios within 2% despite 0 all-positive genes!
        let r02 = cohort.size_factors[2] / cohort.size_factors[0];
        assert!(
            (r02 - 4.0).abs() < 0.08,
            "poscounts size-factor ratio failed: got {r02} (expected 4.0), sfs={:?}",
            cohort.size_factors
        );
    }
}
