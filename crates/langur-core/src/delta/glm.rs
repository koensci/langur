//! 3-pass `rayon`-parallel Cox-Reid Empirical Bayes Beta-Binomial GLM engine,
//! finite-sample F(df, d_res + d_0) LRT, covariate-adjusted marginal Psi_A/Psi_B/DeltaPsi,
//! Benjamini-Hochberg FDR, and parallel RFC 1952 `.diff.gz` writer.

use crate::delta::cohort::{read_psi_cohort, CohortReadOptions, GlmEventData};
use crate::delta::design::{
    build_event_matrices_detailed, build_event_matrices_scaled, DesignSpec,
};
use crate::delta::dge::DgeResult;
use crate::delta::eb_posterior::{compute_eb_posteriors, EbPosteriorResult};
use crate::delta::gene_summary::{compute_gene_summaries, write_gene_summary_gz_full};
use crate::delta::math::{
    bb_loglik, bb_saturated_loglik, bh_fdr, cholesky_decompose, cholesky_solve,
    estimate_raw_theta, fit_bb_beta, fit_binomial_beta, fit_depth_dispersion_trend_from_phi,
    fit_eb_dispersion_prior, fit_ql_dispersion_prior, logistic, matrix_rank_pivoted_qr,
    DispersionTrendPrior, Matrix, QlDispersionPrior, THETA_MAX, THETA_MIN,
};
use crate::error::{Result, LangurError};
use flate2::write::GzEncoder;
use flate2::Compression;
use rayon::prelude::*;
use statrs::distribution::{ChiSquared, ContinuousCDF, FisherSnedecor};
use std::fmt::Write as FmtWrite;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

#[derive(Clone, Debug)]
pub struct GlmOptions {
    pub cohort: CohortReadOptions,
    /// Enable genome-wide Empirical Bayes dispersion shrinkage (default `true`).
    pub shrink_dispersion: bool,
    /// Stratify Empirical Bayes dispersion prior into Spliced vs. Tandem UTR (`TS`/`TE`) strata
    /// and apply per-event-type BH adjustment (pooling sparse `< 20`-event classes within canonical
    /// or UTR strata; default `true`).
    pub stratify_eb: bool,
    /// If `Some(phi)` with `0 < phi < 1`, use fixed Beta-Binomial overdispersion `phi` (ChiSquared LRT).
    pub fixed_phi: Option<f64>,
    /// Light ridge penalty on non-intercept coefficients for complete separation stability (default `1e-4`).
    pub ridge: f64,
    /// Enable opt-in Empirical Bayes effect-size posterior mode (`Post_DeltaPsi`, `Post_SD`, `LFSR`, `Svalue`, `Prob_Dpsi`).
    pub eb_posterior: bool,
    /// Effect-size threshold `delta` (`> 0`, and `< 1` for 2-group contrasts) for posterior `P(|DeltaPsi| >= delta | data)` (default `0.10`).
    pub delta_thresh: f64,
    /// Write companion gene-level Simes differential splicing summary (`<out>.gene.diff.gz`).
    pub gene_summary: bool,
}

impl Default for GlmOptions {
    fn default() -> Self {
        Self {
            cohort: CohortReadOptions::default(),
            shrink_dispersion: true,
            stratify_eb: true,
            fixed_phi: None,
            ridge: 1e-4,
            eb_posterior: false,
            delta_thresh: 0.10,
            gene_summary: false,
        }
    }
}

/// Fitted Beta-Binomial GLM result for a single splicing event.
#[derive(Clone, Debug)]
pub struct GlmResult {
    pub tested: bool,
    pub psi_a: f64,
    pub psi_b: f64,
    pub delta_psi: f64,
    pub log_odds: f64,
    pub se: f64,
    pub dispersion: f64,
    pub lrt: f64,
    pub df: usize,
    pub pvalue: f64,
}

impl GlmResult {
    pub const fn empty() -> Self {
        Self {
            tested: false,
            psi_a: f64::NAN,
            psi_b: f64::NAN,
            delta_psi: f64::NAN,
            log_odds: f64::NAN,
            se: f64::NAN,
            dispersion: f64::NAN,
            lrt: f64::NAN,
            df: 0,
            pvalue: f64::NAN,
        }
    }
}

/// Summary of one Empirical Bayes dispersion prior stratum.
#[derive(Copy, Clone, Debug)]
pub struct EbStratumPrior {
    pub prior_mu: f64,
    pub prior_var: f64,
    pub n_prior_events: usize,
    pub df_prior: f64,
}

/// Summary of the fitted Empirical Bayes dispersion prior (primary/spliced + optional `TS`/`TE` UTR stratum).
#[derive(Copy, Clone, Debug)]
pub struct EbPriorSummary {
    pub prior_mu: f64,
    pub prior_var: f64,
    pub n_prior_events: usize,
    pub df_prior: f64,
    /// Separate Tandem UTR (`TS`/`TE`) EB prior when `stratify_eb` is enabled and `>= 20` interior UTR events exist.
    pub utr_prior: Option<EbStratumPrior>,
}

/// Returns `true` iff an event is polymorphic (non-constitutive) and carries statistical
/// information about Beta-Binomial overdispersion `phi`.
///
/// Constitutive/boundary events (`Psi = 0.0` or `1.0` across all samples) have a flat
/// Beta-Binomial log-likelihood in `M`, causing Cox-Reid `-0.5 * logdet(X'WX)` to create
/// an artificial interior peak near `phi ~ 0.64` that collapses the genome-wide EB prior.
#[inline]
pub fn is_polymorphic_event(ev: &GlmEventData) -> bool {
    let mut sum_k = 0.0f64;
    let mut sum_r = 0.0f64;
    let mut sum_n = 0.0f64;
    let mut min_psi = f64::INFINITY;
    let mut max_psi = f64::NEG_INFINITY;
    for (&p, &n) in ev.psi.iter().zip(ev.eff_reads.iter()) {
        if !p.is_finite() || !n.is_finite() || n <= 0.0 {
            continue;
        }
        let kj = p * n;
        sum_k += kj;
        sum_r += n - kj;
        sum_n += n;
        if p < min_psi {
            min_psi = p;
        }
        if p > max_psi {
            max_psi = p;
        }
    }
    if sum_n <= 0.0 || sum_k < 1.0 || sum_r < 1.0 {
        return false;
    }
    let pooled_psi = sum_k / sum_n;
    if pooled_psi <= 0.01 || pooled_psi >= 0.99 {
        return false;
    }
    (max_psi - min_psi) >= 1e-4
}

#[inline]
fn is_utr_event(ev: &GlmEventData) -> bool {
    matches!(ev.etype.as_str(), "TS" | "TE")
}

/// Compute Benjamini-Hochberg FDR using condition-blind independent filtering of
/// non-polymorphic (constitutive) nodes (`is_poly[i] == false` receives `FDR = 1.0`)
/// and, when `stratify_class` is `true`, generic per-event-type BH families keyed by
/// `ev.etype` (e.g. `CE`, `AA`, `AD`, `RI`, `AF`, `AL`, `BS`, `TS`, `TE`, `APA`), pooling
/// sparse event classes (`< 20` polymorphic events) into a shared canonical or UTR fallback
/// family so tiny classes never lose multiplicity control while keeping `TS`/`TE` strictly
/// isolated from canonical events.
///
/// Because `is_polymorphic_event` depends solely on pooled read-weighted PSI and
/// sample-label-blind range across all samples, excluding constitutive nodes from the
/// BH denominator is mathematically independent of group labels under the null
/// (Bourgon et al., PNAS 2010), and per-event-type BH controls within-class FDR and
/// asymptotic mFDR without diluting high-signal event classes.
fn compute_filtered_bh(
    events: &[GlmEventData],
    results: &[GlmResult],
    is_poly: &[bool],
    stratify_class: bool,
) -> Vec<f64> {
    let nev = events.len();
    let mut fdr = vec![1.0f64; nev];
    if stratify_class {
        let mut groups: std::collections::BTreeMap<&str, Vec<usize>> =
            std::collections::BTreeMap::new();
        for i in 0..nev {
            if !results[i].tested || !results[i].pvalue.is_finite() {
                fdr[i] = f64::NAN;
                continue;
            }
            if !is_poly[i] {
                fdr[i] = 1.0;
                continue;
            }
            groups.entry(events[i].etype.as_str()).or_default().push(i);
        }
        let mut small_canon: Vec<usize> = Vec::new();
        let mut small_utr: Vec<usize> = Vec::new();
        let mut big_groups: Vec<Vec<usize>> = Vec::new();
        for (etype, idxs) in groups {
            if idxs.len() >= 20 {
                big_groups.push(idxs);
            } else if matches!(etype, "TS" | "TE") {
                small_utr.extend_from_slice(&idxs);
            } else {
                small_canon.extend_from_slice(&idxs);
            }
        }
        for group in big_groups.iter().chain([&small_canon, &small_utr]) {
            if group.is_empty() {
                continue;
            }
            let pvals: Vec<f64> = group.iter().map(|&i| results[i].pvalue).collect();
            let adj = bh_fdr(&pvals);
            for (&i, a) in group.iter().zip(adj) {
                fdr[i] = a;
            }
        }
    } else {
        let mut all_idx = Vec::new();
        for i in 0..nev {
            if !results[i].tested || !results[i].pvalue.is_finite() {
                fdr[i] = f64::NAN;
                continue;
            }
            if !is_poly[i] {
                fdr[i] = 1.0;
                continue;
            }
            all_idx.push(i);
        }
        if !all_idx.is_empty() {
            let pvals: Vec<f64> = all_idx.iter().map(|&i| results[i].pvalue).collect();
            let adj = bh_fdr(&pvals);
            for (&i, a) in all_idx.iter().zip(adj) {
                fdr[i] = a;
            }
        }
    }
    fdr
}

/// Returns `true` iff original nuisance column `nuis_orig_col` is an interaction term
/// involving the tested contrast column `test_orig_col` (e.g. `batch:B2:condition:KD` when
/// testing `condition:KD`), so marginal `Psi_A`/`Psi_B` never leak group-A interaction effects
/// into group B.
///
/// Uses exact `(var_idx, subcol_idx)` factor provenance recorded in `DesignSpec::col_factors`
/// whenever available (immune to lexical collisions and multi-byte UTF-8 names), falling back
/// to UTF-8-safe `match_indices` only for manually constructed `DesignSpec`s.
#[inline]
fn is_interaction_with_tested_col(
    design: &DesignSpec,
    nuis_orig_col: usize,
    test_orig_col: usize,
) -> bool {
    if !design.col_factors.is_empty() {
        let Some(tfacs) = design.col_factors.get(test_orig_col) else {
            return false;
        };
        let Some(nfacs) = design.col_factors.get(nuis_orig_col) else {
            return false;
        };
        if tfacs.is_empty() || nfacs.len() <= tfacs.len() {
            return false;
        }
        return tfacs.iter().all(|f| nfacs.contains(f));
    }
    let Some(tname) = design.col_names.get(test_orig_col) else {
        return false;
    };
    let Some(nname) = design.col_names.get(nuis_orig_col) else {
        return false;
    };
    if tname.is_empty() || nname.len() <= tname.len() {
        return false;
    }
    let bytes = nname.as_bytes();
    let tlen = tname.len();
    for (abs, _) in nname.match_indices(tname.as_str()) {
        let left_ok = abs == 0 || bytes[abs - 1] == b':';
        let right_idx = abs + tlen;
        let right_ok = right_idx == bytes.len() || bytes[right_idx] == b':';
        if left_ok && right_ok {
            return true;
        }
    }
    false
}

#[allow(clippy::too_many_arguments)]
fn test_single_event_with_matrices(
    ev: &GlmEventData,
    design: &DesignSpec,
    x_full: &Matrix,
    x_null: &Matrix,
    p0: usize,
    keep_nuis: &[usize],
    keep_test: &[usize],
    col_zeros: &[f64],
    test_scale: f64,
    theta_use: f64,
    df_denom: f64,
    ridge: f64,
) -> (GlmResult, f64, usize) {
    let p_full = x_full.cols;
    let df = p_full.saturating_sub(p0);
    if df < 1 {
        return (GlmResult::empty(), f64::NAN, 0);
    }

    let m = ev.valid_idx.len();
    let n = &ev.eff_reads;
    let mut k = Vec::with_capacity(m);
    let mut r = Vec::with_capacity(m);
    for j in 0..m {
        let kj = ev.psi[j] * n[j];
        k.push(kj);
        r.push(n[j] - kj);
    }

    let m_prec = theta_use.exp();
    let phi = 1.0 / (1.0 + m_prec);

    // Fit nested null model FIRST from a clean cold start (never warm-start null from
    // fit_full.beta[..p0], which under quasi-separation can land in a clamped mu dead zone
    // and trap fit_null at a suboptimal log-likelihood, severely inflating LRT).
    let (ll_null, init_full_opt) = if p0 > 0 {
        let fit_null = fit_bb_beta(&k, &r, n, x_null, m_prec, None, ridge, 60, 1e-8);
        let init_ok = fit_null.beta.iter().all(|v| v.is_finite() && v.abs() < 10.0);
        let init_full = if init_ok {
            let mut b0 = vec![0.0; p_full];
            b0[..p0].copy_from_slice(&fit_null.beta);
            Some(b0)
        } else {
            None
        };
        (fit_null.loglik, init_full)
    } else {
        (
            bb_loglik(&k, &r, n, &Matrix::zeros(m, 1), &[0.0], m_prec),
            None,
        )
    };

    // Full model fit at the same precision M, warm-started from the feasible nested
    // null solution `[beta_null, 0, ...]` (falling back to cold start if needed).
    let mut fit_full = fit_bb_beta(
        &k,
        &r,
        n,
        x_full,
        m_prec,
        init_full_opt.as_deref(),
        ridge,
        60,
        1e-8,
    );
    if init_full_opt.is_some() && (!fit_full.converged || fit_full.loglik < ll_null - 1e-6) {
        let fit_cold = fit_bb_beta(&k, &r, n, x_full, m_prec, None, ridge, 60, 1e-8);
        if fit_cold.loglik > fit_full.loglik {
            fit_full = fit_cold;
        }
    }

    let lrt = (2.0 * (fit_full.loglik - ll_null)).max(0.0);
    let d_res_raw = m.saturating_sub(p_full);
    // Exact Lun & Smyth (2017) zero-boundary effective residual df:
    // `d_eff = n_active - rank(X_active)`, where boundary observations (`k_j == 0` with
    // `n_j * mu_j < 0.5`, or symmetrically `r_j == 0` with `n_j * (1 - mu_j) < 0.5`)
    // contribute zero deviance and an all-boundary replicate group (e.g. cryptic exons)
    // absorbs its own group parameter rather than over-subtracting 1 df from active groups.
    let mut active_rows: Vec<usize> = Vec::with_capacity(m);
    for j in 0..m {
        let row_off = j * p_full;
        let mut eta = 0.0;
        for c in 0..p_full {
            eta += x_full.data[row_off + c] * fit_full.beta[c];
        }
        let mu = logistic(eta);
        let is_zero_bnd =
            (k[j] < 0.5 && n[j] * mu < 0.5) || (r[j] < 0.5 && n[j] * (1.0 - mu) < 0.5);
        if !is_zero_bnd {
            active_rows.push(j);
        }
    }
    let d_eff = if active_rows.len() == m {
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
        let rank_active = matrix_rank_pivoted_qr(&x_act);
        active_rows.len().saturating_sub(rank_active)
    };
    let ql_s2 = if d_eff > 0 {
        let ll_sat = bb_saturated_loglik(&k, &r, n, m_prec);
        let dev = (2.0 * (ll_sat - fit_full.loglik)).max(0.0);
        dev / (d_eff as f64)
    } else {
        f64::NAN
    };

    let pvalue = if !lrt.is_finite() {
        f64::NAN
    } else if df_denom.is_finite() && df_denom > 0.0 {
        FisherSnedecor::new(df as f64, df_denom)
            .map(|dist| dist.sf(lrt / (df as f64)))
            .unwrap_or(f64::NAN)
    } else {
        ChiSquared::new(df as f64)
            .map(|dist| dist.sf(lrt))
            .unwrap_or(f64::NAN)
    };

    // Extract Wald log-odds ratio & SE for 1-df tests (unscaled back to original covariate units)
    let scale = if test_scale.is_finite() && test_scale > 0.0 {
        test_scale
    } else {
        1.0
    };
    let mut log_odds = f64::NAN;
    let mut se = f64::NAN;
    if df == 1 {
        let t_pos = p_full - 1;
        log_odds = fit_full.beta[t_pos] / scale;
        let mut h_inv = fit_full.fisher_info.clone();
        for c in 0..p_full {
            h_inv.add_assign(c, c, if c == 0 { ridge * 0.01 } else { ridge });
        }
        let chol_opt = if let Some(l) = cholesky_decompose(&h_inv) {
            Some(l)
        } else {
            let mut h_reg = h_inv.clone();
            let mut bump = 1e-6;
            let mut found = None;
            for _ in 0..10 {
                for c in 0..p_full {
                    h_reg.set(c, c, h_inv.get(c, c) + bump);
                }
                if let Some(l) = cholesky_decompose(&h_reg) {
                    found = Some(l);
                    break;
                }
                bump *= 10.0;
            }
            found
        };
        if let Some(l) = chol_opt {
            let mut e_vec = vec![0.0; p_full];
            e_vec[t_pos] = 1.0;
            let v_col = cholesky_solve(&l, &e_vec);
            let v_diag = v_col[t_pos];
            if v_diag >= 0.0 && v_diag.is_finite() {
                se = v_diag.sqrt() / scale;
            }
        }
        if !se.is_finite() {
            let h_diag = h_inv.get(t_pos, t_pos).max(ridge);
            se = (1.0 / h_diag.sqrt()) / scale;
        }
    }

    // Covariate-adjusted marginal Psi_A, Psi_B, and DeltaPsi (identical sign to log_odds!)
    let mut psi_a = f64::NAN;
    let mut psi_b = f64::NAN;
    let mut delta_psi = f64::NAN;

    if design.is_two_group && df == 1 {
        let t_pos = p_full - 1;
        let test_orig_col = keep_test.last().copied();
        let skip_nuis: Vec<bool> = (0..p0)
            .map(|c| {
                test_orig_col.is_some_and(|tc| {
                    keep_nuis
                        .get(c)
                        .copied()
                        .is_some_and(|nc| is_interaction_with_tested_col(design, nc, tc))
                })
            })
            .collect();
        let mut sum_mu_a = 0.0;
        let mut sum_mu_b = 0.0;
        let mut n_ab = 0usize;
        for (j, &s_orig) in ev.valid_idx.iter().enumerate() {
            if !design.group_a_mask[s_orig] && !design.group_b_mask[s_orig] {
                continue;
            }
            let mut eta_base = 0.0;
            for (c, &beta_c) in fit_full.beta.iter().enumerate().take(p0) {
                if skip_nuis[c] {
                    // Evaluate interaction column at raw x = 0.0 (which equals `-mean / sd`
                    // when `condition_non_intercept_col` centered a continuous×categorical product)
                    let z0 = col_zeros.get(c).copied().unwrap_or(0.0);
                    eta_base += z0 * beta_c;
                } else {
                    eta_base += x_full.get(j, c) * beta_c;
                }
            }
            sum_mu_b += logistic(eta_base);
            sum_mu_a += logistic(eta_base + fit_full.beta[t_pos]);
            n_ab += 1;
        }
        if n_ab > 0 {
            psi_a = sum_mu_a / (n_ab as f64);
            psi_b = sum_mu_b / (n_ab as f64);
            delta_psi = psi_a - psi_b;
        }
    } else {
        let sk: f64 = k.iter().sum();
        let sn: f64 = n.iter().sum();
        psi_a = if sn > 0.0 { sk / sn } else { f64::NAN };
        if design.is_continuous_test && df == 1 && log_odds.is_finite() {
            // Average marginal effect d(Psi)/dx = mean_j(mu_j * (1 - mu_j) * beta_orig)
            let mut sum_slope = 0.0;
            for j in 0..m {
                let mut eta = 0.0;
                for (c, &beta_c) in fit_full.beta.iter().enumerate().take(p_full) {
                    eta += x_full.get(j, c) * beta_c;
                }
                let mu = logistic(eta);
                sum_slope += mu * (1.0 - mu) * log_odds;
            }
            delta_psi = sum_slope / (m as f64);
        }
    }

    (
        GlmResult {
            tested: true,
            psi_a,
            psi_b,
            delta_psi,
            log_odds,
            se,
            dispersion: phi,
            lrt,
            df,
            pvalue,
        },
        ql_s2,
        d_eff,
    )
}

fn test_single_event(
    ev: &GlmEventData,
    design: &DesignSpec,
    theta_use: f64,
    df_denom: f64,
    ridge: f64,
) -> GlmResult {
    let Some(em) = build_event_matrices_detailed(&design.x, &ev.valid_idx, &design.test_cols) else {
        return GlmResult::empty();
    };
    let test_scale = em.col_scales.last().copied().unwrap_or(1.0);
    test_single_event_with_matrices(
        ev,
        design,
        &em.x_full,
        &em.x_null,
        em.p0,
        &em.keep_nuis,
        &em.keep_test,
        &em.col_zeros,
        test_scale,
        theta_use,
        df_denom,
        ridge,
    )
    .0
}

/// Run the full 3-pass Cox-Reid Empirical Bayes Beta-Binomial GLM across all cohort events in parallel.
pub fn fit_glm_cohort(
    events: &[GlmEventData],
    design: &DesignSpec,
    opts: &GlmOptions,
) -> (Vec<GlmResult>, Vec<f64>, EbPriorSummary) {
    let nev = events.len();
    if nev == 0 {
        return (
            Vec::new(),
            Vec::new(),
            EbPriorSummary {
                prior_mu: f64::NAN,
                prior_var: f64::NAN,
                n_prior_events: 0,
                df_prior: 0.0,
                utr_prior: None,
            },
        );
    }

    // Fixed user-specified dispersion mode (ChiSquared LRT)
    if let Some(phi) = opts.fixed_phi {
        if phi > 0.0 && phi < 1.0 {
            let th_fixed = ((1.0 - phi) / phi).ln().clamp(THETA_MIN, THETA_MAX);
            let results: Vec<GlmResult> = events
                .par_iter()
                .map(|ev| test_single_event(ev, design, th_fixed, f64::INFINITY, opts.ridge))
                .collect();
            let is_poly: Vec<bool> = events.iter().map(is_polymorphic_event).collect();
            let fdr = compute_filtered_bh(events, &results, &is_poly, opts.stratify_eb);
            return (
                results,
                fdr,
                EbPriorSummary {
                    prior_mu: th_fixed,
                    prior_var: 0.0,
                    n_prior_events: 0,
                    df_prior: 0.0,
                    utr_prior: None,
                },
            );
        }
    }

    // Check whether any event has residual degrees of freedom (m > p)
    let has_replicates = events.iter().any(|ev| {
        build_event_matrices_scaled(&design.x, &ev.valid_idx, &design.test_cols)
            .is_some_and(|(xf, _, _, _, _)| ev.valid_idx.len() > xf.cols)
    });

    if !has_replicates {
        eprintln!(
            "warning: no residual degrees of freedom (unreplicated design); using default dispersion phi = 0.01"
        );
        let th_def = (99.0f64).ln();
        let results: Vec<GlmResult> = events
            .par_iter()
            .map(|ev| test_single_event(ev, design, th_def, f64::INFINITY, opts.ridge))
            .collect();
        let is_poly: Vec<bool> = events.iter().map(is_polymorphic_event).collect();
        let fdr = compute_filtered_bh(events, &results, &is_poly, opts.stratify_eb);
        return (
            results,
            fdr,
            EbPriorSummary {
                prior_mu: th_def,
                prior_var: 0.0,
                n_prior_events: 0,
                df_prior: 0.0,
                utr_prior: None,
            },
        );
    }

    // Unshrunk Cox-Reid mode (`--no-shrink`): keep exact per-event raw Cox-Reid APL estimates.
    if !opts.shrink_dispersion {
        let raw_est: Vec<(f64, bool, f64, usize, bool)> = events
            .par_iter()
            .map(|ev| {
                let poly = is_polymorphic_event(ev);
                if !poly {
                    return (f64::NAN, false, f64::NAN, 0, false);
                }
                let Some((x_full, _, _, _, _)) =
                    build_event_matrices_scaled(&design.x, &ev.valid_idx, &design.test_cols)
                else {
                    return (f64::NAN, false, f64::NAN, 0, true);
                };
                let m = ev.valid_idx.len();
                if m <= x_full.cols {
                    return (f64::NAN, false, f64::NAN, 0, true);
                }
                let d_res = m - x_full.cols;
                let n = &ev.eff_reads;
                let mut k = Vec::with_capacity(m);
                let mut r = Vec::with_capacity(m);
                for j in 0..m {
                    let kj = ev.psi[j] * n[j];
                    k.push(kj);
                    r.push(n[j] - kj);
                }
                let (th, intr, sv) = estimate_raw_theta(&k, &r, n, &x_full, opts.ridge);
                (th, intr, sv, d_res, true)
            })
            .collect();

        let raw_thetas: Vec<f64> = raw_est.iter().map(|x| x.0).collect();
        let is_interior: Vec<bool> = raw_est.iter().map(|x| x.1).collect();
        let samp_vars: Vec<f64> = raw_est.iter().map(|x| x.2).collect();
        let res_dfs: Vec<usize> = raw_est.iter().map(|x| x.3).collect();
        let is_poly: Vec<bool> = raw_est.iter().map(|x| x.4).collect();

        let mk_stratum = |(mu, var, n_ev): (f64, f64, usize)| -> EbStratumPrior {
            EbStratumPrior {
                prior_mu: mu,
                prior_var: var,
                n_prior_events: n_ev,
                df_prior: 0.0,
            }
        };
        let combined = mk_stratum(fit_eb_dispersion_prior(
            &raw_thetas,
            &is_interior,
            &samp_vars,
            &res_dfs,
        ));
        let results: Vec<GlmResult> = events
            .par_iter()
            .enumerate()
            .map(|(i, ev)| {
                let Some(em) =
                    build_event_matrices_detailed(&design.x, &ev.valid_idx, &design.test_cols)
                else {
                    return GlmResult::empty();
                };
                let m = ev.valid_idx.len();
                let d_res = m.saturating_sub(em.x_full.cols);
                let th_use = if is_poly[i] && d_res > 0 && raw_thetas[i].is_finite() {
                    raw_thetas[i]
                } else {
                    combined.prior_mu
                };
                let df_denom = if d_res > 0 {
                    d_res as f64
                } else {
                    f64::INFINITY
                };
                let test_scale = em.col_scales.last().copied().unwrap_or(1.0);
                test_single_event_with_matrices(
                    ev,
                    design,
                    &em.x_full,
                    &em.x_null,
                    em.p0,
                    &em.keep_nuis,
                    &em.keep_test,
                    &em.col_zeros,
                    test_scale,
                    th_use,
                    df_denom,
                    opts.ridge,
                )
                .0
            })
            .collect();
        let fdr = compute_filtered_bh(events, &results, &is_poly, opts.stratify_eb);
        return (
            results,
            fdr,
            EbPriorSummary {
                prior_mu: combined.prior_mu,
                prior_var: combined.prior_var,
                n_prior_events: combined.n_prior_events,
                df_prior: 0.0,
                utr_prior: None,
            },
        );
    }

    // Default mode: Depth-Trended Beta-Binomial Quasi-Likelihood F-Test (BB-QLF),
    // the exact Beta-Binomial analogue of `edgeR::glmQLFTest` (Lund et al. 2012;
    // Lun, Chen & Smyth 2016; Phipson et al. 2016).
    //
    // Pass 1: Parallel within-design Binomial MOM depth trend `theta_trend(ln(mean_n))`.
    let pass1: Vec<(bool, f64, f64)> = events
        .par_iter()
        .map(|ev| {
            let poly = is_polymorphic_event(ev);
            let m = ev.valid_idx.len();
            let mean_n = if m > 0 {
                ev.eff_reads.iter().sum::<f64>() / (m as f64)
            } else {
                1.0
            };
            let ln_n = mean_n.max(1.0).ln();
            if !poly || mean_n <= 2.0 {
                return (poly, ln_n, f64::NAN);
            }
            let Some((x_full, _, _, _, _)) =
                build_event_matrices_scaled(&design.x, &ev.valid_idx, &design.test_cols)
            else {
                return (true, ln_n, f64::NAN);
            };
            if m <= x_full.cols {
                return (true, ln_n, f64::NAN);
            }
            let p_full = x_full.cols;
            let n = &ev.eff_reads;
            let mut k = Vec::with_capacity(m);
            let mut r = Vec::with_capacity(m);
            for j in 0..m {
                let kj = ev.psi[j] * n[j];
                k.push(kj);
                r.push(n[j] - kj);
            }
            let mus = fit_binomial_beta(&k, &r, n, &x_full, opts.ridge);
            let mut active_rows: Vec<usize> = Vec::with_capacity(m);
            let mut chi2_bin = 0.0;
            for j in 0..m {
                let mu = mus[j];
                let is_zero_bnd =
                    (k[j] < 0.5 && n[j] * mu < 0.5) || (r[j] < 0.5 && n[j] * (1.0 - mu) < 0.5);
                if !is_zero_bnd {
                    active_rows.push(j);
                    let var_j = (n[j] * mu * (1.0 - mu)).max(1e-12);
                    let diff = k[j] - n[j] * mu;
                    chi2_bin += (diff * diff) / var_j;
                }
            }
            let d_eff = if active_rows.len() == m {
                m - p_full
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
                let rank_active = matrix_rank_pivoted_qr(&x_act);
                active_rows.len().saturating_sub(rank_active)
            };
            if d_eff == 0 {
                return (true, ln_n, f64::NAN);
            }
            let mean_n_act = if active_rows.len() == m {
                mean_n
            } else {
                active_rows.iter().map(|&j| n[j]).sum::<f64>() / (active_rows.len() as f64)
            };
            if mean_n_act <= 2.0 {
                return (true, ln_n, f64::NAN);
            }
            let s2_bin = chi2_bin / (d_eff as f64);
            // Left-unclamped MOM overdispersion (`E[phi_mom] == phi` on the lower tail): avoids
            // both left-truncation inflation (`s2_bin > 1.05`) and finite-df median zero-collapse
            // when aggregated per depth bin via a 5% winsorized mean, while capping extreme upper
            // Pearson-chi2 explosions (e.g. `mu = MU_EPS` under quasi-separation) at `5.0`.
            let phi_mom = ((s2_bin - 1.0) / (mean_n_act - 1.0)).min(5.0);
            (true, ln_n, phi_mom)
        })
        .collect();

    let is_poly: Vec<bool> = pass1.iter().map(|x| x.0).collect();
    let ln_ns: Vec<f64> = pass1.iter().map(|x| x.1).collect();
    let mom_phis: Vec<f64> = pass1.iter().map(|x| x.2).collect();

    let combined_trend = fit_depth_dispersion_trend_from_phi(&ln_ns, &mom_phis);
    let (spliced_trend, utr_trend_opt): (DispersionTrendPrior, Option<DispersionTrendPrior>) =
        if opts.stratify_eb {
            let (mut sp_x, mut sp_y) = (Vec::new(), Vec::new());
            let (mut u_x, mut u_y) = (Vec::new(), Vec::new());
            for (i, ev) in events.iter().enumerate() {
                if !is_poly[i] || !mom_phis[i].is_finite() {
                    continue;
                }
                if is_utr_event(ev) {
                    u_x.push(ln_ns[i]);
                    u_y.push(mom_phis[i]);
                } else {
                    sp_x.push(ln_ns[i]);
                    sp_y.push(mom_phis[i]);
                }
            }
            let sp = if sp_y.len() >= 20 {
                fit_depth_dispersion_trend_from_phi(&sp_x, &sp_y)
            } else {
                combined_trend
            };
            let utr = if u_y.len() >= 20 {
                Some(fit_depth_dispersion_trend_from_phi(&u_x, &u_y))
            } else {
                None
            };
            (sp, utr)
        } else {
            (combined_trend, None)
        };

    // Pass 2: Parallel nested null & full Beta-Binomial GLM fits at `theta_trend(ln_n)`,
    // collecting exact Beta-Binomial LRT and residual deviance `s2 = D_g / d_res`.
    let pass2: Vec<(GlmResult, f64, usize)> = events
        .par_iter()
        .enumerate()
        .map(|(i, ev)| {
            let Some(em) =
                build_event_matrices_detailed(&design.x, &ev.valid_idx, &design.test_cols)
            else {
                return (GlmResult::empty(), f64::NAN, 0);
            };
            let trend = if is_utr_event(ev) {
                utr_trend_opt.unwrap_or(spliced_trend)
            } else {
                spliced_trend
            };
            let th_use = trend.eval_theta(ln_ns[i]);
            let test_scale = em.col_scales.last().copied().unwrap_or(1.0);
            let (res, s2, d_eff) = test_single_event_with_matrices(
                ev,
                design,
                &em.x_full,
                &em.x_null,
                em.p0,
                &em.keep_nuis,
                &em.keep_test,
                &em.col_zeros,
                test_scale,
                th_use,
                f64::INFINITY,
                opts.ridge,
            );
            (res, s2, d_eff)
        })
        .collect();

    // Pass 3: Fit Smyth Empirical Bayes QL prior `(s0^2(ln_n), d0)` per stratum and apply
    // Phipson-Smyth upper-tail outlier-protected Quasi-Likelihood F-tests.
    let all_s2: Vec<f64> = pass2
        .iter()
        .enumerate()
        .map(|(i, x)| if is_poly[i] { x.1 } else { f64::NAN })
        .collect();
    let all_dfs: Vec<usize> = pass2.iter().map(|x| x.2).collect();

    let combined_ql = fit_ql_dispersion_prior(&ln_ns, &all_s2, &all_dfs);
    let (spliced_ql, utr_ql_opt): (QlDispersionPrior, Option<QlDispersionPrior>) =
        if opts.stratify_eb {
            let (mut sp_x, mut sp_s2, mut sp_df) = (Vec::new(), Vec::new(), Vec::new());
            let (mut u_x, mut u_s2, mut u_df) = (Vec::new(), Vec::new(), Vec::new());
            for (i, ev) in events.iter().enumerate() {
                if !is_poly[i] || !all_s2[i].is_finite() || all_s2[i] <= 1e-4 || all_dfs[i] == 0 {
                    continue;
                }
                if is_utr_event(ev) {
                    u_x.push(ln_ns[i]);
                    u_s2.push(all_s2[i]);
                    u_df.push(all_dfs[i]);
                } else {
                    sp_x.push(ln_ns[i]);
                    sp_s2.push(all_s2[i]);
                    sp_df.push(all_dfs[i]);
                }
            }
            let sp = if sp_s2.len() >= 20 {
                fit_ql_dispersion_prior(&sp_x, &sp_s2, &sp_df)
            } else {
                combined_ql
            };
            let utr = if u_s2.len() >= 20 {
                Some(fit_ql_dispersion_prior(&u_x, &u_s2, &u_df))
            } else {
                None
            };
            (sp, utr)
        } else {
            (combined_ql, None)
        };

    let results: Vec<GlmResult> = pass2
        .into_par_iter()
        .enumerate()
        .map(|(i, (mut res, s2, d_res))| {
            if !res.tested || !res.lrt.is_finite() || res.df == 0 {
                return res;
            }
            let ql = if is_utr_event(&events[i]) {
                utr_ql_opt.unwrap_or(spliced_ql)
            } else {
                spliced_ql
            };
            let s0_sq = ql.eval_s0_sq(ln_ns[i]);
            let d0 = ql.df_prior;
            let (s2_post, d0_eff) = if is_poly[i] && d_res > 0 && s2.is_finite() {
                let d_res_f = d_res as f64;
                let mut d0_cur = d0;
                if s2 > s0_sq {
                    if let Ok(fdist) = FisherSnedecor::new(d_res_f, d0) {
                        let p_var = fdist.sf(s2 / s0_sq.max(1e-12));
                        if p_var < 0.01 {
                            d0_cur = d0 * (p_var / 0.01);
                        }
                    }
                }
                // Standard edgeR::glmQLFTest two-sided EB shrinkage (preserving Phipson-Smyth
                // upper-tail outlier protection when `s2 > s0_sq` without one-sided `.max(s0_sq)`
                // truncation that makes null F-test p-values 21-32% conservative).
                let post = (d0_cur * s0_sq + d_res_f * s2) / (d0_cur + d_res_f);
                (post, d0_cur)
            } else {
                (s0_sq, d0)
            };

            let s2_safe = s2_post.max(1e-12);
            let lrt_ql = res.lrt / s2_safe;
            let df_denom = (d_res as f64) + d0_eff;
            res.lrt = lrt_ql;
            if res.se.is_finite() {
                res.se *= s2_safe.sqrt();
            }
            if res.dispersion.is_finite() {
                res.dispersion = (res.dispersion * s2_safe).clamp(1e-7, 0.999_999);
            }
            res.pvalue = if df_denom.is_finite() && df_denom > 0.0 {
                FisherSnedecor::new(res.df as f64, df_denom)
                    .map(|dist| dist.sf(lrt_ql / (res.df as f64)))
                    .unwrap_or(f64::NAN)
            } else {
                ChiSquared::new(res.df as f64)
                    .map(|dist| dist.sf(lrt_ql))
                    .unwrap_or(f64::NAN)
            };
            res
        })
        .collect();

    let fdr = compute_filtered_bh(events, &results, &is_poly, opts.stratify_eb);

    let summarize_stratum = |tr: DispersionTrendPrior, ql: QlDispersionPrior| -> EbStratumPrior {
        let th_med = tr.eval_theta(tr.med_ln_n);
        let phi_tr = 1.0 / (1.0 + th_med.exp());
        let phi_eff = (phi_tr * ql.eval_s0_sq(ql.med_ln_n)).clamp(1e-6, 0.999);
        let mu_eff = ((1.0 - phi_eff) / phi_eff).ln().clamp(THETA_MIN, THETA_MAX);
        EbStratumPrior {
            prior_mu: mu_eff,
            prior_var: ql.excess_var,
            n_prior_events: ql.n_used,
            df_prior: ql.df_prior,
        }
    };

    let sp_summary = summarize_stratum(spliced_trend, spliced_ql);
    let utr_summary = utr_ql_opt.map(|uql| {
        summarize_stratum(utr_trend_opt.unwrap_or(spliced_trend), uql)
    });

    (
        results,
        fdr,
        EbPriorSummary {
            prior_mu: sp_summary.prior_mu,
            prior_var: sp_summary.prior_var,
            n_prior_events: sp_summary.n_prior_events,
            df_prior: sp_summary.df_prior,
            utr_prior: utr_summary,
        },
    )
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

/// Write differential splicing results to `.diff.gz` using parallel RFC 1952 gzip members,
/// matching `Whippet2.jl/src/diff_glm.jl::output_diff_glm` column schema identically.
pub fn output_diff_glm(
    outfile: &Path,
    events: &[GlmEventData],
    results: &[GlmResult],
    fdr: &[f64],
    design: &DesignSpec,
) -> Result<()> {
    output_diff_glm_with_posteriors(outfile, events, results, fdr, design, None)
}

/// Write differential splicing results to `.diff.gz`, optionally appending Empirical Bayes
/// effect-size posterior columns (`Post_DeltaPsi`, `Post_SD`, `LFSR`, `Svalue`, `Prob_Dpsi`).
pub fn output_diff_glm_with_posteriors(
    outfile: &Path,
    events: &[GlmEventData],
    results: &[GlmResult],
    fdr: &[f64],
    design: &DesignSpec,
    posteriors: Option<&[EbPosteriorResult]>,
) -> Result<()> {
    let header: &[u8] = match (design.is_two_group, posteriors.is_some()) {
        (true, false) => b"Gene\tNode\tCoord\tStrand\tType\tComplexity\tEntropy\tSampleCnt_A\tSampleCnt_B\tMeanReads_A\tMeanReads_B\tPsi_A\tPsi_B\tDeltaPsi\tLogOddsRatio\tSE\tDispersion\tLRT\tPvalue\tFDR\n",
        (true, true) => b"Gene\tNode\tCoord\tStrand\tType\tComplexity\tEntropy\tSampleCnt_A\tSampleCnt_B\tMeanReads_A\tMeanReads_B\tPsi_A\tPsi_B\tDeltaPsi\tLogOddsRatio\tSE\tDispersion\tLRT\tPvalue\tFDR\tPost_DeltaPsi\tPost_SD\tLFSR\tSvalue\tProb_Dpsi\n",
        (false, false) => b"Gene\tNode\tCoord\tStrand\tType\tComplexity\tEntropy\tSampleCnt\tMeanReads\tMeanPsi\tDeltaPsi\tLogOddsRatio\tSE\tDispersion\tLRT\tDF\tPvalue\tFDR\n",
        (false, true) => b"Gene\tNode\tCoord\tStrand\tType\tComplexity\tEntropy\tSampleCnt\tMeanReads\tMeanPsi\tDeltaPsi\tLogOddsRatio\tSE\tDispersion\tLRT\tDF\tPvalue\tFDR\tPost_DeltaPsi\tPost_SD\tLFSR\tSvalue\tProb_Dpsi\n",
    };

    let indices: Vec<usize> = (0..events.len()).collect();
    let chunk_size = 2048usize;
    let blocks: Vec<Vec<u8>> = indices
        .par_chunks(chunk_size)
        .map(|chunk| {
            let mut buf = String::with_capacity(chunk.len() * 192);
            for &i in chunk {
                let res = &results[i];
                if !res.tested {
                    continue;
                }
                let ev = &events[i];
                if design.is_two_group {
                    let _ = write!(
                        buf,
                        "{}\t{}\t{}\t{}\t{}\tK{}\t{:.3}\t{}\t{}\t{:.1}\t{:.1}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                        ev.gene,
                        ev.node,
                        ev.coord,
                        ev.strand,
                        ev.etype,
                        ev.complexity,
                        ev.entropy,
                        ev.samp_a,
                        ev.samp_b,
                        ev.mean_reads_a,
                        ev.mean_reads_b,
                        fmt_num(res.psi_a, 5),
                        fmt_num(res.psi_b, 5),
                        fmt_num(res.delta_psi, 5),
                        fmt_num(res.log_odds, 5),
                        fmt_num(res.se, 5),
                        fmt_pval(res.dispersion),
                        fmt_num(res.lrt, 4),
                        fmt_pval(res.pvalue),
                        fmt_pval(fdr[i]),
                    );
                } else {
                    let _ = write!(
                        buf,
                        "{}\t{}\t{}\t{}\t{}\tK{}\t{:.3}\t{}\t{:.1}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                        ev.gene,
                        ev.node,
                        ev.coord,
                        ev.strand,
                        ev.etype,
                        ev.complexity,
                        ev.entropy,
                        ev.samp_a,
                        ev.mean_reads_a,
                        fmt_num(res.psi_a, 5),
                        fmt_num(res.delta_psi, 5),
                        fmt_num(res.log_odds, 5),
                        fmt_num(res.se, 5),
                        fmt_pval(res.dispersion),
                        fmt_num(res.lrt, 4),
                        res.df,
                        fmt_pval(res.pvalue),
                        fmt_pval(fdr[i]),
                    );
                }
                if let Some(posts) = posteriors {
                    let p = &posts[i];
                    let _ = writeln!(
                        buf,
                        "\t{}\t{}\t{}\t{}\t{}",
                        fmt_num(p.post_delta_psi, 5),
                        fmt_num(p.post_sd, 5),
                        fmt_pval(p.lfsr),
                        fmt_pval(p.svalue),
                        fmt_num(p.prob_dpsi, 5),
                    );
                } else {
                    buf.push('\n');
                }
            }
            buf.into_bytes()
        })
        .collect();

    let file = File::create(outfile).map_err(|source| LangurError::IoPath {
        path: outfile.to_path_buf(),
        source,
    })?;
    let mut out = BufWriter::with_capacity(2 * 1024 * 1024, file);

    let mut hdr_enc = GzEncoder::new(Vec::new(), Compression::fast());
    hdr_enc.write_all(header)?;
    out.write_all(&hdr_enc.finish()?)?;

    let compressed: Vec<std::io::Result<Vec<u8>>> = blocks
        .into_par_iter()
        .filter(|b| !b.is_empty())
        .map(|raw| {
            let mut enc = GzEncoder::new(Vec::with_capacity(raw.len() / 3), Compression::fast());
            enc.write_all(&raw)?;
            enc.finish()
        })
        .collect();
    for res in compressed {
        out.write_all(&res?)?;
    }
    out.flush()?;
    Ok(())
}

/// Return bundle for [`process_psi_files_glm`].
pub type CohortGlmOutput = (Vec<GlmEventData>, Vec<GlmResult>, Vec<f64>, EbPriorSummary);

/// High-level entry point called by `langur delta`.
pub fn process_psi_files_glm(
    outfile: &Path,
    design: &DesignSpec,
    opts: &GlmOptions,
) -> Result<CohortGlmOutput> {
    process_psi_files_glm_with_dge(outfile, design, opts, None)
}

/// High-level entry point called by `langur delta`, optionally coupling NB-QLF differential
/// gene expression results onto `<out>.gene.diff.gz` when `--gene-summary` is enabled.
pub fn process_psi_files_glm_with_dge(
    outfile: &Path,
    design: &DesignSpec,
    opts: &GlmOptions,
    dge_results: Option<&[DgeResult]>,
) -> Result<CohortGlmOutput> {
    let (out, _) = process_psi_files_glm_full(outfile, design, opts, dge_results, None)?;
    Ok(out)
}

/// High-level entry point called by `langur delta`, supporting coupled DGE columns and
/// optional `.lidx` `Gene_Name` resolution on `<out>.gene.diff.gz`. Returns `(CohortGlmOutput, n_sig_genes)`.
pub fn process_psi_files_glm_full(
    outfile: &Path,
    design: &DesignSpec,
    opts: &GlmOptions,
    dge_results: Option<&[DgeResult]>,
    gene_names: Option<&rustc_hash::FxHashMap<String, String>>,
) -> Result<(CohortGlmOutput, usize)> {
    let events = read_psi_cohort(design, &opts.cohort)?;
    let (results, fdr, prior) = fit_glm_cohort(&events, design, opts);
    let is_poly_opt: Option<Vec<bool>> = if opts.eb_posterior || opts.gene_summary {
        Some(events.iter().map(is_polymorphic_event).collect())
    } else {
        None
    };
    let posteriors = if opts.eb_posterior {
        let is_poly = is_poly_opt.as_deref().expect("is_poly computed");
        let (posts, sp_eff, utr_eff_opt) = compute_eb_posteriors(
            &events,
            &results,
            is_poly,
            design.is_two_group,
            opts.stratify_eb,
            opts.delta_thresh,
        );
        let n_lfsr05 = posts
            .iter()
            .filter(|p| p.lfsr.is_finite() && p.lfsr <= 0.05)
            .count();
        let n_sval05 = posts
            .iter()
            .filter(|p| p.svalue.is_finite() && p.svalue <= 0.05)
            .count();
        let n_prob90 = posts
            .iter()
            .filter(|p| p.prob_dpsi.is_finite() && p.prob_dpsi >= 0.90)
            .count();
        if let Some(u) = utr_eff_opt {
            eprintln!(
                "  EB effect posterior [spliced] (n={}): pi0 = {:.3} | [TS/TE] (n={}): pi0 = {:.3} | Svalue<=0.05: {}, LFSR<=0.05: {}, P(|dPsi|>={:.2})>=0.90: {}",
                sp_eff.n_events, sp_eff.pi0(), u.n_events, u.pi0(), n_sval05, n_lfsr05, opts.delta_thresh, n_prob90
            );
        } else {
            eprintln!(
                "  EB effect posterior (n={}): pi0 = {:.3} | Svalue<=0.05: {}, LFSR<=0.05: {}, P(|dPsi|>={:.2})>=0.90: {}",
                sp_eff.n_events, sp_eff.pi0(), n_sval05, n_lfsr05, opts.delta_thresh, n_prob90
            );
        }
        Some(posts)
    } else {
        None
    };
    output_diff_glm_with_posteriors(
        outfile,
        &events,
        &results,
        &fdr,
        design,
        posteriors.as_deref(),
    )?;
    let mut n_sig_genes = 0usize;
    if opts.gene_summary {
        let is_poly = is_poly_opt.as_deref().expect("is_poly computed");
        let gene_rows = compute_gene_summaries(
            &events,
            &results,
            &fdr,
            is_poly,
            opts.stratify_eb,
            posteriors.as_deref(),
        );
        let out_str = outfile.to_string_lossy();
        let gene_path = if let Some(prefix) = out_str.strip_suffix(".diff.gz") {
            std::path::PathBuf::from(format!("{prefix}.gene.diff.gz"))
        } else {
            std::path::PathBuf::from(format!("{out_str}.gene.diff.gz"))
        };
        write_gene_summary_gz_full(
            &gene_path,
            &gene_rows,
            posteriors.is_some(),
            dge_results,
            gene_names,
        )?;
        let n_poly_genes = gene_rows.iter().filter(|g| g.num_poly > 0).count();
        n_sig_genes = gene_rows
            .iter()
            .filter(|g| g.num_poly > 0 && g.gene_fdr.is_finite() && g.gene_fdr <= 0.05)
            .count();
        eprintln!(
            "  Gene summary: {} genes ({} polymorphic, {} at Simes Gene_FDR <= 0.05) -> {}",
            gene_rows.len(),
            n_poly_genes,
            n_sig_genes,
            gene_path.display()
        );
    }
    Ok(((events, results, fdr, prior), n_sig_genes))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_lun_smyth_exact_d_eff_on_all_zero_cryptic_replicate_groups() {
        use crate::delta::design::build_two_group_design;
        use std::path::PathBuf;

        let mk_design = |na: usize, nb: usize| {
            let fa: Vec<PathBuf> = (0..na).map(|i| PathBuf::from(format!("a{i}.psi"))).collect();
            let fb: Vec<PathBuf> = (0..nb).map(|i| PathBuf::from(format!("b{i}.psi"))).collect();
            build_two_group_design(fa, fb, "A", "B").unwrap()
        };
        let mk_ev = |psi: &[f64], n: &[f64], na: usize, nb: usize| GlmEventData {
            gene: "STMN2".into(),
            node: "2".into(),
            coord: "chr8:1-100".into(),
            strand: "+".into(),
            etype: "CE".into(),
            complexity: 0,
            entropy: 0.5,
            valid_idx: (0..psi.len()).collect(),
            psi: psi.to_vec(),
            eff_reads: n.to_vec(),
            samp_a: na,
            samp_b: nb,
            mean_reads_a: 50.0,
            mean_reads_b: 50.0,
        };

        // 2-group design: 3v3 (m=6, p=2) where group B is 0/0/0 (cryptic exon) and group A is 0.2/0.3/0.4.
        // Exact Lun-Smyth d_eff = n_active - rank(X_active) = 3 - 1 = 2 (NOT d_res - 3 = 1!).
        let d3 = mk_design(3, 3);
        let ev3 = mk_ev(&[0.20, 0.30, 0.40, 0.0, 0.0, 0.0], &[50.0; 6], 3, 3);
        let em3 = build_event_matrices_detailed(&d3.x, &ev3.valid_idx, &d3.test_cols).unwrap();
        let (_, ql_s2_3v3, d_eff_3v3) = test_single_event_with_matrices(
            &ev3,
            &d3,
            &em3.x_full,
            &em3.x_null,
            em3.p0,
            &em3.keep_nuis,
            &em3.keep_test,
            &em3.col_zeros,
            em3.col_scales.last().copied().unwrap_or(1.0),
            50.0_f64.ln(),
            f64::INFINITY,
            1e-4,
        );
        assert_eq!(d_eff_3v3, 2, "3v3 cryptic exon must have d_eff = 2, got {d_eff_3v3}");
        assert!(ql_s2_3v3.is_finite() && ql_s2_3v3 > 0.0);

        // 2v2 cryptic exon (m=4, p=2): exact d_eff = 2 - 1 = 1 with finite ql_s2 (NOT 0 / NaN!)
        let d2 = mk_design(2, 2);
        let ev2 = mk_ev(&[0.20, 0.40, 0.0, 0.0], &[50.0; 4], 2, 2);
        let em2 = build_event_matrices_detailed(&d2.x, &ev2.valid_idx, &d2.test_cols).unwrap();
        let (_, ql_s2_2v2, d_eff_2v2) = test_single_event_with_matrices(
            &ev2,
            &d2,
            &em2.x_full,
            &em2.x_null,
            em2.p0,
            &em2.keep_nuis,
            &em2.keep_test,
            &em2.col_zeros,
            em2.col_scales.last().copied().unwrap_or(1.0),
            50.0_f64.ln(),
            f64::INFINITY,
            1e-4,
        );
        assert_eq!(d_eff_2v2, 1, "2v2 cryptic exon must have d_eff = 1, got {d_eff_2v2}");
        assert!(ql_s2_2v2.is_finite() && ql_s2_2v2 > 0.0);
    }

    #[test]
    fn test_interaction_model_marginal_psi_excludes_interaction_terms() {
        use crate::delta::design::build_design_from_table_with_exts;

        let dir = tempfile::tempdir().unwrap();
        let mut tsv = String::from("sample\tfile\tbatch\tcondition\n");
        let rows = [
            ("s0", "B1", "Ctrl"),
            ("s1", "B1", "Ctrl"),
            ("s2", "B1", "KD"),
            ("s3", "B1", "KD"),
            ("s4", "B2", "Ctrl"),
            ("s5", "B2", "Ctrl"),
            ("s6", "B2", "KD"),
            ("s7", "B2", "KD"),
        ];
        for (s, b, c) in rows {
            let p = dir.path().join(format!("{s}.psi.gz"));
            std::fs::write(&p, "").unwrap();
            tsv.push_str(&format!("{s}\t{}\t{b}\t{c}\n", p.display()));
        }
        let design_p = dir.path().join("design.tsv");
        std::fs::write(&design_p, tsv).unwrap();

        let design = build_design_from_table_with_exts(
            &design_p,
            "~ batch * condition",
            "condition:KD_vs_Ctrl",
            dir.path(),
            "file",
            &[".psi.gz"],
        )
        .unwrap();

        // Strong positive main effect in reference batch B1 (Ctrl=0.20 -> KD=0.80, log_odds > 0),
        // with strong negative crossover interaction in B2 (Ctrl=0.20 -> KD=0.05).
        // Main effect of `condition:KD_vs_Ctrl` (at reference batch B1) is strongly positive:
        // Psi_B (Ctrl) ~ 0.20, Psi_A (KD) ~ 0.80, DeltaPsi > 0, sign(DeltaPsi) == sign(log_odds)!
        let ev = GlmEventData {
            gene: "G_INT".into(),
            node: "1".into(),
            coord: "chr1:1-100".into(),
            strand: "+".into(),
            etype: "CE".into(),
            complexity: 0,
            entropy: 0.5,
            valid_idx: (0..8).collect(),
            psi: vec![0.20, 0.20, 0.80, 0.80, 0.20, 0.20, 0.05, 0.05],
            eff_reads: vec![100.0; 8],
            samp_a: 4,
            samp_b: 4,
            mean_reads_a: 100.0,
            mean_reads_b: 100.0,
        };
        let opts = GlmOptions {
            fixed_phi: Some(0.01),
            ..Default::default()
        };
        let (res, _, _) = fit_glm_cohort(&[ev], &design, &opts);
        let r = &res[0];
        assert!(r.tested);
        assert!(
            r.log_odds > 2.0,
            "expected strong positive main effect log_odds, got {}",
            r.log_odds
        );
        assert!(
            r.delta_psi > 0.4 && r.delta_psi.signum() == r.log_odds.signum(),
            "interaction term polluted marginal Psi_A/Psi_B: psi_a={}, psi_b={}, dpsi={}, lo={}",
            r.psi_a,
            r.psi_b,
            r.delta_psi,
            r.log_odds
        );
        assert!(
            (r.psi_b - 0.20).abs() < 0.05,
            "expected counterfactual Psi_B ~ 0.20, got {}",
            r.psi_b
        );

        // 2. Conditioned continuous×categorical interaction (`~ age * condition` with age in {50, 60}
        //    so `age:condition:KD` is centered by `condition_non_intercept_col`!):
        //    Counterfactual Group B (Ctrl) must stay at ~0.20 (NOT drift to ~0.92 from dropping -mean/sd!).
        let mut tsv_age = String::from("sample\tfile\tage\tcondition\n");
        let age_rows = [
            ("a0", 50.0, "Ctrl"),
            ("a1", 60.0, "Ctrl"),
            ("a2", 50.0, "KD"),
            ("a3", 60.0, "KD"),
            ("a4", 50.0, "Ctrl"),
            ("a5", 60.0, "Ctrl"),
            ("a6", 50.0, "KD"),
            ("a7", 60.0, "KD"),
        ];
        for (s, age, c) in age_rows {
            let p = dir.path().join(format!("{s}.psi.gz"));
            std::fs::write(&p, "").unwrap();
            tsv_age.push_str(&format!("{s}\t{}\t{age}\t{c}\n", p.display()));
        }
        let design_age_p = dir.path().join("design_age.tsv");
        std::fs::write(&design_age_p, tsv_age).unwrap();
        let design_age = build_design_from_table_with_exts(
            &design_age_p,
            "~ age * condition",
            "condition:KD_vs_Ctrl",
            dir.path(),
            "file",
            &[".psi.gz"],
        )
        .unwrap();
        let ev_age = GlmEventData {
            gene: "G_AGE_INT".into(),
            node: "1".into(),
            coord: "chr1:1-100".into(),
            strand: "+".into(),
            etype: "CE".into(),
            complexity: 0,
            entropy: 0.5,
            valid_idx: (0..8).collect(),
            psi: vec![0.20, 0.20, 0.50, 0.80, 0.20, 0.20, 0.50, 0.80],
            eff_reads: vec![100.0; 8],
            samp_a: 4,
            samp_b: 4,
            mean_reads_a: 100.0,
            mean_reads_b: 100.0,
        };
        let (res_age, _, _) = fit_glm_cohort(&[ev_age], &design_age, &opts);
        let ra = &res_age[0];
        assert!(ra.tested);
        assert!(
            (ra.psi_b - 0.20).abs() < 0.03,
            "centered continuous×categorical interaction corrupted Psi_B: expected ~0.20, got {} (psi_a={}, lo={})",
            ra.psi_b,
            ra.psi_a,
            ra.log_odds
        );
        assert_eq!(ra.delta_psi.signum(), ra.log_odds.signum());

        // 3. UTF-8 safety & zero lexical false positive in `is_interaction_with_tested_col`
        let mut tsv_utf8 = String::from("sample\tfile\ta\tKD\tcondition\n");
        for (i, (av, kd, cond)) in [
            ("ref", 1.0, "Ctrl"),
            ("condition", 2.0, "Ctrl"),
            ("ref", 3.0, "µKD"),
            ("condition", 4.0, "µKD"),
            ("ref", 5.0, "Ctrl"),
            ("condition", 6.0, "µKD"),
        ]
        .iter()
        .enumerate()
        {
            let p = dir.path().join(format!("u{i}.psi.gz"));
            std::fs::write(&p, "").unwrap();
            tsv_utf8.push_str(&format!("u{i}\t{}\t{av}\t{kd}\t{cond}\n", p.display()));
        }
        let design_u_p = dir.path().join("design_utf8.tsv");
        std::fs::write(&design_u_p, tsv_utf8).unwrap();
        let design_u = build_design_from_table_with_exts(
            &design_u_p,
            "~ a * KD + condition",
            "condition:µKD_vs_Ctrl",
            dir.path(),
            "file",
            &[".psi.gz"],
        )
        .unwrap();
        let tc = design_u.test_cols[0];
        for nc in 0..design_u.col_names.len() {
            if nc != tc {
                assert!(
                    !is_interaction_with_tested_col(&design_u, nc, tc),
                    "unrelated column '{}' falsely flagged as interaction with '{}'",
                    design_u.col_names[nc],
                    design_u.col_names[tc]
                );
            }
        }
        // Fallback path (empty col_factors) with multi-byte UTF-8 substring must never panic
        let manual_utf8 = DesignSpec {
            files: vec![],
            sample_names: vec![],
            x: Matrix::zeros(2, 3),
            col_names: vec!["(Intercept)".into(), "xµM:KD".into(), "µM:KD".into()],
            col_factors: vec![],
            test_cols: vec![2],
            is_two_group: true,
            group_a_mask: vec![true, false],
            group_b_mask: vec![false, true],
            group_a_label: "A".into(),
            group_b_label: "B".into(),
            test_label: "t".into(),
            is_continuous_test: false,
        };
        assert!(!is_interaction_with_tested_col(&manual_utf8, 1, 2));
    }
}
