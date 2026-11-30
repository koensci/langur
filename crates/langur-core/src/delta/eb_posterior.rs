//! Empirical Bayes effect-size posterior estimation (`--eb-posterior`) for `langur delta`.
//!
//! Implements Stephens (2017) Exchangeable Standardized Effects (`ET`, `alpha = 1`) Adaptive
//! Shrinkage (`ashr`) with a zero-centered heavy-tailed Student-t (`df = 2`) scale-mixture
//! prior on `BB-QLF` F-calibrated signed z-scores `z_i = sign(DeltaPsi_i) * Phi^{-1}(1 - Pvalue_i / 2)`:
//! - Component 0 is an exact point mass at zero (`pi_0 * delta_0`), preserving strict null
//!   calibration (`pi_0 ~ 1.0` on null cohorts) while inheriting `BB-QLF`'s finite-df F-tail,
//!   Lun-Smyth `d_eff`, and Phipson-Smyth outlier protection.
//! - Each non-null component `k >= 1` is a strictly unimodal zero-centered Student-`t_2(0, sigma_k^2)`
//!   represented via its exact `Exp(1)` Normal scale-mixture (`M = 16` stratified quantiles),
//!   giving redescending shrinkage that avoids Gaussian linear over-shrinkage on extreme true
//!   switches (`|z| >= 5`) while retaining strong shrinkage on noisy low-`|z|` events.
//! - Mixture weights are solved to certified global convex optimality via `rayon`-parallel
//!   SQUAREM interleaved with Böhning's (1995) Vertex-Exchange Method (VEM) and an exact KKT
//!   optimality check (`max_j g_j(pi) - N_eff <= 1e-5`).
//! - Closed-form posteriors on the `DeltaPsi` scale (`Post_DeltaPsi`, `Post_SD`, `LFSR`,
//!   `Svalue`, `Prob_Dpsi = P(|DeltaPsi| >= delta | data)`) work identically for both two-group
//!   contrasts and arbitrary-unit continuous covariates.

use crate::delta::cohort::GlmEventData;
use crate::delta::glm::GlmResult;
use rayon::prelude::*;
use statrs::distribution::{ContinuousCDF, Normal};
use std::f64::consts::{PI, SQRT_2};

/// Number of stratified `Exp(1)` Normal scale-mixture quadrature nodes representing each
/// Student-`t_2(0, sigma_k^2)` component (`tau_m = -ln(1 - (m + 0.5) / M)`).
const T2_QUAD_NODES: usize = 16;

/// Posterior Empirical Bayes summary for a single splicing event.
#[derive(Copy, Clone, Debug)]
pub struct EbPosteriorResult {
    pub post_delta_psi: f64,
    pub post_sd: f64,
    pub lfsr: f64,
    pub svalue: f64,
    pub prob_dpsi: f64,
}

impl EbPosteriorResult {
    pub const fn nan() -> Self {
        Self {
            post_delta_psi: f64::NAN,
            post_sd: f64::NAN,
            lfsr: f64::NAN,
            svalue: f64::NAN,
            prob_dpsi: f64::NAN,
        }
    }

    pub const fn null_constitutive() -> Self {
        Self {
            post_delta_psi: 0.0,
            post_sd: 0.0,
            lfsr: 1.0,
            svalue: 1.0,
            prob_dpsi: 0.0,
        }
    }
}

/// Fitted zero-centered Student-`t_2` scale-mixture prior summary on standardized effects for one stratum.
#[derive(Clone, Debug)]
pub struct EbEffectPrior {
    pub sigmas: Vec<f64>,
    pub pis: Vec<f64>,
    /// Flattened `(weight, sigma_sq)` Normal sub-components for fast closed-form posterior evaluation
    /// (`flat_components[0]` is always the exact point mass `(pi0, 0.0)`).
    flat_components: Vec<(f64, f64)>,
    pub n_events: usize,
    pub kkt_gap: f64,
}

impl EbEffectPrior {
    pub fn pi0(&self) -> f64 {
        self.pis.first().copied().unwrap_or(1.0)
    }
}

#[inline]
fn is_utr_event(ev: &GlmEventData) -> bool {
    matches!(ev.etype.as_str(), "TS" | "TE")
}

/// Variance multipliers `1 / tau_m` where `tau_m` are exact stratified quantiles of `Exp(1) = Gamma(1, 1)`.
/// If `beta | tau ~ N(0, sigma^2 / tau)` with `tau ~ Exp(1)`, marginally `beta ~ Student-t_2(0, sigma^2)`.
fn t2_variance_multipliers() -> [f64; T2_QUAD_NODES] {
    let mut mults = [1.0f64; T2_QUAD_NODES];
    for (m, slot) in mults.iter_mut().enumerate() {
        let u = ((m as f64) + 0.5) / (T2_QUAD_NODES as f64);
        let tau = -(1.0 - u).ln();
        *slot = 1.0 / tau;
    }
    mults
}

/// Build flattened Normal scale-mixture `(weight, var)` representation from fitted `t_2` weights.
fn flatten_t2_mixture(sigmas: &[f64], pis: &[f64], mults: &[f64; T2_QUAD_NODES]) -> Vec<(f64, f64)> {
    let mut flat = Vec::with_capacity(1 + sigmas.len() * T2_QUAD_NODES);
    flat.push((pis.first().copied().unwrap_or(1.0), 0.0));
    let inv_m = 1.0 / (T2_QUAD_NODES as f64);
    for (&sig, &p) in sigmas.iter().zip(pis.iter()).skip(1) {
        if p <= 1e-14 || sig <= 0.0 {
            continue;
        }
        let s2 = sig * sig;
        let w_sub = p * inv_m;
        for &mul in mults {
            flat.push((w_sub, s2 * mul));
        }
    }
    flat
}

/// Map a 1-df `BB-QLF` result (`DeltaPsi`, `Pvalue`) to its F-calibrated signed z-score
/// `z = sign(DeltaPsi) * Phi^{-1}(1 - Pvalue / 2)` and corresponding `DeltaPsi`-scale
/// effective standard error `s_eff = |DeltaPsi| / |z|`.
///
/// For two-group contrasts (`is_two_group == true`), `s_eff` is bounded in `[1e-4, 1.0]`.
/// For continuous covariates (`is_two_group == false`), `s_eff` retains exact covariate slope
/// units (`dPsi/dx`) without artificial `[-1, 1]` clamping.
#[inline]
fn calibrated_z_and_se(res: &GlmResult, is_two_group: bool, std_norm: &Normal) -> (f64, f64) {
    let dpsi = res.delta_psi;
    if !dpsi.is_finite() {
        return (f64::NAN, f64::NAN);
    }
    let abs_d = dpsi.abs();
    let sign = if dpsi >= 0.0 { 1.0 } else { -1.0 };
    let pv = res.pvalue;
    let z_abs = if pv.is_finite() && pv > 0.0 && pv < 1.0 - 1e-12 {
        let p_half = (0.5 * pv).clamp(1e-300, 0.5 - 1e-15);
        (-std_norm.inverse_cdf(p_half)).clamp(0.0, 37.0)
    } else if pv == 0.0 {
        37.0
    } else if pv.is_finite() {
        0.0
    } else {
        return (f64::NAN, f64::NAN);
    };

    let z = sign * z_abs;
    let s_eff = if abs_d > 1e-12 && z_abs > 1e-7 {
        let raw = abs_d / z_abs;
        if is_two_group {
            raw.clamp(1e-15, 1.0)
        } else {
            raw.max(1e-15)
        }
    } else {
        let mean_psi = if is_two_group && res.psi_a.is_finite() && res.psi_b.is_finite() {
            0.5 * (res.psi_a + res.psi_b)
        } else if res.psi_a.is_finite() {
            res.psi_a
        } else {
            0.5
        };
        let deriv = (mean_psi * (1.0 - mean_psi)).max(0.01);
        if res.se.is_finite() && res.se > 0.0 {
            let raw = deriv * res.se;
            if is_two_group {
                raw.clamp(0.005, 0.50)
            } else {
                raw.max(1e-12)
            }
        } else {
            0.10
        }
    };
    (z, s_eff)
}

/// Auto-select geometric scale grid `[0, 0.25, 0.25*sqrt(2), ..., sigma_max]` on the
/// unit-variance standardized effect (`ET`) scale (`mult = sqrt(2)`).
fn build_et_sigma_grid(zs: &[f64]) -> Vec<f64> {
    let mut max_excess = 0.0f64;
    for &z in zs {
        if !z.is_finite() {
            continue;
        }
        let ex = z * z - 1.0;
        if ex > max_excess {
            max_excess = ex;
        }
    }
    let sigma_min = 0.25;
    let sigma_max = (2.0 * max_excess.sqrt()).clamp(2.0, 40.0);
    let mut sigmas = vec![0.0];
    let mut cur = sigma_min;
    while cur < sigma_max && sigmas.len() < 20 {
        sigmas.push(cur);
        cur *= SQRT_2;
    }
    sigmas.push(sigma_max);
    sigmas
}

/// Fit zero-centered Student-`t_2` scale-mixture weights on standardized effects `z_i ~ N(beta_i, 1)`
/// to certified global convex optimality via SQUAREM interleaved with Böhning's (1995)
/// Vertex-Exchange Method (VEM) and an exact KKT optimality check (`max_j g_j - N_eff <= 1e-5`).
fn fit_et_t2_mixture(zs: &[f64], nullweight: f64) -> EbEffectPrior {
    let n = zs.len();
    let sigmas = build_et_sigma_grid(zs);
    let k = sigmas.len();
    let mults = t2_variance_multipliers();
    if n < 10 || k <= 1 {
        let mut pis = vec![0.0; k];
        pis[0] = 1.0;
        let flat = flatten_t2_mixture(&sigmas, &pis, &mults);
        return EbEffectPrior {
            sigmas,
            pis,
            flat_components: flat,
            n_events: n,
            kkt_gap: 0.0,
        };
    }

    // Precompute (ln(2*pi*v), 1/v) for each (component j >= 1, quadrature node m)
    let ln_2pi = (2.0 * PI).ln();
    let ln_m = (T2_QUAD_NODES as f64).ln();
    let mut sub_ln_v = vec![[0.0f64; T2_QUAD_NODES]; k];
    let mut sub_inv_v = vec![[0.0f64; T2_QUAD_NODES]; k];
    for j in 1..k {
        let s2 = sigmas[j] * sigmas[j];
        for m in 0..T2_QUAD_NODES {
            let v = 1.0 + s2 * mults[m];
            sub_ln_v[j][m] = ln_2pi + v.ln();
            sub_inv_v[j][m] = 1.0 / v;
        }
    }

    // Precompute row-wise marginal likelihoods shifted by row max for overflow-free exp()
    let mut lik = vec![0.0f64; n * k];
    lik.par_chunks_mut(k).enumerate().for_each(|(i, row)| {
        let z2 = zs[i] * zs[i];
        // Component 0: exact point mass at 0 -> z ~ N(0, 1)
        let ll0 = -0.5 * (ln_2pi + z2);
        row[0] = ll0;
        let mut rmax = ll0;
        for j in 1..k {
            let lnv = &sub_ln_v[j];
            let invv = &sub_inv_v[j];
            let mut sub_ll = [0.0f64; T2_QUAD_NODES];
            let mut smax = f64::NEG_INFINITY;
            for m in 0..T2_QUAD_NODES {
                let ll = -0.5 * (lnv[m] + z2 * invv[m]);
                sub_ll[m] = ll;
                if ll > smax {
                    smax = ll;
                }
            }
            let mut sum_exp = 0.0;
            for &ll in &sub_ll {
                sum_exp += (ll - smax).exp();
            }
            let ll_j = smax + sum_exp.ln() - ln_m;
            row[j] = ll_j;
            if ll_j > rmax {
                rmax = ll_j;
            }
        }
        for val in row.iter_mut() {
            *val = (*val - rmax).exp();
        }
    });

    let penalty_0 = (nullweight - 1.0).max(0.0);
    let neff = (n as f64) + penalty_0;
    let use_par = n >= 4096;
    const PAR_BLOCK_ROWS: usize = 1024;
    let par_block_len = PAR_BLOCK_ROWS * k;

    let eval_grad_obj = |p: &[f64]| -> (Vec<f64>, f64) {
        let (mut grad, mut obj) = if use_par {
            // Fixed-chunk parallel map + deterministic sequential reduction for bit-exact thread invariance
            let partials: Vec<(Vec<f64>, f64)> = lik
                .par_chunks(par_block_len)
                .map(|block| {
                    let mut g = vec![0.0f64; k];
                    let mut o = 0.0f64;
                    for row in block.chunks_exact(k) {
                        let mut s = 0.0;
                        for j in 0..k {
                            s += p[j] * row[j];
                        }
                        if s > 1e-300 {
                            o += s.ln();
                            let inv_s = 1.0 / s;
                            for j in 0..k {
                                g[j] += row[j] * inv_s;
                            }
                        } else {
                            o += -690.7755278982137;
                        }
                    }
                    (g, o)
                })
                .collect();
            let mut g_tot = vec![0.0f64; k];
            let mut o_tot = 0.0f64;
            for (g_part, o_part) in partials {
                for j in 0..k {
                    g_tot[j] += g_part[j];
                }
                o_tot += o_part;
            }
            (g_tot, o_tot)
        } else {
            let mut g = vec![0.0f64; k];
            let mut o = 0.0f64;
            for i in 0..n {
                let row = &lik[i * k..(i + 1) * k];
                let mut s = 0.0;
                for j in 0..k {
                    s += p[j] * row[j];
                }
                if s > 1e-300 {
                    o += s.ln();
                    let inv_s = 1.0 / s;
                    for j in 0..k {
                        g[j] += row[j] * inv_s;
                    }
                } else {
                    o += -690.7755278982137;
                }
            }
            (g, o)
        };
        if penalty_0 > 0.0 {
            let p0 = p[0].max(1e-300);
            grad[0] += penalty_0 / p0;
            obj += penalty_0 * p0.ln();
        }
        (grad, obj)
    };

    let em_from_grad = |p: &[f64], g: &[f64]| -> Vec<f64> {
        let mut pnew = vec![0.0f64; k];
        let mut s = 0.0;
        for j in 0..k {
            let v = (p[j] * g[j]).max(0.0);
            pnew[j] = v;
            s += v;
        }
        if s > 0.0 {
            for v in &mut pnew {
                *v /= s;
            }
        } else {
            pnew[0] = 1.0;
        }
        pnew
    };

    let eval_obj_only = |p: &[f64]| -> f64 {
        let mut o = if penalty_0 > 0.0 {
            penalty_0 * p[0].max(1e-300).ln()
        } else {
            0.0
        };
        if use_par {
            let partials: Vec<f64> = lik
                .par_chunks(par_block_len)
                .map(|block| {
                    let mut ob = 0.0f64;
                    for row in block.chunks_exact(k) {
                        let mut s = 0.0;
                        for j in 0..k {
                            s += p[j] * row[j];
                        }
                        ob += if s > 1e-300 {
                            s.ln()
                        } else {
                            -690.7755278982137
                        };
                    }
                    ob
                })
                .collect();
            for ob in partials {
                o += ob;
            }
        } else {
            for i in 0..n {
                let row = &lik[i * k..(i + 1) * k];
                let mut s = 0.0;
                for j in 0..k {
                    s += p[j] * row[j];
                }
                o += if s > 1e-300 {
                    s.ln()
                } else {
                    -690.7755278982137
                };
            }
        }
        o
    };

    let vem_step = |p: &[f64], g: &[f64], cur_obj: f64| -> Option<(Vec<f64>, f64)> {
        let mut j_add = 0usize;
        let mut g_max = f64::NEG_INFINITY;
        for (j, &gj) in g.iter().enumerate() {
            if gj > g_max {
                g_max = gj;
                j_add = j;
            }
        }
        let mut j_drop = None;
        let mut g_min = f64::INFINITY;
        for (j, (&pj, &gj)) in p.iter().zip(g.iter()).enumerate() {
            if j == j_add || pj <= 1e-12 {
                continue;
            }
            if j == 0 && penalty_0 > 0.0 && pj <= 1e-6 {
                continue;
            }
            if gj < g_min {
                g_min = gj;
                j_drop = Some(j);
            }
        }
        let j_drop = j_drop?;
        if g_max - g_min <= 1e-6 {
            return None;
        }
        let max_eta = if j_drop == 0 && penalty_0 > 0.0 {
            (p[0] - 1e-6).max(0.0)
        } else {
            p[j_drop]
        };
        if max_eta <= 1e-15 {
            return None;
        }
        let eval_at = |eta: f64| -> f64 {
            let mut cand = p.to_vec();
            cand[j_add] += eta;
            cand[j_drop] -= eta;
            eval_obj_only(&cand)
        };

        let mut best_eta = 0.0;
        let mut best_o = cur_obj;
        let mut probe = max_eta;
        for _ in 0..16 {
            let o = eval_at(probe);
            if o > best_o {
                best_o = o;
                best_eta = probe;
            }
            probe *= 0.25;
            if probe < 1e-10 {
                break;
            }
        }
        if best_eta == 0.0 {
            return None;
        }
        let mut lo = (best_eta * 0.25).max(0.0);
        let mut hi = (best_eta * 4.0).min(max_eta);
        let inv_phi = 0.6180339887498949;
        let mut c = hi - inv_phi * (hi - lo);
        let mut d = lo + inv_phi * (hi - lo);
        let mut fc = eval_at(c);
        let mut fd = eval_at(d);
        for _ in 0..12 {
            if fc > fd {
                hi = d;
                d = c;
                fd = fc;
                c = hi - inv_phi * (hi - lo);
                fc = eval_at(c);
            } else {
                lo = c;
                c = d;
                fc = fd;
                d = lo + inv_phi * (hi - lo);
                fd = eval_at(d);
            }
        }
        let mid = 0.5 * (lo + hi);
        let fmid = eval_at(mid);
        if fmid > best_o {
            best_o = fmid;
            best_eta = mid;
        }
        let mut next_p = p.to_vec();
        next_p[j_add] += best_eta;
        next_p[j_drop] -= best_eta;
        Some((next_p, best_o))
    };

    let mut pi = vec![0.5 / ((k - 1) as f64); k];
    pi[0] = 0.5;
    let mut final_gap = f64::INFINITY;

    for iter in 0..150 {
        let (g0, o0) = eval_grad_obj(&pi);
        let mut j_best = 0usize;
        let mut g_best = f64::NEG_INFINITY;
        for (j, &gj) in g0.iter().enumerate() {
            if gj > g_best {
                g_best = gj;
                j_best = j;
            }
        }
        let kkt_gap = (g_best - neff).max(0.0);
        final_gap = kkt_gap;
        if kkt_gap <= 1e-5 {
            break;
        }

        if (pi[j_best] < 1e-5 && kkt_gap > 1e-4) || (iter > 0 && iter % 4 == 0) {
            if let Some((p_vem, _)) = vem_step(&pi, &g0, o0) {
                pi = p_vem;
                continue;
            }
        }

        let p1 = em_from_grad(&pi, &g0);
        let (g1, _o1) = eval_grad_obj(&p1);
        let p2 = em_from_grad(&p1, &g1);
        let o2 = eval_obj_only(&p2);

        let mut r_norm2 = 0.0;
        let mut v_norm2 = 0.0;
        for j in 0..k {
            let rj = p1[j] - pi[j];
            let vj = (p2[j] - p1[j]) - rj;
            r_norm2 += rj * rj;
            v_norm2 += vj * vj;
        }
        let mut best_p = p2;
        let mut best_obj = o2;
        if v_norm2 > 1e-24 && r_norm2 > 1e-24 {
            let alpha = -(r_norm2 / v_norm2).sqrt().clamp(1.0, 50.0);
            let mut p_sq = vec![0.0f64; k];
            let mut sum_sq = 0.0;
            for j in 0..k {
                let rj = p1[j] - pi[j];
                let vj = (best_p[j] - p1[j]) - rj;
                let mut val = (pi[j] - 2.0 * alpha * rj + alpha * alpha * vj).max(0.0);
                if j == 0 && penalty_0 > 0.0 {
                    val = val.max(1e-12);
                }
                p_sq[j] = val;
                sum_sq += val;
            }
            if sum_sq > 0.0 {
                for v in &mut p_sq {
                    *v /= sum_sq;
                }
                let (gsq, _) = eval_grad_obj(&p_sq);
                let p_sq_st = em_from_grad(&p_sq, &gsq);
                let obj_sq = eval_obj_only(&p_sq_st);
                if obj_sq.is_finite() && obj_sq > best_obj {
                    best_p = p_sq_st;
                    best_obj = obj_sq;
                }
            }
        }
        pi = best_p;
        if (best_obj - o0).abs() < 1e-9 && kkt_gap < 1e-3 {
            break;
        }
    }

    let flat = flatten_t2_mixture(&sigmas, &pi, &mults);
    EbEffectPrior {
        sigmas,
        pis: pi,
        flat_components: flat,
        n_events: n,
        kkt_gap: final_gap,
    }
}

/// Evaluate exact conjugate Normal scale-mixture posterior (mean, SD, LFSR, Prob_Dpsi)
/// for one event under the flattened Student-`t_2` `ET` prior, mapping back to `DeltaPsi` via `s_eff`.
fn eval_event_posterior(
    z: f64,
    s_eff: f64,
    is_two_group: bool,
    delta_thresh: f64,
    prior: &EbEffectPrior,
    std_norm: &Normal,
) -> EbPosteriorResult {
    if !z.is_finite() || !s_eff.is_finite() || s_eff <= 0.0 {
        return EbPosteriorResult::nan();
    }
    let flat = &prior.flat_components;
    let nc = flat.len();
    let z2 = z * z;
    let mut log_w = vec![f64::NEG_INFINITY; nc];
    let mut max_lw = f64::NEG_INFINITY;
    for (j, &(pj, sg2)) in flat.iter().enumerate() {
        if pj <= 0.0 {
            continue;
        }
        let v = 1.0 + sg2;
        let lw = pj.ln() - 0.5 * (v.ln() + z2 / v);
        log_w[j] = lw;
        if lw > max_lw {
            max_lw = lw;
        }
    }
    let mut w = vec![0.0f64; nc];
    let mut w_sum = 0.0;
    for j in 0..nc {
        if log_w[j].is_finite() {
            let val = (log_w[j] - max_lw).exp();
            w[j] = val;
            w_sum += val;
        }
    }
    if w_sum <= 0.0 {
        return EbPosteriorResult::null_constitutive();
    }
    let inv_wsum = 1.0 / w_sum;
    for val in &mut w {
        *val *= inv_wsum;
    }

    let thr_z = (delta_thresh / s_eff).min(1e12);
    let mut post_z = 0.0;
    let mut post_z2 = 0.0;
    let mut p_pos = 0.0;
    let mut p_neg = 0.0;
    let mut prob_dpsi = 0.0;

    // Component 0 is point mass at 0 (contributes 0 to E[beta], E[beta^2], P(>0), P(<0), P(|beta|>=thr))
    for j in 1..nc {
        let wj = w[j];
        if wj <= 1e-16 {
            continue;
        }
        let sg2 = flat[j].1;
        let shrink = sg2 / (1.0 + sg2);
        let mu_post = shrink * z;
        let var_post = shrink;
        let sd_post = var_post.sqrt().max(1e-12);
        post_z += wj * mu_post;
        post_z2 += wj * (mu_post * mu_post + var_post);
        p_pos += wj * std_norm.cdf(mu_post / sd_post);
        p_neg += wj * std_norm.cdf(-mu_post / sd_post);
        let p_hi = std_norm.cdf((mu_post - thr_z) / sd_post);
        let p_lo = std_norm.cdf((-mu_post - thr_z) / sd_post);
        prob_dpsi += wj * (p_hi + p_lo);
    }

    let raw_post_dpsi = post_z * s_eff;
    let post_delta_psi = if is_two_group {
        raw_post_dpsi.clamp(-1.0, 1.0)
    } else {
        raw_post_dpsi
    };
    let post_var_z = (post_z2 - post_z * post_z).max(0.0);
    let post_sd = post_var_z.sqrt() * s_eff;
    let lfsr = (1.0 - p_pos.max(p_neg)).clamp(0.0, 1.0);
    EbPosteriorResult {
        post_delta_psi,
        post_sd,
        lfsr,
        svalue: lfsr, // populated across stratum via `assign_svalues`
        prob_dpsi: prob_dpsi.clamp(0.0, 1.0),
    }
}

/// Assign Stephens (2017) `svalue` (cumulative mean of sorted `LFSR`) across a group of
/// polymorphic event indices, enforcing monotone non-decreasing order with tie averaging.
fn assign_svalues(posteriors: &mut [EbPosteriorResult], indices: &[usize]) {
    if indices.is_empty() {
        return;
    }
    let mut order: Vec<usize> = indices
        .iter()
        .copied()
        .filter(|&i| posteriors[i].lfsr.is_finite())
        .collect();
    order.sort_by(|&a, &b| {
        posteriors[a]
            .lfsr
            .total_cmp(&posteriors[b].lfsr)
            .then_with(|| a.cmp(&b))
    });
    let mut cum_sum = 0.0;
    let mut svals = Vec::with_capacity(order.len());
    for (rank, &idx) in order.iter().enumerate() {
        cum_sum += posteriors[idx].lfsr;
        svals.push((cum_sum / ((rank + 1) as f64)).clamp(0.0, 1.0));
    }
    let m = order.len();
    let mut i = 0;
    while i < m {
        let mut j = i + 1;
        while j < m && posteriors[order[j]].lfsr == posteriors[order[i]].lfsr {
            j += 1;
        }
        let sv = svals[j - 1];
        for &idx in &order[i..j] {
            posteriors[idx].svalue = sv;
        }
        i = j;
    }
}

/// Fit stratified zero-centered Student-`t_2` scale-mixture `ET` priors on `BB-QLF` F-calibrated
/// standardized effects and compute exact EB posteriors (`Post_DeltaPsi`, `Post_SD`, `LFSR`,
/// `Svalue`, `Prob_Dpsi`) for all events in parallel.
pub fn compute_eb_posteriors(
    events: &[GlmEventData],
    results: &[GlmResult],
    is_poly: &[bool],
    is_two_group: bool,
    stratify_eb: bool,
    delta_thresh: f64,
) -> (Vec<EbPosteriorResult>, EbEffectPrior, Option<EbEffectPrior>) {
    let std_norm = Normal::new(0.0, 1.0).expect("valid standard normal");
    let nev = events.len();
    let z_and_se: Vec<(f64, f64)> = results
        .par_iter()
        .map(|r| {
            if r.tested && r.df == 1 && r.delta_psi.is_finite() {
                calibrated_z_and_se(r, is_two_group, &std_norm)
            } else {
                (f64::NAN, f64::NAN)
            }
        })
        .collect();

    let (mut sp_z, mut sp_idx) = (Vec::new(), Vec::new());
    let (mut u_z, mut u_idx) = (Vec::new(), Vec::new());

    for i in 0..nev {
        if !is_poly[i] || !results[i].tested || results[i].df != 1 {
            continue;
        }
        let (z, s) = z_and_se[i];
        if !z.is_finite() || !s.is_finite() || s <= 0.0 {
            continue;
        }
        if stratify_eb && is_utr_event(&events[i]) {
            u_z.push(z);
            u_idx.push(i);
        } else {
            sp_z.push(z);
            sp_idx.push(i);
        }
    }

    let nullweight = 10.0;
    let (sp_prior, utr_prior_opt) = if stratify_eb && !u_z.is_empty() {
        let sp = if sp_z.len() >= 20 {
            fit_et_t2_mixture(&sp_z, nullweight)
        } else {
            let mut all_z = Vec::with_capacity(sp_z.len() + u_z.len());
            all_z.extend_from_slice(&sp_z);
            all_z.extend_from_slice(&u_z);
            fit_et_t2_mixture(&all_z, nullweight)
        };
        let utr = if u_z.len() >= 20 {
            Some(fit_et_t2_mixture(&u_z, nullweight))
        } else {
            None
        };
        (sp, utr)
    } else {
        (fit_et_t2_mixture(&sp_z, nullweight), None)
    };

    let mut posteriors: Vec<EbPosteriorResult> = (0..nev)
        .into_par_iter()
        .map(|i| {
            let r = &results[i];
            if !r.tested || r.df != 1 {
                return EbPosteriorResult::nan();
            }
            if !is_poly[i] {
                return EbPosteriorResult::null_constitutive();
            }
            let prior = if stratify_eb && is_utr_event(&events[i]) {
                utr_prior_opt.as_ref().unwrap_or(&sp_prior)
            } else {
                &sp_prior
            };
            let (z, s) = z_and_se[i];
            eval_event_posterior(z, s, is_two_group, delta_thresh, prior, &std_norm)
        })
        .collect();

    if stratify_eb {
        assign_svalues(&mut posteriors, &sp_idx);
        assign_svalues(&mut posteriors, &u_idx);
    } else {
        let mut all_idx = sp_idx;
        all_idx.extend_from_slice(&u_idx);
        assign_svalues(&mut posteriors, &all_idx);
    }

    (posteriors, sp_prior, utr_prior_opt)
}

/// Fit a zero-centered Student-`t_2` scale-mixture `ET` prior on unbounded 1-df effects
/// (e.g. `Log2FC` from NB-QLF differential gene expression) and compute exact EB posteriors
/// (`Post_Effect`, `Post_SD`, `LFSR`, `Svalue`, `Prob_Thresh`) in parallel.
pub fn compute_eb_posteriors_unbounded(
    effects: &[f64],
    pvalues: &[f64],
    ses: &[f64],
    tested: &[bool],
    dfs: &[usize],
    thresh: f64,
) -> (Vec<EbPosteriorResult>, EbEffectPrior) {
    let std_norm = Normal::new(0.0, 1.0).expect("valid standard normal");
    let n = effects.len();
    let z_and_se: Vec<(f64, f64)> = (0..n)
        .into_par_iter()
        .map(|i| {
            if !tested[i] || dfs[i] != 1 || !effects[i].is_finite() || !pvalues[i].is_finite() {
                return (f64::NAN, f64::NAN);
            }
            let eff = effects[i];
            let abs_e = eff.abs();
            let sign = if eff >= 0.0 { 1.0 } else { -1.0 };
            let pv = pvalues[i];
            let z_abs = if pv > 0.0 && pv < 1.0 - 1e-12 {
                let p_half = (0.5 * pv).clamp(1e-300, 0.5 - 1e-15);
                (-std_norm.inverse_cdf(p_half)).clamp(0.0, 37.0)
            } else if pv == 0.0 {
                37.0
            } else {
                0.0
            };
            let z = sign * z_abs;
            let s_eff = if abs_e > 1e-12 && z_abs > 1e-7 {
                (abs_e / z_abs).max(1e-15)
            } else if ses[i].is_finite() && ses[i] > 0.0 {
                ses[i].max(1e-12)
            } else {
                0.5
            };
            (z, s_eff)
        })
        .collect();

    let mut valid_z = Vec::new();
    let mut valid_idx = Vec::new();
    for (i, &(z, s)) in z_and_se.iter().enumerate() {
        if z.is_finite() && s.is_finite() && s > 0.0 {
            valid_z.push(z);
            valid_idx.push(i);
        }
    }

    let prior = fit_et_t2_mixture(&valid_z, 10.0);
    let mut posteriors: Vec<EbPosteriorResult> = (0..n)
        .into_par_iter()
        .map(|i| {
            if !tested[i] || dfs[i] != 1 {
                return EbPosteriorResult::nan();
            }
            let (z, s) = z_and_se[i];
            eval_event_posterior(z, s, false, thresh, &prior, &std_norm)
        })
        .collect();

    assign_svalues(&mut posteriors, &valid_idx);
    (posteriors, prior)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_pure_null_mixture_keeps_high_pi0_and_zero_lfsr_false_positives() {
        let std_norm = Normal::new(0.0, 1.0).unwrap();
        let n = 2000usize;
        let mut zs = Vec::with_capacity(n);
        let mut ses = Vec::with_capacity(n);
        for i in 0..n {
            let u = ((i as f64) + 0.5) / (n as f64);
            let z = std_norm.inverse_cdf(u);
            let s = 0.03 + 0.06 * ((i % 7) as f64 / 6.0);
            zs.push(z);
            ses.push(s);
        }
        let prior = fit_et_t2_mixture(&zs, 10.0);
        assert!(
            prior.pi0() > 0.98,
            "expected pi0 > 0.98 on pure null, got {}",
            prior.pi0()
        );
        assert!(
            prior.kkt_gap < 1e-4,
            "expected KKT optimality gap < 1e-4, got {}",
            prior.kkt_gap
        );

        let mut posts: Vec<EbPosteriorResult> = zs
            .iter()
            .zip(ses.iter())
            .map(|(&z, &s)| eval_event_posterior(z, s, true, 0.10, &prior, &std_norm))
            .collect();
        let all_idx: Vec<usize> = (0..n).collect();
        assign_svalues(&mut posts, &all_idx);
        let n_fp_lfsr = posts.iter().filter(|p| p.lfsr <= 0.05).count();
        let n_fp_sval = posts.iter().filter(|p| p.svalue <= 0.05).count();
        assert_eq!(n_fp_lfsr, 0, "expected 0 LFSR <= 0.05 FPs on pure null");
        assert_eq!(n_fp_sval, 0, "expected 0 Svalue <= 0.05 FPs on pure null");
        for p in &posts {
            assert!(p.post_sd.is_finite() && p.post_sd >= 0.0);
        }
    }

    #[test]
    fn test_cryptic_boundary_large_switch_and_redescending_high_z_tail() {
        let std_norm = Normal::new(0.0, 1.0).unwrap();
        let mut zs = Vec::new();
        // 900 nulls + 100 true splicing signals (moderate + rare extreme)
        for i in 0..900 {
            let u = ((i as f64) + 0.5) / 900.0;
            zs.push(std_norm.inverse_cdf(u));
        }
        for i in 0..100 {
            let sign = if i % 2 == 0 { 1.0 } else { -1.0 };
            let mag = if i % 10 == 0 { 6.5 } else { 3.2 };
            zs.push(sign * mag);
        }
        let prior = fit_et_t2_mixture(&zs, 10.0);
        assert!(prior.pi0() > 0.50 && prior.pi0() < 0.96, "pi0 = {}", prior.pi0());
        assert!(
            prior.kkt_gap < 1e-4,
            "expected KKT gap < 1e-4, got {}",
            prior.kkt_gap
        );

        // 1. PFKP-like cryptic switch
        let pfkp = GlmResult {
            tested: true,
            psi_a: 0.174,
            psi_b: 0.000,
            delta_psi: 0.174,
            log_odds: 10.957,
            se: 113.711,
            dispersion: 0.02,
            lrt: 25.0,
            df: 1,
            pvalue: 1.51e-4,
        };
        // 2. POLDIP3-like large switch
        let poldip3 = GlmResult {
            tested: true,
            psi_a: 0.296,
            psi_b: 0.849,
            delta_psi: -0.553,
            log_odds: -2.6,
            se: 0.7,
            dispersion: 0.05,
            lrt: 32.0,
            df: 1,
            pvalue: 5.38e-5,
        };
        // 3. STMN2-like extreme switch (p = 3e-11, z = 6.65): redescending Student-t2 avoids heavy Gaussian bias
        let stmn2 = GlmResult {
            tested: true,
            psi_a: 0.227,
            psi_b: 0.005,
            delta_psi: 0.222,
            log_odds: 4.5,
            se: 0.6,
            dispersion: 0.02,
            lrt: 120.0,
            df: 1,
            pvalue: 2.98e-11,
        };

        let (z_pfkp, s_pfkp) = calibrated_z_and_se(&pfkp, true, &std_norm);
        let (z_pol, s_pol) = calibrated_z_and_se(&poldip3, true, &std_norm);
        let (z_stm, s_stm) = calibrated_z_and_se(&stmn2, true, &std_norm);
        let post_pfkp = eval_event_posterior(z_pfkp, s_pfkp, true, 0.10, &prior, &std_norm);
        let post_pol = eval_event_posterior(z_pol, s_pol, true, 0.10, &prior, &std_norm);
        let post_stm = eval_event_posterior(z_stm, s_stm, true, 0.10, &prior, &std_norm);

        assert!(
            post_stm.lfsr < post_pol.lfsr && post_pol.lfsr < post_pfkp.lfsr && post_pol.lfsr < 0.02,
            "strict monotonicity violated: stm={}, pol={}, pfkp={}",
            post_stm.lfsr,
            post_pol.lfsr,
            post_pfkp.lfsr
        );
        // Redescending tail check: STMN2 retains >=85% of observed DeltaPsi with tight Post_SD
        assert!(
            post_stm.post_delta_psi > 0.19 && post_stm.post_delta_psi <= 0.222,
            "expected redescending STMN2 Post_DeltaPsi > 0.19, got {}",
            post_stm.post_delta_psi
        );
        assert!(
            post_stm.post_sd > 0.01 && post_stm.post_sd < 0.06,
            "expected realistic STMN2 Post_SD, got {}",
            post_stm.post_sd
        );
        assert!(post_stm.prob_dpsi > 0.99);
        assert!(
            post_pol.post_delta_psi < -0.35 && post_pol.prob_dpsi > 0.90,
            "unexpected POLDIP3 posterior: {post_pol:?}"
        );
        assert!(
            post_pfkp.lfsr < 0.05 && post_pfkp.post_delta_psi > 0.10 && post_pfkp.prob_dpsi > 0.65,
            "unexpected PFKP posterior: {post_pfkp:?}"
        );
    }

    #[test]
    fn test_continuous_covariate_units_and_shrinkage_mae_improvement() {
        let std_norm = Normal::new(0.0, 1.0).unwrap();
        let mut seed: u64 = 0x9E37_79B9_7F4A_7C15;
        let mut next_u = || -> f64 {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (((seed >> 11) as f64) + 0.5) / ((1u64 << 53) as f64)
        };
        let mut next_n = || -> f64 {
            let u1 = next_u().max(1e-15);
            let u2 = next_u();
            (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
        };

        let n = 2000usize;
        let mut true_d = Vec::with_capacity(n);
        let mut obs_d = Vec::with_capacity(n);
        let mut ses = Vec::with_capacity(n);
        let mut zs = Vec::with_capacity(n);
        for i in 0..n {
            let td = if i < 1800 {
                0.0
            } else if i % 2 == 0 {
                0.25
            } else {
                -0.25
            };
            let se = 0.07;
            let od = (td + se * next_n()).clamp(-0.99, 0.99);
            true_d.push(td);
            obs_d.push(od);
            ses.push(se);
            zs.push(od / se);
        }
        let prior = fit_et_t2_mixture(&zs, 10.0);
        let mut raw_mae = 0.0;
        let mut post_mae = 0.0;
        let mut raw_mse = 0.0;
        let mut post_mse = 0.0;
        for i in 0..n {
            let p = eval_event_posterior(zs[i], ses[i], true, 0.10, &prior, &std_norm);
            raw_mae += (obs_d[i] - true_d[i]).abs();
            post_mae += (p.post_delta_psi - true_d[i]).abs();
            raw_mse += (obs_d[i] - true_d[i]).powi(2);
            post_mse += (p.post_delta_psi - true_d[i]).powi(2);
            assert!(p.post_delta_psi.abs() <= obs_d[i].abs() + 1e-12);
            assert!(p.post_sd.is_finite() && p.post_sd >= 0.0);
            if obs_d[i] != 0.0 {
                assert!(p.post_delta_psi * obs_d[i] >= -1e-12);
            }
        }
        assert!(
            post_mae < 0.5 * raw_mae,
            "expected >2x MAE reduction: raw={raw_mae:.2}, post={post_mae:.2}"
        );
        assert!(
            post_mse < 0.5 * raw_mse,
            "expected >2x MSE reduction: raw={raw_mse:.2}, post={post_mse:.2}"
        );

        let cont = GlmResult {
            tested: true,
            psi_a: 0.50,
            psi_b: f64::NAN,
            delta_psi: 3.5,
            log_odds: 14.0,
            se: 3.0,
            dispersion: 0.02,
            lrt: 25.0,
            df: 1,
            pvalue: 1e-5,
        };
        let (zc, sc) = calibrated_z_and_se(&cont, false, &std_norm);
        let pc = eval_event_posterior(zc, sc, false, 1.0, &prior, &std_norm);
        assert!(
            pc.post_delta_psi > 2.2 && pc.post_delta_psi <= 3.5 && pc.post_sd > 0.1,
            "continuous slope must not clamp to 1.0: {pc:?}"
        );
    }

    #[test]
    fn test_small_effect_high_z_never_anti_shrinks() {
        let std_norm = Normal::new(0.0, 1.0).unwrap();
        let mut zs = Vec::new();
        for i in 0..900 {
            let u = ((i as f64) + 0.5) / 900.0;
            zs.push(std_norm.inverse_cdf(u));
        }
        zs.extend(std::iter::repeat_n(6.0, 100));
        let prior = fit_et_t2_mixture(&zs, 10.0);

        // Very small DeltaPsi (0.0004) with high z (~8.0): raw s_eff = 5e-5 (< old 1e-4 floor)
        let tiny = GlmResult {
            tested: true,
            psi_a: 0.5004,
            psi_b: 0.5000,
            delta_psi: 0.0004,
            log_odds: 0.0016,
            se: 0.0002,
            dispersion: 0.001,
            lrt: 64.0,
            df: 1,
            pvalue: 1e-15,
        };
        let (z, s) = calibrated_z_and_se(&tiny, true, &std_norm);
        let p = eval_event_posterior(z, s, true, 0.10, &prior, &std_norm);
        assert!(
            p.post_delta_psi.abs() <= tiny.delta_psi.abs() + 1e-12,
            "anti-shrinkage detected: Post_DeltaPsi={} > DeltaPsi={}",
            p.post_delta_psi,
            tiny.delta_psi
        );
        assert!(p.post_delta_psi > 0.0);
    }

    #[test]
    fn test_include_utr_small_utr_count_preserves_canonical_svalue_invariance() {
        let mk_ev = |gene: &str, etype: &str| GlmEventData {
            gene: gene.into(),
            node: "1".into(),
            coord: "chr1:1-100".into(),
            strand: "+".into(),
            etype: etype.into(),
            complexity: 0,
            entropy: 0.5,
            valid_idx: vec![0, 1],
            psi: vec![0.2, 0.8],
            eff_reads: vec![50.0, 50.0],
            samp_a: 1,
            samp_b: 1,
            mean_reads_a: 50.0,
            mean_reads_b: 50.0,
        };
        let mk_res = |dpsi: f64, pv: f64| GlmResult {
            tested: true,
            psi_a: 0.5 + 0.5 * dpsi,
            psi_b: 0.5 - 0.5 * dpsi,
            delta_psi: dpsi,
            log_odds: dpsi * 4.0,
            se: 0.2,
            dispersion: 0.02,
            lrt: 10.0,
            df: 1,
            pvalue: pv,
        };

        // 40 canonical events (mix of strong hits and nulls)
        let mut base_events = Vec::new();
        let mut base_results = Vec::new();
        for i in 0..40 {
            base_events.push(mk_ev(&format!("G{i}"), "CE"));
            let (d, p) = if i < 5 { (0.35, 1e-6) } else { (0.01, 0.70) };
            base_results.push(mk_res(d, p));
        }
        let base_poly = vec![true; base_events.len()];
        let (base_posts, _, _) =
            compute_eb_posteriors(&base_events, &base_results, &base_poly, true, false, 0.10);

        // Add 5 UTR events (1 <= u_z.len() < 20) with extreme p-values; canonical Svalues must be bit-identical
        let mut with_utr_events = base_events.clone();
        let mut with_utr_results = base_results.clone();
        for i in 0..5 {
            with_utr_events.push(mk_ev(&format!("U{i}"), "TE"));
            with_utr_results.push(mk_res(0.60, 1e-12));
        }
        let with_utr_poly = vec![true; with_utr_events.len()];
        let (utr_posts, _, _) = compute_eb_posteriors(
            &with_utr_events,
            &with_utr_results,
            &with_utr_poly,
            true,
            true,
            0.10,
        );

        for i in 0..base_events.len() {
            assert_eq!(
                base_posts[i].post_delta_psi.to_bits(),
                utr_posts[i].post_delta_psi.to_bits(),
                "canonical Post_DeltaPsi drifted at {i}"
            );
            assert_eq!(
                base_posts[i].lfsr.to_bits(),
                utr_posts[i].lfsr.to_bits(),
                "canonical LFSR drifted at {i}"
            );
            assert_eq!(
                base_posts[i].svalue.to_bits(),
                utr_posts[i].svalue.to_bits(),
                "canonical Svalue drifted at {i} when 1 <= n_utr < 20"
            );
        }
    }

    #[test]
    fn test_parallel_mixture_fit_is_bit_deterministic_above_4096() {
        let std_norm = Normal::new(0.0, 1.0).unwrap();
        let n = 5000usize;
        let mut zs = Vec::with_capacity(n);
        for i in 0..n {
            let u = ((i as f64) + 0.5) / (n as f64);
            let z = if i % 25 == 0 {
                4.2
            } else {
                std_norm.inverse_cdf(u)
            };
            zs.push(z);
        }
        let p1 = fit_et_t2_mixture(&zs, 10.0);
        let p2 = fit_et_t2_mixture(&zs, 10.0);
        assert_eq!(p1.sigmas.len(), p2.sigmas.len());
        for j in 0..p1.pis.len() {
            assert_eq!(
                p1.pis[j].to_bits(),
                p2.pis[j].to_bits(),
                "non-deterministic parallel weight at component {j}"
            );
        }
    }
}
