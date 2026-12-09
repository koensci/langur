//! Numerical core for Beta-Binomial GLM: exact `trigamma`, continuous Beta-Binomial
//! log-likelihood, damped Fisher scoring (IRLS) with light ridge regularization,
//! dense `Matrix` with Cholesky & column-pivoted Householder QR, Cox-Reid APL,
//! 1D grid + golden-section dispersion maximizer, Empirical Bayes prior estimation
//! with Smyth finite-df log-chi2 bias correction, and Benjamini-Hochberg FDR.

use statrs::distribution::{ChiSquared, ContinuousCDF, FisherSnedecor};
use statrs::function::gamma::{digamma, ln_gamma};

/// `theta = log(M)` bounds matching `Whippet2.jl/src/diff_glm.jl`:
/// `M = exp(-4) ≈ 0.0183` (`phi ≈ 0.982`) to `M = exp(11.5) ≈ 98,715` (`phi ≈ 1e-5`).
pub const THETA_MIN: f64 = -4.0;
pub const THETA_MAX: f64 = 11.5;
pub const MU_EPS: f64 = 1e-9;

/// Lightweight row-major dense matrix (`rows × cols`) for small GLM design / Fisher matrices.
#[derive(Clone, Debug)]
pub struct Matrix {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<f64>,
}

impl Matrix {
    pub fn zeros(rows: usize, cols: usize) -> Self {
        Self {
            rows,
            cols,
            data: vec![0.0; rows * cols],
        }
    }

    pub fn from_row_major(rows: usize, cols: usize, data: Vec<f64>) -> Self {
        assert_eq!(data.len(), rows * cols);
        Self { rows, cols, data }
    }

    #[inline]
    pub fn get(&self, r: usize, c: usize) -> f64 {
        self.data[r * self.cols + c]
    }

    #[inline]
    pub fn set(&mut self, r: usize, c: usize, val: f64) {
        self.data[r * self.cols + c] = val;
    }

    #[inline]
    pub fn add_assign(&mut self, r: usize, c: usize, val: f64) {
        self.data[r * self.cols + c] += val;
    }

    pub fn fill(&mut self, val: f64) {
        self.data.fill(val);
    }

    /// Return column `c` as a freshly allocated `Vec<f64>`.
    pub fn col_vec(&self, c: usize) -> Vec<f64> {
        let mut out = Vec::with_capacity(self.rows);
        for r in 0..self.rows {
            out.push(self.get(r, c));
        }
        out
    }

    /// Build a new matrix from a list of equal-length columns.
    pub fn from_cols(rows: usize, cols_data: &[Vec<f64>]) -> Self {
        let cols = cols_data.len();
        let mut m = Self::zeros(rows, cols);
        for (c, col) in cols_data.iter().enumerate() {
            debug_assert_eq!(col.len(), rows);
            for (r, &v) in col.iter().enumerate() {
                m.set(r, c, v);
            }
        }
        m
    }
}

#[inline]
pub fn logistic(x: f64) -> f64 {
    if x >= 0.0 {
        1.0 / (1.0 + (-x).exp())
    } else {
        let ex = x.exp();
        ex / (1.0 + ex)
    }
}

#[inline]
pub fn logit(p: f64) -> f64 {
    let pc = p.clamp(MU_EPS, 1.0 - MU_EPS);
    (pc / (1.0 - pc)).ln()
}

/// Exact trigamma function `psi_1(x) = d^2/dx^2 ln Gamma(x)` for `x > 0`
/// to `< 1e-14` relative accuracy via recurrence to `x >= 8` + 7-term Bernoulli series.
#[inline]
pub fn trigamma(mut x: f64) -> f64 {
    if !x.is_finite() || x <= 0.0 {
        return f64::NAN;
    }
    let mut sum = 0.0;
    while x < 8.0 {
        sum += 1.0 / (x * x);
        x += 1.0;
    }
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    // Asymptotic Bernoulli expansion:
    // 1/x + 1/(2x^2) + 1/(6x^3) - 1/(30x^5) + 1/(42x^7) - 1/(30x^9) + 5/(66x^11) - 691/(2730x^13)
    let asymp = inv
        + 0.5 * inv2
        + inv
            * inv2
            * (1.0 / 6.0
                + inv2
                    * (-1.0 / 30.0
                        + inv2
                            * (1.0 / 42.0
                                + inv2
                                    * (-1.0 / 30.0
                                        + inv2 * (5.0 / 66.0 - (691.0 / 2730.0) * inv2)))));
    sum + asymp
}

/// Exact tetragamma function `psi_2(x) = d^3/dx^3 ln Gamma(x) < 0` for `x > 0`
/// to `< 1e-13` relative accuracy via recurrence to `x >= 8` + Bernoulli series.
#[inline]
pub fn tetragamma(mut x: f64) -> f64 {
    if !x.is_finite() || x <= 0.0 {
        return f64::NAN;
    }
    let mut sum = 0.0;
    while x < 8.0 {
        sum -= 2.0 / (x * x * x);
        x += 1.0;
    }
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    // Derivative of trigamma asymptotic expansion:
    // -1/x^2 - 1/x^3 - 1/(2x^4) + 1/(6x^6) - 1/(6x^8) + 3/(10x^10) - 5/(6x^12)
    let asymp = -inv2
        - inv2 * inv
        - 0.5 * inv2 * inv2
        + inv2
            * inv2
            * inv2
            * (1.0 / 6.0
                + inv2 * (-1.0 / 6.0 + inv2 * (0.3 - (5.0 / 6.0) * inv2)));
    sum + asymp
}

/// Exact inverse trigamma `x > 0` solving `trigamma(x) = y` for `y > 0`
/// (Smyth 2004 / `limma::trigammaInverse` convex Newton iteration on `1/trigamma(x) = 1/y`).
pub fn trigamma_inverse(y: f64) -> f64 {
    if !y.is_finite() || y <= 0.0 {
        return f64::NAN;
    }
    if y > 1e7 {
        return 1.0 / y.sqrt();
    }
    if y < 1e-6 {
        return 1.0 / y;
    }
    let mut x = 0.5 + 1.0 / y;
    for _ in 0..30 {
        let tri = trigamma(x);
        let tet = tetragamma(x);
        if !tri.is_finite() || !tet.is_finite() || tet == 0.0 {
            break;
        }
        let dif = tri * (1.0 - tri / y) / tet;
        x += dif;
        if x <= 0.0 {
            x = 1e-6;
        }
        if (-dif / x).abs() < 1e-12 {
            break;
        }
    }
    x
}

/// Exact median of `FisherSnedecor(d1, d2)` via monotone bisection on the survival function.
pub fn f_dist_median(d1: f64, d2: f64) -> f64 {
    let Ok(dist) = FisherSnedecor::new(d1, d2) else {
        return 1.0;
    };
    let mut lo = 0.0f64;
    let mut hi = 1.0f64;
    while dist.sf(hi) > 0.5 && hi < 1e6 {
        hi *= 2.0;
    }
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if dist.sf(mid) > 0.5 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Lower-triangular Cholesky decomposition `A = L L^T` for symmetric positive definite `p × p` matrix.
/// Returns `Some(L)` (row-major `p × p` lower triangular) or `None` if not positive definite.
pub fn cholesky_decompose(a: &Matrix) -> Option<Matrix> {
    let p = a.rows;
    debug_assert_eq!(a.cols, p);
    let mut l = Matrix::zeros(p, p);
    for i in 0..p {
        for j in 0..=i {
            let mut sum = a.get(i, j);
            for k in 0..j {
                sum -= l.get(i, k) * l.get(j, k);
            }
            if i == j {
                if !sum.is_finite() || sum <= 0.0 {
                    return None;
                }
                l.set(i, j, sum.sqrt());
            } else {
                let ljj = l.get(j, j);
                if ljj == 0.0 {
                    return None;
                }
                l.set(i, j, sum / ljj);
            }
        }
    }
    Some(l)
}

/// Solve `L L^T x = b` given lower-triangular Cholesky factor `L`.
pub fn cholesky_solve(l: &Matrix, b: &[f64]) -> Vec<f64> {
    let p = l.rows;
    let mut y = vec![0.0; p];
    for i in 0..p {
        let mut s = b[i];
        for (k, &yk) in y.iter().enumerate().take(i) {
            s -= l.get(i, k) * yk;
        }
        y[i] = s / l.get(i, i);
    }
    let mut x = vec![0.0; p];
    for i in (0..p).rev() {
        let mut s = y[i];
        for (k, &xk) in x.iter().enumerate().skip(i + 1) {
            s -= l.get(k, i) * xk;
        }
        x[i] = s / l.get(i, i);
    }
    x
}

/// Compute `log det(A) = 2 * sum_i ln(L[i, i])` from Cholesky factor `L`.
#[inline]
pub fn cholesky_logdet(l: &Matrix) -> f64 {
    let mut s = 0.0;
    for i in 0..l.rows {
        s += l.get(i, i).ln();
    }
    2.0 * s
}

/// Numerical rank of an `m × p` matrix via column-pivoted Householder QR decomposition
/// (matching Julia `qr(A, ColumnNorm())` rank tolerance `max(m, p) * eps * max(|diag(R)|, 1.0)`).
pub fn matrix_rank_pivoted_qr(a: &Matrix) -> usize {
    let m = a.rows;
    let p = a.cols;
    if m == 0 || p == 0 {
        return 0;
    }
    // Work in column-major layout for fast column swapping & Householder updates
    let mut cols: Vec<Vec<f64>> = (0..p).map(|c| a.col_vec(c)).collect();
    let kmax = m.min(p);
    let mut r_diag = Vec::with_capacity(kmax);

    for k in 0..kmax {
        // Pivot: choose column >= k with maximum residual 2-norm squared in rows k..m
        let mut best_c = k;
        let mut best_norm2 = -1.0f64;
        for (c, col) in cols.iter().enumerate().skip(k) {
            let n2: f64 = col[k..m].iter().map(|&v| v * v).sum();
            if n2 > best_norm2 {
                best_norm2 = n2;
                best_c = c;
            }
        }
        if best_c != k {
            cols.swap(k, best_c);
        }

        let norm = best_norm2.sqrt();
        if norm == 0.0 || !norm.is_finite() {
            r_diag.push(0.0);
            continue;
        }

        let x0 = cols[k][k];
        let alpha = if x0 >= 0.0 { -norm } else { norm };
        r_diag.push(alpha.abs());

        // Householder vector v stored in cols[k][k..m]
        let mut v = vec![0.0; m - k];
        v[0] = x0 - alpha;
        v[1..(m - k)].copy_from_slice(&cols[k][(k + 1)..m]);
        let v_norm2: f64 = v.iter().map(|&val| val * val).sum();
        if v_norm2 <= 1e-30 {
            continue;
        }
        let beta = 2.0 / v_norm2;

        // Apply reflection to remaining columns k..p
        for col in cols.iter_mut().skip(k) {
            let mut dot = 0.0;
            for (idx, &vi) in v.iter().enumerate() {
                dot += vi * col[k + idx];
            }
            let scale = beta * dot;
            for (idx, &vi) in v.iter().enumerate() {
                col[k + idx] -= scale * vi;
            }
        }
    }

    let rmax = r_diag.iter().copied().fold(0.0f64, f64::max);
    let tol = (m.max(p) as f64) * f64::EPSILON * rmax.max(1.0);
    r_diag.iter().filter(|&&d| d > tol).count()
}

/// Continuous Beta-Binomial log-likelihood (omitting constant log-binomial coefficient
/// that cancels identically across all `beta`/`M` derivatives and LRTs).
pub fn bb_loglik(k: &[f64], r: &[f64], n: &[f64], x: &Matrix, beta: &[f64], m_prec: f64) -> f64 {
    let m = k.len();
    let p = beta.len();
    let lg_m = ln_gamma(m_prec);
    let mut ll = 0.0;
    for j in 0..m {
        let mut eta = 0.0;
        let row_off = j * p;
        for c in 0..p {
            eta += x.data[row_off + c] * beta[c];
        }
        let mu = logistic(eta).clamp(MU_EPS, 1.0 - MU_EPS);
        let a = m_prec * mu;
        let b = m_prec * (1.0 - mu);
        ll += ln_gamma(k[j] + a) + ln_gamma(r[j] + b) - ln_gamma(n[j] + m_prec) + lg_m
            - ln_gamma(a)
            - ln_gamma(b);
    }
    ll
}

/// Saturated Beta-Binomial log-likelihood at fixed precision `M` with `mu_j = clamp(k_j / n_j)`.
pub fn bb_saturated_loglik(k: &[f64], r: &[f64], n: &[f64], m_prec: f64) -> f64 {
    let lg_m = ln_gamma(m_prec);
    let mut ll = 0.0;
    for j in 0..n.len() {
        let nj = n[j];
        if nj <= 0.0 {
            continue;
        }
        let mu = (k[j] / nj).clamp(MU_EPS, 1.0 - MU_EPS);
        let a = m_prec * mu;
        let b = m_prec * (1.0 - mu);
        ll += ln_gamma(k[j] + a) + ln_gamma(r[j] + b) - ln_gamma(nj + m_prec) + lg_m
            - ln_gamma(a)
            - ln_gamma(b);
    }
    ll
}

/// Fast damped IRLS Binomial GLM fit returning fitted means `mu_j` for Pass 1 MOM dispersion.
pub fn fit_binomial_beta(k: &[f64], r: &[f64], n: &[f64], x: &Matrix, ridge: f64) -> Vec<f64> {
    let m = x.rows;
    let p = x.cols;
    let mut beta = vec![0.0; p];
    if p >= 1 {
        let sk: f64 = k.iter().sum();
        let sn: f64 = n.iter().sum();
        if sn > 0.0 {
            beta[0] = logit((sk / sn).clamp(1e-4, 1.0 - 1e-4));
        }
    }

    let eval_obj = |b: &[f64]| -> f64 {
        let mut ll = 0.0;
        for j in 0..m {
            let row_off = j * p;
            let mut eta = 0.0;
            for c in 0..p {
                eta += x.data[row_off + c] * b[c];
            }
            let mu = logistic(eta).clamp(MU_EPS, 1.0 - MU_EPS);
            ll += k[j] * mu.ln() + r[j] * (1.0 - mu).ln();
        }
        let mut pv = 0.0;
        for (c, &bc) in b.iter().enumerate() {
            let lam = if c == 0 { ridge * 0.01 } else { ridge };
            pv += 0.5 * lam * bc * bc;
        }
        ll - pv
    };

    let mut g = vec![0.0; p];
    let mut h = Matrix::zeros(p, p);
    let mut beta_try = vec![0.0; p];
    let mut obj_cur = eval_obj(&beta);

    for _ in 0..20 {
        g.fill(0.0);
        h.fill(0.0);
        for j in 0..m {
            let row_off = j * p;
            let mut eta = 0.0;
            for c in 0..p {
                eta += x.data[row_off + c] * beta[c];
            }
            let mu = logistic(eta).clamp(MU_EPS, 1.0 - MU_EPS);
            let sc = k[j] - n[j] * mu;
            let wj = (n[j] * mu * (1.0 - mu)).max(1e-12);
            for c in 0..p {
                let xjc = x.data[row_off + c];
                g[c] += xjc * sc;
                let wx = wj * xjc;
                for d in c..p {
                    h.add_assign(c, d, wx * x.data[row_off + d]);
                }
            }
        }
        for c in 0..p {
            let lam = if c == 0 { ridge * 0.01 } else { ridge };
            g[c] -= lam * beta[c];
            h.add_assign(c, c, lam);
            for d in (c + 1)..p {
                let val = h.get(c, d);
                h.set(d, c, val);
            }
        }

        let chol_opt = cholesky_decompose(&h).or_else(|| {
            let mut h_reg = h.clone();
            let mut bump = 1e-6;
            for _ in 0..8 {
                for c in 0..p {
                    h_reg.set(c, c, h.get(c, c) + bump);
                }
                if let Some(l) = cholesky_decompose(&h_reg) {
                    return Some(l);
                }
                bump *= 10.0;
            }
            None
        });
        let Some(l_mat) = chol_opt else {
            break;
        };
        let mut step = cholesky_solve(&l_mat, &g);
        let max_step = step.iter().map(|v| v.abs()).fold(0.0f64, f64::max);
        if max_step > 5.0 {
            let sc = 5.0 / max_step;
            for v in &mut step {
                *v *= sc;
            }
        }

        let mut alpha = 1.0;
        let mut accepted = false;
        let mut obj_new = obj_cur;
        for _ in 0..15 {
            for c in 0..p {
                beta_try[c] = beta[c] + alpha * step[c];
            }
            obj_new = eval_obj(&beta_try);
            if obj_new.is_finite() && obj_new >= obj_cur - 1e-10 {
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
        let mut max_delta = 0.0f64;
        for c in 0..p {
            let d = (beta_try[c] - beta[c]).abs();
            if d > max_delta {
                max_delta = d;
            }
            beta[c] = beta_try[c];
        }
        obj_cur = obj_new;
        if max_delta < 1e-6 {
            break;
        }
    }

    let mut mus = Vec::with_capacity(m);
    for j in 0..m {
        let row_off = j * p;
        let mut eta = 0.0;
        for c in 0..p {
            eta += x.data[row_off + c] * beta[c];
        }
        mus.push(logistic(eta).clamp(1e-4, 1.0 - 1e-4));
    }
    mus
}

/// Result of fitting `beta` at fixed precision `M`.
#[derive(Clone, Debug)]
pub struct BetaFit {
    pub beta: Vec<f64>,
    pub loglik: f64,
    pub fisher_info: Matrix,
    pub converged: bool,
}

/// Fit `beta` for fixed precision `M` using damped Fisher scoring (IRLS) with light ridge
/// regularization for stability under complete separation (`0.0` vs `1.0` PSI).
#[allow(clippy::too_many_arguments)]
pub fn fit_bb_beta(
    k: &[f64],
    r: &[f64],
    n: &[f64],
    x: &Matrix,
    m_prec: f64,
    beta_init: Option<&[f64]>,
    ridge: f64,
    maxiter: usize,
    tol: f64,
) -> BetaFit {
    let m = x.rows;
    let p = x.cols;
    let mut beta = match beta_init {
        Some(init) => init.to_vec(),
        None => {
            let mut b = vec![0.0; p];
            if p >= 1 {
                let sk: f64 = k.iter().sum();
                let sn: f64 = n.iter().sum();
                if sn > 0.0 {
                    b[0] = logit((sk / sn).clamp(1e-4, 1.0 - 1e-4));
                }
            }
            b
        }
    };

    let pen_val = |b: &[f64]| -> f64 {
        let mut pv = 0.0;
        for (c, &bc) in b.iter().enumerate() {
            let lam = if c == 0 { ridge * 0.01 } else { ridge };
            pv += 0.5 * lam * bc * bc;
        }
        pv
    };

    let mut g = vec![0.0; p];
    let mut h = Matrix::zeros(p, p);
    let mut beta_try = vec![0.0; p];

    let mut ll_cur = bb_loglik(k, r, n, x, &beta, m_prec);
    let mut obj_cur = ll_cur - pen_val(&beta);
    let mut converged = false;

    for _iter in 0..maxiter {
        g.fill(0.0);
        h.fill(0.0);

        for j in 0..m {
            let row_off = j * p;
            let mut eta = 0.0;
            for c in 0..p {
                eta += x.data[row_off + c] * beta[c];
            }
            let mu = logistic(eta).clamp(MU_EPS, 1.0 - MU_EPS);
            let mu1 = mu * (1.0 - mu);
            let a = m_prec * mu;
            let b = m_prec * (1.0 - mu);

            let score_j =
                m_prec * mu1 * (digamma(k[j] + a) - digamma(a) - digamma(r[j] + b) + digamma(b));
            let t_term = (trigamma(a) - trigamma(k[j] + a)) + (trigamma(b) - trigamma(r[j] + b));
            // Exact observed negative Hessian weight `-d^2 ll_j / d(eta_j)^2` safeguarded by
            // the expected Fisher weight: adds the positive boundary curvature term
            // `-(1 - 2*mu)*score_j` while never collapsing below the Fisher weight.
            let w_fisher = (m_prec * m_prec * mu1 * mu1 * t_term).max(1e-12);
            let w_j = (w_fisher - (1.0 - 2.0 * mu) * score_j).max(w_fisher);

            for c in 0..p {
                let xjc = x.data[row_off + c];
                g[c] += xjc * score_j;
                let wx = w_j * xjc;
                for d in c..p {
                    h.add_assign(c, d, wx * x.data[row_off + d]);
                }
            }
        }

        for c in 0..p {
            let lam = if c == 0 { ridge * 0.01 } else { ridge };
            g[c] -= lam * beta[c];
            h.add_assign(c, c, lam);
            for d in (c + 1)..p {
                let val = h.get(c, d);
                h.set(d, c, val);
            }
        }

        // Cholesky solve with damped-diagonal fallback
        let step_opt = if let Some(l) = cholesky_decompose(&h) {
            Some(cholesky_solve(&l, &g))
        } else {
            let mut h_reg = h.clone();
            let mut bump = 1e-6;
            let mut res = None;
            for _ in 0..8 {
                for c in 0..p {
                    h_reg.set(c, c, h.get(c, c) + bump);
                }
                if let Some(l) = cholesky_decompose(&h_reg) {
                    res = Some(cholesky_solve(&l, &g));
                    break;
                }
                bump *= 10.0;
            }
            res
        };

        let Some(mut step) = step_opt else {
            break;
        };

        // Clamp extreme Newton step for stability
        let max_step = step.iter().map(|v| v.abs()).fold(0.0f64, f64::max);
        if max_step > 5.0 {
            let scale = 5.0 / max_step;
            for s in &mut step {
                *s *= scale;
            }
        }

        // Backtracking line search ensuring monotone ascent
        let mut alpha = 1.0;
        let mut accepted = false;
        let mut ll_new = ll_cur;
        let mut obj_new = obj_cur;
        for _ in 0..25 {
            for c in 0..p {
                beta_try[c] = beta[c] + alpha * step[c];
            }
            ll_new = bb_loglik(k, r, n, x, &beta_try, m_prec);
            obj_new = ll_new - pen_val(&beta_try);
            if obj_new.is_finite() && obj_new >= obj_cur - 1e-12 {
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }

        // If Newton direction failed backtracking (e.g. near clamping boundary), try normalized gradient ascent
        if !accepted {
            let g_norm = g.iter().map(|v| v * v).sum::<f64>().sqrt();
            if g_norm > 1e-12 && g_norm.is_finite() {
                let mut g_alpha = 1.0 / g_norm.max(1.0);
                for _ in 0..25 {
                    for c in 0..p {
                        beta_try[c] = beta[c] + g_alpha * g[c];
                    }
                    ll_new = bb_loglik(k, r, n, x, &beta_try, m_prec);
                    obj_new = ll_new - pen_val(&beta_try);
                    if obj_new.is_finite() && obj_new > obj_cur {
                        accepted = true;
                        break;
                    }
                    g_alpha *= 0.5;
                }
            }
        }

        if !accepted {
            let g_inf = g.iter().map(|v| v.abs()).fold(0.0f64, f64::max);
            converged = g_inf < 1e-4;
            break;
        }

        let mut max_delta = 0.0f64;
        for c in 0..p {
            let d = (beta_try[c] - beta[c]).abs();
            if d > max_delta {
                max_delta = d;
            }
            beta[c] = beta_try[c];
        }
        let d_obj = (obj_new - obj_cur).abs();
        ll_cur = ll_new;
        obj_cur = obj_new;

        if max_delta < tol || (d_obj < (tol * 0.01) * (1.0 + obj_cur.abs()) && alpha >= 0.25) {
            converged = true;
            break;
        }
    }

    // Recompute unpenalized Fisher information H at converged beta (for Cox-Reid logdet)
    h.fill(0.0);
    for j in 0..m {
        let row_off = j * p;
        let mut eta = 0.0;
        for c in 0..p {
            eta += x.data[row_off + c] * beta[c];
        }
        let mu = logistic(eta).clamp(MU_EPS, 1.0 - MU_EPS);
        let mu1 = mu * (1.0 - mu);
        let a = m_prec * mu;
        let b = m_prec * (1.0 - mu);
        let t_term = (trigamma(a) - trigamma(k[j] + a)) + (trigamma(b) - trigamma(r[j] + b));
        let w_j = (m_prec * m_prec * mu1 * mu1 * t_term).max(1e-12);
        for c in 0..p {
            let wx = w_j * x.data[row_off + c];
            for d in c..p {
                h.add_assign(c, d, wx * x.data[row_off + d]);
            }
        }
    }
    for c in 0..p {
        for d in (c + 1)..p {
            let val = h.get(c, d);
            h.set(d, c, val);
        }
    }

    BetaFit {
        beta,
        loglik: ll_cur,
        fisher_info: h,
        converged,
    }
}

/// Cox-Reid Adjusted Profile Log-Likelihood at `theta = log(M)`:
/// `APL(theta) = ll(beta_hat(theta), exp(theta)) - 0.5 * logdet(X' W X + 1e-8 I)`.
pub fn bb_cox_reid_apl(
    k: &[f64],
    r: &[f64],
    n: &[f64],
    x: &Matrix,
    theta: f64,
    beta_init: Option<&[f64]>,
    ridge: f64,
) -> (f64, Vec<f64>) {
    let m_prec = theta.exp();
    let fit = fit_bb_beta(k, r, n, x, m_prec, beta_init, ridge, 40, 1e-8);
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

/// 1D maximizer on `[lo, hi]` via coarse grid search + golden-section refinement.
pub fn maximize_theta<F: FnMut(f64) -> f64>(
    mut f: F,
    lo: f64,
    hi: f64,
    ngrid: usize,
    tol: f64,
) -> (f64, f64) {
    let ngrid = ngrid.max(3);
    let mut grid = Vec::with_capacity(ngrid);
    let step = (hi - lo) / ((ngrid - 1) as f64);
    for i in 0..ngrid {
        grid.push(lo + (i as f64) * step);
    }

    let mut best_t = lo;
    let mut best_v = f64::NEG_INFINITY;
    let mut best_idx = 0usize;
    for (i, &t) in grid.iter().enumerate() {
        let v = f(t);
        if v > best_v {
            best_v = v;
            best_t = t;
            best_idx = i;
        }
    }

    let mut a = if best_idx > 0 { grid[best_idx - 1] } else { lo };
    let mut b = if best_idx + 1 < ngrid {
        grid[best_idx + 1]
    } else {
        hi
    };

    const INVPHI: f64 = 0.618_033_988_749_894_9;
    const INVPHI2: f64 = 0.381_966_011_250_105_1;

    let mut h = b - a;
    let mut c = a + INVPHI2 * h;
    let mut d = a + INVPHI * h;
    let mut fc = f(c);
    let mut fd = f(d);

    for _ in 0..35 {
        if (b - a) < tol {
            break;
        }
        if fc > fd {
            b = d;
            d = c;
            fd = fc;
            h = b - a;
            c = a + INVPHI2 * h;
            fc = f(c);
        } else {
            a = c;
            c = d;
            fc = fd;
            h = b - a;
            d = a + INVPHI * h;
            fd = f(d);
        }
    }

    let t_opt = 0.5 * (a + b);
    let v_opt = f(t_opt);
    if best_v > v_opt {
        (best_t, best_v)
    } else {
        (t_opt, v_opt)
    }
}

/// Estimate raw Cox-Reid dispersion `theta_hat = log(M_hat)` and its local sampling variance
/// `1 / (-APL''(theta_hat))` via 3-point finite difference if interior.
pub fn estimate_raw_theta(
    k: &[f64],
    r: &[f64],
    n: &[f64],
    x: &Matrix,
    ridge: f64,
) -> (f64, bool, f64) {
    let mut beta_warm: Option<Vec<f64>> = None;
    let mut eval_apl = |th: f64| -> f64 {
        let (val, b) = bb_cox_reid_apl(k, r, n, x, th, beta_warm.as_deref(), ridge);
        if b.iter().all(|v| v.is_finite() && v.abs() < 10.0) {
            beta_warm = Some(b);
        } else {
            beta_warm = None;
        }
        val
    };

    let (th_hat, apl_hat) = maximize_theta(&mut eval_apl, THETA_MIN, THETA_MAX, 9, 2e-3);
    let is_interior = th_hat > (THETA_MIN + 0.05) && th_hat < (THETA_MAX - 0.05);
    let mut samp_var = f64::NAN;
    if is_interior {
        let h = 0.1;
        let v_lo = eval_apl(th_hat - h);
        let v_hi = eval_apl(th_hat + h);
        let curv = -(v_hi - 2.0 * apl_hat + v_lo) / (h * h);
        if curv > 1e-4 {
            samp_var = 1.0 / curv;
        }
    }
    (th_hat, is_interior, samp_var)
}

/// Estimate Empirical Bayes MAP shrunk `theta = log(M)` under `Normal(prior_mu, prior_var)`.
pub fn estimate_eb_theta(
    k: &[f64],
    r: &[f64],
    n: &[f64],
    x: &Matrix,
    prior_mu: f64,
    prior_var: f64,
    ridge: f64,
) -> f64 {
    let mut beta_warm: Option<Vec<f64>> = None;
    let inv_2v = 0.5 / prior_var;
    let mut eval_post = |th: f64| -> f64 {
        let (val, b) = bb_cox_reid_apl(k, r, n, x, th, beta_warm.as_deref(), ridge);
        if b.iter().all(|v| v.is_finite() && v.abs() < 10.0) {
            beta_warm = Some(b);
        } else {
            beta_warm = None;
        }
        let diff = th - prior_mu;
        val - diff * diff * inv_2v
    };
    let (th_map, _) = maximize_theta(&mut eval_post, THETA_MIN, THETA_MAX, 9, 2e-3);
    th_map
}

pub fn median_in_place(vals: &mut [f64]) -> f64 {
    if vals.is_empty() {
        return f64::NAN;
    }
    vals.sort_by(|a, b| a.total_cmp(b));
    let n = vals.len();
    if n % 2 == 1 {
        vals[n / 2]
    } else {
        0.5 * (vals[n / 2 - 1] + vals[n / 2])
    }
}

/// Fit genome-wide Empirical Bayes prior `Normal(mu_theta, var_theta)` across raw event estimates,
/// applying the exact Smyth finite-df `log(median(Chisq(d_res)) / d_res)` median bias correction.
pub fn fit_eb_dispersion_prior(
    raw_thetas: &[f64],
    is_interior: &[bool],
    samp_vars: &[f64],
    res_dfs: &[usize],
) -> (f64, f64, usize) {
    let mut interior_th = Vec::new();
    let mut interior_sv = Vec::new();
    let mut interior_df = Vec::new();
    let mut all_valid = Vec::new();
    let has_dfs = res_dfs.len() == raw_thetas.len();

    for i in 0..raw_thetas.len() {
        let t = raw_thetas[i];
        if !t.is_finite() {
            continue;
        }
        all_valid.push(t);
        if is_interior[i] {
            interior_th.push(t);
            if samp_vars[i].is_finite() {
                interior_sv.push(samp_vars[i]);
            }
            if has_dfs && res_dfs[i] >= 1 {
                interior_df.push(res_dfs[i] as f64);
            }
        }
    }

    let mut bias_corr = 0.0;
    let mut smyth_var = f64::INFINITY;
    if !interior_df.is_empty() {
        let med_df = median_in_place(&mut interior_df).max(1.0);
        if let Ok(chisq) = ChiSquared::new(med_df) {
            bias_corr = (chisq.inverse_cdf(0.5) / med_df).ln();
        }
        let tg = trigamma(0.5 * med_df);
        if tg.is_finite() && tg > 0.0 {
            smyth_var = tg;
        }
    }

    if interior_th.len() >= 20 {
        let n_used = interior_th.len();
        let raw_med = median_in_place(&mut interior_th);
        let mu_prior = (raw_med + bias_corr).clamp(THETA_MIN, THETA_MAX);
        let mut abs_dev: Vec<f64> = interior_th.iter().map(|&x| (x - raw_med).abs()).collect();
        let mad = median_in_place(&mut abs_dev);
        let obs_sd = 1.4826 * mad;
        // Subtract the Smyth (2004) finite-df sampling variance `trigamma(d_res / 2)` (capped by
        // median local APL curvature variance when smaller) rather than uncensored local Laplace
        // variance alone, which over-subtracts at small d_res due to upper-boundary censoring and
        // collapses `var_prior` to the floor on heterogeneous human cohorts.
        let med_sv = if interior_sv.is_empty() {
            smyth_var
        } else {
            median_in_place(&mut interior_sv).min(smyth_var)
        };
        let noise_var = if med_sv.is_finite() { med_sv } else { 0.0 };
        let var_prior = (obs_sd * obs_sd - noise_var).clamp(0.08, 9.0);
        (mu_prior, var_prior, n_used)
    } else if all_valid.len() >= 10 {
        let n_used = all_valid.len();
        let raw_med = median_in_place(&mut all_valid);
        let mu_prior = (raw_med + bias_corr).clamp(THETA_MIN, THETA_MAX);
        let mut abs_dev: Vec<f64> = all_valid.iter().map(|&x| (x - raw_med).abs()).collect();
        let mad = median_in_place(&mut abs_dev);
        let obs_sd = 1.4826 * mad;
        let var_prior = (obs_sd * obs_sd).clamp(0.25, 9.0);
        (mu_prior, var_prior, n_used)
    } else {
        // Weakly informative fallback prior (M ≈ 20 => phi ≈ 0.047)
        (3.0, 4.0, all_valid.len())
    }
}

/// 3-pass Huber IRLS robust linear regression `y ~ a + b * x`.
/// Falls back to flat `(median(y), 0.0)` when `xs` has near-zero variance or `< 3` points.
pub fn robust_huber_linreg(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len().min(ys.len());
    if n == 0 {
        return (0.0, 0.0);
    }
    if n < 3 {
        let mut yv = ys[..n].to_vec();
        return (median_in_place(&mut yv), 0.0);
    }
    let nf = n as f64;
    let mx = xs[..n].iter().sum::<f64>() / nf;
    let my = ys[..n].iter().sum::<f64>() / nf;
    let mut vx = 0.0;
    let mut cov = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        vx += dx * dx;
        cov += dx * (ys[i] - my);
    }
    if vx < 1e-8 * nf {
        let mut yv = ys[..n].to_vec();
        return (median_in_place(&mut yv), 0.0);
    }
    let mut b = cov / vx;
    let mut a = my - b * mx;
    let mut abs_res = vec![0.0; n];
    for _ in 0..3 {
        for i in 0..n {
            abs_res[i] = (ys[i] - (a + b * xs[i])).abs();
        }
        let mut sorted_res = abs_res.clone();
        let scale = (1.4826 * median_in_place(&mut sorted_res)).max(1e-3);
        let c_h = 1.345 * scale;
        let (mut sw, mut swx, mut swy, mut swxx, mut swxy) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for i in 0..n {
            let r = abs_res[i];
            let w = if r <= c_h { 1.0 } else { c_h / r };
            let xi = xs[i];
            let yi = ys[i];
            sw += w;
            swx += w * xi;
            swy += w * yi;
            swxx += w * xi * xi;
            swxy += w * xi * yi;
        }
        let det = sw * swxx - swx * swx;
        if det <= 1e-12 {
            break;
        }
        a = (swxx * swy - swx * swxy) / det;
        b = (sw * swxy - swx * swy) / det;
    }
    (a, b)
}

/// Fitted mean-depth Beta-Binomial dispersion trend `theta_trend(ln_n) = intercept + slope * ln_n`.
#[derive(Copy, Clone, Debug)]
pub struct DispersionTrendPrior {
    pub intercept: f64,
    pub slope: f64,
    pub med_ln_n: f64,
    pub n_used: usize,
}

impl DispersionTrendPrior {
    #[inline]
    pub fn eval_theta(&self, ln_n: f64) -> f64 {
        (self.intercept + self.slope * ln_n).clamp(THETA_MIN, THETA_MAX)
    }
}

/// Compute a symmetric winsorized mean (clamping the lowest and highest `frac` fraction of
/// sorted values to the boundary order statistics) for robust unbiased-tail aggregation.
/// Returns `NaN` if `vals` is empty or contains any `NaN`.
pub fn winsorized_mean_in_place(vals: &mut [f64], frac: f64) -> f64 {
    let n = vals.len();
    if n == 0 || vals.iter().any(|v| v.is_nan()) {
        return f64::NAN;
    }
    vals.sort_by(|a, b| a.total_cmp(b));
    let k = (((n as f64) * frac.clamp(0.0, 0.45)).floor() as usize).min((n - 1) / 2);
    let mut sum = if k > 0 {
        let lo = vals[k];
        let hi = vals[n - 1 - k];
        (k as f64) * (lo + hi)
    } else {
        0.0
    };
    for &v in &vals[k..(n - k)] {
        sum += v;
    }
    sum / (n as f64)
}

/// Exact analytical MAD of `log(F(d1, d2))` via bisection on
/// `F_{d1,d2}(exp(m + h)) - F_{d1,d2}(exp(m - h)) = 0.5`, where `m = ln(median(F(d1, d2)))`.
#[inline]
pub fn exact_log_f_mad(d1: f64, d2: f64) -> f64 {
    if !d1.is_finite() || !d2.is_finite() || d1 <= 0.0 || d2 <= 0.0 {
        return f64::NAN;
    }
    let d1_c = d1.max(1.0);
    let d2_c = d2.max(1.0);
    let Ok(fdist) = FisherSnedecor::new(d1_c, d2_c) else {
        return f64::NAN;
    };
    // Use bounded-bisection `f_dist_median` (immune to `statrs::inv_beta_reg` hangs at extreme df)
    let med = f_dist_median(d1_c, d2_c);
    if !med.is_finite() || med <= 0.0 {
        return f64::NAN;
    }
    let log_med = med.ln();
    let sd_est = (trigamma(0.5 * d1_c) + trigamma(0.5 * d2_c)).sqrt();
    let mut lo = 0.0f64;
    let mut hi = (2.5 * sd_est).max(1.0);
    while fdist.cdf((log_med + hi).exp()) - fdist.cdf((log_med - hi).exp()) < 0.5 && hi < 30.0 {
        hi *= 2.0;
    }
    for _ in 0..32 {
        let mid = 0.5 * (lo + hi);
        let mass = fdist.cdf((log_med + mid).exp()) - fdist.cdf((log_med - mid).exp());
        if mass < 0.5 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Invert `exact_log_f_mad(d_res, d0) == raw_mad` over `d0 in [1.0, 20.0]`.
///
/// Because `MAD(log F(d_res, d0))` is strictly decreasing in `d0`, exact bisection matches the
/// true skewed finite-df distribution of `log(s_g^2)` at EVERY `(d_res, d0)` without relying on
/// the Normal `1.4826 * MAD` conversion factor (which underestimates `SD(log chi2_2/2)` by 21.5%
/// and overestimates `d0` on heterogeneous `2v2` cohorts).
#[inline]
pub fn invert_log_f_mad_d0(d_res: f64, raw_mad: f64) -> (f64, f64) {
    if !d_res.is_finite() || d_res <= 0.0 || !raw_mad.is_finite() {
        return (10.0, trigamma(5.0).max(1e-4));
    }
    let d1 = d_res.max(1.0);
    let mad_hi_d0 = exact_log_f_mad(d1, 20.0);
    let mad_lo_d0 = exact_log_f_mad(d1, 1.0);
    let d0 = if !mad_hi_d0.is_finite() || !mad_lo_d0.is_finite() {
        10.0
    } else if raw_mad <= mad_hi_d0 {
        20.0
    } else if raw_mad >= mad_lo_d0 {
        1.0
    } else {
        // Bisect in `log(d0)` for uniform relative precision across `[1.0, 20.0]`
        let mut lo = (1.0f64).ln();
        let mut hi = (20.0f64).ln();
        for _ in 0..24 {
            let mid = 0.5 * (lo + hi);
            let m = exact_log_f_mad(d1, mid.exp());
            if m > raw_mad {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        (0.5 * (lo + hi)).exp().clamp(1.0, 20.0)
    };
    let excess = trigamma(0.5 * d0).max(1e-4);
    (d0, excess)
}

/// Fit robust depth-dependent Beta-Binomial precision trend `theta(ln_n) = a + b * ln_n`
/// from Pass-1 **unclamped** within-design Binomial MOM overdispersions `phi_mom = (s2_bin - 1) / (mean_n - 1)`.
///
/// Aggregating unclamped `phi_mom` per depth bin via a 5% winsorized mean avoids BOTH:
/// - left-truncation inflation (dropping `s2_bin <= 1.05` events), and
/// - finite-df median zero-collapse whenever `(n - 1) * phi < 0.19`.
pub fn fit_depth_dispersion_trend_from_phi(
    ln_ns: &[f64],
    phi_moms: &[f64],
) -> DispersionTrendPrior {
    let mut pairs: Vec<(f64, f64)> = ln_ns
        .iter()
        .zip(phi_moms.iter())
        .filter_map(|(&x, &p)| {
            if x.is_finite() && p.is_finite() {
                Some((x, p))
            } else {
                None
            }
        })
        .collect();
    let n = pairs.len();
    if n < 5 {
        return DispersionTrendPrior {
            intercept: 3.0,
            slope: 0.0,
            med_ln_n: (50.0f64).ln(),
            n_used: n,
        };
    }
    // Stable sort strictly by `ln_n` (NEVER tie-break by `phi_mom`, which would sort equal-depth
    // events into quantiles and turn binned means back into medians!).
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let med_x = if n % 2 == 1 {
        pairs[n / 2].0
    } else {
        0.5 * (pairs[n / 2 - 1].0 + pairs[n / 2].0)
    };

    if n >= 60 && (pairs[n - 1].0 - pairs[0].0) > 1e-4 {
        let n_bins = (n / 120).clamp(3, 12);
        let mut bin_xs = Vec::with_capacity(n_bins);
        let mut bin_thetas = Vec::with_capacity(n_bins);
        for b in 0..n_bins {
            let start = (b * n) / n_bins;
            let end = ((b + 1) * n) / n_bins;
            if start >= end {
                continue;
            }
            let slice = &pairs[start..end];
            let m = slice.len();
            let bx = if m % 2 == 1 {
                slice[m / 2].0
            } else {
                0.5 * (slice[m / 2 - 1].0 + slice[m / 2].0)
            };
            let mut phis: Vec<f64> = slice.iter().map(|&(_, p)| p).collect();
            let b_phi = winsorized_mean_in_place(&mut phis, 0.05).clamp(1e-5, 0.95);
            let b_theta = ((1.0 - b_phi) / b_phi).ln().clamp(THETA_MIN, THETA_MAX);
            bin_xs.push(bx);
            bin_thetas.push(b_theta);
        }
        if bin_xs.len() >= 3 {
            let (a_raw, b_raw) = robust_huber_linreg(&bin_xs, &bin_thetas);
            let slope = b_raw.clamp(0.0, 1.2);
            let mut res: Vec<f64> = bin_xs
                .iter()
                .zip(bin_thetas.iter())
                .map(|(&x, &y)| y - slope * x)
                .collect();
            let intercept = if (slope - b_raw).abs() < 1e-9 {
                a_raw
            } else {
                median_in_place(&mut res)
            };
            return DispersionTrendPrior {
                intercept,
                slope,
                med_ln_n: med_x,
                n_used: n,
            };
        }
    }

    let mut phis: Vec<f64> = pairs.iter().map(|&(_, p)| p).collect();
    let phi_pool = winsorized_mean_in_place(&mut phis, 0.05).clamp(1e-5, 0.95);
    let theta_pool = ((1.0 - phi_pool) / phi_pool)
        .ln()
        .clamp(THETA_MIN, THETA_MAX);
    DispersionTrendPrior {
        intercept: theta_pool,
        slope: 0.0,
        med_ln_n: med_x,
        n_used: n,
    }
}

/// Fit robust depth-dependent Beta-Binomial precision trend `theta(ln_n) = a + b * ln_n`
/// from Pass 1 within-design MOM precision estimates.
pub fn fit_depth_dispersion_trend(ln_ns: &[f64], thetas: &[f64]) -> DispersionTrendPrior {
    let mut xs = Vec::new();
    let mut ys = Vec::new();
    for (&x, &y) in ln_ns.iter().zip(thetas.iter()) {
        if x.is_finite() && y.is_finite() {
            xs.push(x);
            ys.push(y);
        }
    }
    let n = xs.len();
    if n >= 20 {
        let mut xs_med = xs.clone();
        let med_x = median_in_place(&mut xs_med);
        let (a_raw, b_raw) = robust_huber_linreg(&xs, &ys);
        let slope = b_raw.clamp(0.0, 1.2);
        // Re-center intercept via residual median at the clamped slope
        let mut res: Vec<f64> = xs
            .iter()
            .zip(ys.iter())
            .map(|(&x, &y)| y - slope * x)
            .collect();
        let intercept = if (slope - b_raw).abs() < 1e-9 {
            a_raw
        } else {
            median_in_place(&mut res)
        };
        DispersionTrendPrior {
            intercept,
            slope,
            med_ln_n: med_x,
            n_used: n,
        }
    } else if n >= 5 {
        let mut xs_med = xs.clone();
        let med_x = median_in_place(&mut xs_med);
        let mut ys_med = ys.clone();
        let med_y = median_in_place(&mut ys_med).clamp(THETA_MIN, THETA_MAX);
        DispersionTrendPrior {
            intercept: med_y,
            slope: 0.0,
            med_ln_n: med_x,
            n_used: n,
        }
    } else {
        // Weakly informative fallback (M ≈ 20 => phi ≈ 0.047)
        DispersionTrendPrior {
            intercept: 3.0,
            slope: 0.0,
            med_ln_n: (50.0f64).ln(),
            n_used: n,
        }
    }
}

/// Fitted Smyth Empirical Bayes Quasi-Likelihood dispersion prior across residual deviances `s_g^2`.
#[derive(Copy, Clone, Debug)]
pub struct QlDispersionPrior {
    /// Trend intercept for `log(s0^2(ln_n))` (already shifted by `-log(median(F(d_med, d0)))`).
    pub log_s0_intercept: f64,
    /// Trend slope for `log(s0^2(ln_n))` vs `ln(mean_eff_reads)`.
    pub log_s0_slope: f64,
    /// Prior degrees of freedom `d0` from exact `2 * trigamma_inverse(excess_var)`.
    pub df_prior: f64,
    /// Estimated true excess log-QL-dispersion variance `Var(log s_g^2) - trigamma(d_res / 2)`.
    pub excess_var: f64,
    /// Median `ln(mean_eff_reads)` of events used to fit the prior.
    pub med_ln_n: f64,
    /// Number of positive-deviance polymorphic events used.
    pub n_used: usize,
}

impl QlDispersionPrior {
    #[inline]
    pub fn eval_s0_sq(&self, ln_n: f64) -> f64 {
        (self.log_s0_intercept + self.log_s0_slope * ln_n)
            .exp()
            .clamp(0.05, 20.0)
    }
}

/// Fit Smyth Empirical Bayes Quasi-Likelihood prior `(s0^2(ln_n), d0)` on Beta-Binomial
/// residual deviances `s_g^2 = D_g / d_eff` using Huber depth trend, exact `trigamma_inverse`,
/// and exact `F(d_med, d0)` median debiasing. Restricts prior estimation to well-supported
/// events (`ln_n >= ln(5)` and high `d_eff`) when available so 1-read and sparse-df events
/// cannot distort `d0`.
pub fn fit_ql_dispersion_prior(
    ln_ns: &[f64],
    s2_vals: &[f64],
    res_dfs: &[usize],
) -> QlDispersionPrior {
    let max_df = res_dfs
        .iter()
        .enumerate()
        .filter(|&(i, &df)| df >= 1 && s2_vals[i].is_finite() && s2_vals[i] > 1e-4)
        .map(|(_, &df)| df)
        .max()
        .unwrap_or(0);
    let min_df_hi = ((0.75 * (max_df as f64)).floor() as usize).max(1);
    let min_ln_n = (5.0f64).ln();

    let mut xs = Vec::new();
    let mut log_s2 = Vec::new();
    let mut dfs = Vec::new();
    for i in 0..s2_vals.len() {
        let x = ln_ns[i];
        let s2 = s2_vals[i];
        let df = res_dfs[i];
        if x.is_finite()
            && x >= min_ln_n
            && s2.is_finite()
            && s2 > 1e-4
            && df >= min_df_hi
        {
            xs.push(x);
            log_s2.push(s2.ln());
            dfs.push(df as f64);
        }
    }
    // Fallback to all positive-deviance events if cohort is shallow or small
    if xs.len() < 20 {
        xs.clear();
        log_s2.clear();
        dfs.clear();
        for i in 0..s2_vals.len() {
            let x = ln_ns[i];
            let s2 = s2_vals[i];
            let df = res_dfs[i];
            if x.is_finite() && s2.is_finite() && s2 > 1e-4 && df >= 1 {
                xs.push(x);
                log_s2.push(s2.ln());
                dfs.push(df as f64);
            }
        }
    }
    let n = xs.len();
    if n >= 20 {
        let mut xs_med = xs.clone();
        let med_x = median_in_place(&mut xs_med);
        let med_df = median_in_place(&mut dfs).max(1.0);
        let (qa_raw, qb_raw) = robust_huber_linreg(&xs, &log_s2);
        let qb = qb_raw.clamp(-0.5, 0.5);
        let mut resid: Vec<f64> = xs
            .iter()
            .zip(log_s2.iter())
            .map(|(&x, &y)| y - (qa_raw + qb * x))
            .collect();
        let med_r = median_in_place(&mut resid);
        let mut abs_dev: Vec<f64> = resid.iter().map(|&r| (r - med_r).abs()).collect();
        let raw_mad = median_in_place(&mut abs_dev);
        let (d0, excess) = invert_log_f_mad_d0(med_df, raw_mad);
        let log_f_med = f_dist_median(med_df, d0).max(1e-12).ln();
        QlDispersionPrior {
            log_s0_intercept: qa_raw + med_r - log_f_med,
            log_s0_slope: qb,
            df_prior: d0,
            excess_var: excess,
            med_ln_n: med_x,
            n_used: n,
        }
    } else {
        // Safe neutral fallback for tiny synthetic cohorts (< 20 polymorphic events)
        QlDispersionPrior {
            log_s0_intercept: 0.0,
            log_s0_slope: 0.0,
            df_prior: 10.0,
            excess_var: 0.2,
            med_ln_n: (50.0f64).ln(),
            n_used: n,
        }
    }
}

/// Benjamini-Hochberg FDR adjustment preserving `NaN` entries identically.
pub fn bh_fdr(pvals: &[f64]) -> Vec<f64> {
    let n = pvals.len();
    let mut fdr = vec![f64::NAN; n];
    let mut valid_idx: Vec<usize> = pvals
        .iter()
        .enumerate()
        .filter(|(_, &p)| p.is_finite())
        .map(|(i, _)| i)
        .collect();
    let m = valid_idx.len();
    if m == 0 {
        return fdr;
    }

    valid_idx.sort_by(|&a, &b| pvals[a].total_cmp(&pvals[b]));
    let mut running_min = 1.0f64;
    for rank_0 in (0..m).rev() {
        let idx = valid_idx[rank_0];
        let rank = (rank_0 + 1) as f64;
        let q = pvals[idx] * ((m as f64) / rank);
        if q < running_min {
            running_min = q;
        }
        fdr[idx] = running_min.clamp(0.0, 1.0);
    }
    fdr
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_trigamma_high_accuracy() {
        // Known exact values: trigamma(1) = pi^2 / 6, trigamma(2) = pi^2/6 - 1, trigamma(0.5) = pi^2 / 2
        let pi2 = std::f64::consts::PI * std::f64::consts::PI;
        assert!((trigamma(1.0) - pi2 / 6.0).abs() < 1e-13);
        assert!((trigamma(2.0) - (pi2 / 6.0 - 1.0)).abs() < 1e-13);
        assert!((trigamma(0.5) - pi2 / 2.0).abs() < 1e-13);
        // Check recurrence trigamma(x) - trigamma(x + 1) == 1 / x^2 at x = 10.5
        let x = 10.5;
        assert!(((trigamma(x) - trigamma(x + 1.0)) - 1.0 / (x * x)).abs() < 1e-14);
    }

    #[test]
    fn test_pivoted_qr_rank_and_cholesky() {
        // Rank-2 matrix with 3 columns (col 3 = col 1 + col 2)
        let a = Matrix::from_cols(
            4,
            &[
                vec![1.0, 1.0, 1.0, 1.0],
                vec![0.0, 1.0, 0.0, 1.0],
                vec![1.0, 2.0, 1.0, 2.0],
            ],
        );
        assert_eq!(matrix_rank_pivoted_qr(&a), 2);

        let spd = Matrix::from_row_major(2, 2, vec![4.0, 2.0, 2.0, 3.0]);
        let l = cholesky_decompose(&spd).unwrap();
        let x = cholesky_solve(&l, &[8.0, 7.0]);
        // 4*1.25 + 2*1.5 = 8, 2*1.25 + 3*1.5 = 7
        assert!((x[0] - 1.25).abs() < 1e-12);
        assert!((x[1] - 1.50).abs() < 1e-12);
        assert!((cholesky_logdet(&l) - (8.0f64).ln()).abs() < 1e-12);
    }

    #[test]
    fn test_trigamma_inverse_and_f_median() {
        for &y in &[1e-3, 0.05, 0.25, 0.75, 1.644934, 5.0, 100.0] {
            let x = trigamma_inverse(y);
            let roundtrip = trigamma(x);
            assert!(
                (roundtrip - y).abs() / y < 1e-11,
                "trigamma_inverse({y}) = {x}, trigamma(x) = {roundtrip}"
            );
        }
        // Median of F(d, d) is identically 1.0 by symmetry
        for &d in &[2.0, 4.0, 10.0, 30.0] {
            let med = f_dist_median(d, d);
            assert!((med - 1.0).abs() < 1e-10, "F({d},{d}) median = {med}");
        }
        // Known F(4, 10) median ≈ 0.8965
        let m410 = f_dist_median(4.0, 10.0);
        assert!(m410 > 0.85 && m410 < 0.95, "F(4,10) median = {m410}");
    }

    #[test]
    fn test_milestone4_exact_log_f_mad_d0_inversion_and_winsorized_phi_trend() {
        // 1. Exact MAD of log(F(d_res, d0)) is strictly decreasing in d0 and matches exact
        //    log(chi2_d/d) limits at large d0 (e.g. MAD(log(chi2_2/2)) ≈ 0.76645).
        let mad_2_inf = exact_log_f_mad(2.0, 1e6);
        assert!(
            (mad_2_inf - 0.76645).abs() < 2e-3,
            "expected MAD(log chi2_2/2) ≈ 0.76645, got {mad_2_inf:.5}"
        );
        let mad_4_inf = exact_log_f_mad(4.0, 1e6);
        assert!(
            (mad_4_inf - 0.50865).abs() < 2e-3,
            "expected MAD(log chi2_4/4) ≈ 0.50865, got {mad_4_inf:.5}"
        );

        // 2. Roundtrip inversion of `invert_log_f_mad_d0` across finite df and d0 in (1, 20)
        for &d_res in &[2.0, 4.0, 8.0, 18.0] {
            let mut prev = f64::INFINITY;
            for &true_d0 in &[1.5, 3.0, 6.0, 12.0, 18.0] {
                let m = exact_log_f_mad(d_res, true_d0);
                assert!(m < prev, "MAD(log F({d_res}, d0)) must strictly decrease in d0");
                prev = m;
                let (d0_hat, excess) = invert_log_f_mad_d0(d_res, m);
                assert!(
                    (d0_hat - true_d0).abs() < 1e-2,
                    "d_res={d_res}, true_d0={true_d0}: inverted d0_hat={d0_hat:.4}"
                );
                assert!((excess - trigamma(0.5 * d0_hat)).abs() < 1e-12);
            }
            // Boundary clamping: small MAD -> 20.0, huge MAD -> 1.0
            assert_eq!(invert_log_f_mad_d0(d_res, 1e-6).0, 20.0);
            assert_eq!(invert_log_f_mad_d0(d_res, 10.0).0, 1.0);
        }

        // 3. Unclamped 5% winsorized binned phi trend recovers shallow low-phi = 0.005
        //    without median zero-collapse or left-truncation inflation, even with 3% outliers.
        let mut s = 0x1234_5678_9ABC_DEF0u64;
        let mut next_u = || -> f64 {
            s ^= s >> 12;
            s ^= s << 25;
            s ^= s >> 27;
            let v = s.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11;
            ((v as f64) + 0.5) / ((1u64 << 53) as f64)
        };
        let mut next_norm = || -> f64 {
            let u1 = next_u().max(1e-12);
            let u2 = next_u();
            (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
        };
        let n_ev = 1200usize;
        let mut xs = Vec::with_capacity(n_ev);
        let mut phis = Vec::with_capacity(n_ev);
        for i in 0..n_ev {
            let depth = 15.0 + 35.0 * (i as f64) / (n_ev as f64); // 15..50
            let chi2_4 = (0..4).map(|_| { let z = next_norm(); z * z }).sum::<f64>() / 4.0;
            let s2_bin = (1.0 + (depth - 1.0) * 0.005) * chi2_4;
            let phi_mom = if i % 40 == 0 {
                0.80 // 2.5% extreme technical outliers
            } else {
                (s2_bin - 1.0) / (depth - 1.0)
            };
            xs.push(depth.ln());
            phis.push(phi_mom);
        }
        let trend = fit_depth_dispersion_trend_from_phi(&xs, &phis);
        let th_med = trend.eval_theta(trend.med_ln_n);
        let phi_hat = 1.0 / (1.0 + th_med.exp());
        assert!(
            phi_hat > 0.002 && phi_hat < 0.012,
            "winsorized unclamped trend should recover ~0.005 without zero-collapse or outlier blowup, got {phi_hat:.5}"
        );

        // 4. Audit Finding 1: constant-depth low-phi cohort (depth = 20, phi = 0.005) must NOT
        //    collapse to the median (~1e-4) due to tie-sorting by phi_mom!
        let const_xs = vec![(20.0f64).ln(); n_ev];
        let const_phis: Vec<f64> = (0..n_ev)
            .map(|_| {
                let chi2_4 = (0..4).map(|_| { let z = next_norm(); z * z }).sum::<f64>() / 4.0;
                let s2_bin = (1.0 + 19.0 * 0.005) * chi2_4;
                (s2_bin - 1.0) / 19.0
            })
            .collect();
        let const_trend = fit_depth_dispersion_trend_from_phi(&const_xs, &const_phis);
        let const_phi_hat = 1.0 / (1.0 + const_trend.eval_theta(const_trend.med_ln_n).exp());
        assert!(
            const_phi_hat > 0.002 && const_phi_hat < 0.012,
            "constant-depth low-phi cohort must not median-collapse, got {const_phi_hat:.5}"
        );

        // 5. Audit Findings 4 & 5: NaN/inf/extreme-df guards
        assert!(exact_log_f_mad(f64::NAN, 10.0).is_nan());
        assert!(exact_log_f_mad(2.0, f64::NAN).is_nan());
        assert_eq!(invert_log_f_mad_d0(f64::NAN, 0.5).0, 10.0);
        // Extreme df=1e8 must terminate cleanly via bounded f_dist_median (no statrs hang!)
        assert!(exact_log_f_mad(2.0, 1e8).is_finite());
        assert!(winsorized_mean_in_place(&mut [1.0, f64::NAN, 2.0, 3.0], 0.25).is_nan());
        assert_eq!(winsorized_mean_in_place(&mut [f64::INFINITY], 0.05), f64::INFINITY);
    }
}
