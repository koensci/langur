//! Deterministic post-pass empirical Fragment Length Distribution (`FragLenDist`)
//! and true transcript effective length computation.

pub const FLD_MAX_LEN: usize = 1000;
/// Quantization bin width (bp) for per-transcript fragment-length weighting in rich equivalence classes.
pub const FLD_EC_BIN_BP: u32 = 40;
/// Maximum quantized bin index (`50` covers fragment lengths up to `2000+` bp).
pub const FLD_EC_MAX_BIN: u8 = 50;
/// Sentinel bin value meaning "no fragment-length differential / single-end".
pub const FLD_EC_NONE_BIN: u8 = u8::MAX;

#[inline]
pub fn quantize_frag_len_bin(flen: u32) -> u8 {
    (flen / FLD_EC_BIN_BP).min(FLD_EC_MAX_BIN as u32) as u8
}

/// Thread-local / global histogram accumulator for observed concordant fragment lengths.
#[derive(Clone, Debug)]
pub struct FragLenAccum {
    pub hist: Vec<u64>,
    pub count: u64,
    pub sum: u64,
    pub sum_sq: u128,
}

impl Default for FragLenAccum {
    fn default() -> Self {
        Self {
            hist: vec![0u64; FLD_MAX_LEN + 1],
            count: 0,
            sum: 0,
            sum_sq: 0,
        }
    }
}

impl FragLenAccum {
    #[inline]
    pub fn record(&mut self, flen: u32) {
        let idx = (flen as usize).min(FLD_MAX_LEN);
        if idx > 0 {
            self.hist[idx] += 1;
            self.count += 1;
            self.sum += idx as u64;
            self.sum_sq += (idx as u128) * (idx as u128);
        }
    }

    pub fn merge_from(&mut self, other: &Self) {
        for (a, &b) in self.hist.iter_mut().zip(other.hist.iter()) {
            *a += b;
        }
        self.count += other.count;
        self.sum += other.sum;
        self.sum_sq += other.sum_sq;
    }

    /// Finalize into a smoothed, normalized `FragLenDist` once across the entire sample
    /// (guaranteeing 100% determinism independent of chunk/thread order).
    pub fn finalize(&self, fallback_mean: f64, fallback_sd: f64) -> FragLenDist {
        let mut pmf = vec![0.0f64; FLD_MAX_LEN + 1];
        if self.count >= 100 {
            // Empirical distribution lightly smoothed with a Gaussian kernel (sigma = 2 bp)
            // + tiny prior weight so tails stay smooth.
            let emp_mean = (self.sum as f64) / (self.count as f64);
            let var = ((self.sum_sq as f64) / (self.count as f64) - emp_mean * emp_mean).max(25.0);
            let emp_sd = var.sqrt().clamp(5.0, 250.0);

            let kernel = [0.0545, 0.2442, 0.4026, 0.2442, 0.0545];
            let inv_n = 1.0 / (self.count as f64);
            for (d, slot) in pmf.iter_mut().enumerate().skip(1) {
                let mut acc = 0.0;
                for (ki, &kw) in kernel.iter().enumerate() {
                    let pos = (d as isize) + (ki as isize) - 2;
                    if pos >= 1 && pos <= (FLD_MAX_LEN as isize) {
                        acc += (self.hist[pos as usize] as f64) * inv_n * kw;
                    }
                }
                *slot = acc;
            }
            let sum_p: f64 = pmf.iter().sum();
            if sum_p > 0.0 {
                for p in &mut pmf {
                    *p /= sum_p;
                }
            }
            return FragLenDist::from_pmf(pmf, emp_mean, emp_sd);
        }

        // Low-count / single-end fallback: truncated Gaussian prior centered at fallback_mean
        let mean = if self.count > 0 {
            (self.sum as f64) / (self.count as f64)
        } else {
            fallback_mean.max(20.0)
        };
        let sd = fallback_sd.max(10.0);
        let inv_2var = 1.0 / (2.0 * sd * sd);
        let mut sum_p = 0.0;
        for (d, slot) in pmf.iter_mut().enumerate().skip(1) {
            let diff = (d as f64) - mean;
            let p = (-diff * diff * inv_2var).exp();
            *slot = p;
            sum_p += p;
        }
        if sum_p > 0.0 {
            for p in &mut pmf {
                *p /= sum_p;
            }
        }
        FragLenDist::from_pmf(pmf, mean, sd)
    }
}

/// Finalized fragment-length distribution with O(1) prefix-sum lookup for exact effective lengths.
#[derive(Clone, Debug)]
pub struct FragLenDist {
    pub pmf: Vec<f64>,
    /// `cdf[L] = sum_{d=1..=L} pmf[d]`
    pub cdf: Vec<f64>,
    /// `first_moment[L] = sum_{d=1..=L} d * pmf[d]`
    pub first_moment: Vec<f64>,
    pub mean: f64,
    pub sd: f64,
}

impl FragLenDist {
    pub fn from_pmf(pmf: Vec<f64>, mean: f64, sd: f64) -> Self {
        let mut cdf = vec![0.0f64; pmf.len()];
        let mut first_moment = vec![0.0f64; pmf.len()];
        let mut c = 0.0;
        let mut m = 0.0;
        for d in 1..pmf.len() {
            c += pmf[d];
            m += (d as f64) * pmf[d];
            cdf[d] = c;
            first_moment[d] = m;
        }
        Self {
            pmf,
            cdf,
            first_moment,
            mean,
            sd,
        }
    }

    /// Salmon-compatible conditional transcript effective length in O(1):
    /// - When `cdf[L] >= 1e-3`, computes `(L + 1) - E[d | d <= L] = (L + 1) - first_moment[L] / cdf[L]`
    ///   (identical to `L - mean + 1` for long transcripts and matching Salmon 2 on short ones).
    /// - When `cdf[L] < 1e-3` (transcript shorter than essentially all observed fragments,
    ///   e.g. 60–90 bp snoRNAs/tRNAs), returns `tx_len` (floored at `1.0`) so VBEM never
    ///   inflates short transcripts by `1 / 1.0` relative to overlapping longer isoforms.
    ///   Note: matching Salmon's `1e-3` threshold intentionally introduces a step transition at
    ///   `cdf[L] == 1e-3`; effective length is monotone non-decreasing across the FLD support
    ///   (`cdf[L] >= 1e-3`).
    #[inline]
    pub fn effective_length(&self, tx_len: u32) -> f64 {
        let l = tx_len as usize;
        if l == 0 {
            return 1.0;
        }
        let cap = l.min(FLD_MAX_LEN);
        let c = self.cdf[cap];
        if c >= 1e-3 {
            (((l + 1) as f64) - self.first_moment[cap] / c).max(1.0)
        } else {
            l as f64
        }
    }

    /// Smoothed empirical + Gaussian-tail probability density for a quantized fragment-length
    /// bin (`fl_bin = flen / FLD_EC_BIN_BP`), used for rich equivalence-class weighting.
    /// Guarantees smooth, strictly positive (`>= 1e-15`) decay beyond `FLD_MAX_LEN` and across
    /// sparse empirical histogram tails.
    #[inline]
    pub fn frag_len_bin_prob(&self, fl_bin: u8) -> f64 {
        let bin = fl_bin.min(FLD_EC_MAX_BIN) as usize;
        let lo = (bin * (FLD_EC_BIN_BP as usize)).max(1);
        let hi = (bin * (FLD_EC_BIN_BP as usize) + (FLD_EC_BIN_BP as usize) - 1).max(1);
        let emp = if lo <= FLD_MAX_LEN {
            let hi_c = hi.min(FLD_MAX_LEN);
            let mut sum = 0.0f64;
            for &p in &self.pmf[lo..=hi_c] {
                sum += p;
            }
            sum / ((hi - lo + 1) as f64)
        } else {
            0.0
        };
        let center = (bin as f64) * (FLD_EC_BIN_BP as f64) + 0.5 * (FLD_EC_BIN_BP as f64);
        let sd = self.sd.max(10.0);
        let z = (center - self.mean) / sd;
        let gauss = (-0.5 * z * z).exp() / (sd * (2.0 * std::f64::consts::PI).sqrt());
        (emp + 1e-3 * gauss).max(1e-15)
    }
}

/// Compute single-end effective length for a transcript given mean read length.
#[inline]
pub fn single_end_effective_length(tx_len: u32, mean_read_len: f64) -> f64 {
    ((tx_len as f64) - mean_read_len + 1.0).max(1.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fld_effective_length_exact() {
        let mut acc = FragLenAccum::default();
        for _ in 0..500 {
            acc.record(200);
        }
        let fld = acc.finalize(200.0, 20.0);
        assert!((fld.mean - 200.0).abs() < 1e-6);
        let eff = fld.effective_length(1000);
        // 1000 - 200 + 1 = 801
        assert!((eff - 801.0).abs() < 1.0, "got eff={eff}");
        // Ultra-short transcript below FLD support (cdf < 1e-3) must keep raw tx_len (never 1.0 blowup!)
        assert!((fld.effective_length(68) - 68.0).abs() < 1e-6);
        // Effective length must be strictly monotone non-decreasing across the FLD support (L >= 200)
        let mut prev = fld.effective_length(200);
        for l in 201..=350u32 {
            let cur = fld.effective_length(l);
            assert!(
                cur + 1e-12 >= prev,
                "non-monotone effective_length at L={l}: prev={prev}, cur={cur}"
            );
            prev = cur;
        }
    }
}
