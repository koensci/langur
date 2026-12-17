//! Expected GC content distribution per annotated transcript (`GCBiasParams(50, 0.05)`),
//! matching Whippet2's 20-bin (5% width) GC model in O(n) sliding-window time.

pub const GC_BINS: usize = 20;
pub const GC_WINDOW_LEN: usize = 50;

const BIN_LUT_50: [u8; 64] = {
    let mut lut = [0u8; 64];
    let mut c = 0;
    while c < 64 {
        let bin = (c * GC_BINS) / GC_WINDOW_LEN;
        lut[c] = if bin >= GC_BINS {
            (GC_BINS - 1) as u8
        } else {
            bin as u8
        };
        c += 1;
    }
    lut
};

#[inline]
fn is_gc(b: u8) -> u32 {
    // Clearing bits 5 (0x20, ASCII case) and 2 (0x04, 'G' vs 'C') maps
    // exclusively {'C', 'G', 'c', 'g'} (0x43, 0x47, 0x63, 0x67) to b'C'.
    ((b & !0x24) == b'C') as u32
}

/// Accumulate 50-bp sliding-window GC bin counts for `seq` across two alternating
/// histogram banks (`c0`, `c1`) to avoid consecutive store-to-load stalls.
pub(crate) fn accumulate_gc_50_dual(
    seq: &[u8],
    c0: &mut [u32; GC_BINS],
    c1: &mut [u32; GC_BINS],
) {
    if seq.len() < GC_WINDOW_LEN {
        return;
    }

    let mut gc: usize = 0;
    for &b in &seq[..GC_WINDOW_LEN] {
        gc += is_gc(b) as usize;
    }
    c0[BIN_LUT_50[gc & 63] as usize] += 1;

    let out_s = &seq[..seq.len() - GC_WINDOW_LEN];
    let in_s = &seq[GC_WINDOW_LEN..];
    let out_chunks = out_s.chunks_exact(2);
    let out_rem = out_chunks.remainder();
    let in_chunks = in_s.chunks_exact(2);
    let in_rem = in_chunks.remainder();
    for (oc, ic) in out_chunks.zip(in_chunks) {
        gc = gc + is_gc(ic[0]) as usize - is_gc(oc[0]) as usize;
        c1[BIN_LUT_50[gc & 63] as usize] += 1;
        gc = gc + is_gc(ic[1]) as usize - is_gc(oc[1]) as usize;
        c0[BIN_LUT_50[gc & 63] as usize] += 1;
    }
    if let (Some(&o), Some(&i)) = (out_rem.first(), in_rem.first()) {
        gc = gc + is_gc(i) as usize - is_gc(o) as usize;
        c1[BIN_LUT_50[gc & 63] as usize] += 1;
    }
}

/// Accumulate 50-bp sliding-window GC bin counts for `seq` into `counts`.
pub(crate) fn accumulate_gc_50(seq: &[u8], counts: &mut [u32; GC_BINS]) {
    let mut c1 = [0u32; GC_BINS];
    accumulate_gc_50_dual(seq, counts, &mut c1);
    for (dst, &src) in counts.iter_mut().zip(&c1) {
        *dst += src;
    }
}

/// Convert integer 20-bin GC window counts to a normalized `[f32; GC_BINS]` distribution,
/// bit-identical to repeated `+= 1.0f32` accumulation and normalization.
pub(crate) fn normalize_gc_counts(counts: &[u32; GC_BINS]) -> [f32; GC_BINS] {
    let mut bins = [0.0f32; GC_BINS];
    let mut sum = 0.0f32;
    for (dst, &cnt) in bins.iter_mut().zip(counts) {
        // Matches repeated `+= 1.0f32` IEEE-754 saturation at 2^24 exactly.
        let v = cnt.min(1 << 24) as f32;
        *dst = v;
        sum += v;
    }
    if sum > 0.0 {
        let inv_sum = 1.0 / sum;
        for b in &mut bins {
            *b *= inv_sum;
        }
    }
    bins
}

/// Compute normalized 20-bin expected GC distribution over sliding windows of `window_len` bp.
/// Matches `Whippet2.jl/src/graph.jl::ExpectedGC` (`div(gc_content, 0.05)` clamped to `0..GC_BINS`).
pub fn expected_gc(seq: &[u8], window_len: usize) -> [f32; GC_BINS] {
    if window_len == 0 || seq.len() < window_len {
        return [0.0f32; GC_BINS];
    }

    if seq.len() <= u32::MAX as usize {
        let mut counts = [0u32; GC_BINS];
        if window_len == GC_WINDOW_LEN {
            accumulate_gc_50(seq, &mut counts);
        } else {
            let mut gc_count: u32 = 0;
            for &b in &seq[..window_len] {
                gc_count += is_gc(b);
            }
            let bin = ((gc_count as usize) * GC_BINS / window_len).min(GC_BINS - 1);
            counts[bin] += 1;
            for (&out_b, &in_b) in seq.iter().zip(&seq[window_len..]) {
                gc_count = gc_count + is_gc(in_b) - is_gc(out_b);
                let bin = ((gc_count as usize) * GC_BINS / window_len).min(GC_BINS - 1);
                counts[bin] += 1;
            }
        }
        return normalize_gc_counts(&counts);
    }

    let mut bins = [0.0f32; GC_BINS];
    let mut gc_count: u32 = 0;
    for &b in &seq[..window_len] {
        gc_count += is_gc(b);
    }
    let bin = ((gc_count as usize) * GC_BINS / window_len).min(GC_BINS - 1);
    bins[bin] += 1.0;
    for (&out_b, &in_b) in seq.iter().zip(&seq[window_len..]) {
        gc_count = gc_count + is_gc(in_b) - is_gc(out_b);
        let bin = ((gc_count as usize) * GC_BINS / window_len).min(GC_BINS - 1);
        bins[bin] += 1.0;
    }

    let sum: f32 = bins.iter().sum();
    if sum > 0.0 {
        let inv_sum = 1.0 / sum;
        for b in &mut bins {
            *b *= inv_sum;
        }
    }
    bins
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_expected_gc_matches_whippet2() {
        // From Whippet2.jl/test/runtests.jl L103-106: ("AAAAAGCGCG" ^ 5) -> 50 bp, 50% GC -> bin 10 (0-based)
        let seq = b"AAAAAGCGCG".repeat(5);
        let egc = expected_gc(&seq, GC_WINDOW_LEN);
        assert!((egc[10] - 1.0).abs() < 1e-6);
        assert!((egc.iter().sum::<f32>() - 1.0).abs() < 1e-6);

        // Exact 70% GC (35/50) must land cleanly in bin 14 (0.70 / 0.05 = 14) in BOTH index & quant
        let mut seq70 = vec![b'G'; 35];
        seq70.extend(std::iter::repeat_n(b'A', 15));
        let egc70 = expected_gc(&seq70, GC_WINDOW_LEN);
        assert!((egc70[14] - 1.0).abs() < 1e-6, "expected bin 14 for 70% GC, got {egc70:?}");
        assert_eq!(crate::quant::bias::compute_read_gc_bin(&seq70), Some(14));
    }
}
