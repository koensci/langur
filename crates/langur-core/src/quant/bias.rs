//! Unified 5'-hexamer sequence bias (Hansen et al., NAR 2010) and 20-bin
//! fragment GC-content bias model feeding into BOTH Stage 1 transcript TPMs
//! (via 2-pass VBEM) and Stage 2 local splice-graph PSI quantification.

use crate::graph::{GC_BINS, GC_WINDOW_LEN};
use crate::index::MmapIndex;
use crate::seq::ASCII_TO_2BIT;
use smallvec::SmallVec;

pub const HEXAMER_K: usize = 6;
pub const HEXAMER_SPACE: usize = 1 << (2 * HEXAMER_K); // 4096

/// Arena storing full 20-bin `[f32; GC_BINS]` arrays for features that observe `>= 3`
/// distinct GC bins (or non-unit weights / counts exceeding exact 24-bit `f32` integers).
pub type GcArena = Vec<[f32; GC_BINS]>;

const GC_TAG_SHIFT: u32 = 62;
const GC_TAG_EMPTY: u64 = 0;
const GC_TAG_ONE: u64 = 1;
const GC_TAG_TWO: u64 = 2;
const GC_TAG_ARENA: u64 = 3;
const GC_BIN_MASK: u64 = 0x1F;
const GC_CNT_MASK: u64 = 0xFF_FFFF; // 24-bit max = 16,777,215 (all exact in IEEE-754 f32)

/// Compact 8-byte GC bin accumulator packed inline inside [`FeatureBias`]:
/// - `0b00`: empty (0 bins — zero heap/arena allocation for `--no-biascorrect` and empty slots)
/// - `0b01`: 1 distinct bin `(b0: 5b, c0: 24b)` inline
/// - `0b10`: 2 distinct bins sorted `b0 < b1`: `(b0: 5b, c0: 24b, b1: 5b, c1: 24b)` inline
/// - `0b11`: index into shard-local [`GcArena`] (`Vec<[f32; GC_BINS]>`) for `>= 3` distinct bins
///
/// All inline integer counts `<= 16,777,215` are 100% exact in IEEE-754 `f32` and evaluated in
/// ascending bin order (`0..GC_BINS`), guaranteeing 0-ULP bitwise parity with `[f32; GC_BINS]`.
#[derive(Copy, Clone, Debug, Default, Eq, PartialEq)]
pub struct GcSlot(u64);

impl GcSlot {
    #[inline]
    fn tag(self) -> u64 {
        self.0 >> GC_TAG_SHIFT
    }

    #[inline]
    fn pack_one(b0: usize, c0: u32) -> Self {
        Self((GC_TAG_ONE << GC_TAG_SHIFT) | ((b0 as u64) & GC_BIN_MASK) | (((c0 as u64) & GC_CNT_MASK) << 5))
    }

    #[inline]
    fn pack_two(b0: usize, c0: u32, b1: usize, c1: u32) -> Self {
        debug_assert!(b0 < b1);
        Self(
            (GC_TAG_TWO << GC_TAG_SHIFT)
                | ((b0 as u64) & GC_BIN_MASK)
                | (((c0 as u64) & GC_CNT_MASK) << 5)
                | (((b1 as u64) & GC_BIN_MASK) << 29)
                | (((c1 as u64) & GC_CNT_MASK) << 34),
        )
    }

    #[inline]
    fn pack_arena(idx: usize) -> Self {
        Self((GC_TAG_ARENA << GC_TAG_SHIFT) | (idx as u64))
    }

    #[inline]
    fn unpack_one(self) -> (usize, u32) {
        let b0 = (self.0 & GC_BIN_MASK) as usize;
        let c0 = ((self.0 >> 5) & GC_CNT_MASK) as u32;
        (b0, c0)
    }

    #[inline]
    fn unpack_two(self) -> (usize, u32, usize, u32) {
        let b0 = (self.0 & GC_BIN_MASK) as usize;
        let c0 = ((self.0 >> 5) & GC_CNT_MASK) as u32;
        let b1 = ((self.0 >> 29) & GC_BIN_MASK) as usize;
        let c1 = ((self.0 >> 34) & GC_CNT_MASK) as u32;
        (b0, c0, b1, c1)
    }

    #[inline]
    fn unpack_arena(self) -> usize {
        (self.0 & 0xFFFF_FFFF) as usize
    }

    #[inline]
    fn spill_to_arena(&mut self, arena: &mut GcArena) -> usize {
        match self.tag() {
            GC_TAG_ARENA => self.unpack_arena(),
            GC_TAG_EMPTY => {
                let idx = arena.len();
                arena.push([0.0f32; GC_BINS]);
                *self = Self::pack_arena(idx);
                idx
            }
            GC_TAG_ONE => {
                let (b0, c0) = self.unpack_one();
                let mut arr = [0.0f32; GC_BINS];
                arr[b0] = c0 as f32;
                let idx = arena.len();
                arena.push(arr);
                *self = Self::pack_arena(idx);
                idx
            }
            _ => {
                let (b0, c0, b1, c1) = self.unpack_two();
                let mut arr = [0.0f32; GC_BINS];
                arr[b0] = c0 as f32;
                arr[b1] = c1 as f32;
                let idx = arena.len();
                arena.push(arr);
                *self = Self::pack_arena(idx);
                idx
            }
        }
    }

    #[inline]
    fn add_int(&mut self, bin: usize, cnt: u32, arena: &mut GcArena) {
        if cnt == 0 {
            return;
        }
        match self.tag() {
            GC_TAG_EMPTY => {
                if (cnt as u64) <= GC_CNT_MASK {
                    *self = Self::pack_one(bin, cnt);
                } else {
                    let idx = self.spill_to_arena(arena);
                    arena[idx][bin] += cnt as f32;
                }
            }
            GC_TAG_ONE => {
                let (b0, c0) = self.unpack_one();
                if bin == b0 {
                    let sum = (c0 as u64) + (cnt as u64);
                    if sum <= GC_CNT_MASK {
                        *self = Self::pack_one(b0, sum as u32);
                    } else {
                        let idx = self.spill_to_arena(arena);
                        arena[idx][bin] += cnt as f32;
                    }
                } else if (cnt as u64) <= GC_CNT_MASK {
                    if bin < b0 {
                        *self = Self::pack_two(bin, cnt, b0, c0);
                    } else {
                        *self = Self::pack_two(b0, c0, bin, cnt);
                    }
                } else {
                    let idx = self.spill_to_arena(arena);
                    arena[idx][bin] += cnt as f32;
                }
            }
            GC_TAG_TWO => {
                let (b0, c0, b1, c1) = self.unpack_two();
                if bin == b0 {
                    let sum = (c0 as u64) + (cnt as u64);
                    if sum <= GC_CNT_MASK {
                        *self = Self::pack_two(b0, sum as u32, b1, c1);
                    } else {
                        let idx = self.spill_to_arena(arena);
                        arena[idx][bin] += cnt as f32;
                    }
                } else if bin == b1 {
                    let sum = (c1 as u64) + (cnt as u64);
                    if sum <= GC_CNT_MASK {
                        *self = Self::pack_two(b0, c0, b1, sum as u32);
                    } else {
                        let idx = self.spill_to_arena(arena);
                        arena[idx][bin] += cnt as f32;
                    }
                } else {
                    let idx = self.spill_to_arena(arena);
                    arena[idx][bin] += cnt as f32;
                }
            }
            _ => {
                let idx = self.unpack_arena();
                arena[idx][bin] += cnt as f32;
            }
        }
    }

    #[inline]
    pub fn add(&mut self, bin: usize, weight: f32, arena: &mut GcArena) {
        if weight == 1.0 {
            self.add_int(bin, 1, arena);
        } else {
            let idx = self.spill_to_arena(arena);
            arena[idx][bin] += weight;
        }
    }

    /// Re-home `self` from `src_arena` into `dst_arena` when inserting a vacant entry during merge.
    #[inline]
    pub fn move_to_arena(self, dst_arena: &mut GcArena, src_arena: &[[f32; GC_BINS]]) -> Self {
        if self.tag() == GC_TAG_ARENA {
            let idx = dst_arena.len();
            dst_arena.push(src_arena[self.unpack_arena()]);
            Self::pack_arena(idx)
        } else {
            self
        }
    }

    #[inline]
    pub fn merge_from(
        &mut self,
        dst_arena: &mut GcArena,
        other: Self,
        src_arena: &[[f32; GC_BINS]],
    ) {
        match other.tag() {
            GC_TAG_EMPTY => {}
            GC_TAG_ONE => {
                let (b0, c0) = other.unpack_one();
                self.add_int(b0, c0, dst_arena);
            }
            GC_TAG_TWO => {
                let (b0, c0, b1, c1) = other.unpack_two();
                self.add_int(b0, c0, dst_arena);
                self.add_int(b1, c1, dst_arena);
            }
            _ => {
                let src = &src_arena[other.unpack_arena()];
                if self.tag() == GC_TAG_EMPTY {
                    let idx = dst_arena.len();
                    dst_arena.push(*src);
                    *self = Self::pack_arena(idx);
                } else {
                    let idx = self.spill_to_arena(dst_arena);
                    let dst = &mut dst_arena[idx];
                    for i in 0..GC_BINS {
                        dst[i] += src[i];
                    }
                }
            }
        }
    }

    #[inline]
    pub fn gc_factor(self, arena: &[[f32; GC_BINS]], model: &BiasModel) -> f64 {
        match self.tag() {
            GC_TAG_EMPTY => 1.0,
            GC_TAG_ONE => {
                let (b0, c0) = self.unpack_one();
                let w = c0 as f64;
                let num = w * model.gc_weight[b0];
                (num / w).clamp(0.1, 10.0)
            }
            GC_TAG_TWO => {
                let (b0, c0, b1, c1) = self.unpack_two();
                let w0 = c0 as f64;
                let w1 = c1 as f64;
                let num = w0 * model.gc_weight[b0] + w1 * model.gc_weight[b1];
                let den = w0 + w1;
                (num / den).clamp(0.1, 10.0)
            }
            _ => {
                let bins = &arena[self.unpack_arena()];
                let mut num = 0.0f64;
                let mut den = 0.0f64;
                for b in 0..GC_BINS {
                    let w = bins[b] as f64;
                    if w > 0.0 {
                        num += w * model.gc_weight[b];
                        den += w;
                    }
                }
                if den > 0.0 {
                    (num / den).clamp(0.1, 10.0)
                } else {
                    1.0
                }
            }
        }
    }
}

/// Compact 24-byte bias observation summary for a single node, edge, or multi-mapping group.
///
/// - `primer_weighted` / `primer_den`: O(1) scalar primer accumulation on Waves 1..N (and filled
///   by collapsing Wave 0's side hexamer store immediately after Wave 0 finishes).
/// - `gc`: 8-byte [`GcSlot`] packing 0, 1, or 2 GC bins inline with overflow into a shard-local
///   [`GcArena`] for `>= 3` bins (shrinking `FeatureBias` from 104 B to 24 B).
#[derive(Clone, Debug, Default)]
pub struct FeatureBias {
    /// Sum of `weight * primer_weight[h]` accumulated across reads supporting this feature.
    pub primer_weighted: f64,
    /// Sum of `weight` for reads with >= 1 valid 5'-hexamer supporting this feature.
    pub primer_den: f64,
    /// Compact 8-byte GC bin accumulator (inline for 0/1/2 bins, arena index for >= 3).
    pub gc: GcSlot,
}

impl FeatureBias {
    /// Record a Wave 0 GC observation (hexamers are stored in `QuantShard::wave0_hex`).
    #[inline]
    pub fn record_wave0_gc(&mut self, gc_bin: Option<usize>, weight: f32, arena: &mut GcArena) {
        if let Some(b) = gc_bin {
            self.gc.add(b, weight, arena);
        }
    }

    /// Record a Wave 1..N observation in O(1) time using locked primer weights.
    #[inline]
    pub fn record_fast(
        &mut self,
        primer_w: Option<f64>,
        gc_bin: Option<usize>,
        weight: f64,
        arena: &mut GcArena,
    ) {
        if let Some(pw) = primer_w {
            self.primer_weighted += weight * pw;
            self.primer_den += weight;
        }
        if let Some(b) = gc_bin {
            self.gc.add(b, weight as f32, arena);
        }
    }

    /// Fold collapsed Wave 0 exact hexamer counts into `(primer_weighted, primer_den)`.
    #[inline]
    pub fn fold_wave0_hexamers(&mut self, hexes: &[(u16, f32)], primer_weight: &[f64]) {
        for &(h, w) in hexes {
            let wf = w as f64;
            self.primer_weighted += wf * primer_weight[h as usize];
            self.primer_den += wf;
        }
    }

    #[inline]
    pub fn merge_from(
        &mut self,
        dst_arena: &mut GcArena,
        other: &Self,
        src_arena: &[[f32; GC_BINS]],
    ) {
        self.primer_weighted += other.primer_weighted;
        self.primer_den += other.primer_den;
        self.gc.merge_from(dst_arena, other.gc, src_arena);
    }

    /// Compute primer-only adjusted count multiplier (relative to raw count).
    #[inline]
    pub fn primer_factor(&self) -> f64 {
        if self.primer_den > 0.0 {
            (self.primer_weighted / self.primer_den).clamp(0.1, 10.0)
        } else {
            1.0
        }
    }

    /// Compute GC-only adjusted count multiplier (relative to raw count).
    #[inline]
    pub fn gc_factor(&self, arena: &[[f32; GC_BINS]], model: &BiasModel) -> f64 {
        self.gc.gc_factor(arena, model)
    }

    /// Combined primer * GC multiplier for unified bias correction.
    #[inline]
    pub fn joint_factor(&self, arena: &[[f32; GC_BINS]], model: &BiasModel) -> f64 {
        (self.primer_factor() * self.gc_factor(arena, model)).clamp(0.05, 20.0)
    }
}

/// Thread-local / global accumulator for 5'-hexamer foreground/background and observed GC bins.
#[derive(Clone, Debug)]
pub struct BiasAccum {
    pub primer_fore: Vec<u64>,
    pub primer_back: Vec<u64>,
    pub gc_fore: [f64; GC_BINS],
}

impl Default for BiasAccum {
    fn default() -> Self {
        Self {
            primer_fore: vec![0u64; HEXAMER_SPACE],
            primer_back: vec![0u64; HEXAMER_SPACE],
            gc_fore: [0.0f64; GC_BINS],
        }
    }
}

impl BiasAccum {
    /// Lightweight accumulator for Waves 1..N when `primer_weight` is already locked (zero 64 KB hexamer arrays).
    pub fn new_gc_only() -> Self {
        Self {
            primer_fore: Vec::new(),
            primer_back: Vec::new(),
            gc_fore: [0.0f64; GC_BINS],
        }
    }

    /// Extract 5'-hexamers (positions 0..=1) and GC bin (50 bp window from offset 4) from a read,
    /// updating global foreground/background accumulators (used during Wave 0).
    pub fn observe_read(&mut self, seq: &[u8]) -> (SmallVec<[u16; 2]>, Option<usize>) {
        if self.primer_fore.is_empty() {
            self.primer_fore.resize(HEXAMER_SPACE, 0);
            self.primer_back.resize(HEXAMER_SPACE, 0);
        }
        let mut fore_hex = SmallVec::<[u16; 2]>::new();
        let len = seq.len();

        // Foreground 5'-hexamers at 0-based positions 0 and 1 (matches Whippet2 foreoff=1, foren=2)
        for start in 0..2 {
            if start + HEXAMER_K <= len {
                if let Some(h) = encode_hexamer(&seq[start..start + HEXAMER_K]) {
                    self.primer_fore[h as usize] += 1;
                    fore_hex.push(h);
                }
            }
        }

        // Background interior hexamers (0-based positions 22..32, or middle of short reads)
        let back_start = if len >= 22 + HEXAMER_K {
            22
        } else if len > HEXAMER_K + 2 {
            len / 2
        } else {
            len
        };
        let back_end = (back_start + 10).min(len.saturating_sub(HEXAMER_K - 1));
        for start in back_start..back_end {
            if let Some(h) = encode_hexamer(&seq[start..start + HEXAMER_K]) {
                self.primer_back[h as usize] += 1;
            }
        }

        // Fragment GC bin over a 50 bp window (or full read if shorter than 50 bp)
        let gc_bin = compute_read_gc_bin(seq);
        if let Some(b) = gc_bin {
            self.gc_fore[b] += 1.0;
        }

        (fore_hex, gc_bin)
    }

    /// Fast Wave 1..N observation using locked Wave 0 `primer_weight[0..4096]`:
    /// looks up ONLY the 2 foreground 5'-hexamers (skips 10 background hexamers) and records GC bin.
    /// Returns `(primer_weight_sum, valid_hexamer_count, gc_bin)`.
    #[inline]
    pub fn observe_read_fast(&mut self, seq: &[u8], primer_weight: &[f64]) -> (f64, u32, Option<usize>) {
        let len = seq.len();
        let mut w_sum = 0.0f64;
        let mut n_hex = 0u32;
        if len > HEXAMER_K {
            // Decode bytes 0..7 once for both overlapping foreground 5'-hexamers (0..6 and 1..7).
            let c0 = ASCII_TO_2BIT[seq[0] as usize];
            let c1 = ASCII_TO_2BIT[seq[1] as usize];
            let c2 = ASCII_TO_2BIT[seq[2] as usize];
            let c3 = ASCII_TO_2BIT[seq[3] as usize];
            let c4 = ASCII_TO_2BIT[seq[4] as usize];
            let c5 = ASCII_TO_2BIT[seq[5] as usize];
            let c6 = ASCII_TO_2BIT[seq[6] as usize];
            if (c1 | c2 | c3 | c4 | c5) != 0xFF {
                let mid = ((c1 as u16) << 8)
                    | ((c2 as u16) << 6)
                    | ((c3 as u16) << 4)
                    | ((c4 as u16) << 2)
                    | (c5 as u16);
                if c0 != 0xFF {
                    w_sum += primer_weight[(((c0 as u16) << 10) | mid) as usize];
                    n_hex += 1;
                }
                if c6 != 0xFF {
                    w_sum += primer_weight[((mid << 2) | (c6 as u16)) as usize];
                    n_hex += 1;
                }
            }
        } else if len >= HEXAMER_K {
            if let Some(h) = encode_hexamer(&seq[0..HEXAMER_K]) {
                w_sum += primer_weight[h as usize];
                n_hex += 1;
            }
        }
        let gc_bin = compute_read_gc_bin(seq);
        if let Some(b) = gc_bin {
            self.gc_fore[b] += 1.0;
        }
        (w_sum, n_hex, gc_bin)
    }

    pub fn merge_from(&mut self, other: &Self) {
        if !other.primer_fore.is_empty() {
            if self.primer_fore.is_empty() {
                self.primer_fore = other.primer_fore.clone();
                self.primer_back = other.primer_back.clone();
            } else {
                for (a, &b) in self.primer_fore.iter_mut().zip(other.primer_fore.iter()) {
                    *a += b;
                }
                for (a, &b) in self.primer_back.iter_mut().zip(other.primer_back.iter()) {
                    *a += b;
                }
            }
        }
        for i in 0..GC_BINS {
            self.gc_fore[i] += other.gc_fore[i];
        }
    }

    /// Returns `true` iff both foreground and background primer hexamer counts are non-empty.
    #[inline]
    pub fn has_primer_obs(&self) -> bool {
        self.primer_fore.iter().any(|&c| c > 0) && self.primer_back.iter().any(|&c| c > 0)
    }

    /// Finalize Pass 1 model (5'-hexamer weights ready; GC weights initialized to 1.0 until Pass 1 VBEM finishes).
    pub fn finalize_primer(&self) -> BiasModel {
        let fore_sum: u64 = self.primer_fore.iter().sum();
        let back_sum: u64 = self.primer_back.iter().sum();
        let mut primer_weight = vec![1.0f64; HEXAMER_SPACE];

        if fore_sum > 0 && back_sum > 0 {
            // Mass-proportional symmetric pseudocount with an absolute floor so low-depth waves
            // cannot saturate hexamer weights while still guaranteeing pb / pf == 1.0 identically
            // whenever fore[h]/fore_sum == back[h]/back_sum.
            let prior_frac_per_bin = 0.25 / (HEXAMER_SPACE as f64);
            let scale_bf = (back_sum as f64) / (fore_sum as f64);
            let pseudo_f = ((fore_sum as f64) * prior_frac_per_bin).max(0.5);
            let pseudo_b = pseudo_f * scale_bf;
            let f_tot = (fore_sum as f64) + pseudo_f * (HEXAMER_SPACE as f64);
            let b_tot = (back_sum as f64) + pseudo_b * (HEXAMER_SPACE as f64);
            let mut weighted_fore = 0.0f64;
            for i in 0..HEXAMER_SPACE {
                let pf = ((self.primer_fore[i] as f64) + pseudo_f) / f_tot;
                let pb = ((self.primer_back[i] as f64) + pseudo_b) / b_tot;
                let w = (pb / pf).clamp(0.1, 10.0);
                primer_weight[i] = w;
                weighted_fore += (self.primer_fore[i] as f64) * w;
            }
            // Renormalize so the foreground-weighted mean primer weight is 1.0, preventing
            // pseudocount mass-collapse on shallow or low-diversity libraries while leaving
            // deep libraries (where E_fore[pb/pf] == 1.0) virtually unchanged.
            let mean_w = weighted_fore / (fore_sum as f64);
            if mean_w.is_finite() && mean_w > 0.0 {
                for w in &mut primer_weight {
                    *w = (*w / mean_w).clamp(0.1, 10.0);
                }
            }
        }

        BiasModel {
            primer_weight,
            gc_weight: [1.0f64; GC_BINS],
            gc_fore: self.gc_fore,
            gc_back: [0.0f64; GC_BINS],
        }
    }
}

/// Fitted bias correction weights applied across Stage 1 (Pass 1 & Pass 2) and Stage 2.
#[derive(Clone, Debug)]
pub struct BiasModel {
    pub primer_weight: Vec<f64>,
    pub gc_weight: [f64; GC_BINS],
    pub gc_fore: [f64; GC_BINS],
    pub gc_back: [f64; GC_BINS],
}

impl Default for BiasModel {
    fn default() -> Self {
        Self {
            primer_weight: vec![1.0f64; HEXAMER_SPACE],
            gc_weight: [1.0f64; GC_BINS],
            gc_fore: [0.0f64; GC_BINS],
            gc_back: [0.0f64; GC_BINS],
        }
    }
}

impl BiasModel {
    /// Construct a Pass 1 `BiasModel` using pre-locked Wave 0 primer weights + full-sample `gc_fore`.
    pub fn with_locked_primer(primer_weight: Vec<f64>, gc_fore: [f64; GC_BINS]) -> Self {
        Self {
            primer_weight,
            gc_weight: [1.0f64; GC_BINS],
            gc_fore,
            gc_back: [0.0f64; GC_BINS],
        }
    }

    /// Fit 20-bin GC bias weights against the expressed transcriptome's `tx_expected_gc`
    /// using Pass 1 transcript counts (`tx_counts`), ready for warm-started Stage 1 Pass 2
    /// and Stage 2 event PSI.
    pub fn fit_gc_from_tx_counts(&mut self, idx: &MmapIndex, tx_counts: &[f64]) {
        self.gc_back = [0.0f64; GC_BINS];
        for (t_idx, &cnt) in tx_counts.iter().enumerate() {
            if cnt <= 0.0 {
                continue;
            }
            let egc = idx.transcript_gc(t_idx);
            for b in 0..GC_BINS.min(egc.len()) {
                self.gc_back[b] += (egc[b] as f64) * cnt;
            }
        }

        let fore_sum: f64 = self.gc_fore.iter().sum();
        let back_sum: f64 = self.gc_back.iter().sum();
        if fore_sum <= 0.0 || back_sum <= 0.0 {
            self.gc_weight = [1.0f64; GC_BINS];
            return;
        }

        // Smooth pseudocount (0.5% mass per bin) prevents extreme weights in empty GC extremes (0% / 100% GC)
        let pseudo_f = fore_sum * 0.005;
        let pseudo_b = back_sum * 0.005;
        let f_tot = fore_sum + pseudo_f * (GC_BINS as f64);
        let b_tot = back_sum + pseudo_b * (GC_BINS as f64);

        let mut weighted_fore = 0.0f64;
        for b in 0..GC_BINS {
            let pf = (self.gc_fore[b] + pseudo_f) / f_tot;
            let pb = (self.gc_back[b] + pseudo_b) / b_tot;
            let w = (pb / pf).clamp(0.15, 6.0);
            self.gc_weight[b] = w;
            weighted_fore += self.gc_fore[b] * w;
        }
        // Renormalize so the foreground-weighted mean GC weight is 1.0, conserving total
        // sample read depth while preserving relative bin-to-bin GC ratios identically.
        let mean_w = weighted_fore / fore_sum;
        if mean_w.is_finite() && mean_w > 0.0 {
            for w in &mut self.gc_weight {
                *w = (*w / mean_w).clamp(0.15, 6.0);
            }
        }
    }

    /// Compute the transcript-level GC effective-length bias factor:
    /// `sum_b tx_expected_gc[t][b] / gc_weight[b]` (expected relative capture rate of transcript `t`,
    /// where `gc_weight[b] = back[b] / fore[b]` so `1 / gc_weight[b] = fore[b] / back[b]`).
    /// Multiplying `eff_len[t]` by this factor folds GC bias directly into Stage 1 Pass 2 VBEM & TPMs!
    pub fn transcript_gc_capture_rate(&self, idx: &MmapIndex, tx_idx: usize) -> f64 {
        let egc = idx.transcript_gc(tx_idx);
        let mut rate = 0.0f64;
        let mut mass = 0.0f64;
        for b in 0..GC_BINS.min(egc.len()) {
            let e = egc[b] as f64;
            if e > 0.0 {
                rate += e / self.gc_weight[b];
                mass += e;
            }
        }
        if mass > 0.0 {
            (rate / mass).clamp(0.15, 6.0)
        } else {
            1.0
        }
    }
}

#[inline]
fn encode_hexamer(slice: &[u8]) -> Option<u16> {
    let mut acc: u16 = 0;
    for &b in slice {
        let code = ASCII_TO_2BIT[b as usize];
        if code == 0xFF {
            return None;
        }
        acc = (acc << 2) | (code as u16);
    }
    Some(acc)
}

#[inline]
pub fn compute_read_gc_bin(seq: &[u8]) -> Option<usize> {
    if seq.is_empty() {
        return None;
    }
    let start = if seq.len() >= GC_WINDOW_LEN + 4 { 4 } else { 0 };
    let win_len = GC_WINDOW_LEN.min(seq.len() - start);
    if win_len == 0 {
        return None;
    }
    let mut gc = 0usize;
    for &b in &seq[start..start + win_len] {
        // Exact across all 256 bytes: (b & 0xDB) == 0x43 iff b in {'C', 'G', 'c', 'g'} (auto-vectorizes).
        gc += ((b & 0xDB) == 0x43) as usize;
    }
    let bin = (gc * GC_BINS / win_len).min(GC_BINS - 1);
    Some(bin)
}
