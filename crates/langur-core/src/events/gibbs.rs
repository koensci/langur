//! Targeted Two-Block Data-Augmented Gibbs Sampler for complex (`K_n >= 2`) local splice-graph events.
//!
//! - Triggered ONLY when `K_n >= 2 && !ambig_groups.is_empty()` and `gibbs_samples > 0`,
//!   keeping binary `K_1` events exact closed-form `O(1)`.
//! - Deterministic per-event `Xoshiro256++` RNG seeded via `SplitMix64(seed, gene_id, node_1based)`
//!   so outputs are 100% invariant across thread counts.
//! - Group-balanced priors (`alpha_p = 1/n_inc` for inclusion paths, `1/n_exc` for exclusion paths,
//!   unless `--complex-vb-prior` is explicitly set) preserve a symmetric `Beta(1, 1)` marginal prior
//!   on `Psi` under equal path effective lengths regardless of complexity `K_n`.
//! - Exact Gamma rate parameterization (`theta_p = Gamma(alpha_p + z_p, scale=1) / eff_len[p]`).
//! - Fractional ambiguous counts `c_g` and `O(K)` depth-independent sequential Binomial-Normal/Poisson
//!   multinomial draws for `c_g > 50` so high-depth events never stall.

use crate::events::reduce::ReducedPath;
use std::f64::consts::TAU;

/// Default burn-in sweeps before collecting thinned posterior draws.
pub const DEFAULT_GIBBS_BURN_IN: usize = 32;
/// Default thinning interval between collected draws.
pub const DEFAULT_GIBBS_THIN: usize = 2;

/// Encoding strategy for one ambiguous compatible-path group inside [`AmbigRuns`].
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub(crate) enum GroupKind {
    /// Single contiguous path-ID interval `[start, end)` stored inline (zero indirection).
    SingleRun,
    /// Slice `&runs[start..end]` of contiguous `(lo, hi)` half-open intervals.
    Runs,
    /// Slice `&ids[start..end]` of explicit `u16` path IDs (used when `2 * num_runs >= num_paths`
    /// or for non-monotonic external slices).
    Ids,
}

/// Compact 24-byte descriptor for one ambiguous compatible-path group.
#[derive(Copy, Clone, Debug)]
pub(crate) struct AmbigGroup {
    pub(crate) kind: GroupKind,
    /// Optional index of an earlier group in `AmbigRuns::groups` with identical path membership
    /// whose `denom` can be reused bit-identically in `local_em_e_step` (`u16::MAX` = none).
    pub(crate) denom_src: u16,
    pub(crate) start: u32,
    pub(crate) end: u32,
    pub(crate) num_paths: u32,
    pub(crate) weight: f64,
}

const _: () = assert!(std::mem::size_of::<AmbigGroup>() == 24);

/// Flat contiguous CSR storage for ambiguous compatible-path groups shared between
/// `solve_local_path_em` and `sample_complex_event_gibbs_runs`.
///
/// Replaces `Vec<(Vec<usize>, f64)>` (one heap allocation per group) with three flat arrays:
/// inline single-run intervals (`SingleRun`), contiguous `(u16, u16)` run intervals (`Runs`)
/// when `4 * num_runs < 2 * num_paths`, and flat `u16` path IDs (`Ids`) at byte break-even
/// (`2 * num_runs >= num_paths`).
#[derive(Clone, Debug, Default)]
pub(crate) struct AmbigRuns {
    pub(crate) runs: Vec<(u16, u16)>,
    pub(crate) ids: Vec<u16>,
    pub(crate) groups: Vec<AmbigGroup>,
}

impl AmbigRuns {
    #[inline]
    pub(crate) fn new() -> Self {
        Self::default()
    }

    #[inline]
    pub(crate) fn is_empty(&self) -> bool {
        self.groups.is_empty()
    }

    /// Push a single contiguous `[lo, hi)` group without deduplicating (preserves exact order
    /// for tandem UTR EM groups).
    #[inline]
    pub(crate) fn push_single_run(&mut self, lo: u32, hi: u32, weight: f64) {
        self.push_single_run_with_denom_src(lo, hi, weight, u16::MAX);
    }

    /// Push a single contiguous `[lo, hi)` group with an optional `denom_src` link to an earlier
    /// identical group (`u16::MAX` = none).
    #[inline]
    pub(crate) fn push_single_run_with_denom_src(
        &mut self,
        lo: u32,
        hi: u32,
        weight: f64,
        denom_src: u16,
    ) {
        debug_assert!(lo < hi);
        self.groups.push(AmbigGroup {
            kind: GroupKind::SingleRun,
            denom_src,
            start: lo,
            end: hi,
            num_paths: hi - lo,
            weight,
        });
    }

    /// Add a single contiguous `[lo, hi)` group, merging weight into any existing identical group.
    #[inline]
    pub(crate) fn add_single_run_merged(&mut self, lo: u16, hi: u16, weight: f64) {
        let (lo32, hi32) = (lo as u32, hi as u32);
        for g in &mut self.groups {
            if g.kind == GroupKind::SingleRun && g.start == lo32 && g.end == hi32 {
                g.weight += weight;
                return;
            }
        }
        self.groups.push(AmbigGroup {
            kind: GroupKind::SingleRun,
            denom_src: u16::MAX,
            start: lo32,
            end: hi32,
            num_paths: hi32 - lo32,
            weight,
        });
    }

    /// Add a multi-run (`cur_runs.len() >= 2`) strictly-increasing group, merging weight into any
    /// existing identical group.
    pub(crate) fn add_runs_merged(
        &mut self,
        cur_runs: &[(u16, u16)],
        num_paths: usize,
        weight: f64,
        scratch_ids: &mut Vec<u16>,
    ) {
        debug_assert!(cur_runs.len() >= 2);
        let num_paths32 = num_paths as u32;
        if cur_runs.len() * 2 >= num_paths {
            scratch_ids.clear();
            for &(lo, hi) in cur_runs {
                for pid in lo..hi {
                    scratch_ids.push(pid);
                }
            }
            for g in &mut self.groups {
                if g.kind == GroupKind::Ids
                    && g.num_paths == num_paths32
                    && self.ids[g.start as usize..g.end as usize] == *scratch_ids.as_slice()
                {
                    g.weight += weight;
                    return;
                }
            }
            let start = self.ids.len() as u32;
            self.ids.extend_from_slice(scratch_ids);
            let end = self.ids.len() as u32;
            self.groups.push(AmbigGroup {
                kind: GroupKind::Ids,
                denom_src: u16::MAX,
                start,
                end,
                num_paths: num_paths32,
                weight,
            });
        } else {
            for g in &mut self.groups {
                if g.kind == GroupKind::Runs
                    && g.num_paths == num_paths32
                    && self.runs[g.start as usize..g.end as usize] == *cur_runs
                {
                    g.weight += weight;
                    return;
                }
            }
            let start = self.runs.len() as u32;
            self.runs.extend_from_slice(cur_runs);
            let end = self.runs.len() as u32;
            self.groups.push(AmbigGroup {
                kind: GroupKind::Runs,
                denom_src: u16::MAX,
                start,
                end,
                num_paths: num_paths32,
                weight,
            });
        }
    }

    /// Convert legacy `&[(Vec<usize>, f64)]` groups into flat [`AmbigRuns`] preserving exact group
    /// and element order. Returns `None` only if `n_tot > u16::MAX` or any path ID is out of range.
    pub(crate) fn from_slices(ambig: &[(Vec<usize>, f64)], n_tot: usize) -> Option<Self> {
        if n_tot > u16::MAX as usize {
            return None;
        }
        let mut out = Self {
            runs: Vec::new(),
            ids: Vec::new(),
            groups: Vec::with_capacity(ambig.len()),
        };
        let mut cur_runs: Vec<(u16, u16)> = Vec::new();
        for (paths, w) in ambig {
            if *w <= 0.0 || paths.is_empty() {
                continue;
            }
            if paths.iter().any(|&p| p >= n_tot) {
                return None;
            }
            let k = paths.len();
            if k == 1 {
                let p = paths[0] as u32;
                out.push_single_run(p, p + 1, *w);
                continue;
            }
            let strictly_inc = paths.windows(2).all(|win| win[0] < win[1]);
            if strictly_inc {
                cur_runs.clear();
                let mut r_lo = paths[0] as u16;
                let mut r_hi = r_lo + 1;
                for &p in &paths[1..] {
                    let p16 = p as u16;
                    if p16 == r_hi {
                        r_hi += 1;
                    } else {
                        cur_runs.push((r_lo, r_hi));
                        r_lo = p16;
                        r_hi = p16 + 1;
                    }
                }
                if cur_runs.is_empty() {
                    out.push_single_run(r_lo as u32, r_hi as u32, *w);
                } else {
                    cur_runs.push((r_lo, r_hi));
                    if cur_runs.len() * 2 >= k {
                        let start = out.ids.len() as u32;
                        out.ids.extend(paths.iter().map(|&p| p as u16));
                        let end = out.ids.len() as u32;
                        out.groups.push(AmbigGroup {
                            kind: GroupKind::Ids,
                            denom_src: u16::MAX,
                            start,
                            end,
                            num_paths: k as u32,
                            weight: *w,
                        });
                    } else {
                        let start = out.runs.len() as u32;
                        out.runs.extend_from_slice(&cur_runs);
                        let end = out.runs.len() as u32;
                        out.groups.push(AmbigGroup {
                            kind: GroupKind::Runs,
                            denom_src: u16::MAX,
                            start,
                            end,
                            num_paths: k as u32,
                            weight: *w,
                        });
                    }
                }
            } else {
                let start = out.ids.len() as u32;
                out.ids.extend(paths.iter().map(|&p| p as u16));
                let end = out.ids.len() as u32;
                out.groups.push(AmbigGroup {
                    kind: GroupKind::Ids,
                    denom_src: u16::MAX,
                    start,
                    end,
                    num_paths: k as u32,
                    weight: *w,
                });
            }
        }
        Some(out)
    }
}

/// Pure-`std`, zero-`unsafe` stack-backed buffer (`<= N` elements inline, spilling to `Vec` above `N`).
pub(crate) enum SmallBuf<T: Copy, const N: usize> {
    Inline { buf: [T; N], len: usize },
    Heap(Vec<T>),
}

impl<T: Copy, const N: usize> SmallBuf<T, N> {
    #[inline]
    fn new(default: T) -> Self {
        Self::Inline {
            buf: [default; N],
            len: 0,
        }
    }

    #[inline]
    fn filled(val: T, len: usize) -> Self {
        if len <= N {
            Self::Inline {
                buf: [val; N],
                len,
            }
        } else {
            Self::Heap(vec![val; len])
        }
    }

    #[inline]
    fn len(&self) -> usize {
        match self {
            Self::Inline { len, .. } => *len,
            Self::Heap(v) => v.len(),
        }
    }

    #[inline]
    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[inline]
    pub(crate) fn as_slice(&self) -> &[T] {
        match self {
            Self::Inline { buf, len } => &buf[..*len],
            Self::Heap(v) => v.as_slice(),
        }
    }

    #[inline]
    pub(crate) fn as_mut_slice(&mut self) -> &mut [T] {
        match self {
            Self::Inline { buf, len } => &mut buf[..*len],
            Self::Heap(v) => v.as_mut_slice(),
        }
    }

    #[inline]
    fn push(&mut self, val: T) {
        match self {
            Self::Inline { buf, len } => {
                if *len < N {
                    buf[*len] = val;
                    *len += 1;
                } else {
                    let mut v = Vec::with_capacity(N * 2);
                    v.extend_from_slice(&buf[..*len]);
                    v.push(val);
                    *self = Self::Heap(v);
                }
            }
            Self::Heap(v) => v.push(val),
        }
    }

    #[inline]
    fn extend_from_slice(&mut self, src: &[T]) {
        match self {
            Self::Inline { buf, len } => {
                let new_len = *len + src.len();
                if new_len <= N {
                    buf[*len..new_len].copy_from_slice(src);
                    *len = new_len;
                } else {
                    let mut v = Vec::with_capacity(new_len.max(N * 2));
                    v.extend_from_slice(&buf[..*len]);
                    v.extend_from_slice(src);
                    *self = Self::Heap(v);
                }
            }
            Self::Heap(v) => v.extend_from_slice(src),
        }
    }

    #[inline]
    fn truncate(&mut self, new_len: usize) {
        match self {
            Self::Inline { len, .. } => {
                if new_len < *len {
                    *len = new_len;
                }
            }
            Self::Heap(v) => v.truncate(new_len),
        }
    }
}

/// Pre-built per-event 4-way lockstep denominator plan shared between `solve_local_path_em`
/// and `sample_complex_event_gibbs_runs` (`SmallBuf` avoids heap allocations for `G <= 64`).
///
/// Groups are partitioned by kind and sorted descending by `num_paths` so 4-way lockstep `denom`
/// batches have matched lengths while preserving exact left-to-right IEEE-754 summation per group
/// and exact original `0..G` group order during E-step updates and Gibbs multinomial draws.
pub(crate) struct DenomPlan {
    sr_idxs: SmallBuf<u32, 32>,
    runs_idxs: SmallBuf<u32, 32>,
    id_idxs: SmallBuf<u32, 32>,
    dup_pairs: SmallBuf<(u32, u32), 32>,
    pub(crate) denoms: SmallBuf<f64, 64>,
    pub(crate) scales: SmallBuf<f64, 64>,
}

#[inline]
fn init_contig_stream<'a>(
    g: &AmbigGroup,
    prev: &'a [f64],
    runs: &'a [(u16, u16)],
) -> (&'a [f64], &'a [(u16, u16)]) {
    let start = g.start as usize;
    let end = g.end as usize;
    if g.kind == GroupKind::SingleRun {
        (&prev[start..end], &[])
    } else {
        (&[], &runs[start..end])
    }
}

#[inline]
fn sum_runs_into(mut d: f64, prev: &[f64], runs: &[(u16, u16)]) -> f64 {
    for &(lo, hi) in runs {
        for &p in &prev[lo as usize..hi as usize] {
            d += p;
        }
    }
    d
}

impl DenomPlan {
    pub(crate) fn new(ambig: &AmbigRuns) -> Self {
        let g_len = ambig.groups.len();
        let mut sr_idxs: SmallBuf<u32, 32> = SmallBuf::new(0);
        let mut runs_idxs: SmallBuf<u32, 32> = SmallBuf::new(0);
        let mut id_idxs: SmallBuf<u32, 32> = SmallBuf::new(0);
        let mut dup_pairs: SmallBuf<(u32, u32), 32> = SmallBuf::new((0, 0));
        for (i, g) in ambig.groups.iter().enumerate() {
            if g.denom_src != u16::MAX && (g.denom_src as usize) < i {
                dup_pairs.push((i as u32, g.denom_src as u32));
                continue;
            }
            match g.kind {
                GroupKind::SingleRun => sr_idxs.push(i as u32),
                GroupKind::Runs => runs_idxs.push(i as u32),
                GroupKind::Ids => id_idxs.push(i as u32),
            }
        }
        sr_idxs.as_mut_slice().sort_unstable_by(|&a, &b| {
            ambig.groups[b as usize]
                .num_paths
                .cmp(&ambig.groups[a as usize].num_paths)
        });
        if !runs_idxs.is_empty() {
            // Fold trailing `sr_idxs.len() % 4` SingleRun groups into `runs_idxs` so leftover
            // SingleRun groups pair with Runs groups into full 4-way lockstep batches.
            let sr_rem = sr_idxs.len() % 4;
            if sr_rem != 0 {
                let keep = sr_idxs.len() - sr_rem;
                runs_idxs.extend_from_slice(&sr_idxs.as_slice()[keep..]);
                sr_idxs.truncate(keep);
            }
            runs_idxs.as_mut_slice().sort_unstable_by(|&a, &b| {
                ambig.groups[b as usize]
                    .num_paths
                    .cmp(&ambig.groups[a as usize].num_paths)
            });
        }
        id_idxs.as_mut_slice().sort_unstable_by(|&a, &b| {
            ambig.groups[b as usize]
                .num_paths
                .cmp(&ambig.groups[a as usize].num_paths)
        });
        Self {
            sr_idxs,
            runs_idxs,
            id_idxs,
            dup_pairs,
            denoms: SmallBuf::filled(0.0, g_len),
            scales: SmallBuf::filled(0.0, g_len),
        }
    }

    /// Compute exact left-to-right `denoms[0..G]` across all groups in 4-way register-local
    /// lockstep (`SingleRun`, `Runs` with folded `SingleRun` remainders, and `Ids`), plus copy
    /// any linked duplicate `denom_src` pairs.
    pub(crate) fn compute_denoms(&mut self, ambig: &AmbigRuns, weights: &[f64]) {
        let groups = &ambig.groups;
        let g_len = groups.len();
        debug_assert_eq!(self.denoms.len(), g_len);
        let denoms = &mut self.denoms.as_mut_slice()[..g_len];

        // Denom pass (SingleRun): 4-way (and 2-way tail) lockstep summation
        let sr = self.sr_idxs.as_slice();
        let mut i = 0;
        while i + 4 <= sr.len() {
            let (i0, i1, i2, i3) = (
                sr[i] as usize,
                sr[i + 1] as usize,
                sr[i + 2] as usize,
                sr[i + 3] as usize,
            );
            let (g0, g1, g2, g3) = (&groups[i0], &groups[i1], &groups[i2], &groups[i3]);
            let p0 = &weights[g0.start as usize..g0.end as usize];
            let p1 = &weights[g1.start as usize..g1.end as usize];
            let p2 = &weights[g2.start as usize..g2.end as usize];
            let p3 = &weights[g3.start as usize..g3.end as usize];
            let m = p0.len().min(p1.len()).min(p2.len()).min(p3.len());
            let (s0, r0) = p0.split_at(m);
            let (s1, r1) = p1.split_at(m);
            let (s2, r2) = p2.split_at(m);
            let (s3, r3) = p3.split_at(m);
            let (mut d0, mut d1, mut d2, mut d3) = (0.0, 0.0, 0.0, 0.0);
            for k in 0..m {
                d0 += s0[k];
                d1 += s1[k];
                d2 += s2[k];
                d3 += s3[k];
            }
            for &p in r0 {
                d0 += p;
            }
            for &p in r1 {
                d1 += p;
            }
            for &p in r2 {
                d2 += p;
            }
            for &p in r3 {
                d3 += p;
            }
            denoms[i0] = d0;
            denoms[i1] = d1;
            denoms[i2] = d2;
            denoms[i3] = d3;
            i += 4;
        }
        while i + 2 <= sr.len() {
            let (i0, i1) = (sr[i] as usize, sr[i + 1] as usize);
            let (g0, g1) = (&groups[i0], &groups[i1]);
            let p0 = &weights[g0.start as usize..g0.end as usize];
            let p1 = &weights[g1.start as usize..g1.end as usize];
            let m = p0.len().min(p1.len());
            let (s0, r0) = p0.split_at(m);
            let (s1, r1) = p1.split_at(m);
            let (mut d0, mut d1) = (0.0, 0.0);
            for k in 0..m {
                d0 += s0[k];
                d1 += s1[k];
            }
            for &p in r0 {
                d0 += p;
            }
            for &p in r1 {
                d1 += p;
            }
            denoms[i0] = d0;
            denoms[i1] = d1;
            i += 2;
        }
        if i < sr.len() {
            let i0 = sr[i] as usize;
            let g0 = &groups[i0];
            let mut d0 = 0.0;
            for &p in &weights[g0.start as usize..g0.end as usize] {
                d0 += p;
            }
            denoms[i0] = d0;
        }

        // Denom pass (Runs + any folded SingleRun remainder): 4-way / 2-way register-local lockstep
        let rg = self.runs_idxs.as_slice();
        let mut i = 0;
        while i + 4 <= rg.len() {
            let (i0, i1, i2, i3) = (
                rg[i] as usize,
                rg[i + 1] as usize,
                rg[i + 2] as usize,
                rg[i + 3] as usize,
            );
            let (mut c0, mut r0) = init_contig_stream(&groups[i0], weights, &ambig.runs);
            let (mut c1, mut r1) = init_contig_stream(&groups[i1], weights, &ambig.runs);
            let (mut c2, mut r2) = init_contig_stream(&groups[i2], weights, &ambig.runs);
            let (mut c3, mut r3) = init_contig_stream(&groups[i3], weights, &ambig.runs);
            let (mut d0, mut d1, mut d2, mut d3) = (0.0, 0.0, 0.0, 0.0);
            'batch4: loop {
                while c0.is_empty() {
                    if let Some((&(lo, hi), rest)) = r0.split_first() {
                        r0 = rest;
                        c0 = &weights[lo as usize..hi as usize];
                    } else {
                        break 'batch4;
                    }
                }
                while c1.is_empty() {
                    if let Some((&(lo, hi), rest)) = r1.split_first() {
                        r1 = rest;
                        c1 = &weights[lo as usize..hi as usize];
                    } else {
                        break 'batch4;
                    }
                }
                while c2.is_empty() {
                    if let Some((&(lo, hi), rest)) = r2.split_first() {
                        r2 = rest;
                        c2 = &weights[lo as usize..hi as usize];
                    } else {
                        break 'batch4;
                    }
                }
                while c3.is_empty() {
                    if let Some((&(lo, hi), rest)) = r3.split_first() {
                        r3 = rest;
                        c3 = &weights[lo as usize..hi as usize];
                    } else {
                        break 'batch4;
                    }
                }
                let m = c0.len().min(c1.len()).min(c2.len()).min(c3.len());
                let (s0, t0) = c0.split_at(m);
                let (s1, t1) = c1.split_at(m);
                let (s2, t2) = c2.split_at(m);
                let (s3, t3) = c3.split_at(m);
                for k in 0..m {
                    d0 += s0[k];
                    d1 += s1[k];
                    d2 += s2[k];
                    d3 += s3[k];
                }
                c0 = t0;
                c1 = t1;
                c2 = t2;
                c3 = t3;
            }
            for &p in c0 {
                d0 += p;
            }
            d0 = sum_runs_into(d0, weights, r0);
            for &p in c1 {
                d1 += p;
            }
            d1 = sum_runs_into(d1, weights, r1);
            for &p in c2 {
                d2 += p;
            }
            d2 = sum_runs_into(d2, weights, r2);
            for &p in c3 {
                d3 += p;
            }
            d3 = sum_runs_into(d3, weights, r3);
            denoms[i0] = d0;
            denoms[i1] = d1;
            denoms[i2] = d2;
            denoms[i3] = d3;
            i += 4;
        }
        while i + 2 <= rg.len() {
            let (i0, i1) = (rg[i] as usize, rg[i + 1] as usize);
            let (mut c0, mut r0) = init_contig_stream(&groups[i0], weights, &ambig.runs);
            let (mut c1, mut r1) = init_contig_stream(&groups[i1], weights, &ambig.runs);
            let (mut d0, mut d1) = (0.0, 0.0);
            'batch2: loop {
                while c0.is_empty() {
                    if let Some((&(lo, hi), rest)) = r0.split_first() {
                        r0 = rest;
                        c0 = &weights[lo as usize..hi as usize];
                    } else {
                        break 'batch2;
                    }
                }
                while c1.is_empty() {
                    if let Some((&(lo, hi), rest)) = r1.split_first() {
                        r1 = rest;
                        c1 = &weights[lo as usize..hi as usize];
                    } else {
                        break 'batch2;
                    }
                }
                let m = c0.len().min(c1.len());
                let (s0, t0) = c0.split_at(m);
                let (s1, t1) = c1.split_at(m);
                for k in 0..m {
                    d0 += s0[k];
                    d1 += s1[k];
                }
                c0 = t0;
                c1 = t1;
            }
            for &p in c0 {
                d0 += p;
            }
            d0 = sum_runs_into(d0, weights, r0);
            for &p in c1 {
                d1 += p;
            }
            d1 = sum_runs_into(d1, weights, r1);
            denoms[i0] = d0;
            denoms[i1] = d1;
            i += 2;
        }
        if i < rg.len() {
            let i0 = rg[i] as usize;
            let (c0, r0) = init_contig_stream(&groups[i0], weights, &ambig.runs);
            let mut d0 = 0.0;
            for &p in c0 {
                d0 += p;
            }
            denoms[i0] = sum_runs_into(d0, weights, r0);
        }

        // Denom pass (Ids): 4-way (and 2-way tail) lockstep summation
        let ig = self.id_idxs.as_slice();
        let mut i = 0;
        while i + 4 <= ig.len() {
            let (i0, i1, i2, i3) = (
                ig[i] as usize,
                ig[i + 1] as usize,
                ig[i + 2] as usize,
                ig[i + 3] as usize,
            );
            let (g0, g1, g2, g3) = (&groups[i0], &groups[i1], &groups[i2], &groups[i3]);
            let p0 = &ambig.ids[g0.start as usize..g0.end as usize];
            let p1 = &ambig.ids[g1.start as usize..g1.end as usize];
            let p2 = &ambig.ids[g2.start as usize..g2.end as usize];
            let p3 = &ambig.ids[g3.start as usize..g3.end as usize];
            let m = p0.len().min(p1.len()).min(p2.len()).min(p3.len());
            let (s0, r0) = p0.split_at(m);
            let (s1, r1) = p1.split_at(m);
            let (s2, r2) = p2.split_at(m);
            let (s3, r3) = p3.split_at(m);
            let (mut d0, mut d1, mut d2, mut d3) = (0.0, 0.0, 0.0, 0.0);
            for k in 0..m {
                d0 += weights[s0[k] as usize];
                d1 += weights[s1[k] as usize];
                d2 += weights[s2[k] as usize];
                d3 += weights[s3[k] as usize];
            }
            for &pid in r0 {
                d0 += weights[pid as usize];
            }
            for &pid in r1 {
                d1 += weights[pid as usize];
            }
            for &pid in r2 {
                d2 += weights[pid as usize];
            }
            for &pid in r3 {
                d3 += weights[pid as usize];
            }
            denoms[i0] = d0;
            denoms[i1] = d1;
            denoms[i2] = d2;
            denoms[i3] = d3;
            i += 4;
        }
        while i + 2 <= ig.len() {
            let (i0, i1) = (ig[i] as usize, ig[i + 1] as usize);
            let (g0, g1) = (&groups[i0], &groups[i1]);
            let p0 = &ambig.ids[g0.start as usize..g0.end as usize];
            let p1 = &ambig.ids[g1.start as usize..g1.end as usize];
            let m = p0.len().min(p1.len());
            let (s0, r0) = p0.split_at(m);
            let (s1, r1) = p1.split_at(m);
            let (mut d0, mut d1) = (0.0, 0.0);
            for k in 0..m {
                d0 += weights[s0[k] as usize];
                d1 += weights[s1[k] as usize];
            }
            for &pid in r0 {
                d0 += weights[pid as usize];
            }
            for &pid in r1 {
                d1 += weights[pid as usize];
            }
            denoms[i0] = d0;
            denoms[i1] = d1;
            i += 2;
        }
        if i < ig.len() {
            let i0 = ig[i] as usize;
            let g0 = &groups[i0];
            let mut d0 = 0.0;
            for &pid in &ambig.ids[g0.start as usize..g0.end as usize] {
                d0 += weights[pid as usize];
            }
            denoms[i0] = d0;
        }

        // Reuse bit-identical denoms for linked duplicate groups (e.g. tandem UTR node/edge pairs)
        for &(dup, src) in self.dup_pairs.as_slice() {
            denoms[dup as usize] = denoms[src as usize];
        }
    }

    /// Compute `denoms[0..G]` in 4-way lockstep and pipeline branchless reciprocals
    /// `scales[i] = 1.0 / denoms[i]` once per Gibbs sweep (callers check `denom > 0.0` before use).
    pub(crate) fn compute_denoms_and_invs(&mut self, ambig: &AmbigRuns, pi: &[f64]) {
        self.compute_denoms(ambig, pi);
        let g_len = ambig.groups.len();
        debug_assert_eq!(self.scales.len(), g_len);
        for (&d, inv_out) in self.denoms.as_slice()[..g_len]
            .iter()
            .zip(self.scales.as_mut_slice()[..g_len].iter_mut())
        {
            *inv_out = 1.0 / d;
        }
    }
}

#[inline]
fn group_last_pid(ambig: &AmbigRuns, g: &AmbigGroup) -> usize {
    let end = g.end as usize;
    match g.kind {
        GroupKind::SingleRun => end - 1,
        GroupKind::Runs => (ambig.runs[end - 1].1 as usize) - 1,
        GroupKind::Ids => ambig.ids[end - 1] as usize,
    }
}

#[inline]
fn nth_in_runs(runs: &[(u16, u16)], mut idx: usize) -> usize {
    for &(lo, hi) in runs {
        let len = (hi - lo) as usize;
        if idx < len {
            return (lo as usize) + idx;
        }
        idx -= len;
    }
    (runs[runs.len() - 1].1 as usize) - 1
}

/// Exact 64-bit integer threshold `T` such that for any `r = next_u64()`:
/// `uniform_open(r) <= c`  <=>  `r < T`  (equivalently `c < uniform_open(r)`  <=>  `T <= r`).
///
/// Valid for all finite `0.0 <= c < 1.0 - f64::EPSILON`.
#[inline]
fn cdf_to_u64_thresh(c: f64) -> u64 {
    const SCALE: f64 = (1u64 << 53) as f64;
    const INV_SCALE: f64 = 1.0 / SCALE; // exact 2^-53
    if c >= INV_SCALE {
        (((c * SCALE) as u64) + 1) << 11
    } else if c >= f64::MIN_POSITIVE {
        1u64 << 11
    } else {
        0
    }
}

/// Add `n_int` unit draws plus optional fractional draw `frac` to `counts[pid]`, preserving
/// exact IEEE-754 left-to-right addition rounding when `counts[pid]` is non-integer or `> 2^52`.
#[inline]
fn add_unit_draws(counts: &mut [f64], pid: usize, n_int: usize, frac: f64, has_frac: bool) {
    let cur = counts[pid];
    if cur <= 4_503_599_627_370_496.0 && cur == cur.trunc() {
        counts[pid] = cur + (n_int as f64);
    } else {
        let mut c = cur;
        for _ in 0..n_int {
            c += 1.0;
        }
        counts[pid] = c;
    }
    if has_frac {
        counts[pid] += frac;
    }
}

/// Summary returned by the local-event two-block data-augmented Gibbs sampler.
#[derive(Copy, Clone, Debug)]
pub struct GibbsPosteriorSummary {
    /// Empirical posterior mean of `Psi = sum_{p in inc} pi_p`.
    pub mean_psi: f64,
    /// Empirical posterior variance of `Psi` (`Inf_Var`, column 15 of `.psi.gz`).
    pub inf_var: f64,
    /// Empirical 5th percentile of `Psi` (`CI_Lo`).
    pub ci_lo: f64,
    /// Empirical 95th percentile of `Psi` (`CI_Hi`).
    pub ci_hi: f64,
}

/// Precomputed Marsaglia-Tsang and underflow-cutoff parameters for a constant prior `alpha`.
#[derive(Copy, Clone)]
struct PriorGammaParams {
    alpha: f64,
    /// `d = (alpha + 1.0) - (1.0 / 3.0)` when `alpha < 1.0`, else `alpha - (1.0 / 3.0)`.
    d: f64,
    /// `c = 1.0 / (9.0 * d).sqrt()`.
    c: f64,
    /// Conservative threshold `(-700.0001 * alpha).exp()` when `alpha < 1.0` so any
    /// `u < u_safe_cut` is guaranteed to satisfy `u.ln() / alpha < -700.0` without calling `ln`.
    u_safe_cut: f64,
    is_lt_one: bool,
    is_finite_pos: bool,
}

impl PriorGammaParams {
    #[inline]
    fn new(alpha: f64) -> Self {
        if !alpha.is_finite() || alpha <= 0.0 {
            return Self {
                alpha,
                d: 0.0,
                c: 0.0,
                u_safe_cut: 0.0,
                is_lt_one: false,
                is_finite_pos: false,
            };
        }
        if alpha < 1.0 {
            let d = (alpha + 1.0) - (1.0 / 3.0);
            let c = 1.0 / (9.0 * d).sqrt();
            let u_safe_cut = (-700.0001 * alpha).exp();
            Self {
                alpha,
                d,
                c,
                u_safe_cut,
                is_lt_one: true,
                is_finite_pos: true,
            }
        } else {
            let d = alpha - (1.0 / 3.0);
            let c = 1.0 / (9.0 * d).sqrt();
            Self {
                alpha,
                d,
                c,
                u_safe_cut: 0.0,
                is_lt_one: false,
                is_finite_pos: true,
            }
        }
    }
}

/// Stride `B` of the compile-time 4-bit nibble GF(2) jump table `M^B` for `Xoshiro256++`.
///
/// A 4-bit nibble table is `16 * 4 * 16 * 32 = 32 KiB`, staying resident in private L1D on
/// x86_64 (32-48 KiB), Graviton4 (64 KiB), and Apple Silicon (128 KiB).
const XOSHIRO_JUMP_STRIDE: usize = 128;

/// 32 KiB compile-time 4-bit nibble GF(2) transition table for advancing `Xoshiro256++` by
/// [`XOSHIRO_JUMP_STRIDE`] steps in one table pass (`[16 nibbles][4 state words][16 values][4 u64]`).
type XoshiroNibbleTable = [[[[u64; 4]; 16]; 4]; 16];

const fn xoshiro_step_const(mut s: [u64; 4]) -> [u64; 4] {
    let t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = s[3].rotate_left(45);
    s
}

const fn xor4_const(a: [u64; 4], b: [u64; 4]) -> [u64; 4] {
    [a[0] ^ b[0], a[1] ^ b[1], a[2] ^ b[2], a[3] ^ b[3]]
}

const fn build_xoshiro_nibble_table(steps: usize) -> XoshiroNibbleTable {
    let mut basis = [[0u64; 4]; 256];
    let mut k = 0;
    while k < 256 {
        let mut s = [0u64; 4];
        s[k >> 6] = 1u64 << (k & 63);
        let mut j = 0;
        while j < steps {
            s = xoshiro_step_const(s);
            j += 1;
        }
        basis[k] = s;
        k += 1;
    }
    let mut table = [[[[0u64; 4]; 16]; 4]; 16];
    let mut w = 0;
    while w < 4 {
        let mut nib = 0;
        while nib < 16 {
            let base = (w * 16 + nib) * 4;
            let b0 = basis[base];
            let b1 = basis[base + 1];
            let b2 = basis[base + 2];
            let b3 = basis[base + 3];
            let mut m = 0;
            while m < 16 {
                let mut acc = [0u64; 4];
                if (m & 1) != 0 {
                    acc = xor4_const(acc, b0);
                }
                if (m & 2) != 0 {
                    acc = xor4_const(acc, b1);
                }
                if (m & 4) != 0 {
                    acc = xor4_const(acc, b2);
                }
                if (m & 8) != 0 {
                    acc = xor4_const(acc, b3);
                }
                table[nib][w][m] = acc;
                m += 1;
            }
            nib += 1;
        }
        w += 1;
    }
    table
}

static XOSHIRO_JUMP_128: XoshiroNibbleTable = build_xoshiro_nibble_table(XOSHIRO_JUMP_STRIDE);

/// Advance a `Xoshiro256++` state by exactly `128` transitions via the GF(2) 4-bit nibble table.
#[inline(never)]
fn xoshiro_jump_128(s: [u64; 4]) -> [u64; 4] {
    let mut a = [0u64; 4];
    let mut b = [0u64; 4];
    let mut c = [0u64; 4];
    let mut d = [0u64; 4];
    let [mut w0, mut w1, mut w2, mut w3] = s;
    for pair in 0..8 {
        let r0 = &XOSHIRO_JUMP_128[pair * 2];
        let r1 = &XOSHIRO_JUMP_128[pair * 2 + 1];
        let e0 = r0[0][(w0 & 0xF) as usize];
        let e1 = r0[1][(w1 & 0xF) as usize];
        let e2 = r0[2][(w2 & 0xF) as usize];
        let e3 = r0[3][(w3 & 0xF) as usize];
        let f0 = r1[0][((w0 >> 4) & 0xF) as usize];
        let f1 = r1[1][((w1 >> 4) & 0xF) as usize];
        let f2 = r1[2][((w2 >> 4) & 0xF) as usize];
        let f3 = r1[3][((w3 >> 4) & 0xF) as usize];
        for j in 0..4 {
            a[j] ^= e0[j] ^ f0[j];
            b[j] ^= e1[j] ^ f1[j];
            c[j] ^= e2[j] ^ f2[j];
            d[j] ^= e3[j] ^ f3[j];
        }
        w0 >>= 8;
        w1 >>= 8;
        w2 >>= 8;
        w3 >>= 8;
    }
    [
        a[0] ^ b[0] ^ c[0] ^ d[0],
        a[1] ^ b[1] ^ c[1] ^ d[1],
        a[2] ^ b[2] ^ c[2] ^ d[2],
        a[3] ^ b[3] ^ c[3] ^ d[3],
    ]
}

/// Advance register-local `Xoshiro256++` state by `steps` scalar transitions (`steps < 128`).
#[inline]
fn advance_state_small(
    mut s0: u64,
    mut s1: u64,
    mut s2: u64,
    mut s3: u64,
    steps: usize,
) -> (u64, u64, u64, u64) {
    for _ in 0..steps {
        let t = s1 << 17;
        s2 ^= s0;
        s3 ^= s1;
        s1 ^= s2;
        s0 ^= s3;
        s2 ^= t;
        s3 = s3.rotate_left(45);
    }
    (s0, s1, s2, s3)
}

/// Cold multi-jump helper for `steps >= 128` in `advance_state` / Phase 1 `pending_adv`
/// (kept out of line so Phase 1's hot loop keeps `s0..s3` in scalar GPRs).
#[cold]
#[inline(never)]
fn advance_state_jump_128(mut s: [u64; 4], mut steps: usize) -> ([u64; 4], usize) {
    while steps >= XOSHIRO_JUMP_STRIDE {
        s = xoshiro_jump_128(s);
        steps -= XOSHIRO_JUMP_STRIDE;
    }
    (s, steps)
}

/// Advance register-local `Xoshiro256++` state by `steps` transitions using `M^128` jumps
/// when `steps >= 128` and a tight scalar loop for the remaining `< 128` steps.
#[inline]
fn advance_state_vals(
    mut s0: u64,
    mut s1: u64,
    mut s2: u64,
    mut s3: u64,
    mut steps: usize,
) -> (u64, u64, u64, u64) {
    if steps >= XOSHIRO_JUMP_STRIDE {
        let (arr, rem) = advance_state_jump_128([s0, s1, s2, s3], steps);
        [s0, s1, s2, s3] = arr;
        steps = rem;
    }
    advance_state_small(s0, s1, s2, s3, steps)
}

/// Count Bernoulli hits in register-local `Xoshiro256++` state `(s0, s1, s2, s3)` across `n_int`
/// unit trials plus optional fractional trial `frac` where a hit is `next_u64() < thresh_u64`.
#[inline]
#[allow(clippy::too_many_arguments)]
fn count_u64_below_vals(
    mut s0: u64,
    mut s1: u64,
    mut s2: u64,
    mut s3: u64,
    n_int: usize,
    frac: f64,
    has_frac: bool,
    thresh_u64: u64,
) -> (u64, u64, u64, u64, f64) {
    let mut hits_int = 0u64;
    for _ in 0..n_int {
        let res = s0.wrapping_add(s3).rotate_left(23).wrapping_add(s0);
        let t = s1 << 17;
        s2 ^= s0;
        s3 ^= s1;
        s1 ^= s2;
        s0 ^= s3;
        s2 ^= t;
        s3 = s3.rotate_left(45);
        hits_int += u64::from(res < thresh_u64);
    }
    let mut hits = hits_int as f64;
    if has_frac {
        let res = s0.wrapping_add(s3).rotate_left(23).wrapping_add(s0);
        let t = s1 << 17;
        s2 ^= s0;
        s3 ^= s1;
        s1 ^= s2;
        s0 ^= s3;
        s2 ^= t;
        s3 = s3.rotate_left(45);
        if res < thresh_u64 {
            hits += frac;
        }
    }
    (s0, s1, s2, s3, hits)
}

/// 1-lane 2-step unrolled scanner for `r < (1u64 << 11)` with zero-false-negative pairwise filter
/// and branchless odd-step tail (avoids 50/50 branch misprediction on odd batch lengths).
#[inline]
fn scan_u11_1lane_pair(
    mut s0: u64,
    mut s1: u64,
    mut s2: u64,
    mut s3: u64,
    steps: usize,
) -> (u64, u64, u64, u64, bool) {
    const THRESH: u64 = 1u64 << 11;
    let mut hit = false;
    for _ in 0..(steps >> 1) {
        let r0 = s0.wrapping_add(s3).rotate_left(23).wrapping_add(s0);
        let t = s1 << 17;
        s2 ^= s0;
        s3 ^= s1;
        s1 ^= s2;
        s0 ^= s3;
        s2 ^= t;
        s3 = s3.rotate_left(45);

        let r1 = s0.wrapping_add(s3).rotate_left(23).wrapping_add(s0);
        let t = s1 << 17;
        s2 ^= s0;
        s3 ^= s1;
        s1 ^= s2;
        s0 ^= s3;
        s2 ^= t;
        s3 = s3.rotate_left(45);

        if (r0 & r1) < THRESH {
            hit = true;
        }
    }
    let r0 = s0.wrapping_add(s3).rotate_left(23).wrapping_add(s0);
    let t = s1 << 17;
    let n2_pre = s2 ^ s0;
    let n3_pre = s3 ^ s1;
    let n1 = s1 ^ n2_pre;
    let n0 = s0 ^ n3_pre;
    let n2 = n2_pre ^ t;
    let n3 = n3_pre.rotate_left(45);
    let odd = (steps & 1) != 0;
    s0 = if odd { n0 } else { s0 };
    s1 = if odd { n1 } else { s1 };
    s2 = if odd { n2 } else { s2 };
    s3 = if odd { n3 } else { s3 };
    hit |= odd & (r0 < THRESH);
    (s0, s1, s2, s3, hit)
}

#[inline]
fn step_u11_2lane(
    l0: [u64; 4],
    l1: [u64; 4],
    iters: usize,
) -> ([u64; 4], [u64; 4], bool) {
    const THRESH: u64 = 1u64 << 11;
    let [mut a0, mut a1, mut a2, mut a3] = l0;
    let [mut b0, mut b1, mut b2, mut b3] = l1;
    let mut hit = false;
    for _ in 0..iters {
        let r0 = a0.wrapping_add(a3).rotate_left(23).wrapping_add(a0);
        let t = a1 << 17;
        a2 ^= a0;
        a3 ^= a1;
        a1 ^= a2;
        a0 ^= a3;
        a2 ^= t;
        a3 = a3.rotate_left(45);

        let r1 = b0.wrapping_add(b3).rotate_left(23).wrapping_add(b0);
        let t = b1 << 17;
        b2 ^= b0;
        b3 ^= b1;
        b1 ^= b2;
        b0 ^= b3;
        b2 ^= t;
        b3 = b3.rotate_left(45);

        if (r0 & r1) < THRESH {
            hit = true;
        }
    }
    ([a0, a1, a2, a3], [b0, b1, b2, b3], hit)
}

#[inline]
fn step_u11_4lane(
    l0: [u64; 4],
    l1: [u64; 4],
    l2: [u64; 4],
    l3: [u64; 4],
    iters: usize,
) -> ([u64; 4], [u64; 4], [u64; 4], [u64; 4], bool) {
    const THRESH: u64 = 1u64 << 11;
    let [mut a0, mut a1, mut a2, mut a3] = l0;
    let [mut b0, mut b1, mut b2, mut b3] = l1;
    let [mut c0, mut c1, mut c2, mut c3] = l2;
    let [mut d0, mut d1, mut d2, mut d3] = l3;
    let mut hit = false;
    for _ in 0..iters {
        let r0 = a0.wrapping_add(a3).rotate_left(23).wrapping_add(a0);
        let t = a1 << 17;
        a2 ^= a0;
        a3 ^= a1;
        a1 ^= a2;
        a0 ^= a3;
        a2 ^= t;
        a3 = a3.rotate_left(45);

        let r1 = b0.wrapping_add(b3).rotate_left(23).wrapping_add(b0);
        let t = b1 << 17;
        b2 ^= b0;
        b3 ^= b1;
        b1 ^= b2;
        b0 ^= b3;
        b2 ^= t;
        b3 = b3.rotate_left(45);

        let r2 = c0.wrapping_add(c3).rotate_left(23).wrapping_add(c0);
        let t = c1 << 17;
        c2 ^= c0;
        c3 ^= c1;
        c1 ^= c2;
        c0 ^= c3;
        c2 ^= t;
        c3 = c3.rotate_left(45);

        let r3 = d0.wrapping_add(d3).rotate_left(23).wrapping_add(d0);
        let t = d1 << 17;
        d2 ^= d0;
        d3 ^= d1;
        d1 ^= d2;
        d0 ^= d3;
        d2 ^= t;
        d3 = d3.rotate_left(45);

        if (r0 & r1) < THRESH || (r2 & r3) < THRESH {
            hit = true;
        }
    }
    (
        [a0, a1, a2, a3],
        [b0, b1, b2, b3],
        [c0, c1, c2, c3],
        [d0, d1, d2, d3],
        hit,
    )
}

/// Multi-lane parallel `Xoshiro256++` scanner for `steps >= 166` consecutive `r < (1u64 << 11)`
/// checks, updating `state` in place and returning `maybe_hit` (zero false negatives).
#[inline(never)]
fn scan_u11_multi_lane(state: &mut [u64; 4], mut steps: usize) -> bool {
    const B: usize = XOSHIRO_JUMP_STRIDE;
    let mut s = *state;
    let mut any_hit = false;
    while steps >= 4 * B {
        let l1 = xoshiro_jump_128(s);
        let l2 = xoshiro_jump_128(l1);
        let l3 = xoshiro_jump_128(l2);
        let (_, _, _, end_s, h) = step_u11_4lane(s, l1, l2, l3, B);
        any_hit |= h;
        s = end_s;
        steps -= 4 * B;
    }
    if steps >= 2 * B {
        let l1 = xoshiro_jump_128(s);
        let (_, end_s, h) = step_u11_2lane(s, l1, B);
        any_hit |= h;
        s = end_s;
        steps -= 2 * B;
    }
    if steps >= B + 38 {
        let l1 = xoshiro_jump_128(s);
        let rem = steps - B;
        let (l0, end_s, h1) = step_u11_2lane(s, l1, rem);
        let (_, _, _, _, h2) = scan_u11_1lane_pair(l0[0], l0[1], l0[2], l0[3], B - rem);
        *state = end_s;
        return any_hit | h1 | h2;
    }
    if steps > 0 {
        let (e0, e1, e2, e3, h) = scan_u11_1lane_pair(s[0], s[1], s[2], s[3], steps);
        any_hit |= h;
        s = [e0, e1, e2, e3];
    }
    *state = s;
    any_hit
}

/// Bundled state passed ONLY on the `< 1e-6` cold `replay_u11_*` path so hot Phase-2 loop
/// variables (`rem_n`, `rem_p`, `n_int`, `frac`, `has_frac`, `steps`) stay in registers.
struct U11ReplayCtx {
    s: [u64; 4],
    rem_n: f64,
    rem_p: f64,
    n_int: usize,
    frac: f64,
    has_frac: bool,
    steps: usize,
}

/// Fast deterministic `Xoshiro256++` PRNG seeded via `SplitMix64`.
struct EventRng {
    s: [u64; 4],
    spare_normal: Option<f64>,
}

impl EventRng {
    #[inline]
    fn splitmix64(x: &mut u64) -> u64 {
        *x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = *x;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn from_event(global_seed: u64, gene_id: u32, node_1based: u32) -> Self {
        let mut sm = global_seed
            ^ ((gene_id as u64).wrapping_mul(0xD1B5_4A32_D192_ED03))
            ^ ((node_1based as u64).wrapping_mul(0x94D0_49BB_1331_11EB).rotate_left(17));
        let mut s = [0u64; 4];
        for slot in &mut s {
            *slot = Self::splitmix64(&mut sm);
        }
        if s == [0, 0, 0, 0] {
            s[0] = 0x9E37_79B9_7F4A_7C15;
        }
        Self {
            s,
            spare_normal: None,
        }
    }

    #[inline]
    fn next_u64(&mut self) -> u64 {
        let res = self.s[0]
            .wrapping_add(self.s[3])
            .rotate_left(23)
            .wrapping_add(self.s[0]);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        res
    }

    /// Advance the `Xoshiro256++` state by `steps` transitions in register-local variables without
    /// computing the output scrambler (`spare_normal` is preserved).
    #[inline]
    fn advance_state(&mut self, steps: usize) {
        let [s0, s1, s2, s3] = self.s;
        let (s0, s1, s2, s3) = advance_state_vals(s0, s1, s2, s3, steps);
        self.s = [s0, s1, s2, s3];
    }

    /// Count Bernoulli hits across `n_int` unit trials plus optional fractional trial `frac`
    /// where a hit is `next_u64() < thresh_u64` (exact integer equivalent of
    /// `uniform_open() < p` for `f64::MIN_POSITIVE < p <= 1.0 - f64::EPSILON`).
    #[inline]
    fn count_u64_below(
        &mut self,
        n_int: usize,
        frac: f64,
        has_frac: bool,
        thresh_u64: u64,
    ) -> f64 {
        let [s0, s1, s2, s3] = self.s;
        let (s0, s1, s2, s3, hits) =
            count_u64_below_vals(s0, s1, s2, s3, n_int, frac, has_frac, thresh_u64);
        self.s = [s0, s1, s2, s3];
        hits
    }

    /// Uniform float strictly in `(0.0, 1.0)`.
    #[inline]
    fn uniform_open(&mut self) -> f64 {
        // 53 random bits mapped into (0, 1)
        let u = (self.next_u64() >> 11) as f64 * (1.0 / ((1u64 << 53) as f64));
        u.clamp(f64::MIN_POSITIVE, 1.0 - f64::EPSILON)
    }

    /// Standard Normal `N(0, 1)` via Box-Muller with cached spare draw.
    #[inline]
    fn normal(&mut self) -> f64 {
        if let Some(z) = self.spare_normal.take() {
            return z;
        }
        let u1 = self.uniform_open();
        let u2 = self.uniform_open();
        let r = (-2.0 * u1.ln()).sqrt();
        let theta = TAU * u2;
        self.spare_normal = Some(r * theta.sin());
        r * theta.cos()
    }

    /// Non-recursive Marsaglia-Tsang `Gamma(shape, scale = 1.0)` for `shape >= 1.0` given
    /// precomputed `d = shape - 1/3` and `c = 1 / sqrt(9 * d)`.
    #[inline]
    fn gamma_ge_one(&mut self, d: f64, c: f64) -> f64 {
        loop {
            let x = self.normal();
            let v_root = 1.0 + c * x;
            if v_root <= 0.0 {
                continue;
            }
            let v = v_root * v_root * v_root;
            let u = self.uniform_open();
            let x2 = x * x;
            if u < 1.0 - 0.0331 * x2 * x2 {
                return d * v;
            }
            if u.ln() < 0.5 * x2 + d * (1.0 - v + v.ln()) {
                return d * v;
            }
        }
    }

    /// Standard `Gamma(shape, scale = 1.0)` via Marsaglia-Tsang (with Ahrens-Dieter boost for `shape < 1`).
    fn gamma_unit_scale(&mut self, shape: f64) -> f64 {
        if !shape.is_finite() || shape <= 0.0 {
            return 0.0;
        }
        if shape < 1.0 {
            // Boost: Gamma(a) = Gamma(a + 1) * U^(1/a)
            let d = (shape + 1.0) - (1.0 / 3.0);
            let c = 1.0 / (9.0 * d).sqrt();
            let g1 = self.gamma_ge_one(d, c);
            let u = self.uniform_open();
            let log_scale = u.ln() / shape;
            if log_scale < -700.0 {
                return 0.0;
            }
            return g1 * log_scale.exp();
        }
        let d = shape - (1.0 / 3.0);
        let c = 1.0 / (9.0 * d).sqrt();
        self.gamma_ge_one(d, c)
    }

    /// Sample `theta[i] = Gamma(prior.alpha + counts[i].max(0.0), 1.0) / eff_len[i]` across an
    /// inclusion or exclusion slice, accumulating into `theta_sum` in exact left-to-right order.
    fn sample_theta_slice(
        &mut self,
        prior: &PriorGammaParams,
        counts: &[f64],
        eff_len: &[f64],
        theta: &mut [f64],
        mut theta_sum: f64,
    ) -> f64 {
        debug_assert_eq!(counts.len(), eff_len.len());
        debug_assert_eq!(counts.len(), theta.len());
        if !prior.is_finite_pos {
            // Only reachable if `prior.alpha` is non-finite (e.g. +inf) or non-positive.
            for ((&cnt, &el), th) in counts.iter().zip(eff_len).zip(theta.iter_mut()) {
                let t = self.gamma_unit_scale(prior.alpha + cnt.max(0.0)) / el;
                *th = t;
                theta_sum += t;
            }
            return theta_sum;
        }
        let alpha = prior.alpha;
        let d = prior.d;
        let c_param = prior.c;
        if prior.is_lt_one {
            let u_safe_cut = prior.u_safe_cut;
            for ((&cnt, &el), th) in counts.iter().zip(eff_len).zip(theta.iter_mut()) {
                if cnt == 0.0 {
                    let g1 = self.gamma_ge_one(d, c_param);
                    let u = self.uniform_open();
                    if u < u_safe_cut {
                        *th = 0.0;
                        continue;
                    }
                    let log_scale = u.ln() / alpha;
                    if log_scale < -700.0 {
                        *th = 0.0;
                        continue;
                    }
                    let t = (g1 * log_scale.exp()) / el;
                    *th = t;
                    theta_sum += t;
                } else if cnt == 1.0 {
                    let t = self.gamma_ge_one(d, c_param) / el;
                    *th = t;
                    theta_sum += t;
                } else {
                    let t = self.gamma_unit_scale(alpha + cnt.max(0.0)) / el;
                    *th = t;
                    theta_sum += t;
                }
            }
        } else {
            for ((&cnt, &el), th) in counts.iter().zip(eff_len).zip(theta.iter_mut()) {
                let g = if cnt == 0.0 {
                    self.gamma_ge_one(d, c_param)
                } else {
                    self.gamma_unit_scale(alpha + cnt.max(0.0))
                };
                let t = g / el;
                *th = t;
                theta_sum += t;
            }
        }
        theta_sum
    }

    /// Strict `[lb, ub]` bracket around `(-lambda).exp()` for finite `0.0 < lambda <= 500.0`,
    /// using Cody-Waite `ln(2)` range reduction and a degree-7 Estrin Taylor polynomial on
    /// `|r| <= ln(2)/2`, scaled by exact `2^-n` with a `1e-7` relative safety margin (>14x the
    /// worst-case truncation, rounding, and libm error).
    #[inline]
    fn exp_neg_bracket(lambda: f64) -> (f64, f64) {
        const INV_LN2: f64 = std::f64::consts::LOG2_E;
        const LN2_HI: f64 = 0.6931471803691238;
        const LN2_LO: f64 = 1.9082149292705877e-10;
        let n_f = (lambda * INV_LN2).round();
        let n = n_f as i32;
        let r = (lambda - n_f * LN2_HI) - n_f * LN2_LO;
        let r2 = r * r;
        let r4 = r2 * r2;
        let a = 1.0 - r;
        let b = 0.5 - (1.0 / 6.0) * r;
        let c = (1.0 / 24.0) - (1.0 / 120.0) * r;
        let d = (1.0 / 720.0) - (1.0 / 5040.0) * r;
        let poly = (a + r2 * b) + r4 * (c + r2 * d);
        let scale = f64::from_bits(((1023 - n) as u64) << 52);
        let approx = poly * scale;
        (approx * (1.0 - 1e-7), approx * (1.0 + 1e-7))
    }

    /// Cold exact-libm tie-breaker for `poisson_small` when `lambda > 500.0` (or `NaN`) or a
    /// Knuth product `p` falls inside the narrow `2e-7` uncertainty band `(lb, ub]`.
    #[cold]
    fn poisson_small_exact_tail(&mut self, lambda: f64, mut k: u64, mut p: f64) -> u64 {
        let l = (-lambda).exp();
        if p <= l {
            return k - 1;
        }
        loop {
            k += 1;
            p *= self.uniform_open();
            if p <= l {
                return k - 1;
            }
        }
    }

    /// Exact Knuth Poisson sampler for small rate `lambda` (used only when `lambda < 10.0`).
    #[allow(clippy::neg_cmp_op_on_partial_ord)]
    fn poisson_small(&mut self, lambda: f64) -> u64 {
        if lambda <= 0.0 {
            return 0;
        }
        const INV_2P53: f64 = 1.0 / ((1u64 << 53) as f64);
        let u_raw = (self.next_u64() >> 11) as f64 * INV_2P53;
        if lambda <= 1.0 {
            const ONE_MINUS_GUARD: f64 = 1.0 - 1e-14;
            let lb = (ONE_MINUS_GUARD - lambda) + lambda * lambda * (0.5 - 0.17 * lambda);
            if u_raw <= lb {
                return 0;
            }
        }
        let u = u_raw.clamp(f64::MIN_POSITIVE, 1.0 - f64::EPSILON);
        if !(lambda <= 500.0) {
            return self.poisson_small_exact_tail(lambda, 1, u);
        }
        let (lb, ub) = Self::exp_neg_bracket(lambda);
        if u <= ub {
            if u <= lb {
                return 0;
            }
            return self.poisson_small_exact_tail(lambda, 1, u);
        }
        let mut k = 1u64;
        let mut p = u;
        loop {
            k += 1;
            p *= self.uniform_open();
            if p <= ub {
                if p <= lb {
                    return k - 1;
                }
                return self.poisson_small_exact_tail(lambda, k, p);
            }
        }
    }

    /// Draw a single categorical index in `0..probs.len()` given normalized `probs` summing to 1.
    #[inline]
    fn categorical(&mut self, probs: &[f64]) -> usize {
        let u = self.uniform_open();
        let mut acc = 0.0;
        for (i, &p) in probs.iter().enumerate() {
            acc += p;
            if u <= acc {
                return i;
            }
        }
        probs.len() - 1
    }

    /// Draw from `Binomial(n, p)` for `n > 50.0` and `0.0 < p < 1.0`.
    #[inline]
    fn binomial_continuous_gt50(&mut self, n: f64, p: f64) -> f64 {
        let mu = n * p;
        let q = 1.0 - p;
        let mu_comp = n * q;
        if mu >= 10.0 && mu_comp >= 10.0 {
            let sd = (mu * q).sqrt();
            (mu + sd * self.normal()).clamp(0.0, n)
        } else if mu < 10.0 {
            (self.poisson_small(mu) as f64).min(n)
        } else {
            let comp = (self.poisson_small(mu_comp) as f64).min(n);
            (n - comp).max(0.0)
        }
    }

    /// Draw from `Binomial(n, p)` (allowing non-negative fractional `n`) in `O(1)` time for `n > 50`.
    ///
    /// - For `n <= 50`: exact Bernoulli sum over `floor(n)` plus fractional residual `frac` via Bernoulli(`p`).
    /// - For `n > 50`: Normal approximation when `min(n*p, n*(1-p)) >= 10`, otherwise exact Knuth Poisson
    ///   on the rare side (`n*p` or `n*(1-p)`), clamped strictly to `[0.0, n]`.
    fn binomial_continuous(&mut self, n: f64, p: f64) -> f64 {
        if n <= 0.0 || p <= 0.0 {
            return 0.0;
        }
        if p >= 1.0 {
            return n;
        }
        if n <= 50.0 {
            let n_int = n.floor() as usize;
            let frac = n - (n_int as f64);
            let has_frac = frac > 1e-12;
            if p <= f64::MIN_POSITIVE {
                self.advance_state(n_int + usize::from(has_frac));
                return 0.0;
            }
            if p > 1.0 - f64::EPSILON {
                self.advance_state(n_int + usize::from(has_frac));
                let hits = (n_int as f64) + if has_frac { frac } else { 0.0 };
                return hits.clamp(0.0, n);
            }
            let thresh_u64 = ((p * ((1u64 << 53) as f64)).ceil() as u64) << 11;
            return self
                .count_u64_below(n_int, frac, has_frac, thresh_u64)
                .clamp(0.0, n);
        }

        self.binomial_continuous_gt50(n, p)
    }

    /// Cold exact per-path replay of a batched Phase 2 `u11` slice on the `< 1e-6` hit or
    /// pairwise false-positive path. Returns `true` if `rem_n` reached `0.0`.
    #[cold]
    #[allow(clippy::neg_cmp_op_on_partial_ord)]
    fn replay_u11_slice(
        ctx: &mut U11ReplayCtx,
        pi: &[f64],
        counts: &mut [f64],
        inv: f64,
    ) -> bool {
        let len = pi.len().min(counts.len());
        let [mut s0, mut s1, mut s2, mut s3] = ctx.s;
        let mut u11_lo = 2.0 * f64::MIN_POSITIVE * ctx.rem_p;
        let mut sub_hi = 0.5 * f64::MIN_POSITIVE * ctx.rem_p;
        for i in 0..len {
            let pi_val = pi[i];
            if !(pi_val > 0.0) {
                continue;
            }
            let pj = pi_val * inv;
            if !(pj > 0.0) {
                continue;
            }
            let draw = if pj > u11_lo {
                let (n0, n1, n2, n3, h) = count_u64_below_vals(
                    s0, s1, s2, s3, ctx.n_int, ctx.frac, ctx.has_frac, 1u64 << 11,
                );
                s0 = n0;
                s1 = n1;
                s2 = n2;
                s3 = n3;
                h
            } else if pj <= sub_hi {
                (s0, s1, s2, s3) = advance_state_small(s0, s1, s2, s3, ctx.steps);
                continue;
            } else {
                let p_cond = pj / ctx.rem_p;
                if p_cond <= f64::MIN_POSITIVE {
                    (s0, s1, s2, s3) = advance_state_small(s0, s1, s2, s3, ctx.steps);
                    ctx.rem_p -= pj;
                    u11_lo = 2.0 * f64::MIN_POSITIVE * ctx.rem_p;
                    sub_hi = 0.5 * f64::MIN_POSITIVE * ctx.rem_p;
                    continue;
                }
                let (n0, n1, n2, n3, h) = count_u64_below_vals(
                    s0, s1, s2, s3, ctx.n_int, ctx.frac, ctx.has_frac, 1u64 << 11,
                );
                s0 = n0;
                s1 = n1;
                s2 = n2;
                s3 = n3;
                h
            };
            if draw > 0.0 {
                let draw = draw.min(ctx.rem_n);
                counts[i] += draw;
                ctx.rem_n = (ctx.rem_n - draw).max(0.0);
                if ctx.rem_n <= 0.0 {
                    ctx.s = [s0, s1, s2, s3];
                    return true;
                }
                ctx.n_int = ctx.rem_n.floor() as usize;
                ctx.frac = ctx.rem_n - (ctx.n_int as f64);
                ctx.has_frac = ctx.frac > 1e-12;
                ctx.steps = ctx.n_int + usize::from(ctx.has_frac);
            }
            ctx.rem_p -= pj;
            u11_lo = 2.0 * f64::MIN_POSITIVE * ctx.rem_p;
            sub_hi = 0.5 * f64::MIN_POSITIVE * ctx.rem_p;
        }
        ctx.s = [s0, s1, s2, s3];
        false
    }

    /// Cold exact per-path replay of `batch_paths` consecutive Phase 2 `u11` paths ending before
    /// `(end_ri, end_pid)` across `runs`. Reconstructs the batch start on the cold path so the
    /// hot loop needs zero batch-start tracking variables.
    #[cold]
    #[inline(never)]
    #[allow(clippy::too_many_arguments)]
    fn replay_u11_runs(
        ctx: &mut U11ReplayCtx,
        runs: &[(u16, u16)],
        end_ri: usize,
        end_pid: usize,
        batch_paths: usize,
        pi: &[f64],
        counts: &mut [f64],
        inv: f64,
    ) -> bool {
        let last_ri = runs.len() - 1;
        let mut remaining = batch_paths;
        let mut start_ri = if end_ri < runs.len() { end_ri } else { last_ri };
        let start_pid;
        let mut ri = start_ri;
        loop {
            let (rlo, rhi) = runs[ri];
            let lo = rlo as usize;
            let run_hi = (rhi as usize) - usize::from(ri == last_ri);
            let hi = if ri == end_ri { end_pid } else { run_hi };
            let mut pid = hi;
            while pid > lo && remaining > 0 {
                pid -= 1;
                let pi_val = pi[pid];
                if pi_val > 0.0 && pi_val * inv > 0.0 {
                    remaining -= 1;
                }
            }
            if remaining == 0 {
                start_ri = ri;
                start_pid = pid;
                break;
            }
            if ri == 0 {
                start_ri = 0;
                start_pid = lo;
                break;
            }
            ri -= 1;
        }
        let limit_ri = if end_ri < runs.len() {
            end_ri + 1
        } else {
            runs.len()
        };
        for (ri, &(rlo, rhi)) in runs.iter().enumerate().take(limit_ri).skip(start_ri) {
            let run_hi = (rhi as usize) - usize::from(ri == last_ri);
            let lo = if ri == start_ri {
                start_pid
            } else {
                rlo as usize
            };
            let hi = if ri == end_ri { end_pid } else { run_hi };
            if lo < hi && Self::replay_u11_slice(ctx, &pi[lo..hi], &mut counts[lo..hi], inv) {
                return true;
            }
        }
        false
    }

    /// Cold exact per-path replay of `batch_paths` consecutive Phase 2 `u11` paths ending before
    /// `end_i` in `ids`.
    #[cold]
    #[inline(never)]
    #[allow(clippy::neg_cmp_op_on_partial_ord)]
    fn replay_u11_ids(
        ctx: &mut U11ReplayCtx,
        ids: &[u16],
        end_i: usize,
        batch_paths: usize,
        pi: &[f64],
        counts: &mut [f64],
        inv: f64,
    ) -> bool {
        let mut remaining = batch_paths;
        let mut start_i = end_i;
        while remaining > 0 && start_i > 0 {
            start_i -= 1;
            let pi_val = pi[ids[start_i] as usize];
            if pi_val > 0.0 && pi_val * inv > 0.0 {
                remaining -= 1;
            }
        }
        let [mut s0, mut s1, mut s2, mut s3] = ctx.s;
        let mut u11_lo = 2.0 * f64::MIN_POSITIVE * ctx.rem_p;
        let mut sub_hi = 0.5 * f64::MIN_POSITIVE * ctx.rem_p;
        for &pid16 in &ids[start_i..end_i] {
            let pid = pid16 as usize;
            let pi_val = pi[pid];
            if !(pi_val > 0.0) {
                continue;
            }
            let pj = pi_val * inv;
            if !(pj > 0.0) {
                continue;
            }
            let draw = if pj > u11_lo {
                let (n0, n1, n2, n3, h) = count_u64_below_vals(
                    s0, s1, s2, s3, ctx.n_int, ctx.frac, ctx.has_frac, 1u64 << 11,
                );
                s0 = n0;
                s1 = n1;
                s2 = n2;
                s3 = n3;
                h
            } else if pj <= sub_hi {
                (s0, s1, s2, s3) = advance_state_small(s0, s1, s2, s3, ctx.steps);
                continue;
            } else {
                let p_cond = pj / ctx.rem_p;
                if p_cond <= f64::MIN_POSITIVE {
                    (s0, s1, s2, s3) = advance_state_small(s0, s1, s2, s3, ctx.steps);
                    ctx.rem_p -= pj;
                    u11_lo = 2.0 * f64::MIN_POSITIVE * ctx.rem_p;
                    sub_hi = 0.5 * f64::MIN_POSITIVE * ctx.rem_p;
                    continue;
                }
                let (n0, n1, n2, n3, h) = count_u64_below_vals(
                    s0, s1, s2, s3, ctx.n_int, ctx.frac, ctx.has_frac, 1u64 << 11,
                );
                s0 = n0;
                s1 = n1;
                s2 = n2;
                s3 = n3;
                h
            };
            if draw > 0.0 {
                let draw = draw.min(ctx.rem_n);
                counts[pid] += draw;
                ctx.rem_n = (ctx.rem_n - draw).max(0.0);
                if ctx.rem_n <= 0.0 {
                    ctx.s = [s0, s1, s2, s3];
                    return true;
                }
                ctx.n_int = ctx.rem_n.floor() as usize;
                ctx.frac = ctx.rem_n - (ctx.n_int as f64);
                ctx.has_frac = ctx.frac > 1e-12;
                ctx.steps = ctx.n_int + usize::from(ctx.has_frac);
            }
            ctx.rem_p -= pj;
            u11_lo = 2.0 * f64::MIN_POSITIVE * ctx.rem_p;
            sub_hi = 0.5 * f64::MIN_POSITIVE * ctx.rem_p;
        }
        ctx.s = [s0, s1, s2, s3];
        false
    }

    /// Cold fallback for the 6 subnormal-product `rem_p` values near `1e-307` where
    /// `rem_p - 5.5e-17 * rem_p != rem_p` so `u11_batch_hi == 0.0`.
    #[cold]
    #[allow(clippy::too_many_arguments)]
    fn draw_u11_unbatched_cold(
        s: &mut [u64; 4],
        pj: f64,
        rem_p: &mut f64,
        n_int: usize,
        frac: f64,
        has_frac: bool,
        steps: usize,
    ) -> (f64, bool) {
        let [mut s0, mut s1, mut s2, mut s3] = *s;
        let u11_lo = 2.0 * f64::MIN_POSITIVE * *rem_p;
        let sub_hi = 0.5 * f64::MIN_POSITIVE * *rem_p;
        if pj > u11_lo {
            let (n0, n1, n2, n3, h) =
                count_u64_below_vals(s0, s1, s2, s3, n_int, frac, has_frac, 1u64 << 11);
            *s = [n0, n1, n2, n3];
            (h, false)
        } else if pj <= sub_hi {
            (s0, s1, s2, s3) = advance_state_small(s0, s1, s2, s3, steps);
            *s = [s0, s1, s2, s3];
            (0.0, true)
        } else {
            let p_cond = pj / *rem_p;
            if p_cond <= f64::MIN_POSITIVE {
                (s0, s1, s2, s3) = advance_state_small(s0, s1, s2, s3, steps);
                *s = [s0, s1, s2, s3];
                *rem_p -= pj;
                return (0.0, true);
            }
            let (n0, n1, n2, n3, h) =
                count_u64_below_vals(s0, s1, s2, s3, n_int, frac, has_frac, 1u64 << 11);
            *s = [n0, n1, n2, n3];
            (h, false)
        }
    }

    /// Two-phase sequential conditional Binomial loop over one or more run intervals (`c_g > 50.0`),
    /// hoisting invariant `rem_p` bounds, keeping `[s0, s1, s2, s3]` in registers, and batching
    /// Phase 1 tiny-`pj` advances and Phase 2 `u11` paths across run boundaries.
    /// Returns remaining unallocated mass `rem_n` for `last_pid`.
    #[allow(clippy::neg_cmp_op_on_partial_ord)]
    fn alloc_seq_binom_runs(
        &mut self,
        runs: &[(u16, u16)],
        pi: &[f64],
        counts: &mut [f64],
        c_g: f64,
        inv: f64,
    ) -> f64 {
        let num_runs = runs.len();
        let last_ri = num_runs - 1;
        let mut rem_n = c_g;
        let mut rem_p = 1.0f64;
        let mut p1_rhs = 1.0e-16 * rem_p;
        let [mut s0, mut s1, mut s2, mut s3] = self.s;
        let mut pending_adv = 0usize;
        let mut p2_start_ri = num_runs;
        let mut p2_start_pid = 0usize;

        'phase1: for (ri, &(rlo, rhi)) in runs.iter().enumerate() {
            let lo = rlo as usize;
            let hi = (rhi as usize) - usize::from(ri == last_ri);
            if lo >= hi {
                continue;
            }
            let pi_run = &pi[lo..hi];
            let counts_run = &mut counts[lo..hi];
            let rlen = pi_run.len().min(counts_run.len());
            for off in 0..rlen {
                let pj = pi_run[off] * inv;
                if rem_n * pj <= p1_rhs {
                    pending_adv += usize::from(pj > 0.0);
                    continue;
                }
                if !(pj > 0.0) {
                    continue;
                }
                if pj >= rem_p {
                    if pending_adv > 0 {
                        (s0, s1, s2, s3) = advance_state_vals(s0, s1, s2, s3, pending_adv);
                    }
                    self.s = [s0, s1, s2, s3];
                    counts_run[off] += rem_n;
                    return 0.0;
                }
                if pending_adv > 0 {
                    (s0, s1, s2, s3) = advance_state_vals(s0, s1, s2, s3, pending_adv);
                    pending_adv = 0;
                }
                self.s = [s0, s1, s2, s3];
                let p_cond = pj / rem_p;
                let draw = self.binomial_continuous_gt50(rem_n, p_cond);
                [s0, s1, s2, s3] = self.s;
                if draw > 0.0 {
                    counts_run[off] += draw;
                    rem_n = (rem_n - draw).max(0.0);
                    if rem_n <= 0.0 {
                        return 0.0;
                    }
                    if rem_n <= 50.0 {
                        rem_p -= pj;
                        p2_start_ri = ri;
                        p2_start_pid = lo + off + 1;
                        break 'phase1;
                    }
                }
                rem_p -= pj;
                p1_rhs = 1.0e-16 * rem_p;
            }
        }
        if pending_adv > 0 {
            (s0, s1, s2, s3) = advance_state_vals(s0, s1, s2, s3, pending_adv);
        }
        if p2_start_ri == num_runs {
            self.s = [s0, s1, s2, s3];
            return rem_n;
        }

        let mut n_int = rem_n.floor() as usize;
        let mut frac = rem_n - (n_int as f64);
        let mut has_frac = frac > 1e-12;
        let mut steps = n_int + usize::from(has_frac);
        let mut u11_hi = 5.5e-17 * rem_p;
        let mut u11_batch_hi = if rem_p - u11_hi == rem_p { u11_hi } else { 0.0 };
        let mut batch_paths = 0usize;

        for ri in p2_start_ri..num_runs {
            let (rlo, rhi) = runs[ri];
            let lo = if ri == p2_start_ri {
                p2_start_pid
            } else {
                rlo as usize
            };
            let hi = (rhi as usize) - usize::from(ri == last_ri);
            if lo >= hi {
                continue;
            }
            let pi_run = &pi[lo..hi];
            for (off, &pi_val) in pi_run.iter().enumerate() {
                let pj = pi_val * inv;
                if pj <= u11_batch_hi {
                    batch_paths += usize::from(pj > 0.0);
                    continue;
                }
                if !(pj > 0.0) {
                    continue;
                }
                let pid = lo + off;
                if batch_paths > 0 {
                    let total_steps = batch_paths * steps;
                    let (sv0, sv1, sv2, sv3) = (s0, s1, s2, s3);
                    let maybe_hit = if total_steps >= XOSHIRO_JUMP_STRIDE + 38 {
                        let mut arr = [s0, s1, s2, s3];
                        let h = scan_u11_multi_lane(&mut arr, total_steps);
                        [s0, s1, s2, s3] = arr;
                        h
                    } else {
                        let (n0, n1, n2, n3, h) =
                            scan_u11_1lane_pair(s0, s1, s2, s3, total_steps);
                        s0 = n0;
                        s1 = n1;
                        s2 = n2;
                        s3 = n3;
                        h
                    };
                    if maybe_hit {
                        let mut ctx = U11ReplayCtx {
                            s: [sv0, sv1, sv2, sv3],
                            rem_n,
                            rem_p,
                            n_int,
                            frac,
                            has_frac,
                            steps,
                        };
                        if Self::replay_u11_runs(
                            &mut ctx,
                            runs,
                            ri,
                            pid,
                            batch_paths,
                            pi,
                            counts,
                            inv,
                        ) {
                            self.s = ctx.s;
                            return 0.0;
                        }
                        [s0, s1, s2, s3] = ctx.s;
                        rem_n = ctx.rem_n;
                        rem_p = ctx.rem_p;
                        n_int = ctx.n_int;
                        frac = ctx.frac;
                        has_frac = ctx.has_frac;
                        steps = ctx.steps;
                        u11_hi = 5.5e-17 * rem_p;
                    }
                    batch_paths = 0;
                }
                if pj >= rem_p {
                    counts[pid] += rem_n;
                    self.s = [s0, s1, s2, s3];
                    return 0.0;
                }
                let draw = if pj <= u11_hi {
                    let mut arr = [s0, s1, s2, s3];
                    let (d, skip_sub) = Self::draw_u11_unbatched_cold(
                        &mut arr, pj, &mut rem_p, n_int, frac, has_frac, steps,
                    );
                    [s0, s1, s2, s3] = arr;
                    if skip_sub {
                        u11_hi = 5.5e-17 * rem_p;
                        u11_batch_hi = if rem_p - u11_hi == rem_p { u11_hi } else { 0.0 };
                        continue;
                    }
                    d
                } else {
                    let p_cond = pj / rem_p;
                    if p_cond > 1.0 - f64::EPSILON {
                        (s0, s1, s2, s3) = advance_state_small(s0, s1, s2, s3, steps);
                        (n_int as f64) + if has_frac { frac } else { 0.0 }
                    } else {
                        let thresh_u64 = ((p_cond * ((1u64 << 53) as f64)).ceil() as u64) << 11;
                        let (n0, n1, n2, n3, h) = count_u64_below_vals(
                            s0, s1, s2, s3, n_int, frac, has_frac, thresh_u64,
                        );
                        s0 = n0;
                        s1 = n1;
                        s2 = n2;
                        s3 = n3;
                        h
                    }
                };
                if draw > 0.0 {
                    let draw = draw.min(rem_n);
                    counts[pid] += draw;
                    rem_n = (rem_n - draw).max(0.0);
                    if rem_n <= 0.0 {
                        self.s = [s0, s1, s2, s3];
                        return 0.0;
                    }
                    n_int = rem_n.floor() as usize;
                    frac = rem_n - (n_int as f64);
                    has_frac = frac > 1e-12;
                    steps = n_int + usize::from(has_frac);
                }
                rem_p -= pj;
                u11_hi = 5.5e-17 * rem_p;
                u11_batch_hi = if rem_p - u11_hi == rem_p { u11_hi } else { 0.0 };
            }
        }

        if batch_paths > 0 {
            let total_steps = batch_paths * steps;
            let (sv0, sv1, sv2, sv3) = (s0, s1, s2, s3);
            let maybe_hit = if total_steps >= XOSHIRO_JUMP_STRIDE + 38 {
                let mut arr = [s0, s1, s2, s3];
                let h = scan_u11_multi_lane(&mut arr, total_steps);
                [s0, s1, s2, s3] = arr;
                h
            } else {
                let (n0, n1, n2, n3, h) = scan_u11_1lane_pair(s0, s1, s2, s3, total_steps);
                s0 = n0;
                s1 = n1;
                s2 = n2;
                s3 = n3;
                h
            };
            if maybe_hit {
                let mut ctx = U11ReplayCtx {
                    s: [sv0, sv1, sv2, sv3],
                    rem_n,
                    rem_p,
                    n_int,
                    frac,
                    has_frac,
                    steps,
                };
                if Self::replay_u11_runs(
                    &mut ctx,
                    runs,
                    num_runs,
                    0,
                    batch_paths,
                    pi,
                    counts,
                    inv,
                ) {
                    self.s = ctx.s;
                    return 0.0;
                }
                [s0, s1, s2, s3] = ctx.s;
                rem_n = ctx.rem_n;
            }
        }
        self.s = [s0, s1, s2, s3];
        rem_n
    }

    /// Two-phase sequential conditional Binomial loop over explicit `u16` path IDs (`c_g > 50.0`).
    /// Returns remaining unallocated mass `rem_n` for `last_pid`.
    #[allow(clippy::neg_cmp_op_on_partial_ord)]
    fn alloc_seq_binom_ids(
        &mut self,
        ids: &[u16],
        pi: &[f64],
        counts: &mut [f64],
        c_g: f64,
        inv: f64,
    ) -> f64 {
        let len = ids.len();
        let mut rem_n = c_g;
        let mut rem_p = 1.0f64;
        let mut p1_rhs = 1.0e-16 * rem_p;
        let [mut s0, mut s1, mut s2, mut s3] = self.s;
        let mut pending_adv = 0usize;
        let mut idx = 0usize;

        while idx < len {
            let pid = ids[idx] as usize;
            let pj = pi[pid] * inv;
            if rem_n * pj <= p1_rhs {
                pending_adv += usize::from(pj > 0.0);
                idx += 1;
                continue;
            }
            if !(pj > 0.0) {
                idx += 1;
                continue;
            }
            if pj >= rem_p {
                if pending_adv > 0 {
                    (s0, s1, s2, s3) = advance_state_vals(s0, s1, s2, s3, pending_adv);
                }
                self.s = [s0, s1, s2, s3];
                counts[pid] += rem_n;
                return 0.0;
            }
            if pending_adv > 0 {
                (s0, s1, s2, s3) = advance_state_vals(s0, s1, s2, s3, pending_adv);
                pending_adv = 0;
            }
            self.s = [s0, s1, s2, s3];
            let p_cond = pj / rem_p;
            let draw = self.binomial_continuous_gt50(rem_n, p_cond);
            [s0, s1, s2, s3] = self.s;
            if draw > 0.0 {
                counts[pid] += draw;
                rem_n = (rem_n - draw).max(0.0);
                if rem_n <= 0.0 {
                    return 0.0;
                }
                if rem_n <= 50.0 {
                    rem_p -= pj;
                    idx += 1;
                    break;
                }
            }
            rem_p -= pj;
            p1_rhs = 1.0e-16 * rem_p;
            idx += 1;
        }
        if pending_adv > 0 {
            (s0, s1, s2, s3) = advance_state_vals(s0, s1, s2, s3, pending_adv);
        }
        if idx == len {
            self.s = [s0, s1, s2, s3];
            return rem_n;
        }

        let mut n_int = rem_n.floor() as usize;
        let mut frac = rem_n - (n_int as f64);
        let mut has_frac = frac > 1e-12;
        let mut steps = n_int + usize::from(has_frac);
        let mut u11_hi = 5.5e-17 * rem_p;
        let mut u11_batch_hi = if rem_p - u11_hi == rem_p { u11_hi } else { 0.0 };
        let mut batch_paths = 0usize;

        for i in idx..len {
            let pid = ids[i] as usize;
            let pj = pi[pid] * inv;
            if pj <= u11_batch_hi {
                batch_paths += usize::from(pj > 0.0);
                continue;
            }
            if !(pj > 0.0) {
                continue;
            }
            if batch_paths > 0 {
                let total_steps = batch_paths * steps;
                let (sv0, sv1, sv2, sv3) = (s0, s1, s2, s3);
                let maybe_hit = if total_steps >= XOSHIRO_JUMP_STRIDE + 38 {
                    let mut arr = [s0, s1, s2, s3];
                    let h = scan_u11_multi_lane(&mut arr, total_steps);
                    [s0, s1, s2, s3] = arr;
                    h
                } else {
                    let (n0, n1, n2, n3, h) = scan_u11_1lane_pair(s0, s1, s2, s3, total_steps);
                    s0 = n0;
                    s1 = n1;
                    s2 = n2;
                    s3 = n3;
                    h
                };
                if maybe_hit {
                    let mut ctx = U11ReplayCtx {
                        s: [sv0, sv1, sv2, sv3],
                        rem_n,
                        rem_p,
                        n_int,
                        frac,
                        has_frac,
                        steps,
                    };
                    if Self::replay_u11_ids(&mut ctx, ids, i, batch_paths, pi, counts, inv) {
                        self.s = ctx.s;
                        return 0.0;
                    }
                    [s0, s1, s2, s3] = ctx.s;
                    rem_n = ctx.rem_n;
                    rem_p = ctx.rem_p;
                    n_int = ctx.n_int;
                    frac = ctx.frac;
                    has_frac = ctx.has_frac;
                    steps = ctx.steps;
                    u11_hi = 5.5e-17 * rem_p;
                }
                batch_paths = 0;
            }
            if pj >= rem_p {
                counts[pid] += rem_n;
                self.s = [s0, s1, s2, s3];
                return 0.0;
            }
            let draw = if pj <= u11_hi {
                let mut arr = [s0, s1, s2, s3];
                let (d, skip_sub) = Self::draw_u11_unbatched_cold(
                    &mut arr, pj, &mut rem_p, n_int, frac, has_frac, steps,
                );
                [s0, s1, s2, s3] = arr;
                if skip_sub {
                    u11_hi = 5.5e-17 * rem_p;
                    u11_batch_hi = if rem_p - u11_hi == rem_p { u11_hi } else { 0.0 };
                    continue;
                }
                d
            } else {
                let p_cond = pj / rem_p;
                if p_cond > 1.0 - f64::EPSILON {
                    (s0, s1, s2, s3) = advance_state_small(s0, s1, s2, s3, steps);
                    (n_int as f64) + if has_frac { frac } else { 0.0 }
                } else {
                    let thresh_u64 = ((p_cond * ((1u64 << 53) as f64)).ceil() as u64) << 11;
                    let (n0, n1, n2, n3, h) = count_u64_below_vals(
                        s0, s1, s2, s3, n_int, frac, has_frac, thresh_u64,
                    );
                    s0 = n0;
                    s1 = n1;
                    s2 = n2;
                    s3 = n3;
                    h
                }
            };
            if draw > 0.0 {
                let draw = draw.min(rem_n);
                counts[pid] += draw;
                rem_n = (rem_n - draw).max(0.0);
                if rem_n <= 0.0 {
                    self.s = [s0, s1, s2, s3];
                    return 0.0;
                }
                n_int = rem_n.floor() as usize;
                frac = rem_n - (n_int as f64);
                has_frac = frac > 1e-12;
                steps = n_int + usize::from(has_frac);
            }
            rem_p -= pj;
            u11_hi = 5.5e-17 * rem_p;
            u11_batch_hi = if rem_p - u11_hi == rem_p { u11_hi } else { 0.0 };
        }

        if batch_paths > 0 {
            let total_steps = batch_paths * steps;
            let (sv0, sv1, sv2, sv3) = (s0, s1, s2, s3);
            let maybe_hit = if total_steps >= XOSHIRO_JUMP_STRIDE + 38 {
                let mut arr = [s0, s1, s2, s3];
                let h = scan_u11_multi_lane(&mut arr, total_steps);
                [s0, s1, s2, s3] = arr;
                h
            } else {
                let (n0, n1, n2, n3, h) = scan_u11_1lane_pair(s0, s1, s2, s3, total_steps);
                s0 = n0;
                s1 = n1;
                s2 = n2;
                s3 = n3;
                h
            };
            if maybe_hit {
                let mut ctx = U11ReplayCtx {
                    s: [sv0, sv1, sv2, sv3],
                    rem_n,
                    rem_p,
                    n_int,
                    frac,
                    has_frac,
                    steps,
                };
                if Self::replay_u11_ids(&mut ctx, ids, len, batch_paths, pi, counts, inv) {
                    self.s = ctx.s;
                    return 0.0;
                }
                [s0, s1, s2, s3] = ctx.s;
                rem_n = ctx.rem_n;
            }
        }
        self.s = [s0, s1, s2, s3];
        rem_n
    }

    /// Draw `n_int` unit trials plus optional fractional trial `frac` from a strictly-increasing
    /// 64-bit integer threshold CDF `cdf_u64` with corresponding `u16` path IDs in `cdf_pids`
    /// and saturated/tail fallback `fallback_pid`.
    #[allow(clippy::too_many_arguments)]
    #[inline]
    fn draw_sparse_cdf_u64(
        &mut self,
        cdf_u64: &[u64],
        cdf_pids: &mut Vec<u16>,
        fallback_pid: usize,
        n_int: usize,
        frac: f64,
        has_frac: bool,
        counts: &mut [f64],
    ) {
        let m = cdf_u64.len();
        if m == 0 {
            self.advance_state(n_int + usize::from(has_frac));
            add_unit_draws(counts, fallback_pid, n_int, frac, has_frac);
            return;
        }
        if m == 1 {
            let pid0 = cdf_pids[0] as usize;
            if pid0 == fallback_pid {
                self.advance_state(n_int + usize::from(has_frac));
                add_unit_draws(counts, fallback_pid, n_int, frac, has_frac);
                return;
            }
            let t0 = cdf_u64[0];
            let c0 = counts[pid0];
            let c1 = counts[fallback_pid];
            let [mut s0, mut s1, mut s2, mut s3] = self.s;
            if c0 <= 4_503_599_627_370_496.0
                && c1 <= 4_503_599_627_370_496.0
                && c0 == c0.trunc()
                && c1 == c1.trunc()
            {
                let mut hits0 = 0u64;
                for _ in 0..n_int {
                    let r = s0.wrapping_add(s3).rotate_left(23).wrapping_add(s0);
                    let t = s1 << 17;
                    s2 ^= s0;
                    s3 ^= s1;
                    s1 ^= s2;
                    s0 ^= s3;
                    s2 ^= t;
                    s3 = s3.rotate_left(45);
                    hits0 += u64::from(r < t0);
                }
                let hits1 = (n_int as u64) - hits0;
                let mut c0_new = c0 + (hits0 as f64);
                let mut c1_new = c1 + (hits1 as f64);
                if has_frac {
                    let r = s0.wrapping_add(s3).rotate_left(23).wrapping_add(s0);
                    let t = s1 << 17;
                    s2 ^= s0;
                    s3 ^= s1;
                    s1 ^= s2;
                    s0 ^= s3;
                    s2 ^= t;
                    s3 = s3.rotate_left(45);
                    if r < t0 {
                        c0_new += frac;
                    } else {
                        c1_new += frac;
                    }
                }
                counts[pid0] = c0_new;
                counts[fallback_pid] = c1_new;
            } else {
                let mut c0_acc = c0;
                let mut c1_acc = c1;
                for _ in 0..n_int {
                    let r = s0.wrapping_add(s3).rotate_left(23).wrapping_add(s0);
                    let t = s1 << 17;
                    s2 ^= s0;
                    s3 ^= s1;
                    s1 ^= s2;
                    s0 ^= s3;
                    s2 ^= t;
                    s3 = s3.rotate_left(45);
                    let hit = r < t0;
                    c0_acc += if hit { 1.0 } else { 0.0 };
                    c1_acc += if hit { 0.0 } else { 1.0 };
                }
                if has_frac {
                    let r = s0.wrapping_add(s3).rotate_left(23).wrapping_add(s0);
                    let t = s1 << 17;
                    s2 ^= s0;
                    s3 ^= s1;
                    s1 ^= s2;
                    s0 ^= s3;
                    s2 ^= t;
                    s3 = s3.rotate_left(45);
                    if r < t0 {
                        c0_acc += frac;
                    } else {
                        c1_acc += frac;
                    }
                }
                counts[pid0] = c0_acc;
                counts[fallback_pid] = c1_acc;
            }
            self.s = [s0, s1, s2, s3];
            return;
        }

        cdf_pids.push(fallback_pid as u16);
        let pids = &cdf_pids[..=m];
        let [mut s0, mut s1, mut s2, mut s3] = self.s;
        if m <= 7 {
            for _ in 0..n_int {
                let r = s0.wrapping_add(s3).rotate_left(23).wrapping_add(s0);
                let t = s1 << 17;
                s2 ^= s0;
                s3 ^= s1;
                s1 ^= s2;
                s0 ^= s3;
                s2 ^= t;
                s3 = s3.rotate_left(45);
                let mut pos = 0usize;
                for &th in cdf_u64 {
                    pos += usize::from(th <= r);
                }
                counts[pids[pos] as usize] += 1.0;
            }
            if has_frac {
                let r = s0.wrapping_add(s3).rotate_left(23).wrapping_add(s0);
                let t = s1 << 17;
                s2 ^= s0;
                s3 ^= s1;
                s1 ^= s2;
                s0 ^= s3;
                s2 ^= t;
                s3 = s3.rotate_left(45);
                let mut pos = 0usize;
                for &th in cdf_u64 {
                    pos += usize::from(th <= r);
                }
                counts[pids[pos] as usize] += frac;
            }
        } else {
            for _ in 0..n_int {
                let r = s0.wrapping_add(s3).rotate_left(23).wrapping_add(s0);
                let t = s1 << 17;
                s2 ^= s0;
                s3 ^= s1;
                s1 ^= s2;
                s0 ^= s3;
                s2 ^= t;
                s3 = s3.rotate_left(45);
                let pos = cdf_u64.partition_point(|&th| th <= r);
                counts[pids[pos] as usize] += 1.0;
            }
            if has_frac {
                let r = s0.wrapping_add(s3).rotate_left(23).wrapping_add(s0);
                let t = s1 << 17;
                s2 ^= s0;
                s3 ^= s1;
                s1 ^= s2;
                s0 ^= s3;
                s2 ^= t;
                s3 = s3.rotate_left(45);
                let pos = cdf_u64.partition_point(|&th| th <= r);
                counts[pids[pos] as usize] += frac;
            }
        }
        self.s = [s0, s1, s2, s3];
    }

    /// Allocate mass `c_g` (integer or fractional) across one flat [`AmbigGroup`] using
    /// unnormalized non-negative weights `pi[pid]` (computes `denom` and `1.0 / denom` inline
    /// for small `< 4`-group events).
    fn multinomial_allocate_ambig_group(
        &mut self,
        ambig: &AmbigRuns,
        g: &AmbigGroup,
        pi: &[f64],
        counts: &mut [f64],
        cdf_u64: &mut Vec<u64>,
        cdf_pids: &mut Vec<u16>,
    ) {
        let c_g = g.weight;
        let k = g.num_paths as usize;
        if c_g <= 0.0 || k == 0 {
            return;
        }
        let start = g.start as usize;
        let end = g.end as usize;

        if k == 1 {
            let pid = match g.kind {
                GroupKind::SingleRun => start,
                GroupKind::Runs => ambig.runs[start].0 as usize,
                GroupKind::Ids => ambig.ids[start] as usize,
            };
            counts[pid] += c_g;
            return;
        }

        let mut denom = 0.0;
        match g.kind {
            GroupKind::SingleRun => {
                for &p in &pi[start..end] {
                    denom += p;
                }
            }
            GroupKind::Runs => {
                for &(lo, hi) in &ambig.runs[start..end] {
                    for &p in &pi[lo as usize..hi as usize] {
                        denom += p;
                    }
                }
            }
            GroupKind::Ids => {
                for &pid in &ambig.ids[start..end] {
                    denom += pi[pid as usize];
                }
            }
        }
        let inv = if denom > 0.0 { 1.0 / denom } else { 0.0 };
        self.multinomial_allocate_ambig_group_with_denom(
            ambig, g, denom, inv, pi, counts, cdf_u64, cdf_pids,
        );
    }

    /// Allocate mass `c_g` (integer or fractional) across one flat [`AmbigGroup`] given
    /// precomputed `denom = sum_{pid in g} pi[pid]` and `inv = 1.0 / denom` (used only when
    /// `denom > 0.0`).
    ///
    /// Preserves exact total mass `sum(alloc) == c_g` and bit-identical RNG/draw sequence to
    /// dense normalization + linear categorical / sequential Binomial allocation, while scanning
    /// contiguous `SingleRun` / `Runs` intervals or compact `u16` `Ids` without heap pointer chasing.
    #[allow(clippy::too_many_arguments)]
    fn multinomial_allocate_ambig_group_with_denom(
        &mut self,
        ambig: &AmbigRuns,
        g: &AmbigGroup,
        denom: f64,
        inv: f64,
        pi: &[f64],
        counts: &mut [f64],
        cdf_u64: &mut Vec<u64>,
        cdf_pids: &mut Vec<u16>,
    ) {
        const ONE_MINUS_EPS: f64 = 1.0 - f64::EPSILON;
        let c_g = g.weight;
        let k = g.num_paths as usize;
        if c_g <= 0.0 || k == 0 {
            return;
        }
        let start = g.start as usize;
        let end = g.end as usize;

        if k == 1 {
            let pid = match g.kind {
                GroupKind::SingleRun => start,
                GroupKind::Runs => ambig.runs[start].0 as usize,
                GroupKind::Ids => ambig.ids[start] as usize,
            };
            counts[pid] += c_g;
            return;
        }

        let last_pid = group_last_pid(ambig, g);

        if c_g <= 50.0 {
            let n_int = c_g.floor() as usize;
            let frac = c_g - (n_int as f64);
            let has_frac = frac > 1e-12;
            let total_draws = n_int + usize::from(has_frac);
            if total_draws == 0 {
                return;
            }

            if denom > 0.0 {
                if !inv.is_finite() {
                    self.multinomial_allocate_ambig_dense_fallback(ambig, g, inv, pi, counts);
                    return;
                }
                if total_draws == 1 {
                    let u = self.uniform_open();
                    let mut acc = 0.0;
                    let mut chosen = last_pid;
                    match g.kind {
                        GroupKind::SingleRun => {
                            for (off, &p) in pi[start..end].iter().enumerate() {
                                acc += p * inv;
                                if u <= acc {
                                    chosen = start + off;
                                    break;
                                }
                            }
                        }
                        GroupKind::Runs => {
                            'outer: for &(rlo, rhi) in &ambig.runs[start..end] {
                                let base = rlo as usize;
                                for (off, &p) in pi[base..rhi as usize].iter().enumerate() {
                                    acc += p * inv;
                                    if u <= acc {
                                        chosen = base + off;
                                        break 'outer;
                                    }
                                }
                            }
                        }
                        GroupKind::Ids => {
                            for &pid in &ambig.ids[start..end] {
                                let pid = pid as usize;
                                acc += pi[pid] * inv;
                                if u <= acc {
                                    chosen = pid;
                                    break;
                                }
                            }
                        }
                    }
                    counts[chosen] += if n_int == 1 { 1.0 } else { frac };
                } else {
                    cdf_u64.clear();
                    cdf_pids.clear();
                    let mut acc = 0.0;
                    let mut last_thresh = 0u64;
                    let mut fallback_pid = last_pid;
                    match g.kind {
                        GroupKind::SingleRun => {
                            for (off, &p) in pi[start..end].iter().enumerate() {
                                let prob = p * inv;
                                let next = acc + prob;
                                if next > acc {
                                    acc = next;
                                    let cur_pid = start + off;
                                    if acc >= ONE_MINUS_EPS {
                                        fallback_pid = cur_pid;
                                        break;
                                    }
                                    let t = cdf_to_u64_thresh(acc);
                                    if t > last_thresh {
                                        last_thresh = t;
                                        cdf_u64.push(t);
                                        cdf_pids.push(cur_pid as u16);
                                    }
                                }
                            }
                        }
                        GroupKind::Runs => {
                            'cdf_runs: for &(rlo, rhi) in &ambig.runs[start..end] {
                                let base = rlo as usize;
                                for (off, &p) in pi[base..rhi as usize].iter().enumerate() {
                                    let prob = p * inv;
                                    let next = acc + prob;
                                    if next > acc {
                                        acc = next;
                                        let cur_pid = base + off;
                                        if acc >= ONE_MINUS_EPS {
                                            fallback_pid = cur_pid;
                                            break 'cdf_runs;
                                        }
                                        let t = cdf_to_u64_thresh(acc);
                                        if t > last_thresh {
                                            last_thresh = t;
                                            cdf_u64.push(t);
                                            cdf_pids.push(cur_pid as u16);
                                        }
                                    }
                                }
                            }
                        }
                        GroupKind::Ids => {
                            for &pid16 in &ambig.ids[start..end] {
                                let pid = pid16 as usize;
                                let prob = pi[pid] * inv;
                                let next = acc + prob;
                                if next > acc {
                                    acc = next;
                                    if acc >= ONE_MINUS_EPS {
                                        fallback_pid = pid;
                                        break;
                                    }
                                    let t = cdf_to_u64_thresh(acc);
                                    if t > last_thresh {
                                        last_thresh = t;
                                        cdf_u64.push(t);
                                        cdf_pids.push(pid16);
                                    }
                                }
                            }
                        }
                    }
                    self.draw_sparse_cdf_u64(
                        cdf_u64,
                        cdf_pids,
                        fallback_pid,
                        n_int,
                        frac,
                        has_frac,
                        counts,
                    );
                }
            } else {
                let unif = 1.0 / (k as f64);
                if total_draws == 1 {
                    let u = self.uniform_open();
                    let mut acc = 0.0;
                    let mut chosen = last_pid;
                    match g.kind {
                        GroupKind::SingleRun => {
                            for pid in start..end {
                                acc += unif;
                                if u <= acc {
                                    chosen = pid;
                                    break;
                                }
                            }
                        }
                        GroupKind::Runs => {
                            'outer: for &(rlo, rhi) in &ambig.runs[start..end] {
                                for pid in (rlo as usize)..(rhi as usize) {
                                    acc += unif;
                                    if u <= acc {
                                        chosen = pid;
                                        break 'outer;
                                    }
                                }
                            }
                        }
                        GroupKind::Ids => {
                            for &pid in &ambig.ids[start..end] {
                                acc += unif;
                                if u <= acc {
                                    chosen = pid as usize;
                                    break;
                                }
                            }
                        }
                    }
                    counts[chosen] += if n_int == 1 { 1.0 } else { frac };
                } else {
                    cdf_u64.clear();
                    let mut acc = 0.0;
                    for _ in 0..k {
                        acc += unif;
                        if acc >= ONE_MINUS_EPS {
                            break;
                        }
                        cdf_u64.push(cdf_to_u64_thresh(acc));
                    }
                    match g.kind {
                        GroupKind::SingleRun => {
                            for _ in 0..n_int {
                                let r = self.next_u64();
                                let pos = cdf_u64.partition_point(|&th| th <= r);
                                counts[start + pos.min(k - 1)] += 1.0;
                            }
                            if has_frac {
                                let r = self.next_u64();
                                let pos = cdf_u64.partition_point(|&th| th <= r);
                                counts[start + pos.min(k - 1)] += frac;
                            }
                        }
                        GroupKind::Runs => {
                            let run_slice = &ambig.runs[start..end];
                            for _ in 0..n_int {
                                let r = self.next_u64();
                                let pos = cdf_u64.partition_point(|&th| th <= r);
                                counts[nth_in_runs(run_slice, pos.min(k - 1))] += 1.0;
                            }
                            if has_frac {
                                let r = self.next_u64();
                                let pos = cdf_u64.partition_point(|&th| th <= r);
                                counts[nth_in_runs(run_slice, pos.min(k - 1))] += frac;
                            }
                        }
                        GroupKind::Ids => {
                            let id_slice = &ambig.ids[start..end];
                            for _ in 0..n_int {
                                let r = self.next_u64();
                                let pos = cdf_u64.partition_point(|&th| th <= r);
                                counts[id_slice[pos.min(k - 1)] as usize] += 1.0;
                            }
                            if has_frac {
                                let r = self.next_u64();
                                let pos = cdf_u64.partition_point(|&th| th <= r);
                                counts[id_slice[pos.min(k - 1)] as usize] += frac;
                            }
                        }
                    }
                }
            }
            return;
        }

        // Depth-independent O(K) sequential conditional Binomial reduction for c_g > 50
        if denom > 0.0 {
            if !inv.is_finite() {
                self.multinomial_allocate_ambig_dense_fallback(ambig, g, inv, pi, counts);
                return;
            }
            let rem_n = match g.kind {
                GroupKind::SingleRun => {
                    let single = [(start as u16, end as u16)];
                    self.alloc_seq_binom_runs(&single, pi, counts, c_g, inv)
                }
                GroupKind::Runs => {
                    self.alloc_seq_binom_runs(&ambig.runs[start..end], pi, counts, c_g, inv)
                }
                GroupKind::Ids => {
                    let id_slice = &ambig.ids[start..end];
                    self.alloc_seq_binom_ids(&id_slice[..k - 1], pi, counts, c_g, inv)
                }
            };
            if rem_n > 0.0 {
                counts[last_pid] += rem_n;
            }
        } else {
            let pj = 1.0 / (k as f64);
            let mut rem_n = c_g;
            let mut rem_p = 1.0f64;
            match g.kind {
                GroupKind::SingleRun => {
                    for c_slot in &mut counts[start..end - 1] {
                        if rem_n <= 0.0 {
                            break;
                        }
                        let p_cond = if rem_p > 0.0 {
                            (pj / rem_p).clamp(0.0, 1.0)
                        } else {
                            1.0
                        };
                        let draw = self.binomial_continuous(rem_n, p_cond);
                        *c_slot += draw;
                        rem_n = (rem_n - draw).max(0.0);
                        rem_p = (rem_p - pj).max(0.0);
                    }
                }
                GroupKind::Runs => {
                    let run_slice = &ambig.runs[start..end];
                    let last_ri = run_slice.len() - 1;
                    'outer: for (ri, &(rlo, rhi)) in run_slice.iter().enumerate() {
                        let lo = rlo as usize;
                        let hi = (rhi as usize) - usize::from(ri == last_ri);
                        for c_slot in &mut counts[lo..hi] {
                            if rem_n <= 0.0 {
                                break 'outer;
                            }
                            let p_cond = if rem_p > 0.0 {
                                (pj / rem_p).clamp(0.0, 1.0)
                            } else {
                                1.0
                            };
                            let draw = self.binomial_continuous(rem_n, p_cond);
                            *c_slot += draw;
                            rem_n = (rem_n - draw).max(0.0);
                            rem_p = (rem_p - pj).max(0.0);
                        }
                    }
                }
                GroupKind::Ids => {
                    let id_slice = &ambig.ids[start..end];
                    for &pid in &id_slice[..k - 1] {
                        if rem_n <= 0.0 {
                            break;
                        }
                        let p_cond = if rem_p > 0.0 {
                            (pj / rem_p).clamp(0.0, 1.0)
                        } else {
                            1.0
                        };
                        let draw = self.binomial_continuous(rem_n, p_cond);
                        counts[pid as usize] += draw;
                        rem_n = (rem_n - draw).max(0.0);
                        rem_p = (rem_p - pj).max(0.0);
                    }
                }
            }
            if rem_n > 0.0 {
                counts[last_pid] += rem_n;
            }
        }
    }

    /// Cold fallback for non-finite `1.0 / denom` (subnormal denominator) on an [`AmbigGroup`].
    fn multinomial_allocate_ambig_dense_fallback(
        &mut self,
        ambig: &AmbigRuns,
        g: &AmbigGroup,
        inv: f64,
        pi: &[f64],
        counts: &mut [f64],
    ) {
        let k = g.num_paths as usize;
        let mut probs = Vec::with_capacity(k);
        let mut paths = Vec::with_capacity(k);
        let start = g.start as usize;
        let end = g.end as usize;
        match g.kind {
            GroupKind::SingleRun => {
                for (off, &pv) in pi[start..end].iter().enumerate() {
                    paths.push(start + off);
                    probs.push(pv.max(0.0) * inv);
                }
            }
            GroupKind::Runs => {
                for &(rlo, rhi) in &ambig.runs[start..end] {
                    let lo = rlo as usize;
                    for (off, &pv) in pi[lo..(rhi as usize)].iter().enumerate() {
                        paths.push(lo + off);
                        probs.push(pv.max(0.0) * inv);
                    }
                }
            }
            GroupKind::Ids => {
                for &pid in &ambig.ids[start..end] {
                    let pid = pid as usize;
                    paths.push(pid);
                    probs.push(pi[pid].max(0.0) * inv);
                }
            }
        }
        self.multinomial_allocate_dense(g.weight, &probs, &paths, counts);
    }

    /// Fallback for non-finite `1.0 / denom` (subnormal denominator): matches dense normalization.
    fn multinomial_allocate_dense(
        &mut self,
        c_g: f64,
        probs: &[f64],
        paths: &[usize],
        counts: &mut [f64],
    ) {
        let k = paths.len();
        if c_g <= 50.0 {
            let n_int = c_g.floor() as usize;
            let frac = c_g - (n_int as f64);
            for _ in 0..n_int {
                let idx = self.categorical(probs);
                counts[paths[idx]] += 1.0;
            }
            if frac > 1e-12 {
                let idx = self.categorical(probs);
                counts[paths[idx]] += frac;
            }
            return;
        }
        let mut rem_n = c_g;
        let mut rem_p = 1.0f64;
        for j in 0..(k - 1) {
            if rem_n <= 0.0 {
                break;
            }
            let pj = probs[j];
            if pj <= 0.0 {
                continue;
            }
            let p_cond = if rem_p > 0.0 {
                (pj / rem_p).clamp(0.0, 1.0)
            } else {
                1.0
            };
            let draw = self.binomial_continuous(rem_n, p_cond);
            counts[paths[j]] += draw;
            rem_n = (rem_n - draw).max(0.0);
            rem_p = (rem_p - pj).max(0.0);
        }
        if rem_n > 0.0 {
            counts[paths[k - 1]] += rem_n;
        }
    }
}

/// Type-7 quantile interpolation on a sorted non-empty slice (`q in [0, 1]`).
#[inline]
fn quantile_sorted(sorted: &[f64], q: f64) -> f64 {
    let n = sorted.len();
    if n == 0 {
        return f64::NAN;
    }
    if n == 1 {
        return sorted[0];
    }
    let pos = q.clamp(0.0, 1.0) * ((n - 1) as f64);
    let lo = pos.floor() as usize;
    let hi = (lo + 1).min(n - 1);
    let frac = pos - (lo as f64);
    sorted[lo] * (1.0 - frac) + sorted[hi] * frac
}

/// Run the targeted two-block data-augmented Gibbs sampler for a complex (`K_n >= 2`) local splice-graph event.
///
/// Returns `None` if `num_samples < 2` or if `inc`/`exc` is empty (caller should fall back to closed-form).
#[allow(clippy::too_many_arguments)]
pub fn sample_complex_event_gibbs(
    inc: &[ReducedPath],
    exc: &[ReducedPath],
    ambig: &[(Vec<usize>, f64)],
    init_psi: &[f64],
    vb_prior: Option<f64>,
    num_samples: usize,
    burn_in: usize,
    thin: usize,
    global_seed: u64,
    gene_id: u32,
    node_1based: u32,
) -> Option<GibbsPosteriorSummary> {
    let n_inc = inc.len();
    let n_exc = exc.len();
    let n_tot = n_inc + n_exc;
    if num_samples < 2 || n_inc == 0 || n_exc == 0 || init_psi.len() != n_tot {
        return None;
    }
    if let Some(ambig_runs) = AmbigRuns::from_slices(ambig, n_tot) {
        return sample_complex_event_gibbs_runs_with_plan(
            inc,
            exc,
            &ambig_runs,
            init_psi,
            vb_prior,
            num_samples,
            burn_in,
            thin,
            global_seed,
            gene_id,
            node_1based,
            None,
            None,
        );
    }
    sample_complex_event_gibbs_large_fallback(
        inc,
        exc,
        ambig,
        init_psi,
        vb_prior,
        num_samples,
        burn_in,
        thin,
        global_seed,
        gene_id,
        node_1based,
    )
}

/// Internal entry point operating directly on flat run-encoded [`AmbigRuns`] with zero conversion.
#[allow(clippy::too_many_arguments)]
#[allow(dead_code)]
pub(crate) fn sample_complex_event_gibbs_runs(
    inc: &[ReducedPath],
    exc: &[ReducedPath],
    ambig: &AmbigRuns,
    init_psi: &[f64],
    vb_prior: Option<f64>,
    num_samples: usize,
    burn_in: usize,
    thin: usize,
    global_seed: u64,
    gene_id: u32,
    node_1based: u32,
) -> Option<GibbsPosteriorSummary> {
    sample_complex_event_gibbs_runs_with_plan(
        inc,
        exc,
        ambig,
        init_psi,
        vb_prior,
        num_samples,
        burn_in,
        thin,
        global_seed,
        gene_id,
        node_1based,
        None,
        None,
    )
}

/// Internal entry point operating directly on flat run-encoded [`AmbigRuns`] with zero conversion,
/// optionally reusing a pre-built [`DenomPlan`] from `solve_local_path_em` (or building one once
/// when `ambig.groups.len() >= 4`) and an optional per-path Poisson upper rate cap (`rate_max`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn sample_complex_event_gibbs_runs_with_plan(
    inc: &[ReducedPath],
    exc: &[ReducedPath],
    ambig: &AmbigRuns,
    init_psi: &[f64],
    vb_prior: Option<f64>,
    num_samples: usize,
    burn_in: usize,
    thin: usize,
    global_seed: u64,
    gene_id: u32,
    node_1based: u32,
    plan: Option<&mut DenomPlan>,
    rate_max: Option<&[f64]>,
) -> Option<GibbsPosteriorSummary> {
    let n_inc = inc.len();
    let n_exc = exc.len();
    let n_tot = n_inc + n_exc;
    if num_samples < 2 || n_inc == 0 || n_exc == 0 || init_psi.len() != n_tot {
        return None;
    }

    let mut uniq = vec![0.0f64; n_tot];
    let mut eff_len = vec![1.0f64; n_tot];

    // Group-balanced prior preserves symmetric Beta(1, 1) marginal prior on Psi unless
    // `--complex-vb-prior` is explicitly supplied.
    let inc_alpha = vb_prior.map(|a| a.max(1e-6)).unwrap_or(1.0 / (n_inc as f64));
    let exc_alpha = vb_prior.map(|a| a.max(1e-6)).unwrap_or(1.0 / (n_exc as f64));
    let inc_prior = PriorGammaParams::new(inc_alpha);
    let exc_prior = PriorGammaParams::new(exc_alpha);

    for (i, p) in inc.iter().enumerate() {
        uniq[i] = p.count.max(0.0);
        eff_len[i] = p.eff_len.max(1e-6);
    }
    for (i, p) in exc.iter().enumerate() {
        uniq[n_inc + i] = p.count.max(0.0);
        eff_len[n_inc + i] = p.eff_len.max(1e-6);
    }

    let mut rng = EventRng::from_event(global_seed, gene_id, node_1based);
    let mut pi = init_psi.to_vec();
    let pi_sum: f64 = pi.iter().sum();
    if pi_sum <= 0.0 || !pi_sum.is_finite() {
        let u = 1.0 / (n_tot as f64);
        pi.fill(u);
    } else {
        for v in &mut pi {
            *v = (*v).max(0.0) / pi_sum;
        }
    }

    let mut counts = vec![0.0f64; n_tot];
    let mut theta = vec![0.0f64; n_tot];
    let mut cdf_u64 = Vec::with_capacity(n_tot);
    let mut cdf_pids: Vec<u16> = Vec::with_capacity(n_tot + 1);
    let mut psi_draws = Vec::with_capacity(num_samples);

    let thin_step = thin.max(1);
    let total_sweeps = burn_in + (num_samples - 1) * thin_step + 1;
    let mut owned_plan = if plan.is_none() && ambig.groups.len() >= 4 {
        Some(DenomPlan::new(ambig))
    } else {
        None
    };
    let mut plan_ref = plan.or(owned_plan.as_mut());

    for sweep in 0..total_sweeps {
        // Step 1: Allocate each ambiguous edge group c_g across compatible paths ~ Multinomial(c_g, pi_G)
        counts.copy_from_slice(&uniq);
        if let Some(p) = plan_ref.as_deref_mut() {
            p.compute_denoms_and_invs(ambig, &pi);
            let g_len = ambig.groups.len();
            let denoms = &p.denoms.as_slice()[..g_len];
            let invs = &p.scales.as_slice()[..g_len];
            for ((g, &denom), &inv) in ambig.groups.iter().zip(denoms).zip(invs) {
                rng.multinomial_allocate_ambig_group_with_denom(
                    ambig,
                    g,
                    denom,
                    inv,
                    &pi,
                    &mut counts,
                    &mut cdf_u64,
                    &mut cdf_pids,
                );
            }
        } else {
            for g in &ambig.groups {
                rng.multinomial_allocate_ambig_group(
                    ambig,
                    g,
                    &pi,
                    &mut counts,
                    &mut cdf_u64,
                    &mut cdf_pids,
                );
            }
        }

        // Step 2: Sample path expression rates with exact rate = eff_len[p]:
        //   theta_p = Gamma(alpha_p + z_p, scale = 1.0) / eff_len[p]
        // Optional per-path Poisson upper rate cap (`rate_max`) keeps Gibbs draws consistent
        // with the capped local EM point estimate under strong shared-trunk coverage gradients.
        let mut theta_sum = rng.sample_theta_slice(
            &inc_prior,
            &counts[..n_inc],
            &eff_len[..n_inc],
            &mut theta[..n_inc],
            0.0,
        );
        theta_sum = rng.sample_theta_slice(
            &exc_prior,
            &counts[n_inc..],
            &eff_len[n_inc..],
            &mut theta[n_inc..],
            theta_sum,
        );
        if let Some(rm) = rate_max {
            let mut capped_any = false;
            for (th, &cap) in theta.iter_mut().zip(rm.iter()) {
                if *th > cap {
                    *th = cap;
                    capped_any = true;
                }
            }
            if capped_any {
                theta_sum = theta.iter().copied().sum();
            }
        }

        let mut pi_needs_sanitize = false;
        if theta_sum > 0.0 && theta_sum.is_finite() {
            let inv = 1.0 / theta_sum;
            for p in 0..n_tot {
                pi[p] = theta[p] * inv;
            }
            pi_needs_sanitize = !inv.is_finite();
        } else {
            let unif = 1.0 / (n_tot as f64);
            pi.fill(unif);
        }

        if sweep >= burn_in && (sweep - burn_in).is_multiple_of(thin_step) {
            let psi_b: f64 = pi[..n_inc].iter().sum::<f64>().clamp(0.0, 1.0);
            psi_draws.push(psi_b);
        }
        if pi_needs_sanitize {
            for v in &mut pi {
                *v = (*v).max(0.0);
            }
        }
    }

    summarize_psi_draws(&mut psi_draws)
}

/// Fallback path for public `sample_complex_event_gibbs` when `n_tot > u16::MAX`.
#[allow(clippy::too_many_arguments)]
fn sample_complex_event_gibbs_large_fallback(
    inc: &[ReducedPath],
    exc: &[ReducedPath],
    ambig: &[(Vec<usize>, f64)],
    init_psi: &[f64],
    vb_prior: Option<f64>,
    num_samples: usize,
    burn_in: usize,
    thin: usize,
    global_seed: u64,
    gene_id: u32,
    node_1based: u32,
) -> Option<GibbsPosteriorSummary> {
    let n_inc = inc.len();
    let n_exc = exc.len();
    let n_tot = n_inc + n_exc;
    let mut uniq = vec![0.0f64; n_tot];
    let mut eff_len = vec![1.0f64; n_tot];
    let inc_alpha = vb_prior.map(|a| a.max(1e-6)).unwrap_or(1.0 / (n_inc as f64));
    let exc_alpha = vb_prior.map(|a| a.max(1e-6)).unwrap_or(1.0 / (n_exc as f64));
    let inc_prior = PriorGammaParams::new(inc_alpha);
    let exc_prior = PriorGammaParams::new(exc_alpha);
    for (i, p) in inc.iter().enumerate() {
        uniq[i] = p.count.max(0.0);
        eff_len[i] = p.eff_len.max(1e-6);
    }
    for (i, p) in exc.iter().enumerate() {
        uniq[n_inc + i] = p.count.max(0.0);
        eff_len[n_inc + i] = p.eff_len.max(1e-6);
    }

    let mut rng = EventRng::from_event(global_seed, gene_id, node_1based);
    let mut pi = init_psi.to_vec();
    let pi_sum: f64 = pi.iter().sum();
    if pi_sum <= 0.0 || !pi_sum.is_finite() {
        pi.fill(1.0 / (n_tot as f64));
    } else {
        for v in &mut pi {
            *v = (*v).max(0.0) / pi_sum;
        }
    }

    let mut counts = vec![0.0f64; n_tot];
    let mut theta = vec![0.0f64; n_tot];
    let mut group_probs = Vec::with_capacity(n_tot);
    let mut psi_draws = Vec::with_capacity(num_samples);
    let thin_step = thin.max(1);
    let total_sweeps = burn_in + (num_samples - 1) * thin_step + 1;

    for sweep in 0..total_sweeps {
        counts.copy_from_slice(&uniq);
        for (paths, w) in ambig {
            if *w <= 0.0 || paths.is_empty() {
                continue;
            }
            if paths.len() == 1 {
                counts[paths[0]] += *w;
                continue;
            }
            let mut denom = 0.0;
            for &pid in paths {
                denom += pi[pid].max(0.0);
            }
            group_probs.clear();
            if denom > 0.0 {
                let inv = 1.0 / denom;
                for &pid in paths {
                    group_probs.push(pi[pid].max(0.0) * inv);
                }
            } else {
                let u = 1.0 / (paths.len() as f64);
                group_probs.resize(paths.len(), u);
            }
            rng.multinomial_allocate_dense(*w, &group_probs, paths, &mut counts);
        }
        let theta_sum = rng.sample_theta_slice(
            &inc_prior,
            &counts[..n_inc],
            &eff_len[..n_inc],
            &mut theta[..n_inc],
            0.0,
        );
        let theta_sum = rng.sample_theta_slice(
            &exc_prior,
            &counts[n_inc..],
            &eff_len[n_inc..],
            &mut theta[n_inc..],
            theta_sum,
        );
        if theta_sum > 0.0 && theta_sum.is_finite() {
            let inv = 1.0 / theta_sum;
            for p in 0..n_tot {
                pi[p] = theta[p] * inv;
            }
        } else {
            pi.fill(1.0 / (n_tot as f64));
        }
        if sweep >= burn_in && (sweep - burn_in).is_multiple_of(thin_step) {
            psi_draws.push(pi[..n_inc].iter().sum::<f64>().clamp(0.0, 1.0));
        }
    }

    summarize_psi_draws(&mut psi_draws)
}

#[inline]
fn summarize_psi_draws(psi_draws: &mut [f64]) -> Option<GibbsPosteriorSummary> {
    let b = psi_draws.len();
    if b < 2 {
        return None;
    }
    let mean_psi = psi_draws.iter().sum::<f64>() / (b as f64);
    let ss: f64 = psi_draws
        .iter()
        .map(|&x| {
            let d = x - mean_psi;
            d * d
        })
        .sum();
    // Clamp Bessel-corrected sample variance to Popoviciu's theoretical bound [0, 0.25] for [0, 1]
    // so small `--gibbs-samples` (e.g. b = 2..25) cannot exceed 0.25.
    let inf_var = (ss / ((b - 1) as f64)).clamp(0.0, 0.25);

    psi_draws.sort_unstable_by(|a, b| a.total_cmp(b));
    let ci_lo = quantile_sorted(psi_draws, 0.05).clamp(0.0, 1.0);
    let ci_hi = quantile_sorted(psi_draws, 0.95).clamp(0.0, 1.0);

    Some(GibbsPosteriorSummary {
        mean_psi,
        inf_var,
        ci_lo,
        ci_hi,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::events::psi::beta_posterior_var;

    #[test]
    fn test_gibbs_balanced_prior_matches_beta_when_unambiguous() {
        // Equal effective lengths & zero ambiguous reads across a K_3 event (4 inc paths, 4 exc paths):
        // With group-balanced priors (1/4 each), marginal posterior on Psi is EXACTLY Beta(1 + 30, 1 + 70)!
        let inc: Vec<ReducedPath> = (0..4)
            .map(|i| ReducedPath {
                nodes: vec![0, 1 + i, 9],
                count: 7.5, // sum = 30.0
                eff_len: 100.0,
                psi: 0.075,
            })
            .collect();
        let exc: Vec<ReducedPath> = (0..4)
            .map(|i| ReducedPath {
                nodes: vec![0, 5 + i, 9],
                count: 17.5, // sum = 70.0
                eff_len: 100.0,
                psi: 0.175,
            })
            .collect();
        let init_psi = vec![0.075, 0.075, 0.075, 0.075, 0.175, 0.175, 0.175, 0.175];

        let summary =
            sample_complex_event_gibbs(&inc, &exc, &[], &init_psi, None, 2000, 32, 1, 42, 7, 3)
                .unwrap();

        let expected_mean = 31.0 / 102.0; // Beta(31, 71)
        let expected_var = beta_posterior_var(0.30, 100.0);
        assert!(
            (summary.mean_psi - expected_mean).abs() < 0.01,
            "balanced-prior K_3 mean {} deviated from exact Beta(31,71) mean {}",
            summary.mean_psi,
            expected_mean
        );
        assert!(
            (summary.inf_var / expected_var - 1.0).abs() < 0.15,
            "balanced-prior K_3 variance {} deviated from exact Beta(31,71) var {}",
            summary.inf_var,
            expected_var
        );
    }

    #[test]
    fn test_gibbs_rate_parameterization_and_high_depth_o1_speed() {
        // Verify eff_len acts as Gamma RATE (theta = Gamma / eff_len):
        // 1 inc path with count 1000, eff_len 200 -> rate 5
        // 1 exc path with count 1000, eff_len 100 -> rate 10
        // => true Psi = 5 / (5 + 10) = 1/3, NOT 2/3!
        // Also test very large c_g = 100_000.5 to confirm O(K) depth-independent execution.
        let inc = vec![
            ReducedPath {
                nodes: vec![0, 1, 3],
                count: 500.0,
                eff_len: 200.0,
                psi: 0.1667,
            },
            ReducedPath {
                nodes: vec![0, 1, 2, 3],
                count: 500.0,
                eff_len: 200.0,
                psi: 0.1667,
            },
        ];
        let exc = vec![
            ReducedPath {
                nodes: vec![0, 3],
                count: 1000.0,
                eff_len: 100.0,
                psi: 0.6667,
            },
            ReducedPath {
                nodes: vec![0, 4, 3],
                count: 0.0,
                eff_len: 100.0,
                psi: 0.0,
            },
        ];
        let ambig = vec![(vec![0, 1, 2], 100_000.5)];
        let init_psi = vec![0.17, 0.17, 0.66, 0.0];
        let s = sample_complex_event_gibbs(&inc, &exc, &ambig, &init_psi, None, 100, 32, 2, 42, 1, 2)
            .unwrap();
        assert!(s.mean_psi.is_finite() && s.inf_var.is_finite());
        assert!(s.ci_lo <= s.mean_psi && s.mean_psi <= s.ci_hi);

        // Pure rate check (zero ambig)
        let s_rate =
            sample_complex_event_gibbs(&inc, &exc, &[], &init_psi, None, 500, 32, 1, 42, 1, 2)
                .unwrap();
        assert!(
            (s_rate.mean_psi - (1.0 / 3.0)).abs() < 0.02,
            "Gamma rate parameterization wrong: expected ~0.333, got {}",
            s_rate.mean_psi
        );
    }
}
