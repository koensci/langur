//! Stage 1: Connected-Component Transcript VBEM + SQUAREM acceleration
//! (with `--use-em` MLE fallback, warm-starting for 2-pass GC bias feedback,
//! and deterministic Stage 1 -> Stage 2 multi-mapper routing).

use crate::index::MmapIndex;
use crate::quant::bias::BiasModel;
use crate::quant::shard::{
    is_node_path_compatible, MultiCandView, MultiGroupKey, SampleCounts,
};
use genomics_core::stats::ln_gamma;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use smallvec::SmallVec;
use statrs::function::gamma::digamma;
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicU8, AtomicUsize, Ordering};
use std::sync::Mutex;

#[derive(Clone, Debug)]
pub struct VbemConfig {
    /// Sparse Dirichlet prior `alpha_0` (default `0.01`, matching Salmon VBEM).
    pub vb_prior: f64,
    /// If `true`, run standard MLE EM (`theta_t = c_t / eff_len_t`) instead of VBEM.
    pub use_em: bool,
    /// Maximum SQUAREM iterations per connected component (default `1000`).
    pub max_iters: usize,
    /// Relative convergence tolerance (default `1e-5`).
    pub rel_tol: f64,
}

impl Default for VbemConfig {
    fn default() -> Self {
        Self {
            vb_prior: 0.01,
            use_em: false,
            max_iters: 1000,
            rel_tol: 1e-5,
        }
    }
}

/// Converged Stage 1 transcript & gene abundance estimates.
#[derive(Clone, Debug)]
pub struct VbemResult {
    /// Converged expected read counts per transcript (`len == num_transcripts`).
    pub tx_counts: Vec<f64>,
    /// Converged TPM per transcript (`len == num_transcripts`, sums to 1e6 when non-empty).
    pub tx_tpm: Vec<f64>,
    /// Converged expected read counts per gene (`len == num_genes`).
    pub gene_counts: Vec<f64>,
    /// Converged TPM per gene (`len == num_genes`).
    pub gene_tpm: Vec<f64>,
    /// Effective lengths used in this pass (`len == num_transcripts`).
    pub tx_eff_len: Vec<f64>,
    /// Number of independent connected components solved.
    pub num_components: usize,
    /// Total SQUAREM iterations summed across components.
    pub total_iters: usize,
}

/// Disjoint-set Union-Find for partitioning active transcripts into independent connected components.
struct UnionFind {
    parent: Vec<u32>,
    rank: Vec<u8>,
}

impl UnionFind {
    fn new(n: usize) -> Self {
        Self {
            parent: (0..n as u32).collect(),
            rank: vec![0; n],
        }
    }

    #[inline]
    fn find(&mut self, mut x: u32) -> u32 {
        while self.parent[x as usize] != x {
            let p = self.parent[x as usize];
            self.parent[x as usize] = self.parent[p as usize];
            x = self.parent[x as usize];
        }
        x
    }

    #[inline]
    fn union(&mut self, a: u32, b: u32) {
        let ra = self.find(a) as usize;
        let rb = self.find(b) as usize;
        if ra == rb {
            return;
        }
        if self.rank[ra] < self.rank[rb] {
            self.parent[ra] = rb as u32;
        } else if self.rank[ra] > self.rank[rb] {
            self.parent[rb] = ra as u32;
        } else {
            self.parent[rb] = ra as u32;
            self.rank[ra] += 1;
        }
    }
}

/// Threshold above which a single connected component uses intra-component parallelism
/// across the rayon thread pool (with CSC-transposed exact-order EC accumulation).
/// Matches the `m.div_ceil(1024).max(n_ecs.div_ceil(2048)) >= 2` worker-sizing rule so CSC
/// is built only for components large enough to employ at least 2 workers.
const INTRA_PAR_MIN_TXS: usize = 1025;
const INTRA_PAR_MIN_ECS: usize = 2049;

/// Static CSR (+ optional CSC for large components) representation of one connected component,
/// built once in Pass 1 and reused directly in Pass 2 with updated effective lengths and warm starts.
struct ComponentGraph {
    tx_ids: Vec<u32>,
    uniq_counts: Vec<f64>,
    /// Flat CSR array of local transcript indices across all multi-ECs in this component.
    /// Unweighted ECs occupy `0..n_unweighted_ecs`; weighted ECs occupy `n_unweighted_ecs..ec_counts.len()`.
    ec_members: Vec<u32>,
    /// Number of leading unweighted multi-ECs in `0..ec_counts.len()`.
    n_unweighted_ecs: usize,
    /// Starting offset in `ec_members` of the first weighted EC (`ec_offsets[n_unweighted_ecs]`).
    weighted_member_base: usize,
    /// Per-member auxiliary likelihood weights ONLY for weighted ECs (`ec_members[weighted_member_base..]`),
    /// stored compactly as `f32` (half the DRAM bandwidth of `f64`, promoted via `as f64`).
    ec_aux_weights: Vec<f32>,
    /// CSR offsets into `ec_members` (`len == ec_counts.len() + 1`).
    ec_offsets: Vec<usize>,
    /// Positive adjusted read counts for each multi-EC in exact input order.
    ec_counts: Vec<f64>,
    /// CSC transpose for parallel large components: for each local transcript `t`,
    /// `tx_ecs[tx_ec_offsets[t]..tx_ec_unweighted_end[t]]` lists incident unweighted ECs in ascending order,
    /// and `tx_ecs[tx_ec_unweighted_end[t]..tx_ec_offsets[t + 1]]` lists incident weighted ECs in ascending order.
    tx_ecs: Vec<u32>,
    tx_ec_offsets: Vec<usize>,
    tx_ec_unweighted_end: Vec<usize>,
    /// Compact CSC `f32` auxiliary weights ONLY for weighted incident ECs
    /// (`tx_ec_aux_weights[tx_w_offsets[t]..tx_w_offsets[t + 1]]`).
    tx_ec_aux_weights: Vec<f32>,
    tx_w_offsets: Vec<usize>,
}

impl ComponentGraph {
    fn build_csc(&mut self) {
        if !self.tx_ec_offsets.is_empty() || self.ec_counts.is_empty() {
            return;
        }
        let m = self.tx_ids.len();
        let n_u = self.n_unweighted_ecs;
        let w_base = self.weighted_member_base;
        let mut deg_u = vec![0usize; m];
        let mut deg_w = vec![0usize; m];
        for &t in &self.ec_members[..w_base] {
            deg_u[t as usize] += 1;
        }
        for &t in &self.ec_members[w_base..] {
            deg_w[t as usize] += 1;
        }
        let mut offsets = Vec::with_capacity(m + 1);
        let mut u_end = Vec::with_capacity(m);
        let mut w_offsets = Vec::with_capacity(m + 1);
        let mut acc = 0usize;
        let mut acc_w = 0usize;
        offsets.push(0);
        w_offsets.push(0);
        for t in 0..m {
            u_end.push(acc + deg_u[t]);
            acc += deg_u[t] + deg_w[t];
            acc_w += deg_w[t];
            offsets.push(acc);
            w_offsets.push(acc_w);
        }
        let mut cursor = offsets[..m].to_vec();
        let mut w_cursor = w_offsets[..m].to_vec();
        let mut tx_ecs = vec![0u32; acc];
        let mut tx_ec_aux_weights = vec![0.0f32; acc_w];
        for e in 0..n_u {
            let start = self.ec_offsets[e];
            let end = self.ec_offsets[e + 1];
            for &t in &self.ec_members[start..end] {
                let p = cursor[t as usize];
                tx_ecs[p] = e as u32;
                cursor[t as usize] = p + 1;
            }
        }
        for e in n_u..self.ec_counts.len() {
            let start = self.ec_offsets[e];
            let end = self.ec_offsets[e + 1];
            for pos in start..end {
                let t = self.ec_members[pos];
                let p = cursor[t as usize];
                tx_ecs[p] = e as u32;
                cursor[t as usize] = p + 1;
                let wp = w_cursor[t as usize];
                tx_ec_aux_weights[wp] = self.ec_aux_weights[pos - w_base];
                w_cursor[t as usize] = wp + 1;
            }
        }
        self.tx_ecs = tx_ecs;
        self.tx_ec_offsets = offsets;
        self.tx_ec_unweighted_end = u_end;
        self.tx_ec_aux_weights = tx_ec_aux_weights;
        self.tx_w_offsets = w_offsets;
    }

    #[inline]
    fn qualifies_for_intra_par(&self) -> bool {
        !self.ec_counts.is_empty()
            && (self.tx_ids.len() >= INTRA_PAR_MIN_TXS || self.ec_counts.len() >= INTRA_PAR_MIN_ECS)
    }
}

/// One resolved rich weighted equivalence class: `(sorted_tx_ids, aux_weights, count)`.
pub(crate) type WeightedEc = (SmallVec<[u32; 4]>, SmallVec<[f64; 4]>, f64);

/// Reusable connected-component graph built from deterministic equivalence classes.
/// Built once before Pass 1 and reused directly in Pass 2 (GC-bias pass) without rebuilding Union-Find.
pub(crate) struct VbemCcGraph {
    n_tx: usize,
    n_genes: usize,
    components: Vec<ComponentGraph>,
}

impl VbemCcGraph {
    pub(crate) fn build(idx: &MmapIndex, ecs: &[(SmallVec<[u32; 4]>, f64)]) -> Self {
        Self::build_with_weighted(idx, ecs, &[])
    }

    pub(crate) fn build_with_weighted(
        idx: &MmapIndex,
        ecs: &[(SmallVec<[u32; 4]>, f64)],
        weighted_ecs: &[WeightedEc],
    ) -> Self {
        let n_tx = idx.transcripts().len();
        let n_genes = idx.genes().len();
        if n_tx == 0 || (ecs.is_empty() && weighted_ecs.is_empty()) {
            return Self {
                n_tx,
                n_genes,
                components: Vec::new(),
            };
        }

        // 1. Collect active transcripts in strictly ascending tid order via a dense Vec<u32>
        //    (replaces FxHashMap + sort_unstable + re-insert).
        let mut tx_to_lid = vec![u32::MAX; n_tx];
        for (txs, cnt) in ecs {
            if !cnt.is_finite() || *cnt <= 0.0 {
                continue;
            }
            for &tid in txs {
                tx_to_lid[tid as usize] = 0;
            }
        }
        for (txs, _aux, cnt) in weighted_ecs {
            if !cnt.is_finite() || *cnt <= 0.0 {
                continue;
            }
            for &tid in txs {
                tx_to_lid[tid as usize] = 0;
            }
        }

        let mut active_txs: Vec<u32> = Vec::new();
        for (tid, slot) in tx_to_lid.iter_mut().enumerate() {
            if *slot == 0 {
                *slot = active_txs.len() as u32;
                active_txs.push(tid as u32);
            }
        }
        let m_active = active_txs.len();
        if m_active == 0 {
            return Self {
                n_tx,
                n_genes,
                components: Vec::new(),
            };
        }

        let mut uf = UnionFind::new(m_active);
        let mut uniq_active = vec![0.0f64; m_active];
        let mut multi_ec_indices: Vec<usize> = Vec::new();
        let mut multi_wec_indices: Vec<usize> = Vec::new();

        for (ec_idx, (txs, cnt)) in ecs.iter().enumerate() {
            if !cnt.is_finite() || *cnt <= 0.0 || txs.is_empty() {
                continue;
            }
            if txs.len() == 1 {
                let lid = tx_to_lid[txs[0] as usize] as usize;
                uniq_active[lid] += *cnt;
            } else {
                let first = tx_to_lid[txs[0] as usize];
                for &tid in &txs[1..] {
                    uf.union(first, tx_to_lid[tid as usize]);
                }
                multi_ec_indices.push(ec_idx);
            }
        }
        for (wec_idx, (txs, aux, cnt)) in weighted_ecs.iter().enumerate() {
            if !cnt.is_finite() || *cnt <= 0.0 || txs.is_empty() || txs.len() != aux.len() {
                continue;
            }
            if txs.len() == 1 {
                let lid = tx_to_lid[txs[0] as usize] as usize;
                uniq_active[lid] += *cnt;
            } else {
                let first = tx_to_lid[txs[0] as usize];
                for &tid in &txs[1..] {
                    uf.union(first, tx_to_lid[tid as usize]);
                }
                multi_wec_indices.push(wec_idx);
            }
        }

        // 2. Partition into connected components via dense root_to_comp Vec<u32>.
        let mut root_to_comp = vec![u32::MAX; m_active];
        let mut lid_to_comp = vec![0u32; m_active];
        let mut comp_tx_counts: Vec<usize> = Vec::new();
        for (lid, comp_slot) in lid_to_comp.iter_mut().enumerate() {
            let r = uf.find(lid as u32) as usize;
            let cidx = if root_to_comp[r] != u32::MAX {
                root_to_comp[r]
            } else {
                let c = comp_tx_counts.len() as u32;
                root_to_comp[r] = c;
                comp_tx_counts.push(0);
                c
            };
            *comp_slot = cidx;
            comp_tx_counts[cidx as usize] += 1;
        }

        let num_components = comp_tx_counts.len();
        let mut comp_u_ec_counts = vec![0usize; num_components];
        let mut comp_w_ec_counts = vec![0usize; num_components];
        let mut comp_u_member_counts = vec![0usize; num_components];
        let mut comp_w_member_counts = vec![0usize; num_components];
        for &ec_idx in &multi_ec_indices {
            let txs = &ecs[ec_idx].0;
            let cidx = lid_to_comp[tx_to_lid[txs[0] as usize] as usize] as usize;
            comp_u_ec_counts[cidx] += 1;
            comp_u_member_counts[cidx] += txs.len();
        }
        for &wec_idx in &multi_wec_indices {
            let txs = &weighted_ecs[wec_idx].0;
            let cidx = lid_to_comp[tx_to_lid[txs[0] as usize] as usize] as usize;
            comp_w_ec_counts[cidx] += 1;
            comp_w_member_counts[cidx] += txs.len();
        }

        let mut components: Vec<ComponentGraph> = (0..num_components)
            .map(|cidx| {
                let n_m = comp_tx_counts[cidx];
                let n_u_ec = comp_u_ec_counts[cidx];
                let n_ec = n_u_ec + comp_w_ec_counts[cidx];
                let n_u_mem = comp_u_member_counts[cidx];
                let n_w_mem = comp_w_member_counts[cidx];
                let mut ec_offsets = Vec::with_capacity(n_ec + 1);
                ec_offsets.push(0);
                ComponentGraph {
                    tx_ids: Vec::with_capacity(n_m),
                    uniq_counts: Vec::with_capacity(n_m),
                    ec_members: Vec::with_capacity(n_u_mem + n_w_mem),
                    n_unweighted_ecs: n_u_ec,
                    weighted_member_base: n_u_mem,
                    ec_aux_weights: Vec::with_capacity(n_w_mem),
                    ec_offsets,
                    ec_counts: Vec::with_capacity(n_ec),
                    tx_ecs: Vec::new(),
                    tx_ec_offsets: Vec::new(),
                    tx_ec_unweighted_end: Vec::new(),
                    tx_ec_aux_weights: Vec::new(),
                    tx_w_offsets: Vec::new(),
                }
            })
            .collect();

        let mut lid_to_pos = vec![0u32; m_active];
        for lid in 0..m_active {
            let cidx = lid_to_comp[lid] as usize;
            let comp = &mut components[cidx];
            lid_to_pos[lid] = comp.tx_ids.len() as u32;
            comp.tx_ids.push(active_txs[lid]);
            comp.uniq_counts.push(uniq_active[lid]);
        }

        for &ec_idx in &multi_ec_indices {
            let (ref txs, cnt) = ecs[ec_idx];
            let cidx = lid_to_comp[tx_to_lid[txs[0] as usize] as usize] as usize;
            let comp = &mut components[cidx];
            for &tid in txs {
                let lid = tx_to_lid[tid as usize] as usize;
                comp.ec_members.push(lid_to_pos[lid]);
            }
            comp.ec_offsets.push(comp.ec_members.len());
            comp.ec_counts.push(cnt);
        }
        for &wec_idx in &multi_wec_indices {
            let (ref txs, ref aux, cnt) = weighted_ecs[wec_idx];
            let cidx = lid_to_comp[tx_to_lid[txs[0] as usize] as usize] as usize;
            let comp = &mut components[cidx];
            for (&tid, &aw) in txs.iter().zip(aux.iter()) {
                let lid = tx_to_lid[tid as usize] as usize;
                comp.ec_members.push(lid_to_pos[lid]);
                comp.ec_aux_weights.push(aw as f32);
            }
            comp.ec_offsets.push(comp.ec_members.len());
            comp.ec_counts.push(cnt);
        }

        if rayon::current_num_threads() > 1 && rayon::current_thread_index().is_none() {
            for comp in &mut components {
                if comp.qualifies_for_intra_par() {
                    comp.build_csc();
                }
            }
        }

        Self {
            n_tx,
            n_genes,
            components,
        }
    }

    pub(crate) fn solve(
        &self,
        idx: &MmapIndex,
        tx_eff_len: Vec<f64>,
        cfg: &VbemConfig,
        warm_start: Option<&[f64]>,
    ) -> VbemResult {
        let n_tx = self.n_tx;
        let n_genes = self.n_genes;
        let mut tx_counts = vec![0.0f64; n_tx];

        if n_tx == 0 || self.components.is_empty() {
            return VbemResult {
                tx_counts,
                tx_tpm: vec![0.0; n_tx],
                gene_counts: vec![0.0; n_genes],
                gene_tpm: vec![0.0; n_genes],
                tx_eff_len,
                num_components: 0,
                total_iters: 0,
            };
        }

        let n_threads = rayon::current_num_threads();
        let num_components = self.components.len();
        let mut total_iters = 0usize;

        if n_threads <= 1 {
            let mut scratch = SerialCompScratch::default();
            for comp in &self.components {
                if comp.ec_counts.is_empty() {
                    for (&tid, &u) in comp.tx_ids.iter().zip(comp.uniq_counts.iter()) {
                        tx_counts[tid as usize] = u;
                    }
                } else {
                    let iters = solve_single_component_serial(
                        comp,
                        &tx_eff_len,
                        cfg,
                        warm_start,
                        &mut scratch,
                    );
                    total_iters += iters;
                    for (&tid, &c) in comp.tx_ids.iter().zip(scratch.x[..comp.tx_ids.len()].iter())
                    {
                        tx_counts[tid as usize] = c;
                    }
                }
            }
        } else {
            // Split components into small (solved across threads, scheduled largest-EC-first)
            // and large (solved with exclusive intra-component rayon parallelism so a single
            // giant component never stalls on 1 core while the other threads sit idle).
            let mut small_indices: Vec<usize> = Vec::with_capacity(num_components);
            let mut large_indices: Vec<usize> = Vec::new();
            for (ci, comp) in self.components.iter().enumerate() {
                if comp.ec_counts.is_empty() {
                    for (&tid, &u) in comp.tx_ids.iter().zip(comp.uniq_counts.iter()) {
                        tx_counts[tid as usize] = u;
                    }
                } else if !comp.tx_ec_offsets.is_empty() {
                    large_indices.push(ci);
                } else {
                    small_indices.push(ci);
                }
            }

            // Schedule heavier small components first to avoid heavy-tail stragglers.
            small_indices.sort_unstable_by(|&a, &b| {
                self.components[b]
                    .ec_counts
                    .len()
                    .cmp(&self.components[a].ec_counts.len())
            });

            let small_solved: Vec<(usize, Vec<f64>, usize)> = small_indices
                .par_iter()
                .map_init(SerialCompScratch::default, |scratch, &ci| {
                    let comp = &self.components[ci];
                    let iters = solve_single_component_serial(
                        comp,
                        &tx_eff_len,
                        cfg,
                        warm_start,
                        scratch,
                    );
                    (ci, scratch.x[..comp.tx_ids.len()].to_vec(), iters)
                })
                .collect();

            for (ci, counts, iters) in small_solved {
                total_iters += iters;
                for (&tid, c) in self.components[ci].tx_ids.iter().zip(counts) {
                    tx_counts[tid as usize] = c;
                }
            }

            large_indices.sort_unstable_by(|&a, &b| {
                self.components[b]
                    .ec_counts
                    .len()
                    .cmp(&self.components[a].ec_counts.len())
            });
            for ci in large_indices {
                let comp = &self.components[ci];
                let (counts, iters) =
                    solve_single_component_par(comp, &tx_eff_len, cfg, warm_start, n_threads);
                total_iters += iters;
                for (&tid, c) in comp.tx_ids.iter().zip(counts) {
                    tx_counts[tid as usize] = c;
                }
            }
        }

        // 4. Compute isoform TPMs & aggregate to gene counts / gene TPMs
        let mut tx_tpm = vec![0.0f64; n_tx];
        let mut rpk_sum = 0.0f64;
        for t in 0..n_tx {
            if tx_counts[t] > 0.0 {
                let rpk = tx_counts[t] / tx_eff_len[t].max(1.0);
                tx_tpm[t] = rpk;
                rpk_sum += rpk;
            }
        }
        if rpk_sum > 0.0 {
            let scale = 1_000_000.0 / rpk_sum;
            for v in &mut tx_tpm {
                *v *= scale;
            }
        }

        let mut gene_counts = vec![0.0f64; n_genes];
        let mut gene_tpm = vec![0.0f64; n_genes];
        for (t, trec) in idx.transcripts().iter().enumerate() {
            let g = trec.gene_id as usize;
            gene_counts[g] += tx_counts[t];
            gene_tpm[g] += tx_tpm[t];
        }

        VbemResult {
            tx_counts,
            tx_tpm,
            gene_counts,
            gene_tpm,
            tx_eff_len,
            num_components,
            total_iters,
        }
    }
}

/// Solve Stage 1 transcript quantification across independent connected components in parallel.
///
/// - `ecs`: deterministic slice of `(sorted_tx_ids, adjusted_count)`.
/// - `tx_eff_len`: effective length for every transcript (`len == num_transcripts`).
/// - `warm_start`: optional Pass 1 `tx_counts` to accelerate Pass 2 GC-adjusted convergence.
pub fn solve_cc_vbem(
    idx: &MmapIndex,
    ecs: &[(SmallVec<[u32; 4]>, f64)],
    tx_eff_len: Vec<f64>,
    cfg: &VbemConfig,
    warm_start: Option<&[f64]>,
) -> VbemResult {
    let graph = VbemCcGraph::build(idx, ecs);
    graph.solve(idx, tx_eff_len, cfg, warm_start)
}

/// Cached `(digamma, exp(digamma), ln_gamma)` at `alpha0 = vb_prior + 0.0` for
/// transcripts whose count is clamped to `0.0` (or tiny enough that `vb_prior + xi == alpha0`).
/// When disabled (`use_em` or `alpha0 <= 1e-12`), `alpha0` is `NaN` so `alpha == zero.alpha0`
/// is always false without an extra branch.
#[derive(Clone, Copy)]
struct VbZeroCache {
    alpha0: f64,
    psi: f64,
    ep: f64,
    lg: f64,
}

impl Default for VbZeroCache {
    fn default() -> Self {
        Self::disabled()
    }
}

impl VbZeroCache {
    #[inline]
    fn disabled() -> Self {
        Self {
            alpha0: f64::NAN,
            psi: 0.0,
            ep: 0.0,
            lg: 0.0,
        }
    }

    #[inline]
    fn new(cfg: &VbemConfig) -> Self {
        let alpha0 = cfg.vb_prior + 0.0;
        if !cfg.use_em && alpha0 > 1e-12 {
            let psi = digamma(alpha0);
            Self {
                alpha0,
                psi,
                ep: psi.exp(),
                lg: ln_gamma(alpha0),
            }
        } else {
            Self::disabled()
        }
    }
}

/// Reusable per-worker scratch buffers for small/serial connected components.
#[derive(Default)]
struct SerialCompScratch {
    eff_lens: Vec<f64>,
    inv_eff_lens: Vec<f64>,
    ln_eff_lens: Vec<f64>,
    zero_w_div: Vec<f64>,
    x: Vec<f64>,
    x1: Vec<f64>,
    x2: Vec<f64>,
    x_cand: Vec<f64>,
    x_next: Vec<f64>,
    weights: Vec<f64>,
    w_cache: Vec<f64>,
    w_cache_b: Vec<f64>,
    exp_psi_cur: Vec<f64>,
    exp_psi_next: Vec<f64>,
    exp_psi_x2: Vec<f64>,
    zero_valid: bool,
    zero_prior_bits: u64,
    zero_cache: VbZeroCache,
}

impl SerialCompScratch {
    #[inline]
    fn get_zero_cache(&mut self, cfg: &VbemConfig) -> VbZeroCache {
        if cfg.use_em {
            return VbZeroCache::disabled();
        }
        let bits = cfg.vb_prior.to_bits();
        if !self.zero_valid || self.zero_prior_bits != bits {
            self.zero_cache = VbZeroCache::new(cfg);
            self.zero_prior_bits = bits;
            self.zero_valid = true;
        }
        self.zero_cache
    }

    fn resize_for(&mut self, m: usize, use_em: bool) {
        self.eff_lens.resize(m, 0.0);
        self.inv_eff_lens.resize(m, 0.0);
        if !use_em {
            self.ln_eff_lens.resize(m, 0.0);
            self.zero_w_div.resize(m, 0.0);
            self.exp_psi_cur.resize(m, 0.0);
            self.exp_psi_next.resize(m, 0.0);
            self.exp_psi_x2.resize(m, 0.0);
        }
        self.x.resize(m, 0.0);
        self.x1.resize(m, 0.0);
        self.x2.resize(m, 0.0);
        self.x_cand.resize(m, 0.0);
        self.x_next.resize(m, 0.0);
        self.weights.resize(m, 0.0);
        self.w_cache.resize(m, 0.0);
        self.w_cache_b.resize(m, 0.0);
    }
}

/// Solve one connected component on a single thread using reusable scratch buffers,
/// precomputed `inv_eff_lens`/`ln_eff_lens`, flat CSR ECs, and cached `exp(digamma)` across
/// SQUAREM iterations (exact bit-identical floating-point operations).
fn solve_single_component_serial(
    comp: &ComponentGraph,
    tx_eff_len: &[f64],
    cfg: &VbemConfig,
    warm_start: Option<&[f64]>,
    s: &mut SerialCompScratch,
) -> usize {
    let m = comp.tx_ids.len();
    let n_ecs = comp.ec_counts.len();
    let zero = s.get_zero_cache(cfg);
    s.resize_for(m, cfg.use_em);

    for i in 0..m {
        let tid = comp.tx_ids[i] as usize;
        let el = tx_eff_len[tid].max(1.0);
        s.eff_lens[i] = el;
        s.inv_eff_lens[i] = 1.0 / el;
        if !cfg.use_em {
            s.ln_eff_lens[i] = el.ln();
            s.zero_w_div[i] = zero.ep / el;
        }
    }

    if let Some(ws) = warm_start {
        for i in 0..m {
            s.x[i] = ws[comp.tx_ids[i] as usize];
        }
    } else {
        s.x[..m].copy_from_slice(&comp.uniq_counts);
        let n_u = comp.n_unweighted_ecs;
        let w_base = comp.weighted_member_base;
        for e in 0..n_u {
            let members = &comp.ec_members[comp.ec_offsets[e]..comp.ec_offsets[e + 1]];
            let share = comp.ec_counts[e] / (members.len() as f64);
            for &t in members {
                s.x[t as usize] += share;
            }
        }
        for e in n_u..n_ecs {
            let start = comp.ec_offsets[e];
            let end = comp.ec_offsets[e + 1];
            let members = &comp.ec_members[start..end];
            let aux = &comp.ec_aux_weights[start - w_base..end - w_base];
            let mut aw_sum = 0.0f64;
            for &aw in aux {
                aw_sum += aw as f64;
            }
            if aw_sum > 0.0 {
                let scale = comp.ec_counts[e] / aw_sum;
                for (&t, &aw) in members.iter().zip(aux.iter()) {
                    s.x[t as usize] += (aw as f64) * scale;
                }
            } else {
                let share = comp.ec_counts[e] / (members.len() as f64);
                for &t in members {
                    s.x[t as usize] += share;
                }
            }
        }
    }

    let mut has_cached_exp_psi = false;
    let mut iters = 0usize;

    for it in 1..=cfg.max_iters {
        iters = it;
        em_step_serial(
            comp,
            &s.inv_eff_lens[..m],
            cfg,
            &zero,
            &s.x[..m],
            &mut s.x1[..m],
            &mut s.weights[..m],
            if !cfg.use_em && has_cached_exp_psi {
                Some(&s.exp_psi_cur[..m])
            } else {
                None
            },
        );
        em_step_serial(
            comp,
            &s.inv_eff_lens[..m],
            cfg,
            &zero,
            &s.x1[..m],
            &mut s.x2[..m],
            &mut s.weights[..m],
            None,
        );

        let mut r_sq = 0.0f64;
        let mut v_sq = 0.0f64;
        for i in 0..m {
            let r = s.x1[i] - s.x[i];
            let v = (s.x2[i] - s.x1[i]) - r;
            r_sq += r * r;
            v_sq += v * v;
        }

        let converged_inner = max_rel_diff(&s.x1[..m], &s.x2[..m]) < cfg.rel_tol;
        if converged_inner || v_sq <= 1e-30 {
            std::mem::swap(&mut s.x, &mut s.x2);
            has_cached_exp_psi = false;
            if converged_inner {
                break;
            }
            continue;
        }

        let alpha = -(r_sq / v_sq).sqrt().clamp(1.0, 100.0);
        let mut valid_cand = true;
        for i in 0..m {
            let r = s.x1[i] - s.x[i];
            let v = (s.x2[i] - s.x1[i]) - r;
            let val = s.x[i] - 2.0 * alpha * r + alpha * alpha * v;
            if !val.is_finite() {
                valid_cand = false;
                break;
            }
            if cfg.use_em && val <= 0.0 && s.x2[i] > 1e-12 {
                valid_cand = false;
                break;
            }
            s.x_cand[i] = val.max(0.0);
        }

        if valid_cand {
            em_step_serial(
                comp,
                &s.inv_eff_lens[..m],
                cfg,
                &zero,
                &s.x_cand[..m],
                &mut s.x_next[..m],
                &mut s.weights[..m],
                None,
            );
            let ((obj_next, next_psi_ok), (obj_x2, x2_psi_ok)) = eval_comp_objective_serial(
                &s.x_next[..m],
                &s.x2[..m],
                comp,
                &s.eff_lens[..m],
                &s.ln_eff_lens,
                &s.zero_w_div,
                cfg,
                &zero,
                &mut s.w_cache[..m],
                &mut s.w_cache_b[..m],
                &mut s.exp_psi_next,
                &mut s.exp_psi_x2,
            );
            if obj_next.is_finite() {
                if obj_x2.is_finite() && obj_next >= obj_x2 - 1e-7 {
                    let diff = max_rel_diff(&s.x[..m], &s.x_next[..m]);
                    std::mem::swap(&mut s.x, &mut s.x_next);
                    if !cfg.use_em && next_psi_ok {
                        std::mem::swap(&mut s.exp_psi_cur, &mut s.exp_psi_next);
                        has_cached_exp_psi = true;
                    } else {
                        has_cached_exp_psi = false;
                    }
                    if diff < cfg.rel_tol {
                        break;
                    }
                    continue;
                }
                let diff = max_rel_diff(&s.x[..m], &s.x2[..m]);
                std::mem::swap(&mut s.x, &mut s.x2);
                if !cfg.use_em && x2_psi_ok {
                    std::mem::swap(&mut s.exp_psi_cur, &mut s.exp_psi_x2);
                    has_cached_exp_psi = true;
                } else {
                    has_cached_exp_psi = false;
                }
                if diff < cfg.rel_tol {
                    break;
                }
                continue;
            }
        }

        let diff = max_rel_diff(&s.x[..m], &s.x2[..m]);
        std::mem::swap(&mut s.x, &mut s.x2);
        has_cached_exp_psi = false;
        if diff < cfg.rel_tol {
            break;
        }
    }

    iters
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn em_step_serial(
    comp: &ComponentGraph,
    inv_eff_lens: &[f64],
    cfg: &VbemConfig,
    zero: &VbZeroCache,
    src: &[f64],
    dst: &mut [f64],
    wbuf: &mut [f64],
    cached_exp_psi: Option<&[f64]>,
) {
    let m = comp.tx_ids.len();
    if cfg.use_em {
        for i in 0..m {
            wbuf[i] = src[i].max(0.0) * inv_eff_lens[i];
        }
    } else if let Some(exp_psi) = cached_exp_psi {
        for i in 0..m {
            wbuf[i] = exp_psi[i] * inv_eff_lens[i];
        }
    } else {
        let vb_prior = cfg.vb_prior;
        let alpha0 = zero.alpha0;
        let zero_ep = zero.ep;
        for i in 0..m {
            let alpha = vb_prior + src[i].max(0.0);
            wbuf[i] = if alpha == alpha0 {
                zero_ep * inv_eff_lens[i]
            } else if alpha > 1e-12 {
                digamma(alpha).exp() * inv_eff_lens[i]
            } else {
                0.0
            };
        }
    }

    dst.copy_from_slice(&comp.uniq_counts);
    let n_ecs = comp.ec_counts.len();
    let n_u = comp.n_unweighted_ecs;
    let w_base = comp.weighted_member_base;
    for e in 0..n_u {
        let members = &comp.ec_members[comp.ec_offsets[e]..comp.ec_offsets[e + 1]];
        let cnt = comp.ec_counts[e];
        let mut denom = 0.0f64;
        for &t in members {
            denom += wbuf[t as usize];
        }
        if denom > 0.0 {
            let scale = cnt / denom;
            for &t in members {
                dst[t as usize] += wbuf[t as usize] * scale;
            }
        } else {
            let share = cnt / (members.len() as f64);
            for &t in members {
                dst[t as usize] += share;
            }
        }
    }
    for e in n_u..n_ecs {
        let start = comp.ec_offsets[e];
        let end = comp.ec_offsets[e + 1];
        let members = &comp.ec_members[start..end];
        let aux = &comp.ec_aux_weights[start - w_base..end - w_base];
        let cnt = comp.ec_counts[e];
        let mut denom = 0.0f64;
        for (&t, &aw) in members.iter().zip(aux.iter()) {
            denom += wbuf[t as usize] * (aw as f64);
        }
        if denom > 0.0 {
            let scale = cnt / denom;
            for (&t, &aw) in members.iter().zip(aux.iter()) {
                dst[t as usize] += (wbuf[t as usize] * (aw as f64)) * scale;
            }
        } else {
            let mut aw_sum = 0.0f64;
            for &aw in aux {
                aw_sum += aw as f64;
            }
            if aw_sum > 0.0 {
                let scale = cnt / aw_sum;
                for (&t, &aw) in members.iter().zip(aux.iter()) {
                    dst[t as usize] += (aw as f64) * scale;
                }
            } else {
                let share = cnt / (members.len() as f64);
                for &t in members {
                    dst[t as usize] += share;
                }
            }
        }
    }
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn eval_comp_objective_serial(
    src_a: &[f64],
    src_b: &[f64],
    comp: &ComponentGraph,
    eff_lens: &[f64],
    ln_eff_lens: &[f64],
    zero_w_div: &[f64],
    cfg: &VbemConfig,
    zero: &VbZeroCache,
    w_cache_a: &mut [f64],
    w_cache_b: &mut [f64],
    exp_psi_a: &mut [f64],
    exp_psi_b: &mut [f64],
) -> ((f64, bool), (f64, bool)) {
    let m = comp.tx_ids.len();
    let n_ecs = comp.ec_counts.len();
    let n_u = comp.n_unweighted_ecs;
    let w_base = comp.weighted_member_base;
    let mut obj_a = 0.0f64;
    let mut obj_b = 0.0f64;
    let mut b_tx_ok = true;

    if cfg.use_em {
        for i in 0..m {
            let el = eff_lens[i];
            let u = comp.uniq_counts[i];
            let xia = src_a[i].max(0.0);
            let wa = xia / el;
            w_cache_a[i] = wa;
            let mut t_a = 0.0f64;
            if u > 0.0 {
                if wa <= 0.0 {
                    return ((f64::NEG_INFINITY, false), (f64::NEG_INFINITY, false));
                }
                t_a = u * wa.ln();
                obj_a += t_a;
            }
            if b_tx_ok {
                let xib = src_b[i].max(0.0);
                if xib == xia {
                    w_cache_b[i] = wa;
                    if u > 0.0 {
                        obj_b += t_a;
                    }
                } else {
                    let wb = xib / el;
                    w_cache_b[i] = wb;
                    if u > 0.0 {
                        if wb <= 0.0 {
                            b_tx_ok = false;
                            obj_b = f64::NEG_INFINITY;
                        } else {
                            obj_b += u * wb.ln();
                        }
                    }
                }
            }
        }
    } else {
        let vb_prior = cfg.vb_prior;
        let alpha0 = zero.alpha0;
        let zero_psi = zero.psi;
        let zero_ep = zero.ep;
        let zero_lg = zero.lg;
        for i in 0..m {
            let u = comp.uniq_counts[i];
            let xia = src_a[i].max(0.0);
            let alpha_a = vb_prior + xia;
            let xib = src_b[i].max(0.0);
            let alpha_b = vb_prior + xib;

            if b_tx_ok && alpha_a == alpha0 && alpha_b == alpha0 {
                let wa = zero_w_div[i];
                obj_a += zero_lg - xia * zero_psi;
                obj_b += zero_lg - xib * zero_psi;
                exp_psi_a[i] = zero_ep;
                exp_psi_b[i] = zero_ep;
                w_cache_a[i] = wa;
                w_cache_b[i] = wa;
                if u > 0.0 {
                    let t2 = u * (zero_psi - ln_eff_lens[i]);
                    obj_a += t2;
                    obj_b += t2;
                }
            } else if alpha_a > 1e-12 {
                let (psi_a, ep_a, lg_a, wa) = if alpha_a == alpha0 {
                    (zero_psi, zero_ep, zero_lg, zero_w_div[i])
                } else {
                    let p = digamma(alpha_a);
                    let ep = p.exp();
                    (p, ep, ln_gamma(alpha_a), ep / eff_lens[i])
                };
                obj_a += lg_a - xia * psi_a;
                exp_psi_a[i] = ep_a;
                w_cache_a[i] = wa;
                let mut t2_a = 0.0f64;
                if u > 0.0 {
                    t2_a = u * (psi_a - ln_eff_lens[i]);
                    obj_a += t2_a;
                }
                if b_tx_ok {
                    if alpha_b == alpha_a {
                        obj_b += lg_a - xib * psi_a;
                        exp_psi_b[i] = ep_a;
                        w_cache_b[i] = wa;
                        if u > 0.0 {
                            obj_b += t2_a;
                        }
                    } else if alpha_b == alpha0 {
                        obj_b += zero_lg - xib * zero_psi;
                        exp_psi_b[i] = zero_ep;
                        w_cache_b[i] = zero_w_div[i];
                        if u > 0.0 {
                            obj_b += u * (zero_psi - ln_eff_lens[i]);
                        }
                    } else if alpha_b > 1e-12 {
                        let psi_b = digamma(alpha_b);
                        obj_b += ln_gamma(alpha_b) - xib * psi_b;
                        let ep_b = psi_b.exp();
                        exp_psi_b[i] = ep_b;
                        w_cache_b[i] = ep_b / eff_lens[i];
                        if u > 0.0 {
                            obj_b += u * (psi_b - ln_eff_lens[i]);
                        }
                    } else if u > 0.0 {
                        b_tx_ok = false;
                        obj_b = f64::NEG_INFINITY;
                    } else {
                        exp_psi_b[i] = 0.0;
                        w_cache_b[i] = 0.0;
                    }
                }
            } else if u > 0.0 {
                return ((f64::NEG_INFINITY, false), (f64::NEG_INFINITY, false));
            } else {
                exp_psi_a[i] = 0.0;
                w_cache_a[i] = 0.0;
                if b_tx_ok {
                    if alpha_b == alpha0 {
                        obj_b += zero_lg - xib * zero_psi;
                        exp_psi_b[i] = zero_ep;
                        w_cache_b[i] = zero_w_div[i];
                    } else if alpha_b > 1e-12 {
                        let psi_b = digamma(alpha_b);
                        obj_b += ln_gamma(alpha_b) - xib * psi_b;
                        let ep_b = psi_b.exp();
                        exp_psi_b[i] = ep_b;
                        w_cache_b[i] = ep_b / eff_lens[i];
                    } else {
                        exp_psi_b[i] = 0.0;
                        w_cache_b[i] = 0.0;
                    }
                }
            }
        }
    }

    let a_psi_ok = !cfg.use_em;
    let b_psi_ok = !cfg.use_em && b_tx_ok;
    let mut b_ec_ok = b_tx_ok;

    for e in 0..n_u {
        let cnt = comp.ec_counts[e];
        let members = &comp.ec_members[comp.ec_offsets[e]..comp.ec_offsets[e + 1]];
        if b_ec_ok {
            let mut sa = 0.0f64;
            let mut sb = 0.0f64;
            for &t in members {
                let ti = t as usize;
                sa += w_cache_a[ti];
                sb += w_cache_b[ti];
            }
            if sa <= 0.0 {
                return ((f64::NEG_INFINITY, a_psi_ok), (f64::NEG_INFINITY, false));
            }
            let ta = cnt * sa.ln();
            obj_a += ta;
            if sb == sa {
                obj_b += ta;
            } else if sb <= 0.0 {
                b_ec_ok = false;
                obj_b = f64::NEG_INFINITY;
            } else {
                obj_b += cnt * sb.ln();
            }
        } else {
            let mut sa = 0.0f64;
            for &t in members {
                sa += w_cache_a[t as usize];
            }
            if sa <= 0.0 {
                return ((f64::NEG_INFINITY, a_psi_ok), (f64::NEG_INFINITY, false));
            }
            obj_a += cnt * sa.ln();
        }
    }
    for e in n_u..n_ecs {
        let cnt = comp.ec_counts[e];
        let start = comp.ec_offsets[e];
        let end = comp.ec_offsets[e + 1];
        let members = &comp.ec_members[start..end];
        let aux = &comp.ec_aux_weights[start - w_base..end - w_base];
        if b_ec_ok {
            let mut sa = 0.0f64;
            let mut sb = 0.0f64;
            for (&t, &aw) in members.iter().zip(aux.iter()) {
                let ti = t as usize;
                let aw_f = aw as f64;
                sa += w_cache_a[ti] * aw_f;
                sb += w_cache_b[ti] * aw_f;
            }
            if sa <= 0.0 {
                return ((f64::NEG_INFINITY, a_psi_ok), (f64::NEG_INFINITY, false));
            }
            let ta = cnt * sa.ln();
            obj_a += ta;
            if sb == sa {
                obj_b += ta;
            } else if sb <= 0.0 {
                b_ec_ok = false;
                obj_b = f64::NEG_INFINITY;
            } else {
                obj_b += cnt * sb.ln();
            }
        } else {
            let mut sa = 0.0f64;
            for (&t, &aw) in members.iter().zip(aux.iter()) {
                sa += w_cache_a[t as usize] * (aw as f64);
            }
            if sa <= 0.0 {
                return ((f64::NEG_INFINITY, a_psi_ok), (f64::NEG_INFINITY, false));
            }
            obj_a += cnt * sa.ln();
        }
    }

    ((obj_a, a_psi_ok), (obj_b, b_psi_ok))
}

/// Process-wide lock ensuring at most one large component claims persistent rayon workers at a time
/// (prevents deadlock if multiple OS threads invoke `solve_cc_vbem` concurrently on the shared rayon pool).
static PERSISTENT_SOLVER_LOCK: Mutex<()> = Mutex::new(());

/// Cache-line padding wrapper (128 bytes to cover both Apple Silicon 128 B and x86_64/ARM64 64 B
/// cache lines) preventing false sharing between hot atomic cursors and barrier counters.
#[repr(align(128))]
struct CachePadded<T>(T);

/// Lightweight generation-based spin barrier with a `yield_now()` tier before `sleep(20us)`
/// fallback for oversubscribed systems and panic-abort wakeups so remaining workers never
/// deadlock if one panics.
struct SpinBarrier {
    n: usize,
    arrived: CachePadded<AtomicUsize>,
    gen: CachePadded<AtomicUsize>,
    aborted: CachePadded<AtomicBool>,
}

impl SpinBarrier {
    fn new(n: usize) -> Self {
        Self {
            n,
            arrived: CachePadded(AtomicUsize::new(0)),
            gen: CachePadded(AtomicUsize::new(0)),
            aborted: CachePadded(AtomicBool::new(false)),
        }
    }

    #[inline]
    fn abort(&self) {
        self.aborted.0.store(true, Ordering::Release);
        self.gen.0.fetch_add(1, Ordering::Release);
    }

    /// Wait for all workers. Returns `false` if the barrier was aborted (panic unwind).
    #[inline]
    fn wait(&self) -> bool {
        if self.aborted.0.load(Ordering::Acquire) {
            return false;
        }
        if self.n <= 1 {
            return true;
        }
        let g = self.gen.0.load(Ordering::Acquire);
        if self.arrived.0.fetch_add(1, Ordering::AcqRel) + 1 == self.n {
            self.arrived.0.store(0, Ordering::Relaxed);
            self.gen.0.store(g.wrapping_add(1), Ordering::Release);
        } else {
            let mut spins = 0u32;
            while self.gen.0.load(Ordering::Acquire) == g {
                if self.aborted.0.load(Ordering::Acquire) {
                    return false;
                }
                if spins < 4096 {
                    std::hint::spin_loop();
                    spins += 1;
                } else if spins < 4096 + 128 {
                    std::thread::yield_now();
                    spins += 1;
                } else {
                    std::thread::sleep(std::time::Duration::from_micros(20));
                }
            }
        }
        !self.aborted.0.load(Ordering::Acquire)
    }

    /// Wait for all workers, with the last arriving worker resetting `next_cursor` to 0
    /// before releasing the barrier (happens-before guaranteed by Release/Acquire).
    /// Returns `false` without resetting `next_cursor` if the barrier was aborted.
    #[inline]
    fn wait_reset(&self, next_cursor: &AtomicUsize) -> bool {
        if self.aborted.0.load(Ordering::Acquire) {
            return false;
        }
        if self.n <= 1 {
            next_cursor.store(0, Ordering::Relaxed);
            return true;
        }
        let g = self.gen.0.load(Ordering::Acquire);
        if self.arrived.0.fetch_add(1, Ordering::AcqRel) + 1 == self.n {
            next_cursor.store(0, Ordering::Relaxed);
            self.arrived.0.store(0, Ordering::Relaxed);
            self.gen.0.store(g.wrapping_add(1), Ordering::Release);
        } else {
            let mut spins = 0u32;
            while self.gen.0.load(Ordering::Acquire) == g {
                if self.aborted.0.load(Ordering::Acquire) {
                    return false;
                }
                if spins < 4096 {
                    std::hint::spin_loop();
                    spins += 1;
                } else if spins < 4096 + 128 {
                    std::thread::yield_now();
                    spins += 1;
                } else {
                    std::thread::sleep(std::time::Duration::from_micros(20));
                }
            }
        }
        !self.aborted.0.load(Ordering::Acquire)
    }
}

struct BarrierAbortGuard<'a>(&'a SpinBarrier);

impl Drop for BarrierAbortGuard<'_> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.0.abort();
        }
    }
}

#[inline]
fn load_f64(a: &[AtomicU64], i: usize) -> f64 {
    f64::from_bits(a[i].load(Ordering::Relaxed))
}

#[inline]
fn store_f64(a: &[AtomicU64], i: usize, v: f64) {
    a[i].store(v.to_bits(), Ordering::Relaxed);
}

#[inline]
fn new_atomic_f64_vec(len: usize) -> Vec<AtomicU64> {
    (0..len).map(|_| AtomicU64::new(0)).collect()
}

const MAX_PAR_CHUNK: usize = 256;

fn ec_scale_zero_denom_unweighted(cnt: f64, len: usize) -> f64 {
    -(cnt / (len as f64))
}

fn ec_scale_zero_denom_weighted(cnt: f64, aux: &[f32]) -> f64 {
    let mut aw_sum = 0.0f64;
    for &aw in aux {
        aw_sum += aw as f64;
    }
    if aw_sum > 0.0 {
        -(cnt / aw_sum)
    } else {
        -(cnt / (aux.len() as f64))
    }
}

/// Degree-sorted 4-lane Sliced ELLPACK (SELL-4) storage for unweighted CSR/CSC SpMV.
/// Items are sorted descending by degree so >98% of 4-item groups share identical length,
/// packing 4 independent edge streams into a single contiguous `[u32; 4]` stream while
/// preserving strict ascending `0..len` summation order per item (100% bit-identical).
struct Sell4U {
    ids: Vec<[u32; 4]>,
    offs: Vec<usize>,
    packed: Vec<[u32; 4]>,
    tail_offs: Vec<u32>,
    tail_lane_id: Vec<u8>,
    tail_slice: Vec<(usize, usize)>,
    rem_ids: Vec<u32>,
}

/// Degree-sorted 4-lane Sliced ELLPACK (SELL-4) storage for weighted CSR/CSC SpMV.
struct Sell4W {
    ids: Vec<[u32; 4]>,
    offs: Vec<usize>,
    packed_idx: Vec<[u32; 4]>,
    packed_aw: Vec<[f32; 4]>,
    tail_offs: Vec<u32>,
    tail_lane_id: Vec<u8>,
    tail_slice: Vec<(usize, usize, usize)>, // (idx_start, aux_start, len)
    rem_ids: Vec<u32>,
}

fn build_sell4_u(items: &mut [(u32, usize, usize)], src: &[u32]) -> Sell4U {
    items.sort_unstable_by_key(|a| std::cmp::Reverse(a.2 - a.1));
    let n_grp = items.len() / 4;
    let mut ids = Vec::with_capacity(n_grp);
    let mut offs = Vec::with_capacity(n_grp + 1);
    let mut packed = Vec::with_capacity(src.len() / 4 + 16);
    let mut tail_offs = Vec::with_capacity(n_grp + 1);
    let mut tail_lane_id = Vec::new();
    let mut tail_slice = Vec::new();
    offs.push(0);
    tail_offs.push(0);
    for g in 0..n_grp {
        let a = items[g * 4];
        let b = items[g * 4 + 1];
        let c = items[g * 4 + 2];
        let d = items[g * 4 + 3];
        let mn = d.2 - d.1;
        ids.push([a.0, b.0, c.0, d.0]);
        let s0 = &src[a.1..a.1 + mn];
        let s1 = &src[b.1..b.1 + mn];
        let s2 = &src[c.1..c.1 + mn];
        let s3 = &src[d.1..d.1 + mn];
        for k in 0..mn {
            packed.push([s0[k], s1[k], s2[k], s3[k]]);
        }
        offs.push(packed.len());
        for (lane, &(_, st, en)) in [a, b, c, d].iter().enumerate() {
            let rem_st = st + mn;
            if rem_st < en {
                tail_lane_id.push(lane as u8);
                tail_slice.push((rem_st, en));
            }
        }
        tail_offs.push(tail_lane_id.len() as u32);
    }
    let rem_ids = items[n_grp * 4..].iter().map(|x| x.0).collect();
    Sell4U {
        ids,
        offs,
        packed,
        tail_offs,
        tail_lane_id,
        tail_slice,
        rem_ids,
    }
}

fn build_sell4_w(items: &mut [(u32, usize, usize, usize)], src_idx: &[u32], src_aw: &[f32]) -> Sell4W {
    items.sort_unstable_by_key(|a| std::cmp::Reverse(a.3));
    let n_grp = items.len() / 4;
    let mut ids = Vec::with_capacity(n_grp);
    let mut offs = Vec::with_capacity(n_grp + 1);
    let mut packed_idx = Vec::with_capacity(src_aw.len() / 4 + 16);
    let mut packed_aw = Vec::with_capacity(src_aw.len() / 4 + 16);
    let mut tail_offs = Vec::with_capacity(n_grp + 1);
    let mut tail_lane_id = Vec::new();
    let mut tail_slice = Vec::new();
    offs.push(0);
    tail_offs.push(0);
    for g in 0..n_grp {
        let a = items[g * 4];
        let b = items[g * 4 + 1];
        let c = items[g * 4 + 2];
        let d = items[g * 4 + 3];
        let mn = d.3;
        ids.push([a.0, b.0, c.0, d.0]);
        let i0 = &src_idx[a.1..a.1 + mn];
        let i1 = &src_idx[b.1..b.1 + mn];
        let i2 = &src_idx[c.1..c.1 + mn];
        let i3 = &src_idx[d.1..d.1 + mn];
        let w0 = &src_aw[a.2..a.2 + mn];
        let w1 = &src_aw[b.2..b.2 + mn];
        let w2 = &src_aw[c.2..c.2 + mn];
        let w3 = &src_aw[d.2..d.2 + mn];
        for k in 0..mn {
            packed_idx.push([i0[k], i1[k], i2[k], i3[k]]);
            packed_aw.push([w0[k], w1[k], w2[k], w3[k]]);
        }
        offs.push(packed_idx.len());
        for (lane, &(_, ist, ast, len)) in [a, b, c, d].iter().enumerate() {
            if mn < len {
                tail_lane_id.push(lane as u8);
                tail_slice.push((ist + mn, ast + mn, len - mn));
            }
        }
        tail_offs.push(tail_lane_id.len() as u32);
    }
    let rem_ids = items[n_grp * 4..].iter().map(|x| x.0).collect();
    Sell4W {
        ids,
        offs,
        packed_idx,
        packed_aw,
        tail_offs,
        tail_lane_id,
        tail_slice,
        rem_ids,
    }
}

#[allow(clippy::too_many_arguments)]
fn run_phase_a_sell4_u(
    wid: usize,
    grp_chunk: usize,
    su: &Sell4U,
    ec_cursor: &AtomicUsize,
    ec_offsets: &[usize],
    ec_members: &[u32],
    ec_counts: &[f64],
    wbuf: &[AtomicU64],
    ec_scale: &[AtomicU64],
) -> bool {
    if wbuf.is_empty() {
        return false;
    }
    let tx_mask = wbuf.len() - 1;
    let nu = su.ids.len();
    let mut local_neg = false;
    loop {
        let start = ec_cursor.fetch_add(grp_chunk, Ordering::Relaxed);
        if start >= nu {
            break;
        }
        let end = (start + grp_chunk).min(nu);
        for g in start..end {
            let ids = su.ids[g];
            let mut a0 = 0.0f64;
            let mut a1 = 0.0f64;
            let mut a2 = 0.0f64;
            let mut a3 = 0.0f64;
            for &[t0, t1, t2, t3] in &su.packed[su.offs[g]..su.offs[g + 1]] {
                a0 += f64::from_bits(wbuf[(t0 as usize) & tx_mask].load(Ordering::Relaxed));
                a1 += f64::from_bits(wbuf[(t1 as usize) & tx_mask].load(Ordering::Relaxed));
                a2 += f64::from_bits(wbuf[(t2 as usize) & tx_mask].load(Ordering::Relaxed));
                a3 += f64::from_bits(wbuf[(t3 as usize) & tx_mask].load(Ordering::Relaxed));
            }
            let ts = su.tail_offs[g] as usize;
            let te = su.tail_offs[g + 1] as usize;
            let mut accs = [a0, a1, a2, a3];
            if ts < te {
                for ti in ts..te {
                    let lane = su.tail_lane_id[ti] as usize;
                    let (st, en) = su.tail_slice[ti];
                    for &t in &ec_members[st..en] {
                        accs[lane] +=
                            f64::from_bits(wbuf[(t as usize) & tx_mask].load(Ordering::Relaxed));
                    }
                }
            }
            for lane in 0..4 {
                let e = ids[lane] as usize;
                let cnt = ec_counts[e];
                let d = accs[lane];
                let sc = if d > 0.0 {
                    cnt / d
                } else {
                    local_neg = true;
                    ec_scale_zero_denom_unweighted(cnt, ec_offsets[e + 1] - ec_offsets[e])
                };
                ec_scale[e].store(sc.to_bits(), Ordering::Relaxed);
            }
        }
    }
    if wid == 0 {
        for &eid in &su.rem_ids {
            let e = eid as usize;
            let members = &ec_members[ec_offsets[e]..ec_offsets[e + 1]];
            let mut denom = 0.0f64;
            for &t in members {
                denom += f64::from_bits(wbuf[(t as usize) & tx_mask].load(Ordering::Relaxed));
            }
            let cnt = ec_counts[e];
            let sc = if denom > 0.0 {
                cnt / denom
            } else {
                local_neg = true;
                ec_scale_zero_denom_unweighted(cnt, members.len())
            };
            ec_scale[e].store(sc.to_bits(), Ordering::Relaxed);
        }
    }
    local_neg
}

#[allow(clippy::too_many_arguments)]
fn run_phase_a_sell4_w(
    wid: usize,
    grp_chunk: usize,
    sw: &Sell4W,
    ec_w_cursor: &AtomicUsize,
    w_base: usize,
    ec_offsets: &[usize],
    ec_members: &[u32],
    ec_aux_weights: &[f32],
    ec_counts: &[f64],
    wbuf: &[AtomicU64],
    ec_scale: &[AtomicU64],
) -> bool {
    if wbuf.is_empty() {
        return false;
    }
    let tx_mask = wbuf.len() - 1;
    let w_members = &ec_members[w_base..];
    let nw = sw.ids.len();
    let mut local_neg = false;
    loop {
        let start = ec_w_cursor.fetch_add(grp_chunk, Ordering::Relaxed);
        if start >= nw {
            break;
        }
        let end = (start + grp_chunk).min(nw);
        for g in start..end {
            let ids = sw.ids[g];
            let mut a0 = 0.0f64;
            let mut a1 = 0.0f64;
            let mut a2 = 0.0f64;
            let mut a3 = 0.0f64;
            let po = sw.offs[g];
            let pe = sw.offs[g + 1];
            for (&[t0, t1, t2, t3], &[w0, w1, w2, w3]) in
                sw.packed_idx[po..pe].iter().zip(&sw.packed_aw[po..pe])
            {
                a0 += f64::from_bits(wbuf[(t0 as usize) & tx_mask].load(Ordering::Relaxed))
                    * (w0 as f64);
                a1 += f64::from_bits(wbuf[(t1 as usize) & tx_mask].load(Ordering::Relaxed))
                    * (w1 as f64);
                a2 += f64::from_bits(wbuf[(t2 as usize) & tx_mask].load(Ordering::Relaxed))
                    * (w2 as f64);
                a3 += f64::from_bits(wbuf[(t3 as usize) & tx_mask].load(Ordering::Relaxed))
                    * (w3 as f64);
            }
            let ts = sw.tail_offs[g] as usize;
            let te = sw.tail_offs[g + 1] as usize;
            let mut accs = [a0, a1, a2, a3];
            if ts < te {
                for ti in ts..te {
                    let lane = sw.tail_lane_id[ti] as usize;
                    let (ist, ast, len) = sw.tail_slice[ti];
                    for (&t, &aw) in w_members[ist..ist + len]
                        .iter()
                        .zip(&ec_aux_weights[ast..ast + len])
                    {
                        accs[lane] +=
                            f64::from_bits(wbuf[(t as usize) & tx_mask].load(Ordering::Relaxed))
                                * (aw as f64);
                    }
                }
            }
            for lane in 0..4 {
                let e = ids[lane] as usize;
                let cnt = ec_counts[e];
                let d = accs[lane];
                let sc = if d > 0.0 {
                    cnt / d
                } else {
                    local_neg = true;
                    let es = ec_offsets[e] - w_base;
                    let ee = ec_offsets[e + 1] - w_base;
                    ec_scale_zero_denom_weighted(cnt, &ec_aux_weights[es..ee])
                };
                ec_scale[e].store(sc.to_bits(), Ordering::Relaxed);
            }
        }
    }
    if wid == 0 {
        for &eid in &sw.rem_ids {
            let e = eid as usize;
            let es = ec_offsets[e] - w_base;
            let ee = ec_offsets[e + 1] - w_base;
            let mut denom = 0.0f64;
            for (&t, &aw) in w_members[es..ee].iter().zip(&ec_aux_weights[es..ee]) {
                denom += f64::from_bits(wbuf[(t as usize) & tx_mask].load(Ordering::Relaxed))
                    * (aw as f64);
            }
            let cnt = ec_counts[e];
            let sc = if denom > 0.0 {
                cnt / denom
            } else {
                local_neg = true;
                ec_scale_zero_denom_weighted(cnt, &ec_aux_weights[es..ee])
            };
            ec_scale[e].store(sc.to_bits(), Ordering::Relaxed);
        }
    }
    local_neg
}

#[allow(clippy::too_many_arguments)]
fn run_csc_pos_sell4_u(
    wid: usize,
    grp_chunk: usize,
    su: &Sell4U,
    tx_no_u: &[u32],
    tx_cursor: &AtomicUsize,
    tx_no_u_cursor: &AtomicUsize,
    wbuf: &[AtomicU64],
    uniq_counts: &[f64],
    tx_ecs: &[u32],
    tx_ec_offsets: &[usize],
    tx_ec_unweighted_end: &[usize],
    ec_scale: &[AtomicU64],
    dst: &[AtomicU64],
) {
    if ec_scale.is_empty() {
        return;
    }
    let ec_mask = ec_scale.len() - 1;
    let nu = su.ids.len();
    loop {
        let start = tx_cursor.fetch_add(grp_chunk, Ordering::Relaxed);
        if start >= nu {
            break;
        }
        let end = (start + grp_chunk).min(nu);
        for g in start..end {
            let ids = su.ids[g];
            let t0 = ids[0] as usize;
            let t1 = ids[1] as usize;
            let t2 = ids[2] as usize;
            let t3 = ids[3] as usize;
            let wt0 = f64::from_bits(wbuf[t0].load(Ordering::Relaxed));
            let wt1 = f64::from_bits(wbuf[t1].load(Ordering::Relaxed));
            let wt2 = f64::from_bits(wbuf[t2].load(Ordering::Relaxed));
            let wt3 = f64::from_bits(wbuf[t3].load(Ordering::Relaxed));
            let mut a0 = uniq_counts[t0];
            let mut a1 = uniq_counts[t1];
            let mut a2 = uniq_counts[t2];
            let mut a3 = uniq_counts[t3];
            for &[e0, e1, e2, e3] in &su.packed[su.offs[g]..su.offs[g + 1]] {
                a0 += wt0
                    * f64::from_bits(ec_scale[(e0 as usize) & ec_mask].load(Ordering::Relaxed));
                a1 += wt1
                    * f64::from_bits(ec_scale[(e1 as usize) & ec_mask].load(Ordering::Relaxed));
                a2 += wt2
                    * f64::from_bits(ec_scale[(e2 as usize) & ec_mask].load(Ordering::Relaxed));
                a3 += wt3
                    * f64::from_bits(ec_scale[(e3 as usize) & ec_mask].load(Ordering::Relaxed));
            }
            let ts = su.tail_offs[g] as usize;
            let te = su.tail_offs[g + 1] as usize;
            if ts < te {
                let wts = [wt0, wt1, wt2, wt3];
                let mut accs = [a0, a1, a2, a3];
                for ti in ts..te {
                    let lane = su.tail_lane_id[ti] as usize;
                    let (st, en) = su.tail_slice[ti];
                    for &e in &tx_ecs[st..en] {
                        accs[lane] += wts[lane]
                            * f64::from_bits(
                                ec_scale[(e as usize) & ec_mask].load(Ordering::Relaxed),
                            );
                    }
                }
                a0 = accs[0];
                a1 = accs[1];
                a2 = accs[2];
                a3 = accs[3];
            }
            dst[t0].store(a0.to_bits(), Ordering::Relaxed);
            dst[t1].store(a1.to_bits(), Ordering::Relaxed);
            dst[t2].store(a2.to_bits(), Ordering::Relaxed);
            dst[t3].store(a3.to_bits(), Ordering::Relaxed);
        }
    }
    let n_no_u = tx_no_u.len();
    if n_no_u > 0 {
        loop {
            let start = tx_no_u_cursor.fetch_add(256, Ordering::Relaxed);
            if start >= n_no_u {
                break;
            }
            let end = (start + 256).min(n_no_u);
            for &tid in &tx_no_u[start..end] {
                let t = tid as usize;
                dst[t].store(uniq_counts[t].to_bits(), Ordering::Relaxed);
            }
        }
    }
    if wid == 0 {
        for &tid in &su.rem_ids {
            let t = tid as usize;
            let wt = f64::from_bits(wbuf[t].load(Ordering::Relaxed));
            let mut acc = uniq_counts[t];
            for &e in &tx_ecs[tx_ec_offsets[t]..tx_ec_unweighted_end[t]] {
                acc += wt * f64::from_bits(ec_scale[(e as usize) & ec_mask].load(Ordering::Relaxed));
            }
            dst[t].store(acc.to_bits(), Ordering::Relaxed);
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn run_csc_pos_sell4_w(
    wid: usize,
    grp_chunk: usize,
    sw: &Sell4W,
    tx_w_cursor: &AtomicUsize,
    wbuf: &[AtomicU64],
    tx_ecs: &[u32],
    tx_ec_offsets: &[usize],
    tx_ec_unweighted_end: &[usize],
    tx_ec_aux_weights: &[f32],
    tx_w_offsets: &[usize],
    ec_scale: &[AtomicU64],
    dst: &[AtomicU64],
) {
    if ec_scale.is_empty() {
        return;
    }
    let ec_mask = ec_scale.len() - 1;
    let nw = sw.ids.len();
    loop {
        let start = tx_w_cursor.fetch_add(grp_chunk, Ordering::Relaxed);
        if start >= nw {
            break;
        }
        let end = (start + grp_chunk).min(nw);
        for g in start..end {
            let ids = sw.ids[g];
            let t0 = ids[0] as usize;
            let t1 = ids[1] as usize;
            let t2 = ids[2] as usize;
            let t3 = ids[3] as usize;
            let wt0 = f64::from_bits(wbuf[t0].load(Ordering::Relaxed));
            let wt1 = f64::from_bits(wbuf[t1].load(Ordering::Relaxed));
            let wt2 = f64::from_bits(wbuf[t2].load(Ordering::Relaxed));
            let wt3 = f64::from_bits(wbuf[t3].load(Ordering::Relaxed));
            let mut a0 = f64::from_bits(dst[t0].load(Ordering::Relaxed));
            let mut a1 = f64::from_bits(dst[t1].load(Ordering::Relaxed));
            let mut a2 = f64::from_bits(dst[t2].load(Ordering::Relaxed));
            let mut a3 = f64::from_bits(dst[t3].load(Ordering::Relaxed));
            let po = sw.offs[g];
            let pe = sw.offs[g + 1];
            for (&[e0, e1, e2, e3], &[w0, w1, w2, w3]) in
                sw.packed_idx[po..pe].iter().zip(&sw.packed_aw[po..pe])
            {
                a0 += (wt0 * (w0 as f64))
                    * f64::from_bits(ec_scale[(e0 as usize) & ec_mask].load(Ordering::Relaxed));
                a1 += (wt1 * (w1 as f64))
                    * f64::from_bits(ec_scale[(e1 as usize) & ec_mask].load(Ordering::Relaxed));
                a2 += (wt2 * (w2 as f64))
                    * f64::from_bits(ec_scale[(e2 as usize) & ec_mask].load(Ordering::Relaxed));
                a3 += (wt3 * (w3 as f64))
                    * f64::from_bits(ec_scale[(e3 as usize) & ec_mask].load(Ordering::Relaxed));
            }
            let ts = sw.tail_offs[g] as usize;
            let te = sw.tail_offs[g + 1] as usize;
            if ts < te {
                let wts = [wt0, wt1, wt2, wt3];
                let mut accs = [a0, a1, a2, a3];
                for ti in ts..te {
                    let lane = sw.tail_lane_id[ti] as usize;
                    let (ist, ast, len) = sw.tail_slice[ti];
                    for (&e, &aw) in tx_ecs[ist..ist + len]
                        .iter()
                        .zip(&tx_ec_aux_weights[ast..ast + len])
                    {
                        accs[lane] += (wts[lane] * (aw as f64))
                            * f64::from_bits(
                                ec_scale[(e as usize) & ec_mask].load(Ordering::Relaxed),
                            );
                    }
                }
                a0 = accs[0];
                a1 = accs[1];
                a2 = accs[2];
                a3 = accs[3];
            }
            dst[t0].store(a0.to_bits(), Ordering::Relaxed);
            dst[t1].store(a1.to_bits(), Ordering::Relaxed);
            dst[t2].store(a2.to_bits(), Ordering::Relaxed);
            dst[t3].store(a3.to_bits(), Ordering::Relaxed);
        }
    }
    if wid == 0 {
        for &tid in &sw.rem_ids {
            let t = tid as usize;
            let wt = f64::from_bits(wbuf[t].load(Ordering::Relaxed));
            let mut acc = f64::from_bits(dst[t].load(Ordering::Relaxed));
            let ws = tx_w_offsets[t];
            let we = tx_w_offsets[t + 1];
            for (&e, &aw) in tx_ecs[tx_ec_unweighted_end[t]..tx_ec_offsets[t + 1]]
                .iter()
                .zip(&tx_ec_aux_weights[ws..we])
            {
                acc += (wt * (aw as f64))
                    * f64::from_bits(ec_scale[(e as usize) & ec_mask].load(Ordering::Relaxed));
            }
            dst[t].store(acc.to_bits(), Ordering::Relaxed);
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn run_ecobj_sell4_u(
    wid: usize,
    grp_chunk: usize,
    su: &Sell4U,
    ec_cursor: &AtomicUsize,
    ec_offsets: &[usize],
    ec_members: &[u32],
    ec_counts: &[f64],
    w_cache_ab: &[[AtomicU64; 2]],
    ec_term_a: &[AtomicU64],
    ec_term_b: &[AtomicU64],
) -> (bool, bool) {
    if w_cache_ab.is_empty() {
        return (false, false);
    }
    let wab_mask = w_cache_ab.len() - 1;
    let nu = su.ids.len();
    let mut loc_na = false;
    let mut loc_nb = false;
    loop {
        let start = ec_cursor.fetch_add(grp_chunk, Ordering::Relaxed);
        if start >= nu {
            break;
        }
        let end = (start + grp_chunk).min(nu);
        for g in start..end {
            let ids = su.ids[g];
            let mut sa0 = 0.0f64;
            let mut sb0 = 0.0f64;
            let mut sa1 = 0.0f64;
            let mut sb1 = 0.0f64;
            let mut sa2 = 0.0f64;
            let mut sb2 = 0.0f64;
            let mut sa3 = 0.0f64;
            let mut sb3 = 0.0f64;
            for &[t0, t1, t2, t3] in &su.packed[su.offs[g]..su.offs[g + 1]] {
                let p0 = &w_cache_ab[(t0 as usize) & wab_mask];
                let p1 = &w_cache_ab[(t1 as usize) & wab_mask];
                let p2 = &w_cache_ab[(t2 as usize) & wab_mask];
                let p3 = &w_cache_ab[(t3 as usize) & wab_mask];
                sa0 += f64::from_bits(p0[0].load(Ordering::Relaxed));
                sb0 += f64::from_bits(p0[1].load(Ordering::Relaxed));
                sa1 += f64::from_bits(p1[0].load(Ordering::Relaxed));
                sb1 += f64::from_bits(p1[1].load(Ordering::Relaxed));
                sa2 += f64::from_bits(p2[0].load(Ordering::Relaxed));
                sb2 += f64::from_bits(p2[1].load(Ordering::Relaxed));
                sa3 += f64::from_bits(p3[0].load(Ordering::Relaxed));
                sb3 += f64::from_bits(p3[1].load(Ordering::Relaxed));
            }
            let ts = su.tail_offs[g] as usize;
            let te = su.tail_offs[g + 1] as usize;
            let mut sas = [sa0, sa1, sa2, sa3];
            let mut sbs = [sb0, sb1, sb2, sb3];
            if ts < te {
                for ti in ts..te {
                    let lane = su.tail_lane_id[ti] as usize;
                    let (st, en) = su.tail_slice[ti];
                    for &t in &ec_members[st..en] {
                        let pair = &w_cache_ab[(t as usize) & wab_mask];
                        sas[lane] += f64::from_bits(pair[0].load(Ordering::Relaxed));
                        sbs[lane] += f64::from_bits(pair[1].load(Ordering::Relaxed));
                    }
                }
            }
            for lane in 0..4 {
                let e = ids[lane] as usize;
                let cnt = ec_counts[e];
                let sa = sas[lane];
                let sb = sbs[lane];
                let ta = if sa <= 0.0 {
                    loc_na = true;
                    f64::NEG_INFINITY
                } else {
                    cnt * sa.ln()
                };
                ec_term_a[e].store(ta.to_bits(), Ordering::Relaxed);
                let tb = if sb == sa {
                    if sa <= 0.0 {
                        loc_nb = true;
                    }
                    ta
                } else if sb <= 0.0 {
                    loc_nb = true;
                    f64::NEG_INFINITY
                } else {
                    cnt * sb.ln()
                };
                ec_term_b[e].store(tb.to_bits(), Ordering::Relaxed);
            }
        }
    }
    if wid == 0 {
        for &eid in &su.rem_ids {
            let e = eid as usize;
            let mut sa = 0.0f64;
            let mut sb = 0.0f64;
            for &t in &ec_members[ec_offsets[e]..ec_offsets[e + 1]] {
                let pair = &w_cache_ab[(t as usize) & wab_mask];
                sa += f64::from_bits(pair[0].load(Ordering::Relaxed));
                sb += f64::from_bits(pair[1].load(Ordering::Relaxed));
            }
            let cnt = ec_counts[e];
            let ta = if sa <= 0.0 {
                loc_na = true;
                f64::NEG_INFINITY
            } else {
                cnt * sa.ln()
            };
            ec_term_a[e].store(ta.to_bits(), Ordering::Relaxed);
            let tb = if sb == sa {
                if sa <= 0.0 {
                    loc_nb = true;
                }
                ta
            } else if sb <= 0.0 {
                loc_nb = true;
                f64::NEG_INFINITY
            } else {
                cnt * sb.ln()
            };
            ec_term_b[e].store(tb.to_bits(), Ordering::Relaxed);
        }
    }
    (loc_na, loc_nb)
}

#[allow(clippy::too_many_arguments)]
fn run_ecobj_sell4_w(
    wid: usize,
    grp_chunk: usize,
    sw: &Sell4W,
    ec_w_cursor: &AtomicUsize,
    w_base: usize,
    ec_offsets: &[usize],
    ec_members: &[u32],
    ec_aux_weights: &[f32],
    ec_counts: &[f64],
    w_cache_ab: &[[AtomicU64; 2]],
    ec_term_a: &[AtomicU64],
    ec_term_b: &[AtomicU64],
) -> (bool, bool) {
    if w_cache_ab.is_empty() {
        return (false, false);
    }
    let wab_mask = w_cache_ab.len() - 1;
    let w_members = &ec_members[w_base..];
    let nw = sw.ids.len();
    let mut loc_na = false;
    let mut loc_nb = false;
    loop {
        let start = ec_w_cursor.fetch_add(grp_chunk, Ordering::Relaxed);
        if start >= nw {
            break;
        }
        let end = (start + grp_chunk).min(nw);
        for g in start..end {
            let ids = sw.ids[g];
            let mut sa0 = 0.0f64;
            let mut sb0 = 0.0f64;
            let mut sa1 = 0.0f64;
            let mut sb1 = 0.0f64;
            let mut sa2 = 0.0f64;
            let mut sb2 = 0.0f64;
            let mut sa3 = 0.0f64;
            let mut sb3 = 0.0f64;
            let po = sw.offs[g];
            let pe = sw.offs[g + 1];
            for (&[t0, t1, t2, t3], &[w0, w1, w2, w3]) in
                sw.packed_idx[po..pe].iter().zip(&sw.packed_aw[po..pe])
            {
                let p0 = &w_cache_ab[(t0 as usize) & wab_mask];
                let p1 = &w_cache_ab[(t1 as usize) & wab_mask];
                let p2 = &w_cache_ab[(t2 as usize) & wab_mask];
                let p3 = &w_cache_ab[(t3 as usize) & wab_mask];
                let f0 = w0 as f64;
                let f1 = w1 as f64;
                let f2 = w2 as f64;
                let f3 = w3 as f64;
                sa0 += f64::from_bits(p0[0].load(Ordering::Relaxed)) * f0;
                sb0 += f64::from_bits(p0[1].load(Ordering::Relaxed)) * f0;
                sa1 += f64::from_bits(p1[0].load(Ordering::Relaxed)) * f1;
                sb1 += f64::from_bits(p1[1].load(Ordering::Relaxed)) * f1;
                sa2 += f64::from_bits(p2[0].load(Ordering::Relaxed)) * f2;
                sb2 += f64::from_bits(p2[1].load(Ordering::Relaxed)) * f2;
                sa3 += f64::from_bits(p3[0].load(Ordering::Relaxed)) * f3;
                sb3 += f64::from_bits(p3[1].load(Ordering::Relaxed)) * f3;
            }
            let ts = sw.tail_offs[g] as usize;
            let te = sw.tail_offs[g + 1] as usize;
            let mut sas = [sa0, sa1, sa2, sa3];
            let mut sbs = [sb0, sb1, sb2, sb3];
            if ts < te {
                for ti in ts..te {
                    let lane = sw.tail_lane_id[ti] as usize;
                    let (ist, ast, len) = sw.tail_slice[ti];
                    for (&t, &aw) in w_members[ist..ist + len]
                        .iter()
                        .zip(&ec_aux_weights[ast..ast + len])
                    {
                        let pair = &w_cache_ab[(t as usize) & wab_mask];
                        let aw_f = aw as f64;
                        sas[lane] += f64::from_bits(pair[0].load(Ordering::Relaxed)) * aw_f;
                        sbs[lane] += f64::from_bits(pair[1].load(Ordering::Relaxed)) * aw_f;
                    }
                }
            }
            for lane in 0..4 {
                let e = ids[lane] as usize;
                let cnt = ec_counts[e];
                let sa = sas[lane];
                let sb = sbs[lane];
                let ta = if sa <= 0.0 {
                    loc_na = true;
                    f64::NEG_INFINITY
                } else {
                    cnt * sa.ln()
                };
                ec_term_a[e].store(ta.to_bits(), Ordering::Relaxed);
                let tb = if sb == sa {
                    if sa <= 0.0 {
                        loc_nb = true;
                    }
                    ta
                } else if sb <= 0.0 {
                    loc_nb = true;
                    f64::NEG_INFINITY
                } else {
                    cnt * sb.ln()
                };
                ec_term_b[e].store(tb.to_bits(), Ordering::Relaxed);
            }
        }
    }
    if wid == 0 {
        for &eid in &sw.rem_ids {
            let e = eid as usize;
            let es = ec_offsets[e] - w_base;
            let ee = ec_offsets[e + 1] - w_base;
            let mut sa = 0.0f64;
            let mut sb = 0.0f64;
            for (&t, &aw) in w_members[es..ee].iter().zip(&ec_aux_weights[es..ee]) {
                let pair = &w_cache_ab[(t as usize) & wab_mask];
                let aw_f = aw as f64;
                sa += f64::from_bits(pair[0].load(Ordering::Relaxed)) * aw_f;
                sb += f64::from_bits(pair[1].load(Ordering::Relaxed)) * aw_f;
            }
            let cnt = ec_counts[e];
            let ta = if sa <= 0.0 {
                loc_na = true;
                f64::NEG_INFINITY
            } else {
                cnt * sa.ln()
            };
            ec_term_a[e].store(ta.to_bits(), Ordering::Relaxed);
            let tb = if sb == sa {
                if sa <= 0.0 {
                    loc_nb = true;
                }
                ta
            } else if sb <= 0.0 {
                loc_nb = true;
                f64::NEG_INFINITY
            } else {
                cnt * sb.ln()
            };
            ec_term_b[e].store(tb.to_bits(), Ordering::Relaxed);
        }
    }
    (loc_na, loc_nb)
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn csc_gather_signed_atomic(
    wt: f64,
    uniq: f64,
    ts: usize,
    tu: usize,
    te: usize,
    t: usize,
    tx_ecs: &[u32],
    tx_ec_aux_weights: &[f32],
    tx_w_offsets: &[usize],
    ec_scale: &[AtomicU64],
    ec_mask: usize,
) -> f64 {
    let mut acc = uniq;
    for &e in &tx_ecs[ts..tu] {
        let s = f64::from_bits(ec_scale[(e as usize) & ec_mask].load(Ordering::Relaxed));
        if s.is_sign_positive() {
            acc += wt * s;
        } else {
            acc += -s;
        }
    }
    if tu < te {
        let ws = tx_w_offsets[t];
        let we = tx_w_offsets[t + 1];
        for (&e, &aw) in tx_ecs[tu..te]
            .iter()
            .zip(tx_ec_aux_weights[ws..we].iter())
        {
            let aw_f = aw as f64;
            let s = f64::from_bits(ec_scale[(e as usize) & ec_mask].load(Ordering::Relaxed));
            if s.is_sign_positive() {
                acc += (wt * aw_f) * s;
            } else {
                acc += aw_f * (-s);
            }
        }
    }
    acc
}

/// Solve a single large connected component using persistent rayon workers synchronized via
/// `SpinBarrier` and dynamic atomic work chunks (auto-balancing across P/E cores and skewed
/// transcript degrees), with power-of-2 bounds-masked SpMV indexing, branchless positive-scale
/// CSC gathers, interleaved dual-objective transcript weights, folded convergence max-diff, and
/// concurrent exact-order `r_sq`/`v_sq` and objective reductions (100% bit-identical to the
/// serial algorithm, zero `unsafe`).
fn solve_single_component_par(
    comp: &ComponentGraph,
    tx_eff_len: &[f64],
    cfg: &VbemConfig,
    warm_start: Option<&[f64]>,
    n_threads: usize,
) -> (Vec<f64>, usize) {
    // Only claim persistent rayon workers when called from outside the rayon pool and no other
    // concurrent caller holds the pool; otherwise fall back cleanly to the serial CSR solver.
    let _guard = if rayon::current_thread_index().is_none() && n_threads > 1 {
        match PERSISTENT_SOLVER_LOCK.try_lock() {
            Ok(g) => g,
            Err(std::sync::TryLockError::Poisoned(p)) => {
                // `PERSISTENT_SOLVER_LOCK` protects no shared mutable state; recover cleanly
                // after a caught panic so future solves are not permanently serialized.
                PERSISTENT_SOLVER_LOCK.clear_poison();
                p.into_inner()
            }
            Err(std::sync::TryLockError::WouldBlock) => {
                let mut scratch = SerialCompScratch::default();
                let iters =
                    solve_single_component_serial(comp, tx_eff_len, cfg, warm_start, &mut scratch);
                return (scratch.x[..comp.tx_ids.len()].to_vec(), iters);
            }
        }
    } else {
        let mut scratch = SerialCompScratch::default();
        let iters = solve_single_component_serial(comp, tx_eff_len, cfg, warm_start, &mut scratch);
        return (scratch.x[..comp.tx_ids.len()].to_vec(), iters);
    };

    let m = comp.tx_ids.len();
    let n_ecs = comp.ec_counts.len();
    let work_cap = m.div_ceil(1024).max(n_ecs.div_ceil(2048)).max(1);
    let n_workers = n_threads.min(work_cap);
    if n_workers <= 1 {
        let mut scratch = SerialCompScratch::default();
        let iters = solve_single_component_serial(comp, tx_eff_len, cfg, warm_start, &mut scratch);
        return (scratch.x[..m].to_vec(), iters);
    }
    let tx_chunk = (m / (n_workers * 8)).clamp(32, MAX_PAR_CHUNK);
    let m_pow2 = m.max(1).next_power_of_two();
    let ec_pow2 = n_ecs.max(1).next_power_of_two();
    let all_cnt_pos = comp.ec_counts.iter().all(|&c| c > 0.0);
    let all_pos_alpha = !cfg.use_em && cfg.vb_prior > 1e-12;

    // Build degree-sorted 4-lane SELL-4 edge tables once per large component.
    let n_u_init = comp.n_unweighted_ecs;
    let w_base_init = comp.weighted_member_base;
    let mut ec_u_items: Vec<(u32, usize, usize)> = (0..n_u_init)
        .map(|e| (e as u32, comp.ec_offsets[e], comp.ec_offsets[e + 1]))
        .collect();
    let mut ec_w_items: Vec<(u32, usize, usize, usize)> = (n_u_init..n_ecs)
        .map(|e| {
            let s = comp.ec_offsets[e];
            let en = comp.ec_offsets[e + 1];
            (e as u32, s - w_base_init, s - w_base_init, en - s)
        })
        .collect();
    let mut tx_u_items: Vec<(u32, usize, usize)> = Vec::with_capacity(m);
    let mut tx_no_u: Vec<u32> = Vec::new();
    let mut tx_w_items: Vec<(u32, usize, usize, usize)> = Vec::new();
    for t in 0..m {
        let ts = comp.tx_ec_offsets[t];
        let tu = comp.tx_ec_unweighted_end[t];
        let te = comp.tx_ec_offsets[t + 1];
        if ts < tu {
            tx_u_items.push((t as u32, ts, tu));
        } else {
            tx_no_u.push(t as u32);
        }
        if tu < te {
            tx_w_items.push((t as u32, tu, comp.tx_w_offsets[t], te - tu));
        }
    }
    let ec_u_sell4 = build_sell4_u(&mut ec_u_items, &comp.ec_members);
    let ec_w_sell4 = build_sell4_w(
        &mut ec_w_items,
        &comp.ec_members[w_base_init..],
        &comp.ec_aux_weights,
    );
    let tx_u_sell4 = build_sell4_u(&mut tx_u_items, &comp.tx_ecs);
    let tx_w_sell4 = build_sell4_w(&mut tx_w_items, &comp.tx_ecs, &comp.tx_ec_aux_weights);
    let ec_u_grp_chunk = (ec_u_sell4.ids.len() / (n_workers * 32)).clamp(8, 64);
    let ec_w_grp_chunk = (ec_w_sell4.ids.len() / (n_workers * 32)).clamp(8, 64);
    let tx_u_grp_chunk = (tx_u_sell4.ids.len() / (n_workers * 32)).clamp(8, 64);
    let tx_w_grp_chunk = (tx_w_sell4.ids.len() / (n_workers * 32)).clamp(8, 64);
    let has_tx_w = !tx_w_sell4.ids.is_empty() || !tx_w_sell4.rem_ids.is_empty();

    let zero = VbZeroCache::new(cfg);
    let mut eff_lens = vec![0.0f64; m];
    let mut inv_eff_lens = vec![0.0f64; m];
    let mut ln_eff_lens = if cfg.use_em {
        Vec::new()
    } else {
        vec![0.0f64; m]
    };
    let mut zero_w_div = if cfg.use_em {
        Vec::new()
    } else {
        vec![0.0f64; m]
    };
    let mut zero_w_mul = if cfg.use_em {
        Vec::new()
    } else {
        vec![0.0f64; m]
    };
    for i in 0..m {
        let el = tx_eff_len[comp.tx_ids[i] as usize].max(1.0);
        let inv_l = 1.0 / el;
        eff_lens[i] = el;
        inv_eff_lens[i] = inv_l;
        if !cfg.use_em {
            ln_eff_lens[i] = el.ln();
            zero_w_div[i] = zero.ep / el;
            zero_w_mul[i] = zero.ep * inv_l;
        }
    }

    let init_x: Vec<f64> = if let Some(ws) = warm_start {
        comp.tx_ids.iter().map(|&tid| ws[tid as usize]).collect()
    } else {
        let mut init = comp.uniq_counts.clone();
        let n_u = comp.n_unweighted_ecs;
        let w_base = comp.weighted_member_base;
        for e in 0..n_u {
            let members = &comp.ec_members[comp.ec_offsets[e]..comp.ec_offsets[e + 1]];
            let share = comp.ec_counts[e] / (members.len() as f64);
            for &t in members {
                init[t as usize] += share;
            }
        }
        for e in n_u..n_ecs {
            let start = comp.ec_offsets[e];
            let end = comp.ec_offsets[e + 1];
            let members = &comp.ec_members[start..end];
            let aux = &comp.ec_aux_weights[start - w_base..end - w_base];
            let mut aw_sum = 0.0f64;
            for &aw in aux {
                aw_sum += aw as f64;
            }
            if aw_sum > 0.0 {
                let scale = comp.ec_counts[e] / aw_sum;
                for (&t, &aw) in members.iter().zip(aux.iter()) {
                    init[t as usize] += (aw as f64) * scale;
                }
            } else {
                let share = comp.ec_counts[e] / (members.len() as f64);
                for &t in members {
                    init[t as usize] += share;
                }
            }
        }
        init
    };

    // Three rotatable state buffers for {x, x2, x_next} so swaps are O(1) index swaps.
    let state_bufs: [Vec<AtomicU64>; 3] = [
        init_x.into_iter().map(|v| AtomicU64::new(v.to_bits())).collect(),
        new_atomic_f64_vec(m),
        new_atomic_f64_vec(m),
    ];
    let x1_buf = new_atomic_f64_vec(m);
    // Power-of-2 padded SpMV tables allow safe `& mask` indexing with zero per-edge bounds checks.
    let wbuf = new_atomic_f64_vec(m_pow2);
    let ec_scale = new_atomic_f64_vec(ec_pow2);
    // Interleaved [w_cache_a, w_cache_b] halves random cache misses in dual-objective EC sums.
    let w_cache_ab: Vec<[AtomicU64; 2]> = (0..m_pow2)
        .map(|_| [AtomicU64::new(0), AtomicU64::new(0)])
        .collect();
    let tx_t1_a = new_atomic_f64_vec(m);
    let tx_t2_a = new_atomic_f64_vec(m);
    let tx_flg_a: Vec<AtomicU8> = (0..m).map(|_| AtomicU8::new(0)).collect();
    let tx_t1_b = new_atomic_f64_vec(m);
    let tx_t2_b = new_atomic_f64_vec(m);
    let tx_flg_b: Vec<AtomicU8> = (0..m).map(|_| AtomicU8::new(0)).collect();
    let ec_term_a = new_atomic_f64_vec(n_ecs);
    let ec_term_b = new_atomic_f64_vec(n_ecs);

    // Three rotatable exp(digamma) caches for {cur, a (x_next), b (x2)}.
    let psi_bufs: [Vec<AtomicU64>; 3] = if cfg.use_em {
        [Vec::new(), Vec::new(), Vec::new()]
    } else {
        [
            new_atomic_f64_vec(m),
            new_atomic_f64_vec(m),
            new_atomic_f64_vec(m),
        ]
    };

    let barrier = SpinBarrier::new(n_workers);
    let tx_cursor = CachePadded(AtomicUsize::new(0));
    let tx_no_u_cursor = CachePadded(AtomicUsize::new(0));
    let tx_w_cursor = CachePadded(AtomicUsize::new(0));
    let ec_cursor = CachePadded(AtomicUsize::new(0));
    let ec_w_cursor = CachePadded(AtomicUsize::new(0));
    let any_neg_scale = CachePadded(AtomicBool::new(!all_cnt_pos));

    // Shared control variables written before barriers.
    let worker_md: Vec<CachePadded<AtomicU64>> = (0..n_workers)
        .map(|_| CachePadded(AtomicU64::new(0)))
        .collect();
    let r_sq_bits = AtomicU64::new(0);
    let v_sq_bits = AtomicU64::new(0);
    let md_bits = AtomicU64::new(0);
    let cand_invalid = AtomicBool::new(false);
    let tx_err_a = AtomicBool::new(false);
    let tx_err_b = AtomicBool::new(false);
    let ec_neg_a = AtomicBool::new(false);
    let ec_neg_b = AtomicBool::new(false);
    let obj_next_bits = AtomicU64::new(0);
    let obj_next_psi_ok = AtomicBool::new(false);
    let obj_x2_bits = AtomicU64::new(0);
    let obj_x2_psi_ok = AtomicBool::new(false);
    let diff_next_bits = AtomicU64::new(0);
    let diff_x2_bits = AtomicU64::new(0);
    let final_x_slot = AtomicUsize::new(0);
    let final_iters = AtomicUsize::new(0);

    let eff_lens_ref = eff_lens.as_slice();
    let inv_eff_lens_ref = inv_eff_lens.as_slice();
    let ln_eff_lens_ref = ln_eff_lens.as_slice();
    let zero_w_div_ref = zero_w_div.as_slice();
    let zero_w_mul_ref = zero_w_mul.as_slice();
    let state_bufs_ref = &state_bufs;
    let x1_ref = x1_buf.as_slice();
    let wbuf_ref = wbuf.as_slice();
    let ec_scale_ref = ec_scale.as_slice();
    let w_cache_ab_ref = w_cache_ab.as_slice();
    let tx_t1_a_ref = tx_t1_a.as_slice();
    let tx_t2_a_ref = tx_t2_a.as_slice();
    let tx_flg_a_ref = tx_flg_a.as_slice();
    let tx_t1_b_ref = tx_t1_b.as_slice();
    let tx_t2_b_ref = tx_t2_b.as_slice();
    let tx_flg_b_ref = tx_flg_b.as_slice();
    let ec_term_a_ref = ec_term_a.as_slice();
    let ec_term_b_ref = ec_term_b.as_slice();
    let psi_bufs_ref = &psi_bufs;
    let barrier_ref = &barrier;
    let tx_cursor_ref = &tx_cursor.0;
    let tx_no_u_cursor_ref = &tx_no_u_cursor.0;
    let tx_w_cursor_ref = &tx_w_cursor.0;
    let ec_cursor_ref = &ec_cursor.0;
    let ec_w_cursor_ref = &ec_w_cursor.0;
    let ec_u_sell4_ref = &ec_u_sell4;
    let ec_w_sell4_ref = &ec_w_sell4;
    let tx_u_sell4_ref = &tx_u_sell4;
    let tx_w_sell4_ref = &tx_w_sell4;
    let tx_no_u_ref = tx_no_u.as_slice();
    let any_neg_scale_ref = &any_neg_scale.0;
    let worker_md_ref = worker_md.as_slice();
    let r_sq_bits_ref = &r_sq_bits;
    let v_sq_bits_ref = &v_sq_bits;
    let md_bits_ref = &md_bits;
    let cand_invalid_ref = &cand_invalid;
    let tx_err_a_ref = &tx_err_a;
    let tx_err_b_ref = &tx_err_b;
    let ec_neg_a_ref = &ec_neg_a;
    let ec_neg_b_ref = &ec_neg_b;
    let obj_next_bits_ref = &obj_next_bits;
    let obj_next_psi_ok_ref = &obj_next_psi_ok;
    let obj_x2_bits_ref = &obj_x2_bits;
    let obj_x2_psi_ok_ref = &obj_x2_psi_ok;
    let diff_next_bits_ref = &diff_next_bits;
    let diff_x2_bits_ref = &diff_x2_bits;
    let final_x_slot_ref = &final_x_slot;
    let final_iters_ref = &final_iters;

    let run_worker = move |wid: usize| {
        let _abort_guard = BarrierAbortGuard(barrier_ref);
        let ec_members = comp.ec_members.as_slice();
        let w_base = comp.weighted_member_base;
        let ec_aux_weights = comp.ec_aux_weights.as_slice();
        let ec_offsets = comp.ec_offsets.as_slice();
        let ec_counts = comp.ec_counts.as_slice();
        let uniq_counts = comp.uniq_counts.as_slice();
        let tx_ecs = comp.tx_ecs.as_slice();
        let tx_ec_offsets = comp.tx_ec_offsets.as_slice();
        let tx_ec_unweighted_end = comp.tx_ec_unweighted_end.as_slice();
        let tx_ec_aux_weights = comp.tx_ec_aux_weights.as_slice();
        let tx_w_offsets = comp.tx_w_offsets.as_slice();
        let use_em = cfg.use_em;
        let vb_prior = cfg.vb_prior;
        let rel_tol = cfg.rel_tol;
        let alpha0 = zero.alpha0;
        let zero_psi = zero.psi;
        let zero_ep = zero.ep;
        let zero_lg = zero.lg;

        assert!(!wbuf_ref.is_empty() && !ec_scale_ref.is_empty() && !w_cache_ab_ref.is_empty());
        let ec_mask = ec_scale_ref.len() - 1;

        let mut x_slot: usize = 0;
        let mut x2_slot: usize = 1;
        let mut xnext_slot: usize = 2;
        let mut psi_cur_slot: usize = 0;
        let mut psi_a_slot: usize = 1;
        let mut psi_b_slot: usize = 2;

        // Initial wbuf computation for iteration 1 (`x` in slot 0).
        {
            let x_arr = state_bufs_ref[x_slot].as_slice();
            loop {
                let start = tx_cursor_ref.fetch_add(tx_chunk, Ordering::Relaxed);
                if start >= m {
                    break;
                }
                let end = (start + tx_chunk).min(m);
                if use_em {
                    for ((ws, xa), &inv_l) in wbuf_ref[start..end]
                        .iter()
                        .zip(&x_arr[start..end])
                        .zip(&inv_eff_lens_ref[start..end])
                    {
                        let w = f64::from_bits(xa.load(Ordering::Relaxed)).max(0.0) * inv_l;
                        ws.store(w.to_bits(), Ordering::Relaxed);
                    }
                } else {
                    for (((ws, xa), &inv_l), &zwm) in wbuf_ref[start..end]
                        .iter()
                        .zip(&x_arr[start..end])
                        .zip(&inv_eff_lens_ref[start..end])
                        .zip(&zero_w_mul_ref[start..end])
                    {
                        let alpha = vb_prior + f64::from_bits(xa.load(Ordering::Relaxed)).max(0.0);
                        let w = if alpha == alpha0 {
                            zwm
                        } else if alpha > 1e-12 {
                            digamma(alpha).exp() * inv_l
                        } else {
                            0.0
                        };
                        ws.store(w.to_bits(), Ordering::Relaxed);
                    }
                }
            }
        }
        if wid == 0 {
            ec_w_cursor_ref.store(0, Ordering::Relaxed);
        }
        if !barrier_ref.wait_reset(ec_cursor_ref) {
            return;
        }

        let run_phase_a = || {
            let mut local_neg = run_phase_a_sell4_u(
                wid,
                ec_u_grp_chunk,
                ec_u_sell4_ref,
                ec_cursor_ref,
                ec_offsets,
                ec_members,
                ec_counts,
                wbuf_ref,
                ec_scale_ref,
            );
            local_neg |= run_phase_a_sell4_w(
                wid,
                ec_w_grp_chunk,
                ec_w_sell4_ref,
                ec_w_cursor_ref,
                w_base,
                ec_offsets,
                ec_members,
                ec_aux_weights,
                ec_counts,
                wbuf_ref,
                ec_scale_ref,
            );
            if local_neg {
                any_neg_scale_ref.store(true, Ordering::Relaxed);
            }
            if wid == 0 {
                tx_no_u_cursor_ref.store(0, Ordering::Relaxed);
                tx_w_cursor_ref.store(0, Ordering::Relaxed);
            }
        };

        let run_csc_pos_into = |dst: &[AtomicU64]| -> bool {
            run_csc_pos_sell4_u(
                wid,
                tx_u_grp_chunk,
                tx_u_sell4_ref,
                tx_no_u_ref,
                tx_cursor_ref,
                tx_no_u_cursor_ref,
                wbuf_ref,
                uniq_counts,
                tx_ecs,
                tx_ec_offsets,
                tx_ec_unweighted_end,
                ec_scale_ref,
                dst,
            );
            if !barrier_ref.wait_reset(tx_cursor_ref) {
                return false;
            }
            if has_tx_w {
                run_csc_pos_sell4_w(
                    wid,
                    tx_w_grp_chunk,
                    tx_w_sell4_ref,
                    tx_w_cursor_ref,
                    wbuf_ref,
                    tx_ecs,
                    tx_ec_offsets,
                    tx_ec_unweighted_end,
                    tx_ec_aux_weights,
                    tx_w_offsets,
                    ec_scale_ref,
                    dst,
                );
                if !barrier_ref.wait() {
                    return false;
                }
            }
            true
        };

        let mut iters = 0usize;
        for it in 1..=cfg.max_iters {
            iters = it;

            // --- em_step 1 (x -> x1): Phase A (EC scales) ---
            run_phase_a();
            if !barrier_ref.wait_reset(tx_cursor_ref) {
                return;
            }
            let neg1 = any_neg_scale_ref.load(Ordering::Relaxed);

            // --- em_step 1 Phase B (CSC -> x1) + em_step 2 wbuf(x1) ---
            if !neg1 {
                if !run_csc_pos_into(x1_ref) {
                    return;
                }
                loop {
                    let start = tx_cursor_ref.fetch_add(tx_chunk, Ordering::Relaxed);
                    if start >= m {
                        break;
                    }
                    let end = (start + tx_chunk).min(m);
                    if !use_em {
                        for (((w_slot, x1_slot), &inv_l), &zwm) in wbuf_ref[start..end]
                            .iter()
                            .zip(&x1_ref[start..end])
                            .zip(&inv_eff_lens_ref[start..end])
                            .zip(&zero_w_mul_ref[start..end])
                        {
                            let acc = f64::from_bits(x1_slot.load(Ordering::Relaxed));
                            let alpha = vb_prior + acc.max(0.0);
                            let w_next = if alpha == alpha0 {
                                zwm
                            } else if alpha > 1e-12 {
                                digamma(alpha).exp() * inv_l
                            } else {
                                0.0
                            };
                            w_slot.store(w_next.to_bits(), Ordering::Relaxed);
                        }
                    } else {
                        for ((w_slot, x1_slot), &inv_l) in wbuf_ref[start..end]
                            .iter()
                            .zip(&x1_ref[start..end])
                            .zip(&inv_eff_lens_ref[start..end])
                        {
                            let acc = f64::from_bits(x1_slot.load(Ordering::Relaxed));
                            w_slot.store((acc.max(0.0) * inv_l).to_bits(), Ordering::Relaxed);
                        }
                    }
                }
            } else {
                loop {
                    let start = tx_cursor_ref.fetch_add(tx_chunk, Ordering::Relaxed);
                    if start >= m {
                        break;
                    }
                    let end = (start + tx_chunk).min(m);
                    if !use_em {
                        for (off, ((((offs, &tu), &u), (w_slot, x1_slot)), (&inv_l, &zwm))) in
                            tx_ec_offsets[start..=end]
                                .windows(2)
                                .zip(&tx_ec_unweighted_end[start..end])
                                .zip(&uniq_counts[start..end])
                                .zip(wbuf_ref[start..end].iter().zip(&x1_ref[start..end]))
                                .zip(
                                    inv_eff_lens_ref[start..end]
                                        .iter()
                                        .zip(&zero_w_mul_ref[start..end]),
                                )
                                .enumerate()
                        {
                            let wt = f64::from_bits(w_slot.load(Ordering::Relaxed));
                            let acc = csc_gather_signed_atomic(
                                wt,
                                u,
                                offs[0],
                                tu,
                                offs[1],
                                start + off,
                                tx_ecs,
                                tx_ec_aux_weights,
                                tx_w_offsets,
                                ec_scale_ref,
                                ec_mask,
                            );
                            x1_slot.store(acc.to_bits(), Ordering::Relaxed);
                            let alpha = vb_prior + acc.max(0.0);
                            let w_next = if alpha == alpha0 {
                                zwm
                            } else if alpha > 1e-12 {
                                digamma(alpha).exp() * inv_l
                            } else {
                                0.0
                            };
                            w_slot.store(w_next.to_bits(), Ordering::Relaxed);
                        }
                    } else {
                        for (off, ((((offs, &tu), &u), (w_slot, x1_slot)), &inv_l)) in
                            tx_ec_offsets[start..=end]
                                .windows(2)
                                .zip(&tx_ec_unweighted_end[start..end])
                                .zip(&uniq_counts[start..end])
                                .zip(wbuf_ref[start..end].iter().zip(&x1_ref[start..end]))
                                .zip(&inv_eff_lens_ref[start..end])
                                .enumerate()
                        {
                            let wt = f64::from_bits(w_slot.load(Ordering::Relaxed));
                            let acc = csc_gather_signed_atomic(
                                wt,
                                u,
                                offs[0],
                                tu,
                                offs[1],
                                start + off,
                                tx_ecs,
                                tx_ec_aux_weights,
                                tx_w_offsets,
                                ec_scale_ref,
                                ec_mask,
                            );
                            x1_slot.store(acc.to_bits(), Ordering::Relaxed);
                            w_slot.store((acc.max(0.0) * inv_l).to_bits(), Ordering::Relaxed);
                        }
                    }
                }
            }
            if wid == 0 {
                any_neg_scale_ref.store(!all_cnt_pos, Ordering::Relaxed);
                ec_w_cursor_ref.store(0, Ordering::Relaxed);
            }
            if !barrier_ref.wait_reset(ec_cursor_ref) {
                return;
            }

            // --- em_step 2 (x1 -> x2): Phase A (EC scales) ---
            run_phase_a();
            if !barrier_ref.wait_reset(tx_cursor_ref) {
                return;
            }
            let neg2 = any_neg_scale_ref.load(Ordering::Relaxed);

            // --- em_step 2 Phase B (CSC -> x2) + associative max_rel_diff(x1, x2) ---
            let x2_arr = state_bufs_ref[x2_slot].as_slice();
            let mut local_md = 0.0f64;
            if !neg2 {
                if !run_csc_pos_into(x2_arr) {
                    return;
                }
                loop {
                    let start = tx_cursor_ref.fetch_add(tx_chunk, Ordering::Relaxed);
                    if start >= m {
                        break;
                    }
                    let end = (start + tx_chunk).min(m);
                    for (x1_slot, x2_slot_a) in x1_ref[start..end].iter().zip(&x2_arr[start..end]) {
                        let x1t = f64::from_bits(x1_slot.load(Ordering::Relaxed));
                        let acc = f64::from_bits(x2_slot_a.load(Ordering::Relaxed));
                        let d = (x1t - acc).abs() / x1t.max(acc).max(1.0);
                        if d > local_md {
                            local_md = d;
                        }
                    }
                }
            } else {
                loop {
                    let start = tx_cursor_ref.fetch_add(tx_chunk, Ordering::Relaxed);
                    if start >= m {
                        break;
                    }
                    let end = (start + tx_chunk).min(m);
                    for (off, ((((offs, &tu), &u), (w_slot, x1_slot)), x2_slot_a)) in
                        tx_ec_offsets[start..=end]
                            .windows(2)
                            .zip(&tx_ec_unweighted_end[start..end])
                            .zip(&uniq_counts[start..end])
                            .zip(wbuf_ref[start..end].iter().zip(&x1_ref[start..end]))
                            .zip(&x2_arr[start..end])
                            .enumerate()
                    {
                        let wt = f64::from_bits(w_slot.load(Ordering::Relaxed));
                        let acc = csc_gather_signed_atomic(
                            wt,
                            u,
                            offs[0],
                            tu,
                            offs[1],
                            start + off,
                            tx_ecs,
                            tx_ec_aux_weights,
                            tx_w_offsets,
                            ec_scale_ref,
                            ec_mask,
                        );
                        x2_slot_a.store(acc.to_bits(), Ordering::Relaxed);
                        let x1t = f64::from_bits(x1_slot.load(Ordering::Relaxed));
                        let d = (x1t - acc).abs() / x1t.max(acc).max(1.0);
                        if d > local_md {
                            local_md = d;
                        }
                    }
                }
            }
            worker_md_ref[wid]
                .0
                .store(local_md.to_bits(), Ordering::Relaxed);
            if !barrier_ref.wait() {
                return;
            }

            // --- Concurrent exact 0..m SQUAREM r_sq (Worker 0) and v_sq (Worker 1) ---
            let x_arr = state_bufs_ref[x_slot].as_slice();
            if wid == 0 {
                let mut r_sq = 0.0f64;
                for (xa, x1a) in x_arr.iter().zip(x1_ref.iter()) {
                    let r = f64::from_bits(x1a.load(Ordering::Relaxed))
                        - f64::from_bits(xa.load(Ordering::Relaxed));
                    r_sq += r * r;
                }
                let mut md = 0.0f64;
                for slot in worker_md_ref {
                    let d = f64::from_bits(slot.0.load(Ordering::Relaxed));
                    if d > md {
                        md = d;
                    }
                }
                r_sq_bits_ref.store(r_sq.to_bits(), Ordering::Relaxed);
                md_bits_ref.store(md.to_bits(), Ordering::Relaxed);
                cand_invalid_ref.store(false, Ordering::Relaxed);
            } else if wid == 1 {
                let mut v_sq = 0.0f64;
                for ((xa, x1a), x2a) in x_arr.iter().zip(x1_ref.iter()).zip(x2_arr.iter()) {
                    let xi = f64::from_bits(xa.load(Ordering::Relaxed));
                    let x1i = f64::from_bits(x1a.load(Ordering::Relaxed));
                    let x2i = f64::from_bits(x2a.load(Ordering::Relaxed));
                    let r = x1i - xi;
                    let v = (x2i - x1i) - r;
                    v_sq += v * v;
                }
                v_sq_bits_ref.store(v_sq.to_bits(), Ordering::Relaxed);
            }
            if !barrier_ref.wait_reset(tx_cursor_ref) {
                return;
            }

            // All workers read the exact same (md, r_sq, v_sq) without an extra barrier.
            let md = f64::from_bits(md_bits_ref.load(Ordering::Relaxed));
            let r_sq = f64::from_bits(r_sq_bits_ref.load(Ordering::Relaxed));
            let v_sq = f64::from_bits(v_sq_bits_ref.load(Ordering::Relaxed));
            if md < rel_tol {
                std::mem::swap(&mut x_slot, &mut x2_slot);
                break;
            }
            if v_sq <= 1e-30 {
                std::mem::swap(&mut x_slot, &mut x2_slot);
                if it == cfg.max_iters {
                    break;
                }
                let x_cur = state_bufs_ref[x_slot].as_slice();
                loop {
                    let start = tx_cursor_ref.fetch_add(tx_chunk, Ordering::Relaxed);
                    if start >= m {
                        break;
                    }
                    let end = (start + tx_chunk).min(m);
                    if use_em {
                        for ((ws, xa), &inv_l) in wbuf_ref[start..end]
                            .iter()
                            .zip(&x_cur[start..end])
                            .zip(&inv_eff_lens_ref[start..end])
                        {
                            ws.store(
                                (f64::from_bits(xa.load(Ordering::Relaxed)).max(0.0) * inv_l)
                                    .to_bits(),
                                Ordering::Relaxed,
                            );
                        }
                    } else {
                        for (((ws, xa), &inv_l), &zwm) in wbuf_ref[start..end]
                            .iter()
                            .zip(&x_cur[start..end])
                            .zip(&inv_eff_lens_ref[start..end])
                            .zip(&zero_w_mul_ref[start..end])
                        {
                            let a = vb_prior + f64::from_bits(xa.load(Ordering::Relaxed)).max(0.0);
                            let w = if a == alpha0 {
                                zwm
                            } else if a > 1e-12 {
                                digamma(a).exp() * inv_l
                            } else {
                                0.0
                            };
                            ws.store(w.to_bits(), Ordering::Relaxed);
                        }
                    }
                }
                if wid == 0 {
                    any_neg_scale_ref.store(!all_cnt_pos, Ordering::Relaxed);
                    ec_w_cursor_ref.store(0, Ordering::Relaxed);
                }
                if !barrier_ref.wait_reset(ec_cursor_ref) {
                    return;
                }
                continue;
            }

            // --- Build x_cand FUSED with wbuf(x_cand) ---
            let alpha = -(r_sq / v_sq).sqrt().clamp(1.0, 100.0);
            let two_alpha = 2.0 * alpha;
            let alpha_sq = alpha * alpha;
            loop {
                let start = tx_cursor_ref.fetch_add(tx_chunk, Ordering::Relaxed);
                if start >= m {
                    break;
                }
                let end = (start + tx_chunk).min(m);
                let mut local_invalid = false;
                if !use_em {
                    for ((((xa, x1a), x2a), (ws, &inv_l)), &zwm) in x_arr[start..end]
                        .iter()
                        .zip(&x1_ref[start..end])
                        .zip(&x2_arr[start..end])
                        .zip(wbuf_ref[start..end].iter().zip(&inv_eff_lens_ref[start..end]))
                        .zip(&zero_w_mul_ref[start..end])
                    {
                        let xi = f64::from_bits(xa.load(Ordering::Relaxed));
                        let x1i = f64::from_bits(x1a.load(Ordering::Relaxed));
                        let x2i = f64::from_bits(x2a.load(Ordering::Relaxed));
                        let r = x1i - xi;
                        let v = (x2i - x1i) - r;
                        let val = xi - two_alpha * r + alpha_sq * v;
                        if !val.is_finite() {
                            local_invalid = true;
                            break;
                        }
                        let a = vb_prior + val.max(0.0);
                        let w = if a == alpha0 {
                            zwm
                        } else if a > 1e-12 {
                            digamma(a).exp() * inv_l
                        } else {
                            0.0
                        };
                        ws.store(w.to_bits(), Ordering::Relaxed);
                    }
                } else {
                    for (((xa, x1a), x2a), (ws, &inv_l)) in x_arr[start..end]
                        .iter()
                        .zip(&x1_ref[start..end])
                        .zip(&x2_arr[start..end])
                        .zip(wbuf_ref[start..end].iter().zip(&inv_eff_lens_ref[start..end]))
                    {
                        let xi = f64::from_bits(xa.load(Ordering::Relaxed));
                        let x1i = f64::from_bits(x1a.load(Ordering::Relaxed));
                        let x2i = f64::from_bits(x2a.load(Ordering::Relaxed));
                        let r = x1i - xi;
                        let v = (x2i - x1i) - r;
                        let val = xi - two_alpha * r + alpha_sq * v;
                        if !val.is_finite() || (val <= 0.0 && x2i > 1e-12) {
                            local_invalid = true;
                            break;
                        }
                        ws.store((val.max(0.0) * inv_l).to_bits(), Ordering::Relaxed);
                    }
                }
                if local_invalid {
                    cand_invalid_ref.store(true, Ordering::Relaxed);
                }
            }
            if wid == 0 {
                any_neg_scale_ref.store(!all_cnt_pos, Ordering::Relaxed);
                ec_w_cursor_ref.store(0, Ordering::Relaxed);
                tx_err_a_ref.store(false, Ordering::Relaxed);
                tx_err_b_ref.store(false, Ordering::Relaxed);
                ec_neg_a_ref.store(false, Ordering::Relaxed);
                ec_neg_b_ref.store(false, Ordering::Relaxed);
            }
            if !barrier_ref.wait_reset(ec_cursor_ref) {
                return;
            }

            if cand_invalid_ref.load(Ordering::Relaxed) {
                if wid == 0 {
                    let mut md2 = 0.0f64;
                    for (a, b) in x_arr.iter().zip(x2_arr.iter()) {
                        let va = f64::from_bits(a.load(Ordering::Relaxed));
                        let vb = f64::from_bits(b.load(Ordering::Relaxed));
                        let d = (va - vb).abs() / va.max(vb).max(1.0);
                        if d > md2 {
                            md2 = d;
                        }
                    }
                    diff_x2_bits_ref.store(md2.to_bits(), Ordering::Relaxed);
                }
                if !barrier_ref.wait_reset(tx_cursor_ref) {
                    return;
                }
                let diff = f64::from_bits(diff_x2_bits_ref.load(Ordering::Relaxed));
                std::mem::swap(&mut x_slot, &mut x2_slot);
                if diff < rel_tol || it == cfg.max_iters {
                    break;
                }
                let x_new = state_bufs_ref[x_slot].as_slice();
                loop {
                    let start = tx_cursor_ref.fetch_add(tx_chunk, Ordering::Relaxed);
                    if start >= m {
                        break;
                    }
                    let end = (start + tx_chunk).min(m);
                    if use_em {
                        for ((ws, xa), &inv_l) in wbuf_ref[start..end]
                            .iter()
                            .zip(&x_new[start..end])
                            .zip(&inv_eff_lens_ref[start..end])
                        {
                            ws.store(
                                (f64::from_bits(xa.load(Ordering::Relaxed)).max(0.0) * inv_l)
                                    .to_bits(),
                                Ordering::Relaxed,
                            );
                        }
                    } else {
                        for (((ws, xa), &inv_l), &zwm) in wbuf_ref[start..end]
                            .iter()
                            .zip(&x_new[start..end])
                            .zip(&inv_eff_lens_ref[start..end])
                            .zip(&zero_w_mul_ref[start..end])
                        {
                            let a = vb_prior + f64::from_bits(xa.load(Ordering::Relaxed)).max(0.0);
                            let w = if a == alpha0 {
                                zwm
                            } else if a > 1e-12 {
                                digamma(a).exp() * inv_l
                            } else {
                                0.0
                            };
                            ws.store(w.to_bits(), Ordering::Relaxed);
                        }
                    }
                }
                if wid == 0 {
                    any_neg_scale_ref.store(!all_cnt_pos, Ordering::Relaxed);
                    ec_w_cursor_ref.store(0, Ordering::Relaxed);
                }
                if !barrier_ref.wait_reset(ec_cursor_ref) {
                    return;
                }
                continue;
            }

            // --- em_step 3 (x_cand -> x_next): Phase A (EC scales) ---
            run_phase_a();
            if !barrier_ref.wait_reset(tx_cursor_ref) {
                return;
            }
            let neg3 = any_neg_scale_ref.load(Ordering::Relaxed);

            // --- em_step 3 Phase B (CSC -> x_next) + dual objective tx pass ---
            let xnext_arr = state_bufs_ref[xnext_slot].as_slice();
            let mut loc_err_a = false;
            let mut loc_err_b = false;
            if !neg3 && !run_csc_pos_into(xnext_arr) {
                return;
            }
            loop {
                let start = tx_cursor_ref.fetch_add(tx_chunk, Ordering::Relaxed);
                if start >= m {
                    break;
                }
                let end = (start + tx_chunk).min(m);
                if !use_em {
                    let psi_a_arr = psi_bufs_ref[psi_a_slot].as_slice();
                    let psi_b_arr = psi_bufs_ref[psi_b_slot].as_slice();
                    for t in start..end {
                        let u = uniq_counts[t];
                        let acc = if !neg3 {
                            load_f64(xnext_arr, t)
                        } else {
                            let a = csc_gather_signed_atomic(
                                load_f64(wbuf_ref, t),
                                u,
                                tx_ec_offsets[t],
                                tx_ec_unweighted_end[t],
                                tx_ec_offsets[t + 1],
                                t,
                                tx_ecs,
                                tx_ec_aux_weights,
                                tx_w_offsets,
                                ec_scale_ref,
                                ec_mask,
                            );
                            store_f64(xnext_arr, t, a);
                            a
                        };

                        let x2t = load_f64(x2_arr, t);
                        let xia = acc.max(0.0);
                        let alpha_a = vb_prior + xia;
                        let xib = x2t.max(0.0);
                        let alpha_b = vb_prior + xib;

                        if alpha_a == alpha0 && alpha_b == alpha0 {
                            let wa = zero_w_div_ref[t];
                            store_f64(tx_t1_a_ref, t, zero_lg - xia * zero_psi);
                            store_f64(tx_t1_b_ref, t, zero_lg - xib * zero_psi);
                            store_f64(psi_a_arr, t, zero_ep);
                            store_f64(psi_b_arr, t, zero_ep);
                            w_cache_ab_ref[t][0].store(wa.to_bits(), Ordering::Relaxed);
                            w_cache_ab_ref[t][1].store(wa.to_bits(), Ordering::Relaxed);
                            if u > 0.0 {
                                let t2 = u * (zero_psi - ln_eff_lens_ref[t]);
                                store_f64(tx_t2_a_ref, t, t2);
                                store_f64(tx_t2_b_ref, t, t2);
                                tx_flg_a_ref[t].store(2, Ordering::Relaxed);
                                tx_flg_b_ref[t].store(2, Ordering::Relaxed);
                            } else {
                                tx_flg_a_ref[t].store(1, Ordering::Relaxed);
                                tx_flg_b_ref[t].store(1, Ordering::Relaxed);
                            }
                        } else if alpha_a > 1e-12 {
                            let (psi_a, ep_a, lg_a, wa) = if alpha_a == alpha0 {
                                (zero_psi, zero_ep, zero_lg, zero_w_div_ref[t])
                            } else {
                                let p = digamma(alpha_a);
                                let ep = p.exp();
                                (p, ep, ln_gamma(alpha_a), ep / eff_lens_ref[t])
                            };
                            store_f64(tx_t1_a_ref, t, lg_a - xia * psi_a);
                            store_f64(psi_a_arr, t, ep_a);
                            w_cache_ab_ref[t][0].store(wa.to_bits(), Ordering::Relaxed);
                            let mut t2_a = 0.0f64;
                            let flg_a = if u > 0.0 {
                                t2_a = u * (psi_a - ln_eff_lens_ref[t]);
                                store_f64(tx_t2_a_ref, t, t2_a);
                                2u8
                            } else {
                                1u8
                            };
                            tx_flg_a_ref[t].store(flg_a, Ordering::Relaxed);

                            if alpha_b == alpha_a {
                                store_f64(tx_t1_b_ref, t, lg_a - xib * psi_a);
                                store_f64(psi_b_arr, t, ep_a);
                                w_cache_ab_ref[t][1].store(wa.to_bits(), Ordering::Relaxed);
                                if u > 0.0 {
                                    store_f64(tx_t2_b_ref, t, t2_a);
                                }
                                tx_flg_b_ref[t].store(flg_a, Ordering::Relaxed);
                            } else if alpha_b == alpha0 {
                                store_f64(tx_t1_b_ref, t, zero_lg - xib * zero_psi);
                                store_f64(psi_b_arr, t, zero_ep);
                                w_cache_ab_ref[t][1]
                                    .store(zero_w_div_ref[t].to_bits(), Ordering::Relaxed);
                                if u > 0.0 {
                                    store_f64(tx_t2_b_ref, t, u * (zero_psi - ln_eff_lens_ref[t]));
                                    tx_flg_b_ref[t].store(2, Ordering::Relaxed);
                                } else {
                                    tx_flg_b_ref[t].store(1, Ordering::Relaxed);
                                }
                            } else if alpha_b > 1e-12 {
                                let psi_b = digamma(alpha_b);
                                store_f64(tx_t1_b_ref, t, ln_gamma(alpha_b) - xib * psi_b);
                                let ep_b = psi_b.exp();
                                store_f64(psi_b_arr, t, ep_b);
                                w_cache_ab_ref[t][1]
                                    .store((ep_b / eff_lens_ref[t]).to_bits(), Ordering::Relaxed);
                                if u > 0.0 {
                                    store_f64(tx_t2_b_ref, t, u * (psi_b - ln_eff_lens_ref[t]));
                                    tx_flg_b_ref[t].store(2, Ordering::Relaxed);
                                } else {
                                    tx_flg_b_ref[t].store(1, Ordering::Relaxed);
                                }
                            } else {
                                store_f64(psi_b_arr, t, 0.0);
                                w_cache_ab_ref[t][1].store(0.0f64.to_bits(), Ordering::Relaxed);
                                if u > 0.0 {
                                    loc_err_b = true;
                                    tx_flg_b_ref[t].store(3, Ordering::Relaxed);
                                } else {
                                    tx_flg_b_ref[t].store(0, Ordering::Relaxed);
                                }
                            }
                        } else {
                            store_f64(psi_a_arr, t, 0.0);
                            w_cache_ab_ref[t][0].store(0.0f64.to_bits(), Ordering::Relaxed);
                            if u > 0.0 {
                                loc_err_a = true;
                                tx_flg_a_ref[t].store(3, Ordering::Relaxed);
                            } else {
                                tx_flg_a_ref[t].store(0, Ordering::Relaxed);
                            }

                            if alpha_b == alpha0 {
                                store_f64(tx_t1_b_ref, t, zero_lg - xib * zero_psi);
                                store_f64(psi_b_arr, t, zero_ep);
                                w_cache_ab_ref[t][1]
                                    .store(zero_w_div_ref[t].to_bits(), Ordering::Relaxed);
                                if u > 0.0 {
                                    store_f64(tx_t2_b_ref, t, u * (zero_psi - ln_eff_lens_ref[t]));
                                    tx_flg_b_ref[t].store(2, Ordering::Relaxed);
                                } else {
                                    tx_flg_b_ref[t].store(1, Ordering::Relaxed);
                                }
                            } else if alpha_b > 1e-12 {
                                let psi_b = digamma(alpha_b);
                                store_f64(tx_t1_b_ref, t, ln_gamma(alpha_b) - xib * psi_b);
                                let ep_b = psi_b.exp();
                                store_f64(psi_b_arr, t, ep_b);
                                w_cache_ab_ref[t][1]
                                    .store((ep_b / eff_lens_ref[t]).to_bits(), Ordering::Relaxed);
                                if u > 0.0 {
                                    store_f64(tx_t2_b_ref, t, u * (psi_b - ln_eff_lens_ref[t]));
                                    tx_flg_b_ref[t].store(2, Ordering::Relaxed);
                                } else {
                                    tx_flg_b_ref[t].store(1, Ordering::Relaxed);
                                }
                            } else {
                                store_f64(psi_b_arr, t, 0.0);
                                w_cache_ab_ref[t][1].store(0.0f64.to_bits(), Ordering::Relaxed);
                                if u > 0.0 {
                                    loc_err_b = true;
                                    tx_flg_b_ref[t].store(3, Ordering::Relaxed);
                                } else {
                                    tx_flg_b_ref[t].store(0, Ordering::Relaxed);
                                }
                            }
                        }
                    }
                } else {
                    for t in start..end {
                        let u = uniq_counts[t];
                        let acc = if !neg3 {
                            load_f64(xnext_arr, t)
                        } else {
                            let a = csc_gather_signed_atomic(
                                load_f64(wbuf_ref, t),
                                u,
                                tx_ec_offsets[t],
                                tx_ec_unweighted_end[t],
                                tx_ec_offsets[t + 1],
                                t,
                                tx_ecs,
                                tx_ec_aux_weights,
                                tx_w_offsets,
                                ec_scale_ref,
                                ec_mask,
                            );
                            store_f64(xnext_arr, t, a);
                            a
                        };

                        let x2t = load_f64(x2_arr, t);
                        let el = eff_lens_ref[t];
                        let xia = acc.max(0.0);
                        let va = xia / el;
                        w_cache_ab_ref[t][0].store(va.to_bits(), Ordering::Relaxed);
                        let mut t1_a = 0.0f64;
                        let flg_a = if u > 0.0 {
                            if va <= 0.0 {
                                loc_err_a = true;
                                3u8
                            } else {
                                t1_a = u * va.ln();
                                store_f64(tx_t1_a_ref, t, t1_a);
                                1u8
                            }
                        } else {
                            0u8
                        };
                        tx_flg_a_ref[t].store(flg_a, Ordering::Relaxed);

                        let xib = x2t.max(0.0);
                        if xib == xia {
                            w_cache_ab_ref[t][1].store(va.to_bits(), Ordering::Relaxed);
                            if flg_a == 1 {
                                store_f64(tx_t1_b_ref, t, t1_a);
                            } else if flg_a == 3 {
                                loc_err_b = true;
                            }
                            tx_flg_b_ref[t].store(flg_a, Ordering::Relaxed);
                        } else {
                            let vb = xib / el;
                            w_cache_ab_ref[t][1].store(vb.to_bits(), Ordering::Relaxed);
                            if u > 0.0 {
                                if vb <= 0.0 {
                                    loc_err_b = true;
                                    tx_flg_b_ref[t].store(3, Ordering::Relaxed);
                                } else {
                                    store_f64(tx_t1_b_ref, t, u * vb.ln());
                                    tx_flg_b_ref[t].store(1, Ordering::Relaxed);
                                }
                            } else {
                                tx_flg_b_ref[t].store(0, Ordering::Relaxed);
                            }
                        }
                    }
                }
            }
            if loc_err_a {
                tx_err_a_ref.store(true, Ordering::Relaxed);
            }
            if loc_err_b {
                tx_err_b_ref.store(true, Ordering::Relaxed);
            }
            if wid == 0 {
                ec_w_cursor_ref.store(0, Ordering::Relaxed);
            }
            if !barrier_ref.wait_reset(ec_cursor_ref) {
                return;
            }

            // --- Dual objective EC pass (reads interleaved w_cache_ab once for x_next and x2) ---
            let (mut loc_na, mut loc_nb) = run_ecobj_sell4_u(
                wid,
                ec_u_grp_chunk,
                ec_u_sell4_ref,
                ec_cursor_ref,
                ec_offsets,
                ec_members,
                ec_counts,
                w_cache_ab_ref,
                ec_term_a_ref,
                ec_term_b_ref,
            );
            let (na_w, nb_w) = run_ecobj_sell4_w(
                wid,
                ec_w_grp_chunk,
                ec_w_sell4_ref,
                ec_w_cursor_ref,
                w_base,
                ec_offsets,
                ec_members,
                ec_aux_weights,
                ec_counts,
                w_cache_ab_ref,
                ec_term_a_ref,
                ec_term_b_ref,
            );
            loc_na |= na_w;
            loc_nb |= nb_w;
            if loc_na {
                ec_neg_a_ref.store(true, Ordering::Relaxed);
            }
            if loc_nb {
                ec_neg_b_ref.store(true, Ordering::Relaxed);
            }
            if !barrier_ref.wait() {
                return;
            }

            // --- Concurrent exact-order reductions across up to 4 workers ---
            let sum_obj = |t1: &[AtomicU64],
                           t2: &[AtomicU64],
                           flg: &[AtomicU8],
                           ec_t: &[AtomicU64],
                           has_err: bool,
                           has_ec_neg: bool|
             -> (f64, bool) {
                if has_err {
                    return (f64::NEG_INFINITY, false);
                }
                if has_ec_neg {
                    return (f64::NEG_INFINITY, !use_em);
                }
                let mut obj = 0.0f64;
                if all_pos_alpha {
                    for ((fl, v1), v2) in flg.iter().zip(t1.iter()).zip(t2.iter()) {
                        obj += f64::from_bits(v1.load(Ordering::Relaxed));
                        if fl.load(Ordering::Relaxed) == 2 {
                            obj += f64::from_bits(v2.load(Ordering::Relaxed));
                        }
                    }
                } else {
                    for ((fl, v1), v2) in flg.iter().zip(t1.iter()).zip(t2.iter()) {
                        match fl.load(Ordering::Relaxed) {
                            0 => {}
                            1 => obj += f64::from_bits(v1.load(Ordering::Relaxed)),
                            2 => {
                                obj += f64::from_bits(v1.load(Ordering::Relaxed));
                                obj += f64::from_bits(v2.load(Ordering::Relaxed));
                            }
                            _ => return (f64::NEG_INFINITY, false),
                        }
                    }
                }
                for term in ec_t {
                    obj += f64::from_bits(term.load(Ordering::Relaxed));
                }
                (obj, !use_em)
            };
            let rel_diff_atomic = |a: &[AtomicU64], b: &[AtomicU64]| -> f64 {
                let mut md = 0.0f64;
                for (va_a, vb_a) in a.iter().zip(b.iter()) {
                    let va = f64::from_bits(va_a.load(Ordering::Relaxed));
                    let vb = f64::from_bits(vb_a.load(Ordering::Relaxed));
                    let d = (va - vb).abs() / va.max(vb).max(1.0);
                    if d > md {
                        md = d;
                    }
                }
                md
            };

            if n_workers >= 4 {
                match wid {
                    0 => {
                        let (o, ok) = sum_obj(
                            tx_t1_a_ref,
                            tx_t2_a_ref,
                            tx_flg_a_ref,
                            ec_term_a_ref,
                            tx_err_a_ref.load(Ordering::Relaxed),
                            ec_neg_a_ref.load(Ordering::Relaxed),
                        );
                        obj_next_bits_ref.store(o.to_bits(), Ordering::Relaxed);
                        obj_next_psi_ok_ref.store(ok, Ordering::Relaxed);
                    }
                    1 => {
                        let (o, ok) = sum_obj(
                            tx_t1_b_ref,
                            tx_t2_b_ref,
                            tx_flg_b_ref,
                            ec_term_b_ref,
                            tx_err_b_ref.load(Ordering::Relaxed),
                            ec_neg_b_ref.load(Ordering::Relaxed),
                        );
                        obj_x2_bits_ref.store(o.to_bits(), Ordering::Relaxed);
                        obj_x2_psi_ok_ref.store(ok, Ordering::Relaxed);
                    }
                    2 => {
                        diff_next_bits_ref
                            .store(rel_diff_atomic(x_arr, xnext_arr).to_bits(), Ordering::Relaxed);
                    }
                    3 => {
                        diff_x2_bits_ref
                            .store(rel_diff_atomic(x_arr, x2_arr).to_bits(), Ordering::Relaxed);
                    }
                    _ => {}
                }
            } else if n_workers == 3 {
                match wid {
                    0 => {
                        let (o, ok) = sum_obj(
                            tx_t1_a_ref,
                            tx_t2_a_ref,
                            tx_flg_a_ref,
                            ec_term_a_ref,
                            tx_err_a_ref.load(Ordering::Relaxed),
                            ec_neg_a_ref.load(Ordering::Relaxed),
                        );
                        obj_next_bits_ref.store(o.to_bits(), Ordering::Relaxed);
                        obj_next_psi_ok_ref.store(ok, Ordering::Relaxed);
                    }
                    1 => {
                        let (o, ok) = sum_obj(
                            tx_t1_b_ref,
                            tx_t2_b_ref,
                            tx_flg_b_ref,
                            ec_term_b_ref,
                            tx_err_b_ref.load(Ordering::Relaxed),
                            ec_neg_b_ref.load(Ordering::Relaxed),
                        );
                        obj_x2_bits_ref.store(o.to_bits(), Ordering::Relaxed);
                        obj_x2_psi_ok_ref.store(ok, Ordering::Relaxed);
                    }
                    2 => {
                        diff_next_bits_ref
                            .store(rel_diff_atomic(x_arr, xnext_arr).to_bits(), Ordering::Relaxed);
                        diff_x2_bits_ref
                            .store(rel_diff_atomic(x_arr, x2_arr).to_bits(), Ordering::Relaxed);
                    }
                    _ => {}
                }
            } else if wid == 0 {
                let (o, ok) = sum_obj(
                    tx_t1_a_ref,
                    tx_t2_a_ref,
                    tx_flg_a_ref,
                    ec_term_a_ref,
                    tx_err_a_ref.load(Ordering::Relaxed),
                    ec_neg_a_ref.load(Ordering::Relaxed),
                );
                obj_next_bits_ref.store(o.to_bits(), Ordering::Relaxed);
                obj_next_psi_ok_ref.store(ok, Ordering::Relaxed);
                diff_next_bits_ref
                    .store(rel_diff_atomic(x_arr, xnext_arr).to_bits(), Ordering::Relaxed);
            } else if wid == 1 {
                let (o, ok) = sum_obj(
                    tx_t1_b_ref,
                    tx_t2_b_ref,
                    tx_flg_b_ref,
                    ec_term_b_ref,
                    tx_err_b_ref.load(Ordering::Relaxed),
                    ec_neg_b_ref.load(Ordering::Relaxed),
                );
                obj_x2_bits_ref.store(o.to_bits(), Ordering::Relaxed);
                obj_x2_psi_ok_ref.store(ok, Ordering::Relaxed);
                diff_x2_bits_ref
                    .store(rel_diff_atomic(x_arr, x2_arr).to_bits(), Ordering::Relaxed);
            }
            if !barrier_ref.wait_reset(tx_cursor_ref) {
                return;
            }

            // All workers agree identically on accept/reject and convergence without another barrier.
            let obj_next = f64::from_bits(obj_next_bits_ref.load(Ordering::Relaxed));
            let obj_x2 = f64::from_bits(obj_x2_bits_ref.load(Ordering::Relaxed));
            let accept_next =
                obj_next.is_finite() && obj_x2.is_finite() && obj_next >= obj_x2 - 1e-7;
            let (diff, has_cached_psi) = if accept_next {
                std::mem::swap(&mut x_slot, &mut xnext_slot);
                std::mem::swap(&mut psi_cur_slot, &mut psi_a_slot);
                (
                    f64::from_bits(diff_next_bits_ref.load(Ordering::Relaxed)),
                    !use_em && obj_next_psi_ok_ref.load(Ordering::Relaxed),
                )
            } else {
                std::mem::swap(&mut x_slot, &mut x2_slot);
                std::mem::swap(&mut psi_cur_slot, &mut psi_b_slot);
                (
                    f64::from_bits(diff_x2_bits_ref.load(Ordering::Relaxed)),
                    !use_em && obj_x2_psi_ok_ref.load(Ordering::Relaxed),
                )
            };

            if diff < rel_tol || it == cfg.max_iters {
                break;
            }

            // Prepare wbuf for next iteration's em_step 1 (reusing cached exp(digamma)).
            let x_cur = state_bufs_ref[x_slot].as_slice();
            loop {
                let start = tx_cursor_ref.fetch_add(tx_chunk, Ordering::Relaxed);
                if start >= m {
                    break;
                }
                let end = (start + tx_chunk).min(m);
                if use_em {
                    for ((ws, xa), &inv_l) in wbuf_ref[start..end]
                        .iter()
                        .zip(&x_cur[start..end])
                        .zip(&inv_eff_lens_ref[start..end])
                    {
                        ws.store(
                            (f64::from_bits(xa.load(Ordering::Relaxed)).max(0.0) * inv_l).to_bits(),
                            Ordering::Relaxed,
                        );
                    }
                } else if has_cached_psi {
                    let psi_arr = psi_bufs_ref[psi_cur_slot].as_slice();
                    for ((ws, pa), &inv_l) in wbuf_ref[start..end]
                        .iter()
                        .zip(&psi_arr[start..end])
                        .zip(&inv_eff_lens_ref[start..end])
                    {
                        ws.store(
                            (f64::from_bits(pa.load(Ordering::Relaxed)) * inv_l).to_bits(),
                            Ordering::Relaxed,
                        );
                    }
                } else {
                    for (((ws, xa), &inv_l), &zwm) in wbuf_ref[start..end]
                        .iter()
                        .zip(&x_cur[start..end])
                        .zip(&inv_eff_lens_ref[start..end])
                        .zip(&zero_w_mul_ref[start..end])
                    {
                        let a = vb_prior + f64::from_bits(xa.load(Ordering::Relaxed)).max(0.0);
                        let w = if a == alpha0 {
                            zwm
                        } else if a > 1e-12 {
                            digamma(a).exp() * inv_l
                        } else {
                            0.0
                        };
                        ws.store(w.to_bits(), Ordering::Relaxed);
                    }
                }
            }
            if wid == 0 {
                any_neg_scale_ref.store(!all_cnt_pos, Ordering::Relaxed);
                ec_w_cursor_ref.store(0, Ordering::Relaxed);
            }
            if !barrier_ref.wait_reset(ec_cursor_ref) {
                return;
            }
        }

        if wid == 0 {
            final_x_slot_ref.store(x_slot, Ordering::Relaxed);
            final_iters_ref.store(iters, Ordering::Relaxed);
        }
    };

    rayon::in_place_scope(|scope| {
        for wid in 1..n_workers {
            scope.spawn(move |_| run_worker(wid));
        }
        run_worker(0);
    });

    let x_slot = final_x_slot.load(Ordering::Relaxed);
    let iters = final_iters.load(Ordering::Relaxed);
    let out: Vec<f64> = state_bufs[x_slot]
        .iter()
        .map(|a| f64::from_bits(a.load(Ordering::Relaxed)))
        .collect();
    (out, iters)
}

#[inline]
fn max_rel_diff(a: &[f64], b: &[f64]) -> f64 {
    let mut md = 0.0f64;
    for (&x, &y) in a.iter().zip(b.iter()) {
        let d = (x - y).abs() / x.max(y).max(1.0);
        if d > md {
            md = d;
        }
    }
    md
}

/// Stage 2 routed `(node_counts, edge_counts, node_double_jnc)` maps returned by
/// [`route_multimappers_to_stage2`].
pub type Stage2RoutedCounts = (
    FxHashMap<(u32, u16), f64>,
    FxHashMap<(u32, u16, u16), (f64, u32, u32)>,
    FxHashMap<(u32, u16), f64>,
);

#[inline]
fn compatible_tx_tpm_sum(
    idx: &MmapIndex,
    cand: MultiCandView<'_>,
    tx_tpm: &[f64],
) -> Option<f64> {
    let g = &idx.genes()[cand.gene_id as usize];
    let tx_off = g.tx_offset as usize;
    let num_tx = g.num_tx as usize;
    let mut found = false;
    let mut w = 0.0f64;
    for rel in 0..num_tx {
        let tid = tx_off + rel;
        let tnodes = idx.transcript_nodes(tid);
        let ok5 = is_node_path_compatible(cand.path_5p, tnodes);
        let ok3 = cand.path_3p.is_empty() || is_node_path_compatible(cand.path_3p, tnodes);
        if ok5 && ok3 {
            found = true;
            w += tx_tpm[tid];
        }
    }
    if found {
        Some(w)
    } else {
        None
    }
}

#[inline]
fn compute_group_shares(
    idx: &MmapIndex,
    group: &MultiGroupKey,
    total_w: f64,
    vbem: &VbemResult,
) -> SmallVec<[f64; 3]> {
    let n_cands = group.len_candidates();
    let mut cand_weights: SmallVec<[f64; 3]> = SmallVec::with_capacity(n_cands);

    let mut all_tx_matched = true;
    let mut tx_w_sum = 0.0f64;
    for cand in group.iter_candidates() {
        match compatible_tx_tpm_sum(idx, cand, &vbem.tx_tpm) {
            Some(w) => {
                cand_weights.push(w);
                tx_w_sum += w;
            }
            None => {
                all_tx_matched = false;
                break;
            }
        }
    }

    if !all_tx_matched || tx_w_sum <= 0.0 {
        cand_weights.clear();
        let mut gene_w_sum = 0.0f64;
        for cand in group.iter_candidates() {
            let gw = vbem.gene_tpm[cand.gene_id as usize];
            cand_weights.push(gw);
            gene_w_sum += gw;
        }
        if gene_w_sum > 0.0 {
            for w in &mut cand_weights {
                *w = total_w * (*w / gene_w_sum);
            }
        } else {
            let unif = 1.0 / (n_cands as f64);
            let share = total_w * unif;
            cand_weights.fill(share);
        }
    } else {
        for w in &mut cand_weights {
            *w = total_w * (*w / tx_w_sum);
        }
    }
    cand_weights
}

fn build_initial_nodes(
    counts: &SampleCounts,
    bias_model: &BiasModel,
    bias_correct: bool,
) -> FxHashMap<(u32, u16), f64> {
    let mut final_nodes: FxHashMap<(u32, u16), f64> =
        FxHashMap::with_capacity_and_hasher(counts.node_counts.len(), Default::default());
    for (&k, fc) in &counts.node_counts {
        let v = fc.joint_adjusted(&counts.gc_arena, bias_model, bias_correct);
        if v > 0.0 {
            final_nodes.insert(k, v);
        }
    }
    final_nodes
}

fn build_initial_edges(
    counts: &SampleCounts,
    bias_model: &BiasModel,
    bias_correct: bool,
) -> FxHashMap<(u32, u16, u16), (f64, u32, u32)> {
    let mut final_edges: FxHashMap<(u32, u16, u16), (f64, u32, u32)> =
        FxHashMap::with_capacity_and_hasher(counts.edge_counts.len(), Default::default());
    for (&k, jst) in &counts.edge_counts {
        let v = jst
            .count
            .joint_adjusted(&counts.gc_arena, bias_model, bias_correct);
        if v > 0.0 {
            final_edges.insert(
                k,
                (
                    v,
                    jst.distinct_positions(&counts.pos_arena),
                    jst.max_stack(&counts.pos_arena),
                ),
            );
        }
    }
    final_edges
}

fn build_initial_double_jnc(
    counts: &SampleCounts,
    bias_model: &BiasModel,
    bias_correct: bool,
) -> FxHashMap<(u32, u16), f64> {
    let mut final_dj: FxHashMap<(u32, u16), f64> =
        FxHashMap::with_capacity_and_hasher(counts.node_double_jnc.len(), Default::default());
    for (&k, fc) in &counts.node_double_jnc {
        let v = fc.joint_adjusted(&counts.gc_arena, bias_model, bias_correct);
        if v > 0.0 {
            final_dj.insert(k, v);
        }
    }
    final_dj
}

fn scatter_routed_nodes<G: std::borrow::Borrow<MultiGroupKey>>(
    routed_groups: &[(G, SmallVec<[f64; 3]>)],
    final_nodes: &mut FxHashMap<(u32, u16), f64>,
) {
    for (group, shares) in routed_groups {
        for (cand, &share) in group.borrow().iter_candidates().zip(shares.iter()) {
            if share <= 1e-9 {
                continue;
            }
            if cand.path_5p.len() == 1 {
                *final_nodes
                    .entry((cand.gene_id, cand.path_5p[0]))
                    .or_insert(0.0) += share;
            }
            if cand.path_3p.len() == 1 {
                let n = cand.path_3p[0];
                if !cand.path_5p.contains(&n) {
                    *final_nodes.entry((cand.gene_id, n)).or_insert(0.0) += share;
                }
            }
        }
    }
}

fn scatter_routed_edges<G: std::borrow::Borrow<MultiGroupKey>>(
    routed_groups: &[(G, SmallVec<[f64; 3]>)],
    final_edges: &mut FxHashMap<(u32, u16, u16), (f64, u32, u32)>,
    final_double_jnc: &mut FxHashMap<(u32, u16), f64>,
) {
    let mut seen_edges: SmallVec<[(u16, u16); 4]> = SmallVec::new();
    let mut seen_double: SmallVec<[u16; 2]> = SmallVec::new();
    for (group, shares) in routed_groups {
        for (cand, &share) in group.borrow().iter_candidates().zip(shares.iter()) {
            if share <= 1e-9 {
                continue;
            }
            seen_edges.clear();
            if cand.path_5p.len() > 1 {
                for win in cand.path_5p.windows(2) {
                    let ek = (win[0], win[1]);
                    seen_edges.push(ek);
                    let entry = final_edges
                        .entry((cand.gene_id, ek.0, ek.1))
                        .or_insert((0.0, 0, 0));
                    entry.0 += share;
                }
            }
            if cand.path_3p.len() > 1 {
                for win in cand.path_3p.windows(2) {
                    let ek = (win[0], win[1]);
                    if !seen_edges.contains(&ek) {
                        seen_edges.push(ek);
                        let entry = final_edges
                            .entry((cand.gene_id, ek.0, ek.1))
                            .or_insert((0.0, 0, 0));
                        entry.0 += share;
                    }
                }
            }
            if seen_edges.len() >= 2 {
                seen_double.clear();
                for &(u, mid) in &seen_edges {
                    if u < mid
                        && !seen_double.contains(&mid)
                        && seen_edges.iter().any(|&(s, w)| s == mid && mid < w)
                    {
                        seen_double.push(mid);
                        *final_double_jnc.entry((cand.gene_id, mid)).or_insert(0.0) += share;
                    }
                }
            }
        }
    }
}

/// Deterministic Stage 1 -> Stage 2 routing:
/// Returns finalized per-gene `(node_counts, edge_counts, node_double_jnc)` maps containing BOTH
/// uniquely-mapped counts (bias-adjusted if enabled) AND VBEM-resolved multi-mapper assignments!
pub fn route_multimappers_to_stage2(
    idx: &MmapIndex,
    counts: &SampleCounts,
    vbem: &VbemResult,
    bias_model: &BiasModel,
    bias_correct: bool,
) -> Stage2RoutedCounts {
    let multi_thread = rayon::current_num_threads() > 1;

    let (((mut final_nodes, mut final_edges), mut final_double_jnc), routed_groups) = if multi_thread {
        rayon::join(
            || {
                rayon::join(
                    || {
                        rayon::join(
                            || build_initial_nodes(counts, bias_model, bias_correct),
                            || build_initial_edges(counts, bias_model, bias_correct),
                        )
                    },
                    || build_initial_double_jnc(counts, bias_model, bias_correct),
                )
            },
            || {
                let mut routed: Vec<(&MultiGroupKey, SmallVec<[f64; 3]>)> = counts
                    .multi_groups
                    .par_iter()
                    .filter_map(|(group, fc)| {
                        let total_w = fc.joint_adjusted(&counts.gc_arena, bias_model, bias_correct);
                        if total_w <= 0.0 || group.is_empty() {
                            return None;
                        }
                        let shares = compute_group_shares(idx, group, total_w, vbem);
                        Some((group, shares))
                    })
                    .collect();
                routed.par_sort_unstable_by(|a, b| a.0.cmp_canonical(b.0));
                routed
            },
        )
    } else {
        let nodes = build_initial_nodes(counts, bias_model, bias_correct);
        let edges = build_initial_edges(counts, bias_model, bias_correct);
        let dj = build_initial_double_jnc(counts, bias_model, bias_correct);
        let mut routed: Vec<(&MultiGroupKey, SmallVec<[f64; 3]>)> = counts
            .multi_groups
            .iter()
            .filter_map(|(group, fc)| {
                let total_w = fc.joint_adjusted(&counts.gc_arena, bias_model, bias_correct);
                if total_w <= 0.0 || group.is_empty() {
                    return None;
                }
                let shares = compute_group_shares(idx, group, total_w, vbem);
                Some((group, shares))
            })
            .collect();
        routed.sort_unstable_by(|a, b| a.0.cmp_canonical(b.0));
        (((nodes, edges), dj), routed)
    };

    if multi_thread && routed_groups.len() >= 256 {
        rayon::join(
            || scatter_routed_nodes(&routed_groups, &mut final_nodes),
            || scatter_routed_edges(&routed_groups, &mut final_edges, &mut final_double_jnc),
        );
    } else {
        scatter_routed_nodes(&routed_groups, &mut final_nodes);
        scatter_routed_edges(&routed_groups, &mut final_edges, &mut final_double_jnc);
    }

    (final_nodes, final_edges, final_double_jnc)
}

/// By-value variant of [`route_multimappers_to_stage2`] that drains `node_counts`, `edge_counts`,
/// `node_double_jnc`, `multi_groups`, `gc_arena`, and `pos_arena` out of `counts`, freeing all
/// Stage-1 hash tables and arenas before Stage-2 event quantification begins. Bit-for-bit identical.
pub fn route_multimappers_to_stage2_owned(
    idx: &MmapIndex,
    counts: &mut SampleCounts,
    vbem: &VbemResult,
    bias_model: &BiasModel,
    bias_correct: bool,
) -> Stage2RoutedCounts {
    let node_counts = std::mem::take(&mut counts.node_counts);
    let edge_counts = std::mem::take(&mut counts.edge_counts);
    let node_double_jnc = std::mem::take(&mut counts.node_double_jnc);
    let multi_groups = std::mem::take(&mut counts.multi_groups);
    let gc_arena = std::mem::take(&mut counts.gc_arena);
    let pos_arena = std::mem::take(&mut counts.pos_arena);
    let multi_thread = rayon::current_num_threads() > 1;

    let gc_ref = gc_arena.as_slice();
    let pos_ref = pos_arena.as_slice();

    let build_nodes = |nc: FxHashMap<(u32, u16), crate::quant::shard::FeatureCount>| {
        let mut out: FxHashMap<(u32, u16), f64> =
            FxHashMap::with_capacity_and_hasher(nc.len(), Default::default());
        for (k, fc) in nc {
            let v = fc.joint_adjusted(gc_ref, bias_model, bias_correct);
            if v > 0.0 {
                out.insert(k, v);
            }
        }
        out
    };
    let build_edges = |ec: FxHashMap<(u32, u16, u16), crate::quant::shard::JunctionStats>| {
        let mut out: FxHashMap<(u32, u16, u16), (f64, u32, u32)> =
            FxHashMap::with_capacity_and_hasher(ec.len(), Default::default());
        for (k, jst) in ec {
            let v = jst.count.joint_adjusted(gc_ref, bias_model, bias_correct);
            if v > 0.0 {
                out.insert(k, (v, jst.distinct_positions(pos_ref), jst.max_stack(pos_ref)));
            }
        }
        out
    };
    let build_dj = |dj: FxHashMap<(u32, u16), crate::quant::shard::FeatureCount>| {
        let mut out: FxHashMap<(u32, u16), f64> =
            FxHashMap::with_capacity_and_hasher(dj.len(), Default::default());
        for (k, fc) in dj {
            let v = fc.joint_adjusted(gc_ref, bias_model, bias_correct);
            if v > 0.0 {
                out.insert(k, v);
            }
        }
        out
    };

    let (((mut final_nodes, mut final_edges), mut final_double_jnc), routed_groups) = if multi_thread {
        rayon::join(
            || {
                rayon::join(
                    || {
                        rayon::join(
                            || build_nodes(node_counts),
                            || build_edges(edge_counts),
                        )
                    },
                    || build_dj(node_double_jnc),
                )
            },
            || {
                let mut routed: Vec<(MultiGroupKey, SmallVec<[f64; 3]>)> = multi_groups
                    .into_par_iter()
                    .filter_map(|(group, fc)| {
                        let total_w = fc.joint_adjusted(gc_ref, bias_model, bias_correct);
                        if total_w <= 0.0 || group.is_empty() {
                            return None;
                        }
                        let shares = compute_group_shares(idx, &group, total_w, vbem);
                        Some((group, shares))
                    })
                    .collect();
                routed.par_sort_unstable_by(|a, b| a.0.cmp_canonical(&b.0));
                routed
            },
        )
    } else {
        let nodes = build_nodes(node_counts);
        let edges = build_edges(edge_counts);
        let dj = build_dj(node_double_jnc);
        let mut routed: Vec<(MultiGroupKey, SmallVec<[f64; 3]>)> = multi_groups
            .into_iter()
            .filter_map(|(group, fc)| {
                let total_w = fc.joint_adjusted(gc_ref, bias_model, bias_correct);
                if total_w <= 0.0 || group.is_empty() {
                    return None;
                }
                let shares = compute_group_shares(idx, &group, total_w, vbem);
                Some((group, shares))
            })
            .collect();
        routed.sort_unstable_by(|a, b| a.0.cmp_canonical(&b.0));
        (((nodes, edges), dj), routed)
    };
    drop(gc_arena);
    drop(pos_arena);

    if multi_thread && routed_groups.len() >= 256 {
        rayon::join(
            || scatter_routed_nodes(&routed_groups, &mut final_nodes),
            || scatter_routed_edges(&routed_groups, &mut final_edges, &mut final_double_jnc),
        );
    } else {
        scatter_routed_nodes(&routed_groups, &mut final_nodes);
        scatter_routed_edges(&routed_groups, &mut final_edges, &mut final_double_jnc);
    }

    (final_nodes, final_edges, final_double_jnc)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_weighted_ec_resolves_parent_over_shorter_paralog_and_serial_par_bit_identical() {
        // 1. Longer parent (tx 0, effL = 2000) vs shorter 1-mismatch paralog (tx 1, effL = 1200):
        //    Under unweighted ECs, shorter effL pulls counts to tx 1; with aux_w = [1.0, 0.05],
        //    VBEM must assign essentially 100% of counts to tx 0.
        let comp = ComponentGraph {
            tx_ids: vec![0, 1],
            uniq_counts: vec![0.0, 0.0],
            ec_members: vec![0, 1],
            n_unweighted_ecs: 0,
            weighted_member_base: 0,
            ec_aux_weights: vec![1.0f32, 0.05f32],
            ec_offsets: vec![0, 2],
            ec_counts: vec![1000.0],
            tx_ecs: Vec::new(),
            tx_ec_offsets: Vec::new(),
            tx_ec_unweighted_end: Vec::new(),
            tx_ec_aux_weights: Vec::new(),
            tx_w_offsets: Vec::new(),
        };
        let eff_lens = vec![2000.0, 1200.0];
        let cfg = VbemConfig::default();
        let mut scratch = SerialCompScratch::default();
        solve_single_component_serial(&comp, &eff_lens, &cfg, None, &mut scratch);
        assert!(
            scratch.x[0] > 999.0 && scratch.x[1] < 1.0,
            "weighted EC must resolve longer 0-mm parent over shorter 1-mm paralog: got {:?}",
            &scratch.x[..2]
        );

        // 2. Large mixed unweighted+weighted component (>= INTRA_PAR_MIN_TXS) must be 100% bit-identical
        //    between serial CSR solver and parallel CSC solver across both VBEM and MLE EM.
        let m = INTRA_PAR_MIN_TXS + 32;
        let tx_ids: Vec<u32> = (0..m as u32).collect();
        let mut uniq_counts = vec![0.0f64; m];
        let mut ec_members = Vec::new();
        let mut ec_aux_weights = Vec::new();
        let mut ec_offsets = vec![0usize];
        let mut ec_counts = Vec::new();
        let mut large_eff_lens = Vec::with_capacity(m);
        for (i, uniq_slot) in uniq_counts.iter_mut().enumerate() {
            large_eff_lens.push(500.0 + ((i % 7) as f64) * 250.0);
            if i % 5 == 0 {
                *uniq_slot = 10.0 + (i % 13) as f64;
            }
        }
        // Leading unweighted ECs (i % 3 == 2)
        for i in 0..(m - 1) {
            if i % 3 == 2 {
                ec_members.push(i as u32);
                ec_members.push((i + 1) as u32);
                ec_offsets.push(ec_members.len());
                ec_counts.push(25.0 + (i % 11) as f64);
            }
        }
        let n_unweighted_ecs = ec_counts.len();
        let weighted_member_base = ec_members.len();
        // Trailing weighted ECs (i % 3 != 2)
        for i in 0..(m - 1) {
            if i % 3 != 2 {
                ec_members.push(i as u32);
                ec_members.push((i + 1) as u32);
                let (w0, w1) = if i % 3 == 0 { (1.0f32, 0.05f32) } else { (0.35f32, 1.0f32) };
                ec_aux_weights.push(w0);
                ec_aux_weights.push(w1);
                ec_offsets.push(ec_members.len());
                ec_counts.push(25.0 + (i % 11) as f64);
            }
        }
        let mut big = ComponentGraph {
            tx_ids,
            uniq_counts,
            ec_members,
            n_unweighted_ecs,
            weighted_member_base,
            ec_aux_weights,
            ec_offsets,
            ec_counts,
            tx_ecs: Vec::new(),
            tx_ec_offsets: Vec::new(),
            tx_ec_unweighted_end: Vec::new(),
            tx_ec_aux_weights: Vec::new(),
            tx_w_offsets: Vec::new(),
        };
        big.build_csc();

        for use_em in [false, true] {
            let c = VbemConfig {
                use_em,
                ..VbemConfig::default()
            };
            let mut s = SerialCompScratch::default();
            let it_ser = solve_single_component_serial(&big, &large_eff_lens, &c, None, &mut s);
            let (x_par, it_par) = solve_single_component_par(&big, &large_eff_lens, &c, None, 4);
            assert_eq!(it_ser, it_par, "iter mismatch (use_em={use_em})");
            for i in 0..m {
                assert_eq!(
                    s.x[i].to_bits(),
                    x_par[i].to_bits(),
                    "bit mismatch at tx {i} (use_em={use_em}): ser={} par={}",
                    s.x[i],
                    x_par[i]
                );
            }
        }
    }
}
