//! Memory-bounded sparse per-worker `QuantShard` and deterministic wave-merged
//! `SampleCounts` (zero dense 650k-node allocations per thread/chunk).

use crate::align::paired::is_mate_compatible_with_tx;
use crate::align::{PairedAlignment, ReadAlignment};
use crate::index::MmapIndex;
use crate::quant::apa::ApaEndProfileAccum;
use crate::quant::bias::{BiasAccum, BiasModel, FeatureBias};
use crate::quant::fld::{quantize_frag_len_bin, FragLenAccum, FLD_EC_NONE_BIN};
use rustc_hash::FxHashMap;
use smallvec::SmallVec;

/// Per-read bias observation mode:
/// - `None`: `--biascorrect` disabled
/// - `Wave0`: exact `(hexamer, weight)` list accumulated during Wave 0 and collapsed immediately after Wave 0
/// - `Fast`: O(1) locked primer weight scalar + GC bin used on Waves 1..N
#[derive(Copy, Clone)]
pub enum ReadBiasObs<'a> {
    None,
    Wave0 {
        hexamers: &'a [u16],
        gc_bin: Option<usize>,
    },
    Fast {
        primer_w: Option<f64>,
        gc_bin: Option<usize>,
    },
}

/// Observed count + inline compact bias summary for a single node, edge, or equivalence class
/// (zero `Box`, zero `SmallVec` spills on Waves 1..N).
#[derive(Clone, Debug, Default)]
pub struct FeatureCount {
    pub raw: f64,
    pub bias: FeatureBias,
}

impl FeatureCount {
    #[inline]
    pub fn add(&mut self, weight: f64, bias_obs: ReadBiasObs<'_>) {
        self.raw += weight;
        match bias_obs {
            ReadBiasObs::None => {}
            ReadBiasObs::Wave0 { hexamers, gc_bin } => {
                self.bias.record_wave0(hexamers, gc_bin, weight as f32);
            }
            ReadBiasObs::Fast { primer_w, gc_bin } => {
                self.bias.record_fast(primer_w, gc_bin, weight);
            }
        }
    }

    #[inline]
    pub fn merge_from(&mut self, other: &Self) {
        self.raw += other.raw;
        self.bias.merge_from(&other.bias);
    }

    #[inline]
    pub fn merge_owned(&mut self, other: Self) {
        self.raw += other.raw;
        self.bias.merge_owned(other.bias);
    }

    #[inline]
    pub fn primer_adjusted(&self, model: &BiasModel, bias_correct: bool) -> f64 {
        if !bias_correct {
            return self.raw;
        }
        self.raw * self.bias.primer_factor(model)
    }

    #[inline]
    pub fn joint_adjusted(&self, model: &BiasModel, bias_correct: bool) -> f64 {
        if !bias_correct {
            return self.raw;
        }
        self.raw * self.bias.joint_factor(model)
    }
}

/// Per-junction count + MAJIQ-style position-diversity / PCR-stack tracker.
#[derive(Clone, Debug, Default)]
pub struct JunctionStats {
    pub count: FeatureCount,
    /// Sorted, deduplicated per-overhang read counts (`(left_overhang_u16, count)`), kept inline
    /// for `<= 4` positions. Sorted keys give O(1) `distinct_positions() == pos_counts.len()`
    /// across all overhang lengths (`0..=u16::MAX`) and O(L1 + L2) two-pointer merges without
    /// storing a redundant bitmask.
    pub pos_counts: SmallVec<[(u16, u32); 4]>,
    /// Count of raw reads (before VBEM/bias scaling) supporting this junction.
    pub raw_reads: u32,
}

impl JunctionStats {
    #[inline]
    pub fn record_overhang(&mut self, left_overhang: u32) {
        let pos = left_overhang.min(u16::MAX as u32) as u16;
        self.raw_reads = self.raw_reads.saturating_add(1);
        match self.pos_counts.binary_search_by_key(&pos, |e| e.0) {
            Ok(idx) => {
                self.pos_counts[idx].1 = self.pos_counts[idx].1.saturating_add(1);
            }
            Err(idx) => {
                self.pos_counts.insert(idx, (pos, 1));
            }
        }
    }

    fn merge_sorted_pos_counts(dst: &mut SmallVec<[(u16, u32); 4]>, src: &[(u16, u32)]) {
        if src.is_empty() {
            return;
        }
        if dst.is_empty() {
            dst.extend_from_slice(src);
            return;
        }
        // Fast O(L1 + L2) two-pointer merge; stays stack-inline when <= 4 distinct positions
        let mut merged: SmallVec<[(u16, u32); 4]> = SmallVec::new();
        let (mut i, mut j) = (0usize, 0usize);
        while i < dst.len() && j < src.len() {
            let (p1, c1) = dst[i];
            let (p2, c2) = src[j];
            if p1 < p2 {
                merged.push((p1, c1));
                i += 1;
            } else if p2 < p1 {
                merged.push((p2, c2));
                j += 1;
            } else {
                merged.push((p1, c1.saturating_add(c2)));
                i += 1;
                j += 1;
            }
        }
        if i < dst.len() {
            merged.extend_from_slice(&dst[i..]);
        }
        if j < src.len() {
            merged.extend_from_slice(&src[j..]);
        }
        *dst = merged;
    }

    pub fn merge_from(&mut self, other: &Self) {
        self.count.merge_from(&other.count);
        self.raw_reads = self.raw_reads.saturating_add(other.raw_reads);
        Self::merge_sorted_pos_counts(&mut self.pos_counts, &other.pos_counts);
    }

    pub fn merge_owned(&mut self, other: Self) {
        self.count.merge_owned(other.count);
        self.raw_reads = self.raw_reads.saturating_add(other.raw_reads);
        Self::merge_sorted_pos_counts(&mut self.pos_counts, &other.pos_counts);
    }

    #[inline]
    pub fn distinct_positions(&self) -> u32 {
        self.pos_counts.len() as u32
    }

    #[inline]
    pub fn max_stack(&self) -> u32 {
        self.pos_counts.iter().map(|&(_, c)| c).max().unwrap_or(0)
    }
}

/// One candidate alignment inside a multi-mapping read/pair group.
#[derive(Clone, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub struct MultiAlignCandidate {
    pub gene_id: u32,
    pub path_5p: SmallVec<[u16; 4]>,
    pub path_3p: SmallVec<[u16; 4]>, // empty for single-end reads
}

/// Deterministic key representing a set of equivalent multi-mapping alignment loci.
#[derive(Clone, Debug, Eq, PartialEq, Hash)]
pub struct MultiGroupKey {
    pub candidates: SmallVec<[MultiAlignCandidate; 3]>,
}

/// Canonical sorted weighted equivalence-class key: `(tx_id, score_drop, fl_bin)` per transcript,
/// where `score_drop = (best_score - cand_score).min(255)` (`0` = best) and `fl_bin` is the
/// 20-bp quantized fragment-length bin (`FLD_EC_NONE_BIN` when FLD weighting does not differentiate
/// members of this EC).
pub type WeightedEcKey = SmallVec<[(u32, u8, u8); 4]>;

/// Summary mapping counters emitted to `.map.gz`.
#[derive(Clone, Debug, Default)]
pub struct SampleMapStats {
    pub total_reads: u64,
    pub mapped_reads: u64,
    pub multimap_reads: u64,
    pub decoy_filtered_reads: u64,
    pub read_len_sum: u64,
    pub read_len_cnt: u64,
    /// Unique reads/pairs whose R1 aligned on the transcript sense strand (for strandedness QC).
    pub unique_r1_sense: u64,
    /// Unique reads/pairs whose R1 aligned on the transcript antisense strand (for strandedness QC).
    pub unique_r1_anti: u64,
    /// Mapped reads/pairs rescued via deferred verified raw-3' adapter/poly-G/dovetail rescue.
    pub adapter_rescued_reads: u64,
}

impl SampleMapStats {
    pub fn merge_from(&mut self, other: &Self) {
        self.total_reads += other.total_reads;
        self.mapped_reads += other.mapped_reads;
        self.multimap_reads += other.multimap_reads;
        self.decoy_filtered_reads += other.decoy_filtered_reads;
        self.read_len_sum += other.read_len_sum;
        self.read_len_cnt += other.read_len_cnt;
        self.unique_r1_sense += other.unique_r1_sense;
        self.unique_r1_anti += other.unique_r1_anti;
        self.adapter_rescued_reads += other.adapter_rescued_reads;
    }

    #[inline]
    pub fn mean_read_len(&self) -> f64 {
        if self.read_len_cnt == 0 {
            50.0
        } else {
            (self.read_len_sum as f64) / (self.read_len_cnt as f64)
        }
    }
}

/// Sparse per-worker shard accumulated during one parallel batch of reads.
/// Never allocates dense arrays over all 650k genomic nodes!
#[derive(Clone, Debug, Default)]
pub struct QuantShard {
    pub stats: SampleMapStats,
    pub fld: FragLenAccum,
    pub bias: BiasAccum,
    /// Uniquely-mapped single-node body counts: `(gene_id, node_id)` -> count.
    pub node_counts: FxHashMap<(u32, u16), FeatureCount>,
    /// Uniquely-mapped edge / splice-junction counts: `(gene_id, src_node, dst_node)` -> stats.
    pub edge_counts: FxHashMap<(u32, u16, u16), JunctionStats>,
    /// Per-node double-junction overlap counts: `(gene_id, node_id)` -> bias-tracked weight of
    /// single reads/fragments that simultaneously traversed BOTH an incoming linear edge `(u, node)`
    /// and an outgoing linear edge `(node, w)`, so `Total_Reads` and `Inf_Var` are not inflated
    /// 2x on ultra-short microexons.
    pub node_double_jnc: FxHashMap<(u32, u16), FeatureCount>,
    /// Transcript-level equivalence classes (sorted global `tx_idx`s) -> count.
    pub ec_counts: FxHashMap<SmallVec<[u32; 4]>, FeatureCount>,
    /// Rich weighted equivalence classes (only populated when alignment scores or per-transcript
    /// fragment-length bins differ across compatible transcripts) -> count.
    pub weighted_ec_counts: FxHashMap<WeightedEcKey, FeatureCount>,
    /// Multi-mapping read groups (resolved after Stage 1 VBEM and routed into Stage 2).
    pub multi_groups: FxHashMap<MultiGroupKey, FeatureCount>,
    /// Per-gene `(5'_quartile_reads, 3'_quartile_reads)` for expressed long (`>= 1000 bp`) genes.
    pub decay_quartiles: FxHashMap<u32, (u32, u32)>,
    /// Optional PAS-anchored terminal 3'-UTR segment counts: `(apa_gene_idx, seg_idx) -> weight`.
    /// Empty (zero allocation) unless `langur quant --apa` or `--pas` is enabled.
    pub apa_counts: FxHashMap<(u32, u8), f64>,
    /// Empirical 3'-end coverage profile `w(d_3')` accumulated from single-PAS calibration exons.
    pub apa_end_profile: ApaEndProfileAccum,
}

impl QuantShard {
    /// Lightweight shard for Waves 1..N (skips allocating 64 KB hexamer arrays in `BiasAccum`).
    pub fn new_gc_only() -> Self {
        Self {
            bias: BiasAccum::new_gc_only(),
            ..Self::default()
        }
    }

    /// Pre-sized shard for a chunk of `chunk_reads` reads/pairs (eliminates incremental FxHashMap rehashes).
    pub fn with_chunk_hint(gc_only: bool, chunk_reads: usize) -> Self {
        let est = (chunk_reads / 2).clamp(64, 16384);
        Self {
            stats: SampleMapStats::default(),
            fld: FragLenAccum::default(),
            bias: if gc_only {
                BiasAccum::new_gc_only()
            } else {
                BiasAccum::default()
            },
            node_counts: FxHashMap::with_capacity_and_hasher(est, Default::default()),
            edge_counts: FxHashMap::with_capacity_and_hasher(est, Default::default()),
            node_double_jnc: FxHashMap::with_capacity_and_hasher((est / 8).clamp(16, 2048), Default::default()),
            ec_counts: FxHashMap::with_capacity_and_hasher(est, Default::default()),
            weighted_ec_counts: FxHashMap::with_capacity_and_hasher(est / 4, Default::default()),
            multi_groups: FxHashMap::with_capacity_and_hasher(est / 8, Default::default()),
            decay_quartiles: FxHashMap::with_capacity_and_hasher((est / 4).clamp(32, 4096), Default::default()),
            apa_counts: FxHashMap::default(),
            apa_end_profile: ApaEndProfileAccum::default(),
        }
    }

    pub fn clear(&mut self) {
        self.stats = SampleMapStats::default();
        self.fld = FragLenAccum::default();
        self.bias = BiasAccum::default();
        self.node_counts.clear();
        self.edge_counts.clear();
        self.node_double_jnc.clear();
        self.ec_counts.clear();
        self.weighted_ec_counts.clear();
        self.multi_groups.clear();
        self.decay_quartiles.clear();
        self.apa_counts.clear();
        self.apa_end_profile.clear();
    }

    /// Collapse Wave 0 exact hexamer vectors into scalar `(primer_weighted, primer_den)`
    /// using the deterministically finalized Wave 0 `primer_weight`, freeing all hexamer heap memory.
    pub fn collapse_wave0_hexamers(&mut self, primer_weight: &[f64]) {
        for fc in self.node_counts.values_mut() {
            fc.bias.collapse_wave0(primer_weight);
        }
        for jst in self.edge_counts.values_mut() {
            jst.count.bias.collapse_wave0(primer_weight);
        }
        for fc in self.node_double_jnc.values_mut() {
            fc.bias.collapse_wave0(primer_weight);
        }
        for fc in self.ec_counts.values_mut() {
            fc.bias.collapse_wave0(primer_weight);
        }
        for fc in self.weighted_ec_counts.values_mut() {
            fc.bias.collapse_wave0(primer_weight);
        }
        for fc in self.multi_groups.values_mut() {
            fc.bias.collapse_wave0(primer_weight);
        }
    }

    /// Record a uniquely mapped single-end read alignment into this sparse shard.
    pub fn record_single_unique(
        &mut self,
        idx: &MmapIndex,
        aln: &ReadAlignment,
        bias_obs: ReadBiasObs<'_>,
    ) {
        record_decay_quartile(idx, aln, &mut self.decay_quartiles);
        record_single_path_into_nodes_edges(
            aln,
            1.0,
            bias_obs,
            &mut self.node_counts,
            &mut self.edge_counts,
            &mut self.node_double_jnc,
        );

        let compat = compatible_txs_for_single(idx, aln);
        if !compat.is_empty() {
            self.ec_counts.entry(compat).or_default().add(1.0, bias_obs);
        }
    }

    /// Record a uniquely mapped concordant paired-end alignment into this sparse shard
    /// (reusing `pa.compat_txs` already computed during fragment-length validation).
    pub fn record_paired_unique(
        &mut self,
        idx: &MmapIndex,
        pa: &PairedAlignment,
        bias_obs: ReadBiasObs<'_>,
    ) {
        if let Some(fl) = pa.frag_len {
            if !pa.mate_5p.has_circ && !pa.mate_3p.has_circ {
                self.fld.record(fl);
            }
        }
        record_decay_quartile(idx, &pa.mate_5p, &mut self.decay_quartiles);
        record_decay_quartile(idx, &pa.mate_3p, &mut self.decay_quartiles);

        // Record edges/nodes from both mates (avoiding double-counting an identical overlapping segment)
        record_paired_paths_into_nodes_edges(
            &pa.mate_5p,
            &pa.mate_3p,
            1.0,
            bias_obs,
            &mut self.node_counts,
            &mut self.edge_counts,
            &mut self.node_double_jnc,
        );

        if !pa.compat_txs.is_empty() {
            if !pa.compat_flens.is_empty()
                && pa.compat_flens.len() == pa.compat_txs.len()
                && pa.compat_txs.len() > 1
            {
                let first_bin = quantize_frag_len_bin(pa.compat_flens[0] as u32);
                let mut any_diff = false;
                let mut wkey: WeightedEcKey = SmallVec::with_capacity(pa.compat_txs.len());
                for (&tid, &fl) in pa.compat_txs.iter().zip(pa.compat_flens.iter()) {
                    let b = quantize_frag_len_bin(fl as u32);
                    if b != first_bin {
                        any_diff = true;
                    }
                    wkey.push((tid, 0, b));
                }
                if any_diff {
                    self.weighted_ec_counts
                        .entry(wkey)
                        .or_default()
                        .add(1.0, bias_obs);
                } else if let Some(entry) = self.ec_counts.get_mut(&pa.compat_txs) {
                    entry.add(1.0, bias_obs);
                } else {
                    let mut fc = FeatureCount::default();
                    fc.add(1.0, bias_obs);
                    self.ec_counts.insert(pa.compat_txs.clone(), fc);
                }
            } else if let Some(entry) = self.ec_counts.get_mut(&pa.compat_txs) {
                entry.add(1.0, bias_obs);
            } else {
                let mut fc = FeatureCount::default();
                fc.add(1.0, bias_obs);
                self.ec_counts.insert(pa.compat_txs.clone(), fc);
            }
        }
    }

    /// Record a multi-mapping single-end read (`alns.len() >= 2`).
    pub fn record_single_multi(
        &mut self,
        idx: &MmapIndex,
        alns: &[ReadAlignment],
        bias_obs: ReadBiasObs<'_>,
    ) {
        let mut cands: SmallVec<[MultiAlignCandidate; 3]> = SmallVec::with_capacity(alns.len());
        let mut entries: WeightedEcKey = SmallVec::new();
        let mut all_have_anno = true;
        let best_score = alns.iter().map(|a| a.score).max().unwrap_or(0);

        for a in alns {
            cands.push(MultiAlignCandidate {
                gene_id: a.gene_id,
                path_5p: a.node_path(),
                path_3p: SmallVec::new(),
            });
            let txs = compatible_txs_for_single(idx, a);
            if txs.is_empty() {
                all_have_anno = false;
            } else {
                let ds = best_score.saturating_sub(a.score).clamp(0, 255) as u8;
                for tid in txs {
                    entries.push((tid, ds, FLD_EC_NONE_BIN));
                }
            }
        }
        cands.sort_unstable();
        cands.dedup();

        self.multi_groups
            .entry(MultiGroupKey { candidates: cands })
            .or_default()
            .add(1.0, bias_obs);

        if all_have_anno && !entries.is_empty() {
            entries.sort_unstable();
            entries.dedup_by_key(|e| e.0);
            let min_ds = entries.iter().map(|e| e.1).min().unwrap_or(0);
            if min_ds > 0 {
                for e in &mut entries {
                    e.1 -= min_ds;
                }
            }
            let any_ds = entries.len() > 1 && entries.iter().any(|e| e.1 > 0);
            if any_ds {
                self.weighted_ec_counts
                    .entry(entries)
                    .or_default()
                    .add(1.0, bias_obs);
            } else {
                let union_txs: SmallVec<[u32; 4]> = entries.iter().map(|e| e.0).collect();
                self.ec_counts
                    .entry(union_txs)
                    .or_default()
                    .add(1.0, bias_obs);
            }
        }
    }

    /// Record a multi-mapping paired-end read pair (`pairs.len() >= 2`),
    /// reusing precomputed `p.compat_txs` and `p.compat_flens` with zero redundant transcript scans.
    pub fn record_paired_multi(
        &mut self,
        pairs: &[PairedAlignment],
        bias_obs: ReadBiasObs<'_>,
    ) {
        let mut cands: SmallVec<[MultiAlignCandidate; 3]> = SmallVec::with_capacity(pairs.len());
        let mut entries: WeightedEcKey = SmallVec::new();
        let mut all_have_anno = true;
        let best_score = pairs.iter().map(|p| p.score).max().unwrap_or(0);

        for p in pairs {
            cands.push(MultiAlignCandidate {
                gene_id: p.gene_id,
                path_5p: p.mate_5p.node_path(),
                path_3p: p.mate_3p.node_path(),
            });
            if p.compat_txs.is_empty() {
                all_have_anno = false;
            } else {
                let ds = best_score.saturating_sub(p.score).clamp(0, 255) as u8;
                if !p.compat_flens.is_empty() && p.compat_flens.len() == p.compat_txs.len() {
                    for (&tid, &fl) in p.compat_txs.iter().zip(p.compat_flens.iter()) {
                        entries.push((tid, ds, quantize_frag_len_bin(fl as u32)));
                    }
                } else {
                    let uniform_bin = p
                        .frag_len
                        .map_or(FLD_EC_NONE_BIN, quantize_frag_len_bin);
                    for &tid in &p.compat_txs {
                        entries.push((tid, ds, uniform_bin));
                    }
                }
            }
        }
        cands.sort_unstable();
        cands.dedup();

        self.multi_groups
            .entry(MultiGroupKey { candidates: cands })
            .or_default()
            .add(1.0, bias_obs);

        if all_have_anno && !entries.is_empty() {
            entries.sort_unstable();
            entries.dedup_by_key(|e| e.0);
            let min_ds = entries.iter().map(|e| e.1).min().unwrap_or(0);
            if min_ds > 0 {
                for e in &mut entries {
                    e.1 -= min_ds;
                }
            }
            let any_none_fl = entries.iter().any(|e| e.2 == FLD_EC_NONE_BIN);
            let first_fl = entries[0].2;
            let any_fl_diff =
                !any_none_fl && entries.len() > 1 && entries.iter().any(|e| e.2 != first_fl);
            if !any_fl_diff {
                for e in &mut entries {
                    e.2 = FLD_EC_NONE_BIN;
                }
            }
            let any_ds = entries.len() > 1 && entries.iter().any(|e| e.1 > 0);
            if any_ds || any_fl_diff {
                self.weighted_ec_counts
                    .entry(entries)
                    .or_default()
                    .add(1.0, bias_obs);
            } else {
                let union_txs: SmallVec<[u32; 4]> = entries.iter().map(|e| e.0).collect();
                self.ec_counts
                    .entry(union_txs)
                    .or_default()
                    .add(1.0, bias_obs);
            }
        }
    }

    /// Deterministically merge `other` into `self` by value (zero key cloning, used for parallel
    /// binary-tree wave reduction).
    pub fn merge_from(&mut self, other: QuantShard) {
        self.stats.merge_from(&other.stats);
        self.fld.merge_from(&other.fld);
        self.bias.merge_from(&other.bias);
        for (k, v) in other.node_counts {
            use std::collections::hash_map::Entry;
            match self.node_counts.entry(k) {
                Entry::Occupied(mut e) => e.get_mut().merge_owned(v),
                Entry::Vacant(e) => {
                    e.insert(v);
                }
            }
        }
        for (k, v) in other.edge_counts {
            use std::collections::hash_map::Entry;
            match self.edge_counts.entry(k) {
                Entry::Occupied(mut e) => e.get_mut().merge_owned(v),
                Entry::Vacant(e) => {
                    e.insert(v);
                }
            }
        }
        for (k, v) in other.node_double_jnc {
            use std::collections::hash_map::Entry;
            match self.node_double_jnc.entry(k) {
                Entry::Occupied(mut e) => e.get_mut().merge_owned(v),
                Entry::Vacant(e) => {
                    e.insert(v);
                }
            }
        }
        for (k, v) in other.ec_counts {
            use std::collections::hash_map::Entry;
            match self.ec_counts.entry(k) {
                Entry::Occupied(mut e) => e.get_mut().merge_owned(v),
                Entry::Vacant(e) => {
                    e.insert(v);
                }
            }
        }
        for (k, v) in other.weighted_ec_counts {
            use std::collections::hash_map::Entry;
            match self.weighted_ec_counts.entry(k) {
                Entry::Occupied(mut e) => e.get_mut().merge_owned(v),
                Entry::Vacant(e) => {
                    e.insert(v);
                }
            }
        }
        for (k, v) in other.multi_groups {
            use std::collections::hash_map::Entry;
            match self.multi_groups.entry(k) {
                Entry::Occupied(mut e) => e.get_mut().merge_owned(v),
                Entry::Vacant(e) => {
                    e.insert(v);
                }
            }
        }
        for (gid, (q5, q3)) in other.decay_quartiles {
            let e = self.decay_quartiles.entry(gid).or_insert((0, 0));
            e.0 = e.0.saturating_add(q5);
            e.1 = e.1.saturating_add(q3);
        }
        for (k, v) in other.apa_counts {
            *self.apa_counts.entry(k).or_insert(0.0) += v;
        }
        self.apa_end_profile.merge_from(&other.apa_end_profile);
    }
}

/// Global merged sparse counts for one sample (assembled deterministically across waves).
#[derive(Clone, Debug, Default)]
pub struct SampleCounts {
    pub stats: SampleMapStats,
    pub fld: FragLenAccum,
    pub bias: BiasAccum,
    pub node_counts: FxHashMap<(u32, u16), FeatureCount>,
    pub edge_counts: FxHashMap<(u32, u16, u16), JunctionStats>,
    pub node_double_jnc: FxHashMap<(u32, u16), FeatureCount>,
    pub ec_counts: FxHashMap<SmallVec<[u32; 4]>, FeatureCount>,
    pub weighted_ec_counts: FxHashMap<WeightedEcKey, FeatureCount>,
    pub multi_groups: FxHashMap<MultiGroupKey, FeatureCount>,
    pub decay_quartiles: FxHashMap<u32, (u32, u32)>,
    pub apa_counts: FxHashMap<(u32, u8), f64>,
    pub apa_end_profile: ApaEndProfileAccum,
}

impl SampleCounts {
    /// Pre-size global sample tables from index dimensions so the background merger thread
    /// avoids expensive multi-hundred-thousand-entry rehashes across waves.
    pub fn with_index_capacity(idx: &MmapIndex) -> Self {
        let n_nodes = (idx.nodes().len() / 2).clamp(256, 300_000);
        let n_edges = idx.anno_junctions().len().clamp(256, 300_000);
        let n_ecs = (idx.transcripts().len() * 2).clamp(256, 350_000);
        Self {
            stats: SampleMapStats::default(),
            fld: FragLenAccum::default(),
            bias: BiasAccum::default(),
            node_counts: FxHashMap::with_capacity_and_hasher(n_nodes, Default::default()),
            edge_counts: FxHashMap::with_capacity_and_hasher(n_edges, Default::default()),
            node_double_jnc: FxHashMap::with_capacity_and_hasher(
                (n_nodes / 8).clamp(64, 65_536),
                Default::default(),
            ),
            ec_counts: FxHashMap::with_capacity_and_hasher(n_ecs, Default::default()),
            weighted_ec_counts: FxHashMap::with_capacity_and_hasher(
                (n_ecs / 4).clamp(64, 131_072),
                Default::default(),
            ),
            multi_groups: FxHashMap::with_capacity_and_hasher(
                (n_nodes / 8).clamp(64, 65_536),
                Default::default(),
            ),
            decay_quartiles: FxHashMap::with_capacity_and_hasher(
                (idx.genes().len() / 4).clamp(64, 32_768),
                Default::default(),
            ),
            apa_counts: FxHashMap::default(),
            apa_end_profile: ApaEndProfileAccum::default(),
        }
    }

    pub fn merge_shard(&mut self, shard: QuantShard) {
        self.stats.merge_from(&shard.stats);
        self.fld.merge_from(&shard.fld);
        self.bias.merge_from(&shard.bias);
        for (k, v) in shard.node_counts {
            use std::collections::hash_map::Entry;
            match self.node_counts.entry(k) {
                Entry::Occupied(mut e) => e.get_mut().merge_owned(v),
                Entry::Vacant(e) => {
                    e.insert(v);
                }
            }
        }
        for (k, v) in shard.edge_counts {
            use std::collections::hash_map::Entry;
            match self.edge_counts.entry(k) {
                Entry::Occupied(mut e) => e.get_mut().merge_owned(v),
                Entry::Vacant(e) => {
                    e.insert(v);
                }
            }
        }
        for (k, v) in shard.node_double_jnc {
            use std::collections::hash_map::Entry;
            match self.node_double_jnc.entry(k) {
                Entry::Occupied(mut e) => e.get_mut().merge_owned(v),
                Entry::Vacant(e) => {
                    e.insert(v);
                }
            }
        }
        for (k, v) in shard.ec_counts {
            use std::collections::hash_map::Entry;
            match self.ec_counts.entry(k) {
                Entry::Occupied(mut e) => e.get_mut().merge_owned(v),
                Entry::Vacant(e) => {
                    e.insert(v);
                }
            }
        }
        for (k, v) in shard.weighted_ec_counts {
            use std::collections::hash_map::Entry;
            match self.weighted_ec_counts.entry(k) {
                Entry::Occupied(mut e) => e.get_mut().merge_owned(v),
                Entry::Vacant(e) => {
                    e.insert(v);
                }
            }
        }
        for (k, v) in shard.multi_groups {
            use std::collections::hash_map::Entry;
            match self.multi_groups.entry(k) {
                Entry::Occupied(mut e) => e.get_mut().merge_owned(v),
                Entry::Vacant(e) => {
                    e.insert(v);
                }
            }
        }
        for (gid, (q5, q3)) in shard.decay_quartiles {
            let e = self.decay_quartiles.entry(gid).or_insert((0, 0));
            e.0 = e.0.saturating_add(q5);
            e.1 = e.1.saturating_add(q3);
        }
        for (k, v) in shard.apa_counts {
            *self.apa_counts.entry(k).or_insert(0.0) += v;
        }
        self.apa_end_profile.merge_from(&shard.apa_end_profile);
    }
}

/// Record a read's 5'-quartile vs. 3'-quartile position in 5'->3' transcript sense coordinates
/// for long genes (`seq_len >= 1000` and `mean_tx_len >= 1000.0`) with O(1) integer math.
#[inline]
fn record_decay_quartile(
    idx: &MmapIndex,
    aln: &ReadAlignment,
    quartiles: &mut FxHashMap<u32, (u32, u32)>,
) {
    if aln.segs.is_empty() || aln.has_circ {
        return;
    }
    let g = &idx.genes()[aln.gene_id as usize];
    if g.seq_len < 1000 || g.mean_tx_len < 1000.0 {
        return;
    }
    let nodes = idx.gene_nodes(aln.gene_id);
    let seg = &aln.segs[0];
    let Some(nd) = nodes.get(seg.node_id as usize) else {
        return;
    };
    let pos = nd
        .gene_seq_offset
        .saturating_add(seg.node_offset)
        .saturating_add(seg.ref_len / 2);
    let q = g.seq_len / 4;
    if pos < q {
        let e = quartiles.entry(aln.gene_id).or_insert((0, 0));
        e.0 = e.0.saturating_add(1);
    } else if pos >= g.seq_len - q {
        let e = quartiles.entry(aln.gene_id).or_insert((0, 0));
        e.1 = e.1.saturating_add(1);
    }
}

/// Record a single mate's node/edge counts + exact junction left-overhang diversity
/// + per-node double-junction overlap counts for multi-junction reads (`segs.len() >= 3`).
fn record_single_path_into_nodes_edges(
    aln: &ReadAlignment,
    weight: f64,
    bias_obs: ReadBiasObs<'_>,
    node_counts: &mut FxHashMap<(u32, u16), FeatureCount>,
    edge_counts: &mut FxHashMap<(u32, u16, u16), JunctionStats>,
    node_double_jnc: &mut FxHashMap<(u32, u16), FeatureCount>,
) {
    if aln.segs.is_empty() {
        return;
    }
    if aln.segs.len() == 1 {
        node_counts
            .entry((aln.gene_id, aln.segs[0].node_id))
            .or_default()
            .add(weight, bias_obs);
    } else {
        let mut cum_read_pos: u32 = 0;
        for win in aln.segs.windows(2) {
            cum_read_pos += win[0].read_len;
            let u = win[0].node_id;
            let v = win[1].node_id;
            let jst = edge_counts.entry((aln.gene_id, u, v)).or_default();
            jst.count.add(weight, bias_obs);
            jst.record_overhang(cum_read_pos);
        }
        if aln.segs.len() >= 3 {
            for tri in aln.segs.windows(3) {
                let u = tri[0].node_id;
                let mid = tri[1].node_id;
                let w = tri[2].node_id;
                if u < mid && mid < w {
                    node_double_jnc
                        .entry((aln.gene_id, mid))
                        .or_default()
                        .add(weight, bias_obs);
                }
            }
        }
    }
}

/// Record paired mates into node/edge counts cleanly (matching Whippet 2's subset check so
/// overlapping mates don't double-count the same node or junction), plus per-node double-junction
/// overlap counts whenever a single fragment spans both an incoming and outgoing linear edge of a node.
#[allow(clippy::too_many_arguments)]
fn record_paired_paths_into_nodes_edges(
    m5: &ReadAlignment,
    m3: &ReadAlignment,
    weight: f64,
    bias_obs: ReadBiasObs<'_>,
    node_counts: &mut FxHashMap<(u32, u16), FeatureCount>,
    edge_counts: &mut FxHashMap<(u32, u16, u16), JunctionStats>,
    node_double_jnc: &mut FxHashMap<(u32, u16), FeatureCount>,
) {
    // If both mates map to the exact same single node, count the pair once (like Whippet2)
    if m5.segs.len() == 1 && m3.segs.len() == 1 && m5.segs[0].node_id == m3.segs[0].node_id {
        node_counts
            .entry((m5.gene_id, m5.segs[0].node_id))
            .or_default()
            .add(weight, bias_obs);
        return;
    }

    // Track edges already counted by mate_5p so an overlapping mate_3p spanning the exact same
    // splice junction doesn't double-count that junction for one fragment!
    let mut seen_edges: SmallVec<[(u16, u16); 4]> = SmallVec::new();
    let mut seen_nodes: SmallVec<[u16; 2]> = SmallVec::new();

    if m5.segs.len() == 1 {
        let n = m5.segs[0].node_id;
        seen_nodes.push(n);
        node_counts
            .entry((m5.gene_id, n))
            .or_default()
            .add(weight, bias_obs);
    } else {
        let mut cum = 0u32;
        for win in m5.segs.windows(2) {
            cum += win[0].read_len;
            let key = (win[0].node_id, win[1].node_id);
            seen_edges.push(key);
            let jst = edge_counts.entry((m5.gene_id, key.0, key.1)).or_default();
            jst.count.add(weight, bias_obs);
            jst.record_overhang(cum);
        }
    }

    if m3.segs.len() == 1 {
        let n = m3.segs[0].node_id;
        // Count mate_3p's node if not already covered by mate_5p's segments
        if !seen_nodes.contains(&n) && !m5.segs.iter().any(|s| s.node_id == n) {
            node_counts
                .entry((m3.gene_id, n))
                .or_default()
                .add(weight, bias_obs);
        }
    } else {
        let mut cum = 0u32;
        for win in m3.segs.windows(2) {
            cum += win[0].read_len;
            let key = (win[0].node_id, win[1].node_id);
            if !seen_edges.contains(&key) {
                seen_edges.push(key);
                let jst = edge_counts.entry((m3.gene_id, key.0, key.1)).or_default();
                jst.count.add(weight, bias_obs);
                jst.record_overhang(cum);
            }
        }
    }

    if seen_edges.len() >= 2 {
        let mut seen_double: SmallVec<[u16; 2]> = SmallVec::new();
        for &(u, mid) in &seen_edges {
            if u < mid
                && !seen_double.contains(&mid)
                && seen_edges.iter().any(|&(s, w)| s == mid && mid < w)
            {
                seen_double.push(mid);
                node_double_jnc
                    .entry((m5.gene_id, mid))
                    .or_default()
                    .add(weight, bias_obs);
            }
        }
    }
}

/// Find sorted global `tx_idx` values of all annotated transcripts compatible with a single alignment.
pub fn compatible_txs_for_single(idx: &MmapIndex, aln: &ReadAlignment) -> SmallVec<[u32; 4]> {
    let g = &idx.genes()[aln.gene_id as usize];
    let tx_off = g.tx_offset as usize;
    let num_tx = g.num_tx as usize;
    let mut out = SmallVec::new();
    if num_tx == 0 || aln.segs.is_empty() {
        return out;
    }
    if num_tx <= 64 {
        let node_masks = idx.gene_node_tx_masks(aln.gene_id);
        let mut mask = u64::MAX;
        for seg in &aln.segs {
            mask &= node_masks[seg.node_id as usize];
        }
        if aln.segs.len() == 1 {
            while mask != 0 {
                let rel = mask.trailing_zeros() as usize;
                mask &= mask - 1;
                out.push((tx_off + rel) as u32);
            }
        } else {
            while mask != 0 {
                let rel = mask.trailing_zeros() as usize;
                mask &= mask - 1;
                let tid = tx_off + rel;
                if is_mate_compatible_with_tx(aln, idx.transcript_nodes(tid)) {
                    out.push(tid as u32);
                }
            }
        }
        return out;
    }
    for rel in 0..num_tx {
        let tid = tx_off + rel;
        if is_mate_compatible_with_tx(aln, idx.transcript_nodes(tid)) {
            out.push(tid as u32);
        }
    }
    out
}

/// Find global `tx_idx` values compatible with a `MultiAlignCandidate` (used during Stage 1 -> Stage 2 routing).
pub fn compatible_txs_for_candidate(idx: &MmapIndex, cand: &MultiAlignCandidate) -> SmallVec<[u32; 4]> {
    let g = &idx.genes()[cand.gene_id as usize];
    let tx_off = g.tx_offset as usize;
    let num_tx = g.num_tx as usize;
    let mut out = SmallVec::new();
    if num_tx == 0 || cand.path_5p.is_empty() {
        return out;
    }
    if num_tx <= 64 {
        let node_masks = idx.gene_node_tx_masks(cand.gene_id);
        let mut mask = u64::MAX;
        for &nid in &cand.path_5p {
            mask &= node_masks[nid as usize];
        }
        for &nid in &cand.path_3p {
            mask &= node_masks[nid as usize];
        }
        if cand.path_5p.len() == 1 && cand.path_3p.len() <= 1 {
            while mask != 0 {
                let rel = mask.trailing_zeros() as usize;
                mask &= mask - 1;
                out.push((tx_off + rel) as u32);
            }
        } else {
            while mask != 0 {
                let rel = mask.trailing_zeros() as usize;
                mask &= mask - 1;
                let tid = tx_off + rel;
                let tnodes = idx.transcript_nodes(tid);
                let ok5 = is_node_path_compatible(&cand.path_5p, tnodes);
                let ok3 = cand.path_3p.is_empty() || is_node_path_compatible(&cand.path_3p, tnodes);
                if ok5 && ok3 {
                    out.push(tid as u32);
                }
            }
        }
        return out;
    }
    for rel in 0..num_tx {
        let tid = tx_off + rel;
        let tnodes = idx.transcript_nodes(tid);
        let ok5 = is_node_path_compatible(&cand.path_5p, tnodes);
        let ok3 = cand.path_3p.is_empty() || is_node_path_compatible(&cand.path_3p, tnodes);
        if ok5 && ok3 {
            out.push(tid as u32);
        }
    }
    out
}

#[inline]
pub fn is_node_path_compatible(path: &[u16], tx_nodes: &[u16]) -> bool {
    if path.is_empty() {
        return false;
    }
    let Ok(mut prev) = tx_nodes.binary_search(&path[0]) else {
        return false;
    };
    for &nid in &path[1..] {
        let next = prev + 1;
        if next >= tx_nodes.len() || tx_nodes[next] != nid {
            return false;
        }
        prev = next;
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_junction_stats_overhangs_above_63_stay_distinct() {
        let mut js = JunctionStats::default();
        // 20 reads with 150 bp geometry and left overhangs 65..85 (previously all clamped to 63!)
        for ov in 65u32..85u32 {
            js.record_overhang(ov);
        }
        assert_eq!(js.distinct_positions(), 20);
        assert_eq!(js.max_stack(), 1);

        // Merge across shards preserves exact unclamped positions
        let mut js2 = JunctionStats::default();
        js2.record_overhang(70);
        js2.record_overhang(120);
        js.merge_from(&js2);
        assert_eq!(js.distinct_positions(), 21);
        assert_eq!(js.max_stack(), 2);

        // Overhang >= 256 bp (e.g. 2x300 bp reads) also stays distinct and sorted
        let mut js_long = JunctionStats::default();
        js_long.record_overhang(280);
        js_long.record_overhang(10);
        js_long.record_overhang(280);
        assert_eq!(js_long.distinct_positions(), 2);
        assert_eq!(js_long.max_stack(), 2);
        js.merge_owned(js_long);
        assert_eq!(js.distinct_positions(), 23);
        assert!(js.pos_counts.windows(2).all(|w| w[0].0 < w[1].0));
    }
}
