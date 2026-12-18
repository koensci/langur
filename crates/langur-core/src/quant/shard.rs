//! Memory-bounded sparse per-worker `QuantShard` and deterministic wave-merged
//! `SampleCounts` (zero dense 650k-node allocations per thread/chunk).

use crate::align::paired::is_mate_compatible_with_tx;
use crate::align::{PairedAlignment, ReadAlignment};
use crate::index::MmapIndex;
use crate::quant::apa::ApaEndProfileAccum;
use crate::quant::bias::{BiasAccum, BiasModel, FeatureBias, GcArena};
use crate::quant::fld::{quantize_frag_len_bin, FragLenAccum, FLD_EC_NONE_BIN};
use crate::quant::forensic::ForensicAccum;
use rustc_hash::FxHashMap;
use smallvec::SmallVec;
use std::cmp::Ordering;

/// Arena storing sorted, deduplicated `(left_overhang_u16, count)` lists for junctions that
/// observe `>= 3` distinct overhang positions (or 2 positions with count `> 32,767`).
pub type PosArena = Vec<Vec<(u16, u32)>>;

const POS_TAG_SHIFT: u32 = 62;
const POS_TAG_EMPTY: u64 = 0;
const POS_TAG_ONE: u64 = 1;
const POS_TAG_TWO: u64 = 2;
const POS_TAG_ARENA: u64 = 3;
const POS_TWO_MAX_CNT: u32 = 0x7FFF; // 15 bits = 32,767

/// Compact 8-byte overhang position-diversity tracker packed inline inside [`JunctionStats`]:
/// - `0b00`: empty (0 overhangs)
/// - `0b01`: 1 distinct overhang `(p0: u16, c0: u32)` inline (handles 100% of singletons & PCR stacks)
/// - `0b10`: 2 distinct overhangs sorted `p0 < p1` with counts `<= 32,767` inline
/// - `0b11`: index into shard-local [`PosArena`] (`Vec<Vec<(u16, u32)>>`) for `>= 3` distinct overhangs
#[derive(Copy, Clone, Debug, Default, Eq, PartialEq)]
pub struct PosSlot(u64);

/// Read-only view over a [`PosSlot`]'s sorted `(overhang, count)` pairs without allocation.
pub enum PosSlice<'a> {
    Empty,
    Inline([(u16, u32); 2], usize),
    Arena(&'a [(u16, u32)]),
}

impl<'a> PosSlice<'a> {
    #[inline]
    pub fn as_slice(&self) -> &[(u16, u32)] {
        match self {
            Self::Empty => &[],
            Self::Inline(arr, n) => &arr[..*n],
            Self::Arena(s) => s,
        }
    }
}

impl PosSlot {
    #[inline]
    fn tag(self) -> u64 {
        self.0 >> POS_TAG_SHIFT
    }

    #[inline]
    fn pack_one(p0: u16, c0: u32) -> Self {
        Self((POS_TAG_ONE << POS_TAG_SHIFT) | (p0 as u64) | ((c0 as u64) << 16))
    }

    #[inline]
    fn pack_two(p0: u16, c0: u32, p1: u16, c1: u32) -> Self {
        debug_assert!(p0 < p1 && c0 <= POS_TWO_MAX_CNT && c1 <= POS_TWO_MAX_CNT);
        Self(
            (POS_TAG_TWO << POS_TAG_SHIFT)
                | (p0 as u64)
                | ((c0 as u64) << 16)
                | ((p1 as u64) << 31)
                | ((c1 as u64) << 47),
        )
    }

    #[inline]
    fn pack_arena(idx: usize) -> Self {
        Self((POS_TAG_ARENA << POS_TAG_SHIFT) | (idx as u64))
    }

    #[inline]
    fn unpack_one(self) -> (u16, u32) {
        let p0 = (self.0 & 0xFFFF) as u16;
        let c0 = ((self.0 >> 16) & 0xFFFF_FFFF) as u32;
        (p0, c0)
    }

    #[inline]
    fn unpack_two(self) -> (u16, u32, u16, u32) {
        let p0 = (self.0 & 0xFFFF) as u16;
        let c0 = ((self.0 >> 16) & 0x7FFF) as u32;
        let p1 = ((self.0 >> 31) & 0xFFFF) as u16;
        let c1 = ((self.0 >> 47) & 0x7FFF) as u32;
        (p0, c0, p1, c1)
    }

    #[inline]
    fn unpack_arena(self) -> usize {
        (self.0 & 0xFFFF_FFFF) as usize
    }

    #[inline]
    pub fn as_pos_slice<'a>(self, arena: &'a [Vec<(u16, u32)>]) -> PosSlice<'a> {
        match self.tag() {
            POS_TAG_EMPTY => PosSlice::Empty,
            POS_TAG_ONE => {
                let (p0, c0) = self.unpack_one();
                PosSlice::Inline([(p0, c0), (0, 0)], 1)
            }
            POS_TAG_TWO => {
                let (p0, c0, p1, c1) = self.unpack_two();
                PosSlice::Inline([(p0, c0), (p1, c1)], 2)
            }
            _ => PosSlice::Arena(&arena[self.unpack_arena()]),
        }
    }

    #[inline]
    pub fn is_empty(self) -> bool {
        self.tag() == POS_TAG_EMPTY
    }

    #[inline]
    pub fn distinct_positions(self, arena: &[Vec<(u16, u32)>]) -> u32 {
        match self.tag() {
            POS_TAG_EMPTY => 0,
            POS_TAG_ONE => 1,
            POS_TAG_TWO => 2,
            _ => arena[self.unpack_arena()].len() as u32,
        }
    }

    #[inline]
    pub fn max_stack(self, arena: &[Vec<(u16, u32)>]) -> u32 {
        match self.tag() {
            POS_TAG_EMPTY => 0,
            POS_TAG_ONE => self.unpack_one().1,
            POS_TAG_TWO => {
                let (_, c0, _, c1) = self.unpack_two();
                c0.max(c1)
            }
            _ => arena[self.unpack_arena()]
                .iter()
                .map(|&(_, c)| c)
                .max()
                .unwrap_or(0),
        }
    }

    #[inline]
    fn spill_to_arena(&mut self, arena: &mut PosArena) -> usize {
        match self.tag() {
            POS_TAG_ARENA => self.unpack_arena(),
            POS_TAG_EMPTY => {
                let idx = arena.len();
                arena.push(Vec::with_capacity(4));
                *self = Self::pack_arena(idx);
                idx
            }
            POS_TAG_ONE => {
                let (p0, c0) = self.unpack_one();
                let mut v = Vec::with_capacity(4);
                v.push((p0, c0));
                let idx = arena.len();
                arena.push(v);
                *self = Self::pack_arena(idx);
                idx
            }
            _ => {
                let (p0, c0, p1, c1) = self.unpack_two();
                let mut v = Vec::with_capacity(4);
                v.push((p0, c0));
                v.push((p1, c1));
                let idx = arena.len();
                arena.push(v);
                *self = Self::pack_arena(idx);
                idx
            }
        }
    }

    #[inline]
    pub fn add_pos(&mut self, pos: u16, cnt: u32, arena: &mut PosArena) {
        if cnt == 0 {
            return;
        }
        match self.tag() {
            POS_TAG_EMPTY => {
                *self = Self::pack_one(pos, cnt);
            }
            POS_TAG_ONE => {
                let (p0, c0) = self.unpack_one();
                if pos == p0 {
                    *self = Self::pack_one(p0, c0.saturating_add(cnt));
                } else if c0 <= POS_TWO_MAX_CNT && cnt <= POS_TWO_MAX_CNT {
                    if pos < p0 {
                        *self = Self::pack_two(pos, cnt, p0, c0);
                    } else {
                        *self = Self::pack_two(p0, c0, pos, cnt);
                    }
                } else {
                    let idx = self.spill_to_arena(arena);
                    let v = &mut arena[idx];
                    if pos < p0 {
                        v.insert(0, (pos, cnt));
                    } else {
                        v.push((pos, cnt));
                    }
                }
            }
            POS_TAG_TWO => {
                let (p0, c0, p1, c1) = self.unpack_two();
                if pos == p0 {
                    let sum = c0.saturating_add(cnt);
                    if sum <= POS_TWO_MAX_CNT {
                        *self = Self::pack_two(p0, sum, p1, c1);
                    } else {
                        let idx = self.spill_to_arena(arena);
                        arena[idx][0].1 = sum;
                    }
                } else if pos == p1 {
                    let sum = c1.saturating_add(cnt);
                    if sum <= POS_TWO_MAX_CNT {
                        *self = Self::pack_two(p0, c0, p1, sum);
                    } else {
                        let idx = self.spill_to_arena(arena);
                        arena[idx][1].1 = sum;
                    }
                } else {
                    let idx = self.spill_to_arena(arena);
                    let v = &mut arena[idx];
                    match v.binary_search_by_key(&pos, |e| e.0) {
                        Ok(i) => v[i].1 = v[i].1.saturating_add(cnt),
                        Err(i) => v.insert(i, (pos, cnt)),
                    }
                }
            }
            _ => {
                let idx = self.unpack_arena();
                let v = &mut arena[idx];
                match v.binary_search_by_key(&pos, |e| e.0) {
                    Ok(i) => v[i].1 = v[i].1.saturating_add(cnt),
                    Err(i) => v.insert(i, (pos, cnt)),
                }
            }
        }
    }

    #[inline]
    pub fn move_to_arena(self, dst_arena: &mut PosArena, src_arena: &mut PosArena) -> Self {
        if self.tag() == POS_TAG_ARENA {
            let v = std::mem::take(&mut src_arena[self.unpack_arena()]);
            let idx = dst_arena.len();
            dst_arena.push(v);
            Self::pack_arena(idx)
        } else {
            self
        }
    }

    pub fn merge_owned(
        &mut self,
        dst_arena: &mut PosArena,
        other: Self,
        src_arena: &mut PosArena,
    ) {
        match other.tag() {
            POS_TAG_EMPTY => {}
            POS_TAG_ONE => {
                let (p0, c0) = other.unpack_one();
                self.add_pos(p0, c0, dst_arena);
            }
            POS_TAG_TWO => {
                let (p0, c0, p1, c1) = other.unpack_two();
                self.add_pos(p0, c0, dst_arena);
                self.add_pos(p1, c1, dst_arena);
            }
            _ => {
                let src_vec = std::mem::take(&mut src_arena[other.unpack_arena()]);
                if self.tag() == POS_TAG_EMPTY {
                    let idx = dst_arena.len();
                    dst_arena.push(src_vec);
                    *self = Self::pack_arena(idx);
                } else {
                    let idx = self.spill_to_arena(dst_arena);
                    let dst = &mut dst_arena[idx];
                    let mut merged = Vec::with_capacity(dst.len() + src_vec.len());
                    let (mut i, mut j) = (0usize, 0usize);
                    while i < dst.len() && j < src_vec.len() {
                        let (p1, c1) = dst[i];
                        let (p2, c2) = src_vec[j];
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
                    if j < src_vec.len() {
                        merged.extend_from_slice(&src_vec[j..]);
                    }
                    *dst = merged;
                }
            }
        }
    }
}

/// Wave-0-only side store holding exact `(hexamer, weight)` vectors for features observed before
/// Wave 0 locks global primer weights. Dropped completely at the end of Wave 0 so Waves 1..N pay
/// 0 bytes per feature bucket for Wave-0 hexamer tracking.
#[derive(Clone, Debug, Default)]
pub struct Wave0HexStore {
    pub node_counts: FxHashMap<(u32, u16), Vec<(u16, f32)>>,
    pub edge_counts: FxHashMap<(u32, u16, u16), Vec<(u16, f32)>>,
    pub node_double_jnc: FxHashMap<(u32, u16), Vec<(u16, f32)>>,
    pub ec_counts: FxHashMap<SmallVec<[u32; 4]>, Vec<(u16, f32)>>,
    pub weighted_ec_counts: FxHashMap<WeightedEcKey, Vec<(u16, f32)>>,
    pub multi_groups: FxHashMap<MultiGroupKey, Vec<(u16, f32)>>,
}

#[inline]
fn record_wave0_hex_entry<K: Eq + std::hash::Hash>(
    map: &mut FxHashMap<K, Vec<(u16, f32)>>,
    key: K,
    hexamers: &[u16],
    weight: f32,
) {
    if hexamers.is_empty() {
        return;
    }
    let list = map.entry(key).or_insert_with(|| Vec::with_capacity(4));
    let per_h = weight / (hexamers.len() as f32);
    for &h in hexamers {
        if let Some(entry) = list.iter_mut().find(|e| e.0 == h) {
            entry.1 += per_h;
        } else {
            list.push((h, per_h));
        }
    }
}

fn merge_wave0_hex_map<K: Eq + std::hash::Hash>(
    dst: &mut FxHashMap<K, Vec<(u16, f32)>>,
    src: FxHashMap<K, Vec<(u16, f32)>>,
) {
    use std::collections::hash_map::Entry;
    for (k, oh) in src {
        match dst.entry(k) {
            Entry::Occupied(mut e) => {
                let list = e.get_mut();
                for (h, w) in oh {
                    if let Some(entry) = list.iter_mut().find(|x| x.0 == h) {
                        entry.1 += w;
                    } else {
                        list.push((h, w));
                    }
                }
            }
            Entry::Vacant(e) => {
                e.insert(oh);
            }
        }
    }
}

impl Wave0HexStore {
    fn merge_owned(&mut self, other: Self) {
        merge_wave0_hex_map(&mut self.node_counts, other.node_counts);
        merge_wave0_hex_map(&mut self.edge_counts, other.edge_counts);
        merge_wave0_hex_map(&mut self.node_double_jnc, other.node_double_jnc);
        merge_wave0_hex_map(&mut self.ec_counts, other.ec_counts);
        merge_wave0_hex_map(&mut self.weighted_ec_counts, other.weighted_ec_counts);
        merge_wave0_hex_map(&mut self.multi_groups, other.multi_groups);
    }
}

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

/// Compact 24-byte observed count + primer-only bias summary for transcript equivalence classes
/// (`ec_counts`, `weighted_ec_counts`). Unlike [`FeatureCount`], ECs never consume 20-bin
/// fragment GC distributions during Stage 1 VBEM (`pipeline.rs` calls `primer_adjusted` only),
/// and Wave-0 hexamers live in [`Wave0HexStore`], cutting EC values from 112 B to 24 B.
#[derive(Clone, Debug, Default)]
pub struct PrimerCount {
    pub raw: f64,
    pub primer_weighted: f64,
    pub primer_den: f64,
}

impl PrimerCount {
    #[inline]
    pub fn add(&mut self, weight: f64, bias_obs: ReadBiasObs<'_>) {
        self.raw += weight;
        if let ReadBiasObs::Fast {
            primer_w: Some(pw), ..
        } = bias_obs
        {
            self.primer_weighted += weight * pw;
            self.primer_den += weight;
        }
    }

    #[inline]
    pub fn fold_wave0_hexamers(&mut self, hexes: &[(u16, f32)], primer_weight: &[f64]) {
        for &(h, w) in hexes {
            let wf = w as f64;
            self.primer_weighted += wf * primer_weight[h as usize];
            self.primer_den += wf;
        }
    }

    #[inline]
    pub fn merge_owned(&mut self, other: Self) {
        self.raw += other.raw;
        self.primer_weighted += other.primer_weighted;
        self.primer_den += other.primer_den;
    }

    #[inline]
    pub fn primer_adjusted(&self, _model: &BiasModel, bias_correct: bool) -> f64 {
        if !bias_correct {
            return self.raw;
        }
        let factor = if self.primer_den > 0.0 {
            (self.primer_weighted / self.primer_den).clamp(0.1, 10.0)
        } else {
            1.0
        };
        self.raw * factor
    }
}

/// Exact `hashbrown` 7/8 load-factor capacity ceiling for a desired power-of-2 bucket count,
/// preventing `with_capacity(pow2)` from doubling to `2 * pow2` buckets.
#[inline]
fn cap_for_buckets(desired: usize) -> usize {
    desired.saturating_mul(7) / 8
}

/// Compact 32-byte observed count + bias summary for a single node, edge, or multi-mapping group
/// (shrunk from 112 B via 8-byte [`GcSlot`] + Wave-0 side store).
#[derive(Clone, Debug, Default)]
pub struct FeatureCount {
    pub raw: f64,
    pub bias: FeatureBias,
}

impl FeatureCount {
    #[inline]
    pub fn add(&mut self, weight: f64, bias_obs: ReadBiasObs<'_>, gc_arena: &mut GcArena) {
        self.raw += weight;
        match bias_obs {
            ReadBiasObs::None => {}
            ReadBiasObs::Wave0 { gc_bin, .. } => {
                self.bias.record_wave0_gc(gc_bin, weight as f32, gc_arena);
            }
            ReadBiasObs::Fast { primer_w, gc_bin } => {
                self.bias.record_fast(primer_w, gc_bin, weight, gc_arena);
            }
        }
    }

    #[inline]
    pub fn merge_owned(
        &mut self,
        dst_arena: &mut GcArena,
        other: Self,
        src_arena: &[[f32; crate::graph::GC_BINS]],
    ) {
        self.raw += other.raw;
        self.bias.merge_from(dst_arena, &other.bias, src_arena);
    }

    #[inline]
    pub fn primer_adjusted(&self, _model: &BiasModel, bias_correct: bool) -> f64 {
        if !bias_correct {
            return self.raw;
        }
        self.raw * self.bias.primer_factor()
    }

    #[inline]
    pub fn joint_adjusted(
        &self,
        gc_arena: &[[f32; crate::graph::GC_BINS]],
        model: &BiasModel,
        bias_correct: bool,
    ) -> f64 {
        if !bias_correct {
            return self.raw;
        }
        self.raw * self.bias.joint_factor(gc_arena, model)
    }
}

/// Compact 48-byte per-junction count + MAJIQ-style position-diversity / PCR-stack tracker
/// (shrunk from 160 B via 32 B [`FeatureCount`] + 8 B [`PosSlot`]).
#[derive(Clone, Debug, Default)]
pub struct JunctionStats {
    pub count: FeatureCount,
    /// Compact 8-byte sorted overhang tracker (inline for 0/1/2 overhangs, [`PosArena`] for `>= 3`).
    pub pos: PosSlot,
    /// Count of raw reads (before VBEM/bias scaling) supporting this junction.
    pub raw_reads: u32,
}

impl JunctionStats {
    #[inline]
    pub fn record_overhang(&mut self, left_overhang: u32, pos_arena: &mut PosArena) {
        let pos = left_overhang.min(u16::MAX as u32) as u16;
        self.raw_reads = self.raw_reads.saturating_add(1);
        self.pos.add_pos(pos, 1, pos_arena);
    }

    #[inline]
    pub fn merge_owned(
        &mut self,
        dst_gc: &mut GcArena,
        dst_pos: &mut PosArena,
        other: Self,
        src_gc: &[[f32; crate::graph::GC_BINS]],
        src_pos: &mut PosArena,
    ) {
        self.count.merge_owned(dst_gc, other.count, src_gc);
        self.raw_reads = self.raw_reads.saturating_add(other.raw_reads);
        self.pos.merge_owned(dst_pos, other.pos, src_pos);
    }

    #[inline]
    pub fn distinct_positions(&self, pos_arena: &[Vec<(u16, u32)>]) -> u32 {
        self.pos.distinct_positions(pos_arena)
    }

    #[inline]
    pub fn max_stack(&self, pos_arena: &[Vec<(u16, u32)>]) -> u32 {
        self.pos.max_stack(pos_arena)
    }

    #[inline]
    pub fn pos_slice<'a>(&self, pos_arena: &'a [Vec<(u16, u32)>]) -> PosSlice<'a> {
        self.pos.as_pos_slice(pos_arena)
    }
}

/// One candidate alignment inside a multi-mapping read/pair group.
#[derive(Clone, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub struct MultiAlignCandidate {
    pub gene_id: u32,
    pub path_5p: SmallVec<[u16; 4]>,
    pub path_3p: SmallVec<[u16; 4]>, // empty for single-end reads
}

/// Zero-copy borrowed view of one candidate inside a packed [`MultiGroupKey`].
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub struct MultiCandView<'a> {
    pub gene_id: u32,
    pub path_5p: &'a [u16],
    pub path_3p: &'a [u16],
}

/// Iterator yielding [`MultiCandView`]s from a packed [`MultiGroupKey`] with zero allocations.
pub struct MultiGroupIter<'a> {
    data: &'a [u16],
    pos: usize,
}

impl<'a> Iterator for MultiGroupIter<'a> {
    type Item = MultiCandView<'a>;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if self.pos >= self.data.len() {
            return None;
        }
        let gene_id = (self.data[self.pos] as u32) | ((self.data[self.pos + 1] as u32) << 16);
        let len5 = self.data[self.pos + 2] as usize;
        let len3 = self.data[self.pos + 3] as usize;
        let p5_start = self.pos + 4;
        let p3_start = p5_start + len5;
        let next_pos = p3_start + len3;
        self.pos = next_pos;
        Some(MultiCandView {
            gene_id,
            path_5p: &self.data[p5_start..p3_start],
            path_3p: &self.data[p3_start..next_pos],
        })
    }
}

/// Compact 16-byte deterministic key representing a set of equivalent multi-mapping alignment loci
/// (shrunk from 176 B inline `SmallVec<[MultiAlignCandidate; 3]>` to packed `Box<[u16]>`).
#[derive(Clone, Debug, Eq, PartialEq, Hash)]
pub struct MultiGroupKey(Box<[u16]>);

impl MultiGroupKey {
    /// Pack a canonically sorted, deduplicated slice of [`MultiAlignCandidate`]s into `Box<[u16]>`.
    pub fn from_candidates(cands: &[MultiAlignCandidate]) -> Self {
        let total_u16: usize = cands
            .iter()
            .map(|c| 4 + c.path_5p.len() + c.path_3p.len())
            .sum();
        let mut buf = Vec::with_capacity(total_u16);
        for c in cands {
            buf.push((c.gene_id & 0xFFFF) as u16);
            buf.push((c.gene_id >> 16) as u16);
            buf.push(c.path_5p.len() as u16);
            buf.push(c.path_3p.len() as u16);
            buf.extend_from_slice(&c.path_5p);
            buf.extend_from_slice(&c.path_3p);
        }
        Self(buf.into_boxed_slice())
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    #[inline]
    pub fn iter_candidates(&self) -> MultiGroupIter<'_> {
        MultiGroupIter {
            data: &self.0,
            pos: 0,
        }
    }

    #[inline]
    pub fn len_candidates(&self) -> usize {
        self.iter_candidates().count()
    }

    /// Exact canonical ordering matching `SmallVec<[MultiAlignCandidate; 3]>::cmp`
    /// (`gene_id`, then `path_5p` slice lex, then `path_3p` slice lex).
    pub fn cmp_canonical(&self, other: &Self) -> Ordering {
        let mut a = self.iter_candidates();
        let mut b = other.iter_candidates();
        loop {
            match (a.next(), b.next()) {
                (Some(ca), Some(cb)) => {
                    let ord = ca
                        .gene_id
                        .cmp(&cb.gene_id)
                        .then_with(|| ca.path_5p.cmp(cb.path_5p))
                        .then_with(|| ca.path_3p.cmp(cb.path_3p));
                    if ord != Ordering::Equal {
                        return ord;
                    }
                }
                (None, None) => return Ordering::Equal,
                (None, Some(_)) => return Ordering::Less,
                (Some(_), None) => return Ordering::Greater,
            }
        }
    }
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
    pub ec_counts: FxHashMap<SmallVec<[u32; 4]>, PrimerCount>,
    /// Rich weighted equivalence classes (only populated when alignment scores or per-transcript
    /// fragment-length bins differ across compatible transcripts) -> count.
    pub weighted_ec_counts: FxHashMap<WeightedEcKey, PrimerCount>,
    /// Multi-mapping read groups (resolved after Stage 1 VBEM and routed into Stage 2).
    pub multi_groups: FxHashMap<MultiGroupKey, FeatureCount>,
    /// Per-gene `(5'_quartile_reads, 3'_quartile_reads)` for expressed long (`>= 1000 bp`) genes.
    pub decay_quartiles: FxHashMap<u32, (u32, u32)>,
    /// Optional PAS-anchored terminal 3'-UTR segment counts: `(apa_gene_idx, seg_idx) -> weight`.
    /// Empty (zero allocation) unless `langur quant --apa` or `--pas` is enabled.
    pub apa_counts: FxHashMap<(u32, u8), f64>,
    /// Empirical 3'-end coverage profile `w(d_3')` accumulated from single-PAS calibration exons.
    pub apa_end_profile: ApaEndProfileAccum,
    /// Shard-local arena storing full 20-bin `[f32; GC_BINS]` arrays for features with `>= 3` GC bins.
    pub gc_arena: GcArena,
    /// Shard-local arena storing sorted `(overhang, count)` lists for junctions with `>= 3` overhangs.
    pub pos_arena: PosArena,
    /// Wave-0-only hexamer side store (`None` on Waves 1..N; dropped immediately after Wave 0).
    pub wave0_hex: Option<Box<Wave0HexStore>>,
    /// Opt-in `-d/--db` forensic QC accumulator (`None` when `--db` is omitted; zero allocation).
    pub forensic: Option<Box<ForensicAccum>>,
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
            node_counts: FxHashMap::with_capacity_and_hasher(cap_for_buckets(est), Default::default()),
            edge_counts: FxHashMap::with_capacity_and_hasher(
                cap_for_buckets((est / 2).max(64)),
                Default::default(),
            ),
            node_double_jnc: FxHashMap::with_capacity_and_hasher(
                cap_for_buckets((est / 8).clamp(16, 2048)),
                Default::default(),
            ),
            ec_counts: FxHashMap::with_capacity_and_hasher(cap_for_buckets(est), Default::default()),
            weighted_ec_counts: FxHashMap::with_capacity_and_hasher(
                cap_for_buckets((est / 4).max(32)),
                Default::default(),
            ),
            multi_groups: FxHashMap::with_capacity_and_hasher(
                cap_for_buckets((est / 8).max(32)),
                Default::default(),
            ),
            decay_quartiles: FxHashMap::with_capacity_and_hasher(
                cap_for_buckets((est / 4).clamp(32, 4096)),
                Default::default(),
            ),
            apa_counts: FxHashMap::default(),
            apa_end_profile: ApaEndProfileAccum::default(),
            gc_arena: Vec::new(),
            pos_arena: Vec::new(),
            wave0_hex: None,
            forensic: None,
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
        self.gc_arena.clear();
        self.pos_arena.clear();
        self.wave0_hex = None;
        self.forensic = None;
    }

    /// Collapse Wave 0 exact hexamer vectors into scalar `(primer_weighted, primer_den)`
    /// using the deterministically finalized Wave 0 `primer_weight`, freeing all hexamer heap memory.
    pub fn collapse_wave0_hexamers(&mut self, primer_weight: &[f64]) {
        let Some(store) = self.wave0_hex.take() else {
            return;
        };
        for (k, hexes) in store.node_counts {
            if let Some(fc) = self.node_counts.get_mut(&k) {
                fc.bias.fold_wave0_hexamers(&hexes, primer_weight);
            }
        }
        for (k, hexes) in store.edge_counts {
            if let Some(jst) = self.edge_counts.get_mut(&k) {
                jst.count.bias.fold_wave0_hexamers(&hexes, primer_weight);
            }
        }
        for (k, hexes) in store.node_double_jnc {
            if let Some(fc) = self.node_double_jnc.get_mut(&k) {
                fc.bias.fold_wave0_hexamers(&hexes, primer_weight);
            }
        }
        for (k, hexes) in store.ec_counts {
            if let Some(fc) = self.ec_counts.get_mut(&k) {
                fc.fold_wave0_hexamers(&hexes, primer_weight);
            }
        }
        for (k, hexes) in store.weighted_ec_counts {
            if let Some(fc) = self.weighted_ec_counts.get_mut(&k) {
                fc.fold_wave0_hexamers(&hexes, primer_weight);
            }
        }
        for (k, hexes) in store.multi_groups {
            if let Some(fc) = self.multi_groups.get_mut(&k) {
                fc.bias.fold_wave0_hexamers(&hexes, primer_weight);
            }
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
            &mut self.gc_arena,
            &mut self.pos_arena,
            &mut self.wave0_hex,
        );

        let compat = compatible_txs_for_single(idx, aln);
        if !compat.is_empty() {
            if let ReadBiasObs::Wave0 { hexamers, .. } = bias_obs {
                if !hexamers.is_empty() {
                    let store = self
                        .wave0_hex
                        .get_or_insert_with(|| Box::new(Wave0HexStore::default()));
                    record_wave0_hex_entry(&mut store.ec_counts, compat.clone(), hexamers, 1.0);
                }
            }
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
            &mut self.gc_arena,
            &mut self.pos_arena,
            &mut self.wave0_hex,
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
                    if let ReadBiasObs::Wave0 { hexamers, .. } = bias_obs {
                        if !hexamers.is_empty() {
                            let store = self
                                .wave0_hex
                                .get_or_insert_with(|| Box::new(Wave0HexStore::default()));
                            record_wave0_hex_entry(
                                &mut store.weighted_ec_counts,
                                wkey.clone(),
                                hexamers,
                                1.0,
                            );
                        }
                    }
                    self.weighted_ec_counts
                        .entry(wkey)
                        .or_default()
                        .add(1.0, bias_obs);
                } else {
                    if let ReadBiasObs::Wave0 { hexamers, .. } = bias_obs {
                        if !hexamers.is_empty() {
                            let store = self
                                .wave0_hex
                                .get_or_insert_with(|| Box::new(Wave0HexStore::default()));
                            record_wave0_hex_entry(
                                &mut store.ec_counts,
                                pa.compat_txs.clone(),
                                hexamers,
                                1.0,
                            );
                        }
                    }
                    if let Some(entry) = self.ec_counts.get_mut(&pa.compat_txs) {
                        entry.add(1.0, bias_obs);
                    } else {
                        let mut fc = PrimerCount::default();
                        fc.add(1.0, bias_obs);
                        self.ec_counts.insert(pa.compat_txs.clone(), fc);
                    }
                }
            } else {
                if let ReadBiasObs::Wave0 { hexamers, .. } = bias_obs {
                    if !hexamers.is_empty() {
                        let store = self
                            .wave0_hex
                            .get_or_insert_with(|| Box::new(Wave0HexStore::default()));
                        record_wave0_hex_entry(
                            &mut store.ec_counts,
                            pa.compat_txs.clone(),
                            hexamers,
                            1.0,
                        );
                    }
                }
                if let Some(entry) = self.ec_counts.get_mut(&pa.compat_txs) {
                    entry.add(1.0, bias_obs);
                } else {
                    let mut fc = PrimerCount::default();
                    fc.add(1.0, bias_obs);
                    self.ec_counts.insert(pa.compat_txs.clone(), fc);
                }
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

        let mg_key = MultiGroupKey::from_candidates(&cands);
        if let ReadBiasObs::Wave0 { hexamers, .. } = bias_obs {
            if !hexamers.is_empty() {
                let store = self
                    .wave0_hex
                    .get_or_insert_with(|| Box::new(Wave0HexStore::default()));
                record_wave0_hex_entry(&mut store.multi_groups, mg_key.clone(), hexamers, 1.0);
            }
        }
        self.multi_groups
            .entry(mg_key)
            .or_default()
            .add(1.0, bias_obs, &mut self.gc_arena);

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
                if let ReadBiasObs::Wave0 { hexamers, .. } = bias_obs {
                    if !hexamers.is_empty() {
                        let store = self
                            .wave0_hex
                            .get_or_insert_with(|| Box::new(Wave0HexStore::default()));
                        record_wave0_hex_entry(
                            &mut store.weighted_ec_counts,
                            entries.clone(),
                            hexamers,
                            1.0,
                        );
                    }
                }
                self.weighted_ec_counts
                    .entry(entries)
                    .or_default()
                    .add(1.0, bias_obs);
            } else {
                let union_txs: SmallVec<[u32; 4]> = entries.iter().map(|e| e.0).collect();
                if let ReadBiasObs::Wave0 { hexamers, .. } = bias_obs {
                    if !hexamers.is_empty() {
                        let store = self
                            .wave0_hex
                            .get_or_insert_with(|| Box::new(Wave0HexStore::default()));
                        record_wave0_hex_entry(
                            &mut store.ec_counts,
                            union_txs.clone(),
                            hexamers,
                            1.0,
                        );
                    }
                }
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

        let mg_key = MultiGroupKey::from_candidates(&cands);
        if let ReadBiasObs::Wave0 { hexamers, .. } = bias_obs {
            if !hexamers.is_empty() {
                let store = self
                    .wave0_hex
                    .get_or_insert_with(|| Box::new(Wave0HexStore::default()));
                record_wave0_hex_entry(&mut store.multi_groups, mg_key.clone(), hexamers, 1.0);
            }
        }
        self.multi_groups
            .entry(mg_key)
            .or_default()
            .add(1.0, bias_obs, &mut self.gc_arena);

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
                if let ReadBiasObs::Wave0 { hexamers, .. } = bias_obs {
                    if !hexamers.is_empty() {
                        let store = self
                            .wave0_hex
                            .get_or_insert_with(|| Box::new(Wave0HexStore::default()));
                        record_wave0_hex_entry(
                            &mut store.weighted_ec_counts,
                            entries.clone(),
                            hexamers,
                            1.0,
                        );
                    }
                }
                self.weighted_ec_counts
                    .entry(entries)
                    .or_default()
                    .add(1.0, bias_obs);
            } else {
                let union_txs: SmallVec<[u32; 4]> = entries.iter().map(|e| e.0).collect();
                if let ReadBiasObs::Wave0 { hexamers, .. } = bias_obs {
                    if !hexamers.is_empty() {
                        let store = self
                            .wave0_hex
                            .get_or_insert_with(|| Box::new(Wave0HexStore::default()));
                        record_wave0_hex_entry(
                            &mut store.ec_counts,
                            union_txs.clone(),
                            hexamers,
                            1.0,
                        );
                    }
                }
                self.ec_counts
                    .entry(union_txs)
                    .or_default()
                    .add(1.0, bias_obs);
            }
        }
    }

    /// Deterministically merge `other` into `self` by value (zero key cloning, used for parallel
    /// binary-tree wave reduction).
    pub fn merge_from(&mut self, mut other: QuantShard) {
        self.stats.merge_from(&other.stats);
        self.fld.merge_from(&other.fld);
        self.bias.merge_from(&other.bias);
        for (k, mut v) in other.node_counts {
            use std::collections::hash_map::Entry;
            match self.node_counts.entry(k) {
                Entry::Occupied(mut e) => {
                    e.get_mut()
                        .merge_owned(&mut self.gc_arena, v, &other.gc_arena);
                }
                Entry::Vacant(e) => {
                    v.bias.gc = v.bias.gc.move_to_arena(&mut self.gc_arena, &other.gc_arena);
                    e.insert(v);
                }
            }
        }
        for (k, mut v) in other.edge_counts {
            use std::collections::hash_map::Entry;
            match self.edge_counts.entry(k) {
                Entry::Occupied(mut e) => {
                    e.get_mut().merge_owned(
                        &mut self.gc_arena,
                        &mut self.pos_arena,
                        v,
                        &other.gc_arena,
                        &mut other.pos_arena,
                    );
                }
                Entry::Vacant(e) => {
                    v.count.bias.gc = v
                        .count
                        .bias
                        .gc
                        .move_to_arena(&mut self.gc_arena, &other.gc_arena);
                    v.pos = v.pos.move_to_arena(&mut self.pos_arena, &mut other.pos_arena);
                    e.insert(v);
                }
            }
        }
        for (k, mut v) in other.node_double_jnc {
            use std::collections::hash_map::Entry;
            match self.node_double_jnc.entry(k) {
                Entry::Occupied(mut e) => {
                    e.get_mut()
                        .merge_owned(&mut self.gc_arena, v, &other.gc_arena);
                }
                Entry::Vacant(e) => {
                    v.bias.gc = v.bias.gc.move_to_arena(&mut self.gc_arena, &other.gc_arena);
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
        for (k, mut v) in other.multi_groups {
            use std::collections::hash_map::Entry;
            match self.multi_groups.entry(k) {
                Entry::Occupied(mut e) => {
                    e.get_mut()
                        .merge_owned(&mut self.gc_arena, v, &other.gc_arena);
                }
                Entry::Vacant(e) => {
                    v.bias.gc = v.bias.gc.move_to_arena(&mut self.gc_arena, &other.gc_arena);
                    e.insert(v);
                }
            }
        }
        if let Some(other_w0) = other.wave0_hex {
            if let Some(ref mut dst_w0) = self.wave0_hex {
                dst_w0.merge_owned(*other_w0);
            } else {
                self.wave0_hex = Some(other_w0);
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
        if let Some(other_f) = other.forensic {
            if let Some(ref mut dst_f) = self.forensic {
                dst_f.merge_from(*other_f);
            } else {
                self.forensic = Some(other_f);
            }
        }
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
    pub ec_counts: FxHashMap<SmallVec<[u32; 4]>, PrimerCount>,
    pub weighted_ec_counts: FxHashMap<WeightedEcKey, PrimerCount>,
    pub multi_groups: FxHashMap<MultiGroupKey, FeatureCount>,
    pub decay_quartiles: FxHashMap<u32, (u32, u32)>,
    pub apa_counts: FxHashMap<(u32, u8), f64>,
    pub apa_end_profile: ApaEndProfileAccum,
    pub gc_arena: GcArena,
    pub pos_arena: PosArena,
    pub wave0_hex: Option<Box<Wave0HexStore>>,
    pub forensic: Option<Box<ForensicAccum>>,
}

impl SampleCounts {
    /// Construct an empty `SampleCounts` accumulator (prefer [`Self::with_index_capacity`]
    /// when an open [`MmapIndex`] is available to avoid table rehashes).
    pub fn new() -> Self {
        Self::default()
    }

    /// Pre-size global sample tables from index dimensions so the background merger thread
    /// avoids expensive multi-hundred-thousand-entry rehashes across waves.
    pub fn with_index_capacity(idx: &MmapIndex) -> Self {
        let n_nodes = (idx.nodes().len() / 2).clamp(256, 229_376);
        let n_edges = idx.anno_junctions().len().clamp(256, 229_376);
        let n_ecs = (idx.transcripts().len() * 2).clamp(256, 229_376);
        Self {
            stats: SampleMapStats::default(),
            fld: FragLenAccum::default(),
            bias: BiasAccum::default(),
            node_counts: FxHashMap::with_capacity_and_hasher(n_nodes, Default::default()),
            edge_counts: FxHashMap::with_capacity_and_hasher(n_edges, Default::default()),
            node_double_jnc: FxHashMap::with_capacity_and_hasher(
                (n_nodes / 8).clamp(64, 57_344),
                Default::default(),
            ),
            ec_counts: FxHashMap::with_capacity_and_hasher(n_ecs, Default::default()),
            weighted_ec_counts: FxHashMap::with_capacity_and_hasher(
                (n_ecs / 4).clamp(64, 114_688),
                Default::default(),
            ),
            multi_groups: FxHashMap::with_capacity_and_hasher(
                (n_nodes / 8).clamp(64, 57_344),
                Default::default(),
            ),
            decay_quartiles: FxHashMap::with_capacity_and_hasher(
                (idx.genes().len() / 4).clamp(64, 28_672),
                Default::default(),
            ),
            apa_counts: FxHashMap::default(),
            apa_end_profile: ApaEndProfileAccum::default(),
            gc_arena: Vec::new(),
            pos_arena: Vec::new(),
            wave0_hex: None,
            forensic: None,
        }
    }

    /// Collapse any uncollapsed Wave 0 hexamer observations (no-op in multi-wave runs where
    /// `QuantShard::collapse_wave0_hexamers` already ran before `merge_shard`).
    pub fn collapse_wave0_hexamers(&mut self, primer_weight: &[f64]) {
        let Some(store) = self.wave0_hex.take() else {
            return;
        };
        let Wave0HexStore {
            node_counts: w_nodes,
            edge_counts: w_edges,
            node_double_jnc: w_dj,
            ec_counts: w_ec,
            weighted_ec_counts: w_wec,
            multi_groups: w_mg,
        } = *store;
        if rayon::current_num_threads() > 1 {
            let node_counts = &mut self.node_counts;
            let edge_counts = &mut self.edge_counts;
            let node_double_jnc = &mut self.node_double_jnc;
            let ec_counts = &mut self.ec_counts;
            let weighted_ec_counts = &mut self.weighted_ec_counts;
            let multi_groups = &mut self.multi_groups;
            rayon::scope(|s| {
                s.spawn(move |_| {
                    for (k, hexes) in w_nodes {
                        if let Some(fc) = node_counts.get_mut(&k) {
                            fc.bias.fold_wave0_hexamers(&hexes, primer_weight);
                        }
                    }
                });
                s.spawn(move |_| {
                    for (k, hexes) in w_edges {
                        if let Some(jst) = edge_counts.get_mut(&k) {
                            jst.count.bias.fold_wave0_hexamers(&hexes, primer_weight);
                        }
                    }
                });
                s.spawn(move |_| {
                    for (k, hexes) in w_dj {
                        if let Some(fc) = node_double_jnc.get_mut(&k) {
                            fc.bias.fold_wave0_hexamers(&hexes, primer_weight);
                        }
                    }
                });
                s.spawn(move |_| {
                    for (k, hexes) in w_ec {
                        if let Some(fc) = ec_counts.get_mut(&k) {
                            fc.fold_wave0_hexamers(&hexes, primer_weight);
                        }
                    }
                });
                s.spawn(move |_| {
                    for (k, hexes) in w_wec {
                        if let Some(fc) = weighted_ec_counts.get_mut(&k) {
                            fc.fold_wave0_hexamers(&hexes, primer_weight);
                        }
                    }
                });
                for (k, hexes) in w_mg {
                    if let Some(fc) = multi_groups.get_mut(&k) {
                        fc.bias.fold_wave0_hexamers(&hexes, primer_weight);
                    }
                }
            });
            return;
        }
        for (k, hexes) in w_nodes {
            if let Some(fc) = self.node_counts.get_mut(&k) {
                fc.bias.fold_wave0_hexamers(&hexes, primer_weight);
            }
        }
        for (k, hexes) in w_edges {
            if let Some(jst) = self.edge_counts.get_mut(&k) {
                jst.count.bias.fold_wave0_hexamers(&hexes, primer_weight);
            }
        }
        for (k, hexes) in w_dj {
            if let Some(fc) = self.node_double_jnc.get_mut(&k) {
                fc.bias.fold_wave0_hexamers(&hexes, primer_weight);
            }
        }
        for (k, hexes) in w_ec {
            if let Some(fc) = self.ec_counts.get_mut(&k) {
                fc.fold_wave0_hexamers(&hexes, primer_weight);
            }
        }
        for (k, hexes) in w_wec {
            if let Some(fc) = self.weighted_ec_counts.get_mut(&k) {
                fc.fold_wave0_hexamers(&hexes, primer_weight);
            }
        }
        for (k, hexes) in w_mg {
            if let Some(fc) = self.multi_groups.get_mut(&k) {
                fc.bias.fold_wave0_hexamers(&hexes, primer_weight);
            }
        }
    }

    /// Finalize deterministic Wave-0 5'-hexamer primer weights from `self.bias` and collapse any
    /// buffered Wave-0 hexamer entries (`self.wave0_hex`) in place.
    ///
    /// Returns `Some(Arc<Vec<f64>>)` when at least one primer hexamer was observed, or `None`
    /// otherwise. Pass the returned `Arc` to Waves 1..N (`record_*_outcome_into_shard`) and
    /// `finish_quant_from_counts` to match `WaveTree` Wave-0 primer locking bitwise-identically.
    pub fn lock_primer_weights(&mut self) -> Option<std::sync::Arc<Vec<f64>>> {
        if !self.bias.has_primer_obs() {
            return None;
        }
        let pw = std::sync::Arc::new(self.bias.finalize_primer().primer_weight);
        self.collapse_wave0_hexamers(&pw);
        Some(pw)
    }

    pub fn merge_shard(&mut self, mut shard: QuantShard) {
        self.stats.merge_from(&shard.stats);
        self.fld.merge_from(&shard.fld);
        self.bias.merge_from(&shard.bias);
        for (k, mut v) in shard.node_counts {
            use std::collections::hash_map::Entry;
            match self.node_counts.entry(k) {
                Entry::Occupied(mut e) => {
                    e.get_mut()
                        .merge_owned(&mut self.gc_arena, v, &shard.gc_arena);
                }
                Entry::Vacant(e) => {
                    v.bias.gc = v.bias.gc.move_to_arena(&mut self.gc_arena, &shard.gc_arena);
                    e.insert(v);
                }
            }
        }
        for (k, mut v) in shard.edge_counts {
            use std::collections::hash_map::Entry;
            match self.edge_counts.entry(k) {
                Entry::Occupied(mut e) => {
                    e.get_mut().merge_owned(
                        &mut self.gc_arena,
                        &mut self.pos_arena,
                        v,
                        &shard.gc_arena,
                        &mut shard.pos_arena,
                    );
                }
                Entry::Vacant(e) => {
                    v.count.bias.gc = v
                        .count
                        .bias
                        .gc
                        .move_to_arena(&mut self.gc_arena, &shard.gc_arena);
                    v.pos = v.pos.move_to_arena(&mut self.pos_arena, &mut shard.pos_arena);
                    e.insert(v);
                }
            }
        }
        for (k, mut v) in shard.node_double_jnc {
            use std::collections::hash_map::Entry;
            match self.node_double_jnc.entry(k) {
                Entry::Occupied(mut e) => {
                    e.get_mut()
                        .merge_owned(&mut self.gc_arena, v, &shard.gc_arena);
                }
                Entry::Vacant(e) => {
                    v.bias.gc = v.bias.gc.move_to_arena(&mut self.gc_arena, &shard.gc_arena);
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
        for (k, mut v) in shard.multi_groups {
            use std::collections::hash_map::Entry;
            match self.multi_groups.entry(k) {
                Entry::Occupied(mut e) => {
                    e.get_mut()
                        .merge_owned(&mut self.gc_arena, v, &shard.gc_arena);
                }
                Entry::Vacant(e) => {
                    v.bias.gc = v.bias.gc.move_to_arena(&mut self.gc_arena, &shard.gc_arena);
                    e.insert(v);
                }
            }
        }
        if let Some(other_w0) = shard.wave0_hex {
            if let Some(ref mut dst_w0) = self.wave0_hex {
                dst_w0.merge_owned(*other_w0);
            } else {
                self.wave0_hex = Some(other_w0);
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
        if let Some(other_f) = shard.forensic {
            if let Some(ref mut dst_f) = self.forensic {
                dst_f.merge_from(*other_f);
            } else {
                self.forensic = Some(other_f);
            }
        }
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
#[allow(clippy::too_many_arguments)]
fn record_single_path_into_nodes_edges(
    aln: &ReadAlignment,
    weight: f64,
    bias_obs: ReadBiasObs<'_>,
    node_counts: &mut FxHashMap<(u32, u16), FeatureCount>,
    edge_counts: &mut FxHashMap<(u32, u16, u16), JunctionStats>,
    node_double_jnc: &mut FxHashMap<(u32, u16), FeatureCount>,
    gc_arena: &mut GcArena,
    pos_arena: &mut PosArena,
    wave0_hex: &mut Option<Box<Wave0HexStore>>,
) {
    if aln.segs.is_empty() {
        return;
    }
    if aln.segs.len() == 1 {
        let key = (aln.gene_id, aln.segs[0].node_id);
        if let ReadBiasObs::Wave0 { hexamers, .. } = bias_obs {
            if !hexamers.is_empty() {
                let store = wave0_hex.get_or_insert_with(|| Box::new(Wave0HexStore::default()));
                record_wave0_hex_entry(&mut store.node_counts, key, hexamers, weight as f32);
            }
        }
        node_counts
            .entry(key)
            .or_default()
            .add(weight, bias_obs, gc_arena);
    } else {
        let mut cum_read_pos: u32 = 0;
        for win in aln.segs.windows(2) {
            cum_read_pos += win[0].read_len;
            let u = win[0].node_id;
            let v = win[1].node_id;
            let key = (aln.gene_id, u, v);
            if let ReadBiasObs::Wave0 { hexamers, .. } = bias_obs {
                if !hexamers.is_empty() {
                    let store = wave0_hex.get_or_insert_with(|| Box::new(Wave0HexStore::default()));
                    record_wave0_hex_entry(&mut store.edge_counts, key, hexamers, weight as f32);
                }
            }
            let jst = edge_counts.entry(key).or_default();
            jst.count.add(weight, bias_obs, gc_arena);
            jst.record_overhang(cum_read_pos, pos_arena);
        }
        if aln.segs.len() >= 3 {
            for tri in aln.segs.windows(3) {
                let u = tri[0].node_id;
                let mid = tri[1].node_id;
                let w = tri[2].node_id;
                if u < mid && mid < w {
                    let key = (aln.gene_id, mid);
                    if let ReadBiasObs::Wave0 { hexamers, .. } = bias_obs {
                        if !hexamers.is_empty() {
                            let store =
                                wave0_hex.get_or_insert_with(|| Box::new(Wave0HexStore::default()));
                            record_wave0_hex_entry(
                                &mut store.node_double_jnc,
                                key,
                                hexamers,
                                weight as f32,
                            );
                        }
                    }
                    node_double_jnc
                        .entry(key)
                        .or_default()
                        .add(weight, bias_obs, gc_arena);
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
    gc_arena: &mut GcArena,
    pos_arena: &mut PosArena,
    wave0_hex: &mut Option<Box<Wave0HexStore>>,
) {
    // If both mates map to the exact same single node, count the pair once (like Whippet2)
    if m5.segs.len() == 1 && m3.segs.len() == 1 && m5.segs[0].node_id == m3.segs[0].node_id {
        let key = (m5.gene_id, m5.segs[0].node_id);
        if let ReadBiasObs::Wave0 { hexamers, .. } = bias_obs {
            if !hexamers.is_empty() {
                let store = wave0_hex.get_or_insert_with(|| Box::new(Wave0HexStore::default()));
                record_wave0_hex_entry(&mut store.node_counts, key, hexamers, weight as f32);
            }
        }
        node_counts
            .entry(key)
            .or_default()
            .add(weight, bias_obs, gc_arena);
        return;
    }

    // Track edges already counted by mate_5p so an overlapping mate_3p spanning the exact same
    // splice junction doesn't double-count that junction for one fragment!
    let mut seen_edges: SmallVec<[(u16, u16); 4]> = SmallVec::new();
    let mut seen_nodes: SmallVec<[u16; 2]> = SmallVec::new();

    if m5.segs.len() == 1 {
        let n = m5.segs[0].node_id;
        seen_nodes.push(n);
        let key = (m5.gene_id, n);
        if let ReadBiasObs::Wave0 { hexamers, .. } = bias_obs {
            if !hexamers.is_empty() {
                let store = wave0_hex.get_or_insert_with(|| Box::new(Wave0HexStore::default()));
                record_wave0_hex_entry(&mut store.node_counts, key, hexamers, weight as f32);
            }
        }
        node_counts
            .entry(key)
            .or_default()
            .add(weight, bias_obs, gc_arena);
    } else {
        let mut cum = 0u32;
        for win in m5.segs.windows(2) {
            cum += win[0].read_len;
            let key = (win[0].node_id, win[1].node_id);
            seen_edges.push(key);
            let ekey = (m5.gene_id, key.0, key.1);
            if let ReadBiasObs::Wave0 { hexamers, .. } = bias_obs {
                if !hexamers.is_empty() {
                    let store = wave0_hex.get_or_insert_with(|| Box::new(Wave0HexStore::default()));
                    record_wave0_hex_entry(&mut store.edge_counts, ekey, hexamers, weight as f32);
                }
            }
            let jst = edge_counts.entry(ekey).or_default();
            jst.count.add(weight, bias_obs, gc_arena);
            jst.record_overhang(cum, pos_arena);
        }
    }

    if m3.segs.len() == 1 {
        let n = m3.segs[0].node_id;
        // Count mate_3p's node if not already covered by mate_5p's segments
        if !seen_nodes.contains(&n) && !m5.segs.iter().any(|s| s.node_id == n) {
            let key = (m3.gene_id, n);
            if let ReadBiasObs::Wave0 { hexamers, .. } = bias_obs {
                if !hexamers.is_empty() {
                    let store = wave0_hex.get_or_insert_with(|| Box::new(Wave0HexStore::default()));
                    record_wave0_hex_entry(&mut store.node_counts, key, hexamers, weight as f32);
                }
            }
            node_counts
                .entry(key)
                .or_default()
                .add(weight, bias_obs, gc_arena);
        }
    } else {
        let mut cum = 0u32;
        for win in m3.segs.windows(2) {
            cum += win[0].read_len;
            let key = (win[0].node_id, win[1].node_id);
            if !seen_edges.contains(&key) {
                seen_edges.push(key);
                let ekey = (m3.gene_id, key.0, key.1);
                if let ReadBiasObs::Wave0 { hexamers, .. } = bias_obs {
                    if !hexamers.is_empty() {
                        let store =
                            wave0_hex.get_or_insert_with(|| Box::new(Wave0HexStore::default()));
                        record_wave0_hex_entry(
                            &mut store.edge_counts,
                            ekey,
                            hexamers,
                            weight as f32,
                        );
                    }
                }
                let jst = edge_counts.entry(ekey).or_default();
                jst.count.add(weight, bias_obs, gc_arena);
                jst.record_overhang(cum, pos_arena);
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
                let key = (m5.gene_id, mid);
                if let ReadBiasObs::Wave0 { hexamers, .. } = bias_obs {
                    if !hexamers.is_empty() {
                        let store =
                            wave0_hex.get_or_insert_with(|| Box::new(Wave0HexStore::default()));
                        record_wave0_hex_entry(
                            &mut store.node_double_jnc,
                            key,
                            hexamers,
                            weight as f32,
                        );
                    }
                }
                node_double_jnc
                    .entry(key)
                    .or_default()
                    .add(weight, bias_obs, gc_arena);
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
        let mut gc1 = GcArena::new();
        let mut pos1 = PosArena::new();
        let mut js = JunctionStats::default();
        // 20 reads with 150 bp geometry and left overhangs 65..85 (previously all clamped to 63!)
        for ov in 65u32..85u32 {
            js.record_overhang(ov, &mut pos1);
        }
        assert_eq!(js.distinct_positions(&pos1), 20);
        assert_eq!(js.max_stack(&pos1), 1);

        // Merge across shards preserves exact unclamped positions
        let mut gc2 = GcArena::new();
        let mut pos2 = PosArena::new();
        let mut js2 = JunctionStats::default();
        js2.record_overhang(70, &mut pos2);
        js2.record_overhang(120, &mut pos2);
        js.merge_owned(&mut gc1, &mut pos1, js2, &gc2, &mut pos2);
        assert_eq!(js.distinct_positions(&pos1), 21);
        assert_eq!(js.max_stack(&pos1), 2);

        // Overhang >= 256 bp (e.g. 2x300 bp reads) also stays distinct and sorted
        let mut pos3 = PosArena::new();
        let mut js_long = JunctionStats::default();
        js_long.record_overhang(280, &mut pos3);
        js_long.record_overhang(10, &mut pos3);
        js_long.record_overhang(280, &mut pos3);
        assert_eq!(js_long.distinct_positions(&pos3), 2);
        assert_eq!(js_long.max_stack(&pos3), 2);
        assert!(pos3.is_empty(), "2 distinct overhangs must stay inline in PosSlot");
        js.merge_owned(&mut gc1, &mut pos1, js_long, &gc2, &mut pos3);
        assert_eq!(js.distinct_positions(&pos1), 23);
        assert!(js.pos_slice(&pos1).as_slice().windows(2).all(|w| w[0].0 < w[1].0));
        let _ = &mut gc2;
    }

    #[test]
    fn test_compact_struct_sizes_and_gc_pos_slot_parity() {
        assert_eq!(std::mem::size_of::<FeatureBias>(), 24);
        assert_eq!(std::mem::size_of::<FeatureCount>(), 32);
        assert_eq!(std::mem::size_of::<PrimerCount>(), 24);
        assert_eq!(std::mem::size_of::<JunctionStats>(), 48);
        assert_eq!(std::mem::size_of::<MultiGroupKey>(), 16);

        // Verify GcSlot stays inline for 0/1/2 bins and matches [f32; 20] on spill & merge
        let mut a1 = GcArena::new();
        let mut a2 = GcArena::new();
        let mut fb1 = FeatureBias::default();
        let mut fb2 = FeatureBias::default();
        fb1.record_fast(Some(1.2), Some(15), 1.0, &mut a1);
        fb1.record_fast(Some(1.2), Some(3), 1.0, &mut a1);
        assert!(a1.is_empty(), "2 distinct GC bins must stay inline in GcSlot");
        fb2.record_fast(Some(0.8), Some(3), 1.0, &mut a2);
        fb2.record_fast(Some(0.8), Some(19), 1.0, &mut a2);
        assert!(a2.is_empty());
        fb1.merge_from(&mut a1, &fb2, &a2);
        assert_eq!(a1.len(), 1, "3rd distinct GC bin spills cleanly to GcArena");
        assert_eq!(a1[0][3], 2.0);
        assert_eq!(a1[0][15], 1.0);
        assert_eq!(a1[0][19], 1.0);
    }
}
