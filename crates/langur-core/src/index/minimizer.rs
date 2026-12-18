//! Parallel minimizer extraction across CSG nodes and annotated splice-junction
//! bridges, L3-friendly Bloom+bucket selective CSG filter for decoy extraction,
//! and parallel zero-alloc 2-level bucket-packed table construction (`u16` or `u32` `key_lo`).

use crate::error::Result;
use crate::graph::BuiltSpliceGraph;
use crate::index::format::{
    find_key_in_bucket_u16, pack_csg_inline_slot, pack_csg_multi_slot, pack_decoy_multi_slot,
    write_u32_to_u16, write_u64_to_u16, AnnoJunctionRecord, DecoyLookup, GeneRecord,
    MinimizerTable, NodeRecord, PackedSeedHit,
};
use crate::seq::{
    extract_minimizers, for_each_minimizer, is_bijective_hash, Minimizer, ReadMinimizer,
};
use rayon::prelude::*;

use std::sync::atomic::{AtomicUsize, Ordering};

const RADIX_BITS: u32 = 6;
const NUM_RADIX_PARTS: usize = 1 << RADIX_BITS;
const EXTRACT_BATCH_GENES: usize = 2048;
const EXTRACT_WORK_GRAIN: usize = 16;
/// Base per-partition posting watermark before triggering early bijective decoy compaction.
/// At 16 B/posting, 262,144 postings/partition = 4 MiB per radix partition (~256 MiB across 64 parts).
pub(crate) const DECOY_COMPACT_BASE_WATERMARK: usize = 262_144;
const DECOY_COLLIDING_MAX_DOUBLE_CAP: usize = 524_288;

/// Compact 16-byte raw posting used for all bijective `k <= 27` builds (`33%` smaller than 24-byte).
#[derive(Copy, Clone, Debug)]
pub struct BijectivePosting {
    pub hash: u64,
    pub hit: PackedSeedHit,
}

/// Full 24-byte raw posting used when `k > 27` (`!is_bijective_hash`) to detect hash collisions.
#[derive(Copy, Clone, Debug)]
pub struct CollidingPosting {
    pub hash: u64,
    pub canon_kmer: u64,
    pub hit: PackedSeedHit,
}

/// Polymorphic container storing compact 16-byte postings whenever hashing is strictly bijective
/// (`k <= 27`) and 24-byte postings only when collision detection is required (`k > 27`), either
/// flat or top-bit radix-partitioned into `NUM_RADIX_PARTS` contiguous hash partitions.
pub enum PostingVec {
    Bijective(Vec<BijectivePosting>),
    Colliding(Vec<CollidingPosting>),
    BijectivePartitioned {
        parts: Vec<Vec<BijectivePosting>>,
        hash_shift: u32,
    },
    CollidingPartitioned {
        parts: Vec<Vec<CollidingPosting>>,
        hash_shift: u32,
    },
}

#[derive(Copy, Clone)]
enum PostingSlice<'a> {
    Bijective(&'a [BijectivePosting]),
    Colliding(&'a [CollidingPosting]),
}

impl<'a> PostingSlice<'a> {
    fn len(self) -> usize {
        match self {
            Self::Bijective(s) => s.len(),
            Self::Colliding(s) => s.len(),
        }
    }

    fn hash_at(self, i: usize) -> u64 {
        match self {
            Self::Bijective(s) => s[i].hash,
            Self::Colliding(s) => s[i].hash,
        }
    }

    fn hit_at(self, i: usize) -> PackedSeedHit {
        match self {
            Self::Bijective(s) => s[i].hit,
            Self::Colliding(s) => s[i].hit,
        }
    }

    fn canon_at(self, i: usize) -> u64 {
        match self {
            Self::Bijective(_) => 0,
            Self::Colliding(s) => s[i].canon_kmer,
        }
    }

    fn partition_point_bucket(self, target_bucket: usize, key_lo_bits: u32) -> usize {
        let tb = target_bucket as u64;
        match self {
            Self::Bijective(s) => s.partition_point(|p| (p.hash >> key_lo_bits) < tb),
            Self::Colliding(s) => s.partition_point(|p| (p.hash >> key_lo_bits) < tb),
        }
    }
}

fn compact_bijective_partition(
    part: &mut Vec<BijectivePosting>,
    max_csg_occ: usize,
    min_raw_cap: usize,
) {
    let n = part.len();
    let cap = min_raw_cap.max(max_csg_occ.saturating_add(1));
    if n <= cap {
        return;
    }
    let mut read = 0usize;
    let mut write = 0usize;
    while read < n {
        let h = part[read].hash;
        let run_start = read;
        read += 1;
        while read < n && part[read].hash == h {
            read += 1;
        }
        let run_len = read - run_start;
        if run_len <= cap {
            if write != run_start {
                part.copy_within(run_start..read, write);
            }
            write += run_len;
        } else {
            let mut kept = 0usize;
            let mut uniq = 0usize;
            let mut last_hit = 0u64;
            for i in run_start..read {
                let p = part[i];
                if kept == 0 || p.hit.0 != last_hit {
                    last_hit = p.hit.0;
                    uniq += 1;
                }
                part[write] = p;
                write += 1;
                kept += 1;
                if kept >= cap && uniq > max_csg_occ {
                    break;
                }
            }
        }
    }
    part.truncate(write);
}

fn compact_decoy_bijective_partition(part: &mut Vec<BijectivePosting>, max_decoy_occ: usize) {
    let n = part.len();
    if n <= 1 {
        return;
    }
    let limit = max_decoy_occ.saturating_add(1);
    let mut read = 0usize;
    let mut write = 0usize;
    while read < n {
        let h = part[read].hash;
        let mut uniq = 0usize;
        let mut last_hit = 0u64;
        while read < n && part[read].hash == h {
            let p = part[read];
            read += 1;
            if uniq == 0 || p.hit.0 != last_hit {
                last_hit = p.hit.0;
                part[write] = p;
                write += 1;
                uniq += 1;
                if uniq == limit {
                    while read < n && part[read].hash == h {
                        read += 1;
                    }
                    break;
                }
            }
        }
    }
    part.truncate(write);
}

fn grow_part_bounded<T>(part: &mut Vec<T>, max_double_cap: usize) {
    let cap = part.capacity();
    if cap < max_double_cap {
        let next_cap = if cap == 0 {
            16
        } else {
            cap.saturating_mul(2).min(max_double_cap)
        };
        part.reserve_exact(next_cap - cap);
    } else {
        let add = (cap / 2).max(4096);
        part.reserve_exact(add);
    }
}

fn grow_decoy_part(part: &mut Vec<BijectivePosting>, watermark: &mut usize, base_watermark: usize) {
    let cap = part.capacity();
    if cap < base_watermark {
        let next_cap = if cap == 0 {
            16
        } else {
            cap.saturating_mul(2).min(base_watermark)
        };
        part.reserve_exact(next_cap - cap);
    } else {
        let min_next = cap.saturating_add((cap / 2).max(4096));
        let target = (*watermark).max(min_next);
        part.reserve_exact(target - cap);
        *watermark = part.capacity();
    }
}

fn compact_one_decoy_part(
    part: &mut Vec<BijectivePosting>,
    watermark: &mut usize,
    max_decoy_occ: usize,
    base_watermark: usize,
) {
    part.par_sort_unstable_by_key(|p| (p.hash, p.hit.0));
    compact_decoy_bijective_partition(part, max_decoy_occ);
    let post_len = part.len();
    // Retain the current capacity without reallocating when compaction frees >= 1/3 of slots;
    // otherwise require at least +50% growth above post-compaction length before compacting again.
    *watermark = post_len
        .saturating_add(post_len / 2)
        .max(part.capacity())
        .max(base_watermark);
}

fn compact_near_full_decoy_partitions(
    parts: &mut [Vec<BijectivePosting>],
    watermarks: &mut [usize],
    trigger_part: usize,
    max_decoy_occ: usize,
    base_watermark: usize,
) {
    parts
        .par_iter_mut()
        .zip(watermarks.par_iter_mut())
        .enumerate()
        .for_each(|(i, (part, wm))| {
            if i == trigger_part || part.len() >= (*wm).saturating_sub(*wm / 8) {
                compact_one_decoy_part(part, wm, max_decoy_occ, base_watermark);
            }
        });
}

/// Adaptive per-partition compaction state for bijective decoy postings.
pub(crate) struct DecoyPostingCompactor {
    max_decoy_occ: usize,
    base_watermark: usize,
    watermarks: Vec<usize>,
}

impl DecoyPostingCompactor {
    pub(crate) fn new(max_decoy_occ: usize, base_watermark: usize) -> Self {
        let bw = base_watermark.max(16);
        Self {
            max_decoy_occ,
            base_watermark: bw,
            watermarks: vec![bw; NUM_RADIX_PARTS],
        }
    }
}

impl PostingVec {
    pub fn empty(bijective: bool) -> Self {
        if bijective {
            Self::Bijective(Vec::new())
        } else {
            Self::Colliding(Vec::new())
        }
    }

    /// Create an empty `PostingVec` partitioned into 64 top-bit hash radix partitions aligned
    /// with `(bucket_bits, key_lo_u16)` whenever `bucket_bits >= RADIX_BITS`, falling back to
    /// a flat `PostingVec` for tiny `bucket_bits`.
    pub fn empty_partitioned(bijective: bool, bucket_bits: u16, key_lo_u16: bool) -> Self {
        let bb = bucket_bits as u32;
        if bb < RADIX_BITS {
            return Self::empty(bijective);
        }
        let key_lo_bits: u32 = if key_lo_u16 { 16 } else { 32 };
        let hash_shift = bb + key_lo_bits - RADIX_BITS;
        if bijective {
            Self::BijectivePartitioned {
                parts: (0..NUM_RADIX_PARTS).map(|_| Vec::new()).collect(),
                hash_shift,
            }
        } else {
            Self::CollidingPartitioned {
                parts: (0..NUM_RADIX_PARTS).map(|_| Vec::new()).collect(),
                hash_shift,
            }
        }
    }

    pub fn len(&self) -> usize {
        match self {
            Self::Bijective(v) => v.len(),
            Self::Colliding(v) => v.len(),
            Self::BijectivePartitioned { parts, .. } => parts.iter().map(Vec::len).sum(),
            Self::CollidingPartitioned { parts, .. } => parts.iter().map(Vec::len).sum(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn sort_parallel(&mut self) {
        match self {
            Self::Bijective(v) => v.par_sort_unstable_by_key(|p| (p.hash, p.hit.0)),
            Self::Colliding(v) => v.par_sort_unstable_by_key(|p| (p.hash, p.hit.0)),
            Self::BijectivePartitioned { parts, .. } => {
                parts.par_iter_mut().for_each(|part| {
                    part.par_sort_unstable_by_key(|p| (p.hash, p.hit.0));
                });
            }
            Self::CollidingPartitioned { parts, .. } => {
                parts.par_iter_mut().for_each(|part| {
                    part.par_sort_unstable_by_key(|p| (p.hash, p.hit.0));
                });
            }
        }
    }

    /// Sort all postings in parallel, and in bijective mode cap any hash run once it has
    /// kept at least `min_raw_cap` raw postings and strictly more than `max_csg_occ` unique hits.
    pub fn sort_and_cap_parallel(&mut self, max_csg_occ: usize, min_raw_cap: usize) {
        match self {
            Self::Bijective(v) => {
                v.par_sort_unstable_by_key(|p| (p.hash, p.hit.0));
                compact_bijective_partition(v, max_csg_occ, min_raw_cap);
            }
            Self::Colliding(v) => v.par_sort_unstable_by_key(|p| (p.hash, p.hit.0)),
            Self::BijectivePartitioned { parts, .. } => {
                parts.par_iter_mut().for_each(|part| {
                    part.par_sort_unstable_by_key(|p| (p.hash, p.hit.0));
                    compact_bijective_partition(part, max_csg_occ, min_raw_cap);
                });
            }
            Self::CollidingPartitioned { parts, .. } => {
                parts.par_iter_mut().for_each(|part| {
                    part.par_sort_unstable_by_key(|p| (p.hash, p.hit.0));
                });
            }
        }
    }

    #[inline]
    pub fn push(&mut self, hash: u64, canon_kmer: u64, hit: PackedSeedHit) {
        match self {
            Self::Bijective(v) => v.push(BijectivePosting { hash, hit }),
            Self::Colliding(v) => v.push(CollidingPosting {
                hash,
                canon_kmer,
                hit,
            }),
            Self::BijectivePartitioned { parts, hash_shift } => {
                let p = ((hash >> *hash_shift) as usize) & (parts.len() - 1);
                parts[p].push(BijectivePosting { hash, hit });
            }
            Self::CollidingPartitioned { parts, hash_shift } => {
                let p = ((hash >> *hash_shift) as usize) & (parts.len() - 1);
                parts[p].push(CollidingPosting {
                    hash,
                    canon_kmer,
                    hit,
                });
            }
        }
    }

    pub(crate) fn push_bijective_decoy_hits(
        &mut self,
        decoy_id: u32,
        hits: &[ReadMinimizer],
        compactor: Option<&mut DecoyPostingCompactor>,
    ) {
        match self {
            Self::BijectivePartitioned { parts, hash_shift } => {
                let mask = parts.len() - 1;
                let shift = *hash_shift;
                if let Some(comp) = compactor {
                    for m in hits {
                        let p = ((m.hash >> shift) as usize) & mask;
                        let hit = PackedSeedHit::decoy(decoy_id, m.pos, m.is_rc);
                        if parts[p].len() == parts[p].capacity() {
                            if parts[p].len() >= comp.watermarks[p] {
                                compact_near_full_decoy_partitions(
                                    parts,
                                    &mut comp.watermarks,
                                    p,
                                    comp.max_decoy_occ,
                                    comp.base_watermark,
                                );
                            }
                            if parts[p].len() == parts[p].capacity() {
                                grow_decoy_part(
                                    &mut parts[p],
                                    &mut comp.watermarks[p],
                                    comp.base_watermark,
                                );
                            }
                        }
                        parts[p].push(BijectivePosting { hash: m.hash, hit });
                    }
                } else {
                    for m in hits {
                        let p = ((m.hash >> shift) as usize) & mask;
                        let hit = PackedSeedHit::decoy(decoy_id, m.pos, m.is_rc);
                        if parts[p].len() == parts[p].capacity() {
                            grow_part_bounded(&mut parts[p], DECOY_COMPACT_BASE_WATERMARK);
                        }
                        parts[p].push(BijectivePosting { hash: m.hash, hit });
                    }
                }
            }
            Self::Bijective(v) => {
                if let Some(comp) = compactor {
                    for m in hits {
                        let hit = PackedSeedHit::decoy(decoy_id, m.pos, m.is_rc);
                        if v.len() == v.capacity() {
                            if v.len() >= comp.watermarks[0] {
                                compact_one_decoy_part(
                                    v,
                                    &mut comp.watermarks[0],
                                    comp.max_decoy_occ,
                                    comp.base_watermark,
                                );
                            }
                            if v.len() == v.capacity() {
                                grow_decoy_part(v, &mut comp.watermarks[0], comp.base_watermark);
                            }
                        }
                        v.push(BijectivePosting { hash: m.hash, hit });
                    }
                } else {
                    for m in hits {
                        v.push(BijectivePosting {
                            hash: m.hash,
                            hit: PackedSeedHit::decoy(decoy_id, m.pos, m.is_rc),
                        });
                    }
                }
            }
            Self::Colliding(v) => {
                for m in hits {
                    v.push(CollidingPosting {
                        hash: m.hash,
                        canon_kmer: 0,
                        hit: PackedSeedHit::decoy(decoy_id, m.pos, m.is_rc),
                    });
                }
            }
            Self::CollidingPartitioned { parts, hash_shift } => {
                let mask = parts.len() - 1;
                let shift = *hash_shift;
                for m in hits {
                    let p = ((m.hash >> shift) as usize) & mask;
                    let hit = PackedSeedHit::decoy(decoy_id, m.pos, m.is_rc);
                    if parts[p].len() == parts[p].capacity() {
                        grow_part_bounded(&mut parts[p], DECOY_COLLIDING_MAX_DOUBLE_CAP);
                    }
                    parts[p].push(CollidingPosting {
                        hash: m.hash,
                        canon_kmer: 0,
                        hit,
                    });
                }
            }
        }
    }

    pub(crate) fn push_colliding_decoy_hits(&mut self, decoy_id: u32, hits: &[Minimizer]) {
        match self {
            Self::CollidingPartitioned { parts, hash_shift } => {
                let mask = parts.len() - 1;
                let shift = *hash_shift;
                for m in hits {
                    let p = ((m.hash >> shift) as usize) & mask;
                    let hit = PackedSeedHit::decoy(decoy_id, m.pos, m.is_rc);
                    if parts[p].len() == parts[p].capacity() {
                        grow_part_bounded(&mut parts[p], DECOY_COLLIDING_MAX_DOUBLE_CAP);
                    }
                    parts[p].push(CollidingPosting {
                        hash: m.hash,
                        canon_kmer: m.canon_kmer,
                        hit,
                    });
                }
            }
            Self::Colliding(v) => {
                for m in hits {
                    if v.len() == v.capacity() {
                        grow_part_bounded(v, DECOY_COLLIDING_MAX_DOUBLE_CAP);
                    }
                    v.push(CollidingPosting {
                        hash: m.hash,
                        canon_kmer: m.canon_kmer,
                        hit: PackedSeedHit::decoy(decoy_id, m.pos, m.is_rc),
                    });
                }
            }
            Self::Bijective(v) => {
                for m in hits {
                    v.push(BijectivePosting {
                        hash: m.hash,
                        hit: PackedSeedHit::decoy(decoy_id, m.pos, m.is_rc),
                    });
                }
            }
            Self::BijectivePartitioned { parts, hash_shift } => {
                let mask = parts.len() - 1;
                let shift = *hash_shift;
                for m in hits {
                    let p = ((m.hash >> shift) as usize) & mask;
                    let hit = PackedSeedHit::decoy(decoy_id, m.pos, m.is_rc);
                    if parts[p].len() == parts[p].capacity() {
                        grow_part_bounded(&mut parts[p], DECOY_COMPACT_BASE_WATERMARK);
                    }
                    parts[p].push(BijectivePosting { hash: m.hash, hit });
                }
            }
        }
    }

    fn radix_bucket_shift(&self, bucket_bits: u16, key_lo_bits: u32) -> Option<u32> {
        let bb = bucket_bits as u32;
        if bb < RADIX_BITS {
            return None;
        }
        let expected_shift = bb + key_lo_bits - RADIX_BITS;
        match self {
            Self::BijectivePartitioned { parts, hash_shift }
                if parts.len() == NUM_RADIX_PARTS && *hash_shift == expected_shift =>
            {
                Some(bb - RADIX_BITS)
            }
            Self::CollidingPartitioned { parts, hash_shift }
                if parts.len() == NUM_RADIX_PARTS && *hash_shift == expected_shift =>
            {
                Some(bb - RADIX_BITS)
            }
            _ => None,
        }
    }

    fn part_slice(&self, part_idx: usize) -> PostingSlice<'_> {
        match self {
            Self::Bijective(v) => PostingSlice::Bijective(v.as_slice()),
            Self::Colliding(v) => PostingSlice::Colliding(v.as_slice()),
            Self::BijectivePartitioned { parts, .. } => {
                PostingSlice::Bijective(parts[part_idx].as_slice())
            }
            Self::CollidingPartitioned { parts, .. } => {
                PostingSlice::Colliding(parts[part_idx].as_slice())
            }
        }
    }

    fn bucket_range_in_part(
        &self,
        b_start: usize,
        b_end: usize,
        bucket_bits: u16,
        num_buckets: usize,
        key_lo_bits: u32,
    ) -> (usize, usize, usize) {
        if let Some(b_shift) = self.radix_bucket_shift(bucket_bits, key_lo_bits) {
            let rp = b_start >> b_shift;
            debug_assert!(b_start < b_end);
            debug_assert_eq!(rp, (b_end - 1) >> b_shift);
            let rp_b_start = rp << b_shift;
            let rp_b_end = (rp + 1) << b_shift;
            let slice = self.part_slice(rp);
            let lo = if b_start == rp_b_start {
                0
            } else {
                slice.partition_point_bucket(b_start, key_lo_bits)
            };
            let hi = if b_end >= rp_b_end || b_end == num_buckets {
                slice.len()
            } else {
                slice.partition_point_bucket(b_end, key_lo_bits)
            };
            (rp, lo, hi)
        } else {
            assert!(
                !matches!(
                    self,
                    Self::BijectivePartitioned { .. } | Self::CollidingPartitioned { .. }
                ),
                "partitioned PostingVec cannot be indexed with mismatched bucket_bits={bucket_bits}/key_lo_bits={key_lo_bits}"
            );
            let slice = self.part_slice(0);
            let lo = if b_start == 0 {
                0
            } else {
                slice.partition_point_bucket(b_start, key_lo_bits)
            };
            let hi = if b_end == num_buckets {
                slice.len()
            } else {
                slice.partition_point_bucket(b_end, key_lo_bits)
            };
            (0, lo, hi)
        }
    }

    fn drop_partitions_before(&mut self, next_min_part: usize) {
        match self {
            Self::Bijective(_) | Self::Colliding(_) => {}
            Self::BijectivePartitioned { parts, .. } => {
                let limit = next_min_part.min(parts.len());
                for p in &mut parts[..limit] {
                    if !p.is_empty() || p.capacity() > 0 {
                        *p = Vec::new();
                    }
                }
            }
            Self::CollidingPartitioned { parts, .. } => {
                let limit = next_min_part.min(parts.len());
                for p in &mut parts[..limit] {
                    if !p.is_empty() || p.capacity() > 0 {
                        *p = Vec::new();
                    }
                }
            }
        }
    }
}

/// Compact L3-friendly Bloom-prefiltered sorted bucket filter of selective CSG minimizers
/// (replaces the ~1.3 GB `FxHashMap` + `FxHashSet` with ~90 MiB built directly from sorted CSG postings).
pub struct SelectiveCsgFilter {
    bloom: Vec<u64>,
    bloom_word_mask: usize,
    bucket_offsets: Vec<u32>,
    keys_u16: Vec<u16>,
    keys_u32: Vec<u32>,
    key_lo_u16: bool,
}

impl SelectiveCsgFilter {
    /// Build directly from already-sorted `csg_postings`, retaining only hashes occurring
    /// at most `max_occ` times in the transcriptome.
    pub fn build_from_sorted(
        csg_postings: &PostingVec,
        bucket_bits: u16,
        key_lo_u16: bool,
        max_occ: usize,
    ) -> Self {
        let key_lo_bits: u32 = if key_lo_u16 { 16 } else { 32 };
        let num_buckets = 1usize << (bucket_bits as usize);
        let cap = max_occ.min(u32::MAX as usize);
        let min_parts = if csg_postings
            .radix_bucket_shift(bucket_bits, key_lo_bits)
            .is_some()
        {
            NUM_RADIX_PARTS
        } else {
            1
        };
        let n_parts = (num_buckets / 4096).clamp(min_parts, 128);
        let buckets_per_part = num_buckets.div_ceil(n_parts);

        struct FilterPart {
            counts: Vec<u32>,
            k16: Vec<u16>,
            k32: Vec<u32>,
            hashes: Vec<u64>,
        }
        let part_results: Vec<FilterPart> = (0..n_parts)
            .into_par_iter()
            .map(|p| {
                let b_start = p * buckets_per_part;
                let b_end = (b_start + buckets_per_part).min(num_buckets);
                if b_start >= b_end {
                    return FilterPart {
                        counts: Vec::new(),
                        k16: Vec::new(),
                        k32: Vec::new(),
                        hashes: Vec::new(),
                    };
                }
                let (c_part, c_lo, c_hi) = csg_postings.bucket_range_in_part(
                    b_start,
                    b_end,
                    bucket_bits,
                    num_buckets,
                    key_lo_bits,
                );
                let csg_slice = csg_postings.part_slice(c_part);
                let mut counts = vec![0u32; b_end - b_start];
                let est = (c_hi - c_lo) / 2;
                let mut k16 = if key_lo_u16 {
                    Vec::with_capacity(est)
                } else {
                    Vec::new()
                };
                let mut k32 = if key_lo_u16 {
                    Vec::new()
                } else {
                    Vec::with_capacity(est)
                };
                let mut hashes = Vec::with_capacity(est);

                let mut ci = c_lo;
                while ci < c_hi {
                    let h = csg_slice.hash_at(ci);
                    let start = ci;
                    ci += 1;
                    while ci < c_hi && csg_slice.hash_at(ci) == h {
                        ci += 1;
                    }
                    if ci - start <= cap {
                        let b = (h >> key_lo_bits) as usize;
                        counts[b - b_start] += 1;
                        if key_lo_u16 {
                            k16.push(h as u16);
                        } else {
                            k32.push(h as u32);
                        }
                        hashes.push(h);
                    }
                }
                FilterPart {
                    counts,
                    k16,
                    k32,
                    hashes,
                }
            })
            .collect();

        let total_keys: usize = part_results.iter().map(|r| r.hashes.len()).sum();
        let mut bucket_offsets = vec![0u32; num_buckets + 1];
        let mut cur_b = 0usize;
        for part in &part_results {
            for &c in &part.counts {
                bucket_offsets[cur_b + 1] = c;
                cur_b += 1;
            }
        }
        for i in 1..bucket_offsets.len() {
            bucket_offsets[i] += bucket_offsets[i - 1];
        }

        // Size Bloom bitset to ~16 bits/key clamped to [8 KiB .. 32 MiB] (power-of-two words).
        let target_bits = (total_keys.saturating_mul(16))
            .next_power_of_two()
            .clamp(1 << 16, 1 << 28); // 8 KiB .. 32 MiB
        let num_words = target_bits / 64;
        let bloom_word_mask = num_words - 1;
        let mut bloom = vec![0u64; num_words];

        let mut keys_u16 = if key_lo_u16 {
            Vec::with_capacity(total_keys)
        } else {
            Vec::new()
        };
        let mut keys_u32 = if key_lo_u16 {
            Vec::new()
        } else {
            Vec::with_capacity(total_keys)
        };
        for part in part_results {
            if key_lo_u16 {
                keys_u16.extend_from_slice(&part.k16);
            } else {
                keys_u32.extend_from_slice(&part.k32);
            }
            for h in part.hashes {
                let (word_idx, bit_mask) = bloom_word_and_mask(h, bloom_word_mask);
                bloom[word_idx] |= bit_mask;
            }
        }

        Self {
            bloom,
            bloom_word_mask,
            bucket_offsets,
            keys_u16,
            keys_u32,
            key_lo_u16,
        }
    }

    #[inline]
    pub fn contains(&self, hash: u64) -> bool {
        let (word_idx, bit_mask) = bloom_word_and_mask(hash, self.bloom_word_mask);
        if (self.bloom[word_idx] & bit_mask) != bit_mask {
            return false;
        }
        if self.key_lo_u16 {
            let bucket = (hash >> 16) as usize;
            if bucket + 1 >= self.bucket_offsets.len() {
                return false;
            }
            let lo = self.bucket_offsets[bucket] as usize;
            let hi = self.bucket_offsets[bucket + 1] as usize;
            find_key_in_bucket_u16(&self.keys_u16[lo..hi], hash as u16).is_some()
        } else {
            let bucket = (hash >> 32) as usize;
            if bucket + 1 >= self.bucket_offsets.len() {
                return false;
            }
            let lo = self.bucket_offsets[bucket] as usize;
            let hi = self.bucket_offsets[bucket + 1] as usize;
            self.keys_u32[lo..hi].binary_search(&(hash as u32)).is_ok()
        }
    }
}

#[inline]
const fn bloom_word_and_mask(h: u64, word_mask: usize) -> (usize, u64) {
    let m = (h ^ (h >> 17)).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    let word_idx = ((m >> 42) as usize) & word_mask;
    let bit_mask = (1u64 << ((m >> 36) & 63))
        | (1u64 << ((m >> 30) & 63))
        | (1u64 << ((m >> 24) & 63))
        | (1u64 << ((m >> 18) & 63));
    (word_idx, bit_mask)
}

#[derive(Copy, Clone)]
struct CsgExtractParams {
    k: usize,
    w: usize,
    hash_bits: u32,
    include_jnc_seeds: bool,
}

struct GeneExtractScratch {
    min_buf: Vec<Minimizer>,
    bridge_buf: Vec<u8>,
}

impl GeneExtractScratch {
    fn new() -> Self {
        Self {
            min_buf: Vec::new(),
            bridge_buf: Vec::new(),
        }
    }
}

trait CsgGeneSource: Sync {
    fn num_genes(&self) -> usize;
    fn total_csg_bases(&self) -> usize;
    fn total_anno_jncs(&self) -> usize;
    fn extract_gene_postings<F>(
        &self,
        gene_id: u32,
        params: CsgExtractParams,
        scratch: &mut GeneExtractScratch,
        emit: F,
    ) where
        F: FnMut(u64, u64, PackedSeedHit);
}

impl CsgGeneSource for [BuiltSpliceGraph] {
    fn num_genes(&self) -> usize {
        self.len()
    }

    fn total_csg_bases(&self) -> usize {
        self.iter().map(|g| g.seq.len()).sum()
    }

    fn total_anno_jncs(&self) -> usize {
        self.iter().map(|g| g.anno_junctions.len()).sum()
    }

    fn extract_gene_postings<F>(
        &self,
        gene_id: u32,
        params: CsgExtractParams,
        scratch: &mut GeneExtractScratch,
        emit: F,
    ) where
        F: FnMut(u64, u64, PackedSeedHit),
    {
        extract_one_gene_postings(gene_id, &self[gene_id as usize], params, scratch, emit);
    }
}

struct FlatCsgSource<'a> {
    genes: &'a [GeneRecord],
    nodes: &'a [NodeRecord],
    anno_junctions: &'a [AnnoJunctionRecord],
    csg_seq: &'a [u8],
}

impl CsgGeneSource for FlatCsgSource<'_> {
    fn num_genes(&self) -> usize {
        self.genes.len()
    }

    fn total_csg_bases(&self) -> usize {
        self.csg_seq.len()
    }

    fn total_anno_jncs(&self) -> usize {
        self.anno_junctions.len()
    }

    fn extract_gene_postings<F>(
        &self,
        gene_id: u32,
        params: CsgExtractParams,
        scratch: &mut GeneExtractScratch,
        emit: F,
    ) where
        F: FnMut(u64, u64, PackedSeedHit),
    {
        extract_one_flat_gene_postings(
            gene_id,
            &self.genes[gene_id as usize],
            self.nodes,
            self.anno_junctions,
            self.csg_seq,
            params,
            scratch,
            emit,
        );
    }
}

fn extract_csg_postings_flat<S, P, F>(
    source: &S,
    params: CsgExtractParams,
    make_posting: F,
) -> Vec<P>
where
    S: CsgGeneSource + ?Sized,
    P: Copy + Send + Sync,
    F: Fn(u64, u64, PackedSeedHit) -> P + Sync,
{
    let per_gene: Vec<Vec<P>> = (0..source.num_genes())
        .into_par_iter()
        .map_init(GeneExtractScratch::new, |scratch, gene_idx| {
            let mut out = Vec::new();
            source.extract_gene_postings(gene_idx as u32, params, scratch, |h, ck, hit| {
                out.push(make_posting(h, ck, hit));
            });
            out
        })
        .collect();
    let total: usize = per_gene.iter().map(Vec::len).sum();
    let mut flat = Vec::with_capacity(total);
    for mut v in per_gene {
        flat.append(&mut v);
    }
    flat
}

fn extract_csg_postings_partitioned<S, P, F>(
    source: &S,
    params: CsgExtractParams,
    hash_shift: u32,
    make_posting: F,
) -> Vec<Vec<P>>
where
    S: CsgGeneSource + ?Sized,
    P: Copy + Send + Sync,
    F: Fn(u64, u64, PackedSeedHit) -> P + Sync,
{
    let num_genes = source.num_genes();
    let total_csg_bases = source.total_csg_bases();
    let total_anno_jncs = if params.include_jnc_seeds && params.k > 1 {
        source.total_anno_jncs()
    } else {
        0
    };
    let est_total = total_csg_bases
        .saturating_mul(2)
        .saturating_add(total_anno_jncs.saturating_mul(2 * params.k.saturating_sub(1)))
        / (params.w + 1);
    let init_part_cap = if num_genes >= 256 {
        (est_total / NUM_RADIX_PARTS).saturating_mul(108) / 100
    } else {
        0
    };
    let mut parts: Vec<Vec<P>> = (0..NUM_RADIX_PARTS)
        .map(|_| Vec::with_capacity(init_part_cap))
        .collect();

    let n_workers = rayon::current_num_threads()
        .min(num_genes.div_ceil(EXTRACT_WORK_GRAIN))
        .clamp(1, 32);

    if n_workers == 1 {
        let mut scratch = GeneExtractScratch::new();
        for gene_idx in 0..num_genes {
            source.extract_gene_postings(gene_idx as u32, params, &mut scratch, |h, ck, hit| {
                let p = ((h >> hash_shift) as usize) & (NUM_RADIX_PARTS - 1);
                parts[p].push(make_posting(h, ck, hit));
            });
        }
        return parts;
    }

    struct WorkerState<P> {
        scratch: GeneExtractScratch,
        buckets: Vec<Vec<P>>,
    }

    let mut workers: Vec<WorkerState<P>> = (0..n_workers)
        .map(|_| WorkerState {
            scratch: GeneExtractScratch::new(),
            buckets: (0..NUM_RADIX_PARTS).map(|_| Vec::new()).collect(),
        })
        .collect();

    let num_batches = num_genes.div_ceil(EXTRACT_BATCH_GENES);
    for batch_idx in 0..num_batches {
        let base_gene_idx = batch_idx * EXTRACT_BATCH_GENES;
        let batch_len = (num_genes - base_gene_idx).min(EXTRACT_BATCH_GENES);
        let next_local = AtomicUsize::new(0);

        workers.par_iter_mut().for_each(|ws| {
            for b in &mut ws.buckets {
                b.clear();
            }
            loop {
                let lo = next_local.fetch_add(EXTRACT_WORK_GRAIN, Ordering::Relaxed);
                if lo >= batch_len {
                    break;
                }
                let hi = (lo + EXTRACT_WORK_GRAIN).min(batch_len);
                for local_idx in lo..hi {
                    let gene_id = (base_gene_idx + local_idx) as u32;
                    source.extract_gene_postings(
                        gene_id,
                        params,
                        &mut ws.scratch,
                        |h, ck, hit| {
                            let p = ((h >> hash_shift) as usize) & (NUM_RADIX_PARTS - 1);
                            ws.buckets[p].push(make_posting(h, ck, hit));
                        },
                    );
                }
            }
        });

        let is_last_batch = batch_idx + 1 == num_batches;
        parts.par_iter_mut().enumerate().for_each(|(p, dst)| {
            let add: usize = workers.iter().map(|ws| ws.buckets[p].len()).sum();
            if add == 0 {
                return;
            }
            if dst.len() + add > dst.capacity() {
                if is_last_batch {
                    dst.reserve_exact(add);
                } else {
                    let extra = (dst.capacity() / 4).max(256);
                    dst.reserve_exact(add.saturating_add(extra));
                }
            }
            for ws in &workers {
                dst.extend_from_slice(&ws.buckets[p]);
            }
        });
    }

    parts
}

fn extract_csg_postings_from_source<S: CsgGeneSource + ?Sized>(
    source: &S,
    k: usize,
    w: usize,
    hash_bits: u32,
    include_jnc_seeds: bool,
) -> PostingVec {
    let bijective = is_bijective_hash(k, hash_bits);
    if source.num_genes() == 0 {
        return PostingVec::empty(bijective);
    }
    let params = CsgExtractParams {
        k,
        w,
        hash_bits,
        include_jnc_seeds,
    };
    if hash_bits < 16 + RADIX_BITS {
        if bijective {
            PostingVec::Bijective(extract_csg_postings_flat(source, params, |h, _, hit| {
                BijectivePosting { hash: h, hit }
            }))
        } else {
            PostingVec::Colliding(extract_csg_postings_flat(source, params, |h, ck, hit| {
                CollidingPosting {
                    hash: h,
                    canon_kmer: ck,
                    hit,
                }
            }))
        }
    } else {
        let hash_shift = hash_bits - RADIX_BITS;
        if bijective {
            let parts =
                extract_csg_postings_partitioned(source, params, hash_shift, |h, _, hit| {
                    BijectivePosting { hash: h, hit }
                });
            PostingVec::BijectivePartitioned { parts, hash_shift }
        } else {
            let parts =
                extract_csg_postings_partitioned(source, params, hash_shift, |h, ck, hit| {
                    CollidingPosting {
                        hash: h,
                        canon_kmer: ck,
                        hit,
                    }
                });
            PostingVec::CollidingPartitioned { parts, hash_shift }
        }
    }
}

/// Extract CSG node minimizers and (optionally) annotated junction-bridge minimizers
/// across all splice graphs in bounded parallel batches scattered into 64 top-bit radix partitions.
pub fn extract_csg_postings(
    graphs: &[BuiltSpliceGraph],
    k: usize,
    w: usize,
    hash_bits: u32,
    include_jnc_seeds: bool,
) -> PostingVec {
    extract_csg_postings_from_source(graphs, k, w, hash_bits, include_jnc_seeds)
}

/// Extract CSG node minimizers and (optionally) annotated junction-bridge minimizers
/// directly from flattened `.lidx` graph section tables without retaining `BuiltSpliceGraph`s.
#[allow(clippy::too_many_arguments)]
pub(crate) fn extract_csg_postings_from_flat(
    genes: &[GeneRecord],
    nodes: &[NodeRecord],
    anno_junctions: &[AnnoJunctionRecord],
    csg_seq: &[u8],
    k: usize,
    w: usize,
    hash_bits: u32,
    include_jnc_seeds: bool,
) -> PostingVec {
    let source = FlatCsgSource {
        genes,
        nodes,
        anno_junctions,
        csg_seq,
    };
    extract_csg_postings_from_source(&source, k, w, hash_bits, include_jnc_seeds)
}

fn are_node_records_contiguous(prev: &NodeRecord, next: &NodeRecord, strand: bool) -> bool {
    if strand {
        prev.genomic_coord + prev.len == next.genomic_coord
    } else {
        next.genomic_coord + next.len == prev.genomic_coord
    }
}

#[allow(clippy::too_many_arguments)]
fn extract_one_flat_gene_postings<F>(
    gene_id: u32,
    gene: &GeneRecord,
    all_nodes: &[NodeRecord],
    all_anno_junctions: &[AnnoJunctionRecord],
    all_csg_seq: &[u8],
    params: CsgExtractParams,
    scratch: &mut GeneExtractScratch,
    mut emit: F,
) where
    F: FnMut(u64, u64, PackedSeedHit),
{
    let k = params.k;
    let w = params.w;
    let hash_bits = params.hash_bits;
    let include_jnc_seeds = params.include_jnc_seeds;
    let bijective = is_bijective_hash(k, hash_bits);
    let min_buf = &mut scratch.min_buf;
    let bridge_buf = &mut scratch.bridge_buf;

    let strand = gene.is_pos_strand();
    let seq_base = gene.seq_offset as usize;
    let seq = &all_csg_seq[seq_base..seq_base + (gene.seq_len as usize)];
    let node_base = gene.node_offset as usize;
    let nodes = &all_nodes[node_base..node_base + (gene.num_nodes as usize)];
    let jnc_base = gene.anno_jnc_offset as usize;
    let anno_junctions = &all_anno_junctions[jnc_base..jnc_base + (gene.num_anno_jnc as usize)];

    // 1. Extract minimizers across contiguous exonic runs so short AA/AD nodes don't miss boundary seeds.
    let mut run_start = 0usize;
    while run_start < nodes.len() {
        let mut run_end = run_start;
        while run_end + 1 < nodes.len()
            && are_node_records_contiguous(&nodes[run_end], &nodes[run_end + 1], strand)
        {
            run_end += 1;
        }

        let seq_start = nodes[run_start].gene_seq_offset as usize;
        let last_nd = &nodes[run_end];
        let seq_end = (last_nd.gene_seq_offset + last_nd.len) as usize;
        let run_seq = &seq[seq_start..seq_end];

        let mut cur_node = run_start;
        if bijective {
            for_each_minimizer(run_seq, k, w, hash_bits, |m| {
                let gene_off = (seq_start as u32) + m.pos;
                while cur_node < run_end
                    && gene_off >= nodes[cur_node].gene_seq_offset + nodes[cur_node].len
                {
                    cur_node += 1;
                }
                let node_off = gene_off - nodes[cur_node].gene_seq_offset;
                emit(
                    m.hash,
                    0,
                    PackedSeedHit::csg_node(gene_id, cur_node as u16, node_off, m.is_rc),
                );
            });
        } else {
            extract_minimizers(run_seq, k, w, hash_bits, min_buf);
            for m in min_buf.iter() {
                let gene_off = (seq_start as u32) + m.pos;
                while cur_node < run_end
                    && gene_off >= nodes[cur_node].gene_seq_offset + nodes[cur_node].len
                {
                    cur_node += 1;
                }
                let node_off = gene_off - nodes[cur_node].gene_seq_offset;
                emit(
                    m.hash,
                    m.canon_kmer,
                    PackedSeedHit::csg_node(gene_id, cur_node as u16, node_off, m.is_rc),
                );
            }
        }

        run_start = run_end + 1;
    }

    // 2. Optionally extract annotated junction-bridge minimizers: (k-1)+(k-1).
    if include_jnc_seeds && k > 1 {
        let flank = k - 1;
        for (jnc_idx, jnc) in anno_junctions.iter().enumerate() {
            let src = jnc.src_node as usize;
            let dst = jnc.dst_node as usize;

            let src_end = (nodes[src].gene_seq_offset + nodes[src].len) as usize;
            let mut left_start = nodes[src].gene_seq_offset as usize;
            let mut cur = src;
            while src_end - left_start < flank
                && cur > 0
                && are_node_records_contiguous(&nodes[cur - 1], &nodes[cur], strand)
            {
                cur -= 1;
                left_start = nodes[cur].gene_seq_offset as usize;
            }
            let left_slice = &seq[left_start.max(src_end.saturating_sub(flank))..src_end];

            let dst_start = nodes[dst].gene_seq_offset as usize;
            let mut right_end = dst_start + (nodes[dst].len as usize);
            let mut cur = dst;
            while right_end - dst_start < flank
                && cur + 1 < nodes.len()
                && are_node_records_contiguous(&nodes[cur], &nodes[cur + 1], strand)
            {
                cur += 1;
                right_end += nodes[cur].len as usize;
            }
            let right_slice = &seq[dst_start..right_end.min(dst_start + flank)];

            if left_slice.len() + right_slice.len() < k {
                continue;
            }
            bridge_buf.clear();
            bridge_buf.extend_from_slice(left_slice);
            bridge_buf.extend_from_slice(right_slice);

            let left_len = left_slice.len() as u32;
            if bijective {
                for_each_minimizer(bridge_buf, k, w, hash_bits, |m| {
                    if m.pos < left_len && m.pos + (k as u32) > left_len {
                        let left_overhang = (left_len - m.pos) as u8;
                        emit(
                            m.hash,
                            0,
                            PackedSeedHit::anno_junction(
                                gene_id,
                                jnc_idx as u32,
                                left_overhang,
                                m.is_rc,
                            ),
                        );
                    }
                });
            } else {
                extract_minimizers(bridge_buf, k, w, hash_bits, min_buf);
                for m in min_buf.iter() {
                    if m.pos < left_len && m.pos + (k as u32) > left_len {
                        let left_overhang = (left_len - m.pos) as u8;
                        emit(
                            m.hash,
                            m.canon_kmer,
                            PackedSeedHit::anno_junction(
                                gene_id,
                                jnc_idx as u32,
                                left_overhang,
                                m.is_rc,
                            ),
                        );
                    }
                }
            }
        }
    }
}

fn extract_one_gene_postings<F>(
    gene_id: u32,
    sg: &BuiltSpliceGraph,
    params: CsgExtractParams,
    scratch: &mut GeneExtractScratch,
    mut emit: F,
) where
    F: FnMut(u64, u64, PackedSeedHit),
{
    let k = params.k;
    let w = params.w;
    let hash_bits = params.hash_bits;
    let include_jnc_seeds = params.include_jnc_seeds;
    let bijective = is_bijective_hash(k, hash_bits);
    let min_buf = &mut scratch.min_buf;
    let bridge_buf = &mut scratch.bridge_buf;

    // 1. Extract minimizers across contiguous exonic runs so short AA/AD nodes don't miss boundary seeds.
    let mut run_start = 0usize;
    while run_start < sg.nodes.len() {
        let mut run_end = run_start;
        while run_end + 1 < sg.nodes.len()
            && crate::graph::builder::are_nodes_contiguous(
                &sg.nodes[run_end],
                &sg.nodes[run_end + 1],
                sg.strand,
            )
        {
            run_end += 1;
        }

        let seq_start = sg.nodes[run_start].gene_seq_offset as usize;
        let last_nd = &sg.nodes[run_end];
        let seq_end = (last_nd.gene_seq_offset + last_nd.len) as usize;
        let run_seq = &sg.seq[seq_start..seq_end];

        let mut cur_node = run_start;
        if bijective {
            for_each_minimizer(run_seq, k, w, hash_bits, |m| {
                let gene_off = (seq_start as u32) + m.pos;
                while cur_node < run_end
                    && gene_off >= sg.nodes[cur_node].gene_seq_offset + sg.nodes[cur_node].len
                {
                    cur_node += 1;
                }
                let node_off = gene_off - sg.nodes[cur_node].gene_seq_offset;
                emit(
                    m.hash,
                    0,
                    PackedSeedHit::csg_node(gene_id, cur_node as u16, node_off, m.is_rc),
                );
            });
        } else {
            extract_minimizers(run_seq, k, w, hash_bits, min_buf);
            for m in min_buf.iter() {
                let gene_off = (seq_start as u32) + m.pos;
                while cur_node < run_end
                    && gene_off >= sg.nodes[cur_node].gene_seq_offset + sg.nodes[cur_node].len
                {
                    cur_node += 1;
                }
                let node_off = gene_off - sg.nodes[cur_node].gene_seq_offset;
                emit(
                    m.hash,
                    m.canon_kmer,
                    PackedSeedHit::csg_node(gene_id, cur_node as u16, node_off, m.is_rc),
                );
            }
        }

        run_start = run_end + 1;
    }

    // 2. Optionally extract annotated junction-bridge minimizers: (k-1)+(k-1).
    if include_jnc_seeds && k > 1 {
        let flank = k - 1;
        for (jnc_idx, jnc) in sg.anno_junctions.iter().enumerate() {
            let src = jnc.src_node as usize;
            let dst = jnc.dst_node as usize;

            let src_end = (sg.nodes[src].gene_seq_offset + sg.nodes[src].len) as usize;
            let mut left_start = sg.nodes[src].gene_seq_offset as usize;
            let mut cur = src;
            while src_end - left_start < flank
                && cur > 0
                && crate::graph::builder::are_nodes_contiguous(
                    &sg.nodes[cur - 1],
                    &sg.nodes[cur],
                    sg.strand,
                )
            {
                cur -= 1;
                left_start = sg.nodes[cur].gene_seq_offset as usize;
            }
            let left_slice = &sg.seq[left_start.max(src_end.saturating_sub(flank))..src_end];

            let dst_start = sg.nodes[dst].gene_seq_offset as usize;
            let mut right_end = dst_start + (sg.nodes[dst].len as usize);
            let mut cur = dst;
            while right_end - dst_start < flank
                && cur + 1 < sg.nodes.len()
                && crate::graph::builder::are_nodes_contiguous(
                    &sg.nodes[cur],
                    &sg.nodes[cur + 1],
                    sg.strand,
                )
            {
                cur += 1;
                right_end += sg.nodes[cur].len as usize;
            }
            let right_slice = &sg.seq[dst_start..right_end.min(dst_start + flank)];

            if left_slice.len() + right_slice.len() < k {
                continue;
            }
            bridge_buf.clear();
            bridge_buf.extend_from_slice(left_slice);
            bridge_buf.extend_from_slice(right_slice);

            let left_len = left_slice.len() as u32;
            if bijective {
                for_each_minimizer(bridge_buf, k, w, hash_bits, |m| {
                    if m.pos < left_len && m.pos + (k as u32) > left_len {
                        let left_overhang = (left_len - m.pos) as u8;
                        emit(
                            m.hash,
                            0,
                            PackedSeedHit::anno_junction(
                                gene_id,
                                jnc_idx as u32,
                                left_overhang,
                                m.is_rc,
                            ),
                        );
                    }
                });
            } else {
                extract_minimizers(bridge_buf, k, w, hash_bits, min_buf);
                for m in min_buf.iter() {
                    if m.pos < left_len && m.pos + (k as u32) > left_len {
                        let left_overhang = (left_len - m.pos) as u8;
                        emit(
                            m.hash,
                            m.canon_kmer,
                            PackedSeedHit::anno_junction(
                                gene_id,
                                jnc_idx as u32,
                                left_overhang,
                                m.is_rc,
                            ),
                        );
                    }
                }
            }
        }
    }
}

/// Built `.lidx v2` 2-level bucket-packed CSG minimizer table + decoupled lazy decoy minimizer table.
pub struct BuiltMinimizerTable {
    pub bucket_bits: u16,
    pub key_lo_u16: bool,
    pub num_min_keys: u64,
    pub bucket_offsets: Vec<u32>,
    pub min_buckets: Vec<u16>,
    pub postings: Vec<PackedSeedHit>,
    pub decoy_bucket_offsets: Vec<u32>,
    pub decoy_min_buckets: Vec<u16>,
    pub decoy_postings: Vec<PackedSeedHit>,
    pub num_hash_collisions: u64,
    pub hash_may_collide: bool,
}

/// Per-partition exact layout computed during the parallel read-only count pass.
#[derive(Copy, Clone, Debug)]
pub struct MinimizerPartPlan {
    c_part: usize,
    c_lo: usize,
    c_hi: usize,
    d_part: usize,
    d_lo: usize,
    d_hi: usize,
    num_keys: usize,
    num_postings: usize,
    num_decoy_keys: usize,
    num_decoy_postings: usize,
    collisions: u64,
    c_posting_base: u64,
    d_posting_base: u64,
}

/// Exact table sizing and per-partition posting bases computed by `plan_minimizer_table`.
pub struct MinimizerTablePlan {
    pub bucket_bits: u16,
    pub key_lo_u16: bool,
    pub words_per_entry: usize,
    pub total_keys: usize,
    pub total_postings: usize,
    pub total_decoy_keys: usize,
    pub total_decoy_postings: usize,
    pub num_hash_collisions: u64,
    pub hash_may_collide: bool,
    pub parts: Vec<MinimizerPartPlan>,
}

/// Emitted payload for a single bucket partition, ready to stream directly to `.lidx`.
pub struct MinimizerPartEmit {
    pub min_buckets: Vec<u16>,
    pub postings: Vec<PackedSeedHit>,
    pub decoy_min_buckets: Vec<u16>,
    pub decoy_postings: Vec<PackedSeedHit>,
}

#[allow(clippy::too_many_arguments)]
fn count_minimizer_part(
    csg_postings: &PostingVec,
    decoy_postings: &PostingVec,
    part_idx: usize,
    buckets_per_part: usize,
    bucket_bits: u16,
    num_buckets: usize,
    key_lo_bits: u32,
    bijective: bool,
    max_csg_occ: usize,
    max_decoy_occ: usize,
    c_counts: &mut [u32],
    mut d_counts: Option<&mut [u32]>,
) -> MinimizerPartPlan {
    let b_start = part_idx * buckets_per_part;
    let b_end = b_start + c_counts.len();
    if b_start >= b_end {
        return MinimizerPartPlan {
            c_part: 0,
            c_lo: 0,
            c_hi: 0,
            d_part: 0,
            d_lo: 0,
            d_hi: 0,
            num_keys: 0,
            num_postings: 0,
            num_decoy_keys: 0,
            num_decoy_postings: 0,
            collisions: 0,
            c_posting_base: 0,
            d_posting_base: 0,
        };
    }

    let (c_part, c_lo, c_hi) = csg_postings.bucket_range_in_part(
        b_start,
        b_end,
        bucket_bits,
        num_buckets,
        key_lo_bits,
    );
    let (d_part, d_lo, d_hi) = if d_counts.is_some() {
        decoy_postings.bucket_range_in_part(b_start, b_end, bucket_bits, num_buckets, key_lo_bits)
    } else {
        (0, 0, 0)
    };
    let csg_slice = csg_postings.part_slice(c_part);
    let decoy_slice = decoy_postings.part_slice(d_part);

    let mut num_keys = 0usize;
    let mut num_postings = 0usize;
    let mut num_decoy_keys = 0usize;
    let mut num_decoy_postings = 0usize;
    let mut collisions = 0u64;
    let mut ci = c_lo;
    let mut di = d_lo;

    while ci < c_hi {
        let bucket = (csg_slice.hash_at(ci) >> key_lo_bits) as usize;
        let mut n = 0u32;
        let mut dn = 0u32;

        while ci < c_hi && ((csg_slice.hash_at(ci) >> key_lo_bits) as usize) == bucket {
            let cur_hash = csg_slice.hash_at(ci);
            let c_start = ci;
            let first_canon = csg_slice.canon_at(ci);
            let mut saw_collision = false;

            while ci < c_hi && csg_slice.hash_at(ci) == cur_hash {
                if !bijective && csg_slice.canon_at(ci) != first_canon {
                    saw_collision = true;
                }
                ci += 1;
            }

            while di < d_hi && decoy_slice.hash_at(di) < cur_hash {
                di += 1;
            }
            let d_start = di;
            while di < d_hi && decoy_slice.hash_at(di) == cur_hash {
                if !bijective && decoy_slice.canon_at(di) != first_canon {
                    saw_collision = true;
                }
                di += 1;
            }
            if saw_collision {
                collisions += 1;
            }

            let mut c_cnt = 0usize;
            let mut c_trunc = false;
            let mut last_hit = u64::MAX;
            for i in c_start..ci {
                let hit = csg_slice.hit_at(i).0;
                if hit != last_hit {
                    last_hit = hit;
                    if c_cnt < max_csg_occ {
                        c_cnt += 1;
                    } else {
                        c_trunc = true;
                        break;
                    }
                }
            }
            if !(c_cnt == 1 && !c_trunc) {
                num_postings += c_cnt.min(u16::MAX as usize);
            }

            let mut d_cnt = 0usize;
            let mut d_trunc = false;
            last_hit = u64::MAX;
            for i in d_start..di {
                let hit = decoy_slice.hit_at(i).0;
                if hit != last_hit {
                    last_hit = hit;
                    if d_cnt < max_decoy_occ {
                        d_cnt += 1;
                    } else {
                        d_trunc = true;
                        break;
                    }
                }
            }

            let has_decoy = d_cnt > 0 || (d_trunc && max_decoy_occ > 0);
            n += 1;
            if has_decoy {
                dn += 1;
                if !(d_cnt == 1 && !d_trunc) {
                    num_decoy_postings += d_cnt.min(u8::MAX as usize);
                }
            }
        }

        c_counts[bucket - b_start] = n;
        num_keys += n as usize;
        if dn > 0 {
            if let Some(ref mut dc) = d_counts {
                dc[bucket - b_start] = dn;
            }
            num_decoy_keys += dn as usize;
        }
    }

    MinimizerPartPlan {
        c_part,
        c_lo,
        c_hi,
        d_part,
        d_lo,
        d_hi,
        num_keys,
        num_postings,
        num_decoy_keys,
        num_decoy_postings,
        collisions,
        c_posting_base: 0,
        d_posting_base: 0,
    }
}

fn emit_minimizer_part(
    csg_postings: &PostingVec,
    decoy_postings: &PostingVec,
    part: &MinimizerPartPlan,
    key_lo_u16: bool,
    max_csg_occ: usize,
    max_decoy_occ: usize,
) -> MinimizerPartEmit {
    if part.c_lo >= part.c_hi {
        return MinimizerPartEmit {
            min_buckets: Vec::new(),
            postings: Vec::new(),
            decoy_min_buckets: Vec::new(),
            decoy_postings: Vec::new(),
        };
    }

    let key_lo_bits: u32 = if key_lo_u16 { 16 } else { 32 };
    let words_per_entry = if key_lo_u16 { 5usize } else { 6usize };

    let mut min_buckets: Vec<u16> = Vec::with_capacity(part.num_keys * words_per_entry);
    let mut postings: Vec<PackedSeedHit> = Vec::with_capacity(part.num_postings);
    let mut decoy_min_buckets: Vec<u16> =
        Vec::with_capacity(part.num_decoy_keys * words_per_entry);
    let mut dec_postings: Vec<PackedSeedHit> = Vec::with_capacity(part.num_decoy_postings);

    // Reusable scratch vectors (zero per-key heap allocations).
    let mut c_uniq: Vec<PackedSeedHit> = Vec::with_capacity(max_csg_occ.min(256));
    let mut d_uniq: Vec<PackedSeedHit> = Vec::with_capacity(max_decoy_occ.min(64));
    let mut b_keys_u16: Vec<u16> = Vec::with_capacity(32);
    let mut b_keys_u32: Vec<u32> = Vec::with_capacity(32);
    let mut b_slots: Vec<u64> = Vec::with_capacity(32);
    let mut d_keys_u16: Vec<u16> = Vec::with_capacity(16);
    let mut d_keys_u32: Vec<u32> = Vec::with_capacity(16);
    let mut d_slots: Vec<u64> = Vec::with_capacity(16);

    let csg_slice = csg_postings.part_slice(part.c_part);
    let decoy_slice = decoy_postings.part_slice(part.d_part);
    let mut ci = part.c_lo;
    let mut di = part.d_lo;
    let c_hi = part.c_hi;
    let d_hi = part.d_hi;

    while ci < c_hi {
        let bucket = (csg_slice.hash_at(ci) >> key_lo_bits) as usize;
        b_keys_u16.clear();
        b_keys_u32.clear();
        b_slots.clear();
        d_keys_u16.clear();
        d_keys_u32.clear();
        d_slots.clear();

        while ci < c_hi && ((csg_slice.hash_at(ci) >> key_lo_bits) as usize) == bucket {
            let cur_hash = csg_slice.hash_at(ci);
            let c_start = ci;
            while ci < c_hi && csg_slice.hash_at(ci) == cur_hash {
                ci += 1;
            }

            while di < d_hi && decoy_slice.hash_at(di) < cur_hash {
                di += 1;
            }
            let d_start = di;
            while di < d_hi && decoy_slice.hash_at(di) == cur_hash {
                di += 1;
            }

            c_uniq.clear();
            let mut c_trunc = false;
            let mut last_hit = u64::MAX;
            for i in c_start..ci {
                let hit = csg_slice.hit_at(i);
                if hit.0 != last_hit {
                    last_hit = hit.0;
                    if c_uniq.len() < max_csg_occ {
                        c_uniq.push(hit);
                    } else {
                        c_trunc = true;
                        break;
                    }
                }
            }

            d_uniq.clear();
            let mut d_trunc = false;
            last_hit = u64::MAX;
            for i in d_start..di {
                let hit = decoy_slice.hit_at(i);
                if hit.0 != last_hit {
                    last_hit = hit.0;
                    if d_uniq.len() < max_decoy_occ {
                        d_uniq.push(hit);
                    } else {
                        d_trunc = true;
                        break;
                    }
                }
            }

            let has_decoy = !d_uniq.is_empty() || (d_trunc && max_decoy_occ > 0);
            if key_lo_u16 {
                b_keys_u16.push(cur_hash as u16);
            } else {
                b_keys_u32.push(cur_hash as u32);
            }

            // Inline ALL singleton CSG keys (~91.1% on GRCh38!), storing `has_decoy` in bit 62.
            if c_uniq.len() == 1 && !c_trunc {
                b_slots.push(pack_csg_inline_slot(c_uniq[0], has_decoy));
            } else {
                let off_abs = part.c_posting_base + (postings.len() as u64);
                let c_cnt = c_uniq.len().min(u16::MAX as usize) as u16;
                postings.extend_from_slice(&c_uniq[..c_cnt as usize]);
                b_slots.push(pack_csg_multi_slot(off_abs, c_cnt, c_trunc, has_decoy));
            }

            if has_decoy {
                if key_lo_u16 {
                    d_keys_u16.push(cur_hash as u16);
                } else {
                    d_keys_u32.push(cur_hash as u32);
                }
                if d_uniq.len() == 1 && !d_trunc {
                    debug_assert!((d_uniq[0].0 >> 63) == 0);
                    d_slots.push(d_uniq[0].0);
                } else {
                    let d_off_abs = part.d_posting_base + (dec_postings.len() as u64);
                    let d_cnt = d_uniq.len().min(u8::MAX as usize) as u8;
                    dec_postings.extend_from_slice(&d_uniq[..d_cnt as usize]);
                    d_slots.push(pack_decoy_multi_slot(d_off_abs, d_cnt, d_trunc));
                }
            }
        }

        if key_lo_u16 {
            min_buckets.extend_from_slice(&b_keys_u16);
        } else {
            for &k32 in &b_keys_u32 {
                write_u32_to_u16(&mut min_buckets, k32);
            }
        }
        for &slot in &b_slots {
            write_u64_to_u16(&mut min_buckets, slot);
        }

        if !d_slots.is_empty() {
            if key_lo_u16 {
                decoy_min_buckets.extend_from_slice(&d_keys_u16);
            } else {
                for &k32 in &d_keys_u32 {
                    write_u32_to_u16(&mut decoy_min_buckets, k32);
                }
            }
            for &slot in &d_slots {
                write_u64_to_u16(&mut decoy_min_buckets, slot);
            }
        }
    }

    debug_assert_eq!(min_buckets.len(), part.num_keys * words_per_entry);
    debug_assert_eq!(postings.len(), part.num_postings);
    debug_assert_eq!(decoy_min_buckets.len(), part.num_decoy_keys * words_per_entry);
    debug_assert_eq!(dec_postings.len(), part.num_decoy_postings);

    MinimizerPartEmit {
        min_buckets,
        postings,
        decoy_min_buckets,
        decoy_postings: dec_postings,
    }
}

/// Run the parallel read-only count pass over already-sorted `csg_postings` and `decoy_postings`,
/// returning exact section sizes, per-partition absolute posting bases, and prefix-summed bucket
/// offset tables (`bucket_offsets`, `decoy_bucket_offsets`).
pub fn plan_minimizer_table(
    csg_postings: &PostingVec,
    decoy_postings: &PostingVec,
    k: usize,
    bucket_bits: u16,
    key_lo_u16: bool,
    max_csg_occ: usize,
    max_decoy_occ: usize,
) -> (MinimizerTablePlan, Vec<u32>, Vec<u32>) {
    let key_lo_bits: u32 = if key_lo_u16 { 16 } else { 32 };
    let hash_bits = (bucket_bits as u32) + key_lo_bits;
    let bijective = is_bijective_hash(k, hash_bits);
    let num_buckets = 1usize << (bucket_bits as usize);
    let has_any_decoy_input = !decoy_postings.is_empty();

    let min_parts = if csg_postings
        .radix_bucket_shift(bucket_bits, key_lo_bits)
        .is_some()
        || decoy_postings
            .radix_bucket_shift(bucket_bits, key_lo_bits)
            .is_some()
    {
        NUM_RADIX_PARTS
    } else {
        1
    };
    let n_parts = (num_buckets / 4096).clamp(min_parts, 256);
    let buckets_per_part = num_buckets.div_ceil(n_parts);
    let words_per_entry = if key_lo_u16 { 5usize } else { 6usize };

    let mut bucket_offsets = vec![0u32; num_buckets + 1];
    let mut decoy_bucket_offsets = if has_any_decoy_input {
        vec![0u32; num_buckets + 1]
    } else {
        Vec::new()
    };

    let mut parts: Vec<MinimizerPartPlan> = if has_any_decoy_input {
        bucket_offsets[1..]
            .par_chunks_mut(buckets_per_part)
            .zip(decoy_bucket_offsets[1..].par_chunks_mut(buckets_per_part))
            .enumerate()
            .map(|(p, (c_counts, d_counts))| {
                count_minimizer_part(
                    csg_postings,
                    decoy_postings,
                    p,
                    buckets_per_part,
                    bucket_bits,
                    num_buckets,
                    key_lo_bits,
                    bijective,
                    max_csg_occ,
                    max_decoy_occ,
                    c_counts,
                    Some(d_counts),
                )
            })
            .collect()
    } else {
        bucket_offsets[1..]
            .par_chunks_mut(buckets_per_part)
            .enumerate()
            .map(|(p, c_counts)| {
                count_minimizer_part(
                    csg_postings,
                    decoy_postings,
                    p,
                    buckets_per_part,
                    bucket_bits,
                    num_buckets,
                    key_lo_bits,
                    bijective,
                    max_csg_occ,
                    max_decoy_occ,
                    c_counts,
                    None,
                )
            })
            .collect()
    };

    let mut total_keys = 0usize;
    let mut total_postings = 0usize;
    let mut total_decoy_keys = 0usize;
    let mut total_decoy_postings = 0usize;
    let mut num_hash_collisions = 0u64;
    for p in &mut parts {
        p.c_posting_base = total_postings as u64;
        p.d_posting_base = total_decoy_postings as u64;
        total_keys += p.num_keys;
        total_postings += p.num_postings;
        total_decoy_keys += p.num_decoy_keys;
        total_decoy_postings += p.num_decoy_postings;
        num_hash_collisions += p.collisions;
    }

    assert!(
        total_keys <= u32::MAX as usize && total_decoy_keys <= u32::MAX as usize,
        "minimizer key count exceeds u32 bucket-offset capacity"
    );
    assert!(
        total_postings < (1usize << 36),
        "CSG posting count {total_postings} exceeds 36-bit slot offset capacity"
    );
    assert!(
        total_decoy_postings < (1usize << 36),
        "decoy posting count {total_decoy_postings} exceeds 36-bit slot offset capacity"
    );

    for i in 1..bucket_offsets.len() {
        bucket_offsets[i] += bucket_offsets[i - 1];
    }
    if total_decoy_keys > 0 {
        for i in 1..decoy_bucket_offsets.len() {
            decoy_bucket_offsets[i] += decoy_bucket_offsets[i - 1];
        }
    } else {
        decoy_bucket_offsets = Vec::new();
    }

    let plan = MinimizerTablePlan {
        bucket_bits,
        key_lo_u16,
        words_per_entry,
        total_keys,
        total_postings,
        total_decoy_keys,
        total_decoy_postings,
        num_hash_collisions,
        hash_may_collide: !bijective,
        parts,
    };
    (plan, bucket_offsets, decoy_bucket_offsets)
}

/// Emit the minimizer and decoy bucket/posting tables in bounded-memory parallel batches,
/// taking `csg_postings` and `decoy_postings` by value and freeing finished radix partitions
/// progressively after each batch.
pub fn stream_minimizer_table_batches<F>(
    mut csg_postings: PostingVec,
    mut decoy_postings: PostingVec,
    plan: &MinimizerTablePlan,
    max_csg_occ: usize,
    max_decoy_occ: usize,
    mut write_batch: F,
) -> Result<()>
where
    F: FnMut(&[MinimizerPartEmit]) -> Result<()>,
{
    let batch_size = rayon::current_num_threads().clamp(1, 32);
    let mut chunk_start = 0usize;
    while chunk_start < plan.parts.len() {
        let chunk_end = (chunk_start + batch_size).min(plan.parts.len());
        let chunk = &plan.parts[chunk_start..chunk_end];
        let batch: Vec<MinimizerPartEmit> = chunk
            .par_iter()
            .map(|part| {
                emit_minimizer_part(
                    &csg_postings,
                    &decoy_postings,
                    part,
                    plan.key_lo_u16,
                    max_csg_occ,
                    max_decoy_occ,
                )
            })
            .collect();
        write_batch(&batch)?;
        let next_c_part = plan.parts.get(chunk_end).map_or(usize::MAX, |p| p.c_part);
        let next_d_part = plan.parts.get(chunk_end).map_or(usize::MAX, |p| p.d_part);
        csg_postings.drop_partitions_before(next_c_part);
        decoy_postings.drop_partitions_before(next_d_part);
        chunk_start = chunk_end;
    }
    Ok(())
}

/// Filter surviving decoy hits for a hash from a mmap'd base `.lidx` decoy minimizer table,
/// skipping any `decoy_id` marked in `dead_decoys` (e.g., colliding with newly added `--sj` exons).
#[inline]
fn filter_base_decoys_into(
    base_decoys: MinimizerTable<'_>,
    dead_decoys: &[bool],
    hash: u64,
    max_decoy_occ: usize,
    out: &mut Vec<PackedSeedHit>,
) -> bool {
    out.clear();
    if max_decoy_occ == 0 || base_decoys.bucket_offsets.is_empty() {
        return false;
    }
    match base_decoys.lookup_decoy(hash) {
        DecoyLookup::Empty => false,
        DecoyLookup::Inline(hit) => {
            let (did, _, _) = hit.unpack_decoy();
            if !dead_decoys.get(did as usize).copied().unwrap_or(false) {
                out.push(hit);
            }
            false
        }
        DecoyLookup::Postings { hits, truncated } => {
            let mut any_dropped = false;
            for &hit in hits {
                let (did, _, _) = hit.unpack_decoy();
                if dead_decoys.get(did as usize).copied().unwrap_or(false) {
                    any_dropped = true;
                    continue;
                }
                if out.len() < max_decoy_occ {
                    out.push(hit);
                } else {
                    return true;
                }
            }
            truncated && !any_dropped
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn count_minimizer_part_with_base_decoys(
    csg_postings: &PostingVec,
    base_decoys: MinimizerTable<'_>,
    dead_decoys: &[bool],
    part_idx: usize,
    buckets_per_part: usize,
    bucket_bits: u16,
    num_buckets: usize,
    key_lo_bits: u32,
    bijective: bool,
    max_csg_occ: usize,
    max_decoy_occ: usize,
    c_counts: &mut [u32],
    mut d_counts: Option<&mut [u32]>,
) -> MinimizerPartPlan {
    let b_start = part_idx * buckets_per_part;
    let b_end = b_start + c_counts.len();
    if b_start >= b_end {
        return MinimizerPartPlan {
            c_part: 0,
            c_lo: 0,
            c_hi: 0,
            d_part: 0,
            d_lo: 0,
            d_hi: 0,
            num_keys: 0,
            num_postings: 0,
            num_decoy_keys: 0,
            num_decoy_postings: 0,
            collisions: 0,
            c_posting_base: 0,
            d_posting_base: 0,
        };
    }
    let (c_part, c_lo, c_hi) = csg_postings.bucket_range_in_part(
        b_start,
        b_end,
        bucket_bits,
        num_buckets,
        key_lo_bits,
    );
    let csg_slice = csg_postings.part_slice(c_part);

    let mut ci = c_lo;
    let mut num_keys = 0usize;
    let mut num_postings = 0usize;
    let mut num_decoy_keys = 0usize;
    let mut num_decoy_postings = 0usize;
    let mut collisions = 0u64;
    let mut d_buf: Vec<PackedSeedHit> = Vec::with_capacity(max_decoy_occ.min(64));

    while ci < c_hi {
        let bucket = (csg_slice.hash_at(ci) >> key_lo_bits) as usize;
        let mut n = 0u32;
        let mut dn = 0u32;

        while ci < c_hi && ((csg_slice.hash_at(ci) >> key_lo_bits) as usize) == bucket {
            let cur_hash = csg_slice.hash_at(ci);
            let c_start = ci;
            while ci < c_hi && csg_slice.hash_at(ci) == cur_hash {
                ci += 1;
            }

            if !bijective {
                let first_ck = csg_slice.canon_at(c_start);
                for i in (c_start + 1)..ci {
                    if csg_slice.canon_at(i) != first_ck {
                        collisions += 1;
                        break;
                    }
                }
            }

            let mut c_cnt = 0usize;
            let mut c_trunc = false;
            let mut last_hit = u64::MAX;
            for i in c_start..ci {
                let hit = csg_slice.hit_at(i).0;
                if hit != last_hit {
                    last_hit = hit;
                    if c_cnt < max_csg_occ {
                        c_cnt += 1;
                    } else {
                        c_trunc = true;
                        break;
                    }
                }
            }
            if !(c_cnt == 1 && !c_trunc) {
                num_postings += c_cnt.min(u16::MAX as usize);
            }

            let d_trunc =
                filter_base_decoys_into(base_decoys, dead_decoys, cur_hash, max_decoy_occ, &mut d_buf);
            let d_cnt = d_buf.len();
            let has_decoy = d_cnt > 0 || (d_trunc && max_decoy_occ > 0);
            n += 1;
            if has_decoy {
                dn += 1;
                if !(d_cnt == 1 && !d_trunc) {
                    num_decoy_postings += d_cnt.min(u8::MAX as usize);
                }
            }
        }

        c_counts[bucket - b_start] = n;
        num_keys += n as usize;
        if dn > 0 {
            if let Some(ref mut dc) = d_counts {
                dc[bucket - b_start] = dn;
            }
            num_decoy_keys += dn as usize;
        }
    }

    MinimizerPartPlan {
        c_part,
        c_lo,
        c_hi,
        d_part: 0,
        d_lo: 0,
        d_hi: 0,
        num_keys,
        num_postings,
        num_decoy_keys,
        num_decoy_postings,
        collisions,
        c_posting_base: 0,
        d_posting_base: 0,
    }
}

fn emit_minimizer_part_with_base_decoys(
    csg_postings: &PostingVec,
    base_decoys: MinimizerTable<'_>,
    dead_decoys: &[bool],
    part: &MinimizerPartPlan,
    key_lo_u16: bool,
    max_csg_occ: usize,
    max_decoy_occ: usize,
) -> MinimizerPartEmit {
    if part.c_lo >= part.c_hi {
        return MinimizerPartEmit {
            min_buckets: Vec::new(),
            postings: Vec::new(),
            decoy_min_buckets: Vec::new(),
            decoy_postings: Vec::new(),
        };
    }

    let key_lo_bits: u32 = if key_lo_u16 { 16 } else { 32 };
    let words_per_entry = if key_lo_u16 { 5usize } else { 6usize };

    let mut min_buckets: Vec<u16> = Vec::with_capacity(part.num_keys * words_per_entry);
    let mut postings: Vec<PackedSeedHit> = Vec::with_capacity(part.num_postings);
    let mut decoy_min_buckets: Vec<u16> =
        Vec::with_capacity(part.num_decoy_keys * words_per_entry);
    let mut dec_postings: Vec<PackedSeedHit> = Vec::with_capacity(part.num_decoy_postings);

    let mut c_uniq: Vec<PackedSeedHit> = Vec::with_capacity(max_csg_occ.min(256));
    let mut d_uniq: Vec<PackedSeedHit> = Vec::with_capacity(max_decoy_occ.min(64));
    let mut b_keys_u16: Vec<u16> = Vec::with_capacity(32);
    let mut b_keys_u32: Vec<u32> = Vec::with_capacity(32);
    let mut b_slots: Vec<u64> = Vec::with_capacity(32);
    let mut d_keys_u16: Vec<u16> = Vec::with_capacity(16);
    let mut d_keys_u32: Vec<u32> = Vec::with_capacity(16);
    let mut d_slots: Vec<u64> = Vec::with_capacity(16);

    let csg_slice = csg_postings.part_slice(part.c_part);
    let mut ci = part.c_lo;
    let c_hi = part.c_hi;

    while ci < c_hi {
        let bucket = (csg_slice.hash_at(ci) >> key_lo_bits) as usize;
        b_keys_u16.clear();
        b_keys_u32.clear();
        b_slots.clear();
        d_keys_u16.clear();
        d_keys_u32.clear();
        d_slots.clear();

        while ci < c_hi && ((csg_slice.hash_at(ci) >> key_lo_bits) as usize) == bucket {
            let cur_hash = csg_slice.hash_at(ci);
            let c_start = ci;
            while ci < c_hi && csg_slice.hash_at(ci) == cur_hash {
                ci += 1;
            }

            c_uniq.clear();
            let mut c_trunc = false;
            let mut last_hit = u64::MAX;
            for i in c_start..ci {
                let hit = csg_slice.hit_at(i);
                if hit.0 != last_hit {
                    last_hit = hit.0;
                    if c_uniq.len() < max_csg_occ {
                        c_uniq.push(hit);
                    } else {
                        c_trunc = true;
                        break;
                    }
                }
            }

            let d_trunc = filter_base_decoys_into(
                base_decoys,
                dead_decoys,
                cur_hash,
                max_decoy_occ,
                &mut d_uniq,
            );
            let has_decoy = !d_uniq.is_empty() || (d_trunc && max_decoy_occ > 0);

            if key_lo_u16 {
                b_keys_u16.push(cur_hash as u16);
            } else {
                b_keys_u32.push(cur_hash as u32);
            }
            if c_uniq.len() == 1 && !c_trunc {
                b_slots.push(pack_csg_inline_slot(c_uniq[0], has_decoy));
            } else {
                let off_abs = part.c_posting_base + (postings.len() as u64);
                let c_cnt = c_uniq.len().min(u16::MAX as usize) as u16;
                postings.extend_from_slice(&c_uniq[..c_cnt as usize]);
                b_slots.push(pack_csg_multi_slot(off_abs, c_cnt, c_trunc, has_decoy));
            }

            if has_decoy {
                if key_lo_u16 {
                    d_keys_u16.push(cur_hash as u16);
                } else {
                    d_keys_u32.push(cur_hash as u32);
                }
                if d_uniq.len() == 1 && !d_trunc {
                    debug_assert!((d_uniq[0].0 >> 63) == 0);
                    d_slots.push(d_uniq[0].0);
                } else {
                    let d_off_abs = part.d_posting_base + (dec_postings.len() as u64);
                    let d_cnt = d_uniq.len().min(u8::MAX as usize) as u8;
                    dec_postings.extend_from_slice(&d_uniq[..d_cnt as usize]);
                    d_slots.push(pack_decoy_multi_slot(d_off_abs, d_cnt, d_trunc));
                }
            }
        }

        if key_lo_u16 {
            min_buckets.extend_from_slice(&b_keys_u16);
        } else {
            for &k32 in &b_keys_u32 {
                write_u32_to_u16(&mut min_buckets, k32);
            }
        }
        for &slot in &b_slots {
            write_u64_to_u16(&mut min_buckets, slot);
        }

        if !d_slots.is_empty() {
            if key_lo_u16 {
                decoy_min_buckets.extend_from_slice(&d_keys_u16);
            } else {
                for &k32 in &d_keys_u32 {
                    write_u32_to_u16(&mut decoy_min_buckets, k32);
                }
            }
            for &slot in &d_slots {
                write_u64_to_u16(&mut decoy_min_buckets, slot);
            }
        }
    }

    debug_assert_eq!(min_buckets.len(), part.num_keys * words_per_entry);
    debug_assert_eq!(postings.len(), part.num_postings);
    debug_assert_eq!(decoy_min_buckets.len(), part.num_decoy_keys * words_per_entry);
    debug_assert_eq!(dec_postings.len(), part.num_decoy_postings);

    MinimizerPartEmit {
        min_buckets,
        postings,
        decoy_min_buckets,
        decoy_postings: dec_postings,
    }
}

/// Zero-copy delta-augment planner: pairs newly sorted `csg_postings` directly against an
/// existing mmap'd base `.lidx` decoy minimizer table (`base_decoys`), filtering out any
/// `dead_decoys` without ever allocating a `decoy_postings` buffer in RAM.
#[allow(clippy::too_many_arguments)]
pub fn plan_minimizer_table_with_base_decoys(
    csg_postings: &PostingVec,
    base_decoys: MinimizerTable<'_>,
    dead_decoys: &[bool],
    k: usize,
    bucket_bits: u16,
    key_lo_u16: bool,
    max_csg_occ: usize,
    max_decoy_occ: usize,
) -> (MinimizerTablePlan, Vec<u32>, Vec<u32>) {
    let key_lo_bits: u32 = if key_lo_u16 { 16 } else { 32 };
    let hash_bits = (bucket_bits as u32) + key_lo_bits;
    let bijective = is_bijective_hash(k, hash_bits);
    let num_buckets = 1usize << (bucket_bits as usize);
    let has_any_decoy_input = !base_decoys.bucket_offsets.is_empty();

    let min_parts = if csg_postings
        .radix_bucket_shift(bucket_bits, key_lo_bits)
        .is_some()
    {
        NUM_RADIX_PARTS
    } else {
        1
    };
    let n_parts = (num_buckets / 4096).clamp(min_parts, 256);
    let buckets_per_part = num_buckets.div_ceil(n_parts);
    let words_per_entry = if key_lo_u16 { 5usize } else { 6usize };

    let mut bucket_offsets = vec![0u32; num_buckets + 1];
    let mut decoy_bucket_offsets = if has_any_decoy_input {
        vec![0u32; num_buckets + 1]
    } else {
        Vec::new()
    };

    let mut parts: Vec<MinimizerPartPlan> = if has_any_decoy_input {
        bucket_offsets[1..]
            .par_chunks_mut(buckets_per_part)
            .zip(decoy_bucket_offsets[1..].par_chunks_mut(buckets_per_part))
            .enumerate()
            .map(|(p, (c_counts, d_counts))| {
                count_minimizer_part_with_base_decoys(
                    csg_postings,
                    base_decoys,
                    dead_decoys,
                    p,
                    buckets_per_part,
                    bucket_bits,
                    num_buckets,
                    key_lo_bits,
                    bijective,
                    max_csg_occ,
                    max_decoy_occ,
                    c_counts,
                    Some(d_counts),
                )
            })
            .collect()
    } else {
        bucket_offsets[1..]
            .par_chunks_mut(buckets_per_part)
            .enumerate()
            .map(|(p, c_counts)| {
                count_minimizer_part_with_base_decoys(
                    csg_postings,
                    base_decoys,
                    dead_decoys,
                    p,
                    buckets_per_part,
                    bucket_bits,
                    num_buckets,
                    key_lo_bits,
                    bijective,
                    max_csg_occ,
                    max_decoy_occ,
                    c_counts,
                    None,
                )
            })
            .collect()
    };

    let mut total_keys = 0usize;
    let mut total_postings = 0usize;
    let mut total_decoy_keys = 0usize;
    let mut total_decoy_postings = 0usize;
    let mut num_hash_collisions = 0u64;
    for p in &mut parts {
        p.c_posting_base = total_postings as u64;
        p.d_posting_base = total_decoy_postings as u64;
        total_keys += p.num_keys;
        total_postings += p.num_postings;
        total_decoy_keys += p.num_decoy_keys;
        total_decoy_postings += p.num_decoy_postings;
        num_hash_collisions += p.collisions;
    }

    assert!(
        total_keys <= u32::MAX as usize && total_decoy_keys <= u32::MAX as usize,
        "minimizer key count exceeds u32 bucket-offset capacity"
    );
    assert!(
        total_postings < (1usize << 36),
        "CSG posting count {total_postings} exceeds 36-bit slot offset capacity"
    );
    assert!(
        total_decoy_postings < (1usize << 36),
        "decoy posting count {total_decoy_postings} exceeds 36-bit slot offset capacity"
    );

    for i in 1..bucket_offsets.len() {
        bucket_offsets[i] += bucket_offsets[i - 1];
    }
    if total_decoy_keys > 0 {
        for i in 1..decoy_bucket_offsets.len() {
            decoy_bucket_offsets[i] += decoy_bucket_offsets[i - 1];
        }
    } else {
        decoy_bucket_offsets = Vec::new();
    }

    let plan = MinimizerTablePlan {
        bucket_bits,
        key_lo_u16,
        words_per_entry,
        total_keys,
        total_postings,
        total_decoy_keys,
        total_decoy_postings,
        num_hash_collisions,
        hash_may_collide: !bijective,
        parts,
    };
    (plan, bucket_offsets, decoy_bucket_offsets)
}

/// Stream minimizer and base-reused decoy tables in bounded-memory parallel batches,
/// freeing finished CSG radix partitions progressively after each batch.
pub fn stream_minimizer_table_batches_with_base_decoys<F>(
    mut csg_postings: PostingVec,
    base_decoys: MinimizerTable<'_>,
    dead_decoys: &[bool],
    plan: &MinimizerTablePlan,
    max_csg_occ: usize,
    max_decoy_occ: usize,
    mut write_batch: F,
) -> Result<()>
where
    F: FnMut(&[MinimizerPartEmit]) -> Result<()>,
{
    let batch_size = rayon::current_num_threads().clamp(1, 32);
    let mut chunk_start = 0usize;
    while chunk_start < plan.parts.len() {
        let chunk_end = (chunk_start + batch_size).min(plan.parts.len());
        let chunk = &plan.parts[chunk_start..chunk_end];
        let batch: Vec<MinimizerPartEmit> = chunk
            .par_iter()
            .map(|part| {
                emit_minimizer_part_with_base_decoys(
                    &csg_postings,
                    base_decoys,
                    dead_decoys,
                    part,
                    plan.key_lo_u16,
                    max_csg_occ,
                    max_decoy_occ,
                )
            })
            .collect();
        write_batch(&batch)?;
        let next_c_part = plan.parts.get(chunk_end).map_or(usize::MAX, |p| p.c_part);
        csg_postings.drop_partitions_before(next_c_part);
        chunk_start = chunk_end;
    }
    Ok(())
}

/// Build the `.lidx v2` CSG bucket-packed minimizer table AND decoupled lazy decoy minimizer
/// table in parallel from already-sorted `csg_postings` and unsorted `decoy_postings`.
pub fn build_minimizer_table_from_sorted_csg(
    csg_postings: &PostingVec,
    mut decoy_postings: PostingVec,
    k: usize,
    bucket_bits: u16,
    key_lo_u16: bool,
    max_csg_occ: usize,
    max_decoy_occ: usize,
) -> BuiltMinimizerTable {
    // CSG postings were already sorted before decoy Pass 2; sort decoy postings now.
    decoy_postings.sort_parallel();
    let (plan, bucket_offsets, decoy_bucket_offsets) = plan_minimizer_table(
        csg_postings,
        &decoy_postings,
        k,
        bucket_bits,
        key_lo_u16,
        max_csg_occ,
        max_decoy_occ,
    );

    let words_per_entry = plan.words_per_entry;
    let mut min_buckets = Vec::with_capacity(plan.total_keys * words_per_entry);
    let mut postings = Vec::with_capacity(plan.total_postings);
    let mut decoy_min_buckets = Vec::with_capacity(plan.total_decoy_keys * words_per_entry);
    let mut dec_postings = Vec::with_capacity(plan.total_decoy_postings);

    let batch_size = rayon::current_num_threads().clamp(1, 32);
    for chunk in plan.parts.chunks(batch_size) {
        let batch: Vec<MinimizerPartEmit> = chunk
            .par_iter()
            .map(|part| {
                emit_minimizer_part(
                    csg_postings,
                    &decoy_postings,
                    part,
                    key_lo_u16,
                    max_csg_occ,
                    max_decoy_occ,
                )
            })
            .collect();
        for p in batch {
            min_buckets.extend_from_slice(&p.min_buckets);
            postings.extend_from_slice(&p.postings);
            if plan.total_decoy_keys > 0 {
                decoy_min_buckets.extend_from_slice(&p.decoy_min_buckets);
                dec_postings.extend_from_slice(&p.decoy_postings);
            }
        }
    }

    BuiltMinimizerTable {
        bucket_bits,
        key_lo_u16,
        num_min_keys: plan.total_keys as u64,
        bucket_offsets,
        min_buckets,
        postings,
        decoy_bucket_offsets,
        decoy_min_buckets,
        decoy_postings: dec_postings,
        num_hash_collisions: plan.num_hash_collisions,
        hash_may_collide: plan.hash_may_collide,
    }
}

/// Choose optimal `(bucket_bits, key_lo_u16)` guaranteeing mathematical bijectivity
/// for all `k <= 27` (`u16` `key_lo` for all `k <= 19`, `u32` `key_lo` for `k >= 21`).
pub fn choose_bucket_bits(
    k: usize,
    estimated_unique_keys: usize,
    override_bits: Option<u16>,
) -> (u16, bool) {
    if let Some(b) = override_bits {
        let bb = b.clamp(10, 24);
        let u16_ok = (2 * k) <= (bb as usize) + 16;
        return (bb, u16_ok);
    }
    let density_bits: u16 = if estimated_unique_keys < 4096 {
        10
    } else {
        // Target ~4 keys per bucket -> log2(keys / 4)
        (estimated_unique_keys.ilog2().saturating_sub(2)).clamp(10, 22) as u16
    };
    if k <= 19 {
        let min_for_bijection = (2 * k).saturating_sub(16) as u16;
        let bb = density_bits.max(min_for_bijection).min(22);
        (bb, true)
    } else {
        let min_for_bijection: u16 = if k <= 27 {
            (2 * k).saturating_sub(32) as u16
        } else {
            22
        };
        let bb = density_bits.max(min_for_bijection).min(22);
        (bb, false)
    }
}
