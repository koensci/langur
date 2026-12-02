//! Minimizer seeding and candidate `(gene_id, sense)` / decoy `(decoy_id, fwd, diag_bucket)` clustering.

use crate::index::format::{unpack_multi_slot, MinimizerTable};
use crate::index::{MmapIndex, PackedSeedHit, SeedHitKind};
use crate::seq::{extract_read_minimizers, extract_read_minimizers_clean, ReadMinimizer};
use rustc_hash::FxHashMap;
use smallvec::SmallVec;

/// Maximum anchors retained per `(gene_id, read_is_sense)` candidate (in insertion order).
const MAX_ANCHORS_PER_CAND: u32 = 16;

/// Sentinel `next` index terminating an anchor linked list in `SeedScratch::anchor_pool`.
const NO_NEXT: u32 = u32::MAX;

/// Candidate count threshold above which `SeedScratch` switches from linear scan over
/// `cand_keys: Vec<u32>` (<= 64 bytes, 1 cache line) to its generation-stamped hash table.
const LINEAR_SCAN_LIMIT: usize = 16;

/// Golden-ratio 32-bit Fibonacci hash multiplier for open-addressing probe index computation.
const FIB_HASH_U32: u32 = 0x9E37_79B1;

/// Pack `(gene_id, read_is_sense)` into a single `u32` whose ascending unsigned order
/// matches `(gene_id ASC, read_is_sense DESC)` (i.e. `true` before `false`).
#[inline]
pub const fn pack_gene_key(gene_id: u32, read_is_sense: bool) -> u32 {
    (gene_id << 1) | (!read_is_sense as u32)
}

/// Unpack a packed key produced by [`pack_gene_key`] back into `(gene_id, read_is_sense)`.
#[inline]
pub const fn unpack_gene_key(key: u32) -> (u32, bool) {
    (key >> 1, (key & 1) == 0)
}

/// A single seed anchor on a gene in the oriented (gene 5'->3' sense) coordinate system.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum GeneAnchor {
    CsgNode {
        node_id: u16,
        node_offset: u32,
        /// 0-based start of k-mer in the **oriented** read (already revcomp'd if `!read_is_sense`).
        oriented_read_pos: u32,
    },
    AnnoJunction {
        local_jnc_idx: u32,
        /// Exact 0-based position of the splice junction inside the **oriented** read.
        oriented_jnc_pos: u32,
    },
}

/// 8-byte bit-packed representation of [`GeneAnchor`] stored inside `SeedScratch::anchor_pool`.
///
/// Bit layout:
/// - `bit 63 == 0` (`CsgNode`): `node_id` in `[0..16]`, `node_offset` (24-bit) in `[16..40]`,
///   `oriented_read_pos` (23-bit, up to 8.38 Mbp reads) in `[40..63]`.
/// - `bit 63 == 1` (`AnnoJunction`): `local_jnc_idx` (31-bit) in `[0..31]`,
///   `oriented_jnc_pos` (32-bit) in `[31..63]`.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
#[repr(transparent)]
pub struct PackedAnchor(u64);

impl PackedAnchor {
    #[inline]
    pub const fn csg_node(node_id: u16, node_offset: u32, oriented_read_pos: u32) -> Self {
        debug_assert!(node_offset <= 0xFF_FFFF);
        debug_assert!(oriented_read_pos <= 0x7F_FFFF);
        Self(
            (node_id as u64)
                | (((node_offset & 0xFF_FFFF) as u64) << 16)
                | (((oriented_read_pos & 0x7F_FFFF) as u64) << 40),
        )
    }

    #[inline]
    pub const fn anno_junction(local_jnc_idx: u32, oriented_jnc_pos: u32) -> Self {
        debug_assert!(local_jnc_idx <= 0x7FFF_FFFF);
        Self(
            (1u64 << 63)
                | ((local_jnc_idx & 0x7FFF_FFFF) as u64)
                | ((oriented_jnc_pos as u64) << 31),
        )
    }

    #[inline]
    pub const fn unpack(self) -> GeneAnchor {
        if (self.0 >> 63) == 0 {
            GeneAnchor::CsgNode {
                node_id: (self.0 & 0xFFFF) as u16,
                node_offset: ((self.0 >> 16) & 0xFF_FFFF) as u32,
                oriented_read_pos: ((self.0 >> 40) & 0x7F_FFFF) as u32,
            }
        } else {
            GeneAnchor::AnnoJunction {
                local_jnc_idx: (self.0 & 0x7FFF_FFFF) as u32,
                oriented_jnc_pos: (self.0 >> 31) as u32,
            }
        }
    }
}

/// Compact 16-byte sorted candidate `(gene_id, read_is_sense)` header referencing its
/// insertion-ordered anchor list in `SeedScratch::anchor_pool`.
#[derive(Copy, Clone, Debug)]
pub struct GeneCandidate {
    /// Combined sort key: `((!hit_count as u64) << 32) | (packed_key as u64)`, so ascending
    /// `u64` order equals `(hit_count DESC, gene_id ASC, read_is_sense DESC)`.
    pub sort_key: u64,
    /// Head index in `SeedScratch::anchor_pool` (`NO_NEXT` if empty).
    pub anchor_head: u32,
}

impl GeneCandidate {
    #[inline]
    pub const fn make_sort_key(hit_count: u32, packed_key: u32) -> u64 {
        ((!hit_count as u64) << 32) | (packed_key as u64)
    }

    #[inline]
    pub const fn key(&self) -> u32 {
        self.sort_key as u32
    }

    #[inline]
    pub const fn gene_id(&self) -> u32 {
        (self.sort_key as u32) >> 1
    }

    #[inline]
    pub const fn read_is_sense(&self) -> bool {
        (self.sort_key & 1) == 0
    }

    #[inline]
    pub const fn hit_count(&self) -> u32 {
        !((self.sort_key >> 32) as u32)
    }
}

#[derive(Copy, Clone, Debug)]
struct AnchorPoolNode {
    anchor: PackedAnchor,
    next: u32,
}

#[derive(Copy, Clone, Debug)]
struct GeneCandMeta {
    hit_count: u32,
    anchor_head: u32,
    anchor_tail: u32,
    anchor_len: u32,
}

#[derive(Copy, Clone, Debug, Default)]
struct GeneTableSlot {
    epoch: u32,
    key: u32,
    cand_idx: u32,
}

/// Zero-allocation iterator over a [`GeneCandidate`]'s anchors in exact insertion order.
pub struct AnchorIter<'a> {
    pool: &'a [AnchorPoolNode],
    cur: u32,
}

impl Iterator for AnchorIter<'_> {
    type Item = GeneAnchor;

    #[inline]
    fn next(&mut self) -> Option<GeneAnchor> {
        if self.cur == NO_NEXT {
            return None;
        }
        let node = self.pool[self.cur as usize];
        self.cur = node.next;
        Some(node.anchor.unpack())
    }
}

/// Candidate decoy alignment anchor clustered by `(decoy_id, read_is_fwd_on_decoy, diag_bucket)`.
#[derive(Copy, Clone, Debug)]
pub struct DecoyCandidate {
    pub decoy_id: u32,
    pub read_is_fwd_on_decoy: bool,
    pub decoy_offset: u32,
    /// 0-based start of k-mer in the read oriented to the decoy's `+` strand.
    pub oriented_read_pos: u32,
    pub hit_count: u32,
}

/// Reusable thread-local scratch buffers for seeding (zero per-read heap allocations).
#[derive(Default)]
pub struct SeedScratch {
    pub mins: Vec<ReadMinimizer>,
    /// Reusable buffer for branchless minimizer key compaction (zero per-read allocation/zeroing).
    min_keys: Vec<u64>,
    /// Accumulation SoA: packed keys `(gene_id << 1) | (!read_is_sense as u32)` in insertion order.
    cand_keys: Vec<u32>,
    /// Accumulation SoA: per-candidate hit count and linked anchor list pointers.
    cand_meta: Vec<GeneCandMeta>,
    /// Flat reusable `Copy` pool of 8-byte bit-packed anchors linked in insertion order per candidate.
    anchor_pool: Vec<AnchorPoolNode>,
    /// Generation-stamped open-addressing lookup table (`packed_key -> index in cand_keys/cand_meta`).
    gene_table: Vec<GeneTableSlot>,
    gene_table_epoch: u32,
    gene_table_shift: u32,
    gene_table_active: bool,
    /// Keyed by `(decoy_id, read_is_fwd, diag_bucket)` so spurious hits on a different diagonal
    /// of a long decoy contig never shadow a real match downstream.
    pub decoy_map: FxHashMap<(u32, bool, i32), usize>,
    pub gene_candidates: Vec<GeneCandidate>,
    pub decoy_candidates: Vec<DecoyCandidate>,
    /// True iff at least one minimizer from the read had a non-empty decoy posting list.
    pub has_any_decoy_posting: bool,
    /// Cached `(minimizer, decoy_posting_start, decoy_posting_len)` from `collect_seeds` so
    /// `collect_decoy_seeds` avoids a second round of random hash-table lookups into the `.lidx`.
    pub decoy_ranges: Vec<(ReadMinimizer, usize, usize)>,
}

impl SeedScratch {
    /// Extract compact read minimizers into `self.mins`, using the no-`'N'` fast path when `!has_n`.
    #[inline]
    pub fn extract_minimizers(
        &mut self,
        seq: &[u8],
        k: usize,
        w: usize,
        hash_bits: u32,
        has_n: bool,
    ) {
        if has_n {
            extract_read_minimizers(seq, k, w, hash_bits, &mut self.min_keys, &mut self.mins);
        } else {
            extract_read_minimizers_clean(seq, k, w, hash_bits, &mut self.min_keys, &mut self.mins);
        }
    }

    #[inline]
    fn clear_gene_state(&mut self) {
        self.cand_keys.clear();
        self.cand_meta.clear();
        self.anchor_pool.clear();
        self.gene_table_active = false;
        self.gene_candidates.clear();
        self.has_any_decoy_posting = false;
        self.decoy_ranges.clear();
    }

    pub fn clear(&mut self) {
        self.mins.clear();
        self.clear_gene_state();
    }

    /// Iterate over the anchors supporting `cand` in exact insertion order.
    #[inline]
    pub fn candidate_anchors(&self, cand: &GeneCandidate) -> AnchorIter<'_> {
        AnchorIter {
            pool: &self.anchor_pool,
            cur: cand.anchor_head,
        }
    }

    #[inline]
    fn append_anchor(&mut self, cidx: usize, anchor: PackedAnchor) {
        let meta = &mut self.cand_meta[cidx];
        meta.hit_count += 1;
        if meta.anchor_len < MAX_ANCHORS_PER_CAND {
            let node_idx = self.anchor_pool.len() as u32;
            self.anchor_pool[meta.anchor_tail as usize].next = node_idx;
            self.anchor_pool.push(AnchorPoolNode {
                anchor,
                next: NO_NEXT,
            });
            meta.anchor_tail = node_idx;
            meta.anchor_len += 1;
        }
    }

    #[inline]
    fn push_new_candidate(&mut self, key: u32, anchor: PackedAnchor) -> usize {
        let node_idx = self.anchor_pool.len() as u32;
        self.anchor_pool.push(AnchorPoolNode {
            anchor,
            next: NO_NEXT,
        });
        let cidx = self.cand_keys.len();
        self.cand_keys.push(key);
        self.cand_meta.push(GeneCandMeta {
            hit_count: 1,
            anchor_head: node_idx,
            anchor_tail: node_idx,
            anchor_len: 1,
        });
        cidx
    }

    fn activate_gene_table(&mut self) {
        let needed = (self.cand_keys.len() * 2 + 1).next_power_of_two().max(64);
        if self.gene_table.len() < needed {
            self.gene_table.clear();
            self.gene_table.resize(needed, GeneTableSlot::default());
            self.gene_table_shift = 32 - needed.trailing_zeros();
            self.gene_table_epoch = 1;
        } else {
            self.gene_table_epoch = self.gene_table_epoch.wrapping_add(1);
            if self.gene_table_epoch == 0 {
                for slot in &mut self.gene_table {
                    slot.epoch = 0;
                }
                self.gene_table_epoch = 1;
            }
        }
        let epoch = self.gene_table_epoch;
        let mask = self.gene_table.len() - 1;
        let shift = self.gene_table_shift;
        for (cidx, &key) in self.cand_keys.iter().enumerate() {
            let mut slot = (key.wrapping_mul(FIB_HASH_U32) >> shift) as usize;
            while self.gene_table[slot].epoch == epoch {
                slot = (slot + 1) & mask;
            }
            self.gene_table[slot] = GeneTableSlot {
                epoch,
                key,
                cand_idx: cidx as u32,
            };
        }
        self.gene_table_active = true;
    }

    fn grow_gene_table(&mut self) {
        let new_cap = (self.gene_table.len() * 2).max(64);
        self.gene_table.clear();
        self.gene_table.resize(new_cap, GeneTableSlot::default());
        self.gene_table_shift = 32 - new_cap.trailing_zeros();
        self.gene_table_epoch = 1;
        let mask = new_cap - 1;
        let shift = self.gene_table_shift;
        for (cidx, &key) in self.cand_keys.iter().enumerate() {
            let mut slot = (key.wrapping_mul(FIB_HASH_U32) >> shift) as usize;
            while self.gene_table[slot].epoch == 1 {
                slot = (slot + 1) & mask;
            }
            self.gene_table[slot] = GeneTableSlot {
                epoch: 1,
                key,
                cand_idx: cidx as u32,
            };
        }
    }

    #[inline]
    fn push_gene_anchor(&mut self, key: u32, anchor: PackedAnchor) {
        // Fast L1-cache linear scan over dense `u32` keys for <= 16 distinct candidates per read.
        if !self.gene_table_active {
            if let Some(cidx) = self.cand_keys.iter().position(|&k| k == key) {
                self.append_anchor(cidx, anchor);
                return;
            }
            let cidx = self.push_new_candidate(key, anchor);
            if cidx >= LINEAR_SCAN_LIMIT {
                self.activate_gene_table();
            }
            return;
        }

        let mask = self.gene_table.len() - 1;
        let epoch = self.gene_table_epoch;
        let mut slot = (key.wrapping_mul(FIB_HASH_U32) >> self.gene_table_shift) as usize;
        loop {
            let entry = &mut self.gene_table[slot];
            if entry.epoch != epoch {
                let cidx = self.cand_keys.len() as u32;
                entry.epoch = epoch;
                entry.key = key;
                entry.cand_idx = cidx;
                self.push_new_candidate(key, anchor);
                if self.cand_keys.len() * 2 >= self.gene_table.len() {
                    self.grow_gene_table();
                }
                return;
            }
            if entry.key == key {
                let cidx = entry.cand_idx as usize;
                self.append_anchor(cidx, anchor);
                return;
            }
            slot = (slot + 1) & mask;
        }
    }
}

/// Extract canonical minimizers from `read_seq` and populate `scratch.gene_candidates`
/// (filtered by allowed orientations `allow_sense`, `allow_antisense`).
///
/// Decoy seed collection is intentionally deferred to `collect_decoy_seeds` so reads that achieve
/// `max_possible_score` (~80% of human reads) never touch decoy postings, hash maps, or sorts.
pub fn collect_seeds(
    idx: &MmapIndex,
    read_seq: &[u8],
    allow_sense: bool,
    allow_antisense: bool,
    max_gene_candidates: usize,
    scratch: &mut SeedScratch,
) {
    collect_seeds_normalized(
        idx,
        read_seq,
        true,
        allow_sense,
        allow_antisense,
        max_gene_candidates,
        scratch,
    );
}

/// Same as [`collect_seeds`], taking `has_n` from prior normalization so clean reads skip `'N'` checks.
pub fn collect_seeds_normalized(
    idx: &MmapIndex,
    read_seq: &[u8],
    has_n: bool,
    allow_sense: bool,
    allow_antisense: bool,
    max_gene_candidates: usize,
    scratch: &mut SeedScratch,
) {
    scratch.clear();
    let h = idx.header();
    let k = h.minimizer_k as usize;
    let w = h.minimizer_w as usize;
    if read_seq.len() < k {
        return;
    }
    scratch.extract_minimizers(read_seq, k, w, idx.hash_bits(), has_n);
    collect_seeds_from_mins(
        idx,
        read_seq.len() as u32,
        allow_sense,
        allow_antisense,
        max_gene_candidates,
        scratch,
    );
}

/// Three-tier repetitive minimizer screening cutoffs.
const VERY_LOW_OCC_CUTOFF: usize = 8;
const STRICT_CSG_CUTOFF: usize = 16;
const LOW_OCC_CSG_CUTOFF: usize = 64;
const LOOKUP_BATCH: usize = 64;

enum CsgHitSource<'a> {
    Inline(PackedSeedHit),
    Slice(&'a [PackedSeedHit]),
}

struct CachedCsgLookup<'a> {
    source: CsgHitSource<'a>,
    pos: u32,
    /// Lower 31 bits: `compat_csg`; bit 31: `m.is_rc`.
    compat_and_rc: u32,
}

/// Three-stage batched minimizer lookup over `mins_a` followed by `mins_b` (`mins_a.len() + mins_b.len() <= 64`):
/// (1) load all `(lo, hi)` bucket ranges from `min_bucket_offsets`,
/// (2) run breadth-first branchless binary search over `min_key_lo`,
/// (3) branchlessly load all matched `min_slots` entries into `raw_slots[..n]`.
/// Returns a bitmask with bit `i` set iff minimizer `i` matched in the index.
#[inline]
fn lookup_minimizer_batch(
    table: &MinimizerTable<'_>,
    mins_a: &[ReadMinimizer],
    mins_b: &[ReadMinimizer],
    raw_slots: &mut [u64; LOOKUP_BATCH],
) -> u64 {
    let max_bucket = table.bucket_offsets.len().saturating_sub(1);
    let na = mins_a.len();
    let nb = mins_b.len();
    let n = na + nb;
    debug_assert!(n <= LOOKUP_BATCH);
    if n == 0 || max_bucket == 0 || table.key_lo.is_empty() || table.slots.is_empty() {
        return 0;
    }

    let mut base_arr = [0u32; LOOKUP_BATCH];
    let mut size_arr = [0u32; LOOKUP_BATCH];
    let mut key_arr = [0u32; LOOKUP_BATCH];
    let mut slot_pos = [0u32; LOOKUP_BATCH];

    // Pass 1: load all (lo, hi) bucket ranges to overlap min_bucket_offsets cache misses.
    let mut non_empty_mask = 0u64;
    let mut max_len = 1u32;
    for (i, m) in mins_a.iter().enumerate() {
        let h = m.hash;
        let b = (h >> 32) as usize;
        key_arr[i] = h as u32;
        let (lo, hi) = if b < max_bucket {
            (table.bucket_offsets[b], table.bucket_offsets[b + 1])
        } else {
            (0, 0)
        };
        let non_empty = lo < hi;
        non_empty_mask |= (non_empty as u64) << i;
        let len = if non_empty { hi - lo } else { 1 };
        base_arr[i] = if non_empty { lo } else { 0 };
        size_arr[i] = len;
        max_len = max_len.max(len);
    }
    for (j, m) in mins_b.iter().enumerate() {
        let i = na + j;
        let h = m.hash;
        let b = (h >> 32) as usize;
        key_arr[i] = h as u32;
        let (lo, hi) = if b < max_bucket {
            (table.bucket_offsets[b], table.bucket_offsets[b + 1])
        } else {
            (0, 0)
        };
        let non_empty = lo < hi;
        non_empty_mask |= (non_empty as u64) << i;
        let len = if non_empty { hi - lo } else { 1 };
        base_arr[i] = if non_empty { lo } else { 0 };
        size_arr[i] = len;
        max_len = max_len.max(len);
    }

    // Pass 2: breadth-first branchless binary search across all n buckets in lockstep.
    // Step 1 touches all n bucket midpoints back-to-back to maximize min_key_lo MLP.
    if max_len > 64 {
        for i in 0..n {
            let mut b = base_arr[i];
            let mut s = size_arr[i];
            let target = key_arr[i];
            while s > 64 {
                let half = s >> 1;
                let mid = b + half;
                let cmp = table.key_lo[mid as usize] <= target;
                b = if cmp { mid } else { b };
                s -= half;
            }
            base_arr[i] = b;
            size_arr[i] = s;
        }
    }
    let mut rem = max_len.min(64);
    while rem > 1 {
        for i in 0..n {
            let s = size_arr[i];
            let half = s >> 1;
            let b = base_arr[i];
            let mid = b + half;
            let cmp = table.key_lo[mid as usize] <= key_arr[i];
            base_arr[i] = if cmp { mid } else { b };
            size_arr[i] = s - half;
        }
        rem -= rem >> 1;
    }
    let mut hit_mask = 0u64;
    for i in 0..n {
        let pos = base_arr[i];
        let matched = table.key_lo[pos as usize] == key_arr[i];
        hit_mask |= (matched as u64) << i;
        slot_pos[i] = if matched { pos } else { 0 };
    }
    hit_mask &= non_empty_mask;

    // Pass 3: branchlessly load all matched min_slots entries before screening postings.
    if hit_mask != 0 {
        for i in 0..n {
            raw_slots[i] = table.slots[slot_pos[i] as usize];
        }
    }
    hit_mask
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn screen_batch_slots<'a>(
    postings: &'a [PackedSeedHit],
    mins_offset: usize,
    raw_slots: &[u64],
    hit_mask: u64,
    allow_sense: bool,
    allow_antisense: bool,
    scratch: &mut SeedScratch,
    lookups: &mut SmallVec<[CachedCsgLookup<'a>; 64]>,
    n_very_low_csg: &mut usize,
    n_low_occ_csg: &mut usize,
) {
    let both_strands = allow_sense && allow_antisense;
    let hit_strand_ok = |hit: PackedSeedHit, m_is_rc: bool| -> bool {
        let read_is_sense = m_is_rc == hit.is_rc();
        if read_is_sense {
            allow_sense
        } else {
            allow_antisense
        }
    };
    let mut mask = hit_mask;
    while mask != 0 {
        let i = mask.trailing_zeros() as usize;
        mask &= mask - 1;
        let m = scratch.mins[mins_offset + i];
        let slot = raw_slots[i];
        if (slot >> 63) == 0 {
            let hit = PackedSeedHit(slot);
            if both_strands || hit_strand_ok(hit, m.is_rc) {
                *n_very_low_csg += 1;
                *n_low_occ_csg += 1;
                lookups.push(CachedCsgLookup {
                    source: CsgHitSource::Inline(hit),
                    pos: m.pos,
                    compat_and_rc: 1 | ((m.is_rc as u32) << 31),
                });
            }
        } else {
            let (off, csg_cnt, decoy_cnt, _, _) = unpack_multi_slot(slot);
            let csg = &postings[off..off + csg_cnt];
            if decoy_cnt > 0 {
                scratch.has_any_decoy_posting = true;
                scratch.decoy_ranges.push((m, off + csg_cnt, decoy_cnt));
            }
            let n_ok = if both_strands {
                csg.len()
            } else {
                csg.iter().filter(|&&h| hit_strand_ok(h, m.is_rc)).count()
            };
            if n_ok > 0 {
                if n_ok <= VERY_LOW_OCC_CUTOFF {
                    *n_very_low_csg += 1;
                }
                if n_ok <= LOW_OCC_CSG_CUTOFF {
                    *n_low_occ_csg += 1;
                }
                lookups.push(CachedCsgLookup {
                    source: CsgHitSource::Slice(csg),
                    pos: m.pos,
                    compat_and_rc: (n_ok as u32) | ((m.is_rc as u32) << 31),
                });
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn finish_gene_candidates(
    lookups: SmallVec<[CachedCsgLookup<'_>; 64]>,
    n_very_low_csg: usize,
    n_low_occ_csg: usize,
    k: usize,
    read_len: u32,
    allow_sense: bool,
    allow_antisense: bool,
    max_gene_candidates: usize,
    scratch: &mut SeedScratch,
) {
    let max_csg_occ = if n_very_low_csg >= 3 {
        STRICT_CSG_CUTOFF
    } else if n_low_occ_csg >= 2 {
        LOW_OCC_CSG_CUTOFF
    } else {
        usize::MAX
    };

    let k32 = k as u32;
    for entry in lookups {
        let m_is_rc = (entry.compat_and_rc >> 31) != 0;
        let fwd_pos = entry.pos;
        let rc_pos = read_len - (fwd_pos + k32);
        match entry.source {
            CsgHitSource::Inline(hit) => {
                record_csg_hit(
                    hit,
                    m_is_rc,
                    fwd_pos,
                    rc_pos,
                    read_len,
                    allow_sense,
                    allow_antisense,
                    scratch,
                );
            }
            CsgHitSource::Slice(csg) => {
                let compat_csg = (entry.compat_and_rc & 0x7FFF_FFFF) as usize;
                if compat_csg > max_csg_occ {
                    continue;
                }
                for &hit in csg {
                    record_csg_hit(
                        hit,
                        m_is_rc,
                        fwd_pos,
                        rc_pos,
                        read_len,
                        allow_sense,
                        allow_antisense,
                        scratch,
                    );
                }
            }
        }
    }

    let n = scratch.cand_keys.len();
    if n == 0 || max_gene_candidates == 0 {
        return;
    }
    scratch.gene_candidates.extend(
        scratch
            .cand_keys
            .iter()
            .zip(scratch.cand_meta.iter())
            .map(|(&key, meta)| GeneCandidate {
                sort_key: GeneCandidate::make_sort_key(meta.hit_count, key),
                anchor_head: meta.anchor_head,
            }),
    );

    // Sort deterministically by descending hit_count, then ascending (gene_id, !read_is_sense)
    // using the single packed u64 sort_key, partitioning first when len > max_gene_candidates.
    if n > 1 {
        if n > max_gene_candidates {
            scratch
                .gene_candidates
                .select_nth_unstable_by_key(max_gene_candidates - 1, |c| c.sort_key);
            scratch.gene_candidates.truncate(max_gene_candidates);
            scratch.gene_candidates[..max_gene_candidates - 1]
                .sort_unstable_by_key(|c| c.sort_key);
        } else {
            scratch
                .gene_candidates
                .sort_unstable_by_key(|c| c.sort_key);
        }
    }
}

/// Same as `collect_seeds`, reusing `scratch.mins` already populated by the caller.
pub fn collect_seeds_from_mins(
    idx: &MmapIndex,
    read_len: u32,
    allow_sense: bool,
    allow_antisense: bool,
    max_gene_candidates: usize,
    scratch: &mut SeedScratch,
) {
    scratch.clear_gene_state();
    let total_mins = scratch.mins.len();
    if total_mins == 0 {
        return;
    }
    let k = idx.header().minimizer_k as usize;
    let table = idx.minimizer_table();
    let mut lookups: SmallVec<[CachedCsgLookup<'_>; 64]> = SmallVec::new();
    let mut n_very_low_csg = 0usize;
    let mut n_low_occ_csg = 0usize;
    let mut raw_slots = [0u64; LOOKUP_BATCH];

    let mut chunk_start = 0usize;
    while chunk_start < total_mins {
        let n = (total_mins - chunk_start).min(LOOKUP_BATCH);
        let hit_mask = lookup_minimizer_batch(
            &table,
            &scratch.mins[chunk_start..chunk_start + n],
            &[],
            &mut raw_slots,
        );
        if hit_mask != 0 {
            screen_batch_slots(
                table.postings,
                chunk_start,
                &raw_slots[..n],
                hit_mask,
                allow_sense,
                allow_antisense,
                scratch,
                &mut lookups,
                &mut n_very_low_csg,
                &mut n_low_occ_csg,
            );
        }
        chunk_start += n;
    }

    finish_gene_candidates(
        lookups,
        n_very_low_csg,
        n_low_occ_csg,
        k,
        read_len,
        allow_sense,
        allow_antisense,
        max_gene_candidates,
        scratch,
    );
}

/// Batched pair-level variant of `collect_seeds_from_mins`: overlaps index cache misses
/// across all minimizers of R1 and R2 together when their combined count fits in one batch.
#[allow(clippy::too_many_arguments)]
pub fn collect_seeds_from_mins_pair(
    idx: &MmapIndex,
    r1_len: u32,
    r1_allow_sense: bool,
    r1_allow_antisense: bool,
    r2_len: u32,
    r2_allow_sense: bool,
    r2_allow_antisense: bool,
    max_gene_candidates: usize,
    scratch1: &mut SeedScratch,
    scratch2: &mut SeedScratch,
) {
    let n1 = scratch1.mins.len();
    let n2 = scratch2.mins.len();
    if n1 == 0 || n2 == 0 || n1 + n2 > LOOKUP_BATCH {
        collect_seeds_from_mins(
            idx,
            r1_len,
            r1_allow_sense,
            r1_allow_antisense,
            max_gene_candidates,
            scratch1,
        );
        collect_seeds_from_mins(
            idx,
            r2_len,
            r2_allow_sense,
            r2_allow_antisense,
            max_gene_candidates,
            scratch2,
        );
        return;
    }

    scratch1.clear_gene_state();
    scratch2.clear_gene_state();
    let k = idx.header().minimizer_k as usize;
    let table = idx.minimizer_table();
    let mut raw_slots = [0u64; LOOKUP_BATCH];
    let hit_mask = lookup_minimizer_batch(&table, &scratch1.mins, &scratch2.mins, &mut raw_slots);

    let mask1 = hit_mask & ((1u64 << n1) - 1);
    let mask2 = hit_mask >> n1;

    if mask1 != 0 {
        let mut lookups1: SmallVec<[CachedCsgLookup<'_>; 64]> = SmallVec::new();
        let mut n_very_low1 = 0usize;
        let mut n_low1 = 0usize;
        screen_batch_slots(
            table.postings,
            0,
            &raw_slots[..n1],
            mask1,
            r1_allow_sense,
            r1_allow_antisense,
            scratch1,
            &mut lookups1,
            &mut n_very_low1,
            &mut n_low1,
        );
        finish_gene_candidates(
            lookups1,
            n_very_low1,
            n_low1,
            k,
            r1_len,
            r1_allow_sense,
            r1_allow_antisense,
            max_gene_candidates,
            scratch1,
        );
    }

    if mask2 != 0 {
        let mut lookups2: SmallVec<[CachedCsgLookup<'_>; 64]> = SmallVec::new();
        let mut n_very_low2 = 0usize;
        let mut n_low2 = 0usize;
        screen_batch_slots(
            table.postings,
            0,
            &raw_slots[n1..n1 + n2],
            mask2,
            r2_allow_sense,
            r2_allow_antisense,
            scratch2,
            &mut lookups2,
            &mut n_very_low2,
            &mut n_low2,
        );
        finish_gene_candidates(
            lookups2,
            n_very_low2,
            n_low2,
            k,
            r2_len,
            r2_allow_sense,
            r2_allow_antisense,
            max_gene_candidates,
            scratch2,
        );
    }
}

/// Lazily collect and sort decoy candidates from the already-extracted `scratch.mins`.
/// Called ONLY when a read/pair has an imperfect CSG best score (`best_score < max_possible_score`)
/// and `scratch.has_any_decoy_posting` is true.
pub fn collect_decoy_seeds(
    idx: &MmapIndex,
    read_len: u32,
    max_decoy_candidates: usize,
    scratch: &mut SeedScratch,
) {
    scratch.decoy_map.clear();
    scratch.decoy_candidates.clear();
    if !scratch.has_any_decoy_posting || scratch.mins.is_empty() {
        return;
    }
    let k = idx.header().minimizer_k as u32;
    let postings = idx.min_postings();

    for i in 0..scratch.decoy_ranges.len() {
        let (m, d_off, d_len) = scratch.decoy_ranges[i];
        let decoys = &postings[d_off..d_off + d_len];
        for &dhit in decoys {
            record_decoy_hit(
                dhit,
                m,
                k,
                read_len,
                &mut scratch.decoy_map,
                &mut scratch.decoy_candidates,
            );
        }
    }

    scratch.decoy_candidates.sort_unstable_by(|a, b| {
        b.hit_count
            .cmp(&a.hit_count)
            .then_with(|| a.decoy_id.cmp(&b.decoy_id))
            .then_with(|| b.read_is_fwd_on_decoy.cmp(&a.read_is_fwd_on_decoy))
            .then_with(|| a.decoy_offset.cmp(&b.decoy_offset))
    });
    if scratch.decoy_candidates.len() > max_decoy_candidates {
        scratch.decoy_candidates.truncate(max_decoy_candidates);
    }
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn record_csg_hit(
    hit: PackedSeedHit,
    m_is_rc: bool,
    fwd_pos: u32,
    rc_pos: u32,
    read_len: u32,
    allow_sense: bool,
    allow_antisense: bool,
    scratch: &mut SeedScratch,
) {
    match hit.kind() {
        SeedHitKind::CsgNode => {
            let (gene_id, node_id, node_offset, hit_rc) = hit.unpack_csg_node();
            let read_is_sense = m_is_rc == hit_rc;
            if (read_is_sense && !allow_sense) || (!read_is_sense && !allow_antisense) {
                return;
            }
            let oriented_read_pos = if read_is_sense { fwd_pos } else { rc_pos };
            scratch.push_gene_anchor(
                pack_gene_key(gene_id, read_is_sense),
                PackedAnchor::csg_node(node_id, node_offset, oriented_read_pos),
            );
        }
        SeedHitKind::AnnoJunction => {
            let (gene_id, local_jnc_idx, left_overhang, hit_rc) = hit.unpack_anno_junction();
            let read_is_sense = m_is_rc == hit_rc;
            if (read_is_sense && !allow_sense) || (!read_is_sense && !allow_antisense) {
                return;
            }
            let oriented_pos = if read_is_sense { fwd_pos } else { rc_pos };
            let oriented_jnc_pos = oriented_pos + (left_overhang as u32);
            if oriented_jnc_pos == 0 || oriented_jnc_pos >= read_len {
                return;
            }
            scratch.push_gene_anchor(
                pack_gene_key(gene_id, read_is_sense),
                PackedAnchor::anno_junction(local_jnc_idx, oriented_jnc_pos),
            );
        }
        SeedHitKind::Decoy => {}
    }
}

#[inline]
fn record_decoy_hit(
    hit: PackedSeedHit,
    m: ReadMinimizer,
    k: u32,
    read_len: u32,
    decoy_map: &mut FxHashMap<(u32, bool, i32), usize>,
    candidates: &mut Vec<DecoyCandidate>,
) {
    let (decoy_id, decoy_offset, hit_rc) = hit.unpack_decoy();
    let read_is_fwd = m.is_rc == hit_rc;
    let oriented_read_pos = if read_is_fwd {
        m.pos
    } else {
        read_len - (m.pos + k)
    };
    let diag_bucket = ((decoy_offset as i32) - (oriented_read_pos as i32)) >> 4;
    if let Some(&cidx) = decoy_map.get(&(decoy_id, read_is_fwd, diag_bucket)) {
        candidates[cidx].hit_count += 1;
    } else {
        let cidx = candidates.len();
        decoy_map.insert((decoy_id, read_is_fwd, diag_bucket), cidx);
        candidates.push(DecoyCandidate {
            decoy_id,
            read_is_fwd_on_decoy: read_is_fwd,
            decoy_offset,
            oriented_read_pos,
            hit_count: 1,
        });
    }
}
