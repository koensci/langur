//! Minimizer seeding and candidate `(gene_id, sense)` / decoy `(decoy_id, fwd, diag_bucket)` clustering.

use crate::index::format::{
    read_u32_from_u16, read_u64_from_u16, unpack_csg_multi_slot, unpack_decoy_multi_slot,
    MinimizerTable, SLOT_HAS_DECOY_BIT,
};
use crate::index::{MmapIndex, PackedSeedHit};
use crate::seq::{
    extract_read_minimizers, extract_read_minimizers_clean,
    try_extract_clean_upper_minimizers_w8, ReadMinimizer,
};
use smallvec::SmallVec;

/// Maximum anchors retained per `(gene_id, read_is_sense)` candidate (in insertion order).
const MAX_ANCHORS_PER_CAND: u32 = 16;

/// Initial active window size (slots) of `SeedScratch::gene_table` (64 * 8 B = 512 B, L1-resident).
const INIT_GENE_TABLE_CAP: usize = 64;

/// Maximum upfront active window size (slots) of `SeedScratch::gene_table` in Pass 1
/// (`4096 * 8 B = 32 KB`, L1-resident; guarantees load factor <= 0.5 without growing for all
/// reads with `total_postings <= 2048`).
const MAX_UPFRONT_GENE_TABLE_CAP: usize = 4096;

/// Initial active window size (slots) of `SeedScratch::decoy_table` (64 * 16 B = 1 KB, L1-resident).
const INIT_DECOY_TABLE_CAP: usize = 64;

/// Pass 1 increment added to a `u64` slot `((hit_count as u64) << 32) | (key as u64)`.
const COUNT_ONE: u64 = 1u64 << 32;

/// Pass 2 step subtracted from `((rem << 59) | (wp << 32) | key)` to decrement `rem` and
/// increment `wp` in a single operation.
const PASS2_STEP: u64 = (1u64 << 59) - (1u64 << 32);

/// Golden-ratio 32-bit Fibonacci hash multiplier for open-addressing probe index computation.
const FIB_HASH_U32: u32 = 0x9E37_79B1;

/// Golden-ratio 64-bit Fibonacci hash multiplier for open-addressing decoy table probing.
const FIB_HASH_U64: u64 = 0x9E37_79B9_7F4A_7C15;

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
/// contiguous insertion-ordered anchor slice in `SeedScratch::anchor_pool`.
#[derive(Copy, Clone, Debug)]
pub struct GeneCandidate {
    /// Combined sort key: `((!hit_count as u64) << 32) | (packed_key as u64)`, so ascending
    /// `u64` order equals `(hit_count DESC, gene_id ASC, read_is_sense DESC)`.
    pub sort_key: u64,
    /// Start index in `SeedScratch::anchor_pool`.
    pub anchor_start: u32,
    /// Number of retained anchors (`<= MAX_ANCHORS_PER_CAND`).
    pub anchor_len: u32,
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

/// Zero-allocation iterator over a [`GeneCandidate`]'s anchors in exact insertion order.
pub struct AnchorIter<'a> {
    inner: std::slice::Iter<'a, PackedAnchor>,
}

impl Iterator for AnchorIter<'_> {
    type Item = GeneAnchor;

    #[inline]
    fn next(&mut self) -> Option<GeneAnchor> {
        self.inner.next().map(|a| a.unpack())
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        self.inner.size_hint()
    }
}

impl ExactSizeIterator for AnchorIter<'_> {}
impl std::iter::FusedIterator for AnchorIter<'_> {}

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

/// Compact 16-byte open-addressing slot for decoy `(decoy_id, read_is_fwd, diag_bucket)` clustering.
#[derive(Copy, Clone, Default)]
struct DecoyTableSlot {
    /// `(1u64 << 63) | decoy_id (24b) | (read_is_fwd << 24) | ((diag_bucket & 0x0FFF_FFFF) << 25)`,
    /// or `0` when empty.
    key: u64,
    /// Index in `SeedScratch::decoy_candidates` (when `key != 0`).
    cidx: u32,
    /// Accumulated hit count for this cluster.
    hit_count: u32,
}

/// Reusable thread-local scratch buffers for seeding (zero per-read heap allocations).
#[derive(Default)]
pub struct SeedScratch {
    pub mins: Vec<ReadMinimizer>,
    /// Reusable buffer for branchless minimizer key compaction (zero per-read allocation/zeroing).
    min_keys: Vec<u64>,
    /// Compact open-addressing table (`0` = empty), always all-zeros between reads.
    /// Active window resets to `INIT_GENE_TABLE_CAP` (64 slots = 512 B, L1-resident) on every read.
    /// - Pass 1 (counting): `((hit_count as u64) << 32) | (packed_key as u64)` (`hit_count >= 1`).
    /// - Pass 2 (anchor fill): `((rem_anchors as u64) << 59) | ((write_pos as u64) << 32) | (packed_key as u64)`.
    gene_table: Vec<u64>,
    /// Indices of currently occupied slots in `gene_table` (never shrunk; active slice is
    /// `[..self.touched_len]`, used to clear only touched slots).
    touched_slots: Vec<u32>,
    /// Number of active entries in `touched_slots`.
    touched_len: usize,
    /// Scratch buffer for rehashing when the active window grows during Pass 1.
    rehash_buf: Vec<u64>,
    /// Compact 8-byte `sort_key` buffer for top-`max_gene_candidates` selection when `n > max`.
    sort_buf: Vec<u64>,
    /// Flat reusable `Copy` pool of 8-byte bit-packed anchors, contiguous per selected candidate.
    anchor_pool: Vec<PackedAnchor>,
    /// Compact touched-cleared open-addressing table (`key == 0` = empty), always all-zeros between calls.
    /// Active window sizes to `total_hits` (min 64 slots = 1 KB, L1-resident) on every call.
    decoy_table: Vec<DecoyTableSlot>,
    /// Indices of currently occupied slots in `decoy_table` (never shrunk; active slice is `[..n_cands]`).
    decoy_touched: Vec<u32>,
    /// Reusable pool of raw decoy candidates (never shrunk; active slice is `[..n_cands]`).
    decoy_pool: Vec<DecoyCandidate>,
    /// Scratch buffer for rehashing `decoy_table` when the active window grows.
    decoy_rehash: Vec<DecoyTableSlot>,
    pub gene_candidates: Vec<GeneCandidate>,
    pub decoy_candidates: Vec<DecoyCandidate>,
    /// Total distinct Pass-1 `(gene_id, sense)` candidates seen before paired intersection or
    /// top-K trimming (`0` if no CSG minimizers matched or when cleared on short/unseeded reads).
    pub pass1_gene_count: u32,
    /// Maximum Pass-1 minimizer hit count among those candidates (`0` if `pass1_gene_count == 0`).
    pub pass1_max_hits: u32,
    /// True iff at least one minimizer from the read had a non-empty decoy posting list.
    pub has_any_decoy_posting: bool,
    /// True iff `decoy_mins` and `has_any_decoy_posting` were populated from a full scan of
    /// `self.mins` (`collect_seeds_from_mins`, `collect_paired_seeds_from_mins`, or
    /// `collect_seeds_from_mins_pair`); `false` after `clear_gene_state()` or when
    /// `try_fast_inline_pair` short-circuited without scanning all minimizers.
    pub decoy_mins_fresh: bool,
    /// Minimizers from `collect_seeds` whose CSG slot carried `SLOT_HAS_DECOY_BIT`,
    /// queried lazily against the decoupled `DecoyMinBuckets` table only when needed.
    pub decoy_mins: Vec<ReadMinimizer>,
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

    /// Single-pass strict uppercase `{A,C,G,T}` validation + `w == 8` minimizer extraction into
    /// `self.mins`. Returns `None` if `(k, w, hash_bits)` is ineligible for the `w == 8` SWAR
    /// path, `Some(true)` if `seq` is clean uppercase ACGT and `self.mins` is populated, or
    /// `Some(false)` if any non-uppercase-ACGT byte was seen.
    #[inline]
    pub(crate) fn try_extract_clean_upper_minimizers_w8(
        &mut self,
        seq: &[u8],
        k: usize,
        w: usize,
        hash_bits: u32,
    ) -> Option<bool> {
        try_extract_clean_upper_minimizers_w8(
            seq,
            k,
            w,
            hash_bits,
            &mut self.min_keys,
            &mut self.mins,
        )
    }

    #[inline]
    fn clear_gene_state(&mut self) {
        self.gene_candidates.clear();
        self.pass1_gene_count = 0;
        self.pass1_max_hits = 0;
        self.has_any_decoy_posting = false;
        self.decoy_mins_fresh = false;
        self.decoy_mins.clear();
        if self.touched_len != 0 {
            for &slot in &self.touched_slots[..self.touched_len] {
                self.gene_table[slot as usize] = 0;
            }
            self.touched_len = 0;
        }
    }

    pub fn clear(&mut self) {
        self.mins.clear();
        self.clear_gene_state();
    }

    /// Iterate over the anchors supporting `cand` in exact insertion order.
    #[inline]
    pub fn candidate_anchors(&self, cand: &GeneCandidate) -> AnchorIter<'_> {
        let start = cand.anchor_start as usize;
        let end = start + cand.anchor_len as usize;
        AnchorIter {
            inner: self.anchor_pool[start..end].iter(),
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
pub(crate) const STRICT_CSG_CUTOFF: usize = 16;
const LOW_OCC_CSG_CUTOFF: usize = 64;
pub(crate) const LOOKUP_BATCH: usize = 64;

/// Sentinel hit value placed in `PrefetchedCsgEntry::first` for multi-hit entries before
/// Pass 4 loads `csg[0]`; never matches valid CsgNode (`raw >> 61 == 0`) or AnnoJunction
/// (`(raw >> 61) & 3 == 1`) hits.
const SKIP_HIT: PackedSeedHit = PackedSeedHit(u64::MAX);

/// Screened, Pass-4-prefetched minimizer posting entry ready for candidate accumulation.
///
/// For inline singleton hits, `first` holds the hit and `rest` is empty.
/// For surviving multi-hit posting slices, Pass 4 loads `first = csg[0]` across all
/// surviving slices of the read/pair back-to-back (overlapping DRAM misses into the
/// `min_postings` table) and sets `rest = &csg[1..]`.
#[derive(Copy, Clone)]
struct PrefetchedCsgEntry<'a> {
    first: PackedSeedHit,
    rest: &'a [PackedSeedHit],
    pos: u32,
    is_rc_u32: u32,
}

#[inline]
const fn compute_max_csg_occ(n_very_low_csg: usize, n_low_occ_csg: usize) -> usize {
    if n_very_low_csg >= 3 {
        STRICT_CSG_CUTOFF
    } else if n_low_occ_csg >= 2 {
        LOW_OCC_CSG_CUTOFF
    } else {
        usize::MAX
    }
}

/// Two-stage cache-line-fused batched minimizer lookup over `mins_a` followed by `mins_b`
/// (`mins_a.len() + mins_b.len() <= 64`):
/// (1) load `(lo, hi)` bucket ranges from `min_bucket_offsets` and compact out empty buckets,
/// (2) run a single lockstep midpoint MLP burst over bucket-packed `min_buckets`, pulling BOTH
///     the sorted `key_lo`s AND their co-located `u64` slots into the same 64-byte cache line,
///     then finish each active bucket's branchless search in registers and read matched `u64`
///     slots straight out of L1 cache (eliminating the separate Pass-3 `min_slots` DRAM miss!).
/// Returns `(n_hits_a, n_hits_total)`.
#[inline]
pub(crate) fn lookup_minimizer_batch(
    table: &MinimizerTable<'_>,
    mins_a: &[ReadMinimizer],
    mins_b: &[ReadMinimizer],
    raw_slots: &mut [u64; LOOKUP_BATCH],
    hit_orig: &mut [u8; LOOKUP_BATCH],
) -> (usize, usize) {
    lookup_minimizer_batch_n::<LOOKUP_BATCH>(table, mins_a, mins_b, raw_slots, hit_orig)
}

#[inline]
pub(crate) fn lookup_minimizer_batch_n<const N: usize>(
    table: &MinimizerTable<'_>,
    mins_a: &[ReadMinimizer],
    mins_b: &[ReadMinimizer],
    raw_slots: &mut [u64; N],
    hit_orig: &mut [u8; N],
) -> (usize, usize) {
    let offsets = table.bucket_offsets;
    let max_bucket = offsets.len().saturating_sub(1);
    let na = mins_a.len();
    let nb = mins_b.len();
    let n = na + nb;
    debug_assert!(n <= N);
    if n == 0 || max_bucket == 0 || table.buckets.is_empty() {
        return (0, 0);
    }

    if !table.key_lo_u16 {
        return lookup_minimizer_batch_u32(table, mins_a, mins_b, raw_slots, hit_orig);
    }

    let mut key_base_arr = [0usize; N];
    let mut base_arr = [0usize; N];
    let mut slot_base_arr = [0usize; N];
    let mut size_arr = [0u32; N];
    let mut key_arr = [0u16; N];
    let mut orig_arr = [0u8; N];

    // Pass 1: load (lo, hi) bucket ranges to overlap min_bucket_offsets misses and compact
    // out empty buckets before Pass 2.
    let mut active = 0usize;
    let mut max_len = 1u32;
    for (i, m) in mins_a.iter().enumerate() {
        let h = m.hash;
        let b = (h >> 16) as usize;
        if b < max_bucket {
            let lo = offsets[b];
            let hi = offsets[b + 1];
            if lo < hi {
                let len = hi - lo;
                let kbase = (lo as usize) * 5;
                key_base_arr[active] = kbase;
                base_arr[active] = kbase;
                slot_base_arr[active] = kbase + (len as usize);
                size_arr[active] = len;
                key_arr[active] = h as u16;
                orig_arr[active] = i as u8;
                max_len = max_len.max(len);
                active += 1;
            }
        }
    }
    let active_a = active;
    for (j, m) in mins_b.iter().enumerate() {
        let h = m.hash;
        let b = (h >> 16) as usize;
        if b < max_bucket {
            let lo = offsets[b];
            let hi = offsets[b + 1];
            if lo < hi {
                let len = hi - lo;
                let kbase = (lo as usize) * 5;
                key_base_arr[active] = kbase;
                base_arr[active] = kbase;
                slot_base_arr[active] = kbase + (len as usize);
                size_arr[active] = len;
                key_arr[active] = h as u16;
                orig_arr[active] = j as u8;
                max_len = max_len.max(len);
                active += 1;
            }
        }
    }
    if active == 0 {
        return (0, 0);
    }

    let buckets = table.buckets;
    // Pass 2a: single lockstep midpoint MLP burst across all active buckets (brings both keys and
    // co-located u64 slots for each ~56-byte bucket into a single 64-byte L1 cache line!).
    for j in 0..active {
        let b = base_arr[j];
        let s = size_arr[j];
        let half = (s >> 1) as usize;
        let mid = b + half;
        base_arr[j] = if buckets[mid] <= key_arr[j] { mid } else { b };
        size_arr[j] = s - (half as u32);
    }

    // Pass 2b: finish each active bucket's branchless search in registers and immediately load
    // matched u64 slots from the co-located L1 cache line (zero Pass-3 DRAM misses).
    let mut n_hits = 0usize;
    let n_hits_a = if max_len <= 32 {
        for j in 0..active_a {
            let mut b = base_arr[j];
            let mut s = size_arr[j];
            let target = key_arr[j];
            for _ in 0..4 {
                let half = (s >> 1) as usize;
                let mid = b + half;
                b = if buckets[mid] <= target { mid } else { b };
                s -= half as u32;
            }
            if buckets[b] == target {
                let rel = b - key_base_arr[j];
                raw_slots[n_hits] = read_u64_from_u16(buckets, slot_base_arr[j] + rel * 4);
                hit_orig[n_hits] = orig_arr[j];
                n_hits += 1;
            }
        }
        let nha = n_hits;
        for j in active_a..active {
            let mut b = base_arr[j];
            let mut s = size_arr[j];
            let target = key_arr[j];
            for _ in 0..4 {
                let half = (s >> 1) as usize;
                let mid = b + half;
                b = if buckets[mid] <= target { mid } else { b };
                s -= half as u32;
            }
            if buckets[b] == target {
                let rel = b - key_base_arr[j];
                raw_slots[n_hits] = read_u64_from_u16(buckets, slot_base_arr[j] + rel * 4);
                hit_orig[n_hits] = orig_arr[j];
                n_hits += 1;
            }
        }
        nha
    } else {
        let needs_wide = max_len > 64;
        for j in 0..active_a {
            let mut b = base_arr[j];
            let mut s = size_arr[j];
            let target = key_arr[j];
            if needs_wide {
                while s > 32 {
                    let half = (s >> 1) as usize;
                    let mid = b + half;
                    b = if buckets[mid] <= target { mid } else { b };
                    s -= half as u32;
                }
            }
            for _ in 0..5 {
                let half = (s >> 1) as usize;
                let mid = b + half;
                b = if buckets[mid] <= target { mid } else { b };
                s -= half as u32;
            }
            if buckets[b] == target {
                let rel = b - key_base_arr[j];
                raw_slots[n_hits] = read_u64_from_u16(buckets, slot_base_arr[j] + rel * 4);
                hit_orig[n_hits] = orig_arr[j];
                n_hits += 1;
            }
        }
        let nha = n_hits;
        for j in active_a..active {
            let mut b = base_arr[j];
            let mut s = size_arr[j];
            let target = key_arr[j];
            if needs_wide {
                while s > 32 {
                    let half = (s >> 1) as usize;
                    let mid = b + half;
                    b = if buckets[mid] <= target { mid } else { b };
                    s -= half as u32;
                }
            }
            for _ in 0..5 {
                let half = (s >> 1) as usize;
                let mid = b + half;
                b = if buckets[mid] <= target { mid } else { b };
                s -= half as u32;
            }
            if buckets[b] == target {
                let rel = b - key_base_arr[j];
                raw_slots[n_hits] = read_u64_from_u16(buckets, slot_base_arr[j] + rel * 4);
                hit_orig[n_hits] = orig_arr[j];
                n_hits += 1;
            }
        }
        nha
    };

    (n_hits_a, n_hits)
}

/// Batched lookup fallback for `k >= 21` indexes using 32-bit `key_lo` (6 `u16`s = 12 bytes/entry).
#[cold]
#[inline(never)]
fn lookup_minimizer_batch_u32(
    table: &MinimizerTable<'_>,
    mins_a: &[ReadMinimizer],
    mins_b: &[ReadMinimizer],
    raw_slots: &mut [u64],
    hit_orig: &mut [u8],
) -> (usize, usize) {
    let offsets = table.bucket_offsets;
    let buckets = table.buckets;
    let max_bucket = offsets.len().saturating_sub(1);
    let mut n_hits = 0usize;

    let mut search_one = |m: ReadMinimizer, orig: u8, n_hits: &mut usize| {
        let b = (m.hash >> 32) as usize;
        if b < max_bucket {
            let lo = offsets[b] as usize;
            let hi = offsets[b + 1] as usize;
            let len = hi - lo;
            if len > 0 {
                let target = m.hash as u32;
                let base = lo * 6;
                let mut idx = 0usize;
                let mut s = len;
                while s > 1 {
                    let half = s >> 1;
                    let mid = idx + half;
                    if read_u32_from_u16(buckets, base + mid * 2) <= target {
                        idx = mid;
                    }
                    s -= half;
                }
                if read_u32_from_u16(buckets, base + idx * 2) == target {
                    raw_slots[*n_hits] = read_u64_from_u16(buckets, base + len * 2 + idx * 4);
                    hit_orig[*n_hits] = orig;
                    *n_hits += 1;
                }
            }
        }
    };

    for (i, &m) in mins_a.iter().enumerate() {
        search_one(m, i as u8, &mut n_hits);
    }
    let n_hits_a = n_hits;
    for (j, &m) in mins_b.iter().enumerate() {
        search_one(m, j as u8, &mut n_hits);
    }
    (n_hits_a, n_hits)
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn screen_batch_slots<'a>(
    postings: &'a [PackedSeedHit],
    mins_offset: usize,
    raw_slots: &[u64],
    hit_orig: &[u8],
    allow_sense: bool,
    allow_antisense: bool,
    scratch: &mut SeedScratch,
    entries: &mut SmallVec<[PrefetchedCsgEntry<'a>; 64]>,
    multi_entries: &mut SmallVec<[(u32, u32); 64]>,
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
    for k in 0..raw_slots.len() {
        let m = scratch.mins[mins_offset + (hit_orig[k] as usize)];
        let slot = raw_slots[k];
        if (slot & SLOT_HAS_DECOY_BIT) != 0 {
            scratch.has_any_decoy_posting = true;
            scratch.decoy_mins.push(m);
        }
        if (slot >> 63) == 0 {
            let hit = PackedSeedHit(slot & !SLOT_HAS_DECOY_BIT);
            if both_strands || hit_strand_ok(hit, m.is_rc) {
                *n_very_low_csg += 1;
                *n_low_occ_csg += 1;
                entries.push(PrefetchedCsgEntry {
                    first: hit,
                    rest: &[],
                    pos: m.pos,
                    is_rc_u32: m.is_rc as u32,
                });
            }
        } else {
            let (off, csg_cnt, _, _) = unpack_csg_multi_slot(slot);
            let csg = &postings[off..off + csg_cnt];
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
                let eidx = entries.len() as u32;
                entries.push(PrefetchedCsgEntry {
                    first: SKIP_HIT,
                    rest: csg,
                    pos: m.pos,
                    is_rc_u32: m.is_rc as u32,
                });
                multi_entries.push((eidx, n_ok as u32));
            }
        }
    }
}

#[cold]
#[inline(never)]
fn grow_active_gene_table(
    gene_table: &mut Vec<u64>,
    touched_slots: &mut [u32],
    rehash_buf: &mut Vec<u64>,
    active_cap: usize,
) -> (usize, u32) {
    let new_cap = (active_cap * 2).max(INIT_GENE_TABLE_CAP);
    if gene_table.len() < new_cap {
        gene_table.resize(new_cap, 0);
    }
    rehash_buf.clear();
    rehash_buf.reserve(touched_slots.len());
    for &s in touched_slots.iter() {
        let idx = s as usize;
        rehash_buf.push(gene_table[idx]);
        gene_table[idx] = 0;
    }
    let table = &mut gene_table[..new_cap];
    let new_mask = table.len() - 1;
    let new_shift = 32 - new_cap.trailing_zeros();
    for (dst, &entry) in touched_slots.iter_mut().zip(rehash_buf.iter()) {
        let key = entry as u32;
        let mut slot = ((key.wrapping_mul(FIB_HASH_U32) >> new_shift) as usize) & new_mask;
        while table[slot] != 0 {
            slot = (slot + 1) & new_mask;
        }
        table[slot] = entry;
        *dst = slot as u32;
    }
    (new_cap, new_shift)
}

/// Rare grow-capable Pass-1 counting fallback when `total_postings * 2 > MAX_UPFRONT_GENE_TABLE_CAP`.
#[cold]
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn pass1_count_growable<const BOTH_STRANDS: bool>(
    entries: &[PrefetchedCsgEntry<'_>],
    total_postings: usize,
    init_cap: usize,
    k32: u32,
    read_len: u32,
    allow_sense: bool,
    allow_antisense: bool,
    gene_table: &mut Vec<u64>,
    touched_slots: &mut [u32],
    rehash_buf: &mut Vec<u64>,
) -> (usize, u32, usize) {
    let mut active_cap = init_cap;
    let mut shift = 32 - active_cap.trailing_zeros();
    let mut table = &mut gene_table[..active_cap];
    let mut m = table.len() - 1;
    let touched = &mut touched_slots[..total_postings + 1];
    let mut n_touched = 0usize;
    let req_not_sense = (!allow_sense) as u32;

    macro_rules! count_key_in_table {
        ($key:expr) => {{
            let k_val: u32 = $key;
            let mut slot = ((k_val.wrapping_mul(FIB_HASH_U32) >> shift) as usize) & m;
            let mut te = table[slot];
            while te != 0 && (te as u32) != k_val {
                slot = (slot + 1) & m;
                te = table[slot];
            }
            table[slot] = (te | (k_val as u64)) + COUNT_ONE;
            touched[n_touched] = slot as u32;
            n_touched += (te == 0) as usize;
            if n_touched * 2 >= active_cap {
                let (new_cap, new_shift) = grow_active_gene_table(
                    gene_table,
                    &mut touched[..n_touched],
                    rehash_buf,
                    active_cap,
                );
                active_cap = new_cap;
                shift = new_shift;
                table = &mut gene_table[..active_cap];
                m = table.len() - 1;
            }
        }};
    }

    macro_rules! count_hit {
        ($hit:expr, $m_rc_bit:expr, $req_hit_rc:expr, $fwd_pos:expr) => {{
            let raw = $hit.0;
            if (raw >> 61) == 0 {
                let hit_rc = (raw >> 60) as u32;
                if BOTH_STRANDS {
                    let key = (((raw as u32) << 1) & 0x1F_FFFE) | (hit_rc ^ $m_rc_bit);
                    count_key_in_table!(key);
                } else if hit_rc == $req_hit_rc {
                    let key = (((raw as u32) << 1) & 0x1F_FFFE) | req_not_sense;
                    count_key_in_table!(key);
                }
            } else if ((raw >> 61) & 0x03) == 1 {
                let (gene_id, _local_jnc_idx, left_overhang, hit_rc) = $hit.unpack_anno_junction();
                let read_is_sense = ($m_rc_bit != 0) == hit_rc;
                if BOTH_STRANDS
                    || !((read_is_sense && !allow_sense) || (!read_is_sense && !allow_antisense))
                {
                    let oriented_pos = if read_is_sense {
                        $fwd_pos
                    } else {
                        read_len - ($fwd_pos + k32)
                    };
                    let oriented_jnc_pos = oriented_pos + (left_overhang as u32);
                    if oriented_jnc_pos > 0 && oriented_jnc_pos < read_len {
                        count_key_in_table!(pack_gene_key(gene_id, read_is_sense));
                    }
                }
            }
        }};
    }

    for entry in entries {
        let m_rc_bit = entry.is_rc_u32;
        let req_hit_rc = m_rc_bit ^ req_not_sense;
        count_hit!(entry.first, m_rc_bit, req_hit_rc, entry.pos);
        for &hit in entry.rest {
            count_hit!(hit, m_rc_bit, req_hit_rc, entry.pos);
        }
    }

    (active_cap, shift, n_touched)
}

/// Pass 1 (count-only): accumulate `((hit_count as u64) << 32) | key` into `gene_table[..active_cap]`
/// sized upfront from `total_postings` so reads with `total_postings * 2 <= active_cap` execute a
/// no-grow leaf inner loop with zero `Vec::push` reloads or table bounds checks.
#[allow(clippy::too_many_arguments)]
fn pass1_count<const BOTH_STRANDS: bool>(
    entries: &[PrefetchedCsgEntry<'_>],
    total_postings: usize,
    k32: u32,
    read_len: u32,
    allow_sense: bool,
    allow_antisense: bool,
    gene_table: &mut Vec<u64>,
    touched_slots: &mut Vec<u32>,
    rehash_buf: &mut Vec<u64>,
) -> (usize, u32, usize) {
    debug_assert_eq!(
        total_postings,
        entries.iter().map(|e| 1 + e.rest.len()).sum::<usize>()
    );
    if total_postings == 0 {
        return (
            INIT_GENE_TABLE_CAP,
            32 - INIT_GENE_TABLE_CAP.trailing_zeros(),
            0,
        );
    }
    let log2_cap = (usize::BITS - (total_postings.saturating_mul(2) - 1).leading_zeros()).clamp(
        INIT_GENE_TABLE_CAP.trailing_zeros(),
        MAX_UPFRONT_GENE_TABLE_CAP.trailing_zeros(),
    );
    let active_cap = 1usize << log2_cap;
    let shift = 32 - log2_cap;
    if gene_table.len() < active_cap {
        gene_table.resize(active_cap, 0);
    }
    let touched_need = total_postings + 1;
    if touched_slots.len() < touched_need {
        touched_slots.resize(touched_need, 0);
    }
    if total_postings.saturating_mul(2) > active_cap {
        return pass1_count_growable::<BOTH_STRANDS>(
            entries,
            total_postings,
            active_cap,
            k32,
            read_len,
            allow_sense,
            allow_antisense,
            gene_table,
            touched_slots,
            rehash_buf,
        );
    }

    let table = &mut gene_table[..active_cap];
    let m = table.len() - 1;
    let touched = &mut touched_slots[..touched_need];
    let mut n_touched = 0usize;
    let req_not_sense = (!allow_sense) as u32;

    macro_rules! count_key_in_table {
        ($key:expr) => {{
            let k_val: u32 = $key;
            let mut slot = ((k_val.wrapping_mul(FIB_HASH_U32) >> shift) as usize) & m;
            let mut te = table[slot];
            while te != 0 && (te as u32) != k_val {
                slot = (slot + 1) & m;
                te = table[slot];
            }
            table[slot] = (te | (k_val as u64)) + COUNT_ONE;
            touched[n_touched] = slot as u32;
            n_touched += (te == 0) as usize;
        }};
    }

    macro_rules! count_hit {
        ($hit:expr, $m_rc_bit:expr, $req_hit_rc:expr, $fwd_pos:expr) => {{
            let raw = $hit.0;
            if (raw >> 61) == 0 {
                let hit_rc = (raw >> 60) as u32;
                if BOTH_STRANDS {
                    let key = (((raw as u32) << 1) & 0x1F_FFFE) | (hit_rc ^ $m_rc_bit);
                    count_key_in_table!(key);
                } else if hit_rc == $req_hit_rc {
                    let key = (((raw as u32) << 1) & 0x1F_FFFE) | req_not_sense;
                    count_key_in_table!(key);
                }
            } else if ((raw >> 61) & 0x03) == 1 {
                let (gene_id, _local_jnc_idx, left_overhang, hit_rc) = $hit.unpack_anno_junction();
                let read_is_sense = ($m_rc_bit != 0) == hit_rc;
                if BOTH_STRANDS
                    || !((read_is_sense && !allow_sense) || (!read_is_sense && !allow_antisense))
                {
                    let oriented_pos = if read_is_sense {
                        $fwd_pos
                    } else {
                        read_len - ($fwd_pos + k32)
                    };
                    let oriented_jnc_pos = oriented_pos + (left_overhang as u32);
                    if oriented_jnc_pos > 0 && oriented_jnc_pos < read_len {
                        count_key_in_table!(pack_gene_key(gene_id, read_is_sense));
                    }
                }
            }
        }};
    }

    for entry in entries {
        let m_rc_bit = entry.is_rc_u32;
        let req_hit_rc = m_rc_bit ^ req_not_sense;
        count_hit!(entry.first, m_rc_bit, req_hit_rc, entry.pos);
        for &hit in entry.rest {
            count_hit!(hit, m_rc_bit, req_hit_rc, entry.pos);
        }
    }

    (active_cap, shift, n_touched)
}

/// Pass 2 fast path for a single candidate when Pass 1 saw only 1 distinct key (`n == 1`):
/// zero hash-table probing and zero key check.
#[allow(clippy::too_many_arguments)]
fn pass2_fill_single_unchecked<const BOTH_STRANDS: bool>(
    entries: &[PrefetchedCsgEntry<'_>],
    k32: u32,
    read_len: u32,
    allow_sense: bool,
    allow_antisense: bool,
    target_key: u32,
    alen: usize,
    anchor_pool: &mut Vec<PackedAnchor>,
) {
    if anchor_pool.len() < alen {
        anchor_pool.resize(alen, PackedAnchor(0));
    }
    let pool = &mut anchor_pool[..alen];
    let mut wp = 0usize;
    let req_not_sense = (!allow_sense) as u32;
    let target_is_sense = (target_key & 1) == 0;

    macro_rules! fill_hit {
        ($lbl:lifetime, $hit:expr, $m_rc_bit:expr, $req_hit_rc:expr, $fwd_pos:expr, $rc_pos:expr, $target_csg_pos:expr) => {{
            let raw = $hit.0;
            if (raw >> 61) == 0 {
                let hit_rc = (raw >> 60) as u32;
                if BOTH_STRANDS || hit_rc == $req_hit_rc {
                    pool[wp] = PackedAnchor(
                        ((raw >> 20) & 0xFF_FFFF_FFFF)
                            | ((($target_csg_pos & 0x7F_FFFF) as u64) << 40),
                    );
                    wp += 1;
                    if wp == alen {
                        break $lbl;
                    }
                }
            } else if ((raw >> 61) & 0x03) == 1 {
                let (_gene_id, local_jnc_idx, left_overhang, hit_rc) = $hit.unpack_anno_junction();
                let read_is_sense = ($m_rc_bit != 0) == hit_rc;
                if BOTH_STRANDS
                    || !((read_is_sense && !allow_sense) || (!read_is_sense && !allow_antisense))
                {
                    let oriented_pos = if read_is_sense { $fwd_pos } else { $rc_pos };
                    let oriented_jnc_pos = oriented_pos + (left_overhang as u32);
                    if oriented_jnc_pos > 0 && oriented_jnc_pos < read_len {
                        pool[wp] = PackedAnchor::anno_junction(local_jnc_idx, oriented_jnc_pos);
                        wp += 1;
                        if wp == alen {
                            break $lbl;
                        }
                    }
                }
            }
        }};
    }

    'pass2: for entry in entries {
        let m_rc_bit = entry.is_rc_u32;
        let req_hit_rc = m_rc_bit ^ req_not_sense;
        let fwd_pos = entry.pos;
        let rc_pos = read_len - (fwd_pos + k32);
        let target_csg_pos = if target_is_sense { fwd_pos } else { rc_pos };
        fill_hit!('pass2, entry.first, m_rc_bit, req_hit_rc, fwd_pos, rc_pos, target_csg_pos);
        for &hit in entry.rest {
            fill_hit!('pass2, hit, m_rc_bit, req_hit_rc, fwd_pos, rc_pos, target_csg_pos);
        }
    }
    debug_assert_eq!(wp, alen);
}

/// Pass 2 fast path for a single selected candidate out of `n > 1` Pass-1 keys (zero hash-table
/// probing): matches `(CsgNode | AnnoJunction, target_gene_id, target_strand)` with one bitmask.
#[allow(clippy::too_many_arguments)]
fn pass2_fill_single_checked(
    entries: &[PrefetchedCsgEntry<'_>],
    k32: u32,
    read_len: u32,
    target_key: u32,
    alen: usize,
    anchor_pool: &mut Vec<PackedAnchor>,
) {
    if anchor_pool.len() < alen {
        anchor_pool.resize(alen, PackedAnchor(0));
    }
    let pool = &mut anchor_pool[..alen];
    let mut wp = 0usize;
    let target_gene_id = (target_key >> 1) as u64;
    let target_not_sense = target_key & 1;
    let target_is_sense = target_not_sense == 0;
    // Bits 63..62 = 00 (excludes Decoy/SKIP_HIT), bit 61 = don't-care (0=CsgNode, 1=AnnoJunction),
    // bit 60 = hit_rc, bits 19..0 = gene_id.
    const TARGET_MATCH_MASK: u64 = 0xD000_0000_000F_FFFF;

    macro_rules! fill_hit {
        ($lbl:lifetime, $hit:expr, $target_pat:expr, $target_csg_pos:expr) => {{
            let raw = $hit.0;
            if (raw & TARGET_MATCH_MASK) == $target_pat {
                if (raw & (1u64 << 61)) == 0 {
                    pool[wp] = PackedAnchor(
                        ((raw >> 20) & 0xFF_FFFF_FFFF)
                            | ((($target_csg_pos & 0x7F_FFFF) as u64) << 40),
                    );
                    wp += 1;
                    if wp == alen {
                        break $lbl;
                    }
                } else {
                    let left_overhang = ((raw >> 40) & 0xFF) as u32;
                    let oriented_jnc_pos = $target_csg_pos + left_overhang;
                    if oriented_jnc_pos > 0 && oriented_jnc_pos < read_len {
                        let local_jnc_idx = ((raw >> 20) & 0xF_FFFF) as u32;
                        pool[wp] = PackedAnchor::anno_junction(local_jnc_idx, oriented_jnc_pos);
                        wp += 1;
                        if wp == alen {
                            break $lbl;
                        }
                    }
                }
            }
        }};
    }

    'pass2: for entry in entries {
        let req_hit_rc = entry.is_rc_u32 ^ target_not_sense;
        let target_pat = target_gene_id | ((req_hit_rc as u64) << 60);
        let fwd_pos = entry.pos;
        let target_csg_pos = if target_is_sense {
            fwd_pos
        } else {
            read_len - (fwd_pos + k32)
        };
        fill_hit!('pass2, entry.first, target_pat, target_csg_pos);
        for &hit in entry.rest {
            fill_hit!('pass2, hit, target_pat, target_csg_pos);
        }
    }
    debug_assert_eq!(wp, alen);
}

/// Two-register `(b0, b1)` gene-ID Bloom filter check (`gid` occupies bits `19..0` for both
/// `CsgNode` and `AnnoJunction` hits). Returns `true` iff both `gid & 63` and `(gid >> 6) & 63`
/// are set; zero false negatives for any selected candidate.
#[inline]
const fn bloom_may_contain(b0: u64, b1: u64, raw: u64) -> bool {
    (((b0 >> (raw & 63)) & (b1 >> ((raw >> 6) & 63))) & 1) != 0
}

/// Pass 2 (flat prefix-summed fill): stream L1-warm `entries` into contiguous `anchor_pool`
/// slices for the selected candidates tagged in `gene_table[..p2_cap]`, constructing
/// `PackedAnchor` only for retained candidate anchors.
///
/// When `USE_BLOOM` is true, `(b0, b1)` encodes a two-register `gene_id` Bloom filter over the
/// selected keys and `entry.rest.chunks_exact(4)` skips 4 non-selected postings per branch
/// without strand decoding, `FIB_HASH_U32` multiply, or `gene_table` loads.
#[allow(clippy::too_many_arguments)]
fn pass2_fill_table<const BOTH_STRANDS: bool, const USE_BLOOM: bool>(
    entries: &[PrefetchedCsgEntry<'_>],
    k32: u32,
    read_len: u32,
    allow_sense: bool,
    allow_antisense: bool,
    p2_cap: usize,
    p2_shift: u32,
    total_anchors: u32,
    b0: u64,
    b1: u64,
    gene_table: &mut [u64],
    anchor_pool: &mut Vec<PackedAnchor>,
) {
    let total_usize = total_anchors as usize;
    if total_usize == 0 || p2_cap == 0 {
        return;
    }
    if anchor_pool.len() < total_usize {
        anchor_pool.resize(total_usize, PackedAnchor(0));
    }
    let table = &mut gene_table[..p2_cap];
    let p2_mask = table.len() - 1;
    let pool = &mut anchor_pool[..total_usize];
    let mut remaining = total_anchors;
    let req_not_sense = (!allow_sense) as u32;

    macro_rules! fill_hit {
        ($lbl:lifetime, $hit:expr, $m_rc_bit:expr, $req_hit_rc:expr, $fwd_pos:expr, $rc_pos:expr) => {{
            let raw = $hit.0;
            if (raw >> 61) == 0 {
                let hit_rc = (raw >> 60) as u32;
                if BOTH_STRANDS || hit_rc == $req_hit_rc {
                    let key = if BOTH_STRANDS {
                        (((raw as u32) << 1) & 0x1F_FFFE) | (hit_rc ^ $m_rc_bit)
                    } else {
                        (((raw as u32) << 1) & 0x1F_FFFE) | req_not_sense
                    };
                    let mut slot = ((key.wrapping_mul(FIB_HASH_U32) >> p2_shift) as usize) & p2_mask;
                    loop {
                        let te = table[slot];
                        if te == 0 {
                            break;
                        }
                        if (te as u32) == key {
                            if (te >> 59) != 0 {
                                let wp = ((te >> 32) & 0x07FF_FFFF) as usize;
                                let oriented_read_pos =
                                    if (key & 1) == 0 { $fwd_pos } else { $rc_pos };
                                pool[wp] = PackedAnchor(
                                    ((raw >> 20) & 0xFF_FFFF_FFFF)
                                        | (((oriented_read_pos & 0x7F_FFFF) as u64) << 40),
                                );
                                table[slot] = te - PASS2_STEP;
                                remaining -= 1;
                                if remaining == 0 {
                                    break $lbl;
                                }
                            }
                            break;
                        }
                        slot = (slot + 1) & p2_mask;
                    }
                }
            } else if ((raw >> 61) & 0x03) == 1 {
                let (gene_id, local_jnc_idx, left_overhang, hit_rc) = $hit.unpack_anno_junction();
                let read_is_sense = ($m_rc_bit != 0) == hit_rc;
                if BOTH_STRANDS
                    || !((read_is_sense && !allow_sense) || (!read_is_sense && !allow_antisense))
                {
                    let oriented_pos = if read_is_sense { $fwd_pos } else { $rc_pos };
                    let oriented_jnc_pos = oriented_pos + (left_overhang as u32);
                    if oriented_jnc_pos > 0 && oriented_jnc_pos < read_len {
                        let key = pack_gene_key(gene_id, read_is_sense);
                        let mut slot =
                            ((key.wrapping_mul(FIB_HASH_U32) >> p2_shift) as usize) & p2_mask;
                        loop {
                            let te = table[slot];
                            if te == 0 {
                                break;
                            }
                            if (te as u32) == key {
                                if (te >> 59) != 0 {
                                    let wp = ((te >> 32) & 0x07FF_FFFF) as usize;
                                    pool[wp] =
                                        PackedAnchor::anno_junction(local_jnc_idx, oriented_jnc_pos);
                                    table[slot] = te - PASS2_STEP;
                                    remaining -= 1;
                                    if remaining == 0 {
                                        break $lbl;
                                    }
                                }
                                break;
                            }
                            slot = (slot + 1) & p2_mask;
                        }
                    }
                }
            }
        }};
    }

    'pass2: for entry in entries {
        let m_rc_bit = entry.is_rc_u32;
        let req_hit_rc = m_rc_bit ^ req_not_sense;
        let fwd_pos = entry.pos;
        let rc_pos = read_len - (fwd_pos + k32);
        if !USE_BLOOM || bloom_may_contain(b0, b1, entry.first.0) {
            fill_hit!('pass2, entry.first, m_rc_bit, req_hit_rc, fwd_pos, rc_pos);
        }
        if USE_BLOOM {
            let chunks = entry.rest.chunks_exact(4);
            let rem = chunks.remainder();
            for chunk in chunks {
                let r0 = chunk[0].0;
                let r1 = chunk[1].0;
                let r2 = chunk[2].0;
                let r3 = chunk[3].0;
                let m0 = (b0 >> (r0 & 63)) & (b1 >> ((r0 >> 6) & 63));
                let m1 = (b0 >> (r1 & 63)) & (b1 >> ((r1 >> 6) & 63));
                let m2 = (b0 >> (r2 & 63)) & (b1 >> ((r2 >> 6) & 63));
                let m3 = (b0 >> (r3 & 63)) & (b1 >> ((r3 >> 6) & 63));
                if ((m0 | m1 | m2 | m3) & 1) != 0 {
                    let mut mask = ((m0 & 1)
                        | ((m1 & 1) << 1)
                        | ((m2 & 1) << 2)
                        | ((m3 & 1) << 3)) as u32;
                    while mask != 0 {
                        let lane = mask.trailing_zeros() as usize;
                        fill_hit!('pass2, chunk[lane & 3], m_rc_bit, req_hit_rc, fwd_pos, rc_pos);
                        mask &= mask - 1;
                    }
                }
            }
            for &hit in rem {
                if bloom_may_contain(b0, b1, hit.0) {
                    fill_hit!('pass2, hit, m_rc_bit, req_hit_rc, fwd_pos, rc_pos);
                }
            }
        } else {
            for &hit in entry.rest {
                fill_hit!('pass2, hit, m_rc_bit, req_hit_rc, fwd_pos, rc_pos);
            }
        }
    }
    debug_assert_eq!(remaining, 0);
}

#[cfg(test)]
#[allow(clippy::too_many_arguments)]
#[inline]
fn finish_gene_candidates(
    entries: &[PrefetchedCsgEntry<'_>],
    k: usize,
    read_len: u32,
    allow_sense: bool,
    allow_antisense: bool,
    max_gene_candidates: usize,
    scratch: &mut SeedScratch,
) {
    let total_postings = entries.iter().map(|e| 1 + e.rest.len()).sum();
    finish_gene_candidates_with_total(
        entries,
        total_postings,
        k,
        read_len,
        allow_sense,
        allow_antisense,
        max_gene_candidates,
        scratch,
    );
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn finish_gene_candidates_with_total(
    entries: &[PrefetchedCsgEntry<'_>],
    total_postings: usize,
    k: usize,
    read_len: u32,
    allow_sense: bool,
    allow_antisense: bool,
    max_gene_candidates: usize,
    scratch: &mut SeedScratch,
) {
    if entries.is_empty() || max_gene_candidates == 0 || (!allow_sense && !allow_antisense) {
        return;
    }

    let k32 = k as u32;
    let both_strands = allow_sense && allow_antisense;

    // Pass 1: count hits per (gene_id, read_is_sense) in a compact L1-resident u64 table.
    let (active_cap, shift, n) = if both_strands {
        pass1_count::<true>(
            entries,
            total_postings,
            k32,
            read_len,
            allow_sense,
            allow_antisense,
            &mut scratch.gene_table,
            &mut scratch.touched_slots,
            &mut scratch.rehash_buf,
        )
    } else {
        pass1_count::<false>(
            entries,
            total_postings,
            k32,
            read_len,
            allow_sense,
            allow_antisense,
            &mut scratch.gene_table,
            &mut scratch.touched_slots,
            &mut scratch.rehash_buf,
        )
    };
    scratch.touched_len = n;
    scratch.pass1_gene_count = n as u32;
    if n == 0 {
        return;
    }

    // Single-candidate fast path: no sort, no Pass 2 hash probing.
    if n == 1 {
        let slot = scratch.touched_slots[0] as usize;
        let entry = scratch.gene_table[slot];
        scratch.gene_table[slot] = 0;
        scratch.touched_len = 0;

        let hit_count = (entry >> 32) as u32;
        scratch.pass1_max_hits = hit_count;
        let key = entry as u32;
        let sort_key = entry ^ 0xFFFF_FFFF_0000_0000u64;
        let alen = hit_count.min(MAX_ANCHORS_PER_CAND);
        scratch.gene_candidates.push(GeneCandidate {
            sort_key,
            anchor_start: 0,
            anchor_len: alen,
        });
        if both_strands {
            pass2_fill_single_unchecked::<true>(
                entries,
                k32,
                read_len,
                allow_sense,
                allow_antisense,
                key,
                alen as usize,
                &mut scratch.anchor_pool,
            );
        } else {
            pass2_fill_single_unchecked::<false>(
                entries,
                k32,
                read_len,
                allow_sense,
                allow_antisense,
                key,
                alen as usize,
                &mut scratch.anchor_pool,
            );
        }
        return;
    }

    // Select/sort the top `max_gene_candidates` candidates and tag their slots for Pass 2.
    let (p2_cap, p2_shift, total_anchors, b0, b1, use_bloom) = if n <= max_gene_candidates {
        scratch.gene_candidates.reserve(n);
        for &slot in &scratch.touched_slots[..n] {
            let entry = scratch.gene_table[slot as usize];
            scratch.gene_candidates.push(GeneCandidate {
                sort_key: entry ^ 0xFFFF_FFFF_0000_0000u64,
                anchor_start: slot,
                anchor_len: 0,
            });
        }
        scratch.gene_candidates.sort_unstable_by_key(|c| c.sort_key);

        let mut offset = 0u32;
        for cand in &mut scratch.gene_candidates {
            let slot = cand.anchor_start as usize;
            let alen = cand.hit_count().min(MAX_ANCHORS_PER_CAND);
            let key = cand.key();
            cand.anchor_start = offset;
            cand.anchor_len = alen;
            scratch.gene_table[slot] =
                ((alen as u64) << 59) | ((offset as u64) << 32) | (key as u64);
            offset += alen;
        }
        (active_cap, shift, offset, 0u64, 0u64, false)
    } else {
        // Fused extract + clear: move all `n` sort keys into compact 8-byte `sort_buf`
        // while zeroing every touched slot in `gene_table`.
        scratch.sort_buf.clear();
        scratch.sort_buf.reserve(n);
        for &slot in &scratch.touched_slots[..n] {
            let idx = slot as usize;
            let entry = scratch.gene_table[idx];
            scratch.gene_table[idx] = 0;
            scratch.sort_buf.push(entry ^ 0xFFFF_FFFF_0000_0000u64);
        }
        scratch.touched_len = 0;

        if max_gene_candidates == 1 {
            let best = *scratch.sort_buf.iter().min().unwrap();
            let hit_count = !((best >> 32) as u32);
            scratch.pass1_max_hits = hit_count;
            let key = best as u32;
            let alen = hit_count.min(MAX_ANCHORS_PER_CAND);
            scratch.gene_candidates.push(GeneCandidate {
                sort_key: best,
                anchor_start: 0,
                anchor_len: alen,
            });
            pass2_fill_single_checked(
                entries,
                k32,
                read_len,
                key,
                alen as usize,
                &mut scratch.anchor_pool,
            );
            return;
        }

        scratch.sort_buf.select_nth_unstable(max_gene_candidates - 1);
        scratch.sort_buf.truncate(max_gene_candidates);
        scratch.sort_buf[..max_gene_candidates - 1].sort_unstable();

        // Populate a compact L1-resident Pass 2 table holding ONLY the selected candidates.
        let p2_cap = (max_gene_candidates * 4 + 1)
            .next_power_of_two()
            .max(INIT_GENE_TABLE_CAP);
        if scratch.gene_table.len() < p2_cap {
            scratch.gene_table.resize(p2_cap, 0);
        }
        if scratch.touched_slots.len() < max_gene_candidates {
            scratch.touched_slots.resize(max_gene_candidates, 0);
        }
        let p2_shift = 32 - p2_cap.trailing_zeros();
        let mut offset = 0u32;
        let mut b0 = 0u64;
        let mut b1 = 0u64;
        let use_bloom = n >= max_gene_candidates.saturating_mul(8) && max_gene_candidates <= 16;
        scratch.gene_candidates.reserve(max_gene_candidates);
        let table = &mut scratch.gene_table[..p2_cap];
        let p2_mask = table.len() - 1;
        let touched = &mut scratch.touched_slots[..max_gene_candidates];
        for (i, &sort_key) in scratch.sort_buf.iter().enumerate() {
            let hit_count = !((sort_key >> 32) as u32);
            let alen = hit_count.min(MAX_ANCHORS_PER_CAND);
            let key = sort_key as u32;
            if use_bloom {
                let gid = key >> 1;
                b0 |= 1u64 << (gid & 63);
                b1 |= 1u64 << ((gid >> 6) & 63);
            }
            scratch.gene_candidates.push(GeneCandidate {
                sort_key,
                anchor_start: offset,
                anchor_len: alen,
            });
            let mut slot = ((key.wrapping_mul(FIB_HASH_U32) >> p2_shift) as usize) & p2_mask;
            while table[slot] != 0 {
                slot = (slot + 1) & p2_mask;
            }
            table[slot] = ((alen as u64) << 59) | ((offset as u64) << 32) | (key as u64);
            touched[i] = slot as u32;
            offset += alen;
        }
        scratch.touched_len = max_gene_candidates;
        (p2_cap, p2_shift, offset, b0, b1, use_bloom)
    };

    scratch.pass1_max_hits = scratch
        .gene_candidates
        .first()
        .map_or(0, |c| c.hit_count());

    // Pass 2: fill flat prefix-summed `anchor_pool` for selected candidates only, then clear touched slots.
    match (both_strands, use_bloom) {
        (true, true) => pass2_fill_table::<true, true>(
            entries,
            k32,
            read_len,
            allow_sense,
            allow_antisense,
            p2_cap,
            p2_shift,
            total_anchors,
            b0,
            b1,
            &mut scratch.gene_table,
            &mut scratch.anchor_pool,
        ),
        (true, false) => pass2_fill_table::<true, false>(
            entries,
            k32,
            read_len,
            allow_sense,
            allow_antisense,
            p2_cap,
            p2_shift,
            total_anchors,
            0,
            0,
            &mut scratch.gene_table,
            &mut scratch.anchor_pool,
        ),
        (false, true) => pass2_fill_table::<false, true>(
            entries,
            k32,
            read_len,
            allow_sense,
            allow_antisense,
            p2_cap,
            p2_shift,
            total_anchors,
            b0,
            b1,
            &mut scratch.gene_table,
            &mut scratch.anchor_pool,
        ),
        (false, false) => pass2_fill_table::<false, false>(
            entries,
            k32,
            read_len,
            allow_sense,
            allow_antisense,
            p2_cap,
            p2_shift,
            total_anchors,
            0,
            0,
            &mut scratch.gene_table,
            &mut scratch.anchor_pool,
        ),
    }

    for &slot in &scratch.touched_slots[..scratch.touched_len] {
        scratch.gene_table[slot as usize] = 0;
    }
    scratch.touched_len = 0;
}

#[inline]
fn probe_gene_table(table: &[u64], shift: u32, key: u32) -> Option<u64> {
    let mask = table.len() - 1;
    let mut slot = ((key.wrapping_mul(FIB_HASH_U32) >> shift) as usize) & mask;
    loop {
        let te = table[slot];
        if te == 0 {
            return None;
        }
        if (te as u32) == key {
            return Some(te);
        }
        slot = (slot + 1) & mask;
    }
}

/// Fused extract + clear of Pass-1 `gene_table` into `sort_buf`, selecting the exact sorted
/// top-`max_k` `sort_key`s (`((!hit_count) << 32) | key`).
fn extract_top_k_from_table(scratch: &mut SeedScratch, max_k: usize) {
    let n = scratch.touched_len;
    scratch.sort_buf.clear();
    scratch.sort_buf.reserve(n);
    for &slot in &scratch.touched_slots[..n] {
        let idx = slot as usize;
        let entry = scratch.gene_table[idx];
        scratch.gene_table[idx] = 0;
        scratch.sort_buf.push(entry ^ 0xFFFF_FFFF_0000_0000u64);
    }
    scratch.touched_len = 0;

    if max_k == 1 {
        let best = *scratch.sort_buf.iter().min().unwrap();
        scratch.sort_buf.clear();
        scratch.sort_buf.push(best);
    } else {
        scratch.sort_buf.select_nth_unstable(max_k - 1);
        scratch.sort_buf.truncate(max_k);
        scratch.sort_buf[..max_k - 1].sort_unstable();
    }
}

/// Extract the exact `min(touched.len(), k_keep)` smallest `sort_key`s (`k_keep <= 4`) in
/// ascending order without allocating or sorting all `n` entries.
#[inline]
fn top_k_small_from_table(table: &[u64], touched: &[u32], k_keep: usize) -> ([u64; 4], usize) {
    debug_assert!(k_keep <= 4);
    let mut top = [u64::MAX; 4];
    let mut len = 0usize;
    for &slot in touched {
        let sk = table[slot as usize] ^ 0xFFFF_FFFF_0000_0000u64;
        if len < k_keep {
            let mut pos = len;
            while pos > 0 && sk < top[pos - 1] {
                top[pos] = top[pos - 1];
                pos -= 1;
            }
            top[pos] = sk;
            len += 1;
        } else if k_keep > 0 && sk < top[k_keep - 1] {
            let mut pos = k_keep - 1;
            while pos > 0 && sk < top[pos - 1] {
                top[pos] = top[pos - 1];
                pos -= 1;
            }
            top[pos] = sk;
        }
    }
    (top, len)
}

/// Populate `scratch.gene_candidates` and fill Pass-2 anchors ONLY for `selected_sort_keys`
/// (which must have distinct keys and a zeroed `scratch.gene_table`).
#[allow(clippy::too_many_arguments)]
fn fill_selected_candidates(
    entries: &[PrefetchedCsgEntry<'_>],
    k32: u32,
    read_len: u32,
    allow_sense: bool,
    allow_antisense: bool,
    n_pass1: usize,
    selected_sort_keys: &[u64],
    scratch: &mut SeedScratch,
) {
    let m = selected_sort_keys.len();
    if m == 0 {
        return;
    }
    let both_strands = allow_sense && allow_antisense;
    if m == 1 {
        let sk = selected_sort_keys[0];
        let hit_count = !((sk >> 32) as u32);
        let key = sk as u32;
        let alen = hit_count.min(MAX_ANCHORS_PER_CAND);
        scratch.gene_candidates.push(GeneCandidate {
            sort_key: sk,
            anchor_start: 0,
            anchor_len: alen,
        });
        if n_pass1 == 1 {
            if both_strands {
                pass2_fill_single_unchecked::<true>(
                    entries,
                    k32,
                    read_len,
                    allow_sense,
                    allow_antisense,
                    key,
                    alen as usize,
                    &mut scratch.anchor_pool,
                );
            } else {
                pass2_fill_single_unchecked::<false>(
                    entries,
                    k32,
                    read_len,
                    allow_sense,
                    allow_antisense,
                    key,
                    alen as usize,
                    &mut scratch.anchor_pool,
                );
            }
        } else {
            pass2_fill_single_checked(
                entries,
                k32,
                read_len,
                key,
                alen as usize,
                &mut scratch.anchor_pool,
            );
        }
        return;
    }

    let p2_cap = (m * 4 + 1).next_power_of_two().max(INIT_GENE_TABLE_CAP);
    if scratch.gene_table.len() < p2_cap {
        scratch.gene_table.resize(p2_cap, 0);
    }
    if scratch.touched_slots.len() < m {
        scratch.touched_slots.resize(m, 0);
    }
    let p2_shift = 32 - p2_cap.trailing_zeros();
    let table = &mut scratch.gene_table[..p2_cap];
    let p2_mask = table.len() - 1;
    let touched = &mut scratch.touched_slots[..m];
    let mut offset = 0u32;
    let mut b0 = 0u64;
    let mut b1 = 0u64;
    // Enable the two-register Bloom filter only when Pass 1 saw many non-selected genes
    // (`n_pass1 >= 8 * m` and `m <= 16`, where 68-91% of postings are rejected and 47-77%
    // of 4-wide chunks skip cleanly). When `n_pass1 < 8 * m`, 75-93% of postings are
    // selected so probing the L1-resident Pass-2 table directly is faster.
    let use_bloom = n_pass1 >= m.saturating_mul(8) && m <= 16;
    scratch.gene_candidates.reserve(m);
    for (i, &sk) in selected_sort_keys.iter().enumerate() {
        let hit_count = !((sk >> 32) as u32);
        let alen = hit_count.min(MAX_ANCHORS_PER_CAND);
        let key = sk as u32;
        if use_bloom {
            let gid = key >> 1;
            b0 |= 1u64 << (gid & 63);
            b1 |= 1u64 << ((gid >> 6) & 63);
        }
        scratch.gene_candidates.push(GeneCandidate {
            sort_key: sk,
            anchor_start: offset,
            anchor_len: alen,
        });
        let mut slot = ((key.wrapping_mul(FIB_HASH_U32) >> p2_shift) as usize) & p2_mask;
        while table[slot] != 0 {
            slot = (slot + 1) & p2_mask;
        }
        table[slot] = ((alen as u64) << 59) | ((offset as u64) << 32) | (key as u64);
        touched[i] = slot as u32;
        offset += alen;
    }
    scratch.touched_len = m;

    match (both_strands, use_bloom) {
        (true, true) => pass2_fill_table::<true, true>(
            entries,
            k32,
            read_len,
            allow_sense,
            allow_antisense,
            p2_cap,
            p2_shift,
            offset,
            b0,
            b1,
            &mut scratch.gene_table,
            &mut scratch.anchor_pool,
        ),
        (true, false) => pass2_fill_table::<true, false>(
            entries,
            k32,
            read_len,
            allow_sense,
            allow_antisense,
            p2_cap,
            p2_shift,
            offset,
            0,
            0,
            &mut scratch.gene_table,
            &mut scratch.anchor_pool,
        ),
        (false, true) => pass2_fill_table::<false, true>(
            entries,
            k32,
            read_len,
            allow_sense,
            allow_antisense,
            p2_cap,
            p2_shift,
            offset,
            b0,
            b1,
            &mut scratch.gene_table,
            &mut scratch.anchor_pool,
        ),
        (false, false) => pass2_fill_table::<false, false>(
            entries,
            k32,
            read_len,
            allow_sense,
            allow_antisense,
            p2_cap,
            p2_shift,
            offset,
            0,
            0,
            &mut scratch.gene_table,
            &mut scratch.anchor_pool,
        ),
    }

    for &slot in &scratch.touched_slots[..m] {
        scratch.gene_table[slot as usize] = 0;
    }
    scratch.touched_len = 0;
}

/// Paired Pass 1 + top-K intersection + selective Pass 2:
/// Runs Pass 1 hit counting for R1 and R2, intersects their exact top-`max_gene_candidates` sets
/// (plus the `<= 4` unseeded-mate rescue candidates when `top_h2 < 4` or `top_h1 < 4`), and runs
/// Pass 2 anchor construction ONLY for those candidates.
///
/// Layout written into `scratch1.gene_candidates` / `scratch2.gene_candidates`:
/// - `[0..n_matched]`: concordant `(c1, c2)` pairs in ascending `c1.sort_key` order (aligned by index).
/// - `scratch1.gene_candidates[n_matched..]`: rescue-eligible R1 candidates (Direction A).
/// - `scratch2.gene_candidates[n_matched..]`: rescue-eligible R2 candidates (Direction B).
///
/// Returns `n_matched`.
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn finish_paired_gene_candidates(
    entries1: &[PrefetchedCsgEntry<'_>],
    entries2: &[PrefetchedCsgEntry<'_>],
    k: usize,
    r1_len: u32,
    r1_allow_sense: bool,
    r1_allow_antisense: bool,
    r2_len: u32,
    r2_allow_sense: bool,
    r2_allow_antisense: bool,
    pair_is_rc: bool,
    max_gene_candidates: usize,
    scratch1: &mut SeedScratch,
    scratch2: &mut SeedScratch,
) -> usize {
    let total_postings1 = entries1.iter().map(|e| 1 + e.rest.len()).sum();
    let total_postings2 = entries2.iter().map(|e| 1 + e.rest.len()).sum();
    finish_paired_gene_candidates_with_totals(
        entries1,
        total_postings1,
        entries2,
        total_postings2,
        k,
        r1_len,
        r1_allow_sense,
        r1_allow_antisense,
        r2_len,
        r2_allow_sense,
        r2_allow_antisense,
        pair_is_rc,
        max_gene_candidates,
        scratch1,
        scratch2,
    )
}

#[allow(clippy::too_many_arguments)]
fn finish_paired_gene_candidates_with_totals(
    entries1: &[PrefetchedCsgEntry<'_>],
    total_postings1: usize,
    entries2: &[PrefetchedCsgEntry<'_>],
    total_postings2: usize,
    k: usize,
    r1_len: u32,
    r1_allow_sense: bool,
    r1_allow_antisense: bool,
    r2_len: u32,
    r2_allow_sense: bool,
    r2_allow_antisense: bool,
    pair_is_rc: bool,
    max_gene_candidates: usize,
    scratch1: &mut SeedScratch,
    scratch2: &mut SeedScratch,
) -> usize {
    if max_gene_candidates == 0 || (entries1.is_empty() && entries2.is_empty()) {
        return 0;
    }

    let k32 = k as u32;
    let r1_both = r1_allow_sense && r1_allow_antisense;
    let r2_both = r2_allow_sense && r2_allow_antisense;

    // Pass 1 for R1
    let (cap1, shift1, n1) = if !entries1.is_empty() && (r1_allow_sense || r1_allow_antisense) {
        if r1_both {
            pass1_count::<true>(
                entries1,
                total_postings1,
                k32,
                r1_len,
                r1_allow_sense,
                r1_allow_antisense,
                &mut scratch1.gene_table,
                &mut scratch1.touched_slots,
                &mut scratch1.rehash_buf,
            )
        } else {
            pass1_count::<false>(
                entries1,
                total_postings1,
                k32,
                r1_len,
                r1_allow_sense,
                r1_allow_antisense,
                &mut scratch1.gene_table,
                &mut scratch1.touched_slots,
                &mut scratch1.rehash_buf,
            )
        }
    } else {
        (0, 0, 0)
    };
    scratch1.touched_len = n1;

    // Pass 1 for R2
    let (mut cap2, mut shift2, n2) =
        if !entries2.is_empty() && (r2_allow_sense || r2_allow_antisense) {
            if r2_both {
                pass1_count::<true>(
                    entries2,
                    total_postings2,
                    k32,
                    r2_len,
                    r2_allow_sense,
                    r2_allow_antisense,
                    &mut scratch2.gene_table,
                    &mut scratch2.touched_slots,
                    &mut scratch2.rehash_buf,
                )
            } else {
                pass1_count::<false>(
                    entries2,
                    total_postings2,
                    k32,
                    r2_len,
                    r2_allow_sense,
                    r2_allow_antisense,
                    &mut scratch2.gene_table,
                    &mut scratch2.touched_slots,
                    &mut scratch2.rehash_buf,
                )
            }
        } else {
            (0, 0, 0)
        };
    scratch2.touched_len = n2;
    scratch1.pass1_gene_count = n1 as u32;
    scratch2.pass1_gene_count = n2 as u32;

    if n1 == 0 && n2 == 0 {
        return 0;
    }

    let xor_mask = pair_is_rc as u32;

    // Fast path: single Pass-1 candidate on both R1 and R2 (no hash probing, no sorting).
    if n1 == 1 && n2 == 1 {
        let s1 = scratch1.touched_slots[0] as usize;
        let e1 = scratch1.gene_table[s1];
        scratch1.gene_table[s1] = 0;
        scratch1.touched_len = 0;

        let s2 = scratch2.touched_slots[0] as usize;
        let e2 = scratch2.gene_table[s2];
        scratch2.gene_table[s2] = 0;
        scratch2.touched_len = 0;

        let h1 = (e1 >> 32) as u32;
        let h2 = (e2 >> 32) as u32;
        scratch1.pass1_max_hits = h1;
        scratch2.pass1_max_hits = h2;

        let k1 = e1 as u32;
        let k2 = e2 as u32;
        let sk1 = e1 ^ 0xFFFF_FFFF_0000_0000u64;
        let sk2 = e2 ^ 0xFFFF_FFFF_0000_0000u64;

        if (k1 ^ xor_mask) == k2 {
            fill_selected_candidates(
                entries1,
                k32,
                r1_len,
                r1_allow_sense,
                r1_allow_antisense,
                1,
                &[sk1],
                scratch1,
            );
            fill_selected_candidates(
                entries2,
                k32,
                r2_len,
                r2_allow_sense,
                r2_allow_antisense,
                1,
                &[sk2],
                scratch2,
            );
            return 1;
        }

        if h2 < 4 && h1 >= 2 {
            let c1_is_sense = (k1 & 1) == 0;
            let exp_r2_sense = if pair_is_rc { !c1_is_sense } else { c1_is_sense };
            if (exp_r2_sense && r2_allow_sense) || (!exp_r2_sense && r2_allow_antisense) {
                fill_selected_candidates(
                    entries1,
                    k32,
                    r1_len,
                    r1_allow_sense,
                    r1_allow_antisense,
                    1,
                    &[sk1],
                    scratch1,
                );
            }
        }
        if h1 < 4 && h2 >= 2 {
            let c2_is_sense = (k2 & 1) == 0;
            let exp_r1_sense = if pair_is_rc { !c2_is_sense } else { c2_is_sense };
            if (exp_r1_sense && r1_allow_sense) || (!exp_r1_sense && r1_allow_antisense) {
                fill_selected_candidates(
                    entries2,
                    k32,
                    r2_len,
                    r2_allow_sense,
                    r2_allow_antisense,
                    1,
                    &[sk2],
                    scratch2,
                );
            }
        }
        return 0;
    }

    // Trim either mate to its exact top-`max_gene_candidates` if Pass 1 exceeded the cap.
    let r1_trimmed = n1 > max_gene_candidates;
    if r1_trimmed {
        extract_top_k_from_table(scratch1, max_gene_candidates);
    }
    let r2_trimmed = n2 > max_gene_candidates;
    if r2_trimmed {
        extract_top_k_from_table(scratch2, max_gene_candidates);
        if n1 > 0 {
            let new_cap = (max_gene_candidates * 2 + 1)
                .next_power_of_two()
                .max(INIT_GENE_TABLE_CAP);
            if scratch2.gene_table.len() < new_cap {
                scratch2.gene_table.resize(new_cap, 0);
            }
            let n_sb = scratch2.sort_buf.len();
            if scratch2.touched_slots.len() < n_sb {
                scratch2.touched_slots.resize(n_sb, 0);
            }
            let new_shift = 32 - new_cap.trailing_zeros();
            let table2 = &mut scratch2.gene_table[..new_cap];
            let mask2 = table2.len() - 1;
            let touched2 = &mut scratch2.touched_slots[..n_sb];
            for (i, &sk2) in scratch2.sort_buf.iter().enumerate() {
                let entry2 = sk2 ^ 0xFFFF_FFFF_0000_0000u64;
                let k2 = entry2 as u32;
                let mut slot = ((k2.wrapping_mul(FIB_HASH_U32) >> new_shift) as usize) & mask2;
                while table2[slot] != 0 {
                    slot = (slot + 1) & mask2;
                }
                table2[slot] = entry2;
                touched2[i] = slot as u32;
            }
            scratch2.touched_len = n_sb;
            cap2 = new_cap;
            shift2 = new_shift;
        }
    }

    // Intersect exact top-K sets of R1 and R2 and determine `top_h1`, `top_h2`.
    let mut matched: SmallVec<[(u64, u64); 8]> = SmallVec::new();
    let top_h1: u32;
    let top_h2: u32;

    if n1 == 0 {
        top_h1 = 0;
        top_h2 = if r2_trimmed {
            !((scratch2.sort_buf[0] >> 32) as u32)
        } else {
            let mut mx = 0u32;
            for &s2 in &scratch2.touched_slots[..scratch2.touched_len] {
                let h = (scratch2.gene_table[s2 as usize] >> 32) as u32;
                if h > mx {
                    mx = h;
                }
            }
            mx
        };
    } else if n2 == 0 {
        top_h2 = 0;
        top_h1 = if r1_trimmed {
            !((scratch1.sort_buf[0] >> 32) as u32)
        } else {
            let mut mx = 0u32;
            for &s1 in &scratch1.touched_slots[..scratch1.touched_len] {
                let h = (scratch1.gene_table[s1 as usize] >> 32) as u32;
                if h > mx {
                    mx = h;
                }
            }
            mx
        };
    } else if r1_trimmed {
        top_h1 = !((scratch1.sort_buf[0] >> 32) as u32);
        let table2 = &scratch2.gene_table[..cap2];
        for &sk1 in &scratch1.sort_buf {
            let exp_k2 = (sk1 as u32) ^ xor_mask;
            if let Some(e2) = probe_gene_table(table2, shift2, exp_k2) {
                matched.push((sk1, e2 ^ 0xFFFF_FFFF_0000_0000u64));
            }
        }
        top_h2 = if r2_trimmed {
            !((scratch2.sort_buf[0] >> 32) as u32)
        } else {
            let mut mx = 0u32;
            if top_h1 >= 4 {
                for &s2 in &scratch2.touched_slots[..scratch2.touched_len] {
                    let idx = s2 as usize;
                    let h = (scratch2.gene_table[idx] >> 32) as u32;
                    scratch2.gene_table[idx] = 0;
                    if h > mx {
                        mx = h;
                    }
                }
                scratch2.touched_len = 0;
            } else {
                for &s2 in &scratch2.touched_slots[..scratch2.touched_len] {
                    let h = (scratch2.gene_table[s2 as usize] >> 32) as u32;
                    if h > mx {
                        mx = h;
                    }
                }
            }
            mx
        };
    } else if !r2_trimmed && n2 < n1 {
        let table1 = &scratch1.gene_table[..cap1];
        let table2 = &scratch2.gene_table[..cap2];
        let mut mx2 = 0u32;
        for &s2 in &scratch2.touched_slots[..scratch2.touched_len] {
            let e2 = table2[s2 as usize];
            let h2 = (e2 >> 32) as u32;
            if h2 > mx2 {
                mx2 = h2;
            }
            let exp_k1 = (e2 as u32) ^ xor_mask;
            if let Some(e1) = probe_gene_table(table1, shift1, exp_k1) {
                matched.push((
                    e1 ^ 0xFFFF_FFFF_0000_0000u64,
                    e2 ^ 0xFFFF_FFFF_0000_0000u64,
                ));
            }
        }
        if matched.len() > 1 {
            matched.sort_unstable_by_key(|&(sk1, _)| sk1);
        }
        top_h2 = mx2;
        let mut mx1 = 0u32;
        if top_h2 >= 4 {
            for &s1 in &scratch1.touched_slots[..scratch1.touched_len] {
                let idx = s1 as usize;
                let h = (scratch1.gene_table[idx] >> 32) as u32;
                scratch1.gene_table[idx] = 0;
                if h > mx1 {
                    mx1 = h;
                }
            }
            scratch1.touched_len = 0;
        } else {
            for &s1 in &scratch1.touched_slots[..scratch1.touched_len] {
                let h = (scratch1.gene_table[s1 as usize] >> 32) as u32;
                if h > mx1 {
                    mx1 = h;
                }
            }
        }
        top_h1 = mx1;
    } else {
        let table1 = &scratch1.gene_table[..cap1];
        let table2 = &scratch2.gene_table[..cap2];
        let mut mx1 = 0u32;
        for &s1 in &scratch1.touched_slots[..scratch1.touched_len] {
            let e1 = table1[s1 as usize];
            let h1 = (e1 >> 32) as u32;
            if h1 > mx1 {
                mx1 = h1;
            }
            let exp_k2 = (e1 as u32) ^ xor_mask;
            if let Some(e2) = probe_gene_table(table2, shift2, exp_k2) {
                matched.push((
                    e1 ^ 0xFFFF_FFFF_0000_0000u64,
                    e2 ^ 0xFFFF_FFFF_0000_0000u64,
                ));
            }
        }
        if matched.len() > 1 {
            matched.sort_unstable_by_key(|&(sk1, _)| sk1);
        }
        top_h1 = mx1;
        top_h2 = if r2_trimmed {
            !((scratch2.sort_buf[0] >> 32) as u32)
        } else {
            let mut mx = 0u32;
            if top_h1 >= 4 {
                for &s2 in &scratch2.touched_slots[..scratch2.touched_len] {
                    let idx = s2 as usize;
                    let h = (scratch2.gene_table[idx] >> 32) as u32;
                    scratch2.gene_table[idx] = 0;
                    if h > mx {
                        mx = h;
                    }
                }
                scratch2.touched_len = 0;
            } else {
                for &s2 in &scratch2.touched_slots[..scratch2.touched_len] {
                    let h = (scratch2.gene_table[s2 as usize] >> 32) as u32;
                    if h > mx {
                        mx = h;
                    }
                }
            }
            mx
        };
    }

    scratch1.pass1_max_hits = top_h1;
    scratch2.pass1_max_hits = top_h2;

    let n_matched = matched.len();

    // Common case (`top_h1 >= 4 && top_h2 >= 4`): unseeded-mate rescue cannot run for either mate.
    if top_h1 >= 4 && top_h2 >= 4 {
        for &slot in &scratch1.touched_slots[..scratch1.touched_len] {
            scratch1.gene_table[slot as usize] = 0;
        }
        scratch1.touched_len = 0;
        for &slot in &scratch2.touched_slots[..scratch2.touched_len] {
            scratch2.gene_table[slot as usize] = 0;
        }
        scratch2.touched_len = 0;

        if n_matched == 0 {
            return 0;
        }
        if n_matched == 1 {
            let (sk1, sk2) = matched[0];
            fill_selected_candidates(
                entries1,
                k32,
                r1_len,
                r1_allow_sense,
                r1_allow_antisense,
                n1,
                &[sk1],
                scratch1,
            );
            fill_selected_candidates(
                entries2,
                k32,
                r2_len,
                r2_allow_sense,
                r2_allow_antisense,
                n2,
                &[sk2],
                scratch2,
            );
            return 1;
        }
        let mut r1_keys: SmallVec<[u64; 8]> = SmallVec::with_capacity(n_matched);
        let mut r2_keys: SmallVec<[u64; 8]> = SmallVec::with_capacity(n_matched);
        for &(sk1, sk2) in &matched {
            r1_keys.push(sk1);
            r2_keys.push(sk2);
        }
        fill_selected_candidates(
            entries1,
            k32,
            r1_len,
            r1_allow_sense,
            r1_allow_antisense,
            n1,
            &r1_keys,
            scratch1,
        );
        fill_selected_candidates(
            entries2,
            k32,
            r2_len,
            r2_allow_sense,
            r2_allow_antisense,
            n2,
            &r2_keys,
            scratch2,
        );
        return n_matched;
    }

    let max_rescue = max_gene_candidates.min(4);

    // Build exact R1 and R2 selected candidate lists (matched pairs first, then rescue-eligible).
    let mut r1_selected: SmallVec<[u64; 8]> = SmallVec::with_capacity(n_matched);
    for &(sk1, _) in &matched {
        r1_selected.push(sk1);
    }
    if top_h2 < 4 && top_h1 >= 2 && n1 > 0 {
        let top_arr: [u64; 4];
        let top_slice: &[u64] = if r1_trimmed {
            &scratch1.sort_buf[..scratch1.sort_buf.len().min(max_rescue)]
        } else {
            let (arr, len) = top_k_small_from_table(
                &scratch1.gene_table,
                &scratch1.touched_slots[..scratch1.touched_len],
                max_rescue,
            );
            top_arr = arr;
            &top_arr[..len]
        };
        for &sk1 in top_slice {
            let h1 = !((sk1 >> 32) as u32);
            if h1 < 2 || h1 * 2 < top_h1 {
                break;
            }
            let c1_is_sense = (sk1 & 1) == 0;
            let exp_r2_sense = if pair_is_rc { !c1_is_sense } else { c1_is_sense };
            if (exp_r2_sense && !r2_allow_sense) || (!exp_r2_sense && !r2_allow_antisense) {
                continue;
            }
            if matched.iter().any(|&(m_sk1, _)| m_sk1 == sk1) {
                continue;
            }
            r1_selected.push(sk1);
        }
    }

    let mut r2_selected: SmallVec<[u64; 8]> = SmallVec::with_capacity(n_matched);
    for &(_, sk2) in &matched {
        r2_selected.push(sk2);
    }
    if top_h1 < 4 && top_h2 >= 2 && n2 > 0 {
        let top_arr: [u64; 4];
        let top_slice: &[u64] = if r2_trimmed {
            &scratch2.sort_buf[..scratch2.sort_buf.len().min(max_rescue)]
        } else {
            let (arr, len) = top_k_small_from_table(
                &scratch2.gene_table,
                &scratch2.touched_slots[..scratch2.touched_len],
                max_rescue,
            );
            top_arr = arr;
            &top_arr[..len]
        };
        for &sk2 in top_slice {
            let h2 = !((sk2 >> 32) as u32);
            if h2 < 2 || h2 * 2 < top_h2 {
                break;
            }
            let c2_is_sense = (sk2 & 1) == 0;
            let exp_r1_sense = if pair_is_rc { !c2_is_sense } else { c2_is_sense };
            if (exp_r1_sense && !r1_allow_sense) || (!exp_r1_sense && !r1_allow_antisense) {
                continue;
            }
            if matched.iter().any(|&(_, m_sk2)| m_sk2 == sk2) {
                continue;
            }
            r2_selected.push(sk2);
        }
    }

    // Clear both Pass-1 tables before Pass 2.
    for &slot in &scratch1.touched_slots[..scratch1.touched_len] {
        scratch1.gene_table[slot as usize] = 0;
    }
    scratch1.touched_len = 0;
    for &slot in &scratch2.touched_slots[..scratch2.touched_len] {
        scratch2.gene_table[slot as usize] = 0;
    }
    scratch2.touched_len = 0;

    // Pass 2 ONLY for the intersecting + rescue-eligible candidates.
    fill_selected_candidates(
        entries1,
        k32,
        r1_len,
        r1_allow_sense,
        r1_allow_antisense,
        n1,
        &r1_selected,
        scratch1,
    );
    fill_selected_candidates(
        entries2,
        k32,
        r2_len,
        r2_allow_sense,
        r2_allow_antisense,
        n2,
        &r2_selected,
        scratch2,
    );

    debug_assert_eq!(scratch1.touched_len, 0);
    debug_assert_eq!(scratch2.touched_len, 0);
    n_matched
}

/// Chunked lookup + repetitive-minimizer screening + Pass-4 prefetch for a single mate's `mins`.
/// Returns `(entries, total_postings)`.
fn collect_screened_entries_single<'a>(
    table: &MinimizerTable<'a>,
    allow_sense: bool,
    allow_antisense: bool,
    scratch: &mut SeedScratch,
) -> (SmallVec<[PrefetchedCsgEntry<'a>; 64]>, usize) {
    let mut entries: SmallVec<[PrefetchedCsgEntry<'a>; 64]> = SmallVec::new();
    let total_mins = scratch.mins.len();
    if total_mins == 0 {
        return (entries, 0);
    }
    let mut multi_entries: SmallVec<[(u32, u32); 64]> = SmallVec::new();
    let mut n_very_low_csg = 0usize;
    let mut n_low_occ_csg = 0usize;
    let mut raw_slots = [0u64; LOOKUP_BATCH];
    let mut hit_orig = [0u8; LOOKUP_BATCH];

    let mut chunk_start = 0usize;
    while chunk_start < total_mins {
        let n = (total_mins - chunk_start).min(LOOKUP_BATCH);
        let (n_hits, _) = lookup_minimizer_batch(
            table,
            &scratch.mins[chunk_start..chunk_start + n],
            &[],
            &mut raw_slots,
            &mut hit_orig,
        );
        if n_hits != 0 {
            screen_batch_slots(
                table.postings,
                chunk_start,
                &raw_slots[..n_hits],
                &hit_orig[..n_hits],
                allow_sense,
                allow_antisense,
                scratch,
                &mut entries,
                &mut multi_entries,
                &mut n_very_low_csg,
                &mut n_low_occ_csg,
            );
        }
        chunk_start += n;
    }

    if entries.is_empty() {
        return (entries, 0);
    }

    let max_csg_occ = compute_max_csg_occ(n_very_low_csg, n_low_occ_csg);
    let max_occ_u32 = max_csg_occ.min(u32::MAX as usize) as u32;
    let mut surv_idx: SmallVec<[u32; 64]> = SmallVec::new();
    let mut any_filtered = false;
    let mut total_postings = entries.len() - multi_entries.len();
    for &(eidx, compat) in &multi_entries {
        if compat <= max_occ_u32 {
            surv_idx.push(eidx);
            total_postings += entries[eidx as usize].rest.len();
        } else {
            entries[eidx as usize].rest = &[];
            any_filtered = true;
        }
    }

    // Pass 4: zero-branch prefetch burst loading `csg[0]` for all surviving multi-hit slices.
    let es = entries.as_mut_slice();
    for &idx_u32 in &surv_idx {
        let e = &mut es[idx_u32 as usize];
        let csg = e.rest;
        e.first = csg[0];
        e.rest = &csg[1..];
    }
    if any_filtered {
        entries.retain(|e| e.first.0 != SKIP_HIT.0);
    }
    (entries, total_postings)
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
    if scratch.mins.is_empty() {
        scratch.decoy_mins_fresh = true;
        return;
    }
    let k = idx.header().minimizer_k as usize;
    let table = idx.minimizer_table();
    let (entries, total_postings) =
        collect_screened_entries_single(&table, allow_sense, allow_antisense, scratch);
    scratch.decoy_mins_fresh = true;
    if entries.is_empty() {
        return;
    }

    finish_gene_candidates_with_total(
        &entries,
        total_postings,
        k,
        read_len,
        allow_sense,
        allow_antisense,
        max_gene_candidates,
        scratch,
    );
}

/// Paired-end seeding with pre-Pass-2 intersection: overlaps minimizer lookups across R1 and R2,
/// runs Pass 1 counting and exact top-K intersection (plus `<= 4` rescue-eligible candidates when
/// the partner has `top_hits < 4`), and runs Pass 2 anchor filling ONLY for needed candidates.
///
/// Returns `n_matched`: indices `0..n_matched` in `scratch1.gene_candidates` and
/// `scratch2.gene_candidates` are aligned concordant pairs in ascending `c1.sort_key` order;
/// indices `n_matched..` hold pre-filtered rescue-eligible candidates for each mate.
#[allow(clippy::too_many_arguments)]
pub(crate) fn collect_paired_seeds_from_mins(
    idx: &MmapIndex,
    r1_len: u32,
    r1_allow_sense: bool,
    r1_allow_antisense: bool,
    r2_len: u32,
    r2_allow_sense: bool,
    r2_allow_antisense: bool,
    pair_is_rc: bool,
    max_gene_candidates: usize,
    scratch1: &mut SeedScratch,
    scratch2: &mut SeedScratch,
) -> usize {
    scratch1.clear_gene_state();
    scratch2.clear_gene_state();
    let n1 = scratch1.mins.len();
    let n2 = scratch2.mins.len();
    if n1 == 0 && n2 == 0 {
        scratch1.decoy_mins_fresh = true;
        scratch2.decoy_mins_fresh = true;
        return 0;
    }
    let k = idx.header().minimizer_k as usize;
    let table = idx.minimizer_table();

    if n1 == 0 || n2 == 0 || n1 + n2 > LOOKUP_BATCH {
        let (entries1, total_postings1) = if n1 > 0 {
            collect_screened_entries_single(&table, r1_allow_sense, r1_allow_antisense, scratch1)
        } else {
            (SmallVec::new(), 0)
        };
        let (entries2, total_postings2) = if n2 > 0 {
            collect_screened_entries_single(&table, r2_allow_sense, r2_allow_antisense, scratch2)
        } else {
            (SmallVec::new(), 0)
        };
        scratch1.decoy_mins_fresh = true;
        scratch2.decoy_mins_fresh = true;
        return finish_paired_gene_candidates_with_totals(
            &entries1,
            total_postings1,
            &entries2,
            total_postings2,
            k,
            r1_len,
            r1_allow_sense,
            r1_allow_antisense,
            r2_len,
            r2_allow_sense,
            r2_allow_antisense,
            pair_is_rc,
            max_gene_candidates,
            scratch1,
            scratch2,
        );
    }

    let mut raw_slots = [0u64; LOOKUP_BATCH];
    let mut hit_orig = [0u8; LOOKUP_BATCH];
    let (n_hits1, n_hits_total) = lookup_minimizer_batch(
        &table,
        &scratch1.mins,
        &scratch2.mins,
        &mut raw_slots,
        &mut hit_orig,
    );
    if n_hits_total == 0 {
        scratch1.decoy_mins_fresh = true;
        scratch2.decoy_mins_fresh = true;
        return 0;
    }

    let mut entries: SmallVec<[PrefetchedCsgEntry<'_>; 64]> = SmallVec::new();
    let mut multi_entries: SmallVec<[(u32, u32); 64]> = SmallVec::new();

    let mut n_very_low1 = 0usize;
    let mut n_low1 = 0usize;
    if n_hits1 > 0 {
        screen_batch_slots(
            table.postings,
            0,
            &raw_slots[..n_hits1],
            &hit_orig[..n_hits1],
            r1_allow_sense,
            r1_allow_antisense,
            scratch1,
            &mut entries,
            &mut multi_entries,
            &mut n_very_low1,
            &mut n_low1,
        );
    }
    let mut e1_end = entries.len();
    let m1_end = multi_entries.len();

    let mut n_very_low2 = 0usize;
    let mut n_low2 = 0usize;
    if n_hits_total > n_hits1 {
        screen_batch_slots(
            table.postings,
            0,
            &raw_slots[n_hits1..n_hits_total],
            &hit_orig[n_hits1..n_hits_total],
            r2_allow_sense,
            r2_allow_antisense,
            scratch2,
            &mut entries,
            &mut multi_entries,
            &mut n_very_low2,
            &mut n_low2,
        );
    }
    scratch1.decoy_mins_fresh = true;
    scratch2.decoy_mins_fresh = true;
    if entries.is_empty() {
        return 0;
    }

    let max1_u32 = compute_max_csg_occ(n_very_low1, n_low1).min(u32::MAX as usize) as u32;
    let max2_u32 = compute_max_csg_occ(n_very_low2, n_low2).min(u32::MAX as usize) as u32;
    let mut surv_idx = [0u8; LOOKUP_BATCH];
    let mut n_surv = 0usize;
    let mut any_filtered = false;
    let mut total_postings1 = e1_end - m1_end;
    let mut total_postings2 = (entries.len() - e1_end) - (multi_entries.len() - m1_end);

    for &(eidx, compat) in &multi_entries[..m1_end] {
        if compat <= max1_u32 {
            surv_idx[n_surv] = eidx as u8;
            n_surv += 1;
            total_postings1 += entries[eidx as usize].rest.len();
        } else {
            entries[eidx as usize].rest = &[];
            any_filtered = true;
        }
    }
    for &(eidx, compat) in &multi_entries[m1_end..] {
        if compat <= max2_u32 {
            surv_idx[n_surv] = eidx as u8;
            n_surv += 1;
            total_postings2 += entries[eidx as usize].rest.len();
        } else {
            entries[eidx as usize].rest = &[];
            any_filtered = true;
        }
    }

    let es = entries.as_mut_slice();
    for &idx_u8 in &surv_idx[..n_surv] {
        let e = &mut es[idx_u8 as usize];
        let csg = e.rest;
        e.first = csg[0];
        e.rest = &csg[1..];
    }

    if any_filtered {
        let mut wp = 0usize;
        for rp in 0..e1_end {
            let e = entries[rp];
            if e.first.0 != SKIP_HIT.0 {
                entries[wp] = e;
                wp += 1;
            }
        }
        let new_e1_end = wp;
        let tot = entries.len();
        for rp in e1_end..tot {
            let e = entries[rp];
            if e.first.0 != SKIP_HIT.0 {
                entries[wp] = e;
                wp += 1;
            }
        }
        entries.truncate(wp);
        e1_end = new_e1_end;
    }

    finish_paired_gene_candidates_with_totals(
        &entries[..e1_end],
        total_postings1,
        &entries[e1_end..],
        total_postings2,
        k,
        r1_len,
        r1_allow_sense,
        r1_allow_antisense,
        r2_len,
        r2_allow_sense,
        r2_allow_antisense,
        pair_is_rc,
        max_gene_candidates,
        scratch1,
        scratch2,
    )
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
    let mut hit_orig = [0u8; LOOKUP_BATCH];
    let (n_hits1, n_hits_total) = lookup_minimizer_batch(
        &table,
        &scratch1.mins,
        &scratch2.mins,
        &mut raw_slots,
        &mut hit_orig,
    );
    if n_hits_total == 0 {
        scratch1.decoy_mins_fresh = true;
        scratch2.decoy_mins_fresh = true;
        return;
    }

    let mut entries: SmallVec<[PrefetchedCsgEntry<'_>; 64]> = SmallVec::new();
    let mut multi_entries: SmallVec<[(u32, u32); 64]> = SmallVec::new();

    let mut n_very_low1 = 0usize;
    let mut n_low1 = 0usize;
    if n_hits1 > 0 {
        screen_batch_slots(
            table.postings,
            0,
            &raw_slots[..n_hits1],
            &hit_orig[..n_hits1],
            r1_allow_sense,
            r1_allow_antisense,
            scratch1,
            &mut entries,
            &mut multi_entries,
            &mut n_very_low1,
            &mut n_low1,
        );
    }
    let mut e1_end = entries.len();
    let m1_end = multi_entries.len();

    let mut n_very_low2 = 0usize;
    let mut n_low2 = 0usize;
    if n_hits_total > n_hits1 {
        screen_batch_slots(
            table.postings,
            0,
            &raw_slots[n_hits1..n_hits_total],
            &hit_orig[n_hits1..n_hits_total],
            r2_allow_sense,
            r2_allow_antisense,
            scratch2,
            &mut entries,
            &mut multi_entries,
            &mut n_very_low2,
            &mut n_low2,
        );
    }
    scratch1.decoy_mins_fresh = true;
    scratch2.decoy_mins_fresh = true;
    if entries.is_empty() {
        return;
    }

    // Filter surviving multi-hit indices for R1 and R2 in L1 before Pass 4 DRAM prefetch burst.
    let max1_u32 = compute_max_csg_occ(n_very_low1, n_low1).min(u32::MAX as usize) as u32;
    let max2_u32 = compute_max_csg_occ(n_very_low2, n_low2).min(u32::MAX as usize) as u32;
    let mut surv_idx = [0u8; LOOKUP_BATCH];
    let mut n_surv = 0usize;
    let mut any_filtered = false;
    let mut total_postings1 = e1_end - m1_end;
    let mut total_postings2 = (entries.len() - e1_end) - (multi_entries.len() - m1_end);

    for &(eidx, compat) in &multi_entries[..m1_end] {
        if compat <= max1_u32 {
            surv_idx[n_surv] = eidx as u8;
            n_surv += 1;
            total_postings1 += entries[eidx as usize].rest.len();
        } else {
            entries[eidx as usize].rest = &[];
            any_filtered = true;
        }
    }
    for &(eidx, compat) in &multi_entries[m1_end..] {
        if compat <= max2_u32 {
            surv_idx[n_surv] = eidx as u8;
            n_surv += 1;
            total_postings2 += entries[eidx as usize].rest.len();
        } else {
            entries[eidx as usize].rest = &[];
            any_filtered = true;
        }
    }

    // Pass 4: zero-branch MLP burst loading `csg[0]` across all surviving multi-hit
    // `min_postings` slices for R1 and R2 together before either mate accumulates candidates.
    let es = entries.as_mut_slice();
    for &idx_u8 in &surv_idx[..n_surv] {
        let e = &mut es[idx_u8 as usize];
        let csg = e.rest;
        e.first = csg[0];
        e.rest = &csg[1..];
    }

    if any_filtered {
        let mut wp = 0usize;
        for rp in 0..e1_end {
            let e = entries[rp];
            if e.first.0 != SKIP_HIT.0 {
                entries[wp] = e;
                wp += 1;
            }
        }
        let new_e1_end = wp;
        let tot = entries.len();
        for rp in e1_end..tot {
            let e = entries[rp];
            if e.first.0 != SKIP_HIT.0 {
                entries[wp] = e;
                wp += 1;
            }
        }
        entries.truncate(wp);
        e1_end = new_e1_end;
    }

    if e1_end > 0 {
        finish_gene_candidates_with_total(
            &entries[..e1_end],
            total_postings1,
            k,
            r1_len,
            r1_allow_sense,
            r1_allow_antisense,
            max_gene_candidates,
            scratch1,
        );
    }
    if entries.len() > e1_end {
        finish_gene_candidates_with_total(
            &entries[e1_end..],
            total_postings2,
            k,
            r2_len,
            r2_allow_sense,
            r2_allow_antisense,
            max_gene_candidates,
            scratch2,
        );
    }
}

#[inline]
const fn pack_decoy_key(decoy_id: u32, read_is_fwd: bool, diag_bucket: i32) -> u64 {
    (1u64 << 63)
        | ((decoy_id & 0xFF_FFFF) as u64)
        | ((read_is_fwd as u64) << 24)
        | (((diag_bucket as u32 & 0x0FFF_FFFF) as u64) << 25)
}

#[inline]
const fn decoy_hash_slot(key: u64, shift: u32) -> usize {
    ((key ^ (key >> 25)).wrapping_mul(FIB_HASH_U64) >> shift) as usize
}

#[inline]
const fn decoy_primary_key(hit_count: u32, decoy_id: u32, read_is_fwd: bool) -> u64 {
    (((!hit_count) as u64) << 25) | ((decoy_id as u64) << 1) | ((!read_is_fwd) as u64)
}

#[inline]
fn cmp_decoy_candidate(a: &DecoyCandidate, b: &DecoyCandidate) -> std::cmp::Ordering {
    decoy_primary_key(a.hit_count, a.decoy_id, a.read_is_fwd_on_decoy)
        .cmp(&decoy_primary_key(
            b.hit_count,
            b.decoy_id,
            b.read_is_fwd_on_decoy,
        ))
        .then_with(|| a.decoy_offset.cmp(&b.decoy_offset))
        .then_with(|| a.oriented_read_pos.cmp(&b.oriented_read_pos))
}

#[cold]
#[inline(never)]
fn grow_active_decoy_table(
    decoy_table: &mut Vec<DecoyTableSlot>,
    touched_slots: &mut [u32],
    rehash_buf: &mut Vec<DecoyTableSlot>,
    active_cap: usize,
) -> (usize, u32) {
    let new_cap = (active_cap * 2).max(INIT_DECOY_TABLE_CAP);
    if decoy_table.len() < new_cap {
        decoy_table.resize(new_cap, DecoyTableSlot::default());
    }
    rehash_buf.clear();
    rehash_buf.reserve(touched_slots.len());
    for &s in touched_slots.iter() {
        let idx = s as usize;
        rehash_buf.push(decoy_table[idx]);
        decoy_table[idx].key = 0;
    }
    let table = &mut decoy_table[..new_cap];
    let new_mask = new_cap - 1;
    let new_shift = 64 - new_cap.trailing_zeros();
    for (dst, &entry) in touched_slots.iter_mut().zip(rehash_buf.iter()) {
        let mut slot = decoy_hash_slot(entry.key, new_shift);
        while table[slot].key != 0 {
            slot = (slot + 1) & new_mask;
        }
        table[slot] = entry;
        *dst = slot as u32;
    }
    (new_cap, new_shift)
}

const ZERO_DECOY_CAND: DecoyCandidate = DecoyCandidate {
    decoy_id: 0,
    read_is_fwd_on_decoy: false,
    decoy_offset: 0,
    oriented_read_pos: 0,
    hit_count: 0,
};

/// Cluster and select top-`max_decoy_candidates` from matched `(minimizer, raw_decoy_slot)` entries.
#[allow(clippy::too_many_arguments)]
fn finish_decoy_candidates(
    dpostings: &[PackedSeedHit],
    k: u32,
    read_len: u32,
    max_decoy_candidates: usize,
    matched: &[(ReadMinimizer, u64)],
    first_hits: &[PackedSeedHit; 32],
    total_hits: usize,
    scratch: &mut SeedScratch,
) {
    if total_hits == 0 {
        return;
    }

    let mut active_cap = total_hits
        .saturating_mul(2)
        .next_power_of_two()
        .clamp(INIT_DECOY_TABLE_CAP, 4096);
    if scratch.decoy_table.len() < active_cap {
        scratch
            .decoy_table
            .resize(active_cap, DecoyTableSlot::default());
    }
    if scratch.decoy_pool.len() < total_hits {
        scratch.decoy_pool.resize(total_hits, ZERO_DECOY_CAND);
    }
    if scratch.decoy_touched.len() < total_hits {
        scratch.decoy_touched.resize(total_hits, 0);
    }

    let mut shift = 64 - active_cap.trailing_zeros();
    let mut table = &mut scratch.decoy_table[..active_cap];
    let mut mask = active_cap - 1;
    let pool = &mut scratch.decoy_pool[..total_hits];
    let touched = &mut scratch.decoy_touched[..total_hits];
    let mut n_cands = 0usize;

    macro_rules! insert_decoy_hit {
        ($dhit:expr, $m_is_rc:expr, $fwd_pos:expr, $rc_pos:expr) => {{
            let (decoy_id, decoy_offset, hit_rc) = $dhit.unpack_decoy();
            let read_is_fwd = $m_is_rc == hit_rc;
            let oriented_read_pos = if read_is_fwd { $fwd_pos } else { $rc_pos };
            let diag_bucket = ((decoy_offset as i32) - (oriented_read_pos as i32)) >> 4;
            let key = pack_decoy_key(decoy_id, read_is_fwd, diag_bucket);

            let mut slot = decoy_hash_slot(key, shift);
            loop {
                let te = &mut table[slot];
                if te.key == 0 {
                    let cidx = n_cands;
                    te.key = key;
                    te.cidx = cidx as u32;
                    te.hit_count = 1;
                    pool[cidx] = DecoyCandidate {
                        decoy_id,
                        read_is_fwd_on_decoy: read_is_fwd,
                        decoy_offset,
                        oriented_read_pos,
                        hit_count: 1,
                    };
                    touched[cidx] = slot as u32;
                    n_cands = cidx + 1;
                    if n_cands * 2 >= active_cap {
                        let (new_cap, new_shift) = grow_active_decoy_table(
                            &mut scratch.decoy_table,
                            &mut touched[..n_cands],
                            &mut scratch.decoy_rehash,
                            active_cap,
                        );
                        active_cap = new_cap;
                        shift = new_shift;
                        table = &mut scratch.decoy_table[..active_cap];
                        mask = active_cap - 1;
                    }
                    break;
                }
                if te.key == key {
                    te.hit_count += 1;
                    break;
                }
                slot = (slot + 1) & mask;
            }
        }};
    }

    for (i, &(m, slot)) in matched.iter().enumerate() {
        let fwd_pos = m.pos;
        let rc_pos = read_len - (fwd_pos + k);
        let m_is_rc = m.is_rc;
        if (slot >> 63) == 0 {
            let dhit = if i < 32 {
                first_hits[i]
            } else {
                PackedSeedHit(slot)
            };
            insert_decoy_hit!(dhit, m_is_rc, fwd_pos, rc_pos);
        } else {
            let (d_off, d_len, _) = unpack_decoy_multi_slot(slot);
            if i < 32 {
                insert_decoy_hit!(first_hits[i], m_is_rc, fwd_pos, rc_pos);
                for &dhit in &dpostings[d_off + 1..d_off + d_len] {
                    insert_decoy_hit!(dhit, m_is_rc, fwd_pos, rc_pos);
                }
            } else {
                for &dhit in &dpostings[d_off..d_off + d_len] {
                    insert_decoy_hit!(dhit, m_is_rc, fwd_pos, rc_pos);
                }
            }
        }
    }

    let touched_active = &touched[..n_cands];
    if n_cands <= max_decoy_candidates {
        scratch.decoy_candidates.reserve(n_cands);
        for &s in touched_active {
            let slot = &mut table[s as usize];
            let mut dc = pool[slot.cidx as usize];
            dc.hit_count = slot.hit_count;
            slot.key = 0;
            scratch.decoy_candidates.push(dc);
        }
        if n_cands > 1 {
            scratch.decoy_candidates.sort_unstable_by(cmp_decoy_candidate);
        }
        return;
    }

    const MAX_INLINE_TOP: usize = 16;
    if max_decoy_candidates <= MAX_INLINE_TOP {
        let k_keep = max_decoy_candidates;
        // (primary_key, decoy_offset, oriented_read_pos, hit_count, cidx)
        let mut top = [(u64::MAX, u32::MAX, u32::MAX, 0u32, 0u32); MAX_INLINE_TOP];
        let mut top_len = 0usize;
        let mut worst_idx = 0usize;
        let mut worst_primary = 0u64;
        let mut worst_off = 0u32;
        let mut worst_rpos = 0u32;

        for &s in touched_active {
            let slot = &mut table[s as usize];
            let key = slot.key;
            let hc = slot.hit_count;
            let cidx = slot.cidx;
            slot.key = 0;

            let primary = (((!hc) as u64) << 25)
                | ((key & 0xFF_FFFF) << 1)
                | (((key >> 24) & 1) ^ 1);

            if top_len < k_keep {
                let dc = &pool[cidx as usize];
                let off = dc.decoy_offset;
                let rpos = dc.oriented_read_pos;
                top[top_len] = (primary, off, rpos, hc, cidx);
                if top_len == 0 || (primary, off, rpos) > (worst_primary, worst_off, worst_rpos) {
                    worst_idx = top_len;
                    worst_primary = primary;
                    worst_off = off;
                    worst_rpos = rpos;
                }
                top_len += 1;
            } else {
                let dc = &pool[cidx as usize];
                let off = dc.decoy_offset;
                let rpos = dc.oriented_read_pos;
                if (primary, off, rpos) < (worst_primary, worst_off, worst_rpos) {
                    top[worst_idx] = (primary, off, rpos, hc, cidx);
                    let mut wi = 0usize;
                    let mut wp = top[0].0;
                    let mut wo = top[0].1;
                    let mut wr = top[0].2;
                    for (j, &(p, o, r, _, _)) in top.iter().enumerate().take(k_keep).skip(1) {
                        if (p, o, r) > (wp, wo, wr) {
                            wi = j;
                            wp = p;
                            wo = o;
                            wr = r;
                        }
                    }
                    worst_idx = wi;
                    worst_primary = wp;
                    worst_off = wo;
                    worst_rpos = wr;
                }
            }
        }
        top[..k_keep].sort_unstable_by_key(|a| (a.0, a.1, a.2));
        scratch.decoy_candidates.reserve(k_keep);
        for &(_, _, _, hc, cidx) in top.iter().take(k_keep) {
            let mut dc = pool[cidx as usize];
            dc.hit_count = hc;
            scratch.decoy_candidates.push(dc);
        }
    } else {
        for &s in touched_active {
            let slot = &mut table[s as usize];
            pool[slot.cidx as usize].hit_count = slot.hit_count;
            slot.key = 0;
        }
        let active_pool = &mut pool[..n_cands];
        active_pool.select_nth_unstable_by(max_decoy_candidates - 1, cmp_decoy_candidate);
        let top_slice = &mut active_pool[..max_decoy_candidates];
        top_slice.sort_unstable_by(cmp_decoy_candidate);
        scratch.decoy_candidates.extend_from_slice(top_slice);
    }
}

/// Lazily collect and sort decoy candidates from the decoupled `DecoyMinBuckets` table
/// for the minimizers flagged with `SLOT_HAS_DECOY_BIT` in `scratch.decoy_mins`.
/// Called ONLY when a read/pair has an imperfect CSG best score (`best_score < max_possible_score`)
/// and `scratch.has_any_decoy_posting` is true.
pub fn collect_decoy_seeds(
    idx: &MmapIndex,
    read_len: u32,
    max_decoy_candidates: usize,
    scratch: &mut SeedScratch,
) {
    scratch.decoy_candidates.clear();
    if !scratch.has_any_decoy_posting
        || scratch.mins.is_empty()
        || max_decoy_candidates == 0
        || scratch.decoy_mins.is_empty()
    {
        return;
    }

    let dtable = idx.decoy_minimizer_table();
    if dtable.buckets.is_empty() {
        return;
    }

    let k = idx.header().minimizer_k as u32;
    let dpostings = dtable.postings;
    let total_dmins = scratch.decoy_mins.len();

    let mut matched: SmallVec<[(ReadMinimizer, u64); 32]> = SmallVec::with_capacity(total_dmins);
    let mut first_hits = [PackedSeedHit(0); 32];
    let mut total_hits = 0usize;
    let mut raw_slots = [0u64; LOOKUP_BATCH];
    let mut hit_orig = [0u8; LOOKUP_BATCH];

    let mut chunk_start = 0usize;
    while chunk_start < total_dmins {
        let n = (total_dmins - chunk_start).min(LOOKUP_BATCH);
        let chunk = &scratch.decoy_mins[chunk_start..chunk_start + n];
        let (n_hits, _) = lookup_minimizer_batch(&dtable, chunk, &[], &mut raw_slots, &mut hit_orig);
        for j in 0..n_hits {
            let m = chunk[hit_orig[j] as usize];
            let slot = raw_slots[j];
            let midx = matched.len();
            if (slot >> 63) == 0 {
                total_hits += 1;
                if midx < 32 {
                    first_hits[midx] = PackedSeedHit(slot);
                }
                matched.push((m, slot));
            } else {
                let (d_off, d_len, _) = unpack_decoy_multi_slot(slot);
                if d_len > 0 {
                    total_hits += d_len;
                    if midx < 32 {
                        first_hits[midx] = dpostings[d_off];
                    }
                    matched.push((m, slot));
                }
            }
        }
        chunk_start += n;
    }

    finish_decoy_candidates(
        dpostings,
        k,
        read_len,
        max_decoy_candidates,
        &matched,
        &first_hits,
        total_hits,
        scratch,
    );
}

/// Pair-batched variant of [`collect_decoy_seeds`]: overlaps `DecoyMinBucketOffsets` and
/// `DecoyMinBuckets` DRAM misses across R1 and R2 in a single lockstep batch lookup, populating
/// each mate's `decoy_candidates` independently with identical semantics to two separate calls.
pub fn collect_decoy_seeds_pair(
    idx: &MmapIndex,
    r1_len: u32,
    r2_len: u32,
    max_decoy_candidates: usize,
    scratch1: &mut SeedScratch,
    scratch2: &mut SeedScratch,
) {
    let n1 = if scratch1.has_any_decoy_posting && !scratch1.mins.is_empty() {
        scratch1.decoy_mins.len()
    } else {
        0
    };
    let n2 = if scratch2.has_any_decoy_posting && !scratch2.mins.is_empty() {
        scratch2.decoy_mins.len()
    } else {
        0
    };
    if max_decoy_candidates == 0 || (n1 == 0 && n2 == 0) {
        scratch1.decoy_candidates.clear();
        scratch2.decoy_candidates.clear();
        return;
    }
    if n1 == 0 || n2 == 0 || n1 + n2 > LOOKUP_BATCH {
        collect_decoy_seeds(idx, r1_len, max_decoy_candidates, scratch1);
        collect_decoy_seeds(idx, r2_len, max_decoy_candidates, scratch2);
        return;
    }

    scratch1.decoy_candidates.clear();
    scratch2.decoy_candidates.clear();
    let dtable = idx.decoy_minimizer_table();
    if dtable.buckets.is_empty() {
        return;
    }

    let mut raw_slots = [0u64; LOOKUP_BATCH];
    let mut hit_orig = [0u8; LOOKUP_BATCH];
    let (n_hits1, n_hits_tot) = lookup_minimizer_batch(
        &dtable,
        &scratch1.decoy_mins,
        &scratch2.decoy_mins,
        &mut raw_slots,
        &mut hit_orig,
    );
    if n_hits_tot == 0 {
        return;
    }

    let k = idx.header().minimizer_k as u32;
    let dpostings = dtable.postings;

    if n_hits1 > 0 {
        let mut matched1: SmallVec<[(ReadMinimizer, u64); 32]> = SmallVec::with_capacity(n_hits1);
        let mut first1 = [PackedSeedHit(0); 32];
        let mut tot1 = 0usize;
        for j in 0..n_hits1 {
            let m = scratch1.decoy_mins[hit_orig[j] as usize];
            let slot = raw_slots[j];
            let midx = matched1.len();
            if (slot >> 63) == 0 {
                tot1 += 1;
                if midx < 32 {
                    first1[midx] = PackedSeedHit(slot);
                }
                matched1.push((m, slot));
            } else {
                let (d_off, d_len, _) = unpack_decoy_multi_slot(slot);
                if d_len > 0 {
                    tot1 += d_len;
                    if midx < 32 {
                        first1[midx] = dpostings[d_off];
                    }
                    matched1.push((m, slot));
                }
            }
        }
        if tot1 > 0 {
            finish_decoy_candidates(
                dpostings,
                k,
                r1_len,
                max_decoy_candidates,
                &matched1,
                &first1,
                tot1,
                scratch1,
            );
        }
    }

    if n_hits_tot > n_hits1 {
        let mut matched2: SmallVec<[(ReadMinimizer, u64); 32]> =
            SmallVec::with_capacity(n_hits_tot - n_hits1);
        let mut first2 = [PackedSeedHit(0); 32];
        let mut tot2 = 0usize;
        for j in n_hits1..n_hits_tot {
            let m = scratch2.decoy_mins[hit_orig[j] as usize];
            let slot = raw_slots[j];
            let midx = matched2.len();
            if (slot >> 63) == 0 {
                tot2 += 1;
                if midx < 32 {
                    first2[midx] = PackedSeedHit(slot);
                }
                matched2.push((m, slot));
            } else {
                let (d_off, d_len, _) = unpack_decoy_multi_slot(slot);
                if d_len > 0 {
                    tot2 += d_len;
                    if midx < 32 {
                        first2[midx] = dpostings[d_off];
                    }
                    matched2.push((m, slot));
                }
            }
        }
        if tot2 > 0 {
            finish_decoy_candidates(
                dpostings,
                k,
                r2_len,
                max_decoy_candidates,
                &matched2,
                &first2,
                tot2,
                scratch2,
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mk_entry<'a>(gene_id: u32, pos: u32, is_rc: bool) -> PrefetchedCsgEntry<'a> {
        PrefetchedCsgEntry {
            first: PackedSeedHit::csg_node(gene_id, 1, 100 + pos, is_rc),
            rest: &[],
            pos,
            is_rc_u32: 0,
        }
    }

    #[test]
    fn test_seed_scratch_pass1_summary_fields() {
        let mut s1 = SeedScratch::default();
        let mut s2 = SeedScratch::default();

        // 1. 0 CSG hits on both mates -> (0, 0) and (0, 0)
        s1.clear_gene_state();
        s2.clear_gene_state();
        let n_matched = finish_paired_gene_candidates(
            &[],
            &[],
            17,
            100,
            true,
            true,
            100,
            true,
            true,
            true,
            16,
            &mut s1,
            &mut s2,
        );
        assert_eq!(n_matched, 0);
        assert!(s1.gene_candidates.is_empty());
        assert!(s2.gene_candidates.is_empty());
        assert_eq!((s1.pass1_gene_count, s1.pass1_max_hits), (0, 0));
        assert_eq!((s2.pass1_gene_count, s2.pass1_max_hits), (0, 0));

        // 2. Discordant pair: R1 hits Gene A (id=10) with 5 minimizers (sense),
        //    R2 hits Gene B (id=20) with 4 minimizers (antisense), n_matched == 0.
        //    Both top hits >= 4 -> paired intersection drops both gene_candidates,
        //    but pass1 summary retains (1, 5) on R1 and (1, 4) on R2.
        let r1_disc: Vec<_> = (0..5).map(|i| mk_entry(10, i * 10, false)).collect();
        let r2_disc: Vec<_> = (0..4).map(|i| mk_entry(20, i * 10, true)).collect();
        s1.clear_gene_state();
        s2.clear_gene_state();
        let n_matched = finish_paired_gene_candidates(
            &r1_disc,
            &r2_disc,
            17,
            100,
            true,
            true,
            100,
            true,
            true,
            true,
            16,
            &mut s1,
            &mut s2,
        );
        assert_eq!(n_matched, 0);
        assert!(s1.gene_candidates.is_empty());
        assert!(s2.gene_candidates.is_empty());
        assert_eq!((s1.pass1_gene_count, s1.pass1_max_hits), (1, 5));
        assert_eq!((s2.pass1_gene_count, s2.pass1_max_hits), (1, 4));

        // 3. Split read: R1 hits Gene A (id=10) x3 + Gene B (id=20) x3 (sense),
        //    R2 hits Gene B (id=20) x5 (antisense -> matches R1 sense under pair_is_rc=true).
        //    n_matched == 1, R1 keeps pass1_gene_count == 2, pass1_max_hits == 3.
        let mut r1_split: Vec<_> = (0..3).map(|i| mk_entry(10, i * 10, false)).collect();
        r1_split.extend((0..3).map(|i| mk_entry(20, 40 + i * 10, false)));
        let r2_split: Vec<_> = (0..5).map(|i| mk_entry(20, i * 10, true)).collect();
        s1.clear_gene_state();
        s2.clear_gene_state();
        let n_matched = finish_paired_gene_candidates(
            &r1_split,
            &r2_split,
            17,
            100,
            true,
            true,
            100,
            true,
            true,
            true,
            16,
            &mut s1,
            &mut s2,
        );
        assert_eq!(n_matched, 1);
        assert_eq!(s1.gene_candidates.len(), 1);
        assert_eq!(s2.gene_candidates.len(), 1);
        assert_eq!((s1.pass1_gene_count, s1.pass1_max_hits), (2, 3));
        assert_eq!((s2.pass1_gene_count, s2.pass1_max_hits), (1, 5));

        // 4. Single-end finish_gene_candidates across n == 1, general, and max_gene_candidates == 1
        s1.clear_gene_state();
        finish_gene_candidates(&r1_disc, 17, 100, true, true, 16, &mut s1);
        assert_eq!((s1.pass1_gene_count, s1.pass1_max_hits), (1, 5));

        s1.clear_gene_state();
        finish_gene_candidates(&r1_split, 17, 100, true, true, 16, &mut s1);
        assert_eq!((s1.pass1_gene_count, s1.pass1_max_hits), (2, 3));

        s1.clear_gene_state();
        finish_gene_candidates(&r1_split, 17, 100, true, true, 1, &mut s1);
        assert_eq!((s1.pass1_gene_count, s1.pass1_max_hits), (2, 3));

        // 5. clear_gene_state resets both summary fields to 0
        s1.clear_gene_state();
        assert_eq!((s1.pass1_gene_count, s1.pass1_max_hits), (0, 0));
    }
}
