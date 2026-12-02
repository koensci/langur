//! Minimizer seeding and candidate `(gene_id, sense)` / decoy `(decoy_id, fwd, diag_bucket)` clustering.

use crate::index::format::{unpack_multi_slot, MinimizerTable};
use crate::index::{MmapIndex, PackedSeedHit};
use crate::seq::{extract_read_minimizers, extract_read_minimizers_clean, ReadMinimizer};
use rustc_hash::FxHashMap;
use smallvec::SmallVec;

/// Maximum anchors retained per `(gene_id, read_is_sense)` candidate (in insertion order).
const MAX_ANCHORS_PER_CAND: u32 = 16;

/// Initial active window size (slots) of `SeedScratch::gene_table` (64 * 8 B = 512 B, L1-resident).
const INIT_GENE_TABLE_CAP: usize = 64;

/// Pass 1 increment added to a `u64` slot `((hit_count as u64) << 32) | (key as u64)`.
const COUNT_ONE: u64 = 1u64 << 32;

/// Pass 2 step subtracted from `((rem << 59) | (wp << 32) | key)` to decrement `rem` and
/// increment `wp` in a single operation.
const PASS2_STEP: u64 = (1u64 << 59) - (1u64 << 32);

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
    /// Indices of currently occupied slots in `gene_table` (used to clear only touched slots).
    touched_slots: Vec<u32>,
    /// Scratch buffer for rehashing when the active window grows during Pass 1.
    rehash_buf: Vec<u64>,
    /// Compact 8-byte `sort_key` buffer for top-`max_gene_candidates` selection when `n > max`.
    sort_buf: Vec<u64>,
    /// Flat reusable `Copy` pool of 8-byte bit-packed anchors, contiguous per selected candidate.
    anchor_pool: Vec<PackedAnchor>,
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
        self.gene_candidates.clear();
        self.has_any_decoy_posting = false;
        self.decoy_ranges.clear();
        if !self.touched_slots.is_empty() {
            for &slot in &self.touched_slots {
                self.gene_table[slot as usize] = 0;
            }
            self.touched_slots.clear();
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

#[cold]
#[inline(never)]
fn grow_active_gene_table(
    gene_table: &mut Vec<u64>,
    touched_slots: &mut Vec<u32>,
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
    touched_slots.clear();
    let table = &mut gene_table[..new_cap];
    let new_mask = table.len() - 1;
    let new_shift = 32 - new_cap.trailing_zeros();
    for &entry in rehash_buf.iter() {
        let key = entry as u32;
        let mut slot = ((key.wrapping_mul(FIB_HASH_U32) >> new_shift) as usize) & new_mask;
        while table[slot] != 0 {
            slot = (slot + 1) & new_mask;
        }
        table[slot] = entry;
        touched_slots.push(slot as u32);
    }
    (new_cap, new_shift)
}

/// Pass 1 (count-only): accumulate `((hit_count as u64) << 32) | key` into `gene_table[..active_cap]`
/// starting from `INIT_GENE_TABLE_CAP` (512 B, L1-resident) with zero `PackedAnchor` construction.
#[allow(clippy::too_many_arguments)]
fn pass1_count<const BOTH_STRANDS: bool>(
    lookups: &[CachedCsgLookup<'_>],
    max_csg_occ: usize,
    k32: u32,
    read_len: u32,
    allow_sense: bool,
    allow_antisense: bool,
    gene_table: &mut Vec<u64>,
    touched_slots: &mut Vec<u32>,
    rehash_buf: &mut Vec<u64>,
) -> (usize, u32) {
    let mut active_cap = INIT_GENE_TABLE_CAP;
    let mut shift = 32 - INIT_GENE_TABLE_CAP.trailing_zeros();
    let mut table = &mut gene_table[..active_cap];
    let mut m = table.len() - 1;
    let req_not_sense = (!allow_sense) as u32;

    macro_rules! count_key_in_table {
        ($key:expr) => {{
            let k_val: u32 = $key;
            let mut slot = ((k_val.wrapping_mul(FIB_HASH_U32) >> shift) as usize) & m;
            loop {
                let te = table[slot];
                if te == 0 {
                    table[slot] = COUNT_ONE | (k_val as u64);
                    touched_slots.push(slot as u32);
                    if touched_slots.len() * 2 >= active_cap {
                        let (new_cap, new_shift) = grow_active_gene_table(
                            gene_table,
                            touched_slots,
                            rehash_buf,
                            active_cap,
                        );
                        active_cap = new_cap;
                        shift = new_shift;
                        table = &mut gene_table[..active_cap];
                        m = table.len() - 1;
                    }
                    break;
                }
                if (te as u32) == k_val {
                    table[slot] = te + COUNT_ONE;
                    break;
                }
                slot = (slot + 1) & m;
            }
        }};
    }

    for entry in lookups {
        let m_rc_bit = entry.compat_and_rc >> 31;
        let req_hit_rc = m_rc_bit ^ req_not_sense;
        let hits: &[PackedSeedHit] = match &entry.source {
            CsgHitSource::Inline(hit) => std::slice::from_ref(hit),
            CsgHitSource::Slice(csg) => {
                let compat_csg = (entry.compat_and_rc & 0x7FFF_FFFF) as usize;
                if compat_csg > max_csg_occ {
                    continue;
                }
                csg
            }
        };
        for &hit in hits {
            let raw = hit.0;
            if (raw >> 61) == 0 {
                let hit_rc = (raw >> 60) as u32;
                let key = if BOTH_STRANDS {
                    (((raw as u32) << 1) & 0x1F_FFFE) | (hit_rc ^ m_rc_bit)
                } else {
                    if hit_rc != req_hit_rc {
                        continue;
                    }
                    (((raw as u32) << 1) & 0x1F_FFFE) | req_not_sense
                };
                count_key_in_table!(key);
            } else if ((raw >> 61) & 0x03) == 1 {
                let (gene_id, _local_jnc_idx, left_overhang, hit_rc) = hit.unpack_anno_junction();
                let read_is_sense = (m_rc_bit != 0) == hit_rc;
                if !BOTH_STRANDS
                    && ((read_is_sense && !allow_sense) || (!read_is_sense && !allow_antisense))
                {
                    continue;
                }
                let fwd_pos = entry.pos;
                let oriented_pos = if read_is_sense {
                    fwd_pos
                } else {
                    read_len - (fwd_pos + k32)
                };
                let oriented_jnc_pos = oriented_pos + (left_overhang as u32);
                if oriented_jnc_pos == 0 || oriented_jnc_pos >= read_len {
                    continue;
                }
                count_key_in_table!(pack_gene_key(gene_id, read_is_sense));
            }
        }
    }

    (active_cap, shift)
}

/// Pass 2 fast path for a single selected candidate (zero hash-table probing).
#[allow(clippy::too_many_arguments)]
fn pass2_fill_single<const BOTH_STRANDS: bool, const CHECK_KEY: bool>(
    lookups: &[CachedCsgLookup<'_>],
    max_csg_occ: usize,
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

    'pass2: for entry in lookups {
        let m_rc_bit = entry.compat_and_rc >> 31;
        let req_hit_rc = m_rc_bit ^ req_not_sense;
        let fwd_pos = entry.pos;
        let rc_pos = read_len - (fwd_pos + k32);
        let hits: &[PackedSeedHit] = match &entry.source {
            CsgHitSource::Inline(hit) => std::slice::from_ref(hit),
            CsgHitSource::Slice(csg) => {
                let compat_csg = (entry.compat_and_rc & 0x7FFF_FFFF) as usize;
                if compat_csg > max_csg_occ {
                    continue;
                }
                csg
            }
        };
        let target_csg_pos = if target_is_sense { fwd_pos } else { rc_pos };
        for &hit in hits {
            let raw = hit.0;
            if (raw >> 61) == 0 {
                let hit_rc = (raw >> 60) as u32;
                if !BOTH_STRANDS && hit_rc != req_hit_rc {
                    continue;
                }
                if CHECK_KEY {
                    let key = if BOTH_STRANDS {
                        (((raw as u32) << 1) & 0x1F_FFFE) | (hit_rc ^ m_rc_bit)
                    } else {
                        (((raw as u32) << 1) & 0x1F_FFFE) | req_not_sense
                    };
                    if key != target_key {
                        continue;
                    }
                }
                pool[wp] = PackedAnchor(
                    ((raw >> 20) & 0xFF_FFFF_FFFF) | (((target_csg_pos & 0x7F_FFFF) as u64) << 40),
                );
                wp += 1;
                if wp == alen {
                    break 'pass2;
                }
            } else if ((raw >> 61) & 0x03) == 1 {
                let (gene_id, local_jnc_idx, left_overhang, hit_rc) = hit.unpack_anno_junction();
                let read_is_sense = (m_rc_bit != 0) == hit_rc;
                if !BOTH_STRANDS
                    && ((read_is_sense && !allow_sense) || (!read_is_sense && !allow_antisense))
                {
                    continue;
                }
                let oriented_pos = if read_is_sense { fwd_pos } else { rc_pos };
                let oriented_jnc_pos = oriented_pos + (left_overhang as u32);
                if oriented_jnc_pos == 0 || oriented_jnc_pos >= read_len {
                    continue;
                }
                if CHECK_KEY && pack_gene_key(gene_id, read_is_sense) != target_key {
                    continue;
                }
                pool[wp] = PackedAnchor::anno_junction(local_jnc_idx, oriented_jnc_pos);
                wp += 1;
                if wp == alen {
                    break 'pass2;
                }
            }
        }
    }
    debug_assert_eq!(wp, alen);
}

/// Pass 2 (flat prefix-summed fill): stream L1-warm `lookups` into contiguous `anchor_pool`
/// slices for the selected candidates tagged in `gene_table[..p2_cap]`, constructing
/// `PackedAnchor` only for retained candidate anchors.
#[allow(clippy::too_many_arguments)]
fn pass2_fill_table<const BOTH_STRANDS: bool>(
    lookups: &[CachedCsgLookup<'_>],
    max_csg_occ: usize,
    k32: u32,
    read_len: u32,
    allow_sense: bool,
    allow_antisense: bool,
    p2_cap: usize,
    p2_shift: u32,
    total_anchors: u32,
    gene_table: &mut [u64],
    anchor_pool: &mut Vec<PackedAnchor>,
) {
    let total_usize = total_anchors as usize;
    if anchor_pool.len() < total_usize {
        anchor_pool.resize(total_usize, PackedAnchor(0));
    }
    let table = &mut gene_table[..p2_cap];
    let p2_mask = table.len() - 1;
    let pool = &mut anchor_pool[..total_usize];
    let mut remaining = total_anchors;
    let req_not_sense = (!allow_sense) as u32;

    'pass2: for entry in lookups {
        let m_rc_bit = entry.compat_and_rc >> 31;
        let req_hit_rc = m_rc_bit ^ req_not_sense;
        let fwd_pos = entry.pos;
        let rc_pos = read_len - (fwd_pos + k32);
        let hits: &[PackedSeedHit] = match &entry.source {
            CsgHitSource::Inline(hit) => std::slice::from_ref(hit),
            CsgHitSource::Slice(csg) => {
                let compat_csg = (entry.compat_and_rc & 0x7FFF_FFFF) as usize;
                if compat_csg > max_csg_occ {
                    continue;
                }
                csg
            }
        };
        for &hit in hits {
            let raw = hit.0;
            if (raw >> 61) == 0 {
                let hit_rc = (raw >> 60) as u32;
                let key = if BOTH_STRANDS {
                    (((raw as u32) << 1) & 0x1F_FFFE) | (hit_rc ^ m_rc_bit)
                } else {
                    if hit_rc != req_hit_rc {
                        continue;
                    }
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
                            let oriented_read_pos = if (key & 1) == 0 { fwd_pos } else { rc_pos };
                            pool[wp] = PackedAnchor(
                                ((raw >> 20) & 0xFF_FFFF_FFFF)
                                    | (((oriented_read_pos & 0x7F_FFFF) as u64) << 40),
                            );
                            table[slot] = te - PASS2_STEP;
                            remaining -= 1;
                            if remaining == 0 {
                                break 'pass2;
                            }
                        }
                        break;
                    }
                    slot = (slot + 1) & p2_mask;
                }
            } else if ((raw >> 61) & 0x03) == 1 {
                let (gene_id, local_jnc_idx, left_overhang, hit_rc) = hit.unpack_anno_junction();
                let read_is_sense = (m_rc_bit != 0) == hit_rc;
                if !BOTH_STRANDS
                    && ((read_is_sense && !allow_sense) || (!read_is_sense && !allow_antisense))
                {
                    continue;
                }
                let oriented_pos = if read_is_sense { fwd_pos } else { rc_pos };
                let oriented_jnc_pos = oriented_pos + (left_overhang as u32);
                if oriented_jnc_pos == 0 || oriented_jnc_pos >= read_len {
                    continue;
                }
                let key = pack_gene_key(gene_id, read_is_sense);
                let mut slot = ((key.wrapping_mul(FIB_HASH_U32) >> p2_shift) as usize) & p2_mask;
                loop {
                    let te = table[slot];
                    if te == 0 {
                        break;
                    }
                    if (te as u32) == key {
                        if (te >> 59) != 0 {
                            let wp = ((te >> 32) & 0x07FF_FFFF) as usize;
                            pool[wp] = PackedAnchor::anno_junction(local_jnc_idx, oriented_jnc_pos);
                            table[slot] = te - PASS2_STEP;
                            remaining -= 1;
                            if remaining == 0 {
                                break 'pass2;
                            }
                        }
                        break;
                    }
                    slot = (slot + 1) & p2_mask;
                }
            }
        }
    }
    debug_assert_eq!(remaining, 0);
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn finish_gene_candidates(
    lookups: &[CachedCsgLookup<'_>],
    n_very_low_csg: usize,
    n_low_occ_csg: usize,
    k: usize,
    read_len: u32,
    allow_sense: bool,
    allow_antisense: bool,
    max_gene_candidates: usize,
    scratch: &mut SeedScratch,
) {
    if lookups.is_empty() || max_gene_candidates == 0 || (!allow_sense && !allow_antisense) {
        return;
    }
    if scratch.gene_table.len() < INIT_GENE_TABLE_CAP {
        scratch.gene_table.resize(INIT_GENE_TABLE_CAP, 0);
    }

    let max_csg_occ = if n_very_low_csg >= 3 {
        STRICT_CSG_CUTOFF
    } else if n_low_occ_csg >= 2 {
        LOW_OCC_CSG_CUTOFF
    } else {
        usize::MAX
    };

    let k32 = k as u32;
    let both_strands = allow_sense && allow_antisense;

    // Pass 1: count hits per (gene_id, read_is_sense) in a compact L1-resident u64 table.
    let (active_cap, shift) = if both_strands {
        pass1_count::<true>(
            lookups,
            max_csg_occ,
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
            lookups,
            max_csg_occ,
            k32,
            read_len,
            allow_sense,
            allow_antisense,
            &mut scratch.gene_table,
            &mut scratch.touched_slots,
            &mut scratch.rehash_buf,
        )
    };

    let n = scratch.touched_slots.len();
    if n == 0 {
        return;
    }

    // Single-candidate fast path: no sort, no Pass 2 hash probing.
    if n == 1 {
        let slot = scratch.touched_slots[0] as usize;
        let entry = scratch.gene_table[slot];
        scratch.gene_table[slot] = 0;
        scratch.touched_slots.clear();

        let hit_count = (entry >> 32) as u32;
        let key = entry as u32;
        let sort_key = entry ^ 0xFFFF_FFFF_0000_0000u64;
        let alen = hit_count.min(MAX_ANCHORS_PER_CAND);
        scratch.gene_candidates.push(GeneCandidate {
            sort_key,
            anchor_start: 0,
            anchor_len: alen,
        });
        if both_strands {
            pass2_fill_single::<true, false>(
                lookups,
                max_csg_occ,
                k32,
                read_len,
                allow_sense,
                allow_antisense,
                key,
                alen as usize,
                &mut scratch.anchor_pool,
            );
        } else {
            pass2_fill_single::<false, false>(
                lookups,
                max_csg_occ,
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
    let (p2_cap, p2_shift, total_anchors) = if n <= max_gene_candidates {
        scratch.gene_candidates.reserve(n);
        for &slot in &scratch.touched_slots {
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
        (active_cap, shift, offset)
    } else {
        // Fused extract + clear: move all `n` sort keys into compact 8-byte `sort_buf`
        // while zeroing every touched slot in `gene_table`.
        scratch.sort_buf.clear();
        scratch.sort_buf.reserve(n);
        for &slot in &scratch.touched_slots {
            let idx = slot as usize;
            let entry = scratch.gene_table[idx];
            scratch.gene_table[idx] = 0;
            scratch.sort_buf.push(entry ^ 0xFFFF_FFFF_0000_0000u64);
        }
        scratch.touched_slots.clear();

        if max_gene_candidates == 1 {
            let best = *scratch.sort_buf.iter().min().unwrap();
            let hit_count = !((best >> 32) as u32);
            let key = best as u32;
            let alen = hit_count.min(MAX_ANCHORS_PER_CAND);
            scratch.gene_candidates.push(GeneCandidate {
                sort_key: best,
                anchor_start: 0,
                anchor_len: alen,
            });
            if both_strands {
                pass2_fill_single::<true, true>(
                    lookups,
                    max_csg_occ,
                    k32,
                    read_len,
                    allow_sense,
                    allow_antisense,
                    key,
                    alen as usize,
                    &mut scratch.anchor_pool,
                );
            } else {
                pass2_fill_single::<false, true>(
                    lookups,
                    max_csg_occ,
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

        scratch.sort_buf.select_nth_unstable(max_gene_candidates - 1);
        scratch.sort_buf.truncate(max_gene_candidates);
        scratch.sort_buf[..max_gene_candidates - 1].sort_unstable();

        // Populate a compact L1-resident Pass 2 table holding ONLY the selected candidates.
        let p2_cap = (max_gene_candidates * 2 + 1)
            .next_power_of_two()
            .max(INIT_GENE_TABLE_CAP);
        debug_assert!(scratch.gene_table.len() >= p2_cap);
        let p2_shift = 32 - p2_cap.trailing_zeros();
        let mut offset = 0u32;
        scratch.gene_candidates.reserve(max_gene_candidates);
        let table = &mut scratch.gene_table[..p2_cap];
        let p2_mask = table.len() - 1;
        for &sort_key in &scratch.sort_buf {
            let hit_count = !((sort_key >> 32) as u32);
            let alen = hit_count.min(MAX_ANCHORS_PER_CAND);
            let key = sort_key as u32;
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
            scratch.touched_slots.push(slot as u32);
            offset += alen;
        }
        (p2_cap, p2_shift, offset)
    };

    // Pass 2: fill flat prefix-summed `anchor_pool` for selected candidates only, then clear touched slots.
    if both_strands {
        pass2_fill_table::<true>(
            lookups,
            max_csg_occ,
            k32,
            read_len,
            allow_sense,
            allow_antisense,
            p2_cap,
            p2_shift,
            total_anchors,
            &mut scratch.gene_table,
            &mut scratch.anchor_pool,
        );
    } else {
        pass2_fill_table::<false>(
            lookups,
            max_csg_occ,
            k32,
            read_len,
            allow_sense,
            allow_antisense,
            p2_cap,
            p2_shift,
            total_anchors,
            &mut scratch.gene_table,
            &mut scratch.anchor_pool,
        );
    }

    for &slot in &scratch.touched_slots {
        scratch.gene_table[slot as usize] = 0;
    }
    scratch.touched_slots.clear();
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
        &lookups,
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
            &lookups1,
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
            &lookups2,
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
