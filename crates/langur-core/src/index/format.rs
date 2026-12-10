//! Binary `.lidx` container format: 64-byte-aligned sections, `bytemuck::Pod`
//! zero-copy structs, CRC32 header verification, and `memmap2` reader/writer.

use crate::error::{LangurError, Result};
use crate::graph::{EdgeMotif, EdgeType};
use crate::seq::{mismatch_count_lsb, mismatch_count_msb, unpack_2bit};
use bytemuck::{Pod, Zeroable};
use memmap2::Mmap;
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufWriter, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

pub const LIDX_MAGIC: [u8; 8] = *b"LANGUR01";
pub const LEGACY_LIDX_MAGIC: [u8; 8] = *b"WHIP3IDX";
pub const LIDX_VERSION: u32 = 2;
pub const SECTION_ALIGN: u64 = 64;

pub const FLAG_HAS_DECOYS: u32 = 1 << 0;
pub const FLAG_HAS_JNC_SEEDS: u32 = 1 << 1;
pub const FLAG_HAS_BAM_NOVEL: u32 = 1 << 2;
pub const FLAG_HASH_MAY_COLLIDE: u32 = 1 << 3;
/// Indicates each `SectionEntry::crc32` holds the CRC32 of its section bytes.
pub const FLAG_HAS_SECTION_CRC32: u32 = 1 << 4;
/// Indicates `MinBuckets` stores 16-bit `key_lo` (10 bytes/entry, `hash_bits = bucket_bits + 16`)
/// instead of 32-bit `key_lo` (12 bytes/entry, `hash_bits = bucket_bits + 32`).
pub const FLAG_KEY_LO_U16: u32 = 1 << 5;

#[repr(u32)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum SectionTag {
    StringPool = 1,
    Chroms = 2,
    Genes = 3,
    GenePrefixMaxEnd = 4,
    Nodes = 5,
    AnnoJunctions = 6,
    Transcripts = 7,
    TxNodes = 8,
    TxNodePrefixLen = 9,
    TxExpectedGc = 10,
    CsgSeq = 11,
    MinBucketOffsets = 12,
    MinBuckets = 13,
    MinPostings = 14,
    Decoys = 15,
    DecoySeq2Bit = 16,
    AnnoJunctionsByDst = 17,
    NodeTxMask = 18,
    DecoyMinBucketOffsets = 19,
    DecoyMinBuckets = 20,
    DecoyMinPostings = 21,
}

impl SectionTag {
    pub const COUNT: usize = 21;

    pub fn from_u32(v: u32) -> Option<Self> {
        match v {
            1 => Some(Self::StringPool),
            2 => Some(Self::Chroms),
            3 => Some(Self::Genes),
            4 => Some(Self::GenePrefixMaxEnd),
            5 => Some(Self::Nodes),
            6 => Some(Self::AnnoJunctions),
            7 => Some(Self::Transcripts),
            8 => Some(Self::TxNodes),
            9 => Some(Self::TxNodePrefixLen),
            10 => Some(Self::TxExpectedGc),
            11 => Some(Self::CsgSeq),
            12 => Some(Self::MinBucketOffsets),
            13 => Some(Self::MinBuckets),
            14 => Some(Self::MinPostings),
            15 => Some(Self::Decoys),
            16 => Some(Self::DecoySeq2Bit),
            17 => Some(Self::AnnoJunctionsByDst),
            18 => Some(Self::NodeTxMask),
            19 => Some(Self::DecoyMinBucketOffsets),
            20 => Some(Self::DecoyMinBuckets),
            21 => Some(Self::DecoyMinPostings),
            _ => None,
        }
    }

    #[inline]
    pub const fn is_decoy_section(tag_u32: u32) -> bool {
        tag_u32 == Self::Decoys as u32
            || tag_u32 == Self::DecoySeq2Bit as u32
            || tag_u32 == Self::DecoyMinBucketOffsets as u32
            || tag_u32 == Self::DecoyMinBuckets as u32
            || tag_u32 == Self::DecoyMinPostings as u32
    }
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct IndexHeader {
    pub magic: [u8; 8],
    pub format_version: u32,
    pub flags: u32,
    pub minimizer_k: u16,
    pub minimizer_w: u16,
    pub min_bucket_bits: u16,
    pub gc_bins: u16,
    pub gc_window_len: u16,
    pub max_csg_occ: u16,
    pub max_decoy_occ: u16,
    pub section_count: u16,
    pub num_chroms: u32,
    pub num_genes: u32,
    pub num_nodes: u32,
    pub num_transcripts: u32,
    pub num_anno_junctions: u32,
    pub num_decoys: u32,
    pub csg_seq_len: u64,
    pub decoy_seq_bases: u64,
    pub num_min_keys: u64,
    pub num_min_postings: u64,
    pub num_hash_collisions: u64,
    pub header_crc32: u32,
    pub _reserved: [u32; 7],
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct SectionEntry {
    pub tag: u32,
    pub crc32: u32,
    pub byte_offset: u64,
    pub byte_len: u64,
    pub elem_count: u64,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Pod, Zeroable)]
pub struct StrRef {
    pub offset: u32,
    pub len: u32,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct ChromRecord {
    pub name: StrRef,
    pub length: u32,
    pub first_gene: u32,
    pub num_genes: u32,
    pub _pad: u32,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct GeneRecord {
    pub gene_id: StrRef,
    pub gene_name: StrRef,
    pub seq_offset: u64,
    pub chrom_id: u32,
    pub genomic_start: u32,
    pub genomic_end: u32,
    pub seq_len: u32,
    pub node_offset: u32,
    pub num_nodes: u32,
    pub tx_offset: u32,
    pub num_tx: u32,
    pub anno_jnc_offset: u32,
    pub num_anno_jnc: u32,
    pub mean_tx_len: f32,
    pub flags: u32,
}

impl GeneRecord {
    pub const FLAG_POS_STRAND: u32 = 1 << 0;
    pub const FLAG_HAS_AMBIG: u32 = 1 << 1;
    pub const FLAG_HAS_BAM_NOVEL: u32 = 1 << 2;

    #[inline]
    pub const fn is_pos_strand(&self) -> bool {
        (self.flags & Self::FLAG_POS_STRAND) != 0
    }

    #[inline]
    pub const fn has_ambig(&self) -> bool {
        (self.flags & Self::FLAG_HAS_AMBIG) != 0
    }

    #[inline]
    pub const fn has_bam_novel(&self) -> bool {
        (self.flags & Self::FLAG_HAS_BAM_NOVEL) != 0
    }
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct NodeRecord {
    pub gene_seq_offset: u32,
    pub genomic_coord: u32,
    pub len: u32,
    /// First `acceptor_flank_len` (0..=16) bases from node 5' start extending across contiguous
    /// exonic nodes, MSB-aligned in 2-bit DNA.
    pub acceptor_flank_2bit: u32,
    /// Last `donor_flank_len` (0..=16) bases ending at node 3' end extending backward across
    /// contiguous exonic nodes, LSB-aligned in 2-bit DNA: bits `0..2` hold the 3'-most base
    /// (last base before the donor splice site), bits `2..4` hold the second-to-last base, etc.
    /// Matches `seq::encode_flank_lsb_from_end` and `seq::mismatch_count_lsb`.
    pub donor_flank_2bit: u32,
    /// Low nibble: `left_edge` (`EdgeType`), high nibble: `right_edge` (`EdgeType`).
    pub edges_packed: u8,
    /// `[0..2]` acc_dinuc, `[2..4]` don_dinuc, bit 4 novel_acc, bit 5 novel_don, bit 6 has_ambig.
    pub splice_meta: u8,
    /// Exact number of valid non-ambiguous bases packed in `acceptor_flank_2bit` (`0..=16`).
    pub acceptor_flank_len: u8,
    /// Exact number of valid non-ambiguous bases packed in `donor_flank_2bit` (`0..=16`).
    pub donor_flank_len: u8,
}

impl NodeRecord {
    #[inline]
    pub fn left_edge(&self) -> EdgeType {
        EdgeType::from_u8(self.edges_packed & 0x0F).unwrap_or(EdgeType::SL)
    }

    #[inline]
    pub fn right_edge(&self) -> EdgeType {
        EdgeType::from_u8(self.edges_packed >> 4).unwrap_or(EdgeType::RS)
    }

    #[inline]
    pub fn motif(&self) -> EdgeMotif {
        EdgeMotif::from_edges(self.left_edge(), self.right_edge())
    }

    #[inline]
    pub const fn acc_dinuc(&self) -> u8 {
        self.splice_meta & 0x03
    }

    #[inline]
    pub const fn don_dinuc(&self) -> u8 {
        (self.splice_meta >> 2) & 0x03
    }

    #[inline]
    pub const fn is_novel_acc(&self) -> bool {
        (self.splice_meta & (1 << 4)) != 0
    }

    #[inline]
    pub const fn is_novel_don(&self) -> bool {
        (self.splice_meta & (1 << 5)) != 0
    }

    #[inline]
    pub const fn has_ambig(&self) -> bool {
        (self.splice_meta & (1 << 6)) != 0
    }

    /// Compare up to `cmp_len` bases against `acceptor_flank_2bit`, clamping safely to
    /// `acceptor_flank_len` so zero-padded bits are never interpreted as `AAAA...`.
    /// Returns `Some((compared_bases, mismatches))` or `None` if `acceptor_flank_len == 0`.
    #[inline]
    pub fn acceptor_flank_mismatches(&self, query_msb: u32, cmp_len: u8) -> Option<(u8, u32)> {
        let m = cmp_len.min(self.acceptor_flank_len);
        if m == 0 {
            return None;
        }
        Some((m, mismatch_count_msb(self.acceptor_flank_2bit, query_msb, m)))
    }

    /// Compare up to `cmp_len` bases against `donor_flank_2bit`, clamping safely to
    /// `donor_flank_len` so zero-padded bits are never interpreted as `AAAA...`.
    #[inline]
    pub fn donor_flank_mismatches(&self, query_lsb: u32, cmp_len: u8) -> Option<(u8, u32)> {
        let m = cmp_len.min(self.donor_flank_len);
        if m == 0 {
            return None;
        }
        Some((m, mismatch_count_lsb(self.donor_flank_2bit, query_lsb, m)))
    }
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Pod, Zeroable)]
pub struct AnnoJunctionRecord {
    pub src_node: u16,
    pub dst_node: u16,
    pub flags: u16,
    pub tx_support: u16,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct TranscriptRecord {
    pub tx_id: StrRef,
    pub gene_id: u32,
    pub tx_node_offset: u32,
    pub num_nodes: u32,
    pub seq_len: u32,
    pub genomic_start: u32,
    pub genomic_end: u32,
    pub flags: u32,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct DecoyRecord {
    /// Byte offset into `DecoySeq2Bit` (`u32` addresses up to 17.18 Gb of 2-bit decoys).
    pub seq_byte_offset: u32,
    /// Decoy contig length in bases.
    pub seq_len: u32,
}

/// Discriminator stored in bits `[61..63]` of `PackedSeedHit`.
#[repr(u8)]
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum SeedHitKind {
    CsgNode = 0,
    AnnoJunction = 1,
    Decoy = 2,
}

/// Compact 64-bit seed hit stored directly in `min_slots` (singletons, bit 63 == 0)
/// or in `min_postings[]`. Bit 63 is ALWAYS `0`.
#[repr(transparent)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Ord, PartialOrd, Hash, Pod, Zeroable)]
pub struct PackedSeedHit(pub u64);

impl PackedSeedHit {
    pub const MAX_GENE_ID: u32 = (1 << 20) - 1;
    pub const MAX_NODE_ID: u16 = u16::MAX;
    pub const MAX_NODE_OFFSET: u32 = (1 << 24) - 1;
    pub const MAX_DECOY_ID: u32 = (1 << 24) - 1;

    #[inline]
    pub const fn csg_node(gene_id: u32, node_id: u16, node_offset: u32, is_rc: bool) -> Self {
        let v = (gene_id as u64 & 0xF_FFFF)
            | ((node_id as u64) << 20)
            | ((node_offset as u64 & 0xFF_FFFF) << 36)
            | ((is_rc as u64) << 60);
        // hit_kind = 0b00, bit 63 = 0
        Self(v)
    }

    /// Construct an annotated splice-junction bridge hit.
    /// `left_overhang` is the number of bases (`1..k`) of the k-mer lying on the donor (`src_node`)
    /// side of the splice boundary, so `jnc_pos_in_read = seed_pos + left_overhang`.
    #[inline]
    pub const fn anno_junction(
        gene_id: u32,
        local_jnc_idx: u32,
        left_overhang: u8,
        is_rc: bool,
    ) -> Self {
        let v = (gene_id as u64 & 0xF_FFFF)
            | ((local_jnc_idx as u64 & 0xF_FFFF) << 20)
            | ((left_overhang as u64) << 40)
            | ((is_rc as u64) << 60)
            | (1u64 << 61);
        Self(v)
    }

    #[inline]
    pub const fn decoy(decoy_id: u32, decoy_offset: u32, is_rc: bool) -> Self {
        let v = (decoy_id as u64 & 0xFF_FFFF)
            | ((decoy_offset as u64) << 24)
            | ((is_rc as u64) << 60)
            | (2u64 << 61);
        Self(v)
    }

    #[inline]
    pub const fn kind(self) -> SeedHitKind {
        match (self.0 >> 61) & 0x03 {
            0 => SeedHitKind::CsgNode,
            1 => SeedHitKind::AnnoJunction,
            _ => SeedHitKind::Decoy,
        }
    }

    #[inline]
    pub const fn is_rc(self) -> bool {
        ((self.0 >> 60) & 1) != 0
    }

    #[inline]
    pub const fn unpack_csg_node(self) -> (u32, u16, u32, bool) {
        let gene_id = (self.0 & 0xF_FFFF) as u32;
        let node_id = ((self.0 >> 20) & 0xFFFF) as u16;
        let node_offset = ((self.0 >> 36) & 0xFF_FFFF) as u32;
        let is_rc = self.is_rc();
        (gene_id, node_id, node_offset, is_rc)
    }

    /// Unpack an `AnnoJunction` hit into `(gene_id, local_jnc_idx, left_overhang, is_rc)`
    /// where `left_overhang` (`1..k`) is the number of k-mer bases on the donor side of the junction.
    #[inline]
    pub const fn unpack_anno_junction(self) -> (u32, u32, u8, bool) {
        let gene_id = (self.0 & 0xF_FFFF) as u32;
        let local_jnc_idx = ((self.0 >> 20) & 0xF_FFFF) as u32;
        let left_overhang = ((self.0 >> 40) & 0xFF) as u8;
        let is_rc = self.is_rc();
        (gene_id, local_jnc_idx, left_overhang, is_rc)
    }

    #[inline]
    pub const fn unpack_decoy(self) -> (u32, u32, bool) {
        let decoy_id = (self.0 & 0xFF_FFFF) as u32;
        let decoy_offset = ((self.0 >> 24) & 0xFFFF_FFFF) as u32;
        let is_rc = self.is_rc();
        (decoy_id, decoy_offset, is_rc)
    }
}

/// Bit 62 on ANY CSG minimizer slot (both inline `bit 63 == 0` and multi `bit 63 == 1`)
/// indicates that this minimizer hash has `>= 1` decoy hits in the lazy decoy minimizer table.
pub const SLOT_HAS_DECOY_BIT: u64 = 1u64 << 62;

/// Pack an inline CSG singleton slot (`bit 63 == 0`, `bit 62 == has_decoy`).
#[inline]
pub const fn pack_csg_inline_slot(hit: PackedSeedHit, has_decoy: bool) -> u64 {
    debug_assert!((hit.0 >> 62) == 0);
    hit.0 | ((has_decoy as u64) << 62)
}

/// Multi-hit CSG slot descriptor bit-packing (`bit 63 == 1`, `bit 62 == has_decoy`).
#[inline]
pub const fn pack_csg_multi_slot(
    posting_offset: u64,
    csg_count: u16,
    csg_truncated: bool,
    has_decoy: bool,
) -> u64 {
    (1u64 << 63)
        | ((has_decoy as u64) << 62)
        | (posting_offset & 0xF_FFFF_FFFF) // 36 bits
        | ((csg_count as u64) << 36)       // 16 bits
        | ((csg_truncated as u64) << 60)
}

#[inline]
pub const fn unpack_csg_multi_slot(slot: u64) -> (usize, usize, bool, bool) {
    let offset = (slot & 0xF_FFFF_FFFF) as usize;
    let csg_count = ((slot >> 36) & 0xFFFF) as usize;
    let csg_trunc = ((slot >> 60) & 1) != 0;
    let has_decoy = ((slot >> 62) & 1) != 0;
    (offset, csg_count, csg_trunc, has_decoy)
}

/// Multi-hit decoy slot descriptor bit-packing (`bit 63 == 1`) in `DecoyMinBuckets`.
/// Single-decoy keys are stored inline with `bit 63 == 0` (`PackedSeedHit` with `kind == Decoy`).
#[inline]
pub const fn pack_decoy_multi_slot(
    posting_offset: u64,
    decoy_count: u8,
    decoy_truncated: bool,
) -> u64 {
    (1u64 << 63)
        | (posting_offset & 0xF_FFFF_FFFF) // 36 bits
        | ((decoy_count as u64) << 52)     // 8 bits
        | ((decoy_truncated as u64) << 61)
}

#[inline]
pub const fn unpack_decoy_multi_slot(slot: u64) -> (usize, usize, bool) {
    let offset = (slot & 0xF_FFFF_FFFF) as usize;
    let decoy_count = ((slot >> 52) & 0xFF) as usize;
    let decoy_trunc = ((slot >> 61) & 1) != 0;
    (offset, decoy_count, decoy_trunc)
}

/// Zero-copy decoy hit result from the lazy decoy minimizer table.
#[derive(Copy, Clone, Debug)]
pub enum DecoyLookup<'a> {
    Empty,
    Inline(PackedSeedHit),
    Postings {
        hits: &'a [PackedSeedHit],
        truncated: bool,
    },
}

impl<'a> DecoyLookup<'a> {
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[inline]
    pub fn len(&self) -> usize {
        match self {
            Self::Empty => 0,
            Self::Inline(_) => 1,
            Self::Postings { hits, .. } => hits.len(),
        }
    }

    #[inline]
    pub fn first(&self) -> Option<PackedSeedHit> {
        match *self {
            Self::Empty => None,
            Self::Inline(h) => Some(h),
            Self::Postings { hits, .. } => hits.first().copied(),
        }
    }
}

/// Zero-copy result of looking up a minimizer hash in `MmapIndex`.
#[derive(Copy, Clone, Debug)]
pub enum MinimizerLookup<'a> {
    /// Singleton CSG hit stored inline (zero posting-array access; `has_decoy` in bit 62).
    Inline {
        hit: PackedSeedHit,
        decoys: DecoyLookup<'a>,
    },
    /// Multi-CSG minimizer backed by CSG-only `min_postings[]`.
    Postings {
        csg: &'a [PackedSeedHit],
        decoys: DecoyLookup<'a>,
        csg_truncated: bool,
    },
}

/// Read a little-endian `u64` from 4 contiguous `u16` words (zero `unsafe`; compiles to one `LDR`).
#[inline]
pub fn read_u64_from_u16(buf: &[u16], off: usize) -> u64 {
    (buf[off] as u64)
        | ((buf[off + 1] as u64) << 16)
        | ((buf[off + 2] as u64) << 32)
        | ((buf[off + 3] as u64) << 48)
}

/// Read a little-endian `u32` from 2 contiguous `u16` words (zero `unsafe`; compiles to one `LDR`).
#[inline]
pub fn read_u32_from_u16(buf: &[u16], off: usize) -> u32 {
    (buf[off] as u32) | ((buf[off + 1] as u32) << 16)
}

/// Append a little-endian `u64` as 4 `u16` words.
#[inline]
pub fn write_u64_to_u16(dst: &mut Vec<u16>, v: u64) {
    dst.push(v as u16);
    dst.push((v >> 16) as u16);
    dst.push((v >> 32) as u16);
    dst.push((v >> 48) as u16);
}

/// Append a little-endian `u32` as 2 `u16` words.
#[inline]
pub fn write_u32_to_u16(dst: &mut Vec<u16>, v: u32) {
    dst.push(v as u16);
    dst.push((v >> 16) as u16);
}

/// Pre-sliced zero-copy view of the `.lidx v2` bucket-packed minimizer index.
#[derive(Copy, Clone)]
pub struct MinimizerTable<'a> {
    pub bucket_offsets: &'a [u32],
    /// Bucket-packed `[keys..., slots...]` in `u16` words:
    /// - `key_lo_u16 == true`: bucket `[lo..hi)` (len `n`) starts at `lo * 5`,
    ///   `[base .. base + n]` are sorted `u16` keys, `[base + n .. base + 5*n]` are `n` LE `u64` slots.
    /// - `key_lo_u16 == false`: bucket `[lo..hi)` (len `n`) starts at `lo * 6`,
    ///   `[base .. base + 2*n]` are sorted LE `u32` keys, `[base + 2*n .. base + 6*n]` are `n` LE `u64` slots.
    pub buckets: &'a [u16],
    pub postings: &'a [PackedSeedHit],
    pub key_lo_u16: bool,
}

#[inline]
fn bsearch_step_u16(slice: &[u16], idx: usize, target: u16) -> (&[u16], usize) {
    let len = slice.len();
    let half = len >> 1;
    let new_len = len - half;
    let cmp = slice[half] <= target;
    let next_slice = if cmp {
        &slice[half..]
    } else {
        &slice[..new_len]
    };
    let next_idx = if cmp { idx + half } else { idx };
    (next_slice, next_idx)
}

/// Branchless lower-bound search on a sorted slice of `u16` `key_lo` entries.
#[inline]
pub(crate) fn find_key_in_bucket_u16(keys: &[u16], target: u16) -> Option<usize> {
    if keys.is_empty() {
        return None;
    }
    let mut slice = keys;
    let mut idx = 0usize;
    while slice.len() > 64 {
        (slice, idx) = bsearch_step_u16(slice, idx, target);
    }
    (slice, idx) = bsearch_step_u16(slice, idx, target);
    (slice, idx) = bsearch_step_u16(slice, idx, target);
    (slice, idx) = bsearch_step_u16(slice, idx, target);
    (slice, idx) = bsearch_step_u16(slice, idx, target);
    (slice, idx) = bsearch_step_u16(slice, idx, target);
    (slice, idx) = bsearch_step_u16(slice, idx, target);
    if slice[0] == target {
        Some(idx)
    } else {
        None
    }
}

/// Branchless lower-bound search on `n` sorted LE `u32` keys stored in `buf[base .. base + 2*n]`.
#[inline]
pub(crate) fn find_key_in_bucket_u32_words(
    buf: &[u16],
    base: usize,
    n: usize,
    target: u32,
) -> Option<usize> {
    if n == 0 {
        return None;
    }
    let mut b = 0usize;
    let mut s = n;
    while s > 1 {
        let half = s >> 1;
        let mid = b + half;
        if read_u32_from_u16(buf, base + mid * 2) <= target {
            b = mid;
        }
        s -= half;
    }
    if read_u32_from_u16(buf, base + b * 2) == target {
        Some(b)
    } else {
        None
    }
}

impl<'a> MinimizerTable<'a> {
    /// Look up the raw 64-bit slot for `hash` in this bucket-packed table (CSG or Decoy).
    #[inline]
    pub fn lookup_raw_slot(&self, hash: u64) -> Option<u64> {
        if self.buckets.is_empty() {
            return None;
        }
        if self.key_lo_u16 {
            let bucket = (hash >> 16) as usize;
            let target = hash as u16;
            if bucket + 1 >= self.bucket_offsets.len() {
                return None;
            }
            let lo = self.bucket_offsets[bucket] as usize;
            let hi = self.bucket_offsets[bucket + 1] as usize;
            let n = hi - lo;
            if n == 0 {
                return None;
            }
            let base = lo * 5;
            let rel = find_key_in_bucket_u16(&self.buckets[base..base + n], target)?;
            Some(read_u64_from_u16(self.buckets, base + n + rel * 4))
        } else {
            let bucket = (hash >> 32) as usize;
            let target = hash as u32;
            if bucket + 1 >= self.bucket_offsets.len() {
                return None;
            }
            let lo = self.bucket_offsets[bucket] as usize;
            let hi = self.bucket_offsets[bucket + 1] as usize;
            let n = hi - lo;
            if n == 0 {
                return None;
            }
            let base = lo * 6;
            let rel = find_key_in_bucket_u32_words(self.buckets, base, n, target)?;
            Some(read_u64_from_u16(self.buckets, base + n * 2 + rel * 4))
        }
    }

    /// Decode a raw decoy slot from `DecoyMinBuckets` into a zero-copy `DecoyLookup`.
    #[inline]
    pub fn decode_decoy_slot(&self, slot: u64) -> DecoyLookup<'a> {
        if (slot >> 63) == 0 {
            DecoyLookup::Inline(PackedSeedHit(slot))
        } else {
            let (off, dec_cnt, dec_trunc) = unpack_decoy_multi_slot(slot);
            DecoyLookup::Postings {
                hits: &self.postings[off..off + dec_cnt],
                truncated: dec_trunc,
            }
        }
    }

    /// Look up decoy hits for `hash` in a decoy `MinimizerTable`.
    #[inline]
    pub fn lookup_decoy(&self, hash: u64) -> DecoyLookup<'a> {
        match self.lookup_raw_slot(hash) {
            Some(slot) => self.decode_decoy_slot(slot),
            None => DecoyLookup::Empty,
        }
    }
}

/// Complete owned section buffers before serializing to `.lidx` v2.
pub struct IndexBuffers {
    pub header: IndexHeader,
    pub string_pool: Vec<u8>,
    pub chroms: Vec<ChromRecord>,
    pub genes: Vec<GeneRecord>,
    pub gene_prefix_max_end: Vec<u32>,
    pub nodes: Vec<NodeRecord>,
    pub anno_junctions: Vec<AnnoJunctionRecord>,
    pub anno_junctions_by_dst: Vec<AnnoJunctionRecord>,
    pub node_tx_mask: Vec<u64>,
    pub transcripts: Vec<TranscriptRecord>,
    pub tx_nodes: Vec<u16>,
    pub tx_node_prefix_len: Vec<u32>,
    pub tx_expected_gc: Vec<f32>,
    pub csg_seq: Vec<u8>,
    pub min_bucket_offsets: Vec<u32>,
    pub min_buckets: Vec<u16>,
    pub min_postings: Vec<PackedSeedHit>,
    pub decoy_min_bucket_offsets: Vec<u32>,
    pub decoy_min_buckets: Vec<u16>,
    pub decoy_min_postings: Vec<PackedSeedHit>,
    pub decoys: Vec<DecoyRecord>,
    pub decoy_seq_2bit: Vec<u8>,
}

/// Canonical section order for `.lidx` v2 files.
pub const LIDX_SECTION_ORDER: [SectionTag; SectionTag::COUNT] = [
    SectionTag::StringPool,
    SectionTag::Chroms,
    SectionTag::Genes,
    SectionTag::GenePrefixMaxEnd,
    SectionTag::Nodes,
    SectionTag::AnnoJunctions,
    SectionTag::Transcripts,
    SectionTag::TxNodes,
    SectionTag::TxNodePrefixLen,
    SectionTag::TxExpectedGc,
    SectionTag::CsgSeq,
    SectionTag::MinBucketOffsets,
    SectionTag::MinBuckets,
    SectionTag::MinPostings,
    SectionTag::Decoys,
    SectionTag::DecoySeq2Bit,
    SectionTag::AnnoJunctionsByDst,
    SectionTag::NodeTxMask,
    SectionTag::DecoyMinBucketOffsets,
    SectionTag::DecoyMinBuckets,
    SectionTag::DecoyMinPostings,
];

/// Handle to a reserved section in `StreamingIndexWriter` that is filled incrementally
/// (possibly out-of-order relative to subsequent sections) with incremental CRC32.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub struct ReservedSection(usize);

struct SectionWriteState {
    tag: SectionTag,
    byte_offset: u64,
    expected_len: Option<u64>,
    written_len: u64,
    elem_count: u64,
    hasher: crc32fast::Hasher,
    finalized: bool,
}

/// Streaming 64-byte-aligned `.lidx` v2 writer with incremental per-section CRC32 and
/// seek-back header/table finalization.
///
/// Supports both sequential sections (`begin_section` / `write_active_bytes` / `end_section`
/// or `write_section_slice`) and fixed-length reserved sections (`reserve_section` /
/// `write_reserved_chunk` / `finish_reserved_section`) so large sections can be streamed in
/// bounded-memory batches without materializing all 21 sections simultaneously in RAM.
pub struct StreamingIndexWriter {
    path: PathBuf,
    writer: Option<BufWriter<File>>,
    states: Vec<SectionWriteState>,
    next_section_idx: usize,
    cur_alloc_offset: u64,
    file_pos: u64,
    active_section: Option<usize>,
    finished: bool,
}

impl Drop for StreamingIndexWriter {
    fn drop(&mut self) {
        if !self.finished {
            // Close the underlying file handle before unlinking (required on Windows).
            drop(self.writer.take());
            let _ = std::fs::remove_file(&self.path);
        }
    }
}

impl StreamingIndexWriter {
    pub fn create(path: &Path) -> Result<Self> {
        let file = File::create(path).map_err(|source| LangurError::IoPath {
            path: path.to_path_buf(),
            source,
        })?;
        let header_size = std::mem::size_of::<IndexHeader>() as u64;
        let table_size = (SectionTag::COUNT * std::mem::size_of::<SectionEntry>()) as u64;
        let data_start = align_up(header_size + table_size, SECTION_ALIGN);

        let mut states = Vec::with_capacity(SectionTag::COUNT);
        for tag in LIDX_SECTION_ORDER {
            states.push(SectionWriteState {
                tag,
                byte_offset: 0,
                expected_len: None,
                written_len: 0,
                elem_count: 0,
                hasher: crc32fast::Hasher::new(),
                finalized: false,
            });
        }

        let mut me = Self {
            path: path.to_path_buf(),
            writer: Some(BufWriter::with_capacity(1024 * 1024, file)),
            states,
            next_section_idx: 0,
            cur_alloc_offset: data_start,
            file_pos: data_start,
            active_section: None,
            finished: false,
        };

        let placeholder = vec![0u8; data_start as usize];
        me.writer_mut().write_all(&placeholder)?;
        Ok(me)
    }

    fn writer_mut(&mut self) -> &mut BufWriter<File> {
        self.writer
            .as_mut()
            .expect("StreamingIndexWriter file handle already closed")
    }

    fn seek_to(&mut self, pos: u64) -> Result<()> {
        if self.file_pos != pos {
            self.writer_mut().seek(SeekFrom::Start(pos))?;
            self.file_pos = pos;
        }
        Ok(())
    }

    pub fn begin_section(&mut self, tag: SectionTag) -> Result<()> {
        assert!(
            self.active_section.is_none(),
            "cannot begin section {tag:?} while another section is active"
        );
        let idx = self.next_section_idx;
        assert!(
            idx < SectionTag::COUNT && LIDX_SECTION_ORDER[idx] == tag,
            "unexpected section order: got {tag:?} at slot {idx}"
        );
        let offset = self.cur_alloc_offset;
        self.seek_to(offset)?;
        let st = &mut self.states[idx];
        st.byte_offset = offset;
        st.expected_len = None;
        st.written_len = 0;
        st.elem_count = 0;
        st.hasher = crc32fast::Hasher::new();
        st.finalized = false;
        self.active_section = Some(idx);
        Ok(())
    }

    pub fn write_active_bytes(&mut self, bytes: &[u8]) -> Result<()> {
        if bytes.is_empty() {
            return Ok(());
        }
        let idx = self
            .active_section
            .expect("write_active_bytes called without active section");
        self.writer_mut().write_all(bytes)?;
        let st = &mut self.states[idx];
        st.hasher.update(bytes);
        let len_u64 = bytes.len() as u64;
        st.written_len += len_u64;
        self.file_pos += len_u64;
        Ok(())
    }

    pub fn end_section(&mut self, elem_count: u64) -> Result<()> {
        let idx = self
            .active_section
            .take()
            .expect("end_section called without active section");
        let end_pos = self.states[idx].byte_offset + self.states[idx].written_len;
        let aligned_end = align_up(end_pos, SECTION_ALIGN);
        if aligned_end > end_pos {
            let zeros = [0u8; SECTION_ALIGN as usize];
            let pad = (aligned_end - end_pos) as usize;
            self.writer_mut().write_all(&zeros[..pad])?;
            self.file_pos += pad as u64;
        }
        let st = &mut self.states[idx];
        st.elem_count = elem_count;
        st.finalized = true;
        self.cur_alloc_offset = aligned_end;
        self.next_section_idx += 1;
        Ok(())
    }

    pub fn write_section_slice(
        &mut self,
        tag: SectionTag,
        bytes: &[u8],
        elem_count: u64,
    ) -> Result<()> {
        self.begin_section(tag)?;
        self.write_active_bytes(bytes)?;
        self.end_section(elem_count)
    }

    pub fn reserve_section(
        &mut self,
        tag: SectionTag,
        byte_len: u64,
        elem_count: u64,
    ) -> Result<ReservedSection> {
        assert!(
            self.active_section.is_none(),
            "cannot reserve section {tag:?} while another section is active"
        );
        let idx = self.next_section_idx;
        assert!(
            idx < SectionTag::COUNT && LIDX_SECTION_ORDER[idx] == tag,
            "unexpected section order: got {tag:?} at slot {idx}"
        );
        let offset = self.cur_alloc_offset;
        let st = &mut self.states[idx];
        st.byte_offset = offset;
        st.expected_len = Some(byte_len);
        st.written_len = 0;
        st.elem_count = elem_count;
        st.hasher = crc32fast::Hasher::new();
        st.finalized = false;
        self.cur_alloc_offset = align_up(offset + byte_len, SECTION_ALIGN);
        self.next_section_idx += 1;
        Ok(ReservedSection(idx))
    }

    pub fn write_reserved_chunk(&mut self, handle: ReservedSection, bytes: &[u8]) -> Result<()> {
        if bytes.is_empty() {
            return Ok(());
        }
        assert!(
            self.active_section.is_none(),
            "cannot write reserved section while a sequential section is active"
        );
        let idx = handle.0;
        let expected = self.states[idx]
            .expected_len
            .expect("write_reserved_chunk called on non-reserved section");
        let len_u64 = bytes.len() as u64;
        let written_before = self.states[idx].written_len;
        assert!(
            written_before + len_u64 <= expected,
            "reserved section {:?} overflow ({} + {} > {})",
            self.states[idx].tag,
            written_before,
            len_u64,
            expected
        );
        let target_pos = self.states[idx].byte_offset + written_before;
        self.seek_to(target_pos)?;
        self.writer_mut().write_all(bytes)?;
        let st = &mut self.states[idx];
        st.hasher.update(bytes);
        st.written_len += len_u64;
        self.file_pos += len_u64;
        Ok(())
    }

    pub fn finish_reserved_section(&mut self, handle: ReservedSection) -> Result<()> {
        assert!(
            self.active_section.is_none(),
            "cannot finish reserved section while a sequential section is active"
        );
        let idx = handle.0;
        let expected = self.states[idx]
            .expected_len
            .expect("finish_reserved_section called on non-reserved section");
        let written = self.states[idx].written_len;
        assert!(
            written == expected,
            "reserved section {:?} underflow ({} != {})",
            self.states[idx].tag,
            written,
            expected
        );
        let end_pos = self.states[idx].byte_offset + written;
        let aligned_end = align_up(end_pos, SECTION_ALIGN);
        if aligned_end > end_pos {
            self.seek_to(end_pos)?;
            let zeros = [0u8; SECTION_ALIGN as usize];
            let pad = (aligned_end - end_pos) as usize;
            self.writer_mut().write_all(&zeros[..pad])?;
            self.file_pos += pad as u64;
        }
        self.states[idx].finalized = true;
        Ok(())
    }

    pub fn finish(mut self, mut header: IndexHeader) -> Result<u64> {
        assert!(
            self.active_section.is_none(),
            "cannot finish StreamingIndexWriter with an active section"
        );
        assert_eq!(
            self.next_section_idx,
            SectionTag::COUNT,
            "cannot finish StreamingIndexWriter before all sections are written"
        );
        let mut entries = [SectionEntry::zeroed(); SectionTag::COUNT];
        for (i, st) in self.states.iter().enumerate() {
            assert!(
                st.finalized,
                "section {:?} was not finalized before finish()",
                st.tag
            );
            entries[i] = SectionEntry {
                tag: st.tag as u32,
                crc32: st.hasher.clone().finalize(),
                byte_offset: st.byte_offset,
                byte_len: st.written_len,
                elem_count: st.elem_count,
            };
        }

        header.magic = LIDX_MAGIC;
        header.format_version = LIDX_VERSION;
        header.flags |= FLAG_HAS_SECTION_CRC32;
        header.section_count = SectionTag::COUNT as u16;
        header.header_crc32 = 0;

        let mut hasher = crc32fast::Hasher::new();
        hasher.update(bytemuck::bytes_of(&header));
        hasher.update(bytemuck::cast_slice(&entries));
        header.header_crc32 = hasher.finalize();

        self.seek_to(0)?;
        self.writer_mut().write_all(bytemuck::bytes_of(&header))?;
        self.writer_mut().write_all(bytemuck::cast_slice(&entries))?;
        self.writer_mut().flush()?;
        self.finished = true;
        Ok(self.cur_alloc_offset)
    }
}

/// Write an `IndexBuffers` payload to a 64-byte-aligned `.lidx` v2 file with parallel per-section CRC32.
pub fn write_index_file(path: &Path, buffers: &IndexBuffers) -> Result<u64> {
    let file = File::create(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut w = BufWriter::with_capacity(4 * 1024 * 1024, file);

    let sections_data: [(SectionTag, &[u8], u64); SectionTag::COUNT] = [
        (SectionTag::StringPool, &buffers.string_pool, buffers.string_pool.len() as u64),
        (SectionTag::Chroms, bytemuck::cast_slice(&buffers.chroms), buffers.chroms.len() as u64),
        (SectionTag::Genes, bytemuck::cast_slice(&buffers.genes), buffers.genes.len() as u64),
        (SectionTag::GenePrefixMaxEnd, bytemuck::cast_slice(&buffers.gene_prefix_max_end), buffers.gene_prefix_max_end.len() as u64),
        (SectionTag::Nodes, bytemuck::cast_slice(&buffers.nodes), buffers.nodes.len() as u64),
        (SectionTag::AnnoJunctions, bytemuck::cast_slice(&buffers.anno_junctions), buffers.anno_junctions.len() as u64),
        (SectionTag::Transcripts, bytemuck::cast_slice(&buffers.transcripts), buffers.transcripts.len() as u64),
        (SectionTag::TxNodes, bytemuck::cast_slice(&buffers.tx_nodes), buffers.tx_nodes.len() as u64),
        (SectionTag::TxNodePrefixLen, bytemuck::cast_slice(&buffers.tx_node_prefix_len), buffers.tx_node_prefix_len.len() as u64),
        (SectionTag::TxExpectedGc, bytemuck::cast_slice(&buffers.tx_expected_gc), buffers.tx_expected_gc.len() as u64),
        (SectionTag::CsgSeq, &buffers.csg_seq, buffers.csg_seq.len() as u64),
        (SectionTag::MinBucketOffsets, bytemuck::cast_slice(&buffers.min_bucket_offsets), buffers.min_bucket_offsets.len() as u64),
        (SectionTag::MinBuckets, bytemuck::cast_slice(&buffers.min_buckets), buffers.min_buckets.len() as u64),
        (SectionTag::MinPostings, bytemuck::cast_slice(&buffers.min_postings), buffers.min_postings.len() as u64),
        (SectionTag::Decoys, bytemuck::cast_slice(&buffers.decoys), buffers.decoys.len() as u64),
        (SectionTag::DecoySeq2Bit, &buffers.decoy_seq_2bit, buffers.decoy_seq_2bit.len() as u64),
        (SectionTag::AnnoJunctionsByDst, bytemuck::cast_slice(&buffers.anno_junctions_by_dst), buffers.anno_junctions_by_dst.len() as u64),
        (SectionTag::NodeTxMask, bytemuck::cast_slice(&buffers.node_tx_mask), buffers.node_tx_mask.len() as u64),
        (SectionTag::DecoyMinBucketOffsets, bytemuck::cast_slice(&buffers.decoy_min_bucket_offsets), buffers.decoy_min_bucket_offsets.len() as u64),
        (SectionTag::DecoyMinBuckets, bytemuck::cast_slice(&buffers.decoy_min_buckets), buffers.decoy_min_buckets.len() as u64),
        (SectionTag::DecoyMinPostings, bytemuck::cast_slice(&buffers.decoy_min_postings), buffers.decoy_min_postings.len() as u64),
    ];

    // Compute per-section CRC32s concurrently across cores (hashes ~1 GB in ~15 ms).
    let section_crcs: Vec<u32> = sections_data
        .par_iter()
        .map(|&(_, bytes, _)| crc32fast::hash(bytes))
        .collect();

    let header_size = std::mem::size_of::<IndexHeader>() as u64;
    let table_size = (sections_data.len() * std::mem::size_of::<SectionEntry>()) as u64;
    let mut cur_offset = align_up(header_size + table_size, SECTION_ALIGN);

    let mut entries = Vec::with_capacity(sections_data.len());
    for (&(tag, bytes, elem_count), &crc32) in sections_data.iter().zip(section_crcs.iter()) {
        entries.push(SectionEntry {
            tag: tag as u32,
            crc32,
            byte_offset: cur_offset,
            byte_len: bytes.len() as u64,
            elem_count,
        });
        cur_offset = align_up(cur_offset + bytes.len() as u64, SECTION_ALIGN);
    }

    let zeros = [0u8; SECTION_ALIGN as usize];

    let mut header = buffers.header;
    header.magic = LIDX_MAGIC;
    header.format_version = LIDX_VERSION;
    header.flags |= FLAG_HAS_SECTION_CRC32;
    header.section_count = entries.len() as u16;
    header.header_crc32 = 0;

    let mut hasher = crc32fast::Hasher::new();
    hasher.update(bytemuck::bytes_of(&header));
    hasher.update(bytemuck::cast_slice(&entries));
    header.header_crc32 = hasher.finalize();

    w.write_all(bytemuck::bytes_of(&header))?;
    w.write_all(bytemuck::cast_slice(&entries))?;
    let mut pos = header_size + table_size;

    for (entry, &(_, bytes, _)) in entries.iter().zip(sections_data.iter()) {
        if entry.byte_offset > pos {
            let pad = (entry.byte_offset - pos) as usize;
            w.write_all(&zeros[..pad])?;
            pos += pad as u64;
        }
        w.write_all(bytes)?;
        pos += bytes.len() as u64;
    }

    let final_len = align_up(pos, SECTION_ALIGN);
    if final_len > pos {
        let pad = (final_len - pos) as usize;
        w.write_all(&zeros[..pad])?;
        pos = final_len;
    }
    w.flush()?;
    Ok(pos)
}

#[inline]
const fn align_up(v: u64, align: u64) -> u64 {
    (v + align - 1) & !(align - 1)
}

/// Zero-copy memory-mapped `.lidx` v2 index handle.
pub struct MmapIndex {
    mmap: Mmap,
    header: IndexHeader,
    sections: [SectionEntry; SectionTag::COUNT + 1], // indexed by SectionTag as usize (1..=21)
    decoys_enabled: bool,
}

impl MmapIndex {
    /// Open and validate a `.lidx` v2 file via `mmap`, verifying all section CRC32s in parallel.
    pub fn open(path: &Path) -> Result<Self> {
        Self::open_impl(path, true)
    }

    /// Open a `.lidx` v2 file skipping CRC32 verification, structural validation, and page-faulting
    /// of all 5 decoy sections (`Decoys`, `DecoySeq2Bit`, `DecoyMinBucketOffsets`, `DecoyMinBuckets`,
    /// `DecoyMinPostings`). All decoy accessors return empty views when opened this way.
    /// Ideal for `langur discover`, `delta`, and `annotate`, avoiding ~550 MiB of unnecessary
    /// cold disk I/O and RSS.
    pub fn open_no_decoys(path: &Path) -> Result<Self> {
        Self::open_impl(path, false)
    }

    /// Returns `true` iff this handle validated and exposes the 5 decoy sections (opened via `open`).
    #[inline]
    pub fn decoys_enabled(&self) -> bool {
        self.decoys_enabled
    }

    fn open_impl(path: &Path, verify_decoys: bool) -> Result<Self> {
        let file = File::open(path).map_err(|source| LangurError::IoPath {
            path: path.to_path_buf(),
            source,
        })?;
        // Check minimum size before mmap so 0-byte files portably return InvalidIndex (never EINVAL).
        let file_len = file
            .metadata()
            .map_err(|source| LangurError::IoPath {
                path: path.to_path_buf(),
                source,
            })?
            .len();
        if file_len < (std::mem::size_of::<IndexHeader>() as u64) {
            return Err(LangurError::InvalidIndex(
                "file smaller than IndexHeader".into(),
            ));
        }
        // SAFETY: `.lidx` index files are immutable read-only artifacts once built;
        // magic bytes, header version, section bounds, and CRC32s are validated immediately in `from_mmap`.
        #[allow(unsafe_code)]
        let mmap = unsafe { Mmap::map(&file)? };
        Self::from_mmap(mmap, verify_decoys)
    }

    fn from_mmap(mmap: Mmap, verify_decoys: bool) -> Result<Self> {
        let hdr_len = std::mem::size_of::<IndexHeader>();
        if mmap.len() < hdr_len {
            return Err(LangurError::InvalidIndex("file smaller than IndexHeader".into()));
        }
        let header: IndexHeader = *bytemuck::try_from_bytes(&mmap[..hdr_len])
            .map_err(|e| LangurError::InvalidIndex(format!("header alignment/size error: {e}")))?;

        if header.magic != LIDX_MAGIC && header.magic != LEGACY_LIDX_MAGIC {
            return Err(LangurError::InvalidIndex(
                "invalid magic bytes (expected LANGUR01)".into(),
            ));
        }
        if header.format_version != LIDX_VERSION {
            return Err(LangurError::InvalidIndex(format!(
                "unsupported format version {} (expected {})",
                header.format_version, LIDX_VERSION
            )));
        }

        let sec_count = header.section_count as usize;
        let table_bytes = sec_count
            .checked_mul(std::mem::size_of::<SectionEntry>())
            .ok_or_else(|| LangurError::InvalidIndex("section table size overflow".into()))?;
        let hdr_and_table = hdr_len
            .checked_add(table_bytes)
            .ok_or_else(|| LangurError::InvalidIndex("header+table size overflow".into()))?;
        if mmap.len() < hdr_and_table {
            return Err(LangurError::InvalidIndex("truncated section table".into()));
        }
        let table_slice: &[SectionEntry] =
            bytemuck::try_cast_slice(&mmap[hdr_len..hdr_and_table])
                .map_err(|e| LangurError::InvalidIndex(format!("section table cast error: {e}")))?;

        // Verify header + section table CRC32
        let mut hdr_zero_crc = header;
        hdr_zero_crc.header_crc32 = 0;
        let mut hasher = crc32fast::Hasher::new();
        hasher.update(bytemuck::bytes_of(&hdr_zero_crc));
        hasher.update(bytemuck::cast_slice(table_slice));
        let computed = hasher.finalize();
        if computed != header.header_crc32 {
            return Err(LangurError::InvalidIndex(format!(
                "header CRC32 mismatch (expected {:#010x}, got {:#010x})",
                header.header_crc32, computed
            )));
        }

        let min_section_off = align_up(hdr_and_table as u64, SECTION_ALIGN);
        let file_len_u64 = mmap.len() as u64;
        let mut max_section_end = min_section_off;
        let mut sections = [SectionEntry::zeroed(); SectionTag::COUNT + 1];
        let mut seen_tags = [false; SectionTag::COUNT + 1];

        for entry in table_slice {
            if entry.byte_offset % SECTION_ALIGN != 0 {
                return Err(LangurError::InvalidIndex(format!(
                    "section tag {} offset {} is not {}-byte aligned",
                    entry.tag, entry.byte_offset, SECTION_ALIGN
                )));
            }
            if entry.byte_offset < min_section_off {
                return Err(LangurError::InvalidIndex(format!(
                    "section tag {} offset {} overlaps header/section table (< {})",
                    entry.tag, entry.byte_offset, min_section_off
                )));
            }
            let end = entry
                .byte_offset
                .checked_add(entry.byte_len)
                .ok_or_else(|| LangurError::InvalidIndex("section length overflow".into()))?;
            if end > file_len_u64 {
                return Err(LangurError::InvalidIndex(format!(
                    "section tag {} extends past EOF ({} > {})",
                    entry.tag, end, file_len_u64
                )));
            }
            let Some(tag) = SectionTag::from_u32(entry.tag) else {
                return Err(LangurError::InvalidIndex(format!(
                    "unknown section tag {}",
                    entry.tag
                )));
            };
            if seen_tags[tag as usize] {
                return Err(LangurError::InvalidIndex(format!(
                    "duplicate section tag {:?}",
                    tag
                )));
            }
            seen_tags[tag as usize] = true;
            sections[tag as usize] = *entry;
            if end > max_section_end {
                max_section_end = end;
            }
        }

        for (tag_idx, &seen) in seen_tags.iter().enumerate().skip(1) {
            if !seen {
                return Err(LangurError::InvalidIndex(format!(
                    "missing required section tag {tag_idx}"
                )));
            }
        }

        // Reject trailing garbage beyond the final 64-byte-aligned section end
        let expected_eof = align_up(max_section_end, SECTION_ALIGN);
        if file_len_u64 != expected_eof {
            return Err(LangurError::InvalidIndex(format!(
                "unexpected file length {} (expected {} aligned bytes; possible trailing garbage)",
                file_len_u64, expected_eof
            )));
        }

        // Verify all alignment padding bytes between header/table and sections are strictly zero
        // (catches single-byte bit-flips even in inter-section padding at ~20 ns cost).
        let mut sorted_spans: [(u64, u64); SectionTag::COUNT] = [(0, 0); SectionTag::COUNT];
        for (i, entry) in sections[1..].iter().enumerate() {
            sorted_spans[i] = (entry.byte_offset, entry.byte_offset + entry.byte_len);
        }
        sorted_spans.sort_unstable();
        let mut pad_pos = hdr_and_table as u64;
        for &(sec_s, sec_e) in &sorted_spans {
            if sec_s < pad_pos {
                return Err(LangurError::InvalidIndex(
                    "overlapping section byte ranges".into(),
                ));
            }
            if mmap[pad_pos as usize..sec_s as usize]
                .iter()
                .any(|&b| b != 0)
            {
                return Err(LangurError::InvalidIndex(
                    "corrupt non-zero alignment padding byte".into(),
                ));
            }
            pad_pos = sec_e;
        }
        if mmap[pad_pos as usize..expected_eof as usize]
            .iter()
            .any(|&b| b != 0)
        {
            return Err(LangurError::InvalidIndex(
                "corrupt non-zero trailing alignment padding byte".into(),
            ));
        }

        // Require and verify per-section CRC32s in parallel (skipping all 5 decoy sections if `!verify_decoys`)
        if (header.flags & FLAG_HAS_SECTION_CRC32) == 0 {
            return Err(LangurError::InvalidIndex(
                "missing required FLAG_HAS_SECTION_CRC32 on .lidx v2".into(),
            ));
        }
        let crc_err: Option<(u32, u32, u32)> = sections[1..]
            .par_iter()
            .find_map_any(|entry| {
                if !verify_decoys && SectionTag::is_decoy_section(entry.tag) {
                    return None;
                }
                let s = entry.byte_offset as usize;
                let len = entry.byte_len as usize;
                let got = crc32fast::hash(&mmap[s..s + len]);
                if got != entry.crc32 {
                    Some((entry.tag, entry.crc32, got))
                } else {
                    None
                }
            });
        if let Some((tag, exp, got)) = crc_err {
            return Err(LangurError::InvalidIndex(format!(
                "section {tag} CRC32 mismatch (expected {exp:#010x}, got {got:#010x})"
            )));
        }

        // Validate basic header parameters
        if header.minimizer_k < 3 || header.minimizer_k > 31 || header.minimizer_k.is_multiple_of(2)
        {
            return Err(LangurError::InvalidIndex(format!(
                "invalid minimizer_k {}",
                header.minimizer_k
            )));
        }
        if header.minimizer_w == 0 || header.minimizer_w > 64 {
            return Err(LangurError::InvalidIndex(format!(
                "invalid minimizer_w {}",
                header.minimizer_w
            )));
        }
        if header.min_bucket_bits > 30 {
            return Err(LangurError::InvalidIndex(format!(
                "invalid min_bucket_bits {}",
                header.min_bucket_bits
            )));
        }

        let idx = Self {
            mmap,
            header,
            sections,
            decoys_enabled: verify_decoys,
        };

        // Validate every typed section casts cleanly via bytemuck and matches elem_count
        let chroms = idx.try_slice_checked::<ChromRecord>(SectionTag::Chroms)?;
        let genes = idx.try_slice_checked::<GeneRecord>(SectionTag::Genes)?;
        let pmax = idx.try_slice_checked::<u32>(SectionTag::GenePrefixMaxEnd)?;
        let _nodes = idx.try_slice_checked::<NodeRecord>(SectionTag::Nodes)?;
        let _jncs = idx.try_slice_checked::<AnnoJunctionRecord>(SectionTag::AnnoJunctions)?;
        let _jncs_dst =
            idx.try_slice_checked::<AnnoJunctionRecord>(SectionTag::AnnoJunctionsByDst)?;
        let node_tx_mask = idx.try_slice_checked::<u64>(SectionTag::NodeTxMask)?;
        let txs = idx.try_slice_checked::<TranscriptRecord>(SectionTag::Transcripts)?;
        let tx_nodes = idx.try_slice_checked::<u16>(SectionTag::TxNodes)?;
        let tx_pref = idx.try_slice_checked::<u32>(SectionTag::TxNodePrefixLen)?;
        let tx_gc = idx.try_slice_checked::<f32>(SectionTag::TxExpectedGc)?;
        let bucket_offs = idx.try_slice_checked::<u32>(SectionTag::MinBucketOffsets)?;
        let min_buckets = idx.try_slice_checked::<u16>(SectionTag::MinBuckets)?;
        let _postings = idx.try_slice_checked::<PackedSeedHit>(SectionTag::MinPostings)?;
        let _decoys = idx.try_slice_checked::<DecoyRecord>(SectionTag::Decoys)?;
        let decoy_bucket_offs =
            idx.try_slice_checked::<u32>(SectionTag::DecoyMinBucketOffsets)?;
        let decoy_min_buckets = idx.try_slice_checked::<u16>(SectionTag::DecoyMinBuckets)?;
        let decoy_postings = idx.try_slice_checked::<PackedSeedHit>(SectionTag::DecoyMinPostings)?;

        let words_per_entry = if idx.key_lo_is_u16() { 5usize } else { 6usize };
        let expected_bucket_words = (header.num_min_keys as usize)
            .checked_mul(words_per_entry)
            .ok_or_else(|| LangurError::InvalidIndex("min_buckets size overflow".into()))?;

        if chroms.len() != header.num_chroms as usize
            || genes.len() != header.num_genes as usize
            || genes.len() != pmax.len()
            || _nodes.len() != header.num_nodes as usize
            || txs.len() != header.num_transcripts as usize
            || _jncs.len() != header.num_anno_junctions as usize
            || _jncs.len() != _jncs_dst.len()
            || _nodes.len() != node_tx_mask.len()
            || tx_nodes.len() != tx_pref.len()
            || min_buckets.len() != expected_bucket_words
            || (idx.csg_seq().len() as u64) != header.csg_seq_len
            || _decoys.len() != header.num_decoys as usize
            || (_postings.len() as u64).saturating_add(decoy_postings.len() as u64)
                != header.num_min_postings
        {
            return Err(LangurError::InvalidIndex(
                "inconsistent section element counts vs header".into(),
            ));
        }
        let expected_buckets = (1usize << (header.min_bucket_bits as usize)) + 1;
        if bucket_offs.len() != expected_buckets {
            return Err(LangurError::InvalidIndex(format!(
                "min_bucket_offsets length {} != expected {}",
                bucket_offs.len(),
                expected_buckets
            )));
        }
        let expected_gc_len = txs
            .len()
            .checked_mul(header.gc_bins as usize)
            .ok_or_else(|| LangurError::InvalidIndex("tx_expected_gc size overflow".into()))?;
        if tx_gc.len() != expected_gc_len {
            return Err(LangurError::InvalidIndex(format!(
                "tx_expected_gc length {} != expected {}",
                tx_gc.len(),
                expected_gc_len
            )));
        }

        // Validate cross-table slice bounds so no accessor can panic on a crafted index
        let pool_len = idx.string_pool().len();
        let check_str = |s: StrRef| -> Result<()> {
            let end = (s.offset as usize)
                .checked_add(s.len as usize)
                .ok_or_else(|| LangurError::InvalidIndex("StrRef offset+len overflow".into()))?;
            if end > pool_len {
                return Err(LangurError::InvalidIndex("StrRef out of string pool bounds".into()));
            }
            Ok(())
        };
        for c in chroms {
            check_str(c.name)?;
            let end = (c.first_gene as usize)
                .checked_add(c.num_genes as usize)
                .ok_or_else(|| LangurError::InvalidIndex("ChromRecord gene range overflow".into()))?;
            if end > genes.len() {
                return Err(LangurError::InvalidIndex("ChromRecord gene range OOB".into()));
            }
        }
        let n_nodes = _nodes.len();
        let n_jncs = _jncs.len();
        let csg_len = idx.csg_seq().len();
        for g in genes {
            check_str(g.gene_id)?;
            check_str(g.gene_name)?;
            if (g.chrom_id as usize) >= chroms.len() {
                return Err(LangurError::InvalidIndex("GeneRecord chrom_id OOB".into()));
            }
            let node_end = (g.node_offset as usize)
                .checked_add(g.num_nodes as usize)
                .ok_or_else(|| LangurError::InvalidIndex("GeneRecord node range overflow".into()))?;
            let tx_end = (g.tx_offset as usize)
                .checked_add(g.num_tx as usize)
                .ok_or_else(|| LangurError::InvalidIndex("GeneRecord tx range overflow".into()))?;
            let jnc_end = (g.anno_jnc_offset as usize)
                .checked_add(g.num_anno_jnc as usize)
                .ok_or_else(|| LangurError::InvalidIndex("GeneRecord jnc range overflow".into()))?;
            let seq_end = (g.seq_offset as usize)
                .checked_add(g.seq_len as usize)
                .ok_or_else(|| LangurError::InvalidIndex("GeneRecord seq range overflow".into()))?;
            if node_end > n_nodes || tx_end > txs.len() || jnc_end > n_jncs || seq_end > csg_len {
                return Err(LangurError::InvalidIndex("GeneRecord sub-slice OOB".into()));
            }
            for nd in &_nodes[g.node_offset as usize..node_end] {
                if nd.acceptor_flank_len > 16 || nd.donor_flank_len > 16 {
                    return Err(LangurError::InvalidIndex(
                        "NodeRecord flank_len exceeds 16 bp".into(),
                    ));
                }
                let nd_end = (nd.gene_seq_offset as usize)
                    .checked_add(nd.len as usize)
                    .ok_or_else(|| LangurError::InvalidIndex("NodeRecord seq range overflow".into()))?;
                if nd_end > g.seq_len as usize {
                    return Err(LangurError::InvalidIndex(
                        "NodeRecord gene_seq_offset+len exceeds gene seq_len".into(),
                    ));
                }
            }
            let valid_tx_bits: u64 = if g.num_tx == 0 || g.num_tx > 64 {
                0
            } else if g.num_tx == 64 {
                u64::MAX
            } else {
                (1u64 << g.num_tx) - 1
            };
            for &mask in &node_tx_mask[g.node_offset as usize..node_end] {
                if (mask & !valid_tx_bits) != 0 {
                    return Err(LangurError::InvalidIndex(
                        "NodeTxMask has bit set outside gene's 0..num_tx range".into(),
                    ));
                }
            }
            let gene_jncs = &_jncs[g.anno_jnc_offset as usize..jnc_end];
            for j in gene_jncs {
                if (j.src_node as u32) >= g.num_nodes || (j.dst_node as u32) >= g.num_nodes {
                    return Err(LangurError::InvalidIndex(
                        "AnnoJunctionRecord node index OOB".into(),
                    ));
                }
            }
            for win in gene_jncs.windows(2) {
                if (win[0].src_node, win[0].dst_node) > (win[1].src_node, win[1].dst_node) {
                    return Err(LangurError::InvalidIndex(
                        "AnnoJunctions not sorted by (src_node, dst_node)".into(),
                    ));
                }
            }
            let gene_jncs_dst = &_jncs_dst[g.anno_jnc_offset as usize..jnc_end];
            for j in gene_jncs_dst {
                if (j.src_node as u32) >= g.num_nodes || (j.dst_node as u32) >= g.num_nodes {
                    return Err(LangurError::InvalidIndex(
                        "AnnoJunctionsByDst node index OOB".into(),
                    ));
                }
            }
            for win in gene_jncs_dst.windows(2) {
                if (win[0].dst_node, win[0].src_node) > (win[1].dst_node, win[1].src_node) {
                    return Err(LangurError::InvalidIndex(
                        "AnnoJunctionsByDst not sorted by (dst_node, src_node)".into(),
                    ));
                }
            }
        }
        for t in txs {
            check_str(t.tx_id)?;
            if (t.gene_id as usize) >= genes.len() {
                return Err(LangurError::InvalidIndex("TranscriptRecord gene_id OOB".into()));
            }
            let tn_end = (t.tx_node_offset as usize)
                .checked_add(t.num_nodes as usize)
                .ok_or_else(|| {
                    LangurError::InvalidIndex("TranscriptRecord tx_node range overflow".into())
                })?;
            if tn_end > tx_nodes.len() {
                return Err(LangurError::InvalidIndex(
                    "TranscriptRecord sub-slice OOB".into(),
                ));
            }
            let g_num_nodes = genes[t.gene_id as usize].num_nodes;
            for &nid in &tx_nodes[t.tx_node_offset as usize..tn_end] {
                if (nid as u32) >= g_num_nodes {
                    return Err(LangurError::InvalidIndex(
                        "TranscriptRecord tx_node index OOB".into(),
                    ));
                }
            }
        }
        // Validate min_bucket_offsets monotonicity and bounds against header.num_min_keys
        if bucket_offs.first().copied().unwrap_or(0) != 0 {
            return Err(LangurError::InvalidIndex(
                "min_bucket_offsets[0] must be 0".into(),
            ));
        }
        for win in bucket_offs.windows(2) {
            if win[0] > win[1] {
                return Err(LangurError::InvalidIndex(
                    "min_bucket_offsets is not monotonically non-decreasing".into(),
                ));
            }
        }
        if bucket_offs.last().copied().unwrap_or(0) as u64 != header.num_min_keys {
            return Err(LangurError::InvalidIndex(
                "min_bucket_offsets final offset != num_min_keys".into(),
            ));
        }
        // Validate every multi-hit CSG minimizer slot posting range in parallel across bucket chunks
        let n_postings = _postings.len();
        let key_words = if idx.key_lo_is_u16() { 1usize } else { 2usize };
        let num_buckets = bucket_offs.len() - 1;
        let bad_slot = (0..num_buckets)
            .into_par_iter()
            .chunks(16_384)
            .any(|chunk| {
                for b in chunk {
                    let lo = bucket_offs[b] as usize;
                    let hi = bucket_offs[b + 1] as usize;
                    let n = hi - lo;
                    if n == 0 {
                        continue;
                    }
                    let slot_base = lo * words_per_entry + n * key_words;
                    for rel in 0..n {
                        let slot = read_u64_from_u16(min_buckets, slot_base + rel * 4);
                        if (slot >> 63) != 0 {
                            let (off, n_csg, _, _) = unpack_csg_multi_slot(slot);
                            let Some(end) = off.checked_add(n_csg) else {
                                return true;
                            };
                            if end > n_postings {
                                return true;
                            }
                        }
                    }
                }
                false
            });
        if bad_slot {
            return Err(LangurError::InvalidIndex(
                "min_buckets posting range exceeds min_postings".into(),
            ));
        }
        // Validate decoy minimizer table and DecoyRecord byte slices (skipped when `!verify_decoys`)
        if verify_decoys {
            if !decoy_bucket_offs.is_empty() {
                if decoy_bucket_offs.len() != expected_buckets
                    || decoy_bucket_offs[0] != 0
                {
                    return Err(LangurError::InvalidIndex(
                        "invalid decoy_min_bucket_offsets length/start".into(),
                    ));
                }
                for win in decoy_bucket_offs.windows(2) {
                    if win[0] > win[1] {
                        return Err(LangurError::InvalidIndex(
                            "decoy_min_bucket_offsets is not monotonically non-decreasing".into(),
                        ));
                    }
                }
                let dec_keys = decoy_bucket_offs.last().copied().unwrap_or(0) as usize;
                let expected_dec_words = dec_keys
                    .checked_mul(words_per_entry)
                    .ok_or_else(|| LangurError::InvalidIndex("decoy_min_buckets overflow".into()))?;
                if decoy_min_buckets.len() != expected_dec_words {
                    return Err(LangurError::InvalidIndex(
                        "decoy_min_buckets length mismatch".into(),
                    ));
                }
                let n_dec_post = decoy_postings.len();
                let bad_dec_slot = (0..num_buckets)
                    .into_par_iter()
                    .chunks(16_384)
                    .any(|chunk| {
                        for b in chunk {
                            let lo = decoy_bucket_offs[b] as usize;
                            let hi = decoy_bucket_offs[b + 1] as usize;
                            let n = hi - lo;
                            if n == 0 {
                                continue;
                            }
                            let slot_base = lo * words_per_entry + n * key_words;
                            for rel in 0..n {
                                let slot =
                                    read_u64_from_u16(decoy_min_buckets, slot_base + rel * 4);
                                if (slot >> 63) != 0 {
                                    let (off, n_dec, _) = unpack_decoy_multi_slot(slot);
                                    let Some(end) = off.checked_add(n_dec) else {
                                        return true;
                                    };
                                    if end > n_dec_post {
                                        return true;
                                    }
                                }
                            }
                        }
                        false
                    });
                if bad_dec_slot {
                    return Err(LangurError::InvalidIndex(
                        "decoy_min_buckets posting range exceeds decoy_min_postings".into(),
                    ));
                }
            } else if !decoy_min_buckets.is_empty() || !decoy_postings.is_empty() {
                return Err(LangurError::InvalidIndex(
                    "non-empty decoy minimizer data with empty decoy_min_bucket_offsets".into(),
                ));
            }
            let decoy_bytes_len = idx.decoy_seq_2bit().len();
            let bad_decoy = _decoys.par_chunks(16_384).any(|chunk| {
                for d in chunk {
                    let need_bytes = (d.seq_len as usize).div_ceil(4);
                    let Some(end) = (d.seq_byte_offset as usize).checked_add(need_bytes) else {
                        return true;
                    };
                    let base_end_ok = (d.seq_byte_offset as usize)
                        .checked_mul(4)
                        .and_then(|b| b.checked_add(d.seq_len as usize))
                        .is_some();
                    if end > decoy_bytes_len || !base_end_ok {
                        return true;
                    }
                }
                false
            });
            if bad_decoy {
                return Err(LangurError::InvalidIndex(
                    "DecoyRecord seq_byte_offset+len exceeds decoy_seq_2bit".into(),
                ));
            }
        }

        Ok(idx)
    }

    fn try_slice_checked<T: Pod>(&self, tag: SectionTag) -> Result<&[T]> {
        let s = self.try_slice::<T>(tag)?;
        let expected = self.sections[tag as usize].elem_count;
        if (s.len() as u64) != expected {
            return Err(LangurError::InvalidIndex(format!(
                "section {:?} element count {} != declared {}",
                tag,
                s.len(),
                expected
            )));
        }
        Ok(s)
    }

    #[inline]
    fn raw_section(&self, tag: SectionTag) -> &[u8] {
        let e = self.sections[tag as usize];
        let s = e.byte_offset as usize;
        let len = e.byte_len as usize;
        &self.mmap[s..s + len]
    }

    fn try_slice<T: Pod>(&self, tag: SectionTag) -> Result<&[T]> {
        bytemuck::try_cast_slice(self.raw_section(tag))
            .map_err(|e| LangurError::InvalidIndex(format!("section {:?} cast failed: {e}", tag)))
    }

    #[inline]
    fn slice<T: Pod>(&self, tag: SectionTag) -> &[T] {
        bytemuck::cast_slice(self.raw_section(tag))
    }

    #[inline]
    pub fn header(&self) -> &IndexHeader {
        &self.header
    }

    #[inline]
    pub fn file_size_bytes(&self) -> usize {
        self.mmap.len()
    }

    #[inline]
    pub fn key_lo_is_u16(&self) -> bool {
        (self.header.flags & FLAG_KEY_LO_U16) != 0
    }

    #[inline]
    pub fn key_lo_bits(&self) -> u32 {
        if self.key_lo_is_u16() {
            16
        } else {
            32
        }
    }

    #[inline]
    pub fn hash_bits(&self) -> u32 {
        (self.header.min_bucket_bits as u32) + self.key_lo_bits()
    }

    #[inline]
    pub fn string_pool(&self) -> &[u8] {
        self.raw_section(SectionTag::StringPool)
    }

    #[inline]
    pub fn get_str(&self, s: StrRef) -> &str {
        let pool = self.string_pool();
        let start = s.offset as usize;
        let end = start + (s.len as usize);
        std::str::from_utf8(&pool[start..end]).unwrap_or("")
    }

    /// Build a `gene_id -> gene_name` lookup table from `GeneRecord` in `< 1 ms` via mmap.
    pub fn gene_name_map(&self) -> rustc_hash::FxHashMap<String, String> {
        let genes = self.genes();
        let mut map =
            rustc_hash::FxHashMap::with_capacity_and_hasher(genes.len(), Default::default());
        for g in genes {
            let gid = self.get_str(g.gene_id);
            let gname = self.get_str(g.gene_name);
            if !gid.is_empty() && !gname.is_empty() && gname != "_" {
                map.insert(gid.to_owned(), gname.to_owned());
            }
        }
        map
    }

    #[inline]
    pub fn chroms(&self) -> &[ChromRecord] {
        self.slice(SectionTag::Chroms)
    }

    #[inline]
    pub fn genes(&self) -> &[GeneRecord] {
        self.slice(SectionTag::Genes)
    }

    #[inline]
    pub fn gene_prefix_max_end(&self) -> &[u32] {
        self.slice(SectionTag::GenePrefixMaxEnd)
    }

    #[inline]
    pub fn nodes(&self) -> &[NodeRecord] {
        self.slice(SectionTag::Nodes)
    }

    #[inline]
    pub fn anno_junctions(&self) -> &[AnnoJunctionRecord] {
        self.slice(SectionTag::AnnoJunctions)
    }

    #[inline]
    pub fn anno_junctions_by_dst(&self) -> &[AnnoJunctionRecord] {
        self.slice(SectionTag::AnnoJunctionsByDst)
    }

    #[inline]
    pub fn node_tx_mask(&self) -> &[u64] {
        self.slice(SectionTag::NodeTxMask)
    }

    #[inline]
    pub fn transcripts(&self) -> &[TranscriptRecord] {
        self.slice(SectionTag::Transcripts)
    }

    #[inline]
    pub fn tx_nodes(&self) -> &[u16] {
        self.slice(SectionTag::TxNodes)
    }

    #[inline]
    pub fn tx_node_prefix_len(&self) -> &[u32] {
        self.slice(SectionTag::TxNodePrefixLen)
    }

    #[inline]
    pub fn tx_expected_gc(&self) -> &[f32] {
        self.slice(SectionTag::TxExpectedGc)
    }

    #[inline]
    pub fn csg_seq(&self) -> &[u8] {
        self.raw_section(SectionTag::CsgSeq)
    }

    #[inline]
    pub fn min_bucket_offsets(&self) -> &[u32] {
        self.slice(SectionTag::MinBucketOffsets)
    }

    #[inline]
    pub fn min_buckets(&self) -> &[u16] {
        self.slice(SectionTag::MinBuckets)
    }

    #[inline]
    pub fn min_postings(&self) -> &[PackedSeedHit] {
        self.slice(SectionTag::MinPostings)
    }

    #[inline]
    pub fn decoy_min_bucket_offsets(&self) -> &[u32] {
        if !self.decoys_enabled {
            return &[];
        }
        self.slice(SectionTag::DecoyMinBucketOffsets)
    }

    #[inline]
    pub fn decoy_min_buckets(&self) -> &[u16] {
        if !self.decoys_enabled {
            return &[];
        }
        self.slice(SectionTag::DecoyMinBuckets)
    }

    #[inline]
    pub fn decoy_min_postings(&self) -> &[PackedSeedHit] {
        if !self.decoys_enabled {
            return &[];
        }
        self.slice(SectionTag::DecoyMinPostings)
    }

    #[inline]
    pub fn decoys(&self) -> &[DecoyRecord] {
        if !self.decoys_enabled {
            return &[];
        }
        self.slice(SectionTag::Decoys)
    }

    #[inline]
    pub fn decoy_seq_2bit(&self) -> &[u8] {
        if !self.decoys_enabled {
            return &[];
        }
        self.raw_section(SectionTag::DecoySeq2Bit)
    }

    // --- Convenience per-gene / per-transcript / per-decoy zero-copy accessors ---

    #[inline]
    pub fn gene_nodes(&self, gene_id: u32) -> &[NodeRecord] {
        let g = &self.genes()[gene_id as usize];
        let s = g.node_offset as usize;
        &self.nodes()[s..s + (g.num_nodes as usize)]
    }

    #[inline]
    pub fn gene_seq(&self, gene_id: u32) -> &[u8] {
        let g = &self.genes()[gene_id as usize];
        let s = g.seq_offset as usize;
        &self.csg_seq()[s..s + (g.seq_len as usize)]
    }

    #[inline]
    pub fn gene_transcripts(&self, gene_id: u32) -> &[TranscriptRecord] {
        let g = &self.genes()[gene_id as usize];
        let s = g.tx_offset as usize;
        &self.transcripts()[s..s + (g.num_tx as usize)]
    }

    #[inline]
    pub fn gene_anno_junctions(&self, gene_id: u32) -> &[AnnoJunctionRecord] {
        let g = &self.genes()[gene_id as usize];
        let s = g.anno_jnc_offset as usize;
        &self.anno_junctions()[s..s + (g.num_anno_jnc as usize)]
    }

    #[inline]
    pub fn gene_anno_junctions_by_dst(&self, gene_id: u32) -> &[AnnoJunctionRecord] {
        let g = &self.genes()[gene_id as usize];
        let s = g.anno_jnc_offset as usize;
        &self.anno_junctions_by_dst()[s..s + (g.num_anno_jnc as usize)]
    }

    #[inline]
    pub fn gene_node_tx_masks(&self, gene_id: u32) -> &[u64] {
        let g = &self.genes()[gene_id as usize];
        let s = g.node_offset as usize;
        &self.node_tx_mask()[s..s + (g.num_nodes as usize)]
    }

    #[inline]
    pub fn transcript_nodes(&self, tx_idx: usize) -> &[u16] {
        let t = &self.transcripts()[tx_idx];
        let s = t.tx_node_offset as usize;
        &self.tx_nodes()[s..s + (t.num_nodes as usize)]
    }

    #[inline]
    pub fn transcript_prefix_lens(&self, tx_idx: usize) -> &[u32] {
        let t = &self.transcripts()[tx_idx];
        let s = t.tx_node_offset as usize;
        &self.tx_node_prefix_len()[s..s + (t.num_nodes as usize)]
    }

    #[inline]
    pub fn transcript_gc(&self, tx_idx: usize) -> &[f32] {
        let bins = self.header.gc_bins as usize;
        let s = tx_idx * bins;
        &self.tx_expected_gc()[s..s + bins]
    }

    /// Unpack a decoy contig's sequence (or sub-slice `[rel_start .. rel_start + len]`) into `dst`.
    /// No-op if the index was opened via `open_no_decoys`.
    pub fn unpack_decoy_slice(
        &self,
        decoy_id: u32,
        rel_start: usize,
        len: usize,
        dst: &mut Vec<u8>,
    ) {
        if !self.decoys_enabled {
            dst.clear();
            return;
        }
        let d = &self.decoys()[decoy_id as usize];
        let base_start = (d.seq_byte_offset as usize) * 4 + rel_start;
        let clamped_len = len.min((d.seq_len as usize).saturating_sub(rel_start));
        unpack_2bit(self.decoy_seq_2bit(), base_start, clamped_len, dst);
    }

    /// Hoist all three CSG minimizer-table section slices once for batched or repeated lookups.
    #[inline]
    pub fn minimizer_table(&self) -> MinimizerTable<'_> {
        MinimizerTable {
            bucket_offsets: self.min_bucket_offsets(),
            buckets: self.min_buckets(),
            postings: self.min_postings(),
            key_lo_u16: self.key_lo_is_u16(),
        }
    }

    /// Hoist all three lazy decoy minimizer-table section slices once (empty if `open_no_decoys`).
    #[inline]
    pub fn decoy_minimizer_table(&self) -> MinimizerTable<'_> {
        if !self.decoys_enabled {
            return MinimizerTable {
                bucket_offsets: &[],
                buckets: &[],
                postings: &[],
                key_lo_u16: self.key_lo_is_u16(),
            };
        }
        MinimizerTable {
            bucket_offsets: self.decoy_min_bucket_offsets(),
            buckets: self.decoy_min_buckets(),
            postings: self.decoy_min_postings(),
            key_lo_u16: self.key_lo_is_u16(),
        }
    }

    /// O(1) bucket + branchless minimizer lookup returning CSG hits plus lazy decoy lookup.
    #[inline]
    pub fn lookup_minimizer(&self, hash: u64) -> Option<MinimizerLookup<'_>> {
        let slot = self.minimizer_table().lookup_raw_slot(hash)?;
        let has_decoy = self.decoys_enabled && (slot & SLOT_HAS_DECOY_BIT) != 0;
        let decoys = if has_decoy {
            self.decoy_minimizer_table().lookup_decoy(hash)
        } else {
            DecoyLookup::Empty
        };
        if (slot >> 63) == 0 {
            Some(MinimizerLookup::Inline {
                hit: PackedSeedHit(slot & !SLOT_HAS_DECOY_BIT),
                decoys,
            })
        } else {
            let (off, csg_cnt, csg_trunc, _) = unpack_csg_multi_slot(slot);
            let postings = self.min_postings();
            Some(MinimizerLookup::Postings {
                csg: &postings[off..off + csg_cnt],
                decoys,
                csg_truncated: csg_trunc,
            })
        }
    }

    /// Find all gene indices on `chrom_id` whose genomic interval overlaps `[q_start, q_end]` (1-based).
    /// Runs in `O(log G + k)` using the precomputed `gene_prefix_max_end` array.
    pub fn query_overlapping_genes(&self, chrom_id: u32, q_start: u32, q_end: u32, out: &mut Vec<u32>) {
        out.clear();
        let chr = &self.chroms()[chrom_id as usize];
        let first = chr.first_gene as usize;
        let count = chr.num_genes as usize;
        if count == 0 {
            return;
        }
        let genes = &self.genes()[first..first + count];
        let pmax = &self.gene_prefix_max_end()[first..first + count];

        // Last gene that starts <= q_end
        let upper = genes.partition_point(|g| g.genomic_start <= q_end);
        // Walk backward while prefix_max_end >= q_start
        let mut i = upper;
        while i > 0 {
            i -= 1;
            if pmax[i] < q_start {
                break;
            }
            if genes[i].genomic_end >= q_start {
                out.push((first + i) as u32);
            }
        }
        out.reverse();
    }
}

/// Helper to build a deduplicated contiguous UTF-8 string pool.
#[derive(Default)]
pub struct StringPoolBuilder {
    buf: Vec<u8>,
}

impl StringPoolBuilder {
    pub fn push(&mut self, s: &str) -> StrRef {
        let offset = self.buf.len() as u32;
        self.buf.extend_from_slice(s.as_bytes());
        StrRef {
            offset,
            len: s.len() as u32,
        }
    }

    pub fn into_bytes(self) -> Vec<u8> {
        self.buf
    }
}
