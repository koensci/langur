//! Self-contained *de novo* cryptic-exon & novel splice-junction discovery (`langur discover`)
//! — zero STAR, zero BAM files, ~200–300 MB peak RAM.
//!
//! Two-pass memory-bounded architecture:
//! - **Pass 1 (Parallel FASTQ stream against `.lidx`):** Streams single-end FASTQs or paired-end
//!   `(R1, R2)` chunks in lockstep (using unique mates to disambiguate paralog/multi-gene anchors
//!   with zero extra heap), aligns reads with soft-clip-permissive thresholds (`min_anchor >= 20 bp`,
//!   `min_anno_overhang = 8 bp`), and extracts both boundary-anchored soft-clips and mid-exon
//!   soft-clips (`>= min_clip`, default 12 bp). Each clip's proximal `<= 48 bp` is packed into a
//!   single 96-bit `u128` key (zero heap allocation per clip), collapsing identical clips per gene
//!   in `< 50 MB` RAM across entire cohorts.
//! - **Pass 2 (Single-pass chromosome-by-chromosome FASTA stream, parallel per gene):** Extracts
//!   each candidate gene's 5'->3' transcript-oriented genomic span (optionally padded by
//!   `--flank-pad` for cryptic first/last exons), builds an ephemeral sorted `k=10` seed index
//!   over the active search window, matches each collapsed boundary clip using 2- or 3-seed
//!   `k=10` pigeonhole seeding (tolerating up to 2 SNPs for clips `>= 32 bp`), checks 2-step
//!   short cryptic microexon jumps (`6..=36 bp`) when contiguous matching fails, resolves mid-exon
//!   cryptic donors/acceptors directly against annotated partner splice sites (with `±3 bp`
//!   microhomology), verifies paired canonical `GT-AG` / `GC-AG` / `AT-AC` splice dinucleotides,
//!   rejects ambiguous repeat multi-hits and already-annotated junctions, and emits a 1-based
//!   closed intron `.sj.tsv` directly consumable by `langur index --sj`.

use crate::align::extend::{align_single_read, AlignScratch};
use crate::align::{AlignConfig, ReadAlignment, SingleAlignOutcome, StrandMode};
use crate::error::{LangurError, Result};
use crate::index::MmapIndex;
use crate::io::fastq::{FastqBatchReader, FastqChunk};
use crate::seq::{append_normalized, append_revcomp_normalized, base_to_2bit};
use flate2::read::MultiGzDecoder;
use needletail::{parse_fastx_reader, FastxReader};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::VecDeque;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU32, Ordering};
use std::sync::{mpsc, Mutex};
use std::time::Instant;

const MAX_CLIP_PACKED_LEN: usize = 48;
const SEED_K: usize = 10;
const SEED_MASK: u32 = (1u32 << (2 * SEED_K)) - 1;
const MAX_BOUNDARY_SLACK: u32 = 4;
const AUTO_STRAND_PROBE_LIMIT: usize = 50_000;
const MICROEXON_MIN_LEN: usize = 6;
const MICROEXON_MAX_LEN: usize = 36;
const MICROEXON_MIN_EXON_SUF: usize = 10;
const MICROEXON_DIRECT_SCAN_MAX_INTRON: usize = 100_000;
const MID_EXON_MICROHOMOLOGY: i32 = 3;
const SEED_CAND_CAP: usize = 256;

/// Configuration for `langur discover`.
#[derive(Clone, Debug)]
pub struct DiscoverConfig {
    /// Minimum aggregated supporting soft-clipped reads to emit a novel splice junction (default `3`).
    pub min_reads: u32,
    /// Minimum depth-invariant anchor junction fraction `novel / (annotated_anchor + novel_anchor)`
    /// required in at least one sample (default `0.0` = disabled; must be in `[0.0, 1.0)`).
    pub min_frac: f64,
    /// Minimum supporting reads required in at least one individual sample (default `0` = disabled).
    pub min_sample_reads: u32,
    /// Minimum soft-clip overhang length (bp) at a splice boundary (default `12`, must be `>= 10`).
    pub min_clip: u32,
    /// Minimum aligned anchor length (bp) on the annotated exon side (default `20`).
    pub min_anchor: u32,
    /// Minimum valid intron length in bp (default `20`).
    pub min_intron: u32,
    /// Maximum intronic search distance from the anchored splice boundary in bp (default `500_000`).
    pub max_intron: u32,
    /// Upstream/downstream genomic flank padding (bp) beyond annotated `[gene_start, gene_end]`
    /// to discover cryptic alternative first/last exons (default `10_000`; `0` disables).
    pub flank_pad: u32,
    /// Library strandness protocol (`Unstranded`, `ForwardFR`, `ReverseRF`, or `Auto`).
    pub strand_mode: StrandMode,
    /// Whether mate 2 is reverse-complemented relative to mate 1 (default `true`).
    pub pair_is_rc: bool,
    /// Force gzip decompression on FASTQ inputs.
    pub force_gz: bool,
    /// FASTQ records per parallel chunk (default `16_384`).
    pub chunk_size: usize,
    /// Chunks per parallel wave (default `32`).
    pub chunks_per_wave: usize,
}

impl Default for DiscoverConfig {
    fn default() -> Self {
        Self {
            min_reads: 3,
            min_frac: 0.0,
            min_sample_reads: 0,
            min_clip: 12,
            min_anchor: 20,
            min_intron: 20,
            max_intron: 500_000,
            flank_pad: 10_000,
            strand_mode: StrandMode::Auto,
            pair_is_rc: true,
            force_gz: false,
            chunk_size: 16_384,
            chunks_per_wave: 32,
        }
    }
}

impl DiscoverConfig {
    pub fn validate(&self) -> Result<()> {
        if self.min_reads == 0 {
            return Err(LangurError::InvalidParam("--min-reads must be >= 1".into()));
        }
        if !self.min_frac.is_finite() || self.min_frac < 0.0 || self.min_frac >= 1.0 {
            return Err(LangurError::InvalidParam(format!(
                "--min-frac must be in [0.0, 1.0), got {}",
                self.min_frac
            )));
        }
        if (self.min_clip as usize) < SEED_K || (self.min_clip as usize) > MAX_CLIP_PACKED_LEN {
            return Err(LangurError::InvalidParam(format!(
                "--min-clip must be in {SEED_K}..={MAX_CLIP_PACKED_LEN}, got {}",
                self.min_clip
            )));
        }
        if self.min_anchor < 12 || self.min_anchor > 1_000_000 {
            return Err(LangurError::InvalidParam(format!(
                "--min-anchor must be in 12..=1000000, got {}",
                self.min_anchor
            )));
        }
        if self.min_intron < 10 {
            return Err(LangurError::InvalidParam(format!(
                "--min-intron must be >= 10, got {}",
                self.min_intron
            )));
        }
        if self.max_intron <= self.min_intron {
            return Err(LangurError::InvalidParam(format!(
                "--max-intron ({}) must exceed --min-intron ({})",
                self.max_intron, self.min_intron
            )));
        }
        Ok(())
    }
}

/// One input FASTQ sample (single-end or paired-end) for discovery.
#[derive(Clone, Debug)]
pub struct DiscoverSample {
    pub r1: PathBuf,
    pub r2: Option<PathBuf>,
}

/// One discovered novel splice junction (1-based closed genomic intron `[start, end]`).
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct DiscoveredJunction {
    pub chrom_id: u32,
    pub chrom: String,
    /// 1-based first base of the intron (`donor_exon_end + 1`).
    pub intron_start: u32,
    /// 1-based last base of the intron (`acceptor_exon_start - 1`).
    pub intron_end: u32,
    pub is_pos_strand: bool,
    pub reads: u32,
    pub gene_id: String,
    pub motif: &'static str,
}

/// Summary statistics from a `langur discover` run.
#[derive(Clone, Debug)]
pub struct DiscoverSummary {
    pub total_mates_scanned: u64,
    pub boundary_clips_collected: u64,
    pub mate_rescued_clips: u64,
    pub candidate_genes: usize,
    pub novel_junctions: usize,
    pub gt_ag_junctions: usize,
    pub gc_ag_junctions: usize,
    pub at_ac_junctions: usize,
    pub pass1_secs: f64,
    pub pass2_secs: f64,
}

#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
enum ClipKind {
    BoundaryDonor,
    BoundaryAcceptor,
    MidExonDonor,
    MidExonAcceptor,
}

impl ClipKind {
    #[inline]
    fn is_donor(self) -> bool {
        matches!(self, ClipKind::BoundaryDonor | ClipKind::MidExonDonor)
    }
}

/// Compact key representing a collapsed boundary or mid-exon soft-clip (zero heap allocations).
/// `seq_packed` holds up to 48 raw clip bases in 2-bit DNA (MSB-first: base `i` at bits `2*(len-1-i)..+2`).
/// For `Boundary*`, `cut_or_off` records `end_rem` or `start_off` in `0..=4`.
/// For `MidExon*`, `cut_or_off` records the 0-based cut offset inside `node_id` (`1..node.len`).
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
struct ClipKey {
    node_id: u16,
    kind: ClipKind,
    cut_or_off: u16,
    seq_len: u8,
    seq_packed: u128,
}

#[derive(Clone, Debug, Default)]
struct ClipSupport {
    total: u32,
    per_sample: Vec<(u16, u32)>,
}

type GeneClipMap = FxHashMap<u32, FxHashMap<ClipKey, u32>>;
type GlobalGeneClipMap = FxHashMap<u32, FxHashMap<ClipKey, ClipSupport>>;
/// Maps `(gene_id, anchor_node_id, is_donor_side)` -> non-zero `(sample_idx, annotated_spliced_reads)`.
type AnchorAnnoMap = FxHashMap<(u32, u16, bool), Vec<(u16, u32)>>;

/// Lock-free per-sample flat annotated splice-anchor read counters (`O(1)` per spliced read).
struct AnchorCounters {
    donor: Vec<AtomicU32>,
    accep: Vec<AtomicU32>,
}

impl AnchorCounters {
    fn new(num_nodes: usize) -> Self {
        let mut donor = Vec::with_capacity(num_nodes);
        let mut accep = Vec::with_capacity(num_nodes);
        for _ in 0..num_nodes {
            donor.push(AtomicU32::new(0));
            accep.push(AtomicU32::new(0));
        }
        Self { donor, accep }
    }

    fn reset(&mut self) {
        for a in &mut self.donor {
            *a.get_mut() = 0;
        }
        for a in &mut self.accep {
            *a.get_mut() = 0;
        }
    }

    #[inline]
    fn record_spliced_alignment(&self, idx: &MmapIndex, aln: &ReadAlignment) {
        if aln.segs.len() < 2 {
            return;
        }
        let gene = &idx.genes()[aln.gene_id as usize];
        let is_pos = gene.is_pos_strand();
        let nodes = idx.gene_nodes(aln.gene_id);
        let base = gene.node_offset as usize;
        for w in aln.segs.windows(2) {
            let a = w[0].node_id as usize;
            let b = w[1].node_id as usize;
            let contiguous = if is_pos {
                nodes[a].genomic_coord + nodes[a].len == nodes[b].genomic_coord
            } else {
                nodes[b].genomic_coord + nodes[b].len == nodes[a].genomic_coord
            };
            if !contiguous {
                self.donor[base + a].fetch_add(1, Ordering::Relaxed);
                self.accep[base + b].fetch_add(1, Ordering::Relaxed);
            }
        }
    }

    #[inline]
    fn get(&self, idx: &MmapIndex, gene_id: u32, node_id: u16, is_donor: bool) -> u32 {
        let base = idx.genes()[gene_id as usize].node_offset as usize;
        let slot = base + (node_id as usize);
        if is_donor {
            self.donor[slot].load(Ordering::Relaxed)
        } else {
            self.accep[slot].load(Ordering::Relaxed)
        }
    }
}

#[inline]
fn is_low_complexity_clip(bases: &[u8], from_end: bool) -> bool {
    let n = bases.len().min(32);
    if n < SEED_K {
        return true;
    }
    let window = if from_end {
        &bases[bases.len() - n..]
    } else {
        &bases[..n]
    };
    let mut cnt = [0usize; 4];
    for &b in window {
        let code = base_to_2bit(b);
        if code >= 4 {
            return true;
        }
        cnt[code as usize] += 1;
    }
    let distinct = cnt.iter().filter(|&&c| c > 0).count();
    let max_c = *cnt.iter().max().unwrap_or(&0);
    distinct < 3 || max_c * 4 >= n * 3
}

/// Fast Pass-1 exonic canonical donor dinucleotide check within `±MID_EXON_MICROHOMOLOGY` around
/// `cut` inside a CSG node sequence (rejects random adapter/quality mid-exon soft-clips early).
/// Defers to Pass 2 (`true`) if `cut + shift` lands at `nlen - 1` where base `td + 2` crosses into
/// the next contiguous node/intron.
#[inline]
fn has_exonic_donor_dinuc_near(node_seq: &[u8], cut: usize) -> bool {
    let nlen = node_seq.len();
    for shift in -MID_EXON_MICROHOMOLOGY..=MID_EXON_MICROHOMOLOGY {
        let pos_is = (cut as isize) + (shift as isize);
        if pos_is <= 0 || (pos_is as usize) >= nlen {
            continue;
        }
        let p = pos_is as usize;
        if p + 2 > nlen {
            // `p == nlen - 1`: first base is `node_seq[nlen - 1]`; defer 2nd base to Pass 2 if `G`/`A`
            if node_seq[p] == b'G' || node_seq[p] == b'A' {
                return true;
            }
            continue;
        }
        let b0 = node_seq[p];
        let b1 = node_seq[p + 1];
        if (b0 == b'G' && (b1 == b'T' || b1 == b'C')) || (b0 == b'A' && b1 == b'T') {
            return true;
        }
    }
    false
}

/// Fast Pass-1 exonic canonical acceptor dinucleotide check within `±MID_EXON_MICROHOMOLOGY` around
/// `cut` inside a CSG node sequence. Defers to Pass 2 (`true`) if `cut + shift == 1` where base
/// `ta - 2` crosses 1 bp before the node start.
#[inline]
fn has_exonic_acceptor_dinuc_near(node_seq: &[u8], cut: usize) -> bool {
    let nlen = node_seq.len();
    for shift in -MID_EXON_MICROHOMOLOGY..=MID_EXON_MICROHOMOLOGY {
        let pos_is = (cut as isize) + (shift as isize);
        if pos_is <= 0 || (pos_is as usize) >= nlen {
            continue;
        }
        let p = pos_is as usize;
        if p < 2 {
            // `p == 1`: second base is `node_seq[0]`; defer 1st base to Pass 2 if `G`/`C`
            if node_seq[0] == b'G' || node_seq[0] == b'C' {
                return true;
            }
            continue;
        }
        let b0 = node_seq[p - 2];
        let b1 = node_seq[p - 1];
        if b0 == b'A' && (b1 == b'G' || b1 == b'C') {
            return true;
        }
    }
    false
}

#[inline]
fn pack_clip_2bit(bases: &[u8]) -> Option<u128> {
    if bases.is_empty() || bases.len() > MAX_CLIP_PACKED_LEN {
        return None;
    }
    let mut acc = 0u128;
    for &b in bases {
        let code = base_to_2bit(b);
        if code >= 4 {
            return None;
        }
        acc = (acc << 2) | (code as u128);
    }
    Some(acc)
}

#[inline]
fn unpack_clip_2bit(packed: u128, len: u8, out: &mut [u8; MAX_CLIP_PACKED_LEN]) -> usize {
    const LUT: [u8; 4] = *b"ACGT";
    let n = (len as usize).min(MAX_CLIP_PACKED_LEN);
    for (i, slot) in out.iter_mut().enumerate().take(n) {
        let shift = 2 * (n - 1 - i);
        *slot = LUT[((packed >> shift) & 3) as usize];
    }
    n
}

#[inline]
fn classify_auto_strand(n_sense: u64, n_anti: u64) -> StrandMode {
    let tot = n_sense + n_anti;
    if tot < 20 {
        return StrandMode::Unstranded;
    }
    let frac = (n_sense as f64) / (tot as f64);
    if frac >= 0.85 {
        StrandMode::ForwardFR
    } else if frac <= 0.15 {
        StrandMode::ReverseRF
    } else {
        StrandMode::Unstranded
    }
}

fn build_discover_align_cfg(strand_mode: StrandMode, cfg: &DiscoverConfig) -> AlignConfig {
    AlignConfig {
        strand_mode,
        allow_circ: false,
        // Require 8 bp overhang across annotated junctions so a cryptic exon whose first 4-7 bp
        // happen to match the downstream exon doesn't spuriously jump past the donor boundary.
        min_anno_overhang: 8,
        min_novel_overhang: 10,
        // Low score fraction + exact `min_score_abs = min_anchor * 2` so `--min-anchor` (not read
        // length!) governs anchor admission even on >=150 bp reads while still pruning low-score
        // noise hits losslessly during extension.
        min_score_frac: 0.05,
        min_score_abs: (cfg.min_anchor as i32) * 2,
        score_range_frac: 0.05,
        // Bypass selective intronic decoys in Pass 1 so Alu/repeat-derived cryptic exons are never
        // discarded before Pass 2's canonical splice-site + unique-hit verification.
        max_decoy_candidates: 0,
        pair_is_rc: cfg.pair_is_rc,
        ..Default::default()
    }
}

fn mate2_strand_mode(r1_mode: StrandMode, pair_is_rc: bool) -> StrandMode {
    if !pair_is_rc {
        return r1_mode;
    }
    match r1_mode {
        StrandMode::ForwardFR => StrandMode::ReverseRF,
        StrandMode::ReverseRF => StrandMode::ForwardFR,
        StrandMode::Unstranded | StrandMode::Auto => StrandMode::Unstranded,
    }
}

/// Inspect a uniquely mapped read alignment for clean boundary-anchored soft-clips.
fn extract_boundary_clips(
    idx: &MmapIndex,
    aln: &ReadAlignment,
    q_orient: &[u8],
    cfg: &DiscoverConfig,
    out: &mut GeneClipMap,
) -> u64 {
    let min_score = (cfg.min_anchor as i32) * 2;
    if aln.score < min_score || aln.segs.is_empty() {
        return 0;
    }
    let aligned_read_bp: u32 = aln.segs.iter().map(|s| s.read_len).sum();
    let aligned_matches: u32 = aln.segs.iter().map(|s| s.matches).sum();
    if aligned_read_bp < cfg.min_anchor || aligned_matches * 100 < aligned_read_bp * 85 {
        return 0;
    }

    let gene = &idx.genes()[aln.gene_id as usize];
    let is_pos = gene.is_pos_strand();
    let nodes = idx.gene_nodes(aln.gene_id);
    let gene_seq = idx.gene_seq(aln.gene_id);
    let q_len = q_orient.len() as u32;
    let mut added = 0u64;

    let nodes_contiguous = |a: usize, b: usize| -> bool {
        if is_pos {
            nodes[a].genomic_coord + nodes[a].len == nodes[b].genomic_coord
        } else {
            nodes[b].genomic_coord + nodes[b].len == nodes[a].genomic_coord
        }
    };

    // 1. Donor-side right soft-clip: keep raw clip bases intact and record `end_rem` (0..=4).
    // Also back up across 1..=4 bp contiguous AD/RI spillover into `prev_node + 1` (e.g. a
    // cryptic exon beginning with `G`/`GT` matching the start of a contiguous RI/AD node).
    if aln.soft_right >= cfg.min_clip {
        let last_seg = *aln.segs.last().expect("non-empty segs");
        let node = &nodes[last_seg.node_id as usize];
        let end_rem = node.len.saturating_sub(last_seg.node_offset + last_seg.ref_len);
        let donor_anchor = if node.right_edge().is_donor() && end_rem <= MAX_BOUNDARY_SLACK {
            Some((last_seg.node_id, end_rem, aln.soft_right))
        } else if aln.segs.len() >= 2 {
            let prev_seg = aln.segs[aln.segs.len() - 2];
            let prev_node = &nodes[prev_seg.node_id as usize];
            if last_seg.node_id == prev_seg.node_id + 1
                && nodes_contiguous(prev_seg.node_id as usize, last_seg.node_id as usize)
                && last_seg.node_offset == 0
                && last_seg.read_len <= MAX_BOUNDARY_SLACK
                && prev_seg.node_offset + prev_seg.ref_len == prev_node.len
                && prev_node.right_edge().is_donor()
                && aligned_read_bp.saturating_sub(last_seg.read_len) >= cfg.min_anchor
            {
                Some((prev_seg.node_id, 0, aln.soft_right + last_seg.read_len))
            } else {
                None
            }
        } else {
            None
        };

        if let Some((anchor_nid, b_off, eff_soft_right)) = donor_anchor {
            let clip_start = q_len.saturating_sub(eff_soft_right) as usize;
            if clip_start < q_orient.len() {
                let rem = &q_orient[clip_start..];
                if rem.len() >= (cfg.min_clip as usize) + (b_off as usize) {
                    let take = rem.len().min(MAX_CLIP_PACKED_LEN);
                    let slice = &rem[..take];
                    if take >= (cfg.min_clip as usize) + (b_off as usize)
                        && !is_low_complexity_clip(&slice[b_off as usize..], false)
                    {
                        if let Some(packed) = pack_clip_2bit(slice) {
                            let key = ClipKey {
                                node_id: anchor_nid,
                                kind: ClipKind::BoundaryDonor,
                                cut_or_off: b_off as u16,
                                seq_len: take as u8,
                                seq_packed: packed,
                            };
                            let entry = out.entry(aln.gene_id).or_default().entry(key).or_insert(0);
                            *entry = entry.saturating_add(1);
                            added += 1;
                        }
                    }
                }
            }
        } else {
            // Mid-exon cryptic 5' donor (exon truncation, e.g. SF3B1/U2AF1 cryptic AD)
            let cut = last_seg.node_offset + last_seg.ref_len;
            let ns = node.gene_seq_offset as usize;
            let ne = ns + (node.len as usize);
            if cut > 0
                && cut < node.len
                && (!node.right_edge().is_donor() || end_rem > MAX_BOUNDARY_SLACK)
                && (cut as usize) <= u16::MAX as usize
                && ne <= gene_seq.len()
                && has_exonic_donor_dinuc_near(&gene_seq[ns..ne], cut as usize)
            {
                let clip_start = q_len.saturating_sub(aln.soft_right) as usize;
                if clip_start < q_orient.len() {
                    let rem = &q_orient[clip_start..];
                    if rem.len() >= cfg.min_clip as usize {
                        let take = rem.len().min(MAX_CLIP_PACKED_LEN);
                        let slice = &rem[..take];
                        if !is_low_complexity_clip(slice, false) {
                            if let Some(packed) = pack_clip_2bit(slice) {
                                let key = ClipKey {
                                    node_id: last_seg.node_id,
                                    kind: ClipKind::MidExonDonor,
                                    cut_or_off: cut as u16,
                                    seq_len: take as u8,
                                    seq_packed: packed,
                                };
                                let entry = out.entry(aln.gene_id).or_default().entry(key).or_insert(0);
                                *entry = entry.saturating_add(1);
                                added += 1;
                            }
                        }
                    }
                }
            }
        }
    }

    // 2. Acceptor-side left soft-clip: keep raw clip bases intact and record `start_off` (0..=4).
    // Symmetrically advance past 1..=4 bp contiguous AA/RI spillover preceding `next_node`.
    if aln.soft_left >= cfg.min_clip {
        let first_seg = aln.segs[0];
        let node = &nodes[first_seg.node_id as usize];
        let start_off = first_seg.node_offset;
        let acceptor_anchor = if node.left_edge().is_acceptor() && start_off <= MAX_BOUNDARY_SLACK {
            Some((first_seg.node_id, start_off, aln.soft_left))
        } else if aln.segs.len() >= 2 {
            let next_seg = aln.segs[1];
            let next_node = &nodes[next_seg.node_id as usize];
            if first_seg.node_id + 1 == next_seg.node_id
                && nodes_contiguous(first_seg.node_id as usize, next_seg.node_id as usize)
                && first_seg.node_offset + first_seg.ref_len == node.len
                && first_seg.read_len <= MAX_BOUNDARY_SLACK
                && next_seg.node_offset == 0
                && next_node.left_edge().is_acceptor()
                && aligned_read_bp.saturating_sub(first_seg.read_len) >= cfg.min_anchor
            {
                Some((next_seg.node_id, 0, aln.soft_left + first_seg.read_len))
            } else {
                None
            }
        } else {
            None
        };

        if let Some((anchor_nid, b_off, eff_soft_left)) = acceptor_anchor {
            let clip_end = eff_soft_left as usize;
            if clip_end >= (cfg.min_clip as usize) + (b_off as usize) && clip_end <= q_orient.len() {
                let take = clip_end.min(MAX_CLIP_PACKED_LEN);
                let slice = &q_orient[clip_end - take..clip_end];
                if take >= (cfg.min_clip as usize) + (b_off as usize)
                    && !is_low_complexity_clip(&slice[..take - (b_off as usize)], true)
                {
                    if let Some(packed) = pack_clip_2bit(slice) {
                        let key = ClipKey {
                            node_id: anchor_nid,
                            kind: ClipKind::BoundaryAcceptor,
                            cut_or_off: b_off as u16,
                            seq_len: take as u8,
                            seq_packed: packed,
                        };
                        let entry = out.entry(aln.gene_id).or_default().entry(key).or_insert(0);
                        *entry = entry.saturating_add(1);
                        added += 1;
                    }
                }
            }
        } else {
            // Mid-exon cryptic 3' acceptor (exon truncation, e.g. SF3B1/U2AF1 cryptic AA)
            let cut = first_seg.node_offset;
            let ns = node.gene_seq_offset as usize;
            let ne = ns + (node.len as usize);
            if cut > 0
                && cut < node.len
                && (!node.left_edge().is_acceptor() || cut > MAX_BOUNDARY_SLACK)
                && (cut as usize) <= u16::MAX as usize
                && ne <= gene_seq.len()
                && has_exonic_acceptor_dinuc_near(&gene_seq[ns..ne], cut as usize)
            {
                let clip_end = aln.soft_left as usize;
                if clip_end >= cfg.min_clip as usize && clip_end <= q_orient.len() {
                    let take = clip_end.min(MAX_CLIP_PACKED_LEN);
                    let slice = &q_orient[clip_end - take..clip_end];
                    if !is_low_complexity_clip(slice, true) {
                        if let Some(packed) = pack_clip_2bit(slice) {
                            let key = ClipKey {
                                node_id: first_seg.node_id,
                                kind: ClipKind::MidExonAcceptor,
                                cut_or_off: cut as u16,
                                seq_len: take as u8,
                                seq_packed: packed,
                            };
                            let entry = out.entry(aln.gene_id).or_default().entry(key).or_insert(0);
                            *entry = entry.saturating_add(1);
                            added += 1;
                        }
                    }
                }
            }
        }
    }

    added
}

#[derive(Copy, Clone, Debug)]
struct MateHint {
    gene_id: u32,
    read_is_sense: bool,
    genomic_pos: u32,
}

#[inline]
fn alignment_genomic_anchor(idx: &MmapIndex, aln: &ReadAlignment) -> Option<u32> {
    let seg = aln.segs.first()?;
    let is_pos = idx.genes()[aln.gene_id as usize].is_pos_strand();
    let nodes = idx.gene_nodes(aln.gene_id);
    let node = nodes.get(seg.node_id as usize)?;
    if is_pos {
        Some(node.genomic_coord.saturating_add(seg.node_offset))
    } else {
        let hi_g = node.genomic_coord.saturating_add(node.len.saturating_sub(1));
        Some(hi_g.saturating_sub(seg.node_offset))
    }
}

/// Select the unique best alignment for a single read, returning `(alignment, was_mate_rescued)`.
/// When `mate_hint` is `Some(mh)` and `alns` had a cross-gene paralog tie (or sense/antisense tie
/// on the same gene), rescue the alignment on `mh.gene_id` that matches the expected paired-end
/// strand orientation (`pair_is_rc`), inward sense-before-antisense ordering (with 250 bp read-through
/// slack), genomic span bounds, and top-score window.
#[inline]
fn select_alignment_with_mate_hint<'a>(
    idx: &MmapIndex,
    alns: &'a [ReadAlignment],
    mate_hint: Option<MateHint>,
    cfg: &DiscoverConfig,
) -> Option<(&'a ReadAlignment, bool)> {
    let best = alns.iter().max_by_key(|a| a.score)?;
    let has_conflict = alns.len() > 1
        && alns.iter().any(|a| {
            a.gene_id != best.gene_id
                || (a.score == best.score && a.read_is_sense != best.read_is_sense)
        });
    if !has_conflict {
        return Some((best, false));
    }
    let mh = mate_hint?;
    let is_pos = idx.genes()[mh.gene_id as usize].is_pos_strand();
    let expected_sense = if cfg.pair_is_rc {
        !mh.read_is_sense
    } else {
        mh.read_is_sense
    };
    let max_span = cfg.max_intron.saturating_add(50_000);
    const READTHROUGH_SLACK: u32 = 250;
    let mut mg_best: Option<&ReadAlignment> = None;
    let mut mg_tie = false;
    for a in alns {
        if a.gene_id != mh.gene_id || a.read_is_sense != expected_sense {
            continue;
        }
        if let Some(apos) = alignment_genomic_anchor(idx, a) {
            if apos.abs_diff(mh.genomic_pos) > max_span {
                continue;
            }
            if cfg.pair_is_rc {
                let (sense_pos, anti_pos) = if a.read_is_sense {
                    (apos, mh.genomic_pos)
                } else {
                    (mh.genomic_pos, apos)
                };
                let inward_ok = if is_pos {
                    sense_pos <= anti_pos.saturating_add(READTHROUGH_SLACK)
                } else {
                    sense_pos.saturating_add(READTHROUGH_SLACK) >= anti_pos
                };
                if !inward_ok {
                    continue;
                }
            }
        }
        match mg_best {
            None => {
                mg_best = Some(a);
                mg_tie = false;
            }
            Some(cur) => {
                if a.score > cur.score {
                    mg_best = Some(a);
                    mg_tie = false;
                } else if a.score == cur.score
                    && a.segs.first().map(|s| s.node_id) != cur.segs.first().map(|s| s.node_id)
                {
                    mg_tie = true;
                }
            }
        }
    }
    if mg_tie {
        return None;
    }
    let chosen = mg_best?;
    // Only rescue when the mate-matched gene is competitive with the overall best score
    if best.score - chosen.score <= 8 {
        Some((chosen, true))
    } else {
        None
    }
}

#[inline]
fn unique_gene_of(idx: &MmapIndex, alns: &[ReadAlignment], cfg: &DiscoverConfig) -> Option<MateHint> {
    let best = alns.iter().max_by_key(|a| a.score)?;
    if alns.len() > 1
        && alns.iter().any(|a| {
            a.gene_id != best.gene_id
                || (a.score == best.score && a.read_is_sense != best.read_is_sense)
        })
    {
        return None;
    }
    // Enforce the same quality floor (`min_anchor * 2`, `aligned_read_bp >= min_anchor`, `>= 85%` identity)
    // so stray low-score hits never rescue an ambiguous mate onto the wrong paralog.
    let min_score = (cfg.min_anchor as i32) * 2;
    if best.score < min_score || best.segs.is_empty() {
        return None;
    }
    let aligned_read_bp: u32 = best.segs.iter().map(|s| s.read_len).sum();
    let aligned_matches: u32 = best.segs.iter().map(|s| s.matches).sum();
    if aligned_read_bp < cfg.min_anchor || aligned_matches * 100 < aligned_read_bp * 85 {
        return None;
    }
    let genomic_pos = alignment_genomic_anchor(idx, best)?;
    Some(MateHint {
        gene_id: best.gene_id,
        read_is_sense: best.read_is_sense,
        genomic_pos,
    })
}

#[allow(clippy::too_many_arguments)]
fn process_chunk_for_clips(
    idx: &MmapIndex,
    chunk: &FastqChunk,
    align_cfg: &AlignConfig,
    cfg: &DiscoverConfig,
    scratch: &mut AlignScratch,
    orient_buf: &mut Vec<u8>,
    local: &mut GeneClipMap,
    anchor_anno: Option<&AnchorCounters>,
) -> (u64, u64) {
    let mut clips = 0u64;
    let n = chunk.len();

    for i in 0..n {
        let raw = chunk.seq(i);
        if raw.len() < (cfg.min_anchor + cfg.min_clip) as usize {
            continue;
        }
        let outcome = align_single_read(idx, raw, align_cfg, scratch);
        let SingleAlignOutcome::Mapped(alns) = outcome else {
            continue;
        };
        // Select highest-scoring alignment (push_scored_alignment does not sort `alns`)
        let Some(best) = alns.iter().max_by_key(|a| a.score) else {
            continue;
        };
        // Reject cross-gene paralog ties AND exact sense/antisense orientation ties on the same gene
        if alns.len() > 1
            && alns.iter().any(|a| {
                a.gene_id != best.gene_id
                    || (a.score == best.score && a.read_is_sense != best.read_is_sense)
            })
        {
            continue;
        }
        if let Some(counters) = anchor_anno {
            if best.score >= (cfg.min_anchor as i32) * 2 {
                counters.record_spliced_alignment(idx, best);
            }
        }
        if best.soft_left < cfg.min_clip && best.soft_right < cfg.min_clip {
            continue;
        }
        orient_buf.clear();
        if best.read_is_sense {
            append_normalized(raw, orient_buf);
        } else {
            append_revcomp_normalized(raw, orient_buf);
        }
        clips += extract_boundary_clips(idx, best, orient_buf, cfg, local);
    }

    (n as u64, clips)
}

#[allow(clippy::too_many_arguments)]
fn process_paired_chunk_for_clips(
    idx: &MmapIndex,
    c1: &FastqChunk,
    c2: &FastqChunk,
    cfg1: &AlignConfig,
    cfg2: &AlignConfig,
    cfg: &DiscoverConfig,
    scratch: &mut AlignScratch,
    orient_buf: &mut Vec<u8>,
    local: &mut GeneClipMap,
    anchor_anno: Option<&AnchorCounters>,
) -> (u64, u64, u64) {
    let mut clips = 0u64;
    let mut rescued = 0u64;
    let n = c1.len().min(c2.len());
    let min_len = (cfg.min_anchor + cfg.min_clip) as usize;

    for i in 0..n {
        let raw1 = c1.seq(i);
        let raw2 = c2.seq(i);
        let o1 = if raw1.len() >= cfg.min_anchor as usize {
            align_single_read(idx, raw1, cfg1, scratch)
        } else {
            SingleAlignOutcome::Unmapped
        };
        let o2 = if raw2.len() >= cfg.min_anchor as usize {
            align_single_read(idx, raw2, cfg2, scratch)
        } else {
            SingleAlignOutcome::Unmapped
        };

        let u1 = match &o1 {
            SingleAlignOutcome::Mapped(a) => unique_gene_of(idx, a, cfg),
            _ => None,
        };
        let u2 = match &o2 {
            SingleAlignOutcome::Mapped(a) => unique_gene_of(idx, a, cfg),
            _ => None,
        };

        for (raw, outcome, mate_hint) in [(raw1, &o1, u2), (raw2, &o2, u1)] {
            let SingleAlignOutcome::Mapped(alns) = outcome else {
                continue;
            };
            let Some((best, was_rescued)) =
                select_alignment_with_mate_hint(idx, alns, mate_hint, cfg)
            else {
                continue;
            };
            if let Some(counters) = anchor_anno {
                if best.score >= (cfg.min_anchor as i32) * 2 {
                    counters.record_spliced_alignment(idx, best);
                }
            }
            if raw.len() < min_len || (best.soft_left < cfg.min_clip && best.soft_right < cfg.min_clip) {
                continue;
            }
            orient_buf.clear();
            if best.read_is_sense {
                append_normalized(raw, orient_buf);
            } else {
                append_revcomp_normalized(raw, orient_buf);
            }
            let added = extract_boundary_clips(idx, best, orient_buf, cfg, local);
            clips += added;
            if was_rescued {
                rescued += added;
            }
        }
    }

    ((n as u64) * 2, clips, rescued)
}

fn spawn_discover_fastq_reader(
    path: PathBuf,
    force_gz: bool,
    chunk_size: usize,
    tx_chunk: mpsc::SyncSender<Result<FastqChunk>>,
    rx_free: mpsc::Receiver<FastqChunk>,
) -> std::thread::JoinHandle<()> {
    std::thread::spawn(move || {
        let mut reader = match FastqBatchReader::open(&path, force_gz, false) {
            Ok(r) => r,
            Err(e) => {
                let _ = tx_chunk.send(Err(e));
                return;
            }
        };
        loop {
            let mut chunk = rx_free
                .try_recv()
                .unwrap_or_else(|_| FastqChunk::with_capacity(chunk_size, false));
            match reader.fill_chunk(&mut chunk, chunk_size) {
                Ok(()) if chunk.is_empty() => break,
                Ok(()) => {
                    if tx_chunk.send(Ok(chunk)).is_err() {
                        break;
                    }
                }
                Err(e) => {
                    let _ = tx_chunk.send(Err(e));
                    break;
                }
            }
        }
    })
}

fn recv_paired_chunks(
    rx1: &mpsc::Receiver<Result<FastqChunk>>,
    rx2: &mpsc::Receiver<Result<FastqChunk>>,
    p1: &Path,
    p2: &Path,
) -> Option<Result<(FastqChunk, FastqChunk)>> {
    let r1 = rx1.recv();
    if let Ok(Err(e)) = r1 {
        return Some(Err(e));
    }
    let r2 = rx2.recv();
    match (r1, r2) {
        (Ok(Ok(c1)), Ok(Ok(c2))) => {
            if c1.len() != c2.len() {
                Some(Err(LangurError::InvalidParam(format!(
                    "paired FASTQ record count mismatch between {} ({}) and {} ({})",
                    p1.display(),
                    c1.len(),
                    p2.display(),
                    c2.len()
                ))))
            } else {
                Some(Ok((c1, c2)))
            }
        }
        (Err(_), Err(_)) => None,
        (_, Ok(Err(e))) => Some(Err(e)),
        (Ok(Ok(c1)), Err(_)) => Some(Err(LangurError::InvalidParam(format!(
            "paired FASTQ record count mismatch between {} ({}) and {} (0)",
            p1.display(),
            c1.len(),
            p2.display()
        )))),
        (Err(_), Ok(Ok(c2))) => Some(Err(LangurError::InvalidParam(format!(
            "paired FASTQ record count mismatch between {} (0) and {} ({})",
            p1.display(),
            p2.display(),
            c2.len()
        )))),
        (Ok(Err(e)), _) => Some(Err(e)),
    }
}

#[allow(clippy::too_many_arguments)]
fn scan_paired_fastq_files(
    idx: &MmapIndex,
    p1: &Path,
    p2: &Path,
    mut strand_mode: StrandMode,
    cfg: &DiscoverConfig,
    sample_clips: &mut GeneClipMap,
    anchor_anno: Option<&AnchorCounters>,
) -> Result<(u64, u64, u64, StrandMode)> {
    let chunk_size = cfg.chunk_size.max(1);
    let n_workers = rayon::current_num_threads().max(1);
    let chan_cap = n_workers.clamp(4, cfg.chunks_per_wave.max(4));
    let free_cap = chan_cap + n_workers + cfg.chunks_per_wave.max(4);

    let (tx1, rx1) = mpsc::sync_channel::<Result<FastqChunk>>(chan_cap);
    let (tx2, rx2) = mpsc::sync_channel::<Result<FastqChunk>>(chan_cap);
    let (tx_free1, rx_free1) = mpsc::sync_channel::<FastqChunk>(free_cap);
    let (tx_free2, rx_free2) = mpsc::sync_channel::<FastqChunk>(free_cap);

    let t1 = spawn_discover_fastq_reader(p1.to_path_buf(), cfg.force_gz, chunk_size, tx1, rx_free1);
    let t2 = spawn_discover_fastq_reader(p2.to_path_buf(), cfg.force_gz, chunk_size, tx2, rx_free2);

    let mut initial_buf: VecDeque<(FastqChunk, FastqChunk)> = VecDeque::new();
    let mut initial_eof = false;
    if strand_mode == StrandMode::Auto {
        let mut probed = 0usize;
        let max_chunks = cfg.chunks_per_wave.max(1);
        while initial_buf.len() < max_chunks && probed < AUTO_STRAND_PROBE_LIMIT {
            match recv_paired_chunks(&rx1, &rx2, p1, p2) {
                Some(Ok((c1, c2))) => {
                    probed += c1.len();
                    initial_buf.push_back((c1, c2));
                }
                Some(Err(e)) => {
                    drop(rx1);
                    drop(rx2);
                    drop(tx_free1);
                    drop(tx_free2);
                    let r1_join = t1.join();
                    let r2_join = t2.join();
                    if r1_join.is_err() || r2_join.is_err() {
                        return Err(LangurError::InvalidParam(
                            "paired FASTQ reader thread panicked".into(),
                        ));
                    }
                    return Err(e);
                }
                None => {
                    initial_eof = true;
                    break;
                }
            }
        }
        if initial_buf.is_empty() {
            drop(rx1);
            drop(rx2);
            drop(tx_free1);
            drop(tx_free2);
            let r1_join = t1.join();
            let r2_join = t2.join();
            if r1_join.is_err() || r2_join.is_err() {
                return Err(LangurError::InvalidParam(
                    "paired FASTQ reader thread panicked".into(),
                ));
            }
            return Ok((0, 0, 0, strand_mode));
        }
        let r1_refs: Vec<&FastqChunk> = initial_buf.iter().map(|(c1, _)| c1).collect();
        let (resolved, ns, na) = probe_wave_strand_refs(idx, &r1_refs, cfg);
        eprintln!(
            "  --stranded auto ({}): resolved {} (unique sense={}, antisense={})",
            p1.display(),
            resolved.as_str(),
            ns,
            na
        );
        strand_mode = resolved;
    }

    let cfg1 = build_discover_align_cfg(strand_mode, cfg);
    let cfg2 = build_discover_align_cfg(mate2_strand_mode(strand_mode, cfg.pair_is_rc), cfg);

    struct PairStream {
        initial: VecDeque<(FastqChunk, FastqChunk)>,
        rx1: Option<mpsc::Receiver<Result<FastqChunk>>>,
        rx2: Option<mpsc::Receiver<Result<FastqChunk>>>,
        eof: bool,
    }
    let stream_mu = Mutex::new(PairStream {
        initial: initial_buf,
        rx1: if initial_eof { None } else { Some(rx1) },
        rx2: if initial_eof { None } else { Some(rx2) },
        eof: initial_eof,
    });
    let stop_flag = AtomicBool::new(false);
    let first_err: Mutex<Option<LangurError>> = Mutex::new(None);

    struct AbortPairOnPanic<'a> {
        stop_flag: &'a AtomicBool,
        stream_mu: &'a Mutex<PairStream>,
    }
    impl Drop for AbortPairOnPanic<'_> {
        fn drop(&mut self) {
            if std::thread::panicking() {
                self.stop_flag.store(true, Ordering::Release);
                let mut st = self.stream_mu.lock().unwrap_or_else(|e| e.into_inner());
                st.eof = true;
                st.rx1 = None;
                st.rx2 = None;
                st.initial.clear();
            }
        }
    }

    let worker_outs: Vec<(GeneClipMap, u64, u64, u64)> = (0..n_workers)
        .into_par_iter()
        .map(|_| {
            let _abort_guard = AbortPairOnPanic {
                stop_flag: &stop_flag,
                stream_mu: &stream_mu,
            };
            let mut scratch = AlignScratch::new(&cfg1);
            let mut orient_buf = Vec::with_capacity(256);
            let mut local = GeneClipMap::default();
            let mut nm = 0u64;
            let mut nc = 0u64;
            let mut nr = 0u64;

            loop {
                if stop_flag.load(Ordering::Acquire) {
                    break;
                }
                let next_item = {
                    let mut st = stream_mu.lock().unwrap_or_else(|e| e.into_inner());
                    if stop_flag.load(Ordering::Acquire) {
                        None
                    } else if let Some(pair) = st.initial.pop_front() {
                        Some(pair)
                    } else if st.eof {
                        None
                    } else if let (Some(ref r1), Some(ref r2)) = (&st.rx1, &st.rx2) {
                        match recv_paired_chunks(r1, r2, p1, p2) {
                            Some(Ok(pair)) => Some(pair),
                            Some(Err(e)) => {
                                let mut fe = first_err.lock().unwrap_or_else(|x| x.into_inner());
                                if fe.is_none() {
                                    *fe = Some(e);
                                }
                                stop_flag.store(true, Ordering::Release);
                                st.eof = true;
                                st.rx1 = None;
                                st.rx2 = None;
                                None
                            }
                            None => {
                                st.eof = true;
                                st.rx1 = None;
                                st.rx2 = None;
                                None
                            }
                        }
                    } else {
                        st.eof = true;
                        None
                    }
                };
                let Some((c1, c2)) = next_item else {
                    break;
                };
                let (m, cl, rs) = process_paired_chunk_for_clips(
                    idx,
                    &c1,
                    &c2,
                    &cfg1,
                    &cfg2,
                    cfg,
                    &mut scratch,
                    &mut orient_buf,
                    &mut local,
                    anchor_anno,
                );
                nm += m;
                nc += cl;
                nr += rs;
                let _ = tx_free1.try_send(c1);
                let _ = tx_free2.try_send(c2);
            }

            (local, nm, nc, nr)
        })
        .collect();

    drop(stream_mu);
    drop(tx_free1);
    drop(tx_free2);
    let r1_join = t1.join();
    let r2_join = t2.join();
    if r1_join.is_err() || r2_join.is_err() {
        return Err(LangurError::InvalidParam(
            "paired FASTQ reader thread panicked".into(),
        ));
    }
    if let Some(e) = first_err.into_inner().unwrap_or_else(|x| x.into_inner()) {
        return Err(e);
    }

    let mut total_mates = 0u64;
    let mut total_clips = 0u64;
    let mut total_rescued = 0u64;
    for (local, nm, nc, nr) in worker_outs {
        merge_clip_maps(sample_clips, local);
        total_mates += nm;
        total_clips += nc;
        total_rescued += nr;
    }

    Ok((total_mates, total_clips, total_rescued, strand_mode))
}

fn probe_wave_strand_refs(idx: &MmapIndex, wave: &[&FastqChunk], cfg: &DiscoverConfig) -> (StrandMode, u64, u64) {
    let probe_cfg = AlignConfig {
        strand_mode: StrandMode::Unstranded,
        pair_is_rc: cfg.pair_is_rc,
        max_decoy_candidates: 0,
        ..Default::default()
    };
    let mut budgets = Vec::with_capacity(wave.len());
    let mut rem = AUTO_STRAND_PROBE_LIMIT;
    for c in wave {
        let take = c.len().min(rem);
        budgets.push(take);
        rem -= take;
    }
    let counts: Vec<(u64, u64)> = wave
        .par_iter()
        .zip(budgets.par_iter())
        .map(|(chunk, &lim)| {
            if lim == 0 {
                return (0, 0);
            }
            let mut scratch = AlignScratch::new(&probe_cfg);
            let mut n_sense = 0u64;
            let mut n_anti = 0u64;
            for i in 0..lim {
                if let SingleAlignOutcome::Mapped(alns) =
                    align_single_read(idx, chunk.seq(i), &probe_cfg, &mut scratch)
                {
                    if alns.len() == 1 {
                        if alns[0].read_is_sense {
                            n_sense += 1;
                        } else {
                            n_anti += 1;
                        }
                    }
                }
            }
            (n_sense, n_anti)
        })
        .collect();
    let mut tot_s = 0u64;
    let mut tot_a = 0u64;
    for (s, a) in counts {
        tot_s += s;
        tot_a += a;
    }
    (classify_auto_strand(tot_s, tot_a), tot_s, tot_a)
}

fn merge_clip_maps(dst: &mut GeneClipMap, src: GeneClipMap) {
    for (gid, cmap) in src {
        let target = dst.entry(gid).or_default();
        for (k, v) in cmap {
            let e = target.entry(k).or_insert(0);
            *e = e.saturating_add(v);
        }
    }
}

fn scan_fastq_file(
    idx: &MmapIndex,
    path: &Path,
    mut strand_mode: StrandMode,
    cfg: &DiscoverConfig,
    sample_clips: &mut GeneClipMap,
    anchor_anno: Option<&AnchorCounters>,
) -> Result<(u64, u64, StrandMode)> {
    let chunk_size = cfg.chunk_size.max(1);
    let n_workers = rayon::current_num_threads().max(1);
    let chan_cap = n_workers.clamp(4, cfg.chunks_per_wave.max(4));
    let free_cap = chan_cap + n_workers + cfg.chunks_per_wave.max(4);

    let (tx, rx) = mpsc::sync_channel::<Result<FastqChunk>>(chan_cap);
    let (tx_free, rx_free) = mpsc::sync_channel::<FastqChunk>(free_cap);
    let t1 = spawn_discover_fastq_reader(path.to_path_buf(), cfg.force_gz, chunk_size, tx, rx_free);

    let mut initial_buf: VecDeque<FastqChunk> = VecDeque::new();
    let mut initial_eof = false;
    if strand_mode == StrandMode::Auto {
        let mut probed = 0usize;
        let max_chunks = cfg.chunks_per_wave.max(1);
        while initial_buf.len() < max_chunks && probed < AUTO_STRAND_PROBE_LIMIT {
            match rx.recv() {
                Ok(Ok(chunk)) => {
                    probed += chunk.len();
                    initial_buf.push_back(chunk);
                }
                Ok(Err(e)) => {
                    drop(rx);
                    drop(tx_free);
                    let _ = t1.join();
                    return Err(e);
                }
                Err(_) => {
                    initial_eof = true;
                    break;
                }
            }
        }
        if initial_buf.is_empty() {
            drop(rx);
            drop(tx_free);
            if t1.join().is_err() {
                return Err(LangurError::InvalidParam(
                    "FASTQ reader thread panicked".into(),
                ));
            }
            return Ok((0, 0, strand_mode));
        }
        let refs: Vec<&FastqChunk> = initial_buf.iter().collect();
        let (resolved, ns, na) = probe_wave_strand_refs(idx, &refs, cfg);
        eprintln!(
            "  --stranded auto ({}): resolved {} (unique sense={}, antisense={})",
            path.display(),
            resolved.as_str(),
            ns,
            na
        );
        strand_mode = resolved;
    }

    let align_cfg = build_discover_align_cfg(strand_mode, cfg);
    struct SingleStream {
        initial: VecDeque<FastqChunk>,
        rx: Option<mpsc::Receiver<Result<FastqChunk>>>,
        eof: bool,
    }
    let stream_mu = Mutex::new(SingleStream {
        initial: initial_buf,
        rx: if initial_eof { None } else { Some(rx) },
        eof: initial_eof,
    });
    let stop_flag = AtomicBool::new(false);
    let first_err: Mutex<Option<LangurError>> = Mutex::new(None);

    struct AbortSingleOnPanic<'a> {
        stop_flag: &'a AtomicBool,
        stream_mu: &'a Mutex<SingleStream>,
    }
    impl Drop for AbortSingleOnPanic<'_> {
        fn drop(&mut self) {
            if std::thread::panicking() {
                self.stop_flag.store(true, Ordering::Release);
                let mut st = self.stream_mu.lock().unwrap_or_else(|e| e.into_inner());
                st.eof = true;
                st.rx = None;
                st.initial.clear();
            }
        }
    }

    let worker_outs: Vec<(GeneClipMap, u64, u64)> = (0..n_workers)
        .into_par_iter()
        .map(|_| {
            let _abort_guard = AbortSingleOnPanic {
                stop_flag: &stop_flag,
                stream_mu: &stream_mu,
            };
            let mut scratch = AlignScratch::new(&align_cfg);
            let mut orient_buf = Vec::with_capacity(256);
            let mut local = GeneClipMap::default();
            let mut nr = 0u64;
            let mut nc = 0u64;

            loop {
                if stop_flag.load(Ordering::Acquire) {
                    break;
                }
                let next_item = {
                    let mut st = stream_mu.lock().unwrap_or_else(|e| e.into_inner());
                    if stop_flag.load(Ordering::Acquire) {
                        None
                    } else if let Some(c) = st.initial.pop_front() {
                        Some(c)
                    } else if st.eof {
                        None
                    } else if let Some(ref rx_inner) = st.rx {
                        match rx_inner.recv() {
                            Ok(Ok(c)) => Some(c),
                            Ok(Err(e)) => {
                                let mut fe = first_err.lock().unwrap_or_else(|x| x.into_inner());
                                if fe.is_none() {
                                    *fe = Some(e);
                                }
                                stop_flag.store(true, Ordering::Release);
                                st.eof = true;
                                st.rx = None;
                                None
                            }
                            Err(_) => {
                                st.eof = true;
                                st.rx = None;
                                None
                            }
                        }
                    } else {
                        st.eof = true;
                        None
                    }
                };
                let Some(chunk) = next_item else {
                    break;
                };
                let (r, cl) = process_chunk_for_clips(
                    idx,
                    &chunk,
                    &align_cfg,
                    cfg,
                    &mut scratch,
                    &mut orient_buf,
                    &mut local,
                    anchor_anno,
                );
                nr += r;
                nc += cl;
                let _ = tx_free.try_send(chunk);
            }

            (local, nr, nc)
        })
        .collect();

    drop(stream_mu);
    drop(tx_free);
    let r1_join = t1.join();
    if r1_join.is_err() {
        return Err(LangurError::InvalidParam(
            "FASTQ reader thread panicked".into(),
        ));
    }
    if let Some(e) = first_err.into_inner().unwrap_or_else(|x| x.into_inner()) {
        return Err(e);
    }

    let mut total_reads = 0u64;
    let mut total_clips = 0u64;
    for (local, nr, nc) in worker_outs {
        merge_clip_maps(sample_clips, local);
        total_reads += nr;
        total_clips += nc;
    }

    Ok((total_reads, total_clips, strand_mode))
}

fn open_fasta_reader(path: &Path) -> Result<Box<dyn FastxReader>> {
    let mut f = File::open(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let (magic, n) = crate::annotate::read_magic_2(&mut f).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    // FIFO-safe header peek via Cursor::chain (zero seek required for process substitution / pipes)
    let chained = io::Cursor::new(magic[..n].to_vec()).chain(f);
    let stream: Box<dyn Read + Send> = if n == 2 && magic == [0x1F, 0x8B] {
        Box::new(MultiGzDecoder::new(BufReader::with_capacity(256 * 1024, chained)))
    } else {
        Box::new(BufReader::with_capacity(256 * 1024, chained))
    };
    parse_fastx_reader(stream)
        .map_err(|e| LangurError::Fasta(format!("failed to open FASTA {}: {e}", path.display())))
}

/// Sorted `(kmer_10, pos_in_gene_tx_seq)` local index for fast exact `O(log L)` seeding.
struct LocalKmerIndex {
    entries: Vec<(u32, u32)>,
}

impl LocalKmerIndex {
    fn build(seq: &[u8], start: usize, end: usize) -> Self {
        let s = start.min(seq.len());
        let e = end.min(seq.len());
        if e < s + SEED_K {
            return Self {
                entries: Vec::new(),
            };
        }
        let mut entries = Vec::with_capacity(e - s - SEED_K + 1);
        let mut kmer = 0u32;
        let mut valid = 0usize;
        for (idx, &b) in seq[s..e].iter().enumerate() {
            let code = base_to_2bit(b);
            if code < 4 {
                kmer = ((kmer << 2) | (code as u32)) & SEED_MASK;
                valid += 1;
                if valid >= SEED_K {
                    let pos = (s + idx + 1 - SEED_K) as u32;
                    entries.push((kmer, pos));
                }
            } else {
                kmer = 0;
                valid = 0;
            }
        }
        entries.sort_unstable();
        Self { entries }
    }

    #[inline]
    fn lookup(&self, kmer: u32) -> &[(u32, u32)] {
        let lo = self.entries.partition_point(|&(k, _)| k < kmer);
        let mut hi = lo;
        while hi < self.entries.len() && self.entries[hi].0 == kmer {
            hi += 1;
        }
        &self.entries[lo..hi]
    }
}

#[inline]
fn encode_seed10(bases: &[u8]) -> Option<u32> {
    if bases.len() < SEED_K {
        return None;
    }
    let mut k = 0u32;
    for &b in &bases[..SEED_K] {
        let code = base_to_2bit(b);
        if code >= 4 {
            return None;
        }
        k = (k << 2) | (code as u32);
    }
    Some(k)
}

/// Paired canonical donor/acceptor splice dinucleotides:
/// - `GT-AG` (rank 0, major U2 spliceosome)
/// - `GC-AG` (rank 1, non-canonical U2 spliceosome)
/// - `AT-AC` (rank 2, minor U12 spliceosome)
#[inline]
fn donor_motif_code(seq: &[u8], t_don: usize) -> Option<u8> {
    if t_don + 2 >= seq.len() {
        return None;
    }
    match (seq[t_don + 1], seq[t_don + 2]) {
        (b'G', b'T') => Some(0),
        (b'G', b'C') => Some(1),
        (b'A', b'T') => Some(2),
        _ => None,
    }
}

#[inline]
fn acceptor_motif_code(seq: &[u8], t_acc: usize) -> Option<u8> {
    if t_acc < 2 || t_acc > seq.len() {
        return None;
    }
    match (seq[t_acc - 2], seq[t_acc - 1]) {
        (b'A', b'G') => Some(0),
        (b'A', b'C') => Some(1),
        _ => None,
    }
}

#[inline]
fn canonical_motif_rank(seq: &[u8], t_don: usize, t_acc: usize) -> Option<(u8, &'static str)> {
    match (donor_motif_code(seq, t_don)?, acceptor_motif_code(seq, t_acc)?) {
        (0, 0) => Some((0, "GT-AG")),
        (1, 0) => Some((1, "GC-AG")),
        (2, 1) => Some((2, "AT-AC")),
        _ => None,
    }
}

#[inline]
fn clip_max_mismatches(qlen: usize) -> u32 {
    if qlen >= 32 {
        2
    } else if qlen >= 16 {
        1
    } else {
        0
    }
}

#[inline]
fn count_mismatches_limited(a: &[u8], b: &[u8], limit: u32) -> Option<u32> {
    let mut mm = 0u32;
    for (&x, &y) in a.iter().zip(b.iter()) {
        if x != y || x == b'N' {
            mm += 1;
            if mm > limit {
                return None;
            }
        }
    }
    Some(mm)
}

/// Resolve all collapsed clips for a single candidate gene against its 5'->3' transcript-oriented
/// genomic sequence, returning newly discovered canonical junctions `(intron_start, intron_end, motif, reads)`.
fn discover_gene_junctions(
    idx: &MmapIndex,
    gene_id: u32,
    chrom_seq: &[u8],
    clips: &FxHashMap<ClipKey, ClipSupport>,
    anchor_anno: &AnchorAnnoMap,
    cfg: &DiscoverConfig,
) -> Vec<(u32, u32, &'static str, u32)> {
    let gene = &idx.genes()[gene_id as usize];
    let is_pos = gene.is_pos_strand();
    let g_start = gene.genomic_start;
    let g_end = gene.genomic_end;
    if g_start == 0 || g_end < g_start || (g_end as usize) > chrom_seq.len() {
        return Vec::new();
    }
    let nodes = idx.gene_nodes(gene_id);

    // Gene-level & directional support prefilter: allow split-support junctions
    // (e.g. 2 donor-side + 2 acceptor-side reads reaching min_reads=3) by only skipping
    // an anchor when its own support plus all opposite-side clips in the gene cannot reach min_reads.
    let mut anchor_totals: FxHashMap<(u16, ClipKind), u32> = FxHashMap::default();
    let mut total_don_clips = 0u32;
    let mut total_acc_clips = 0u32;
    for (k, sup) in clips {
        let e = anchor_totals.entry((k.node_id, k.kind)).or_insert(0);
        *e = e.saturating_add(sup.total);
        if k.kind.is_donor() {
            total_don_clips = total_don_clips.saturating_add(sup.total);
        } else {
            total_acc_clips = total_acc_clips.saturating_add(sup.total);
        }
    }
    if total_don_clips.saturating_add(total_acc_clips) < cfg.min_reads {
        return Vec::new();
    }
    let anchor_can_reach_min = |tot: u32, kind: ClipKind| -> bool {
        let opp = if kind.is_donor() {
            total_acc_clips
        } else {
            total_don_clips
        };
        tot.saturating_add(opp) >= cfg.min_reads
    };

    // Extract 5'->3' transcript-oriented genomic span of gene G (with optional flank padding
    // beyond annotated gene_start/gene_end to recover cryptic alternative first/last exons).
    let ext_start = g_start.saturating_sub(cfg.flank_pad).max(1);
    let ext_end = g_end.saturating_add(cfg.flank_pad).min(chrom_seq.len() as u32);
    let raw_span = &chrom_seq[(ext_start as usize - 1)..(ext_end as usize)];
    let span_len = raw_span.len();
    let mut gene_tx_seq = Vec::with_capacity(span_len);
    if is_pos {
        append_normalized(raw_span, &mut gene_tx_seq);
    } else {
        append_revcomp_normalized(raw_span, &mut gene_tx_seq);
    }

    // Helper: map CSG node to 0-based transcript-oriented [t_5p, t_3p] inclusive within `gene_tx_seq`
    let node_t_bounds = |nid: u16| -> (usize, usize) {
        let n = &nodes[nid as usize];
        if is_pos {
            let t5 = (n.genomic_coord.saturating_sub(ext_start)) as usize;
            let t3 = t5 + (n.len as usize).saturating_sub(1);
            (t5, t3)
        } else {
            let hi_g = n.genomic_coord + n.len.saturating_sub(1);
            let t5 = (ext_end.saturating_sub(hi_g)) as usize;
            let t3 = t5 + (n.len as usize).saturating_sub(1);
            (t5, t3)
        }
    };

    // Build set of already-annotated junctions (t_don, t_acc) + sorted annotated donors/acceptors
    let mut anno_set: FxHashSet<(usize, usize)> = FxHashSet::default();
    for aj in idx.gene_anno_junctions(gene_id) {
        if (aj.src_node as usize) < nodes.len() && (aj.dst_node as usize) < nodes.len() {
            let (_, td) = node_t_bounds(aj.src_node);
            let (ta, _) = node_t_bounds(aj.dst_node);
            anno_set.insert((td, ta));
        }
    }
    let nodes_contiguous_idx = |a: usize, b: usize| -> bool {
        if is_pos {
            nodes[a].genomic_coord + nodes[a].len == nodes[b].genomic_coord
        } else {
            nodes[b].genomic_coord + nodes[b].len == nodes[a].genomic_coord
        }
    };
    let mut anno_acceptors: Vec<(usize, u16, usize)> = Vec::new();
    let mut anno_donors: Vec<(usize, u16, usize)> = Vec::new();
    for (i, n) in nodes.iter().enumerate() {
        let (t5, t3) = node_t_bounds(i as u16);
        if n.left_edge().is_acceptor() {
            // Contiguous exonic span starting at acceptor `i` (prevents < 48 bp exons from bleeding into intron)
            let mut ex_len = n.len as usize;
            let mut j = i;
            while j + 1 < nodes.len() && nodes_contiguous_idx(j, j + 1) {
                j += 1;
                ex_len += nodes[j].len as usize;
            }
            anno_acceptors.push((t5, i as u16, ex_len));
        }
        if n.right_edge().is_donor() {
            // Contiguous exonic span ending at donor `i`
            let mut ex_len = n.len as usize;
            let mut j = i;
            while j > 0 && nodes_contiguous_idx(j - 1, j) {
                j -= 1;
                ex_len += nodes[j].len as usize;
            }
            anno_donors.push((t3, i as u16, ex_len));
        }
    }
    anno_acceptors.sort_unstable_by_key(|&(t, _, _)| t);
    anno_acceptors.dedup_by_key(|x| x.0);
    anno_donors.sort_unstable_by_key(|&(t, _, _)| t);
    anno_donors.dedup_by_key(|x| x.0);

    // Compute tight active search sub-interval [win_lo, win_hi) across qualifying boundary anchors
    let mut win_lo = span_len;
    let mut win_hi = 0usize;
    let mut has_boundary_anchor = false;
    for (&(nid, kind), &tot) in &anchor_totals {
        if !anchor_can_reach_min(tot, kind) || (nid as usize) >= nodes.len() {
            continue;
        }
        let (t5, t3) = node_t_bounds(nid);
        match kind {
            ClipKind::BoundaryDonor => {
                has_boundary_anchor = true;
                let lo = (t3 + 1 + cfg.min_intron as usize)
                    .saturating_sub(MAX_BOUNDARY_SLACK as usize)
                    .min(span_len);
                let hi = (t3 + 1 + cfg.max_intron as usize + MAX_CLIP_PACKED_LEN + MAX_BOUNDARY_SLACK as usize)
                    .min(span_len);
                win_lo = win_lo.min(lo);
                win_hi = win_hi.max(hi);
            }
            ClipKind::BoundaryAcceptor => {
                has_boundary_anchor = true;
                let lo = t5.saturating_sub(
                    1 + cfg.max_intron as usize + MAX_CLIP_PACKED_LEN + MAX_BOUNDARY_SLACK as usize,
                );
                let hi = t5
                    .saturating_sub(cfg.min_intron as usize)
                    .saturating_add(MAX_BOUNDARY_SLACK as usize)
                    .min(span_len);
                win_lo = win_lo.min(lo);
                win_hi = win_hi.max(hi);
            }
            ClipKind::MidExonDonor | ClipKind::MidExonAcceptor => {}
        }
    }

    let kmer_idx = if has_boundary_anchor && win_hi >= win_lo + SEED_K {
        Some(LocalKmerIndex::build(&gene_tx_seq, win_lo, win_hi))
    } else {
        None
    };

    let track_sample = cfg.min_frac > 0.0 || cfg.min_sample_reads > 0;
    struct NovelAccum {
        motif: &'static str,
        total_reads: u32,
        /// Per-`(anchor_node_id, is_donor_side, sample_idx)` resolved novel read support.
        by_anchor_sample: FxHashMap<(u16, bool, u16), u32>,
    }
    type MicroexonCand = (u8, u32, usize, usize, usize, u16, &'static str, &'static str);
    let mut novel_counts: FxHashMap<(usize, usize), NovelAccum> = FxHashMap::default();
    let mut novel_at_anchor_sample: FxHashMap<(u16, bool, u16), u32> = FxHashMap::default();
    let mut clip_buf = [0u8; MAX_CLIP_PACKED_LEN];
    let mut cand_positions: Vec<usize> = Vec::with_capacity(64);

    let record_novel = |td: usize,
                        ta: usize,
                        motif_str: &'static str,
                        cnt: u32,
                        anchor_nid: u16,
                        anchor_is_don: bool,
                        sup: &ClipSupport,
                        anno_set: &FxHashSet<(usize, usize)>,
                        novel_counts: &mut FxHashMap<(usize, usize), NovelAccum>,
                        novel_at_anchor_sample: &mut FxHashMap<(u16, bool, u16), u32>| {
        if anno_set.contains(&(td, ta)) {
            return;
        }
        let e = novel_counts.entry((td, ta)).or_insert_with(|| NovelAccum {
            motif: motif_str,
            total_reads: 0,
            by_anchor_sample: FxHashMap::default(),
        });
        e.total_reads = e.total_reads.saturating_add(cnt);
        if track_sample {
            for &(s_idx, s_cnt) in &sup.per_sample {
                let k = (anchor_nid, anchor_is_don, s_idx);
                let se = e.by_anchor_sample.entry(k).or_insert(0);
                *se = se.saturating_add(s_cnt);
                let na = novel_at_anchor_sample.entry(k).or_insert(0);
                *na = na.saturating_add(s_cnt);
            }
        }
    };

    for (key, sup) in clips {
        let cnt = sup.total;
        let a_tot = anchor_totals
            .get(&(key.node_id, key.kind))
            .copied()
            .unwrap_or(0);
        if !anchor_can_reach_min(a_tot, key.kind) {
            continue;
        }
        let clen = unpack_clip_2bit(key.seq_packed, key.seq_len, &mut clip_buf);
        let (t5, t3) = node_t_bounds(key.node_id);

        match key.kind {
            ClipKind::BoundaryDonor => {
                let Some(ref kmer_idx) = kmer_idx else {
                    continue;
                };
                let b_off = key.cut_or_off as usize;
                if clen < (cfg.min_clip as usize) + b_off {
                    continue;
                }
                let td = t3;
                if donor_motif_code(&gene_tx_seq, td).is_none() {
                    continue;
                }
                if b_off > 0 {
                    if td + 1 < b_off || td + 1 - b_off < t5 {
                        continue;
                    }
                    if count_mismatches_limited(
                        &clip_buf[..b_off],
                        &gene_tx_seq[td + 1 - b_off..=td],
                        1,
                    )
                    .is_none()
                    {
                        continue;
                    }
                }
                let q_slice = &clip_buf[b_off..clen];
                let qlen = q_slice.len();
                if qlen < (cfg.min_clip as usize) {
                    continue;
                }
                let max_mm = clip_max_mismatches(qlen);
                let search_lo = td + 1 + (cfg.min_intron as usize);
                let search_hi = (td + 1 + (cfg.max_intron as usize)).min(span_len.saturating_sub(qlen));
                if search_lo <= search_hi {
                    cand_positions.clear();
                    // Pigeonhole seeding: 1 seed (0 mm), 2 end seeds (1 mm), 3 spaced seeds (2 mm)
                    let seed_offsets: [Option<usize>; 3] = match max_mm {
                        0 => [Some(0), None, None],
                        1 => [Some(0), Some(qlen - SEED_K), None],
                        _ => [Some(0), Some((qlen - SEED_K) / 2), Some(qlen - SEED_K)],
                    };
                    for off_opt in seed_offsets {
                        let Some(off) = off_opt else { continue };
                        let cap = cand_positions.len() + SEED_CAND_CAP;
                        if let Some(sk) = encode_seed10(&q_slice[off..off + SEED_K]) {
                            for &(_, pos) in kmer_idx.lookup(sk) {
                                let p = pos as usize;
                                if p >= off {
                                    let ta = p - off;
                                    if ta >= search_lo
                                        && ta <= search_hi
                                        && canonical_motif_rank(&gene_tx_seq, td, ta).is_some()
                                    {
                                        cand_positions.push(ta);
                                        if cand_positions.len() >= cap {
                                            break;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    cand_positions.sort_unstable();
                    cand_positions.dedup();

                    let mut best_hit: Option<(u32, u8, usize, &'static str)> = None;
                    let mut tied = false;
                    for &ta in &cand_positions {
                        let Some((m_rank, motif_str)) = canonical_motif_rank(&gene_tx_seq, td, ta)
                        else {
                            continue;
                        };
                        if let Some(mm) =
                            count_mismatches_limited(q_slice, &gene_tx_seq[ta..ta + qlen], max_mm)
                        {
                            let cand = (mm, m_rank, ta, motif_str);
                            match best_hit {
                                None => {
                                    best_hit = Some(cand);
                                    tied = false;
                                }
                                Some(cur) => {
                                    let ord = (mm, m_rank).cmp(&(cur.0, cur.1));
                                    if ord.is_lt() {
                                        best_hit = Some(cand);
                                        tied = false;
                                    } else if ord.is_eq() && ta != cur.2 {
                                        tied = true;
                                    }
                                }
                            }
                        }
                    }

                    if !tied {
                        if let Some((_, _, ta, motif_str)) = best_hit {
                            record_novel(
                                td,
                                ta,
                                motif_str,
                                cnt,
                                key.node_id,
                                true,
                                sup,
                                &anno_set,
                                &mut novel_counts,
                                &mut novel_at_anchor_sample,
                            );
                            continue;
                        }
                    }
                    if tied {
                        continue;
                    }
                }

                // 2-step cryptic microexon rescue: `td -> [me_start..=me_end] -> ta_next`
                // Triggers only when contiguous matching found no hit and clip suffix matches an
                // annotated downstream exon (`>= MICROEXON_MIN_EXON_SUF` bp).
                if qlen >= MICROEXON_MIN_LEN + MICROEXON_MIN_EXON_SUF {
                    let mut me_best: Option<MicroexonCand> = None;
                    let mut me_tied = false;
                    let min_in = cfg.min_intron as usize;
                    for &(ta_next, ta_nid, partner_ex_len) in &anno_acceptors {
                        if ta_next <= td + 2 * min_in + MICROEXON_MIN_LEN {
                            continue;
                        }
                        if ta_next - td > cfg.max_intron as usize {
                            break;
                        }
                        if acceptor_motif_code(&gene_tx_seq, ta_next).is_none() {
                            continue;
                        }
                        let max_me = MICROEXON_MAX_LEN.min(qlen - MICROEXON_MIN_EXON_SUF);
                        for me_len in MICROEXON_MIN_LEN..=max_me {
                            let suf_len = (qlen - me_len).min(partner_ex_len);
                            if suf_len < MICROEXON_MIN_EXON_SUF || ta_next + suf_len > span_len {
                                continue;
                            }
                            let suf_mm_lim = if suf_len >= 16 { 1u32 } else { 0u32 };
                            let Some(suf_mm) = count_mismatches_limited(
                                &q_slice[me_len..me_len + suf_len],
                                &gene_tx_seq[ta_next..ta_next + suf_len],
                                suf_mm_lim,
                            ) else {
                                continue;
                            };
                            let intr_lo = td + 1 + min_in;
                            let intr_hi = ta_next.saturating_sub(min_in + me_len);
                            if intr_lo > intr_hi {
                                continue;
                            }
                            let me_seq = &q_slice[..me_len];
                            let me_mm_lim = if me_len >= 14 { 1u32 } else { 0u32 };
                            cand_positions.clear();
                            if me_len >= SEED_K {
                                if let Some(s1) = encode_seed10(&me_seq[..SEED_K]) {
                                    for &(_, pos) in kmer_idx.lookup(s1) {
                                        let p = pos as usize;
                                        if p >= intr_lo && p <= intr_hi {
                                            cand_positions.push(p);
                                        }
                                    }
                                }
                                if me_mm_lim > 0 && me_len > SEED_K {
                                    let off2 = me_len - SEED_K;
                                    if let Some(s2) = encode_seed10(&me_seq[off2..me_len]) {
                                        for &(_, pos) in kmer_idx.lookup(s2) {
                                            let p = pos as usize;
                                            if p >= off2 {
                                                let ms = p - off2;
                                                if ms >= intr_lo && ms <= intr_hi {
                                                    cand_positions.push(ms);
                                                }
                                            }
                                        }
                                    }
                                }
                                cand_positions.sort_unstable();
                                cand_positions.dedup();
                            } else if intr_hi - intr_lo <= MICROEXON_DIRECT_SCAN_MAX_INTRON {
                                let b0 = me_seq[0];
                                let b1 = me_seq[1];
                                for ms in intr_lo..=intr_hi {
                                    if gene_tx_seq[ms] == b0 && gene_tx_seq[ms + 1] == b1 {
                                        cand_positions.push(ms);
                                    }
                                }
                            }
                            for &ms in &cand_positions {
                                let me_end = ms + me_len - 1;
                                let Some((r1, m1)) = canonical_motif_rank(&gene_tx_seq, td, ms)
                                else {
                                    continue;
                                };
                                let Some((r2, m2)) =
                                    canonical_motif_rank(&gene_tx_seq, me_end, ta_next)
                                else {
                                    continue;
                                };
                                let Some(me_mm) = count_mismatches_limited(
                                    me_seq,
                                    &gene_tx_seq[ms..ms + me_len],
                                    me_mm_lim,
                                ) else {
                                    continue;
                                };
                                let tot_mm = suf_mm + me_mm;
                                let tot_rank = r1 + r2;
                                let cand = (tot_rank, tot_mm, ms, me_end, ta_next, ta_nid, m1, m2);
                                match me_best {
                                    None => {
                                        me_best = Some(cand);
                                        me_tied = false;
                                    }
                                    Some(cur) => {
                                        let ord = (tot_mm, tot_rank).cmp(&(cur.1, cur.0));
                                        if ord.is_lt() {
                                            me_best = Some(cand);
                                            me_tied = false;
                                        } else if ord.is_eq()
                                            && (ms != cur.2 || me_end != cur.3 || ta_next != cur.4)
                                        {
                                            me_tied = true;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    if !me_tied {
                        if let Some((_, _, ms, me_end, ta_next, ta_nid, m1, m2)) = me_best {
                            record_novel(
                                td,
                                ms,
                                m1,
                                cnt,
                                key.node_id,
                                true,
                                sup,
                                &anno_set,
                                &mut novel_counts,
                                &mut novel_at_anchor_sample,
                            );
                            record_novel(
                                me_end,
                                ta_next,
                                m2,
                                cnt,
                                ta_nid,
                                false,
                                sup,
                                &anno_set,
                                &mut novel_counts,
                                &mut novel_at_anchor_sample,
                            );
                        }
                    }
                }
            }
            ClipKind::BoundaryAcceptor => {
                let Some(ref kmer_idx) = kmer_idx else {
                    continue;
                };
                let b_off = key.cut_or_off as usize;
                if clen < (cfg.min_clip as usize) + b_off {
                    continue;
                }
                let ta = t5;
                if acceptor_motif_code(&gene_tx_seq, ta).is_none() {
                    continue;
                }
                if b_off > 0 {
                    if ta + b_off > span_len || ta + b_off - 1 > t3 {
                        continue;
                    }
                    if count_mismatches_limited(
                        &clip_buf[clen - b_off..clen],
                        &gene_tx_seq[ta..ta + b_off],
                        1,
                    )
                    .is_none()
                    {
                        continue;
                    }
                }
                let q_slice = &clip_buf[..clen - b_off];
                let qlen = q_slice.len();
                if qlen < (cfg.min_clip as usize) {
                    continue;
                }
                let max_mm = clip_max_mismatches(qlen);
                let search_hi = ta.saturating_sub(1 + (cfg.min_intron as usize));
                let search_lo = ta
                    .saturating_sub(1 + (cfg.max_intron as usize))
                    .max(qlen.saturating_sub(1));
                if search_lo <= search_hi && search_hi + 2 < span_len {
                    cand_positions.clear();
                    let seed_offsets: [Option<usize>; 3] = match max_mm {
                        0 => [Some(qlen - SEED_K), None, None],
                        1 => [Some(qlen - SEED_K), Some(0), None],
                        _ => [Some(qlen - SEED_K), Some((qlen - SEED_K) / 2), Some(0)],
                    };
                    for off_opt in seed_offsets {
                        let Some(off) = off_opt else { continue };
                        let cap = cand_positions.len() + SEED_CAND_CAP;
                        if let Some(sk) = encode_seed10(&q_slice[off..off + SEED_K]) {
                            let tail_to_td = qlen - off - 1;
                            for &(_, pos) in kmer_idx.lookup(sk) {
                                let td = (pos as usize) + tail_to_td;
                                if td >= search_lo
                                    && td <= search_hi
                                    && canonical_motif_rank(&gene_tx_seq, td, ta).is_some()
                                {
                                    cand_positions.push(td);
                                    if cand_positions.len() >= cap {
                                        break;
                                    }
                                }
                            }
                        }
                    }
                    cand_positions.sort_unstable();
                    cand_positions.dedup();

                    let mut best_hit: Option<(u32, u8, usize, &'static str)> = None;
                    let mut tied = false;
                    for &td in &cand_positions {
                        let Some((m_rank, motif_str)) = canonical_motif_rank(&gene_tx_seq, td, ta)
                        else {
                            continue;
                        };
                        let ref_start = td + 1 - qlen;
                        if let Some(mm) = count_mismatches_limited(
                            q_slice,
                            &gene_tx_seq[ref_start..td + 1],
                            max_mm,
                        ) {
                            let cand = (mm, m_rank, td, motif_str);
                            match best_hit {
                                None => {
                                    best_hit = Some(cand);
                                    tied = false;
                                }
                                Some(cur) => {
                                    let ord = (mm, m_rank).cmp(&(cur.0, cur.1));
                                    if ord.is_lt() {
                                        best_hit = Some(cand);
                                        tied = false;
                                    } else if ord.is_eq() && td != cur.2 {
                                        tied = true;
                                    }
                                }
                            }
                        }
                    }

                    if !tied {
                        if let Some((_, _, td, motif_str)) = best_hit {
                            record_novel(
                                td,
                                ta,
                                motif_str,
                                cnt,
                                key.node_id,
                                false,
                                sup,
                                &anno_set,
                                &mut novel_counts,
                                &mut novel_at_anchor_sample,
                            );
                            continue;
                        }
                    }
                    if tied {
                        continue;
                    }
                }

                // 2-step cryptic microexon rescue (acceptor side): `td_prev -> [me_start..=me_end] -> ta`
                if qlen >= MICROEXON_MIN_LEN + MICROEXON_MIN_EXON_SUF {
                    let mut me_best: Option<MicroexonCand> = None;
                    let mut me_tied = false;
                    let min_in = cfg.min_intron as usize;
                    for &(td_prev, td_nid, partner_ex_len) in anno_donors.iter().rev() {
                        if td_prev + 2 * min_in + MICROEXON_MIN_LEN >= ta {
                            continue;
                        }
                        if ta - td_prev > cfg.max_intron as usize {
                            break;
                        }
                        if donor_motif_code(&gene_tx_seq, td_prev).is_none() {
                            continue;
                        }
                        let max_me = MICROEXON_MAX_LEN.min(qlen - MICROEXON_MIN_EXON_SUF);
                        for me_len in MICROEXON_MIN_LEN..=max_me {
                            let raw_pre = qlen - me_len;
                            let pre_len = raw_pre.min(partner_ex_len);
                            if pre_len < MICROEXON_MIN_EXON_SUF || td_prev + 1 < pre_len {
                                continue;
                            }
                            let pre_mm_lim = if pre_len >= 16 { 1u32 } else { 0u32 };
                            let Some(pre_mm) = count_mismatches_limited(
                                &q_slice[raw_pre - pre_len..raw_pre],
                                &gene_tx_seq[td_prev + 1 - pre_len..td_prev + 1],
                                pre_mm_lim,
                            ) else {
                                continue;
                            };
                            let intr_lo = td_prev + 1 + min_in;
                            let intr_hi = ta.saturating_sub(min_in + me_len);
                            if intr_lo > intr_hi {
                                continue;
                            }
                            let me_seq = &q_slice[raw_pre..];
                            let me_mm_lim = if me_len >= 14 { 1u32 } else { 0u32 };
                            cand_positions.clear();
                            if me_len >= SEED_K {
                                if let Some(s1) = encode_seed10(&me_seq[..SEED_K]) {
                                    for &(_, pos) in kmer_idx.lookup(s1) {
                                        let p = pos as usize;
                                        if p >= intr_lo && p <= intr_hi {
                                            cand_positions.push(p);
                                        }
                                    }
                                }
                                if me_mm_lim > 0 && me_len > SEED_K {
                                    let off2 = me_len - SEED_K;
                                    if let Some(s2) = encode_seed10(&me_seq[off2..me_len]) {
                                        for &(_, pos) in kmer_idx.lookup(s2) {
                                            let p = pos as usize;
                                            if p >= off2 {
                                                let ms = p - off2;
                                                if ms >= intr_lo && ms <= intr_hi {
                                                    cand_positions.push(ms);
                                                }
                                            }
                                        }
                                    }
                                }
                                cand_positions.sort_unstable();
                                cand_positions.dedup();
                            } else if intr_hi - intr_lo <= MICROEXON_DIRECT_SCAN_MAX_INTRON {
                                let b0 = me_seq[0];
                                let b1 = me_seq[1];
                                for ms in intr_lo..=intr_hi {
                                    if gene_tx_seq[ms] == b0 && gene_tx_seq[ms + 1] == b1 {
                                        cand_positions.push(ms);
                                    }
                                }
                            }
                            for &ms in &cand_positions {
                                let me_end = ms + me_len - 1;
                                let Some((r1, m1)) =
                                    canonical_motif_rank(&gene_tx_seq, td_prev, ms)
                                else {
                                    continue;
                                };
                                let Some((r2, m2)) = canonical_motif_rank(&gene_tx_seq, me_end, ta)
                                else {
                                    continue;
                                };
                                let Some(me_mm) = count_mismatches_limited(
                                    me_seq,
                                    &gene_tx_seq[ms..ms + me_len],
                                    me_mm_lim,
                                ) else {
                                    continue;
                                };
                                let tot_mm = pre_mm + me_mm;
                                let tot_rank = r1 + r2;
                                let cand = (tot_rank, tot_mm, ms, me_end, td_prev, td_nid, m1, m2);
                                match me_best {
                                    None => {
                                        me_best = Some(cand);
                                        me_tied = false;
                                    }
                                    Some(cur) => {
                                        let ord = (tot_mm, tot_rank).cmp(&(cur.1, cur.0));
                                        if ord.is_lt() {
                                            me_best = Some(cand);
                                            me_tied = false;
                                        } else if ord.is_eq()
                                            && (ms != cur.2 || me_end != cur.3 || td_prev != cur.4)
                                        {
                                            me_tied = true;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    if !me_tied {
                        if let Some((_, _, ms, me_end, td_prev, td_nid, m1, m2)) = me_best {
                            record_novel(
                                td_prev,
                                ms,
                                m1,
                                cnt,
                                td_nid,
                                true,
                                sup,
                                &anno_set,
                                &mut novel_counts,
                                &mut novel_at_anchor_sample,
                            );
                            record_novel(
                                me_end,
                                ta,
                                m2,
                                cnt,
                                key.node_id,
                                false,
                                sup,
                                &anno_set,
                                &mut novel_counts,
                                &mut novel_at_anchor_sample,
                            );
                        }
                    }
                }
            }
            ClipKind::MidExonDonor => {
                // Novel cryptic 5' donor inside an annotated exon (`t5 < td < t3`) splicing to
                // an annotated downstream acceptor `ta` (e.g. SF3B1/U2AF1 exon-truncating AD).
                let cut = key.cut_or_off as usize;
                if cut == 0 || t5 + cut > t3 + 1 || clen < cfg.min_clip as usize {
                    continue;
                }
                let td_raw = t5 + cut - 1;
                let q_all = &clip_buf[..clen];
                let mut best: Option<(u8, u32, u32, usize, usize, u16, &'static str)> = None;
                let mut tied = false;

                for shift in -MID_EXON_MICROHOMOLOGY..=MID_EXON_MICROHOMOLOGY {
                    let td_is = (td_raw as isize) + (shift as isize);
                    if td_is <= (t5 as isize) || td_is >= (t3 as isize) {
                        continue;
                    }
                    let td = td_is as usize;
                    if donor_motif_code(&gene_tx_seq, td).is_none() {
                        continue;
                    }
                    // If shift > 0, first `shift` bases of `q_all` belong to exon `td_raw+1..=td`
                    let (q_rem, ta_off) = if shift > 0 {
                        let sh = shift as usize;
                        if clen < (cfg.min_clip as usize) + sh {
                            continue;
                        }
                        if count_mismatches_limited(
                            &q_all[..sh],
                            &gene_tx_seq[td_raw + 1..=td],
                            0,
                        )
                        .is_none()
                        {
                            continue;
                        }
                        (&q_all[sh..], 0usize)
                    } else {
                        (q_all, (-shift) as usize)
                    };
                    let qlen = q_rem.len();
                    for &(ta, ta_nid, partner_ex_len) in &anno_acceptors {
                        if ta <= td + (cfg.min_intron as usize) {
                            continue;
                        }
                        if ta - td - 1 > cfg.max_intron as usize {
                            break;
                        }
                        let Some((m_rank, motif_str)) = canonical_motif_rank(&gene_tx_seq, td, ta)
                        else {
                            continue;
                        };
                        let cmp_len = qlen.min(partner_ex_len.saturating_sub(ta_off));
                        if cmp_len < cfg.min_clip as usize || ta + ta_off + cmp_len > span_len {
                            continue;
                        }
                        // If shift < 0, verify the `ta_off` over-aligned exon bases match `ta..ta+ta_off`
                        if ta_off > 0
                            && count_mismatches_limited(
                                &gene_tx_seq[td + 1..=td_raw],
                                &gene_tx_seq[ta..ta + ta_off],
                                0,
                            )
                            .is_none()
                        {
                            continue;
                        }
                        let max_mm = clip_max_mismatches(cmp_len);
                        if let Some(mm) = count_mismatches_limited(
                            &q_rem[..cmp_len],
                            &gene_tx_seq[ta + ta_off..ta + ta_off + cmp_len],
                            max_mm,
                        ) {
                            let cand = (m_rank, mm, shift.unsigned_abs(), td, ta, ta_nid, motif_str);
                            match best {
                                None => {
                                    best = Some(cand);
                                    tied = false;
                                }
                                Some(cur) => {
                                    let ord = (mm, m_rank, shift.unsigned_abs())
                                        .cmp(&(cur.1, cur.0, cur.2));
                                    if ord.is_lt() {
                                        best = Some(cand);
                                        tied = false;
                                    } else if ord.is_eq() && (td != cur.3 || ta != cur.4) {
                                        tied = true;
                                    }
                                }
                            }
                        }
                    }
                }
                if !tied {
                    if let Some((_, _, _, td, ta, ta_nid, motif_str)) = best {
                        record_novel(
                            td,
                            ta,
                            motif_str,
                            cnt,
                            ta_nid,
                            false,
                            sup,
                            &anno_set,
                            &mut novel_counts,
                            &mut novel_at_anchor_sample,
                        );
                    }
                }
            }
            ClipKind::MidExonAcceptor => {
                // Novel cryptic 3' acceptor inside an annotated exon (`t5 < ta < t3`) receiving
                // a splice from an annotated upstream donor `td` (e.g. SF3B1/U2AF1 cryptic AA).
                let cut = key.cut_or_off as usize;
                if cut == 0 || t5 + cut > t3 || clen < cfg.min_clip as usize {
                    continue;
                }
                let ta_raw = t5 + cut;
                let q_all = &clip_buf[..clen];
                let mut best: Option<(u8, u32, u32, usize, usize, u16, &'static str)> = None;
                let mut tied = false;

                for shift in -MID_EXON_MICROHOMOLOGY..=MID_EXON_MICROHOMOLOGY {
                    let ta_is = (ta_raw as isize) + (shift as isize);
                    if ta_is <= (t5 as isize) || ta_is >= (t3 as isize) {
                        continue;
                    }
                    let ta = ta_is as usize;
                    if acceptor_motif_code(&gene_tx_seq, ta).is_none() {
                        continue;
                    }
                    // If shift < 0, last `(-shift)` bases of `q_all` belong to exon `ta..ta_raw`
                    let (q_rem, td_back) = if shift < 0 {
                        let sh = (-shift) as usize;
                        if clen < (cfg.min_clip as usize) + sh {
                            continue;
                        }
                        if count_mismatches_limited(
                            &q_all[clen - sh..clen],
                            &gene_tx_seq[ta..ta_raw],
                            0,
                        )
                        .is_none()
                        {
                            continue;
                        }
                        (&q_all[..clen - sh], 0usize)
                    } else {
                        (q_all, shift as usize)
                    };
                    let qlen = q_rem.len();
                    for &(td, td_nid, partner_ex_len) in anno_donors.iter().rev() {
                        if td + (cfg.min_intron as usize) >= ta {
                            continue;
                        }
                        if ta - td - 1 > cfg.max_intron as usize {
                            break;
                        }
                        let Some((m_rank, motif_str)) = canonical_motif_rank(&gene_tx_seq, td, ta)
                        else {
                            continue;
                        };
                        let cmp_len = qlen.min(partner_ex_len.saturating_sub(td_back));
                        if cmp_len < cfg.min_clip as usize || td + 1 < td_back + cmp_len {
                            continue;
                        }
                        if td_back > 0
                            && count_mismatches_limited(
                                &gene_tx_seq[ta_raw..ta],
                                &gene_tx_seq[td + 1 - td_back..td + 1],
                                0,
                            )
                            .is_none()
                        {
                            continue;
                        }
                        let ref_end = td + 1 - td_back;
                        let max_mm = clip_max_mismatches(cmp_len);
                        if let Some(mm) = count_mismatches_limited(
                            &q_rem[qlen - cmp_len..],
                            &gene_tx_seq[ref_end - cmp_len..ref_end],
                            max_mm,
                        ) {
                            let cand = (m_rank, mm, shift.unsigned_abs(), td, ta, td_nid, motif_str);
                            match best {
                                None => {
                                    best = Some(cand);
                                    tied = false;
                                }
                                Some(cur) => {
                                    let ord = (mm, m_rank, shift.unsigned_abs())
                                        .cmp(&(cur.1, cur.0, cur.2));
                                    if ord.is_lt() {
                                        best = Some(cand);
                                        tied = false;
                                    } else if ord.is_eq() && (td != cur.3 || ta != cur.4) {
                                        tied = true;
                                    }
                                }
                            }
                        }
                    }
                }
                if !tied {
                    if let Some((_, _, _, td, ta, td_nid, motif_str)) = best {
                        record_novel(
                            td,
                            ta,
                            motif_str,
                            cnt,
                            td_nid,
                            true,
                            sup,
                            &anno_set,
                            &mut novel_counts,
                            &mut novel_at_anchor_sample,
                        );
                    }
                }
            }
        }
    }

    // Convert surviving novel junctions back to 1-based closed genomic introns [intron_start, intron_end]
    let mut out = Vec::new();
    for ((td, ta), acc) in novel_counts {
        let reads = acc.total_reads;
        if reads < cfg.min_reads || ta <= td + 1 {
            continue;
        }
        if track_sample {
            // Evaluate `(sample_reads, sample_max_frac)` JOINTLY per individual sample `s_idx` so
            // at least one sample must simultaneously satisfy `--min-sample-reads` AND `--min-frac`
            // (preventing a noisy deep sample + a 1/1 unexpressed sample from jointly passing).
            let mut per_sample: FxHashMap<u16, (u32, f64)> = FxHashMap::default();
            for (&(nid, is_don, s_idx), &r_as) in &acc.by_anchor_sample {
                let entry = per_sample.entry(s_idx).or_insert((0, 0.0));
                entry.0 = entry.0.saturating_add(r_as);
                if cfg.min_frac > 0.0 {
                    let anno_s = anchor_anno
                        .get(&(gene_id, nid, is_don))
                        .and_then(|v| {
                            v.binary_search_by_key(&s_idx, |&(si, _)| si)
                                .ok()
                                .map(|pos| v[pos].1)
                        })
                        .unwrap_or(0);
                    let nov_s = novel_at_anchor_sample
                        .get(&(nid, is_don, s_idx))
                        .copied()
                        .unwrap_or(r_as);
                    let denom = (anno_s as f64) + (nov_s as f64);
                    if denom > 0.0 {
                        let frac = (r_as as f64) / denom;
                        if frac > entry.1 {
                            entry.1 = frac;
                        }
                    }
                }
            }
            let passes_any_sample = per_sample.values().any(|&(s_reads, s_frac)| {
                s_reads >= cfg.min_sample_reads && (cfg.min_frac <= 0.0 || s_frac >= cfg.min_frac)
            });
            if !passes_any_sample {
                continue;
            }
        }
        let (intron_start, intron_end) = if is_pos {
            (ext_start + (td as u32) + 1, ext_start + (ta as u32) - 1)
        } else {
            (ext_end - ((ta as u32) - 1), ext_end - ((td as u32) + 1))
        };
        if intron_end >= intron_start {
            out.push((intron_start, intron_end, acc.motif, reads));
        }
    }
    out
}

/// Run the full two-pass `langur discover` pipeline over one or more FASTQ samples against
/// `idx` and `fasta_path`, returning sorted novel splice junctions and summary metrics.
pub fn discover_novel_junctions(
    idx: &MmapIndex,
    fasta_path: &Path,
    samples: &[DiscoverSample],
    cfg: &DiscoverConfig,
) -> Result<(Vec<DiscoveredJunction>, DiscoverSummary)> {
    cfg.validate()?;
    if samples.is_empty() {
        return Err(LangurError::InvalidParam(
            "langur discover requires at least one FASTQ input".into(),
        ));
    }

    // Pass 1: Parallel FASTQ stream collecting collapsed boundary soft-clips per gene
    // and (when --min-frac > 0) lock-free per-sample annotated splice-anchor read counts.
    let t1 = Instant::now();
    let track_sample = cfg.min_frac > 0.0 || cfg.min_sample_reads > 0;
    let mut global_clips: GlobalGeneClipMap = FxHashMap::default();
    let mut anchor_anno_map: AnchorAnnoMap = FxHashMap::default();
    let mut anchor_counters = if cfg.min_frac > 0.0 {
        Some(AnchorCounters::new(idx.nodes().len()))
    } else {
        None
    };
    let mut total_mates = 0u64;
    let mut total_clips = 0u64;
    let mut total_mate_rescued = 0u64;

    for (s_i, sample) in samples.iter().enumerate() {
        let s_idx = u16::try_from(s_i).unwrap_or(u16::MAX);
        if let Some(ref mut ac) = anchor_counters {
            ac.reset();
        }
        let mut sample_clips: GeneClipMap = FxHashMap::default();
        if let Some(ref r2) = sample.r2 {
            let (nm, nc, nr, _) = scan_paired_fastq_files(
                idx,
                &sample.r1,
                r2,
                cfg.strand_mode,
                cfg,
                &mut sample_clips,
                anchor_counters.as_ref(),
            )?;
            total_mates += nm;
            total_clips += nc;
            total_mate_rescued += nr;
        } else {
            let (n1, c1, _) = scan_fastq_file(
                idx,
                &sample.r1,
                cfg.strand_mode,
                cfg,
                &mut sample_clips,
                anchor_counters.as_ref(),
            )?;
            total_mates += n1;
            total_clips += c1;
        }

        // Merge sample clips into global map (preserving deterministic sample_idx ordering)
        for (gid, cmap) in sample_clips {
            let mut touched_anchors: FxHashSet<(u16, bool)> = FxHashSet::default();
            let mut need_all_anno = false;
            let g_dst = global_clips.entry(gid).or_default();
            for (k, v) in cmap {
                if cfg.min_frac > 0.0 {
                    match k.kind {
                        ClipKind::BoundaryDonor | ClipKind::BoundaryAcceptor => {
                            touched_anchors.insert((k.node_id, k.kind.is_donor()));
                            // Microexon-eligible clips can pair with a partner exon anchor on the far side,
                            // so populate all annotated splice anchors of `gid` once in O(|nodes|).
                            if (k.seq_len as usize) >= MICROEXON_MIN_LEN + MICROEXON_MIN_EXON_SUF {
                                need_all_anno = true;
                            }
                        }
                        ClipKind::MidExonDonor | ClipKind::MidExonAcceptor => {
                            need_all_anno = true;
                        }
                    }
                }
                let sup = g_dst.entry(k).or_default();
                sup.total = sup.total.saturating_add(v);
                if track_sample {
                    if let Some(last) = sup.per_sample.last_mut() {
                        if last.0 == s_idx {
                            last.1 = last.1.saturating_add(v);
                        } else {
                            sup.per_sample.push((s_idx, v));
                        }
                    } else {
                        sup.per_sample.push((s_idx, v));
                    }
                }
            }
            if cfg.min_frac > 0.0 && need_all_anno {
                let nodes = idx.gene_nodes(gid);
                for (ni, n) in nodes.iter().enumerate() {
                    if n.right_edge().is_donor() {
                        touched_anchors.insert((ni as u16, true));
                    }
                    if n.left_edge().is_acceptor() {
                        touched_anchors.insert((ni as u16, false));
                    }
                }
            }
            if let Some(ref ac) = anchor_counters {
                for (nid, is_don) in touched_anchors {
                    let anno_cnt = ac.get(idx, gid, nid, is_don);
                    if anno_cnt > 0 {
                        let entry = anchor_anno_map.entry((gid, nid, is_don)).or_default();
                        if let Some(last) = entry.last_mut() {
                            if last.0 == s_idx {
                                last.1 = last.1.saturating_add(anno_cnt);
                            } else {
                                entry.push((s_idx, anno_cnt));
                            }
                        } else {
                            entry.push((s_idx, anno_cnt));
                        }
                    }
                }
            }
        }
    }
    let pass1_secs = t1.elapsed().as_secs_f64();
    // Free per-node anchor scratch buffer before Pass 2 streams genome FASTA
    drop(anchor_counters);

    // Filter candidate genes with at least `min_reads` total clips and group by chromosome
    let mut by_chrom: FxHashMap<String, Vec<u32>> = FxHashMap::default();
    let mut cand_genes = 0usize;
    for (&gid, cmap) in &global_clips {
        let sum: u32 = cmap.values().map(|s| s.total).fold(0u32, u32::saturating_add);
        if sum < cfg.min_reads {
            continue;
        }
        cand_genes += 1;
        let gene = &idx.genes()[gid as usize];
        let chrom = idx.get_str(idx.chroms()[gene.chrom_id as usize].name);
        by_chrom.entry(chrom.to_owned()).or_default().push(gid);
    }
    for list in by_chrom.values_mut() {
        list.sort_unstable();
    }

    // Pass 2: Single-pass chromosome-by-chromosome FASTA stream (parallel across genes per chrom)
    let t2 = Instant::now();
    let mut discovered: Vec<DiscoveredJunction> = Vec::new();
    let mut matched_chroms = 0usize;
    if !by_chrom.is_empty() {
        let mut fa = open_fasta_reader(fasta_path)?;
        let mut seen_chroms: FxHashSet<String> = FxHashSet::default();
        while let Some(rec_res) = fa.next() {
            let rec = rec_res.map_err(|e| LangurError::Fasta(format!("FASTA parse error: {e}")))?;
            let chrom_name = std::str::from_utf8(rec.id())
                .unwrap_or("")
                .split_whitespace()
                .next()
                .unwrap_or("");
            if !seen_chroms.insert(chrom_name.to_owned()) {
                continue;
            }
            let Some(gids) = by_chrom.get(chrom_name) else {
                continue;
            };
            matched_chroms += 1;
            let seq = rec.seq();
            let per_gene: Vec<Vec<DiscoveredJunction>> = gids
                .par_iter()
                .map(|&gid| {
                    let cmap = &global_clips[&gid];
                    let hits =
                        discover_gene_junctions(idx, gid, &seq, cmap, &anchor_anno_map, cfg);
                    if hits.is_empty() {
                        return Vec::new();
                    }
                    let gene = &idx.genes()[gid as usize];
                    let gstr = idx.get_str(gene.gene_id).to_owned();
                    let is_pos = gene.is_pos_strand();
                    hits.into_iter()
                        .map(|(s, e, motif, reads)| DiscoveredJunction {
                            chrom_id: gene.chrom_id,
                            chrom: chrom_name.to_owned(),
                            intron_start: s,
                            intron_end: e,
                            is_pos_strand: is_pos,
                            reads,
                            gene_id: gstr.clone(),
                            motif,
                        })
                        .collect()
                })
                .collect();
            for v in per_gene {
                discovered.extend(v);
            }
        }
        if matched_chroms == 0 {
            eprintln!(
                "langur discover: WARNING — none of the {} candidate chromosomes in the index matched any contig in '{}' (check chr-prefix naming, e.g. 'chr1' vs '1').",
                by_chrom.len(),
                fasta_path.display()
            );
        }
    }
    let pass2_secs = t2.elapsed().as_secs_f64();

    // Deterministic canonical ordering + deduplication across overlapping genes on same strand
    discovered.sort_by(|a, b| {
        (a.chrom_id, a.intron_start, a.intron_end, a.is_pos_strand)
            .cmp(&(b.chrom_id, b.intron_start, b.intron_end, b.is_pos_strand))
            .then_with(|| b.reads.cmp(&a.reads))
            .then_with(|| a.gene_id.cmp(&b.gene_id))
    });
    let mut deduped: Vec<DiscoveredJunction> = Vec::with_capacity(discovered.len());
    for j in discovered {
        if let Some(prev) = deduped.last_mut() {
            if prev.chrom_id == j.chrom_id
                && prev.intron_start == j.intron_start
                && prev.intron_end == j.intron_end
                && prev.is_pos_strand == j.is_pos_strand
            {
                prev.reads = prev.reads.saturating_add(j.reads);
                continue;
            }
        }
        deduped.push(j);
    }

    let mut gt_ag = 0usize;
    let mut gc_ag = 0usize;
    let mut at_ac = 0usize;
    for j in &deduped {
        match j.motif {
            "GT-AG" => gt_ag += 1,
            "GC-AG" => gc_ag += 1,
            "AT-AC" => at_ac += 1,
            _ => {}
        }
    }

    let summary = DiscoverSummary {
        total_mates_scanned: total_mates,
        boundary_clips_collected: total_clips,
        mate_rescued_clips: total_mate_rescued,
        candidate_genes: cand_genes,
        novel_junctions: deduped.len(),
        gt_ag_junctions: gt_ag,
        gc_ag_junctions: gc_ag,
        at_ac_junctions: at_ac,
        pass1_secs,
        pass2_secs,
    };
    Ok((deduped, summary))
}

/// Write discovered novel splice junctions to a 1-based closed intron `.sj.tsv` file
/// directly consumable by `langur index --sj`.
pub fn write_discovered_sj_tsv(path: &Path, junctions: &[DiscoveredJunction]) -> Result<()> {
    let f = File::create(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut bw = BufWriter::with_capacity(256 * 1024, f);
    bw.write_all(b"chrom\tstart\tend\tstrand\treads\tgene\tmotif\n")?;
    for j in junctions {
        let st = if j.is_pos_strand { '+' } else { '-' };
        writeln!(
            bw,
            "{}\t{}\t{}\t{st}\t{}\t{}\t{}",
            j.chrom, j.intron_start, j.intron_end, j.reads, j.gene_id, j.motif
        )?;
    }
    bw.flush()?;
    Ok(())
}

/// Parse a batch manifest CSV/TSV for `langur discover --batch`.
/// Accepts either `langur quant --batch` format (`sample_id,r1[,r2],out_prefix` or headered
/// with `r1`/`r2`) OR simple 1–2 column `r1[,r2]` lines.
pub fn parse_discover_manifest(path: &Path) -> Result<Vec<DiscoverSample>> {
    let f = File::open(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let base_dir = path.parent().unwrap_or_else(|| Path::new("."));
    let br = BufReader::new(f);
    let mut samples = Vec::new();
    let mut r1_col: Option<usize> = None;
    let mut r2_col: Option<usize> = None;
    let mut first_nonempty = true;

    let resolve = |s: &str| -> PathBuf {
        let p = PathBuf::from(s);
        if p.is_absolute() {
            p
        } else {
            base_dir.join(p)
        }
    };

    for (line_idx, line_res) in br.lines().enumerate() {
        let line = line_res?;
        let trimmed = if line_idx == 0 {
            line.trim_start_matches('\u{FEFF}').trim()
        } else {
            line.trim()
        };
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let delim = if trimmed.contains('\t') { '\t' } else { ',' };
        let cols: Vec<&str> = trimmed.split(delim).map(str::trim).collect();

        if first_nonempty {
            first_nonempty = false;
            let lower: Vec<String> = cols.iter().map(|c| c.to_ascii_lowercase()).collect();
            if let Some(i1) = lower
                .iter()
                .position(|c| matches!(c.as_str(), "r1" | "fastq1" | "fq1" | "reads1" | "file"))
            {
                r1_col = Some(i1);
                r2_col = lower
                    .iter()
                    .position(|c| matches!(c.as_str(), "r2" | "fastq2" | "fq2" | "reads2"));
                continue;
            }
        }

        let (r1_str, r2_str) = if let Some(i1) = r1_col {
            let s1 = cols.get(i1).copied().unwrap_or("");
            let s2 = r2_col.and_then(|i2| cols.get(i2).copied()).unwrap_or("");
            (s1, s2)
        } else {
            match cols.len() {
                1 => (cols[0], ""),
                2 => (cols[0], cols[1]),
                // 3-col quant manifest: sample,r1,out  OR  sample,r1,r2
                3 => {
                    let p2 = resolve(cols[2]);
                    let c2_low = cols[2].to_ascii_lowercase();
                    let looks_like_fq = (p2.exists() && !p2.is_dir())
                        || c2_low.ends_with(".fq")
                        || c2_low.ends_with(".fastq")
                        || c2_low.ends_with(".fq.gz")
                        || c2_low.ends_with(".fastq.gz")
                        || c2_low.ends_with(".fa")
                        || c2_low.ends_with(".fasta");
                    if looks_like_fq {
                        (cols[1], cols[2])
                    } else {
                        (cols[1], "")
                    }
                }
                // 4-col quant manifest: sample,r1,r2,out
                _ => (cols[1], cols[2]),
            }
        };

        if r1_str.is_empty() {
            return Err(LangurError::InvalidParam(format!(
                "discover manifest {} line {}: missing R1 path",
                path.display(),
                line_idx + 1
            )));
        }
        let r1 = resolve(r1_str);
        let r2 = if r2_str.is_empty() || r2_str == "-" || r2_str.eq_ignore_ascii_case("NA") {
            None
        } else {
            Some(resolve(r2_str))
        };
        samples.push(DiscoverSample { r1, r2 });
    }

    if samples.is_empty() {
        return Err(LangurError::InvalidParam(format!(
            "discover manifest {} contains no FASTQ entries",
            path.display()
        )));
    }
    Ok(samples)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::annotation::{SjFormat, SjSupplementOptions};
    use crate::index::{build_index_from_files, DecoyMode, IndexBuildConfig};
    use crate::io::pipeline::{quantify_sample, QuantConfig};
    use flate2::read::MultiGzDecoder;

    fn make_deterministic_genome(len: usize, seed: u64) -> Vec<u8> {
        const BASES: [u8; 4] = *b"ACGT";
        let mut s = seed;
        let mut out = Vec::with_capacity(len);
        for _ in 0..len {
            s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            out.push(BASES[((s >> 33) & 3) as usize]);
        }
        out
    }

    fn revcomp_bytes(seq: &[u8]) -> Vec<u8> {
        let mut out = Vec::with_capacity(seq.len());
        append_revcomp_normalized(seq, &mut out);
        out
    }

    #[test]
    fn test_discover_plus_and_minus_cryptic_exons_end_to_end_zero_bam() {
        let dir = tempfile::tempdir().unwrap();

        // Build a 4,000 bp chromosome with TWO genes (one + strand, one - strand),
        // each harboring an UNANNOTATED 100 bp cryptic exon flanked by canonical GT...AG introns!
        let mut genome = make_deterministic_genome(4000, 0xCAFE_BABE_1337);

        // Gene 1 (+ strand): Exon1 [101..=300], UNANNOTATED Cryptic [651..=750], Exon2 [1201..=1400]
        // Intron 1 [301..=650]: GT at 301..302 (0-based 300..302), AG at 649..650 (0-based 648..650)
        // Intron 2 [751..=1200]: GT at 751..752 (0-based 750..752), AG at 1199..1200 (0-based 1198..1200)
        genome[300..302].copy_from_slice(b"GT");
        genome[648..650].copy_from_slice(b"AG");
        genome[750..752].copy_from_slice(b"GT");
        genome[1198..1200].copy_from_slice(b"AG");

        // Gene 2 (- strand): Exon1 (5') [3201..=3400], UNANNOTATED Cryptic [2651..=2750], Exon2 (3') [2101..=2300]
        // On + genome strand, - strand GT...AG is CT...AC!
        // Intron A [2751..=3200]: CT at 2751..2752 (0-based 2750..2752), AC at 3199..3200 (0-based 3198..3200)
        // Intron B [2301..=2650]: CT at 2301..2302 (0-based 2300..2302), AC at 2649..2650 (0-based 2648..2650)
        genome[2750..2752].copy_from_slice(b"CT");
        genome[3198..3200].copy_from_slice(b"AC");
        genome[2300..2302].copy_from_slice(b"CT");
        genome[2648..2650].copy_from_slice(b"AC");

        let fa_path = dir.path().join("genome.fa");
        std::fs::write(&fa_path, format!(">chr1\n{}\n", std::str::from_utf8(&genome).unwrap())).unwrap();

        let gtf_path = dir.path().join("anno.gtf");
        std::fs::write(
            &gtf_path,
            concat!(
                "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_POS\"; transcript_id \"T_POS\";\n",
                "chr1\tt\texon\t1201\t1400\t.\t+\t.\tgene_id \"G_POS\"; transcript_id \"T_POS\";\n",
                "chr1\tt\texon\t2101\t2300\t.\t-\t.\tgene_id \"G_NEG\"; transcript_id \"T_NEG\";\n",
                "chr1\tt\texon\t3201\t3400\t.\t-\t.\tgene_id \"G_NEG\"; transcript_id \"T_NEG\";\n",
            ),
        )
        .unwrap();

        // Step 1: Build annotation-only base index (knows NOTHING about cryptic exons!)
        let base_idx_path = dir.path().join("base.lidx");
        let base_cfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa_path, &gtf_path, &base_idx_path, &base_cfg).unwrap();
        let base_idx = MmapIndex::open(&base_idx_path).unwrap();

        // Simulate 100 bp reads: 50% cryptic inclusion + 50% canonical skipping on BOTH + and - genes,
        // including 1 SNP inside the cryptic clip on half of the reads to verify two-seed SNP tolerance!
        let q100 = "I".repeat(100);
        let mut fq_txt = String::new();
        let mut rid = 0usize;

        // + strand transcripts
        let pos_inc: Vec<u8> = [&genome[100..300], &genome[650..750], &genome[1200..1400]].concat();
        let pos_exc: Vec<u8> = [&genome[100..300], &genome[1200..1400]].concat();
        // - strand transcripts (5'->3' sense RNA)
        let neg_inc: Vec<u8> = [
            revcomp_bytes(&genome[3200..3400]),
            revcomp_bytes(&genome[2650..2750]),
            revcomp_bytes(&genome[2100..2300]),
        ]
        .concat();
        let neg_exc: Vec<u8> = [
            revcomp_bytes(&genome[3200..3400]),
            revcomp_bytes(&genome[2100..2300]),
        ]
        .concat();

        for (tag, inc, exc) in [("pos", &pos_inc, &pos_exc), ("neg", &neg_inc, &neg_exc)] {
            for i in 0..20usize {
                let ov = 28 + i * 2; // 28..66 bp on flanking exon, 72..34 bp across junction
                let mut r_l = inc[200 - ov..200 - ov + 100].to_vec();
                if i % 2 == 0 {
                    // Introduce 1 SNP inside the cryptic exon clip (5 bp after junction)
                    let p = ov + 5;
                    r_l[p] = if r_l[p] == b'A' { b'G' } else { b'A' };
                }
                let r_r = &inc[300 - ov..300 - ov + 100];
                let r_e = &exc[200 - ov..200 - ov + 100];
                fq_txt.push_str(&format!(
                    "@{tag}_il_{rid}\n{}\n+\n{q100}\n",
                    std::str::from_utf8(&r_l).unwrap()
                ));
                rid += 1;
                fq_txt.push_str(&format!(
                    "@{tag}_ir_{rid}\n{}\n+\n{q100}\n",
                    std::str::from_utf8(r_r).unwrap()
                ));
                rid += 1;
                fq_txt.push_str(&format!(
                    "@{tag}_ex_{rid}\n{}\n+\n{q100}\n",
                    std::str::from_utf8(r_e).unwrap()
                ));
                rid += 1;
            }
        }
        let fq_path = dir.path().join("reads.fq");
        std::fs::write(&fq_path, &fq_txt).unwrap();

        // Step 2: Run ZERO-STAR `langur discover`!
        let dcfg = DiscoverConfig {
            min_reads: 5,
            strand_mode: StrandMode::Auto,
            ..Default::default()
        };
        let (jncs, summary) = discover_novel_junctions(
            &base_idx,
            &fa_path,
            &[DiscoverSample {
                r1: fq_path.clone(),
                r2: None,
            }],
            &dcfg,
        )
        .unwrap();

        assert_eq!(summary.novel_junctions, 4, "expected 4 cryptic junctions, got: {jncs:?}");
        let coords: Vec<(u32, u32, bool)> = jncs
            .iter()
            .map(|j| (j.intron_start, j.intron_end, j.is_pos_strand))
            .collect();
        assert!(coords.contains(&(301, 650, true)), "missing + intron1: {coords:?}");
        assert!(coords.contains(&(751, 1200, true)), "missing + intron2: {coords:?}");
        assert!(coords.contains(&(2301, 2650, false)), "missing - intronB: {coords:?}");
        assert!(coords.contains(&(2751, 3200, false)), "missing - intronA: {coords:?}");

        // Step 3: Write .sj.tsv -> rebuild augmented index with --sj -> quantify!
        let sj_path = dir.path().join("discovered.sj.tsv");
        write_discovered_sj_tsv(&sj_path, &jncs).unwrap();

        let aug_idx_path = dir.path().join("aug.lidx");
        let aug_cfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            sj_paths: vec![sj_path],
            sj_opts: SjSupplementOptions {
                min_reads: 5,
                allow_both_novel: false,
                format: SjFormat::Auto,
                ..Default::default()
            },
            ..Default::default()
        };
        build_index_from_files(&fa_path, &gtf_path, &aug_idx_path, &aug_cfg).unwrap();
        let aug_idx = MmapIndex::open(&aug_idx_path).unwrap();

        let out_pref = dir.path().join("quant_out");
        let qcfg = QuantConfig {
            r1: fq_path,
            out_prefix: out_pref.clone(),
            ..Default::default()
        };
        quantify_sample(&aug_idx, &qcfg).unwrap();

        // Step 4: Assert BOTH + and - cryptic exons are quantified as CE events with Psi ~ 0.50!
        let mut psi_txt = String::new();
        MultiGzDecoder::new(File::open(dir.path().join("quant_out.psi.gz")).unwrap())
            .read_to_string(&mut psi_txt)
            .unwrap();
        for (gene, coord) in [("G_POS", "chr1:651-750"), ("G_NEG", "chr1:2651-2750")] {
            let row = psi_txt
                .lines()
                .find(|l| l.starts_with(gene) && l.contains(coord) && l.contains("\tCE\t"))
                .unwrap_or_else(|| panic!("missing cryptic exon {gene} {coord} in:\n{psi_txt}"));
            let cols: Vec<&str> = row.split('\t').collect();
            let psi: f64 = cols[5].parse().unwrap();
            assert!(
                (psi - 0.50).abs() < 0.15,
                "expected {gene} cryptic exon Psi ~ 0.50, got {psi} (row: {row})"
            );
        }
    }

    #[test]
    fn test_discover_depth_invariant_min_frac_and_min_sample_reads_no_cohort_dilution() {
        let dir = tempfile::tempdir().unwrap();
        let mut seq = Vec::with_capacity(4000);
        let mut s: u64 = 0x5555_AAAA_1234_9876;
        const BASES: [u8; 4] = *b"ACGT";
        for _ in 0..4000 {
            s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            seq.push(BASES[((s >> 33) & 3) as usize]);
        }
        // Gene 1 (G_CRYPT, + strand): E1 [101..300], E2 [1201..1400]; cryptic exon [651..750]
        seq[300..302].copy_from_slice(b"GT");
        seq[648..650].copy_from_slice(b"AG");
        seq[750..752].copy_from_slice(b"GT");
        seq[1198..1200].copy_from_slice(b"AG");

        // Gene 2 (G_NOISE, + strand): E1 [2101..2300], E2 [3201..3400];
        //   - low-frac noise acceptor at 2651 (intron 2301..2650)
        //   - scattered 2-reads/sample artifact acceptor at 2851 (intron 2301..2850)
        seq[2300..2302].copy_from_slice(b"GT");
        seq[2648..2650].copy_from_slice(b"AG");
        seq[2848..2850].copy_from_slice(b"AG");
        seq[3198..3200].copy_from_slice(b"AG");

        let seq_str = String::from_utf8(seq).unwrap();
        let fa_path = dir.path().join("g.fa");
        let gtf_path = dir.path().join("g.gtf");
        std::fs::write(&fa_path, format!(">chr1\n{seq_str}\n")).unwrap();
        std::fs::write(
            &gtf_path,
            "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_CRYPT\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t1201\t1400\t.\t+\t.\tgene_id \"G_CRYPT\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t2101\t2300\t.\t+\t.\tgene_id \"G_NOISE\"; transcript_id \"T2\";\n\
             chr1\tt\texon\t3201\t3400\t.\t+\t.\tgene_id \"G_NOISE\"; transcript_id \"T2\";\n",
        )
        .unwrap();

        let idx_path = dir.path().join("base.lidx");
        build_index_from_files(
            &fa_path,
            &gtf_path,
            &idx_path,
            &IndexBuildConfig {
                minimizer_k: 13,
                minimizer_w: 5,
                decoy_mode: DecoyMode::None,
                ..Default::default()
            },
        )
        .unwrap();
        let idx = MmapIndex::open(&idx_path).unwrap();

        let q100 = "I".repeat(100);
        let mk_read = |l_end: usize, r_start: usize, ov: usize| -> String {
            format!("{}{}", &seq_str[l_end - ov..l_end], &seq_str[r_start..r_start + (100 - ov)])
        };

        // 4 samples: sample 0 = KD (has G_CRYPT cryptic junction 12 reads vs 18 annotated -> frac=0.40,
        //   plus G_NOISE high-depth 400 annotated reads + 4 noise reads -> frac ~ 0.01 < 0.02);
        // samples 1..=3 = Ctrl (0 G_CRYPT novel reads, 400 annotated G_CRYPT reads each to test
        //   anti-dilution!, plus 2 scattered reads each for G_NOISE artifact -> total=8, max_sample=2).
        let mut samples = Vec::new();
        for si in 0..4usize {
            let mut fq = String::new();
            let mut rid = 0usize;
            if si == 0 {
                for k in 0..12usize {
                    let ov = 50 + (k % 10) * 2;
                    let r = mk_read(300, 650, ov);
                    fq.push_str(&format!("@cr{rid}\n{r}\n+\n{q100}\n"));
                    rid += 1;
                }
                for k in 0..18usize {
                    let ov = 40 + (k % 10) * 2;
                    let r = mk_read(300, 1200, ov);
                    fq.push_str(&format!("@ca{rid}\n{r}\n+\n{q100}\n"));
                    rid += 1;
                }
                // High-depth noise in G_NOISE: 400 annotated + 6 low-frac noise reads (6/406 = 1.48% < 2%, reads >= 5)
                for k in 0..400usize {
                    let ov = 40 + (k % 20);
                    let r = mk_read(2300, 3200, ov);
                    fq.push_str(&format!("@na{rid}\n{r}\n+\n{q100}\n"));
                    rid += 1;
                }
                for k in 0..6usize {
                    let ov = 50 + k * 2;
                    let r = mk_read(2300, 2650, ov);
                    fq.push_str(&format!("@nl{rid}\n{r}\n+\n{q100}\n"));
                    rid += 1;
                }
            } else {
                // High-expression Ctrl samples for G_CRYPT (0 novel, 400 annotated)
                for k in 0..400usize {
                    let ov = 40 + (k % 20);
                    let r = mk_read(300, 1200, ov);
                    fq.push_str(&format!("@ca{rid}\n{r}\n+\n{q100}\n"));
                    rid += 1;
                }
                // In sample 1, add 1 stray read of the same G_NOISE junction (2301..2650) with 0 annotated reads
                // (frac = 100% >= 2%, reads = 1 < 5): joint per-sample filtering MUST STILL REJECT it!
                if si == 1 {
                    let r = mk_read(2300, 2650, 54);
                    fq.push_str(&format!("@ns{rid}\n{r}\n+\n{q100}\n"));
                    rid += 1;
                }
            }
            // Scattered 2-reads/sample artifact across all 4 samples (total = 8, max_sample = 2)
            for k in 0..2usize {
                let ov = 52 + k * 2;
                let r = mk_read(2300, 2850, ov);
                fq.push_str(&format!("@sc{rid}\n{r}\n+\n{q100}\n"));
                rid += 1;
            }
            let p = dir.path().join(format!("s{si}.fq"));
            std::fs::write(&p, fq).unwrap();
            samples.push(DiscoverSample { r1: p, r2: None });
        }

        // 1. Default (min_frac = 0.0, min_sample_reads = 0): emits all 3 novel junctions
        let base_cfg = DiscoverConfig {
            min_reads: 3,
            strand_mode: StrandMode::ForwardFR,
            ..Default::default()
        };
        let (j_all, _) = discover_novel_junctions(&idx, &fa_path, &samples, &base_cfg).unwrap();
        assert_eq!(j_all.len(), 3, "expected all 3 junctions without frac/sample filters: {j_all:?}");

        // 2. Depth-invariant --min-frac 0.02 --min-sample-reads 5:
        //    - G_CRYPT (301..650): RETAINED despite 1200 Ctrl annotated reads (max_sample_frac = 0.40, max_sample_reads = 12)!
        //    - G_NOISE low-frac (2301..2650): FILTERED (frac ~ 0.01 < 0.02 and sample_reads = 4 < 5)!
        //    - G_NOISE scattered (2301..2850): FILTERED (max_sample_reads = 2 < 5)!
        let filt_cfg = DiscoverConfig {
            min_reads: 3,
            min_frac: 0.02,
            min_sample_reads: 5,
            strand_mode: StrandMode::ForwardFR,
            ..Default::default()
        };
        let (j_filt, _) = discover_novel_junctions(&idx, &fa_path, &samples, &filt_cfg).unwrap();
        assert_eq!(j_filt.len(), 1, "expected only true cryptic junction to survive: {j_filt:?}");
        assert_eq!((j_filt[0].intron_start, j_filt[0].intron_end), (301, 650));

        // 3. Invalid --min-frac rejected cleanly
        for bad in [-0.01, 1.0, 1.5, f64::NAN] {
            let bad_cfg = DiscoverConfig {
                min_frac: bad,
                ..Default::default()
            };
            assert!(bad_cfg.validate().is_err());
        }
    }

    #[test]
    fn test_discover_v2_alu_48bp_atac_mid_exon_microexon_flank_and_mate_rescue() {
        let dir = tempfile::tempdir().unwrap();
        let mut g = make_deterministic_genome(12_000, 0xD15C_0002_2026);

        // ------------------------------------------------------------------
        // Gene 1 (G_ALU_ATAC, +): E1 [101..=300], E2 [1801..=2000]
        //   (a) Alu-like duplicate repeat: identical 28 bp prefix at 651..=678 and 1051..=1078
        //       both preceded by AG, differing from base 29 onward -> old 24 bp clip ties,
        //       new 48 bp clip resolves unique cryptic acceptor at 651 (intron 301..=650)!
        //   (b) Minor-spliceosome AT-AC cryptic intron: E2 donor at 2000 (AT at 2001..2002)
        //       to E3 [3201..=3400] (AC at 3199..3200), with unannotated AT-AC acceptor at 2501
        //       (AC at 2499..2500 -> intron 2001..=2500, motif "AT-AC")!
        // ------------------------------------------------------------------
        g[300..302].copy_from_slice(b"GT");
        g[648..650].copy_from_slice(b"AG");
        g[1048..1050].copy_from_slice(b"AG");
        let shared_28 = g[650..678].to_vec();
        g[1050..1078].copy_from_slice(&shared_28);
        // Ensure bases 28..48 differ clearly between copy 1 (678..698) and copy 2 (1078..1098)
        g[1078] = if g[678] == b'A' { b'T' } else { b'A' };
        g[1082] = if g[682] == b'C' { b'G' } else { b'C' };
        g[1090] = if g[690] == b'G' { b'C' } else { b'G' };
        g[1798..1800].copy_from_slice(b"AG");
        // E2 -> E3 is AT-AC, with cryptic AT-AC acceptor at 2501
        g[2000..2002].copy_from_slice(b"AT");
        g[2498..2500].copy_from_slice(b"AC");
        g[3198..3200].copy_from_slice(b"AC");

        // ------------------------------------------------------------------
        // Gene 2 (G_MID_ME, +): E1 [4101..=4300], E2 [5101..=5300]
        //   (c) Mid-exon cryptic 5' donor inside E1 at 4240 (GT at 4241..4242) splicing to
        //       annotated E2 acceptor at 5101 (intron 4241..=5100)
        //   (d) Mid-exon cryptic 3' acceptor inside E2 at 5161 (AG at 5159..5160) receiving
        //       annotated E1 donor at 4300 (intron 4301..=5160)
        //   (e) Short 12 bp unannotated cryptic microexon [4651..=4662] flanked by AG/GT
        //       -> 2-step jump emits BOTH (4301..=4650) and (4663..=5100)!
        //   (f) Cryptic alternative last exon downstream of annotated gene_end (5300) at
        //       [5801..=5950] (E2 donor at 5300 GT -> 5801 AG -> intron 5301..=5800)
        // ------------------------------------------------------------------
        g[4240..4242].copy_from_slice(b"GT");
        g[4300..4302].copy_from_slice(b"GT");
        g[4648..4650].copy_from_slice(b"AG");
        g[4662..4664].copy_from_slice(b"GT");
        g[5098..5100].copy_from_slice(b"AG");
        g[5158..5160].copy_from_slice(b"AG");
        g[5300..5302].copy_from_slice(b"GT");
        g[5798..5800].copy_from_slice(b"AG");
        // Make E2 also have a downstream E3 in G_MID_ME? No — we want E2 to be terminal so
        // E2's right edge needs to be donor? Wait: if E2 is terminal in GTF, right_edge is End,
        // not Donor! So put E3 at [6501..=6600] and test cryptic exon UPSTREAM of E1 (at [3601..=3700]
        // splicing into E1's annotated acceptor — wait E1 is Start!). To test flank_pad cleanly:
        // make a 2-exon gene where E1 [7501..=7700] has an annotated acceptor? No, E1's right edge
        // IS a donor, and an alternative transcript starts earlier, OR even simpler: a 2-exon gene
        // G_FLANK where E1 [7501..=7700] -> E2 [8101..=8300], and a cryptic downstream exon sits
        // at [8801..=8950] spliced from E1's annotated donor (7700) past gene_end (8300)!
        g[7700..7702].copy_from_slice(b"GT");
        g[8098..8100].copy_from_slice(b"AG");
        g[8798..8800].copy_from_slice(b"AG");

        // ------------------------------------------------------------------
        // Paralog pair (G_PARA1, G_PARA2, +): identical 200 bp E1, distinct E2.
        //   G_PARA1: E1 [9101..=9300], E2 [9801..=10000], cryptic exon [9501..=9600]
        //   G_PARA2: E1 [10301..=10500] (exact copy of G_PARA1 E1!), E2 [11001..=11200]
        //   R1 crosses G_PARA1 E1 -> cryptic [9501..=9600] (ambiguous on E1 alone!),
        //   R2 sits uniquely inside G_PARA1 E2 [9801..=10000] (revcomp for FR pair)!
        // ------------------------------------------------------------------
        let para_e1 = g[9100..9300].to_vec();
        g[10300..10500].copy_from_slice(&para_e1);
        g[9300..9302].copy_from_slice(b"GT");
        g[9498..9500].copy_from_slice(b"AG");
        g[9798..9800].copy_from_slice(b"AG");
        g[10500..10502].copy_from_slice(b"GT");
        g[10998..11000].copy_from_slice(b"AG");

        let g_str = String::from_utf8(g.clone()).unwrap();
        let fa_path = dir.path().join("g.fa");
        let gtf_path = dir.path().join("g.gtf");
        std::fs::write(&fa_path, format!(">chr1\n{g_str}\n")).unwrap();
        std::fs::write(
            &gtf_path,
            concat!(
                "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_ALU_ATAC\"; transcript_id \"T1\";\n",
                "chr1\tt\texon\t1801\t2000\t.\t+\t.\tgene_id \"G_ALU_ATAC\"; transcript_id \"T1\";\n",
                "chr1\tt\texon\t3201\t3400\t.\t+\t.\tgene_id \"G_ALU_ATAC\"; transcript_id \"T1\";\n",
                "chr1\tt\texon\t4101\t4300\t.\t+\t.\tgene_id \"G_MID_ME\"; transcript_id \"T2\";\n",
                "chr1\tt\texon\t5101\t5300\t.\t+\t.\tgene_id \"G_MID_ME\"; transcript_id \"T2\";\n",
                "chr1\tt\texon\t7501\t7700\t.\t+\t.\tgene_id \"G_FLANK\"; transcript_id \"T3\";\n",
                "chr1\tt\texon\t8101\t8300\t.\t+\t.\tgene_id \"G_FLANK\"; transcript_id \"T3\";\n",
                "chr1\tt\texon\t9101\t9300\t.\t+\t.\tgene_id \"G_PARA1\"; transcript_id \"T4\";\n",
                "chr1\tt\texon\t9801\t10000\t.\t+\t.\tgene_id \"G_PARA1\"; transcript_id \"T4\";\n",
                "chr1\tt\texon\t10301\t10500\t.\t+\t.\tgene_id \"G_PARA2\"; transcript_id \"T5\";\n",
                "chr1\tt\texon\t11001\t11200\t.\t+\t.\tgene_id \"G_PARA2\"; transcript_id \"T5\";\n",
            ),
        )
        .unwrap();

        let idx_path = dir.path().join("base.lidx");
        build_index_from_files(
            &fa_path,
            &gtf_path,
            &idx_path,
            &IndexBuildConfig {
                minimizer_k: 13,
                minimizer_w: 5,
                decoy_mode: DecoyMode::None,
                ..Default::default()
            },
        )
        .unwrap();
        let idx = MmapIndex::open(&idx_path).unwrap();

        let q100 = "I".repeat(100);
        let mut r1_fq = String::new();
        let mut r2_fq = String::new();
        let mut rid = 0usize;
        let mut push_pair = |seq1: &str, seq2_sense: &str| {
            assert_eq!(seq1.len(), 100);
            assert_eq!(seq2_sense.len(), 100);
            let r2_rc = String::from_utf8(revcomp_bytes(seq2_sense.as_bytes())).unwrap();
            r1_fq.push_str(&format!("@p{rid}\n{seq1}\n+\n{q100}\n"));
            r2_fq.push_str(&format!("@p{rid}\n{r2_rc}\n+\n{q100}\n"));
            rid += 1;
        };

        for k in 0..8usize {
            let ov = 48 + k; // 48..55 bp anchor, 52..45 bp clip (uses full 48 bp clip!)
            // (a) Alu 48 bp unique match (301..=650)
            let s_alu = format!("{}{}", &g_str[300 - ov..300], &g_str[650..650 + (100 - ov)]);
            push_pair(&s_alu, &g_str[1820..1920]);
            // (b) AT-AC minor spliceosome intron (2001..=2500)
            let s_atac = format!("{}{}", &g_str[2000 - ov..2000], &g_str[2500..2500 + (100 - ov)]);
            push_pair(&s_atac, &g_str[3220..3320]);
            // (c) Mid-exon cryptic 5' donor (4241..=5100)
            let s_md = format!("{}{}", &g_str[4240 - ov..4240], &g_str[5100..5100 + (100 - ov)]);
            push_pair(&s_md, &g_str[5150..5250]);
            // (d) Mid-exon cryptic 3' acceptor (4301..=5160)
            let s_ma = format!("{}{}", &g_str[4300 - (100 - ov)..4300], &g_str[5160..5160 + ov]);
            push_pair(&s_ma, &g_str[5180..5280]);
            // (e) Short 12 bp cryptic microexon 2-step jump (4301..=4650 and 4663..=5100)
            let s_me = format!(
                "{}{}{}",
                &g_str[4300 - ov..4300],
                &g_str[4650..4662],
                &g_str[5100..5100 + (100 - ov - 12)]
            );
            push_pair(&s_me, &g_str[5150..5250]);
            // (f) Flank-padded downstream exon past gene_end (7701..=8800)
            let s_fl = format!("{}{}", &g_str[7700 - ov..7700], &g_str[8800..8800 + (100 - ov)]);
            push_pair(&s_fl, &g_str[8150..8250]);
            // (g) Paralog mate-rescued cryptic exon on G_PARA1 (9301..=9500)
            let s_pa = format!("{}{}", &g_str[9300 - ov..9300], &g_str[9500..9500 + (100 - ov)]);
            push_pair(&s_pa, &g_str[9850..9950]);
        }

        let r1_p = dir.path().join("r1.fq");
        let r2_p = dir.path().join("r2.fq");
        std::fs::write(&r1_p, &r1_fq).unwrap();
        std::fs::write(&r2_p, &r2_fq).unwrap();

        // Run paired-end discover with flank_pad = 2000
        let cfg_pe = DiscoverConfig {
            min_reads: 4,
            flank_pad: 2000,
            strand_mode: StrandMode::ForwardFR,
            ..Default::default()
        };
        let (j_pe, sum_pe) = discover_novel_junctions(
            &idx,
            &fa_path,
            &[DiscoverSample {
                r1: r1_p.clone(),
                r2: Some(r2_p.clone()),
            }],
            &cfg_pe,
        )
        .unwrap();

        let coords_pe: Vec<(u32, u32, &str)> = j_pe
            .iter()
            .map(|j| (j.intron_start, j.intron_end, j.motif))
            .collect();
        assert!(coords_pe.contains(&(301, 650, "GT-AG")), "missing 48bp Alu cryptic: {coords_pe:?}");
        assert!(coords_pe.contains(&(2001, 2500, "AT-AC")), "missing AT-AC minor intron: {coords_pe:?}");
        assert!(coords_pe.contains(&(4241, 5100, "GT-AG")), "missing mid-exon cryptic donor: {coords_pe:?}");
        assert!(coords_pe.contains(&(4301, 5160, "GT-AG")), "missing mid-exon cryptic acceptor: {coords_pe:?}");
        assert!(coords_pe.contains(&(4301, 4650, "GT-AG")), "missing microexon left intron: {coords_pe:?}");
        assert!(coords_pe.contains(&(4663, 5100, "GT-AG")), "missing microexon right intron: {coords_pe:?}");
        assert!(coords_pe.contains(&(7701, 8800, "GT-AG")), "missing flank-padded downstream intron: {coords_pe:?}");
        assert!(coords_pe.contains(&(9301, 9500, "GT-AG")), "missing paralog mate-rescued intron: {coords_pe:?}");
        assert!(sum_pe.mate_rescued_clips >= 8, "expected >= 8 mate-rescued clips, got {}", sum_pe.mate_rescued_clips);
        assert_eq!(sum_pe.at_ac_junctions, 1);

        // Verify negative controls:
        // 1) Single-end (no R2) cannot disambiguate the paralog E1 tie (9301..=9500 absent)
        // 2) flank_pad = 0 omits the downstream-of-gene_end exon (7701..=8800 absent)
        let cfg_se_no_flank = DiscoverConfig {
            min_reads: 4,
            flank_pad: 0,
            strand_mode: StrandMode::ForwardFR,
            ..Default::default()
        };
        let (j_se, sum_se) = discover_novel_junctions(
            &idx,
            &fa_path,
            &[DiscoverSample { r1: r1_p, r2: None }],
            &cfg_se_no_flank,
        )
        .unwrap();
        let coords_se: Vec<(u32, u32)> = j_se.iter().map(|j| (j.intron_start, j.intron_end)).collect();
        assert_eq!(sum_se.mate_rescued_clips, 0);
        assert!(!coords_se.contains(&(9301, 9500)), "paralog should require paired mate rescue");
        assert!(!coords_se.contains(&(7701, 8800)), "flank_pad=0 should omit past-gene_end exon");
    }

    #[test]
    fn test_discover_audit_regressions_flank_sj_roundtrip_min_frac_microexon_and_split_support() {
        use crate::annotation::SjSupplementOptions;
        use crate::io::{quantify_sample, QuantConfig};
        use crate::seq::revcomp;

        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("g.fa");
        let gtf_path = dir.path().join("g.gtf");
        let base_idx_p = dir.path().join("base.lidx");

        // 12 kb chromosome
        let mut seq = vec![b'C'; 12_000];
        let bases = *b"ACGT";
        let mut x = 0x7777_1234_ABCD_5678_u64;
        for b in &mut seq {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            *b = bases[((x >> 32) & 3) as usize];
        }

        // Gene 1 (+): G_FLANK_POS annotated 1001..2000 (E1=1001..1300, E2=1701..2000)
        //   Flanking downstream cryptic exon at 2501..2700 (intron 2001..2500 -> GT..AG)
        //   AND flanking upstream cryptic exon at 401..550 (intron 551..1000 -> GT..AG)
        //   Wait: E1 donor=1300, E2 acc=1701; use known E1 donor 1300 -> flanking 2501 (intron 1301..2500)
        //   and flanking upstream 401..550 -> known E2 acc 1701 (intron 551..1700)
        seq[1300..1302].copy_from_slice(b"GT");
        seq[2498..2500].copy_from_slice(b"AG");
        seq[550..552].copy_from_slice(b"GT");
        seq[1698..1700].copy_from_slice(b"AG");

        // Gene 2 (-): G_FLANK_NEG annotated 4001..5000 (E1=4701..5000, E2=4001..4300)
        //   - Flanking downstream (3' of gene, genomic < min_s): exon 3401..3600 -> intron 3601..4700
        //     (-strand GT..AG => genomic CT at 3601..3602, AC at 4699..4700)
        //   - Flanking upstream (5' of TSS, genomic > max_e): exon 5401..5600 -> known acceptor 4300,
        //     intron 4301..5400 (-strand GT..AG => genomic CT at 4301..4302, AC at 5399..5400)
        seq[3600..3602].copy_from_slice(b"CT");
        seq[4698..4700].copy_from_slice(b"AC");
        seq[4300..4302].copy_from_slice(b"CT");
        seq[5398..5400].copy_from_slice(b"AC");

        // Gene 3 (+): G_SPLIT (E1=6101..6400, E2=7001..7500) with a cryptic internal A3SS at 7201
        //   (intron 6401..7200 -> GT..AG). Test M5 split-support prefilter:
        //   2 BoundaryDonor clips at E1 (anchor_total=2 < min_reads=4) + 2 MidExonAcceptor clips
        //   inside E2 at offset 200 (anchor_total=2 < min_reads=4) = total 4 >= min_reads=4!
        seq[6400..6402].copy_from_slice(b"GT");
        seq[6998..7000].copy_from_slice(b"AG");
        seq[7198..7200].copy_from_slice(b"AG");

        // Gene 4 (+): G_ME_FRAC (E1=8101..8400, E2=9201..9500) with 12bp microexon 8751..8762
        //   100 annotated E1->E2 reads, 4 microexon reads from E1 side ONLY -> far-side E2 anchor has 100 anno reads!
        //   With min_frac = 0.05 (4/104 = 0.0385 < 0.05), BOTH flanking introns MUST be rejected (H6)!
        seq[8400..8402].copy_from_slice(b"GT");
        seq[8748..8750].copy_from_slice(b"AG");
        seq[8762..8764].copy_from_slice(b"GT");
        seq[9198..9200].copy_from_slice(b"AG");

        let seq_s = String::from_utf8(seq.clone()).unwrap();
        std::fs::write(&fa_path, format!(">chr1\n{seq_s}\n")).unwrap();
        std::fs::write(
            &gtf_path,
            "chr1\tt\texon\t1001\t1300\t.\t+\t.\tgene_id \"G_FLANK_POS\"; transcript_id \"TP\";\n\
             chr1\tt\texon\t1701\t2000\t.\t+\t.\tgene_id \"G_FLANK_POS\"; transcript_id \"TP\";\n\
             chr1\tt\texon\t4701\t5000\t.\t-\t.\tgene_id \"G_FLANK_NEG\"; transcript_id \"TN\";\n\
             chr1\tt\texon\t4001\t4300\t.\t-\t.\tgene_id \"G_FLANK_NEG\"; transcript_id \"TN\";\n\
             chr1\tt\texon\t6101\t6400\t.\t+\t.\tgene_id \"G_SPLIT\"; transcript_id \"TS\";\n\
             chr1\tt\texon\t7001\t7500\t.\t+\t.\tgene_id \"G_SPLIT\"; transcript_id \"TS\";\n\
             chr1\tt\texon\t8101\t8400\t.\t+\t.\tgene_id \"G_ME_FRAC\"; transcript_id \"TM\";\n\
             chr1\tt\texon\t9201\t9500\t.\t+\t.\tgene_id \"G_ME_FRAC\"; transcript_id \"TM\";\n",
        )
        .unwrap();

        let icfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa_path, &gtf_path, &base_idx_p, &icfg).unwrap();
        let base_idx = MmapIndex::open(&base_idx_p).unwrap();

        let q100 = "I".repeat(100);
        let mut fq = String::new();
        // Flanking +strand downstream (1301..2500) and upstream (551..1700): 6 reads each
        // Flanking -strand downstream (3601..4700) and upstream-of-TSS (4301..5400): 6 reads each
        for i in 0..6 {
            let r_dn = format!("{}{}", &seq_s[1240..1300], &seq_s[2500..2540]);
            let r_up = format!("{}{}", &seq_s[510..550], &seq_s[1700..1760]);
            fq.push_str(&format!("@fp_dn_{i}\n{r_dn}\n+\n{q100}\n"));
            fq.push_str(&format!("@fp_up_{i}\n{r_up}\n+\n{q100}\n"));
            // -strand downstream (intron 3601..4700): 5' exon 4701..4760 + 3' exon 3561..3600 (revcomp for sense)
            let neg_dn = format!(
                "{}{}",
                String::from_utf8(revcomp(&seq[4700..4760])).unwrap(),
                String::from_utf8(revcomp(&seq[3560..3600])).unwrap()
            );
            fq.push_str(&format!("@fn_dn_{i}\n{neg_dn}\n+\n{q100}\n"));
            // -strand upstream-of-TSS (intron 4301..5400): 5' exon 5401..5440 + 3' exon 4241..4300 (revcomp for sense)
            let neg_up = format!(
                "{}{}",
                String::from_utf8(revcomp(&seq[5400..5440])).unwrap(),
                String::from_utf8(revcomp(&seq[4240..4300])).unwrap()
            );
            fq.push_str(&format!("@fn_up_{i}\n{neg_up}\n+\n{q100}\n"));
        }
        // M5 split-support: 2 BoundaryDonor clips at E1 (65bp E1 + 35bp internal E2@7201) +
        // 2 MidExonAcceptor clips inside E2 (35bp E1 + 65bp internal E2@7201) = 4 >= min_reads=4!
        for i in 0..2 {
            let r_don = format!("{}{}", &seq_s[6335..6400], &seq_s[7200..7235]);
            let r_acc = format!("{}{}", &seq_s[6365..6400], &seq_s[7200..7265]);
            fq.push_str(&format!("@sp_don_{i}\n{r_don}\n+\n{q100}\n"));
            fq.push_str(&format!("@sp_acc_{i}\n{r_acc}\n+\n{q100}\n"));
        }
        // H6: 100 annotated reads on G_ME_FRAC (8400->9200) + 4 donor-side microexon reads (8400->8751..8762->9200)
        for i in 0..100 {
            let r_anno = format!("{}{}", &seq_s[8350..8400], &seq_s[9200..9250]);
            fq.push_str(&format!("@me_an_{i}\n{r_anno}\n+\n{q100}\n"));
        }
        for i in 0..4 {
            let r_me = format!("{}{}{}", &seq_s[8345..8400], &seq_s[8750..8762], &seq_s[9200..9233]);
            fq.push_str(&format!("@me_nov_{i}\n{r_me}\n+\n{q100}\n"));
        }
        let fq_path = dir.path().join("r1.fq");
        std::fs::write(&fq_path, &fq).unwrap();

        let dcfg = DiscoverConfig {
            min_reads: 4,
            min_frac: 0.05, // 4 / 104 = 0.0385 < 0.05 -> BOTH microexon introns MUST be filtered!
            flank_pad: 2000,
            strand_mode: StrandMode::ForwardFR,
            ..Default::default()
        };
        let (jncs, _) = discover_novel_junctions(
            &base_idx,
            &fa_path,
            &[DiscoverSample { r1: fq_path.clone(), r2: None }],
            &dcfg,
        )
        .unwrap();
        let coords: Vec<(u32, u32, char)> = jncs
            .iter()
            .map(|j| {
                (
                    j.intron_start,
                    j.intron_end,
                    if j.is_pos_strand { '+' } else { '-' },
                )
            })
            .collect();
        // H6 verification: neither junction 1 nor far-side junction 2 of microexon leaks past min_frac!
        assert!(!coords.contains(&(8401, 8750, '+')), "microexon jnc 1 bypassed min_frac: {coords:?}");
        assert!(!coords.contains(&(8763, 9200, '+')), "H6 regression: far-side microexon jnc 2 bypassed min_frac: {coords:?}");
        // M5 split-support verification (2 donor + 2 acceptor = 4 >= min_reads)
        assert!(coords.contains(&(6401, 7200, '+')), "M5 regression: 2+2 split-support junction dropped: {coords:?}");
        // Flanking discoveries on both + and - strands (both upstream and downstream)
        assert!(coords.contains(&(1301, 2500, '+')), "missing + downstream flank: {coords:?}");
        assert!(coords.contains(&(551, 1700, '+')), "missing + upstream flank: {coords:?}");
        assert!(coords.contains(&(3601, 4700, '-')), "missing - downstream flank: {coords:?}");
        assert!(coords.contains(&(4301, 5400, '-')), "missing - upstream-of-TSS flank: {coords:?}");

        // H7 verification: write discovered.sj.tsv -> `index --sj` -> `quant` recovers flanking junctions on BOTH strands!
        let sj_p = dir.path().join("disc.sj.tsv");
        write_discovered_sj_tsv(&sj_p, &jncs).unwrap();
        let aug_idx_p = dir.path().join("aug.lidx");
        let aug_cfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            sj_paths: vec![sj_p],
            sj_opts: SjSupplementOptions {
                min_reads: 4,
                min_frac: 0.0,
                ..Default::default()
            },
            ..Default::default()
        };
        let stats = build_index_from_files(&fa_path, &gtf_path, &aug_idx_p, &aug_cfg).unwrap();
        assert!(stats.sj_novel_ss >= 4, "H7 regression: flanking --sj sites dropped (sj_novel_ss={})", stats.sj_novel_ss);
        let aug_idx = MmapIndex::open(&aug_idx_p).unwrap();
        let out_pref = dir.path().join("q_flank");
        let mut qcfg = QuantConfig {
            r1: fq_path,
            out_prefix: out_pref.clone(),
            ..Default::default()
        };
        qcfg.align.strand_mode = StrandMode::ForwardFR;
        let qsum = quantify_sample(&aug_idx, &qcfg).unwrap();
        assert!(qsum.mapped_reads >= 110);
        // Verify flanking novel junctions appear in .jnc.gz on BOTH + and - strands!
        let mut jnc_txt = String::new();
        flate2::read::MultiGzDecoder::new(std::fs::File::open(dir.path().join("q_flank.jnc.gz")).unwrap())
            .read_to_string(&mut jnc_txt)
            .unwrap();
        assert!(jnc_txt.contains("1300\t2501"), "missing + downstream flanking junction in jnc.gz:\n{jnc_txt}");
        assert!(jnc_txt.contains("550\t1701"), "missing + upstream flanking junction in jnc.gz:\n{jnc_txt}");
        assert!(jnc_txt.contains("3600\t4701"), "missing - downstream flanking junction in jnc.gz:\n{jnc_txt}");
        assert!(jnc_txt.contains("4300\t5401"), "missing - upstream-of-TSS flanking junction in jnc.gz:\n{jnc_txt}");
    }

    #[test]
    fn test_index_sj_multiple_downstream_flanks_near_chrom_end_no_fasta_panic() {
        use crate::annotation::SjSupplementOptions;

        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("short.fa");
        let gtf_path = dir.path().join("short.gtf");
        let sj_path = dir.path().join("near_end.sj.tsv");
        let idx_path = dir.path().join("near_end.lidx");

        // 2000 bp chromosome with a gene ending at 1500 and TWO downstream flanking --sj acceptors
        // within 149 bp of chrom_len (at 1901 and 1951 -> +149 would exceed 2000!).
        let mut seq = make_deterministic_genome(2000, 0x3333_4444_5555);
        seq[1200..1202].copy_from_slice(b"GT");
        seq[1898..1900].copy_from_slice(b"AG");
        seq[1948..1950].copy_from_slice(b"AG");
        std::fs::write(&fa_path, format!(">chr1\n{}\n", std::str::from_utf8(&seq).unwrap())).unwrap();
        std::fs::write(
            &gtf_path,
            "chr1\tt\texon\t1001\t1200\t.\t+\t.\tgene_id \"G_END\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t1401\t1500\t.\t+\t.\tgene_id \"G_END\"; transcript_id \"T1\";\n",
        )
        .unwrap();
        // Two STAR-format SJ rows sharing annotated donor 1200 -> novel acceptors 1901 and 1951
        std::fs::write(
            &sj_path,
            "chr1\t1201\t1900\t1\t1\t0\t10\t0\t25\n\
             chr1\t1201\t1950\t1\t1\t0\t10\t0\t25\n",
        )
        .unwrap();

        let cfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            sj_paths: vec![sj_path],
            sj_opts: SjSupplementOptions {
                min_reads: 3,
                min_frac: 0.0,
                ..Default::default()
            },
            ..Default::default()
        };
        let stats = build_index_from_files(&fa_path, &gtf_path, &idx_path, &cfg)
            .expect("H3 regression: 2+ downstream flanking --sj acceptors near chrom_len must not panic/error");
        assert!(stats.sj_novel_ss >= 2, "expected both near-end acceptors ingested: {stats:?}");
    }
}
