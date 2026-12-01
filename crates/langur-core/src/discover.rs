//! Self-contained *de novo* cryptic-exon & novel splice-junction discovery (`langur discover`)
//! — zero STAR, zero BAM files, ~200–300 MB peak RAM.
//!
//! Two-pass memory-bounded architecture:
//! - **Pass 1 (Parallel FASTQ stream against `.lidx`):** Aligns reads with soft-clip-permissive
//!   thresholds (`min_anchor >= 20 bp`, `min_anno_overhang = 8 bp`) and extracts boundary-anchored
//!   soft-clips (`>= min_clip`, default 12 bp) at annotated donor (`right_edge.is_donor()`) or
//!   acceptor (`left_edge.is_acceptor()`) boundaries. Each clip's proximal `<= 24 bp` is packed
//!   into a single 48-bit `u64` key (zero heap allocation per clip), collapsing identical clips
//!   per gene in `< 50 MB` RAM across entire cohorts.
//! - **Pass 2 (Single-pass chromosome-by-chromosome FASTA stream, parallel per gene):** Extracts
//!   each candidate gene's 5'->3' transcript-oriented genomic span (unifying `+` and `-` strands),
//!   builds an ephemeral sorted `k=10` seed index over the active search window, matches each
//!   collapsed clip using two-end `k=10` seeding (tolerating 1 SNP/error for clips >= 16 bp),
//!   verifies canonical `GT-AG` / `GC-AG` splice dinucleotides (allowing `±3 bp` boundary
//!   microhomology), rejects ambiguous repeat multi-hits and already-annotated junctions, and
//!   emits a 1-based closed intron `.sj.tsv` directly consumable by `langur index --sj`.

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
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU32, Ordering};
use std::time::Instant;

const MAX_CLIP_PACKED_LEN: usize = 24;
const SEED_K: usize = 10;
const SEED_MASK: u32 = (1u32 << (2 * SEED_K)) - 1;
const MAX_BOUNDARY_SLACK: u32 = 4;
const AUTO_STRAND_PROBE_LIMIT: usize = 50_000;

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
        if self.min_anchor < 12 {
            return Err(LangurError::InvalidParam(format!(
                "--min-anchor must be >= 12, got {}",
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
    pub candidate_genes: usize,
    pub novel_junctions: usize,
    pub pass1_secs: f64,
    pub pass2_secs: f64,
}

/// Compact 16-byte key representing a collapsed boundary soft-clip (zero heap allocations).
/// `seq_packed` holds up to 24 raw clip bases in 2-bit DNA (MSB-first: base `i` at bits `2*(len-1-i)..+2`).
/// `boundary_offset` records `end_rem` (donor-side) or `start_off` (acceptor-side) in `0..=4`
/// without discarding proximal clip bases during Pass 1.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
struct ClipKey {
    node_id: u16,
    is_donor_side: bool,
    boundary_offset: u8,
    seq_len: u8,
    seq_packed: u64,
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
fn is_low_complexity_clip(bases: &[u8]) -> bool {
    let n = bases.len();
    if n < SEED_K {
        return true;
    }
    let mut cnt = [0usize; 4];
    for &b in bases {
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

#[inline]
fn pack_clip_2bit(bases: &[u8]) -> Option<u64> {
    if bases.is_empty() || bases.len() > MAX_CLIP_PACKED_LEN {
        return None;
    }
    let mut acc = 0u64;
    for &b in bases {
        let code = base_to_2bit(b);
        if code >= 4 {
            return None;
        }
        acc = (acc << 2) | (code as u64);
    }
    Some(acc)
}

#[inline]
fn unpack_clip_2bit(packed: u64, len: u8, out: &mut [u8; MAX_CLIP_PACKED_LEN]) -> usize {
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
        // Low score fraction so `--min-anchor` (not read length!) governs anchor admission even on >=150 bp reads.
        min_score_frac: 0.05,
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
                        && !is_low_complexity_clip(&slice[b_off as usize..])
                    {
                        if let Some(packed) = pack_clip_2bit(slice) {
                            let key = ClipKey {
                                node_id: anchor_nid,
                                is_donor_side: true,
                                boundary_offset: b_off as u8,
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
                    && !is_low_complexity_clip(&slice[..take - (b_off as usize)])
                {
                    if let Some(packed) = pack_clip_2bit(slice) {
                        let key = ClipKey {
                            node_id: anchor_nid,
                            is_donor_side: false,
                            boundary_offset: b_off as u8,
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

    added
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

fn probe_wave_strand(idx: &MmapIndex, wave: &[FastqChunk], cfg: &DiscoverConfig) -> (StrandMode, u64, u64) {
    let probe_cfg = AlignConfig {
        strand_mode: StrandMode::Unstranded,
        pair_is_rc: cfg.pair_is_rc,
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
    let mut reader = FastqBatchReader::open(path, cfg.force_gz, false)?;
    let mut total_reads = 0u64;
    let mut total_clips = 0u64;
    let mut first_wave = true;

    loop {
        let mut wave: Vec<FastqChunk> = Vec::with_capacity(cfg.chunks_per_wave);
        for _ in 0..cfg.chunks_per_wave {
            let chunk = reader.next_chunk(cfg.chunk_size)?;
            if chunk.is_empty() {
                break;
            }
            wave.push(chunk);
        }
        if wave.is_empty() {
            break;
        }
        if first_wave && strand_mode == StrandMode::Auto {
            let (resolved, ns, na) = probe_wave_strand(idx, &wave, cfg);
            eprintln!(
                "  --stranded auto ({}): resolved {} (unique sense={}, antisense={})",
                path.display(),
                resolved.as_str(),
                ns,
                na
            );
            strand_mode = resolved;
        }
        first_wave = false;

        let align_cfg = build_discover_align_cfg(strand_mode, cfg);
        let (wave_map, wave_reads, wave_clips) = wave
            .par_iter()
            .fold(
                || {
                    (
                        AlignScratch::new(&align_cfg),
                        Vec::with_capacity(256),
                        GeneClipMap::default(),
                        0u64,
                        0u64,
                    )
                },
                |(mut scratch, mut orient_buf, mut local, mut nr, mut nc), c| {
                    let (r, cl) = process_chunk_for_clips(
                        idx,
                        c,
                        &align_cfg,
                        cfg,
                        &mut scratch,
                        &mut orient_buf,
                        &mut local,
                        anchor_anno,
                    );
                    nr += r;
                    nc += cl;
                    (scratch, orient_buf, local, nr, nc)
                },
            )
            .map(|(_, _, local, nr, nc)| (local, nr, nc))
            .reduce(
                || (GeneClipMap::default(), 0u64, 0u64),
                |(mut m1, r1, c1), (m2, r2, c2)| {
                    merge_clip_maps(&mut m1, m2);
                    (m1, r1 + r2, c1 + c2)
                },
            );
        merge_clip_maps(sample_clips, wave_map);
        total_reads += wave_reads;
        total_clips += wave_clips;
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

#[inline]
fn donor_motif_rank(seq: &[u8], t_don: usize) -> Option<(u8, &'static str)> {
    if t_don + 2 >= seq.len() {
        return None;
    }
    match (seq[t_don + 1], seq[t_don + 2]) {
        (b'G', b'T') => Some((0, "GT-AG")),
        (b'G', b'C') => Some((1, "GC-AG")),
        _ => None,
    }
}

#[inline]
fn is_canonical_acceptor(seq: &[u8], t_acc: usize) -> bool {
    t_acc >= 2 && seq[t_acc - 2] == b'A' && seq[t_acc - 1] == b'G'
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

    // Quick per-anchor support prefilter: skip if no anchor even reaches min_reads
    let mut anchor_totals: FxHashMap<(u16, bool), u32> = FxHashMap::default();
    for (k, sup) in clips {
        let e = anchor_totals.entry((k.node_id, k.is_donor_side)).or_insert(0);
        *e = e.saturating_add(sup.total);
    }
    if anchor_totals.values().all(|&tot| tot < cfg.min_reads) {
        return Vec::new();
    }

    // Extract 5'->3' transcript-oriented genomic span of gene G
    let raw_span = &chrom_seq[(g_start as usize - 1)..(g_end as usize)];
    let span_len = raw_span.len();
    let mut gene_tx_seq = Vec::with_capacity(span_len);
    if is_pos {
        append_normalized(raw_span, &mut gene_tx_seq);
    } else {
        append_revcomp_normalized(raw_span, &mut gene_tx_seq);
    }

    // Helper: map CSG node to 0-based transcript-oriented [t_5p, t_3p] inclusive
    let node_t_bounds = |nid: u16| -> (usize, usize) {
        let n = &nodes[nid as usize];
        if is_pos {
            let t5 = (n.genomic_coord.saturating_sub(g_start)) as usize;
            let t3 = t5 + (n.len as usize).saturating_sub(1);
            (t5, t3)
        } else {
            let hi_g = n.genomic_coord + n.len.saturating_sub(1);
            let t5 = (g_end.saturating_sub(hi_g)) as usize;
            let t3 = t5 + (n.len as usize).saturating_sub(1);
            (t5, t3)
        }
    };

    // Build set of already-annotated junctions (t_don, t_acc) so we only emit novel junctions
    let mut anno_set: FxHashSet<(usize, usize)> = FxHashSet::default();
    for aj in idx.gene_anno_junctions(gene_id) {
        if (aj.src_node as usize) < nodes.len() && (aj.dst_node as usize) < nodes.len() {
            let (_, td) = node_t_bounds(aj.src_node);
            let (ta, _) = node_t_bounds(aj.dst_node);
            anno_set.insert((td, ta));
        }
    }

    // Compute tight active search sub-interval [win_lo, win_hi) across qualifying anchors
    // (padded by ±MAX_BOUNDARY_SLACK so introns near min_intron are always indexed cleanly).
    let mut win_lo = span_len;
    let mut win_hi = 0usize;
    for (&(nid, is_don), &tot) in &anchor_totals {
        if tot < cfg.min_reads || (nid as usize) >= nodes.len() {
            continue;
        }
        let (t5, t3) = node_t_bounds(nid);
        if is_don {
            let lo = (t3 + 1 + cfg.min_intron as usize)
                .saturating_sub(MAX_BOUNDARY_SLACK as usize)
                .min(span_len);
            let hi = (t3 + 1 + cfg.max_intron as usize + MAX_CLIP_PACKED_LEN + MAX_BOUNDARY_SLACK as usize)
                .min(span_len);
            win_lo = win_lo.min(lo);
            win_hi = win_hi.max(hi);
        } else {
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
    }
    if win_hi < win_lo + SEED_K {
        return Vec::new();
    }

    let kmer_idx = LocalKmerIndex::build(&gene_tx_seq, win_lo, win_hi);
    let track_sample = cfg.min_frac > 0.0 || cfg.min_sample_reads > 0;
    struct NovelAccum {
        motif: &'static str,
        total_reads: u32,
        /// Per-`(anchor_node_id, is_donor_side, sample_idx)` resolved novel read support.
        by_anchor_sample: FxHashMap<(u16, bool, u16), u32>,
    }
    let mut novel_counts: FxHashMap<(usize, usize), NovelAccum> = FxHashMap::default();
    let mut novel_at_anchor_sample: FxHashMap<(u16, bool, u16), u32> = FxHashMap::default();
    let mut clip_buf = [0u8; MAX_CLIP_PACKED_LEN];
    let mut cand_positions: Vec<usize> = Vec::with_capacity(32);

    for (key, sup) in clips {
        let cnt = sup.total;
        if anchor_totals
            .get(&(key.node_id, key.is_donor_side))
            .copied()
            .unwrap_or(0)
            < cfg.min_reads
        {
            continue;
        }
        let clen = unpack_clip_2bit(key.seq_packed, key.seq_len, &mut clip_buf);
        let b_off = key.boundary_offset as usize;
        if clen < (cfg.min_clip as usize) + b_off {
            continue;
        }
        let (t5, t3) = node_t_bounds(key.node_id);

        if key.is_donor_side {
            // Anchor strictly on the annotated donor `td = t3` so every emitted junction is
            // 100% compatible with `langur index --sj` default (at least one annotated splice site).
            let td = t3;
            let Some((m_rank, motif_str)) = donor_motif_rank(&gene_tx_seq, td) else {
                continue;
            };
            // If alignment stopped `b_off` (1..=4) bp short of `t3` (e.g. SNP near boundary),
            // verify those `b_off` read bases stay within the node and match `t3 + 1 - b_off..=t3` (<= 1 mm).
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
            let max_mm = if qlen >= 16 { 1u32 } else { 0u32 };
            let search_lo = td + 1 + (cfg.min_intron as usize);
            let search_hi = (td + 1 + (cfg.max_intron as usize)).min(span_len.saturating_sub(qlen));
            if search_lo > search_hi {
                continue;
            }

            cand_positions.clear();
            if let Some(s1) = encode_seed10(&q_slice[..SEED_K]) {
                for &(_, pos) in kmer_idx.lookup(s1) {
                    let ta = pos as usize;
                    if ta >= search_lo && ta <= search_hi && is_canonical_acceptor(&gene_tx_seq, ta) {
                        cand_positions.push(ta);
                        if cand_positions.len() >= 128 {
                            break;
                        }
                    }
                }
            }
            if max_mm > 0 && qlen > SEED_K {
                let off2 = qlen - SEED_K;
                let s2_cap = cand_positions.len() + 128;
                if let Some(s2) = encode_seed10(&q_slice[off2..qlen]) {
                    for &(_, pos) in kmer_idx.lookup(s2) {
                        let p = pos as usize;
                        if p >= off2 {
                            let ta = p - off2;
                            if ta >= search_lo
                                && ta <= search_hi
                                && is_canonical_acceptor(&gene_tx_seq, ta)
                            {
                                cand_positions.push(ta);
                                if cand_positions.len() >= s2_cap {
                                    break;
                                }
                            }
                        }
                    }
                }
            }
            cand_positions.sort_unstable();
            cand_positions.dedup();

            let mut best_hit: Option<(u8, u32, usize, &'static str)> = None;
            let mut tied = false;
            for &ta in &cand_positions {
                if let Some(mm) = count_mismatches_limited(q_slice, &gene_tx_seq[ta..ta + qlen], max_mm) {
                    let cand = (m_rank, mm, ta, motif_str);
                    match best_hit {
                        None => {
                            best_hit = Some(cand);
                            tied = false;
                        }
                        Some(cur) => {
                            let ord = (m_rank, mm).cmp(&(cur.0, cur.1));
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
                    if !anno_set.contains(&(td, ta)) {
                        let e = novel_counts.entry((td, ta)).or_insert_with(|| NovelAccum {
                            motif: motif_str,
                            total_reads: 0,
                            by_anchor_sample: FxHashMap::default(),
                        });
                        e.total_reads = e.total_reads.saturating_add(cnt);
                        if track_sample {
                            for &(s_idx, s_cnt) in &sup.per_sample {
                                let k = (key.node_id, true, s_idx);
                                let se = e.by_anchor_sample.entry(k).or_insert(0);
                                *se = se.saturating_add(s_cnt);
                                let na = novel_at_anchor_sample.entry(k).or_insert(0);
                                *na = na.saturating_add(s_cnt);
                            }
                        }
                    }
                }
            }
        } else {
            // Acceptor-side left soft-clip: anchor strictly on annotated acceptor `ta = t5`
            let ta = t5;
            if !is_canonical_acceptor(&gene_tx_seq, ta) {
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
            let max_mm = if qlen >= 16 { 1u32 } else { 0u32 };
            let search_hi = ta.saturating_sub(1 + (cfg.min_intron as usize));
            let search_lo = ta
                .saturating_sub(1 + (cfg.max_intron as usize))
                .max(qlen.saturating_sub(1));
            if search_lo > search_hi || search_hi + 2 >= span_len {
                continue;
            }

            cand_positions.clear();
            if let Some(s1) = encode_seed10(&q_slice[qlen - SEED_K..qlen]) {
                for &(_, pos) in kmer_idx.lookup(s1) {
                    let td = (pos as usize) + SEED_K - 1;
                    if td >= search_lo && td <= search_hi && donor_motif_rank(&gene_tx_seq, td).is_some() {
                        cand_positions.push(td);
                        if cand_positions.len() >= 128 {
                            break;
                        }
                    }
                }
            }
            if max_mm > 0 && qlen > SEED_K {
                let s2_cap = cand_positions.len() + 128;
                if let Some(s2) = encode_seed10(&q_slice[..SEED_K]) {
                    for &(_, pos) in kmer_idx.lookup(s2) {
                        let td = (pos as usize) + qlen - 1;
                        if td >= search_lo
                            && td <= search_hi
                            && donor_motif_rank(&gene_tx_seq, td).is_some()
                        {
                            cand_positions.push(td);
                            if cand_positions.len() >= s2_cap {
                                break;
                            }
                        }
                    }
                }
            }
            cand_positions.sort_unstable();
            cand_positions.dedup();

            let mut best_hit: Option<(u8, u32, usize, &'static str)> = None;
            let mut tied = false;
            for &td in &cand_positions {
                let Some((m_rank, motif_str)) = donor_motif_rank(&gene_tx_seq, td) else {
                    continue;
                };
                let ref_start = td + 1 - qlen;
                if let Some(mm) =
                    count_mismatches_limited(q_slice, &gene_tx_seq[ref_start..td + 1], max_mm)
                {
                    let cand = (m_rank, mm, td, motif_str);
                    match best_hit {
                        None => {
                            best_hit = Some(cand);
                            tied = false;
                        }
                        Some(cur) => {
                            let ord = (m_rank, mm).cmp(&(cur.0, cur.1));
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
                    if !anno_set.contains(&(td, ta)) {
                        let e = novel_counts.entry((td, ta)).or_insert_with(|| NovelAccum {
                            motif: motif_str,
                            total_reads: 0,
                            by_anchor_sample: FxHashMap::default(),
                        });
                        e.total_reads = e.total_reads.saturating_add(cnt);
                        if track_sample {
                            for &(s_idx, s_cnt) in &sup.per_sample {
                                let k = (key.node_id, false, s_idx);
                                let se = e.by_anchor_sample.entry(k).or_insert(0);
                                *se = se.saturating_add(s_cnt);
                                let na = novel_at_anchor_sample.entry(k).or_insert(0);
                                *na = na.saturating_add(s_cnt);
                            }
                        }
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
            (g_start + (td as u32) + 1, g_start + (ta as u32) - 1)
        } else {
            (g_end - ((ta as u32) - 1), g_end - ((td as u32) + 1))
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

    for (s_i, sample) in samples.iter().enumerate() {
        let s_idx = u16::try_from(s_i).unwrap_or(u16::MAX);
        if let Some(ref mut ac) = anchor_counters {
            ac.reset();
        }
        let mut sample_clips: GeneClipMap = FxHashMap::default();
        let (n1, c1, resolved_r1) = scan_fastq_file(
            idx,
            &sample.r1,
            cfg.strand_mode,
            cfg,
            &mut sample_clips,
            anchor_counters.as_ref(),
        )?;
        total_mates += n1;
        total_clips += c1;
        if let Some(ref r2) = sample.r2 {
            let r2_mode = mate2_strand_mode(resolved_r1, cfg.pair_is_rc);
            let (n2, c2, _) = scan_fastq_file(
                idx,
                r2,
                r2_mode,
                cfg,
                &mut sample_clips,
                anchor_counters.as_ref(),
            )?;
            total_mates += n2;
            total_clips += c2;
        }

        // Merge sample clips into global map (preserving deterministic sample_idx ordering)
        for (gid, cmap) in sample_clips {
            let mut touched_anchors: FxHashSet<(u16, bool)> = FxHashSet::default();
            let g_dst = global_clips.entry(gid).or_default();
            for (k, v) in cmap {
                if cfg.min_frac > 0.0 {
                    touched_anchors.insert((k.node_id, k.is_donor_side));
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

    let summary = DiscoverSummary {
        total_mates_scanned: total_mates,
        boundary_clips_collected: total_clips,
        candidate_genes: cand_genes,
        novel_junctions: deduped.len(),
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
}
