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

use crate::align::adapter::verify_oriented_3p_adapter_or_polyg;
use crate::align::extend::{
    align_single_read, has_standard_score_bounds, min_valid_score, verify_no_clip_slot,
    AlignScratch, NoClipProbeResult,
};
use crate::align::seed::{lookup_minimizer_batch, LOOKUP_BATCH};
use crate::align::{
    AlignConfig, PairedAlignOutcome, ReadAlignment, SingleAlignOutcome, StrandMode,
};
use crate::error::{LangurError, Result};
use crate::index::MmapIndex;
use crate::io::fastq::{spawn_core_paired_fastq_reader, FastqBatchReader, FastqChunk};
use crate::io::StreamingFastaReader;
use crate::seq::{
    append_normalized, append_revcomp_normalized, base_to_2bit, extract_window_minimizer_clean,
    is_clean_upper_acgt, ReadMinimizer,
};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::VecDeque;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU32, AtomicU64, AtomicUsize, Ordering};
use std::sync::{mpsc, Mutex};
use std::time::Instant;

const MAX_CLIP_PACKED_LEN: usize = 48;
const SEED_K: usize = 10;
const SEED_MASK: u32 = (1u32 << (2 * SEED_K)) - 1;
const MAX_BOUNDARY_SLACK: u32 = 4;
const AUTO_STRAND_PROBE_LIMIT: usize = 50_000;
const MICROEXON_MIN_LEN: usize = 6;
const MICROEXON_MAX_LEN: usize = 36;
const MICROEXON_MIN_EXON_SUF_LONG: usize = 6;
/// Minimum clip length `qlen` that can ever satisfy `me_len + min_suf(me_len)`:
/// `min(6 + 10, 12 + 6) = 16`.
const MICROEXON_MIN_QLEN: usize = 16;
const MID_EXON_MICROHOMOLOGY: i32 = 3;

/// Internal ablation knobs for reproducible synthetic microexon benchmarking
/// (`v1.5` -> `+P4` -> `+P2` -> `+(P1+P2)`). Production runs always use `DEFAULT`.
#[derive(Clone, Copy, Debug)]
struct MicroexonAblation {
    min_len: usize,
    max_direct_intron: usize,
    enable_p2: bool,
    enable_p1: bool,
}

impl MicroexonAblation {
    const DEFAULT: Self = Self {
        min_len: MICROEXON_MIN_LEN,
        max_direct_intron: usize::MAX,
        enable_p2: true,
        enable_p1: true,
    };

    /// Adaptive partner-exon suffix floor by microexon length (Milestone 2 / P2):
    /// - `6..=11 bp`  -> `10 bp` (`0 mm`)
    /// - `12..=36 bp` -> `6 bp` when P2 enabled (`0 mm`, `GT-AG` only whenever `suf_len < 10`)
    #[inline]
    const fn min_suf(self, me_len: usize) -> usize {
        if me_len < 12 || !self.enable_p2 {
            10
        } else {
            MICROEXON_MIN_EXON_SUF_LONG
        }
    }

    #[inline]
    const fn min_suf_floor(self) -> usize {
        if self.enable_p2 {
            MICROEXON_MIN_EXON_SUF_LONG
        } else {
            10
        }
    }

    #[inline]
    const fn min_qlen(self) -> usize {
        let _ = self.min_len;
        MICROEXON_MIN_QLEN
    }
}
const SEED_CAND_CAP: usize = 256;
const MIN_POLYA_CLIP: u32 = 6;
const PAS_CLUSTER_WINDOW: u32 = 15;
const PAS_WINDOW_MERGE_GAP: usize = 4096;

/// Configuration for `langur discover`.
#[derive(Clone, Debug)]
pub struct DiscoverConfig {
    /// Minimum aggregated supporting soft-clipped reads to emit a novel splice junction (default `3`).
    pub min_reads: u32,
    /// Minimum depth-invariant anchor junction fraction `novel / (annotated_anchor + novel_anchor)`
    /// required per qualifying sample for `--min-samples` (default `0.0` = disabled; must be in `[0.0, 1.0)`).
    pub min_frac: f64,
    /// Minimum supporting reads required per qualifying sample for `--min-samples` (default `0` = `>= 1` read/sample).
    pub min_sample_reads: u32,
    /// Minimum number of distinct samples in a batch that must independently satisfy
    /// `--min-sample-reads` (or `>= 1` read) and `--min-frac` (default `1`).
    pub min_samples: usize,
    /// Enable de novo soft-clipped poly(A) cleavage-site discovery for `--pas-out` (default `false`).
    pub discover_pas: bool,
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
    /// Suppress raw-3' soft-clips matching universal sequencing adapters or 2-color poly-G tails
    /// during Pass-1 clip harvesting (default `true`; opt-out via `--no-adapter-rescue`).
    pub adapter_rescue: bool,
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
            min_samples: 1,
            discover_pas: false,
            min_clip: 12,
            min_anchor: 20,
            min_intron: 20,
            max_intron: 500_000,
            flank_pad: 10_000,
            strand_mode: StrandMode::Auto,
            pair_is_rc: true,
            force_gz: false,
            adapter_rescue: true,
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
        if self.min_samples == 0 {
            return Err(LangurError::InvalidParam(
                "--min-samples must be >= 1".into(),
            ));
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

/// One discovered de novo polyadenylation cleavage-site cluster (1-based inclusive coordinates).
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct DiscoveredPasSite {
    pub chrom_id: u32,
    pub chrom: String,
    /// 1-based inclusive cluster start coordinate (`start0 = cluster_start - 1` in BED).
    pub cluster_start: u32,
    /// 1-based inclusive cluster end coordinate.
    pub cluster_end: u32,
    /// 1-based representative cleavage peak coordinate (highest-read nucleotide).
    pub peak: u32,
    pub is_pos_strand: bool,
    pub reads: u32,
    pub n_samples: u32,
    pub gene_id: String,
    pub pas_signal: &'static str,
}

/// Summary statistics from a `langur discover` run.
#[derive(Clone, Debug, Default)]
pub struct DiscoverSummary {
    pub total_mates_scanned: u64,
    pub boundary_clips_collected: u64,
    pub mate_rescued_clips: u64,
    pub polya_clips_collected: u64,
    pub candidate_genes: usize,
    pub novel_junctions: usize,
    pub gt_ag_junctions: usize,
    pub gc_ag_junctions: usize,
    pub at_ac_junctions: usize,
    pub pas_sites: usize,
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

    #[inline]
    fn from_u8(v: u8) -> Self {
        match v & 3 {
            0 => ClipKind::BoundaryDonor,
            1 => ClipKind::BoundaryAcceptor,
            2 => ClipKind::MidExonDonor,
            _ => ClipKind::MidExonAcceptor,
        }
    }
}

/// Compact 20-byte (align 4) key representing a collapsed boundary or mid-exon soft-clip.
/// `seq_packed` holds up to 48 raw clip bases in 96-bit 2-bit DNA (`[lo, mid, hi]`, MSB-first).
/// `kind_and_len` packs `(kind << 6) | (seq_len & 0x3F)`.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
struct ClipKey {
    seq_packed: [u32; 3],
    node_id: u16,
    cut_or_off: u16,
    kind_and_len: u8,
}

impl ClipKey {
    #[inline]
    fn new(node_id: u16, kind: ClipKind, cut_or_off: u16, seq_len: u8, packed: u128) -> Self {
        debug_assert!(seq_len <= 63);
        Self {
            seq_packed: [
                packed as u32,
                (packed >> 32) as u32,
                (packed >> 64) as u32,
            ],
            node_id,
            cut_or_off,
            kind_and_len: ((kind as u8) << 6) | (seq_len & 0x3F),
        }
    }

    #[inline]
    fn kind(self) -> ClipKind {
        ClipKind::from_u8(self.kind_and_len >> 6)
    }

    #[inline]
    fn seq_len(self) -> u8 {
        self.kind_and_len & 0x3F
    }

    #[inline]
    fn seq_packed_u128(self) -> u128 {
        (self.seq_packed[0] as u128)
            | ((self.seq_packed[1] as u128) << 32)
            | ((self.seq_packed[2] as u128) << 64)
    }
}

/// Flat 24-byte (align 4) worker-local key avoiding nested per-gene `FxHashMap` slabs.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
struct FlatClipKey {
    gene_id: u32,
    key: ClipKey,
}

type SupportSideTable = Vec<Vec<(u32, u32)>>;

const SUPPORT_MULTI_FLAG: u32 = 1 << 31;
const SUPPORT_TOTAL_MASK: u32 = 0x7FFF_FFFF;
const SUPPORT_NO_SAMPLE: u32 = u32::MAX;

/// Compact 8-byte (align 4) clip/PAS cohort support counter:
/// - Single-sample observations (90–95%+ of keys) live completely inline with ZERO heap allocation:
///   `a = total` (bit 31 == 0), `b = sample_idx` (or `u32::MAX` when sample tracking is off).
/// - Multi-sample observations (`>= 2` distinct samples) set bit 31 in `a` (`total = a & 0x7FFF_FFFF`)
///   and store `side_idx = b` indexing a compact side-table `Vec<Vec<(u32, u32)>>`.
#[derive(Copy, Clone, Debug)]
struct ClipSupport {
    a: u32,
    b: u32,
}

impl Default for ClipSupport {
    #[inline]
    fn default() -> Self {
        Self {
            a: 0,
            b: SUPPORT_NO_SAMPLE,
        }
    }
}

enum SupportSamples<'a> {
    Empty,
    One([(u32, u32); 1]),
    Many(&'a [(u32, u32)]),
}

impl<'a> SupportSamples<'a> {
    #[inline]
    fn as_slice(&self) -> &[(u32, u32)] {
        match self {
            Self::Empty => &[],
            Self::One(arr) => arr,
            Self::Many(s) => s,
        }
    }
}

impl ClipSupport {
    #[inline]
    fn total(self) -> u32 {
        self.a & SUPPORT_TOTAL_MASK
    }

    #[inline]
    fn add_sample(
        &mut self,
        s_idx: u32,
        v: u32,
        track_sample: bool,
        side: &mut SupportSideTable,
    ) {
        if v == 0 {
            return;
        }
        let prev_tot = self.a & SUPPORT_TOTAL_MASK;
        let new_tot = prev_tot.saturating_add(v).min(SUPPORT_TOTAL_MASK);
        if !track_sample {
            self.a = new_tot;
            return;
        }
        if (self.a & SUPPORT_MULTI_FLAG) == 0 {
            if self.b == SUPPORT_NO_SAMPLE {
                self.a = new_tot;
                self.b = s_idx;
            } else if self.b == s_idx {
                self.a = new_tot;
            } else {
                let side_idx = side.len() as u32;
                side.push(vec![(self.b, prev_tot), (s_idx, v)]);
                self.a = SUPPORT_MULTI_FLAG | new_tot;
                self.b = side_idx;
            }
        } else {
            self.a = SUPPORT_MULTI_FLAG | new_tot;
            let list = &mut side[self.b as usize];
            if let Some(last) = list.last_mut() {
                if last.0 == s_idx {
                    last.1 = last.1.saturating_add(v);
                    return;
                }
            }
            list.push((s_idx, v));
        }
    }

    #[inline]
    fn samples<'a>(self, side: &'a [Vec<(u32, u32)>]) -> SupportSamples<'a> {
        if (self.a & SUPPORT_MULTI_FLAG) != 0 {
            SupportSamples::Many(&side[self.b as usize])
        } else if self.b == SUPPORT_NO_SAMPLE || self.a == 0 {
            SupportSamples::Empty
        } else {
            SupportSamples::One([(self.b, self.a)])
        }
    }
}

/// Per-worker flat clip map (`FlatClipKey` -> count), avoiding nested per-gene HashMap slabs.
type GeneClipMap = FxHashMap<FlatClipKey, u32>;
type GlobalGeneClipMap = FxHashMap<u32, FxHashMap<ClipKey, ClipSupport>>;
/// Per-worker flat de novo poly(A)-clip map: `(gene_id, 1-based cleavage coord) -> count`.
type GenePasMap = FxHashMap<(u32, u32), u32>;
/// Cohort-aggregated de novo poly(A)-clip support: `gene_id -> 1-based genomic cleavage coord -> support`.
type GlobalGenePasMap = FxHashMap<u32, FxHashMap<u32, ClipSupport>>;

const DISCOVER_SHARDS: usize = 64;
const WORKER_CLIP_FLUSH_THRESHOLD: usize = 65_536;
const WORKER_PAS_FLUSH_THRESHOLD: usize = 32_768;

#[derive(Default)]
struct DiscoverShard {
    clips: GlobalGeneClipMap,
    clip_side: SupportSideTable,
    pas: GlobalGenePasMap,
    pas_side: SupportSideTable,
    /// Genes touched during the current sample (populated when `min_frac > 0.0` so `anchor_anno_map`
    /// is updated identically once per sample without retaining a separate `sample_clips` copy).
    sample_touched_genes: FxHashSet<u32>,
    sample_touched_anchors: FxHashSet<(u32, u16, bool)>,
}

/// 64-way sharded global accumulator receiving bounded worker flushes directly, eliminating both
/// per-worker nested `FxHashMap` slabs and the 3-way `worker_outs` + `sample_clips` + `global_clips`
/// merge peak while remaining 100% bitwise-identical (integer addition in ascending `s_idx` order).
struct ShardedGlobalDiscover {
    shards: Vec<Mutex<DiscoverShard>>,
    track_clip_sample: bool,
    track_min_frac: bool,
}

impl ShardedGlobalDiscover {
    fn new(track_clip_sample: bool, track_min_frac: bool) -> Self {
        let mut shards = Vec::with_capacity(DISCOVER_SHARDS);
        for _ in 0..DISCOVER_SHARDS {
            shards.push(Mutex::new(DiscoverShard::default()));
        }
        Self {
            shards,
            track_clip_sample,
            track_min_frac,
        }
    }

    fn flush_clips(&self, s_idx: u32, local: &mut GeneClipMap) {
        if local.is_empty() {
            return;
        }
        let mut buckets: [Vec<(FlatClipKey, u32)>; DISCOVER_SHARDS] =
            std::array::from_fn(|_| Vec::new());
        for (fk, v) in local.drain() {
            buckets[(fk.gene_id as usize) & (DISCOVER_SHARDS - 1)].push((fk, v));
        }
        for (si, entries) in buckets.into_iter().enumerate() {
            if entries.is_empty() {
                continue;
            }
            let mut sh = self.shards[si].lock().unwrap_or_else(|e| e.into_inner());
            let DiscoverShard {
                clips,
                clip_side,
                sample_touched_genes,
                sample_touched_anchors,
                ..
            } = &mut *sh;
            for (fk, v) in entries {
                if self.track_min_frac {
                    sample_touched_genes.insert(fk.gene_id);
                    let knd = fk.key.kind();
                    if matches!(knd, ClipKind::BoundaryDonor | ClipKind::BoundaryAcceptor) {
                        sample_touched_anchors.insert((fk.gene_id, fk.key.node_id, knd.is_donor()));
                    }
                }
                let g_dst = clips.entry(fk.gene_id).or_default();
                let sup = g_dst.entry(fk.key).or_default();
                sup.add_sample(s_idx, v, self.track_clip_sample, clip_side);
            }
        }
    }

    fn flush_pas(&self, s_idx: u32, local_pas: &mut GenePasMap) {
        if local_pas.is_empty() {
            return;
        }
        let mut buckets: [Vec<(u32, u32, u32)>; DISCOVER_SHARDS] =
            std::array::from_fn(|_| Vec::new());
        for ((gid, pos), v) in local_pas.drain() {
            buckets[(gid as usize) & (DISCOVER_SHARDS - 1)].push((gid, pos, v));
        }
        for (si, entries) in buckets.into_iter().enumerate() {
            if entries.is_empty() {
                continue;
            }
            let mut sh = self.shards[si].lock().unwrap_or_else(|e| e.into_inner());
            let DiscoverShard { pas, pas_side, .. } = &mut *sh;
            for (gid, pos, v) in entries {
                let g_dst = pas.entry(gid).or_default();
                let sup = g_dst.entry(pos).or_default();
                sup.add_sample(s_idx, v, true, pas_side);
            }
        }
    }

    fn finish_sample_anchors(
        &self,
        idx: &MmapIndex,
        s_idx: u32,
        anchor_counters: &AnchorCounters,
        anchor_anno_map: &mut AnchorAnnoMap,
    ) {
        for shard_mu in &self.shards {
            let mut sh = shard_mu.lock().unwrap_or_else(|e| e.into_inner());
            if sh.sample_touched_genes.is_empty() && sh.sample_touched_anchors.is_empty() {
                continue;
            }
            let touched_genes = std::mem::take(&mut sh.sample_touched_genes);
            let mut touched_anchors = std::mem::take(&mut sh.sample_touched_anchors);
            for gid in touched_genes {
                let nodes = idx.gene_nodes(gid);
                for (ni, n) in nodes.iter().enumerate() {
                    if n.right_edge().is_donor() {
                        touched_anchors.insert((gid, ni as u16, true));
                    }
                    if n.left_edge().is_acceptor() {
                        touched_anchors.insert((gid, ni as u16, false));
                    }
                }
            }
            for (gid, nid, is_don) in touched_anchors {
                let anno_cnt = anchor_counters.get(idx, gid, nid, is_don);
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

    fn into_global(
        self,
    ) -> (
        GlobalGeneClipMap,
        SupportSideTable,
        GlobalGenePasMap,
        SupportSideTable,
    ) {
        let mut clips: GlobalGeneClipMap = FxHashMap::default();
        let mut clip_side: SupportSideTable = Vec::new();
        let mut pas: GlobalGenePasMap = FxHashMap::default();
        let mut pas_side: SupportSideTable = Vec::new();
        for shard_mu in self.shards {
            let sh = shard_mu.into_inner().unwrap_or_else(|e| e.into_inner());
            let c_base = clip_side.len() as u32;
            clip_side.extend(sh.clip_side);
            for (gid, mut cmap) in sh.clips {
                if c_base > 0 {
                    for sup in cmap.values_mut() {
                        if (sup.a & SUPPORT_MULTI_FLAG) != 0 {
                            sup.b += c_base;
                        }
                    }
                }
                clips.insert(gid, cmap);
            }
            let p_base = pas_side.len() as u32;
            pas_side.extend(sh.pas_side);
            for (gid, mut pmap) in sh.pas {
                if p_base > 0 {
                    for sup in pmap.values_mut() {
                        if (sup.a & SUPPORT_MULTI_FLAG) != 0 {
                            sup.b += p_base;
                        }
                    }
                }
                pas.insert(gid, pmap);
            }
        }
        (clips, clip_side, pas, pas_side)
    }
}
/// Maps `(gene_id, anchor_node_id, is_donor_side)` -> non-zero `(sample_idx, annotated_spliced_reads)`.
type AnchorAnnoMap = FxHashMap<(u32, u16, bool), Vec<(u32, u32)>>;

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

/// Construct the single-end Pass-1 discovery `AlignConfig` (`min_anno_overhang = 8`,
/// `min_score_frac = 0.05`, `max_decoy_candidates = 0`) for a resolved library strand mode.
pub fn build_discover_single_align_cfg(strand_mode: StrandMode, cfg: &DiscoverConfig) -> AlignConfig {
    build_discover_align_cfg(strand_mode, cfg)
}

/// Construct the paired-end `(align_cfg1, align_cfg2)` Pass-1 discovery configs (with mate-2
/// strand flipped automatically when `cfg.pair_is_rc` is true) for use with
/// [`observe_paired_outcome_for_discover`].
pub fn build_discover_paired_align_cfgs(
    strand_mode: StrandMode,
    cfg: &DiscoverConfig,
) -> (AlignConfig, AlignConfig) {
    let resolved = if strand_mode == StrandMode::Auto {
        StrandMode::Unstranded
    } else {
        strand_mode
    };
    let c1 = build_discover_align_cfg(resolved, cfg);
    let c2 = build_discover_align_cfg(mate2_strand_mode(resolved, cfg.pair_is_rc), cfg);
    (c1, c2)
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
    // When `cfg.adapter_rescue` is enabled (default), suppress raw-3' soft-clips matching
    // universal 3' adapters or 2-color poly-G tails so they never pollute Pass-1 clip maps.
    let skip_right_adapter = cfg.adapter_rescue
        && aln.read_is_sense
        && aln.soft_right >= cfg.min_clip
        && verify_oriented_3p_adapter_or_polyg(q_orient, true, aln.soft_left, aln.soft_right, None)
            .is_some();
    if aln.soft_right >= cfg.min_clip && !skip_right_adapter {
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
                            let key = ClipKey::new(
                                anchor_nid,
                                ClipKind::BoundaryDonor,
                                b_off as u16,
                                take as u8,
                                packed,
                            );
                            let entry = out
                                .entry(FlatClipKey {
                                    gene_id: aln.gene_id,
                                    key,
                                })
                                .or_insert(0);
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
                                let key = ClipKey::new(
                                    last_seg.node_id,
                                    ClipKind::MidExonDonor,
                                    cut as u16,
                                    take as u8,
                                    packed,
                                );
                                let entry = out
                                    .entry(FlatClipKey {
                                        gene_id: aln.gene_id,
                                        key,
                                    })
                                    .or_insert(0);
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
    let skip_left_adapter = cfg.adapter_rescue
        && !aln.read_is_sense
        && aln.soft_left >= cfg.min_clip
        && verify_oriented_3p_adapter_or_polyg(q_orient, false, aln.soft_left, aln.soft_right, None)
            .is_some();
    if aln.soft_left >= cfg.min_clip && !skip_left_adapter {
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
                        let key = ClipKey::new(
                            anchor_nid,
                            ClipKind::BoundaryAcceptor,
                            b_off as u16,
                            take as u8,
                            packed,
                        );
                        let entry = out
                            .entry(FlatClipKey {
                                gene_id: aln.gene_id,
                                key,
                            })
                            .or_insert(0);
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
                            let key = ClipKey::new(
                                first_seg.node_id,
                                ClipKind::MidExonAcceptor,
                                cut as u16,
                                take as u8,
                                packed,
                            );
                            let entry = out
                                .entry(FlatClipKey {
                                    gene_id: aln.gene_id,
                                    key,
                                })
                                .or_insert(0);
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

/// Check whether a 3' (right-side) transcript-oriented soft-clip is a genuine non-templated
/// poly(A) tail: `>= 6 bp`, strictly anchored by `AAAA` at index 0, and `>= 85%` `'A'` across
/// its leading `min(len, 18)` bases (with at least `6` `'A'`s).
#[inline]
fn is_polya_clip(clip: &[u8]) -> bool {
    if clip.len() < MIN_POLYA_CLIP as usize {
        return false;
    }
    if clip[0] != b'A' || clip[1] != b'A' || clip[2] != b'A' || clip[3] != b'A' {
        return false;
    }
    let check_len = clip.len().min(18);
    let a_cnt = clip[..check_len].iter().filter(|&&b| b == b'A').count();
    a_cnt >= MIN_POLYA_CLIP as usize && a_cnt * 100 >= check_len * 85
}

/// Inspect a uniquely mapped read alignment for a 3' non-templated poly(A) soft-clip and return
/// `Some((gene_id, cleavage_1based))` when valid (rejecting spliced overhangs into A-rich annotated
/// downstream exons that stop short of `min_anno_overhang`).
fn detect_polya_clip(
    idx: &MmapIndex,
    aln: &ReadAlignment,
    q_orient: &[u8],
    cfg: &DiscoverConfig,
) -> Option<(u32, u32)> {
    if aln.soft_right < MIN_POLYA_CLIP || aln.segs.is_empty() {
        return None;
    }
    let min_score = (cfg.min_anchor as i32) * 2;
    if aln.score < min_score {
        return None;
    }
    let aligned_read_bp: u32 = aln.segs.iter().map(|s| s.read_len).sum();
    let aligned_matches: u32 = aln.segs.iter().map(|s| s.matches).sum();
    if aligned_read_bp < cfg.min_anchor || aligned_matches * 100 < aligned_read_bp * 85 {
        return None;
    }
    let q_len = q_orient.len();
    let soft_r = aln.soft_right as usize;
    if soft_r >= q_len {
        return None;
    }
    let clip = &q_orient[q_len - soft_r..];
    if !is_polya_clip(clip) {
        return None;
    }

    let gene = &idx.genes()[aln.gene_id as usize];
    let nodes = idx.gene_nodes(aln.gene_id);
    let last_seg = *aln.segs.last().expect("non-empty segs");
    let node = nodes.get(last_seg.node_id as usize)?;
    let cut = last_seg.node_offset.saturating_add(last_seg.ref_len);
    if cut == 0 || cut > node.len {
        return None;
    }

    // H1: Reject short spliced overhangs (e.g. 6-7 bp < min_anno_overhang=8) at an annotated
    // splice donor (including 1..=4 bp contiguous spillover past an `LL` alt-5' donor) when the
    // clip matches the spliced continuation into an outgoing annotated downstream exon (extending
    // across contiguous split CSG nodes like 3 bp NAGNAG acceptors up to 18 bp).
    let is_pos = gene.is_pos_strand();
    let end_rem = node.len.saturating_sub(cut);
    let donor_check: Option<(u16, &[u8], &[u8])> = if node.right_edge().is_donor()
        && end_rem <= MAX_BOUNDARY_SLACK
    {
        let gene_seq = idx.gene_seq(aln.gene_id);
        let rem_start = node.gene_seq_offset.saturating_add(cut) as usize;
        let rem_end = node.gene_seq_offset.saturating_add(node.len) as usize;
        let rem_seq = if rem_end <= gene_seq.len() && rem_start <= rem_end {
            &gene_seq[rem_start..rem_end]
        } else {
            &[]
        };
        Some((last_seg.node_id, rem_seq, clip))
    } else if aln.segs.len() >= 2 {
        let prev_seg = aln.segs[aln.segs.len() - 2];
        let prev_node = &nodes[prev_seg.node_id as usize];
        let contiguous = if is_pos {
            prev_node.genomic_coord.saturating_add(prev_node.len) == node.genomic_coord
        } else {
            node.genomic_coord.saturating_add(node.len) == prev_node.genomic_coord
        };
        let spill = last_seg.read_len as usize;
        if last_seg.node_id == prev_seg.node_id + 1
            && contiguous
            && last_seg.node_offset == 0
            && last_seg.ref_len <= MAX_BOUNDARY_SLACK
            && prev_seg.node_offset.saturating_add(prev_seg.ref_len) == prev_node.len
            && prev_node.right_edge().is_donor()
            && soft_r + spill <= q_len
        {
            Some((prev_seg.node_id, &[], &q_orient[q_len - soft_r - spill..]))
        } else {
            None
        }
    } else {
        None
    };
    if let Some((donor_nid, rem_seq, eff_clip)) = donor_check {
        let gene_seq = idx.gene_seq(aln.gene_id);
        let jncs = idx.gene_anno_junctions(aln.gene_id);
        let j_start = jncs.partition_point(|j| j.src_node < donor_nid);
        let mut spliced_tail = [0u8; 18];
        for jnc in &jncs[j_start..] {
            if jnc.src_node != donor_nid {
                break;
            }
            let mut avail = 0usize;
            for &rb in rem_seq {
                if avail >= spliced_tail.len() {
                    break;
                }
                spliced_tail[avail] = rb.to_ascii_uppercase();
                avail += 1;
            }
            let mut cur_nid = jnc.dst_node as usize;
            while avail < spliced_tail.len() && cur_nid < nodes.len() {
                let dn = &nodes[cur_nid];
                let d_start = dn.gene_seq_offset as usize;
                let d_end = d_start.saturating_add(dn.len as usize).min(gene_seq.len());
                if d_end > d_start {
                    for &rb in &gene_seq[d_start..d_end] {
                        if avail >= spliced_tail.len() {
                            break;
                        }
                        spliced_tail[avail] = rb.to_ascii_uppercase();
                        avail += 1;
                    }
                }
                if cur_nid + 1 >= nodes.len() {
                    break;
                }
                let next_n = &nodes[cur_nid + 1];
                if next_n.left_edge().is_hard_edge() {
                    break;
                }
                let contiguous = if is_pos {
                    dn.genomic_coord.saturating_add(dn.len) == next_n.genomic_coord
                } else {
                    next_n.genomic_coord.saturating_add(next_n.len) == dn.genomic_coord
                };
                if !contiguous {
                    break;
                }
                cur_nid += 1;
            }
            if avail < MIN_POLYA_CLIP as usize {
                continue;
            }
            let cmp_len = eff_clip.len().min(avail).min(18);
            let mut mm = 0usize;
            for (&qb, &rb) in eff_clip[..cmp_len].iter().zip(spliced_tail[..cmp_len].iter()) {
                if qb != rb {
                    mm += 1;
                }
            }
            if mm <= 1 {
                return None;
            }
        }
    }

    let cleavage_g = if gene.is_pos_strand() {
        node.genomic_coord.saturating_add(cut - 1)
    } else {
        node.genomic_coord.saturating_add(node.len - cut)
    };
    if cleavage_g == 0 {
        return None;
    }
    Some((aln.gene_id, cleavage_g))
}

#[inline]
fn record_polya_hit(hit: (u32, u32), out: &mut GenePasMap) -> u64 {
    let entry = out.entry(hit).or_insert(0);
    *entry = entry.saturating_add(1);
    1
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

const STATE_FALLBACK: u8 = 0;
const STATE_PROVEN: u8 = 1;
const STATE_PROBE2: u8 = 2;

/// Whether the 2-window `verify_no_clip_slot` early-out is valid for `align_cfg`.
///
/// Exact modulo `max_gene_candidates` / `MAX_ANCHORS_PER_CAND` saturation in `align_single_read`
/// (where proving a near-full-length annotated match still suppresses spurious clips).
/// Requires `min_anno_overhang >= 7` so 1-bp terminal clips across annotated splice junctions
/// always satisfy `flank_matches_acceptor`/`flank_matches_donor` (`compared >= 7 => max_mm = 1`).
#[inline]
fn can_fast_no_clip(align_cfg: &AlignConfig) -> bool {
    has_standard_score_bounds(align_cfg)
        && align_cfg.match_score > 0
        && align_cfg.max_decoy_candidates == 0
        && align_cfg.max_gene_candidates >= 16
        && align_cfg.min_anno_overhang >= 7
}

#[inline]
fn strand_flags(mode: StrandMode) -> (bool, bool) {
    match mode {
        StrandMode::Unstranded | StrandMode::Auto => (true, true),
        StrandMode::ForwardFR => (true, false),
        StrandMode::ReverseRF => (false, true),
    }
}

#[inline]
fn no_clip_score_threshold(
    read_len: usize,
    eff_min_clip: u32,
    rescue_slack: i32,
    align_cfg: &AlignConfig,
) -> Option<i32> {
    let max_possible = (read_len as i32).checked_mul(align_cfg.match_score)?;
    let clip_drop = (eff_min_clip as i32).checked_mul(align_cfg.match_score)?;
    let thresh = max_possible - clip_drop + rescue_slack + 1;
    if thresh > max_possible {
        return None;
    }
    let floor = min_valid_score(read_len, align_cfg).max(align_cfg.min_score_abs);
    let eff = thresh.max(floor);
    if eff > max_possible {
        None
    } else {
        Some(eff)
    }
}

#[allow(clippy::too_many_arguments)]
fn process_single_fallback_mate(
    idx: &MmapIndex,
    raw_fb: &[u8],
    cfg_fb: &AlignConfig,
    raw_partner: &[u8],
    cfg_partner: &AlignConfig,
    cfg: &DiscoverConfig,
    min_len: usize,
    min_len_pas: usize,
    scratch: &mut AlignScratch,
    orient_buf: &mut Vec<u8>,
    local: &mut GeneClipMap,
    local_pas: &mut Option<&mut GenePasMap>,
) -> (u64, u64, u64) {
    if raw_fb.len() < cfg.min_anchor as usize {
        return (0, 0, 0);
    }
    let collect_pas = local_pas.is_some();
    let SingleAlignOutcome::Mapped(alns) = align_single_read(idx, raw_fb, cfg_fb, scratch) else {
        return (0, 0, 0);
    };
    let Some(best_raw) = alns.iter().max_by_key(|a| a.score) else {
        return (0, 0, 0);
    };
    let has_conflict = alns.len() > 1
        && alns.iter().any(|a| {
            a.gene_id != best_raw.gene_id
                || (a.score == best_raw.score && a.read_is_sense != best_raw.read_is_sense)
        });
    let (best, was_rescued) = if !has_conflict {
        (best_raw, false)
    } else {
        let needs_mate_hint = alns.iter().any(|a| {
            best_raw.score - a.score <= 8
                && ((raw_fb.len() >= min_len
                    && (a.soft_left >= cfg.min_clip || a.soft_right >= cfg.min_clip))
                    || (collect_pas
                        && raw_fb.len() >= min_len_pas
                        && a.soft_right >= MIN_POLYA_CLIP))
        });
        if !needs_mate_hint {
            return (0, 0, 0);
        }
        let mate_hint = if raw_partner.len() >= cfg.min_anchor as usize {
            match align_single_read(idx, raw_partner, cfg_partner, scratch) {
                SingleAlignOutcome::Mapped(partner_alns) => {
                    unique_gene_of(idx, &partner_alns, cfg)
                }
                _ => None,
            }
        } else {
            None
        };
        let Some(sel) = select_alignment_with_mate_hint(idx, &alns, mate_hint, cfg) else {
            return (0, 0, 0);
        };
        sel
    };

    let has_sj_clip = raw_fb.len() >= min_len
        && (best.soft_left >= cfg.min_clip || best.soft_right >= cfg.min_clip);
    let has_pas_clip = collect_pas
        && raw_fb.len() >= min_len_pas
        && best.soft_right >= MIN_POLYA_CLIP;
    if !has_sj_clip && !has_pas_clip {
        return (0, 0, 0);
    }
    orient_buf.clear();
    if best.read_is_sense {
        append_normalized(raw_fb, orient_buf);
    } else {
        append_revcomp_normalized(raw_fb, orient_buf);
    }
    let mut clips = 0u64;
    let mut rescued = 0u64;
    let mut pas_clips = 0u64;
    if has_sj_clip {
        let added = extract_boundary_clips(idx, best, orient_buf, cfg, local);
        clips += added;
        if was_rescued {
            rescued += added;
        }
    }
    if has_pas_clip {
        if let Some(pas_out) = local_pas.as_deref_mut() {
            if let Some(hit) = detect_polya_clip(idx, best, orient_buf, cfg) {
                pas_clips += record_polya_hit(hit, pas_out);
            }
        }
    }
    (clips, rescued, pas_clips)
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
    mut local_pas: Option<&mut GenePasMap>,
    anchor_anno: Option<&AnchorCounters>,
) -> (u64, u64, u64) {
    let mut clips = 0u64;
    let mut pas_clips = 0u64;
    let n = chunk.len();
    let eff_min_clip = if local_pas.is_some() {
        cfg.min_clip.min(MIN_POLYA_CLIP)
    } else {
        cfg.min_clip
    };
    let min_len_eff = (cfg.min_anchor + eff_min_clip) as usize;

    let use_fast = anchor_anno.is_none() && can_fast_no_clip(align_cfg);
    if !use_fast {
        for i in 0..n {
            let raw = chunk.seq(i);
            if raw.len() < min_len_eff {
                continue;
            }
            let outcome = align_single_read(idx, raw, align_cfg, scratch);
            let SingleAlignOutcome::Mapped(alns) = outcome else {
                continue;
            };
            let Some(best) = alns.iter().max_by_key(|a| a.score) else {
                continue;
            };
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
            let has_sj_clip = best.soft_left >= cfg.min_clip || best.soft_right >= cfg.min_clip;
            let has_pas_clip = local_pas.is_some() && best.soft_right >= MIN_POLYA_CLIP;
            if !has_sj_clip && !has_pas_clip {
                continue;
            }
            orient_buf.clear();
            if best.read_is_sense {
                append_normalized(raw, orient_buf);
            } else {
                append_revcomp_normalized(raw, orient_buf);
            }
            if has_sj_clip {
                clips += extract_boundary_clips(idx, best, orient_buf, cfg, local);
            }
            if has_pas_clip {
                if let Some(ref mut pas_out) = local_pas {
                    if let Some(hit) = detect_polya_clip(idx, best, orient_buf, cfg) {
                        pas_clips += record_polya_hit(hit, pas_out);
                    }
                }
            }
        }
        return (n as u64, clips, pas_clips);
    }

    let h = idx.header();
    let k = h.minimizer_k as usize;
    let w = h.minimizer_w as usize;
    let k32 = k as u32;
    let win_len = w + k - 1;
    let hash_bits = idx.hash_bits();
    let min_table = idx.minimizer_table();
    let (allow_s, allow_a) = strand_flags(align_cfg.strand_mode);

    let dummy_min = ReadMinimizer {
        hash: 0,
        pos: 0,
        is_rc: false,
    };
    let mut state = [STATE_FALLBACK; LOOKUP_BATCH];
    let mut thresh_arr = [0i32; LOOKUP_BATCH];
    let mut probe_mins = [dummy_min; LOOKUP_BATCH];
    let mut probe_idx = [0u8; LOOKUP_BATCH];
    let mut raw_slots = [0u64; LOOKUP_BATCH];
    let mut hit_orig = [0u8; LOOKUP_BATCH];

    let mut base = 0usize;
    while base < n {
        let m = (n - base).min(LOOKUP_BATCH);
        let mut n_p1 = 0usize;
        for j in 0..m {
            let raw = chunk.seq(base + j);
            if raw.len() < min_len_eff {
                state[j] = STATE_PROVEN;
                continue;
            }
            if raw.len() < win_len || !is_clean_upper_acgt(raw) {
                state[j] = STATE_FALLBACK;
                continue;
            }
            let Some(th) = no_clip_score_threshold(raw.len(), eff_min_clip, 0, align_cfg) else {
                state[j] = STATE_FALLBACK;
                continue;
            };
            thresh_arr[j] = th;
            let p1 = (raw.len() - win_len) / 3;
            probe_mins[n_p1] = extract_window_minimizer_clean(raw, p1, k, w, hash_bits);
            probe_idx[n_p1] = j as u8;
            n_p1 += 1;
            state[j] = STATE_PROBE2;
        }

        if n_p1 > 0 {
            let (n_hits, _) = lookup_minimizer_batch(
                &min_table,
                &probe_mins[..n_p1],
                &[],
                &mut raw_slots,
                &mut hit_orig,
            );
            for hi in 0..n_hits {
                let pi = hit_orig[hi] as usize;
                let j = probe_idx[pi] as usize;
                let raw = chunk.seq(base + j);
                match verify_no_clip_slot(
                    idx,
                    raw,
                    probe_mins[pi],
                    raw_slots[hi],
                    k32,
                    allow_s,
                    allow_a,
                    thresh_arr[j],
                    align_cfg,
                    &mut scratch.rc_norm,
                    &mut scratch.work,
                ) {
                    NoClipProbeResult::Proven => state[j] = STATE_PROVEN,
                    NoClipProbeResult::DefiniteFail => state[j] = STATE_FALLBACK,
                    NoClipProbeResult::TryNextWindow => {}
                }
            }
        }

        let mut n_p2 = 0usize;
        for (j, st) in state.iter_mut().enumerate().take(m) {
            if *st != STATE_PROBE2 {
                continue;
            }
            *st = STATE_FALLBACK;
            let raw = chunk.seq(base + j);
            let p1 = (raw.len() - win_len) / 3;
            let p2 = if raw.len() >= 2 * win_len {
                (p1 + win_len).min(raw.len() - win_len)
            } else {
                raw.len() - win_len
            };
            if p2 == p1 {
                continue;
            }
            probe_mins[n_p2] = extract_window_minimizer_clean(raw, p2, k, w, hash_bits);
            probe_idx[n_p2] = j as u8;
            n_p2 += 1;
        }

        if n_p2 > 0 {
            let (n_hits, _) = lookup_minimizer_batch(
                &min_table,
                &probe_mins[..n_p2],
                &[],
                &mut raw_slots,
                &mut hit_orig,
            );
            for hi in 0..n_hits {
                let pi = hit_orig[hi] as usize;
                let j = probe_idx[pi] as usize;
                let raw = chunk.seq(base + j);
                if verify_no_clip_slot(
                    idx,
                    raw,
                    probe_mins[pi],
                    raw_slots[hi],
                    k32,
                    allow_s,
                    allow_a,
                    thresh_arr[j],
                    align_cfg,
                    &mut scratch.rc_norm,
                    &mut scratch.work,
                ) == NoClipProbeResult::Proven
                {
                    state[j] = STATE_PROVEN;
                }
            }
        }

        for (j, &st) in state.iter().enumerate().take(m) {
            if st == STATE_PROVEN {
                continue;
            }
            let raw = chunk.seq(base + j);
            let outcome = align_single_read(idx, raw, align_cfg, scratch);
            let SingleAlignOutcome::Mapped(alns) = outcome else {
                continue;
            };
            let Some(best) = alns.iter().max_by_key(|a| a.score) else {
                continue;
            };
            if alns.len() > 1
                && alns.iter().any(|a| {
                    a.gene_id != best.gene_id
                        || (a.score == best.score && a.read_is_sense != best.read_is_sense)
                })
            {
                continue;
            }
            let has_sj_clip = best.soft_left >= cfg.min_clip || best.soft_right >= cfg.min_clip;
            let has_pas_clip = local_pas.is_some() && best.soft_right >= MIN_POLYA_CLIP;
            if !has_sj_clip && !has_pas_clip {
                continue;
            }
            orient_buf.clear();
            if best.read_is_sense {
                append_normalized(raw, orient_buf);
            } else {
                append_revcomp_normalized(raw, orient_buf);
            }
            if has_sj_clip {
                clips += extract_boundary_clips(idx, best, orient_buf, cfg, local);
            }
            if has_pas_clip {
                if let Some(ref mut pas_out) = local_pas {
                    if let Some(hit) = detect_polya_clip(idx, best, orient_buf, cfg) {
                        pas_clips += record_polya_hit(hit, pas_out);
                    }
                }
            }
        }

        base += m;
    }

    (n as u64, clips, pas_clips)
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
    mut local_pas: Option<&mut GenePasMap>,
    anchor_anno: Option<&AnchorCounters>,
) -> (u64, u64, u64, u64) {
    let mut clips = 0u64;
    let mut rescued = 0u64;
    let mut pas_clips = 0u64;
    let n = c1.len().min(c2.len());
    let min_len = (cfg.min_anchor + cfg.min_clip) as usize;
    let min_len_pas = (cfg.min_anchor + MIN_POLYA_CLIP) as usize;
    let eff_min_clip = if local_pas.is_some() {
        cfg.min_clip.min(MIN_POLYA_CLIP)
    } else {
        cfg.min_clip
    };
    let min_len_eff = (cfg.min_anchor + eff_min_clip) as usize;

    let use_fast =
        anchor_anno.is_none() && can_fast_no_clip(cfg1) && can_fast_no_clip(cfg2);
    if !use_fast {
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

            let mut seen_pair_pas: Option<(u32, u32)> = None;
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
                let has_sj_clip = raw.len() >= min_len
                    && (best.soft_left >= cfg.min_clip || best.soft_right >= cfg.min_clip);
                let has_pas_clip = local_pas.is_some()
                    && raw.len() >= min_len_pas
                    && best.soft_right >= MIN_POLYA_CLIP;
                if !has_sj_clip && !has_pas_clip {
                    continue;
                }
                orient_buf.clear();
                if best.read_is_sense {
                    append_normalized(raw, orient_buf);
                } else {
                    append_revcomp_normalized(raw, orient_buf);
                }
                if has_sj_clip {
                    let added = extract_boundary_clips(idx, best, orient_buf, cfg, local);
                    clips += added;
                    if was_rescued {
                        rescued += added;
                    }
                }
                if has_pas_clip {
                    if let Some(ref mut pas_out) = local_pas {
                        if let Some(hit) = detect_polya_clip(idx, best, orient_buf, cfg) {
                            if !seen_pair_pas.is_some_and(|(g, p)| {
                                g == hit.0 && p.abs_diff(hit.1) <= PAS_CLUSTER_WINDOW
                            }) {
                                seen_pair_pas = Some(hit);
                                pas_clips += record_polya_hit(hit, pas_out);
                            }
                        }
                    }
                }
            }
        }
        return ((n as u64) * 2, clips, rescued, pas_clips);
    }

    const STRIP_PAIRS: usize = LOOKUP_BATCH / 2;
    let h = idx.header();
    let k = h.minimizer_k as usize;
    let w = h.minimizer_w as usize;
    let k32 = k as u32;
    let win_len = w + k - 1;
    let hash_bits = idx.hash_bits();
    let min_table = idx.minimizer_table();
    let (allow_s1, allow_a1) = strand_flags(cfg1.strand_mode);
    let (allow_s2, allow_a2) = strand_flags(cfg2.strand_mode);
    // Probe a second disjoint window only when the threshold allows >=1 mismatch (e.g. SJ-only),
    // where a single SNP can fall inside Window 1; for exact-only thresholds (e.g. `--pas-out`),
    // Window 1 already catches ~98% of provable exact reads and skipping Window 2 avoids ~40%
    // wasted table lookups on non-exact/unmapped mates.
    let do_probe2 = (eff_min_clip as i32) * cfg1.match_score - 8
        > (cfg1.match_score - cfg1.mismatch_penalty);

    let dummy_min = ReadMinimizer {
        hash: 0,
        pos: 0,
        is_rc: false,
    };
    let mut state = [STATE_FALLBACK; LOOKUP_BATCH];
    let mut thresh_arr = [0i32; LOOKUP_BATCH];
    let mut probe_mins = [dummy_min; LOOKUP_BATCH];
    let mut probe_slot = [0u8; LOOKUP_BATCH];
    let mut raw_slots = [0u64; LOOKUP_BATCH];
    let mut hit_orig = [0u8; LOOKUP_BATCH];

    let mut base = 0usize;
    while base < n {
        let m = (n - base).min(STRIP_PAIRS);
        let mut n_p1 = 0usize;
        let next_state_p1 = if do_probe2 {
            STATE_PROBE2
        } else {
            STATE_FALLBACK
        };
        for j in 0..m {
            let r1 = c1.seq(base + j);
            let s1 = j << 1;
            if r1.len() < min_len_eff {
                state[s1] = STATE_PROVEN;
            } else if r1.len() < win_len || !is_clean_upper_acgt(r1) {
                state[s1] = STATE_FALLBACK;
            } else if let Some(th) = no_clip_score_threshold(r1.len(), eff_min_clip, 8, cfg1) {
                thresh_arr[s1] = th;
                let p1 = (r1.len() - win_len) / 3;
                probe_mins[n_p1] = extract_window_minimizer_clean(r1, p1, k, w, hash_bits);
                probe_slot[n_p1] = s1 as u8;
                n_p1 += 1;
                state[s1] = next_state_p1;
            } else {
                state[s1] = STATE_FALLBACK;
            }

            let r2 = c2.seq(base + j);
            let s2 = s1 | 1;
            if r2.len() < min_len_eff {
                state[s2] = STATE_PROVEN;
            } else if r2.len() < win_len || !is_clean_upper_acgt(r2) {
                state[s2] = STATE_FALLBACK;
            } else if let Some(th) = no_clip_score_threshold(r2.len(), eff_min_clip, 8, cfg2) {
                thresh_arr[s2] = th;
                let p1 = (r2.len() - win_len) / 3;
                probe_mins[n_p1] = extract_window_minimizer_clean(r2, p1, k, w, hash_bits);
                probe_slot[n_p1] = s2 as u8;
                n_p1 += 1;
                state[s2] = next_state_p1;
            } else {
                state[s2] = STATE_FALLBACK;
            }
        }

        if n_p1 > 0 {
            let (n_hits, _) = lookup_minimizer_batch(
                &min_table,
                &probe_mins[..n_p1],
                &[],
                &mut raw_slots,
                &mut hit_orig,
            );
            for hi in 0..n_hits {
                let pi = hit_orig[hi] as usize;
                let ms = probe_slot[pi] as usize;
                let pair_idx = base + (ms >> 1);
                let is_m2 = (ms & 1) != 0;
                let (raw, acfg, allow_s, allow_a) = if is_m2 {
                    (c2.seq(pair_idx), cfg2, allow_s2, allow_a2)
                } else {
                    (c1.seq(pair_idx), cfg1, allow_s1, allow_a1)
                };
                match verify_no_clip_slot(
                    idx,
                    raw,
                    probe_mins[pi],
                    raw_slots[hi],
                    k32,
                    allow_s,
                    allow_a,
                    thresh_arr[ms],
                    acfg,
                    &mut scratch.rc_norm,
                    &mut scratch.work,
                ) {
                    NoClipProbeResult::Proven => state[ms] = STATE_PROVEN,
                    NoClipProbeResult::DefiniteFail => state[ms] = STATE_FALLBACK,
                    NoClipProbeResult::TryNextWindow => {}
                }
            }
        }

        if do_probe2 {
            let mut n_p2 = 0usize;
            for (ms, st) in state.iter_mut().enumerate().take(m << 1) {
                if *st != STATE_PROBE2 {
                    continue;
                }
                *st = STATE_FALLBACK;
                let pair_idx = base + (ms >> 1);
                let raw = if (ms & 1) != 0 {
                    c2.seq(pair_idx)
                } else {
                    c1.seq(pair_idx)
                };
                let p1 = (raw.len() - win_len) / 3;
                let p2 = if raw.len() >= 2 * win_len {
                    (p1 + win_len).min(raw.len() - win_len)
                } else {
                    raw.len() - win_len
                };
                if p2 == p1 {
                    continue;
                }
                probe_mins[n_p2] = extract_window_minimizer_clean(raw, p2, k, w, hash_bits);
                probe_slot[n_p2] = ms as u8;
                n_p2 += 1;
            }

            if n_p2 > 0 {
                let (n_hits, _) = lookup_minimizer_batch(
                    &min_table,
                    &probe_mins[..n_p2],
                    &[],
                    &mut raw_slots,
                    &mut hit_orig,
                );
                for hi in 0..n_hits {
                    let pi = hit_orig[hi] as usize;
                    let ms = probe_slot[pi] as usize;
                    let pair_idx = base + (ms >> 1);
                    let is_m2 = (ms & 1) != 0;
                    let (raw, acfg, allow_s, allow_a) = if is_m2 {
                        (c2.seq(pair_idx), cfg2, allow_s2, allow_a2)
                    } else {
                        (c1.seq(pair_idx), cfg1, allow_s1, allow_a1)
                    };
                    if verify_no_clip_slot(
                        idx,
                        raw,
                        probe_mins[pi],
                        raw_slots[hi],
                        k32,
                        allow_s,
                        allow_a,
                        thresh_arr[ms],
                        acfg,
                        &mut scratch.rc_norm,
                        &mut scratch.work,
                    ) == NoClipProbeResult::Proven
                    {
                        state[ms] = STATE_PROVEN;
                    }
                }
            }
        }

        for j in 0..m {
            let p1_ok = state[j << 1] == STATE_PROVEN;
            let p2_ok = state[(j << 1) | 1] == STATE_PROVEN;
            match (p1_ok, p2_ok) {
                (true, true) => {}
                (true, false) => {
                    let raw1 = c1.seq(base + j);
                    let raw2 = c2.seq(base + j);
                    let (cl, rs, pa) = process_single_fallback_mate(
                        idx,
                        raw2,
                        cfg2,
                        raw1,
                        cfg1,
                        cfg,
                        min_len,
                        min_len_pas,
                        scratch,
                        orient_buf,
                        local,
                        &mut local_pas,
                    );
                    clips += cl;
                    rescued += rs;
                    pas_clips += pa;
                }
                (false, true) => {
                    let raw1 = c1.seq(base + j);
                    let raw2 = c2.seq(base + j);
                    let (cl, rs, pa) = process_single_fallback_mate(
                        idx,
                        raw1,
                        cfg1,
                        raw2,
                        cfg2,
                        cfg,
                        min_len,
                        min_len_pas,
                        scratch,
                        orient_buf,
                        local,
                        &mut local_pas,
                    );
                    clips += cl;
                    rescued += rs;
                    pas_clips += pa;
                }
                (false, false) => {
                    let raw1 = c1.seq(base + j);
                    let raw2 = c2.seq(base + j);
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

                    let mut seen_pair_pas: Option<(u32, u32)> = None;
                    for (raw, outcome, mate_hint) in [(raw1, &o1, u2), (raw2, &o2, u1)] {
                        let SingleAlignOutcome::Mapped(alns) = outcome else {
                            continue;
                        };
                        let Some((best, was_rescued)) =
                            select_alignment_with_mate_hint(idx, alns, mate_hint, cfg)
                        else {
                            continue;
                        };
                        let has_sj_clip = raw.len() >= min_len
                            && (best.soft_left >= cfg.min_clip || best.soft_right >= cfg.min_clip);
                        let has_pas_clip = local_pas.is_some()
                            && raw.len() >= min_len_pas
                            && best.soft_right >= MIN_POLYA_CLIP;
                        if !has_sj_clip && !has_pas_clip {
                            continue;
                        }
                        orient_buf.clear();
                        if best.read_is_sense {
                            append_normalized(raw, orient_buf);
                        } else {
                            append_revcomp_normalized(raw, orient_buf);
                        }
                        if has_sj_clip {
                            let added = extract_boundary_clips(idx, best, orient_buf, cfg, local);
                            clips += added;
                            if was_rescued {
                                rescued += added;
                            }
                        }
                        if has_pas_clip {
                            if let Some(ref mut pas_out) = local_pas {
                                if let Some(hit) = detect_polya_clip(idx, best, orient_buf, cfg) {
                                    if !seen_pair_pas.is_some_and(|(g, p)| {
                                        g == hit.0 && p.abs_diff(hit.1) <= PAS_CLUSTER_WINDOW
                                    }) {
                                        seen_pair_pas = Some(hit);
                                        pas_clips += record_polya_hit(hit, pas_out);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        base += m;
    }

    ((n as u64) * 2, clips, rescued, pas_clips)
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

#[allow(clippy::too_many_arguments)]
fn scan_paired_fastq_files(
    idx: &MmapIndex,
    p1: &Path,
    p2: &Path,
    mut strand_mode: StrandMode,
    cfg: &DiscoverConfig,
    s_idx: u32,
    global: &ShardedGlobalDiscover,
    collect_pas: bool,
    anchor_anno: Option<&AnchorCounters>,
) -> Result<(u64, u64, u64, u64, StrandMode)> {
    let chunk_size = cfg.chunk_size.max(1);
    let n_workers = rayon::current_num_threads().max(1);
    let chan_cap = (n_workers / 2).clamp(3, 6).min(cfg.chunks_per_wave.max(3));
    let free_cap = chan_cap + 4;

    let (tx_free1, rx_free1) = mpsc::sync_channel::<FastqChunk>(free_cap);
    let (tx_free2, rx_free2) = mpsc::sync_channel::<FastqChunk>(free_cap);
    let (tx_pair, pair_rx) = mpsc::sync_channel::<Result<(FastqChunk, FastqChunk)>>(chan_cap);
    let t1 = spawn_core_paired_fastq_reader(
        p1.to_path_buf(),
        Some(p2.to_path_buf()),
        cfg.force_gz,
        chunk_size,
        tx_pair,
        rx_free1,
        rx_free2,
    );

    let mut initial_buf: VecDeque<(FastqChunk, FastqChunk)> = VecDeque::new();
    let mut initial_eof = false;
    if strand_mode == StrandMode::Auto {
        let mut probed = 0usize;
        let max_chunks = cfg.chunks_per_wave.max(1);
        while initial_buf.len() < max_chunks && probed < AUTO_STRAND_PROBE_LIMIT {
            match pair_rx.recv().ok() {
                Some(Ok((c1, c2))) => {
                    probed += c1.len();
                    initial_buf.push_back((c1, c2));
                }
                Some(Err(e)) => {
                    drop(pair_rx);
                    drop(tx_free1);
                    drop(tx_free2);
                    if t1.join().is_err() {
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
            drop(pair_rx);
            drop(tx_free1);
            drop(tx_free2);
            if t1.join().is_err() {
                return Err(LangurError::InvalidParam(
                    "paired FASTQ reader thread panicked".into(),
                ));
            }
            return Ok((0, 0, 0, 0, strand_mode));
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
        rx: Option<mpsc::Receiver<Result<(FastqChunk, FastqChunk)>>>,
        eof: bool,
    }
    let stream_mu = Mutex::new(PairStream {
        initial: initial_buf,
        rx: if initial_eof { None } else { Some(pair_rx) },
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
                st.rx = None;
                st.initial.clear();
            }
        }
    }

    let worker_outs: Vec<(u64, u64, u64, u64)> = (0..n_workers)
        .into_par_iter()
        .map(|_| {
            let _abort_guard = AbortPairOnPanic {
                stop_flag: &stop_flag,
                stream_mu: &stream_mu,
            };
            let mut scratch = AlignScratch::new(&cfg1);
            let mut orient_buf = Vec::with_capacity(256);
            let mut local = GeneClipMap::default();
            let mut local_pas = if collect_pas {
                Some(GenePasMap::default())
            } else {
                None
            };
            let mut nm = 0u64;
            let mut nc = 0u64;
            let mut nr = 0u64;
            let mut np = 0u64;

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
                    } else if let Some(ref rx) = st.rx {
                        match rx.recv().ok() {
                            Some(Ok(pair)) => Some(pair),
                            Some(Err(e)) => {
                                let mut fe = first_err.lock().unwrap_or_else(|x| x.into_inner());
                                if fe.is_none() {
                                    *fe = Some(e);
                                }
                                stop_flag.store(true, Ordering::Release);
                                st.eof = true;
                                st.rx = None;
                                None
                            }
                            None => {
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
                let Some((c1, c2)) = next_item else {
                    break;
                };
                let (m, cl, rs, pa) = process_paired_chunk_for_clips(
                    idx,
                    &c1,
                    &c2,
                    &cfg1,
                    &cfg2,
                    cfg,
                    &mut scratch,
                    &mut orient_buf,
                    &mut local,
                    local_pas.as_mut(),
                    anchor_anno,
                );
                nm += m;
                nc += cl;
                nr += rs;
                np += pa;
                let _ = tx_free1.try_send(c1);
                let _ = tx_free2.try_send(c2);
                if local.len() >= WORKER_CLIP_FLUSH_THRESHOLD {
                    global.flush_clips(s_idx, &mut local);
                }
                if let Some(ref mut lp) = local_pas {
                    if lp.len() >= WORKER_PAS_FLUSH_THRESHOLD {
                        global.flush_pas(s_idx, lp);
                    }
                }
            }

            global.flush_clips(s_idx, &mut local);
            if let Some(ref mut lp) = local_pas {
                global.flush_pas(s_idx, lp);
            }
            (nm, nc, nr, np)
        })
        .collect();

    drop(stream_mu);
    drop(tx_free1);
    drop(tx_free2);
    if t1.join().is_err() {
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
    let mut total_pas = 0u64;
    for (nm, nc, nr, np) in worker_outs {
        total_mates += nm;
        total_clips += nc;
        total_rescued += nr;
        total_pas += np;
    }

    Ok((total_mates, total_clips, total_rescued, total_pas, strand_mode))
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

#[allow(clippy::too_many_arguments)]
fn scan_fastq_file(
    idx: &MmapIndex,
    path: &Path,
    mut strand_mode: StrandMode,
    cfg: &DiscoverConfig,
    s_idx: u32,
    global: &ShardedGlobalDiscover,
    collect_pas: bool,
    anchor_anno: Option<&AnchorCounters>,
) -> Result<(u64, u64, u64, StrandMode)> {
    let chunk_size = cfg.chunk_size.max(1);
    let n_workers = rayon::current_num_threads().max(1);
    let chan_cap = (n_workers / 2).clamp(3, 6).min(cfg.chunks_per_wave.max(3));
    let free_cap = chan_cap + 4;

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
            return Ok((0, 0, 0, strand_mode));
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

    let worker_outs: Vec<(u64, u64, u64)> = (0..n_workers)
        .into_par_iter()
        .map(|_| {
            let _abort_guard = AbortSingleOnPanic {
                stop_flag: &stop_flag,
                stream_mu: &stream_mu,
            };
            let mut scratch = AlignScratch::new(&align_cfg);
            let mut orient_buf = Vec::with_capacity(256);
            let mut local = GeneClipMap::default();
            let mut local_pas = if collect_pas {
                Some(GenePasMap::default())
            } else {
                None
            };
            let mut nr = 0u64;
            let mut nc = 0u64;
            let mut np = 0u64;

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
                let (r, cl, pa) = process_chunk_for_clips(
                    idx,
                    &chunk,
                    &align_cfg,
                    cfg,
                    &mut scratch,
                    &mut orient_buf,
                    &mut local,
                    local_pas.as_mut(),
                    anchor_anno,
                );
                nr += r;
                nc += cl;
                np += pa;
                let _ = tx_free.try_send(chunk);
                if local.len() >= WORKER_CLIP_FLUSH_THRESHOLD {
                    global.flush_clips(s_idx, &mut local);
                }
                if let Some(ref mut lp) = local_pas {
                    if lp.len() >= WORKER_PAS_FLUSH_THRESHOLD {
                        global.flush_pas(s_idx, lp);
                    }
                }
            }

            global.flush_clips(s_idx, &mut local);
            if let Some(ref mut lp) = local_pas {
                global.flush_pas(s_idx, lp);
            }
            (nr, nc, np)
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
    let mut total_pas = 0u64;
    for (nr, nc, np) in worker_outs {
        total_reads += nr;
        total_clips += nc;
        total_pas += np;
    }

    Ok((total_reads, total_clips, total_pas, strand_mode))
}

fn open_fasta_reader(path: &Path) -> Result<StreamingFastaReader> {
    StreamingFastaReader::open(path)
}

/// Lookup table mapping raw FASTA ASCII byte -> uppercase normalized (`A/C/G/T/N`),
/// with bit 7 (`0x80`) set on unexpected structural bytes (`\n`, `\r`, `>`) so `.fai`
/// line-wrapping mismatches are detected branchlessly during sequence extraction.
/// Among valid outputs (`A=0x41, C=0x43, G=0x47, T=0x54, N=0x4E`), only `N` has bit 3 (`0x08`) set.
const FAI_NORM_LUT: [u8; 256] = {
    let mut lut = [b'N'; 256];
    lut[b'A' as usize] = b'A';
    lut[b'a' as usize] = b'A';
    lut[b'C' as usize] = b'C';
    lut[b'c' as usize] = b'C';
    lut[b'G' as usize] = b'G';
    lut[b'g' as usize] = b'G';
    lut[b'T' as usize] = b'T';
    lut[b't' as usize] = b'T';
    lut[b'U' as usize] = b'T';
    lut[b'u' as usize] = b'T';
    lut[b'\n' as usize] = 0x80;
    lut[b'\r' as usize] = 0x80;
    lut[b'>' as usize] = 0x80;
    lut
};

/// Lookup table mapping raw FASTA ASCII byte -> uppercase reverse-complemented (`A/C/G/T/N`),
/// with bit 7 (`0x80`) set on unexpected structural bytes (`\n`, `\r`, `>`).
const FAI_RC_NORM_LUT: [u8; 256] = {
    let mut lut = [b'N'; 256];
    lut[b'A' as usize] = b'T';
    lut[b'a' as usize] = b'T';
    lut[b'C' as usize] = b'G';
    lut[b'c' as usize] = b'G';
    lut[b'G' as usize] = b'C';
    lut[b'g' as usize] = b'C';
    lut[b'T' as usize] = b'A';
    lut[b't' as usize] = b'A';
    lut[b'U' as usize] = b'A';
    lut[b'u' as usize] = b'A';
    lut[b'\n' as usize] = 0x80;
    lut[b'\r' as usize] = 0x80;
    lut[b'>' as usize] = 0x80;
    lut
};

#[derive(Clone, Copy)]
pub(crate) struct FaiEntry {
    pub(crate) length: u64,
    offset: u64,
    line_bases: u64,
    line_width: u64,
    end_byte: u64,
}

fn fai_end_byte(length: u64, offset: u64, line_bases: u64, line_width: u64) -> Option<u64> {
    if length == 0 {
        return Some(offset);
    }
    if line_bases == 0
        || line_width < line_bases
        || line_width - line_bases > 2
        || (length > line_bases && line_width == line_bases)
    {
        return None;
    }
    let full_lines = length / line_bases;
    let rem = length % line_bases;
    if rem == 0 {
        offset
            .checked_add((full_lines - 1).checked_mul(line_width)?)?
            .checked_add(line_bases)
    } else {
        offset
            .checked_add(full_lines.checked_mul(line_width)?)?
            .checked_add(rem)
    }
}

fn fai_span_byte_range(entry: &FaiEntry, start0: usize, end0: usize) -> Option<(u64, usize)> {
    if start0 >= end0 || (end0 as u64) > entry.length || entry.line_bases == 0 {
        return None;
    }
    let s0 = start0 as u64;
    let last = (end0 - 1) as u64;
    let file_start = entry
        .offset
        .checked_add((s0 / entry.line_bases).checked_mul(entry.line_width)?)?
        .checked_add(s0 % entry.line_bases)?;
    let file_end = entry
        .offset
        .checked_add((last / entry.line_bases).checked_mul(entry.line_width)?)?
        .checked_add(last % entry.line_bases)?
        .checked_add(1)?;
    let raw_len = usize::try_from(file_end.checked_sub(file_start)?).ok()?;
    Some((file_start, raw_len))
}

pub(crate) fn try_load_validated_fai<V>(
    fasta_path: &Path,
    by_chrom: &FxHashMap<String, V>,
) -> Option<FxHashMap<String, FaiEntry>> {
    let mut fa_file = File::open(fasta_path).ok()?;
    let meta = fa_file.metadata().ok()?;
    if !meta.is_file() {
        return None;
    }
    let file_len = meta.len();
    if file_len == 0 {
        return None;
    }
    let (magic, n) = crate::annotate::read_magic_2(&mut fa_file).ok()?;
    if n == 2 && magic == [0x1F, 0x8B] {
        return None;
    }

    let mut fai_os = fasta_path.as_os_str().to_os_string();
    fai_os.push(".fai");
    let fai_path = PathBuf::from(fai_os);
    let fai_meta = std::fs::metadata(&fai_path).ok()?;
    if !fai_meta.is_file() || fai_meta.len() == 0 || fai_meta.len() > 64 * 1024 * 1024 {
        return None;
    }
    let fai_text = std::fs::read_to_string(&fai_path).ok()?;

    let mut entries: FxHashMap<String, FaiEntry> = FxHashMap::default();
    let mut all_spans: Vec<(u64, u64)> = Vec::new();
    let mut max_end_byte = 0u64;
    for line in fai_text.lines() {
        if line.is_empty() {
            continue;
        }
        let mut cols = line.split('\t');
        let name = cols.next()?;
        if name.is_empty() || name.bytes().any(|b| b.is_ascii_whitespace()) {
            return None;
        }
        let length: u64 = cols.next()?.parse().ok()?;
        let offset: u64 = cols.next()?.parse().ok()?;
        let line_bases: u64 = cols.next()?.parse().ok()?;
        let line_width: u64 = cols.next()?.parse().ok()?;
        if length > usize::MAX as u64 {
            return None;
        }
        let end_byte = fai_end_byte(length, offset, line_bases, line_width)?;
        if end_byte > file_len {
            return None;
        }
        max_end_byte = max_end_byte.max(end_byte);
        all_spans.push((offset, end_byte));
        let entry = FaiEntry {
            length,
            offset,
            line_bases,
            line_width,
            end_byte,
        };
        // Preserve file-order first-record-wins semantics matching streaming `seen_chroms.insert`.
        entries
            .entry(name.to_owned())
            .and_modify(|existing| {
                if entry.offset < existing.offset {
                    *existing = entry;
                }
            })
            .or_insert(entry);
    }
    if entries.is_empty() {
        return None;
    }

    // Reject truncated `.fai` if trailing bytes after the last indexed contig contain records.
    let tail_len = file_len.saturating_sub(max_end_byte);
    if tail_len > 64 {
        return None;
    }
    if tail_len > 0 {
        let mut tail_buf = [0u8; 64];
        fa_file.seek(SeekFrom::Start(max_end_byte)).ok()?;
        fa_file.read_exact(&mut tail_buf[..tail_len as usize]).ok()?;
        if tail_buf[..tail_len as usize]
            .iter()
            .any(|&b| !b.is_ascii_whitespace())
        {
            return None;
        }
    }

    let matched = by_chrom
        .keys()
        .filter(|c| entries.contains_key(c.as_str()))
        .count();
    if matched == 0 {
        return None;
    }

    // If any candidate chrom is absent from `.fai`, verify `.fai` did not omit a FASTA record
    // in any gap between indexed contigs; otherwise fall back to streaming `needletail`.
    if matched < by_chrom.len() {
        all_spans.sort_unstable_by_key(|&(off, _)| off);
        let mut gap_buf = Vec::new();
        let mut prev_end = 0u64;
        for &(off, end_b) in &all_spans {
            if off < prev_end {
                return None;
            }
            let gap = off - prev_end;
            if gap > 4096 {
                return None;
            }
            if gap > 0 {
                gap_buf.resize(gap as usize, 0);
                fa_file.seek(SeekFrom::Start(prev_end)).ok()?;
                fa_file.read_exact(&mut gap_buf).ok()?;
                if gap_buf.iter().filter(|&&b| b == b'>').count() > 1 {
                    return None;
                }
            }
            prev_end = end_b;
        }
    }

    // Validate header identity, line-ending cadence, and end boundary for every matched chrom.
    let mut hdr_buf = [0u8; 4096];
    for chrom_name in by_chrom.keys() {
        let Some(entry) = entries.get(chrom_name.as_str()) else {
            continue;
        };
        if entry.offset < 2 {
            return None;
        }
        let probe_len = entry.offset.min(hdr_buf.len() as u64) as usize;
        let probe_start = entry.offset - probe_len as u64;
        fa_file.seek(SeekFrom::Start(probe_start)).ok()?;
        fa_file.read_exact(&mut hdr_buf[..probe_len]).ok()?;
        if hdr_buf[probe_len - 1] != b'\n' {
            return None;
        }
        let line_start = match hdr_buf[..probe_len - 1].iter().rposition(|&b| b == b'\n') {
            Some(p) => p + 1,
            None if probe_start == 0 => 0,
            None => return None,
        };
        let mut hdr_line = &hdr_buf[line_start..probe_len - 1];
        if hdr_line.ends_with(b"\r") {
            hdr_line = &hdr_line[..hdr_line.len() - 1];
        }
        if !hdr_line.starts_with(b">") {
            return None;
        }
        let id_tok = std::str::from_utf8(&hdr_line[1..])
            .ok()?
            .split_whitespace()
            .next()?;
        if id_tok != chrom_name.as_str() {
            return None;
        }
        if entry.length > entry.line_bases && entry.line_width > entry.line_bases {
            let nl_len = (entry.line_width - entry.line_bases) as usize;
            let mut nl_buf = [0u8; 2];
            fa_file
                .seek(SeekFrom::Start(entry.offset + entry.line_bases))
                .ok()?;
            fa_file.read_exact(&mut nl_buf[..nl_len]).ok()?;
            if (nl_len == 1 && nl_buf[0] != b'\n')
                || (nl_len == 2 && (nl_buf[0] != b'\r' || nl_buf[1] != b'\n'))
            {
                return None;
            }
        }
        if entry.end_byte < file_len {
            let mut after = [0u8; 64];
            let rem = (file_len - entry.end_byte).min(after.len() as u64) as usize;
            fa_file.seek(SeekFrom::Start(entry.end_byte)).ok()?;
            fa_file.read_exact(&mut after[..rem]).ok()?;
            match after[..rem]
                .iter()
                .copied()
                .find(|&b| b != b'\n' && b != b'\r')
            {
                Some(b'>') => {}
                None if entry.end_byte + (rem as u64) == file_len => {}
                _ => return None,
            }
        }
    }

    Some(entries)
}

/// Seek and read 0-based half-open `[start0, end0)` from a validated `.fai` FASTA file,
/// stripping `\r`/`\n` while normalizing (and reverse-complementing when `!is_pos`) directly into
/// `tx_buf`. Returns `Ok(has_ambig)` or `Err(())` if an I/O error or `.fai` wrapping mismatch occurs.
fn read_fai_tx_span(
    file: &mut File,
    entry: &FaiEntry,
    start0: usize,
    end0: usize,
    is_pos: bool,
    raw_buf: &mut Vec<u8>,
    tx_buf: &mut Vec<u8>,
) -> std::result::Result<bool, ()> {
    let (file_start, raw_len) = fai_span_byte_range(entry, start0, end0).ok_or(())?;
    let n_bases = end0 - start0;
    if raw_buf.len() < raw_len {
        raw_buf.resize(raw_len, 0);
    } else {
        raw_buf.truncate(raw_len);
    }
    file.seek(SeekFrom::Start(file_start)).map_err(|_| ())?;
    file.read_exact(raw_buf).map_err(|_| ())?;

    if tx_buf.len() < n_bases {
        tx_buf.resize(n_bases, 0);
    } else {
        tx_buf.truncate(n_bases);
    }

    let lb = entry.line_bases as usize;
    let nl_len = (entry.line_width - entry.line_bases) as usize;
    let start_col = (start0 as u64 % entry.line_bases) as usize;
    let mut raw_pos = 0usize;
    let mut rem = n_bases;
    let mut max_chunk = lb - start_col;
    let mut flags = 0u8;

    if is_pos {
        let mut dst_pos = 0usize;
        while rem > 0 {
            let clen = rem.min(max_chunk);
            let src = &raw_buf[raw_pos..raw_pos + clen];
            let dst = &mut tx_buf[dst_pos..dst_pos + clen];
            for (d, &b) in dst.iter_mut().zip(src) {
                let nb = FAI_NORM_LUT[b as usize];
                flags |= nb;
                *d = nb;
            }
            raw_pos += clen;
            dst_pos += clen;
            rem -= clen;
            if rem > 0 {
                if nl_len == 1 {
                    if raw_buf[raw_pos] != b'\n' {
                        return Err(());
                    }
                    raw_pos += 1;
                } else if nl_len == 2 {
                    if raw_buf[raw_pos] != b'\r' || raw_buf[raw_pos + 1] != b'\n' {
                        return Err(());
                    }
                    raw_pos += 2;
                }
                max_chunk = lb;
            }
        }
    } else {
        let mut dst_end = n_bases;
        while rem > 0 {
            let clen = rem.min(max_chunk);
            let src = &raw_buf[raw_pos..raw_pos + clen];
            dst_end -= clen;
            let dst = &mut tx_buf[dst_end..dst_end + clen];
            for (d, &b) in dst.iter_mut().zip(src.iter().rev()) {
                let nb = FAI_RC_NORM_LUT[b as usize];
                flags |= nb;
                *d = nb;
            }
            raw_pos += clen;
            rem -= clen;
            if rem > 0 {
                if nl_len == 1 {
                    if raw_buf[raw_pos] != b'\n' {
                        return Err(());
                    }
                    raw_pos += 1;
                } else if nl_len == 2 {
                    if raw_buf[raw_pos] != b'\r' || raw_buf[raw_pos + 1] != b'\n' {
                        return Err(());
                    }
                    raw_pos += 2;
                }
                max_chunk = lb;
            }
        }
    }

    if raw_pos != raw_len || (flags & 0x80) != 0 {
        return Err(());
    }
    Ok((flags & 0x08) != 0)
}

/// Seek and read verbatim FASTA bases (stripping `\r`/`\n` without normalizing case or IUPAC codes)
/// for 0-based half-open `[start0, end0)` into `dst_buf`, validating `.fai` line endings and
/// rejecting unexpected structural bytes (`\n`, `\r`, `>`).
pub(crate) fn read_fai_raw_span(
    file: &mut File,
    entry: &FaiEntry,
    start0: usize,
    end0: usize,
    raw_buf: &mut Vec<u8>,
    dst_buf: &mut Vec<u8>,
) -> std::result::Result<(), ()> {
    let (file_start, raw_len) = fai_span_byte_range(entry, start0, end0).ok_or(())?;
    let n_bases = end0 - start0;
    if raw_buf.len() < raw_len {
        raw_buf.resize(raw_len, 0);
    } else {
        raw_buf.truncate(raw_len);
    }
    file.seek(SeekFrom::Start(file_start)).map_err(|_| ())?;
    file.read_exact(raw_buf).map_err(|_| ())?;

    dst_buf.clear();
    dst_buf.reserve(n_bases);

    let lb = entry.line_bases as usize;
    let nl_len = (entry.line_width - entry.line_bases) as usize;
    let start_col = (start0 as u64 % entry.line_bases) as usize;
    let mut raw_pos = 0usize;
    let mut rem = n_bases;
    let mut max_chunk = lb - start_col;

    while rem > 0 {
        let clen = rem.min(max_chunk);
        let src = &raw_buf[raw_pos..raw_pos + clen];
        if src.iter().any(|&b| b == b'\n' || b == b'\r' || b == b'>') {
            return Err(());
        }
        dst_buf.extend_from_slice(src);
        raw_pos += clen;
        rem -= clen;
        if rem > 0 {
            if nl_len == 1 {
                if raw_buf[raw_pos] != b'\n' {
                    return Err(());
                }
                raw_pos += 1;
            } else if nl_len == 2 {
                if raw_buf[raw_pos] != b'\r' || raw_buf[raw_pos + 1] != b'\n' {
                    return Err(());
                }
                raw_pos += 2;
            }
            max_chunk = lb;
        }
    }

    if raw_pos != raw_len || dst_buf.len() != n_bases {
        return Err(());
    }
    Ok(())
}

/// Seek and append normalized genomic bases for 0-based half-open `[start0, end0)` into `dst_buf`,
/// validating `.fai` line endings and rejecting unexpected structural bytes.
fn append_fai_norm_genomic(
    file: &mut File,
    entry: &FaiEntry,
    start0: usize,
    end0: usize,
    raw_buf: &mut Vec<u8>,
    dst_buf: &mut Vec<u8>,
) -> std::result::Result<(), ()> {
    let (file_start, raw_len) = fai_span_byte_range(entry, start0, end0).ok_or(())?;
    let n_bases = end0 - start0;
    if raw_buf.len() < raw_len {
        raw_buf.resize(raw_len, 0);
    } else {
        raw_buf.truncate(raw_len);
    }
    file.seek(SeekFrom::Start(file_start)).map_err(|_| ())?;
    file.read_exact(raw_buf).map_err(|_| ())?;

    let dst_start = dst_buf.len();
    dst_buf.resize(dst_start + n_bases, 0);

    let lb = entry.line_bases as usize;
    let nl_len = (entry.line_width - entry.line_bases) as usize;
    let start_col = (start0 as u64 % entry.line_bases) as usize;
    let mut raw_pos = 0usize;
    let mut dst_pos = dst_start;
    let mut rem = n_bases;
    let mut max_chunk = lb - start_col;
    let mut flags = 0u8;

    while rem > 0 {
        let clen = rem.min(max_chunk);
        let src = &raw_buf[raw_pos..raw_pos + clen];
        let dst = &mut dst_buf[dst_pos..dst_pos + clen];
        for (d, &b) in dst.iter_mut().zip(src) {
            let nb = FAI_NORM_LUT[b as usize];
            flags |= nb;
            *d = nb;
        }
        raw_pos += clen;
        dst_pos += clen;
        rem -= clen;
        if rem > 0 {
            if nl_len == 1 {
                if raw_buf[raw_pos] != b'\n' {
                    return Err(());
                }
                raw_pos += 1;
            } else if nl_len == 2 {
                if raw_buf[raw_pos] != b'\r' || raw_buf[raw_pos + 1] != b'\n' {
                    return Err(());
                }
                raw_pos += 2;
            }
            max_chunk = lb;
        }
    }

    if raw_pos != raw_len || (flags & 0x80) != 0 {
        return Err(());
    }
    Ok(())
}

const KMER_BITSET_WORDS: usize = (1 << (2 * SEED_K)) / 64;
const KMER_SUMMARY_WORDS: usize = KMER_BITSET_WORDS / 64;
const SMALL_KMER_FAST_MAX: usize = 2;

/// Fast branchless 2-bit encoding for guaranteed `{A, C, G, T}` ASCII bytes (`A=0, C=1, T=2, G=3`).
#[inline]
fn base_to_2bit_fast(b: u8) -> u32 {
    ((b >> 1) & 3) as u32
}

#[inline]
fn encode_seed10(bases: &[u8]) -> Option<u32> {
    if bases.len() < SEED_K {
        return None;
    }
    let mut k = 0u32;
    for &b in &bases[..SEED_K] {
        if base_to_2bit(b) >= 4 {
            return None;
        }
        k = (k << 2) | base_to_2bit_fast(b);
    }
    Some(k)
}

/// Iterate maximal `N`-free sub-runs of `seq[start..end]` with length `>= SEED_K`.
/// `seq` must already be uppercase-normalized (`A/C/G/T/N`).
#[inline]
fn for_each_clean_run(
    seq: &[u8],
    start: usize,
    end: usize,
    has_ambig: bool,
    mut f: impl FnMut(&[u8], u32),
) {
    if end < start + SEED_K {
        return;
    }
    let sub = &seq[start..end];
    if !has_ambig {
        f(sub, start as u32);
        return;
    }
    let mut off = 0usize;
    while off + SEED_K <= sub.len() {
        while off < sub.len() && sub[off] == b'N' {
            off += 1;
        }
        if off + SEED_K > sub.len() {
            break;
        }
        let run_start = off;
        if let Some(rel_n) = sub[run_start..].iter().position(|&b| b == b'N') {
            if rel_n >= SEED_K {
                f(&sub[run_start..run_start + rel_n], (start + run_start) as u32);
            }
            off = run_start + rel_n + 1;
        } else {
            f(&sub[run_start..], (start + run_start) as u32);
            break;
        }
    }
}

fn scan_clean_run_1(run: &[u8], base_pos: u32, target: u32, out: &mut Vec<u32>) {
    if run.len() < SEED_K {
        return;
    }
    let mut kmer = 0u32;
    for &b in &run[..SEED_K - 1] {
        kmer = (kmer << 2) | base_to_2bit_fast(b);
    }
    let tail = &run[SEED_K - 1..];
    let chunks = tail.chunks_exact(4);
    let rem = chunks.remainder();
    let mut pos = base_pos;
    for ch in chunks {
        let c0 = base_to_2bit_fast(ch[0]);
        let c1 = base_to_2bit_fast(ch[1]);
        let c2 = base_to_2bit_fast(ch[2]);
        let c3 = base_to_2bit_fast(ch[3]);
        let c01 = (c0 << 2) | c1;
        let c23 = (c2 << 2) | c3;
        let k0 = ((kmer << 2) | c0) & SEED_MASK;
        let k1 = ((kmer << 4) | c01) & SEED_MASK;
        let k2 = ((kmer << 6) | (c01 << 2) | c2) & SEED_MASK;
        let k3 = ((kmer << 8) | (c01 << 4) | c23) & SEED_MASK;
        kmer = k3;
        if (k0 == target) | (k1 == target) | (k2 == target) | (k3 == target) {
            if k0 == target {
                out.push(pos);
            }
            if k1 == target {
                out.push(pos + 1);
            }
            if k2 == target {
                out.push(pos + 2);
            }
            if k3 == target {
                out.push(pos + 3);
            }
        }
        pos += 4;
    }
    for &b in rem {
        kmer = ((kmer << 2) | base_to_2bit_fast(b)) & SEED_MASK;
        if kmer == target {
            out.push(pos);
        }
        pos += 1;
    }
}

fn scan_clean_run_2(
    run: &[u8],
    base_pos: u32,
    t0: u32,
    t1: u32,
    out0: &mut Vec<u32>,
    out1: &mut Vec<u32>,
) {
    if run.len() < SEED_K {
        return;
    }
    let mut kmer = 0u32;
    for &b in &run[..SEED_K - 1] {
        kmer = (kmer << 2) | base_to_2bit_fast(b);
    }
    let tail = &run[SEED_K - 1..];
    let chunks = tail.chunks_exact(4);
    let rem = chunks.remainder();
    let mut pos = base_pos;
    for ch in chunks {
        let c0 = base_to_2bit_fast(ch[0]);
        let c1 = base_to_2bit_fast(ch[1]);
        let c2 = base_to_2bit_fast(ch[2]);
        let c3 = base_to_2bit_fast(ch[3]);
        let c01 = (c0 << 2) | c1;
        let c23 = (c2 << 2) | c3;
        let k0 = ((kmer << 2) | c0) & SEED_MASK;
        let k1 = ((kmer << 4) | c01) & SEED_MASK;
        let k2 = ((kmer << 6) | (c01 << 2) | c2) & SEED_MASK;
        let k3 = ((kmer << 8) | (c01 << 4) | c23) & SEED_MASK;
        kmer = k3;
        let hit = (k0 == t0)
            | (k0 == t1)
            | (k1 == t0)
            | (k1 == t1)
            | (k2 == t0)
            | (k2 == t1)
            | (k3 == t0)
            | (k3 == t1);
        if hit {
            for (di, k) in [k0, k1, k2, k3].into_iter().enumerate() {
                if k == t0 {
                    out0.push(pos + di as u32);
                } else if k == t1 {
                    out1.push(pos + di as u32);
                }
            }
        }
        pos += 4;
    }
    for &b in rem {
        kmer = ((kmer << 2) | base_to_2bit_fast(b)) & SEED_MASK;
        if kmer == t0 {
            out0.push(pos);
        } else if kmer == t1 {
            out1.push(pos);
        }
        pos += 1;
    }
}

fn scan_clean_run_bitset(
    run: &[u8],
    base_pos: u32,
    summary: &[u64; KMER_SUMMARY_WORDS],
    bitset: &[u64; KMER_BITSET_WORDS],
    slot_map: &FxHashMap<u32, u32>,
    postings: &mut [Vec<u32>],
) {
    if run.len() < SEED_K {
        return;
    }
    let mut kmer = 0u32;
    for &b in &run[..SEED_K - 1] {
        kmer = (kmer << 2) | base_to_2bit_fast(b);
    }
    let tail = &run[SEED_K - 1..];
    let chunks = tail.chunks_exact(4);
    let rem = chunks.remainder();
    let mut pos = base_pos;
    for ch in chunks {
        let c0 = base_to_2bit_fast(ch[0]);
        let c1 = base_to_2bit_fast(ch[1]);
        let c2 = base_to_2bit_fast(ch[2]);
        let c3 = base_to_2bit_fast(ch[3]);
        let c01 = (c0 << 2) | c1;
        let c23 = (c2 << 2) | c3;
        let k0 = ((kmer << 2) | c0) & SEED_MASK;
        let k1 = ((kmer << 4) | c01) & SEED_MASK;
        let k2 = ((kmer << 6) | (c01 << 2) | c2) & SEED_MASK;
        let k3 = ((kmer << 8) | (c01 << 4) | c23) & SEED_MASK;
        kmer = k3;
        let w0 = (k0 >> 6) as usize;
        let w1 = (k1 >> 6) as usize;
        let w2 = (k2 >> 6) as usize;
        let w3 = (k3 >> 6) as usize;
        let sum_hit = ((summary[w0 >> 6] >> (w0 & 63))
            | (summary[w1 >> 6] >> (w1 & 63))
            | (summary[w2 >> 6] >> (w2 & 63))
            | (summary[w3 >> 6] >> (w3 & 63)))
            & 1;
        if sum_hit != 0 {
            for (di, (k, w)) in [(k0, w0), (k1, w1), (k2, w2), (k3, w3)]
                .into_iter()
                .enumerate()
            {
                if ((summary[w >> 6] >> (w & 63)) & 1) != 0
                    && ((bitset[w] >> (k & 63)) & 1) != 0
                {
                    if let Some(&slot) = slot_map.get(&k) {
                        postings[slot as usize].push(pos + di as u32);
                    }
                }
            }
        }
        pos += 4;
    }
    for &b in rem {
        kmer = ((kmer << 2) | base_to_2bit_fast(b)) & SEED_MASK;
        let w = (kmer >> 6) as usize;
        if ((summary[w >> 6] >> (w & 63)) & 1) != 0 && ((bitset[w] >> (kmer & 63)) & 1) != 0 {
            if let Some(&slot) = slot_map.get(&kmer) {
                postings[slot as usize].push(pos);
            }
        }
        pos += 1;
    }
}

/// Reusable thread-local query-filtered 10-mer scanner.
/// Emits exact ascending genomic positions per registered query 10-mer in a single linear pass
/// with zero `O(L log L)` sorting and zero per-gene multi-MB allocations.
struct KmerScanScratch {
    bitset: Box<[u64; KMER_BITSET_WORDS]>,
    summary: [u64; KMER_SUMMARY_WORDS],
    active_kmers: Vec<u32>,
    slot_map: FxHashMap<u32, u32>,
    postings: Vec<Vec<u32>>,
    num_slots: usize,
    scan_lo: usize,
    scan_hi: usize,
}

impl KmerScanScratch {
    fn new() -> Self {
        let bitset: Box<[u64; KMER_BITSET_WORDS]> = vec![0u64; KMER_BITSET_WORDS]
            .into_boxed_slice()
            .try_into()
            .expect("KMER_BITSET_WORDS length mismatch");
        Self {
            bitset,
            summary: [0u64; KMER_SUMMARY_WORDS],
            active_kmers: Vec::with_capacity(64),
            slot_map: FxHashMap::default(),
            postings: Vec::with_capacity(64),
            num_slots: 0,
            scan_lo: usize::MAX,
            scan_hi: 0,
        }
    }

    #[inline]
    fn reset(&mut self) {
        self.active_kmers.clear();
        self.slot_map.clear();
        for v in &mut self.postings[..self.num_slots] {
            v.clear();
            if v.capacity() > 4096 {
                *v = Vec::new();
            }
        }
        self.num_slots = 0;
        self.scan_lo = usize::MAX;
        self.scan_hi = 0;
    }

    #[inline]
    fn expand_window(&mut self, lo: usize, hi: usize) {
        self.scan_lo = self.scan_lo.min(lo);
        self.scan_hi = self.scan_hi.max(hi);
    }

    #[inline]
    fn register_kmer(&mut self, kmer: u32) -> u32 {
        if self.slot_map.is_empty() {
            for (i, &k) in self.active_kmers.iter().enumerate() {
                if k == kmer {
                    return i as u32;
                }
            }
            if self.num_slots < SMALL_KMER_FAST_MAX {
                let slot = self.num_slots;
                self.active_kmers.push(kmer);
                if slot == self.postings.len() {
                    self.postings.push(Vec::new());
                }
                self.num_slots += 1;
                return slot as u32;
            }
            for (i, &k) in self.active_kmers.iter().enumerate() {
                self.slot_map.insert(k, i as u32);
            }
        }
        if let Some(&slot) = self.slot_map.get(&kmer) {
            return slot;
        }
        let slot = self.num_slots;
        self.active_kmers.push(kmer);
        self.slot_map.insert(kmer, slot as u32);
        if slot == self.postings.len() {
            self.postings.push(Vec::new());
        }
        self.num_slots += 1;
        slot as u32
    }

    #[inline]
    fn postings_for_slot(&self, slot: u32) -> &[u32] {
        &self.postings[slot as usize]
    }

    #[inline]
    fn covers(&self, lo: usize, hi: usize) -> bool {
        self.scan_lo <= lo && hi <= self.scan_hi
    }

    #[inline]
    fn lookup_kmer(&self, kmer: u32) -> Option<&[u32]> {
        if self.num_slots == 0 {
            return None;
        }
        if self.slot_map.is_empty() {
            for (i, &k) in self.active_kmers.iter().enumerate() {
                if k == kmer {
                    return Some(&self.postings[i]);
                }
            }
            None
        } else {
            self.slot_map
                .get(&kmer)
                .map(|&slot| self.postings[slot as usize].as_slice())
        }
    }

    fn scan(&mut self, seq: &[u8], has_ambig: bool) {
        if self.num_slots == 0 || self.scan_lo >= self.scan_hi {
            return;
        }
        let s = self.scan_lo.min(seq.len());
        let e = self.scan_hi.min(seq.len());
        if e < s + SEED_K {
            return;
        }
        match self.num_slots {
            1 => {
                let target = self.active_kmers[0];
                let out = &mut self.postings[0];
                for_each_clean_run(seq, s, e, has_ambig, |run, base_pos| {
                    scan_clean_run_1(run, base_pos, target, out);
                });
            }
            2 => {
                let t0 = self.active_kmers[0];
                let t1 = self.active_kmers[1];
                let (left, right) = self.postings.split_at_mut(1);
                let out0 = &mut left[0];
                let out1 = &mut right[0];
                for_each_clean_run(seq, s, e, has_ambig, |run, base_pos| {
                    scan_clean_run_2(run, base_pos, t0, t1, out0, out1);
                });
            }
            _ => {
                for &k in &self.active_kmers {
                    let w = (k >> 6) as usize;
                    self.bitset[w] |= 1u64 << (k & 63);
                    self.summary[w >> 6] |= 1u64 << (w & 63);
                }
                let summary = &self.summary;
                let bitset = &*self.bitset;
                let slot_map = &self.slot_map;
                let postings = &mut self.postings[..self.num_slots];
                for_each_clean_run(seq, s, e, has_ambig, |run, base_pos| {
                    scan_clean_run_bitset(run, base_pos, summary, bitset, slot_map, postings);
                });
                for &k in &self.active_kmers {
                    let w = (k >> 6) as usize;
                    self.bitset[w] = 0;
                    self.summary[w >> 6] = 0;
                }
            }
        }
    }
}

struct PreparedBoundaryClip<'a> {
    key: ClipKey,
    sup: &'a ClipSupport,
    anchor_pos: usize,
    qlen: u8,
    search_lo: usize,
    search_hi: usize,
    has_contiguous: bool,
    num_seeds: u8,
    seeds: [(u8, u32); 3],
}

/// Lazy microexon seed lookup: answers from `scratch` in O(1) when already indexed over the
/// required sub-window, and falls back to a tight linear scan over `[p_lo, p_hi + SEED_K)` only
/// for unindexed seeds after the annotated exon suffix/prefix check has already passed.
#[allow(clippy::too_many_arguments)]
fn collect_microexon_seed_hits(
    gene_tx_seq: &[u8],
    has_ambig: bool,
    win_lo: usize,
    win_hi: usize,
    scratch: &KmerScanScratch,
    me_seq: &[u8],
    me_mm_lim: u32,
    intr_lo: usize,
    intr_hi: usize,
    cand_positions: &mut Vec<usize>,
) {
    let me_len = me_seq.len();
    let max_pos = win_hi.saturating_sub(SEED_K);

    let mut need1: Option<(u32, usize, usize)> = None;
    if let Some(s1) = encode_seed10(&me_seq[..SEED_K]) {
        let p_lo1 = intr_lo.max(win_lo);
        let p_hi1 = intr_hi.min(max_pos);
        if p_lo1 <= p_hi1 {
            if scratch.covers(p_lo1, p_hi1 + SEED_K) {
                if let Some(hits) = scratch.lookup_kmer(s1) {
                    let start_i = if hits.len() > 32 {
                        hits.partition_point(|&pos| (pos as usize) < p_lo1)
                    } else {
                        0
                    };
                    for &pos in &hits[start_i..] {
                        let p = pos as usize;
                        if p < p_lo1 {
                            continue;
                        }
                        if p > p_hi1 {
                            break;
                        }
                        cand_positions.push(p);
                    }
                } else {
                    need1 = Some((s1, p_lo1, p_hi1));
                }
            } else {
                need1 = Some((s1, p_lo1, p_hi1));
            }
        }
    }

    let mut need2: Option<(u32, usize, usize, usize)> = None;
    if me_mm_lim > 0 && me_len > SEED_K {
        let off2 = me_len - SEED_K;
        if let Some(s2) = encode_seed10(&me_seq[off2..me_len]) {
            let p_lo2 = (intr_lo + off2).max(win_lo);
            let p_hi2 = (intr_hi + off2).min(max_pos);
            if p_lo2 <= p_hi2 {
                if scratch.covers(p_lo2, p_hi2 + SEED_K) {
                    if let Some(hits) = scratch.lookup_kmer(s2) {
                        let start_i = if hits.len() > 32 {
                            hits.partition_point(|&pos| (pos as usize) < p_lo2)
                        } else {
                            0
                        };
                        for &pos in &hits[start_i..] {
                            let p = pos as usize;
                            if p < p_lo2 {
                                continue;
                            }
                            if p > p_hi2 {
                                break;
                            }
                            cand_positions.push(p - off2);
                        }
                    } else {
                        need2 = Some((s2, off2, p_lo2, p_hi2));
                    }
                } else {
                    need2 = Some((s2, off2, p_lo2, p_hi2));
                }
            }
        }
    }

    match (need1, need2) {
        (None, None) => {}
        (Some((k1, p_lo1, p_hi1)), None) => {
            let mut tmp = Vec::new();
            for_each_clean_run(gene_tx_seq, p_lo1, p_hi1 + SEED_K, has_ambig, |run, bp| {
                scan_clean_run_1(run, bp, k1, &mut tmp);
            });
            for p in tmp {
                cand_positions.push(p as usize);
            }
        }
        (None, Some((k2, off2, p_lo2, p_hi2))) => {
            let mut tmp = Vec::new();
            for_each_clean_run(gene_tx_seq, p_lo2, p_hi2 + SEED_K, has_ambig, |run, bp| {
                scan_clean_run_1(run, bp, k2, &mut tmp);
            });
            for p in tmp {
                cand_positions.push((p as usize) - off2);
            }
        }
        (Some((k1, p_lo1, p_hi1)), Some((k2, off2, p_lo2, p_hi2))) => {
            let scan_s = p_lo1.min(p_lo2);
            let scan_e = p_hi1.max(p_hi2) + SEED_K;
            if k1 == k2 {
                let mut tmp = Vec::new();
                for_each_clean_run(gene_tx_seq, scan_s, scan_e, has_ambig, |run, bp| {
                    scan_clean_run_1(run, bp, k1, &mut tmp);
                });
                for pos in tmp {
                    let p = pos as usize;
                    if p >= p_lo1 && p <= p_hi1 {
                        cand_positions.push(p);
                    }
                    if p >= p_lo2 && p <= p_hi2 {
                        cand_positions.push(p - off2);
                    }
                }
            } else {
                let mut tmp1 = Vec::new();
                let mut tmp2 = Vec::new();
                for_each_clean_run(gene_tx_seq, scan_s, scan_e, has_ambig, |run, bp| {
                    scan_clean_run_2(run, bp, k1, k2, &mut tmp1, &mut tmp2);
                });
                for pos in tmp1 {
                    let p = pos as usize;
                    if p >= p_lo1 && p <= p_hi1 {
                        cand_positions.push(p);
                    }
                }
                for pos in tmp2 {
                    let p = pos as usize;
                    if p >= p_lo2 && p <= p_hi2 {
                        cand_positions.push(p - off2);
                    }
                }
            }
        }
    }
    cand_positions.sort_unstable();
    cand_positions.dedup();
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

struct GeneAnchorPrefilter {
    anchor_totals: FxHashMap<(u16, ClipKind), u32>,
    total_don_clips: u32,
    total_acc_clips: u32,
}

impl GeneAnchorPrefilter {
    fn anchor_can_reach_min(&self, tot: u32, kind: ClipKind, min_reads: u32) -> bool {
        let opp = if kind.is_donor() {
            self.total_acc_clips
        } else {
            self.total_don_clips
        };
        tot.saturating_add(opp) >= min_reads
    }
}

/// Gene-level & directional support prefilter: allow split-support junctions
/// (e.g. 2 donor-side + 2 acceptor-side reads reaching min_reads=3) by only skipping
/// an anchor when its own support plus all opposite-side clips in the gene cannot reach min_reads.
/// Returns `None` if no anchor in `clips` can possibly reach `min_reads`.
fn prefilter_gene_anchors(
    clips: &FxHashMap<ClipKey, ClipSupport>,
    min_reads: u32,
) -> Option<GeneAnchorPrefilter> {
    let mut anchor_totals: FxHashMap<(u16, ClipKind), u32> = FxHashMap::default();
    let mut total_don_clips = 0u32;
    let mut total_acc_clips = 0u32;
    for (k, sup) in clips {
        let tot = sup.total();
        let knd = k.kind();
        let e = anchor_totals.entry((k.node_id, knd)).or_insert(0);
        *e = e.saturating_add(tot);
        if knd.is_donor() {
            total_don_clips = total_don_clips.saturating_add(tot);
        } else {
            total_acc_clips = total_acc_clips.saturating_add(tot);
        }
    }
    if total_don_clips.saturating_add(total_acc_clips) < min_reads {
        return None;
    }
    let pf = GeneAnchorPrefilter {
        anchor_totals,
        total_don_clips,
        total_acc_clips,
    };
    if !pf
        .anchor_totals
        .iter()
        .any(|(&(_, kind), &tot)| pf.anchor_can_reach_min(tot, kind, min_reads))
    {
        return None;
    }
    Some(pf)
}

/// Resolve all collapsed clips for a single candidate gene against its 5'->3' transcript-oriented
/// genomic sequence, returning newly discovered canonical junctions `(intron_start, intron_end, motif, reads)`.
#[allow(clippy::too_many_arguments)]
fn discover_gene_junctions_with_ablation(
    idx: &MmapIndex,
    gene_id: u32,
    chrom_seq: &[u8],
    clips: &FxHashMap<ClipKey, ClipSupport>,
    clip_side: &[Vec<(u32, u32)>],
    anchor_anno: &AnchorAnnoMap,
    cfg: &DiscoverConfig,
    tx_buf: &mut Vec<u8>,
    scratch: &mut KmerScanScratch,
    ablation: MicroexonAblation,
) -> Vec<(u32, u32, &'static str, u32)> {
    let gene = &idx.genes()[gene_id as usize];
    let is_pos = gene.is_pos_strand();
    let g_start = gene.genomic_start;
    let g_end = gene.genomic_end;
    if g_start == 0 || g_end < g_start || (g_end as usize) > chrom_seq.len() {
        return Vec::new();
    }
    let Some(pf) = prefilter_gene_anchors(clips, cfg.min_reads) else {
        return Vec::new();
    };

    // Extract 5'->3' transcript-oriented genomic span of gene G (with optional flank padding
    // beyond annotated gene_start/gene_end to recover cryptic alternative first/last exons).
    let ext_start = g_start.saturating_sub(cfg.flank_pad).max(1);
    let ext_end = g_end.saturating_add(cfg.flank_pad).min(chrom_seq.len() as u32);
    let raw_span = &chrom_seq[(ext_start as usize - 1)..(ext_end as usize)];
    tx_buf.clear();
    let has_ambig = if is_pos {
        append_normalized(raw_span, tx_buf)
    } else {
        append_revcomp_normalized(raw_span, tx_buf)
    };
    discover_gene_junctions_from_tx_seq_with_ablation(
        idx,
        gene_id,
        ext_start,
        ext_end,
        tx_buf,
        has_ambig,
        clips,
        clip_side,
        &pf,
        anchor_anno,
        cfg,
        scratch,
        ablation,
    )
}

#[allow(clippy::too_many_arguments)]
fn discover_gene_junctions_from_tx_seq_with_ablation(
    idx: &MmapIndex,
    gene_id: u32,
    ext_start: u32,
    ext_end: u32,
    gene_tx_seq: &[u8],
    has_ambig: bool,
    clips: &FxHashMap<ClipKey, ClipSupport>,
    clip_side: &[Vec<(u32, u32)>],
    pf: &GeneAnchorPrefilter,
    anchor_anno: &AnchorAnnoMap,
    cfg: &DiscoverConfig,
    scratch: &mut KmerScanScratch,
    ablation: MicroexonAblation,
) -> Vec<(u32, u32, &'static str, u32)> {
    let gene = &idx.genes()[gene_id as usize];
    let is_pos = gene.is_pos_strand();
    let nodes = idx.gene_nodes(gene_id);
    let anchor_totals = &pf.anchor_totals;
    let anchor_can_reach_min =
        |tot: u32, kind: ClipKind| -> bool { pf.anchor_can_reach_min(tot, kind, cfg.min_reads) };
    let span_len = gene_tx_seq.len();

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
    for (&(nid, kind), &tot) in anchor_totals {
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

    let has_kmer_window = has_boundary_anchor && win_hi >= win_lo + SEED_K;

    let track_sample = cfg.min_frac > 0.0 || cfg.min_sample_reads > 0 || cfg.min_samples > 1;
    struct NovelAccum {
        motif: &'static str,
        total_reads: u32,
        /// Per-`(anchor_node_id, is_donor_side, sample_idx)` resolved novel read support.
        by_anchor_sample: FxHashMap<(u16, bool, u32), u32>,
        /// `true` iff rescued by P1 partner completion from an already-passing flanking junction.
        partner_completed: bool,
    }
    type MicroexonCand = (u8, u32, usize, usize, usize, u16, &'static str, &'static str);
    let mut novel_counts: FxHashMap<(usize, usize), NovelAccum> = FxHashMap::default();
    let mut novel_at_anchor_sample: FxHashMap<(u16, bool, u32), u32> = FxHashMap::default();
    let mut long_intronic_acceptors: FxHashSet<usize> = FxHashSet::default();
    let mut long_intronic_donors: FxHashSet<usize> = FxHashSet::default();
    let mut clip_buf = [0u8; MAX_CLIP_PACKED_LEN];
    let mut cand_positions: Vec<usize> = Vec::with_capacity(64);
    let me_min_len = ablation.min_len;
    let me_min_qlen = ablation.min_qlen();
    let me_min_suf_floor = ablation.min_suf_floor();

    let record_novel = |td: usize,
                        ta: usize,
                        motif_str: &'static str,
                        cnt: u32,
                        anchor_nid: u16,
                        anchor_is_don: bool,
                        sup: &ClipSupport,
                        anno_set: &FxHashSet<(usize, usize)>,
                        novel_counts: &mut FxHashMap<(usize, usize), NovelAccum>,
                        novel_at_anchor_sample: &mut FxHashMap<(u16, bool, u32), u32>| {
        if anno_set.contains(&(td, ta)) {
            return;
        }
        let e = novel_counts.entry((td, ta)).or_insert_with(|| NovelAccum {
            motif: motif_str,
            total_reads: 0,
            by_anchor_sample: FxHashMap::default(),
            partner_completed: false,
        });
        e.total_reads = e.total_reads.saturating_add(cnt);
        if track_sample {
            for &(s_idx, s_cnt) in sup.samples(clip_side).as_slice() {
                let k = (anchor_nid, anchor_is_don, s_idx);
                let se = e.by_anchor_sample.entry(k).or_insert(0);
                *se = se.saturating_add(s_cnt);
                let na = novel_at_anchor_sample.entry(k).or_insert(0);
                *na = na.saturating_add(s_cnt);
            }
        }
    };

    {
        if has_kmer_window {
            scratch.reset();
        }
        let mut prepared_clips: Vec<PreparedBoundaryClip<'_>> = Vec::new();

        for (key, sup) in clips {
            let cnt = sup.total();
            let knd = key.kind();
            let a_tot = anchor_totals
                .get(&(key.node_id, knd))
                .copied()
                .unwrap_or(0);
            if !anchor_can_reach_min(a_tot, knd) {
                continue;
            }
            let clen = unpack_clip_2bit(key.seq_packed_u128(), key.seq_len(), &mut clip_buf);
            let (t5, t3) = node_t_bounds(key.node_id);

            match knd {
                ClipKind::BoundaryDonor => {
                    if !has_kmer_window {
                        continue;
                    }
                    let b_off = key.cut_or_off as usize;
                    if clen < (cfg.min_clip as usize) + b_off {
                        continue;
                    }
                    let td = t3;
                    if donor_motif_code(gene_tx_seq, td).is_none() {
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
                    let search_hi =
                        (td + 1 + (cfg.max_intron as usize)).min(span_len.saturating_sub(qlen));
                    let has_contiguous = search_lo <= search_hi;
                    let mut seeds = [(0u8, 0u32); 3];
                    let mut num_seeds = 0u8;
                    if has_contiguous {
                        // Pigeonhole seeding: 1 seed (0 mm), 2 end seeds (1 mm), 3 spaced seeds (2 mm)
                        let seed_offsets: [Option<usize>; 3] = match max_mm {
                            0 => [Some(0), None, None],
                            1 => [Some(0), Some(qlen - SEED_K), None],
                            _ => [Some(0), Some((qlen - SEED_K) / 2), Some(qlen - SEED_K)],
                        };
                        for off in seed_offsets.into_iter().flatten() {
                            let req_lo = (search_lo + off).max(win_lo);
                            let req_hi = (search_hi + off + SEED_K).min(win_hi);
                            if req_lo + SEED_K <= req_hi {
                                if let Some(sk) = encode_seed10(&q_slice[off..off + SEED_K]) {
                                    let slot = scratch.register_kmer(sk);
                                    scratch.expand_window(req_lo, req_hi);
                                    seeds[num_seeds as usize] = (off as u8, slot);
                                    num_seeds += 1;
                                }
                            }
                        }
                    }
                    if has_contiguous || qlen >= me_min_qlen {
                        prepared_clips.push(PreparedBoundaryClip {
                            key: *key,
                            sup,
                            anchor_pos: td,
                            qlen: qlen as u8,
                            search_lo,
                            search_hi,
                            has_contiguous,
                            num_seeds,
                            seeds,
                        });
                    }
                }
                ClipKind::BoundaryAcceptor => {
                    if !has_kmer_window {
                        continue;
                    }
                    let b_off = key.cut_or_off as usize;
                    if clen < (cfg.min_clip as usize) + b_off {
                        continue;
                    }
                    let ta = t5;
                    if acceptor_motif_code(gene_tx_seq, ta).is_none() {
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
                    let has_contiguous = search_lo <= search_hi && search_hi + 2 < span_len;
                    let mut seeds = [(0u8, 0u32); 3];
                    let mut num_seeds = 0u8;
                    if has_contiguous {
                        let seed_offsets: [Option<usize>; 3] = match max_mm {
                            0 => [Some(qlen - SEED_K), None, None],
                            1 => [Some(qlen - SEED_K), Some(0), None],
                            _ => [Some(qlen - SEED_K), Some((qlen - SEED_K) / 2), Some(0)],
                        };
                        for off in seed_offsets.into_iter().flatten() {
                            let tail_to_td = qlen - off - 1;
                            let req_lo = (search_lo - tail_to_td).max(win_lo);
                            let req_hi = (search_hi - tail_to_td + SEED_K).min(win_hi);
                            if req_lo + SEED_K <= req_hi {
                                if let Some(sk) = encode_seed10(&q_slice[off..off + SEED_K]) {
                                    let slot = scratch.register_kmer(sk);
                                    scratch.expand_window(req_lo, req_hi);
                                    seeds[num_seeds as usize] = (off as u8, slot);
                                    num_seeds += 1;
                                }
                            }
                        }
                    }
                    if has_contiguous || qlen >= me_min_qlen {
                        prepared_clips.push(PreparedBoundaryClip {
                            key: *key,
                            sup,
                            anchor_pos: ta,
                            qlen: qlen as u8,
                            search_lo,
                            search_hi,
                            has_contiguous,
                            num_seeds,
                            seeds,
                        });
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
                    if donor_motif_code(gene_tx_seq, td).is_none() {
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
                        let Some((m_rank, motif_str)) = canonical_motif_rank(gene_tx_seq, td, ta)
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
                    if acceptor_motif_code(gene_tx_seq, ta).is_none() {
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
                        let Some((m_rank, motif_str)) = canonical_motif_rank(gene_tx_seq, td, ta)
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

    if !prepared_clips.is_empty() {
        scratch.scan(gene_tx_seq, has_ambig);
        // Track every `(pc_idx, j_don, j_acc)` recorded across 1-step, 2-step, and P1
        // so P1 never double-counts a clip already attributed to a junction.
        let mut recorded_clip_jncs: FxHashSet<(usize, usize, usize)> = FxHashSet::default();

        for (pc_idx, pc) in prepared_clips.iter().enumerate() {
            let cnt = pc.sup.total();
            let clen = unpack_clip_2bit(pc.key.seq_packed_u128(), pc.key.seq_len(), &mut clip_buf);
            let b_off = pc.key.cut_or_off as usize;
            let qlen = pc.qlen as usize;
            let max_mm = clip_max_mismatches(qlen);

            match pc.key.kind() {
                ClipKind::BoundaryDonor => {
                    let td = pc.anchor_pos;
                    let q_slice = &clip_buf[b_off..clen];
                    let mut deferred_1step: Option<(u32, usize, &'static str)> = None;
                    let mut tied_1step_mm: Option<u32> = None;
                    if pc.has_contiguous {
                        cand_positions.clear();
                        for &(off_u8, slot) in &pc.seeds[..pc.num_seeds as usize] {
                            let off = off_u8 as usize;
                            let cap = cand_positions.len() + SEED_CAND_CAP;
                            let min_pos = pc.search_lo + off;
                            let max_pos = pc.search_hi + off;
                            let hits = scratch.postings_for_slot(slot);
                            let start_i = if hits.len() > 32 {
                                hits.partition_point(|&pos| (pos as usize) < min_pos)
                            } else {
                                0
                            };
                            for &pos in &hits[start_i..] {
                                let p = pos as usize;
                                if p < min_pos {
                                    continue;
                                }
                                if p > max_pos {
                                    break;
                                }
                                let ta = p - off;
                                if canonical_motif_rank(gene_tx_seq, td, ta).is_some() {
                                    cand_positions.push(ta);
                                    if cand_positions.len() >= cap {
                                        break;
                                    }
                                }
                            }
                        }
                        cand_positions.sort_unstable();
                        cand_positions.dedup();

                        let mut best_hit: Option<(u32, u8, usize, &'static str)> = None;
                        let mut tied = false;
                        for &ta in &cand_positions {
                            let Some((m_rank, motif_str)) =
                                canonical_motif_rank(gene_tx_seq, td, ta)
                            else {
                                continue;
                            };
                            if let Some(mm) = count_mismatches_limited(
                                q_slice,
                                &gene_tx_seq[ta..ta + qlen],
                                max_mm,
                            ) {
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

                        // Keep a `1-step` hit with 0 mismatches immediately (cannot be beaten by 2-step).
                        // If the best 1-step hit has `mm1 > 0` (or tied with `mm1 > 0`) on a clip long
                        // enough for 2-step microexon rescue (`qlen >= me_min_qlen`), defer recording so
                        // 2-step rescue can compete and win whenever it strictly lowers mismatches
                        // (`tot_mm_2step < mm1`) with canonical splice dinucleotides on both flanks.
                        if !tied {
                            if let Some((mm1, _, ta, motif_str)) = best_hit {
                                if mm1 == 0 || qlen < me_min_qlen {
                                    // P1 guardrail: mark intronic acceptors whose 1-step clips continue
                                    // contiguously >= 6 bp past MICROEXON_MAX_LEN (qlen >= 42, clearing
                                    // splice-site microhomology on genuine 34-36 bp microexons) so P1
                                    // never splits large cryptic exons at an internal GT.
                                    if qlen >= MICROEXON_MAX_LEN + 6
                                        && ta + qlen <= span_len
                                        && count_mismatches_limited(
                                            &q_slice[MICROEXON_MAX_LEN..qlen],
                                            &gene_tx_seq[ta + MICROEXON_MAX_LEN..ta + qlen],
                                            1,
                                        )
                                        .is_some()
                                    {
                                        long_intronic_acceptors.insert(ta);
                                    }
                                    recorded_clip_jncs.insert((pc_idx, td, ta));
                                    record_novel(
                                        td,
                                        ta,
                                        motif_str,
                                        cnt,
                                        pc.key.node_id,
                                        true,
                                        pc.sup,
                                        &anno_set,
                                        &mut novel_counts,
                                        &mut novel_at_anchor_sample,
                                    );
                                    continue;
                                }
                                deferred_1step = Some((mm1, ta, motif_str));
                            }
                        } else if best_hit.is_none_or(|b| b.0 == 0) || qlen < me_min_qlen {
                            continue;
                        } else {
                            tied_1step_mm = best_hit.map(|b| b.0);
                        }
                    }

                    // 2-step cryptic microexon rescue: `td -> [me_start..=me_end] -> ta_next`
                    // Triggers when contiguous matching found no 0-mm hit and clip suffix matches an
                    // annotated downstream exon (`>= ablation.min_suf(me_len)` bp).
                    let mut rescued_2step = false;
                    if qlen >= me_min_qlen {
                        let mut me_best: Option<MicroexonCand> = None;
                        let mut me_tied = false;
                        let min_in = cfg.min_intron as usize;
                        'donor_me_outer: for &(ta_next, ta_nid, partner_ex_len) in &anno_acceptors {
                            if ta_next <= td + 2 * min_in + me_min_len {
                                continue;
                            }
                            if ta_next - td > cfg.max_intron as usize {
                                break;
                            }
                            if acceptor_motif_code(gene_tx_seq, ta_next).is_none() {
                                continue;
                            }
                            let max_me =
                                MICROEXON_MAX_LEN.min(qlen.saturating_sub(me_min_suf_floor));
                            for me_len in me_min_len..=max_me {
                                let min_suf = ablation.min_suf(me_len);
                                let suf_len = (qlen - me_len).min(partner_ex_len);
                                if suf_len < min_suf || ta_next + suf_len > span_len {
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
                                if intr_lo > intr_hi || intr_lo < 2 || intr_hi + me_len + 2 > span_len
                                {
                                    continue;
                                }
                                let require_gtag_only = suf_len < 10;
                                let me_seq = &q_slice[..me_len];
                                let me_mm_lim = if (me_len >= 14 && suf_len >= 10)
                                    || (me_len >= 20 && me_len + suf_len >= 28)
                                {
                                    1u32
                                } else {
                                    0u32
                                };

                                if me_len >= SEED_K {
                                    cand_positions.clear();
                                    collect_microexon_seed_hits(
                                        gene_tx_seq,
                                        has_ambig,
                                        win_lo,
                                        win_hi,
                                        scratch,
                                        me_seq,
                                        me_mm_lim,
                                        intr_lo,
                                        intr_hi,
                                        &mut cand_positions,
                                    );
                                    for &ms in &cand_positions {
                                        let me_end = ms + me_len - 1;
                                        let Some((r1, m1)) =
                                            canonical_motif_rank(gene_tx_seq, td, ms)
                                        else {
                                            continue;
                                        };
                                        let Some((r2, m2)) =
                                            canonical_motif_rank(gene_tx_seq, me_end, ta_next)
                                        else {
                                            continue;
                                        };
                                        if require_gtag_only && (r1 != 0 || r2 != 0) {
                                            continue;
                                        }
                                        let Some(me_mm) = count_mismatches_limited(
                                            me_seq,
                                            &gene_tx_seq[ms..ms + me_len],
                                            me_mm_lim,
                                        ) else {
                                            continue;
                                        };
                                        let tot_mm = suf_mm + me_mm;
                                        let tot_rank = r1 + r2;
                                        let cand = (
                                            tot_rank, tot_mm, ms, me_end, ta_next, ta_nid, m1, m2,
                                        );
                                        match me_best {
                                            None => {
                                                me_best = Some(cand);
                                                me_tied = false;
                                            }
                                            Some(cur) => {
                                                let ord =
                                                    (tot_mm, tot_rank).cmp(&(cur.1, cur.0));
                                                if ord.is_lt() {
                                                    me_best = Some(cand);
                                                    me_tied = false;
                                                } else if ord.is_eq()
                                                    && (ms != cur.2
                                                        || me_end != cur.3
                                                        || ta_next != cur.4)
                                                {
                                                    me_tied = true;
                                                }
                                            }
                                        }
                                        if me_tied
                                            && me_best.is_some_and(|c| c.0 == 0 && c.1 == 0)
                                        {
                                            break 'donor_me_outer;
                                        }
                                    }
                                } else if intr_hi - intr_lo <= ablation.max_direct_intron {
                                    // P4: zero-allocation inline scan for 6..=9 bp microexons up to
                                    // `cfg.max_intron` with lossless early exit on a 2nd exact
                                    // `(tot_mm == 0, tot_rank == 0)` hit.
                                    let b0 = me_seq[0];
                                    let b1 = me_seq[1];
                                    let b2 = me_seq[2];
                                    for ms in intr_lo..=intr_hi {
                                        if gene_tx_seq[ms] != b0
                                            || gene_tx_seq[ms + 1] != b1
                                            || gene_tx_seq[ms + 2] != b2
                                        {
                                            continue;
                                        }
                                        if gene_tx_seq[ms - 2] != b'A'
                                            || (gene_tx_seq[ms - 1] != b'G'
                                                && gene_tx_seq[ms - 1] != b'C')
                                        {
                                            continue;
                                        }
                                        if gene_tx_seq[ms + 3..ms + me_len] != me_seq[3..] {
                                            continue;
                                        }
                                        let me_end = ms + me_len - 1;
                                        let Some((r1, m1)) =
                                            canonical_motif_rank(gene_tx_seq, td, ms)
                                        else {
                                            continue;
                                        };
                                        let Some((r2, m2)) =
                                            canonical_motif_rank(gene_tx_seq, me_end, ta_next)
                                        else {
                                            continue;
                                        };
                                        let tot_mm = suf_mm;
                                        let tot_rank = r1 + r2;
                                        let cand = (
                                            tot_rank, tot_mm, ms, me_end, ta_next, ta_nid, m1, m2,
                                        );
                                        match me_best {
                                            None => {
                                                me_best = Some(cand);
                                                me_tied = false;
                                            }
                                            Some(cur) => {
                                                let ord =
                                                    (tot_mm, tot_rank).cmp(&(cur.1, cur.0));
                                                if ord.is_lt() {
                                                    me_best = Some(cand);
                                                    me_tied = false;
                                                } else if ord.is_eq()
                                                    && (ms != cur.2
                                                        || me_end != cur.3
                                                        || ta_next != cur.4)
                                                {
                                                    me_tied = true;
                                                }
                                            }
                                        }
                                        if me_tied
                                            && me_best.is_some_and(|c| c.0 == 0 && c.1 == 0)
                                        {
                                            break 'donor_me_outer;
                                        }
                                    }
                                }
                            }
                        }
                        let max_1step_mm = deferred_1step
                            .map(|d| d.0)
                            .or(tied_1step_mm)
                            .unwrap_or(u32::MAX);
                        if !me_tied {
                            if let Some((_, tot_mm, ms, me_end, ta_next, ta_nid, m1, m2)) = me_best
                            {
                                if tot_mm < max_1step_mm {
                                    recorded_clip_jncs.insert((pc_idx, td, ms));
                                    recorded_clip_jncs.insert((pc_idx, me_end, ta_next));
                                    record_novel(
                                        td,
                                        ms,
                                        m1,
                                        cnt,
                                        pc.key.node_id,
                                        true,
                                        pc.sup,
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
                                        pc.sup,
                                        &anno_set,
                                        &mut novel_counts,
                                        &mut novel_at_anchor_sample,
                                    );
                                    rescued_2step = true;
                                }
                            }
                        }
                    }
                    if !rescued_2step {
                        if let Some((_, ta, motif_str)) = deferred_1step {
                            if qlen >= MICROEXON_MAX_LEN + 6
                                && ta + qlen <= span_len
                                && count_mismatches_limited(
                                    &q_slice[MICROEXON_MAX_LEN..qlen],
                                    &gene_tx_seq[ta + MICROEXON_MAX_LEN..ta + qlen],
                                    1,
                                )
                                .is_some()
                            {
                                long_intronic_acceptors.insert(ta);
                            }
                            recorded_clip_jncs.insert((pc_idx, td, ta));
                            record_novel(
                                td,
                                ta,
                                motif_str,
                                cnt,
                                pc.key.node_id,
                                true,
                                pc.sup,
                                &anno_set,
                                &mut novel_counts,
                                &mut novel_at_anchor_sample,
                            );
                        }
                    }
                }
                ClipKind::BoundaryAcceptor => {
                    let ta = pc.anchor_pos;
                    let q_slice = &clip_buf[..clen - b_off];
                    let mut deferred_1step: Option<(u32, usize, &'static str)> = None;
                    let mut tied_1step_mm: Option<u32> = None;
                    if pc.has_contiguous {
                        cand_positions.clear();
                        for &(off_u8, slot) in &pc.seeds[..pc.num_seeds as usize] {
                            let off = off_u8 as usize;
                            let cap = cand_positions.len() + SEED_CAND_CAP;
                            let tail_to_td = qlen - off - 1;
                            let min_pos = pc.search_lo - tail_to_td;
                            let max_pos = pc.search_hi - tail_to_td;
                            let hits = scratch.postings_for_slot(slot);
                            let start_i = if hits.len() > 32 {
                                hits.partition_point(|&pos| (pos as usize) < min_pos)
                            } else {
                                0
                            };
                            for &pos in &hits[start_i..] {
                                let p = pos as usize;
                                if p < min_pos {
                                    continue;
                                }
                                if p > max_pos {
                                    break;
                                }
                                let td = p + tail_to_td;
                                if canonical_motif_rank(gene_tx_seq, td, ta).is_some() {
                                    cand_positions.push(td);
                                    if cand_positions.len() >= cap {
                                        break;
                                    }
                                }
                            }
                        }
                        cand_positions.sort_unstable();
                        cand_positions.dedup();

                        let mut best_hit: Option<(u32, u8, usize, &'static str)> = None;
                        let mut tied = false;
                        for &td in &cand_positions {
                            let Some((m_rank, motif_str)) =
                                canonical_motif_rank(gene_tx_seq, td, ta)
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
                            if let Some((mm1, _, td, motif_str)) = best_hit {
                                if mm1 == 0 || qlen < me_min_qlen {
                                    // P1 guardrail: mark intronic donors whose 1-step clips continue
                                    // contiguously >= 6 bp past MICROEXON_MAX_LEN upstream into the intron.
                                    if qlen >= MICROEXON_MAX_LEN + 6 && td + 1 >= qlen {
                                        let ref_start = td + 1 - qlen;
                                        let head_len = qlen - MICROEXON_MAX_LEN;
                                        if count_mismatches_limited(
                                            &q_slice[..head_len],
                                            &gene_tx_seq[ref_start..ref_start + head_len],
                                            1,
                                        )
                                        .is_some()
                                        {
                                            long_intronic_donors.insert(td);
                                        }
                                    }
                                    recorded_clip_jncs.insert((pc_idx, td, ta));
                                    record_novel(
                                        td,
                                        ta,
                                        motif_str,
                                        cnt,
                                        pc.key.node_id,
                                        false,
                                        pc.sup,
                                        &anno_set,
                                        &mut novel_counts,
                                        &mut novel_at_anchor_sample,
                                    );
                                    continue;
                                }
                                deferred_1step = Some((mm1, td, motif_str));
                            }
                        } else if best_hit.is_none_or(|b| b.0 == 0) || qlen < me_min_qlen {
                            continue;
                        } else {
                            tied_1step_mm = best_hit.map(|b| b.0);
                        }
                    }

                    // 2-step cryptic microexon rescue (acceptor side): `td_prev -> [me_start..=me_end] -> ta`
                    let mut rescued_2step = false;
                    if qlen >= me_min_qlen {
                        let mut me_best: Option<MicroexonCand> = None;
                        let mut me_tied = false;
                        let min_in = cfg.min_intron as usize;
                        'acc_me_outer: for &(td_prev, td_nid, partner_ex_len) in
                            anno_donors.iter().rev()
                        {
                            if td_prev + 2 * min_in + me_min_len >= ta {
                                continue;
                            }
                            if ta - td_prev > cfg.max_intron as usize {
                                break;
                            }
                            if donor_motif_code(gene_tx_seq, td_prev).is_none() {
                                continue;
                            }
                            let max_me =
                                MICROEXON_MAX_LEN.min(qlen.saturating_sub(me_min_suf_floor));
                            for me_len in me_min_len..=max_me {
                                let min_pre = ablation.min_suf(me_len);
                                let raw_pre = qlen - me_len;
                                let pre_len = raw_pre.min(partner_ex_len);
                                if pre_len < min_pre || td_prev + 1 < pre_len {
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
                                if intr_lo > intr_hi || intr_lo < 2 || intr_hi + me_len + 2 > span_len
                                {
                                    continue;
                                }
                                let require_gtag_only = pre_len < 10;
                                let me_seq = &q_slice[raw_pre..];
                                let me_mm_lim = if (me_len >= 14 && pre_len >= 10)
                                    || (me_len >= 20 && me_len + pre_len >= 28)
                                {
                                    1u32
                                } else {
                                    0u32
                                };

                                if me_len >= SEED_K {
                                    cand_positions.clear();
                                    collect_microexon_seed_hits(
                                        gene_tx_seq,
                                        has_ambig,
                                        win_lo,
                                        win_hi,
                                        scratch,
                                        me_seq,
                                        me_mm_lim,
                                        intr_lo,
                                        intr_hi,
                                        &mut cand_positions,
                                    );
                                    for &ms in &cand_positions {
                                        let me_end = ms + me_len - 1;
                                        let Some((r1, m1)) =
                                            canonical_motif_rank(gene_tx_seq, td_prev, ms)
                                        else {
                                            continue;
                                        };
                                        let Some((r2, m2)) =
                                            canonical_motif_rank(gene_tx_seq, me_end, ta)
                                        else {
                                            continue;
                                        };
                                        if require_gtag_only && (r1 != 0 || r2 != 0) {
                                            continue;
                                        }
                                        let Some(me_mm) = count_mismatches_limited(
                                            me_seq,
                                            &gene_tx_seq[ms..ms + me_len],
                                            me_mm_lim,
                                        ) else {
                                            continue;
                                        };
                                        let tot_mm = pre_mm + me_mm;
                                        let tot_rank = r1 + r2;
                                        let cand = (
                                            tot_rank, tot_mm, ms, me_end, td_prev, td_nid, m1, m2,
                                        );
                                        match me_best {
                                            None => {
                                                me_best = Some(cand);
                                                me_tied = false;
                                            }
                                            Some(cur) => {
                                                let ord =
                                                    (tot_mm, tot_rank).cmp(&(cur.1, cur.0));
                                                if ord.is_lt() {
                                                    me_best = Some(cand);
                                                    me_tied = false;
                                                } else if ord.is_eq()
                                                    && (ms != cur.2
                                                        || me_end != cur.3
                                                        || td_prev != cur.4)
                                                {
                                                    me_tied = true;
                                                }
                                            }
                                        }
                                        if me_tied
                                            && me_best.is_some_and(|c| c.0 == 0 && c.1 == 0)
                                        {
                                            break 'acc_me_outer;
                                        }
                                    }
                                } else if intr_hi - intr_lo <= ablation.max_direct_intron {
                                    // P4: zero-allocation inline scan for 6..=9 bp microexons
                                    let b0 = me_seq[0];
                                    let b1 = me_seq[1];
                                    let b2 = me_seq[2];
                                    for ms in intr_lo..=intr_hi {
                                        if gene_tx_seq[ms] != b0
                                            || gene_tx_seq[ms + 1] != b1
                                            || gene_tx_seq[ms + 2] != b2
                                        {
                                            continue;
                                        }
                                        if gene_tx_seq[ms - 2] != b'A'
                                            || (gene_tx_seq[ms - 1] != b'G'
                                                && gene_tx_seq[ms - 1] != b'C')
                                        {
                                            continue;
                                        }
                                        if gene_tx_seq[ms + 3..ms + me_len] != me_seq[3..] {
                                            continue;
                                        }
                                        let me_end = ms + me_len - 1;
                                        let Some((r1, m1)) =
                                            canonical_motif_rank(gene_tx_seq, td_prev, ms)
                                        else {
                                            continue;
                                        };
                                        let Some((r2, m2)) =
                                            canonical_motif_rank(gene_tx_seq, me_end, ta)
                                        else {
                                            continue;
                                        };
                                        let tot_mm = pre_mm;
                                        let tot_rank = r1 + r2;
                                        let cand = (
                                            tot_rank, tot_mm, ms, me_end, td_prev, td_nid, m1, m2,
                                        );
                                        match me_best {
                                            None => {
                                                me_best = Some(cand);
                                                me_tied = false;
                                            }
                                            Some(cur) => {
                                                let ord =
                                                    (tot_mm, tot_rank).cmp(&(cur.1, cur.0));
                                                if ord.is_lt() {
                                                    me_best = Some(cand);
                                                    me_tied = false;
                                                } else if ord.is_eq()
                                                    && (ms != cur.2
                                                        || me_end != cur.3
                                                        || td_prev != cur.4)
                                                {
                                                    me_tied = true;
                                                }
                                            }
                                        }
                                        if me_tied
                                            && me_best.is_some_and(|c| c.0 == 0 && c.1 == 0)
                                        {
                                            break 'acc_me_outer;
                                        }
                                    }
                                }
                            }
                        }
                        let max_1step_mm = deferred_1step
                            .map(|d| d.0)
                            .or(tied_1step_mm)
                            .unwrap_or(u32::MAX);
                        if !me_tied {
                            if let Some((_, tot_mm, ms, me_end, td_prev, td_nid, m1, m2)) = me_best
                            {
                                if tot_mm < max_1step_mm {
                                    recorded_clip_jncs.insert((pc_idx, td_prev, ms));
                                    recorded_clip_jncs.insert((pc_idx, me_end, ta));
                                    record_novel(
                                        td_prev,
                                        ms,
                                        m1,
                                        cnt,
                                        td_nid,
                                        true,
                                        pc.sup,
                                        &anno_set,
                                        &mut novel_counts,
                                        &mut novel_at_anchor_sample,
                                    );
                                    record_novel(
                                        me_end,
                                        ta,
                                        m2,
                                        cnt,
                                        pc.key.node_id,
                                        false,
                                        pc.sup,
                                        &anno_set,
                                        &mut novel_counts,
                                        &mut novel_at_anchor_sample,
                                    );
                                    rescued_2step = true;
                                }
                            }
                        }
                    }
                    if !rescued_2step {
                        if let Some((_, td, motif_str)) = deferred_1step {
                            if qlen >= MICROEXON_MAX_LEN + 6 && td + 1 >= qlen {
                                let ref_start = td + 1 - qlen;
                                let head_len = qlen - MICROEXON_MAX_LEN;
                                if count_mismatches_limited(
                                    &q_slice[..head_len],
                                    &gene_tx_seq[ref_start..ref_start + head_len],
                                    1,
                                )
                                .is_some()
                                {
                                    long_intronic_donors.insert(td);
                                }
                            }
                            recorded_clip_jncs.insert((pc_idx, td, ta));
                            record_novel(
                                td,
                                ta,
                                motif_str,
                                cnt,
                                pc.key.node_id,
                                false,
                                pc.sup,
                                &anno_set,
                                &mut novel_counts,
                                &mut novel_at_anchor_sample,
                            );
                        }
                    }
                }
                ClipKind::MidExonDonor | ClipKind::MidExonAcceptor => {}
            }
        }

        // P1: One-Sided -> Two-Sided Microexon Completion Pass.
        // For any already-passing 1-sided intronic junction `(td, ms)` (or `(me_end, ta)`) whose
        // intronic anchor does NOT continue contiguously > MICROEXON_MAX_LEN into the intron,
        // inspect ALL `prepared_clips` on both flanking annotated exons (`td` and `ta_next`) for
        // exact 0-mm partner-exon suffix >= 6 bp and >= 2 reads across >= min_samples.
        if ablation.enable_p1 && !novel_counts.is_empty() {
            let jnc_passes_strict = |acc: &NovelAccum,
                                     td: usize,
                                     ta: usize,
                                     nov_map: &FxHashMap<(u16, bool, u32), u32>|
             -> bool {
                if acc.total_reads < cfg.min_reads || ta <= td + 1 {
                    return false;
                }
                if !track_sample {
                    return true;
                }
                let mut per_sample: FxHashMap<u32, (u32, f64)> = FxHashMap::default();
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
                        let nov_s = nov_map.get(&(nid, is_don, s_idx)).copied().unwrap_or(r_as);
                        let denom = (anno_s as f64) + (nov_s as f64);
                        if denom > 0.0 {
                            let frac = (r_as as f64) / denom;
                            if frac > entry.1 {
                                entry.1 = frac;
                            }
                        }
                    }
                }
                let min_sr = cfg.min_sample_reads.max(1);
                let passing = per_sample
                    .values()
                    .filter(|&&(s_reads, s_frac)| {
                        s_reads >= min_sr && (cfg.min_frac <= 0.0 || s_frac >= cfg.min_frac)
                    })
                    .count();
                passing >= cfg.min_samples
            };

            let anno_donor_map: FxHashMap<usize, (u16, usize)> = anno_donors
                .iter()
                .map(|&(t, nid, len)| (t, (nid, len)))
                .collect();
            let anno_acc_map: FxHashMap<usize, (u16, usize)> = anno_acceptors
                .iter()
                .map(|&(t, nid, len)| (t, (nid, len)))
                .collect();

            let mut clips_by_anchor: FxHashMap<(usize, bool), Vec<usize>> = FxHashMap::default();
            for (pi, pc) in prepared_clips.iter().enumerate() {
                match pc.key.kind() {
                    ClipKind::BoundaryDonor => {
                        clips_by_anchor.entry((pc.anchor_pos, true)).or_default().push(pi);
                    }
                    ClipKind::BoundaryAcceptor => {
                        clips_by_anchor.entry((pc.anchor_pos, false)).or_default().push(pi);
                    }
                    _ => {}
                }
            }

            let min_in = cfg.min_intron as usize;

            // (a) Left-flank `(td, ms)` passing -> complete right-flank `(me_end, ta_next)`
            let mut passing_left: Vec<(usize, usize)> = novel_counts
                .iter()
                .filter(|&(&(td, ms), acc)| {
                    anno_donor_map.contains_key(&td)
                        && !anno_acc_map.contains_key(&ms)
                        && !long_intronic_acceptors.contains(&ms)
                        && jnc_passes_strict(acc, td, ms, &novel_at_anchor_sample)
                })
                .map(|(&k, _)| k)
                .collect();
            passing_left.sort_unstable();

            for (td, ms) in passing_left {
                let (_, td_ex_len) = anno_donor_map[&td];
                // Skip if any right-flank partner in `[ms + min_len - 1, ms + max_len - 1]` already passes
                let already_two_sided = anno_acceptors.iter().any(|&(ta_next, _, _)| {
                    if ta_next < ms + me_min_len + min_in || ta_next - td > cfg.max_intron as usize
                    {
                        return false;
                    }
                    (me_min_len..=MICROEXON_MAX_LEN).any(|me_len| {
                        let me_end = ms + me_len - 1;
                        me_end + 1 + min_in <= ta_next
                            && novel_counts.get(&(me_end, ta_next)).is_some_and(|a| {
                                a.partner_completed
                                    || jnc_passes_strict(
                                        a,
                                        me_end,
                                        ta_next,
                                        &novel_at_anchor_sample,
                                    )
                            })
                    })
                });
                if already_two_sided {
                    continue;
                }

                type P1Cand = (u32, u8, usize, usize, u16, &'static str, Vec<usize>);
                let don_clips = clips_by_anchor.get(&(td, true)).map(Vec::as_slice).unwrap_or(&[]);
                let mut best_p1: Option<P1Cand> = None;
                let mut p1_tied = false;

                for me_len in me_min_len..=MICROEXON_MAX_LEN {
                    let me_end = ms + me_len - 1;
                    if me_end + 2 >= span_len {
                        continue;
                    }
                    let Some(d_code) = donor_motif_code(gene_tx_seq, me_end) else {
                        continue;
                    };
                    // Allow GT (0) and GC (1) donors; reject AT (2) in P1.
                    if d_code > 1 {
                        continue;
                    }
                    let me_ref = &gene_tx_seq[ms..=me_end];
                    for &(ta_next, ta_nid, partner_ex_len) in &anno_acceptors {
                        if ta_next < me_end + 1 + min_in {
                            continue;
                        }
                        if ta_next - td > cfg.max_intron as usize {
                            break;
                        }
                        if anno_set.contains(&(me_end, ta_next)) {
                            continue;
                        }
                        let Some((m_rank, motif_str)) =
                            canonical_motif_rank(gene_tx_seq, me_end, ta_next)
                        else {
                            continue;
                        };
                        // Allow canonical GT-AG (0) and GC-AG (1) only.
                        if m_rank > 1 {
                            continue;
                        }
                        let existing_acc = novel_counts.get(&(me_end, ta_next));
                        let existing_reads = existing_acc.map_or(0, |a| a.total_reads);
                        let mut p1_spanning_reads = 0u32;
                        let mut p1_new_reads = 0u32;
                        let mut p1_samples: FxHashSet<u32> = FxHashSet::default();
                        if track_sample {
                            if let Some(ea) = existing_acc {
                                for (&(_, _, si), &r_as) in &ea.by_anchor_sample {
                                    if r_as > 0 {
                                        p1_samples.insert(si);
                                    }
                                }
                            }
                        }
                        let mut matched_clips: Vec<usize> = Vec::new();

                        // Inspect donor-side clips at `td`
                        for &pi in don_clips {
                            let pc = &prepared_clips[pi];
                            let qlen = pc.qlen as usize;
                            if qlen < me_len + MICROEXON_MIN_EXON_SUF_LONG {
                                continue;
                            }
                            let suf_len = (qlen - me_len).min(partner_ex_len);
                            if suf_len < MICROEXON_MIN_EXON_SUF_LONG || ta_next + suf_len > span_len
                            {
                                continue;
                            }
                            // For non-GT-AG (`GC-AG`), require either `>= 10 bp` partner suffix or
                            // corroborating existing 1-step support on `(me_end, ta_next)`.
                            if m_rank > 0 && suf_len < 10 && existing_reads == 0 {
                                continue;
                            }
                            let clen = unpack_clip_2bit(
                                pc.key.seq_packed_u128(),
                                pc.key.seq_len(),
                                &mut clip_buf,
                            );
                            let b_off = pc.key.cut_or_off as usize;
                            let q_slice = &clip_buf[b_off..clen];
                            let tot_cmp_len = me_len + suf_len;
                            let allow_1mm = tot_cmp_len >= 28;
                            let suf_mm_lim = if allow_1mm && suf_len >= 10 { 1u32 } else { 0u32 };
                            let Some(suf_mm) = count_mismatches_limited(
                                &q_slice[me_len..me_len + suf_len],
                                &gene_tx_seq[ta_next..ta_next + suf_len],
                                suf_mm_lim,
                            ) else {
                                continue;
                            };
                            let me_mm_lim = if allow_1mm {
                                1u32.saturating_sub(suf_mm)
                            } else {
                                0u32
                            };
                            if count_mismatches_limited(&q_slice[..me_len], me_ref, me_mm_lim)
                                .is_none()
                            {
                                continue;
                            }
                            // Guard: do not count clip if intron continuation matches partner suffix verbatim
                            let suf = &q_slice[me_len..me_len + suf_len];
                            if me_end + 1 + suf_len <= span_len
                                && suf == &gene_tx_seq[me_end + 1..me_end + 1 + suf_len]
                            {
                                continue;
                            }
                            let c_tot = pc.sup.total();
                            p1_spanning_reads = p1_spanning_reads.saturating_add(c_tot);
                            if !recorded_clip_jncs.contains(&(pi, me_end, ta_next)) {
                                p1_new_reads = p1_new_reads.saturating_add(c_tot);
                            }
                            if track_sample {
                                for &(si, sc) in pc.sup.samples(clip_side).as_slice() {
                                    if sc > 0 {
                                        p1_samples.insert(si);
                                    }
                                }
                            }
                            matched_clips.push(pi);
                        }

                        // Inspect partner acceptor-side clips at `ta_next`
                        let acc_clips = clips_by_anchor
                            .get(&(ta_next, false))
                            .map(Vec::as_slice)
                            .unwrap_or(&[]);
                        for &pi in acc_clips {
                            let pc = &prepared_clips[pi];
                            let qlen = pc.qlen as usize;
                            if qlen < me_len + MICROEXON_MIN_EXON_SUF_LONG {
                                continue;
                            }
                            let raw_pre = qlen - me_len;
                            let pre_len = raw_pre.min(td_ex_len);
                            if pre_len < MICROEXON_MIN_EXON_SUF_LONG || td + 1 < pre_len {
                                continue;
                            }
                            if m_rank > 0 && pre_len < 10 && existing_reads == 0 {
                                continue;
                            }
                            let clen = unpack_clip_2bit(
                                pc.key.seq_packed_u128(),
                                pc.key.seq_len(),
                                &mut clip_buf,
                            );
                            let b_off = pc.key.cut_or_off as usize;
                            let q_slice = &clip_buf[..clen - b_off];
                            let tot_cmp_len = me_len + pre_len;
                            let allow_1mm = tot_cmp_len >= 28;
                            let pre_mm_lim = if allow_1mm && pre_len >= 10 { 1u32 } else { 0u32 };
                            let Some(pre_mm) = count_mismatches_limited(
                                &q_slice[raw_pre - pre_len..raw_pre],
                                &gene_tx_seq[td + 1 - pre_len..td + 1],
                                pre_mm_lim,
                            ) else {
                                continue;
                            };
                            let me_mm_lim = if allow_1mm {
                                1u32.saturating_sub(pre_mm)
                            } else {
                                0u32
                            };
                            if count_mismatches_limited(&q_slice[raw_pre..], me_ref, me_mm_lim)
                                .is_none()
                            {
                                continue;
                            }
                            let pre = &q_slice[raw_pre - pre_len..raw_pre];
                            if ms >= pre_len && pre == &gene_tx_seq[ms - pre_len..ms] {
                                continue;
                            }
                            let c_tot = pc.sup.total();
                            p1_spanning_reads = p1_spanning_reads.saturating_add(c_tot);
                            if !recorded_clip_jncs.contains(&(pi, me_end, ta_next)) {
                                p1_new_reads = p1_new_reads.saturating_add(c_tot);
                            }
                            if track_sample {
                                for &(si, sc) in pc.sup.samples(clip_side).as_slice() {
                                    if sc > 0 {
                                        p1_samples.insert(si);
                                    }
                                }
                            }
                            matched_clips.push(pi);
                        }

                        // Combine existing 1-step intronic reads on `(me_end, ta_next)` with
                        // newly matched spanning clips, still requiring >= 1 physical spanning
                        // clip linking `td -> [ms..=me_end] -> ta_next`.
                        let combined_reads = existing_reads.saturating_add(p1_new_reads);
                        let req_reads = cfg.min_reads.clamp(1, 2);
                        if p1_spanning_reads == 0
                            || combined_reads < req_reads
                            || (track_sample && p1_samples.len() < cfg.min_samples)
                        {
                            continue;
                        }
                        let inv_rank = 1u8.saturating_sub(m_rank);
                        match best_p1 {
                            None => {
                                best_p1 = Some((
                                    combined_reads,
                                    inv_rank,
                                    me_end,
                                    ta_next,
                                    ta_nid,
                                    motif_str,
                                    matched_clips,
                                ));
                                p1_tied = false;
                            }
                            Some(ref cur) => {
                                let ord = (combined_reads, inv_rank).cmp(&(cur.0, cur.1));
                                if ord.is_gt() {
                                    best_p1 = Some((
                                        combined_reads,
                                        inv_rank,
                                        me_end,
                                        ta_next,
                                        ta_nid,
                                        motif_str,
                                        matched_clips,
                                    ));
                                    p1_tied = false;
                                } else if ord.is_eq() && (me_end != cur.2 || ta_next != cur.3) {
                                    p1_tied = true;
                                }
                            }
                        }
                    }
                }

                if !p1_tied {
                    if let Some((_, _, me_end, ta_next, ta_nid, motif_str, matched_clips)) = best_p1
                    {
                        for pi in matched_clips {
                            if recorded_clip_jncs.insert((pi, me_end, ta_next)) {
                                let pc = &prepared_clips[pi];
                                record_novel(
                                    me_end,
                                    ta_next,
                                    motif_str,
                                    pc.sup.total(),
                                    ta_nid,
                                    false,
                                    pc.sup,
                                    &anno_set,
                                    &mut novel_counts,
                                    &mut novel_at_anchor_sample,
                                );
                            }
                        }
                        if let Some(acc) = novel_counts.get_mut(&(me_end, ta_next)) {
                            acc.partner_completed = true;
                        }
                    }
                }
            }

            // (b) Right-flank `(me_end, ta)` passing -> complete left-flank `(td_prev, ms)`
            let mut passing_right: Vec<(usize, usize)> = novel_counts
                .iter()
                .filter(|&(&(me_end, ta), acc)| {
                    !acc.partner_completed
                        && anno_acc_map.contains_key(&ta)
                        && !anno_donor_map.contains_key(&me_end)
                        && !long_intronic_donors.contains(&me_end)
                        && jnc_passes_strict(acc, me_end, ta, &novel_at_anchor_sample)
                })
                .map(|(&k, _)| k)
                .collect();
            passing_right.sort_unstable();

            for (me_end, ta) in passing_right {
                let (_, ta_ex_len) = anno_acc_map[&ta];
                let already_two_sided = anno_donors.iter().any(|&(td_prev, _, _)| {
                    if td_prev + me_min_len + min_in > me_end
                        || ta.saturating_sub(td_prev) > cfg.max_intron as usize
                    {
                        return false;
                    }
                    (me_min_len..=MICROEXON_MAX_LEN).any(|me_len| {
                        me_end + 1 >= me_len && {
                            let ms = me_end + 1 - me_len;
                            td_prev + 1 + min_in <= ms
                                && novel_counts.get(&(td_prev, ms)).is_some_and(|a| {
                                    a.partner_completed
                                        || jnc_passes_strict(
                                            a,
                                            td_prev,
                                            ms,
                                            &novel_at_anchor_sample,
                                        )
                                })
                        }
                    })
                });
                if already_two_sided {
                    continue;
                }

                type P1Cand = (u32, u8, usize, usize, u16, &'static str, Vec<usize>);
                let acc_clips = clips_by_anchor.get(&(ta, false)).map(Vec::as_slice).unwrap_or(&[]);
                let mut best_p1: Option<P1Cand> = None;
                let mut p1_tied = false;

                for me_len in me_min_len..=MICROEXON_MAX_LEN {
                    if me_end + 1 < me_len + 2 {
                        continue;
                    }
                    let ms = me_end + 1 - me_len;
                    if acceptor_motif_code(gene_tx_seq, ms) != Some(0) {
                        continue;
                    }
                    let me_ref = &gene_tx_seq[ms..=me_end];
                    for &(td_prev, td_nid, partner_ex_len) in anno_donors.iter().rev() {
                        if td_prev + 1 + min_in > ms {
                            continue;
                        }
                        if ta - td_prev > cfg.max_intron as usize {
                            break;
                        }
                        if anno_set.contains(&(td_prev, ms)) {
                            continue;
                        }
                        let Some((m_rank, motif_str)) =
                            canonical_motif_rank(gene_tx_seq, td_prev, ms)
                        else {
                            continue;
                        };
                        if m_rank > 1 {
                            continue;
                        }
                        let existing_acc = novel_counts.get(&(td_prev, ms));
                        let existing_reads = existing_acc.map_or(0, |a| a.total_reads);
                        let mut p1_spanning_reads = 0u32;
                        let mut p1_new_reads = 0u32;
                        let mut p1_samples: FxHashSet<u32> = FxHashSet::default();
                        if track_sample {
                            if let Some(ea) = existing_acc {
                                for (&(_, _, si), &r_as) in &ea.by_anchor_sample {
                                    if r_as > 0 {
                                        p1_samples.insert(si);
                                    }
                                }
                            }
                        }
                        let mut matched_clips: Vec<usize> = Vec::new();

                        // Inspect acceptor-side clips at `ta`
                        for &pi in acc_clips {
                            let pc = &prepared_clips[pi];
                            let qlen = pc.qlen as usize;
                            if qlen < me_len + MICROEXON_MIN_EXON_SUF_LONG {
                                continue;
                            }
                            let raw_pre = qlen - me_len;
                            let pre_len = raw_pre.min(partner_ex_len);
                            if pre_len < MICROEXON_MIN_EXON_SUF_LONG || td_prev + 1 < pre_len {
                                continue;
                            }
                            if m_rank > 0 && pre_len < 10 && existing_reads == 0 {
                                continue;
                            }
                            let clen = unpack_clip_2bit(
                                pc.key.seq_packed_u128(),
                                pc.key.seq_len(),
                                &mut clip_buf,
                            );
                            let b_off = pc.key.cut_or_off as usize;
                            let q_slice = &clip_buf[..clen - b_off];
                            let tot_cmp_len = me_len + pre_len;
                            let allow_1mm = tot_cmp_len >= 28;
                            let pre_mm_lim = if allow_1mm && pre_len >= 10 { 1u32 } else { 0u32 };
                            let Some(pre_mm) = count_mismatches_limited(
                                &q_slice[raw_pre - pre_len..raw_pre],
                                &gene_tx_seq[td_prev + 1 - pre_len..td_prev + 1],
                                pre_mm_lim,
                            ) else {
                                continue;
                            };
                            let me_mm_lim = if allow_1mm {
                                1u32.saturating_sub(pre_mm)
                            } else {
                                0u32
                            };
                            if count_mismatches_limited(&q_slice[raw_pre..], me_ref, me_mm_lim)
                                .is_none()
                            {
                                continue;
                            }
                            let pre = &q_slice[raw_pre - pre_len..raw_pre];
                            if ms >= pre_len && pre == &gene_tx_seq[ms - pre_len..ms] {
                                continue;
                            }
                            let c_tot = pc.sup.total();
                            p1_spanning_reads = p1_spanning_reads.saturating_add(c_tot);
                            if !recorded_clip_jncs.contains(&(pi, td_prev, ms)) {
                                p1_new_reads = p1_new_reads.saturating_add(c_tot);
                            }
                            if track_sample {
                                for &(si, sc) in pc.sup.samples(clip_side).as_slice() {
                                    if sc > 0 {
                                        p1_samples.insert(si);
                                    }
                                }
                            }
                            matched_clips.push(pi);
                        }

                        // Inspect partner donor-side clips at `td_prev`
                        let don_clips = clips_by_anchor
                            .get(&(td_prev, true))
                            .map(Vec::as_slice)
                            .unwrap_or(&[]);
                        for &pi in don_clips {
                            let pc = &prepared_clips[pi];
                            let qlen = pc.qlen as usize;
                            if qlen < me_len + MICROEXON_MIN_EXON_SUF_LONG {
                                continue;
                            }
                            let suf_len = (qlen - me_len).min(ta_ex_len);
                            if suf_len < MICROEXON_MIN_EXON_SUF_LONG || ta + suf_len > span_len {
                                continue;
                            }
                            if m_rank > 0 && suf_len < 10 && existing_reads == 0 {
                                continue;
                            }
                            let clen = unpack_clip_2bit(
                                pc.key.seq_packed_u128(),
                                pc.key.seq_len(),
                                &mut clip_buf,
                            );
                            let b_off = pc.key.cut_or_off as usize;
                            let q_slice = &clip_buf[b_off..clen];
                            let tot_cmp_len = me_len + suf_len;
                            let allow_1mm = tot_cmp_len >= 28;
                            let suf_mm_lim = if allow_1mm && suf_len >= 10 { 1u32 } else { 0u32 };
                            let Some(suf_mm) = count_mismatches_limited(
                                &q_slice[me_len..me_len + suf_len],
                                &gene_tx_seq[ta..ta + suf_len],
                                suf_mm_lim,
                            ) else {
                                continue;
                            };
                            let me_mm_lim = if allow_1mm {
                                1u32.saturating_sub(suf_mm)
                            } else {
                                0u32
                            };
                            if count_mismatches_limited(&q_slice[..me_len], me_ref, me_mm_lim)
                                .is_none()
                            {
                                continue;
                            }
                            let suf = &q_slice[me_len..me_len + suf_len];
                            if me_end + 1 + suf_len <= span_len
                                && suf == &gene_tx_seq[me_end + 1..me_end + 1 + suf_len]
                            {
                                continue;
                            }
                            let c_tot = pc.sup.total();
                            p1_spanning_reads = p1_spanning_reads.saturating_add(c_tot);
                            if !recorded_clip_jncs.contains(&(pi, td_prev, ms)) {
                                p1_new_reads = p1_new_reads.saturating_add(c_tot);
                            }
                            if track_sample {
                                for &(si, sc) in pc.sup.samples(clip_side).as_slice() {
                                    if sc > 0 {
                                        p1_samples.insert(si);
                                    }
                                }
                            }
                            matched_clips.push(pi);
                        }

                        let combined_reads = existing_reads.saturating_add(p1_new_reads);
                        let req_reads = cfg.min_reads.clamp(1, 2);
                        if p1_spanning_reads == 0
                            || combined_reads < req_reads
                            || (track_sample && p1_samples.len() < cfg.min_samples)
                        {
                            continue;
                        }
                        let inv_rank = 1u8.saturating_sub(m_rank);
                        match best_p1 {
                            None => {
                                best_p1 = Some((
                                    combined_reads,
                                    inv_rank,
                                    td_prev,
                                    ms,
                                    td_nid,
                                    motif_str,
                                    matched_clips,
                                ));
                                p1_tied = false;
                            }
                            Some(ref cur) => {
                                let ord = (combined_reads, inv_rank).cmp(&(cur.0, cur.1));
                                if ord.is_gt() {
                                    best_p1 = Some((
                                        combined_reads,
                                        inv_rank,
                                        td_prev,
                                        ms,
                                        td_nid,
                                        motif_str,
                                        matched_clips,
                                    ));
                                    p1_tied = false;
                                } else if ord.is_eq() && (td_prev != cur.2 || ms != cur.3) {
                                    p1_tied = true;
                                }
                            }
                        }
                    }
                }

                if !p1_tied {
                    if let Some((_, _, td_prev, ms, td_nid, motif_str, matched_clips)) = best_p1 {
                        for pi in matched_clips {
                            if recorded_clip_jncs.insert((pi, td_prev, ms)) {
                                let pc = &prepared_clips[pi];
                                record_novel(
                                    td_prev,
                                    ms,
                                    motif_str,
                                    pc.sup.total(),
                                    td_nid,
                                    true,
                                    pc.sup,
                                    &anno_set,
                                    &mut novel_counts,
                                    &mut novel_at_anchor_sample,
                                );
                            }
                        }
                        if let Some(acc) = novel_counts.get_mut(&(td_prev, ms)) {
                            acc.partner_completed = true;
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
        let eff_min_reads = if acc.partner_completed {
            cfg.min_reads.clamp(1, 2)
        } else {
            cfg.min_reads
        };
        if reads < eff_min_reads || ta <= td + 1 {
            continue;
        }
        if track_sample {
            // Evaluate `(sample_reads, sample_max_frac)` JOINTLY per individual sample `s_idx` so
            // at least one sample must simultaneously satisfy `--min-sample-reads` AND `--min-frac`
            // (preventing a noisy deep sample + a 1/1 unexpressed sample from jointly passing).
            let mut per_sample: FxHashMap<u32, (u32, f64)> = FxHashMap::default();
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
            let min_sr = if acc.partner_completed {
                1
            } else {
                cfg.min_sample_reads.max(1)
            };
            let passing_samples = per_sample
                .values()
                .filter(|&&(s_reads, s_frac)| {
                    s_reads >= min_sr && (cfg.min_frac <= 0.0 || s_frac >= cfg.min_frac)
                })
                .count();
            if passing_samples < cfg.min_samples {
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

/// Ranked canonical mammalian polyadenylation signal (PAS) hexamers scanned in `[-40, -10]`
/// upstream of each discovered cleavage peak.
const CANONICAL_PAS_HEXAMERS: [&[u8; 6]; 12] = [
    b"AATAAA", b"ATTAAA", b"TATAAA", b"AGTAAA", b"AATACA", b"CATAAA",
    b"AATATA", b"GATAAA", b"AATGAA", b"AATAAT", b"AAGAAA", b"ACTAAA",
];

#[inline]
fn norm_base_upper(b: u8) -> u8 {
    match b {
        b'a' | b'A' => b'A',
        b'c' | b'C' => b'C',
        b'g' | b'G' => b'G',
        b't' | b'T' | b'u' | b'U' => b'T',
        _ => b'N',
    }
}

#[inline]
fn comp_base_upper(b: u8) -> u8 {
    match b {
        b'a' | b'A' => b'T',
        b'c' | b'C' => b'G',
        b'g' | b'G' => b'C',
        b't' | b'T' | b'u' | b'U' => b'A',
        _ => b'N',
    }
}

/// Extract transcript-oriented genomic context `[-9, +20]` (10 bases ending at the last aligned
/// base plus 20 downstream bases) around 1-based `cleavage_1based` from a genomic slice `win_seq`
/// starting at 0-based `win_lo` (covering `[pos0.saturating_sub(40), (pos0 + 41).min(chrom_len))`)
/// and check for internal oligo-dT priming.
fn is_genomic_polya_internal_priming_window(
    win_seq: &[u8],
    win_lo: usize,
    chrom_len: usize,
    cleavage_1based: u32,
    is_pos: bool,
) -> bool {
    let pos0 = match (cleavage_1based as usize).checked_sub(1) {
        Some(p) if p < chrom_len => p,
        _ => return false,
    };
    let mut up = [b'N'; 10];
    let mut down = [b'N'; 20];
    let (up_len, down_len) = if is_pos {
        let us = pos0.saturating_sub(9);
        let ue = pos0 + 1;
        let ul = ue - us;
        for (dst, &src) in up[10 - ul..].iter_mut().zip(&win_seq[(us - win_lo)..(ue - win_lo)]) {
            *dst = norm_base_upper(src);
        }
        let ds = (pos0 + 1).min(chrom_len);
        let de = (pos0 + 21).min(chrom_len);
        let dl = de - ds;
        for (dst, &src) in down[..dl].iter_mut().zip(&win_seq[(ds - win_lo)..(de - win_lo)]) {
            *dst = norm_base_upper(src);
        }
        (ul, dl)
    } else {
        let us = pos0;
        let ue = (pos0 + 10).min(chrom_len);
        let ul = ue - us;
        for (dst, &src) in up[10 - ul..]
            .iter_mut()
            .zip(win_seq[(us - win_lo)..(ue - win_lo)].iter().rev())
        {
            *dst = comp_base_upper(src);
        }
        let de = pos0;
        let ds = pos0.saturating_sub(20);
        let dl = de - ds;
        for (dst, &src) in down[..dl]
            .iter_mut()
            .zip(win_seq[(ds - win_lo)..(de - win_lo)].iter().rev())
        {
            *dst = comp_base_upper(src);
        }
        (ul, dl)
    };
    check_polya_internal_priming_slices(&up[10 - up_len..], &down[..down_len])
}

/// Same internal-priming check operating directly on an already normalized, transcript-oriented
/// gene sequence `tx_seq` covering genomic 0-based `[win_lo, win_hi)`.
fn is_genomic_polya_internal_priming_tx(
    tx_seq: &[u8],
    win_lo: usize,
    win_hi: usize,
    chrom_len: usize,
    cleavage_1based: u32,
    is_pos: bool,
) -> bool {
    let pos0 = match (cleavage_1based as usize).checked_sub(1) {
        Some(p) if p < chrom_len => p,
        _ => return false,
    };
    let (up_slice, down_slice) = if is_pos {
        let us = pos0.saturating_sub(9);
        let ue = pos0 + 1;
        let ds = (pos0 + 1).min(chrom_len);
        let de = (pos0 + 21).min(chrom_len);
        (
            &tx_seq[(us - win_lo)..(ue - win_lo)],
            &tx_seq[(ds - win_lo)..(de - win_lo)],
        )
    } else {
        let us = pos0;
        let ue = (pos0 + 10).min(chrom_len);
        let ds = pos0.saturating_sub(20);
        let de = pos0;
        (
            &tx_seq[(win_hi - ue)..(win_hi - us)],
            &tx_seq[(win_hi - de)..(win_hi - ds)],
        )
    };
    check_polya_internal_priming_slices(up_slice, down_slice)
}

fn check_polya_internal_priming_slices(up_slice: &[u8], d_slice: &[u8]) -> bool {
    if crate::quant::apa::is_internal_priming_tract(d_slice, 0) {
        return true;
    }
    let a_in_6 = d_slice[..d_slice.len().min(6)]
        .iter()
        .filter(|&&b| b == b'A')
        .count();
    if a_in_6 >= 5 {
        return true;
    }
    let mut span = [b'N'; 20];
    let mut s_len = 0usize;
    for &b in up_slice {
        span[s_len] = b;
        s_len += 1;
    }
    for &b in &d_slice[..d_slice.len().min(10)] {
        if s_len < span.len() {
            span[s_len] = b;
            s_len += 1;
        }
    }
    crate::quant::apa::is_internal_priming_tract(&span[..s_len], 0)
}

/// Scan transcript-oriented upstream `[-40, -10]` relative to 1-based `peak_1based` for the
/// highest-ranked canonical mammalian PAS hexamer, returning `"NONE"` if none is found.
fn find_upstream_pas_hexamer_window(
    win_seq: &[u8],
    win_lo: usize,
    chrom_len: usize,
    peak_1based: u32,
    is_pos: bool,
) -> &'static str {
    let pos0 = match (peak_1based as usize).checked_sub(1) {
        Some(p) if p < chrom_len => p,
        _ => return "NONE",
    };
    let mut up = [b'N'; 31];
    let len = if is_pos {
        let e = pos0.saturating_sub(9);
        let s = pos0.saturating_sub(40);
        let n = e.saturating_sub(s).min(up.len());
        for (dst, &src) in up.iter_mut().zip(&win_seq[(s - win_lo)..(s - win_lo + n)]) {
            *dst = norm_base_upper(src);
        }
        n
    } else {
        let s = (pos0 + 10).min(chrom_len);
        let e = (pos0 + 41).min(chrom_len);
        let n = e.saturating_sub(s).min(up.len());
        for (dst, &src) in up
            .iter_mut()
            .zip(win_seq[(s - win_lo)..(s - win_lo + n)].iter().rev())
        {
            *dst = comp_base_upper(src);
        }
        n
    };
    find_pas_hexamer_in_window(&up[..len])
}

fn find_upstream_pas_hexamer_tx(
    tx_seq: &[u8],
    win_lo: usize,
    win_hi: usize,
    chrom_len: usize,
    peak_1based: u32,
    is_pos: bool,
) -> &'static str {
    let pos0 = match (peak_1based as usize).checked_sub(1) {
        Some(p) if p < chrom_len => p,
        _ => return "NONE",
    };
    let window = if is_pos {
        let e = pos0.saturating_sub(9);
        let s = pos0.saturating_sub(40);
        let n = e.saturating_sub(s).min(31);
        &tx_seq[(s - win_lo)..(s - win_lo + n)]
    } else {
        let s = (pos0 + 10).min(chrom_len);
        let e = (pos0 + 41).min(chrom_len);
        let n = e.saturating_sub(s).min(31);
        &tx_seq[(win_hi - (s + n))..(win_hi - s)]
    };
    find_pas_hexamer_in_window(window)
}

fn find_pas_hexamer_in_window(window: &[u8]) -> &'static str {
    if window.len() < 6 {
        return "NONE";
    }
    for hex in CANONICAL_PAS_HEXAMERS {
        if window.windows(6).any(|w| w == hex) {
            return std::str::from_utf8(hex).unwrap_or("NONE");
        }
    }
    "NONE"
}

/// Validate, internal-priming-filter, cluster (`±15 bp` peak-first), and annotate de novo
/// poly(A)-clipped cleavage sites for one gene against its chromosome sequence.
struct RawPasCluster {
    chrom_id: u32,
    chrom: String,
    cluster_start: u32,
    cluster_end: u32,
    peak: u32,
    is_pos_strand: bool,
    reads: u32,
    gene_id: String,
    pas_signal: &'static str,
    per_sample: FxHashMap<u32, u32>,
}

/// Filter internal-priming artifacts and cluster remaining cleavage sites within
/// `±PAS_CLUSTER_WINDOW` bp for one gene, retaining `per_sample` counts for exact cross-gene
/// same-strand deduplication and cohort filtering.
#[allow(clippy::too_many_arguments)]
fn discover_gene_pas_sites_with<F, H>(
    idx: &MmapIndex,
    gene_id: u32,
    chrom_name: &str,
    chrom_len: usize,
    raw_sites: &FxHashMap<u32, ClipSupport>,
    pas_side: &[Vec<(u32, u32)>],
    mut is_internal_priming: F,
    mut find_hexamer: H,
) -> Vec<RawPasCluster>
where
    F: FnMut(u32) -> bool,
    H: FnMut(u32) -> &'static str,
{
    let gene = &idx.genes()[gene_id as usize];
    let is_pos = gene.is_pos_strand();
    let mut valid: Vec<(u32, ClipSupport)> = Vec::with_capacity(raw_sites.len());
    for (&pos, &sup) in raw_sites {
        if pos == 0 || (pos as usize) > chrom_len {
            continue;
        }
        if is_internal_priming(pos) {
            continue;
        }
        valid.push((pos, sup));
    }
    if valid.is_empty() {
        return Vec::new();
    }

    // Greedy peak-first clustering within ±PAS_CLUSTER_WINDOW bp (prevents single-linkage chaining)
    valid.sort_by(|a, b| b.1.total().cmp(&a.1.total()).then_with(|| a.0.cmp(&b.0)));
    struct PasCluster {
        peak: u32,
        peak_reads: u32,
        cluster_start: u32,
        cluster_end: u32,
        reads: u32,
        per_sample: FxHashMap<u32, u32>,
    }
    let mut clusters: Vec<PasCluster> = Vec::new();
    for (pos, sup) in valid {
        let mut best_ci: Option<(usize, u32, u32)> = None;
        for (ci, cl) in clusters.iter().enumerate() {
            let d = pos.abs_diff(cl.peak);
            if d <= PAS_CLUSTER_WINDOW {
                match best_ci {
                    None => best_ci = Some((ci, d, cl.peak_reads)),
                    Some((_, bd, br)) => {
                        if d < bd || (d == bd && cl.peak_reads > br) {
                            best_ci = Some((ci, d, cl.peak_reads));
                        }
                    }
                }
            }
        }
        if let Some((ci, _, _)) = best_ci {
            let cl = &mut clusters[ci];
            cl.reads = cl.reads.saturating_add(sup.total());
            cl.cluster_start = cl.cluster_start.min(pos);
            cl.cluster_end = cl.cluster_end.max(pos);
            for &(s_idx, cnt) in sup.samples(pas_side).as_slice() {
                let e = cl.per_sample.entry(s_idx).or_insert(0);
                *e = e.saturating_add(cnt);
            }
        } else {
            let mut per_sample: FxHashMap<u32, u32> = FxHashMap::default();
            for &(s_idx, cnt) in sup.samples(pas_side).as_slice() {
                let e = per_sample.entry(s_idx).or_insert(0);
                *e = e.saturating_add(cnt);
            }
            clusters.push(PasCluster {
                peak: pos,
                peak_reads: sup.total(),
                cluster_start: pos,
                cluster_end: pos,
                reads: sup.total(),
                per_sample,
            });
        }
    }

    let gstr = idx.get_str(gene.gene_id);
    let mut out = Vec::with_capacity(clusters.len());
    for cl in clusters {
        let pas_signal = find_hexamer(cl.peak);
        out.push(RawPasCluster {
            chrom_id: gene.chrom_id,
            chrom: chrom_name.to_owned(),
            cluster_start: cl.cluster_start,
            cluster_end: cl.cluster_end,
            peak: cl.peak,
            is_pos_strand: is_pos,
            reads: cl.reads,
            gene_id: gstr.to_owned(),
            pas_signal,
            per_sample: cl.per_sample,
        });
    }
    out
}

fn discover_gene_pas_sites(
    idx: &MmapIndex,
    gene_id: u32,
    chrom_name: &str,
    chrom_seq: &[u8],
    raw_sites: &FxHashMap<u32, ClipSupport>,
    pas_side: &[Vec<(u32, u32)>],
) -> Vec<RawPasCluster> {
    let is_pos = idx.genes()[gene_id as usize].is_pos_strand();
    let chrom_len = chrom_seq.len();
    discover_gene_pas_sites_with(
        idx,
        gene_id,
        chrom_name,
        chrom_len,
        raw_sites,
        pas_side,
        |pos| is_genomic_polya_internal_priming_window(chrom_seq, 0, chrom_len, pos, is_pos),
        |peak| find_upstream_pas_hexamer_window(chrom_seq, 0, chrom_len, peak, is_pos),
    )
}

#[allow(clippy::too_many_arguments)]
fn discover_gene_pas_sites_from_fai(
    idx: &MmapIndex,
    gene_id: u32,
    chrom_name: &str,
    entry: &FaiEntry,
    raw_sites: &FxHashMap<u32, ClipSupport>,
    pas_side: &[Vec<(u32, u32)>],
    loaded_tx: Option<(&[u8], usize, usize)>,
    file: &mut File,
    raw_buf: &mut Vec<u8>,
    pas_seq_buf: &mut Vec<u8>,
    pas_windows: &mut Vec<(usize, usize, usize)>,
    pas_positions: &mut Vec<u32>,
) -> std::result::Result<Vec<RawPasCluster>, ()> {
    let chrom_len = entry.length as usize;
    let is_pos = idx.genes()[gene_id as usize].is_pos_strand();

    // Fast path when SJ discovery already loaded `[win_lo, win_hi)` covering every PAS ±40 bp window.
    if let Some((tx_seq, win_lo, win_hi)) = loaded_tx {
        let all_covered = raw_sites.keys().all(|&pos| {
            if pos == 0 || (pos as usize) > chrom_len {
                return true;
            }
            let pos0 = pos as usize - 1;
            pos0.saturating_sub(40) >= win_lo && (pos0 + 41).min(chrom_len) <= win_hi
        });
        if all_covered {
            return Ok(discover_gene_pas_sites_with(
                idx,
                gene_id,
                chrom_name,
                chrom_len,
                raw_sites,
                pas_side,
                |pos| {
                    is_genomic_polya_internal_priming_tx(tx_seq, win_lo, win_hi, chrom_len, pos, is_pos)
                },
                |peak| find_upstream_pas_hexamer_tx(tx_seq, win_lo, win_hi, chrom_len, peak, is_pos),
            ));
        }
    }

    // Coalesce `±40 bp` windows around valid raw PAS sites and seek only those intervals.
    pas_positions.clear();
    for &pos in raw_sites.keys() {
        if pos > 0 && (pos as usize) <= chrom_len {
            pas_positions.push(pos);
        }
    }
    if pas_positions.is_empty() {
        return Ok(Vec::new());
    }
    pas_positions.sort_unstable();

    pas_seq_buf.clear();
    pas_windows.clear();
    let mut cur_lo = (pas_positions[0] as usize - 1).saturating_sub(40);
    let mut cur_hi = ((pas_positions[0] as usize - 1) + 41).min(chrom_len);
    for &pos in &pas_positions[1..] {
        let pos0 = pos as usize - 1;
        let lo = pos0.saturating_sub(40);
        let hi = (pos0 + 41).min(chrom_len);
        if lo <= cur_hi.saturating_add(PAS_WINDOW_MERGE_GAP) {
            cur_hi = cur_hi.max(hi);
        } else {
            let off = pas_seq_buf.len();
            append_fai_norm_genomic(file, entry, cur_lo, cur_hi, raw_buf, pas_seq_buf)?;
            pas_windows.push((cur_lo, cur_hi, off));
            cur_lo = lo;
            cur_hi = hi;
        }
    }
    let off = pas_seq_buf.len();
    append_fai_norm_genomic(file, entry, cur_lo, cur_hi, raw_buf, pas_seq_buf)?;
    pas_windows.push((cur_lo, cur_hi, off));

    let windows: &[(usize, usize, usize)] = pas_windows.as_slice();
    let seq_buf: &[u8] = pas_seq_buf.as_slice();
    let lookup_win = |pos: u32| -> (&[u8], usize) {
        let pos0 = pos as usize - 1;
        let wi = windows
            .partition_point(|&(w_lo, _, _)| w_lo <= pos0)
            .saturating_sub(1);
        let (w_lo, w_hi, buf_off) = windows[wi];
        (&seq_buf[buf_off..buf_off + (w_hi - w_lo)], w_lo)
    };
    Ok(discover_gene_pas_sites_with(
        idx,
        gene_id,
        chrom_name,
        chrom_len,
        raw_sites,
        pas_side,
        |pos| {
            let (wseq, wlo) = lookup_win(pos);
            is_genomic_polya_internal_priming_window(wseq, wlo, chrom_len, pos, is_pos)
        },
        |peak| {
            let (wseq, wlo) = lookup_win(peak);
            find_upstream_pas_hexamer_window(wseq, wlo, chrom_len, peak, is_pos)
        },
    ))
}

/// Run the full two-pass `langur discover` pipeline over one or more FASTQ samples against
/// `idx` and `fasta_path`, returning sorted novel splice junctions and summary metrics.
pub fn discover_novel_junctions(
    idx: &MmapIndex,
    fasta_path: &Path,
    samples: &[DiscoverSample],
    cfg: &DiscoverConfig,
) -> Result<(Vec<DiscoveredJunction>, DiscoverSummary)> {
    let (jncs, _pas, summary) = discover_novel_features(idx, fasta_path, samples, cfg)?;
    Ok((jncs, summary))
}

/// Run the full two-pass `langur discover` pipeline, returning sorted novel splice junctions,
/// optional de novo poly(A)-clipped cleavage-site clusters (when `cfg.discover_pas` is `true`),
/// and summary metrics.
pub fn discover_novel_features(
    idx: &MmapIndex,
    fasta_path: &Path,
    samples: &[DiscoverSample],
    cfg: &DiscoverConfig,
) -> Result<(Vec<DiscoveredJunction>, Vec<DiscoveredPasSite>, DiscoverSummary)> {
    discover_novel_features_with_ablation(idx, fasta_path, samples, cfg, MicroexonAblation::DEFAULT)
}

fn discover_novel_features_with_ablation(
    idx: &MmapIndex,
    fasta_path: &Path,
    samples: &[DiscoverSample],
    cfg: &DiscoverConfig,
    ablation: MicroexonAblation,
) -> Result<(Vec<DiscoveredJunction>, Vec<DiscoveredPasSite>, DiscoverSummary)> {
    cfg.validate()?;
    if samples.is_empty() {
        return Err(LangurError::InvalidParam(
            "langur discover requires at least one FASTQ input".into(),
        ));
    }
    if cfg.min_samples > samples.len() {
        eprintln!(
            "langur discover: WARNING — --min-samples ({}) exceeds input sample count ({}); no features can pass.",
            cfg.min_samples,
            samples.len()
        );
        return Ok((Vec::new(), Vec::new(), DiscoverSummary::default()));
    }

    // Pass 1: Parallel FASTQ stream collecting collapsed boundary soft-clips per gene,
    // optional de novo poly(A) soft-clips (`--pas-out`), and (when `--min-frac > 0`)
    // lock-free per-sample annotated splice-anchor read counts.
    let t1 = Instant::now();
    let track_sample = cfg.min_frac > 0.0 || cfg.min_sample_reads > 0 || cfg.min_samples > 1;
    let sharded = ShardedGlobalDiscover::new(track_sample, cfg.min_frac > 0.0);
    let mut anchor_anno_map: AnchorAnnoMap = FxHashMap::default();
    let mut anchor_counters = if cfg.min_frac > 0.0 {
        Some(AnchorCounters::new(idx.nodes().len()))
    } else {
        None
    };
    let mut total_mates = 0u64;
    let mut total_clips = 0u64;
    let mut total_mate_rescued = 0u64;
    let mut total_polya_clips = 0u64;

    for (s_i, sample) in samples.iter().enumerate() {
        let s_idx = u32::try_from(s_i).unwrap_or(u32::MAX);
        if let Some(ref mut ac) = anchor_counters {
            ac.reset();
        }
        if let Some(ref r2) = sample.r2 {
            let (nm, nc, nr, np, _) = scan_paired_fastq_files(
                idx,
                &sample.r1,
                r2,
                cfg.strand_mode,
                cfg,
                s_idx,
                &sharded,
                cfg.discover_pas,
                anchor_counters.as_ref(),
            )?;
            total_mates += nm;
            total_clips += nc;
            total_mate_rescued += nr;
            total_polya_clips += np;
        } else {
            let (n1, c1, p1, _) = scan_fastq_file(
                idx,
                &sample.r1,
                cfg.strand_mode,
                cfg,
                s_idx,
                &sharded,
                cfg.discover_pas,
                anchor_counters.as_ref(),
            )?;
            total_mates += n1;
            total_clips += c1;
            total_polya_clips += p1;
        }

        if let Some(ref ac) = anchor_counters {
            sharded.finish_sample_anchors(idx, s_idx, ac, &mut anchor_anno_map);
        }
    }
    let (global_clips, clip_side, global_pas, pas_side) = sharded.into_global();
    let pass1_secs = t1.elapsed().as_secs_f64();
    // Free per-node anchor scratch buffer before Pass 2 streams genome FASTA
    drop(anchor_counters);

    resolve_pass2_from_globals(
        idx,
        fasta_path,
        cfg,
        ablation,
        global_clips,
        &clip_side,
        global_pas,
        &pas_side,
        &anchor_anno_map,
        pass1_secs,
        total_mates,
        total_clips,
        total_mate_rescued,
        total_polya_clips,
    )
}

/// Shared sharded collector receiving bounded worker flushes during a single-pass external
/// alignment loop (e.g., `sracha | loris --emit-langur-quant --emit-novel-sj`).
pub struct SinglePassDiscoverCollector {
    sharded: ShardedGlobalDiscover,
    anchor_counters: Option<AnchorCounters>,
    discover_pas: bool,
    track_min_frac: bool,
    total_mates: AtomicU64,
    total_clips: AtomicU64,
    total_mate_rescued: AtomicU64,
    total_polya_clips: AtomicU64,
    pass1_start: Instant,
}

impl SinglePassDiscoverCollector {
    /// Create a new collector validated against `cfg` and sized for `idx`.
    pub fn new(idx: &MmapIndex, cfg: &DiscoverConfig) -> Result<Self> {
        cfg.validate()?;
        let track_min_frac = cfg.min_frac > 0.0;
        let track_sample = track_min_frac || cfg.min_sample_reads > 0 || cfg.min_samples > 1;
        let anchor_counters = if track_min_frac {
            Some(AnchorCounters::new(idx.nodes().len()))
        } else {
            None
        };
        Ok(Self {
            sharded: ShardedGlobalDiscover::new(track_sample, track_min_frac),
            anchor_counters,
            discover_pas: cfg.discover_pas,
            track_min_frac,
            total_mates: AtomicU64::new(0),
            total_clips: AtomicU64::new(0),
            total_mate_rescued: AtomicU64::new(0),
            total_polya_clips: AtomicU64::new(0),
            pass1_start: Instant::now(),
        })
    }

    /// Create a per-worker bounded Pass-1 clip & PAS accumulator matching this collector's flags.
    pub fn new_worker(&self) -> SinglePassDiscoverWorker {
        SinglePassDiscoverWorker::with_min_frac(self.discover_pas, self.track_min_frac)
    }

    /// Flush a worker's accumulated clips, PAS sites, optional anchor counts, and summary counters
    /// into this shared collector under sample index `0`.
    pub fn flush_worker(&self, worker: &mut SinglePassDiscoverWorker) {
        self.flush_worker_sample(0, worker);
    }

    /// Flush a worker's accumulated observations into this shared collector under `sample_idx`.
    pub fn flush_worker_sample(&self, sample_idx: u32, worker: &mut SinglePassDiscoverWorker) {
        if !worker.local_clips.is_empty() {
            self.sharded.flush_clips(sample_idx, &mut worker.local_clips);
        }
        if let Some(ref mut lp) = worker.local_pas {
            if !lp.is_empty() {
                self.sharded.flush_pas(sample_idx, lp);
            }
        }
        if let Some(ref ac) = self.anchor_counters {
            for slot in worker.local_donor_anchors.drain(..) {
                ac.donor[slot].fetch_add(1, Ordering::Relaxed);
            }
            for slot in worker.local_accep_anchors.drain(..) {
                ac.accep[slot].fetch_add(1, Ordering::Relaxed);
            }
        } else {
            worker.local_donor_anchors.clear();
            worker.local_accep_anchors.clear();
        }
        if worker.mates > 0 {
            self.total_mates.fetch_add(worker.mates, Ordering::Relaxed);
            worker.mates = 0;
        }
        if worker.clips > 0 {
            self.total_clips.fetch_add(worker.clips, Ordering::Relaxed);
            worker.clips = 0;
        }
        if worker.rescued > 0 {
            self.total_mate_rescued
                .fetch_add(worker.rescued, Ordering::Relaxed);
            worker.rescued = 0;
        }
        if worker.pas_clips > 0 {
            self.total_polya_clips
                .fetch_add(worker.pas_clips, Ordering::Relaxed);
            worker.pas_clips = 0;
        }
    }
}

/// Worker-local flat Pass-1 clip & PAS buffer with bounded flush into [`SinglePassDiscoverCollector`].
pub struct SinglePassDiscoverWorker {
    local_clips: GeneClipMap,
    local_pas: Option<GenePasMap>,
    orient_buf: Vec<u8>,
    track_min_frac: bool,
    local_donor_anchors: Vec<usize>,
    local_accep_anchors: Vec<usize>,
    mates: u64,
    clips: u64,
    rescued: u64,
    pas_clips: u64,
}

impl SinglePassDiscoverWorker {
    /// Construct a new per-worker accumulator (enable `discover_pas` to collect de novo poly(A) clips).
    pub fn new(discover_pas: bool) -> Self {
        Self::with_min_frac(discover_pas, false)
    }

    /// Construct a new per-worker accumulator with optional `--min-frac` anchor tracking.
    pub fn with_min_frac(discover_pas: bool, track_min_frac: bool) -> Self {
        Self {
            local_clips: FxHashMap::default(),
            local_pas: if discover_pas {
                Some(FxHashMap::default())
            } else {
                None
            },
            orient_buf: Vec::with_capacity(256),
            track_min_frac,
            local_donor_anchors: Vec::new(),
            local_accep_anchors: Vec::new(),
            mates: 0,
            clips: 0,
            rescued: 0,
            pas_clips: 0,
        }
    }

    /// Returns `true` when worker-local tables have reached the bounded flush watermark.
    #[inline]
    pub fn should_flush(&self) -> bool {
        self.local_clips.len() >= WORKER_CLIP_FLUSH_THRESHOLD
            || self
                .local_pas
                .as_ref()
                .is_some_and(|p| p.len() >= WORKER_PAS_FLUSH_THRESHOLD)
    }

    /// Unconditionally flush all buffered observations into `collector` (call at chunk/wave end).
    #[inline]
    pub fn flush_into(&mut self, collector: &SinglePassDiscoverCollector) {
        collector.flush_worker(self);
    }

    /// Flush buffered observations into `collector` only if the bounded watermark was reached.
    #[inline]
    pub fn maybe_flush_into(&mut self, collector: &SinglePassDiscoverCollector) {
        if self.should_flush() {
            collector.flush_worker(self);
        }
    }

    #[inline]
    fn record_spliced_anchors(&mut self, idx: &MmapIndex, aln: &ReadAlignment) {
        if !self.track_min_frac || aln.segs.len() < 2 {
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
                self.local_donor_anchors.push(base + a);
                self.local_accep_anchors.push(base + b);
            }
        }
    }
}

#[inline]
fn has_short_terminal_splice_bleed(a: &ReadAlignment, eff_min_clip: u32) -> bool {
    if a.segs.len() < 2 {
        return false;
    }
    let thresh = eff_min_clip.saturating_sub(7);
    (a.soft_left >= thresh && a.segs.first().is_some_and(|s| s.read_len < 8))
        || (a.soft_right >= thresh && a.segs.last().is_some_and(|s| s.read_len < 8))
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn extract_clips_from_aligned_mate(
    idx: &MmapIndex,
    raw: &[u8],
    aln: &ReadAlignment,
    discover_cfg: &DiscoverConfig,
    min_len: usize,
    min_len_pas: usize,
    seen_pair_pas: &mut Option<(u32, u32)>,
    worker: &mut SinglePassDiscoverWorker,
) {
    let has_sj_clip = raw.len() >= min_len
        && (aln.soft_left >= discover_cfg.min_clip || aln.soft_right >= discover_cfg.min_clip);
    let has_pas_clip = worker.local_pas.is_some()
        && raw.len() >= min_len_pas
        && aln.soft_right >= MIN_POLYA_CLIP;
    if !has_sj_clip && !has_pas_clip {
        return;
    }
    worker.orient_buf.clear();
    if aln.read_is_sense {
        append_normalized(raw, &mut worker.orient_buf);
    } else {
        append_revcomp_normalized(raw, &mut worker.orient_buf);
    }
    if has_sj_clip {
        worker.clips += extract_boundary_clips(
            idx,
            aln,
            &worker.orient_buf,
            discover_cfg,
            &mut worker.local_clips,
        );
    }
    if has_pas_clip {
        if let Some(ref mut pas_out) = worker.local_pas {
            if let Some(hit) = detect_polya_clip(idx, aln, &worker.orient_buf, discover_cfg) {
                if !seen_pair_pas
                    .is_some_and(|(g, p)| g == hit.0 && p.abs_diff(hit.1) <= PAS_CLUSTER_WINDOW)
                {
                    *seen_pair_pas = Some(hit);
                    worker.pas_clips += record_polya_hit(hit, pas_out);
                }
            }
        }
    }
}

/// Observe one paired-end alignment outcome for single-pass novel SJ & PAS discovery.
///
/// - **Fast skip (`0 ns` on ~80–85% of reads):** When `outcome` is `Mapped` and neither mate has
///   a qualifying soft-clip (or short `< 8 bp` terminal splice overhang), returns immediately
///   without touching `scratch` or re-aligning.
/// - **Zero-hit `Unmapped` fast-skip:** When `outcome` is `Unmapped` and `pass1_gene_counts`
///   supplies `Some((primary_scratch.seed.pass1_gene_count, primary_scratch.seed_r2.pass1_gene_count))`
///   from the primary `align_paired_reads` call (using the same resolved strand polarity as
///   `align_cfg1`/`align_cfg2`), any mate with `pass1_gene_count == 0` skips redundant fallback
///   re-alignment (skipping both mates when `(0, 0)`, or skipping only the 0-hit mate when the
///   other mate had `> 0` hits, as in intronic/cryptic-exon pairs). `DecoyFiltered` pairs always
///   run full discovery fallback on both mates because discovery disables decoys.
/// - **Full sensitivity on clipped / `Unmapped` / `DecoyFiltered` reads:** Extracts clips directly
///   from uniquely mapped clipped mates (or runs the `min_anno_overhang = 8`, `min_score_frac = 0.05`,
///   `max_decoy_candidates = 0` discovery fallback when a terminal splice overhang `< 8 bp`,
///   adapter rescue, multimap, `Unmapped` with `> 0` Pass-1 hits, or `DecoyFiltered` occurred).
///
/// Pass a separate `scratch` (and pass the primary `pass1_gene_counts` explicitly) so discovery
/// fallback alignments never clobber the primary `AlignScratch::seed` / `seed_r2` needed by
/// downstream callers such as Loris.
#[allow(clippy::too_many_arguments)]
#[inline]
pub fn observe_paired_outcome_for_discover(
    idx: &MmapIndex,
    outcome: &PairedAlignOutcome,
    s1: &[u8],
    s2: &[u8],
    discover_cfg: &DiscoverConfig,
    align_cfg1: &AlignConfig,
    align_cfg2: &AlignConfig,
    pass1_gene_counts: Option<(u32, u32)>,
    scratch: &mut AlignScratch,
    worker: &mut SinglePassDiscoverWorker,
) {
    worker.mates += 2;
    let collect_pas = worker.local_pas.is_some();
    let eff_min_clip = if collect_pas {
        discover_cfg.min_clip.min(MIN_POLYA_CLIP)
    } else {
        discover_cfg.min_clip
    };
    let min_len = (discover_cfg.min_anchor + discover_cfg.min_clip) as usize;
    let min_len_pas = (discover_cfg.min_anchor + MIN_POLYA_CLIP) as usize;

    match outcome {
        PairedAlignOutcome::Mapped(pairs) if pairs.len() == 1 => {
            let p = &pairs[0];
            let (a1, a2) = if p.r1_is_5p {
                (&p.mate_5p, &p.mate_3p)
            } else {
                (&p.mate_3p, &p.mate_5p)
            };
            if worker.track_min_frac {
                let min_sc = (discover_cfg.min_anchor as i32) * 2;
                if a1.score >= min_sc {
                    worker.record_spliced_anchors(idx, a1);
                }
                if a2.score >= min_sc {
                    worker.record_spliced_anchors(idx, a2);
                }
            }

            let m1_sj = s1.len() >= min_len
                && (a1.soft_left >= discover_cfg.min_clip || a1.soft_right >= discover_cfg.min_clip);
            let m1_pas =
                collect_pas && s1.len() >= min_len_pas && a1.soft_right >= MIN_POLYA_CLIP;
            let m1_bleed = has_short_terminal_splice_bleed(a1, eff_min_clip);
            let m1_hit = m1_sj || m1_pas || m1_bleed;

            let m2_sj = s2.len() >= min_len
                && (a2.soft_left >= discover_cfg.min_clip || a2.soft_right >= discover_cfg.min_clip);
            let m2_pas =
                collect_pas && s2.len() >= min_len_pas && a2.soft_right >= MIN_POLYA_CLIP;
            let m2_bleed = has_short_terminal_splice_bleed(a2, eff_min_clip);
            let m2_hit = m2_sj || m2_pas || m2_bleed;

            if !m1_hit && !m2_hit {
                return;
            }

            let mut seen_pair_pas: Option<(u32, u32)> = None;
            if m1_hit {
                if m1_bleed || a1.adapter_rescued {
                    let mut pas_opt = worker.local_pas.as_mut();
                    let (cl, rs, pa) = process_single_fallback_mate(
                        idx,
                        s1,
                        align_cfg1,
                        s2,
                        align_cfg2,
                        discover_cfg,
                        min_len,
                        min_len_pas,
                        scratch,
                        &mut worker.orient_buf,
                        &mut worker.local_clips,
                        &mut pas_opt,
                    );
                    worker.clips += cl;
                    worker.rescued += rs;
                    worker.pas_clips += pa;
                } else {
                    extract_clips_from_aligned_mate(
                        idx,
                        s1,
                        a1,
                        discover_cfg,
                        min_len,
                        min_len_pas,
                        &mut seen_pair_pas,
                        worker,
                    );
                }
            }
            if m2_hit {
                if m2_bleed || a2.adapter_rescued {
                    let mut pas_opt = worker.local_pas.as_mut();
                    let (cl, rs, pa) = process_single_fallback_mate(
                        idx,
                        s2,
                        align_cfg2,
                        s1,
                        align_cfg1,
                        discover_cfg,
                        min_len,
                        min_len_pas,
                        scratch,
                        &mut worker.orient_buf,
                        &mut worker.local_clips,
                        &mut pas_opt,
                    );
                    worker.clips += cl;
                    worker.rescued += rs;
                    worker.pas_clips += pa;
                } else {
                    extract_clips_from_aligned_mate(
                        idx,
                        s2,
                        a2,
                        discover_cfg,
                        min_len,
                        min_len_pas,
                        &mut seen_pair_pas,
                        worker,
                    );
                }
            }
        }
        PairedAlignOutcome::Mapped(pairs) => {
            let mut m1_any = false;
            let mut m2_any = false;
            for p in pairs {
                let (a1, a2) = if p.r1_is_5p {
                    (&p.mate_5p, &p.mate_3p)
                } else {
                    (&p.mate_3p, &p.mate_5p)
                };
                if (s1.len() >= min_len
                    && (a1.soft_left >= discover_cfg.min_clip
                        || a1.soft_right >= discover_cfg.min_clip))
                    || (collect_pas && s1.len() >= min_len_pas && a1.soft_right >= MIN_POLYA_CLIP)
                    || has_short_terminal_splice_bleed(a1, eff_min_clip)
                {
                    m1_any = true;
                }
                if (s2.len() >= min_len
                    && (a2.soft_left >= discover_cfg.min_clip
                        || a2.soft_right >= discover_cfg.min_clip))
                    || (collect_pas && s2.len() >= min_len_pas && a2.soft_right >= MIN_POLYA_CLIP)
                    || has_short_terminal_splice_bleed(a2, eff_min_clip)
                {
                    m2_any = true;
                }
            }
            if !m1_any && !m2_any {
                return;
            }
            if m1_any && !m2_any {
                let mut pas_opt = worker.local_pas.as_mut();
                let (cl, rs, pa) = process_single_fallback_mate(
                    idx,
                    s1,
                    align_cfg1,
                    s2,
                    align_cfg2,
                    discover_cfg,
                    min_len,
                    min_len_pas,
                    scratch,
                    &mut worker.orient_buf,
                    &mut worker.local_clips,
                    &mut pas_opt,
                );
                worker.clips += cl;
                worker.rescued += rs;
                worker.pas_clips += pa;
            } else if m2_any && !m1_any {
                let mut pas_opt = worker.local_pas.as_mut();
                let (cl, rs, pa) = process_single_fallback_mate(
                    idx,
                    s2,
                    align_cfg2,
                    s1,
                    align_cfg1,
                    discover_cfg,
                    min_len,
                    min_len_pas,
                    scratch,
                    &mut worker.orient_buf,
                    &mut worker.local_clips,
                    &mut pas_opt,
                );
                worker.clips += cl;
                worker.rescued += rs;
                worker.pas_clips += pa;
            } else {
                observe_paired_fallback_both(
                    idx,
                    s1,
                    s2,
                    align_cfg1,
                    align_cfg2,
                    discover_cfg,
                    min_len,
                    min_len_pas,
                    true,
                    true,
                    scratch,
                    worker,
                );
            }
        }
        PairedAlignOutcome::Unmapped => {
            // `align_paired_reads` returns `Unmapped` before seeding if either mate is shorter
            // than `MIN_RESCUE_MATE_LEN` (12 bp); only trust `pass1_gene_counts == 0` when both
            // mates cleared that guard so a long mate paired with a <12 bp mate is never skipped.
            const MIN_RESCUE_MATE_LEN: usize = 12;
            let (try_r1, try_r2) = if s1.len() >= MIN_RESCUE_MATE_LEN
                && s2.len() >= MIN_RESCUE_MATE_LEN
            {
                match pass1_gene_counts {
                    Some((p1, p2)) => (p1 > 0, p2 > 0),
                    None => (true, true),
                }
            } else {
                (true, true)
            };
            if !try_r1 && !try_r2 {
                return;
            }
            observe_paired_fallback_both(
                idx,
                s1,
                s2,
                align_cfg1,
                align_cfg2,
                discover_cfg,
                min_len,
                min_len_pas,
                try_r1,
                try_r2,
                scratch,
                worker,
            );
        }
        PairedAlignOutcome::DecoyFiltered => {
            observe_paired_fallback_both(
                idx,
                s1,
                s2,
                align_cfg1,
                align_cfg2,
                discover_cfg,
                min_len,
                min_len_pas,
                true,
                true,
                scratch,
                worker,
            );
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn observe_paired_fallback_both(
    idx: &MmapIndex,
    raw1: &[u8],
    raw2: &[u8],
    cfg1: &AlignConfig,
    cfg2: &AlignConfig,
    cfg: &DiscoverConfig,
    min_len: usize,
    min_len_pas: usize,
    try_r1: bool,
    try_r2: bool,
    scratch: &mut AlignScratch,
    worker: &mut SinglePassDiscoverWorker,
) {
    let o1 = if try_r1 && raw1.len() >= cfg.min_anchor as usize {
        align_single_read(idx, raw1, cfg1, scratch)
    } else {
        SingleAlignOutcome::Unmapped
    };
    let o2 = if try_r2 && raw2.len() >= cfg.min_anchor as usize {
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

    let min_sc = (cfg.min_anchor as i32) * 2;
    let mut seen_pair_pas: Option<(u32, u32)> = None;
    for (raw, outcome, mate_hint) in [(raw1, &o1, u2), (raw2, &o2, u1)] {
        let SingleAlignOutcome::Mapped(alns) = outcome else {
            continue;
        };
        let Some((best, was_rescued)) = select_alignment_with_mate_hint(idx, alns, mate_hint, cfg)
        else {
            continue;
        };
        if worker.track_min_frac && best.score >= min_sc {
            worker.record_spliced_anchors(idx, best);
        }
        let has_sj_clip = raw.len() >= min_len
            && (best.soft_left >= cfg.min_clip || best.soft_right >= cfg.min_clip);
        let has_pas_clip = worker.local_pas.is_some()
            && raw.len() >= min_len_pas
            && best.soft_right >= MIN_POLYA_CLIP;
        if !has_sj_clip && !has_pas_clip {
            continue;
        }
        worker.orient_buf.clear();
        if best.read_is_sense {
            append_normalized(raw, &mut worker.orient_buf);
        } else {
            append_revcomp_normalized(raw, &mut worker.orient_buf);
        }
        if has_sj_clip {
            let added = extract_boundary_clips(
                idx,
                best,
                &worker.orient_buf,
                cfg,
                &mut worker.local_clips,
            );
            worker.clips += added;
            if was_rescued {
                worker.rescued += added;
            }
        }
        if has_pas_clip {
            if let Some(ref mut pas_out) = worker.local_pas {
                if let Some(hit) = detect_polya_clip(idx, best, &worker.orient_buf, cfg) {
                    if !seen_pair_pas.is_some_and(|(g, p)| {
                        g == hit.0 && p.abs_diff(hit.1) <= PAS_CLUSTER_WINDOW
                    }) {
                        seen_pair_pas = Some(hit);
                        worker.pas_clips += record_polya_hit(hit, pas_out);
                    }
                }
            }
        }
    }
}

/// Single-end equivalent of [`observe_paired_outcome_for_discover`].
///
/// When `outcome` is `SingleAlignOutcome::Unmapped` and `pass1_gene_count` is `Some(0)` (from the
/// primary `align_single_read` call under the same resolved strand polarity as `align_cfg`), skips
/// redundant fallback re-alignment immediately. `DecoyFiltered` reads always run full discovery
/// fallback because discovery disables decoys.
#[allow(clippy::too_many_arguments)]
#[inline]
pub fn observe_single_outcome_for_discover(
    idx: &MmapIndex,
    outcome: &SingleAlignOutcome,
    seq: &[u8],
    discover_cfg: &DiscoverConfig,
    align_cfg: &AlignConfig,
    pass1_gene_count: Option<u32>,
    scratch: &mut AlignScratch,
    worker: &mut SinglePassDiscoverWorker,
) {
    worker.mates += 1;
    let collect_pas = worker.local_pas.is_some();
    let eff_min_clip = if collect_pas {
        discover_cfg.min_clip.min(MIN_POLYA_CLIP)
    } else {
        discover_cfg.min_clip
    };
    let min_len = (discover_cfg.min_anchor + discover_cfg.min_clip) as usize;
    let min_len_pas = (discover_cfg.min_anchor + MIN_POLYA_CLIP) as usize;
    let min_len_eff = (discover_cfg.min_anchor + eff_min_clip) as usize;
    if seq.len() < min_len_eff {
        return;
    }

    match outcome {
        SingleAlignOutcome::Mapped(alns) if alns.len() == 1 => {
            let a = &alns[0];
            if worker.track_min_frac && a.score >= (discover_cfg.min_anchor as i32) * 2 {
                worker.record_spliced_anchors(idx, a);
            }
            let sj = seq.len() >= min_len
                && (a.soft_left >= discover_cfg.min_clip || a.soft_right >= discover_cfg.min_clip);
            let pas = collect_pas && seq.len() >= min_len_pas && a.soft_right >= MIN_POLYA_CLIP;
            let bleed = has_short_terminal_splice_bleed(a, eff_min_clip);
            if !sj && !pas && !bleed {
                return;
            }
            if !bleed && !a.adapter_rescued {
                let mut seen_pas = None;
                extract_clips_from_aligned_mate(
                    idx,
                    seq,
                    a,
                    discover_cfg,
                    min_len,
                    min_len_pas,
                    &mut seen_pas,
                    worker,
                );
                return;
            }
        }
        SingleAlignOutcome::Mapped(alns) => {
            let any_hit = alns.iter().any(|a| {
                (seq.len() >= min_len
                    && (a.soft_left >= discover_cfg.min_clip
                        || a.soft_right >= discover_cfg.min_clip))
                    || (collect_pas && seq.len() >= min_len_pas && a.soft_right >= MIN_POLYA_CLIP)
                    || has_short_terminal_splice_bleed(a, eff_min_clip)
            });
            if !any_hit {
                return;
            }
        }
        SingleAlignOutcome::Unmapped => {
            if pass1_gene_count == Some(0) {
                return;
            }
        }
        SingleAlignOutcome::DecoyFiltered => {}
    }

    // Fallback single-read discovery alignment (`min_anno_overhang = 8`, `max_decoy_candidates = 0`)
    let SingleAlignOutcome::Mapped(alns) = align_single_read(idx, seq, align_cfg, scratch) else {
        return;
    };
    let Some(best) = alns.iter().max_by_key(|a| a.score) else {
        return;
    };
    if alns.len() > 1
        && alns.iter().any(|a| {
            a.gene_id != best.gene_id
                || (a.score == best.score && a.read_is_sense != best.read_is_sense)
        })
    {
        return;
    }
    if worker.track_min_frac && best.score >= (discover_cfg.min_anchor as i32) * 2 {
        worker.record_spliced_anchors(idx, best);
    }
    let mut seen_pas = None;
    extract_clips_from_aligned_mate(
        idx,
        seq,
        best,
        discover_cfg,
        min_len,
        min_len_pas,
        &mut seen_pas,
        worker,
    );
}

/// Resolve Pass-1 clips and PAS sites collected during a single-pass external alignment loop into
/// canonical novel splice junctions and de novo PAS clusters via `discover`'s validated `.fai`
/// Pass-2 genomic resolver (with automatic streaming FASTA fallback; no `.lidx` rebuild).
pub fn resolve_single_pass_discover(
    idx: &MmapIndex,
    collector: SinglePassDiscoverCollector,
    genome_fasta: &Path,
    cfg: &DiscoverConfig,
) -> Result<(Vec<DiscoveredJunction>, Vec<DiscoveredPasSite>, DiscoverSummary)> {
    cfg.validate()?;
    let pass1_secs = collector.pass1_start.elapsed().as_secs_f64();
    let total_mates = collector.total_mates.load(Ordering::Relaxed);
    let total_clips = collector.total_clips.load(Ordering::Relaxed);
    let total_mate_rescued = collector.total_mate_rescued.load(Ordering::Relaxed);
    let total_polya_clips = collector.total_polya_clips.load(Ordering::Relaxed);

    let mut anchor_anno_map: AnchorAnnoMap = FxHashMap::default();
    if let Some(ref ac) = collector.anchor_counters {
        collector
            .sharded
            .finish_sample_anchors(idx, 0, ac, &mut anchor_anno_map);
    }
    drop(collector.anchor_counters);
    let (global_clips, clip_side, global_pas, pas_side) = collector.sharded.into_global();

    resolve_pass2_from_globals(
        idx,
        genome_fasta,
        cfg,
        MicroexonAblation::DEFAULT,
        global_clips,
        &clip_side,
        global_pas,
        &pas_side,
        &anchor_anno_map,
        pass1_secs,
        total_mates,
        total_clips,
        total_mate_rescued,
        total_polya_clips,
    )
}

#[allow(clippy::too_many_arguments)]
fn resolve_pass2_from_globals(
    idx: &MmapIndex,
    fasta_path: &Path,
    cfg: &DiscoverConfig,
    ablation: MicroexonAblation,
    mut global_clips: GlobalGeneClipMap,
    clip_side: &SupportSideTable,
    mut global_pas: GlobalGenePasMap,
    pas_side: &SupportSideTable,
    anchor_anno_map: &AnchorAnnoMap,
    pass1_secs: f64,
    total_mates: u64,
    total_clips: u64,
    total_mate_rescued: u64,
    total_polya_clips: u64,
) -> Result<(Vec<DiscoveredJunction>, Vec<DiscoveredPasSite>, DiscoverSummary)> {

    // Filter candidate genes with at least `min_reads` total clips (or PAS clips) and group by chromosome
    let mut by_chrom: FxHashMap<String, Vec<u32>> = FxHashMap::default();
    let mut sj_cand_set: FxHashSet<u32> = FxHashSet::default();
    let mut pas_cand_set: FxHashSet<u32> = FxHashSet::default();
    let mut cand_genes = 0usize;
    for (&gid, cmap) in &global_clips {
        let sum: u32 = cmap.values().map(|s| s.total()).fold(0u32, u32::saturating_add);
        if sum < cfg.min_reads {
            continue;
        }
        cand_genes += 1;
        sj_cand_set.insert(gid);
        let gene = &idx.genes()[gid as usize];
        let chrom = idx.get_str(idx.chroms()[gene.chrom_id as usize].name);
        by_chrom.entry(chrom.to_owned()).or_default().push(gid);
    }
    // Prune non-candidate `< min_reads` genes immediately before Pass 2 allocates FASTA buffers.
    global_clips.retain(|gid, _| sj_cand_set.contains(gid));
    if cfg.discover_pas {
        for (&gid, pmap) in &global_pas {
            if pmap.is_empty() {
                continue;
            }
            pas_cand_set.insert(gid);
            if !sj_cand_set.contains(&gid) {
                cand_genes += 1;
                let gene = &idx.genes()[gid as usize];
                let chrom = idx.get_str(idx.chroms()[gene.chrom_id as usize].name);
                by_chrom.entry(chrom.to_owned()).or_default().push(gid);
            }
        }
    }
    for list in by_chrom.values_mut() {
        list.sort_unstable();
    }

    // Pass 2: Parallel `.fai`-indexed direct gene-span seeking when `fasta_path` is a plain
    // seekable FASTA with a valid companion `<fasta_path>.fai`, falling back seamlessly to
    // single-pass chromosome-by-chromosome `needletail` streaming otherwise.
    let t2 = Instant::now();
    let mut discovered: Vec<DiscoveredJunction> = Vec::new();
    let mut discovered_pas_raw: Vec<RawPasCluster> = Vec::new();
    let mut matched_chroms = 0usize;
    if !by_chrom.is_empty() {
        let mut used_fai = false;
        if let Some(fai) = try_load_validated_fai(fasta_path, &by_chrom) {
            struct Pass2GeneTask<'a> {
                gid: u32,
                chrom_name: &'a str,
                entry: FaiEntry,
                has_sj: bool,
                has_pas: bool,
                work_bytes: u32,
            }
            let mut tasks: Vec<Pass2GeneTask<'_>> = Vec::with_capacity(cand_genes);
            for (chrom_name, gids) in &by_chrom {
                let Some(&entry) = fai.get(chrom_name.as_str()) else {
                    continue;
                };
                matched_chroms += 1;
                let chrom_len_u32 = entry.length.min(u32::MAX as u64) as u32;
                for &gid in gids {
                    let has_sj = sj_cand_set.contains(&gid);
                    let has_pas = pas_cand_set.contains(&gid);
                    let work_bytes = if has_sj {
                        let gene = &idx.genes()[gid as usize];
                        let ext_start = gene.genomic_start.saturating_sub(cfg.flank_pad).max(1);
                        let ext_end = gene
                            .genomic_end
                            .saturating_add(cfg.flank_pad)
                            .min(chrom_len_u32);
                        ext_end.saturating_sub(ext_start).saturating_add(1)
                    } else {
                        (global_pas[&gid].len() as u32).saturating_mul(81)
                    };
                    tasks.push(Pass2GeneTask {
                        gid,
                        chrom_name: chrom_name.as_str(),
                        entry,
                        has_sj,
                        has_pas,
                        work_bytes,
                    });
                }
            }
            if !tasks.is_empty() {
                tasks.sort_unstable_by(|a, b| {
                    b.work_bytes.cmp(&a.work_bytes).then_with(|| a.gid.cmp(&b.gid))
                });
                let next_idx = AtomicUsize::new(0);
                let fai_failed = AtomicBool::new(false);
                let n_workers = rayon::current_num_threads().min(tasks.len()).max(1);
                type Pass2WorkerOut =
                    std::result::Result<(Vec<DiscoveredJunction>, Vec<RawPasCluster>), ()>;
                let worker_outs: Vec<Pass2WorkerOut> = (0..n_workers)
                    .into_par_iter()
                    .map(|_| {
                        let mut file = File::open(fasta_path).map_err(|_| {
                            fai_failed.store(true, Ordering::Relaxed);
                        })?;
                        let mut raw_buf: Vec<u8> = Vec::new();
                        let mut tx_buf: Vec<u8> = Vec::new();
                        let mut kmer_scratch = KmerScanScratch::new();
                        let mut pas_seq_buf: Vec<u8> = Vec::new();
                        let mut pas_windows: Vec<(usize, usize, usize)> = Vec::new();
                        let mut pas_positions: Vec<u32> = Vec::new();
                        let mut local_jncs: Vec<DiscoveredJunction> = Vec::new();
                        let mut local_pas: Vec<RawPasCluster> = Vec::new();

                        loop {
                            if fai_failed.load(Ordering::Relaxed) {
                                return Err(());
                            }
                            let ti = next_idx.fetch_add(1, Ordering::Relaxed);
                            if ti >= tasks.len() {
                                break;
                            }
                            let task = &tasks[ti];
                            let gid = task.gid;
                            let entry = &task.entry;
                            let chrom_len = entry.length as usize;
                            let mut loaded_tx: Option<(usize, usize)> = None;

                            if task.has_sj {
                                let gene = &idx.genes()[gid as usize];
                                let g_start = gene.genomic_start;
                                let g_end = gene.genomic_end;
                                if g_start > 0 && g_end >= g_start && (g_end as usize) <= chrom_len {
                                    let cmap = &global_clips[&gid];
                                    if let Some(pf) = prefilter_gene_anchors(cmap, cfg.min_reads) {
                                        let ext_start = g_start.saturating_sub(cfg.flank_pad).max(1);
                                        let ext_end = g_end
                                            .saturating_add(cfg.flank_pad)
                                            .min(chrom_len.min(u32::MAX as usize) as u32);
                                        let is_pos = gene.is_pos_strand();
                                        let has_ambig = match read_fai_tx_span(
                                            &mut file,
                                            entry,
                                            ext_start as usize - 1,
                                            ext_end as usize,
                                            is_pos,
                                            &mut raw_buf,
                                            &mut tx_buf,
                                        ) {
                                            Ok(a) => a,
                                            Err(()) => {
                                                fai_failed.store(true, Ordering::Relaxed);
                                                return Err(());
                                            }
                                        };
                                        loaded_tx = Some((ext_start as usize - 1, ext_end as usize));
                                        let hits = discover_gene_junctions_from_tx_seq_with_ablation(
                                            idx,
                                            gid,
                                            ext_start,
                                            ext_end,
                                            &tx_buf,
                                            has_ambig,
                                            cmap,
                                            clip_side,
                                            &pf,
                                            anchor_anno_map,
                                            cfg,
                                            &mut kmer_scratch,
                                            ablation,
                                        );
                                        if !hits.is_empty() {
                                            let gstr = idx.get_str(gene.gene_id).to_owned();
                                            local_jncs.extend(hits.into_iter().map(
                                                |(s, e, motif, reads)| DiscoveredJunction {
                                                    chrom_id: gene.chrom_id,
                                                    chrom: task.chrom_name.to_owned(),
                                                    intron_start: s,
                                                    intron_end: e,
                                                    is_pos_strand: is_pos,
                                                    reads,
                                                    gene_id: gstr.clone(),
                                                    motif,
                                                },
                                            ));
                                        }
                                    }
                                }
                            }

                            if task.has_pas {
                                let loaded_slice =
                                    loaded_tx.map(|(lo, hi)| (tx_buf.as_slice(), lo, hi));
                                let pas_hits = match discover_gene_pas_sites_from_fai(
                                    idx,
                                    gid,
                                    task.chrom_name,
                                    entry,
                                    &global_pas[&gid],
                                    pas_side,
                                    loaded_slice,
                                    &mut file,
                                    &mut raw_buf,
                                    &mut pas_seq_buf,
                                    &mut pas_windows,
                                    &mut pas_positions,
                                ) {
                                    Ok(v) => v,
                                    Err(()) => {
                                        fai_failed.store(true, Ordering::Relaxed);
                                        return Err(());
                                    }
                                };
                                local_pas.extend(pas_hits);
                            }
                        }

                        Ok((local_jncs, local_pas))
                    })
                    .collect();

                if !fai_failed.load(Ordering::Relaxed)
                    && worker_outs.iter().all(|r| r.is_ok())
                {
                    for (jv, pv) in worker_outs.into_iter().flatten() {
                        discovered.extend(jv);
                        discovered_pas_raw.extend(pv);
                    }
                    used_fai = true;
                } else {
                    matched_chroms = 0;
                }
            }
        }

        if !used_fai {
            let mut fa = open_fasta_reader(fasta_path)?;
            let mut seen_chroms: FxHashSet<String> = FxHashSet::default();
            while let Some(rec) = fa
                .next_record()
                .map_err(|e| LangurError::Fasta(format!("FASTA parse error: {e}")))?
            {
                let chrom_name = std::str::from_utf8(rec.id)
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
                let seq = rec.seq;
                let per_gene: Vec<(Vec<DiscoveredJunction>, Vec<RawPasCluster>)> = gids
                    .par_iter()
                    .map_init(
                        || (Vec::new(), KmerScanScratch::new()),
                        |(tx_buf, kmer_scratch), &gid| {
                            let jnc_vec = if sj_cand_set.contains(&gid) {
                                let cmap = &global_clips[&gid];
                                let hits = discover_gene_junctions_with_ablation(
                                    idx,
                                    gid,
                                    seq,
                                    cmap,
                                    clip_side,
                                    anchor_anno_map,
                                    cfg,
                                    tx_buf,
                                    kmer_scratch,
                                    ablation,
                                );
                                if hits.is_empty() {
                                    Vec::new()
                                } else {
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
                                }
                            } else {
                                Vec::new()
                            };
                            let pas_vec = if pas_cand_set.contains(&gid) {
                                discover_gene_pas_sites(
                                    idx,
                                    gid,
                                    chrom_name,
                                    seq,
                                    &global_pas[&gid],
                                    pas_side,
                                )
                            } else {
                                Vec::new()
                            };
                            (jnc_vec, pas_vec)
                        },
                    )
                    .collect();
                for (jv, pv) in per_gene {
                    discovered.extend(jv);
                    discovered_pas_raw.extend(pv);
                }
                // Drop finished chromosome's clip and PAS maps immediately during streaming Pass 2.
                for &gid in gids {
                    global_clips.remove(&gid);
                    global_pas.remove(&gid);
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

    // M2: Deterministic peak-first cross-gene same-strand PAS merge within `±PAS_CLUSTER_WINDOW`
    // carrying exact `per_sample` union across overlapping genes, followed by cohort
    // `min_reads` / `min_sample_reads` / `min_samples` filtering.
    discovered_pas_raw.sort_by(|a, b| {
        (a.chrom_id, a.is_pos_strand)
            .cmp(&(b.chrom_id, b.is_pos_strand))
            .then_with(|| b.reads.cmp(&a.reads))
            .then_with(|| a.peak.cmp(&b.peak))
            .then_with(|| a.gene_id.cmp(&b.gene_id))
    });
    let mut merged_pas: Vec<RawPasCluster> = Vec::with_capacity(discovered_pas_raw.len());
    let mut group_start = 0usize;
    for p in discovered_pas_raw {
        if let Some(first) = merged_pas.get(group_start) {
            if first.chrom_id != p.chrom_id || first.is_pos_strand != p.is_pos_strand {
                group_start = merged_pas.len();
            }
        }
        let mut best_mi: Option<(usize, u32)> = None;
        for (mi, existing) in merged_pas[group_start..].iter().enumerate() {
            let d = p.peak.abs_diff(existing.peak);
            if d <= PAS_CLUSTER_WINDOW {
                match best_mi {
                    None => best_mi = Some((group_start + mi, d)),
                    Some((_, bd)) if d < bd => best_mi = Some((group_start + mi, d)),
                    _ => {}
                }
            }
        }
        if let Some((mi, _)) = best_mi {
            let dst = &mut merged_pas[mi];
            dst.reads = dst.reads.saturating_add(p.reads);
            dst.cluster_start = dst.cluster_start.min(p.cluster_start);
            dst.cluster_end = dst.cluster_end.max(p.cluster_end);
            for (s_idx, cnt) in p.per_sample {
                let e = dst.per_sample.entry(s_idx).or_insert(0);
                *e = e.saturating_add(cnt);
            }
        } else {
            merged_pas.push(p);
        }
    }
    let min_sr = cfg.min_sample_reads.max(1);
    let mut deduped_pas: Vec<DiscoveredPasSite> = Vec::with_capacity(merged_pas.len());
    for cl in merged_pas {
        if cl.reads < cfg.min_reads {
            continue;
        }
        let passing_samples = cl.per_sample.values().filter(|&&r| r >= min_sr).count();
        if passing_samples < cfg.min_samples {
            continue;
        }
        deduped_pas.push(DiscoveredPasSite {
            chrom_id: cl.chrom_id,
            chrom: cl.chrom,
            cluster_start: cl.cluster_start,
            cluster_end: cl.cluster_end,
            peak: cl.peak,
            is_pos_strand: cl.is_pos_strand,
            reads: cl.reads,
            n_samples: cl.per_sample.len() as u32,
            gene_id: cl.gene_id,
            pas_signal: cl.pas_signal,
        });
    }
    deduped_pas.sort_by(|a, b| {
        (a.chrom_id, a.peak, a.is_pos_strand)
            .cmp(&(b.chrom_id, b.peak, b.is_pos_strand))
            .then_with(|| b.reads.cmp(&a.reads))
            .then_with(|| a.gene_id.cmp(&b.gene_id))
    });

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
        polya_clips_collected: total_polya_clips,
        candidate_genes: cand_genes,
        novel_junctions: deduped.len(),
        gt_ag_junctions: gt_ag,
        gc_ag_junctions: gc_ag,
        at_ac_junctions: at_ac,
        pas_sites: deduped_pas.len(),
        pass1_secs,
        pass2_secs,
    };
    Ok((deduped, deduped_pas, summary))
}

/// Write discovered de novo poly(A) cleavage-site clusters to a PolyASite-2.0-compatible BED6+3
/// file (`#chrom\tstart\tend\tname\tscore\tstrand\tgene\tsamples\tpas_signal`) consumable by
/// `langur quant --pas <bed> --pas-merge-gtf`.
pub fn write_discovered_pas_bed(path: &Path, sites: &[DiscoveredPasSite]) -> Result<()> {
    let f = File::create(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut bw = BufWriter::with_capacity(256 * 1024, f);
    bw.write_all(b"#chrom\tstart\tend\tname\tscore\tstrand\tgene\tsamples\tpas_signal\n")?;
    for s in sites {
        let st = if s.is_pos_strand { '+' } else { '-' };
        let start0 = s.cluster_start.saturating_sub(1);
        writeln!(
            bw,
            "{}\t{}\t{}\t{}:{}:{st}\t{}\t{st}\t{}\t{}\t{}",
            s.chrom,
            start0,
            s.cluster_end,
            s.chrom,
            s.peak,
            s.reads,
            s.gene_id,
            s.n_samples,
            s.pas_signal,
        )?;
    }
    bw.flush()?;
    Ok(())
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
        if p.is_absolute() || p.exists() {
            p
        } else {
            let rel = base_dir.join(&p);
            if rel.exists() {
                rel
            } else {
                p
            }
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
            if let Some(i1) = lower.iter().position(|c| {
                matches!(
                    c.as_str(),
                    "r1" | "fastq_1"
                        | "fastq1"
                        | "read1"
                        | "read_1"
                        | "mate1"
                        | "mate_1"
                        | "fq1"
                        | "fq_1"
                        | "reads1"
                        | "file"
                )
            }) {
                r1_col = Some(i1);
                r2_col = lower.iter().position(|c| {
                    matches!(
                        c.as_str(),
                        "r2" | "fastq_2"
                            | "fastq2"
                            | "read2"
                            | "read_2"
                            | "mate2"
                            | "mate_2"
                            | "fq2"
                            | "fq_2"
                            | "reads2"
                    )
                });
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

    #[test]
    fn test_discover_min_samples_multi_sample_filtering() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("g.fa");
        let gtf_path = dir.path().join("g.gtf");
        let idx_path = dir.path().join("g.lidx");

        let mut seq = make_deterministic_genome(4000, 0xAAAA_BBBB_1111);
        // Gene G1 (+): E1=101..300, E2=2501..2700
        // Novel cryptic A (2 samples): 901..1000 (intron 301..900 -> GT..AG)
        // Novel cryptic B (1 sample only): 1501..1600 (intron 301..1500 -> GT..AG)
        seq[300..302].copy_from_slice(b"GT");
        seq[898..900].copy_from_slice(b"AG");
        seq[1498..1500].copy_from_slice(b"AG");
        seq[2498..2500].copy_from_slice(b"AG");
        let s = std::str::from_utf8(&seq).unwrap();
        std::fs::write(&fa_path, format!(">chr1\n{s}\n")).unwrap();
        std::fs::write(
            &gtf_path,
            "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t2501\t2700\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
        )
        .unwrap();

        let icfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa_path, &gtf_path, &idx_path, &icfg).unwrap();
        let idx = MmapIndex::open_no_decoys(&idx_path).unwrap();

        let q100 = "I".repeat(100);
        let r_shared = format!("{}{}", &s[240..300], &s[900..940]);
        let r_single = format!("{}{}", &s[240..300], &s[1500..1540]);
        let mut fq1 = String::new();
        for i in 0..3 {
            fq1.push_str(&format!("@sh1_{i}\n{r_shared}\n+\n{q100}\n"));
        }
        for i in 0..6 {
            fq1.push_str(&format!("@sg1_{i}\n{r_single}\n+\n{q100}\n"));
        }
        let mut fq2 = String::new();
        for i in 0..3 {
            fq2.push_str(&format!("@sh2_{i}\n{r_shared}\n+\n{q100}\n"));
        }
        let p1 = dir.path().join("s1.fq");
        let p2 = dir.path().join("s2.fq");
        std::fs::write(&p1, &fq1).unwrap();
        std::fs::write(&p2, &fq2).unwrap();
        let samples = vec![
            DiscoverSample { r1: p1, r2: None },
            DiscoverSample { r1: p2, r2: None },
        ];

        // min_samples = 0 must be rejected
        let bad_cfg = DiscoverConfig {
            min_samples: 0,
            ..Default::default()
        };
        assert!(bad_cfg.validate().is_err());

        // min_samples = 1 keeps both junctions
        let cfg1 = DiscoverConfig {
            min_reads: 3,
            min_samples: 1,
            strand_mode: StrandMode::ForwardFR,
            ..Default::default()
        };
        let (j1, _) = discover_novel_junctions(&idx, &fa_path, &samples, &cfg1).unwrap();
        let c1: Vec<(u32, u32)> = j1.iter().map(|j| (j.intron_start, j.intron_end)).collect();
        assert!(c1.contains(&(301, 900)), "missing shared junction: {c1:?}");
        assert!(c1.contains(&(301, 1500)), "missing single-sample junction: {c1:?}");

        // min_samples = 2 keeps ONLY the 2-sample junction (rejecting the 6-read single-sample junction)
        let cfg2 = DiscoverConfig {
            min_reads: 3,
            min_samples: 2,
            strand_mode: StrandMode::ForwardFR,
            ..Default::default()
        };
        let (j2, _) = discover_novel_junctions(&idx, &fa_path, &samples, &cfg2).unwrap();
        let c2: Vec<(u32, u32)> = j2.iter().map(|j| (j.intron_start, j.intron_end)).collect();
        assert_eq!(c2, vec![(301, 900)]);

        // min_samples = 2 + min_sample_reads = 4 rejects both (each sample only had 3 reads)
        let cfg3 = DiscoverConfig {
            min_reads: 3,
            min_samples: 2,
            min_sample_reads: 4,
            strand_mode: StrandMode::ForwardFR,
            ..Default::default()
        };
        let (j3, _) = discover_novel_junctions(&idx, &fa_path, &samples, &cfg3).unwrap();
        assert!(j3.is_empty(), "expected 0 junctions when min_sample_reads=4, got {j3:?}");
    }

    #[test]
    fn test_discover_pas_out_pos_neg_priming_clustering_and_quant_roundtrip() {
        use crate::quant::apa::{build_apa_index, ApaConfig};
        use crate::seq::revcomp;

        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("pas.fa");
        let gtf_path = dir.path().join("pas.gtf");
        let idx_path = dir.path().join("pas.lidx");

        let mut seq = make_deterministic_genome(8000, 0xCAFE_1234_5678);
        // G_POS (+): E1=101..300, E2(UTR)=601..2600
        // 1) True PAS at 1-based 1200 (0-based 1199): AATAAA at [-24..-19], non-A downstream [1200..1225]
        seq[1160..1190].copy_from_slice(b"CGTCGTCGTCGTCGTCGTCGTCGTCGTCGT");
        seq[1175..1181].copy_from_slice(b"AATAAA");
        seq[1200..1225].copy_from_slice(b"CGTCGTCGTCGTCGTCGTCGTCGTC");
        // 2) Internal priming trap at 1-based 1600 (0-based 1599): C + AAAAAAAAAAAA right downstream
        seq[1600..1620].copy_from_slice(b"CAAAAAAAAAAAACGTCGTC");
        // 3) Single-sample PAS at 1-based 2000 (0-based 1999): no canonical hexamer, non-A downstream
        seq[1955..1995].copy_from_slice(b"CGTCGTCGTCGTCGTCGTCGTCGTCGTCGTCGTCGTCGTC");
        seq[2000..2020].copy_from_slice(b"CGTCGTCGTCGTCGTCGTCG");

        // G_NEG (-): E1(5')=6401..6600, E2(UTR)=4001..6000
        // True PAS on - strand at 1-based 5201 (0-based 5200):
        //   upstream [-40..-10] on - strand = 0-based 5210..5241 -> place revcomp("ATTAAA")="TTTAAT" at 5218..5224
        //   downstream [+1..+20] on - strand = 0-based 5180..5200 -> place non-T "CGACGACG..." (revcomp has no A's)
        seq[5210..5242].copy_from_slice(b"CGACGACGACGACGACGACGACGACGACGACG");
        seq[5218..5224].copy_from_slice(b"TTTAAT");
        seq[5180..5200].copy_from_slice(b"CGACGACGACGACGACGACG");

        let s = std::str::from_utf8(&seq).unwrap();
        std::fs::write(&fa_path, format!(">chr1\n{s}\n")).unwrap();
        std::fs::write(
            &gtf_path,
            "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_POS\"; transcript_id \"TP\";\n\
             chr1\tt\texon\t601\t2600\t.\t+\t.\tgene_id \"G_POS\"; transcript_id \"TP\";\n\
             chr1\tt\texon\t6401\t6600\t.\t-\t.\tgene_id \"G_NEG\"; transcript_id \"TN\";\n\
             chr1\tt\texon\t4001\t6000\t.\t-\t.\tgene_id \"G_NEG\"; transcript_id \"TN\";\n",
        )
        .unwrap();

        let icfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa_path, &gtf_path, &idx_path, &icfg).unwrap();
        let idx = MmapIndex::open_no_decoys(&idx_path).unwrap();

        let polya = "A".repeat(20);
        let q100 = "I".repeat(100);
        let r_pos_1200 = format!("{}{}", &s[1120..1200], polya);
        let r_pos_1203 = format!("{}{}", &s[1123..1203], polya);
        let r_pos_prime = format!("{}{}", &s[1520..1600], polya);
        let r_pos_2000 = format!("{}{}", &s[1920..2000], polya);
        let r_neg_5201 = format!(
            "{}{}",
            String::from_utf8(revcomp(&seq[5200..5280])).unwrap(),
            polya
        );

        let mut fq1 = String::new();
        for i in 0..4 {
            fq1.push_str(&format!("@p1_1200_{i}\n{r_pos_1200}\n+\n{q100}\n"));
        }
        for i in 0..2 {
            fq1.push_str(&format!("@p1_1203_{i}\n{r_pos_1203}\n+\n{q100}\n"));
        }
        for i in 0..8 {
            fq1.push_str(&format!("@p1_prime_{i}\n{r_pos_prime}\n+\n{q100}\n"));
        }
        for i in 0..5 {
            fq1.push_str(&format!("@p1_2000_{i}\n{r_pos_2000}\n+\n{q100}\n"));
        }
        for i in 0..4 {
            fq1.push_str(&format!("@n1_5201_{i}\n{r_neg_5201}\n+\n{q100}\n"));
        }

        let mut fq2 = String::new();
        for i in 0..3 {
            fq2.push_str(&format!("@p2_1200_{i}\n{r_pos_1200}\n+\n{q100}\n"));
        }
        for i in 0..8 {
            fq2.push_str(&format!("@p2_prime_{i}\n{r_pos_prime}\n+\n{q100}\n"));
        }
        for i in 0..3 {
            fq2.push_str(&format!("@n2_5201_{i}\n{r_neg_5201}\n+\n{q100}\n"));
        }

        let p1 = dir.path().join("s1.fq");
        let p2 = dir.path().join("s2.fq");
        std::fs::write(&p1, &fq1).unwrap();
        std::fs::write(&p2, &fq2).unwrap();
        let samples = vec![
            DiscoverSample { r1: p1, r2: None },
            DiscoverSample { r1: p2, r2: None },
        ];

        // min_samples = 1: recovers 1200 (clustered with 1203), 2000 (NONE), and -strand 5201 (ATTAAA),
        // while rejecting the internal-priming trap at 1600!
        let cfg1 = DiscoverConfig {
            min_reads: 3,
            min_samples: 1,
            discover_pas: true,
            strand_mode: StrandMode::ForwardFR,
            ..Default::default()
        };
        let (j1, pas1, sum1) = discover_novel_features(&idx, &fa_path, &samples, &cfg1).unwrap();
        assert!(j1.is_empty());
        assert_eq!(sum1.pas_sites, 3, "unexpected PAS sites: {pas1:?}");
        assert!(pas1.iter().all(|p| p.peak != 1600), "internal priming site leaked: {pas1:?}");
        let p_1200 = pas1.iter().find(|p| p.peak == 1200).expect("missing + PAS 1200");
        assert_eq!((p_1200.cluster_start, p_1200.cluster_end, p_1200.reads, p_1200.n_samples), (1200, 1203, 9, 2));
        assert_eq!(p_1200.pas_signal, "AATAAA");
        let p_2000 = pas1.iter().find(|p| p.peak == 2000).expect("missing + PAS 2000");
        assert_eq!((p_2000.reads, p_2000.n_samples, p_2000.pas_signal), (5, 1, "NONE"));
        let p_5201 = pas1.iter().find(|p| p.peak == 5201).expect("missing - PAS 5201");
        assert!(!p_5201.is_pos_strand);
        assert_eq!((p_5201.reads, p_5201.n_samples, p_5201.pas_signal), (7, 2, "ATTAAA"));

        // min_samples = 2 drops the single-sample site at 2000 and keeps 1200 + 5201
        let cfg2 = DiscoverConfig {
            min_reads: 3,
            min_samples: 2,
            discover_pas: true,
            strand_mode: StrandMode::ForwardFR,
            ..Default::default()
        };
        let (_, pas2, _) = discover_novel_features(&idx, &fa_path, &samples, &cfg2).unwrap();
        assert_eq!(pas2.len(), 2, "expected 2 reproducible PAS sites, got {pas2:?}");

        // Round-trip BED6+3 directly into `quant::apa::build_apa_index` (`langur quant --pas`)!
        let pas_bed = dir.path().join("discovered.pas.bed");
        write_discovered_pas_bed(&pas_bed, &pas2).unwrap();
        let bed_txt = std::fs::read_to_string(&pas_bed).unwrap();
        assert!(bed_txt.contains("chr1\t1199\t1203\tchr1:1200:+\t9\t+\tG_POS\t2\tAATAAA"), "bad BED:\n{bed_txt}");
        assert!(bed_txt.contains("chr1\t5200\t5201\tchr1:5201:-\t7\t-\tG_NEG\t2\tATTAAA"), "bad BED:\n{bed_txt}");

        let apa_idx = build_apa_index(
            &idx,
            &ApaConfig {
                enabled: true,
                pas_bed: Some(pas_bed),
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(apa_idx.genes.len(), 2, "both + and - genes should become multi-PAS via discovered BED");
        let g_pos_apa = apa_idx
            .genes
            .iter()
            .find(|g| idx.get_str(idx.genes()[g.gene_id as usize].gene_id) == "G_POS")
            .unwrap();
        assert_eq!(g_pos_apa.pas_genomic.as_slice(), &[1200, 2600]);
        let g_neg_apa = apa_idx
            .genes
            .iter()
            .find(|g| idx.get_str(idx.genes()[g.gene_id as usize].gene_id) == "G_NEG")
            .unwrap();
        assert_eq!(g_neg_apa.pas_genomic.as_slice(), &[5201, 4001]);
    }

    #[test]
    fn test_discover_audit_h1_donor_arich_exon_m1_pe_dedup_and_neg_priming() {
        use crate::seq::revcomp;

        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("h1.fa");
        let gtf_path = dir.path().join("h1.gtf");
        let idx_path = dir.path().join("h1.lidx");

        let mut seq = make_deterministic_genome(6000, 0xA11D_2026_7788);
        // G_ARICH (+): E1=101..300, E2=701..1200 where E2 starts with AAAAAAAG (Lys-Lys coding exon!)
        //   - Spliced read overhanging 6 bp into E2 (`E1[230..300] + "AAAAAA"`) stops at donor 300
        //     because min_anno_overhang=8 -> H1 MUST reject this as a false PAS at 300!
        //   - True PAS at 1-based 1050 (non-A downstream [1050..1075]) with short PE RF reads (both mates
        //     carrying poly(A) tail) -> M1 MUST count 1 per pair (3 pairs -> reads == 3, not 6)!
        seq[700..712].copy_from_slice(b"AAAAAAAGCGTC");
        seq[1015..1045].copy_from_slice(b"CGTCGTCGTCGTCGTCGTCGTCGTCGTCGT");
        seq[1025..1031].copy_from_slice(b"AATAAA");
        seq[1050..1075].copy_from_slice(b"CGTCGTCGTCGTCGTCGTCGTCGTC");

        // G_NEG_PRIME (-): E1=4401..4600, E2=2501..3500; internal priming trap at 1-based 3001
        //   (downstream [+1..+20] on - strand = 0-based 2980..3000 -> TTTTTTTTTTTT -> revcomp AAAAAAAAAAAA)
        seq[2980..3000].copy_from_slice(b"CGTTTTTTTTTTTTCGACGA");

        let s = std::str::from_utf8(&seq).unwrap();
        std::fs::write(&fa_path, format!(">chr1\n{s}\n")).unwrap();
        std::fs::write(
            &gtf_path,
            "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_ARICH\"; transcript_id \"TA\";\n\
             chr1\tt\texon\t701\t1200\t.\t+\t.\tgene_id \"G_ARICH\"; transcript_id \"TA\";\n\
             chr1\tt\texon\t4401\t4600\t.\t-\t.\tgene_id \"G_NEG_PRIME\"; transcript_id \"TB\";\n\
             chr1\tt\texon\t2501\t3500\t.\t-\t.\tgene_id \"G_NEG_PRIME\"; transcript_id \"TB\";\n",
        )
        .unwrap();

        let icfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa_path, &gtf_path, &idx_path, &icfg).unwrap();
        let idx = MmapIndex::open_no_decoys(&idx_path).unwrap();

        // H1 donor trap: 6 bp into AAAAAA exon 2 (70 bp of E1 + 6 A's = 76 bp)
        let donor_trap_sense = format!("{}AAAAAA", &s[230..300]);
        let donor_trap_rc = String::from_utf8(revcomp(donor_trap_sense.as_bytes())).unwrap();
        // M1 short PE RF fragment: R2 = sense [970..1050] + 15 A's; R1 = revcomp(R2) (same exact fragment!)
        let true_sense = format!("{}{}", &s[970..1050], "A".repeat(15));
        let true_rc = String::from_utf8(revcomp(true_sense.as_bytes())).unwrap();
        // - strand internal priming trap at 3001
        let neg_prime_sense = format!(
            "{}{}",
            String::from_utf8(revcomp(&seq[3000..3080])).unwrap(),
            "A".repeat(15)
        );
        let neg_prime_rc = String::from_utf8(revcomp(neg_prime_sense.as_bytes())).unwrap();

        let mut fq1 = String::new();
        let mut fq2 = String::new();
        for i in 0..6 {
            let q = "I".repeat(donor_trap_sense.len());
            fq1.push_str(&format!("@trap_{i}\n{donor_trap_rc}\n+\n{q}\n"));
            fq2.push_str(&format!("@trap_{i}\n{donor_trap_sense}\n+\n{q}\n"));
        }
        for i in 0..3 {
            let q = "I".repeat(true_sense.len());
            fq1.push_str(&format!("@true_{i}\n{true_rc}\n+\n{q}\n"));
            fq2.push_str(&format!("@true_{i}\n{true_sense}\n+\n{q}\n"));
        }
        for i in 0..6 {
            let q = "I".repeat(neg_prime_sense.len());
            fq1.push_str(&format!("@negp_{i}\n{neg_prime_rc}\n+\n{q}\n"));
            fq2.push_str(&format!("@negp_{i}\n{neg_prime_sense}\n+\n{q}\n"));
        }
        let r1 = dir.path().join("rf_1.fq");
        let r2 = dir.path().join("rf_2.fq");
        std::fs::write(&r1, &fq1).unwrap();
        std::fs::write(&r2, &fq2).unwrap();

        let samples = vec![DiscoverSample { r1, r2: Some(r2) }];
        let cfg = DiscoverConfig {
            min_reads: 3,
            min_samples: 1,
            discover_pas: true,
            strand_mode: StrandMode::ReverseRF,
            ..Default::default()
        };
        let (_jncs, pas, sum) = discover_novel_features(&idx, &fa_path, &samples, &cfg).unwrap();
        assert_eq!(pas.len(), 1, "H1/neg-priming failed: expected only true PAS 1050, got {pas:?}");
        assert_eq!(pas[0].peak, 1050);
        assert_eq!(pas[0].reads, 3, "M1 failed: short PE fragment double-counted poly(A) site: {pas:?}");
        assert!(sum.candidate_genes >= 1, "PAS-only gene must increment candidate_genes");

        // Low: min_samples > samples.len() short-circuits cleanly
        let cfg_hi = DiscoverConfig {
            min_samples: 5,
            ..cfg
        };
        let (j_hi, pas_hi, sum_hi) = discover_novel_features(&idx, &fa_path, &samples, &cfg_hi).unwrap();
        assert!(j_hi.is_empty() && pas_hi.is_empty() && sum_hi.total_mates_scanned == 0);
    }

    #[test]
    fn test_discover_audit3_min_samples_with_min_frac_and_cross_gene_pas_merge() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("cg.fa");
        let gtf_path = dir.path().join("cg.gtf");
        let idx_path = dir.path().join("cg.lidx");

        let mut seq = make_deterministic_genome(5000, 0x7777_8888_9999);
        // Gene G_FRAC (+): E1=101..300, E2=1201..1500; cryptic exon 701..760 (intron 301..700 -> GT..AG)
        seq[300..302].copy_from_slice(b"GT");
        seq[698..700].copy_from_slice(b"AG");
        seq[1198..1200].copy_from_slice(b"AG");
        // Overlapping same-strand genes G_A and G_B sharing terminal exon 3001..4200,
        // distinguished by unique 5' exons (G_A E1=2001..2200, G_B E1=2501..2700) so spliced
        // reads starting in each gene's unique exon map uniquely to G_A or G_B and clip at 3500 / 3502!
        seq[3450..3495].copy_from_slice(b"CGTCGTCGTCGTCGTCGTCGTCGTCGTCGTCGTCGTCGTCGTCGT");
        seq[3475..3481].copy_from_slice(b"AATAAA");
        seq[3500..3525].copy_from_slice(b"CGTCGTCGTCGTCGTCGTCGTCGTC");
        let s = std::str::from_utf8(&seq).unwrap();
        std::fs::write(&fa_path, format!(">chr1\n{s}\n")).unwrap();
        std::fs::write(
            &gtf_path,
            "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_FRAC\"; transcript_id \"TF\";\n\
             chr1\tt\texon\t1201\t1500\t.\t+\t.\tgene_id \"G_FRAC\"; transcript_id \"TF\";\n\
             chr1\tt\texon\t2001\t2200\t.\t+\t.\tgene_id \"G_A\"; transcript_id \"TA\";\n\
             chr1\tt\texon\t3451\t4200\t.\t+\t.\tgene_id \"G_A\"; transcript_id \"TA\";\n\
             chr1\tt\texon\t2501\t2700\t.\t+\t.\tgene_id \"G_B\"; transcript_id \"TB\";\n\
             chr1\tt\texon\t3451\t4200\t.\t+\t.\tgene_id \"G_B\"; transcript_id \"TB\";\n",
        )
        .unwrap();

        let icfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa_path, &gtf_path, &idx_path, &icfg).unwrap();
        let idx = MmapIndex::open_no_decoys(&idx_path).unwrap();

        let q100 = "I".repeat(100);
        let polya = "A".repeat(20);
        let r_anno = format!("{}{}", &s[250..300], &s[1200..1250]);
        let r_nov = format!("{}{}", &s[240..300], &s[700..740]);
        // Spliced poly(A) read unique to G_A (30 bp of E1 2170..2200 + 50 bp of E2 3450..3500 + 20 A) -> peak 3500
        let r_pas_a = format!("{}{}{}", &s[2170..2200], &s[3450..3500], polya);
        // Spliced poly(A) read unique to G_B (28 bp of E1 2672..2700 + 52 bp of E2 3450..3502 + 20 A) -> peak 3502 (2 bp away!)
        let r_pas_b = format!("{}{}{}", &s[2672..2700], &s[3450..3502], polya);

        let mut fq1 = String::new();
        let mut fq2 = String::new();
        // Sample 1: 4 novel + 6 anno (frac = 0.40 >= 0.15 -> passes) + 2 G_A PAS reads (peak 3500)
        for i in 0..4 {
            fq1.push_str(&format!("@n1_{i}\n{r_nov}\n+\n{q100}\n"));
        }
        for i in 0..6 {
            fq1.push_str(&format!("@a1_{i}\n{r_anno}\n+\n{q100}\n"));
        }
        for i in 0..2 {
            fq1.push_str(&format!("@pa_{i}\n{r_pas_a}\n+\n{q100}\n"));
        }
        // Sample 2: 4 novel + 96 anno (frac = 0.04 < 0.15 -> fails min_frac!) + 2 G_B PAS reads (peak 3502)
        for i in 0..4 {
            fq2.push_str(&format!("@n2_{i}\n{r_nov}\n+\n{q100}\n"));
        }
        for i in 0..96 {
            fq2.push_str(&format!("@a2_{i}\n{r_anno}\n+\n{q100}\n"));
        }
        for i in 0..2 {
            fq2.push_str(&format!("@pb_{i}\n{r_pas_b}\n+\n{q100}\n"));
        }

        let p1 = dir.path().join("s1.fq");
        let p2 = dir.path().join("s2.fq");
        std::fs::write(&p1, &fq1).unwrap();
        std::fs::write(&p2, &fq2).unwrap();
        let samples = vec![
            DiscoverSample { r1: p1, r2: None },
            DiscoverSample { r1: p2, r2: None },
        ];

        // 1) Joint --min-samples 2 + --min-frac 0.15 rejects G_FRAC SJ (only sample 1 passes min_frac),
        //    while M2 cross-gene ±15bp PAS merge combines G_A (2 reads, s0, peak 3500) + G_B (2 reads, s1, peak 3502)
        //    into ONE merged PAS cluster with reads=4, n_samples=2, cluster=[3500, 3502]!
        let cfg = DiscoverConfig {
            min_reads: 4,
            min_frac: 0.15,
            min_sample_reads: 2,
            min_samples: 2,
            discover_pas: true,
            strand_mode: StrandMode::ForwardFR,
            ..Default::default()
        };
        let (jncs, pas, _) = discover_novel_features(&idx, &fa_path, &samples, &cfg).unwrap();
        assert!(jncs.is_empty(), "joint min_samples=2 + min_frac=0.15 must reject SJ: {jncs:?}");
        assert_eq!(pas.len(), 1, "M2 cross-gene ±15bp PAS merge must emit 1 merged site: {pas:?}");
        assert_eq!((pas[0].reads, pas[0].n_samples), (4, 2));
        assert_eq!((pas[0].cluster_start, pas[0].cluster_end), (3500, 3502));
        assert_eq!(pas[0].pas_signal, "AATAAA");
    }

    #[test]
    fn test_try_load_validated_fai_edge_cases() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("ref.fa");
        let fai_path = dir.path().join("ref.fa.fai");

        let line60 = "ACGT".repeat(15); // 60 bp
        let fa_content = format!(
            ">chr1\n{line60}\n{line60}\n{line60}\n{line60}\n>chr2\n{line60}\n{line60}\n"
        );
        std::fs::write(&fa_path, &fa_content).unwrap();

        let mut by_chrom: FxHashMap<String, Vec<u32>> = FxHashMap::default();
        by_chrom.insert("chr1".to_string(), vec![0]);
        by_chrom.insert("chr2".to_string(), vec![1]);

        let chr1_off = ">chr1\n".len() as u64; // 6
        let chr2_off = (">chr1\n".len() + 4 * 61 + ">chr2\n".len()) as u64; // 6 + 244 + 6 = 256

        // 1. Valid .fai succeeds.
        std::fs::write(
            &fai_path,
            format!("chr1\t240\t{chr1_off}\t60\t61\nchr2\t120\t{chr2_off}\t60\t61\n"),
        )
        .unwrap();
        let loaded = try_load_validated_fai(&fa_path, &by_chrom).expect("valid .fai must load");
        assert_eq!(loaded["chr1"].length, 240);
        assert_eq!(loaded["chr2"].length, 120);

        // 2. Truncated .fai entry whose end_byte lands on an internal '\n' of chr1 MUST be rejected.
        std::fs::write(
            &fai_path,
            format!("chr1\t120\t{chr1_off}\t60\t61\nchr2\t120\t{chr2_off}\t60\t61\n"),
        )
        .unwrap();
        assert!(
            try_load_validated_fai(&fa_path, &by_chrom).is_none(),
            "truncated .fai landing on internal newline must fall back to needletail"
        );

        // 3. Multi-line entry with line_width == line_bases must be rejected by fai_end_byte.
        assert!(fai_end_byte(120, 6, 60, 60).is_none());
        // Single-line entry with no trailing newline (length <= line_bases) remains valid.
        assert_eq!(fai_end_byte(60, 6, 60, 60), Some(66));

        // 4. Duplicate contig names out of file-offset order keep the smallest offset (file-order first).
        let fa_dup = format!(">chr1\n{line60}\n>chr1\n{line60}\n{line60}\n");
        std::fs::write(&fa_path, &fa_dup).unwrap();
        let off1 = ">chr1\n".len() as u64; // 6
        let off2 = (">chr1\n".len() + 61 + ">chr1\n".len()) as u64; // 73
        // List second occurrence first in .fai:
        std::fs::write(
            &fai_path,
            format!("chr1\t120\t{off2}\t60\t61\nchr1\t60\t{off1}\t60\t61\n"),
        )
        .unwrap();
        let mut by_dup: FxHashMap<String, Vec<u32>> = FxHashMap::default();
        by_dup.insert("chr1".to_string(), vec![0]);
        let loaded_dup = try_load_validated_fai(&fa_path, &by_dup).expect("valid dup .fai");
        assert_eq!(loaded_dup["chr1"].offset, off1);
        assert_eq!(loaded_dup["chr1"].length, 60);

        // 5. CRLF (\r\n), blank lines before next '>', and EOF without trailing newline succeed.
        let fa_crlf = format!(">chr1\r\n{line60}\r\n{line60}\r\n\r\n>chr2\r\n{line60}");
        std::fs::write(&fa_path, &fa_crlf).unwrap();
        let c1_off = ">chr1\r\n".len() as u64; // 7
        let c2_off = (">chr1\r\n".len() + 2 * 62 + 2 + ">chr2\r\n".len()) as u64;
        std::fs::write(
            &fai_path,
            format!("chr1\t120\t{c1_off}\t60\t62\nchr2\t60\t{c2_off}\t60\t60\n"),
        )
        .unwrap();
        let loaded_crlf = try_load_validated_fai(&fa_path, &by_chrom)
            .expect("CRLF + blank line + EOF without newline must load");
        assert_eq!(loaded_crlf["chr1"].length, 120);
        assert_eq!(loaded_crlf["chr2"].length, 60);

        // 6. >64 trailing newlines after last contig safely fall back to needletail (None).
        let fa_trail = format!(">chr1\n{line60}\n{}", "\n".repeat(70));
        std::fs::write(&fa_path, &fa_trail).unwrap();
        std::fs::write(&fai_path, "chr1\t60\t6\t60\t61\n").unwrap();
        assert!(
            try_load_validated_fai(&fa_path, &by_dup).is_none(),
            ">64 trailing bytes after last contig must fall back to needletail"
        );
    }

    #[test]
    fn test_can_fast_no_clip_and_branch2_multinode_2snp_parity() {
        let mut acfg = AlignConfig {
            max_decoy_candidates: 0,
            min_anno_overhang: 6,
            ..Default::default()
        };
        assert!(
            !can_fast_no_clip(&acfg),
            "min_anno_overhang=6 (<7) must not enable fast no-clip even with max_decoy_candidates=0"
        );
        acfg.min_anno_overhang = 7;
        assert!(can_fast_no_clip(&acfg));
        acfg.min_anno_overhang = 8;
        assert!(can_fast_no_clip(&acfg));

        // Build a 1-gene index where exon 2 has an alternative 3' splice site (AA), splitting it into
        // two contiguous nodes: Node 1 (80 bp, [1000..1080)) and Node 2 (40 bp, [1080..1120)).
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("g.fa");
        let gtf_path = dir.path().join("g.gtf");
        let idx_path = dir.path().join("g.lidx");

        let seq: String = {
            const BASES: [u8; 4] = *b"ACGT";
            let mut st: u64 = 0x777_0001_CAFE_BABE;
            (0..2000)
                .map(|_| {
                    st ^= st << 13;
                    st ^= st >> 7;
                    st ^= st << 17;
                    BASES[(st as usize) & 3] as char
                })
                .collect()
        };
        std::fs::write(&fa_path, format!(">chr1\n{seq}\n")).unwrap();
        // TX1: E1 [100..200], E2 [1001..1120] (1-based) -> contiguous 120 bp
        // TX2: E1 [100..200], E2_short [1081..1120] -> forces AA split at 1080 (Node1=80bp, Node2=40bp)
        let gtf = "\
chr1\ttest\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";
chr1\ttest\texon\t1001\t1120\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";
chr1\ttest\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\";
chr1\ttest\texon\t1081\t1120\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\";
";
        std::fs::write(&gtf_path, gtf).unwrap();
        let icfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa_path, &gtf_path, &idx_path, &icfg).unwrap();
        let idx = MmapIndex::open_no_decoys(&idx_path).unwrap();

        // Verify the CSG split exon 2 into two contiguous nodes (len 80 and len 40).
        let nodes = idx.gene_nodes(0);
        assert!(
            nodes.len() >= 3 && nodes[1].len == 80 && nodes[2].len == 40,
            "expected contiguous 80+40 bp nodes, got {:?}",
            nodes.iter().map(|n| n.len).collect::<Vec<_>>()
        );

        // 100-bp read spanning Node 1 [20..80) (60 bp) + Node 2 [0..40) (40 bp), with 2 consecutive
        // SNPs at positions 55 and 56 (4-5 bp before the Node 1 -> Node 2 boundary: max_n - best_len = 5 > 3).
        let mut read = seq.as_bytes()[1020..1120].to_vec();
        let flip = |b: u8| match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        read[55] = flip(read[55]);
        read[56] = flip(read[56]);

        let align_cfg = AlignConfig {
            strand_mode: StrandMode::ForwardFR,
            max_decoy_candidates: 0,
            min_anno_overhang: 8,
            ..Default::default()
        };
        let mut scratch = AlignScratch::new(&align_cfg);
        let thresh = no_clip_score_threshold(read.len(), 12, 0, &align_cfg).unwrap();

        // Check what align_single_read actually scores from Node 1's prefix anchor.
        let aln_score = match align_single_read(&idx, &read, &align_cfg, &mut scratch) {
            SingleAlignOutcome::Mapped(alns) => alns.iter().map(|a| a.score).max().unwrap_or(0),
            _ => 0,
        };

        // Probe the first window inside Node 1 (positions 0..17): verify_no_clip_slot MUST agree
        // with align_single_read and NEVER falsely return Proven if the anchor fails to cross.
        let h = idx.header();
        let k = h.minimizer_k as usize;
        let w = h.minimizer_w as usize;
        let m = extract_window_minimizer_clean(&read, 0, k, w, idx.hash_bits());
        let mut slots = [0u64; LOOKUP_BATCH];
        let mut orig = [0u8; LOOKUP_BATCH];
        let (nh, _) = lookup_minimizer_batch(&idx.minimizer_table(), &[m], &[], &mut slots, &mut orig);
        assert_eq!(nh, 1, "minimizer in Node 1 must hit index");

        let probe = verify_no_clip_slot(
            &idx,
            &read,
            m,
            slots[0],
            k as u32,
            true,
            false,
            thresh,
            &align_cfg,
            &mut scratch.rc_norm,
            &mut scratch.work,
        );
        // With Node 1 anchor alone, align_node_segment_fwd stops at pos 55 (5 bp before boundary,
        // so to_boundary is None -> score = 110 < thresh = 177), whereas Branch 2's removed
        // ungapped_score_meets would have falsely scored 98*2 - 2*4 = 188 >= 177 and returned Proven!
        assert_ne!(
            probe,
            NoClipProbeResult::Proven,
            "Branch 2 must NOT falsely prove multi-node 2-SNP boundary read (aln_score={aln_score}, thresh={thresh})"
        );
    }

    #[test]
    fn test_discover_suppresses_raw_3p_adapter_and_polyg_clips_on_both_strands() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("g.fa");
        let gtf_path = dir.path().join("g.gtf");
        let idx_path = dir.path().join("g.lidx");

        let mk_dna = |len: usize, mut st: u64| -> String {
            const BASES: [u8; 4] = *b"ACGT";
            (0..len)
                .map(|_| {
                    st ^= st << 13;
                    st ^= st >> 7;
                    st ^= st << 17;
                    BASES[(st as usize) & 3] as char
                })
                .collect()
        };
        let seq = mk_dna(2000, 0xD15C_ADA1);
        std::fs::write(&fa_path, format!(">chr1\n{seq}\n")).unwrap();
        // 2-exon gene: E1 [101..200], E2 [1001..1100]
        let gtf = "\
chr1\ttest\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";
chr1\ttest\texon\t1001\t1100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";
";
        std::fs::write(&gtf_path, gtf).unwrap();
        let icfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa_path, &gtf_path, &idx_path, &icfg).unwrap();
        let idx = MmapIndex::open_no_decoys(&idx_path).unwrap();

        let e1 = &seq.as_bytes()[100..200];
        let e2 = &seq.as_bytes()[1000..1100];
        let cryptic = mk_dna(30, 0xC27B_1111);
        let truseq = b"AGATCGGAAGAGCACACGTCTGAACTCCAG";
        let polyg = b"GGGGGGGGGGGGGGGGGGGGGGGGGGGGGG";

        let cfg_on = DiscoverConfig::default();
        assert!(cfg_on.adapter_rescue);
        let cfg_off = DiscoverConfig {
            adapter_rescue: false,
            ..Default::default()
        };

        // 1. Sense alignment ending at E1 donor with TruSeq 3' adapter clip -> suppressed when on, kept when off
        let mut q_sense_adap = e1[40..100].to_vec();
        q_sense_adap.extend_from_slice(truseq);
        let aln_sense = ReadAlignment {
            gene_id: 0,
            read_is_sense: true,
            soft_left: 0,
            soft_right: truseq.len() as u32,
            score: 120,
            segs: smallvec::smallvec![crate::align::AlignedNodeSeg {
                node_id: 0,
                node_offset: 40,
                ref_len: 60,
                read_len: 60,
                matches: 60,
                mismatches: 0,
                indels: 0,
            }],
            has_circ: false,
            adapter_rescued: false,
        };
        let mut out_on = GeneClipMap::default();
        let mut out_off = GeneClipMap::default();
        assert_eq!(
            extract_boundary_clips(&idx, &aln_sense, &q_sense_adap, &cfg_on, &mut out_on),
            0,
            "sense raw-3' TruSeq clip must be suppressed when adapter_rescue=true"
        );
        assert_eq!(
            extract_boundary_clips(&idx, &aln_sense, &q_sense_adap, &cfg_off, &mut out_off),
            1,
            "sense TruSeq clip should pass through when --no-adapter-rescue"
        );

        // 2. Antisense alignment starting at E2 acceptor with revcomp(TruSeq) on soft_left -> suppressed when on
        let rc = |s: &[u8]| -> Vec<u8> {
            s.iter()
                .rev()
                .map(|&b| match b {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    b'T' => b'A',
                    _ => b'N',
                })
                .collect()
        };
        let mut q_anti_adap = rc(truseq);
        q_anti_adap.extend_from_slice(&e2[0..60]);
        let aln_anti = ReadAlignment {
            gene_id: 0,
            read_is_sense: false,
            soft_left: truseq.len() as u32,
            soft_right: 0,
            score: 120,
            segs: smallvec::smallvec![crate::align::AlignedNodeSeg {
                node_id: 1,
                node_offset: 0,
                ref_len: 60,
                read_len: 60,
                matches: 60,
                mismatches: 0,
                indels: 0,
            }],
            has_circ: false,
            adapter_rescued: false,
        };
        assert_eq!(
            extract_boundary_clips(&idx, &aln_anti, &q_anti_adap, &cfg_on, &mut out_on),
            0,
            "antisense raw-3' TruSeq clip must be suppressed when adapter_rescue=true"
        );
        assert_eq!(
            extract_boundary_clips(&idx, &aln_anti, &q_anti_adap, &cfg_off, &mut out_off),
            1
        );

        // 3. Sense poly-G clip -> suppressed when on
        let mut q_sense_pg = e1[40..100].to_vec();
        q_sense_pg.extend_from_slice(polyg);
        assert_eq!(
            extract_boundary_clips(&idx, &aln_sense, &q_sense_pg, &cfg_on, &mut out_on),
            0
        );

        // 4. Genuine cryptic-exon biological clip -> ALWAYS preserved when adapter_rescue=true!
        let mut q_sense_cryptic = e1[40..100].to_vec();
        q_sense_cryptic.extend_from_slice(cryptic.as_bytes());
        assert_eq!(
            extract_boundary_clips(&idx, &aln_sense, &q_sense_cryptic, &cfg_on, &mut out_on),
            1,
            "genuine biological cryptic-exon clip must never be suppressed"
        );
    }

    #[test]
    fn test_milestone2_p1_p2_p3_p4_microexon_discovery_and_guardrails() {
        use crate::index::{build_index_from_files, DecoyMode, IndexBuildConfig};

        let dir = tempfile::tempdir().unwrap();
        // Deterministic 230 kb genome without accidental AG..GT microexon collisions:
        // use LCG and sanitize any stray `GT`/`AG` inside the 200 kb intron around our 3 bp motif.
        let bases = *b"ACGT";
        let mut x = 0x1122_3344_5566_7788_u64;
        let mut seq = vec![b'C'; 235_000];
        for b in &mut seq {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            *b = bases[((x >> 32) & 3) as usize];
        }

        // Helper: install GT donor after 1-based exon end `don`, AG acceptor before 1-based `acc`
        let set_don = |s: &mut [u8], don_1b: usize| {
            s[don_1b] = b'G';
            s[don_1b + 1] = b'T';
        };
        let set_acc = |s: &mut [u8], acc_1b: usize| {
            s[acc_1b - 3] = b'A';
            s[acc_1b - 2] = b'G';
        };

        // Gene 1 (P3: 3 bp microexon, unique AG+3bp+GT in 2 kb intron):
        //   E1: 101..300, E2: 2301..2500; ME3 = 1201..1203 ("CGA")
        set_don(&mut seq, 300);
        set_acc(&mut seq, 2301);
        // Clear any accidental `AGCGA`+`GT` inside 301..2300 before placing unique copy at 1201..1203
        for p in 305..2290 {
            if &seq[p - 2..p + 5] == b"AGCGAGT" {
                seq[p] = b'T';
            }
        }
        set_acc(&mut seq, 1201);
        seq[1200..1203].copy_from_slice(b"CGA");
        set_don(&mut seq, 1203);

        // Gene 2 (P3 precision guard: 3 bp microexon with DUPLICATE AG+3bp+GT -> must be rejected by !me_tied!)
        //   E1: 3101..3300, E2: 5301..5500; two copies of AG+"TGC"+GT at 4101..4103 and 4701..4703
        set_don(&mut seq, 3300);
        set_acc(&mut seq, 5301);
        set_acc(&mut seq, 4101);
        seq[4100..4103].copy_from_slice(b"TGC");
        set_don(&mut seq, 4103);
        set_acc(&mut seq, 4701);
        seq[4700..4703].copy_from_slice(b"TGC");
        set_don(&mut seq, 4703);

        // Gene 3 (P2: 25 bp microexon with ONLY 6 bp exact partner suffix, qlen = 31):
        //   E1: 6101..6300, E2: 8301..8500; ME25 = 7201..7225
        set_don(&mut seq, 6300);
        set_acc(&mut seq, 8301);
        set_acc(&mut seq, 7201);
        set_don(&mut seq, 7225);

        // Gene 4 (P1: 1-sided -> 2-sided completion at min_reads = 5, min_frac = 0.05):
        //   E1: 9101..9300, E2: 11301..11500; ME18 = 10201..10218
        //   6 donor clips match 1-step (18 bp ME + 0 bp partner -> 1-step only if >=12 bp; use 16 bp inside ME),
        //   and ONLY 2 donor clips extend 7 bp into E2 (qlen=25, < min_reads=5)!
        set_don(&mut seq, 9300);
        set_acc(&mut seq, 11301);
        set_acc(&mut seq, 10201);
        set_don(&mut seq, 10218);

        // Gene 5 (Negative control: 150 bp TDP-43-style cryptic exon with internal GT at +12, +20, +28 bp):
        //   E1: 12101..12300, E2: 14301..14500; CE150 = 13101..13250
        set_don(&mut seq, 12300);
        set_acc(&mut seq, 14301);
        set_acc(&mut seq, 13101);
        set_don(&mut seq, 13250);
        // Plant internal GT donors at +12, +20, +28 bp inside CE150
        for off in [12usize, 20, 28] {
            seq[13100 + off] = b'G';
            seq[13100 + off + 1] = b'T';
        }

        // Gene 6 (P4: 6 bp microexon inside a 200,000 bp intron — 2x old 100 kb cap!):
        //   E1: 20101..20300, E2: 220301..220500; ME6 = 120101..120106 ("CGTAGC")
        set_don(&mut seq, 20300);
        set_acc(&mut seq, 220301);
        for p in 20310..220290 {
            if &seq[p - 2..p + 8] == b"AGCGTAGCGT" {
                seq[p] = b'A';
            }
        }
        set_acc(&mut seq, 120101);
        seq[120100..120106].copy_from_slice(b"CGTAGC");
        set_don(&mut seq, 120106);

        let fa = dir.path().join("m2.fa");
        let gtf = dir.path().join("m2.gtf");
        let lidx = dir.path().join("m2.lidx");
        std::fs::write(&fa, format!(">chr1\n{}\n", std::str::from_utf8(&seq).unwrap())).unwrap();
        std::fs::write(
            &gtf,
            "chr1\tT\texon\t101\t300\t.\t+\t.\tgene_id \"G_P3\"; transcript_id \"T1\";\n\
             chr1\tT\texon\t2301\t2500\t.\t+\t.\tgene_id \"G_P3\"; transcript_id \"T1\";\n\
             chr1\tT\texon\t3101\t3300\t.\t+\t.\tgene_id \"G_P3_TIE\"; transcript_id \"T2\";\n\
             chr1\tT\texon\t5301\t5500\t.\t+\t.\tgene_id \"G_P3_TIE\"; transcript_id \"T2\";\n\
             chr1\tT\texon\t6101\t6300\t.\t+\t.\tgene_id \"G_P2\"; transcript_id \"T3\";\n\
             chr1\tT\texon\t8301\t8500\t.\t+\t.\tgene_id \"G_P2\"; transcript_id \"T3\";\n\
             chr1\tT\texon\t9101\t9300\t.\t+\t.\tgene_id \"G_P1\"; transcript_id \"T4\";\n\
             chr1\tT\texon\t11301\t11500\t.\t+\t.\tgene_id \"G_P1\"; transcript_id \"T4\";\n\
             chr1\tT\texon\t12101\t12300\t.\t+\t.\tgene_id \"G_CE150\"; transcript_id \"T5\";\n\
             chr1\tT\texon\t14301\t14500\t.\t+\t.\tgene_id \"G_CE150\"; transcript_id \"T5\";\n\
             chr1\tT\texon\t20101\t20300\t.\t+\t.\tgene_id \"G_P4\"; transcript_id \"T6\";\n\
             chr1\tT\texon\t220301\t220500\t.\t+\t.\tgene_id \"G_P4\"; transcript_id \"T6\";\n",
        )
        .unwrap();
        let bcfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa, &gtf, &lidx, &bcfg).unwrap();
        let idx = MmapIndex::open(&lidx).unwrap();

        let s = std::str::from_utf8(&seq).unwrap();
        let mut fq = String::new();
        let mut push_r = |name: &str, rseq: &str| {
            fq.push_str(&format!("@{name}\n{rseq}\n+\n{}\n", "I".repeat(rseq.len())));
        };

        // G_P3: 6 reads with 65 bp E1 + 3 bp ME3 + 12 bp E2 (qlen = 15 < MICROEXON_MIN_QLEN = 16 -> must NOT emit!)
        for i in 0..6 {
            let r = format!("{}{}{}", &s[235..300], &s[1200..1203], &s[2300..2312]);
            push_r(&format!("p3_{i}"), &r);
        }
        // G_P3_TIE: 6 reads with 65 bp E1 + 3 bp ME3_TIE + 12 bp E2 (2 exact intron copies -> must NOT emit!)
        for i in 0..6 {
            let r = format!("{}{}{}", &s[3235..3300], &s[4100..4103], &s[5300..5312]);
            push_r(&format!("p3tie_{i}"), &r);
        }
        // G_P2: 6 reads with 69 bp E1 + 25 bp ME25 + 6 bp E2 (suf_len = 6 < old 10!)
        for i in 0..6 {
            let r = format!("{}{}{}", &s[6231..6300], &s[7200..7225], &s[8300..8306]);
            push_r(&format!("p2_{i}"), &r);
        }
        // G_P1: 6 reads with 70 bp E1 + 16 bp inside ME18 (1-step left flank only -> 6 reads >= min_reads=5)
        //       + ONLY 2 reads spanning 70 bp E1 + 18 bp ME18 + 7 bp E2 (2 < min_reads=5 -> P1 completes!)
        //       + 10 annotated E1->E2 reads (2/12 = 0.167 >= min_frac=0.05!)
        for i in 0..6 {
            let r = format!("{}{}", &s[9230..9300], &s[10200..10216]);
            push_r(&format!("p1_1s_{i}"), &r);
        }
        for i in 0..2 {
            let r = format!("{}{}{}", &s[9230..9300], &s[10200..10218], &s[11300..11307]);
            push_r(&format!("p1_2s_{i}"), &r);
        }
        for i in 0..10 {
            let r = format!("{}{}", &s[9250..9300], &s[11300..11350]);
            push_r(&format!("p1_anno_{i}"), &r);
        }
        // G_CE150: 8 reads with 58 bp E1 + 42 bp inside CE150 (triggers long_intronic_acceptors!)
        //          + 2 adversarial reads spanning E1 + 12 bp CE150 + 6 bp E2 (must be BLOCKED by guardrail!)
        for i in 0..8 {
            let r = format!("{}{}", &s[12242..12300], &s[13100..13142]);
            push_r(&format!("ce150_long_{i}"), &r);
        }
        for i in 0..2 {
            let r = format!("{}{}{}", &s[12250..12300], &s[13100..13112], &s[14300..14306]);
            push_r(&format!("ce150_adv_{i}"), &r);
        }
        // G_P4: 6 reads with 70 bp E1 + 6 bp ME6 + 12 bp E2 inside 200 kb intron!
        for i in 0..6 {
            let r = format!("{}{}{}", &s[20230..20300], &s[120100..120106], &s[220300..220312]);
            push_r(&format!("p4_{i}"), &r);
        }

        let fq_path = dir.path().join("m2.fq");
        std::fs::write(&fq_path, fq).unwrap();
        let samples = vec![DiscoverSample {
            r1: fq_path,
            r2: None,
        }];

        let cfg = DiscoverConfig {
            min_reads: 5,
            min_frac: 0.05,
            min_samples: 1,
            flank_pad: 0,
            ..Default::default()
        };

        // Run all 4 ablation stages on the exact same synthetic cohort:
        let run_arm = |ab: MicroexonAblation| -> FxHashSet<(u32, u32)> {
            let (jncs, _, _) =
                discover_novel_features_with_ablation(&idx, &fa, &samples, &cfg, ab).unwrap();
            jncs.into_iter().map(|j| (j.intron_start, j.intron_end)).collect()
        };

        let arm_v15 = run_arm(MicroexonAblation {
            min_len: 6,
            max_direct_intron: 100_000,
            enable_p2: false,
            enable_p1: false,
        });
        let arm_p4 = run_arm(MicroexonAblation {
            min_len: 6,
            max_direct_intron: usize::MAX,
            enable_p2: false,
            enable_p1: false,
        });
        let arm_p2 = run_arm(MicroexonAblation {
            min_len: 6,
            max_direct_intron: usize::MAX,
            enable_p2: true,
            enable_p1: false,
        });
        let arm_full = run_arm(MicroexonAblation::DEFAULT);

        let truth_microexons = [
            ("G_P4 (6bp/200kb)", (20301, 120100), (120107, 220300)),
            ("G_P2 (25bp/6bp-suf)", (6301, 7200), (7226, 8300)),
            ("G_P1 (18bp/2-read-partner)", (9301, 10200), (10219, 11300)),
        ];
        let count_both = |set: &FxHashSet<(u32, u32)>| -> usize {
            truth_microexons
                .iter()
                .filter(|(_, l, r)| set.contains(l) && set.contains(r))
                .count()
        };

        // Strictly monotonic synthetic ablation progression: 0 (v1.5) -> 1 (+P4) -> 2 (+P2) -> 3 (+P1+P2)!
        assert_eq!(count_both(&arm_v15), 0, "v1.5 should miss all 3 synthetic >=6bp microexons: {arm_v15:?}");
        assert_eq!(count_both(&arm_p4), 1, "+P4 should recover G_P4 (6bp/200kb): {arm_p4:?}");
        assert_eq!(count_both(&arm_p2), 2, "+P2 should also recover G_P2: {arm_p2:?}");
        assert_eq!(count_both(&arm_full), 3, "+P1+P2 should recover all 3 synthetic >=6bp microexons: {arm_full:?}");

        // Precision guardrails:
        // (1) 3-5 bp microexons (G_P3 and G_P3_TIE) MUST NOT be emitted (P3 reverted due to 3.2% real-data precision)
        assert!(!arm_full.contains(&(301, 1200)) && !arm_full.contains(&(1204, 2300)));
        assert!(!arm_full.contains(&(3301, 4100)) && !arm_full.contains(&(3301, 4700)));
        // (2) Large 150 bp cryptic exon (G_CE150) emits ONLY its real left flank (12301, 13100),
        //     NEVER a fake internal GT microexon donor at (13113, 14300)!
        assert!(arm_full.contains(&(12301, 13100)));
        assert!(
            !arm_full.contains(&(13113, 14300)),
            "long_intronic_acceptors guardrail failed: fake internal GT emitted inside 150 bp CE: {arm_full:?}"
        );
        // Total junctions in full arm = 3*2 (microexons) + 1 (CE150 left flank) = 7 (100% precision!)
        assert_eq!(arm_full.len(), 7, "unexpected false-positive junction in arm_full: {arm_full:?}");

        // Verify H6 min_frac still rejects P1 completion when partner fraction falls below min_frac!
        let cfg_strict_frac = DiscoverConfig {
            min_reads: 5,
            min_frac: 0.30, // G_P1 partner has 2/(10+2) = 0.167 < 0.30 -> MUST be rejected!
            min_samples: 1,
            flank_pad: 0,
            ..Default::default()
        };
        let (jncs_sf, _, _) = discover_novel_features(&idx, &fa, &samples, &cfg_strict_frac).unwrap();
        let set_sf: FxHashSet<(u32, u32)> =
            jncs_sf.into_iter().map(|j| (j.intron_start, j.intron_end)).collect();
        assert!(
            !set_sf.contains(&(10219, 11300)),
            "P1 completion bypassed min_frac=0.30 (2/12=0.167): {set_sf:?}"
        );
    }

    #[test]
    fn test_milestone2_audit_p1_no_double_count_36bp_g_boundary_minus_strand_and_multisample() {
        use crate::index::{build_index_from_files, DecoyMode, IndexBuildConfig};
        use crate::seq::revcomp;

        let dir = tempfile::tempdir().unwrap();
        let bases = *b"ACGT";
        let mut x = 0x5A5A_1234_9876_FEDC_u64;
        let mut seq = vec![b'C'; 18_000];
        for b in &mut seq {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            *b = bases[((x >> 32) & 3) as usize];
        }
        let set_don = |s: &mut [u8], don_1b: usize| {
            s[don_1b] = b'G';
            s[don_1b + 1] = b'T';
        };
        let set_acc = |s: &mut [u8], acc_1b: usize| {
            s[acc_1b - 3] = b'A';
            s[acc_1b - 2] = b'G';
        };

        // Gene 1 (+): G_ME36_1STEP — 36 bp microexon (1201..1236) between E1 (101..300) and E2 (2301..2500).
        //   - E2 starts with 'G' (canonical G|GT boundary) so a qlen=37 clip (36bp ME + 1bp 'G')
        //     matches 1-step 0mm — Bug #2 regression: MUST NOT trigger long_intronic_acceptors!
        //   - Also craft E1's last 6 bp to differ by ONLY 1 bp from intron[1195..1200], so 2 acceptor clips
        //     at E2 (6bp E1 + 14bp ME, qlen=20 -> max_mm=1) ALREADY match 1-step (1236->2301)!
        //     Bug #1 regression: P1 MUST NOT double-count those 2 clips (reported reads MUST stay 2, NOT 4)!
        set_don(&mut seq, 300);
        set_acc(&mut seq, 2301);
        set_acc(&mut seq, 1201);
        set_don(&mut seq, 1236);
        seq[2300] = b'G'; // E2 starts with 'G' (matches GT donor base 0!)
        // Make E1[294..300] differ by exactly 1 bp from intron[1194..1200] (which ends in AG)
        let intr_pre6 = seq[1194..1200].to_vec();
        seq[294..300].copy_from_slice(&intr_pre6);
        seq[294] = if intr_pre6[0] == b'A' { b'C' } else { b'A' };

        // Gene 2 (-): G_NEG_P1B — minus-strand gene (genomic E2_down=5101..5300, E1_up=7301..7500),
        //   15 bp microexon at genomic 6201..6215!
        //   On `-` strand, transcript runs right->left: upstream donor is genomic 7301 (intron end 7300),
        //   downstream acceptor is genomic 5300 (intron start 5301);
        //   genomic revcomp of GT..AG means genomic CT at 6199..6200 (after ME on -) and AC at 6216..6217 (before ME on -),
        //   genomic CT at 7299..7300 (after E1_up on -) and AC at 5301..5302 (before E2_down on -).
        seq[7298..7300].copy_from_slice(b"AC"); // revcomp("GT") = AC at genomic 7299..7300 (5'SS of E1_up on `-`)
        seq[6215..6217].copy_from_slice(b"CT"); // revcomp("AG") = CT at genomic 6216..6217 (3'SS of ME on `-`)
        seq[6198..6200].copy_from_slice(b"AC"); // revcomp("GT") = AC at genomic 6199..6200 (5'SS of ME on `-`)
        seq[5300..5302].copy_from_slice(b"CT"); // revcomp("AG") = CT at genomic 5301..5302 (3'SS of E2_down on `-`)

        let fa = dir.path().join("m2_aud.fa");
        let gtf = dir.path().join("m2_aud.gtf");
        let lidx = dir.path().join("m2_aud.lidx");
        std::fs::write(&fa, format!(">chr1\n{}\n", std::str::from_utf8(&seq).unwrap())).unwrap();
        std::fs::write(
            &gtf,
            "chr1\tT\texon\t101\t300\t.\t+\t.\tgene_id \"G_ME36\"; transcript_id \"T1\";\n\
             chr1\tT\texon\t2301\t2500\t.\t+\t.\tgene_id \"G_ME36\"; transcript_id \"T1\";\n\
             chr1\tT\texon\t5101\t5300\t.\t-\t.\tgene_id \"G_NEG\"; transcript_id \"T2\";\n\
             chr1\tT\texon\t7301\t7500\t.\t-\t.\tgene_id \"G_NEG\"; transcript_id \"T2\";\n",
        )
        .unwrap();
        let bcfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa, &gtf, &lidx, &bcfg).unwrap();
        let idx = MmapIndex::open(&lidx).unwrap();

        let s = std::str::from_utf8(&seq).unwrap();
        let mut fq1 = String::new();
        let mut fq2 = String::new();
        let push_to = |buf: &mut String, name: &str, rseq: &str| {
            buf.push_str(&format!("@{name}\n{rseq}\n+\n{}\n", "I".repeat(rseq.len())));
        };

        // G_ME36 (+):
        //   - 6 donor clips of length 37 (36bp ME + 1bp 'G' of E2) -> 1-step left flank (6 reads >= 5)
        //     AND tests Bug #2 (must NOT mark long_intronic_acceptors!)
        //   - 2 acceptor clips at E2 with 6bp E1 + 36bp ME (qlen=42 -> matches 1-step via 1mm in intron_pre6!)
        //     -> Bug #1 regression: P1 completes (1237..2300) with EXACTLY 2 reads (NEVER 4!)
        for i in 0..3 {
            let r37 = format!("{}{}{}", &s[237..300], &s[1200..1236], &s[2300..2301]);
            push_to(&mut fq1, &format!("s1_d37_{i}"), &r37);
            push_to(&mut fq2, &format!("s2_d37_{i}"), &r37);
        }
        let r_acc_42 = format!("{}{}{}", &s[294..300], &s[1200..1236], &s[2300..2358]);
        push_to(&mut fq1, "s1_a42_0", &r_acc_42);
        push_to(&mut fq2, "s2_a42_0", &r_acc_42);

        // G_NEG (-): test P1 (b) (right-flank passing on `-` strand -> completes left-flank!)
        //   Transcript 5'->3' = revcomp(E1_up=7301..7500) + revcomp(ME=6201..6215) + revcomp(E2_down=5101..5300)
        let neg_e1 = String::from_utf8(revcomp(&seq[7300..7500])).unwrap();
        let neg_me = String::from_utf8(revcomp(&seq[6200..6215])).unwrap();
        let neg_e2 = String::from_utf8(revcomp(&seq[5100..5300])).unwrap();
        //   6 acceptor clips at E2_down (14 bp inside ME + 66 bp E2_down -> 1-step right flank passes >= 5!)
        for i in 0..3 {
            let r_r1s = format!("{}{}", &neg_me[1..15], &neg_e2[..66]);
            push_to(&mut fq1, &format!("s1_neg_r_{i}"), &r_r1s);
            push_to(&mut fq2, &format!("s2_neg_r_{i}"), &r_r1s);
        }
        //   2 acceptor clips at E2_down spanning 7 bp of E1_up + 15 bp ME + 66 bp E2_down -> P1 (b) completes left flank!
        let r_neg_p1b = format!("{}{}{}", &neg_e1[193..200], neg_me, &neg_e2[..66]);
        push_to(&mut fq1, "s1_neg_p1b_0", &r_neg_p1b);
        push_to(&mut fq2, "s2_neg_p1b_0", &r_neg_p1b);

        // Add 200 annotated E1->E2 reads to Sample 1 ONLY on G_ME36 so Sample 1 fails min_frac=0.05 (1/201=0.005)
        // while Sample 2 passes (1/1=1.0) -> testing multi-sample min_samples=2 + min_frac=0.05 rejection!
        let r_anno = format!("{}{}", &s[250..300], &s[2300..2350]);
        for i in 0..200 {
            push_to(&mut fq1, &format!("s1_anno_{i}"), &r_anno);
        }

        let p1 = dir.path().join("s1.fq");
        let p2 = dir.path().join("s2.fq");
        std::fs::write(&p1, fq1).unwrap();
        std::fs::write(&p2, fq2).unwrap();
        let samples = vec![
            DiscoverSample { r1: p1, r2: None },
            DiscoverSample { r1: p2, r2: None },
        ];

        // 1. With min_frac = 0.0, min_samples = 2, min_reads = 5:
        //    - G_ME36 right flank (1237..2300) rescued by P1 with EXACTLY 2 reads (not 4!)
        //    - G_NEG left flank (6216..7300) rescued by P1 (b) on `-` strand!
        let cfg = DiscoverConfig {
            min_reads: 5,
            min_samples: 2,
            min_frac: 0.0,
            flank_pad: 0,
            ..Default::default()
        };
        let (jncs, _, _) = discover_novel_features(&idx, &fa, &samples, &cfg).unwrap();
        let me36_right = jncs
            .iter()
            .find(|j| j.intron_start == 1237 && j.intron_end == 2300)
            .unwrap_or_else(|| panic!("G_ME36 P1 right flank missing (Bug #2 regression?): {jncs:?}"));
        assert_eq!(
            me36_right.reads, 2,
            "Bug #1 regression: P1 double-counted 1-step-matched acceptor clips (expected 2, got {})",
            me36_right.reads
        );
        assert!(
            jncs.iter().any(|j| j.intron_start == 5301 && j.intron_end == 6200 && !j.is_pos_strand),
            "G_NEG right flank missing: {jncs:?}"
        );
        assert!(
            jncs.iter().any(|j| j.intron_start == 6216 && j.intron_end == 7300 && !j.is_pos_strand),
            "G_NEG P1 (b) left flank missing on minus strand: {jncs:?}"
        );

        // 2. With min_frac = 0.05, min_samples = 2: Sample 1 fails min_frac on G_ME36 (1/201 < 0.05)
        //    while Sample 2 passes -> G_ME36 right flank MUST be rejected (only 1/2 samples pass)!
        let cfg_mf = DiscoverConfig {
            min_reads: 5,
            min_samples: 2,
            min_frac: 0.05,
            flank_pad: 0,
            ..Default::default()
        };
        let (jncs_mf, _, _) = discover_novel_features(&idx, &fa, &samples, &cfg_mf).unwrap();
        assert!(
            !jncs_mf.iter().any(|j| j.intron_start == 1237 && j.intron_end == 2300),
            "partial-sample min_frac=0.05 + min_samples=2 must reject G_ME36 right flank: {jncs_mf:?}"
        );
    }

    #[test]
    fn test_discover_compact_clip_key_and_support_sizes() {
        assert_eq!(std::mem::size_of::<ClipKey>(), 20);
        assert_eq!(std::mem::size_of::<FlatClipKey>(), 24);
        assert_eq!(std::mem::size_of::<ClipSupport>(), 8);

        let mut side = SupportSideTable::new();
        let mut sup = ClipSupport::default();
        sup.add_sample(0, 3, true, &mut side);
        sup.add_sample(0, 2, true, &mut side);
        assert_eq!(sup.total(), 5);
        assert!(side.is_empty(), "single-sample clip must not allocate side-table");
        assert_eq!(sup.samples(&side).as_slice(), &[(0, 5)]);

        sup.add_sample(2, 4, true, &mut side);
        sup.add_sample(2, 1, true, &mut side);
        assert_eq!(sup.total(), 10);
        assert_eq!(side.len(), 1);
        assert_eq!(sup.samples(&side).as_slice(), &[(0, 5), (2, 5)]);
    }

    #[test]
    fn test_microexon_16_30bp_p1_combined_1step_2step_override_and_fp_rejection() {
        use crate::index::{build_index_from_files, DecoyMode, IndexBuildConfig};
        let dir = tempfile::tempdir().unwrap();

        let mut rng: u64 = 0x517C_C1B7_2722_0A95;
        let bases = *b"ACGT";
        let mut seq = vec![0u8; 12_000];
        for b in &mut seq {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            *b = bases[((rng >> 33) & 3) as usize];
        }

        // Gene 1 (G_ME24_P1): E1 101..300, E2 2301..2500, novel 24-bp microexon at 1201..1224 (+).
        // Test P1 combining 2 existing 1-step right-flank reads + 1 spanning read (with 4 left-flank reads).
        seq[300..302].copy_from_slice(b"GT");
        seq[1198..1200].copy_from_slice(b"AG");
        seq[1224..1226].copy_from_slice(b"GT");
        seq[2298..2300].copy_from_slice(b"AG");

        // Gene 2 (G_ME28_COMPETE): E1 4101..4300, E2 6301..6500, novel 28-bp microexon at 5201..5228 (+).
        // Make the downstream intron `5229..5236` match 6/8 bases of E2 `6301..6308` (starting with GT!)
        // so a 28-bp ME + 8-bp E2 clip (qlen=36, max_mm=2) gets a 2-mm 1-step intronic match;
        // add 1 sequencing error inside the 28-bp ME so 2-step has 1 mm < 2 mm (or 3 mm for 1-step)
        // and MUST beat 1-step!
        seq[4300..4302].copy_from_slice(b"GT");
        seq[5198..5200].copy_from_slice(b"AG");
        seq[5228..5230].copy_from_slice(b"GT");
        seq[6298..6300].copy_from_slice(b"AG");
        // Force E2[0..8] to share 6/8 bases with intron[5228..5236] (2 mismatches in suffix)
        let mut e2_head = [0u8; 8];
        e2_head.copy_from_slice(&seq[5228..5236]);
        e2_head[6] = if e2_head[6] == b'A' { b'T' } else { b'A' };
        e2_head[7] = if e2_head[7] == b'C' { b'G' } else { b'C' };
        seq[6300..6308].copy_from_slice(&e2_head);

        // Gene 3 (G_ME24_GCAG): E1 8101..8300, E2 10301..10500, novel 24-bp microexon at 9201..9224 (+)
        // with canonical GC-AG donor at 9225..9226.
        seq[8300..8302].copy_from_slice(b"GT");
        seq[9198..9200].copy_from_slice(b"AG");
        seq[9224..9226].copy_from_slice(b"GC");
        seq[10298..10300].copy_from_slice(b"AG");

        let fa = dir.path().join("me16_30.fa");
        let gtf = dir.path().join("me16_30.gtf");
        let lidx = dir.path().join("me16_30.lidx");
        std::fs::write(&fa, format!(">chr1\n{}\n", std::str::from_utf8(&seq).unwrap())).unwrap();
        std::fs::write(
            &gtf,
            "chr1\tT\texon\t101\t300\t.\t+\t.\tgene_id \"G_ME24_P1\"; transcript_id \"T1\";\n\
             chr1\tT\texon\t2301\t2500\t.\t+\t.\tgene_id \"G_ME24_P1\"; transcript_id \"T1\";\n\
             chr1\tT\texon\t4101\t4300\t.\t+\t.\tgene_id \"G_ME28_COMPETE\"; transcript_id \"T2\";\n\
             chr1\tT\texon\t6301\t6500\t.\t+\t.\tgene_id \"G_ME28_COMPETE\"; transcript_id \"T2\";\n\
             chr1\tT\texon\t8101\t8300\t.\t+\t.\tgene_id \"G_ME24_GCAG\"; transcript_id \"T3\";\n\
             chr1\tT\texon\t10301\t10500\t.\t+\t.\tgene_id \"G_ME24_GCAG\"; transcript_id \"T3\";\n",
        )
        .unwrap();
        let bcfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa, &gtf, &lidx, &bcfg).unwrap();
        let idx = MmapIndex::open(&lidx).unwrap();

        let s = std::str::from_utf8(&seq).unwrap();
        let mut fq = String::new();
        let mut push = |name: &str, rseq: &str| {
            fq.push_str(&format!("@{name}\n{rseq}\n+\n{}\n", "I".repeat(rseq.len())));
        };

        // Case 1 (G_ME24_P1): 4 left 1-step reads (ending inside 24bp ME) + 2 right 1-step reads
        // (starting inside 24bp ME -> below min_reads=3!) + 1 spanning read (with 1 sequencing error
        // in the 24bp ME + 8bp E2 suffix = 32bp >= 28bp) -> P1 combines 2 + 1 = 3 reads!
        for i in 0..4 {
            let r_l = format!("{}{}", &s[240..300], &s[1200..1220]);
            push(&format!("p1_l_{i}"), &r_l);
        }
        for i in 0..2 {
            let r_r = format!("{}{}", &s[1204..1224], &s[2300..2360]);
            push(&format!("p1_r_{i}"), &r_r);
        }
        let mut me24_err = seq[1200..1224].to_vec();
        me24_err[12] = if me24_err[12] == b'A' { b'C' } else { b'A' };
        let r_span = format!(
            "{}{}{}",
            &s[240..300],
            std::str::from_utf8(&me24_err).unwrap(),
            &s[2300..2308]
        );
        push("p1_span_0", &r_span);

        // Case 2 (G_ME28_COMPETE): 3 donor clips spanning 28bp ME (with 1 error) + 8bp E2 suffix.
        // 1-step intronic match has 2–3 mm (1 in ME + 2 in suffix) while 2-step has 1 mm -> 2-step wins!
        let mut me28_err = seq[5200..5228].to_vec();
        me28_err[14] = if me28_err[14] == b'A' { b'G' } else { b'A' };
        for i in 0..3 {
            let r28 = format!(
                "{}{}{}",
                &s[4240..4300],
                std::str::from_utf8(&me28_err).unwrap(),
                &s[6300..6308]
            );
            push(&format!("me28_{i}"), &r28);
        }

        // Case 3 (G_ME24_GCAG): 4 left 1-step reads + 2 spanning reads (24bp ME + 12bp E2) on GC-AG donor.
        for i in 0..4 {
            let r_gc_l = format!("{}{}", &s[8240..8300], &s[9200..9220]);
            push(&format!("gc_l_{i}"), &r_gc_l);
        }
        for i in 0..2 {
            let r_gc_s = format!("{}{}{}", &s[8240..8300], &s[9200..9224], &s[10300..10312]);
            push(&format!("gc_s_{i}"), &r_gc_s);
        }

        // Case 4 (Negative control): 5 spurious random non-canonical intronic clips anchored on G_ME24_P1
        let fake_clip = "ACGTACGTACGTACGTACGTACGTACGTACGT";
        for i in 0..5 {
            push(&format!("fp_{i}"), &format!("{}{}", &s[240..300], fake_clip));
        }

        let fq_path = dir.path().join("reads.fq");
        std::fs::write(&fq_path, fq).unwrap();
        let samples = vec![DiscoverSample { r1: fq_path, r2: None }];
        let cfg = DiscoverConfig {
            min_reads: 3,
            min_samples: 1,
            min_frac: 0.0,
            flank_pad: 0,
            ..Default::default()
        };
        let (jncs, _, _) = discover_novel_features(&idx, &fa, &samples, &cfg).unwrap();

        // Case 1: both flanks of 24-bp ME recovered via P1 combined (existing 1-step + spanning)
        assert!(
            jncs.iter().any(|j| j.intron_start == 301 && j.intron_end == 1200),
            "G_ME24_P1 left flank missing: {jncs:?}"
        );
        assert!(
            jncs.iter().any(|j| j.intron_start == 1225 && j.intron_end == 2300 && j.reads == 3),
            "G_ME24_P1 right flank missing or wrong count (expected 2+1=3): {jncs:?}"
        );
        // Case 2: both flanks of 28-bp ME (with 1 error + 8bp suffix) recovered cleanly
        assert!(
            jncs.iter().any(|j| j.intron_start == 4301 && j.intron_end == 5200),
            "G_ME28_COMPETE left flank missing: {jncs:?}"
        );
        assert!(
            jncs.iter().any(|j| j.intron_start == 5229 && j.intron_end == 6300),
            "G_ME28_COMPETE right flank missing: {jncs:?}"
        );
        // Case 3: GC-AG 24-bp ME recovered via P1
        assert!(
            jncs.iter().any(|j| j.intron_start == 9225 && j.intron_end == 10300 && j.motif == "GC-AG"),
            "G_ME24_GCAG GC-AG right flank missing: {jncs:?}"
        );
        // Case 4: exactly 6 true junctions, 0 false positives from random non-canonical clips
        assert_eq!(
            jncs.len(),
            6,
            "expected exactly 6 true junctions (0 FPs), got {}: {jncs:?}",
            jncs.len()
        );
    }
}
