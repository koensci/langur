//! PAS-anchored Alternative Polyadenylation (`--apa`, `--pas`, `<out>.apa.gz`):
//! - Identifies each gene's contiguous terminal 3'-UTR exon block directly from `.lidx`
//!   (maintaining 100% `.lidx` binary backward compatibility with `v1.1`–`v1.4`).
//! - Ingests curated PolyASite 2.0 / PolyA_DB / BED cleavage sites (`--pas <file.bed[.gz]>`)
//!   or extracts annotated terminal 3'-UTR transcript ends from `.lidx` (`--apa`).
//! - Masks genomic internal A-rich priming tracts (`>= 6` consecutive `A`s or `>= 12/18` `A`s
//!   in downstream `[+1, +20]` `CsgSeq`) and collapses `< min_sep_bp` (default `100 bp`) slivers.
//! - Quantifies decoupled terminal-3'-UTR PolyA Usage (`PAU_1..PAU_K`), weighted distal usage
//!   index (`Psi_Distal` / WUI in `[0, 1]`), and deterministic Dirichlet-bootstrap `Inf_Var`
//!   via convex segment EM for downstream `BB-QLF` differential APA (`langur delta --apa`).

use crate::align::{PairedAlignment, ReadAlignment};
use crate::error::{LangurError, Result};
use crate::graph::{EdgeType, GC_BINS, GC_WINDOW_LEN};
use crate::index::{MmapIndex, NodeRecord};
use crate::quant::bias::{BiasModel, HEXAMER_K, HEXAMER_SPACE};
use crate::quant::fld::{FragLenDist, FLD_MAX_LEN};
use crate::seq::ASCII_TO_2BIT;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use smallvec::SmallVec;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

/// Configuration for PAS-anchored APA quantification inside `langur quant`.
#[derive(Clone, Debug)]
pub struct ApaConfig {
    /// Enable APA quantification and emit `<out>.apa.gz` (default `false`).
    pub enabled: bool,
    /// Optional external curated PAS BED file (PolyASite 2.0 BED6+, PolyA_DB, BED3–12; plain or `.gz`).
    pub pas_bed: Option<PathBuf>,
    /// Minimum spacing (bp) between clustered PAS cleavage sites (default `100`).
    pub min_sep_bp: u32,
    /// Minimum BED column-5 score required to retain an external `--pas` site (default `0.0` = keep all).
    pub min_pas_score: f64,
    /// Mask candidate proximal PAS sites followed by genomic A-rich internal priming tracts (default `true`).
    pub priming_mask: bool,
    /// Tolerance (bp) around terminal 3'-UTR boundaries when matching external `--pas` BED sites (default `50`).
    pub bed_end_pad_bp: u32,
    /// Opt-in gene-selective GTF fallback when `--pas` is supplied (default `false`).
    /// Genes with `>= 1` unmasked passing BED PAS site on a valid exclusive 3'-UTR block stay
    /// purely BED-anchored (preventing noisy internal GENCODE transcript ends from diluting
    /// deep-cohort BED accuracy), while genes with `0` passing exclusive-block BED hits cleanly
    /// fall back to annotated GTF terminal ends (rescuing shallow cohorts and FLD calibration genes).
    pub merge_gtf_pas: bool,
    /// Deterministic RNG seed for Dirichlet-bootstrap `Inf_Var` estimation (default `42`).
    pub seed: u64,
}

impl Default for ApaConfig {
    fn default() -> Self {
        Self {
            enabled: false,
            pas_bed: None,
            min_sep_bp: 100,
            min_pas_score: 0.0,
            priming_mask: true,
            bed_end_pad_bp: 50,
            merge_gtf_pas: false,
            seed: 42,
        }
    }
}

/// Number of 25 bp bins covering `d_3' in [0, 1000)` bp upstream of a 3' cleavage site.
pub const APA_END_BINS: usize = 40;
/// Width (bp) of each empirical 3'-end coverage profile bin.
pub const APA_END_BIN_BP: u32 = 25;
/// Maximum distance from the 3' cleavage site modeled by `ApaEndProfile` (beyond this, weight = 1.0).
pub const APA_END_MAX_BP: u32 = (APA_END_BINS as u32) * APA_END_BIN_BP;
/// Minimum terminal-exon length (bp) for a single-PAS gene to calibrate `ApaEndProfile`
/// (ensures every calibration exon spans all `APA_END_BINS` bins equally, eliminating length bias).
const APA_CAL_MIN_UTR_LEN: u32 = 1200;
/// Minimum spliced transcript length (bp) for single-PAS calibration genes so the 5'-edge FLD CDF is saturated.
const APA_CAL_MIN_TX_LEN: u32 = 1500;
/// Minimum total calibration fragments required before applying the learned 3'-end curve.
const APA_END_MIN_CAL_READS: f64 = 2000.0;
/// High-bit tag in `ApaIndex::gene_to_apa` distinguishing single-PAS calibration genes from multi-PAS APA genes.
const SINGLE_PAS_TAG: u32 = 1u32 << 31;

/// Per-shard / per-sample accumulator for the empirical 3'-end coverage curve `w(d_3')`.
#[derive(Clone, Debug)]
pub struct ApaEndProfileAccum {
    pub bins: [f64; APA_END_BINS],
    pub total: f64,
}

impl Default for ApaEndProfileAccum {
    fn default() -> Self {
        Self {
            bins: [0.0f64; APA_END_BINS],
            total: 0.0,
        }
    }
}

impl ApaEndProfileAccum {
    #[inline]
    pub fn observe(&mut self, d3_bp: u32, weight: f64) {
        if d3_bp < APA_END_MAX_BP {
            let b = (d3_bp / APA_END_BIN_BP) as usize;
            self.bins[b] += weight;
            self.total += weight;
        }
    }

    #[inline]
    pub fn merge_from(&mut self, other: &Self) {
        if other.total == 0.0 {
            return;
        }
        for i in 0..APA_END_BINS {
            self.bins[i] += other.bins[i];
        }
        self.total += other.total;
    }

    #[inline]
    pub fn clear(&mut self) {
        self.bins = [0.0f64; APA_END_BINS];
        self.total = 0.0;
    }

    /// Finalize into a smoothed, plateau-normalized relative capture curve `w(d_3')`
    /// (`weights[b]` = capture rate in `[b*25, (b+1)*25)` bp from cleavage relative to the
    /// interior `[400, 1000)` bp plateau). Returns `None` if calibration depth is too low.
    pub fn finalize(&self) -> Option<ApaEndProfile> {
        if !self.total.is_finite() || self.total < APA_END_MIN_CAL_READS {
            return None;
        }
        // Two passes of [0.25, 0.50, 0.25] smoothing with edge reflection
        let mut cur = self.bins;
        let mut nxt = [0.0f64; APA_END_BINS];
        for _ in 0..2 {
            for i in 0..APA_END_BINS {
                let lo = cur[i.saturating_sub(1)];
                let hi = cur[(i + 1).min(APA_END_BINS - 1)];
                nxt[i] = 0.25 * lo + 0.50 * cur[i] + 0.25 * hi;
            }
            cur = nxt;
        }
        // Interior plateau = median of bins 16..40 (400..1000 bp upstream of cleavage site)
        let mut plateau_vals: [f64; 24] = [0.0; 24];
        plateau_vals.copy_from_slice(&cur[16..40]);
        plateau_vals.sort_by(|a, b| a.total_cmp(b));
        let plateau = 0.5 * (plateau_vals[11] + plateau_vals[12]);
        if !plateau.is_finite() || plateau <= 0.0 {
            return None;
        }
        let mut weights = [1.0f64; APA_END_BINS];
        for i in 0..APA_END_BINS {
            weights[i] = (cur[i] / plateau).clamp(0.15, 2.0);
        }
        Some(ApaEndProfile {
            weights,
            cal_reads: self.total,
        })
    }
}

/// Fitted per-sample 3'-end relative capture profile `w(d_3')`.
#[derive(Clone, Debug)]
pub struct ApaEndProfile {
    pub weights: [f64; APA_END_BINS],
    pub cal_reads: f64,
}

/// Compact metadata for a long single-PAS terminal exon used to learn `ApaEndProfile`.
#[derive(Clone, Debug)]
pub struct SinglePasCalGene {
    pub u_start: u16,
    pub u_end: u16,
    pub node_prefix_bp: SmallVec<[u32; 8]>,
    pub utr_len: u32,
}

impl SinglePasCalGene {
    #[inline]
    pub fn node_pos_in_utr(&self, node_id: u16, node_offset: u32) -> Option<u32> {
        if node_id < self.u_start || node_id > self.u_end {
            return None;
        }
        let rel = (node_id - self.u_start) as usize;
        Some(self.node_prefix_bp[rel].saturating_add(node_offset).min(self.utr_len))
    }
}

/// Orientation of FASTQ 5'-hexamers relative to 5'->3' transcript sense for `BiasModel` lookup.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum ApaHexamerStrand {
    /// Reads align strictly sense (FR single-end).
    Sense,
    /// Reads align strictly antisense (RF / dUTP single-end).
    Antisense,
    /// Reads pool sense and antisense orientations (paired-end or unstranded).
    Both,
}

/// Structural class of a gene's unified 3'-end APA locus.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum ApaType {
    /// Tandem 3'-UTR APA (`>= 2` PAS sites on a single contiguous terminal exon).
    Tutr,
    /// Pure Alternative Last Exon switching (`>= 2` exclusive terminal exons, 1 PAS each).
    Ale,
    /// Composite 3'-end locus (`>= 2` exclusive terminal exons, at least one with `>= 2` tandem PASs).
    Composite,
}

impl ApaType {
    #[inline]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Tutr => "TUTR",
            Self::Ale => "ALE",
            Self::Composite => "Composite",
        }
    }
}

/// One exclusive contiguous terminal-exon block within a unified `ApaGene`.
#[derive(Clone, Debug)]
pub struct ApaBlock {
    pub u_start: u16,
    pub u_end: u16,
    /// Cumulative transcript-oriented offset of each node `u_start..=u_end` within this block.
    pub node_prefix_bp: SmallVec<[u32; 8]>,
    pub block_len: u32,
    /// Representative spliced upstream transcript length (bp) preceding `u_start`.
    pub upstream_bp: u32,
    /// Half-open segment index range `[seg_start..seg_end)` inside `ApaGene::pas_offsets`.
    pub seg_start: u8,
    pub seg_end: u8,
    /// Local 1-based PAS cleavage offsets within `(0..=block_len]` for this block.
    pub local_pas_offsets: SmallVec<[u32; 4]>,
}

impl ApaBlock {
    #[inline]
    pub fn node_pos_in_block(&self, node_id: u16, node_offset: u32) -> Option<u32> {
        if node_id < self.u_start || node_id > self.u_end {
            return None;
        }
        let rel = (node_id - self.u_start) as usize;
        Some(
            self.node_prefix_bp[rel]
                .saturating_add(node_offset)
                .min(self.block_len),
        )
    }

    #[inline]
    pub fn local_segment_for_pos(&self, pos: u32) -> u8 {
        for (i, &p) in self.local_pas_offsets.iter().enumerate() {
            if pos < p {
                return i as u8;
            }
        }
        (self.local_pas_offsets.len().saturating_sub(1)) as u8
    }
}

/// One multi-PAS gene's unified 3'-end decomposition (`TUTR`, `ALE`, or `Composite`).
#[derive(Clone, Debug)]
pub struct ApaGene {
    pub gene_id: u32,
    pub apa_type: ApaType,
    /// Ordered 5' -> 3' exclusive terminal-exon blocks (1 for `TUTR`, >= 2 for `ALE`/`Composite`).
    pub blocks: SmallVec<[ApaBlock; 2]>,
    pub utr_len: u32,
    pub utr_genomic_start: u32,
    pub utr_genomic_end: u32,
    /// Strictly increasing 1-based exonic PAS cleavage offsets (`0 < p_1 < ... < p_K = utr_len`;
    /// intron-free concatenated exonic coordinates across `blocks` for `ALE`/`Composite`).
    pub pas_offsets: SmallVec<[u32; 4]>,
    /// Corresponding 1-based genomic cleavage coordinates.
    pub pas_genomic: SmallVec<[u32; 4]>,
}

impl ApaGene {
    /// Map a 0-based exonic offset inside `[0, utr_len)` to its global segment index `0..K`.
    #[inline]
    pub fn segment_for_pos(&self, pos: u32) -> u8 {
        for (i, &p) in self.pas_offsets.iter().enumerate() {
            if pos < p {
                return i as u8;
            }
        }
        (self.pas_offsets.len().saturating_sub(1)) as u8
    }
}

/// Read-only index of multi-PAS terminal 3'-UTRs built once per `quant` / `--batch` invocation.
#[derive(Clone, Debug)]
pub struct ApaIndex {
    pub genes: Vec<ApaGene>,
    /// Single-PAS long terminal exons (`utr_len >= 1200 bp`) used to learn the empirical 3'-end
    /// coverage profile `w(d_3')` in the same alignment pass.
    pub single_pas_cal: Vec<SinglePasCalGene>,
    /// Dense `gene_id -> slot` map:
    /// - `u32::MAX`: neither multi-PAS nor calibration gene
    /// - `slot < SINGLE_PAS_TAG`: `genes[slot]`
    /// - `slot | SINGLE_PAS_TAG`: `single_pas_cal[slot]`
    gene_to_apa: Vec<u32>,
    pub total_raw_pas: usize,
    pub masked_priming_pas: usize,
}

impl ApaIndex {
    #[inline]
    pub fn get(&self, gene_id: u32) -> Option<(u32, &ApaGene)> {
        let slot = *self.gene_to_apa.get(gene_id as usize)?;
        if slot == u32::MAX || (slot & SINGLE_PAS_TAG) != 0 {
            None
        } else {
            Some((slot, &self.genes[slot as usize]))
        }
    }

    #[inline]
    pub fn get_single_pas_cal(&self, gene_id: u32) -> Option<&SinglePasCalGene> {
        let slot = *self.gene_to_apa.get(gene_id as usize)?;
        if slot == u32::MAX || (slot & SINGLE_PAS_TAG) == 0 {
            None
        } else {
            Some(&self.single_pas_cal[(slot & !SINGLE_PAS_TAG) as usize])
        }
    }
}

/// One quantified multi-PAS gene row emitted to `<out>.apa.gz`.
#[derive(Clone, Debug)]
pub struct ApaQuantRow {
    pub gene_id: u32,
    pub apa_type: ApaType,
    pub coord: String,
    pub strand: char,
    pub num_pas: usize,
    pub proximal_pas: u32,
    pub distal_pas: u32,
    pub utr_span_bp: u32,
    pub psi_distal: f64,
    pub pau_proximal: f64,
    pub pau_distal: f64,
    pub total_reads: f64,
    pub seg_reads: Vec<f64>,
    pub inf_var: f64,
    pub pas_coords: Vec<u32>,
    pub pas_paus: Vec<f64>,
}

/// Check whether downstream genomic sequence `[+1, +20]` after a 1-based transcript-oriented PAS
/// offset `pos` contains an internal oligo-dT priming tract (`>= 6` consecutive `'A'`s OR
/// `>= 12` `'A'`s within the first `18` downstream bases).
#[inline]
pub fn is_internal_priming_tract(utr_seq: &[u8], pos_1based: usize) -> bool {
    if pos_1based >= utr_seq.len() {
        return false;
    }
    let tail = &utr_seq[pos_1based..utr_seq.len().min(pos_1based + 20)];
    let mut run = 0usize;
    let mut a_in_18 = 0usize;
    for (i, &b) in tail.iter().enumerate() {
        if b == b'A' || b == b'a' {
            run += 1;
            if run >= 6 {
                return true;
            }
            if i < 18 {
                a_in_18 += 1;
            }
        } else {
            run = 0;
        }
    }
    a_in_18 >= 12
}

/// Normalize chromosome name for tolerant BED matching (accepts both `"chr1"` and `"1"`).
pub(crate) fn strip_chr_prefix(name: &str) -> &str {
    name.strip_prefix("chr")
        .or_else(|| name.strip_prefix("CHR"))
        .unwrap_or(name)
}

#[derive(Clone, Debug)]
pub(crate) struct BedPasSite {
    /// 1-based genomic cleavage coordinate (`end_1` on `+`, `start_0 + 1` on `-`).
    pub(crate) cleavage_1based: u32,
    pub(crate) score: f64,
}

pub(crate) type BedPasMap = FxHashMap<(String, bool), Vec<BedPasSite>>;

pub(crate) fn parse_pas_bed(path: &Path) -> Result<BedPasMap> {
    let mut f = File::open(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut magic = [0u8; 2];
    let mut n = 0usize;
    while n < 2 {
        match f.read(&mut magic[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(source) => {
                return Err(LangurError::IoPath {
                    path: path.to_path_buf(),
                    source,
                });
            }
        }
    }
    let chained = std::io::Cursor::new(magic[..n].to_vec()).chain(f);
    let reader: Box<dyn BufRead> = if n == 2 && magic == [0x1F, 0x8B] {
        Box::new(BufReader::with_capacity(256 * 1024, MultiGzDecoder::new(chained)))
    } else {
        Box::new(BufReader::with_capacity(256 * 1024, chained))
    };

    let mut map: BedPasMap = FxHashMap::default();
    for (line_idx, line_res) in reader.lines().enumerate() {
        let line = line_res?;
        let raw_line = if line_idx == 0 {
            line.strip_prefix('\u{FEFF}').unwrap_or(&line)
        } else {
            &line
        };
        let trimmed = raw_line.trim();
        if trimmed.is_empty()
            || trimmed.starts_with('#')
            || trimmed.starts_with("track ")
            || trimmed.starts_with("browser ")
        {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 3 {
            continue;
        }
        let Ok(start0) = cols[1].parse::<u32>() else {
            continue; // skip header lines gracefully
        };
        let Ok(end1) = cols[2].parse::<u32>() else {
            continue;
        };
        if end1 == 0 || end1 <= start0 {
            continue;
        }
        let score = cols
            .get(4)
            .and_then(|s| s.parse::<f64>().ok())
            .filter(|v| v.is_finite() && *v >= 0.0)
            .unwrap_or(0.0);
        // PolyASite 2.0 BED6+ encodes exact 1-based representative cleavage peak in col 3 (`chrom:pos:strand`).
        // Parse from the right (`rsplit_once`) so chromosome names containing `:` work cleanly.
        let rep_peak = cols.get(3).and_then(|name| {
            let (before_strand, _) = name.rsplit_once(':')?;
            let (_, pos_s) = before_strand.rsplit_once(':')?;
            let pos = pos_s.parse::<u32>().ok()?;
            if pos >= start0.saturating_add(1) && pos <= end1 {
                Some(pos)
            } else {
                None
            }
        });
        let cluster_mid = start0.saturating_add((end1 - start0).div_ceil(2));
        let cleavage_pos = |is_pos: bool| -> u32 {
            if let Some(p) = rep_peak {
                p
            } else if end1 - start0 > 1 {
                cluster_mid
            } else if is_pos {
                end1
            } else {
                start0.saturating_add(1)
            }
        };
        let chrom_key = strip_chr_prefix(cols[0]).to_owned();
        let strand_opt = cols.get(5).copied();
        match strand_opt {
            Some("+") => {
                map.entry((chrom_key, true)).or_default().push(BedPasSite {
                    cleavage_1based: cleavage_pos(true),
                    score,
                });
            }
            Some("-") => {
                map.entry((chrom_key, false)).or_default().push(BedPasSite {
                    cleavage_1based: cleavage_pos(false),
                    score,
                });
            }
            _ => {
                // Unstranded BED3–5: register on both strands
                map.entry((chrom_key.clone(), true))
                    .or_default()
                    .push(BedPasSite {
                        cleavage_1based: cleavage_pos(true),
                        score,
                    });
                map.entry((chrom_key, false)).or_default().push(BedPasSite {
                    cleavage_1based: cleavage_pos(false),
                    score,
                });
            }
        }
    }
    for v in map.values_mut() {
        v.sort_unstable_by_key(|s| s.cleavage_1based);
    }
    Ok(map)
}

/// Maximum PAS sites retained per gene (preserving distal `utr_len` plus highest-scoring peaks).
const MAX_PAS_PER_GENE: usize = 64;

/// Two-tier score-descending non-maximum suppression (NMS) of `(pos_1based, score, is_bed)` PAS candidates:
/// - Always pins `utr_len` first if present in `cands`.
/// - Deduplicates identical coordinates while keeping BED tier (`is_bed == true`) strictly isolated
///   from GTF transcript multiplicity (`is_bed == false`), summing scores only within the winning tier.
/// - Iterates remaining candidates by `(is_bed DESC, score DESC, pos DESC)` so empirical BED cleavage
///   sites strictly take coordinate priority over nearby GTF ends within `min_sep_bp` regardless of
///   GTF transcript count or BED score scale, while remaining 100% bit-identical to single-tier NMS
///   when all candidates share the same `is_bed` value.
/// - Guarantees strictly `out[i] - out[i - 1] >= min_sep_bp` for all adjacent surviving sites
///   and retains at most `MAX_PAS_PER_GENE` highest-scoring sites (never drops long 3'-UTRs).
fn cluster_pas_sites_tiered(
    mut cands: Vec<(u32, f64, bool)>,
    utr_len: u32,
    min_sep_bp: u32,
) -> SmallVec<[u32; 4]> {
    if cands.is_empty() {
        return SmallVec::new();
    }
    let min_sep_bp = min_sep_bp.max(1);
    cands.sort_by(|a, b| {
        a.0.cmp(&b.0)
            .then_with(|| b.2.cmp(&a.2))
            .then_with(|| b.1.total_cmp(&a.1))
    });
    // Merge identical coordinates within the winning tier (BED strictly beats GTF at identical pos)
    let mut dedup: Vec<(u32, f64, bool)> = Vec::with_capacity(cands.len());
    for (p, s, is_bed) in cands {
        if let Some(last) = dedup.last_mut() {
            if last.0 == p {
                if last.2 == is_bed {
                    last.1 += s;
                }
                continue;
            }
        }
        dedup.push((p, s, is_bed));
    }

    let mut out: SmallVec<[u32; 4]> = SmallVec::new();
    let has_utr_end = dedup.iter().any(|&(p, _, _)| p == utr_len);
    if has_utr_end {
        out.push(utr_len);
    }
    // Sort remaining candidates by BED priority, then descending score, then descending position
    dedup.sort_by(|a, b| {
        b.2.cmp(&a.2)
            .then_with(|| b.1.total_cmp(&a.1))
            .then_with(|| b.0.cmp(&a.0))
    });
    for (p, _, _) in dedup {
        if out.len() >= MAX_PAS_PER_GENE {
            break;
        }
        if out.iter().all(|&q| p.abs_diff(q) >= min_sep_bp) {
            out.push(p);
        }
    }
    out.sort_unstable();
    out
}

#[cfg(test)]
fn cluster_pas_sites(cands: Vec<(u32, f64)>, utr_len: u32, min_sep_bp: u32) -> SmallVec<[u32; 4]> {
    cluster_pas_sites_tiered(
        cands.into_iter().map(|(p, s)| (p, s, true)).collect(),
        utr_len,
        min_sep_bp,
    )
}

#[inline]
fn is_contiguous_nodes(prev: &NodeRecord, cur: &NodeRecord, is_pos: bool) -> bool {
    if is_pos {
        prev.genomic_coord.saturating_add(prev.len) == cur.genomic_coord
    } else {
        cur.genomic_coord.saturating_add(cur.len) == prev.genomic_coord
    }
}

/// Return `true` if a backward walk from `u_start` to `u_start - 1` must stop to stay strictly
/// inside the current terminal exon:
/// - Always stops at node 0, genomic intron gaps, and hard inter-exon boundaries (`LR | SR | LS`).
/// - For interior A3SS acceptors (`RR`), scans backward across contiguous nodes and stops ONLY
///   if an internal retained-intron donor (`LL`) is encountered before the exon's 5' boundary
///   (node 0, any hard boundary `LR | SR | LS`, or a genomic gap); purely exonic interior `RR`
///   acceptors are traversed cleanly even on 0-bp abutting exons.
#[inline]
fn stops_terminal_exon_walk(nodes: &[NodeRecord], u_start: usize, is_pos: bool) -> bool {
    if u_start == 0 {
        return true;
    }
    if !is_contiguous_nodes(&nodes[u_start - 1], &nodes[u_start], is_pos) {
        return true;
    }
    match nodes[u_start].left_edge() {
        e if e.is_hard_edge() => true,
        EdgeType::RR => {
            let mut k = u_start - 1;
            loop {
                if k == 0
                    || nodes[k].left_edge().is_hard_edge()
                    || nodes[k].left_edge() == EdgeType::RR
                    || !is_contiguous_nodes(&nodes[k - 1], &nodes[k], is_pos)
                {
                    return false;
                }
                if nodes[k].left_edge() == EdgeType::LL {
                    return true;
                }
                k -= 1;
            }
        }
        _ => false,
    }
}

/// Discover all disjoint contiguous terminal-exon node blocks `[u_start..=u_end]` for `gid`
/// directly from annotated transcripts in `.lidx` (returning `(u_start, u_end, tx_count)`).
///
/// Walking backward from every transcript's terminal node via [`stops_terminal_exon_walk`]:
/// - Recovers canonical multi-PAS 3'-UTRs hidden behind minor downstream `AL` / readthrough exons,
/// - Traverses purely exonic interior A3SS (`RR`) / `--sj` acceptors without splitting the 3'-UTR,
/// - Never fuses `penultimate CDS exon + retained intron + terminal 3'-UTR`, and
/// - Never bridges across genuine intron gaps.
fn discover_terminal_exon_blocks(
    idx: &MmapIndex,
    gid: u32,
    is_pos: bool,
) -> SmallVec<[(usize, usize, u32); 4]> {
    let nodes = idx.gene_nodes(gid);
    if nodes.is_empty() {
        return SmallVec::new();
    }
    let tx_nodes_all = idx.tx_nodes();
    let mut raw: SmallVec<[(usize, usize); 8]> = SmallVec::new();
    for tx in idx.gene_transcripts(gid) {
        let ts = tx.tx_node_offset as usize;
        let tn = tx.num_nodes as usize;
        if tn == 0 || ts + tn > tx_nodes_all.len() {
            continue;
        }
        let tnodes = &tx_nodes_all[ts..ts + tn];
        let u_end = tnodes[tn - 1] as usize;
        if u_end >= nodes.len() {
            continue;
        }
        let mut u_start = u_end;
        while !stops_terminal_exon_walk(nodes, u_start, is_pos) {
            u_start -= 1;
        }
        raw.push((u_start, u_end));
    }

    if raw.is_empty() {
        // Defensive fallback for indexes without transcript paths: walk backward from 3'-most node.
        let u_end = nodes.len() - 1;
        let mut u_start = u_end;
        while !stops_terminal_exon_walk(nodes, u_start, is_pos) {
            u_start -= 1;
        }
        let mut out = SmallVec::new();
        out.push((u_start, u_end, 1));
        return out;
    }

    raw.sort_unstable();
    let mut blocks: SmallVec<[(usize, usize, u32); 4]> = SmallVec::new();
    for (s, e) in raw {
        if let Some(last) = blocks.last_mut() {
            if s <= last.1 {
                if e > last.1 {
                    last.1 = e;
                }
                last.2 = last.2.saturating_add(1);
                continue;
            }
        }
        blocks.push((s, e, 1));
    }
    blocks
}

/// Build the read-only `ApaIndex` from `.lidx` and optional curated `--pas` BED file.
pub fn build_apa_index(idx: &MmapIndex, cfg: &ApaConfig) -> Result<ApaIndex> {
    let bed_map = if let Some(ref p) = cfg.pas_bed {
        Some(parse_pas_bed(p)?)
    } else {
        None
    };

    let num_genes = idx.genes().len();
    let mut gene_to_apa = vec![u32::MAX; num_genes];
    let mut genes = Vec::new();
    let mut single_pas_cal = Vec::new();
    let mut total_raw_pas = 0usize;
    let mut masked_priming_pas = 0usize;
    let min_sep = cfg.min_sep_bp.max(1);
    let min_pas_score = cfg.min_pas_score.max(0.0);

    for (gid, apa_slot) in gene_to_apa.iter_mut().enumerate() {
        let gene = &idx.genes()[gid];
        let nodes = idx.gene_nodes(gid as u32);
        if nodes.is_empty() {
            continue;
        }
        let is_pos = gene.is_pos_strand();
        let blocks = discover_terminal_exon_blocks(idx, gid as u32, is_pos);
        if blocks.is_empty() {
            continue;
        }

        // Identify nodes that belong to any internal (non-terminal) exon of an annotated transcript
        // so upstream alternative last exon (ALE) candidates never include constitutive internal CDS
        // exons where a partial/truncated transcript happens to end.
        let mut continues_downstream = vec![false; nodes.len()];
        let tx_nodes_all = idx.tx_nodes();
        for tx in idx.gene_transcripts(gid as u32) {
            let ts = tx.tx_node_offset as usize;
            let tn = tx.num_nodes as usize;
            if tn <= 1 || ts + tn > tx_nodes_all.len() {
                continue;
            }
            let tnodes = &tx_nodes_all[ts..ts + tn];
            let last_nid = tnodes[tn - 1] as usize;
            if last_nid >= nodes.len() {
                continue;
            }
            let mut term_start = last_nid;
            while !stops_terminal_exon_walk(nodes, term_start, is_pos) {
                term_start -= 1;
            }
            for &nid_u16 in tnodes {
                let nid = nid_u16 as usize;
                if nid < term_start && nid < nodes.len() {
                    continues_downstream[nid] = true;
                }
            }
        }

        // Collect all valid exclusive terminal-exon blocks (ordered 5' -> 3') and their PAS sites.
        struct BlockCandidate {
            u_start: usize,
            u_end: usize,
            node_prefix_bp: SmallVec<[u32; 8]>,
            block_len: u32,
            upstream_bp: u32,
            g_start: u32,
            g_end: u32,
            local_pas: SmallVec<[u32; 4]>,
            pas_genomic: SmallVec<[u32; 4]>,
            raw_pas: usize,
            masked_pas: usize,
            is_single_cal_eligible: bool,
            is_donor_readthrough: bool,
        }
        let mut valid_blocks: SmallVec<[BlockCandidate; 4]> = SmallVec::new();
        let n_blocks = blocks.len();
        // D1: Trim leading nodes shared with downstream-continuing transcripts (upstream IPA/donor-readthrough
        // tails) and tag them with `is_donor_readthrough`. Pure exclusive blocks are always kept; trimmed
        // donor-readthrough tails are retained only when >= 250 bp AND no exclusive multi-PAS TUTR block
        // already exists in the same gene (preventing 3-5% pre-mRNA splice-donor bleed from hijacking
        // canonical TUTRs while preserving genuine intronic-polyadenylation ALE loci).
        let exclusive_blocks: SmallVec<[(usize, usize, bool); 4]> = blocks
            .into_iter()
            .enumerate()
            .filter_map(|(b_idx, (raw_u_start, u_end, _))| {
                let mut u_start = raw_u_start;
                if b_idx + 1 < n_blocks {
                    while u_start <= u_end && continues_downstream[u_start] {
                        u_start += 1;
                    }
                    if u_start > u_end || (u_start..=u_end).any(|nid| continues_downstream[nid]) {
                        return None;
                    }
                }
                let is_donor_readthrough = u_start > raw_u_start;
                Some((u_start, u_end, is_donor_readthrough))
            })
            .collect();

        let bed_sites = bed_map.as_ref().and_then(|bmap| {
            let chrom = strip_chr_prefix(idx.get_str(idx.chroms()[gene.chrom_id as usize].name));
            bmap.get(&(chrom.to_owned(), is_pos)).map(Vec::as_slice)
        });

        // D2 + M5: Gene-level adaptive relative BED score pruning for heterogeneous-score atlases
        // (computed over unmasked BED sites so a high-scoring A-rich internal-priming artifact
        // cannot inflate `gene_max_score` and prune genuine lower-scoring sites).
        // Never drops sites on unweighted/uniform BEDs (min == max -> adaptive_min == 0.0) and
        // preserves low-expression genes while pruning < min(0.5% of gene max, 0.05) noise splits.
        // Also tracks `gene_has_unmasked_bed` so `merge_gtf_pas` stays strictly gene-selective:
        // BED-covered genes remain purely BED-anchored (zero noisy GTF internal ends injected),
        // while 0-BED genes fall back cleanly to GTF terminal ends.
        let (eff_min_score, gene_has_unmasked_bed) = if let Some(sites) = bed_sites {
            let mut excl_min = f64::INFINITY;
            let mut excl_max = f64::NEG_INFINITY;
            let mut all_min = f64::INFINITY;
            let mut all_max = f64::NEG_INFINITY;
            let mut has_valid_excl_block = false;
            let gene_seq = if cfg.priming_mask {
                Some(idx.gene_seq(gid as u32))
            } else {
                None
            };
            for &(u_start, u_end, is_dr) in &exclusive_blocks {
                let block_len: u32 = nodes[u_start..=u_end]
                    .iter()
                    .fold(0u32, |acc, n| acc.saturating_add(n.len));
                if block_len < min_sep
                    || (is_dr && block_len < 250)
                    || nodes[u_start].len == 0
                    || nodes[u_end].len == 0
                {
                    continue;
                }
                if !is_dr {
                    has_valid_excl_block = true;
                }
                let (gs, ge) = if is_pos {
                    (
                        nodes[u_start].genomic_coord,
                        nodes[u_end]
                            .genomic_coord
                            .saturating_add(nodes[u_end].len)
                            .saturating_sub(1),
                    )
                } else {
                    (
                        nodes[u_end].genomic_coord,
                        nodes[u_start]
                            .genomic_coord
                            .saturating_add(nodes[u_start].len)
                            .saturating_sub(1),
                    )
                };
                let lo_g = gs.saturating_sub(cfg.bed_end_pad_bp);
                let hi_g = ge.saturating_add(cfg.bed_end_pad_bp);
                let lo_idx = sites.partition_point(|s| s.cleavage_1based < lo_g);
                if lo_idx >= sites.len() || sites[lo_idx].cleavage_1based > hi_g {
                    continue;
                }
                let utr_seq_opt = gene_seq.and_then(|gseq| {
                    let mut buf = Vec::with_capacity(block_len as usize);
                    for node in &nodes[u_start..=u_end] {
                        let s = node.gene_seq_offset as usize;
                        let e = s + (node.len as usize);
                        if e > gseq.len() {
                            return None;
                        }
                        buf.extend_from_slice(&gseq[s..e]);
                    }
                    (buf.len() == block_len as usize).then_some(buf)
                });
                for s in &sites[lo_idx..] {
                    if s.cleavage_1based > hi_g {
                        break;
                    }
                    let raw_pos = if is_pos {
                        if s.cleavage_1based < gs {
                            continue;
                        }
                        (s.cleavage_1based - gs + 1).min(block_len)
                    } else {
                        if s.cleavage_1based > ge {
                            continue;
                        }
                        (ge - s.cleavage_1based + 1).min(block_len)
                    };
                    if raw_pos >= min_sep {
                        if let Some(ref useq) = utr_seq_opt {
                            if raw_pos != block_len
                                && is_internal_priming_tract(useq, raw_pos as usize)
                            {
                                continue;
                            }
                        }
                        all_min = all_min.min(s.score);
                        all_max = all_max.max(s.score);
                        if !is_dr {
                            excl_min = excl_min.min(s.score);
                            excl_max = excl_max.max(s.score);
                        }
                    }
                }
            }
            let (gene_min_score, gene_max_score) = if excl_max.is_finite() {
                (excl_min, excl_max)
            } else {
                (all_min, all_max)
            };
            let adaptive_min = if gene_max_score.is_finite()
                && gene_min_score.is_finite()
                && gene_max_score > gene_min_score
            {
                (gene_max_score * 0.005).min(0.05)
            } else {
                0.0
            };
            let eff = min_pas_score.max(adaptive_min);
            // Prioritize exclusive 3'-UTR blocks over trimmed donor-readthrough tails (matching D1/D2)
            // so a stray BED hit on an upstream `is_dr` tail never suppresses GTF fallback on an
            // uncovered canonical 3'-UTR block.
            let has_bed = if has_valid_excl_block {
                excl_max.is_finite() && excl_max >= eff
            } else {
                all_max.is_finite() && all_max >= eff
            };
            (eff, has_bed)
        } else {
            (min_pas_score, false)
        };
        let use_gtf_for_gene =
            bed_map.is_none() || (cfg.merge_gtf_pas && !gene_has_unmasked_bed);

        // M6: Cap single-PAS calibration proximity tolerance at 100 bp so large user `--pas-min-sep`
        // never leaks genuine multi-PAS exons into `single_pas_cal`.
        let cal_tol = min_sep.min(100);

        for (u_start, u_end, is_donor_readthrough) in exclusive_blocks {
            let mut node_prefix_bp: SmallVec<[u32; 8]> = SmallVec::with_capacity(u_end - u_start + 1);
            let mut block_len = 0u32;
            for node in &nodes[u_start..=u_end] {
                node_prefix_bp.push(block_len);
                block_len = block_len.saturating_add(node.len);
            }
            if block_len < min_sep
                || (is_donor_readthrough && block_len < 250)
                || nodes[u_start].len == 0
                || nodes[u_end].len == 0
            {
                continue;
            }

            let (utr_g_start, utr_g_end) = if is_pos {
                let s = nodes[u_start].genomic_coord;
                let e = nodes[u_end]
                    .genomic_coord
                    .saturating_add(nodes[u_end].len)
                    .saturating_sub(1);
                (s, e)
            } else {
                let s = nodes[u_end].genomic_coord;
                let e = nodes[u_start]
                    .genomic_coord
                    .saturating_add(nodes[u_start].len)
                    .saturating_sub(1);
                (s, e)
            };

            // Compute representative spliced upstream transcript length (bp) before `u_start`
            let upstream_bp = if u_start == 0 {
                0u32
            } else {
                let mut ups: SmallVec<[u32; 8]> = SmallVec::new();
                let tx_pref = idx.tx_node_prefix_len();
                for tx in idx.gene_transcripts(gid as u32) {
                    let ts = tx.tx_node_offset as usize;
                    let tn = tx.num_nodes as usize;
                    let tnodes = &tx_nodes_all[ts..ts + tn];
                    if let Some(&last_nid) = tnodes.last() {
                        if (last_nid as usize) >= u_start && (last_nid as usize) <= u_end {
                            if let Some(rel_idx) = tnodes
                                .iter()
                                .position(|&nid| (nid as usize) >= u_start && (nid as usize) <= u_end)
                            {
                                ups.push(tx_pref[ts + rel_idx]);
                            }
                        }
                    }
                }
                if ups.is_empty() {
                    0u32
                } else {
                    ups.sort_unstable();
                    ups[ups.len() / 2]
                }
            };

            let is_single_tx_end = {
                if block_len < APA_CAL_MIN_UTR_LEN
                    || upstream_bp.saturating_add(block_len) < APA_CAL_MIN_TX_LEN
                {
                    false
                } else {
                    let mut saw_end = false;
                    let mut all_near = true;
                    for tx in idx.gene_transcripts(gid as u32) {
                        let ts = tx.tx_node_offset as usize;
                        let tnodes = &tx_nodes_all[ts..ts + (tx.num_nodes as usize)];
                        if let Some(&last_nid) = tnodes.last() {
                            if (last_nid as usize) >= u_start && (last_nid as usize) <= u_end {
                                let rel = (last_nid as usize) - u_start;
                                let pos = node_prefix_bp[rel] + nodes[last_nid as usize].len;
                                if block_len.saturating_sub(pos) >= cal_tol {
                                    all_near = false;
                                    break;
                                }
                                saw_end = true;
                            }
                        }
                    }
                    saw_end && all_near
                }
            };

            // Gather candidate (pos_1based, score, is_bed) PAS cleavage offsets within [min_sep..=block_len]
            let mut cands: Vec<(u32, f64, bool)> = Vec::new();
            let mut saw_proximal_bed_pas = false;
            if bed_map.is_some() {
                if let Some(sites) = bed_sites {
                    let lo_g = utr_g_start.saturating_sub(cfg.bed_end_pad_bp);
                    let hi_g = utr_g_end.saturating_add(cfg.bed_end_pad_bp);
                    let lo_idx = sites.partition_point(|s| s.cleavage_1based < lo_g);
                    for s in &sites[lo_idx..] {
                        if s.cleavage_1based > hi_g {
                            break;
                        }
                        let raw_pos = if is_pos {
                            if s.cleavage_1based < utr_g_start {
                                continue;
                            }
                            (s.cleavage_1based - utr_g_start + 1).min(block_len)
                        } else {
                            if s.cleavage_1based > utr_g_end {
                                continue;
                            }
                            (utr_g_end - s.cleavage_1based + 1).min(block_len)
                        };
                        if raw_pos >= cal_tol && block_len.saturating_sub(raw_pos) >= cal_tol {
                            saw_proximal_bed_pas = true;
                        }
                        if use_gtf_for_gene || s.score < eff_min_score {
                            continue;
                        }
                        if raw_pos >= min_sep {
                            cands.push((raw_pos, s.score.max(1e-12), true));
                        }
                    }
                }
                if !use_gtf_for_gene {
                    // Only anchor annotated distal 3' end on blocks with >= 1 matching external BED site
                    // (prevents unexpressed/unmatched minor exons from fabricating phantom ALE/Composite blocks).
                    if !cands.is_empty() {
                        cands.push((block_len, 1.0, true));
                    }
                }
            }
            if use_gtf_for_gene {
                for tx in idx.gene_transcripts(gid as u32) {
                    let ts = tx.tx_node_offset as usize;
                    let tnodes = &tx_nodes_all[ts..ts + (tx.num_nodes as usize)];
                    if let Some(&last_nid) = tnodes.last() {
                        if (last_nid as usize) >= u_start && (last_nid as usize) <= u_end {
                            let rel = (last_nid as usize) - u_start;
                            let pos = node_prefix_bp[rel] + nodes[last_nid as usize].len;
                            if pos >= min_sep {
                                cands.push((pos, 1.0, false));
                            }
                        }
                    }
                }
                if !cands.iter().any(|&(p, _, _)| p == block_len) {
                    cands.push((block_len, 1.0, false));
                }
            }

            if cands.is_empty() {
                continue;
            }
            let block_raw_pas = cands.len();
            let mut block_masked = 0usize;

            // Genomic A-rich internal priming tract mask (on proximal candidates; never mask block_len)
            if cfg.priming_mask && cands.len() >= 2 {
                let gene_seq = idx.gene_seq(gid as u32);
                let mut utr_seq = Vec::with_capacity(block_len as usize);
                for node in &nodes[u_start..=u_end] {
                    let s = node.gene_seq_offset as usize;
                    let e = s + (node.len as usize);
                    if e <= gene_seq.len() {
                        utr_seq.extend_from_slice(&gene_seq[s..e]);
                    }
                }
                if utr_seq.len() == block_len as usize {
                    let before = cands.len();
                    cands.retain(|&(pos, _, _)| {
                        pos == block_len || !is_internal_priming_tract(&utr_seq, pos as usize)
                    });
                    block_masked = before - cands.len();
                }
            }

            let clustered = cluster_pas_sites_tiered(cands, block_len, min_sep);
            if clustered.is_empty() || clustered[0] < min_sep {
                continue;
            }
            let mut pas_genomic: SmallVec<[u32; 4]> = SmallVec::with_capacity(clustered.len());
            for &p in &clustered {
                let gc = if is_pos {
                    utr_g_start + p - 1
                } else {
                    utr_g_end + 1 - p
                };
                pas_genomic.push(gc);
            }
            valid_blocks.push(BlockCandidate {
                u_start,
                u_end,
                node_prefix_bp,
                block_len,
                upstream_bp,
                g_start: utr_g_start,
                g_end: utr_g_end,
                local_pas: clustered,
                pas_genomic,
                raw_pas: block_raw_pas,
                masked_pas: block_masked,
                is_single_cal_eligible: !is_donor_readthrough
                    && is_single_tx_end
                    && !saw_proximal_bed_pas,
                is_donor_readthrough,
            });
        }

        if valid_blocks.len() >= 2
            && valid_blocks
                .iter()
                .any(|b| !b.is_donor_readthrough && b.local_pas.len() >= 2)
        {
            valid_blocks.retain(|b| !b.is_donor_readthrough);
        }

        if valid_blocks.is_empty() {
            continue;
        }

        // Case 1: Single terminal-exon block -> either pure TUTR (>=2 PAS) or single-PAS calibration
        if valid_blocks.len() == 1 {
            let b = valid_blocks.pop().unwrap();
            if b.local_pas.len() >= 2 && b.block_len >= min_sep.saturating_mul(2) {
                total_raw_pas += b.raw_pas;
                masked_priming_pas += b.masked_pas;
                let k = b.local_pas.len();
                let mut apa_blocks = SmallVec::new();
                apa_blocks.push(ApaBlock {
                    u_start: b.u_start as u16,
                    u_end: b.u_end as u16,
                    node_prefix_bp: b.node_prefix_bp,
                    block_len: b.block_len,
                    upstream_bp: b.upstream_bp,
                    seg_start: 0,
                    seg_end: k as u8,
                    local_pas_offsets: b.local_pas.clone(),
                });
                let slot = genes.len() as u32;
                *apa_slot = slot;
                genes.push(ApaGene {
                    gene_id: gid as u32,
                    apa_type: ApaType::Tutr,
                    blocks: apa_blocks,
                    utr_len: b.block_len,
                    utr_genomic_start: b.g_start,
                    utr_genomic_end: b.g_end,
                    pas_offsets: b.local_pas,
                    pas_genomic: b.pas_genomic,
                });
            } else if b.local_pas.len() == 1 && b.is_single_cal_eligible {
                let cal_slot = single_pas_cal.len() as u32;
                *apa_slot = cal_slot | SINGLE_PAS_TAG;
                single_pas_cal.push(SinglePasCalGene {
                    u_start: b.u_start as u16,
                    u_end: b.u_end as u16,
                    node_prefix_bp: b.node_prefix_bp,
                    utr_len: b.block_len,
                });
            }
            continue;
        }

        // Case 2: Multiple exclusive terminal-exon blocks -> unified ALE or Composite 3'-end locus.
        // Keep the 3'-most blocks fitting within MAX_PAS_PER_GENE (64), falling back to the
        // highest-PAS block if dropping 5' blocks would leave < 2 sites.
        let mut keep_start = 0usize;
        let mut tot_pas: usize = valid_blocks.iter().map(|b| b.local_pas.len()).sum();
        while tot_pas > MAX_PAS_PER_GENE && keep_start + 1 < valid_blocks.len() {
            let next_tot = tot_pas - valid_blocks[keep_start].local_pas.len();
            if next_tot < 2 {
                break;
            }
            tot_pas = next_tot;
            keep_start += 1;
        }
        let kept_range = if (2..=MAX_PAS_PER_GENE).contains(&tot_pas) {
            keep_start..valid_blocks.len()
        } else if let Some((best_i, best_b)) = valid_blocks
            .iter()
            .enumerate()
            .filter(|(_, b)| (2..=MAX_PAS_PER_GENE).contains(&b.local_pas.len()))
            .max_by_key(|(i, b)| (b.local_pas.len(), *i))
        {
            tot_pas = best_b.local_pas.len();
            best_i..best_i + 1
        } else {
            continue;
        };
        let kept = &valid_blocks[kept_range];
        let any_tandem = kept.iter().any(|b| b.local_pas.len() >= 2);
        let apa_type = if kept.len() == 1 {
            ApaType::Tutr
        } else if any_tandem {
            ApaType::Composite
        } else {
            ApaType::Ale
        };

        let mut apa_blocks: SmallVec<[ApaBlock; 2]> = SmallVec::with_capacity(kept.len());
        let mut pas_offsets: SmallVec<[u32; 4]> = SmallVec::with_capacity(tot_pas);
        let mut pas_genomic: SmallVec<[u32; 4]> = SmallVec::with_capacity(tot_pas);
        let mut cum_exonic = 0u32;
        let mut seg_cursor = 0u8;
        let mut min_g = u32::MAX;
        let mut max_g = 0u32;
        for b in kept {
            total_raw_pas += b.raw_pas;
            masked_priming_pas += b.masked_pas;
            min_g = min_g.min(b.g_start);
            max_g = max_g.max(b.g_end);
            let k_b = b.local_pas.len() as u8;
            for &lp in &b.local_pas {
                pas_offsets.push(cum_exonic.saturating_add(lp));
            }
            pas_genomic.extend_from_slice(&b.pas_genomic);
            apa_blocks.push(ApaBlock {
                u_start: b.u_start as u16,
                u_end: b.u_end as u16,
                node_prefix_bp: b.node_prefix_bp.clone(),
                block_len: b.block_len,
                upstream_bp: b.upstream_bp,
                seg_start: seg_cursor,
                seg_end: seg_cursor + k_b,
                local_pas_offsets: b.local_pas.clone(),
            });
            cum_exonic = cum_exonic.saturating_add(b.block_len);
            seg_cursor += k_b;
        }

        let slot = genes.len() as u32;
        *apa_slot = slot;
        genes.push(ApaGene {
            gene_id: gid as u32,
            apa_type,
            blocks: apa_blocks,
            utr_len: cum_exonic,
            utr_genomic_start: min_g,
            utr_genomic_end: max_g,
            pas_offsets,
            pas_genomic,
        });
    }

    Ok(ApaIndex {
        genes,
        single_pas_cal,
        gene_to_apa,
        total_raw_pas,
        masked_priming_pas,
    })
}

/// Record a uniquely mapped paired-end fragment into `apa_counts` (for multi-PAS `TUTR`/`ALE`/`Composite`
/// genes) or `end_profile` (for single-PAS calibration exons >= 1200 bp). Assigns by the fragment's
/// 3'-most aligned coordinate inside the matching exclusive terminal-exon block.
#[inline]
pub fn record_paired_apa(
    apa: &ApaIndex,
    pair: &PairedAlignment,
    weight: f64,
    out: &mut FxHashMap<(u32, u8), f64>,
    end_profile: &mut ApaEndProfileAccum,
) {
    if pair.mate_5p.has_circ || pair.mate_3p.has_circ {
        return;
    }
    if let Some((apa_idx, ag)) = apa.get(pair.gene_id) {
        if ag.blocks.len() == 1 {
            let b = &ag.blocks[0];
            let mut hi = 0u32;
            for seg in pair.mate_5p.segs.iter().chain(pair.mate_3p.segs.iter()) {
                if seg.node_id > b.u_end {
                    return;
                }
                if let Some(s) = b.node_pos_in_block(seg.node_id, seg.node_offset) {
                    let e = s.saturating_add(seg.ref_len).min(b.block_len);
                    if e > s {
                        hi = hi.max(e);
                    }
                }
            }
            if hi > 0 {
                let seg_idx = b.local_segment_for_pos(hi - 1);
                *out.entry((apa_idx, seg_idx)).or_insert(0.0) += weight;
            }
        } else {
            let mut best_block: Option<(usize, u32)> = None;
            let mut max_node_id = 0u16;
            for seg in pair.mate_5p.segs.iter().chain(pair.mate_3p.segs.iter()) {
                max_node_id = max_node_id.max(seg.node_id);
                for (bi, b) in ag.blocks.iter().enumerate() {
                    if let Some(s) = b.node_pos_in_block(seg.node_id, seg.node_offset) {
                        let e = s.saturating_add(seg.ref_len).min(b.block_len);
                        if e > s {
                            match best_block {
                                Some((prev_bi, _)) if bi < prev_bi => {}
                                Some((prev_bi, prev_hi)) if bi == prev_bi => {
                                    best_block = Some((bi, prev_hi.max(e)));
                                }
                                _ => {
                                    best_block = Some((bi, e));
                                }
                            }
                        }
                        break;
                    }
                }
            }
            if let Some((bi, hi)) = best_block {
                let b = &ag.blocks[bi];
                if max_node_id > b.u_end {
                    return;
                }
                let seg_idx = b.seg_start + b.local_segment_for_pos(hi - 1);
                *out.entry((apa_idx, seg_idx)).or_insert(0.0) += weight;
            }
        }
    } else if let Some(sp) = apa.get_single_pas_cal(pair.gene_id) {
        let mut hi = 0u32;
        for seg in pair.mate_5p.segs.iter().chain(pair.mate_3p.segs.iter()) {
            if seg.node_id > sp.u_end {
                return;
            }
            if let Some(s) = sp.node_pos_in_utr(seg.node_id, seg.node_offset) {
                let e = s.saturating_add(seg.ref_len).min(sp.utr_len);
                if e > s {
                    hi = hi.max(e);
                }
            }
        }
        if hi > 0 {
            let d3 = sp.utr_len.saturating_sub(hi);
            end_profile.observe(d3, weight);
        }
    }
}

/// Record a uniquely mapped single-end read into `apa_counts` (for multi-PAS `TUTR`/`ALE`/`Composite`
/// genes) or `end_profile` (for single-PAS calibration exons >= 1200 bp).
#[inline]
pub fn record_single_apa(
    apa: &ApaIndex,
    aln: &ReadAlignment,
    weight: f64,
    out: &mut FxHashMap<(u32, u8), f64>,
    end_profile: &mut ApaEndProfileAccum,
) {
    if aln.has_circ {
        return;
    }
    if let Some((apa_idx, ag)) = apa.get(aln.gene_id) {
        if ag.blocks.len() == 1 {
            let b = &ag.blocks[0];
            let mut hi = 0u32;
            for seg in &aln.segs {
                if seg.node_id > b.u_end {
                    return;
                }
                if let Some(s) = b.node_pos_in_block(seg.node_id, seg.node_offset) {
                    let e = s.saturating_add(seg.ref_len).min(b.block_len);
                    if e > s {
                        hi = hi.max(e);
                    }
                }
            }
            if hi > 0 {
                let seg_idx = b.local_segment_for_pos(hi - 1);
                *out.entry((apa_idx, seg_idx)).or_insert(0.0) += weight;
            }
        } else {
            let mut best_block: Option<(usize, u32)> = None;
            let mut max_node_id = 0u16;
            for seg in &aln.segs {
                max_node_id = max_node_id.max(seg.node_id);
                for (bi, b) in ag.blocks.iter().enumerate() {
                    if let Some(s) = b.node_pos_in_block(seg.node_id, seg.node_offset) {
                        let e = s.saturating_add(seg.ref_len).min(b.block_len);
                        if e > s {
                            match best_block {
                                Some((prev_bi, _)) if bi < prev_bi => {}
                                Some((prev_bi, prev_hi)) if bi == prev_bi => {
                                    best_block = Some((bi, prev_hi.max(e)));
                                }
                                _ => {
                                    best_block = Some((bi, e));
                                }
                            }
                        }
                        break;
                    }
                }
            }
            if let Some((bi, hi)) = best_block {
                let b = &ag.blocks[bi];
                if max_node_id > b.u_end {
                    return;
                }
                let seg_idx = b.seg_start + b.local_segment_for_pos(hi - 1);
                *out.entry((apa_idx, seg_idx)).or_insert(0.0) += weight;
            }
        }
    } else if let Some(sp) = apa.get_single_pas_cal(aln.gene_id) {
        let mut hi = 0u32;
        for seg in &aln.segs {
            if seg.node_id > sp.u_end {
                return;
            }
            if let Some(s) = sp.node_pos_in_utr(seg.node_id, seg.node_offset) {
                let e = s.saturating_add(seg.ref_len).min(sp.utr_len);
                if e > s {
                    hi = hi.max(e);
                }
            }
        }
        if hi > 0 {
            let d3 = sp.utr_len.saturating_sub(hi);
            end_profile.observe(d3, weight);
        }
    }
}

/// Build the exact column-invariant upper-triangular 3'-end segment effective-length matrix
/// `L[m][s]` (`m >= s`) for isoforms terminating at `pas_offsets[m]` given `mean_frag_len`,
/// `upstream_bp`, and optional empirical paired-end `FragLenDist`.
pub fn build_apa_eff_len_matrix(
    pas_offsets: &[u32],
    mean_frag_len: f64,
    upstream_bp: u32,
    fld: Option<&FragLenDist>,
) -> Vec<Vec<f64>> {
    build_apa_eff_len_matrix_with_bias(pas_offsets, mean_frag_len, upstream_bp, fld, None, None)
}

/// Build the 3'-end segment effective-length matrix `L[m][s]` (`m >= s`) incorporating:
/// - Exact 5'-edge fragment-length CDF (`fld` or `mean_frag_len`)
/// - Optional per-sample empirical 3'-end coverage profile `w(d_3')` (`end_profile`), which
///   depends on distance `p_m - x` from isoform `m`'s cleavage site
/// - Optional per-segment expected sequence capture rate (`seg_bias`, from `BiasModel` GC + 5'-hexamer)
pub fn build_apa_eff_len_matrix_with_bias(
    pas_offsets: &[u32],
    mean_frag_len: f64,
    upstream_bp: u32,
    fld: Option<&FragLenDist>,
    end_profile: Option<&ApaEndProfile>,
    seg_bias: Option<&[f64]>,
) -> Vec<Vec<f64>> {
    let k = pas_offsets.len();
    let u_up = upstream_bp as usize;
    let min_end_se = (mean_frag_len - (upstream_bp as f64)).max(0.0);

    let fld_interval_sum = |lo_x: usize, hi_x: usize| -> f64 {
        if hi_x <= lo_x {
            return 0.0;
        }
        if let Some(f) = fld {
            let cdf = &f.cdf;
            let max_d = FLD_MAX_LEN.min(cdf.len().saturating_sub(1));
            let lo_t = u_up.saturating_add(lo_x + 1);
            let hi_t = u_up.saturating_add(hi_x);
            if lo_t >= max_d {
                (hi_x - lo_x) as f64
            } else {
                let mid_t = hi_t.min(max_d);
                let mut acc = 0.0f64;
                for &v in &cdf[lo_t..=mid_t] {
                    acc += v;
                }
                if hi_t > max_d {
                    acc += (hi_t - max_d) as f64;
                }
                acc
            }
        } else {
            ((hi_x as f64) - (lo_x as f64).max(min_end_se)).max(0.0)
        }
    };

    let mut mat = vec![vec![0.0f64; k]; k];
    if let Some(ep) = end_profile {
        let max_d3 = APA_END_MAX_BP as usize;
        let bin_bp = APA_END_BIN_BP as usize;
        for (m, row) in mat.iter_mut().enumerate() {
            let p_m = pas_offsets[m] as usize;
            let far_cut = p_m.saturating_sub(max_d3);
            let mut prev = 0usize;
            for (s, cell) in row.iter_mut().enumerate().take(m + 1) {
                let seg_hi = pas_offsets[s] as usize;
                let mut acc = 0.0f64;
                if seg_hi > prev {
                    // Far region (d_3' >= APA_END_MAX_BP): plateau weight = 1.0
                    let far_hi = seg_hi.min(far_cut);
                    if far_hi > prev {
                        acc += fld_interval_sum(prev, far_hi);
                    }
                    // Near-3'-end region: exact 25 bp piecewise partition of (far_hi.max(prev), seg_hi]
                    let near_lo = prev.max(far_cut);
                    if seg_hi > near_lo {
                        let d3_min = p_m.saturating_sub(seg_hi);
                        let d3_max = p_m.saturating_sub(near_lo); // exclusive upper bound on d3
                        let b_start = (d3_min / bin_bp).min(APA_END_BINS);
                        let b_end = d3_max.div_ceil(bin_bp).min(APA_END_BINS);
                        for (b, &w) in ep.weights.iter().enumerate().take(b_end).skip(b_start) {
                            let bx_lo = p_m.saturating_sub((b + 1) * bin_bp).max(near_lo);
                            let bx_hi = p_m.saturating_sub(b * bin_bp).min(seg_hi);
                            if bx_hi > bx_lo {
                                acc += w * fld_interval_sum(bx_lo, bx_hi);
                            }
                        }
                    }
                }
                let bias_mul = seg_bias.and_then(|sb| sb.get(s).copied()).unwrap_or(1.0);
                *cell = (acc * bias_mul).max(1e-6);
                prev = seg_hi;
            }
        }
    } else {
        let mut col_len = vec![0.0f64; k];
        let mut prev = 0usize;
        for (s, slot) in col_len.iter_mut().enumerate() {
            let seg_hi = pas_offsets[s] as usize;
            let bias_mul = seg_bias.and_then(|sb| sb.get(s).copied()).unwrap_or(1.0);
            *slot = (fld_interval_sum(prev, seg_hi) * bias_mul).max(1e-6);
            prev = seg_hi;
        }
        for (m, row) in mat.iter_mut().enumerate() {
            row[..=m].copy_from_slice(&col_len[..=m]);
        }
    }
    mat
}

/// Compute expected per-segment relative capture rate from Langur's fitted `BiasModel`
/// (20-bin GC capture rate `1 / gc_weight[b]` * 5'-hexamer capture rate `1 / primer_weight[h]`)
/// for one exclusive terminal-exon block, matching the library's read-strand orientation.
fn compute_block_bias_rates(
    idx: &MmapIndex,
    gene_id: u32,
    block: &ApaBlock,
    bias_model: &BiasModel,
    hex_strand: ApaHexamerStrand,
) -> Option<SmallVec<[f64; 8]>> {
    let nodes = idx.gene_nodes(gene_id);
    let gene_seq = idx.gene_seq(gene_id);
    let mut utr_seq = Vec::with_capacity(block.block_len as usize);
    for node in &nodes[block.u_start as usize..=block.u_end as usize] {
        let s = node.gene_seq_offset as usize;
        let e = s + (node.len as usize);
        if e > gene_seq.len() {
            return None;
        }
        utr_seq.extend_from_slice(&gene_seq[s..e]);
    }
    if utr_seq.len() != block.block_len as usize {
        return None;
    }

    let safe_inv = |w: f64| -> f64 {
        if w.is_finite() && w > 0.0 {
            1.0 / w
        } else {
            1.0
        }
    };

    let k = block.local_pas_offsets.len();
    let mut rates: SmallVec<[f64; 8]> = SmallVec::with_capacity(k);
    let has_primer = bias_model.primer_weight.len() == HEXAMER_SPACE;
    let mut prev = 0usize;
    for &p_end in &block.local_pas_offsets {
        let end = (p_end as usize).min(utr_seq.len());
        let seg = if end > prev { &utr_seq[prev..end] } else { &[] };
        prev = end;

        // 1. Expected 50 bp sliding-window GC capture rate (`1.0 / gc_weight[b]`)
        let gc_rate = if seg.is_empty() {
            1.0
        } else if seg.len() <= GC_WINDOW_LEN {
            let gc: usize = seg.iter().map(|&b| ((b & 0xDB) == 0x43) as usize).sum();
            let bin = (gc * GC_BINS / seg.len()).min(GC_BINS - 1);
            safe_inv(bias_model.gc_weight[bin]).clamp(0.25, 4.0)
        } else {
            let mut gc: usize = seg[..GC_WINDOW_LEN]
                .iter()
                .map(|&b| ((b & 0xDB) == 0x43) as usize)
                .sum();
            let mut sum_rate = safe_inv(
                bias_model.gc_weight[(gc * GC_BINS / GC_WINDOW_LEN).min(GC_BINS - 1)],
            );
            let mut n_win = 1usize;
            for i in GC_WINDOW_LEN..seg.len() {
                gc += ((seg[i] & 0xDB) == 0x43) as usize;
                gc -= ((seg[i - GC_WINDOW_LEN] & 0xDB) == 0x43) as usize;
                let bin = (gc * GC_BINS / GC_WINDOW_LEN).min(GC_BINS - 1);
                sum_rate += safe_inv(bias_model.gc_weight[bin]);
                n_win += 1;
            }
            (sum_rate / (n_win as f64)).clamp(0.25, 4.0)
        };

        // 2. Expected 5'-hexamer sequence capture rate (`1.0 / primer_weight[h]`),
        //    evaluating sense, antisense (reverse-complement), or symmetric average (`Both`)
        //    so PE / RF-stranded libraries query the actual sequenced read-5' orientation.
        let hex_rate = if has_primer && seg.len() >= HEXAMER_K {
            let mut sum_h = 0.0f64;
            let mut n_h = 0usize;
            let mut code = 0usize;
            let mut rc_code = 0usize;
            let mut valid_run = 0usize;
            for &b in seg {
                let c = ASCII_TO_2BIT[b as usize];
                if c == 0xFF {
                    valid_run = 0;
                    code = 0;
                    rc_code = 0;
                } else {
                    code = ((code << 2) | (c as usize)) & (HEXAMER_SPACE - 1);
                    rc_code = (rc_code >> 2) | (((3 - c) as usize) << (2 * (HEXAMER_K - 1)));
                    valid_run += 1;
                    if valid_run >= HEXAMER_K {
                        let r = match hex_strand {
                            ApaHexamerStrand::Sense => safe_inv(bias_model.primer_weight[code]),
                            ApaHexamerStrand::Antisense => {
                                safe_inv(bias_model.primer_weight[rc_code])
                            }
                            ApaHexamerStrand::Both => {
                                0.5 * (safe_inv(bias_model.primer_weight[code])
                                    + safe_inv(bias_model.primer_weight[rc_code]))
                            }
                        };
                        sum_h += r;
                        n_h += 1;
                    }
                }
            }
            if n_h > 0 {
                (sum_h / (n_h as f64)).clamp(0.4, 2.5)
            } else {
                1.0
            }
        } else {
            1.0
        };

        rates.push((gc_rate * hex_rate).clamp(0.2, 5.0));
    }
    Some(rates)
}

#[inline]
fn apa_profile_loglik(counts: &[f64], eff_len: &[Vec<f64>], pi: &[f64]) -> f64 {
    let k = counts.len();
    let mut tot_lam = 0.0f64;
    let mut lam = SmallVec::<[f64; 8]>::with_capacity(k);
    for (s, _) in counts.iter().enumerate() {
        let acc: f64 = pi[s..k]
            .iter()
            .zip(eff_len[s..k].iter())
            .map(|(&p, row)| p * row[s])
            .sum();
        lam.push(acc);
        tot_lam += acc;
    }
    if tot_lam <= 0.0 {
        return f64::NEG_INFINITY;
    }
    let mut ll = 0.0f64;
    for (&c, &l) in counts.iter().zip(lam.iter()) {
        if c > 0.0 {
            if l <= 0.0 {
                return f64::NEG_INFINITY;
            }
            ll += c * (l / tot_lam).ln();
        }
    }
    ll
}

/// Solve convex decoupled terminal-3'-UTR segment EM for relative PolyA Usages `pi[0..K]`
/// (`sum(pi) == 1.0`) and Weighted Distal Usage Index `Psi_Distal` (`WUI` in `[0, 1]`).
/// Uses the exact closed-form KKT Poisson MLE for `K == 2` (`O(1)`, machine precision on boundaries)
/// and SQUAREM-accelerated EM with monotonic fallback for `K >= 3`.
pub fn solve_apa_em(
    counts: &[f64],
    eff_len: &[Vec<f64>],
    pas_offsets: &[u32],
    max_iters: usize,
) -> (Vec<f64>, f64) {
    let k = pas_offsets.len();
    if k == 0
        || counts.len() != k
        || eff_len.len() != k
        || eff_len.iter().any(|row| row.len() < k)
    {
        return (Vec::new(), f64::NAN);
    }
    if counts.iter().any(|&c| !c.is_finite() || c < 0.0)
        || eff_len
            .iter()
            .enumerate()
            .any(|(m, row)| row[..=m].iter().any(|&v| !v.is_finite() || v < 0.0))
    {
        return (vec![f64::NAN; k], f64::NAN);
    }
    let total: f64 = counts.iter().sum();
    if !total.is_finite() || total <= 0.0 {
        return (vec![1.0 / (k as f64); k], f64::NAN);
    }
    // Exact O(1) KKT global MLE for 2-PAS genes (the majority of mammalian APA loci)
    if k == 2 {
        let l00 = eff_len[0][0].max(1e-12);
        let l10 = eff_len[1][0].max(0.0);
        let l11 = eff_len[1][1].max(1e-12);
        let c0 = counts[0] / total;
        let c1 = counts[1] / total;
        let t1 = c1 / l11;
        let t0 = ((c0 - t1 * l10) / l00).max(0.0);
        let sum = t0 + t1;
        let pi = if sum.is_finite() && sum > 0.0 {
            vec![t0 / sum, t1 / sum]
        } else {
            vec![0.5, 0.5]
        };
        let psi_distal = weighted_distal_usage(&pi, pas_offsets);
        return (pi, psi_distal);
    }

    let e_tot: Vec<f64> = eff_len
        .iter()
        .enumerate()
        .map(|(m, row)| row[..=m].iter().sum::<f64>().max(1e-12))
        .collect();
    let em_step = |cur: &[f64], out: &mut [f64], lam: &mut [f64]| {
        for s in 0..k {
            let mut acc = 0.0;
            for m in s..k {
                acc += cur[m] * eff_len[m][s];
            }
            lam[s] = acc;
        }
        let mut sum_next = 0.0;
        for m in 0..k {
            let mut nm = 0.0;
            for s in 0..=m {
                if counts[s] > 0.0 && lam[s] > 0.0 {
                    nm += counts[s] * (cur[m] * eff_len[m][s]) / lam[s];
                }
            }
            let rate = nm / e_tot[m];
            out[m] = rate;
            sum_next += rate;
        }
        if sum_next > 0.0 {
            for v in out.iter_mut() {
                *v /= sum_next;
            }
        } else {
            out.copy_from_slice(cur);
        }
    };

    let mut pi = vec![1.0 / (k as f64); k];
    let mut pi1 = vec![0.0f64; k];
    let mut pi2 = vec![0.0f64; k];
    let mut prop = vec![0.0f64; k];
    let mut cand = vec![0.0f64; k];
    let mut lam = vec![0.0f64; k];

    for _ in 0..max_iters {
        em_step(&pi, &mut pi1, &mut lam);
        let mut diff1 = 0.0f64;
        for m in 0..k {
            diff1 = diff1.max((pi1[m] - pi[m]).abs());
        }
        if diff1 < 1e-10 {
            pi.copy_from_slice(&pi1);
            break;
        }
        em_step(&pi1, &mut pi2, &mut lam);
        // SQUAREM step length alpha = -||r|| / ||v|| with strictly interior backtracking
        // (never clamps an active interior isoform to absorbing 0.0) and monotonic LL safeguard.
        let mut rr = 0.0f64;
        let mut vv = 0.0f64;
        for m in 0..k {
            let r = pi1[m] - pi[m];
            let v = (pi2[m] - pi1[m]) - r;
            rr += r * r;
            vv += v * v;
        }
        if vv > 1e-24 {
            let mut alpha = -(rr / vv).sqrt().clamp(1.0, 20.0);
            let mut accepted = false;
            let mut ll2_cache: Option<f64> = None;
            for _ in 0..6 {
                let mut psum = 0.0f64;
                let mut all_pos = true;
                for m in 0..k {
                    let r = pi1[m] - pi[m];
                    let v = (pi2[m] - pi1[m]) - r;
                    let val = pi[m] - 2.0 * alpha * r + alpha * alpha * v;
                    if !val.is_finite() || val < 0.0 || (pi[m] > 0.0 && val <= 0.0) {
                        all_pos = false;
                        break;
                    }
                    prop[m] = val;
                    psum += val;
                }
                if all_pos && psum > 0.0 {
                    for v in &mut prop {
                        *v /= psum;
                    }
                    em_step(&prop, &mut cand, &mut lam);
                    let ll2 = *ll2_cache
                        .get_or_insert_with(|| apa_profile_loglik(counts, eff_len, &pi2));
                    let ll_cand = apa_profile_loglik(counts, eff_len, &cand);
                    if ll_cand.is_finite() && ll_cand >= ll2 - 1e-12 {
                        pi.copy_from_slice(&cand);
                        accepted = true;
                        break;
                    }
                }
                alpha = 0.5 * (alpha - 1.0);
                if alpha > -1.01 {
                    break;
                }
            }
            if accepted {
                continue;
            }
        }
        pi.copy_from_slice(&pi2);
    }

    let psi_distal = weighted_distal_usage(&pi, pas_offsets);
    (pi, psi_distal)
}

#[inline]
pub fn weighted_distal_usage(pi: &[f64], pas_offsets: &[u32]) -> f64 {
    let k = pas_offsets.len();
    if k < 2 || pi.len() != k {
        return f64::NAN;
    }
    let p1 = pas_offsets[0] as f64;
    let span = (pas_offsets[k - 1] as f64 - p1).max(1.0);
    let mut wui = 0.0;
    for m in 0..k {
        wui += ((pas_offsets[m] as f64 - p1) / span) * pi[m];
    }
    wui.clamp(0.0, 1.0)
}

/// Self-contained deterministic SplitMix64 PRNG + Marsaglia-Tsang Gamma sampler (zero deps).
struct ApaRng(u64);

impl ApaRng {
    #[inline]
    fn new(seed: u64) -> Self {
        Self(seed)
    }

    #[inline]
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64 + 0.5) * (1.0 / ((1u64 << 53) as f64))
    }

    #[inline]
    fn next_normal(&mut self) -> f64 {
        let u1 = self.next_f64().clamp(1e-15, 1.0 - 1e-15);
        let u2 = self.next_f64();
        (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
    }

    fn next_gamma(&mut self, alpha: f64) -> f64 {
        if alpha < 1.0 {
            let u = self.next_f64().clamp(1e-15, 1.0 - 1e-15);
            return self.next_gamma(alpha + 1.0) * u.powf(1.0 / alpha);
        }
        let d = alpha - 1.0 / 3.0;
        let c = 1.0 / (9.0 * d).sqrt();
        loop {
            let x = self.next_normal();
            let v = 1.0 + c * x;
            if v <= 0.0 {
                continue;
            }
            let v3 = v * v * v;
            let u = self.next_f64();
            if u < 1.0 - 0.0331 * (x * x) * (x * x) {
                return d * v3;
            }
            if u.ln() < 0.5 * x * x + d * (1.0 - v3 + v3.ln()) {
                return d * v3;
            }
        }
    }
}

/// Deterministic Dirichlet-bootstrap inferential variance `Inf_Var` of `Psi_Distal`.
pub(crate) fn estimate_apa_inf_var(
    counts: &[f64],
    eff_len: &[Vec<f64>],
    pas_offsets: &[u32],
    seed: u64,
    gene_id: u32,
) -> f64 {
    let k = counts.len();
    if k < 2
        || pas_offsets.len() != k
        || eff_len.len() != k
        || eff_len.iter().any(|row| row.len() < k)
        || counts.iter().any(|&c| !c.is_finite() || c < 0.0)
        || eff_len
            .iter()
            .enumerate()
            .any(|(m, row)| row[..=m].iter().any(|&v| !v.is_finite() || v < 0.0))
    {
        return 0.25;
    }
    let total: f64 = counts.iter().sum();
    if !total.is_finite() || total <= 0.0 {
        return 0.25;
    }
    let mut rng = ApaRng::new(
        seed.wrapping_mul(0x9E37_79B9_7F4A_7C15)
            ^ (gene_id as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9),
    );
    const DRAWS: usize = 64;
    let alpha_seg = (1.0 / (k as f64)).max(0.05);
    let mut boot_counts = vec![0.0f64; k];
    let mut vals = [0.0f64; DRAWS];
    for val in &mut vals {
        let mut s_sum = 0.0;
        for (s, &c) in counts.iter().enumerate() {
            let shape = (c + alpha_seg).max(alpha_seg);
            let g = rng.next_gamma(shape);
            boot_counts[s] = g;
            s_sum += g;
        }
        if s_sum > 0.0 {
            let scale = total / s_sum;
            for v in &mut boot_counts {
                *v *= scale;
            }
        }
        let (_, psi_b) = solve_apa_em(&boot_counts, eff_len, pas_offsets, 60);
        *val = if psi_b.is_finite() { psi_b } else { 0.5 };
    }
    let mean = vals.iter().sum::<f64>() / (DRAWS as f64);
    let var = vals.iter().map(|&v| (v - mean) * (v - mean)).sum::<f64>() / ((DRAWS - 1) as f64);
    var.clamp(0.0, 0.25)
}

/// Quantify all multi-PAS genes in parallel given merged `apa_counts`, empirical fragment/read length,
/// optional paired-end `FragLenDist`, optional per-sample 3'-end coverage profile `ApaEndProfile`,
/// and optional fitted `BiasModel` (when `--biascorrect` is enabled).
#[allow(clippy::too_many_arguments)]
pub fn quantify_all_apa(
    idx: &MmapIndex,
    apa: &ApaIndex,
    apa_counts: &FxHashMap<(u32, u8), f64>,
    mean_frag_len: f64,
    fld: Option<&FragLenDist>,
    end_profile: Option<&ApaEndProfile>,
    bias_model: Option<&BiasModel>,
    hex_strand: ApaHexamerStrand,
    seed: u64,
) -> Vec<ApaQuantRow> {
    apa.genes
        .par_iter()
        .enumerate()
        .map(|(apa_i, ag)| {
            let k = ag.pas_offsets.len();
            let mut counts = vec![0.0f64; k];
            let mut total = 0.0f64;
            for (s, slot) in counts.iter_mut().enumerate() {
                let c = apa_counts.get(&(apa_i as u32, s as u8)).copied().unwrap_or(0.0);
                *slot = c;
                total += c;
            }
            let eff_len = if ag.blocks.len() == 1 {
                let b = &ag.blocks[0];
                let seg_bias = bias_model
                    .and_then(|bm| compute_block_bias_rates(idx, ag.gene_id, b, bm, hex_strand));
                build_apa_eff_len_matrix_with_bias(
                    &b.local_pas_offsets,
                    mean_frag_len,
                    b.upstream_bp,
                    fld,
                    end_profile,
                    seg_bias.as_deref(),
                )
            } else {
                // Block-lower-triangular effective-length matrix across exclusive terminal exons
                // (block-diagonal for pure ALE, block-lower-triangular for Composite TUTR + ALE).
                let mut mat = vec![vec![0.0f64; k]; k];
                for b in &ag.blocks {
                    let seg_bias = bias_model.and_then(|bm| {
                        compute_block_bias_rates(idx, ag.gene_id, b, bm, hex_strand)
                    });
                    let sub = build_apa_eff_len_matrix_with_bias(
                        &b.local_pas_offsets,
                        mean_frag_len,
                        b.upstream_bp,
                        fld,
                        end_profile,
                        seg_bias.as_deref(),
                    );
                    let off = b.seg_start as usize;
                    for (lm, sub_row) in sub.iter().enumerate() {
                        for (ls, &val) in sub_row.iter().enumerate().take(lm + 1) {
                            mat[off + lm][off + ls] = val;
                        }
                    }
                }
                mat
            };
            let (paus, psi_distal) = solve_apa_em(&counts, &eff_len, &ag.pas_offsets, 800);
            let inf_var = if total >= 1.0 {
                estimate_apa_inf_var(&counts, &eff_len, &ag.pas_offsets, seed, ag.gene_id)
            } else {
                0.25
            };
            let gene = &idx.genes()[ag.gene_id as usize];
            let chrom = idx.get_str(idx.chroms()[gene.chrom_id as usize].name);
            let strand = if gene.is_pos_strand() { '+' } else { '-' };
            let coord = format!("{}:{}-{}", chrom, ag.utr_genomic_start, ag.utr_genomic_end);
            let proximal_pas = ag.pas_genomic[0];
            let distal_pas = ag.pas_genomic[k - 1];
            let utr_span_bp = ag.pas_offsets[k - 1].saturating_sub(ag.pas_offsets[0]);
            ApaQuantRow {
                gene_id: ag.gene_id,
                apa_type: ag.apa_type,
                coord,
                strand,
                num_pas: k,
                proximal_pas,
                distal_pas,
                utr_span_bp,
                psi_distal,
                pau_proximal: if total > 0.0 { paus[0] } else { f64::NAN },
                pau_distal: if total > 0.0 { paus[k - 1] } else { f64::NAN },
                total_reads: total,
                seg_reads: counts,
                inf_var,
                pas_coords: ag.pas_genomic.iter().copied().collect(),
                pas_paus: if total > 0.0 { paus } else { vec![f64::NAN; k] },
            }
        })
        .collect()
}

/// Write `<out>.apa.gz` sorted deterministically by `gene_id`.
pub fn write_apa_gz(idx: &MmapIndex, rows: &[ApaQuantRow], path: &Path) -> Result<()> {
    write_apa_gz_with_compression(idx, rows, path, Compression::fast())
}

/// Write `<out>.apa.gz` sorted deterministically by `gene_id` with configurable gzip compression.
pub fn write_apa_gz_with_compression(
    idx: &MmapIndex,
    rows: &[ApaQuantRow],
    path: &Path,
    compression: Compression,
) -> Result<()> {
    let f = File::create(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut gz = GzEncoder::new(BufWriter::with_capacity(256 * 1024, f), compression);
    gz.write_all(
        b"Gene\tGene_Name\tCoord\tStrand\tNum_PAS\tProximal_PAS\tDistal_PAS\tUTR_Span_bp\tPsi_Distal\tPAU_Proximal\tPAU_Distal\tTotal_Reads\tSeg_Reads\tInf_Var\tPAS_Coords\tPAS_PAUs\tAPA_Type\n",
    )?;
    for r in rows {
        let g = &idx.genes()[r.gene_id as usize];
        let gid_str = idx.get_str(g.gene_id);
        let gname_raw = idx.get_str(g.gene_name);
        let gname = if gname_raw.is_empty() { gid_str } else { gname_raw };
        let fmt_f = |v: f64| -> String {
            if v.is_finite() {
                format!("{v:.5}")
            } else {
                "NA".to_owned()
            }
        };
        let seg_str = r
            .seg_reads
            .iter()
            .map(|v| format!("{v:.1}"))
            .collect::<Vec<_>>()
            .join(",");
        let coord_str = r
            .pas_coords
            .iter()
            .map(|c| c.to_string())
            .collect::<Vec<_>>()
            .join(",");
        let pau_str = r
            .pas_paus
            .iter()
            .map(|&v| fmt_f(v))
            .collect::<Vec<_>>()
            .join(",");
        writeln!(
            gz,
            "{gid_str}\t{gname}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{seg_str}\t{:.6}\t{coord_str}\t{pau_str}\t{}",
            r.coord,
            r.strand,
            r.num_pas,
            r.proximal_pas,
            r.distal_pas,
            r.utr_span_bp,
            fmt_f(r.psi_distal),
            fmt_f(r.pau_proximal),
            fmt_f(r.pau_distal),
            r.total_reads,
            r.inf_var,
            r.apa_type.as_str(),
        )?;
    }
    let mut bw = gz.finish()?;
    bw.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_internal_priming_mask_and_sliver_clustering() {
        // 6 consecutive A's triggers mask
        let mut seq = vec![b'C'; 400];
        seq[150..156].copy_from_slice(b"AAAAAA");
        assert!(is_internal_priming_tract(&seq, 150));
        assert!(!is_internal_priming_tract(&seq, 100));

        // 12 A's in 18 bp (non-consecutive) triggers mask
        let mut seq2 = vec![b'G'; 400];
        for i in [0, 1, 2, 4, 5, 6, 8, 9, 10, 12, 13, 14] {
            seq2[200 + i] = b'A';
        }
        assert!(is_internal_priming_tract(&seq2, 200));

        // Sliver clustering (< 100 bp collapsed, distal/highest-score kept, utr_len preserved)
        let clustered = cluster_pas_sites(
            vec![(200, 5.0), (240, 12.0), (260, 3.0), (880, 2.0), (920, 1.0)],
            920,
            100,
        );
        assert_eq!(clustered.as_slice(), &[240, 920]);

        // H1 regression: NMS strictly guarantees adjacent spacing >= min_sep_bp (never 1 bp apart)
        let nms = cluster_pas_sites(
            vec![(900, 1.0), (999, 50.0), (1000, 1.0), (1500, 1.0)],
            1500,
            100,
        );
        assert_eq!(nms.as_slice(), &[999, 1500]);
        for w in nms.windows(2) {
            assert!(w[1] - w[0] >= 100);
        }

        // M10 regression: > 64 PAS candidates retain utr_len + top 63 highest-scoring sites (never skipped)
        let many: Vec<(u32, f64)> = (1..=80).map(|i| (i * 150, i as f64)).collect();
        let capped = cluster_pas_sites(many, 80 * 150, 100);
        assert_eq!(capped.len(), MAX_PAS_PER_GENE);
        assert_eq!(*capped.last().unwrap(), 80 * 150);
    }

    #[test]
    fn test_solve_apa_em_exact_recovery_2pas_and_3pas() {
        // C1 regression (multi-exon gene, upstream_bp = 500 >= D = 250):
        // p = [300, 1000] -> exact 3'-end L = [[300, 0], [300, 700]] (zero shortening bias!)
        let pas_me = [300u32, 1000u32];
        let mat_me = build_apa_eff_len_matrix(&pas_me, 250.0, 500, None);
        assert!((mat_me[0][0] - 300.0).abs() < 1e-9);
        assert!((mat_me[1][0] - 300.0).abs() < 1e-9);
        assert!((mat_me[1][1] - 700.0).abs() < 1e-9);
        // 100% distal -> counts [300, 700] -> Psi_Distal = 1.0 exact
        let (pi_d, psi_d) = solve_apa_em(&[300.0, 700.0], &mat_me, &pas_me, 400);
        assert!((pi_d[1] - 1.0).abs() < 1e-9 && (psi_d - 1.0).abs() < 1e-9);

        // C1 regression (single-exon gene, upstream_bp = 0, D = 250):
        // p = [300, 1000] -> min_end = 250 -> L = [[50, 0], [50, 700]] (zero lengthening bias!)
        let mat_se = build_apa_eff_len_matrix(&pas_me, 250.0, 0, None);
        assert!((mat_se[0][0] - 50.0).abs() < 1e-9);
        assert!((mat_se[1][0] - 50.0).abs() < 1e-9);
        assert!((mat_se[1][1] - 700.0).abs() < 1e-9);
        // 50/50 single-exon mix -> counts [100, 700] -> Psi_Distal = 0.5 exact
        let (pi_se, psi_se) = solve_apa_em(&[100.0, 700.0], &mat_se, &pas_me, 400);
        assert!((pi_se[0] - 0.5).abs() < 1e-9 && (psi_se - 0.5).abs() < 1e-9);

        // C2 regression: pas_sep = 120 <= D/2 (D = 300) never collapses L[1][1] to 1.0!
        let pas_close = [500u32, 620u32];
        let mat_close = build_apa_eff_len_matrix(&pas_close, 300.0, 500, None);
        assert!((mat_close[1][1] - 120.0).abs() < 1e-9);
        // 95% proximal / 5% distal -> expected counts proportional to [500, 6]
        let (pi_cl, psi_cl) = solve_apa_em(&[500.0, 6.0], &mat_close, &pas_close, 400);
        assert!((pi_cl[1] - 0.05).abs() < 1e-6 && (psi_cl - 0.05).abs() < 1e-6);

        // Pure proximal -> Psi_Distal = 0.0
        let (pi0, psi0) = solve_apa_em(&[400.0, 0.0], &mat_me, &pas_me, 400);
        assert!(pi0[1] < 1e-9 && psi0 < 1e-9);

        // 3-PAS: p1=400, p2=900, p3=1400 (midway WUI weight = 0.5)
        let pas3 = [400u32, 900u32, 1400u32];
        let mat3 = build_apa_eff_len_matrix(&pas3, 200.0, 500, None);
        // True pi = [0.2, 0.3, 0.5] -> WUI = 0.2*0 + 0.3*0.5 + 0.5*1.0 = 0.65
        let true_pi = [0.2, 0.3, 0.5];
        let mut c3 = [0.0f64; 3];
        for s in 0..3 {
            for m in s..3 {
                c3[s] += true_pi[m] * mat3[m][s];
            }
        }
        let (est_pi, est_wui) = solve_apa_em(&c3, &mat3, &pas3, 400);
        for m in 0..3 {
            assert!((est_pi[m] - true_pi[m]).abs() < 1e-5, "pi[{m}] mismatch: {est_pi:?}");
        }
        assert!((est_wui - 0.65).abs() < 1e-5, "WUI mismatch: {est_wui}");
    }

    #[test]
    fn test_apa_squarem_k3_k4_interior_convergence_and_fld_short_proximal_regression() {
        use crate::quant::fld::FragLenAccum;

        // H1 regression 1: exact audit counterexample where clamping SQUAREM proposals to 0.0
        // previously permanently zeroed isoform 0 (+0.134 WUI error).
        let pas_ce = [1500u32, 3000u32, 3800u32];
        let mat_ce = build_apa_eff_len_matrix(&pas_ce, 250.0, 500, None);
        let pi_star = [0.2006f64, 0.7100, 0.0894];
        let mut counts_ce = [0.0f64; 3];
        for s in 0..3 {
            for m in s..3 {
                counts_ce[s] += pi_star[m] * mat_ce[m][s];
            }
        }
        let (est_ce, wui_ce) = solve_apa_em(&counts_ce, &mat_ce, &pas_ce, 800);
        let true_wui_ce =
            pi_star[1] * ((3000.0 - 1500.0) / (3800.0 - 1500.0)) + pi_star[2];
        for m in 0..3 {
            assert!(
                (est_ce[m] - pi_star[m]).abs() < 1e-4,
                "H1 regression: pi[{m}] got {:.6}, expected {:.6} (est={est_ce:?})",
                est_ce[m],
                pi_star[m]
            );
        }
        assert!(
            (wui_ce - true_wui_ce).abs() < 1e-4,
            "H1 regression: WUI got {wui_ce:.6}, expected {true_wui_ce:.6}"
        );

        // H1 regression 2: 500 deterministic interior trials across K=3 and K=4 (100% must converge).
        let mut rng = ApaRng::new(0x150A_7E57_CAFE_BABE);
        for trial in 0..500usize {
            let k = if trial < 300 { 3 } else { 4 };
            let mut pas = Vec::with_capacity(k);
            let mut cur = 200u32;
            for _ in 0..k {
                cur += 150 + ((rng.next_u64() % 1800) as u32);
                pas.push(cur);
            }
            let up = (rng.next_u64() % 600) as u32;
            let mat = build_apa_eff_len_matrix(&pas, 250.0, up, None);
            let mut pi_true = vec![0.0f64; k];
            let mut sum_p = 0.0;
            for v in &mut pi_true {
                let u = 0.05 + 0.90 * rng.next_f64();
                *v = u;
                sum_p += u;
            }
            for v in &mut pi_true {
                *v /= sum_p;
            }
            let mut counts = vec![0.0f64; k];
            for s in 0..k {
                for m in s..k {
                    counts[s] += 10.0 * pi_true[m] * mat[m][s];
                }
            }
            let (est, _) = solve_apa_em(&counts, &mat, &pas, 800);
            for m in 0..k {
                assert!(
                    (est[m] - pi_true[m]).abs() < 1e-3,
                    "H1 trial {trial} (K={k}, pas={pas:?}): pi[{m}] est={:.6} vs true={:.6} (all={est:?})",
                    est[m],
                    pi_true[m]
                );
            }
        }

        // H2 regression: single-exon gene (upstream_bp = 0, pas = [200, 1000]) with paired-end FLD
        // (mean 250, sd 40). Column invariance L[1][0] == L[0][0] must hold, and 100% distal with
        // expected short-fragment counts in seg 0 must recover Psi_Distal ~ 1.0 (not collapse to ~0.32!).
        let fld = FragLenAccum::default().finalize(250.0, 40.0);
        let pas_se = [200u32, 1000u32];
        let mat_fld = build_apa_eff_len_matrix(&pas_se, 250.0, 0, Some(&fld));
        assert!(
            (mat_fld[0][0] - mat_fld[1][0]).abs() < 1e-12 && mat_fld[0][0] > 1.0,
            "H2 regression: FLD column invariance broken: {mat_fld:?}"
        );
        let exp_c0 = 1000.0 * mat_fld[1][0] / (mat_fld[1][0] + mat_fld[1][1]);
        let (pi_exact, psi_exact) =
            solve_apa_em(&[exp_c0, 1000.0 - exp_c0], &mat_fld, &pas_se, 400);
        assert!(
            psi_exact >= 0.999 && pi_exact[1] >= 0.999,
            "H2 regression: exact 100% distal expected counts [{exp_c0:.3}, {:.3}] gave Psi_Distal={psi_exact:.5}",
            1000.0 - exp_c0
        );
        let c0_ceil = exp_c0.ceil();
        let (pi_fld, psi_fld) =
            solve_apa_em(&[c0_ceil, 1000.0 - c0_ceil], &mat_fld, &pas_se, 400);
        assert!(
            psi_fld >= 0.90 && pi_fld[1] >= 0.90,
            "H2 regression: short-proximal single-exon 100% distal with {c0_ceil} short reads collapsed to Psi_Distal={psi_fld:.4} (pi={pi_fld:?}, L={mat_fld:?})"
        );
    }

    #[test]
    fn test_end_to_end_quant_apa_pos_neg_strands_and_priming_mask() {
        use crate::index::{build_index_from_files, DecoyMode, IndexBuildConfig};
        use crate::io::{quantify_sample, QuantConfig};
        use crate::seq::revcomp;

        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("g.fa");
        let gtf = dir.path().join("g.gtf");
        let idx_p = dir.path().join("g.lidx");
        let pas_bed = dir.path().join("pas.bed");

        // Build deterministic 6000 bp chromosome without accidental AAAAAA runs
        let mut seq = vec![b'C'; 6000];
        let bases = *b"ACGT";
        let mut x = 0x55AA_1234_9876_FEDC_u64;
        for (i, b) in seq.iter_mut().enumerate() {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let mut ch = bases[((x >> 32) & 3) as usize];
            if i % 3 == 0 && ch == b'A' {
                ch = b'G';
            }
            if i % 3 == 1 && ch == b'T' {
                ch = b'C';
            }
            *b = ch;
        }
        // Inject an AAAAAA internal-priming tract at +strand GPOS offset 800 (1-based genomic 1801..=1806)
        // Terminal exon of GPOS is 1001..=2500 (len 1500); pos_1based = 800 -> genomic 1800, downstream is 1801..=1806.
        seq[1800..1808].copy_from_slice(b"AAAAAAAA");

        let seq_str = String::from_utf8(seq.clone()).unwrap();
        std::fs::write(&fa, format!(">chr1\n{seq_str}\n")).unwrap();

        // GPOS (+): exon1 101..300, terminal exon 1001..2500 (T1 ends at 1500, T2 ends at 2500)
        // GNEG (-): terminal exon 3001..4500, exon1 5001..5200 (T3 ends at 4001 [proximal, len 500], T4 ends at 3001 [distal, len 1500])
        std::fs::write(
            &gtf,
            "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"GPOS\"; gene_name \"PosGene\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t1001\t1500\t.\t+\t.\tgene_id \"GPOS\"; gene_name \"PosGene\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"GPOS\"; gene_name \"PosGene\"; transcript_id \"T2\";\n\
             chr1\tt\texon\t1001\t2500\t.\t+\t.\tgene_id \"GPOS\"; gene_name \"PosGene\"; transcript_id \"T2\";\n\
             chr1\tt\texon\t5001\t5200\t.\t-\t.\tgene_id \"GNEG\"; gene_name \"NegGene\"; transcript_id \"T3\";\n\
             chr1\tt\texon\t4001\t4500\t.\t-\t.\tgene_id \"GNEG\"; gene_name \"NegGene\"; transcript_id \"T3\";\n\
             chr1\tt\texon\t5001\t5200\t.\t-\t.\tgene_id \"GNEG\"; gene_name \"NegGene\"; transcript_id \"T4\";\n\
             chr1\tt\texon\t3001\t4500\t.\t-\t.\tgene_id \"GNEG\"; gene_name \"NegGene\"; transcript_id \"T4\";\n",
        )
        .unwrap();

        // External PolyASite-style BED without 'chr' prefix:
        // - GPOS: real proximal at 1500 (0-based 1499..1500), FAKE priming site at 1800 (1799..1800), distal at 2500
        // - GNEG: real proximal at 4001 (0-based 4000..4001), distal at 3001 (0-based 3000..3001)
        std::fs::write(
            &pas_bed,
            "1\t1499\t1500\tPAS_P1\t100.0\t+\n\
             1\t1799\t1800\tPAS_FAKE_A\t50.0\t+\n\
             1\t2499\t2500\tPAS_P2\t100.0\t+\n\
             1\t4000\t4001\tPAS_N1\t100.0\t-\n\
             1\t3000\t3001\tPAS_N2\t100.0\t-\n",
        )
        .unwrap();

        let icfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa, &gtf, &idx_p, &icfg).unwrap();
        let idx = MmapIndex::open(&idx_p).unwrap();

        // Verify priming mask drops PAS_FAKE_A (leaves 2 PAS for GPOS, 2 PAS for GNEG)
        let apa_cfg = ApaConfig {
            enabled: true,
            pas_bed: Some(pas_bed.clone()),
            min_sep_bp: 100,
            priming_mask: true,
            ..Default::default()
        };
        let apa_idx = build_apa_index(&idx, &apa_cfg).unwrap();
        assert_eq!(apa_idx.genes.len(), 2);
        assert_eq!(apa_idx.masked_priming_pas, 1, "expected exactly 1 priming-masked PAS");
        for g in &apa_idx.genes {
            assert_eq!(g.pas_offsets.as_slice(), &[500, 1500]);
        }

        // Simulate paired-end fragments (frag_len = 200, read_len = 80):
        // - GPOS: pure proximal isoform (T1, UTR len 500 -> fragments starting uniformly in [0..=300]) -> Psi_Distal ~ 0.0
        // - GNEG: pure distal isoform (T4, UTR len 1500 -> fragments starting uniformly in [0..=1300]) -> Psi_Distal ~ 1.0
        let gpos_utr = &seq[1000..2500];
        let gneg_utr = revcomp(&seq[3000..4500]);
        let q80 = "I".repeat(80);
        let mut r1 = String::new();
        let mut r2 = String::new();
        let mut rid = 0usize;
        for s in (0..=300).step_by(3) {
            let m5 = std::str::from_utf8(&gpos_utr[s..s + 80]).unwrap();
            let m3_rc = String::from_utf8(revcomp(&gpos_utr[s + 120..s + 200])).unwrap();
            r1.push_str(&format!("@p{rid}\n{m5}\n+\n{q80}\n"));
            r2.push_str(&format!("@p{rid}\n{m3_rc}\n+\n{q80}\n"));
            rid += 1;
        }
        for s in (0..=1300).step_by(5) {
            let m5 = std::str::from_utf8(&gneg_utr[s..s + 80]).unwrap();
            let m3_rc = String::from_utf8(revcomp(&gneg_utr[s + 120..s + 200])).unwrap();
            r1.push_str(&format!("@n{rid}\n{m5}\n+\n{q80}\n"));
            r2.push_str(&format!("@n{rid}\n{m3_rc}\n+\n{q80}\n"));
            rid += 1;
        }
        let fq1 = dir.path().join("r1.fq");
        let fq2 = dir.path().join("r2.fq");
        std::fs::write(&fq1, r1).unwrap();
        std::fs::write(&fq2, r2).unwrap();

        let out_pref = dir.path().join("samp");
        let qcfg = QuantConfig {
            r1: fq1,
            r2: Some(fq2),
            out_prefix: out_pref.clone(),
            apa: apa_cfg,
            ..Default::default()
        };
        let sum = quantify_sample(&idx, &qcfg).unwrap();
        assert_eq!(sum.num_apa_genes, 2);

        let apa_path = dir.path().join("samp.apa.gz");
        assert!(apa_path.exists());
        let gz = MultiGzDecoder::new(File::open(&apa_path).unwrap());
        let lines: Vec<String> = BufReader::new(gz).lines().map(|l| l.unwrap()).collect();
        assert_eq!(lines.len(), 3);
        let mut saw_pos = false;
        let mut saw_neg = false;
        for line in &lines[1..] {
            let cols: Vec<&str> = line.split('\t').collect();
            assert_eq!(cols.len(), 17);
            let psi: f64 = cols[8].parse().unwrap();
            let tot: f64 = cols[11].parse().unwrap();
            let iv: f64 = cols[13].parse().unwrap();
            assert!(tot >= 90.0 && iv.is_finite() && iv >= 0.0);
            if cols[0] == "GPOS" {
                saw_pos = true;
                assert_eq!(cols[3], "+");
                assert_eq!(cols[5], "1500");
                assert_eq!(cols[6], "2500");
                assert!(psi < 0.05, "expected GPOS Psi_Distal ~ 0.0, got {psi}");
            } else if cols[0] == "GNEG" {
                saw_neg = true;
                assert_eq!(cols[3], "-");
                assert_eq!(cols[5], "4001");
                assert_eq!(cols[6], "3001");
                assert!(psi > 0.90, "expected GNEG Psi_Distal ~ 1.0, got {psi}");
            }
        }
        assert!(saw_pos && saw_neg);
    }

    #[test]
    fn test_apa_c1_multi_exon_upstream_clipping_and_c2_close_pas_end_to_end() {
        use crate::index::{build_index_from_files, DecoyMode, IndexBuildConfig};
        use crate::io::{quantify_sample, QuantConfig};
        use crate::seq::revcomp;

        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("g.fa");
        let gtf = dir.path().join("g.gtf");
        let idx_p = dir.path().join("g.lidx");

        let mut seq = vec![b'C'; 4000];
        let bases = *b"ACGT";
        let mut x = 0xCAFE_BABE_1122_3344_u64;
        for (i, b) in seq.iter_mut().enumerate() {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let mut ch = bases[((x >> 32) & 3) as usize];
            if i % 3 == 0 && ch == b'A' {
                ch = b'G';
            }
            *b = ch;
        }
        let seq_str = String::from_utf8(seq.clone()).unwrap();
        std::fs::write(&fa, format!(">chr1\n{seq_str}\n")).unwrap();
        // Multi-exon gene G_ME: E1 = 101..600 (500 bp upstream!), terminal exon = 1001..2000 (1000 bp)
        //   T1 ends at 1300 (p1=300), T2 ends at 2000 (p2=1000) -> exact audit C1 counterexample!
        // Multi-exon gene G_CL: E1 = 2201..2700 (500 bp upstream!), terminal exon = 3001..3620 (620 bp)
        //   T3 ends at 3500 (p1=500), T4 ends at 3620 (p2=620, sep=120 <= D/2=125) -> exact audit C2 counterexample!
        std::fs::write(
            &gtf,
            "chr1\tt\texon\t101\t600\t.\t+\t.\tgene_id \"G_ME\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t1001\t1300\t.\t+\t.\tgene_id \"G_ME\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t101\t600\t.\t+\t.\tgene_id \"G_ME\"; transcript_id \"T2\";\n\
             chr1\tt\texon\t1001\t2000\t.\t+\t.\tgene_id \"G_ME\"; transcript_id \"T2\";\n\
             chr1\tt\texon\t2201\t2700\t.\t+\t.\tgene_id \"G_CL\"; transcript_id \"T3\";\n\
             chr1\tt\texon\t3001\t3500\t.\t+\t.\tgene_id \"G_CL\"; transcript_id \"T3\";\n\
             chr1\tt\texon\t2201\t2700\t.\t+\t.\tgene_id \"G_CL\"; transcript_id \"T4\";\n\
             chr1\tt\texon\t3001\t3620\t.\t+\t.\tgene_id \"G_CL\"; transcript_id \"T4\";\n",
        )
        .unwrap();

        let icfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa, &gtf, &idx_p, &icfg).unwrap();
        let idx = MmapIndex::open(&idx_p).unwrap();

        // Simulate uniform paired-end fragments (D=250, read_len=80) across the FULL spliced transcript
        // (including fragments whose 5' mate starts in E1 and 3' mate lands in terminal exon!):
        // - G_ME: 100% distal T2 (len 1500) -> MUST recover Psi_Distal >= 0.95 (old midpoint bug gave 0.58!)
        // - G_CL: 95% proximal T3 (len 1000) / 5% distal T4 (len 1120) -> MUST recover Psi_Distal <= 0.12 (old bug gave 0.92!)
        let tx_me_dist = format!("{}{}", &seq_str[100..600], &seq_str[1000..2000]);
        let tx_cl_prox = format!("{}{}", &seq_str[2200..2700], &seq_str[3000..3500]);
        let tx_cl_dist = format!("{}{}", &seq_str[2200..2700], &seq_str[3000..3620]);

        let q80 = "I".repeat(80);
        let mut r1 = String::new();
        let mut r2 = String::new();
        let mut rid = 0usize;
        for s in (0..=tx_me_dist.len() - 250).step_by(5) {
            let m5 = &tx_me_dist[s..s + 80];
            let m3_rc = String::from_utf8(revcomp(&tx_me_dist.as_bytes()[s + 170..s + 250])).unwrap();
            r1.push_str(&format!("@me{rid}\n{m5}\n+\n{q80}\n"));
            r2.push_str(&format!("@me{rid}\n{m3_rc}\n+\n{q80}\n"));
            rid += 1;
        }
        // G_CL: 19x proximal (every 2 bp -> ~375 frags) + 1x distal (every 38 bp -> ~23 frags) => ~5% distal
        for s in (0..=tx_cl_prox.len() - 250).step_by(2) {
            let m5 = &tx_cl_prox[s..s + 80];
            let m3_rc = String::from_utf8(revcomp(&tx_cl_prox.as_bytes()[s + 170..s + 250])).unwrap();
            r1.push_str(&format!("@clp{rid}\n{m5}\n+\n{q80}\n"));
            r2.push_str(&format!("@clp{rid}\n{m3_rc}\n+\n{q80}\n"));
            rid += 1;
        }
        for s in (0..=tx_cl_dist.len() - 250).step_by(38) {
            let m5 = &tx_cl_dist[s..s + 80];
            let m3_rc = String::from_utf8(revcomp(&tx_cl_dist.as_bytes()[s + 170..s + 250])).unwrap();
            r1.push_str(&format!("@cld{rid}\n{m5}\n+\n{q80}\n"));
            r2.push_str(&format!("@cld{rid}\n{m3_rc}\n+\n{q80}\n"));
            rid += 1;
        }
        let fq1 = dir.path().join("r1.fq");
        let fq2 = dir.path().join("r2.fq");
        std::fs::write(&fq1, r1).unwrap();
        std::fs::write(&fq2, r2).unwrap();

        let qcfg = QuantConfig {
            r1: fq1,
            r2: Some(fq2),
            out_prefix: dir.path().join("out"),
            apa: ApaConfig {
                enabled: true,
                ..Default::default()
            },
            ..Default::default()
        };
        quantify_sample(&idx, &qcfg).unwrap();
        let gz = MultiGzDecoder::new(File::open(dir.path().join("out.apa.gz")).unwrap());
        let lines: Vec<String> = BufReader::new(gz).lines().map(|l| l.unwrap()).collect();
        for line in &lines[1..] {
            let cols: Vec<&str> = line.split('\t').collect();
            let psi: f64 = cols[8].parse().unwrap();
            if cols[0] == "G_ME" {
                assert!(psi >= 0.95, "C1 regression: 100% distal multi-exon gene biased to Psi_Distal={psi}");
            } else if cols[0] == "G_CL" {
                assert!(psi <= 0.12, "C2 regression: 95/5 close-PAS gene inflated to Psi_Distal={psi}");
            }
        }
    }

    #[test]
    fn test_apa_end_profile_bias_matrix_and_em_exact_recovery() {
        // 1. Low-depth accumulator returns None (preserving flat default in small synthetic runs)
        let mut acc = ApaEndProfileAccum::default();
        acc.observe(10, 50.0);
        assert!(acc.finalize().is_none());

        // 2. Sufficient calibration depth produces plateau-normalized 3'-end decay curve
        let mut acc = ApaEndProfileAccum::default();
        for b in 0..APA_END_BINS {
            let d3 = (b as u32) * APA_END_BIN_BP + 5;
            let rate = if b < 12 { 0.25 + 0.75 * (b as f64 / 12.0) } else { 1.0 };
            acc.observe(d3, 100.0 * rate);
        }
        let prof = acc.finalize().expect("expected fitted ApaEndProfile");
        assert!(prof.weights[0] < 0.5, "expected 3'-end dropoff near cleavage, got {}", prof.weights[0]);
        assert!((prof.weights[25] - 1.0).abs() < 0.05, "expected interior plateau ~1.0, got {}", prof.weights[25]);

        // 3. Flat all-1.0 profile must match end_profile=None to machine precision
        let flat = ApaEndProfile {
            weights: [1.0f64; APA_END_BINS],
            cal_reads: 10_000.0,
        };
        let pas3 = [300u32, 750, 1400];
        let m_none = build_apa_eff_len_matrix(&pas3, 250.0, 500, None);
        let m_flat = build_apa_eff_len_matrix_with_bias(&pas3, 250.0, 500, None, Some(&flat), None);
        for m in 0..3 {
            for s in 0..=m {
                assert!((m_none[m][s] - m_flat[m][s]).abs() < 1e-11);
            }
        }

        // 4. Non-uniform 3'-end decay + segment GC bias: both K=2 (closed-form KKT) and K=3 (SQUAREM)
        //    must recover exact ground-truth PAUs when counts follow the biased effective-length matrix.
        let pas2 = [300u32, 550];
        let seg_bias2 = [0.75f64, 1.40];
        let m2 = build_apa_eff_len_matrix_with_bias(&pas2, 250.0, 500, None, Some(&prof), Some(&seg_bias2));
        // Isoform 0 ends at 300 (3'-drop inside seg 0), isoform 1 ends at 550 (further from seg 0 -> m2[1][0] > m2[0][0])
        assert!(m2[1][0] > m2[0][0], "expected isoform-dependent 3'-dropoff: m2={m2:?}");
        let true2 = [0.65f64, 0.35];
        let c2 = [
            100.0 * (true2[0] * m2[0][0] + true2[1] * m2[1][0]),
            100.0 * (true2[1] * m2[1][1]),
        ];
        let (est2, psi2) = solve_apa_em(&c2, &m2, &pas2, 400);
        assert!((est2[1] - 0.35).abs() < 1e-6 && (psi2 - 0.35).abs() < 1e-6);

        let seg_bias3 = [0.80f64, 1.25, 0.65];
        let m3 = build_apa_eff_len_matrix_with_bias(&pas3, 250.0, 500, None, Some(&prof), Some(&seg_bias3));
        let true3 = [0.25f64, 0.45, 0.30];
        let mut c3 = [0.0f64; 3];
        for s in 0..3 {
            for m in s..3 {
                c3[s] += 50.0 * true3[m] * m3[m][s];
            }
        }
        let (est3, _) = solve_apa_em(&c3, &m3, &pas3, 800);
        for m in 0..3 {
            assert!((est3[m] - true3[m]).abs() < 1e-4, "K=3 biased recovery mismatch: {est3:?}");
        }
    }

    #[test]
    fn test_csg_terminal_exon_recovers_hidden_utr_and_guards_retained_intron() {
        use crate::index::{build_index_from_files, DecoyMode, IndexBuildConfig};

        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("g.fa");
        let gtf = dir.path().join("g.gtf");
        let idx_p = dir.path().join("g.lidx");

        let mut seq = vec![b'C'; 7000];
        let bases = *b"ACGT";
        let mut x = 0x1234_5678_9ABC_DEF0_u64;
        for (i, b) in seq.iter_mut().enumerate() {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let mut ch = bases[((x >> 32) & 3) as usize];
            if i % 3 == 0 && ch == b'A' {
                ch = b'G';
            }
            *b = ch;
        }
        std::fs::write(&fa, format!(">chr1\n{}\n", String::from_utf8(seq).unwrap())).unwrap();

        // G_HIDDEN_AL: Composite 3'-end locus (2 tandem PASs at 1500, 2500 on exon 1001..2500
        //              PLUS exclusive downstream ALE exon 3501..3650 ending at 3650).
        // G_RETAINED_INTRON: Pure TUTR 2-PAS 3'-UTR at 4501..6000 (T4 ends 5000, T5 ends 6000),
        //                    with a retained-intron isoform T6 spanning 4001..6000 across the last intron.
        //                    Must NOT fuse penultimate CDS (4001..4200) + intron into the 3'-UTR!
        // G_PURE_ALE: Pure mutually exclusive ALE (T7 ends at 6250 on exon 6101..6250,
        //             T8 skips 6101..6250 and ends at 6700 on exon 6501..6700).
        std::fs::write(
            &gtf,
            "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_HIDDEN_AL\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t1001\t1500\t.\t+\t.\tgene_id \"G_HIDDEN_AL\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_HIDDEN_AL\"; transcript_id \"T2\";\n\
             chr1\tt\texon\t1001\t2500\t.\t+\t.\tgene_id \"G_HIDDEN_AL\"; transcript_id \"T2\";\n\
             chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_HIDDEN_AL\"; transcript_id \"T3\";\n\
             chr1\tt\texon\t3501\t3650\t.\t+\t.\tgene_id \"G_HIDDEN_AL\"; transcript_id \"T3\";\n\
             chr1\tt\texon\t4001\t4200\t.\t+\t.\tgene_id \"G_RETAINED_INTRON\"; transcript_id \"T4\";\n\
             chr1\tt\texon\t4501\t5000\t.\t+\t.\tgene_id \"G_RETAINED_INTRON\"; transcript_id \"T4\";\n\
             chr1\tt\texon\t4001\t4200\t.\t+\t.\tgene_id \"G_RETAINED_INTRON\"; transcript_id \"T5\";\n\
             chr1\tt\texon\t4501\t6000\t.\t+\t.\tgene_id \"G_RETAINED_INTRON\"; transcript_id \"T5\";\n\
             chr1\tt\texon\t4001\t6000\t.\t+\t.\tgene_id \"G_RETAINED_INTRON\"; transcript_id \"T6\";\n\
             chr1\tt\texon\t5901\t6050\t.\t+\t.\tgene_id \"G_PURE_ALE\"; transcript_id \"T7\";\n\
             chr1\tt\texon\t6101\t6250\t.\t+\t.\tgene_id \"G_PURE_ALE\"; transcript_id \"T7\";\n\
             chr1\tt\texon\t5901\t6050\t.\t+\t.\tgene_id \"G_PURE_ALE\"; transcript_id \"T8\";\n\
             chr1\tt\texon\t6501\t6700\t.\t+\t.\tgene_id \"G_PURE_ALE\"; transcript_id \"T8\";\n",
        )
        .unwrap();

        let icfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa, &gtf, &idx_p, &icfg).unwrap();
        let idx = MmapIndex::open(&idx_p).unwrap();

        let apa_idx = build_apa_index(
            &idx,
            &ApaConfig {
                enabled: true,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(apa_idx.genes.len(), 3, "Composite, TUTR+RI, and pure ALE genes must all be indexed");
        for g in &apa_idx.genes {
            let gid_str = idx.get_str(idx.genes()[g.gene_id as usize].gene_id);
            if gid_str == "G_HIDDEN_AL" {
                assert_eq!(g.apa_type, ApaType::Composite);
                assert_eq!(g.blocks.len(), 2);
                assert_eq!(g.pas_genomic.as_slice(), &[1500, 2500, 3650]);
            } else if gid_str == "G_RETAINED_INTRON" {
                assert_eq!(g.apa_type, ApaType::Tutr);
                assert_eq!((g.utr_genomic_start, g.utr_genomic_end), (4501, 6000));
                assert_eq!(g.pas_genomic.as_slice(), &[5000, 6000]);
            } else if gid_str == "G_PURE_ALE" {
                assert_eq!(g.apa_type, ApaType::Ale);
                assert_eq!(g.blocks.len(), 2);
                assert_eq!(g.pas_genomic.as_slice(), &[6250, 6700]);
            } else {
                panic!("unexpected gene {gid_str}");
            }
        }
    }

    #[test]
    fn test_apa_audit_fixes_qh1_qh2_qm1_qm2_ql2() {
        use crate::index::{build_index_from_files, DecoyMode, IndexBuildConfig};
        use crate::quant::bias::BiasModel;

        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("g.fa");
        let gtf = dir.path().join("g.gtf");
        let bed = dir.path().join("pas.bed");
        let idx_p = dir.path().join("g.lidx");

        // Build a synthetic chr1 with:
        // - G_QH1: 2 exclusive terminal blocks (1001..2500 and 3001..3300). BED has 2 sites ONLY in block 0.
        //   Q-H1 fix: block 1 has 0 BED hits -> must remain pure Tutr (not phantom Composite).
        // - G_QM1: single 1500 bp terminal exon (4001..5500, single tx end) with a low-score proximal BED site at 4600
        //   (filtered by min_pas_score = 5.0) and high-score distal at 5500.
        //   Q-M1 fix: must NOT enter single_pas_cal because a proximal BED site exists in the atlas.
        // - G_QH2: 400 bp terminal exon (6001..6400) where seg 0 (6001..6200) is all 'A' (6-mer AAAAAA, rc TTTTTT)
        //   and seg 1 (6201..6400) is all 'C' (6-mer CCCCCC, rc GGGGGG).
        let mut seq = vec![b'G'; 7000];
        let bases = *b"CGT";
        let mut x = 0xCAFE_BABE_1234_5678_u64;
        for b in &mut seq[0..6000] {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            *b = bases[((x >> 32) % 3) as usize];
        }
        for b in &mut seq[6000..6200] {
            *b = b'A';
        }
        for b in &mut seq[6200..6400] {
            *b = b'C';
        }
        std::fs::write(&fa, format!(">chr1\n{}\n", String::from_utf8(seq).unwrap())).unwrap();

        std::fs::write(
            &gtf,
            "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_QH1\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t1001\t2500\t.\t+\t.\tgene_id \"G_QH1\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_QH1\"; transcript_id \"T2\";\n\
             chr1\tt\texon\t3001\t3300\t.\t+\t.\tgene_id \"G_QH1\"; transcript_id \"T2\";\n\
             chr1\tt\texon\t3501\t3800\t.\t+\t.\tgene_id \"G_QM1\"; transcript_id \"T3\";\n\
             chr1\tt\texon\t4001\t5500\t.\t+\t.\tgene_id \"G_QM1\"; transcript_id \"T3\";\n\
             chr1\tt\texon\t5601\t5900\t.\t+\t.\tgene_id \"G_QH2\"; transcript_id \"T4\";\n\
             chr1\tt\texon\t6001\t6200\t.\t+\t.\tgene_id \"G_QH2\"; transcript_id \"T4\";\n\
             chr1\tt\texon\t5601\t5900\t.\t+\t.\tgene_id \"G_QH2\"; transcript_id \"T5\";\n\
             chr1\tt\texon\t6001\t6400\t.\t+\t.\tgene_id \"G_QH2\"; transcript_id \"T5\";\n",
        )
        .unwrap();
        std::fs::write(
            &bed,
            "chr1\t1499\t1500\tp1\t10.0\t+\n\
             chr1\t2499\t2500\tp2\t20.0\t+\n\
             chr1\t4599\t4600\tp_low\t1.0\t+\n\
             chr1\t5499\t5500\tp_hi\t20.0\t+\n\
             chr1\t6199\t6200\tp_a\t10.0\t+\n\
             chr1\t6399\t6400\tp_c\t10.0\t+\n",
        )
        .unwrap();

        let icfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa, &gtf, &idx_p, &icfg).unwrap();
        let idx = MmapIndex::open(&idx_p).unwrap();

        let apa_idx = build_apa_index(
            &idx,
            &ApaConfig {
                enabled: true,
                pas_bed: Some(bed),
                min_pas_score: 5.0,
                priming_mask: false,
                ..Default::default()
            },
        )
        .unwrap();

        // Q-H1: G_QH1 must be pure Tutr with 1 block (block 1 had 0 BED hits -> excluded)
        let g_qh1 = apa_idx
            .genes
            .iter()
            .find(|g| idx.get_str(idx.genes()[g.gene_id as usize].gene_id) == "G_QH1")
            .expect("G_QH1 must be indexed");
        assert_eq!(g_qh1.apa_type, ApaType::Tutr);
        assert_eq!(g_qh1.blocks.len(), 1);
        assert_eq!(g_qh1.pas_genomic.as_slice(), &[1500, 2500]);

        // Q-M1: G_QM1 must NOT enter single_pas_cal despite its proximal BED site failing min_pas_score
        assert!(
            apa_idx.single_pas_cal.is_empty(),
            "Q-M1 regression: filtered proximal BED PAS gene leaked into single_pas_cal"
        );

        // Q-H2 + Q-L2: Strand-aware hexamer lookup + safe_inv guard for zero/NaN weights
        let g_qh2 = apa_idx
            .genes
            .iter()
            .find(|g| idx.get_str(idx.genes()[g.gene_id as usize].gene_id) == "G_QH2")
            .expect("G_QH2 must be indexed");
        let mut bm = BiasModel::default();
        // AAAAAA = 0x000 (0), TTTTTT = 0xFFF (4095); CCCCCC = 0x555 (1365), GGGGGG = 0xAAA (2730)
        bm.primer_weight[0] = 0.5; // sense AAAAAA capture rate = 2.0
        bm.primer_weight[4095] = 2.0; // antisense TTTTTT capture rate = 0.5
        bm.primer_weight[1365] = 0.0; // Q-L2 guard: 0.0 must safely become 1.0
        bm.gc_weight[0] = f64::NAN; // Q-L2 guard: NaN must safely become 1.0

        let r_sense = compute_block_bias_rates(&idx, g_qh2.gene_id, &g_qh2.blocks[0], &bm, ApaHexamerStrand::Sense)
            .unwrap();
        let r_anti = compute_block_bias_rates(&idx, g_qh2.gene_id, &g_qh2.blocks[0], &bm, ApaHexamerStrand::Antisense)
            .unwrap();
        let r_both = compute_block_bias_rates(&idx, g_qh2.gene_id, &g_qh2.blocks[0], &bm, ApaHexamerStrand::Both)
            .unwrap();
        assert!((r_sense[0] - 2.0).abs() < 1e-6, "Sense rate mismatch: {r_sense:?}");
        assert!((r_anti[0] - 0.5).abs() < 1e-6, "Antisense rate mismatch: {r_anti:?}");
        assert!((r_both[0] - 1.25).abs() < 1e-6, "Both rate mismatch: {r_both:?}");
        assert!((r_sense[1] - 1.0).abs() < 1e-6, "Q-L2 zero-weight guard failed: {r_sense:?}");

        // Q-M2: SQUAREM must handle an inactive 0-read ALE block cleanly while accelerating active blocks
        let mut mat = vec![vec![0.0f64; 3]; 3];
        mat[0][0] = 200.0;
        mat[1][1] = 200.0;
        mat[2][1] = 200.0;
        mat[2][2] = 300.0;
        let pas = [200u32, 400, 700];
        // Block 0 = 0 reads; Block 1 (seg 1,2) has true pi = [0.0, 0.4, 0.6]
        let counts = [0.0, 0.4 * 200.0 + 0.6 * 200.0, 0.6 * 300.0];
        let (pi, _) = solve_apa_em(&counts, &mat, &pas, 400);
        assert!(pi[0] < 1e-9 && (pi[1] - 0.4).abs() < 1e-4 && (pi[2] - 0.6).abs() < 1e-4, "Q-M2 mismatch: {pi:?}");
    }

    #[test]
    fn test_apa_batch_d_donor_readthrough_exclusion_and_adaptive_bed_pruning() {
        use crate::index::{build_index_from_files, DecoyMode, IndexBuildConfig};

        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("g.fa");
        let gtf = dir.path().join("g.gtf");
        let bed = dir.path().join("pas.bed");
        let idx_p = dir.path().join("g.lidx");

        let mut seq = vec![b'C'; 9000];
        let bases = *b"CGT";
        let mut x = 0x1357_2468_ABCD_EF01_u64;
        for b in &mut seq {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            *b = bases[((x >> 32) % 3) as usize];
        }
        std::fs::write(&fa, format!(">chr1\n{}\n", String::from_utf8(seq).unwrap())).unwrap();

        // G_IPA (D1): T1 ends in an intronic readthrough tail (501..1200) whose 5' exon (501..650)
        //   is an internal CDS exon of canonical T2 (501..650 -> 2001..3500).
        //   D1 must reject the shared-5'-exon donor-readthrough block and keep pure TUTR (2001..3500)!
        // G_HI (D2): High-expression TUTR (4001..5500) with junk BED site 0.005 TPM at 4200,
        //   real proximal 50.0 at 4700, real distal 20.0 at 5500. Adaptive min = min(0.5, 0.1) = 0.1
        //   must prune 0.005 while keeping 50.0 and 20.0!
        // G_LO (D2): Low-expression TUTR (6001..7500) with real sites 0.02 at 6600 and 0.05 at 7500.
        //   Adaptive min = 0.0005 must KEEP BOTH sites!
        std::fs::write(
            &gtf,
            "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_IPA\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t501\t1200\t.\t+\t.\tgene_id \"G_IPA\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_IPA\"; transcript_id \"T2\";\n\
             chr1\tt\texon\t501\t650\t.\t+\t.\tgene_id \"G_IPA\"; transcript_id \"T2\";\n\
             chr1\tt\texon\t2001\t3500\t.\t+\t.\tgene_id \"G_IPA\"; transcript_id \"T2\";\n\
             chr1\tt\texon\t3601\t3800\t.\t+\t.\tgene_id \"G_HI\"; transcript_id \"T3\";\n\
             chr1\tt\texon\t4001\t5500\t.\t+\t.\tgene_id \"G_HI\"; transcript_id \"T3\";\n\
             chr1\tt\texon\t5601\t5800\t.\t+\t.\tgene_id \"G_LO\"; transcript_id \"T4\";\n\
             chr1\tt\texon\t6001\t7500\t.\t+\t.\tgene_id \"G_LO\"; transcript_id \"T4\";\n",
        )
        .unwrap();
        std::fs::write(
            &bed,
            "chr1\t999\t1000\tipa\t1.0\t+\n\
             chr1\t2599\t2600\tp1\t10.0\t+\n\
             chr1\t3499\t3500\tp2\t20.0\t+\n\
             chr1\t4199\t4200\tjunk\t0.005\t+\n\
             chr1\t4699\t4700\treal1\t50.0\t+\n\
             chr1\t5499\t5500\treal2\t20.0\t+\n\
             chr1\t6599\t6600\tlo1\t0.02\t+\n\
             chr1\t7499\t7500\tlo2\t0.05\t+\n",
        )
        .unwrap();

        let icfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa, &gtf, &idx_p, &icfg).unwrap();
        let idx = MmapIndex::open(&idx_p).unwrap();

        let apa_idx = build_apa_index(
            &idx,
            &ApaConfig {
                enabled: true,
                pas_bed: Some(bed),
                min_pas_score: 0.0,
                priming_mask: false,
                ..Default::default()
            },
        )
        .unwrap();

        let find = |name: &str| {
            apa_idx
                .genes
                .iter()
                .find(|g| idx.get_str(idx.genes()[g.gene_id as usize].gene_id) == name)
                .unwrap_or_else(|| panic!("{name} missing from ApaIndex"))
        };

        let g_ipa = find("G_IPA");
        assert_eq!(g_ipa.apa_type, ApaType::Tutr, "D1: donor-readthrough tail must not form Composite");
        assert_eq!(g_ipa.blocks.len(), 1);
        assert_eq!(g_ipa.pas_genomic.as_slice(), &[2600, 3500]);

        let g_hi = find("G_HI");
        assert_eq!(g_hi.pas_genomic.as_slice(), &[4700, 5500], "D2: 0.005 TPM trace site must be pruned");

        let g_lo = find("G_LO");
        assert_eq!(g_lo.pas_genomic.as_slice(), &[6600, 7500], "D2: low-expression gene sites must be preserved");
    }

    #[test]
    fn test_apa_audit2_h2_interior_rr_m4_m5_m6_m7_and_bed_hardening() {
        use crate::index::{build_index_from_files, DecoyMode, IndexBuildConfig};

        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("g.fa");
        let gtf = dir.path().join("g.gtf");
        let bed = dir.path().join("pas.bed");
        let idx_p = dir.path().join("g.lidx");

        let mut seq = vec![b'C'; 9000];
        let bases = *b"CGT";
        let mut x = 0x55AA_33CC_7788_1122_u64;
        for b in &mut seq {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            *b = bases[((x >> 32) % 3) as usize];
        }
        // Place genomic A-rich priming tract right downstream of 1-based 4300 (0-based 4300..4312)
        seq[4300..4312].copy_from_slice(b"AAAAAAAAAAAA");
        std::fs::write(&fa, format!(">chr1\n{}\n", String::from_utf8(seq).unwrap())).unwrap();

        // G_A3SS (H2): terminal exon 1001..2500 has an interior purely exonic A3SS (`RR`) at 1401
        //   (T1 uses 1001..2500, T2 splices into 1401..2500, T3 uses 1001..1800).
        //   H2 fix: must stay ONE intact Tutr block 1001..2500 (NOT split at 1401!).
        // G_M4M5 (M4+M5): terminal exon 4001..5500 has a high-scoring priming artifact at 4300 (100.0),
        //   plus real proximal candidates at 4500 (score 0.08) and 4540 (score 0.002, within 100 bp),
        //   and distal at 5500 (0.05). M5 must ignore 100.0 priming artifact before computing gene_max_score,
        //   and M4 (.max(1e-12)) must let 4500 (0.08) beat 4540 (0.002) in NMS!
        // G_M6 (M6): 1500 bp terminal exon 6001..7500 with two tx ends separated by 250 bp (7250 & 7500).
        //   With min_sep_bp = 400, G_M6 must NOT enter single_pas_cal!
        std::fs::write(
            &gtf,
            "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_A3SS\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t1001\t2500\t.\t+\t.\tgene_id \"G_A3SS\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_A3SS\"; transcript_id \"T2\";\n\
             chr1\tt\texon\t1401\t2500\t.\t+\t.\tgene_id \"G_A3SS\"; transcript_id \"T2\";\n\
             chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_A3SS\"; transcript_id \"T3\";\n\
             chr1\tt\texon\t1001\t1800\t.\t+\t.\tgene_id \"G_A3SS\"; transcript_id \"T3\";\n\
             chr1\tt\texon\t3501\t3800\t.\t+\t.\tgene_id \"G_M4M5\"; transcript_id \"T4\";\n\
             chr1\tt\texon\t4001\t5500\t.\t+\t.\tgene_id \"G_M4M5\"; transcript_id \"T4\";\n\
             chr1\tt\texon\t5601\t5850\t.\t+\t.\tgene_id \"G_M6\"; transcript_id \"T5\";\n\
             chr1\tt\texon\t6001\t7250\t.\t+\t.\tgene_id \"G_M6\"; transcript_id \"T5\";\n\
             chr1\tt\texon\t5601\t5850\t.\t+\t.\tgene_id \"G_M6\"; transcript_id \"T6\";\n\
             chr1\tt\texon\t6001\t7500\t.\t+\t.\tgene_id \"G_M6\"; transcript_id \"T6\";\n",
        )
        .unwrap();
        // Include UTF-8 BOM and colon-containing name `chr1:4500:+` to test parse_pas_bed hardening too
        std::fs::write(
            &bed,
            "\u{FEFF}chr1\t4299\t4300\tchr1:4300:+\t100.0\t+\n\
             chr1\t4495\t4505\tchr1:4500:+\t0.08\t+\n\
             chr1\t4539\t4540\tchr1:4540:+\t0.002\t+\n\
             chr1\t5499\t5500\tchr1:5500:+\t0.05\t+\n",
        )
        .unwrap();

        let icfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa, &gtf, &idx_p, &icfg).unwrap();
        let idx = MmapIndex::open(&idx_p).unwrap();

        // H2 + M6 in GTF-only mode with large min_sep_bp=400
        let apa_gtf = build_apa_index(
            &idx,
            &ApaConfig {
                enabled: true,
                min_sep_bp: 400,
                ..Default::default()
            },
        )
        .unwrap();
        let g_a3ss = apa_gtf
            .genes
            .iter()
            .find(|g| idx.get_str(idx.genes()[g.gene_id as usize].gene_id) == "G_A3SS")
            .expect("H2: G_A3SS must be indexed as intact TUTR");
        assert_eq!(g_a3ss.apa_type, ApaType::Tutr);
        assert_eq!((g_a3ss.utr_genomic_start, g_a3ss.utr_genomic_end), (1001, 2500));
        assert_eq!(g_a3ss.pas_genomic.as_slice(), &[1800, 2500]);
        let g_m6_gid = (0..idx.genes().len() as u32)
            .find(|&gid| idx.get_str(idx.genes()[gid as usize].gene_id) == "G_M6")
            .unwrap();
        let g_m4m5_gid = (0..idx.genes().len() as u32)
            .find(|&gid| idx.get_str(idx.genes()[gid as usize].gene_id) == "G_M4M5")
            .unwrap();
        assert!(
            apa_gtf.get_single_pas_cal(g_m6_gid).is_none(),
            "M6: 250 bp 2-PAS exon G_M6 leaked into single_pas_cal under min_sep_bp=400"
        );
        assert!(
            apa_gtf.get_single_pas_cal(g_m4m5_gid).is_some(),
            "true single-PAS calibration exon G_M4M5 should remain eligible in GTF-only mode"
        );

        // M4 + M5 in --pas mode with priming_mask = true
        let apa_pas = build_apa_index(
            &idx,
            &ApaConfig {
                enabled: true,
                pas_bed: Some(bed.clone()),
                priming_mask: true,
                ..Default::default()
            },
        )
        .unwrap();
        let g_m4m5 = apa_pas
            .genes
            .iter()
            .find(|g| idx.get_str(idx.genes()[g.gene_id as usize].gene_id) == "G_M4M5")
            .expect("M5: high-scoring priming artifact must not prune real 0.08/0.05 sites");
        assert_eq!(
            g_m4m5.pas_genomic.as_slice(),
            &[4500, 5500],
            "M4: 0.08 site at 4500 must win NMS over 0.002 site at 4540"
        );

        // M7: Non-finite/negative/mismatched inputs to solve_apa_em & estimate_apa_inf_var
        let l2 = vec![vec![200.0, 0.0], vec![200.0, 300.0]];
        let (_, psi_nan) = solve_apa_em(&[f64::NAN, 10.0], &l2, &[200, 500], 50);
        assert!(psi_nan.is_nan(), "M7: NaN count must return NaN Psi_Distal");
        let (_, psi_neg) = solve_apa_em(&[-5.0, 10.0], &l2, &[200, 500], 50);
        assert!(psi_neg.is_nan(), "M7: negative count must return NaN Psi_Distal");
        let (pi_mm, psi_mm) = solve_apa_em(&[10.0], &l2, &[200, 500], 50);
        assert!(pi_mm.is_empty() && psi_mm.is_nan(), "M7: mismatched slice length must not panic");
        assert_eq!(estimate_apa_inf_var(&[f64::INFINITY, 10.0], &l2, &[200, 500], 42, 0), 0.25);
        assert_eq!(estimate_apa_inf_var(&[10.0], &l2, &[200, 500], 42, 0), 0.25);

        // Low parse_pas_bed: colon chrom name + unscored '.' col 5
        let bed2 = dir.path().join("colon.bed");
        std::fs::write(&bed2, "HLA:A\t100\t120\tHLA:A:112:+\t.\t+\n").unwrap();
        let bmap = parse_pas_bed(&bed2).unwrap();
        let sites = &bmap[&("HLA:A".to_owned(), true)];
        assert_eq!(sites.len(), 1);
        assert_eq!(sites[0].cleavage_1based, 112);
        assert_eq!(sites[0].score, 0.0);
    }

    #[test]
    fn test_apa_audit3_ri_plus_interior_rr_and_numeric_guards() {
        use crate::index::{build_index_from_files, DecoyMode, IndexBuildConfig};
        use crate::quant::apa::{build_apa_index, ApaConfig};

        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("ri_rr.fa");
        let gtf = dir.path().join("ri_rr.gtf");
        let lidx = dir.path().join("ri_rr.lidx");
        let mut seq = vec![b'C'; 4000];
        let bases = *b"ACGT";
        let mut x = 0x1234_5678_9ABC_DEF0_u64;
        for b in &mut seq {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            *b = bases[((x >> 32) & 3) as usize];
        }
        std::fs::write(&fa, format!(">chr1\n{}\n", std::str::from_utf8(&seq).unwrap())).unwrap();
        // Gene with BOTH an upstream retained intron (T_RI: 101..1500) AND a 2-PAS terminal exon
        // (T_PROX: 101..300 + 601..1100, T_DIST: 101..300 + 601..2000) AND an interior A3SS RR
        // isoform (T_A3SS: 101..300 + 1301..2000).
        // CSG chain: Node 0 (101..300 SL..LL), Node 1 (301..600 LL..RR retained intron),
        // Node 2 (601..1100 RR..RS), Node 3 (1101..1300 RS..RR), Node 4 (1301..2000 RR..RS).
        // Walking back from Node 4 must cross interior RR at Node 4, stop at Node 2's RR (which
        // closes the retained intron Node 1 LL), and preserve BOTH proximal 1100 and distal 2000!
        std::fs::write(
            &gtf,
            "chr1\tt\texon\t101\t1500\t.\t+\t.\tgene_id \"G_RI_RR\"; transcript_id \"T_RI\";\n\
             chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_RI_RR\"; transcript_id \"T_PROX\";\n\
             chr1\tt\texon\t601\t1100\t.\t+\t.\tgene_id \"G_RI_RR\"; transcript_id \"T_PROX\";\n\
             chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_RI_RR\"; transcript_id \"T_DIST\";\n\
             chr1\tt\texon\t601\t2000\t.\t+\t.\tgene_id \"G_RI_RR\"; transcript_id \"T_DIST\";\n\
             chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_RI_RR\"; transcript_id \"T_A3SS\";\n\
             chr1\tt\texon\t1301\t2000\t.\t+\t.\tgene_id \"G_RI_RR\"; transcript_id \"T_A3SS\";\n",
        )
        .unwrap();
        let icfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa, &gtf, &lidx, &icfg).unwrap();
        let idx = MmapIndex::open_no_decoys(&lidx).unwrap();
        let apa = build_apa_index(&idx, &ApaConfig { enabled: true, ..Default::default() }).unwrap();
        let g = apa
            .genes
            .iter()
            .find(|g| idx.get_str(idx.genes()[g.gene_id as usize].gene_id) == "G_RI_RR")
            .expect("H1 regression: combined RI (LL->RR_1) + interior A3SS (RR_2) must retain TUTR");
        assert_eq!(g.blocks.len(), 1);
        assert_eq!(g.utr_genomic_start, 601, "must stop at RI closing RR_1 (601), not fuse intron");
        assert_eq!(g.utr_genomic_end, 2000);
        assert_eq!(g.pas_genomic.as_slice(), &[1100, 1500, 2000]);

        // Numeric edge guards: extreme 1e305 counts in k=2 KKT & NaN eff_len in estimate_apa_inf_var
        let l_tiny = vec![vec![1e-12, 0.0], vec![1e-12, 1e-12]];
        let (pi_big, psi_big) = solve_apa_em(&[1e305, 1e305], &l_tiny, &[200, 500], 50);
        assert!(psi_big.is_finite() && pi_big.iter().all(|v| v.is_finite()));
        let l_nan = vec![vec![f64::NAN, 0.0], vec![200.0, 300.0]];
        assert_eq!(estimate_apa_inf_var(&[50.0, 50.0], &l_nan, &[200, 500], 42, 0), 0.25);
    }

    #[test]
    fn test_merge_gtf_pas_hybrid_mode_and_tiered_clustering() {
        use crate::index::{build_index_from_files, DecoyMode, IndexBuildConfig};

        // 1. Direct two-tier NMS priority tests in `cluster_pas_sites_tiered`:
        //    a) Sparse BED (score = 3.0) at 520 strictly beats 5x GTF multiplicity (5.0) at 500
        let c1 = cluster_pas_sites_tiered(
            vec![
                (500, 1.0, false),
                (500, 1.0, false),
                (500, 1.0, false),
                (500, 1.0, false),
                (500, 1.0, false),
                (520, 3.0, true),
                (1500, 1.0, false),
            ],
            1500,
            100,
        );
        assert_eq!(c1.as_slice(), &[520, 1500], "BED must beat 5x GTF multiplicity within min_sep");

        //    b) Low-TPM BED (0.05) at 520 strictly beats GTF (1.0) at 500
        let c2 = cluster_pas_sites_tiered(
            vec![(500, 1.0, false), (520, 0.05, true), (1500, 1.0, false)],
            1500,
            100,
        );
        assert_eq!(c2.as_slice(), &[520, 1500], "low-score BED must beat GTF end within min_sep");

        //    c) GTF multiplicity at identical pos=500 must NOT inflate BED score at pos=500
        let c3 = cluster_pas_sites_tiered(
            vec![
                (500, 0.05, true),
                (500, 1.0, false),
                (500, 1.0, false),
                (500, 1.0, false),
                (520, 1.0, true),
                (1500, 1.0, false),
            ],
            1500,
            100,
        );
        assert_eq!(
            c3.as_slice(),
            &[520, 1500],
            "GTF multiplicity at same coord must not inflate BED score over stronger nearby BED"
        );

        //    d) Distal utr_len appearing as BOTH BED & GTF + BED within min_sep of utr_len keeps utr_len pinned
        let c4 = cluster_pas_sites_tiered(
            vec![
                (500, 1.0, false),
                (1460, 50.0, true),
                (1500, 10.0, true),
                (1500, 1.0, false),
            ],
            1500,
            100,
        );
        assert_eq!(c4.as_slice(), &[500, 1500], "utr_len must stay pinned and suppress distal sliver");

        // 2. Full `build_apa_index` comparison: `merge_gtf_pas = false` vs `true`
        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("m7.fa");
        let gtf = dir.path().join("m7.gtf");
        let bed = dir.path().join("m7.bed");
        let lidx = dir.path().join("m7.lidx");

        // Priming-free synthetic chromosome (C/G/T only) EXCEPT one explicit genomic A-tract
        // immediately downstream of pos 18625 (1-based 18626..18635) for priming-mask hybrid testing.
        let mut seq = vec![b'C'; 26_000];
        let bases = *b"CGT";
        let mut x = 0x7777_1234_ABCD_EF01_u64;
        for b in &mut seq {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            *b = bases[((x >> 32) % 3) as usize];
        }
        // Genomic A-rich priming tract right after 1-based 18625 (0-based 18625..18635)
        seq[18_625..18_635].copy_from_slice(b"AAAAAAAAAA");
        std::fs::write(&fa, format!(">chr1\n{}\n", std::str::from_utf8(&seq).unwrap())).unwrap();

        std::fs::write(
            &gtf,
            // G_GTF_ONLY: 2-PAS GTF TUTR (1200, 2000), 0 BED hits
            "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_GTF_ONLY\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t601\t1200\t.\t+\t.\tgene_id \"G_GTF_ONLY\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_GTF_ONLY\"; transcript_id \"T2\";\n\
             chr1\tt\texon\t601\t2000\t.\t+\t.\tgene_id \"G_GTF_ONLY\"; transcript_id \"T2\";\n\
             chr1\tt\texon\t2201\t2400\t.\t+\t.\tgene_id \"G_TUTR_1BED\"; transcript_id \"T3\";\n\
             chr1\tt\texon\t2601\t3200\t.\t+\t.\tgene_id \"G_TUTR_1BED\"; transcript_id \"T3\";\n\
             chr1\tt\texon\t2201\t2400\t.\t+\t.\tgene_id \"G_TUTR_1BED\"; transcript_id \"T4\";\n\
             chr1\tt\texon\t2601\t4000\t.\t+\t.\tgene_id \"G_TUTR_1BED\"; transcript_id \"T4\";\n\
             chr1\tt\texon\t4201\t4400\t.\t+\t.\tgene_id \"G_ALE_1BED\"; transcript_id \"T5\";\n\
             chr1\tt\texon\t5001\t5500\t.\t+\t.\tgene_id \"G_ALE_1BED\"; transcript_id \"T5\";\n\
             chr1\tt\texon\t4201\t4400\t.\t+\t.\tgene_id \"G_ALE_1BED\"; transcript_id \"T6\";\n\
             chr1\tt\texon\t6001\t6500\t.\t+\t.\tgene_id \"G_ALE_1BED\"; transcript_id \"T6\";\n\
             chr1\tt\texon\t7001\t7200\t.\t+\t.\tgene_id \"G_PROMOTE\"; transcript_id \"T7\";\n\
             chr1\tt\texon\t7501\t9500\t.\t+\t.\tgene_id \"G_PROMOTE\"; transcript_id \"T7\";\n\
             chr1\tt\texon\t9701\t9900\t.\t+\t.\tgene_id \"G_BED_PRIO\"; transcript_id \"T8a\";\n\
             chr1\tt\texon\t10001\t10600\t.\t+\t.\tgene_id \"G_BED_PRIO\"; transcript_id \"T8a\";\n\
             chr1\tt\texon\t9701\t9900\t.\t+\t.\tgene_id \"G_BED_PRIO\"; transcript_id \"T8b\";\n\
             chr1\tt\texon\t10001\t10600\t.\t+\t.\tgene_id \"G_BED_PRIO\"; transcript_id \"T8b\";\n\
             chr1\tt\texon\t9701\t9900\t.\t+\t.\tgene_id \"G_BED_PRIO\"; transcript_id \"T8c\";\n\
             chr1\tt\texon\t10001\t10600\t.\t+\t.\tgene_id \"G_BED_PRIO\"; transcript_id \"T8c\";\n\
             chr1\tt\texon\t9701\t9900\t.\t+\t.\tgene_id \"G_BED_PRIO\"; transcript_id \"T8d\";\n\
             chr1\tt\texon\t10001\t10600\t.\t+\t.\tgene_id \"G_BED_PRIO\"; transcript_id \"T8d\";\n\
             chr1\tt\texon\t9701\t9900\t.\t+\t.\tgene_id \"G_BED_PRIO\"; transcript_id \"T8e\";\n\
             chr1\tt\texon\t10001\t10600\t.\t+\t.\tgene_id \"G_BED_PRIO\"; transcript_id \"T8e\";\n\
             chr1\tt\texon\t9701\t9900\t.\t+\t.\tgene_id \"G_BED_PRIO\"; transcript_id \"T8f\";\n\
             chr1\tt\texon\t10001\t11500\t.\t+\t.\tgene_id \"G_BED_PRIO\"; transcript_id \"T8f\";\n\
             chr1\tt\texon\t9701\t9900\t.\t+\t.\tgene_id \"G_BED_PRIO\"; transcript_id \"T8g\";\n\
             chr1\tt\texon\t10001\t11000\t.\t+\t.\tgene_id \"G_BED_PRIO\"; transcript_id \"T8g\";\n\
             chr1\tt\texon\t12001\t12500\t.\t+\t.\tgene_id \"G_CAL_0BED\"; transcript_id \"T9\";\n\
             chr1\tt\texon\t13001\t14500\t.\t+\t.\tgene_id \"G_CAL_0BED\"; transcript_id \"T9\";\n\
             chr1\tt\texon\t15001\t15500\t.\t+\t.\tgene_id \"G_CAL_PROX_BED\"; transcript_id \"T10\";\n\
             chr1\tt\texon\t16001\t17500\t.\t+\t.\tgene_id \"G_CAL_PROX_BED\"; transcript_id \"T10\";\n\
             chr1\tt\texon\t17701\t17900\t.\t+\t.\tgene_id \"G_PRIME_HYB\"; transcript_id \"T11a\";\n\
             chr1\tt\texon\t18001\t18600\t.\t+\t.\tgene_id \"G_PRIME_HYB\"; transcript_id \"T11a\";\n\
             chr1\tt\texon\t17701\t17900\t.\t+\t.\tgene_id \"G_PRIME_HYB\"; transcript_id \"T11b\";\n\
             chr1\tt\texon\t18001\t19500\t.\t+\t.\tgene_id \"G_PRIME_HYB\"; transcript_id \"T11b\";\n\
             chr1\tt\texon\t22001\t22200\t.\t-\t.\tgene_id \"G_NEG_HYB\"; transcript_id \"T12a\";\n\
             chr1\tt\texon\t20901\t21500\t.\t-\t.\tgene_id \"G_NEG_HYB\"; transcript_id \"T12a\";\n\
             chr1\tt\texon\t22001\t22200\t.\t-\t.\tgene_id \"G_NEG_HYB\"; transcript_id \"T12b\";\n\
             chr1\tt\texon\t20901\t21500\t.\t-\t.\tgene_id \"G_NEG_HYB\"; transcript_id \"T12b\";\n\
             chr1\tt\texon\t22001\t22200\t.\t-\t.\tgene_id \"G_NEG_HYB\"; transcript_id \"T12c\";\n\
             chr1\tt\texon\t20901\t21500\t.\t-\t.\tgene_id \"G_NEG_HYB\"; transcript_id \"T12c\";\n\
             chr1\tt\texon\t22001\t22200\t.\t-\t.\tgene_id \"G_NEG_HYB\"; transcript_id \"T12d\";\n\
             chr1\tt\texon\t20001\t21500\t.\t-\t.\tgene_id \"G_NEG_HYB\"; transcript_id \"T12d\";\n\
             chr1\tt\texon\t23001\t23200\t.\t+\t.\tgene_id \"G_DR_FALLBACK\"; transcript_id \"T13_DR\";\n\
             chr1\tt\texon\t23001\t23600\t.\t+\t.\tgene_id \"G_DR_FALLBACK\"; transcript_id \"T13_DR\";\n\
             chr1\tt\texon\t23001\t23200\t.\t+\t.\tgene_id \"G_DR_FALLBACK\"; transcript_id \"T13_PROX\";\n\
             chr1\tt\texon\t24001\t24600\t.\t+\t.\tgene_id \"G_DR_FALLBACK\"; transcript_id \"T13_PROX\";\n\
             chr1\tt\texon\t23001\t23200\t.\t+\t.\tgene_id \"G_DR_FALLBACK\"; transcript_id \"T13_DIST\";\n\
             chr1\tt\texon\t24001\t25500\t.\t+\t.\tgene_id \"G_DR_FALLBACK\"; transcript_id \"T13_DIST\";\n",
        )
        .unwrap();

        std::fs::write(
            &bed,
            // Sparse BED: distal-only on G_TUTR_1BED, block2-only on G_ALE_1BED, proximal on G_PROMOTE,
            // 3-read peak at 10625 on G_BED_PRIO (covered gene must stay purely BED-anchored, excluding
            // GTF ends 10600 and 11000), low-score proximal on G_CAL_PROX_BED, priming-masked BED at
            // 18625 on G_PRIME_HYB (0 surviving BED -> GTF fallback), minus-strand BED at 20880 on
            // G_NEG_HYB, and a stray distal BED hit on G_DR_FALLBACK's trimmed donor-readthrough tail
            // (23201..23600, 400 bp >= 250) while its canonical 3'-UTR (24001..25500) has 0 BED hits.
            "chr1\t3999\t4000\tdist_only\t10.0\t+\n\
             chr1\t6499\t6500\tale_b2\t10.0\t+\n\
             chr1\t8499\t8500\tprox_new\t6.0\t+\n\
             chr1\t10624\t10625\tbed_prio\t3.0\t+\n\
             chr1\t16699\t16700\tlow_prox\t1.0\t+\n\
             chr1\t18624\t18625\tprimed_bed\t20.0\t+\n\
             chr1\t20879\t20880\tneg_bed_prio\t3.0\t-\n\
             chr1\t23599\t23600\tdr_stray\t10.0\t+\n",
        )
        .unwrap();

        let icfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa, &gtf, &lidx, &icfg).unwrap();
        let idx = MmapIndex::open_no_decoys(&lidx).unwrap();

        let find = |apa: &ApaIndex, name: &str| -> Option<ApaGene> {
            apa.genes
                .iter()
                .find(|g| idx.get_str(idx.genes()[g.gene_id as usize].gene_id) == name)
                .cloned()
        };
        let is_cal = |apa: &ApaIndex, name: &str| {
            let gid = (0..idx.genes().len())
                .find(|&i| idx.get_str(idx.genes()[i].gene_id) == name)
                .unwrap();
            let slot = apa.gene_to_apa[gid];
            slot != u32::MAX && (slot & SINGLE_PAS_TAG) != 0
        };

        // BED-only mode (`merge_gtf_pas = false`): preserves strict v1.5.0 / Q-H1 behavior
        let apa_bed = build_apa_index(
            &idx,
            &ApaConfig {
                enabled: true,
                pas_bed: Some(bed.clone()),
                min_pas_score: 2.0,
                merge_gtf_pas: false,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(find(&apa_bed, "G_GTF_ONLY").is_none());
        assert!(find(&apa_bed, "G_TUTR_1BED").is_none());
        assert!(find(&apa_bed, "G_ALE_1BED").is_none(), "Q-H1 must stay intact when merge_gtf_pas=false");
        assert_eq!(find(&apa_bed, "G_PROMOTE").unwrap().pas_genomic.as_slice(), &[8500, 9500]);
        assert!(!is_cal(&apa_bed, "G_CAL_0BED"));
        assert!(!is_cal(&apa_bed, "G_CAL_PROX_BED"));

        // Hybrid gene-selective mode (`merge_gtf_pas = true`):
        // - Uncovered 0-BED genes (G_GTF_ONLY, G_CAL_0BED, priming-masked-only G_PRIME_HYB) fall back cleanly to GTF.
        // - BED-covered genes stay purely BED-anchored (zero noisy internal GENCODE GTF ends or phantom ALE blocks injected).
        let apa_hyb = build_apa_index(
            &idx,
            &ApaConfig {
                enabled: true,
                pas_bed: Some(bed),
                min_pas_score: 2.0,
                merge_gtf_pas: true,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(find(&apa_hyb, "G_GTF_ONLY").unwrap().pas_genomic.as_slice(), &[1200, 2000]);
        assert!(
            find(&apa_hyb, "G_TUTR_1BED").is_none(),
            "distal-only 1-BED gene must stay purely BED-anchored (not polluted by internal GTF ends)"
        );
        assert!(
            find(&apa_hyb, "G_ALE_1BED").is_none(),
            "BED-covered gene must not fabricate phantom ALE blocks from uncovered GTF exons"
        );
        assert_eq!(find(&apa_hyb, "G_PROMOTE").unwrap().pas_genomic.as_slice(), &[8500, 9500]);
        assert_eq!(
            find(&apa_hyb, "G_BED_PRIO").unwrap().pas_genomic.as_slice(),
            &[10625, 11500],
            "BED-covered gene must keep exact BED peak 10625 + distal 11500 without GTF ends 10600 or 11000"
        );
        assert!(is_cal(&apa_hyb, "G_CAL_0BED"), "0-BED single-PAS gene must recover into single_pas_cal");
        assert!(
            !is_cal(&apa_hyb, "G_CAL_PROX_BED"),
            "score-filtered proximal BED site must still block single_pas_cal (Q-M1)"
        );
        assert_eq!(
            find(&apa_hyb, "G_PRIME_HYB").unwrap().pas_genomic.as_slice(),
            &[18600, 19500],
            "gene whose only BED site is priming-masked must fall back cleanly to GTF ends"
        );
        assert_eq!(
            find(&apa_hyb, "G_NEG_HYB").unwrap().pas_genomic.as_slice(),
            &[20880, 20001],
            "minus-strand BED-covered gene must keep exact BED peak 20880 + distal 20001"
        );
        let g_dr_fb = find(&apa_hyb, "G_DR_FALLBACK")
            .expect("stray BED hit on is_dr tail must not suppress GTF fallback on canonical 3'-UTR");
        assert_eq!(g_dr_fb.apa_type, ApaType::Tutr);
        assert_eq!(g_dr_fb.pas_genomic.as_slice(), &[24600, 25500]);
    }
}
