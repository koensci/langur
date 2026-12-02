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
use crate::index::MmapIndex;
use crate::quant::fld::{FragLenDist, FLD_MAX_LEN};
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
    /// Mask candidate proximal PAS sites followed by genomic A-rich internal priming tracts (default `true`).
    pub priming_mask: bool,
    /// Tolerance (bp) around terminal 3'-UTR boundaries when matching external `--pas` BED sites (default `25`).
    pub bed_end_pad_bp: u32,
    /// Deterministic RNG seed for Dirichlet-bootstrap `Inf_Var` estimation (default `42`).
    pub seed: u64,
}

impl Default for ApaConfig {
    fn default() -> Self {
        Self {
            enabled: false,
            pas_bed: None,
            min_sep_bp: 100,
            priming_mask: true,
            bed_end_pad_bp: 25,
            seed: 42,
        }
    }
}

/// One multi-PAS gene's contiguous terminal 3'-UTR segment decomposition.
#[derive(Clone, Debug)]
pub struct ApaGene {
    pub gene_id: u32,
    pub u_start: u16,
    pub u_end: u16,
    /// Cumulative transcript-oriented offset of each node `u_start..=u_end` within the terminal exon.
    pub node_prefix_bp: SmallVec<[u32; 8]>,
    pub utr_len: u32,
    /// Representative spliced upstream transcript length (bp) preceding `u_start` (`0` for single-exon genes).
    pub upstream_bp: u32,
    pub utr_genomic_start: u32,
    pub utr_genomic_end: u32,
    /// Strictly increasing 1-based transcript-oriented PAS cleavage offsets (`0 < p_1 < ... < p_K = utr_len`).
    pub pas_offsets: SmallVec<[u32; 4]>,
    /// Corresponding 1-based genomic cleavage coordinates.
    pub pas_genomic: SmallVec<[u32; 4]>,
}

impl ApaGene {
    /// Map a 0-based transcript-oriented offset inside `[0, utr_len)` to its segment index `0..K`.
    #[inline]
    pub fn segment_for_pos(&self, pos: u32) -> u8 {
        for (i, &p) in self.pas_offsets.iter().enumerate() {
            if pos < p {
                return i as u8;
            }
        }
        (self.pas_offsets.len().saturating_sub(1)) as u8
    }

    /// Map `(node_id, node_offset)` to a 0-based coordinate within `[0, utr_len]` if `node_id` lies
    /// in `[u_start..=u_end]`.
    #[inline]
    pub fn node_pos_in_utr(&self, node_id: u16, node_offset: u32) -> Option<u32> {
        if node_id < self.u_start || node_id > self.u_end {
            return None;
        }
        let rel = (node_id - self.u_start) as usize;
        Some(self.node_prefix_bp[rel].saturating_add(node_offset).min(self.utr_len))
    }
}

/// Read-only index of multi-PAS terminal 3'-UTRs built once per `quant` / `--batch` invocation.
#[derive(Clone, Debug)]
pub struct ApaIndex {
    pub genes: Vec<ApaGene>,
    /// Dense `gene_id -> apa_gene_idx` map (`u32::MAX` if not a multi-PAS gene).
    gene_to_apa: Vec<u32>,
    pub total_raw_pas: usize,
    pub masked_priming_pas: usize,
}

impl ApaIndex {
    #[inline]
    pub fn get(&self, gene_id: u32) -> Option<(u32, &ApaGene)> {
        let slot = *self.gene_to_apa.get(gene_id as usize)?;
        if slot == u32::MAX {
            None
        } else {
            Some((slot, &self.genes[slot as usize]))
        }
    }
}

/// One quantified multi-PAS gene row emitted to `<out>.apa.gz`.
#[derive(Clone, Debug)]
pub struct ApaQuantRow {
    pub gene_id: u32,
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
fn strip_chr_prefix(name: &str) -> &str {
    name.strip_prefix("chr")
        .or_else(|| name.strip_prefix("CHR"))
        .unwrap_or(name)
}

#[derive(Clone, Debug)]
struct BedPasSite {
    /// 1-based genomic cleavage coordinate (`end_1` on `+`, `start_0 + 1` on `-`).
    cleavage_1based: u32,
    score: f64,
}

type BedPasMap = FxHashMap<(String, bool), Vec<BedPasSite>>;

fn parse_pas_bed(path: &Path) -> Result<BedPasMap> {
    let mut f = File::open(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let chained = std::io::Cursor::new(magic[..n].to_vec()).chain(f);
    let reader: Box<dyn BufRead> = if n == 2 && magic == [0x1F, 0x8B] {
        Box::new(BufReader::with_capacity(256 * 1024, MultiGzDecoder::new(chained)))
    } else {
        Box::new(BufReader::with_capacity(256 * 1024, chained))
    };

    let mut map: BedPasMap = FxHashMap::default();
    for line_res in reader.lines() {
        let line = line_res?;
        let trimmed = line.trim();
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
            .unwrap_or(1.0);
        // PolyASite 2.0 BED6+ encodes exact 1-based representative cleavage peak in col 3 (`chrom:pos:strand`).
        // Fall back to interval midpoint for multi-bp clusters (or exact 1-bp coordinate for 1-bp BED entries).
        let rep_peak = cols.get(3).and_then(|name| {
            let mut it = name.split(':');
            let _c = it.next()?;
            let pos_s = it.next()?;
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

/// Score-descending non-maximum suppression (NMS) of `(pos_1based, score)` PAS candidates:
/// - Always pins `utr_len` first if present in `cands`.
/// - Iterates remaining candidates by descending score (tie-breaking by distal-most position)
///   and accepts `p` iff every already-accepted site `q` satisfies `p.abs_diff(q) >= min_sep_bp`.
/// - Guarantees strictly `out[i] - out[i - 1] >= min_sep_bp` for all adjacent surviving sites
///   and retains at most `MAX_PAS_PER_GENE` highest-scoring sites (never drops long 3'-UTRs).
fn cluster_pas_sites(mut cands: Vec<(u32, f64)>, utr_len: u32, min_sep_bp: u32) -> SmallVec<[u32; 4]> {
    if cands.is_empty() {
        return SmallVec::new();
    }
    let min_sep_bp = min_sep_bp.max(1);
    cands.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| b.1.total_cmp(&a.1)));
    // Merge identical coordinates first (summing scores)
    let mut dedup: Vec<(u32, f64)> = Vec::with_capacity(cands.len());
    for (p, s) in cands {
        if let Some(last) = dedup.last_mut() {
            if last.0 == p {
                last.1 += s;
                continue;
            }
        }
        dedup.push((p, s));
    }

    let mut out: SmallVec<[u32; 4]> = SmallVec::new();
    let has_utr_end = dedup.iter().any(|&(p, _)| p == utr_len);
    if has_utr_end {
        out.push(utr_len);
    }
    // Sort remaining candidates by descending score, then descending position (distal-most on ties)
    dedup.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| b.0.cmp(&a.0)));
    for (p, _) in dedup {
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
    let mut total_raw_pas = 0usize;
    let mut masked_priming_pas = 0usize;
    let min_sep = cfg.min_sep_bp.max(1);

    for (gid, apa_slot) in gene_to_apa.iter_mut().enumerate() {
        let gene = &idx.genes()[gid];
        let nodes = idx.gene_nodes(gid as u32);
        if nodes.is_empty() {
            continue;
        }
        let is_pos = gene.is_pos_strand();

        // Walk backward from the 3'-most node across genomically contiguous terminal exon nodes
        // until reaching a splice acceptor or non-contiguous intron gap.
        let u_end = nodes.len() - 1;
        let mut u_start = u_end;
        while u_start > 0 {
            if nodes[u_start].left_edge().is_acceptor() {
                break;
            }
            let prev = &nodes[u_start - 1];
            let cur = &nodes[u_start];
            let contiguous = if is_pos {
                prev.genomic_coord + prev.len == cur.genomic_coord
            } else {
                cur.genomic_coord + cur.len == prev.genomic_coord
            };
            if !contiguous {
                break;
            }
            u_start -= 1;
        }

        let mut node_prefix_bp: SmallVec<[u32; 8]> = SmallVec::with_capacity(u_end - u_start + 1);
        let mut utr_len = 0u32;
        for node in &nodes[u_start..=u_end] {
            node_prefix_bp.push(utr_len);
            utr_len = utr_len.saturating_add(node.len);
        }
        if utr_len < min_sep.saturating_mul(2) || nodes[u_start].len == 0 || nodes[u_end].len == 0 {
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
        // (0 for single-exon genes; median upstream prefix across transcripts entering `[u_start..=u_end]`).
        let upstream_bp = if u_start == 0 {
            0u32
        } else {
            let mut ups: SmallVec<[u32; 8]> = SmallVec::new();
            let tx_pref = idx.tx_node_prefix_len();
            for tx in idx.gene_transcripts(gid as u32) {
                let ts = tx.tx_node_offset as usize;
                let tn = tx.num_nodes as usize;
                let tnodes = &idx.tx_nodes()[ts..ts + tn];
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

        // Gather candidate (pos_1based, score) PAS cleavage offsets within [1..=utr_len]
        let mut cands: Vec<(u32, f64)> = Vec::new();
        if let Some(ref bmap) = bed_map {
            let chrom = strip_chr_prefix(idx.get_str(idx.chroms()[gene.chrom_id as usize].name));
            if let Some(sites) = bmap.get(&(chrom.to_owned(), is_pos)) {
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
                        (s.cleavage_1based - utr_g_start + 1).min(utr_len)
                    } else {
                        if s.cleavage_1based > utr_g_end {
                            continue;
                        }
                        (utr_g_end - s.cleavage_1based + 1).min(utr_len)
                    };
                    if raw_pos >= min_sep {
                        cands.push((raw_pos, s.score.max(0.1)));
                    }
                }
            }
            // Ensure distal annotated 3' end is present as anchor if any proximal BED site was found
            if !cands.is_empty() {
                cands.push((utr_len, 1.0));
            }
        } else {
            // Automatic GTF/CSG terminal 3'-UTR cleavage sites from transcripts ending in [u_start..=u_end]
            for tx in idx.gene_transcripts(gid as u32) {
                let ts = tx.tx_node_offset as usize;
                let tnodes = &idx.tx_nodes()[ts..ts + (tx.num_nodes as usize)];
                if let Some(&last_nid) = tnodes.last() {
                    if (last_nid as usize) >= u_start && (last_nid as usize) <= u_end {
                        let rel = (last_nid as usize) - u_start;
                        let pos = node_prefix_bp[rel] + nodes[last_nid as usize].len;
                        if pos >= min_sep {
                            cands.push((pos, 1.0));
                        }
                    }
                }
            }
        }

        if cands.len() < 2 {
            continue;
        }
        total_raw_pas += cands.len();

        // Genomic A-rich internal priming tract mask (on proximal candidates; never mask distal utr_len)
        if cfg.priming_mask {
            let gene_seq = idx.gene_seq(gid as u32);
            let mut utr_seq = Vec::with_capacity(utr_len as usize);
            for node in &nodes[u_start..=u_end] {
                let s = node.gene_seq_offset as usize;
                let e = s + (node.len as usize);
                if e <= gene_seq.len() {
                    utr_seq.extend_from_slice(&gene_seq[s..e]);
                }
            }
            if utr_seq.len() == utr_len as usize {
                let before = cands.len();
                cands.retain(|&(pos, _)| {
                    pos == utr_len || !is_internal_priming_tract(&utr_seq, pos as usize)
                });
                masked_priming_pas += before - cands.len();
            }
        }

        let clustered = cluster_pas_sites(cands, utr_len, min_sep);
        if clustered.len() < 2 || clustered[0] < min_sep {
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

        let slot = genes.len() as u32;
        *apa_slot = slot;
        genes.push(ApaGene {
            gene_id: gid as u32,
            u_start: u_start as u16,
            u_end: u_end as u16,
            node_prefix_bp,
            utr_len,
            upstream_bp,
            utr_genomic_start: utr_g_start,
            utr_genomic_end: utr_g_end,
            pas_offsets: clustered,
            pas_genomic,
        });
    }

    Ok(ApaIndex {
        genes,
        gene_to_apa,
        total_raw_pas,
        masked_priming_pas,
    })
}

/// Record a uniquely mapped paired-end fragment into `apa_counts` if it lands inside an APA
/// gene's terminal 3'-UTR exon block. Assigns by the fragment's 3'-most aligned coordinate
/// `hi - 1` inside `[0, utr_len)` so the effective-length matrix `build_apa_eff_len_matrix`
/// is exact for both multi-exon (immune to upstream-mate clipping) and single-exon genes, and
/// free of `pas_sep <= mean_frag_len / 2` dead-zone collapse.
#[inline]
pub fn record_paired_apa(
    apa: &ApaIndex,
    pair: &PairedAlignment,
    weight: f64,
    out: &mut FxHashMap<(u32, u8), f64>,
) {
    let Some((apa_idx, ag)) = apa.get(pair.gene_id) else {
        return;
    };
    let mut hi = 0u32;
    for seg in pair.mate_5p.segs.iter().chain(pair.mate_3p.segs.iter()) {
        if let Some(s) = ag.node_pos_in_utr(seg.node_id, seg.node_offset) {
            let e = s.saturating_add(seg.ref_len).min(ag.utr_len);
            if e > s {
                hi = hi.max(e);
            }
        }
    }
    if hi > 0 {
        let seg_idx = ag.segment_for_pos(hi - 1);
        *out.entry((apa_idx, seg_idx)).or_insert(0.0) += weight;
    }
}

/// Record a uniquely mapped single-end read into `apa_counts` if it lands inside an APA gene's
/// terminal 3'-UTR exon block (assigned by 3'-most aligned UTR coordinate `hi - 1`).
#[inline]
pub fn record_single_apa(
    apa: &ApaIndex,
    aln: &ReadAlignment,
    weight: f64,
    out: &mut FxHashMap<(u32, u8), f64>,
) {
    let Some((apa_idx, ag)) = apa.get(aln.gene_id) else {
        return;
    };
    let mut hi = 0u32;
    for seg in &aln.segs {
        if let Some(s) = ag.node_pos_in_utr(seg.node_id, seg.node_offset) {
            let e = s.saturating_add(seg.ref_len).min(ag.utr_len);
            if e > s {
                hi = hi.max(e);
            }
        }
    }
    if hi > 0 {
        let seg_idx = ag.segment_for_pos(hi - 1);
        *out.entry((apa_idx, seg_idx)).or_insert(0.0) += weight;
    }
}

/// Build the exact column-invariant upper-triangular 3'-end segment effective-length matrix
/// `L[m][s]` (`m >= s`) for isoforms terminating at `pas_offsets[m]` given `mean_frag_len`,
/// `upstream_bp`, and optional empirical paired-end `FragLenDist`.
///
/// A fragment whose 3' end lands at terminal-exon position `x in (prev, p_s]` sits at transcript
/// coordinate `L = upstream_bp + x` and can originate from any fragment length `d <= L`.
/// - When `fld` is `Some(f)` (paired-end), integrates `sum_{x = prev+1..=p_s} f.cdf[min(u_up + x, FLD_MAX_LEN)]`,
///   smoothly handling single-exon genes with short proximal PAS (`u_up + p_0 <= mean_frag_len`).
/// - When `fld` is `None` (single-end), uses `(p_s - max(prev, (mean_frag_len - u_up).max(0))).max(0)`.
/// - Enforces strict column invariance `mat[m][s] == col_len[s].max(1e-6)` across all `m >= s` so
///   short proximal segments never receive asymmetric diagonal-only clamps.
pub fn build_apa_eff_len_matrix(
    pas_offsets: &[u32],
    mean_frag_len: f64,
    upstream_bp: u32,
    fld: Option<&FragLenDist>,
) -> Vec<Vec<f64>> {
    let k = pas_offsets.len();
    let mut col_len = vec![0.0f64; k];
    if let Some(f) = fld {
        let cdf = &f.cdf;
        let max_d = FLD_MAX_LEN.min(cdf.len().saturating_sub(1));
        let u_up = upstream_bp as usize;
        let mut prev = 0usize;
        for (s, slot) in col_len.iter_mut().enumerate() {
            let b = pas_offsets[s] as usize;
            let mut acc = 0.0f64;
            if b > prev {
                let lo_t = u_up.saturating_add(prev + 1);
                let hi_t = u_up.saturating_add(b);
                if lo_t >= max_d {
                    acc = (b - prev) as f64;
                } else {
                    let mid_t = hi_t.min(max_d);
                    for &v in &cdf[lo_t..=mid_t] {
                        acc += v;
                    }
                    if hi_t > max_d {
                        acc += (hi_t - max_d) as f64;
                    }
                }
            }
            *slot = acc.max(1e-6);
            prev = b;
        }
    } else {
        let min_end = (mean_frag_len - (upstream_bp as f64)).max(0.0);
        let mut prev = 0.0f64;
        for (s, slot) in col_len.iter_mut().enumerate() {
            let b = pas_offsets[s] as f64;
            let overlap = (b - prev.max(min_end)).max(0.0);
            *slot = overlap.max(1e-6);
            prev = b;
        }
    }

    let mut mat = vec![vec![0.0f64; k]; k];
    for (m, row) in mat.iter_mut().enumerate() {
        row[..=m].copy_from_slice(&col_len[..=m]);
    }
    mat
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
    if k == 0 {
        return (Vec::new(), f64::NAN);
    }
    let total: f64 = counts.iter().sum();
    if total <= 0.0 {
        return (vec![1.0 / (k as f64); k], f64::NAN);
    }
    // Exact O(1) KKT global MLE for 2-PAS genes (the majority of mammalian APA loci)
    if k == 2 {
        let l00 = eff_len[0][0].max(1e-12);
        let l10 = eff_len[1][0].max(0.0);
        let l11 = eff_len[1][1].max(1e-12);
        let t1 = counts[1] / l11;
        let t0 = ((counts[0] - t1 * l10) / l00).max(0.0);
        let sum = t0 + t1;
        let pi = if sum > 0.0 {
            vec![t0 / sum, t1 / sum]
        } else {
            vec![0.5, 0.5]
        };
        let psi_distal = weighted_distal_usage(&pi, pas_offsets);
        return (pi, psi_distal);
    }

    let e_tot: Vec<f64> = eff_len
        .iter()
        .map(|row| row.iter().sum::<f64>().max(1e-12))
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
                    if !val.is_finite() || val <= 0.0 {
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
fn estimate_apa_inf_var(
    counts: &[f64],
    eff_len: &[Vec<f64>],
    pas_offsets: &[u32],
    seed: u64,
    gene_id: u32,
) -> f64 {
    let k = counts.len();
    let total: f64 = counts.iter().sum();
    if k < 2 || total <= 0.0 {
        return 0.25;
    }
    let mut rng = ApaRng::new(
        seed.wrapping_mul(0x9E37_79B9_7F4A_7C15)
            ^ (gene_id as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9),
    );
    const DRAWS: usize = 64;
    let mut boot_counts = vec![0.0f64; k];
    let mut vals = [0.0f64; DRAWS];
    for val in &mut vals {
        let mut s_sum = 0.0;
        for (s, &c) in counts.iter().enumerate() {
            let shape = (c + 0.5).max(0.5);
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
/// and optional paired-end `FragLenDist`.
pub fn quantify_all_apa(
    idx: &MmapIndex,
    apa: &ApaIndex,
    apa_counts: &FxHashMap<(u32, u8), f64>,
    mean_frag_len: f64,
    fld: Option<&FragLenDist>,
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
            let eff_len = build_apa_eff_len_matrix(&ag.pas_offsets, mean_frag_len, ag.upstream_bp, fld);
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
    let f = File::create(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut gz = GzEncoder::new(BufWriter::with_capacity(256 * 1024, f), Compression::fast());
    gz.write_all(
        b"Gene\tGene_Name\tCoord\tStrand\tNum_PAS\tProximal_PAS\tDistal_PAS\tUTR_Span_bp\tPsi_Distal\tPAU_Proximal\tPAU_Distal\tTotal_Reads\tSeg_Reads\tInf_Var\tPAS_Coords\tPAS_PAUs\n",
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
            "{gid_str}\t{gname}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{seg_str}\t{:.6}\t{coord_str}\t{pau_str}",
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
            assert_eq!(cols.len(), 16);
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
}
