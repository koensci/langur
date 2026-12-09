//! Biological consequence annotation (`langur annotate`): deterministic ORF,
//! frameshift, and 50-nt EJC NMD-PTC classification for every splicing event in
//! a `langur delta` `.diff.gz` table (including unannotated intronic cryptic `CE`
//! exons, annotated `CE`, `AA`, `AD`, `RI`, `AF`, `AL`, `TS`, `TE`, and `BS`).
//!
//! Architecture:
//! - FIFO-safe (`Cursor::chain`, `EINTR`-safe magic read) and UTF-8 BOM-safe GTF,
//!   FASTA, and `.diff(.gz)` streaming.
//! - Single-pass chromosome-by-chromosome FASTA streaming (`< 500 MB` RAM on human
//!   GRCh38), annotating all events on each chromosome in parallel via Rayon while
//!   preserving exact input row order deterministically.
//! - Atomic `<out>.manifest.json` update when invoked with `-i <out>.manifest.json`
//!   or when a sibling `<stem>.manifest.json` exists alongside `<delta.diff.gz>`.

use crate::delta::manifest::{
    relative_path_string, resolve_manifest_member, strip_delta_output_suffix, DeltaManifest,
};
use crate::error::{LangurError, Result};
use crate::seq::revcomp;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use needletail::{parse_fastx_reader, FastxReader};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Cursor, Read, Write};
use std::path::{Path, PathBuf};

/// Configuration for `langur annotate`.
#[derive(Clone, Debug)]
pub struct AnnotateConfig {
    /// Distance threshold (nt) downstream of a termination codon to the last
    /// exon-exon junction (`dist > ejc_dist` triggers NMD / PTC prediction, default `50`).
    pub ejc_dist: usize,
}

impl Default for AnnotateConfig {
    fn default() -> Self {
        Self { ejc_dist: 50 }
    }
}

impl AnnotateConfig {
    pub fn validate(&self) -> Result<()> {
        if self.ejc_dist > 10_000 {
            return Err(LangurError::InvalidParam(format!(
                "--ejc-dist must be <= 10000, got {}",
                self.ejc_dist
            )));
        }
        Ok(())
    }
}

/// Summary statistics returned by `annotate_diff_file`.
#[derive(Clone, Debug, Default)]
pub struct AnnotateSummary {
    pub total_events: usize,
    pub annotated_coding: usize,
    pub nmd_on_inclusion: usize,
    pub nmd_on_exclusion: usize,
    pub ptc_both: usize,
    pub in_frame_cds: usize,
    pub frameshift_no_nmd: usize,
    pub start_or_stop_altered: usize,
    pub utr_only: usize,
    pub non_coding: usize,
    pub circular_rna: usize,
    pub unannotated_na: usize,
    pub updated_manifest: Option<PathBuf>,
}

/// One GTF transcript with exon structure, CDS bounds, and canonical priority rank.
#[derive(Clone, Debug)]
struct GtfTx {
    tx_id: String,
    chrom: String,
    is_pos: bool,
    /// `0` = `protein_coding`, `1` = other/unspecified coding biotype, `2` = `nonsense_mediated_decay` / `non_stop_decay`.
    biotype_rank: u8,
    /// `0` = `MANE_Select`, `1` = `Ensembl_canonical`, `2` = `appris_principal_1`, `3` = other.
    tag_rank: u8,
    /// Sorted, merged 1-based inclusive genomic exon intervals `(start, end)`.
    exons: Vec<(u32, u32)>,
    tx_start: u32,
    tx_end: u32,
    exon_len: u64,
    /// Total annotated CDS length in bp (`0` for non-coding transcripts).
    cds_len: u64,
    /// 1-based inclusive genomic ORF bounds including `stop_codon` features (`(0, 0)` when `cds_len == 0`).
    cds_min: u32,
    cds_max: u32,
    /// 1-based genomic coordinate of the 5'-most `CDS` start base (anchored to CDS, unaffected by `stop_codon`).
    cds_start_genomic: u32,
    /// GTF phase (`0`, `1`, or `2`) of the 5'-most CDS feature.
    cds_start_phase: u8,
}

#[derive(Default)]
struct GtfAnnotIndex {
    /// `gene_id -> Vec<GtfTx>` (sorted deterministically by priority).
    by_gene: FxHashMap<String, Vec<GtfTx>>,
    /// Fallback `(chrom, stripped-version gene_id)` -> canonical `gene_id` (prevents PAR_Y / alt-contig collisions).
    by_gene_noversion: FxHashMap<(String, String), String>,
}

struct TxBuilder {
    tx_id: String,
    chrom: String,
    gene_id: String,
    is_pos: bool,
    biotype_rank: Option<u8>,
    tag_rank: u8,
    exons: Vec<(u32, u32)>,
    cds_segments: Vec<(u32, u32, u8)>,
    stop_codons: Vec<(u32, u32)>,
}

/// Read up to 2 magic bytes safely across short reads and `EINTR` (works on regular files and FIFOs).
pub(crate) fn read_magic_2(reader: &mut dyn Read) -> io::Result<([u8; 2], usize)> {
    let mut magic = [0u8; 2];
    let mut filled = 0usize;
    while filled < 2 {
        match reader.read(&mut magic[filled..]) {
            Ok(0) => break,
            Ok(k) => filled += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        }
    }
    Ok((magic, filled))
}

/// FIFO-safe, multi-member `.gz` / `bgzip`-safe reader returning a `BufReader`.
pub(crate) fn open_text_or_gz_fifo_safe(path: &Path) -> Result<BufReader<Box<dyn Read + Send>>> {
    let mut file = File::open(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let (magic, n) = read_magic_2(&mut file).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let chained = Cursor::new(magic[..n].to_vec()).chain(file);
    let boxed: Box<dyn Read + Send> = if n == 2 && magic == [0x1f, 0x8b] {
        Box::new(MultiGzDecoder::new(chained))
    } else {
        Box::new(chained)
    };
    Ok(BufReader::with_capacity(256 * 1024, boxed))
}

/// Read up to `N` leading bytes safely across short reads and `EINTR` (works on regular files and FIFOs).
fn read_exact_up_to<const N: usize>(reader: &mut dyn Read) -> io::Result<([u8; N], usize)> {
    let mut buf = [0u8; N];
    let mut filled = 0usize;
    while filled < N {
        match reader.read(&mut buf[filled..]) {
            Ok(0) => break,
            Ok(k) => filled += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        }
    }
    Ok((buf, filled))
}

/// FIFO-safe, UTF-8 BOM-safe FASTA reader supporting plain and multi-member `.fa.gz` / `bgzip`.
fn open_fasta_reader_fifo_safe(path: &Path) -> Result<Box<dyn FastxReader>> {
    let mut file = File::open(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let (magic, n) = read_magic_2(&mut file).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let chained = Cursor::new(magic[..n].to_vec()).chain(file);
    let mut decompressed: Box<dyn Read + Send> = if n == 2 && magic == [0x1f, 0x8b] {
        Box::new(MultiGzDecoder::new(chained))
    } else {
        Box::new(chained)
    };
    // Strip UTF-8 BOM (EF BB BF) from the decompressed FASTA stream if present
    let (head, hn) = read_exact_up_to::<3>(&mut decompressed).map_err(|source| {
        LangurError::IoPath {
            path: path.to_path_buf(),
            source,
        }
    })?;
    let prefix = if hn == 3 && head == [0xEF, 0xBB, 0xBF] {
        Vec::new()
    } else {
        head[..hn].to_vec()
    };
    let reader: Box<dyn Read + Send> = Box::new(Cursor::new(prefix).chain(decompressed));
    parse_fastx_reader(reader).map_err(|e| LangurError::Fasta(format!("{}: {e}", path.display())))
}

/// Extract `gene_id`, `transcript_id`, canonical `tag` priority rank, and optional `transcript_biotype` rank.
fn parse_gtf_attrs(attrs: &str) -> (Option<&str>, Option<&str>, u8, Option<u8>) {
    let mut gene_id: Option<&str> = None;
    let mut tx_id: Option<&str> = None;
    let mut tag_rank: u8 = 3;
    let mut biotype_rank: Option<u8> = None;

    for raw_part in attrs.split(';') {
        let part = raw_part.trim();
        if part.is_empty() {
            continue;
        }
        let mut it = part.splitn(2, |c: char| c.is_ascii_whitespace() || c == '=');
        let key = it.next().unwrap_or("").trim();
        let val = it.next().unwrap_or("").trim().trim_matches('"');
        if val.is_empty() {
            continue;
        }
        match key {
            "gene_id" => gene_id = Some(val),
            "transcript_id" => tx_id = Some(val),
            "transcript_biotype" | "transcript_type" => {
                let r = if val.eq_ignore_ascii_case("protein_coding") {
                    0
                } else if val.eq_ignore_ascii_case("nonsense_mediated_decay")
                    || val.eq_ignore_ascii_case("non_stop_decay")
                {
                    2
                } else {
                    1
                };
                biotype_rank = Some(match biotype_rank {
                    Some(prev) => prev.min(r),
                    None => r,
                });
            }
            "tag" => {
                for tok in val.split(',') {
                    let t = tok.trim().trim_matches('"');
                    let r = if t.eq_ignore_ascii_case("MANE_Select")
                        || t.eq_ignore_ascii_case("MANE Select")
                    {
                        0
                    } else if t.eq_ignore_ascii_case("Ensembl_canonical") {
                        1
                    } else if t.eq_ignore_ascii_case("appris_principal_1") {
                        2
                    } else {
                        3
                    };
                    if r < tag_rank {
                        tag_rank = r;
                    }
                }
            }
            _ => {}
        }
    }
    (gene_id, tx_id, tag_rank, biotype_rank)
}

fn load_annotation_gtf(path: &Path) -> Result<GtfAnnotIndex> {
    let mut reader = open_text_or_gz_fifo_safe(path)?;
    // Key by `(chrom, transcript_id)` so PAR_Y / alt-contig duplicate transcript IDs never merge
    let mut tx_map: FxHashMap<(String, String), TxBuilder> = FxHashMap::default();
    let mut line = String::new();
    let mut is_first = true;

    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        let mut s = line.as_str();
        if is_first {
            is_first = false;
            if let Some(stripped) = s.strip_prefix('\u{FEFF}') {
                s = stripped;
            }
        }
        let trimmed = s.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let mut cols = trimmed.split('\t');
        let chrom = match cols.next() {
            Some(c) if !c.is_empty() => c,
            _ => continue,
        };
        let _src = cols.next();
        let feature = match cols.next() {
            Some(f) => f,
            None => continue,
        };
        if feature != "exon"
            && feature != "CDS"
            && feature != "stop_codon"
            && feature != "transcript"
        {
            continue;
        }
        let start: u32 = match cols.next().and_then(|v| v.parse().ok()) {
            Some(v) if v >= 1 => v,
            _ => continue,
        };
        let end: u32 = match cols.next().and_then(|v| v.parse().ok()) {
            Some(v) if v >= start => v,
            _ => continue,
        };
        let _score = cols.next();
        let strand_str = cols.next().unwrap_or(".");
        if strand_str != "+" && strand_str != "-" {
            continue;
        }
        let is_pos = strand_str == "+";
        let frame_str = cols.next().unwrap_or(".");
        let phase: u8 = match frame_str {
            "1" => 1,
            "2" => 2,
            _ => 0,
        };
        let attrs = match cols.next() {
            Some(a) => a,
            None => continue,
        };
        let (Some(gid), Some(tid), rank, bt_rank) = parse_gtf_attrs(attrs) else {
            continue;
        };

        let key = (chrom.to_owned(), tid.to_owned());
        let entry = tx_map.entry(key).or_insert_with(|| TxBuilder {
            tx_id: tid.to_owned(),
            chrom: chrom.to_owned(),
            gene_id: gid.to_owned(),
            is_pos,
            biotype_rank: bt_rank,
            tag_rank: rank,
            exons: Vec::new(),
            cds_segments: Vec::new(),
            stop_codons: Vec::new(),
        });
        if rank < entry.tag_rank {
            entry.tag_rank = rank;
        }
        if let Some(r) = bt_rank {
            entry.biotype_rank = Some(match entry.biotype_rank {
                Some(prev) => prev.min(r),
                None => r,
            });
        }
        match feature {
            "exon" => entry.exons.push((start, end)),
            "CDS" => entry.cds_segments.push((start, end, phase)),
            "stop_codon" => entry.stop_codons.push((start, end)),
            _ => {}
        }
    }

    let mut idx = GtfAnnotIndex::default();
    // Deterministic materialization across genes & contigs
    let mut txs_all: Vec<TxBuilder> = tx_map.into_values().collect();
    txs_all.sort_by(|a, b| {
        a.gene_id
            .cmp(&b.gene_id)
            .then_with(|| a.chrom.cmp(&b.chrom))
            .then_with(|| a.tx_id.cmp(&b.tx_id))
    });

    for mut tb in txs_all {
        if tb.exons.is_empty() {
            // Rare GTF with CDS lines only (no exon lines): fall back to CDS intervals as exons
            if tb.cds_segments.is_empty() {
                continue;
            }
            tb.exons = tb.cds_segments.iter().map(|&(s, e, _)| (s, e)).collect();
        }
        let exons = normalize_intervals(&tb.exons);
        if exons.is_empty() {
            continue;
        }
        let tx_start = exons[0].0;
        let tx_end = exons[exons.len() - 1].1;
        let exon_len: u64 = exons.iter().map(|&(s, e)| (e as u64) - (s as u64) + 1).sum();

        let (cds_len, cds_min, cds_max, cds_start_genomic, cds_start_phase) =
            if tb.cds_segments.is_empty() {
                (0u64, 0u32, 0u32, 0u32, 0u8)
            } else {
                tb.cds_segments.sort_unstable_by_key(|&(s, e, _)| (s, e));
                let mut cmin = tb.cds_segments[0].0;
                let mut cmax = tb.cds_segments.iter().map(|&(_, e, _)| e).max().unwrap_or(0);
                let (start_gen, phase) = if tb.is_pos {
                    (tb.cds_segments[0].0, tb.cds_segments[0].2)
                } else {
                    // 5'-most CDS on '-' strand is the segment with maximum genomic end coordinate
                    tb.cds_segments
                        .iter()
                        .max_by_key(|&&(s, e, _)| (e, s))
                        .map(|&(_, e, p)| (e, p))
                        .unwrap_or((0, 0))
                };
                // GENCODE excludes the 3-bp stop_codon from CDS features; extend ORF bounds so
                // events overlapping the native stop codon classify as CDS (not 3UTR / UTR_Only).
                for &(ss, se) in &tb.stop_codons {
                    if ss < cmin {
                        cmin = ss;
                    }
                    if se > cmax {
                        cmax = se;
                    }
                }
                let merged_cds = normalize_intervals(
                    &tb.cds_segments
                        .iter()
                        .map(|&(s, e, _)| (s, e))
                        .collect::<Vec<_>>(),
                );
                let clen: u64 = merged_cds
                    .iter()
                    .map(|&(s, e)| (e as u64) - (s as u64) + 1)
                    .sum();
                (clen, cmin, cmax, start_gen, phase)
            };

        let gene_id = tb.gene_id;
        let chrom = tb.chrom;
        if let Some((base, _)) = gene_id.split_once('.') {
            idx.by_gene_noversion
                .entry((chrom.clone(), base.to_owned()))
                .or_insert_with(|| gene_id.clone());
        }
        idx.by_gene.entry(gene_id).or_default().push(GtfTx {
            tx_id: tb.tx_id,
            chrom,
            is_pos: tb.is_pos,
            biotype_rank: tb.biotype_rank.unwrap_or(1),
            tag_rank: tb.tag_rank,
            exons,
            tx_start,
            tx_end,
            exon_len,
            cds_len,
            cds_min,
            cds_max,
            cds_start_genomic,
            cds_start_phase,
        });
    }

    // Pre-sort each gene's transcripts by deterministic priority:
    // coding -> protein_coding over NMD/NSD -> MANE_Select -> Ensembl_canonical -> appris_principal_1 -> longest CDS -> longest exon -> lex tx_id
    for list in idx.by_gene.values_mut() {
        list.sort_by(|a, b| {
            let a_coding = a.cds_len > 0;
            let b_coding = b.cds_len > 0;
            b_coding
                .cmp(&a_coding)
                .then_with(|| a.biotype_rank.cmp(&b.biotype_rank))
                .then_with(|| a.tag_rank.cmp(&b.tag_rank))
                .then_with(|| b.cds_len.cmp(&a.cds_len))
                .then_with(|| b.exon_len.cmp(&a.exon_len))
                .then_with(|| a.chrom.cmp(&b.chrom))
                .then_with(|| a.tx_id.cmp(&b.tx_id))
        });
    }

    Ok(idx)
}

/// Sort and merge overlapping or immediately adjacent 1-based inclusive genomic intervals.
fn normalize_intervals(raw: &[(u32, u32)]) -> Vec<(u32, u32)> {
    if raw.is_empty() {
        return Vec::new();
    }
    let mut v: Vec<(u32, u32)> = raw.iter().copied().filter(|&(s, e)| s >= 1 && e >= s).collect();
    v.sort_unstable();
    let mut merged: Vec<(u32, u32)> = Vec::with_capacity(v.len());
    for (s, e) in v {
        if let Some(last) = merged.last_mut() {
            if s <= last.1.saturating_add(1) {
                if e > last.1 {
                    last.1 = e;
                }
                continue;
            }
        }
        merged.push((s, e));
    }
    merged
}

/// Union `exons` with `ev` (merging overlapping or abutting intervals cleanly).
fn union_interval(exons: &[(u32, u32)], ev: (u32, u32)) -> Vec<(u32, u32)> {
    let mut all = Vec::with_capacity(exons.len() + 1);
    all.extend_from_slice(exons);
    all.push(ev);
    normalize_intervals(&all)
}

/// Subtract 1-based inclusive interval `ev` from sorted `exons`.
fn subtract_interval(exons: &[(u32, u32)], ev: (u32, u32)) -> Vec<(u32, u32)> {
    let (es, ee) = ev;
    let mut out = Vec::with_capacity(exons.len() + 1);
    for &(s, e) in exons {
        if e < es || s > ee {
            out.push((s, e));
        } else {
            if s < es {
                out.push((s, es - 1));
            }
            if e > ee {
                out.push((ee + 1, e));
            }
        }
    }
    out
}

/// Select the best reference transcript for `(gene_id, ev_chrom, is_pos, ev_start, ev_end)`.
fn select_reference_tx<'a>(
    gtf: &'a GtfAnnotIndex,
    gene_id: &str,
    ev_chrom: &str,
    is_pos: bool,
    ev_start: u32,
    ev_end: u32,
) -> Option<&'a GtfTx> {
    let list = gtf
        .by_gene
        .get(gene_id)
        .filter(|l| l.iter().any(|t| t.chrom == ev_chrom))
        .or_else(|| {
            let base = gene_id.split('.').next().unwrap_or(gene_id);
            gtf.by_gene_noversion
                .get(&(ev_chrom.to_owned(), base.to_owned()))
                .and_then(|canon| gtf.by_gene.get(canon))
        })?;

    // Require exact chromosome match so PAR_Y / alt-contig events never slice another contig's FASTA
    let chrom_matches = |tx: &&GtfTx| tx.chrom == ev_chrom;
    let strand_matches = |tx: &&GtfTx| tx.is_pos == is_pos;
    let spans = |tx: &&GtfTx| tx.tx_start <= ev_start && ev_end <= tx.tx_end;
    let overlaps = |tx: &&GtfTx| tx.tx_start <= ev_end && ev_start <= tx.tx_end;
    let is_coding = |tx: &&GtfTx| tx.cds_len > 0;

    // Because `list` is pre-sorted by (coding desc, biotype_rank asc, tag_rank asc, cds_len desc, exon_len desc, tx_id asc),
    // the FIRST transcript matching each tier is guaranteed to be the highest-priority deterministic pick!
    // Tier 1: coding, same chrom & strand, strictly spans [ev_start, ev_end]
    if let Some(tx) = list
        .iter()
        .find(|t| chrom_matches(t) && is_coding(t) && strand_matches(t) && spans(t))
    {
        return Some(tx);
    }
    // Tier 2: coding, same chrom & strand, overlaps [ev_start, ev_end]
    if let Some(tx) = list
        .iter()
        .find(|t| chrom_matches(t) && is_coding(t) && strand_matches(t) && overlaps(t))
    {
        return Some(tx);
    }
    // Tier 3: coding, same chrom & strand (e.g. upstream AF / downstream AL / TS / TE outside principal tx bounds)
    if let Some(tx) = list
        .iter()
        .find(|t| chrom_matches(t) && is_coding(t) && strand_matches(t))
    {
        return Some(tx);
    }
    // Tier 4: non-coding, same chrom & strand, spanning or overlapping
    if let Some(tx) = list
        .iter()
        .find(|t| chrom_matches(t) && !is_coding(t) && strand_matches(t) && spans(t))
    {
        return Some(tx);
    }
    if let Some(tx) = list
        .iter()
        .find(|t| chrom_matches(t) && !is_coding(t) && strand_matches(t) && overlaps(t))
    {
        return Some(tx);
    }
    // Tier 5: any transcript in gene on the same chromosome
    list.iter().find(|t| chrom_matches(t))
}

/// Translated ORF metrics for one spliced isoform.
#[derive(Clone, Debug)]
struct OrfEval {
    /// Whether the annotated start codon was preserved and located in the spliced isoform.
    start_preserved: bool,
    /// First 3 bases at the start position (uppercased), for verifying start codon identity.
    start_codon: Option<[u8; 3]>,
    /// Number of amino acids before the first in-frame stop codon (if a stop codon was found).
    aa_len: Option<usize>,
    /// 1-based genomic coordinate of the first base of the termination codon (in 5'->3' sense).
    stop_genomic: Option<u32>,
    /// Whether the stop codon satisfies the EJC NMD rule (`stop_to_last_jnc > ejc_dist`).
    is_ptc: bool,
}

#[inline]
fn is_stop_codon(c: &[u8]) -> bool {
    matches!(c, b"TAA" | b"TAG" | b"TGA")
}

/// Splice `exons` in 5'->3' transcript sense from `chrom_seq`, locate the annotated
/// `start_genomic` + `cds_start_phase`, translate to the first in-frame stop codon,
/// and evaluate the `ejc_dist`-nt EJC NMD rule.
fn evaluate_isoform_orf(
    chrom_seq: &[u8],
    is_pos: bool,
    exons: &[(u32, u32)],
    start_genomic: u32,
    cds_start_phase: u8,
    ejc_dist: usize,
) -> Option<OrfEval> {
    if exons.is_empty() {
        return Some(OrfEval {
            start_preserved: false,
            start_codon: None,
            aa_len: None,
            stop_genomic: None,
            is_ptc: false,
        });
    }
    let chrom_len = chrom_seq.len() as u32;
    let mut ordered: Vec<(u32, u32)> = Vec::with_capacity(exons.len());
    if is_pos {
        ordered.extend_from_slice(exons);
    } else {
        ordered.extend(exons.iter().rev().copied());
    }

    let mut total_len = 0usize;
    for &(s, e) in &ordered {
        if s < 1 || e < s || e > chrom_len {
            return None;
        }
        total_len += ((e as u64) - (s as u64) + 1) as usize;
    }

    let mut tx_seq: Vec<u8> = Vec::with_capacity(total_len);
    let mut exon_tx_starts: Vec<usize> = Vec::with_capacity(ordered.len());
    let mut start_tx_pos: Option<usize> = None;

    for &(s, e) in &ordered {
        let tx_off = tx_seq.len();
        exon_tx_starts.push(tx_off);
        if s <= start_genomic && start_genomic <= e {
            let local = if is_pos {
                (start_genomic - s) as usize
            } else {
                (e - start_genomic) as usize
            };
            start_tx_pos = Some(tx_off + local + (cds_start_phase as usize));
        }
        let slice = &chrom_seq[(s - 1) as usize..e as usize];
        if is_pos {
            tx_seq.extend(slice.iter().map(|b| match b.to_ascii_uppercase() {
                b'U' => b'T',
                other => other,
            }));
        } else {
            let rc = revcomp(slice);
            tx_seq.extend(rc.iter().map(|b| match b.to_ascii_uppercase() {
                b'U' => b'T',
                other => other,
            }));
        }
    }

    // Last exon-exon junction is the 0-based start of the final exon (None for single-exon tx).
    let last_jnc: Option<usize> = if exon_tx_starts.len() >= 2 {
        exon_tx_starts.last().copied()
    } else {
        None
    };

    let Some(spos) = start_tx_pos else {
        return Some(OrfEval {
            start_preserved: false,
            start_codon: None,
            aa_len: None,
            stop_genomic: None,
            is_ptc: false,
        });
    };
    if spos + 3 > tx_seq.len() {
        return Some(OrfEval {
            start_preserved: false,
            start_codon: None,
            aa_len: None,
            stop_genomic: None,
            is_ptc: false,
        });
    }
    let start_codon = [tx_seq[spos], tx_seq[spos + 1], tx_seq[spos + 2]];

    // Helper mapping a 0-based 5'->3' transcript coordinate back to 1-based genomic coord.
    let tx_to_genomic = |tpos: usize| -> Option<u32> {
        let mut cursor = 0usize;
        for &(s, e) in &ordered {
            let len = ((e as u64) - (s as u64) + 1) as usize;
            if tpos < cursor + len {
                let d = (tpos - cursor) as u32;
                return Some(if is_pos { s + d } else { e - d });
            }
            cursor += len;
        }
        None
    };

    // Translate 5'->3' from `spos` in steps of 3 until first in-frame stop codon
    let mut p = spos;
    let mut stop_pos: Option<usize> = None;
    while p + 3 <= tx_seq.len() {
        if is_stop_codon(&tx_seq[p..p + 3]) {
            stop_pos = Some(p);
            break;
        }
        p += 3;
    }

    match stop_pos {
        Some(sp) => {
            let aa_len = (sp - spos) / 3;
            let stop_end = sp + 3;
            let dist = match last_jnc {
                Some(jnc) if stop_end < jnc => jnc - stop_end,
                _ => 0,
            };
            let is_ptc = dist > ejc_dist;
            Some(OrfEval {
                start_preserved: true,
                start_codon: Some(start_codon),
                aa_len: Some(aa_len),
                stop_genomic: tx_to_genomic(sp),
                is_ptc,
            })
        }
        None => Some(OrfEval {
            start_preserved: true,
            start_codon: Some(start_codon),
            aa_len: None,
            stop_genomic: None,
            is_ptc: false,
        }),
    }
}

/// Annotation result appended to one `.diff.gz` row.
#[derive(Clone, Debug)]
struct EventAnnotation {
    ref_tx: String,
    region: &'static str,
    event_len_bp: Option<u32>,
    frame_effect: &'static str,
    delta_aa: Option<i64>,
    ptc_inc: Option<bool>,
    ptc_exc: Option<bool>,
    consequence: &'static str,
}

impl EventAnnotation {
    fn na(event_len_bp: Option<u32>) -> Self {
        Self {
            ref_tx: "NA".to_owned(),
            region: "NA",
            event_len_bp,
            frame_effect: "NA",
            delta_aa: None,
            ptc_inc: None,
            ptc_exc: None,
            consequence: "NA",
        }
    }

    fn fmt_columns(&self) -> String {
        let len_s = self
            .event_len_bp
            .map(|v| v.to_string())
            .unwrap_or_else(|| "NA".to_owned());
        let daa_s = self
            .delta_aa
            .map(|v| v.to_string())
            .unwrap_or_else(|| "NA".to_owned());
        let pi_s = match self.ptc_inc {
            Some(true) => "true",
            Some(false) => "false",
            None => "NA",
        };
        let pe_s = match self.ptc_exc {
            Some(true) => "true",
            Some(false) => "false",
            None => "NA",
        };
        format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            self.ref_tx, self.region, len_s, self.frame_effect, daa_s, pi_s, pe_s, self.consequence
        )
    }
}

fn classify_region(tx: &GtfTx, ev_start: u32, ev_end: u32) -> &'static str {
    if tx.cds_len == 0 {
        return "ncRNA";
    }
    if tx.is_pos {
        if ev_end < tx.cds_min {
            "5UTR"
        } else if ev_start > tx.cds_max {
            "3UTR"
        } else {
            "CDS"
        }
    } else if ev_start > tx.cds_max {
        "5UTR"
    } else if ev_end < tx.cds_min {
        "3UTR"
    } else {
        "CDS"
    }
}

type ExonList = Vec<(u32, u32)>;

/// Trim an exon edge for `AA`/`AD` events (including interior tandem sub-nodes) without ever
/// splitting one exon into two exons and fabricating a fake exon-exon junction.
fn trim_exon_edge(exons: &[(u32, u32)], ev: (u32, u32), trim_left_genomic: bool) -> Vec<(u32, u32)> {
    let (es, ee) = ev;
    let mut out = Vec::with_capacity(exons.len());
    for &(s, e) in exons {
        if e < es || s > ee {
            out.push((s, e));
        } else if trim_left_genomic {
            // Drop everything up through `ee` within this exon, keeping `(ee + 1, e)` if non-empty
            if e > ee {
                out.push((ee + 1, e));
            }
        } else {
            // Drop everything from `es` onward within this exon, keeping `(s, es - 1)` if non-empty
            if s < es {
                out.push((s, es - 1));
            }
        }
    }
    out
}

/// Build included and excluded exon lists for a splicing event relative to `tx`.
fn build_inc_exc_exons(tx: &GtfTx, ev_type: &str, ev: (u32, u32)) -> (ExonList, ExonList) {
    let (es, ee) = ev;
    match ev_type {
        "AF" => {
            // Alternative First exon: included isoform starts at `ev`, clipping any exon that
            // spans across `ev` rather than dropping its downstream coding body.
            let mut inc_raw: Vec<(u32, u32)> = vec![ev];
            if tx.is_pos {
                for &(s, e) in &tx.exons {
                    if e > ee {
                        inc_raw.push((s.max(ee.saturating_add(1)), e));
                    }
                }
            } else {
                for &(s, e) in &tx.exons {
                    if s < es {
                        inc_raw.push((s, e.min(es.saturating_sub(1))));
                    }
                }
            }
            let inc = normalize_intervals(&inc_raw);
            let exc = trim_exon_edge(&tx.exons, ev, tx.is_pos);
            (inc, exc)
        }
        "AL" => {
            // Alternative Last exon: included isoform terminates at `ev`, clipping any composite
            // terminal exon that contains `ev` rather than dropping its upstream coding body.
            let mut inc_raw: Vec<(u32, u32)> = vec![ev];
            if tx.is_pos {
                for &(s, e) in &tx.exons {
                    if s < es {
                        inc_raw.push((s, e.min(es.saturating_sub(1))));
                    }
                }
            } else {
                for &(s, e) in &tx.exons {
                    if e > ee {
                        inc_raw.push((s.max(ee.saturating_add(1)), e));
                    }
                }
            }
            let inc = normalize_intervals(&inc_raw);
            let exc = trim_exon_edge(&tx.exons, ev, !tx.is_pos);
            (inc, exc)
        }
        "AA" | "AD" => {
            // Strand-aware edge trimming/extension so tandem AA/AD sub-nodes never split an exon
            // into two exons with a spurious internal exon-exon junction.
            let inc = union_interval(&tx.exons, ev);
            let trim_left_genomic = (tx.is_pos && ev_type == "AA") || (!tx.is_pos && ev_type == "AD");
            let exc = trim_exon_edge(&tx.exons, ev, trim_left_genomic);
            (inc, exc)
        }
        // CE (annotated OR unannotated intronic cryptic exon), RI, TS, TE:
        // - For unannotated intronic CE: union inserts `ev` cleanly between flanking exons; subtract keeps `tx.exons`.
        // - For annotated CE: union keeps `tx.exons`; subtract removes `ev`.
        // - For RI: union merges flanking exons + intron into one continuous exon; subtract restores spliced exons.
        _ => {
            let inc = union_interval(&tx.exons, ev);
            let exc = subtract_interval(&tx.exons, ev);
            (inc, exc)
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn annotate_single_event(
    gtf: &GtfAnnotIndex,
    chrom_seq: Option<&[u8]>,
    ev_chrom: &str,
    gene_id: &str,
    ev_start: u32,
    ev_end: u32,
    is_pos: bool,
    ev_type: &str,
    ejc_dist: usize,
) -> EventAnnotation {
    let ev_len_u64 = (ev_end as u64).saturating_sub(ev_start as u64).saturating_add(1);
    let ev_len = u32::try_from(ev_len_u64).unwrap_or(u32::MAX);
    let Some(tx) = select_reference_tx(gtf, gene_id, ev_chrom, is_pos, ev_start, ev_end) else {
        if ev_type == "BS" {
            return EventAnnotation {
                ref_tx: "NA".to_owned(),
                region: "NA",
                event_len_bp: Some(ev_len),
                frame_effect: "Circular_RNA",
                delta_aa: None,
                ptc_inc: None,
                ptc_exc: None,
                consequence: "Circular_RNA",
            };
        }
        return EventAnnotation::na(Some(ev_len));
    };

    let region = classify_region(tx, ev_start, ev_end);

    // Circular back-splicing events
    if ev_type == "BS" {
        return EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region,
            event_len_bp: Some(ev_len),
            frame_effect: "Circular_RNA",
            delta_aa: None,
            ptc_inc: None,
            ptc_exc: None,
            consequence: "Circular_RNA",
        };
    }

    // Non-coding genes
    if region == "ncRNA" {
        return EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region: "ncRNA",
            event_len_bp: Some(ev_len),
            frame_effect: "NA",
            delta_aa: None,
            ptc_inc: None,
            ptc_exc: None,
            consequence: "Non-coding",
        };
    }

    // Pure 5'UTR or 3'UTR events (coding gene, outside annotated CDS bounds)
    if region == "5UTR" || region == "3UTR" {
        return EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region,
            event_len_bp: Some(ev_len),
            frame_effect: "UTR_Only",
            delta_aa: Some(0),
            ptc_inc: Some(false),
            ptc_exc: Some(false),
            consequence: "UTR_Only",
        };
    }

    // CDS event: requires chromosome sequence from FASTA
    let Some(seq) = chrom_seq else {
        return EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region: "CDS",
            event_len_bp: Some(ev_len),
            frame_effect: "NA",
            delta_aa: None,
            ptc_inc: None,
            ptc_exc: None,
            consequence: "NA",
        };
    };

    let start_genomic = tx.cds_start_genomic;
    let (inc_exons, exc_exons) = build_inc_exc_exons(tx, ev_type, (ev_start, ev_end));

    let ref_eval = evaluate_isoform_orf(
        seq,
        tx.is_pos,
        &tx.exons,
        start_genomic,
        tx.cds_start_phase,
        ejc_dist,
    );
    let inc_eval = evaluate_isoform_orf(
        seq,
        tx.is_pos,
        &inc_exons,
        start_genomic,
        tx.cds_start_phase,
        ejc_dist,
    );
    let exc_eval = evaluate_isoform_orf(
        seq,
        tx.is_pos,
        &exc_exons,
        start_genomic,
        tx.cds_start_phase,
        ejc_dist,
    );

    let (Some(inc), Some(exc)) = (inc_eval, exc_eval) else {
        return EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region: "CDS",
            event_len_bp: Some(ev_len),
            frame_effect: "NA",
            delta_aa: None,
            ptc_inc: None,
            ptc_exc: None,
            consequence: "NA",
        };
    };

    let ref_start_codon = ref_eval.as_ref().and_then(|r| r.start_codon);
    let inc_start_ok = inc.start_preserved
        && (ref_start_codon.is_none() || inc.start_codon == ref_start_codon);
    let exc_start_ok = exc.start_preserved
        && (ref_start_codon.is_none() || exc.start_codon == ref_start_codon);

    let delta_aa = match (inc.aa_len, exc.aa_len) {
        (Some(a), Some(b)) if inc_start_ok && exc_start_ok => Some(a as i64 - b as i64),
        _ => None,
    };

    let ptc_inc = if inc_start_ok { Some(inc.is_ptc) } else { None };
    let ptc_exc = if exc_start_ok { Some(exc.is_ptc) } else { None };

    // 1. Disrupted start codon on either isoform
    if !inc_start_ok || !exc_start_ok {
        return EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region: "CDS",
            event_len_bp: Some(ev_len),
            frame_effect: "Start_or_Stop_Altered",
            delta_aa,
            ptc_inc,
            ptc_exc,
            consequence: "Start_or_Stop_Altered",
        };
    }

    // Compute CDS-only length difference (excluding UTR bases so events overlapping a stop codon
    // plus a non-mod-3 3'UTR tail are not mislabeled as internal frameshifts).
    let cds_overlap_len = |exons: &[(u32, u32)]| -> u64 {
        exons
            .iter()
            .filter_map(|&(s, e)| {
                let lo = s.max(tx.cds_min);
                let hi = e.min(tx.cds_max);
                (lo <= hi).then(|| (hi as u64) - (lo as u64) + 1)
            })
            .sum()
    };
    let inc_len = cds_overlap_len(&inc_exons);
    let exc_len = cds_overlap_len(&exc_exons);
    let is_mod3 = inc_len.abs_diff(exc_len).is_multiple_of(3);
    let overlaps_native_stop = if tx.is_pos {
        ev_start <= tx.cds_max && ev_end >= tx.cds_max.saturating_sub(2)
    } else {
        ev_start <= tx.cds_min.saturating_add(2) && ev_end >= tx.cds_min
    };

    // 2. Differential NMD-PTC (50-nt EJC rule)
    if inc.is_ptc && !exc.is_ptc {
        let fe = if ev_type == "AL" {
            "Start_or_Stop_Altered"
        } else if is_mod3 {
            "In-frame_PTC"
        } else {
            "Frameshift"
        };
        return EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region: "CDS",
            event_len_bp: Some(ev_len),
            frame_effect: fe,
            delta_aa,
            ptc_inc: Some(true),
            ptc_exc: Some(false),
            consequence: "NMD_on_Inclusion",
        };
    }
    if !inc.is_ptc && exc.is_ptc {
        let fe = if is_mod3 {
            "In-frame_PTC"
        } else {
            "Frameshift"
        };
        return EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region: "CDS",
            event_len_bp: Some(ev_len),
            frame_effect: fe,
            delta_aa,
            ptc_inc: Some(false),
            ptc_exc: Some(true),
            consequence: "NMD_on_Exclusion",
        };
    }
    if inc.is_ptc && exc.is_ptc {
        let fe = if is_mod3 {
            "In-frame_PTC"
        } else {
            "Frameshift"
        };
        return EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region: "CDS",
            event_len_bp: Some(ev_len),
            frame_effect: fe,
            delta_aa,
            ptc_inc: Some(true),
            ptc_exc: Some(true),
            consequence: "PTC_Both",
        };
    }

    // 3. Missing stop codon (nonstop / run-through) or AL truncating CDS in terminal exon
    if inc.aa_len.is_none() || exc.aa_len.is_none() || ev_type == "AL" || ev_type == "AF" {
        return EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region: "CDS",
            event_len_bp: Some(ev_len),
            frame_effect: "Start_or_Stop_Altered",
            delta_aa,
            ptc_inc: Some(inc.is_ptc),
            ptc_exc: Some(exc.is_ptc),
            consequence: "Start_or_Stop_Altered",
        };
    }

    // 4. Event downstream of an identical upstream in-frame stop (zero ORF change)
    if inc.aa_len == exc.aa_len && inc.stop_genomic == exc.stop_genomic {
        return EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region: "CDS",
            event_len_bp: Some(ev_len),
            frame_effect: "UTR_Only",
            delta_aa: Some(0),
            ptc_inc: Some(inc.is_ptc),
            ptc_exc: Some(exc.is_ptc),
            consequence: "UTR_Only",
        };
    }

    // 5. Non-NMD frameshift vs. in-frame CDS vs. stop-codon alteration
    if overlaps_native_stop && inc.stop_genomic != exc.stop_genomic {
        EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region: "CDS",
            event_len_bp: Some(ev_len),
            frame_effect: "Start_or_Stop_Altered",
            delta_aa,
            ptc_inc: Some(inc.is_ptc),
            ptc_exc: Some(exc.is_ptc),
            consequence: "Start_or_Stop_Altered",
        }
    } else if !is_mod3 {
        EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region: "CDS",
            event_len_bp: Some(ev_len),
            frame_effect: "Frameshift",
            delta_aa,
            ptc_inc: Some(inc.is_ptc),
            ptc_exc: Some(exc.is_ptc),
            consequence: "Frameshift_NoNMD",
        }
    } else if inc.stop_genomic == exc.stop_genomic {
        EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region: "CDS",
            event_len_bp: Some(ev_len),
            frame_effect: "In-frame",
            delta_aa,
            ptc_inc: Some(inc.is_ptc),
            ptc_exc: Some(exc.is_ptc),
            consequence: "In-frame_CDS",
        }
    } else {
        // Length divisible by 3, yet stop codon moved (e.g. in-frame stop in final exon or
        // native stop codon overlapped/replaced without triggering NMD)
        let fe = if inc.aa_len < exc.aa_len {
            "In-frame_PTC"
        } else {
            "Start_or_Stop_Altered"
        };
        EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region: "CDS",
            event_len_bp: Some(ev_len),
            frame_effect: fe,
            delta_aa,
            ptc_inc: Some(inc.is_ptc),
            ptc_exc: Some(exc.is_ptc),
            consequence: "Start_or_Stop_Altered",
        }
    }
}

/// Parse `chrom:start-end` (handling colons inside contig names via `rsplit_once(':')`).
fn parse_event_coord(coord: &str) -> Option<(&str, u32, u32)> {
    let (chrom, range) = coord.rsplit_once(':')?;
    let (s_str, e_str) = range.split_once('-')?;
    let s: u32 = s_str.parse().ok()?;
    let e: u32 = e_str.parse().ok()?;
    if s < 1 || e < s {
        return None;
    }
    Some((chrom, s, e))
}

struct ParsedDiffRow {
    raw_line: String,
    gene_id: String,
    chrom: Option<String>,
    ev_start: u32,
    ev_end: u32,
    is_pos: bool,
    ev_type: String,
}

/// Resolve `-i <delta.diff.gz | out.manifest.json>` to `(diff_path, optional_manifest_path)`.
pub fn resolve_annotate_input(input_path: &Path) -> Result<(PathBuf, Option<PathBuf>)> {
    let s = input_path.to_string_lossy();
    if s.ends_with(".manifest.json") || s.ends_with(".json") {
        let manifest = DeltaManifest::read(input_path)?;
        let diff_rel = manifest.files.diff.as_deref().ok_or_else(|| {
            LangurError::InvalidParam(format!(
                "manifest '{}' has no splicing diff file (files.diff is null; cannot run langur annotate on --dge-only output)",
                input_path.display()
            ))
        })?;
        let diff_path = resolve_manifest_member(input_path, diff_rel);
        Ok((diff_path, Some(input_path.to_path_buf())))
    } else {
        // Check if a sibling `<stem>.manifest.json` exists alongside the input `.diff.gz`
        let stem = strip_delta_output_suffix(input_path);
        let sibling_manifest = PathBuf::from(format!("{stem}.manifest.json"));
        let manifest_opt = if sibling_manifest.is_file() {
            Some(sibling_manifest)
        } else {
            None
        };
        Ok((input_path.to_path_buf(), manifest_opt))
    }
}

/// Run `langur annotate` end-to-end: load GTF exon/CDS annotations, stream genome FASTA
/// one chromosome at a time, annotate every row of the differential splicing table, write
/// `<out>` (gzipped if ending with `.gz`, else plain TSV), and atomically update any
/// associated `<out>.manifest.json`.
pub fn annotate_diff_file(
    gtf_path: &Path,
    fasta_path: &Path,
    input_path: &Path,
    out_path: &Path,
    cfg: &AnnotateConfig,
) -> Result<AnnotateSummary> {
    cfg.validate()?;

    let (diff_path, manifest_path_opt) = resolve_annotate_input(input_path)?;
    let explicit_manifest_input = {
        let s = input_path.to_string_lossy();
        s.ends_with(".manifest.json") || s.ends_with(".json")
    };

    // Prevent clobbering any input file (diff, manifest, GTF, or FASTA) in-place!
    let norm_out = out_path.canonicalize().unwrap_or_else(|_| out_path.to_path_buf());
    let mut protected_inputs: Vec<(&str, &Path)> = vec![
        ("input splicing table", diff_path.as_path()),
        ("input path", input_path),
        ("GTF annotation", gtf_path),
        ("genome FASTA", fasta_path),
    ];
    if let Some(ref mp) = manifest_path_opt {
        protected_inputs.push(("manifest JSON", mp.as_path()));
    }
    for (label, p) in protected_inputs {
        let norm_in = p.canonicalize().unwrap_or_else(|_| p.to_path_buf());
        if norm_in == norm_out {
            return Err(LangurError::InvalidParam(format!(
                "output path '{}' must differ from {label} '{}' (refusing to overwrite input in-place)",
                out_path.display(),
                p.display()
            )));
        }
    }

    // 1. Read input `.diff(.gz)` rows preserving original lines and exact ordering
    let mut diff_reader = open_text_or_gz_fifo_safe(&diff_path)?;
    let mut header_line = String::new();
    let mut is_first = true;
    loop {
        header_line.clear();
        let n = diff_reader.read_line(&mut header_line)?;
        if n == 0 {
            return Err(LangurError::InvalidParam(format!(
                "empty differential splicing file '{}'",
                diff_path.display()
            )));
        }
        let s = if is_first {
            is_first = false;
            header_line.strip_prefix('\u{FEFF}').unwrap_or(&header_line)
        } else {
            header_line.as_str()
        };
        let t = s.trim_end_matches(&['\r', '\n'][..]);
        if !t.is_empty() {
            header_line = t.to_owned();
            break;
        }
    }

    let hdr_cols: Vec<&str> = header_line.split('\t').collect();
    if hdr_cols
        .iter()
        .any(|&c| c == "Consequence" || c == "Ref_Tx")
    {
        return Err(LangurError::InvalidParam(format!(
            "input '{}' already contains langur annotate columns ('Ref_Tx' / 'Consequence'); pass the original .diff.gz instead",
            diff_path.display()
        )));
    }
    let gene_ci = hdr_cols
        .iter()
        .position(|&c| c == "Gene")
        .ok_or_else(|| {
            LangurError::InvalidParam(format!(
                "missing 'Gene' column in '{}'",
                diff_path.display()
            ))
        })?;
    let coord_ci = hdr_cols
        .iter()
        .position(|&c| c == "Coord")
        .ok_or_else(|| {
            LangurError::InvalidParam(format!(
                "missing 'Coord' column in '{}'",
                diff_path.display()
            ))
        })?;
    let strand_ci = hdr_cols
        .iter()
        .position(|&c| c == "Strand")
        .ok_or_else(|| {
            LangurError::InvalidParam(format!(
                "missing 'Strand' column in '{}'",
                diff_path.display()
            ))
        })?;
    let type_ci = hdr_cols
        .iter()
        .position(|&c| c == "Type")
        .ok_or_else(|| {
            LangurError::InvalidParam(format!(
                "missing 'Type' column in '{}'",
                diff_path.display()
            ))
        })?;
    let max_req_ci = gene_ci.max(coord_ci).max(strand_ci).max(type_ci);

    let mut rows: Vec<ParsedDiffRow> = Vec::new();
    let mut by_chrom: FxHashMap<String, Vec<usize>> = FxHashMap::default();
    let mut line_buf = String::new();
    loop {
        line_buf.clear();
        let n = diff_reader.read_line(&mut line_buf)?;
        if n == 0 {
            break;
        }
        let raw = line_buf.trim_end_matches(&['\r', '\n'][..]);
        if raw.is_empty() {
            continue;
        }
        let cols: Vec<&str> = raw.split('\t').collect();
        let row_idx = rows.len();
        if cols.len() <= max_req_ci {
            rows.push(ParsedDiffRow {
                raw_line: raw.to_owned(),
                gene_id: String::new(),
                chrom: None,
                ev_start: 0,
                ev_end: 0,
                is_pos: true,
                ev_type: String::new(),
            });
            continue;
        }
        let gene_id = cols[gene_ci].to_owned();
        let ev_type = cols[type_ci].to_owned();
        let is_pos = cols[strand_ci] != "-";
        if let Some((chrom, s, e)) = parse_event_coord(cols[coord_ci]) {
            by_chrom.entry(chrom.to_owned()).or_default().push(row_idx);
            rows.push(ParsedDiffRow {
                raw_line: raw.to_owned(),
                gene_id,
                chrom: Some(chrom.to_owned()),
                ev_start: s,
                ev_end: e,
                is_pos,
                ev_type,
            });
        } else {
            rows.push(ParsedDiffRow {
                raw_line: raw.to_owned(),
                gene_id,
                chrom: None,
                ev_start: 0,
                ev_end: 0,
                is_pos,
                ev_type,
            });
        }
    }

    // 2. Load GTF exon & CDS annotations
    let gtf = load_annotation_gtf(gtf_path)?;

    // 3. Stream FASTA one chromosome at a time, annotating rows on each chrom in parallel
    let mut results: Vec<Option<EventAnnotation>> = vec![None; rows.len()];
    let mut matched_chroms = 0usize;
    let mut seen_chroms: FxHashSet<String> = FxHashSet::default();

    if !by_chrom.is_empty() {
        let mut fa = open_fasta_reader_fifo_safe(fasta_path)?;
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
            let Some(row_indices) = by_chrom.get(chrom_name) else {
                continue;
            };
            matched_chroms += 1;
            let seq = rec.seq();
            let annotated_chunk: Vec<(usize, EventAnnotation)> = row_indices
                .par_iter()
                .map(|&ri| {
                    let r = &rows[ri];
                    let ann = annotate_single_event(
                        &gtf,
                        Some(&seq),
                        chrom_name,
                        &r.gene_id,
                        r.ev_start,
                        r.ev_end,
                        r.is_pos,
                        &r.ev_type,
                        cfg.ejc_dist,
                    );
                    (ri, ann)
                })
                .collect();
            for (ri, ann) in annotated_chunk {
                results[ri] = Some(ann);
            }
        }
        if matched_chroms == 0 {
            eprintln!(
                "langur annotate: WARNING — none of the {} chromosomes in '{}' matched any contig in '{}' (check chr-prefix naming, e.g. 'chr1' vs '1').",
                by_chrom.len(),
                diff_path.display(),
                fasta_path.display()
            );
        }
    }

    // Fill any rows whose chromosome wasn't in FASTA (still classifies UTR / ncRNA / BS cleanly!)
    for (ri, slot) in results.iter_mut().enumerate() {
        if slot.is_some() {
            continue;
        }
        let r = &rows[ri];
        if let Some(ref ev_chrom) = r.chrom {
            *slot = Some(annotate_single_event(
                &gtf,
                None,
                ev_chrom,
                &r.gene_id,
                r.ev_start,
                r.ev_end,
                r.is_pos,
                &r.ev_type,
                cfg.ejc_dist,
            ));
        } else {
            *slot = Some(EventAnnotation::na(None));
        }
    }

    // 4. Write output table (gzipped when ending with `.gz`, else plain TSV)
    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|source| LangurError::IoPath {
                path: parent.to_path_buf(),
                source,
            })?;
        }
    }

    let mut summary = AnnotateSummary {
        total_events: rows.len(),
        ..Default::default()
    };

    let out_header = format!(
        "{header_line}\tRef_Tx\tRegion\tEvent_Len_bp\tFrame_Effect\tDelta_AA\tPTC_Inc\tPTC_Exc\tConsequence\n"
    );

    let write_rows = |writer: &mut dyn Write, sum: &mut AnnotateSummary| -> io::Result<()> {
        writer.write_all(out_header.as_bytes())?;
        let mut line_out = String::with_capacity(256);
        for (r, ann_opt) in rows.iter().zip(results.iter()) {
            let ann = ann_opt.as_ref().expect("all rows populated");
            match ann.consequence {
                "NMD_on_Inclusion" => {
                    sum.annotated_coding += 1;
                    sum.nmd_on_inclusion += 1;
                }
                "NMD_on_Exclusion" => {
                    sum.annotated_coding += 1;
                    sum.nmd_on_exclusion += 1;
                }
                "PTC_Both" => {
                    sum.annotated_coding += 1;
                    sum.ptc_both += 1;
                }
                "In-frame_CDS" => {
                    sum.annotated_coding += 1;
                    sum.in_frame_cds += 1;
                }
                "Frameshift_NoNMD" => {
                    sum.annotated_coding += 1;
                    sum.frameshift_no_nmd += 1;
                }
                "Start_or_Stop_Altered" => {
                    sum.annotated_coding += 1;
                    sum.start_or_stop_altered += 1;
                }
                "UTR_Only" => sum.utr_only += 1,
                "Non-coding" => sum.non_coding += 1,
                "Circular_RNA" => sum.circular_rna += 1,
                _ => sum.unannotated_na += 1,
            }
            line_out.clear();
            line_out.push_str(&r.raw_line);
            line_out.push('\t');
            line_out.push_str(&ann.fmt_columns());
            line_out.push('\n');
            writer.write_all(line_out.as_bytes())?;
        }
        Ok(())
    };

    let out_is_gz = out_path.to_string_lossy().ends_with(".gz");
    let out_file = File::create(out_path).map_err(|source| LangurError::IoPath {
        path: out_path.to_path_buf(),
        source,
    })?;
    if out_is_gz {
        let mut enc = GzEncoder::new(BufWriter::with_capacity(256 * 1024, out_file), Compression::fast());
        write_rows(&mut enc, &mut summary)?;
        let mut bw = enc.finish()?;
        bw.flush()?;
    } else {
        let mut bw = BufWriter::with_capacity(256 * 1024, out_file);
        write_rows(&mut bw, &mut summary)?;
        bw.flush()?;
    }

    // 5. Atomically update manifest.json if provided or present as sibling
    if let Some(mpath) = manifest_path_opt {
        match DeltaManifest::read(&mpath) {
            Ok(mut manifest) => {
                let mdir = mpath
                    .parent()
                    .filter(|d| !d.as_os_str().is_empty())
                    .unwrap_or_else(|| Path::new("."));
                let abs_mdir = mdir.canonicalize().unwrap_or_else(|_| mdir.to_path_buf());
                let abs_out = out_path
                    .canonicalize()
                    .unwrap_or_else(|_| out_path.to_path_buf());
                manifest.files.annotated = Some(relative_path_string(&abs_mdir, &abs_out));
                manifest.modalities.annotated = true;
                manifest.summary.events_nmd_inc = summary.nmd_on_inclusion;
                manifest.summary.events_nmd_exc = summary.nmd_on_exclusion;
                manifest.write_atomic(&mpath)?;
                summary.updated_manifest = Some(mpath);
            }
            Err(e) if explicit_manifest_input => return Err(e),
            Err(e) => {
                eprintln!(
                    "langur annotate: WARNING — could not update sibling manifest '{}': {e}",
                    mpath.display()
                );
            }
        }
    }

    Ok(summary)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Read;

    fn read_gz_or_plain(path: &Path) -> String {
        let mut r = open_text_or_gz_fifo_safe(path).unwrap();
        let mut out = String::new();
        r.read_to_string(&mut out).unwrap();
        out
    }

    /// Build a stop-free coding repeat sequence (GCC = Ala) of exact length `n` bp.
    fn coding_filler(n: usize) -> String {
        let pat = b"GCCGCTGCA"; // Ala-Ala-Ala, zero stop codons in any reading frame or revcomp (TGC/AGC/GGC)
        let mut s = String::with_capacity(n);
        for i in 0..n {
            s.push(pat[i % pat.len()] as char);
        }
        s
    }

    #[test]
    fn test_annotate_comprehensive_plus_minus_cryptic_ejc_tags_utr_ncrna_bs() {
        let dir = tempfile::tempdir().unwrap();

        // Build a synthetic 12,000 bp chromosome filled with stop-free sequence ('G'/'C' rich)
        let mut chr = coding_filler(12_000).into_bytes();

        // ------------------------------------------------------------------
        // Gene 1 (+ strand, chr1:101..2500):
        //   Exon 1: 101..300 (200 bp; 5'UTR 101..150, CDS starts at 151 -> ATG at 151..153, 150 bp CDS in E1)
        //   Intron 1: 301..700 (400 bp) -> contains UNANNOTATED CRYPTIC EXON at 451..510 (60 bp) with in-frame TAA at 466..468!
        //   Exon 2 (annotated cassette 9 bp microexon): 701..709 (9 bp, stop-free GCCGCTGCA -> +3 AA, In-frame_CDS!)
        //   Exon 3 (annotated 34 bp PTBP2-like exon): 1001..1034 (34 bp; skipping frameshifts Exon 4!)
        //   Exon 4: 1301..1600 (300 bp; in-frame on inclusion; when Exon 3 is skipped, shift by -34 = +2 mod 3!
        //           Place a frameshift-only stop codon TAA at 1360..1362 -> in exc frame! Wait: let's check exact frame below)
        //   Exon 5 (last exon): 2001..2400 (400 bp; native stop TAA at 2100..2102, 3'UTR 2103..2400)
        // ------------------------------------------------------------------
        // Let's verify exact CDS lengths for Gene 1 (+ strand):
        //   E1 CDS: 151..=300 -> 150 bp (50 codons, phase 0 at end)
        //   E2: 701..=709 -> 9 bp (3 codons, phase 0 at end)
        //   E3: 1001..=1034 -> 34 bp (11 codons + 1 bp)
        //   E4: 1301..=1600 -> 300 bp -> together E3+E4 = 334 bp; let's make E4 = 1301..=1598 (298 bp) so E3+E4 = 332 bp?
        //   Better: make E3 = 1001..=1034 (34 bp) and E4 = 1301..=1602 (302 bp) -> E3+E4 = 336 bp (exact 112 codons)!
        //   E5: 2001..=2400 -> native TAA at 2101..=2103 (index 2100..2103, 100 bp into E5? 2001..=2100 is 100 bp -> not div by 3!
        //   Make native TAA at 2100..=2102 -> 2001..=2099 is 99 bp (33 codons), TAA at 2100..=2102 (0-based 2099..2102)!
        chr[150..153].copy_from_slice(b"ATG");
        // Cryptic exon at 451..=510 (60 bp, 0-based 450..510): phase 0 at 451 -> TAA at 466..=468 (0-based 465..468)
        // Distance from cryptic stop (end 468) to last EEJ (end of E4) is > 340 nt > 50 nt -> NMD_on_Inclusion!
        chr[465..468].copy_from_slice(b"TAA");
        // When E3 (34 bp) is SKIPPED, E4 starts at offset 150+9 = 159 (div by 3!) instead of 159+34 = 193 (1 mod 3)!
        // Wait: in INCLUDED isoform (T_MANE = E1+E2+E3+E4+E5):
        //   E4 starts at CDS offset 159 + 34 = 193 (1 mod 3 -> E4 base 0 is codon pos 1, base 1 is codon pos 2, base 2 is codon pos 0).
        // In EXCLUDED isoform (skipping E3):
        //   E4 starts at CDS offset 159 (0 mod 3 -> E4 base 0 is codon pos 0!).
        // So putting TAA at E4 offset 30..33 (0-based 1300+30 = 1330..1333):
        //   - In INCLUDED isoform: offset 193+30 = 223 (1 mod 3 -> NOT a codon start! Read as xTA / Axx -> NO stop!).
        //   - In EXCLUDED isoform: offset 159+30 = 189 (0 mod 3 -> STOP CODON TAA! 302 - 33 = 269 nt before last EEJ > 50 nt -> NMD_on_Exclusion!).
        chr[1330..1333].copy_from_slice(b"TAA");
        // Native stop codon in E5 (2001..=2400): at E5 offset 99..102 (0-based 2000+99 = 2099..2102)
        // Wait: in INCLUDED isoform, E5 starts at 159 + 336 = 495 (0 mod 3), so offset +99 is 0 mod 3 -> TAA!
        chr[2099..2102].copy_from_slice(b"TAA");

        // ------------------------------------------------------------------
        // Gene 2 (- strand, chr1:3001..4600):
        //   5'->3' exons on '-' strand are reversed:
        //   Exon 1 (5'-most): 4301..=4600 (300 bp); 5'UTR 4501..=4600; CDS starts at 4500 -> revcomp(CAT) = ATG at 4498..=4500 (0-based 4497..4500)
        //     CDS in Exon 1: 4301..=4500 = 200 bp? Make 4301..=4498 = 198 bp -> set CDS start at 4498 (CAT at 4496..=4498, 0-based 4495..4498) -> 4301..=4498 = 198 bp (66 codons)!
        //   Intron 1: 3701..=4300 -> UNANNOTATED CRYPTIC EXON at 3901..=3960 (60 bp, 0-based 3900..3960)
        //     In '-' strand 5'->3', cryptic exon runs from 3960 down to 3901; put revcomp(TAA) = TTA at 3943..=3945 (0-based 3942..3945), offset 15..18 (0 mod 3 -> TAA!)
        //   Exon 2 (annotated): 3401..=3700 (300 bp, 100 codons)
        //   Exon 3 (last exon, 3'-most): 3001..=3200 (200 bp); native stop at offset 60..63 (3138..=3140 -> 0-based 3137..3140 = TTA -> revcomp TAA)
        // ------------------------------------------------------------------
        chr[4495..4498].copy_from_slice(b"CAT"); // revcomp = ATG at 4498..4496
        chr[3942..3945].copy_from_slice(b"TTA"); // revcomp = TAA at offset 15..18 of cryptic exon
        chr[3137..3140].copy_from_slice(b"TTA"); // revcomp = TAA at offset 60..63 of Exon 3

        // ------------------------------------------------------------------
        // Gene 3 (+ strand, exact 49 nt vs 51 nt EJC boundary test, chr1:5001..6500):
        //   Exon 1: 5001..=5150 (150 bp; CDS starts at 5001 -> ATG at 5001..=5003; 50 codons)
        //   Exon 2 (penultimate exon): 5401..=5550 (150 bp; last EEJ is at end of Exon 2 = tx offset 300)
        //     - Test A (AA extension 5340..=5400? Simpler: two CE exons inserted before Exon 2, or directly inside Exon 2 via AD/CE!):
        //     Let's put two clean test genes 3A (49 nt before last EEJ -> Frameshift_NoNMD / Start_or_Stop_Altered, PTC_Inc=false)
        //     and 3B (51 nt before last EEJ -> NMD_on_Inclusion, PTC_Inc=true)!
        //   Gene 3A (+ strand):
        //     E1: 5001..=5090 (90 bp, ATG at 5001..5003)
        //     E2 (penultimate): 5301..=5390 (90 bp; 30 codons -> total E1+E2 = 180 bp -> last_jnc = 180)
        //     Insert a 52 bp cryptic CE at 5151..=5202? Better: make E2 = 5301..=5352 (52 bp) ->
        //     When CE (6 bp, 5151..=5156) has TAA at 5154..=5156 (offset 3..6), stop_end = 90 + 6 = 96;
        //     then E2 adds 52 bp before last_jnc = 90 + 6 + 52 = 148 -> wait: dist = 148 - 96 = 52!
        //     Even cleaner: E2 has length 49 bp (5301..=5349) for Gene 3A and 51 bp (6301..=6351) for Gene 3B,
        //     and the cryptic CE (5151..=5156 / 6151..=6156) ends with TAA at its last 3 bases!
        //     Then stop_end == end of CE, so dist_to_last_jnc == len(E2) = EXACTLY 49 nt vs 51 nt!
        // ------------------------------------------------------------------
        // Gene 3A (49 nt): E1=5001..=5090 (90 bp), E2=5301..=5349 (49 bp), E3=5601..=5750 (150 bp; native TAA at E3 offset 2..5 -> 90+49=139=1 mod 3 -> put TAA at E3 offset 2..5 = 5603..5605)
        chr[5000..5003].copy_from_slice(b"ATG");
        chr[5153..5156].copy_from_slice(b"TAA"); // CE 5151..=5156 ends with TAA -> dist = len(E2) = 49 nt <= 50 -> PTC=false!
        chr[5602..5605].copy_from_slice(b"TAA"); // native stop in E3 (offset 90+49+2=141 = 47*3)

        // Gene 3B (51 nt): E1=6001..=6090 (90 bp), E2=6301..=6351 (51 bp), E3=6601..=6750 (150 bp; native TAA at E3 offset 0..3 = 6601..6603)
        chr[6000..6003].copy_from_slice(b"ATG");
        chr[6153..6156].copy_from_slice(b"TAA"); // CE 6151..=6156 ends with TAA -> dist = len(E2) = 51 nt > 50 -> PTC=true!
        chr[6600..6603].copy_from_slice(b"TAA"); // native stop in E3 (offset 90+51=141 = 47*3)

        // ------------------------------------------------------------------
        // Gene 4 (+ strand, RI & AA/AD & MANE_Select priority test, chr1:7001..8500):
        //   T_LONG_OTHER (longer CDS, no MANE tag): E1=7001..=7300, E2=7501..=7800, E3=8101..=8400
        //   T_MANE (shorter CDS, tag "MANE_Select"): E1=7061..=7300 (ATG at 7061), E2=7501..=7650, E3=8101..=8300 (TAA at 8191..=8193)
        //   Intron 1 (7301..=7500, 200 bp) has TAA at 7316..=7318 -> RI triggers NMD_on_Inclusion!
        //   AA extension (7491..=7500, 10 bp abutting E2) -> 10 % 3 != 0, frameshift TAA at 7512..=7514? Wait:
        //   In T_MANE: E1=240 bp (0 mod 3), E2=150 bp (0 mod 3), E3=200 bp (TAA at offset 90 -> 8191..=8193).
        //   With 10 bp AA (7491..=7500), E2 starts at offset 250 (1 mod 3), put TAA at 7514..=7516 (offset 250+14=264 = 0 mod 3; 134 nt before last EEJ -> NMD_on_Inclusion!).
        // ------------------------------------------------------------------
        chr[7000..7003].copy_from_slice(b"ATG");
        chr[7060..7063].copy_from_slice(b"ATG");
        chr[7315..7318].copy_from_slice(b"TAA"); // RI stop in intron 1 (offset 240+15=255 = 0 mod 3)
        chr[7513..7516].copy_from_slice(b"TAA"); // AA frameshift stop in E2 (in normal frame: offset 240+13=253 != 0 mod 3; in +10bp AA frame: 250+13=263? Wait: 7514 is 0-based 7513, offset in E2 is 7514-7501=13 -> 250+13=263 (2 mod 3)! Make it 7515..=7517 -> offset 14 -> 250+14=264 (0 mod 3)!)
        chr[7513..7516].copy_from_slice(b"GCC");
        chr[7514..7517].copy_from_slice(b"TAA"); // 1-based 7515..7517 -> E2 offset 14 -> inc offset 240+10+14 = 264 (0 mod 3!); exc offset 240+14 = 254 (2 mod 3!)
        chr[8190..8193].copy_from_slice(b"TAA"); // native stop in E3

        let fa_path = dir.path().join("ref.fa");
        std::fs::write(&fa_path, format!(">chr1\n{}\n", String::from_utf8(chr).unwrap())).unwrap();

        let gtf_txt = "\
\u{FEFF}chr1\tT\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1_MANE\"; tag \"MANE_Select\";
chr1\tT\tCDS\t151\t300\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1_MANE\"; tag \"MANE_Select\";
chr1\tT\texon\t701\t709\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1_MANE\"; tag \"MANE_Select\";
chr1\tT\tCDS\t701\t709\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1_MANE\"; tag \"MANE_Select\";
chr1\tT\texon\t1001\t1034\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1_MANE\"; tag \"MANE_Select\";
chr1\tT\tCDS\t1001\t1034\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1_MANE\"; tag \"MANE_Select\";
chr1\tT\texon\t1301\t1602\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1_MANE\"; tag \"MANE_Select\";
chr1\tT\tCDS\t1301\t1602\t.\t+\t2\tgene_id \"G1\"; transcript_id \"T1_MANE\"; tag \"MANE_Select\";
chr1\tT\texon\t2001\t2400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1_MANE\"; tag \"MANE_Select\";
chr1\tT\tCDS\t2001\t2099\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1_MANE\"; tag \"MANE_Select\";
chr1\tT\texon\t4301\t4600\t.\t-\t.\tgene_id \"G2\"; transcript_id \"T2_CANON\"; tag \"Ensembl_canonical\";
chr1\tT\tCDS\t4301\t4498\t.\t-\t0\tgene_id \"G2\"; transcript_id \"T2_CANON\"; tag \"Ensembl_canonical\";
chr1\tT\texon\t3401\t3700\t.\t-\t.\tgene_id \"G2\"; transcript_id \"T2_CANON\"; tag \"Ensembl_canonical\";
chr1\tT\tCDS\t3401\t3700\t.\t-\t0\tgene_id \"G2\"; transcript_id \"T2_CANON\"; tag \"Ensembl_canonical\";
chr1\tT\texon\t3001\t3200\t.\t-\t.\tgene_id \"G2\"; transcript_id \"T2_CANON\"; tag \"Ensembl_canonical\";
chr1\tT\tCDS\t3141\t3200\t.\t-\t0\tgene_id \"G2\"; transcript_id \"T2_CANON\"; tag \"Ensembl_canonical\";
chr1\tT\texon\t5001\t5090\t.\t+\t.\tgene_id \"G3A\"; transcript_id \"T3A\";
chr1\tT\tCDS\t5001\t5090\t.\t+\t0\tgene_id \"G3A\"; transcript_id \"T3A\";
chr1\tT\texon\t5301\t5349\t.\t+\t.\tgene_id \"G3A\"; transcript_id \"T3A\";
chr1\tT\tCDS\t5301\t5349\t.\t+\t0\tgene_id \"G3A\"; transcript_id \"T3A\";
chr1\tT\texon\t5601\t5750\t.\t+\t.\tgene_id \"G3A\"; transcript_id \"T3A\";
chr1\tT\tCDS\t5601\t5602\t.\t+\t2\tgene_id \"G3A\"; transcript_id \"T3A\";
chr1\tT\texon\t6001\t6090\t.\t+\t.\tgene_id \"G3B\"; transcript_id \"T3B\";
chr1\tT\tCDS\t6001\t6090\t.\t+\t0\tgene_id \"G3B\"; transcript_id \"T3B\";
chr1\tT\texon\t6301\t6351\t.\t+\t.\tgene_id \"G3B\"; transcript_id \"T3B\";
chr1\tT\tCDS\t6301\t6351\t.\t+\t0\tgene_id \"G3B\"; transcript_id \"T3B\";
chr1\tT\texon\t6601\t6750\t.\t+\t.\tgene_id \"G3B\"; transcript_id \"T3B\";
chr1\tT\tCDS\t6601\t6603\t.\t+\t0\tgene_id \"G3B\"; transcript_id \"T3B\";
chr1\tT\texon\t7001\t7300\t.\t+\t.\tgene_id \"G4\"; transcript_id \"T4_LONGER_NONMANE\";
chr1\tT\tCDS\t7001\t7300\t.\t+\t0\tgene_id \"G4\"; transcript_id \"T4_LONGER_NONMANE\";
chr1\tT\texon\t7501\t7800\t.\t+\t.\tgene_id \"G4\"; transcript_id \"T4_LONGER_NONMANE\";
chr1\tT\tCDS\t7501\t7800\t.\t+\t0\tgene_id \"G4\"; transcript_id \"T4_LONGER_NONMANE\";
chr1\tT\texon\t8101\t8400\t.\t+\t.\tgene_id \"G4\"; transcript_id \"T4_LONGER_NONMANE\";
chr1\tT\tCDS\t8101\t8400\t.\t+\t0\tgene_id \"G4\"; transcript_id \"T4_LONGER_NONMANE\";
chr1\tT\texon\t7061\t7300\t.\t+\t.\tgene_id \"G4\"; transcript_id \"T4_MANE\"; tag \"MANE_Select\";
chr1\tT\tCDS\t7061\t7300\t.\t+\t0\tgene_id \"G4\"; transcript_id \"T4_MANE\"; tag \"MANE_Select\";
chr1\tT\texon\t7501\t7650\t.\t+\t.\tgene_id \"G4\"; transcript_id \"T4_MANE\"; tag \"MANE_Select\";
chr1\tT\tCDS\t7501\t7650\t.\t+\t0\tgene_id \"G4\"; transcript_id \"T4_MANE\"; tag \"MANE_Select\";
chr1\tT\texon\t8101\t8300\t.\t+\t.\tgene_id \"G4\"; transcript_id \"T4_MANE\"; tag \"MANE_Select\";
chr1\tT\tCDS\t8101\t8190\t.\t+\t0\tgene_id \"G4\"; transcript_id \"T4_MANE\"; tag \"MANE_Select\";
chr1\tT\texon\t9001\t9300\t.\t+\t.\tgene_id \"G_NC\"; transcript_id \"T_NC1\";
chr1\tT\texon\t9501\t9800\t.\t+\t.\tgene_id \"G_NC\"; transcript_id \"T_NC1\";
";
        let gtf_path = dir.path().join("ref.gtf");
        std::fs::write(&gtf_path, gtf_txt).unwrap();

        let diff_txt = "\
Gene\tNode\tCoord\tStrand\tType\tPsi_A\tPsi_B\tDeltaPsi\tPvalue\tFDR
G1\t2\tchr1:701-709\t+\tCE\t0.80\t0.10\t0.70\t1e-5\t1e-4
G1\t10\tchr1:451-510\t+\tCE\t0.80\t0.01\t0.79\t1e-8\t1e-7
G1\t3\tchr1:1001-1034\t+\tCE\t0.10\t0.90\t-0.80\t1e-6\t1e-5
G1\t1\tchr1:105-140\t+\tCE\t0.50\t0.50\t0.00\t0.9\t0.9
G1\t5\tchr1:2200-2300\t+\tTE\t0.50\t0.50\t0.00\t0.9\t0.9
G1\t99\tchr1:701-1602\t+\tBS\t0.20\t0.05\t0.15\t1e-3\t1e-2
G2\t2\tchr1:3901-3960\t-\tCE\t0.75\t0.02\t0.73\t1e-7\t1e-6
G3A\t2\tchr1:5151-5156\t+\tCE\t0.60\t0.10\t0.50\t1e-4\t1e-3
G3B\t2\tchr1:6151-6156\t+\tCE\t0.60\t0.10\t0.50\t1e-4\t1e-3
G4\t2\tchr1:7301-7500\t+\tRI\t0.50\t0.05\t0.45\t1e-4\t1e-3
G4\t3\tchr1:7491-7500\t+\tAA\t0.50\t0.05\t0.45\t1e-4\t1e-3
G_NC\t1\tchr1:9001-9300\t+\tCE\t0.50\t0.20\t0.30\t1e-2\t5e-2
";
        let diff_path = dir.path().join("delta.diff");
        std::fs::write(&diff_path, diff_txt).unwrap();
        let out_path = dir.path().join("delta.annotated.diff.gz");

        let sum = annotate_diff_file(
            &gtf_path,
            &fa_path,
            &diff_path,
            &out_path,
            &AnnotateConfig::default(),
        )
        .unwrap();

        assert_eq!(sum.total_events, 12);
        let txt = read_gz_or_plain(&out_path);
        let rows: Vec<Vec<&str>> = txt
            .lines()
            .skip(1)
            .map(|l| l.split('\t').collect())
            .collect();
        assert_eq!(rows.len(), 12);

        // Columns: 0..10 original, 10=Ref_Tx, 11=Region, 12=Event_Len_bp, 13=Frame_Effect, 14=Delta_AA, 15=PTC_Inc, 16=PTC_Exc, 17=Consequence
        // Row 0: 9 bp microexon -> In-frame_CDS, Delta_AA = +3
        assert_eq!((rows[0][10], rows[0][11], rows[0][12], rows[0][13], rows[0][14], rows[0][15], rows[0][16], rows[0][17]),
            ("T1_MANE", "CDS", "9", "In-frame", "3", "false", "false", "In-frame_CDS"));
        // Row 1: unannotated + strand cryptic exon -> NMD_on_Inclusion
        assert_eq!((rows[1][10], rows[1][11], rows[1][15], rows[1][16], rows[1][17]),
            ("T1_MANE", "CDS", "true", "false", "NMD_on_Inclusion"));
        // Row 2: 34 bp PTBP2-like exon -> NMD_on_Exclusion
        assert_eq!((rows[2][10], rows[2][11], rows[2][12], rows[2][13], rows[2][15], rows[2][16], rows[2][17]),
            ("T1_MANE", "CDS", "34", "Frameshift", "false", "true", "NMD_on_Exclusion"));
        // Row 3: 5UTR -> UTR_Only
        assert_eq!((rows[3][11], rows[3][13], rows[3][17]), ("5UTR", "UTR_Only", "UTR_Only"));
        // Row 4: 3UTR -> UTR_Only
        assert_eq!((rows[4][11], rows[4][13], rows[4][17]), ("3UTR", "UTR_Only", "UTR_Only"));
        // Row 5: BS -> Circular_RNA
        assert_eq!((rows[5][13], rows[5][15], rows[5][16], rows[5][17]), ("Circular_RNA", "NA", "NA", "Circular_RNA"));
        // Row 6: '-' strand unannotated cryptic exon -> NMD_on_Inclusion
        assert_eq!((rows[6][10], rows[6][11], rows[6][15], rows[6][16], rows[6][17]),
            ("T2_CANON", "CDS", "true", "false", "NMD_on_Inclusion"));
        // Row 7: exact 49 nt EJC boundary -> PTC_Inc = false (NOT NMD!)
        assert_eq!((rows[7][15], rows[7][16]), ("false", "false"));
        assert_ne!(rows[7][17], "NMD_on_Inclusion");
        // Row 8: exact 51 nt EJC boundary -> PTC_Inc = true (NMD_on_Inclusion!)
        assert_eq!((rows[8][15], rows[8][16], rows[8][17]), ("true", "false", "NMD_on_Inclusion"));
        // Row 9: RI on G4 -> picks T4_MANE over longer non-MANE transcript, NMD_on_Inclusion
        assert_eq!((rows[9][10], rows[9][11], rows[9][15], rows[9][16], rows[9][17]),
            ("T4_MANE", "CDS", "true", "false", "NMD_on_Inclusion"));
        // Row 10: AA frameshift extension on G4 -> T4_MANE, NMD_on_Inclusion
        assert_eq!((rows[10][10], rows[10][11], rows[10][13], rows[10][15], rows[10][16], rows[10][17]),
            ("T4_MANE", "CDS", "Frameshift", "true", "false", "NMD_on_Inclusion"));
        // Row 11: Non-coding gene -> ncRNA / Non-coding
        assert_eq!((rows[11][10], rows[11][11], rows[11][17]), ("T_NC1", "ncRNA", "Non-coding"));
    }

    #[test]
    fn test_annotate_audit_hardening_ptc_both_chrom_stop_codon_af_al_tandem_aa_clobber() {
        let dir = tempfile::tempdir().unwrap();
        let mut chr1 = coding_filler(6_000).into_bytes();
        let mut chr2 = coding_filler(3_000).into_bytes();

        // Gene A (chr1, +): 3'UTR intron > 50 nt after native stop -> BOTH inc and exc have is_ptc == true!
        //   E1: 101..=160 (60 bp, ATG at 101..=103)
        //   E2 (9 bp cassette): 201..=209 (in-frame)
        //   E3: 301..=420 (120 bp, TAA at 331..=333 -> 87 nt before E3/E4 last EEJ > 50 nt!)
        //   E4 (3'UTR exon): 601..=800
        // Also has a longer NMD transcript vs shorter protein_coding transcript (transcript-line tags!)
        chr1[100..103].copy_from_slice(b"ATG");
        chr1[330..333].copy_from_slice(b"TAA");

        // Gene B (chr1, +): GENCODE stop_codon separated from CDS (CDS ends at 1297, stop_codon is 1298..=1300)
        //   E1: 1001..=1200 (ATG at 1001..=1003), E2: 1251..=1500 (CDS 1251..=1297, stop_codon 1298..=1300 TAA)
        //   Event overlapping 1298..=1320 (AL) must classify as CDS/Start_or_Stop_Altered, NOT 3UTR/UTR_Only!
        chr1[1000..1003].copy_from_slice(b"ATG");
        chr1[1297..1300].copy_from_slice(b"TAA");

        // Gene C (chr1, +): Composite terminal exon E2 = 2201..=2500 containing AL sub-node 2401..=2500.
        //   E1: 2001..=2100 (ATG at 2001..=2003), E2: 2201..=2500 (TAA at 2450..=2452)
        //   AL clipping must preserve (2201..=2400) in `inc`!
        chr1[2000..2003].copy_from_slice(b"ATG");
        chr1[2449..2452].copy_from_slice(b"TAA");

        // Gene D (chr1, +): Single-exon coding gene (3001..=3300), AF/CE removing the whole exon
        //   must yield empty `exc` -> Start_or_Stop_Altered (NOT exc == inc!).
        chr1[3000..3003].copy_from_slice(b"ATG");
        chr1[3210..3213].copy_from_slice(b"TAA");

        // Gene E (chr1, +): Tandem AA interior sub-node (4210..=4221 inside E2=4201..=4500)
        //   must trim left edge of E2 to (4222..=4500) rather than splitting E2 into two exons!
        chr1[4000..4003].copy_from_slice(b"ATG");
        chr1[4400..4403].copy_from_slice(b"TAA");

        // Gene PAR (same transcript_id "T_PAR" on chr1 and chr2!)
        chr1[5000..5003].copy_from_slice(b"ATG");
        chr1[5198..5201].copy_from_slice(b"TAA"); // offset 198 = 66*3
        chr2[100..103].copy_from_slice(b"ATG");
        chr2[298..301].copy_from_slice(b"TAA"); // offset 198 = 66*3

        // Write UTF-8 BOM-prefixed FASTA!
        let fa_path = dir.path().join("bom_ref.fa");
        std::fs::write(
            &fa_path,
            format!(
                "\u{FEFF}>chr1\n{}\n>chr2\n{}\n",
                String::from_utf8(chr1).unwrap(),
                String::from_utf8(chr2).unwrap()
            ),
        )
        .unwrap();

        let gtf_txt = "\
chr1\tT\ttranscript\t101\t800\t.\t+\t.\tgene_id \"GA\"; transcript_id \"TA_PC\"; transcript_biotype \"protein_coding\"; tag \"basic,MANE Select\";
chr1\tT\texon\t101\t160\t.\t+\t.\tgene_id \"GA\"; transcript_id \"TA_PC\";
chr1\tT\tCDS\t101\t160\t.\t+\t0\tgene_id \"GA\"; transcript_id \"TA_PC\";
chr1\tT\texon\t201\t209\t.\t+\t.\tgene_id \"GA\"; transcript_id \"TA_PC\";
chr1\tT\tCDS\t201\t209\t.\t+\t0\tgene_id \"GA\"; transcript_id \"TA_PC\";
chr1\tT\texon\t301\t420\t.\t+\t.\tgene_id \"GA\"; transcript_id \"TA_PC\";
chr1\tT\tCDS\t301\t330\t.\t+\t0\tgene_id \"GA\"; transcript_id \"TA_PC\";
chr1\tT\texon\t601\t800\t.\t+\t.\tgene_id \"GA\"; transcript_id \"TA_PC\";
chr1\tT\ttranscript\t101\t800\t.\t+\t.\tgene_id \"GA\"; transcript_id \"TA_NMD_LONGER\"; transcript_biotype \"nonsense_mediated_decay\";
chr1\tT\texon\t101\t420\t.\t+\t.\tgene_id \"GA\"; transcript_id \"TA_NMD_LONGER\";
chr1\tT\tCDS\t101\t420\t.\t+\t0\tgene_id \"GA\"; transcript_id \"TA_NMD_LONGER\";
chr1\tT\texon\t601\t800\t.\t+\t.\tgene_id \"GA\"; transcript_id \"TA_NMD_LONGER\";
chr1\tT\texon\t1001\t1200\t.\t+\t.\tgene_id \"GB\"; transcript_id \"TB\";
chr1\tT\tCDS\t1001\t1200\t.\t+\t0\tgene_id \"GB\"; transcript_id \"TB\";
chr1\tT\texon\t1251\t1500\t.\t+\t.\tgene_id \"GB\"; transcript_id \"TB\";
chr1\tT\tCDS\t1251\t1297\t.\t+\t0\tgene_id \"GB\"; transcript_id \"TB\";
chr1\tT\tstop_codon\t1298\t1300\t.\t+\t0\tgene_id \"GB\"; transcript_id \"TB\";
chr1\tT\texon\t2001\t2100\t.\t+\t.\tgene_id \"GC\"; transcript_id \"TC\";
chr1\tT\tCDS\t2001\t2100\t.\t+\t0\tgene_id \"GC\"; transcript_id \"TC\";
chr1\tT\texon\t2201\t2500\t.\t+\t.\tgene_id \"GC\"; transcript_id \"TC\";
chr1\tT\tCDS\t2201\t2449\t.\t+\t0\tgene_id \"GC\"; transcript_id \"TC\";
chr1\tT\texon\t3001\t3300\t.\t+\t.\tgene_id \"GD\"; transcript_id \"TD\";
chr1\tT\tCDS\t3001\t3210\t.\t+\t0\tgene_id \"GD\"; transcript_id \"TD\";
chr1\tT\texon\t4001\t4100\t.\t+\t.\tgene_id \"GE\"; transcript_id \"TE\";
chr1\tT\tCDS\t4001\t4100\t.\t+\t0\tgene_id \"GE\"; transcript_id \"TE\";
chr1\tT\texon\t4201\t4500\t.\t+\t.\tgene_id \"GE\"; transcript_id \"TE\";
chr1\tT\tCDS\t4201\t4400\t.\t+\t0\tgene_id \"GE\"; transcript_id \"TE\";
chr1\tT\texon\t5001\t5300\t.\t+\t.\tgene_id \"GPAR.1\"; transcript_id \"T_PAR\";
chr1\tT\tCDS\t5001\t5200\t.\t+\t0\tgene_id \"GPAR.1\"; transcript_id \"T_PAR\";
chr2\tT\texon\t101\t400\t.\t+\t.\tgene_id \"GPAR.2\"; transcript_id \"T_PAR\";
chr2\tT\tCDS\t101\t300\t.\t+\t0\tgene_id \"GPAR.2\"; transcript_id \"T_PAR\";
";
        let gtf_path = dir.path().join("ref.gtf");
        std::fs::write(&gtf_path, gtf_txt).unwrap();

        let diff_txt = "\
Gene\tNode\tCoord\tStrand\tType\tPsi_A\tPsi_B\tDeltaPsi\tPvalue\tFDR
GA\t1\tchr1:201-209\t+\tCE\t0.5\t0.5\t0.0\t0.5\t0.5
GB\t2\tchr1:1298-1320\t+\tAL\t0.5\t0.1\t0.4\t1e-3\t1e-2
GC\t2\tchr1:2401-2500\t+\tAL\t0.5\t0.1\t0.4\t1e-3\t1e-2
GD\t1\tchr1:3001-3300\t+\tAF\t0.5\t0.1\t0.4\t1e-3\t1e-2
GE\t2\tchr1:4210-4221\t+\tAA\t0.5\t0.1\t0.4\t1e-3\t1e-2
GPAR\t1\tchr2:150-158\t+\tCE\t0.5\t0.1\t0.4\t1e-3\t1e-2
";
        let diff_path = dir.path().join("delta.diff");
        std::fs::write(&diff_path, diff_txt).unwrap();
        let out_path = dir.path().join("delta.annotated.diff.gz");

        // Clobbering GTF or FASTA must be rejected upfront
        assert!(annotate_diff_file(&gtf_path, &fa_path, &diff_path, &gtf_path, &AnnotateConfig::default()).is_err());
        assert!(annotate_diff_file(&gtf_path, &fa_path, &diff_path, &fa_path, &AnnotateConfig::default()).is_err());

        let sum = annotate_diff_file(
            &gtf_path,
            &fa_path,
            &diff_path,
            &out_path,
            &AnnotateConfig::default(),
        )
        .unwrap();
        assert_eq!(sum.ptc_both, 1);

        let txt = read_gz_or_plain(&out_path);
        let rows: Vec<Vec<&str>> = txt.lines().skip(1).map(|l| l.split('\t').collect()).collect();
        // Row 0: GA selects TA_PC (protein_coding + transcript-line MANE Select) over longer NMD transcript, and classifies both-PTC as PTC_Both
        assert_eq!((rows[0][10], rows[0][15], rows[0][16], rows[0][17]), ("TA_PC", "true", "true", "PTC_Both"));
        // Row 1: GB stop_codon overlap -> CDS / Start_or_Stop_Altered (NOT 3UTR / UTR_Only)
        assert_eq!((rows[1][11], rows[1][17]), ("CDS", "Start_or_Stop_Altered"));
        // Row 2: GC AL clipping preserves upstream coding exon body (2201..=2400) so start & ORF stay intact
        assert_eq!(rows[2][11], "CDS");
        assert_eq!(rows[2][17], "Start_or_Stop_Altered");
        // Row 3: GD single-exon AF removal yields empty exc -> Start_or_Stop_Altered (not exc == inc)
        assert_eq!(rows[3][17], "Start_or_Stop_Altered");
        // Row 4: GE tandem AA interior sub-node trimmed cleanly without fabricating a fake EEJ (PTC=false!)
        assert_eq!((rows[4][15], rows[4][16]), ("false", "false"));
        // Row 5: GPAR on chr2 resolves chr2's T_PAR independently of chr1's T_PAR -> In-frame_CDS (+3 AA)
        assert_eq!((rows[5][10], rows[5][11], rows[5][14], rows[5][17]), ("T_PAR", "CDS", "3", "In-frame_CDS"));

        // Re-annotating an already-annotated file must be rejected cleanly
        let out2 = dir.path().join("double_annotated.diff.gz");
        assert!(annotate_diff_file(&gtf_path, &fa_path, &out_path, &out2, &AnnotateConfig::default()).is_err());

        // Regression test for High #1: transcript_biotype="nonsense_mediated_decay" on a `transcript`
        // line must NOT be overwritten back to `1` by subsequent `exon`/`CDS` lines omitting biotype!
        let gtf_bt = dir.path().join("biotype_sticky.gtf");
        std::fs::write(
            &gtf_bt,
            "chr1\tT\ttranscript\t101\t420\t.\t+\t.\tgene_id \"GBIO\"; transcript_id \"T_NMD_LONG\"; transcript_biotype \"nonsense_mediated_decay\";\n\
             chr1\tT\texon\t101\t420\t.\t+\t.\tgene_id \"GBIO\"; transcript_id \"T_NMD_LONG\";\n\
             chr1\tT\tCDS\t101\t420\t.\t+\t0\tgene_id \"GBIO\"; transcript_id \"T_NMD_LONG\";\n\
             chr1\tT\texon\t101\t300\t.\t+\t.\tgene_id \"GBIO\"; transcript_id \"T_UNTAGGED_SHORT\";\n\
             chr1\tT\tCDS\t101\t220\t.\t+\t0\tgene_id \"GBIO\"; transcript_id \"T_UNTAGGED_SHORT\";\n",
        )
        .unwrap();
        let idx_bt = load_annotation_gtf(&gtf_bt).unwrap();
        let txs = &idx_bt.by_gene["GBIO"];
        assert_eq!(txs[0].tx_id, "T_UNTAGGED_SHORT");
        assert_eq!(txs[0].biotype_rank, 1);
        assert_eq!(txs[1].tx_id, "T_NMD_LONG");
        assert_eq!(txs[1].biotype_rank, 2);

        // Regression test for Milestone 0 Low #5:
        // (a) Event overlapping native stop codon + non-mod-3 3'UTR tail (with both isoforms having
        //     non-PTC stop codons) -> Start_or_Stop_Altered (NOT Frameshift_NoNMD)
        // (b) Mod-3 exon strictly downstream of native stop codon -> UTR_Only (NOT In-frame_CDS)
        let dir2 = tempfile::tempdir().unwrap();
        let mut seq2 = "GCCGCTGCA".repeat(200).into_bytes();
        seq2[100..103].copy_from_slice(b"ATG"); // CDS starts at 101
        seq2[247..250].copy_from_slice(b"TAA"); // Native stop at 248..250 (within 50 nt of EEJ at 280 -> not PTC)
        seq2[261..264].copy_from_slice(b"TGA"); // Downstream backup stop at 262..264 for exc (within 50 nt of 280 -> not PTC)
        let fa2 = dir2.path().join("m0.fa");
        std::fs::write(&fa2, format!(">chr1\n{}\n", String::from_utf8(seq2).unwrap())).unwrap();
        let gtf2 = dir2.path().join("m0.gtf");
        std::fs::write(
            &gtf2,
            "chr1\tT\texon\t101\t280\t.\t+\t.\tgene_id \"GSTOP\"; transcript_id \"TS1\";\n\
             chr1\tT\tCDS\t101\t247\t.\t+\t0\tgene_id \"GSTOP\"; transcript_id \"TS1\";\n\
             chr1\tT\tstop_codon\t248\t250\t.\t+\t0\tgene_id \"GSTOP\"; transcript_id \"TS1\";\n\
             chr1\tT\texon\t601\t660\t.\t+\t.\tgene_id \"GSTOP\"; transcript_id \"TS1\";\n",
        )
        .unwrap();
        let diff2 = dir2.path().join("m0.diff");
        std::fs::write(
            &diff2,
            "Gene\tNode\tCoord\tStrand\tType\tPsi_A\tPsi_B\tDeltaPsi\tPvalue\tFDR\n\
             GSTOP\t1\tchr1:248-255\t+\tAD\t0.8\t0.1\t0.7\t1e-6\t1e-5\n\
             GSTOP\t2\tchr1:601-660\t+\tCE\t0.8\t0.1\t0.7\t1e-6\t1e-5\n",
        )
        .unwrap();
        let out_m0 = dir2.path().join("m0.annot.diff.gz");
        annotate_diff_file(&gtf2, &fa2, &diff2, &out_m0, &AnnotateConfig::default()).unwrap();
        let txt_m0 = read_gz_or_plain(&out_m0);
        let rows_m0: Vec<Vec<&str>> = txt_m0.lines().skip(1).map(|l| l.split('\t').collect()).collect();
        // Row 0: 8-bp non-mod-3 AD overlapping native stop (248..250) + 5 bp of 3'UTR -> Start_or_Stop_Altered
        assert_eq!(rows_m0[0][17], "Start_or_Stop_Altered");
        // Row 1: 60-bp mod-3 CE in 3'UTR downstream of stop -> UTR_Only
        assert_eq!(rows_m0[1][17], "UTR_Only");
    }
}
