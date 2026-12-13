//! Biological consequence annotation (`langur annotate`): deterministic ORF,
//! frameshift, and 50-nt EJC NMD-PTC classification for every splicing event in
//! a `langur delta` `.diff.gz` table (including unannotated intronic cryptic `CE`
//! exons, annotated `CE`, `AA`, `AD`, `RI`, `AF`, `AL`, `IPA`, `TS`, `TE`, and `BS`).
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
use crate::discover::{read_fai_raw_span, try_load_validated_fai};
use crate::error::{LangurError, Result};
use crate::io::StreamingFastaReader;
use crate::seq::revcomp;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Cursor, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};

/// Configuration for `langur annotate`.
#[derive(Clone, Debug)]
pub struct AnnotateConfig {
    /// Distance threshold (nt) downstream of a termination codon to the last
    /// exon-exon junction (`dist > ejc_dist` triggers NMD / PTC prediction, default `50`).
    pub ejc_dist: usize,
    /// Optional sibling differential gene expression table (`<out>.dge.diff.gz`) to join
    /// per-gene DGE statistics (`DGE_Log2FC`, `DGE_Pvalue`, `DGE_FDR`) and compute
    /// event-level Splicing × DGE `Mechanism_Tag` classifications.
    pub dge_path: Option<PathBuf>,
    /// FDR significance threshold for `Mechanism_Tag` when `--dge` is supplied (default `0.05`).
    pub fdr_cut: f64,
    /// Minimum `|DeltaPsi|` threshold for 2-group splicing significance in `Mechanism_Tag` (default `0.10`).
    pub dpsi_cut: f64,
    /// Minimum `|Log2FC|` threshold for non-NMD/non-IPA DGE significance in `Mechanism_Tag` (default `0.50`).
    pub lfc_cut: f64,
}

impl Default for AnnotateConfig {
    fn default() -> Self {
        Self {
            ejc_dist: 50,
            dge_path: None,
            fdr_cut: 0.05,
            dpsi_cut: 0.10,
            lfc_cut: 0.50,
        }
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
        if !self.fdr_cut.is_finite() || self.fdr_cut <= 0.0 || self.fdr_cut > 1.0 {
            return Err(LangurError::InvalidParam(format!(
                "--fdr-cut must be finite and in (0, 1], got {}",
                self.fdr_cut
            )));
        }
        if !self.dpsi_cut.is_finite() || self.dpsi_cut < 0.0 || self.dpsi_cut > 1.0 {
            return Err(LangurError::InvalidParam(format!(
                "--dpsi-cut must be finite and in [0, 1], got {}",
                self.dpsi_cut
            )));
        }
        if !self.lfc_cut.is_finite() || self.lfc_cut < 0.0 {
            return Err(LangurError::InvalidParam(format!(
                "--lfc-cut must be finite and >= 0, got {}",
                self.lfc_cut
            )));
        }
        if let Some(ref dp) = self.dge_path {
            if !dp.is_file() {
                return Err(LangurError::InvalidParam(format!(
                    "--dge file not found: '{}'",
                    dp.display()
                )));
            }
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
    pub utr3_nmd_inc: usize,
    pub utr3_nmd_exc: usize,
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

struct AnnotTxAccum {
    tx_id: String,
    chrom_id: u32,
    gene_id: u32,
    is_pos: bool,
    biotype_rank: Option<u8>,
    tag_rank: u8,
    exons: Vec<(u32, u32)>,
    cds_segments: Vec<(u32, u32, u8)>,
    stop_codons: Vec<(u32, u32)>,
}

struct AnnotStringInterner {
    strings: Vec<String>,
    buckets: Vec<u32>,
    last_id: Option<u32>,
}

const ANNOT_EMPTY_SLOT: u32 = u32::MAX;

fn fnv1a_bytes(bytes: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &b in bytes {
        h ^= b as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    h
}

fn hash_annot_tx_key(chrom_id: u32, tx_id: &[u8]) -> u64 {
    let mut h = (chrom_id as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ 0xcbf2_9ce4_8422_2325;
    for &b in tx_id {
        h ^= b as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    h
}

impl AnnotStringInterner {
    fn new() -> Self {
        Self {
            strings: Vec::new(),
            buckets: Vec::new(),
            last_id: None,
        }
    }

    fn intern(&mut self, bytes: &[u8]) -> u32 {
        if let Some(id) = self.last_id {
            if self.strings[id as usize].as_bytes() == bytes {
                return id;
            }
        }
        let hash = fnv1a_bytes(bytes);
        if !self.buckets.is_empty() {
            let mask = self.buckets.len() - 1;
            let mut slot = (hash as usize) & mask;
            loop {
                let entry = self.buckets[slot];
                if entry == ANNOT_EMPTY_SLOT {
                    break;
                }
                if self.strings[entry as usize].as_bytes() == bytes {
                    self.last_id = Some(entry);
                    return entry;
                }
                slot = (slot + 1) & mask;
            }
        }
        let id = self.strings.len() as u32;
        let s = String::from_utf8_lossy(bytes).into_owned();
        self.strings.push(s);
        if self.strings.len() * 10 >= self.buckets.len() * 7 {
            let new_cap = (self.buckets.len() * 2).max(64);
            self.buckets = vec![ANNOT_EMPTY_SLOT; new_cap];
            let mask = new_cap - 1;
            for (i, st) in self.strings.iter().enumerate() {
                let h = fnv1a_bytes(st.as_bytes());
                let mut slot = (h as usize) & mask;
                while self.buckets[slot] != ANNOT_EMPTY_SLOT {
                    slot = (slot + 1) & mask;
                }
                self.buckets[slot] = i as u32;
            }
        } else {
            let mask = self.buckets.len() - 1;
            let mut slot = (hash as usize) & mask;
            while self.buckets[slot] != ANNOT_EMPTY_SLOT {
                slot = (slot + 1) & mask;
            }
            self.buckets[slot] = id;
        }
        self.last_id = Some(id);
        id
    }
}

struct AnnotTxIndex {
    buckets: Vec<u32>,
}

impl AnnotTxIndex {
    fn new() -> Self {
        Self {
            buckets: Vec::new(),
        }
    }

    fn get(&self, txs: &[AnnotTxAccum], chrom_id: u32, tx_id: &[u8]) -> Option<u32> {
        if self.buckets.is_empty() {
            return None;
        }
        let hash = hash_annot_tx_key(chrom_id, tx_id);
        let mask = self.buckets.len() - 1;
        let mut slot = (hash as usize) & mask;
        loop {
            let entry = self.buckets[slot];
            if entry == ANNOT_EMPTY_SLOT {
                return None;
            }
            let tx = &txs[entry as usize];
            if tx.chrom_id == chrom_id && tx.tx_id.as_bytes() == tx_id {
                return Some(entry);
            }
            slot = (slot + 1) & mask;
        }
    }

    fn insert(&mut self, txs: &[AnnotTxAccum], new_idx: u32) {
        if txs.len() * 10 >= self.buckets.len() * 7 {
            let new_cap = (self.buckets.len() * 2).max(64);
            self.buckets = vec![ANNOT_EMPTY_SLOT; new_cap];
            let mask = new_cap - 1;
            for (i, tx) in txs.iter().enumerate() {
                let h = hash_annot_tx_key(tx.chrom_id, tx.tx_id.as_bytes());
                let mut slot = (h as usize) & mask;
                while self.buckets[slot] != ANNOT_EMPTY_SLOT {
                    slot = (slot + 1) & mask;
                }
                self.buckets[slot] = i as u32;
            }
        } else {
            let tx = &txs[new_idx as usize];
            let h = hash_annot_tx_key(tx.chrom_id, tx.tx_id.as_bytes());
            let mask = self.buckets.len() - 1;
            let mut slot = (h as usize) & mask;
            while self.buckets[slot] != ANNOT_EMPTY_SLOT {
                slot = (slot + 1) & mask;
            }
            self.buckets[slot] = new_idx;
        }
    }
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

struct EintrRetryRead<R: Read>(R);

impl<R: Read> Read for EintrRetryRead<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        loop {
            match self.0.read(buf) {
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                other => return other,
            }
        }
    }
}

/// FIFO-safe, multi-member `.gz` / `bgzip`-safe reader returning a `BufReader` (`EINTR`-retrying).
pub(crate) fn open_text_or_gz_fifo_safe(path: &Path) -> Result<BufReader<Box<dyn Read + Send>>> {
    let mut file = File::open(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let (magic, n) = read_magic_2(&mut file).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let chained = Cursor::new(magic[..n].to_vec()).chain(EintrRetryRead(file));
    let boxed: Box<dyn Read + Send> = if n == 2 && magic == [0x1f, 0x8b] {
        Box::new(MultiGzDecoder::new(chained))
    } else {
        Box::new(chained)
    };
    Ok(BufReader::with_capacity(256 * 1024, boxed))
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
                let r = classify_biotype_bytes(val.as_bytes());
                biotype_rank = Some(match biotype_rank {
                    Some(prev) => prev.min(r),
                    None => r,
                });
            }
            "tag" => {
                for tok in val.split(',') {
                    let t = tok.trim().trim_matches('"');
                    let r = classify_tag_bytes(t.as_bytes());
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

fn classify_biotype_bytes(val: &[u8]) -> u8 {
    if val.eq_ignore_ascii_case(b"protein_coding") {
        0
    } else if val.eq_ignore_ascii_case(b"nonsense_mediated_decay")
        || val.eq_ignore_ascii_case(b"non_stop_decay")
    {
        2
    } else {
        1
    }
}

fn classify_tag_bytes(tok: &[u8]) -> u8 {
    if tok.eq_ignore_ascii_case(b"MANE_Select") || tok.eq_ignore_ascii_case(b"MANE Select") {
        0
    } else if tok.eq_ignore_ascii_case(b"Ensembl_canonical") {
        1
    } else if tok.eq_ignore_ascii_case(b"appris_principal_1") {
        2
    } else {
        3
    }
}

fn trim_ascii_ws(mut b: &[u8]) -> &[u8] {
    while let Some(&c) = b.first() {
        if c.is_ascii_whitespace() {
            b = &b[1..];
        } else {
            break;
        }
    }
    while let Some(&c) = b.last() {
        if c.is_ascii_whitespace() {
            b = &b[..b.len() - 1];
        } else {
            break;
        }
    }
    b
}

fn trim_ascii_quotes(mut b: &[u8]) -> &[u8] {
    while let Some(&b'"') = b.first() {
        b = &b[1..];
    }
    while let Some(&b'"') = b.last() {
        b = &b[..b.len() - 1];
    }
    b
}

fn parse_u32_ascii(bytes: &[u8]) -> Option<u32> {
    if bytes.is_empty() {
        return None;
    }
    let mut val: u32 = 0;
    for &b in bytes {
        if !b.is_ascii_digit() {
            return None;
        }
        val = val.checked_mul(10)?.checked_add((b - b'0') as u32)?;
    }
    Some(val)
}

fn gene_base_bytes(gid: &[u8]) -> &[u8] {
    match memchr::memchr(b'.', gid) {
        Some(pos) => &gid[..pos],
        None => gid,
    }
}

type ParsedGtfAttrsBytes<'a> = (Option<&'a [u8]>, Option<&'a [u8]>, u8, Option<u8>);

/// ASCII fast-path byte scanner matching `parse_gtf_attrs` exactly (with UTF-8 fallback when any byte >= 0x80 or 0x0B).
fn parse_gtf_attrs_bytes(attrs: &[u8]) -> ParsedGtfAttrsBytes<'_> {
    if attrs.iter().any(|&b| b >= 0x80 || b == 0x0B) {
        if let Ok(s) = std::str::from_utf8(attrs) {
            let (gid, tid, tr, br) = parse_gtf_attrs(s);
            return (gid.map(str::as_bytes), tid.map(str::as_bytes), tr, br);
        }
    }

    let mut gene_id: Option<&[u8]> = None;
    let mut tx_id: Option<&[u8]> = None;
    let mut tag_rank: u8 = 3;
    let mut biotype_rank: Option<u8> = None;

    let mut rest = attrs;
    while !rest.is_empty() {
        let part = match memchr::memchr(b';', rest) {
            Some(semi) => {
                let p = &rest[..semi];
                rest = &rest[semi + 1..];
                p
            }
            None => {
                let p = rest;
                rest = &[];
                p
            }
        };
        let part = trim_ascii_ws(part);
        if part.is_empty() {
            continue;
        }
        let mut sep = 0usize;
        while sep < part.len() && !part[sep].is_ascii_whitespace() && part[sep] != b'=' {
            sep += 1;
        }
        if sep >= part.len() {
            continue;
        }
        let key = &part[..sep];
        // Skip irrelevant GENCODE attributes before scanning/trimming values.
        let kind: u8 = match key {
            b"gene_id" => 1,
            b"transcript_id" => 2,
            b"transcript_biotype" | b"transcript_type" => 3,
            b"tag" => 4,
            _ => continue,
        };
        let val = trim_ascii_quotes(trim_ascii_ws(&part[sep + 1..]));
        if val.is_empty() {
            continue;
        }
        match kind {
            1 => gene_id = Some(val),
            2 => tx_id = Some(val),
            3 => {
                let r = classify_biotype_bytes(val);
                biotype_rank = Some(match biotype_rank {
                    Some(prev) => prev.min(r),
                    None => r,
                });
            }
            4 => {
                let mut vrest = val;
                while !vrest.is_empty() {
                    let tok = match memchr::memchr(b',', vrest) {
                        Some(comma) => {
                            let t = &vrest[..comma];
                            vrest = &vrest[comma + 1..];
                            t
                        }
                        None => {
                            let t = vrest;
                            vrest = &[];
                            t
                        }
                    };
                    let t = trim_ascii_quotes(trim_ascii_ws(tok));
                    let r = classify_tag_bytes(t);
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

#[allow(dead_code)]
fn load_annotation_gtf(path: &Path) -> Result<GtfAnnotIndex> {
    load_annotation_gtf_with_filter(path, None)
}

fn load_annotation_gtf_with_filter(
    path: &Path,
    needed_gene_bases: Option<&FxHashSet<Vec<u8>>>,
) -> Result<GtfAnnotIndex> {
    let mut reader = open_text_or_gz_fifo_safe(path)?;

    let mut chroms = AnnotStringInterner::new();
    let mut genes = AnnotStringInterner::new();
    let mut txs: Vec<AnnotTxAccum> = Vec::new();
    let mut tx_index = AnnotTxIndex::new();
    let mut last_tx: Option<u32> = None;
    let mut last_skip_gene: Vec<u8> = Vec::new();
    let mut last_keep_gene: Vec<u8> = Vec::new();

    let mut is_first = true;
    let mut line_buf: Vec<u8> = Vec::with_capacity(512);

    let mut process_line = |raw_line: &[u8]| -> Result<()> {
        if !raw_line.is_ascii() && std::str::from_utf8(raw_line).is_err() {
            return Err(LangurError::Io(io::Error::new(
                io::ErrorKind::InvalidData,
                "stream did not contain valid UTF-8",
            )));
        }
        let mut s = raw_line;
        if is_first {
            is_first = false;
            if let Some(stripped) = s.strip_prefix(&[0xEF, 0xBB, 0xBF]) {
                s = stripped;
            }
        }
        // Strip ASCII whitespace first, then fall back to `str::trim()` if any leading/trailing
        // non-ASCII or vertical-tab (`0x0B`) byte remains (exact parity with `str::trim()`).
        let ascii_trimmed = trim_ascii_ws(s);
        let trimmed: &[u8] = if ascii_trimmed
            .first()
            .is_some_and(|&b| b >= 0x80 || b == 0x0B)
            || ascii_trimmed
                .last()
                .is_some_and(|&b| b >= 0x80 || b == 0x0B)
        {
            std::str::from_utf8(ascii_trimmed)
                .map_or(ascii_trimmed, |st| st.trim().as_bytes())
        } else {
            ascii_trimmed
        };
        if trimmed.is_empty() || trimmed[0] == b'#' {
            return Ok(());
        }

        // Column 0: chrom
        let Some(t1) = memchr::memchr(b'\t', trimmed) else {
            return Ok(());
        };
        let chrom = &trimmed[..t1];
        if chrom.is_empty() {
            return Ok(());
        }
        // Column 1: source
        let rest = &trimmed[t1 + 1..];
        let Some(t2) = memchr::memchr(b'\t', rest) else {
            return Ok(());
        };
        // Column 2: feature
        let rest = &rest[t2 + 1..];
        let Some(t3) = memchr::memchr(b'\t', rest) else {
            return Ok(());
        };
        let feature = &rest[..t3];
        let feat_kind: u8 = match feature {
            b"exon" => 1,
            b"CDS" => 2,
            b"stop_codon" => 3,
            b"transcript" => 4,
            _ => return Ok(()),
        };

        // Column 3: start
        let rest = &rest[t3 + 1..];
        let Some(t4) = memchr::memchr(b'\t', rest) else {
            return Ok(());
        };
        let Some(start) = parse_u32_ascii(&rest[..t4]) else {
            return Ok(());
        };
        if start < 1 {
            return Ok(());
        }

        // Column 4: end
        let rest = &rest[t4 + 1..];
        let Some(t5) = memchr::memchr(b'\t', rest) else {
            return Ok(());
        };
        let Some(end) = parse_u32_ascii(&rest[..t5]) else {
            return Ok(());
        };
        if end < start {
            return Ok(());
        }

        // Column 5: score
        let rest = &rest[t5 + 1..];
        let Some(t6) = memchr::memchr(b'\t', rest) else {
            return Ok(());
        };

        // Column 6: strand
        let rest = &rest[t6 + 1..];
        let Some(t7) = memchr::memchr(b'\t', rest) else {
            return Ok(());
        };
        let strand_bytes = &rest[..t7];
        let is_pos = match strand_bytes {
            b"+" => true,
            b"-" => false,
            _ => return Ok(()),
        };

        // Column 7: frame/phase
        let rest = &rest[t7 + 1..];
        let Some(t8) = memchr::memchr(b'\t', rest) else {
            return Ok(());
        };
        let phase: u8 = match &rest[..t8] {
            b"1" => 1,
            b"2" => 2,
            _ => 0,
        };

        // Column 8: attributes (truncate at any extra 9th tab to match `split('\t')`)
        let attrs_rest = &rest[t8 + 1..];
        let attrs = match memchr::memchr(b'\t', attrs_rest) {
            Some(t9) => &attrs_rest[..t9],
            None => attrs_rest,
        };
        let (Some(gid), Some(tid), rank, bt_rank) = parse_gtf_attrs_bytes(attrs) else {
            return Ok(());
        };

        if let Some(needed) = needed_gene_bases {
            if gid == last_skip_gene.as_slice() {
                return Ok(());
            }
            if gid != last_keep_gene.as_slice() {
                if !needed.contains(gene_base_bytes(gid)) {
                    last_skip_gene.clear();
                    last_skip_gene.extend_from_slice(gid);
                    return Ok(());
                }
                last_keep_gene.clear();
                last_keep_gene.extend_from_slice(gid);
            }
        }

        let chrom_id = chroms.intern(chrom);
        let tx_idx = if let Some(prev) = last_tx {
            let p = &txs[prev as usize];
            if p.chrom_id == chrom_id && p.tx_id.as_bytes() == tid {
                prev as usize
            } else if let Some(found) = tx_index.get(&txs, chrom_id, tid) {
                last_tx = Some(found);
                found as usize
            } else {
                let gene_id = genes.intern(gid);
                let new_idx = txs.len() as u32;
                txs.push(AnnotTxAccum {
                    tx_id: String::from_utf8_lossy(tid).into_owned(),
                    chrom_id,
                    gene_id,
                    is_pos,
                    biotype_rank: bt_rank,
                    tag_rank: rank,
                    exons: Vec::new(),
                    cds_segments: Vec::new(),
                    stop_codons: Vec::new(),
                });
                tx_index.insert(&txs, new_idx);
                last_tx = Some(new_idx);
                new_idx as usize
            }
        } else if let Some(found) = tx_index.get(&txs, chrom_id, tid) {
            last_tx = Some(found);
            found as usize
        } else {
            let gene_id = genes.intern(gid);
            let new_idx = txs.len() as u32;
            txs.push(AnnotTxAccum {
                tx_id: String::from_utf8_lossy(tid).into_owned(),
                chrom_id,
                gene_id,
                is_pos,
                biotype_rank: bt_rank,
                tag_rank: rank,
                exons: Vec::new(),
                cds_segments: Vec::new(),
                stop_codons: Vec::new(),
            });
            tx_index.insert(&txs, new_idx);
            last_tx = Some(new_idx);
            new_idx as usize
        };

        let entry = &mut txs[tx_idx];
        if rank < entry.tag_rank {
            entry.tag_rank = rank;
        }
        if let Some(r) = bt_rank {
            entry.biotype_rank = Some(match entry.biotype_rank {
                Some(prev) => prev.min(r),
                None => r,
            });
        }
        match feat_kind {
            1 => entry.exons.push((start, end)),
            2 => entry.cds_segments.push((start, end, phase)),
            3 => entry.stop_codons.push((start, end)),
            _ => {}
        }
        Ok(())
    };

    loop {
        let buf = reader.fill_buf()?;
        if buf.is_empty() {
            if !line_buf.is_empty() {
                process_line(&line_buf)?;
                line_buf.clear();
            }
            break;
        }
        let mut pos = 0usize;
        let len = buf.len();
        if !line_buf.is_empty() {
            if let Some(nl) = memchr::memchr(b'\n', buf) {
                line_buf.extend_from_slice(&buf[..nl]);
                process_line(&line_buf)?;
                line_buf.clear();
                pos = nl + 1;
            } else {
                line_buf.extend_from_slice(buf);
                reader.consume(len);
                continue;
            }
        }
        while pos < len {
            if let Some(rel_nl) = memchr::memchr(b'\n', &buf[pos..]) {
                process_line(&buf[pos..pos + rel_nl])?;
                pos += rel_nl + 1;
            } else {
                line_buf.extend_from_slice(&buf[pos..]);
                break;
            }
        }
        reader.consume(len);
    }

    drop(tx_index);
    let chrom_strings = chroms.strings;
    let gene_strings = genes.strings;

    let mut idx = GtfAnnotIndex::default();
    // Deterministic materialization across genes & contigs
    txs.sort_by(|a, b| {
        gene_strings[a.gene_id as usize]
            .cmp(&gene_strings[b.gene_id as usize])
            .then_with(|| chrom_strings[a.chrom_id as usize].cmp(&chrom_strings[b.chrom_id as usize]))
            .then_with(|| a.tx_id.cmp(&b.tx_id))
    });

    for mut tb in txs {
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

        let gene_id = gene_strings[tb.gene_id as usize].clone();
        let chrom = chrom_strings[tb.chrom_id as usize].clone();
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
    /// Nucleotide distance from start codon to the first base of the stop codon (`sp - spos`).
    cds_nt_to_stop: Option<usize>,
    /// Length (bp) of the spliced exon containing the first base of the stop codon.
    stop_exon_len: Option<usize>,
    /// 1-based genomic coordinate of the first base of the termination codon (in 5'->3' sense).
    stop_genomic: Option<u32>,
    /// Whether the stop codon satisfies the EJC NMD rule (`stop_to_last_jnc > ejc_dist`).
    is_ptc: bool,
}

#[inline]
fn is_stop_codon(c: &[u8]) -> bool {
    matches!(c, b"TAA" | b"TAG" | b"TGA")
}

/// Borrowed genomic sequence view supporting either a full chromosome slice (`offset0 = 0`)
/// or a `.fai`-seeked gene-local window (`offset0 = win_start - 1`).
#[derive(Clone, Copy)]
struct ChromSeqView<'a> {
    seq: &'a [u8],
    offset0: u32,
    chrom_len: u32,
}

impl<'a> ChromSeqView<'a> {
    #[inline]
    fn from_full(seq: &'a [u8]) -> Self {
        Self {
            seq,
            offset0: 0,
            chrom_len: seq.len() as u32,
        }
    }

    #[inline]
    fn slice_1based(self, s: u32, e: u32) -> Option<&'a [u8]> {
        if s < 1 || e < s || e > self.chrom_len {
            return None;
        }
        let rel_s = (s - 1).checked_sub(self.offset0)? as usize;
        let rel_e = e.checked_sub(self.offset0)? as usize;
        self.seq.get(rel_s..rel_e)
    }
}

/// Splice `exons` in 5'->3' transcript sense from `chrom_seq`, locate the annotated
/// `start_genomic` + `cds_start_phase`, translate to the first in-frame stop codon,
/// and evaluate the `ejc_dist`-nt EJC NMD rule.
fn evaluate_isoform_orf(
    chrom_seq: ChromSeqView<'_>,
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
            cds_nt_to_stop: None,
            stop_exon_len: None,
            stop_genomic: None,
            is_ptc: false,
        });
    }
    let chrom_len = chrom_seq.chrom_len;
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
        let slice = chrom_seq.slice_1based(s, e)?;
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
            cds_nt_to_stop: None,
            stop_exon_len: None,
            stop_genomic: None,
            is_ptc: false,
        });
    };
    if spos + 3 > tx_seq.len() {
        return Some(OrfEval {
            start_preserved: false,
            start_codon: None,
            aa_len: None,
            cds_nt_to_stop: None,
            stop_exon_len: None,
            stop_genomic: None,
            is_ptc: false,
        });
    }
    let start_codon = [tx_seq[spos], tx_seq[spos + 1], tx_seq[spos + 2]];

    // Helper mapping a 0-based 5'->3' transcript coordinate back to `(1-based genomic coord, exon_len_bp)`.
    let tx_to_genomic_and_exon_len = |tpos: usize| -> (Option<u32>, Option<usize>) {
        let mut cursor = 0usize;
        for &(s, e) in &ordered {
            let len = ((e as u64) - (s as u64) + 1) as usize;
            if tpos < cursor + len {
                let d = (tpos - cursor) as u32;
                let g = if is_pos { s + d } else { e - d };
                return (Some(g), Some(len));
            }
            cursor += len;
        }
        (None, None)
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
            let nt_to_stop = sp - spos;
            let aa_len = nt_to_stop / 3;
            let stop_end = sp + 3;
            let dist = match last_jnc {
                Some(jnc) if stop_end < jnc => jnc - stop_end,
                _ => 0,
            };
            let is_ptc = dist > ejc_dist;
            let (stop_genomic, stop_exon_len) = tx_to_genomic_and_exon_len(sp);
            Some(OrfEval {
                start_preserved: true,
                start_codon: Some(start_codon),
                aa_len: Some(aa_len),
                cds_nt_to_stop: Some(nt_to_stop),
                stop_exon_len,
                stop_genomic,
                is_ptc,
            })
        }
        None => Some(OrfEval {
            start_preserved: true,
            start_codon: Some(start_codon),
            aa_len: None,
            cds_nt_to_stop: None,
            stop_exon_len: None,
            stop_genomic: None,
            is_ptc: false,
        }),
    }
}

/// Evaluate Lindeboom NMD-escape heuristics (`Start_Proximal` <= 150 nt, `Long_Exon` > 407 nt)
/// on one PTC-bearing CDS isoform.
/// - `Start_Proximal` requires an intact phase-0 `ATG` start codon (avoiding `cds_start_NF` artifacts).
/// - `Long_Exon` is suppressed on the `RI` inclusion isoform (`is_inc == true`), where `union_interval`
///   merges `E1 + RI + E2` into a synthetic >407 bp exon on ~85–95% of genuine physiological NMD-inducing
///   retained introns, while still allowing `Long_Exon` on the spliced `RI` exclusion isoform (`is_inc == false`).
#[inline]
fn eval_nmd_escape_flags(tx: &GtfTx, ev_type: &str, is_inc: bool, eval: &OrfEval) -> (bool, bool) {
    let start_prox = tx.cds_start_phase == 0
        && eval.start_codon == Some(*b"ATG")
        && eval.cds_nt_to_stop.is_some_and(|nt| nt <= 150);
    let long_exon = !(ev_type == "RI" && is_inc) && eval.stop_exon_len.is_some_and(|len| len > 407);
    (start_prox, long_exon)
}

#[inline]
fn format_nmd_escape_flags(start_prox: bool, long_exon: bool) -> &'static str {
    match (start_prox, long_exon) {
        (true, true) => "Start_Proximal;Long_Exon",
        (true, false) => "Start_Proximal",
        (false, true) => "Long_Exon",
        (false, false) => "None",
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
    nmd_escape: &'static str,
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
            nmd_escape: "NA",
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
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            self.ref_tx,
            self.region,
            len_s,
            self.frame_effect,
            daa_s,
            pi_s,
            pe_s,
            self.consequence,
            self.nmd_escape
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
        "AL" | "IPA" => {
            // Alternative Last exon or composite/readthrough Intronic Polyadenylation:
            // included isoform terminates at `ev`, truncating all downstream exons and clipping
            // any composite exon that contains `ev` rather than dropping its upstream coding body.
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
    chrom_seq: Option<ChromSeqView<'_>>,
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
                nmd_escape: "NA",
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
            nmd_escape: "NA",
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
            nmd_escape: "NA",
        };
    }

    // Pure 5'UTR events (coding gene, upstream of annotated CDS start).
    // Exception: 5'UTR `AL`/`IPA` prematurely terminates transcription upstream of the start codon,
    // destroying the entire downstream CDS — let it evaluate via `build_inc_exc_exons` -> `Start_or_Stop_Altered`.
    if region == "5UTR" && !matches!(ev_type, "AL" | "IPA") {
        return EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region: "5UTR",
            event_len_bp: Some(ev_len),
            frame_effect: "UTR_Only",
            delta_aa: Some(0),
            ptc_inc: Some(false),
            ptc_exc: Some(false),
            consequence: "UTR_Only",
            nmd_escape: "NA",
        };
    }

    // Dedicated 3'UTR branch (never falls through into CDS branches):
    // Evaluates downstream 3'-UTR EJC-triggered NMD (dEJC NMD, e.g. ARC / SRSF2 / HNRNPD / CIRBP)
    // strictly for `RI`, non-interior `CE`, `AA`, `AD`; keeps `TS`, `TE`, `AF`, `AL`, `IPA`,
    // interior-`CE`, missing-FASTA, and constitutive both-PTC 3'-UTR events as `UTR_Only`.
    if region == "3UTR" {
        let utr3_only = |ptc_inc: Option<bool>, ptc_exc: Option<bool>| EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region: "3UTR",
            event_len_bp: Some(ev_len),
            frame_effect: "UTR_Only",
            delta_aa: Some(0),
            ptc_inc,
            ptc_exc,
            consequence: "UTR_Only",
            nmd_escape: "NA",
        };
        if !matches!(ev_type, "RI" | "CE" | "AA" | "AD") {
            return utr3_only(Some(false), Some(false));
        }
        // Guard against splitting a retained-intron reference exon on a strictly interior 3'-UTR CE
        if ev_type == "CE"
            && tx.exons.iter().any(|&(s, e)| s < ev_start && ev_end < e)
        {
            return utr3_only(Some(false), Some(false));
        }
        let Some(seq) = chrom_seq else {
            return utr3_only(Some(false), Some(false));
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
            return utr3_only(Some(false), Some(false));
        };
        let ref_start_codon = ref_eval.as_ref().and_then(|r| r.start_codon);
        let inc_start_ok = inc.start_preserved
            && (ref_start_codon.is_none() || inc.start_codon == ref_start_codon);
        let exc_start_ok = exc.start_preserved
            && (ref_start_codon.is_none() || exc.start_codon == ref_start_codon);
        if !inc_start_ok
            || !exc_start_ok
            || inc.aa_len.is_none()
            || exc.aa_len.is_none()
            || inc.aa_len != exc.aa_len
            || inc.stop_genomic != exc.stop_genomic
        {
            return utr3_only(Some(false), Some(false));
        }
        if inc.is_ptc && !exc.is_ptc {
            return EventAnnotation {
                ref_tx: tx.tx_id.clone(),
                region: "3UTR",
                event_len_bp: Some(ev_len),
                frame_effect: "3UTR_EJC",
                delta_aa: Some(0),
                ptc_inc: Some(true),
                ptc_exc: Some(false),
                consequence: "3UTR_NMD_on_Inclusion",
                nmd_escape: "NA",
            };
        }
        if !inc.is_ptc && exc.is_ptc {
            return EventAnnotation {
                ref_tx: tx.tx_id.clone(),
                region: "3UTR",
                event_len_bp: Some(ev_len),
                frame_effect: "3UTR_EJC",
                delta_aa: Some(0),
                ptc_inc: Some(false),
                ptc_exc: Some(true),
                consequence: "3UTR_NMD_on_Exclusion",
                nmd_escape: "NA",
            };
        }
        return utr3_only(Some(inc.is_ptc), Some(exc.is_ptc));
    }

    // CDS event (or 5'UTR AL/IPA): requires chromosome sequence from FASTA
    let Some(seq) = chrom_seq else {
        return EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region,
            event_len_bp: Some(ev_len),
            frame_effect: "NA",
            delta_aa: None,
            ptc_inc: None,
            ptc_exc: None,
            consequence: "NA",
            nmd_escape: "NA",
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
            region,
            event_len_bp: Some(ev_len),
            frame_effect: "NA",
            delta_aa: None,
            ptc_inc: None,
            ptc_exc: None,
            consequence: "NA",
            nmd_escape: "NA",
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
            region,
            event_len_bp: Some(ev_len),
            frame_effect: "Start_or_Stop_Altered",
            delta_aa,
            ptc_inc,
            ptc_exc,
            consequence: "Start_or_Stop_Altered",
            nmd_escape: "NA",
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
        let fe = if matches!(ev_type, "AL" | "IPA") {
            "Start_or_Stop_Altered"
        } else if is_mod3 {
            "In-frame_PTC"
        } else {
            "Frameshift"
        };
        let (sp, le) = eval_nmd_escape_flags(tx, ev_type, true, &inc);
        return EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region: "CDS",
            event_len_bp: Some(ev_len),
            frame_effect: fe,
            delta_aa,
            ptc_inc: Some(true),
            ptc_exc: Some(false),
            consequence: "NMD_on_Inclusion",
            nmd_escape: format_nmd_escape_flags(sp, le),
        };
    }
    if !inc.is_ptc && exc.is_ptc {
        let fe = if is_mod3 {
            "In-frame_PTC"
        } else {
            "Frameshift"
        };
        let (sp, le) = eval_nmd_escape_flags(tx, ev_type, false, &exc);
        return EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region: "CDS",
            event_len_bp: Some(ev_len),
            frame_effect: fe,
            delta_aa,
            ptc_inc: Some(false),
            ptc_exc: Some(true),
            consequence: "NMD_on_Exclusion",
            nmd_escape: format_nmd_escape_flags(sp, le),
        };
    }
    if inc.is_ptc && exc.is_ptc {
        let fe = if is_mod3 {
            "In-frame_PTC"
        } else {
            "Frameshift"
        };
        // Conservative intersection across both PTC-bearing isoforms
        let (sp_i, le_i) = eval_nmd_escape_flags(tx, ev_type, true, &inc);
        let (sp_e, le_e) = eval_nmd_escape_flags(tx, ev_type, false, &exc);
        return EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region: "CDS",
            event_len_bp: Some(ev_len),
            frame_effect: fe,
            delta_aa,
            ptc_inc: Some(true),
            ptc_exc: Some(true),
            consequence: "PTC_Both",
            nmd_escape: format_nmd_escape_flags(sp_i && sp_e, le_i && le_e),
        };
    }

    // 3. Missing stop codon (nonstop / run-through) or AL/IPA/AF altering terminal CDS
    if inc.aa_len.is_none() || exc.aa_len.is_none() || matches!(ev_type, "AL" | "IPA" | "AF") {
        return EventAnnotation {
            ref_tx: tx.tx_id.clone(),
            region: "CDS",
            event_len_bp: Some(ev_len),
            frame_effect: "Start_or_Stop_Altered",
            delta_aa,
            ptc_inc: Some(inc.is_ptc),
            ptc_exc: Some(exc.is_ptc),
            consequence: "Start_or_Stop_Altered",
            nmd_escape: "NA",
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
            nmd_escape: "NA",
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
            nmd_escape: "NA",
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
            nmd_escape: "NA",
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
            nmd_escape: "NA",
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
            nmd_escape: "NA",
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

#[inline]
fn parse_opt_f64(s: &str) -> Option<f64> {
    let t = s.trim();
    if t.is_empty() || t.eq_ignore_ascii_case("NA") || t.eq_ignore_ascii_case("NaN") {
        return None;
    }
    t.parse::<f64>().ok().filter(|v| v.is_finite())
}

#[derive(Copy, Clone, Debug, Default)]
struct DgeGeneStat {
    log2fc: Option<f64>,
    pvalue: Option<f64>,
    fdr: Option<f64>,
}

struct LoadedDgeTable {
    by_gene: FxHashMap<String, DgeGeneStat>,
    is_continuous: bool,
}

fn load_dge_table(path: &Path) -> Result<LoadedDgeTable> {
    let mut reader = open_text_or_gz_fifo_safe(path)?;
    let mut header_line = String::new();
    let mut is_first = true;
    loop {
        header_line.clear();
        let n = reader.read_line(&mut header_line)?;
        if n == 0 {
            return Err(LangurError::InvalidParam(format!(
                "empty DGE file '{}'",
                path.display()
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
    let cols: Vec<&str> = header_line.split('\t').collect();
    let gene_ci = cols
        .iter()
        .position(|&c| c == "Gene")
        .ok_or_else(|| {
            LangurError::InvalidParam(format!("missing 'Gene' column in DGE file '{}'", path.display()))
        })?;
    let fdr_ci = cols
        .iter()
        .position(|&c| c == "FDR")
        .ok_or_else(|| {
            LangurError::InvalidParam(format!("missing 'FDR' column in DGE file '{}'", path.display()))
        })?;
    let lfc_ci = cols.iter().position(|&c| c == "Log2FC");
    let pval_ci = cols.iter().position(|&c| c == "Pvalue");
    let is_continuous = cols.contains(&"Mean_TPM") && !cols.contains(&"Mean_TPM_A");

    let mut by_gene: FxHashMap<String, DgeGeneStat> = FxHashMap::default();
    let mut buf = String::new();
    loop {
        buf.clear();
        if reader.read_line(&mut buf)? == 0 {
            break;
        }
        let raw = buf.trim_end_matches(&['\r', '\n'][..]);
        if raw.is_empty() {
            continue;
        }
        let f: Vec<&str> = raw.split('\t').collect();
        if f.len() <= gene_ci.max(fdr_ci) {
            continue;
        }
        let gid = f[gene_ci].to_owned();
        if gid.is_empty() {
            continue;
        }
        let stat = DgeGeneStat {
            log2fc: lfc_ci.and_then(|i| f.get(i).and_then(|s| parse_opt_f64(s))),
            pvalue: pval_ci.and_then(|i| f.get(i).and_then(|s| parse_opt_f64(s))),
            fdr: parse_opt_f64(f[fdr_ci]),
        };
        by_gene.entry(gid).or_insert(stat);
    }
    Ok(LoadedDgeTable {
        by_gene,
        is_continuous,
    })
}

/// Exact 10-tier Splicing × DGE mechanistic classification (shared semantics with `cmd_report.rs`).
#[allow(clippy::too_many_arguments)]
fn classify_mechanism_tag(
    ev_type: &str,
    cons: &str,
    delta_aa: Option<i64>,
    sp_dpsi: Option<f64>,
    sp_fdr: Option<f64>,
    sp_df: Option<f64>,
    sp_is_continuous: bool,
    dge: Option<DgeGeneStat>,
    dge_is_continuous: bool,
    cfg: &AnnotateConfig,
) -> &'static str {
    let sp_is_omnibus = sp_df.is_some_and(|df| df > 1.0) || sp_dpsi.is_none();
    let sig_sp = sp_fdr.is_some_and(|f| f <= cfg.fdr_cut)
        && if sp_is_continuous || sp_is_omnibus {
            true
        } else {
            sp_dpsi.is_some_and(|d| d.abs() >= cfg.dpsi_cut)
        };

    let dge_lfc = dge.and_then(|d| d.log2fc);
    let dge_pval = dge.and_then(|d| d.pvalue);
    let dge_fdr = dge.and_then(|d| d.fdr);
    let dge_sig_no_lfc = dge_fdr.is_some_and(|f| f <= cfg.fdr_cut);
    let sig_dge = dge_sig_no_lfc
        && if dge_is_continuous || dge_lfc.is_none() {
            true
        } else {
            dge_lfc.is_some_and(|l| l.abs() >= cfg.lfc_cut)
        };

    if !sp_is_omnibus {
        if let (Some(dpsi), Some(lfc)) = (sp_dpsi, dge_lfc) {
            let is_nmd_inc = matches!(cons, "NMD_on_Inclusion" | "3UTR_NMD_on_Inclusion");
            let is_nmd_exc = matches!(cons, "NMD_on_Exclusion" | "3UTR_NMD_on_Exclusion");
            let nmd_down = (is_nmd_inc && dpsi > 0.0 && lfc < 0.0)
                || (is_nmd_exc && dpsi < 0.0 && lfc < 0.0);
            let nmd_up = (is_nmd_inc && dpsi < 0.0 && lfc > 0.0)
                || (is_nmd_exc && dpsi > 0.0 && lfc > 0.0);
            let nmd_disc = (is_nmd_inc && ((dpsi > 0.0 && lfc > 0.0) || (dpsi < 0.0 && lfc < 0.0)))
                || (is_nmd_exc && ((dpsi < 0.0 && lfc > 0.0) || (dpsi > 0.0 && lfc < 0.0)));

            let is_ipa_trunc = matches!(ev_type, "AL" | "IPA")
                && (delta_aa.is_some_and(|d| d < 0)
                    || (cons == "Start_or_Stop_Altered" && delta_aa.is_none()));
            let ipa_down = is_ipa_trunc && dpsi > 0.0 && lfc < 0.0;
            let ipa_up = is_ipa_trunc && dpsi < 0.0 && lfc > 0.0;

            if sig_sp && dge_sig_no_lfc && nmd_down {
                return "Poison_Exon_NMD_Down";
            }
            if sig_sp && dge_sig_no_lfc && nmd_up {
                return "NMD_Rescue_Up";
            }
            if sig_sp && dge_sig_no_lfc && ipa_down {
                return "IPA_Truncated_Down";
            }
            if sig_sp && dge_sig_no_lfc && ipa_up {
                return "IPA_Rescue_Up";
            }
            if sig_sp && dge_sig_no_lfc && nmd_disc {
                return "NMD_Discordant";
            }
            if sig_sp && !dge_sig_no_lfc && dge_pval.is_some_and(|p| p < 0.05) && nmd_down {
                return "Poison_Exon_NMD_Likely";
            }
            if sig_sp && !dge_sig_no_lfc && dge_pval.is_some_and(|p| p < 0.05) && nmd_up {
                return "NMD_Rescue_Likely";
            }
        }
    }

    if sig_sp && sig_dge {
        "Complex_Coupled"
    } else if sig_sp && !sig_dge && cons == "In-frame_CDS" {
        "Protein_Isoform_Switch"
    } else if sig_sp && !sig_dge && matches!(cons, "Frameshift_NoNMD" | "Start_or_Stop_Altered") {
        "Termini_or_Cterm_Switch"
    } else if sig_sp {
        "Splicing_Only"
    } else if sig_dge {
        "DGE_Only"
    } else {
        "Background"
    }
}

struct ParsedDiffRow {
    raw_line: String,
    gene_id: String,
    chrom: Option<String>,
    ev_start: u32,
    ev_end: u32,
    is_pos: bool,
    ev_type: String,
    sp_dpsi: Option<f64>,
    sp_fdr: Option<f64>,
    sp_df: Option<f64>,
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
    if let Some(ref dp) = cfg.dge_path {
        protected_inputs.push(("DGE table", dp.as_path()));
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
        .any(|&c| c == "Consequence" || c == "Ref_Tx" || c == "NMD_Escape")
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
    let dpsi_ci = hdr_cols.iter().position(|&c| c == "DeltaPsi");
    let fdr_ci = hdr_cols.iter().position(|&c| c == "FDR");
    let df_ci = hdr_cols.iter().position(|&c| c == "DF");
    let sp_is_continuous = hdr_cols.contains(&"MeanPsi") && !hdr_cols.contains(&"Psi_A");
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
                sp_dpsi: None,
                sp_fdr: None,
                sp_df: None,
            });
            continue;
        }
        let gene_id = cols[gene_ci].to_owned();
        let ev_type = cols[type_ci].to_owned();
        let is_pos = cols[strand_ci] != "-";
        let sp_dpsi = dpsi_ci.and_then(|i| cols.get(i).and_then(|s| parse_opt_f64(s)));
        let sp_fdr = fdr_ci.and_then(|i| cols.get(i).and_then(|s| parse_opt_f64(s)));
        let sp_df = df_ci.and_then(|i| cols.get(i).and_then(|s| parse_opt_f64(s)));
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
                sp_dpsi,
                sp_fdr,
                sp_df,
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
                sp_dpsi,
                sp_fdr,
                sp_df,
            });
        }
    }

    // 2. Load GTF exon & CDS annotations (filtered to gene_id bases present in the input diff)
    let needed_gene_bases: FxHashSet<Vec<u8>> = rows
        .iter()
        .map(|r| gene_base_bytes(r.gene_id.as_bytes()).to_vec())
        .collect();
    let gtf = load_annotation_gtf_with_filter(gtf_path, Some(&needed_gene_bases))?;
    drop(needed_gene_bases);

    // 3. Annotate events using validated `.fai` gene-window seeks when available (avoids loading
    // whole 250 Mb chromosomes into RAM), falling back seamlessly to `StreamingFastaReader`.
    let mut results: Vec<Option<EventAnnotation>> = vec![None; rows.len()];

    if !by_chrom.is_empty() {
        let mut used_fai = false;
        if let Some(fai_map) = try_load_validated_fai(fasta_path, &by_chrom) {
            let lengths_fit_u32 = by_chrom.keys().all(|chrom| {
                fai_map
                    .get(chrom.as_str())
                    .is_none_or(|e| e.length <= u32::MAX as u64)
            });
            if lengths_fit_u32 {
                // Group rows per (chrom, gene_id) so events in the same gene share one `.fai` seek.
                let mut gene_groups: Vec<(&str, crate::discover::FaiEntry, Vec<usize>)> =
                    Vec::new();
                for (chrom_name, row_indices) in &by_chrom {
                    let Some(&entry) = fai_map.get(chrom_name.as_str()) else {
                        continue;
                    };
                    let mut by_gene: FxHashMap<&str, Vec<usize>> = FxHashMap::default();
                    for &ri in row_indices {
                        by_gene
                            .entry(rows[ri].gene_id.as_str())
                            .or_default()
                            .push(ri);
                    }
                    for (_, grp) in by_gene {
                        gene_groups.push((chrom_name.as_str(), entry, grp));
                    }
                }

                const MAX_FAI_GENE_SPAN: usize = 16 * 1024 * 1024;
                const WORKER_BUF_SHRINK_CAP: usize = 1024 * 1024;
                let fai_failed = AtomicBool::new(false);

                let group_results: Vec<Vec<(usize, EventAnnotation)>> = gene_groups
                    .par_iter()
                    .map_init(
                        || {
                            (
                                File::open(fasta_path).ok(),
                                Vec::<u8>::new(),
                                Vec::<u8>::new(),
                            )
                        },
                        |(fa_opt, raw_buf, seq_buf), (chrom_name, entry, grp)| {
                            if fai_failed.load(Ordering::Relaxed) {
                                return Vec::new();
                            }
                            let chrom_len = entry.length as u32;
                            let mut win_s = u32::MAX;
                            let mut win_e = 0u32;

                            if chrom_len > 0 {
                                for &ri in grp {
                                    let r = &rows[ri];
                                    if r.ev_type == "BS" {
                                        continue;
                                    }
                                    let Some(tx) = select_reference_tx(
                                        &gtf,
                                        &r.gene_id,
                                        chrom_name,
                                        r.is_pos,
                                        r.ev_start,
                                        r.ev_end,
                                    ) else {
                                        continue;
                                    };
                                    let region = classify_region(tx, r.ev_start, r.ev_end);
                                    if region == "ncRNA"
                                        || (region == "5UTR"
                                            && !matches!(r.ev_type.as_str(), "AL" | "IPA"))
                                    {
                                        continue;
                                    }
                                    if region == "3UTR"
                                        && (!matches!(
                                            r.ev_type.as_str(),
                                            "RI" | "CE" | "AA" | "AD"
                                        ) || (r.ev_type == "CE"
                                            && tx
                                                .exons
                                                .iter()
                                                .any(|&(s, e)| s < r.ev_start && r.ev_end < e)))
                                    {
                                        continue;
                                    }
                                    for &(s, e) in &tx.exons {
                                        if s <= chrom_len && e >= 1 && s <= e {
                                            win_s = win_s.min(s.max(1));
                                            win_e = win_e.max(e.min(chrom_len));
                                        }
                                    }
                                    if r.ev_start <= chrom_len
                                        && r.ev_end >= 1
                                        && r.ev_start <= r.ev_end
                                    {
                                        win_s = win_s.min(r.ev_start.max(1));
                                        win_e = win_e.max(r.ev_end.min(chrom_len));
                                    }
                                }
                            }

                            let view = if win_s <= win_e {
                                let span_len = (win_e - win_s + 1) as usize;
                                if span_len > MAX_FAI_GENE_SPAN {
                                    fai_failed.store(true, Ordering::Relaxed);
                                    return Vec::new();
                                }
                                let Some(fa_file) = fa_opt.as_mut() else {
                                    fai_failed.store(true, Ordering::Relaxed);
                                    return Vec::new();
                                };
                                if read_fai_raw_span(
                                    fa_file,
                                    entry,
                                    (win_s - 1) as usize,
                                    win_e as usize,
                                    raw_buf,
                                    seq_buf,
                                )
                                .is_err()
                                {
                                    fai_failed.store(true, Ordering::Relaxed);
                                    return Vec::new();
                                }
                                ChromSeqView {
                                    seq: seq_buf.as_slice(),
                                    offset0: win_s - 1,
                                    chrom_len,
                                }
                            } else {
                                ChromSeqView {
                                    seq: &[],
                                    offset0: 0,
                                    chrom_len,
                                }
                            };

                            let mut out = Vec::with_capacity(grp.len());
                            for &ri in grp {
                                let r = &rows[ri];
                                let ann = annotate_single_event(
                                    &gtf,
                                    Some(view),
                                    chrom_name,
                                    &r.gene_id,
                                    r.ev_start,
                                    r.ev_end,
                                    r.is_pos,
                                    &r.ev_type,
                                    cfg.ejc_dist,
                                );
                                out.push((ri, ann));
                            }

                            if raw_buf.capacity() > WORKER_BUF_SHRINK_CAP {
                                *raw_buf = Vec::new();
                                *seq_buf = Vec::new();
                            }
                            out
                        },
                    )
                    .collect();

                if !fai_failed.load(Ordering::Relaxed) {
                    for chunk in group_results {
                        for (ri, ann) in chunk {
                            results[ri] = Some(ann);
                        }
                    }
                    used_fai = true;
                }
            }
        }

        if !used_fai {
            let mut matched_chroms = 0usize;
            let mut seen_chroms: FxHashSet<String> = FxHashSet::default();
            let mut fa = StreamingFastaReader::open(fasta_path)?;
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
                let Some(row_indices) = by_chrom.get(chrom_name) else {
                    continue;
                };
                matched_chroms += 1;
                let view = ChromSeqView::from_full(rec.seq);
                let annotated_chunk: Vec<(usize, EventAnnotation)> = row_indices
                    .par_iter()
                    .map(|&ri| {
                        let r = &rows[ri];
                        let ann = annotate_single_event(
                            &gtf,
                            Some(view),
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
    // Release GTF annotations and chromosome grouping before loading DGE table and writing output.
    drop(gtf);
    drop(by_chrom);

    // 4. Load optional DGE table and write output table (gzipped when ending with `.gz`, else plain TSV)
    let dge_table: Option<LoadedDgeTable> = match cfg.dge_path.as_ref() {
        Some(dp) => Some(load_dge_table(dp)?),
        None => None,
    };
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

    let out_header = if dge_table.is_some() {
        format!(
            "{header_line}\tRef_Tx\tRegion\tEvent_Len_bp\tFrame_Effect\tDelta_AA\tPTC_Inc\tPTC_Exc\tConsequence\tNMD_Escape\tDGE_Log2FC\tDGE_Pvalue\tDGE_FDR\tMechanism_Tag\n"
        )
    } else {
        format!(
            "{header_line}\tRef_Tx\tRegion\tEvent_Len_bp\tFrame_Effect\tDelta_AA\tPTC_Inc\tPTC_Exc\tConsequence\tNMD_Escape\n"
        )
    };

    let fmt_opt_stat = |v: Option<f64>, is_sci: bool| -> String {
        match v {
            Some(x) if is_sci => format!("{x:.4e}"),
            Some(x) => format!("{x:.5}"),
            None => "NA".to_owned(),
        }
    };

    let write_rows = |writer: &mut dyn Write, sum: &mut AnnotateSummary| -> io::Result<()> {
        const OUT_BUF_FLUSH_BYTES: usize = 256 * 1024;
        let mut out_buf = String::with_capacity(OUT_BUF_FLUSH_BYTES + 1024);
        out_buf.push_str(&out_header);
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
                "3UTR_NMD_on_Inclusion" => sum.utr3_nmd_inc += 1,
                "3UTR_NMD_on_Exclusion" => sum.utr3_nmd_exc += 1,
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
            out_buf.push_str(&r.raw_line);
            out_buf.push('\t');
            out_buf.push_str(&ann.fmt_columns());
            if let Some(ref dt) = dge_table {
                let dstat = dt.by_gene.get(&r.gene_id).copied();
                let tag = classify_mechanism_tag(
                    &r.ev_type,
                    ann.consequence,
                    ann.delta_aa,
                    r.sp_dpsi,
                    r.sp_fdr,
                    r.sp_df,
                    sp_is_continuous,
                    dstat,
                    dt.is_continuous,
                    cfg,
                );
                out_buf.push('\t');
                out_buf.push_str(&fmt_opt_stat(dstat.and_then(|d| d.log2fc), false));
                out_buf.push('\t');
                out_buf.push_str(&fmt_opt_stat(dstat.and_then(|d| d.pvalue), true));
                out_buf.push('\t');
                out_buf.push_str(&fmt_opt_stat(dstat.and_then(|d| d.fdr), true));
                out_buf.push('\t');
                out_buf.push_str(tag);
            }
            out_buf.push('\n');
            if out_buf.len() >= OUT_BUF_FLUSH_BYTES {
                writer.write_all(out_buf.as_bytes())?;
                out_buf.clear();
            }
        }
        if !out_buf.is_empty() {
            writer.write_all(out_buf.as_bytes())?;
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
                manifest.summary.events_nmd_inc = summary.nmd_on_inclusion + summary.utr3_nmd_inc;
                manifest.summary.events_nmd_exc = summary.nmd_on_exclusion + summary.utr3_nmd_exc;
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

    #[test]
    fn test_milestone6_ipa_truncation_and_5utr_al_ipa_cds_destruction() {
        let dir = tempfile::tempdir().unwrap();
        let mut seq = "GCCGCTGCA".repeat(300).into_bytes();
        // G_POS (+):
        //   E1 (5'UTR): 101..250
        //   E2 (start + CDS): 501..650 (ATG at 511..513)
        //   E3 (CDS + stop): 1201..1450 (E2 CDS 511..650 = 140 bp; + 145 bp 1201..1345 = 285 bp -> TAA at 1346..1348, 95 aa)
        //   Composite IPA tail in intron 2: 651..800 with stop TAA at 661..663 (140 + 10 = 150 bp -> 50 aa, no downstream EEJ because E3 is truncated!)
        //   5'UTR AL/IPA in intron 1: 301..420 (destroys CDS start at 511!)
        seq[510..513].copy_from_slice(b"ATG");
        seq[660..663].copy_from_slice(b"TAA");
        seq[1345..1348].copy_from_slice(b"TAA");

        // G_NEG (-):
        //   E1 (5'UTR, high coord): 2401..2550
        //   E2 (start + CDS): 1901..2050 (rc ATG = CAT at 2040..2042 -> 0-based 2039..2042)
        //   E3 (CDS + stop): 1501..1700 (rc TAA = TTA at 1599..1601)
        //   5'UTR AL in intron 1: 2151..2280 (between 2050 and 2401, strictly upstream of CDS start -> destroys CDS!)
        seq[2039..2042].copy_from_slice(b"CAT");
        seq[1598..1601].copy_from_slice(b"TTA");

        let fa = dir.path().join("m6_ipa.fa");
        std::fs::write(&fa, format!(">chr1\n{}\n", String::from_utf8(seq).unwrap())).unwrap();
        let gtf = dir.path().join("m6_ipa.gtf");
        std::fs::write(
            &gtf,
            "chr1\tT\texon\t101\t250\t.\t+\t.\tgene_id \"G_POS\"; transcript_id \"TP1\";\n\
             chr1\tT\texon\t501\t650\t.\t+\t.\tgene_id \"G_POS\"; transcript_id \"TP1\";\n\
             chr1\tT\texon\t1201\t1450\t.\t+\t.\tgene_id \"G_POS\"; transcript_id \"TP1\";\n\
             chr1\tT\tCDS\t511\t650\t.\t+\t0\tgene_id \"G_POS\"; transcript_id \"TP1\";\n\
             chr1\tT\tCDS\t1201\t1345\t.\t+\t1\tgene_id \"G_POS\"; transcript_id \"TP1\";\n\
             chr1\tT\tstop_codon\t1346\t1348\t.\t+\t0\tgene_id \"G_POS\"; transcript_id \"TP1\";\n\
             chr1\tT\texon\t2401\t2550\t.\t-\t.\tgene_id \"G_NEG\"; transcript_id \"TN1\";\n\
             chr1\tT\texon\t1901\t2050\t.\t-\t.\tgene_id \"G_NEG\"; transcript_id \"TN1\";\n\
             chr1\tT\texon\t1501\t1700\t.\t-\t.\tgene_id \"G_NEG\"; transcript_id \"TN1\";\n\
             chr1\tT\tCDS\t1901\t2042\t.\t-\t0\tgene_id \"G_NEG\"; transcript_id \"TN1\";\n\
             chr1\tT\tCDS\t1602\t1700\t.\t-\t2\tgene_id \"G_NEG\"; transcript_id \"TN1\";\n\
             chr1\tT\tstop_codon\t1599\t1601\t.\t-\t0\tgene_id \"G_NEG\"; transcript_id \"TN1\";\n",
        )
        .unwrap();
        let diff = dir.path().join("m6_ipa.diff");
        std::fs::write(
            &diff,
            "Gene\tNode\tCoord\tStrand\tType\tPsi_A\tPsi_B\tDeltaPsi\tPvalue\tFDR\n\
             G_POS\t1\tchr1:651-800\t+\tIPA\t0.1\t0.6\t0.5\t1e-6\t1e-5\n\
             G_POS\t2\tchr1:301-420\t+\tIPA\t0.1\t0.6\t0.5\t1e-6\t1e-5\n\
             G_POS\t3\tchr1:301-420\t+\tAL\t0.1\t0.6\t0.5\t1e-6\t1e-5\n\
             G_NEG\t1\tchr1:2151-2280\t-\tAL\t0.1\t0.6\t0.5\t1e-6\t1e-5\n\
             G_POS\t4\tchr1:1360-1420\t+\tIPA\t0.1\t0.6\t0.5\t1e-6\t1e-5\n",
        )
        .unwrap();
        let out = dir.path().join("m6_ipa.annot.diff.gz");
        annotate_diff_file(&gtf, &fa, &diff, &out, &AnnotateConfig::default()).unwrap();
        let txt = read_gz_or_plain(&out);
        let rows: Vec<Vec<&str>> = txt.lines().skip(1).map(|l| l.split('\t').collect()).collect();

        // Row 0: CDS composite IPA truncates E3 (no fake downstream EJC -> PTC_Inc=false), negative Delta_AA, Start_or_Stop_Altered
        assert_eq!(rows[0][11], "CDS");
        assert_eq!(rows[0][15], "false", "IPA must truncate E3 and NOT fabricate a downstream EJC: {:?}", rows[0]);
        assert!(rows[0][14].parse::<i64>().unwrap() < 0, "expected negative Delta_AA, got {:?}", rows[0]);
        assert_eq!(rows[0][17], "Start_or_Stop_Altered");

        // Row 1 & 2: + strand 5'UTR IPA & AL destroy downstream CDS start -> Region=5UTR, Start_or_Stop_Altered, Delta_AA=NA
        for r in [&rows[1], &rows[2]] {
            assert_eq!(r[11], "5UTR", "5'UTR AL/IPA must preserve Region=5UTR: {r:?}");
            assert_eq!(r[14], "NA");
            assert_eq!(r[17], "Start_or_Stop_Altered", "5'UTR AL/IPA must NOT short-circuit to UTR_Only: {r:?}");
        }

        // Row 3: - strand 5'UTR AL destroys downstream CDS start -> Region=5UTR, Start_or_Stop_Altered
        assert_eq!(rows[3][11], "5UTR");
        assert_eq!(rows[3][17], "Start_or_Stop_Altered");

        // Row 4: 3'UTR IPA remains UTR_Only
        assert_eq!(rows[4][11], "3UTR");
        assert_eq!(rows[4][17], "UTR_Only");
    }

    #[test]
    fn test_milestone5_3utr_nmd_escape_and_dge_mechanism_tags() {
        let dir = tempfile::tempdir().unwrap();
        let mut seq = coding_filler(4500).into_bytes();

        // G_3UTR_P (+):
        //   E1: 101..300 (ATG at 101, native TAA at 191..193 -> 30 aa; 194..300 = 107 nt 3'UTR before E1|E2!)
        //   E2: 501..700 (3'UTR exon; E1|E2 EEJ is 107 nt > 50 nt after stop!)
        //   Wait: if ref tx has E1(101..300) + E2(501..700), then:
        //   - RI 301..500 merges E1+RI+E2 -> NO EEJ after stop (inc.is_ptc=false), exc has EEJ 107 nt after stop (exc.is_ptc=true)
        //     => 3UTR_NMD_on_Exclusion!
        //   - TE 550..650 inside E2 -> MUST stay UTR_Only (NO fake EEJ!)
        //   - AL 501..700 -> MUST stay UTR_Only
        seq[100..103].copy_from_slice(b"ATG");
        seq[190..193].copy_from_slice(b"TAA");

        // G_3UTR_CE (+):
        //   E1: 901..1200 (ATG at 901, native TAA at 991..993 -> 207 nt 3'UTR; single-exon tx -> exc.is_ptc=false)
        //   Unannotated 3'UTR CE downstream at 1401..1500 -> inc adds EEJ 207 nt > 50 nt after stop (inc.is_ptc=true)
        //   => 3UTR_NMD_on_Inclusion!
        //   Also strictly interior 3'UTR CE at 1050..1120 inside E1 -> MUST stay UTR_Only!
        seq[900..903].copy_from_slice(b"ATG");
        seq[990..993].copy_from_slice(b"TAA");

        // G_3UTR_CONST (+):
        //   E1: 1701..1900 (ATG at 1701, TAA at 1791..1793 -> 107 nt before EEJ), E2: 2001..2150, E3: 2301..2450
        //   CE at E3 (2301..2450): both inc (last jnc after E2) and exc (last jnc after E1 = 107 nt > 50 nt) are PTC!
        //   => constitutive 3'UTR both-PTC stays UTR_Only (PTC_Inc=true, PTC_Exc=true)!
        seq[1700..1703].copy_from_slice(b"ATG");
        seq[1790..1793].copy_from_slice(b"TAA");

        // G_ESC (+):
        //   E1: 2601..3150 (550 bp long exon > 407 nt! ATG at 2601..2603)
        //   E2: 3301..3450 (frameshift CE 3301..3400 or PTC inside E1!)
        //   For Start_Proximal: place stop at 2691..2693 (90 nt <= 150 nt from ATG) inside E1 (len 550 > 407)
        //   on exclusion of an upstream CE? Simpler:
        //   - G_ESC_SP_LE (+): E1 2601..3150 (len 550 > 407; ATG at 2601, stop TAA at 2691 -> nt=90 <= 150 inside 550-bp exon)
        //     Wait: to make stop occur ONLY on inclusion, put CE 2651..2700 (50 bp, contains TAA at 2661 -> nt=60 <= 150!)
        //     Actually let's make two super clear escape genes:
        //   - G_SP_EX (+): E1 2601..2660 (ATG at 2601, 60 bp), cryptic CE 2701..2760 (TAA at 2710 -> nt=69 <= 150, exon len 60 <= 407),
        //     E2 2901..3100 (TAA at 3051 -> native stop) => NMD_on_Inclusion + NMD_Escape = Start_Proximal!
        //   - G_PHASE1 (+): same geometry but cds_start_phase=1 (cds_start_NF) => NMD_Escape = None!
        //   - G_LONG_EX (+): E1 3301..3800 (500 bp > 407, ATG at 3301), E2 3901..4050 (native TAA at 3991).
        //     Put an in-frame stop TAA inside E1's AD extension 3751..3800 at 3772 (nt=471 > 150, exon len 500 > 407)
        //     with E1|E2 EEJ > 50 nt after 3772? Wait: 3800 - 3774 = 26 <= 50. Put TAA at 3721 (3800 - 3723 = 77 > 50, nt=420 > 150)!
        //     AD event 3701..3800: inc has E1=3301..3800 (500 bp > 407, TAA at 3721 -> 77 nt before EEJ -> PTC!), exc trims to 3301..3700 -> native TAA at 3991 (no PTC!)
        //     => NMD_on_Inclusion + NMD_Escape = Long_Exon!
        seq[2600..2603].copy_from_slice(b"ATG");
        seq[2709..2712].copy_from_slice(b"TAA");
        seq[3050..3053].copy_from_slice(b"TAA");

        seq[3300..3303].copy_from_slice(b"ATG");
        seq[3720..3723].copy_from_slice(b"TAA");
        seq[3990..3993].copy_from_slice(b"TAA");

        // RI gene with E1(4051..4250, 200 bp) + RI(4251..4400, 150 bp, TAA at 4261) + E2(4401..4490, 90 bp) -> merged 440 bp > 407!
        // Plus E3(4495..4500? Use larger seq 5000). Let's extend seq to 5500!
        seq.extend_from_slice(coding_filler(1000).as_bytes());
        seq[4100..4103].copy_from_slice(b"ATG"); // E1: 4101..4300 (200 bp)
        seq[4310..4313].copy_from_slice(b"TAA"); // RI: 4301..4450 (150 bp), TAA at 4311 (nt=210 > 150)
        // E2: 4451..4600 (150 bp -> merged E1+RI+E2 = 500 bp > 407!), E3: 4801..5000 (native TAA at 4951)
        seq[4950..4953].copy_from_slice(b"TAA");

        let fa = dir.path().join("m5.fa");
        std::fs::write(&fa, format!(">chr1\n{}\n", String::from_utf8(seq).unwrap())).unwrap();
        let gtf = dir.path().join("m5.gtf");
        std::fs::write(
            &gtf,
            "chr1\tT\texon\t101\t300\t.\t+\t.\tgene_id \"G_3UTR_P\"; transcript_id \"T1\";\n\
             chr1\tT\texon\t501\t700\t.\t+\t.\tgene_id \"G_3UTR_P\"; transcript_id \"T1\";\n\
             chr1\tT\tCDS\t101\t190\t.\t+\t0\tgene_id \"G_3UTR_P\"; transcript_id \"T1\";\n\
             chr1\tT\tstop_codon\t191\t193\t.\t+\t0\tgene_id \"G_3UTR_P\"; transcript_id \"T1\";\n\
             chr1\tT\texon\t901\t1200\t.\t+\t.\tgene_id \"G_3UTR_CE\"; transcript_id \"T2\";\n\
             chr1\tT\tCDS\t901\t990\t.\t+\t0\tgene_id \"G_3UTR_CE\"; transcript_id \"T2\";\n\
             chr1\tT\tstop_codon\t991\t993\t.\t+\t0\tgene_id \"G_3UTR_CE\"; transcript_id \"T2\";\n\
             chr1\tT\texon\t1701\t1900\t.\t+\t.\tgene_id \"G_3UTR_CONST\"; transcript_id \"T3\";\n\
             chr1\tT\texon\t2001\t2150\t.\t+\t.\tgene_id \"G_3UTR_CONST\"; transcript_id \"T3\";\n\
             chr1\tT\texon\t2301\t2450\t.\t+\t.\tgene_id \"G_3UTR_CONST\"; transcript_id \"T3\";\n\
             chr1\tT\tCDS\t1701\t1790\t.\t+\t0\tgene_id \"G_3UTR_CONST\"; transcript_id \"T3\";\n\
             chr1\tT\tstop_codon\t1791\t1793\t.\t+\t0\tgene_id \"G_3UTR_CONST\"; transcript_id \"T3\";\n\
             chr1\tT\texon\t2601\t2660\t.\t+\t.\tgene_id \"G_SP_EX\"; transcript_id \"T4\";\n\
             chr1\tT\texon\t2901\t3100\t.\t+\t.\tgene_id \"G_SP_EX\"; transcript_id \"T4\";\n\
             chr1\tT\tCDS\t2601\t2660\t.\t+\t0\tgene_id \"G_SP_EX\"; transcript_id \"T4\";\n\
             chr1\tT\tCDS\t2901\t3050\t.\t+\t0\tgene_id \"G_SP_EX\"; transcript_id \"T4\";\n\
             chr1\tT\tstop_codon\t3051\t3053\t.\t+\t0\tgene_id \"G_SP_EX\"; transcript_id \"T4\";\n\
             chr1\tT\texon\t2600\t2660\t.\t+\t.\tgene_id \"G_PHASE1\"; transcript_id \"T5\";\n\
             chr1\tT\texon\t2901\t3100\t.\t+\t.\tgene_id \"G_PHASE1\"; transcript_id \"T5\";\n\
             chr1\tT\tCDS\t2600\t2660\t.\t+\t1\tgene_id \"G_PHASE1\"; transcript_id \"T5\";\n\
             chr1\tT\tCDS\t2901\t3050\t.\t+\t0\tgene_id \"G_PHASE1\"; transcript_id \"T5\";\n\
             chr1\tT\tstop_codon\t3051\t3053\t.\t+\t0\tgene_id \"G_PHASE1\"; transcript_id \"T5\";\n\
             chr1\tT\texon\t3301\t3800\t.\t+\t.\tgene_id \"G_LONG_EX\"; transcript_id \"T6\";\n\
             chr1\tT\texon\t3901\t4050\t.\t+\t.\tgene_id \"G_LONG_EX\"; transcript_id \"T6\";\n\
             chr1\tT\tCDS\t3301\t3800\t.\t+\t0\tgene_id \"G_LONG_EX\"; transcript_id \"T6\";\n\
             chr1\tT\tCDS\t3901\t3990\t.\t+\t2\tgene_id \"G_LONG_EX\"; transcript_id \"T6\";\n\
             chr1\tT\tstop_codon\t3991\t3993\t.\t+\t0\tgene_id \"G_LONG_EX\"; transcript_id \"T6\";\n\
             chr1\tT\texon\t4101\t4300\t.\t+\t.\tgene_id \"G_RI_500\"; transcript_id \"T7\";\n\
             chr1\tT\texon\t4451\t4600\t.\t+\t.\tgene_id \"G_RI_500\"; transcript_id \"T7\";\n\
             chr1\tT\texon\t4801\t5000\t.\t+\t.\tgene_id \"G_RI_500\"; transcript_id \"T7\";\n\
             chr1\tT\tCDS\t4101\t4300\t.\t+\t0\tgene_id \"G_RI_500\"; transcript_id \"T7\";\n\
             chr1\tT\tCDS\t4451\t4600\t.\t+\t1\tgene_id \"G_RI_500\"; transcript_id \"T7\";\n\
             chr1\tT\tCDS\t4801\t4950\t.\t+\t1\tgene_id \"G_RI_500\"; transcript_id \"T7\";\n\
             chr1\tT\tstop_codon\t4951\t4953\t.\t+\t0\tgene_id \"G_RI_500\"; transcript_id \"T7\";\n",
        )
        .unwrap();

        let diff = dir.path().join("m5.diff");
        std::fs::write(
            &diff,
            "Gene\tNode\tCoord\tStrand\tType\tPsi_A\tPsi_B\tDeltaPsi\tPvalue\tFDR\n\
             G_3UTR_P\t1\tchr1:301-500\t+\tRI\t0.1\t0.4\t0.30\t1e-6\t1e-5\n\
             G_3UTR_P\t2\tchr1:550-650\t+\tTE\t0.1\t0.5\t0.40\t1e-6\t1e-5\n\
             G_3UTR_P\t3\tchr1:501-700\t+\tAL\t0.1\t0.5\t0.40\t1e-6\t1e-5\n\
             G_3UTR_CE\t1\tchr1:1401-1500\t+\tCE\t0.1\t0.4\t0.30\t1e-6\t1e-5\n\
             G_3UTR_CE\t2\tchr1:1050-1120\t+\tCE\t0.1\t0.4\t0.30\t1e-6\t1e-5\n\
             G_3UTR_CONST\t1\tchr1:2301-2450\t+\tCE\t0.1\t0.4\t0.30\t1e-6\t1e-5\n\
             G_SP_EX\t1\tchr1:2701-2775\t+\tCE\t0.05\t0.30\t0.25\t1e-6\t1e-5\n\
             G_PHASE1\t1\tchr1:2701-2775\t+\tCE\t0.05\t0.30\t0.25\t1e-6\t1e-5\n\
             G_LONG_EX\t1\tchr1:3701-3800\t+\tAD\t0.10\t0.40\t0.30\t1e-6\t1e-5\n\
             G_RI_500\t1\tchr1:4301-4450\t+\tRI\t0.10\t0.40\t0.30\t1e-6\t1e-5\n\
             G_3UTR_P\t4\tchrMISSING:301-500\t+\tRI\t0.1\t0.4\t0.30\t1e-6\t1e-5\n",
        )
        .unwrap();

        let dge = dir.path().join("m5.dge.diff");
        std::fs::write(
            &dge,
            "Gene\tGene_Name\tBaseMean\tMean_TPM_A\tMean_TPM_B\tLog2FC\tPvalue\tFDR\n\
             G_3UTR_P\tG_3UTR_P\t100\t10\t12\t0.25\t0.001\t0.01\n\
             G_3UTR_CE\tG_3UTR_CE\t100\t10\t8\t-0.30\t0.001\t0.01\n\
             G_SP_EX\tG_SP_EX\t100\t10\t8\t-0.30\t0.001\t0.01\n\
             G_PHASE1\tG_PHASE1\t100\t10\t8\t-0.30\t0.02\t0.15\n\
             G_LONG_EX\tG_LONG_EX\t100\t10\t13\t0.35\t0.001\t0.01\n\
             G_RI_500\tG_RI_500\t100\t10\t8\t-0.30\t0.001\t0.01\n",
        )
        .unwrap();

        // Clobber guard on --dge
        let err_clob = annotate_diff_file(
            &gtf,
            &fa,
            &diff,
            &dge,
            &AnnotateConfig {
                dge_path: Some(dge.clone()),
                ..Default::default()
            },
        );
        assert!(err_clob.is_err(), "must refuse to overwrite --dge file in-place");

        let out = dir.path().join("m5.annot.diff.gz");
        let sum = annotate_diff_file(
            &gtf,
            &fa,
            &diff,
            &out,
            &AnnotateConfig {
                dge_path: Some(dge.clone()),
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(sum.utr3_nmd_inc, 1);
        assert_eq!(sum.utr3_nmd_exc, 1);

        let txt = read_gz_or_plain(&out);
        let hdr: Vec<&str> = txt.lines().next().unwrap().split('\t').collect();
        assert_eq!(hdr[17], "Consequence");
        assert_eq!(hdr[18], "NMD_Escape");
        assert_eq!(hdr[19], "DGE_Log2FC");
        assert_eq!(hdr[22], "Mechanism_Tag");
        let rows: Vec<Vec<&str>> = txt.lines().skip(1).map(|l| l.split('\t').collect()).collect();

        // Row 0: 3'UTR RI -> 3UTR_NMD_on_Exclusion + decoupled NMD_Rescue_Up (|Log2FC|=0.25 < 0.5!)
        assert_eq!(rows[0][11], "3UTR");
        assert_eq!(rows[0][13], "3UTR_EJC");
        assert_eq!(rows[0][14], "0");
        assert_eq!(rows[0][17], "3UTR_NMD_on_Exclusion");
        assert_eq!(rows[0][18], "NA");
        assert_eq!(rows[0][22], "NMD_Rescue_Up");

        // Row 1 & 2: 3'UTR TE & AL -> UTR_Only (NO fake EEJ!)
        assert_eq!(rows[1][17], "UTR_Only");
        assert_eq!(rows[2][17], "UTR_Only");

        // Row 3: 3'UTR CE -> 3UTR_NMD_on_Inclusion + decoupled Poison_Exon_NMD_Down
        assert_eq!(rows[3][13], "3UTR_EJC");
        assert_eq!(rows[3][17], "3UTR_NMD_on_Inclusion");
        assert_eq!(rows[3][22], "Poison_Exon_NMD_Down");

        // Row 4: interior 3'UTR CE -> UTR_Only
        assert_eq!(rows[4][17], "UTR_Only");

        // Row 5: constitutive 3'UTR both-PTC -> UTR_Only with PTC_Inc=true, PTC_Exc=true
        assert_eq!(rows[5][15], "true");
        assert_eq!(rows[5][16], "true");
        assert_eq!(rows[5][17], "UTR_Only");

        // Row 6: phase-0 ATG <= 150 nt -> NMD_Escape=Start_Proximal + decoupled Poison_Exon_NMD_Down
        assert_eq!(rows[6][17], "NMD_on_Inclusion");
        assert_eq!(rows[6][18], "Start_Proximal");
        assert_eq!(rows[6][22], "Poison_Exon_NMD_Down");

        // Row 7: phase=1 (cds_start_NF) -> NMD_Escape=None + Tier-2 Poison_Exon_NMD_Likely (FDR=0.15, p=0.02)
        assert_eq!(rows[7][17], "NMD_on_Inclusion");
        assert_eq!(rows[7][18], "None", "cds_start_phase=1 must NOT trigger Start_Proximal");
        assert_eq!(rows[7][22], "Poison_Exon_NMD_Likely");

        // Row 8: > 407 nt long exon AD -> NMD_Escape=Long_Exon + NMD_Discordant (DeltaPsi>0, Log2FC>0)
        assert_eq!(rows[8][17], "NMD_on_Inclusion");
        assert_eq!(rows[8][18], "Long_Exon");
        assert_eq!(rows[8][22], "NMD_Discordant");

        // Row 9: RI with merged E1+RI+E2 = 500 bp > 407 -> NMD_Escape=None (RI excluded from Long_Exon!)
        assert_eq!(rows[9][17], "NMD_on_Inclusion");
        assert_eq!(rows[9][18], "None", "RI merged exon must NOT trigger Long_Exon");
        assert_eq!(rows[9][22], "Poison_Exon_NMD_Down");

        // Row 10: missing chrom_seq -> falls back cleanly (no panic)
        assert_eq!(rows[10][17], "NA");

        // Direct unit check of `classify_mechanism_tag` for IPA symmetry, Delta_AA>=0 negative control,
        // omnibus DF>1, and continuous splicing + continuous DGE slopes:
        let cfg = AnnotateConfig::default();
        let d_down = Some(DgeGeneStat { log2fc: Some(-0.25), pvalue: Some(1e-4), fdr: Some(0.01) });
        let d_up = Some(DgeGeneStat { log2fc: Some(0.25), pvalue: Some(1e-4), fdr: Some(0.01) });
        assert_eq!(
            classify_mechanism_tag("IPA", "Start_or_Stop_Altered", Some(-120), Some(0.30), Some(0.001), Some(1.0), false, d_down, false, &cfg),
            "IPA_Truncated_Down"
        );
        assert_eq!(
            classify_mechanism_tag("AL", "Start_or_Stop_Altered", None, Some(-0.30), Some(0.001), Some(1.0), false, d_up, false, &cfg),
            "IPA_Rescue_Up"
        );
        // Lengthening AL (Delta_AA = +50 >= 0) MUST NOT be labeled IPA_Truncated_Down!
        assert_eq!(
            classify_mechanism_tag("AL", "Start_or_Stop_Altered", Some(50), Some(0.30), Some(0.001), Some(1.0), false, d_down, false, &cfg),
            "Termini_or_Cterm_Switch"
        );
        // Omnibus (DF=2, DeltaPsi=None, Log2FC=None) -> non-directional Complex_Coupled
        assert_eq!(
            classify_mechanism_tag("CE", "NMD_on_Inclusion", Some(-50), None, Some(0.001), Some(2.0), false, Some(DgeGeneStat { log2fc: None, pvalue: Some(1e-4), fdr: Some(0.01) }), false, &cfg),
            "Complex_Coupled"
        );
        // Continuous splicing + continuous DGE with small per-unit slopes -> skips dpsi_cut & lfc_cut!
        assert_eq!(
            classify_mechanism_tag("CE", "In-frame_CDS", Some(20), Some(0.003), Some(0.001), Some(1.0), true, Some(DgeGeneStat { log2fc: Some(-0.008), pvalue: Some(1e-4), fdr: Some(0.01) }), true, &cfg),
            "Complex_Coupled"
        );
    }

    #[test]
    fn test_load_annotation_gtf_byte_scanner_and_gene_filter_parity() {
        let dir = tempfile::tempdir().unwrap();
        let gtf_path = dir.path().join("annot_filter.gtf");
        let mut raw = Vec::new();
        raw.extend_from_slice(&[0xEF, 0xBB, 0xBF]);
        raw.extend_from_slice(
            concat!(
                "# comment line\r\n",
                "chr1\tHAVANA\tgene\t1\t500\t.\t+\t.\tgene_id \"ENSG000001.12\";\r\n",
                "chr1\tHAVANA\ttranscript\t1\t500\t.\t+\t.\tgene_id \"ENSG000001.12\"; transcript_id \"ENST000001.1\"; transcript_type \"protein_coding\"; tag \"MANE_Select\";\r\n",
                "chr1\tHAVANA\texon\t1\t200\t.\t+\t.\tgene_id \"ENSG000001.12\"; transcript_id \"ENST000001.1\";\r\n",
                "chr1\tHAVANA\tCDS\t50\t200\t.\t+\t0\tgene_id \"ENSG000001.12\"; transcript_id \"ENST000001.1\";\r\n",
                "chr1\tHAVANA\texon\t300\t500\t.\t+\t.\tgene_id \"ENSG000001.12\"; transcript_id \"ENST000001.1\";\r\n",
                "chr1\tHAVANA\tCDS\t300\t450\t.\t+\t1\tgene_id \"ENSG000001.12\"; transcript_id \"ENST000001.1\";\r\n",
                "chr1\tHAVANA\tstop_codon\t451\t453\t.\t+\t0\tgene_id \"ENSG000001.12\"; transcript_id \"ENST000001.1\";\r\n",
                "chr1\tHAVANA\texon\t1000\t1200\t.\t-\t.\tgene_id \"ENSG000002.3\"; transcript_id \"ENST000002.1\"; tag \"Ensembl_canonical\";\n"
            )
            .as_bytes(),
        );
        std::fs::write(&gtf_path, &raw).unwrap();

        let full = load_annotation_gtf(&gtf_path).unwrap();
        assert_eq!(full.by_gene.len(), 2);

        // Request only ENSG000001.5 (different version suffix!) -> must match ENSG000001.12 via base!
        let mut needed = FxHashSet::default();
        needed.insert(gene_base_bytes(b"ENSG000001.5").to_vec());
        let filt = load_annotation_gtf_with_filter(&gtf_path, Some(&needed)).unwrap();
        assert_eq!(filt.by_gene.len(), 1);
        assert!(filt.by_gene.contains_key("ENSG000001.12"));
        assert!(!filt.by_gene.contains_key("ENSG000002.3"));

        let tx_full = select_reference_tx(&full, "ENSG000001.5", "chr1", true, 50, 200).unwrap();
        let tx_filt = select_reference_tx(&filt, "ENSG000001.5", "chr1", true, 50, 200).unwrap();
        assert_eq!(tx_full.tx_id, tx_filt.tx_id);
        assert_eq!(tx_full.exons, tx_filt.exons);
        assert_eq!(tx_full.cds_len, tx_filt.cds_len);
        assert_eq!(tx_full.cds_min, tx_filt.cds_min);
        assert_eq!(tx_full.cds_max, tx_filt.cds_max);
        assert_eq!(tx_full.cds_start_genomic, tx_filt.cds_start_genomic);
        assert_eq!(tx_full.cds_start_phase, tx_filt.cds_start_phase);
        assert_eq!(tx_full.tag_rank, 0);
        assert_eq!(tx_full.biotype_rank, 0);
    }

    #[test]
    fn test_annotate_fai_matches_streaming_byte_for_byte() {
        let dir = tempfile::tempdir().unwrap();
        let mut seq1 = "GCCGCTGCA".repeat(300).into_bytes(); // 2700 bp
        // G_POS (+): E1 101..250, E2 501..650 (ATG at 511..513), E3 1201..1450 (TAA at 1346..1348)
        seq1[510..513].copy_from_slice(b"atg"); // lowercase to verify verbatim case handling
        seq1[660..663].copy_from_slice(b"TAA");
        seq1[1345..1348].copy_from_slice(b"UAA"); // RNA 'U' normalization parity
        // G_NEG (-): E1 2401..2550, E2 1901..2050 (rc ATG=CAT at 2040..2042), E3 1501..1700 (rc TAA=TTA at 1599..1601)
        seq1[2039..2042].copy_from_slice(b"cat");
        seq1[1598..1601].copy_from_slice(b"TTA");

        // Wrap chr1 at 60 bp/line with CRLF and chr2 at 50 bp/line with LF to exercise both line endings.
        let mut fa_bytes = Vec::new();
        fa_bytes.extend_from_slice(b">chr1 extra description\r\n");
        let chr1_off = fa_bytes.len();
        for chunk in seq1.chunks(60) {
            fa_bytes.extend_from_slice(chunk);
            fa_bytes.extend_from_slice(b"\r\n");
        }
        let seq2 = "ACTGACTGAC".repeat(40).into_bytes(); // 400 bp
        fa_bytes.extend_from_slice(b">chr2\n");
        let chr2_off = fa_bytes.len();
        for chunk in seq2.chunks(50) {
            fa_bytes.extend_from_slice(chunk);
            fa_bytes.push(b'\n');
        }

        let fa_stream = dir.path().join("genome_stream.fa");
        let fa_fai = dir.path().join("genome_fai.fa");
        std::fs::write(&fa_stream, &fa_bytes).unwrap();
        std::fs::write(&fa_fai, &fa_bytes).unwrap();
        let fai_content = format!(
            "chr1\t{}\t{}\t60\t62\nchr2\t{}\t{}\t50\t51\n",
            seq1.len(),
            chr1_off,
            seq2.len(),
            chr2_off
        );
        std::fs::write(dir.path().join("genome_fai.fa.fai"), &fai_content).unwrap();

        let gtf = dir.path().join("test.gtf");
        std::fs::write(
            &gtf,
            "chr1\tT\texon\t101\t250\t.\t+\t.\tgene_id \"G_POS\"; transcript_id \"TP1\";\n\
             chr1\tT\texon\t501\t650\t.\t+\t.\tgene_id \"G_POS\"; transcript_id \"TP1\";\n\
             chr1\tT\texon\t1201\t1450\t.\t+\t.\tgene_id \"G_POS\"; transcript_id \"TP1\";\n\
             chr1\tT\tCDS\t511\t650\t.\t+\t0\tgene_id \"G_POS\"; transcript_id \"TP1\";\n\
             chr1\tT\tCDS\t1201\t1345\t.\t+\t1\tgene_id \"G_POS\"; transcript_id \"TP1\";\n\
             chr1\tT\tstop_codon\t1346\t1348\t.\t+\t0\tgene_id \"G_POS\"; transcript_id \"TP1\";\n\
             chr1\tT\texon\t2401\t2550\t.\t-\t.\tgene_id \"G_NEG\"; transcript_id \"TN1\";\n\
             chr1\tT\texon\t1901\t2050\t.\t-\t.\tgene_id \"G_NEG\"; transcript_id \"TN1\";\n\
             chr1\tT\texon\t1501\t1700\t.\t-\t.\tgene_id \"G_NEG\"; transcript_id \"TN1\";\n\
             chr1\tT\tCDS\t1901\t2042\t.\t-\t0\tgene_id \"G_NEG\"; transcript_id \"TN1\";\n\
             chr1\tT\tCDS\t1602\t1700\t.\t-\t2\tgene_id \"G_NEG\"; transcript_id \"TN1\";\n\
             chr1\tT\tstop_codon\t1599\t1601\t.\t-\t0\tgene_id \"G_NEG\"; transcript_id \"TN1\";\n\
             chr2\tT\texon\t10\t200\t.\t+\t.\tgene_id \"G_NC\"; transcript_id \"TNC1\";\n",
        )
        .unwrap();

        let diff = dir.path().join("events.diff");
        std::fs::write(
            &diff,
            "Gene\tNode\tCoord\tStrand\tType\tPsi_A\tPsi_B\tDeltaPsi\tPvalue\tFDR\n\
             G_POS\t1\tchr1:651-800\t+\tIPA\t0.1\t0.6\t0.5\t1e-6\t1e-5\n\
             G_POS\t2\tchr1:301-420\t+\tAL\t0.1\t0.6\t0.5\t1e-6\t1e-5\n\
             G_POS\t3\tchr1:700-750\t+\tCE\t0.1\t0.6\t0.5\t1e-6\t1e-5\n\
             G_POS\t4\tchr1:1360-1420\t+\tIPA\t0.1\t0.6\t0.5\t1e-6\t1e-5\n\
             G_POS\t5\tchr1:2600-2900\t+\tCE\t0.1\t0.6\t0.5\t1e-6\t1e-5\n\
             G_NEG\t1\tchr1:2151-2280\t-\tAL\t0.1\t0.6\t0.5\t1e-6\t1e-5\n\
             G_NEG\t2\tchr1:1750-1810\t-\tCE\t0.1\t0.6\t0.5\t1e-6\t1e-5\n\
             G_NEG\t3\tchr1:1501-1700\t-\tBS\t0.1\t0.6\t0.5\t1e-6\t1e-5\n\
             G_NC\t1\tchr2:50-100\t+\tCE\t0.1\t0.6\t0.5\t1e-6\t1e-5\n\
             G_MISS\t1\tchrUn:10-50\t+\tCE\t0.1\t0.6\t0.5\t1e-6\t1e-5\n",
        )
        .unwrap();

        let out_stream = dir.path().join("stream.annot.tsv");
        let out_fai = dir.path().join("fai.annot.tsv");
        let s1 = annotate_diff_file(&gtf, &fa_stream, &diff, &out_stream, &AnnotateConfig::default())
            .unwrap();
        let s2 =
            annotate_diff_file(&gtf, &fa_fai, &diff, &out_fai, &AnnotateConfig::default()).unwrap();

        let b1 = std::fs::read(&out_stream).unwrap();
        let b2 = std::fs::read(&out_fai).unwrap();
        assert_eq!(b1, b2, ".fai path must match streaming FASTA byte-for-byte");
        assert_eq!(s1.total_events, s2.total_events);
        assert_eq!(s1.annotated_coding, s2.annotated_coding);

        // Corrupt `.fai` line_width mid-record and verify automatic fallback stays byte-identical.
        let bad_fai = format!(
            "chr1\t{}\t{}\t60\t61\nchr2\t{}\t{}\t50\t51\n",
            seq1.len(),
            chr1_off,
            seq2.len(),
            chr2_off
        );
        std::fs::write(dir.path().join("genome_fai.fa.fai"), bad_fai).unwrap();
        let out_fallback = dir.path().join("fallback.annot.tsv");
        annotate_diff_file(
            &gtf,
            &fa_fai,
            &diff,
            &out_fallback,
            &AnnotateConfig::default(),
        )
        .unwrap();
        assert_eq!(b1, std::fs::read(&out_fallback).unwrap());
    }
}
