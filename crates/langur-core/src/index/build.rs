//! End-to-end `langur index` builder pipeline:
//! GTF2.2 (+ optional BAM supplementation) + Genome FASTA -> `.lidx` + `.exons.tsv.gz` + `.paths.tsv.gz`.

use crate::annotation::bam::{supplement_refset_from_bam, BamSupplementOptions};
use crate::annotation::sj::{supplement_refset_from_sj, SjSupplementOptions};
use crate::annotation::{load_gtf_file, GtfOptions, RefGene, RefSet};
use crate::error::{Result, LangurError};
use crate::graph::{build_splice_graph, BuiltSpliceGraph, GC_BINS, GC_WINDOW_LEN};
use crate::index::decoy::{
    build_masked_csg_intervals_from_nodes, extract_chrom_decoys_with_masked,
    extract_external_decoy_seq_with_compactor, DecoyExtractConfig,
};
use crate::index::format::{
    AnnoJunctionRecord, ChromRecord, DecoyRecord, GeneRecord, IndexHeader, MmapIndex, NodeRecord,
    PackedSeedHit, SectionTag, StrRef, StreamingIndexWriter, TranscriptRecord, FLAG_HAS_BAM_NOVEL,
    FLAG_HAS_DECOYS, FLAG_HAS_JNC_SEEDS, FLAG_HASH_MAY_COLLIDE, FLAG_KEY_LO_U16, LIDX_MAGIC,
    LIDX_VERSION,
};
use crate::index::minimizer::{
    choose_bucket_bits, extract_csg_postings_from_flat, plan_minimizer_table,
    stream_minimizer_table_batches, DecoyPostingCompactor, PostingVec, SelectiveCsgFilter,
    DECOY_COMPACT_BASE_WATERMARK,
};
use crate::seq::is_bijective_hash;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

const FASTA_READ_BUF_CAP: usize = 256 * 1024;
const AUX_BUF_FLUSH_BYTES: usize = 256 * 1024;

struct PrefixFile {
    prefix: [u8; 2],
    pos: usize,
    len: usize,
    file: File,
}

impl Read for PrefixFile {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        if self.pos < self.len {
            let avail = self.len - self.pos;
            let n = avail.min(buf.len());
            buf[..n].copy_from_slice(&self.prefix[self.pos..self.pos + n]);
            self.pos += n;
            return Ok(n);
        }
        loop {
            match self.file.read(buf) {
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                other => return other,
            }
        }
    }
}

enum FastaSource {
    Plain(BufReader<PrefixFile>),
    Gzip(Box<BufReader<MultiGzDecoder<BufReader<PrefixFile>>>>),
}

impl FastaSource {
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        match self {
            FastaSource::Plain(r) => r.fill_buf(),
            FastaSource::Gzip(r) => r.fill_buf(),
        }
    }

    fn consume(&mut self, amt: usize) {
        match self {
            FastaSource::Plain(r) => r.consume(amt),
            FastaSource::Gzip(r) => r.consume(amt),
        }
    }
}

struct FastaRecord<'a> {
    id: &'a [u8],
    seq: &'a [u8],
}

/// Compact single-buffer streaming FASTA reader (plain and `MultiGzDecoder`) that strips
/// `\r`/`\n` directly into one reusable `Vec<u8>` dropped at pass end.
struct StreamingFastaReader {
    source: FastaSource,
    header: Vec<u8>,
    seq: Vec<u8>,
    eof: bool,
}

fn append_without_cr(dst: &mut Vec<u8>, mut chunk: &[u8]) {
    while let Some(cr) = memchr::memchr(b'\r', chunk) {
        dst.extend_from_slice(&chunk[..cr]);
        chunk = &chunk[cr + 1..];
    }
    dst.extend_from_slice(chunk);
}

impl StreamingFastaReader {
    fn next_record(&mut self) -> std::io::Result<Option<FastaRecord<'_>>> {
        if self.eof {
            return Ok(None);
        }

        self.header.clear();
        self.seq.clear();

        {
            let buf = self.source.fill_buf()?;
            if buf.is_empty() {
                self.eof = true;
                return Ok(None);
            }
            if buf[0] != b'>' {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::InvalidData,
                    format!(
                        "expected '>' at start of FASTA record, found byte 0x{:02x}",
                        buf[0]
                    ),
                ));
            }
            self.source.consume(1);
        }

        loop {
            let buf = self.source.fill_buf()?;
            if buf.is_empty() {
                self.eof = true;
                break;
            }
            if let Some(nl) = memchr::memchr(b'\n', buf) {
                self.header.extend_from_slice(&buf[..nl]);
                self.source.consume(nl + 1);
                break;
            }
            self.header.extend_from_slice(buf);
            let n = buf.len();
            self.source.consume(n);
        }
        if self.header.last() == Some(&b'\r') {
            self.header.pop();
        }

        if !self.eof {
            let mut at_line_start = true;
            'seq: loop {
                let buf = self.source.fill_buf()?;
                if buf.is_empty() {
                    self.eof = true;
                    break;
                }
                let has_cr = memchr::memchr(b'\r', buf).is_some();
                let mut pos = 0usize;
                let len = buf.len();

                if !has_cr {
                    while pos < len {
                        if at_line_start && buf[pos] == b'>' {
                            self.source.consume(pos);
                            break 'seq;
                        }
                        if let Some(rel_nl) = memchr::memchr(b'\n', &buf[pos..]) {
                            self.seq.extend_from_slice(&buf[pos..pos + rel_nl]);
                            pos += rel_nl + 1;
                            at_line_start = true;
                        } else {
                            self.seq.extend_from_slice(&buf[pos..]);
                            pos = len;
                            at_line_start = false;
                        }
                    }
                } else {
                    while pos < len {
                        if at_line_start && buf[pos] == b'>' {
                            self.source.consume(pos);
                            break 'seq;
                        }
                        if let Some(rel_nl) = memchr::memchr(b'\n', &buf[pos..]) {
                            let mut line_end = pos + rel_nl;
                            if line_end > pos && buf[line_end - 1] == b'\r' {
                                line_end -= 1;
                            }
                            append_without_cr(&mut self.seq, &buf[pos..line_end]);
                            pos += rel_nl + 1;
                            at_line_start = true;
                        } else {
                            append_without_cr(&mut self.seq, &buf[pos..]);
                            pos = len;
                            at_line_start = false;
                        }
                    }
                }
                self.source.consume(len);
            }
        }

        Ok(Some(FastaRecord {
            id: &self.header,
            seq: &self.seq,
        }))
    }
}

/// Open a plain or gzip/bgzip/multi-member-gzip FASTA file using explicit `MultiGzDecoder`
/// so concatenated multi-member `.fa.gz` and `bgzip` streams never silently truncate after member 1.
fn open_fasta_reader(path: &Path) -> Result<StreamingFastaReader> {
    let mut f = File::open(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut magic = [0u8; 2];
    let mut n = 0usize;
    while n < magic.len() {
        match f.read(&mut magic[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(LangurError::Io(e)),
        }
    }
    if n == 0 {
        return Err(LangurError::Fasta(format!(
            "failed to open FASTA {}: empty file",
            path.display()
        )));
    }

    let prefix_file = PrefixFile {
        prefix: magic,
        pos: 0,
        len: n,
        file: f,
    };
    let mut source = if n == 2 && magic == [0x1F, 0x8B] {
        FastaSource::Gzip(Box::new(BufReader::with_capacity(
            FASTA_READ_BUF_CAP,
            MultiGzDecoder::new(BufReader::with_capacity(FASTA_READ_BUF_CAP, prefix_file)),
        )))
    } else {
        FastaSource::Plain(BufReader::with_capacity(FASTA_READ_BUF_CAP, prefix_file))
    };

    let first = source
        .fill_buf()
        .map_err(|e| LangurError::Fasta(format!("failed to open FASTA {}: {e}", path.display())))?;
    if first.is_empty() {
        return Err(LangurError::Fasta(format!(
            "failed to open FASTA {}: empty file",
            path.display()
        )));
    }
    if first[0] != b'>' {
        return Err(LangurError::Fasta(format!(
            "failed to open FASTA {}: expected '>' at start of FASTA, found byte 0x{:02x}",
            path.display(),
            first[0]
        )));
    }

    Ok(StreamingFastaReader {
        source,
        header: Vec::with_capacity(256),
        seq: Vec::new(),
        eof: false,
    })
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum DecoyMode {
    /// Automatically extract selective non-CSG genomic decoys from the genome FASTA (default).
    SelectiveGenome,
    /// Use only explicitly supplied external decoy FASTA file(s).
    ExternalFasta(PathBuf),
    /// Disable decoy indexing entirely.
    None,
}

#[derive(Clone, Debug)]
pub struct IndexBuildConfig {
    /// Odd minimizer k-mer size (`13..=31`, default `17`; tests may use smaller odd `k >= 3`).
    pub minimizer_k: usize,
    /// Minimizer window size (`>= 1`, default `8`).
    pub minimizer_w: usize,
    /// Optional explicit bucket-bits override (`None` = auto-select preserving bijection for `k <= 27`).
    pub bucket_bits: Option<u16>,
    /// Maximum CSG postings stored per minimizer (default `256`).
    pub max_csg_occ: usize,
    /// Maximum decoy postings stored per minimizer (default `32`).
    pub max_decoy_occ: usize,
    /// Include `(k-1)+(k-1)` annotated junction-bridge minimizers (default `true`).
    pub include_jnc_seeds: bool,
    /// Decoy construction mode (default `SelectiveGenome`).
    pub decoy_mode: DecoyMode,
    /// Padding around CSG-colliding decoy hits in bp (default `250`).
    pub decoy_window_pad: usize,
    /// Exclude high-frequency CSG repeat minimizers (`occ > decoy_max_csg_occ`) from seeding
    /// selective genomic decoy windows (default `16`).
    pub decoy_max_csg_occ: usize,
    /// Minimum distinct CSG-colliding minimizers within `decoy_cluster_span_bp` to emit a
    /// selective genomic decoy window (default `2`).
    pub decoy_min_cluster_hits: usize,
    /// Maximum span (bp) between distinct CSG-colliding minimizers to form a decoy cluster (default `150`).
    pub decoy_cluster_span_bp: u32,
    /// GTF parsing/filtering options.
    pub gtf: GtfOptions,
    /// Optional indexed BAM file for de novo splice-site supplementation.
    pub bam_path: Option<PathBuf>,
    /// BAM supplementation options.
    pub bam_opts: BamSupplementOptions,
    /// Optional splice-junction table files (`STAR SJ.out.tab`, `regtools` BED12, `.jnc.gz`, BED6, TSV).
    pub sj_paths: Vec<PathBuf>,
    /// Splice-junction table supplementation options.
    pub sj_opts: SjSupplementOptions,
}

impl Default for IndexBuildConfig {
    fn default() -> Self {
        Self {
            minimizer_k: 17,
            minimizer_w: 8,
            bucket_bits: None,
            max_csg_occ: 256,
            max_decoy_occ: 32,
            include_jnc_seeds: true,
            decoy_mode: DecoyMode::SelectiveGenome,
            decoy_window_pad: 120,
            decoy_max_csg_occ: 16,
            decoy_min_cluster_hits: 4,
            decoy_cluster_span_bp: 80,
            gtf: GtfOptions::default(),
            bam_path: None,
            bam_opts: BamSupplementOptions::default(),
            sj_paths: Vec::new(),
            sj_opts: SjSupplementOptions::default(),
        }
    }
}

impl IndexBuildConfig {
    pub fn validate(&self) -> Result<()> {
        if self.minimizer_k < 3 || self.minimizer_k > 31 || self.minimizer_k.is_multiple_of(2) {
            return Err(LangurError::InvalidParam(format!(
                "minimizer_k must be an odd integer in 3..=31 (got {})",
                self.minimizer_k
            )));
        }
        if self.minimizer_w == 0 || self.minimizer_w > 64 {
            return Err(LangurError::InvalidParam(format!(
                "minimizer_w must be in 1..=64 (got {})",
                self.minimizer_w
            )));
        }
        if self.max_csg_occ == 0 || self.max_csg_occ > (u16::MAX as usize) {
            return Err(LangurError::InvalidParam(format!(
                "max_csg_occ must be in 1..={} (got {})",
                u16::MAX,
                self.max_csg_occ
            )));
        }
        if self.max_decoy_occ > (u8::MAX as usize) {
            return Err(LangurError::InvalidParam(format!(
                "max_decoy_occ must be <= {} (got {})",
                u8::MAX,
                self.max_decoy_occ
            )));
        }
        if !self.sj_opts.min_frac.is_finite()
            || self.sj_opts.min_frac < 0.0
            || self.sj_opts.min_frac >= 1.0
        {
            return Err(LangurError::InvalidParam(format!(
                "--sj-min-frac must be finite and in [0.0, 1.0), got {}",
                self.sj_opts.min_frac
            )));
        }
        Ok(())
    }
}

#[derive(Clone, Debug)]
pub struct IndexBuildStats {
    pub num_chroms: usize,
    pub num_genes: usize,
    pub num_nodes: usize,
    pub num_transcripts: usize,
    pub num_anno_junctions: usize,
    pub num_decoys: usize,
    pub csg_seq_len: u64,
    pub decoy_seq_bases: u64,
    pub num_min_keys: u64,
    pub num_min_postings: u64,
    pub num_hash_collisions: u64,
    pub bam_novel_ss: usize,
    pub sj_novel_ss: usize,
    pub sj_junctions_loaded: usize,
    pub file_size_bytes: u64,
}

/// Build a `.lidx` index from genome FASTA + GTF2.2 (+ optional BAM / `--sj` junction tables) on disk.
/// Uses a 2-pass FASTA stream so peak RAM never holds the entire genome simultaneously.
pub fn build_index_from_files(
    fasta_path: &Path,
    gtf_path: &Path,
    out_idx_path: &Path,
    cfg: &IndexBuildConfig,
) -> Result<IndexBuildStats> {
    build_index_from_files_impl(fasta_path, gtf_path, out_idx_path, None, cfg)
}

/// Build a `.lidx` index and write Whippet2-compatible `.exons.tsv.gz` and `.paths.tsv.gz`
/// directly from the in-memory flattened tables without reopening the `.lidx` via `mmap`.
pub fn build_index_with_aux_from_files(
    fasta_path: &Path,
    gtf_path: &Path,
    out_idx_path: &Path,
    out_exons_path: &Path,
    out_paths_path: &Path,
    cfg: &IndexBuildConfig,
) -> Result<IndexBuildStats> {
    build_index_from_files_impl(
        fasta_path,
        gtf_path,
        out_idx_path,
        Some((out_exons_path, out_paths_path)),
        cfg,
    )
}

fn reserve_quarter<T>(v: &mut Vec<T>, add: usize) {
    if add == 0 {
        return;
    }
    if v.len() + add > v.capacity() {
        let extra = if v.capacity() == 0 {
            0
        } else {
            (v.capacity() / 4).max(256)
        };
        v.reserve_exact(add.saturating_add(extra));
    }
}

/// Compact flat `.lidx` graph section buffers populated chromosome-by-chromosome during Pass 1
/// so `BuiltSpliceGraph` trees and their small per-transcript allocations are dropped per chrom.
struct FlatGraphTables {
    chrom_list: Vec<(String, u32)>,
    chrom_gene_ranges: Vec<(u32, u32)>,
    chrom_masked_intervals: Vec<Vec<(u32, u32)>>,
    gene_string_pool: Vec<u8>,
    genes: Vec<GeneRecord>,
    gene_prefix_max_end: Vec<u32>,
    nodes: Vec<NodeRecord>,
    anno_junctions: Vec<AnnoJunctionRecord>,
    transcripts: Vec<TranscriptRecord>,
    tx_nodes: Vec<u16>,
    tx_node_prefix_len: Vec<u32>,
    tx_expected_gc: Vec<f32>,
    csg_seq: Vec<u8>,
    anno_junctions_by_dst: Vec<AnnoJunctionRecord>,
    node_tx_mask: Vec<u64>,
}

impl FlatGraphTables {
    fn new() -> Self {
        Self {
            chrom_list: Vec::new(),
            chrom_gene_ranges: Vec::new(),
            chrom_masked_intervals: Vec::new(),
            gene_string_pool: Vec::new(),
            genes: Vec::new(),
            gene_prefix_max_end: Vec::new(),
            nodes: Vec::new(),
            anno_junctions: Vec::new(),
            transcripts: Vec::new(),
            tx_nodes: Vec::new(),
            tx_node_prefix_len: Vec::new(),
            tx_expected_gc: Vec::new(),
            csg_seq: Vec::new(),
            anno_junctions_by_dst: Vec::new(),
            node_tx_mask: Vec::new(),
        }
    }

    fn push_chrom(
        &mut self,
        chrom_name: String,
        chrom_len: u32,
        built: Vec<BuiltSpliceGraph>,
        compute_masked: bool,
        k: usize,
    ) -> Result<()> {
        let total_genes_after = self.genes.len() + built.len();
        if total_genes_after > (PackedSeedHit::MAX_GENE_ID as usize) + 1 {
            return Err(LangurError::InvalidParam(format!(
                "index gene count {} exceeds 20-bit PackedSeedHit limit ({})",
                total_genes_after,
                (PackedSeedHit::MAX_GENE_ID as usize) + 1
            )));
        }

        let mut add_nodes = 0usize;
        let mut add_jncs = 0usize;
        let mut add_tx = 0usize;
        let mut add_tx_nodes = 0usize;
        let mut add_tx_gc = 0usize;
        let mut add_csg_seq = 0usize;
        let mut add_str_bytes = 0usize;
        for sg in &built {
            if sg.nodes.len() > (PackedSeedHit::MAX_NODE_ID as usize) + 1 {
                return Err(LangurError::InvalidParam(format!(
                    "gene '{}' has {} nodes, exceeding 16-bit limit ({})",
                    sg.gene_id,
                    sg.nodes.len(),
                    (PackedSeedHit::MAX_NODE_ID as usize) + 1
                )));
            }
            if sg.anno_junctions.len() > (1usize << 20) {
                return Err(LangurError::InvalidParam(format!(
                    "gene '{}' has {} annotated junctions, exceeding 20-bit limit",
                    sg.gene_id,
                    sg.anno_junctions.len()
                )));
            }
            for nd in &sg.nodes {
                if nd.len > PackedSeedHit::MAX_NODE_OFFSET + 1 {
                    return Err(LangurError::InvalidParam(format!(
                        "gene '{}' node length {} exceeds 24-bit PackedSeedHit offset limit",
                        sg.gene_id, nd.len
                    )));
                }
            }
            add_nodes += sg.nodes.len();
            add_jncs += sg.anno_junctions.len();
            add_tx += sg.transcripts.len();
            add_csg_seq += sg.seq.len();
            add_str_bytes += sg.gene_id.len() + sg.gene_name.len();
            for tx in &sg.transcripts {
                add_tx_nodes += tx.nodes.len();
                add_tx_gc += tx.expected_gc.len();
                add_str_bytes += tx.tx_id.len();
            }
        }

        let chrom_id = self.chrom_list.len() as u32;
        let first_gene = self.genes.len() as u32;
        let num_genes_chr = built.len() as u32;
        let chrom_node_start = self.nodes.len();

        self.chrom_list.push((chrom_name, chrom_len));
        self.chrom_gene_ranges.push((first_gene, num_genes_chr));

        reserve_quarter(&mut self.gene_string_pool, add_str_bytes);
        reserve_quarter(&mut self.genes, built.len());
        reserve_quarter(&mut self.gene_prefix_max_end, built.len());
        reserve_quarter(&mut self.nodes, add_nodes);
        reserve_quarter(&mut self.anno_junctions, add_jncs);
        reserve_quarter(&mut self.transcripts, add_tx);
        reserve_quarter(&mut self.tx_nodes, add_tx_nodes);
        reserve_quarter(&mut self.tx_node_prefix_len, add_tx_nodes);
        reserve_quarter(&mut self.tx_expected_gc, add_tx_gc);
        reserve_quarter(&mut self.csg_seq, add_csg_seq);
        reserve_quarter(&mut self.anno_junctions_by_dst, add_jncs);
        reserve_quarter(&mut self.node_tx_mask, add_nodes);

        let mut running_max_end = 0u32;
        for (local_g, sg) in built.into_iter().enumerate() {
            let gidx = first_gene + (local_g as u32);
            let seq_offset = self.csg_seq.len() as u64;
            let node_offset = self.nodes.len() as u32;
            let tx_offset = self.transcripts.len() as u32;
            let anno_jnc_offset = self.anno_junctions.len() as u32;

            // Preserve exact StringPool order per gene: all tx_ids, then gene_id, then gene_name.
            for tx in &sg.transcripts {
                let tx_str_off = self.gene_string_pool.len() as u32;
                self.gene_string_pool.extend_from_slice(tx.tx_id.as_bytes());
                let tx_id = StrRef {
                    offset: tx_str_off,
                    len: tx.tx_id.len() as u32,
                };
                let tx_node_offset = self.tx_nodes.len() as u32;
                let tx_flags = (tx.is_basic as u32) | (((tx.tsl as u32) & 0x07) << 1);
                self.transcripts.push(TranscriptRecord {
                    tx_id,
                    gene_id: gidx,
                    tx_node_offset,
                    num_nodes: tx.nodes.len() as u32,
                    seq_len: tx.seq_len,
                    genomic_start: tx.tx_start,
                    genomic_end: tx.tx_end,
                    flags: tx_flags,
                });
                self.tx_nodes.extend_from_slice(&tx.nodes);
                self.tx_node_prefix_len
                    .extend_from_slice(&tx.node_prefix_len);
                self.tx_expected_gc.extend_from_slice(&tx.expected_gc);
            }

            let gene_id_off = self.gene_string_pool.len() as u32;
            self.gene_string_pool
                .extend_from_slice(sg.gene_id.as_bytes());
            let gene_id = StrRef {
                offset: gene_id_off,
                len: sg.gene_id.len() as u32,
            };
            let gene_name_off = self.gene_string_pool.len() as u32;
            self.gene_string_pool
                .extend_from_slice(sg.gene_name.as_bytes());
            let gene_name = StrRef {
                offset: gene_name_off,
                len: sg.gene_name.len() as u32,
            };

            let mut g_flags = 0u32;
            if sg.strand {
                g_flags |= GeneRecord::FLAG_POS_STRAND;
            }
            if sg.has_ambig {
                g_flags |= GeneRecord::FLAG_HAS_AMBIG;
            }
            if sg.has_bam_novel {
                g_flags |= GeneRecord::FLAG_HAS_BAM_NOVEL;
            }

            self.genes.push(GeneRecord {
                gene_id,
                gene_name,
                seq_offset,
                chrom_id,
                genomic_start: sg.genomic_start,
                genomic_end: sg.genomic_end,
                seq_len: sg.seq.len() as u32,
                node_offset,
                num_nodes: sg.nodes.len() as u32,
                tx_offset,
                num_tx: sg.transcripts.len() as u32,
                anno_jnc_offset,
                num_anno_jnc: sg.anno_junctions.len() as u32,
                mean_tx_len: sg.mean_tx_len,
                flags: g_flags,
            });

            if sg.genomic_end > running_max_end {
                running_max_end = sg.genomic_end;
            }
            self.gene_prefix_max_end.push(running_max_end);

            for nd in &sg.nodes {
                let edges_packed = nd.left_edge.as_u8() | (nd.right_edge.as_u8() << 4);
                let splice_meta = (nd.acc_dinuc as u8)
                    | ((nd.don_dinuc as u8) << 2)
                    | ((nd.is_novel_acc as u8) << 4)
                    | ((nd.is_novel_don as u8) << 5)
                    | ((nd.has_ambig as u8) << 6);
                self.nodes.push(NodeRecord {
                    gene_seq_offset: nd.gene_seq_offset,
                    genomic_coord: nd.genomic_coord,
                    len: nd.len,
                    acceptor_flank_2bit: nd.acceptor_flank_2bit,
                    donor_flank_2bit: nd.donor_flank_2bit,
                    edges_packed,
                    splice_meta,
                    acceptor_flank_len: nd.acceptor_flank_len,
                    donor_flank_len: nd.donor_flank_len,
                });
            }

            let mask_start = self.node_tx_mask.len();
            let num_nodes_g = sg.nodes.len();
            self.node_tx_mask.resize(mask_start + num_nodes_g, 0u64);
            if sg.transcripts.len() <= 64 {
                let masks = &mut self.node_tx_mask[mask_start..mask_start + num_nodes_g];
                for (rel_tx, tx) in sg.transcripts.iter().enumerate() {
                    let bit = 1u64 << rel_tx;
                    for &nid in &tx.nodes {
                        masks[nid as usize] |= bit;
                    }
                }
            }

            let dst_jnc_start = self.anno_junctions_by_dst.len();
            for j in &sg.anno_junctions {
                let rec = AnnoJunctionRecord {
                    src_node: j.src_node,
                    dst_node: j.dst_node,
                    flags: j.flags,
                    tx_support: j.tx_support,
                };
                self.anno_junctions.push(rec);
                self.anno_junctions_by_dst.push(rec);
            }
            self.anno_junctions_by_dst[dst_jnc_start..]
                .sort_unstable_by_key(|j| (j.dst_node, j.src_node));

            self.csg_seq.extend_from_slice(&sg.seq);
        }

        if compute_masked {
            let masked = build_masked_csg_intervals_from_nodes(
                &self.nodes[chrom_node_start..],
                chrom_len,
                k,
            );
            self.chrom_masked_intervals.push(masked);
        }

        Ok(())
    }
}

struct GraphPhaseOutput {
    writer: StreamingIndexWriter,
    csg_postings: PostingVec,
    anno_junctions_by_dst: Vec<AnnoJunctionRecord>,
    node_tx_mask: Vec<u64>,
    chrom_list: Vec<(String, u32)>,
    chrom_masked_intervals: Vec<Vec<(u32, u32)>>,
    num_chroms: usize,
    num_genes: usize,
    tot_nodes: usize,
    tot_jncs: usize,
    tot_tx: usize,
    tot_csg_seq: usize,
    bucket_bits: u16,
    key_lo_u16: bool,
    hash_bits: u32,
    bijective: bool,
}

/// Write `.lidx` sections 1..=11 (`StringPool`..`CsgSeq`) and optional auxiliary `.exons.tsv.gz`
/// / `.paths.tsv.gz` directly from `FlatGraphTables`, extract and sort/cap CSG minimizer postings,
/// and release all large graph/sequence buffers before Pass 2 decoy extraction.
fn write_graph_sections_and_extract_csg(
    out_idx_path: &Path,
    aux_paths: Option<(&Path, &Path)>,
    mut flat: FlatGraphTables,
    cfg: &IndexBuildConfig,
) -> Result<GraphPhaseOutput> {
    if flat.genes.is_empty() {
        return Err(LangurError::NoMatchingGenes);
    }

    let mut chrom_str_pool: Vec<u8> = Vec::new();
    let mut chroms: Vec<ChromRecord> = Vec::with_capacity(flat.chrom_list.len());
    for ((cname, clen), &(fg, ng)) in flat.chrom_list.iter().zip(flat.chrom_gene_ranges.iter()) {
        let off = chrom_str_pool.len() as u32;
        chrom_str_pool.extend_from_slice(cname.as_bytes());
        chroms.push(ChromRecord {
            name: StrRef {
                offset: off,
                len: cname.len() as u32,
            },
            length: *clen,
            first_gene: fg,
            num_genes: ng,
            _pad: 0,
        });
    }
    let chrom_str_end = chrom_str_pool.len() as u32;
    for g in &mut flat.genes {
        g.gene_id.offset = g.gene_id.offset.wrapping_add(chrom_str_end);
        g.gene_name.offset = g.gene_name.offset.wrapping_add(chrom_str_end);
    }
    for tx in &mut flat.transcripts {
        tx.tx_id.offset = tx.tx_id.offset.wrapping_add(chrom_str_end);
    }

    let num_chroms = chroms.len();
    let num_genes = flat.genes.len();
    let tot_nodes = flat.nodes.len();
    let tot_jncs = flat.anno_junctions.len();
    let tot_tx = flat.transcripts.len();
    let tot_csg_seq = flat.csg_seq.len();

    let mut writer = StreamingIndexWriter::create(out_idx_path)?;

    // Section 0: StringPool (chrom names, then per-gene tx_ids, gene_id, gene_name).
    writer.begin_section(SectionTag::StringPool)?;
    writer.write_active_bytes(&chrom_str_pool)?;
    writer.write_active_bytes(&flat.gene_string_pool)?;
    let total_str_bytes = (chrom_str_pool.len() + flat.gene_string_pool.len()) as u64;
    writer.end_section(total_str_bytes)?;

    // Section 1: Chroms
    writer.write_section_slice(
        SectionTag::Chroms,
        bytemuck::cast_slice(&chroms),
        num_chroms as u64,
    )?;

    // Section 2: Genes
    writer.write_section_slice(
        SectionTag::Genes,
        bytemuck::cast_slice(&flat.genes),
        num_genes as u64,
    )?;

    // Section 3: GenePrefixMaxEnd
    writer.write_section_slice(
        SectionTag::GenePrefixMaxEnd,
        bytemuck::cast_slice(&flat.gene_prefix_max_end),
        num_genes as u64,
    )?;
    drop(flat.gene_prefix_max_end);

    // Section 4: Nodes
    writer.write_section_slice(
        SectionTag::Nodes,
        bytemuck::cast_slice(&flat.nodes),
        tot_nodes as u64,
    )?;

    // Section 5: AnnoJunctions
    writer.write_section_slice(
        SectionTag::AnnoJunctions,
        bytemuck::cast_slice(&flat.anno_junctions),
        tot_jncs as u64,
    )?;

    // Section 6: Transcripts
    writer.write_section_slice(
        SectionTag::Transcripts,
        bytemuck::cast_slice(&flat.transcripts),
        tot_tx as u64,
    )?;

    // Section 7: TxNodes
    writer.write_section_slice(
        SectionTag::TxNodes,
        bytemuck::cast_slice(&flat.tx_nodes),
        flat.tx_nodes.len() as u64,
    )?;

    // Write Whippet2-compatible `.exons.tsv.gz` and `.paths.tsv.gz` concurrently from flat tables
    // before releasing string/transcript tables.
    if let Some((exons_path, paths_path)) = aux_paths {
        let aux = AuxTableView {
            chrom_str_pool: &chrom_str_pool,
            gene_str_pool: &flat.gene_string_pool,
            gene_str_base: chrom_str_end,
            chroms: &chroms,
            genes: &flat.genes,
            nodes: &flat.nodes,
            transcripts: &flat.transcripts,
            tx_nodes: &flat.tx_nodes,
            node_tx_mask: &flat.node_tx_mask,
        };
        let (exons_res, paths_res) = rayon::join(
            || write_exons_tsv_gz_from_tables(exons_path, &aux),
            || write_paths_tsv_gz_from_tables(paths_path, &aux),
        );
        exons_res?;
        paths_res?;
    }
    drop(chrom_str_pool);
    drop(flat.gene_string_pool);
    drop(chroms);
    drop(flat.transcripts);
    drop(flat.tx_nodes);

    // Section 8: TxNodePrefixLen
    writer.write_section_slice(
        SectionTag::TxNodePrefixLen,
        bytemuck::cast_slice(&flat.tx_node_prefix_len),
        flat.tx_node_prefix_len.len() as u64,
    )?;
    drop(flat.tx_node_prefix_len);

    // Section 9: TxExpectedGc
    writer.write_section_slice(
        SectionTag::TxExpectedGc,
        bytemuck::cast_slice(&flat.tx_expected_gc),
        flat.tx_expected_gc.len() as u64,
    )?;
    drop(flat.tx_expected_gc);

    // Section 10: CsgSeq
    writer.write_section_slice(SectionTag::CsgSeq, &flat.csg_seq, tot_csg_seq as u64)?;

    // Estimate unique minimizers to choose optimal `(bucket_bits, key_lo_u16)` BEFORE extracting hashes.
    let est_unique = (tot_csg_seq * 2) / (cfg.minimizer_w + 1);
    let (bucket_bits, key_lo_u16) = choose_bucket_bits(cfg.minimizer_k, est_unique, cfg.bucket_bits);
    let key_lo_bits: u32 = if key_lo_u16 { 16 } else { 32 };
    let hash_bits = (bucket_bits as u32) + key_lo_bits;
    let bijective = is_bijective_hash(cfg.minimizer_k, hash_bits);

    // Extract CSG (+ annotated junction bridge) minimizer postings directly from flat tables,
    // then drop `csg_seq`/`nodes`/`anno_junctions`/`genes` immediately before sorting and Pass 2.
    let mut csg_postings = extract_csg_postings_from_flat(
        &flat.genes,
        &flat.nodes,
        &flat.anno_junctions,
        &flat.csg_seq,
        cfg.minimizer_k,
        cfg.minimizer_w,
        hash_bits,
        cfg.include_jnc_seeds,
    );
    drop(flat.csg_seq);
    drop(flat.nodes);
    drop(flat.anno_junctions);
    drop(flat.genes);
    drop(flat.chrom_gene_ranges);

    let min_raw_cap = if cfg.decoy_mode == DecoyMode::None {
        cfg.max_csg_occ.saturating_add(1)
    } else {
        cfg.max_csg_occ
            .max(cfg.decoy_max_csg_occ)
            .saturating_add(1)
    };
    csg_postings.sort_and_cap_parallel(cfg.max_csg_occ, min_raw_cap);

    Ok(GraphPhaseOutput {
        writer,
        csg_postings,
        anno_junctions_by_dst: flat.anno_junctions_by_dst,
        node_tx_mask: flat.node_tx_mask,
        chrom_list: flat.chrom_list,
        chrom_masked_intervals: flat.chrom_masked_intervals,
        num_chroms,
        num_genes,
        tot_nodes,
        tot_jncs,
        tot_tx,
        tot_csg_seq,
        bucket_bits,
        key_lo_u16,
        hash_bits,
        bijective,
    })
}

fn build_index_from_files_impl(
    fasta_path: &Path,
    gtf_path: &Path,
    out_idx_path: &Path,
    aux_paths: Option<(&Path, &Path)>,
    cfg: &IndexBuildConfig,
) -> Result<IndexBuildStats> {
    cfg.validate()?;

    let mut refset = load_gtf_file(gtf_path, &cfg.gtf)?;
    let bam_novel_ss = if let Some(ref bam_path) = cfg.bam_path {
        supplement_refset_from_bam(&mut refset, bam_path, &cfg.bam_opts)?
    } else {
        0
    };
    let (sj_novel_ss, sj_junctions_loaded) = if !cfg.sj_paths.is_empty() {
        supplement_refset_from_sj(&mut refset, &cfg.sj_paths, &cfg.sj_opts)?
    } else {
        (0, 0)
    };

    // Group genes by chromosome name
    let mut chrom_genes: FxHashMap<String, Vec<&RefGene>> = FxHashMap::default();
    for g in &refset.genes {
        chrom_genes.entry(g.chrom.clone()).or_default().push(g);
    }

    // Pass 1 over genome FASTA: build CSGs per chromosome in parallel, flatten directly into
    // compact section buffers, and drop both `BuiltSpliceGraph`s and chrom sequence immediately.
    let compute_masked = cfg.decoy_mode == DecoyMode::SelectiveGenome;
    let mut flat = FlatGraphTables::new();
    {
        let mut fa_reader = open_fasta_reader(fasta_path)?;
        while let Some(rec) = fa_reader
            .next_record()
            .map_err(|e| LangurError::Fasta(format!("FASTA record error: {e}")))?
        {
            let chrom_name = extract_fasta_id(rec.id);
            let seq = rec.seq;
            let chrom_len = u32::try_from(seq.len()).map_err(|_| {
                LangurError::InvalidParam(format!(
                    "chromosome '{chrom_name}' length {} exceeds u32::MAX",
                    seq.len()
                ))
            })?;

            let Some(genes_on_chr) = chrom_genes.get(&chrom_name) else {
                continue;
            };

            let built_res: Result<Vec<BuiltSpliceGraph>> = genes_on_chr
                .par_iter()
                .map(|gene| build_splice_graph(gene, seq))
                .collect();
            let mut built = built_res?;
            // Sort genes deterministically on each chromosome by (genomic_start, genomic_end, gene_id)
            built.sort_by(|a, b| {
                (a.genomic_start, a.genomic_end)
                    .cmp(&(b.genomic_start, b.genomic_end))
                    .then_with(|| a.gene_id.cmp(&b.gene_id))
            });

            flat.push_chrom(chrom_name, chrom_len, built, compute_masked, cfg.minimizer_k)?;
        }
    }

    let phase = write_graph_sections_and_extract_csg(out_idx_path, aux_paths, flat, cfg)?;

    // Build selective decoys (Pass 2 over FASTA or external FASTA)
    let mut decoys: Vec<DecoyRecord> = Vec::new();
    let mut decoy_seq_2bit: Vec<u8> = Vec::new();
    let mut decoy_postings = if cfg.decoy_mode == DecoyMode::None {
        PostingVec::empty(phase.bijective)
    } else {
        PostingVec::empty_partitioned(phase.bijective, phase.bucket_bits, phase.key_lo_u16)
    };

    if cfg.decoy_mode != DecoyMode::None {
        let mut decoy_compactor =
            DecoyPostingCompactor::new(cfg.max_decoy_occ, DECOY_COMPACT_BASE_WATERMARK);
        let csg_filter = SelectiveCsgFilter::build_from_sorted(
            &phase.csg_postings,
            phase.bucket_bits,
            phase.key_lo_u16,
            cfg.decoy_max_csg_occ,
        );
        let decoy_cfg = DecoyExtractConfig {
            decoy_window_pad: cfg.decoy_window_pad,
            min_decoy_len: cfg.minimizer_k,
            min_cluster_hits: cfg.decoy_min_cluster_hits,
            cluster_span_bp: cfg.decoy_cluster_span_bp,
        };

        match &cfg.decoy_mode {
            DecoyMode::SelectiveGenome => {
                let chrom_to_idx: FxHashMap<&str, usize> = phase
                    .chrom_list
                    .iter()
                    .enumerate()
                    .map(|(i, (name, _))| (name.as_str(), i))
                    .collect();

                let mut fa_reader2 = open_fasta_reader(fasta_path)?;

                while let Some(rec) = fa_reader2
                    .next_record()
                    .map_err(|e| LangurError::Fasta(format!("FASTA record error: {e}")))?
                {
                    let chrom_name = extract_fasta_id(rec.id);
                    let seq = rec.seq;

                    if let Some(&cidx) = chrom_to_idx.get(chrom_name.as_str()) {
                        extract_chrom_decoys_with_masked(
                            seq,
                            &phase.chrom_masked_intervals[cidx],
                            &csg_filter,
                            cfg.minimizer_k,
                            cfg.minimizer_w,
                            phase.hash_bits,
                            &decoy_cfg,
                            &mut decoys,
                            &mut decoy_seq_2bit,
                            &mut decoy_postings,
                            Some(&mut decoy_compactor),
                        );
                    } else {
                        // Unannotated chromosome/contig (e.g. decoy/alt/unplaced contig) -> scan fully!
                        if u32::try_from(seq.len()).is_err() {
                            return Err(LangurError::Fasta(format!(
                                "unannotated contig '{chrom_name}' length {} exceeds 32-bit coordinate limit ({})",
                                seq.len(),
                                u32::MAX
                            )));
                        }
                        extract_chrom_decoys_with_masked(
                            seq,
                            &[],
                            &csg_filter,
                            cfg.minimizer_k,
                            cfg.minimizer_w,
                            phase.hash_bits,
                            &decoy_cfg,
                            &mut decoys,
                            &mut decoy_seq_2bit,
                            &mut decoy_postings,
                            Some(&mut decoy_compactor),
                        );
                    }
                }
            }
            DecoyMode::ExternalFasta(decoy_fa) => {
                let mut d_reader = open_fasta_reader(decoy_fa)?;
                while let Some(rec) = d_reader
                    .next_record()
                    .map_err(|e| LangurError::Fasta(format!("decoy FASTA record error: {e}")))?
                {
                    extract_external_decoy_seq_with_compactor(
                        rec.seq,
                        &csg_filter,
                        cfg.minimizer_k,
                        cfg.minimizer_w,
                        phase.hash_bits,
                        &mut decoys,
                        &mut decoy_seq_2bit,
                        &mut decoy_postings,
                        Some(&mut decoy_compactor),
                    );
                }
            }
            DecoyMode::None => {}
        }
    }

    // Drop GTF `RefSet` and Pass 2 masked intervals before finalizing large output tables.
    drop(chrom_genes);
    drop(refset);
    let GraphPhaseOutput {
        writer,
        csg_postings,
        anno_junctions_by_dst,
        node_tx_mask,
        chrom_list,
        chrom_masked_intervals,
        num_chroms,
        num_genes,
        tot_nodes,
        tot_jncs,
        tot_tx,
        tot_csg_seq,
        bucket_bits,
        key_lo_u16,
        ..
    } = phase;
    drop(chrom_masked_intervals);
    drop(chrom_list);

    finalize_streaming_index(
        writer,
        num_chroms,
        num_genes,
        tot_nodes,
        tot_jncs,
        tot_tx,
        tot_csg_seq,
        anno_junctions_by_dst,
        node_tx_mask,
        csg_postings,
        decoys,
        decoy_seq_2bit,
        decoy_postings,
        bucket_bits,
        key_lo_u16,
        bam_novel_ss,
        sj_novel_ss,
        sj_junctions_loaded,
        cfg,
    )
}

/// Build a `.lidx` index directly from in-memory chromosomes `(chrom_name, seq)` and a `RefSet`.
/// Ideal for unit/integration tests and programmatic API callers.
pub fn build_index_from_memory(
    chroms: &[(&str, &[u8])],
    refset: &RefSet,
    out_idx_path: &Path,
    cfg: &IndexBuildConfig,
) -> Result<IndexBuildStats> {
    cfg.validate()?;

    let mut chrom_genes: FxHashMap<&str, Vec<&RefGene>> = FxHashMap::default();
    for g in &refset.genes {
        chrom_genes.entry(g.chrom.as_str()).or_default().push(g);
    }

    let compute_masked = cfg.decoy_mode == DecoyMode::SelectiveGenome;
    let mut flat = FlatGraphTables::new();

    for &(cname, cseq) in chroms {
        let Some(genes_on_chr) = chrom_genes.get(cname) else {
            continue;
        };
        let mut built: Vec<BuiltSpliceGraph> = genes_on_chr
            .iter()
            .map(|g| build_splice_graph(g, cseq))
            .collect::<Result<Vec<_>>>()?;
        built.sort_by(|a, b| {
            (a.genomic_start, a.genomic_end)
                .cmp(&(b.genomic_start, b.genomic_end))
                .then_with(|| a.gene_id.cmp(&b.gene_id))
        });

        let chrom_len_u32 = u32::try_from(cseq.len()).map_err(|_| {
            LangurError::Fasta(format!(
                "chromosome '{cname}' length {} exceeds 32-bit coordinate limit ({})",
                cseq.len(),
                u32::MAX
            ))
        })?;
        flat.push_chrom(
            cname.to_owned(),
            chrom_len_u32,
            built,
            compute_masked,
            cfg.minimizer_k,
        )?;
    }

    let phase = write_graph_sections_and_extract_csg(out_idx_path, None, flat, cfg)?;

    let mut decoys: Vec<DecoyRecord> = Vec::new();
    let mut decoy_seq_2bit: Vec<u8> = Vec::new();
    let mut decoy_postings = if cfg.decoy_mode == DecoyMode::None {
        PostingVec::empty(phase.bijective)
    } else {
        PostingVec::empty_partitioned(phase.bijective, phase.bucket_bits, phase.key_lo_u16)
    };
    let mut decoy_compactor =
        DecoyPostingCompactor::new(cfg.max_decoy_occ, DECOY_COMPACT_BASE_WATERMARK);

    match &cfg.decoy_mode {
        DecoyMode::SelectiveGenome => {
            let csg_filter = SelectiveCsgFilter::build_from_sorted(
                &phase.csg_postings,
                phase.bucket_bits,
                phase.key_lo_u16,
                cfg.decoy_max_csg_occ,
            );
            let decoy_cfg = DecoyExtractConfig {
                decoy_window_pad: cfg.decoy_window_pad,
                min_decoy_len: cfg.minimizer_k,
                min_cluster_hits: cfg.decoy_min_cluster_hits,
                cluster_span_bp: cfg.decoy_cluster_span_bp,
            };
            let chrom_to_idx: FxHashMap<&str, usize> = phase
                .chrom_list
                .iter()
                .enumerate()
                .map(|(i, (name, _))| (name.as_str(), i))
                .collect();

            for &(cname, cseq) in chroms {
                if u32::try_from(cseq.len()).is_err() {
                    return Err(LangurError::Fasta(format!(
                        "contig '{cname}' length {} exceeds 32-bit coordinate limit ({})",
                        cseq.len(),
                        u32::MAX
                    )));
                }
                if let Some(&cidx) = chrom_to_idx.get(cname) {
                    extract_chrom_decoys_with_masked(
                        cseq,
                        &phase.chrom_masked_intervals[cidx],
                        &csg_filter,
                        cfg.minimizer_k,
                        cfg.minimizer_w,
                        phase.hash_bits,
                        &decoy_cfg,
                        &mut decoys,
                        &mut decoy_seq_2bit,
                        &mut decoy_postings,
                        Some(&mut decoy_compactor),
                    );
                } else {
                    extract_chrom_decoys_with_masked(
                        cseq,
                        &[],
                        &csg_filter,
                        cfg.minimizer_k,
                        cfg.minimizer_w,
                        phase.hash_bits,
                        &decoy_cfg,
                        &mut decoys,
                        &mut decoy_seq_2bit,
                        &mut decoy_postings,
                        Some(&mut decoy_compactor),
                    );
                }
            }
        }
        DecoyMode::ExternalFasta(decoy_fa) => {
            let csg_filter = SelectiveCsgFilter::build_from_sorted(
                &phase.csg_postings,
                phase.bucket_bits,
                phase.key_lo_u16,
                cfg.decoy_max_csg_occ,
            );
            let mut d_reader = open_fasta_reader(decoy_fa)?;
            while let Some(rec) = d_reader
                .next_record()
                .map_err(|e| LangurError::Fasta(format!("decoy FASTA record error: {e}")))?
            {
                extract_external_decoy_seq_with_compactor(
                    rec.seq,
                    &csg_filter,
                    cfg.minimizer_k,
                    cfg.minimizer_w,
                    phase.hash_bits,
                    &mut decoys,
                    &mut decoy_seq_2bit,
                    &mut decoy_postings,
                    Some(&mut decoy_compactor),
                );
            }
        }
        DecoyMode::None => {}
    }

    let GraphPhaseOutput {
        writer,
        csg_postings,
        anno_junctions_by_dst,
        node_tx_mask,
        chrom_list,
        chrom_masked_intervals,
        num_chroms,
        num_genes,
        tot_nodes,
        tot_jncs,
        tot_tx,
        tot_csg_seq,
        bucket_bits,
        key_lo_u16,
        ..
    } = phase;
    drop(chrom_masked_intervals);
    drop(chrom_list);

    finalize_streaming_index(
        writer,
        num_chroms,
        num_genes,
        tot_nodes,
        tot_jncs,
        tot_tx,
        tot_csg_seq,
        anno_junctions_by_dst,
        node_tx_mask,
        csg_postings,
        decoys,
        decoy_seq_2bit,
        decoy_postings,
        bucket_bits,
        key_lo_u16,
        0,
        0,
        0,
        cfg,
    )
}

#[allow(clippy::too_many_arguments)]
fn finalize_streaming_index(
    mut writer: StreamingIndexWriter,
    num_chroms: usize,
    num_genes: usize,
    tot_nodes: usize,
    tot_jncs: usize,
    tot_tx: usize,
    tot_csg_seq: usize,
    anno_junctions_by_dst: Vec<AnnoJunctionRecord>,
    node_tx_mask: Vec<u64>,
    csg_postings: PostingVec,
    decoys: Vec<DecoyRecord>,
    decoy_seq_2bit: Vec<u8>,
    mut decoy_postings: PostingVec,
    bucket_bits: u16,
    key_lo_u16: bool,
    bam_novel_ss: usize,
    sj_novel_ss: usize,
    sj_junctions_loaded: usize,
    cfg: &IndexBuildConfig,
) -> Result<IndexBuildStats> {
    if decoys.len() > (PackedSeedHit::MAX_DECOY_ID as usize) + 1 {
        return Err(LangurError::InvalidParam(format!(
            "decoy count {} exceeds 24-bit PackedSeedHit limit",
            decoys.len()
        )));
    }

    let num_decoys = decoys.len();
    let decoy_seq_bases: u64 = decoys.iter().map(|d| d.seq_len as u64).sum();

    // Sort decoy postings and run the parallel read-only count pass to precompute exact
    // section sizes, bucket offset tables, and per-partition absolute posting bases.
    decoy_postings.sort_parallel();
    let (min_plan, bucket_offsets, decoy_bucket_offsets) = plan_minimizer_table(
        &csg_postings,
        &decoy_postings,
        cfg.minimizer_k,
        bucket_bits,
        key_lo_u16,
        cfg.max_csg_occ,
        cfg.max_decoy_occ,
    );

    // Section 11: MinBucketOffsets
    writer.write_section_slice(
        SectionTag::MinBucketOffsets,
        bytemuck::cast_slice(&bucket_offsets),
        bucket_offsets.len() as u64,
    )?;
    drop(bucket_offsets);

    // Sections 12 & 13: reserve exact byte spans for batched streaming of MinBuckets & MinPostings.
    let min_buckets_elems = (min_plan.total_keys * min_plan.words_per_entry) as u64;
    let h_min_buckets = writer.reserve_section(
        SectionTag::MinBuckets,
        min_buckets_elems * 2,
        min_buckets_elems,
    )?;
    let min_postings_elems = min_plan.total_postings as u64;
    let h_min_postings = writer.reserve_section(
        SectionTag::MinPostings,
        min_postings_elems * (std::mem::size_of::<PackedSeedHit>() as u64),
        min_postings_elems,
    )?;

    // Section 14 & 15: Decoys & DecoySeq2Bit (drop immediately once written).
    writer.write_section_slice(
        SectionTag::Decoys,
        bytemuck::cast_slice(&decoys),
        decoys.len() as u64,
    )?;
    drop(decoys);
    writer.write_section_slice(
        SectionTag::DecoySeq2Bit,
        &decoy_seq_2bit,
        decoy_seq_2bit.len() as u64,
    )?;
    drop(decoy_seq_2bit);

    // Sections 16 & 17: AnnoJunctionsByDst & NodeTxMask (drop immediately once written).
    writer.write_section_slice(
        SectionTag::AnnoJunctionsByDst,
        bytemuck::cast_slice(&anno_junctions_by_dst),
        anno_junctions_by_dst.len() as u64,
    )?;
    drop(anno_junctions_by_dst);
    writer.write_section_slice(
        SectionTag::NodeTxMask,
        bytemuck::cast_slice(&node_tx_mask),
        node_tx_mask.len() as u64,
    )?;
    drop(node_tx_mask);

    // Section 18: DecoyMinBucketOffsets (drop immediately once written).
    writer.write_section_slice(
        SectionTag::DecoyMinBucketOffsets,
        bytemuck::cast_slice(&decoy_bucket_offsets),
        decoy_bucket_offsets.len() as u64,
    )?;
    drop(decoy_bucket_offsets);

    // Sections 19 & 20: reserve exact byte spans for batched streaming of DecoyMinBuckets & DecoyMinPostings.
    let decoy_min_buckets_elems = (min_plan.total_decoy_keys * min_plan.words_per_entry) as u64;
    let h_decoy_min_buckets = writer.reserve_section(
        SectionTag::DecoyMinBuckets,
        decoy_min_buckets_elems * 2,
        decoy_min_buckets_elems,
    )?;
    let decoy_min_postings_elems = min_plan.total_decoy_postings as u64;
    let h_decoy_min_postings = writer.reserve_section(
        SectionTag::DecoyMinPostings,
        decoy_min_postings_elems * (std::mem::size_of::<PackedSeedHit>() as u64),
        decoy_min_postings_elems,
    )?;

    // Stream all 4 minimizer data sections in bounded-memory parallel batches,
    // taking `csg_postings` and `decoy_postings` by value so both are freed upon return.
    let has_decoy_keys = min_plan.total_decoy_keys > 0;
    stream_minimizer_table_batches(
        csg_postings,
        decoy_postings,
        &min_plan,
        cfg.max_csg_occ,
        cfg.max_decoy_occ,
        |batch| {
            for p in batch {
                writer.write_reserved_chunk(h_min_buckets, bytemuck::cast_slice(&p.min_buckets))?;
            }
            for p in batch {
                writer.write_reserved_chunk(h_min_postings, bytemuck::cast_slice(&p.postings))?;
            }
            if has_decoy_keys {
                for p in batch {
                    writer.write_reserved_chunk(
                        h_decoy_min_buckets,
                        bytemuck::cast_slice(&p.decoy_min_buckets),
                    )?;
                }
                for p in batch {
                    writer.write_reserved_chunk(
                        h_decoy_min_postings,
                        bytemuck::cast_slice(&p.decoy_postings),
                    )?;
                }
            }
            Ok(())
        },
    )?;

    writer.finish_reserved_section(h_min_buckets)?;
    writer.finish_reserved_section(h_min_postings)?;
    writer.finish_reserved_section(h_decoy_min_buckets)?;
    writer.finish_reserved_section(h_decoy_min_postings)?;

    let mut header_flags = 0u32;
    if num_decoys > 0 {
        header_flags |= FLAG_HAS_DECOYS;
    }
    if cfg.include_jnc_seeds {
        header_flags |= FLAG_HAS_JNC_SEEDS;
    }
    if bam_novel_ss > 0 || sj_novel_ss > 0 {
        header_flags |= FLAG_HAS_BAM_NOVEL;
    }
    if min_plan.hash_may_collide {
        header_flags |= FLAG_HASH_MAY_COLLIDE;
    }
    if min_plan.key_lo_u16 {
        header_flags |= FLAG_KEY_LO_U16;
    }

    let num_min_keys = min_plan.total_keys as u64;
    let num_min_postings = (min_plan.total_postings + min_plan.total_decoy_postings) as u64;
    let num_hash_collisions = min_plan.num_hash_collisions;

    let header = IndexHeader {
        magic: LIDX_MAGIC,
        format_version: LIDX_VERSION,
        flags: header_flags,
        minimizer_k: cfg.minimizer_k as u16,
        minimizer_w: cfg.minimizer_w as u16,
        min_bucket_bits: min_plan.bucket_bits,
        gc_bins: GC_BINS as u16,
        gc_window_len: GC_WINDOW_LEN as u16,
        max_csg_occ: cfg.max_csg_occ as u16,
        max_decoy_occ: cfg.max_decoy_occ as u16,
        section_count: SectionTag::COUNT as u16,
        num_chroms: num_chroms as u32,
        num_genes: num_genes as u32,
        num_nodes: tot_nodes as u32,
        num_transcripts: tot_tx as u32,
        num_anno_junctions: tot_jncs as u32,
        num_decoys: num_decoys as u32,
        csg_seq_len: tot_csg_seq as u64,
        decoy_seq_bases,
        num_min_keys,
        num_min_postings,
        num_hash_collisions,
        header_crc32: 0,
        _reserved: [0u32; 7],
    };

    let file_size_bytes = writer.finish(header)?;

    Ok(IndexBuildStats {
        num_chroms,
        num_genes,
        num_nodes: tot_nodes,
        num_transcripts: tot_tx,
        num_anno_junctions: tot_jncs,
        num_decoys,
        csg_seq_len: tot_csg_seq as u64,
        decoy_seq_bases,
        num_min_keys,
        num_min_postings,
        num_hash_collisions,
        bam_novel_ss,
        sj_novel_ss,
        sj_junctions_loaded,
        file_size_bytes,
    })
}

fn extract_fasta_id(raw: &[u8]) -> String {
    let s = std::str::from_utf8(raw).unwrap_or("");
    s.split_whitespace().next().unwrap_or(s).to_owned()
}

struct AuxTableView<'a> {
    chrom_str_pool: &'a [u8],
    gene_str_pool: &'a [u8],
    gene_str_base: u32,
    chroms: &'a [ChromRecord],
    genes: &'a [GeneRecord],
    nodes: &'a [NodeRecord],
    transcripts: &'a [TranscriptRecord],
    tx_nodes: &'a [u16],
    node_tx_mask: &'a [u64],
}

impl<'a> AuxTableView<'a> {
    fn from_mmap(idx: &'a MmapIndex) -> Self {
        Self {
            chrom_str_pool: idx.string_pool(),
            gene_str_pool: idx.string_pool(),
            gene_str_base: 0,
            chroms: idx.chroms(),
            genes: idx.genes(),
            nodes: idx.nodes(),
            transcripts: idx.transcripts(),
            tx_nodes: idx.tx_nodes(),
            node_tx_mask: idx.node_tx_mask(),
        }
    }

    fn get_chrom_str(&self, s: StrRef) -> &'a str {
        let start = s.offset as usize;
        let end = start + (s.len as usize);
        std::str::from_utf8(&self.chrom_str_pool[start..end]).unwrap_or("")
    }

    fn get_gene_str(&self, s: StrRef) -> &'a str {
        let start = s.offset.wrapping_sub(self.gene_str_base) as usize;
        let end = start + (s.len as usize);
        std::str::from_utf8(&self.gene_str_pool[start..end]).unwrap_or("")
    }

    fn gene_nodes(&self, gene: &GeneRecord) -> &'a [NodeRecord] {
        let s = gene.node_offset as usize;
        &self.nodes[s..s + (gene.num_nodes as usize)]
    }

    fn gene_node_tx_masks(&self, gene: &GeneRecord) -> &'a [u64] {
        let s = gene.node_offset as usize;
        &self.node_tx_mask[s..s + (gene.num_nodes as usize)]
    }

    fn gene_transcripts(&self, gene: &GeneRecord) -> &'a [TranscriptRecord] {
        let s = gene.tx_offset as usize;
        &self.transcripts[s..s + (gene.num_tx as usize)]
    }

    fn transcript_nodes(&self, tx_idx: usize) -> &'a [u16] {
        let tx = &self.transcripts[tx_idx];
        let s = tx.tx_node_offset as usize;
        &self.tx_nodes[s..s + (tx.num_nodes as usize)]
    }
}

const DEC_DIGITS_LUT: &[u8; 200] = b"\
0001020304050607080910111213141516171819\
2021222324252627282930313233343536373839\
4041424344454647484950515253545556575859\
6061626364656667686970717273747576777879\
8081828384858687888990919293949596979899";

fn push_u32(buf: &mut Vec<u8>, mut n: u32) {
    if n < 10 {
        buf.push(b'0' + (n as u8));
        return;
    }
    if n < 100 {
        let rem = (n as usize) * 2;
        buf.extend_from_slice(&DEC_DIGITS_LUT[rem..rem + 2]);
        return;
    }
    let mut tmp = [0u8; 10];
    let mut idx = 10usize;
    while n >= 100 {
        let rem = ((n % 100) as usize) * 2;
        n /= 100;
        idx -= 2;
        tmp[idx] = DEC_DIGITS_LUT[rem];
        tmp[idx + 1] = DEC_DIGITS_LUT[rem + 1];
    }
    if n < 10 {
        idx -= 1;
        tmp[idx] = b'0' + (n as u8);
    } else {
        let rem = (n as usize) * 2;
        idx -= 2;
        tmp[idx] = DEC_DIGITS_LUT[rem];
        tmp[idx + 1] = DEC_DIGITS_LUT[rem + 1];
    }
    buf.extend_from_slice(&tmp[idx..]);
}

fn append_exon_line(
    buf: &mut Vec<u8>,
    gene_prefix: &[u8],
    strand_suffix: &[u8],
    coords: (u32, u32),
    node_range: (usize, usize),
    is_anno: bool,
) {
    buf.extend_from_slice(gene_prefix);
    push_u32(buf, coords.0);
    buf.push(b'-');
    push_u32(buf, coords.1);
    buf.extend_from_slice(strand_suffix);
    push_u32(buf, (node_range.0 as u32) + 1); // 1-based node numbering for Whippet2 parity
    for k in (node_range.0 + 1)..=node_range.1 {
        buf.push(b',');
        push_u32(buf, (k as u32) + 1);
    }
    buf.extend_from_slice(if is_anno { b"\tY\n" } else { b"\tN\n" });
}

/// Write Whippet2-compatible `<prefix>.exons.tsv.gz` directly from an open `MmapIndex`.
pub fn write_exons_tsv_gz(path: &Path, idx: &MmapIndex) -> Result<()> {
    write_exons_tsv_gz_from_tables(path, &AuxTableView::from_mmap(idx))
}

fn write_exons_tsv_gz_from_tables(path: &Path, aux: &AuxTableView<'_>) -> Result<()> {
    let file = File::create(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let out_buf_cap = aux.genes.len().saturating_mul(512).clamp(8 * 1024, 512 * 1024);
    let stage_cap = aux
        .genes
        .len()
        .saturating_mul(256)
        .min(AUX_BUF_FLUSH_BYTES + 4096);
    let mut w = GzEncoder::new(BufWriter::with_capacity(out_buf_cap, file), Compression::fast());
    let mut buf: Vec<u8> = Vec::with_capacity(stage_cap);
    buf.extend_from_slice(b"Gene\tPotential_Exon\tWhippet_Nodes\tIs_Annotated\n");

    let mut gene_prefix: Vec<u8> = Vec::with_capacity(64);
    let mut wide_masks: Vec<u64> = Vec::new();
    let mut acc_wide: Vec<u64> = Vec::new();

    for gene in aux.genes {
        let gname = aux.get_gene_str(gene.gene_id);
        let chrom = aux.get_chrom_str(aux.chroms[gene.chrom_id as usize].name);
        let is_pos = gene.is_pos_strand();
        let strand_suffix: &[u8] = if is_pos { b":+\t" } else { b":-\t" };
        let nodes = aux.gene_nodes(gene);
        let txs = aux.gene_transcripts(gene);

        gene_prefix.clear();
        gene_prefix.extend_from_slice(gname.as_bytes());
        gene_prefix.push(b'\t');
        gene_prefix.extend_from_slice(chrom.as_bytes());
        gene_prefix.push(b':');

        if txs.len() <= 64 {
            let node_masks = aux.gene_node_tx_masks(gene);
            for i in 0..nodes.len() {
                if nodes[i].left_edge().is_exon_start() {
                    let mut acc_mask = node_masks[i];
                    let coord_i_start = nodes[i].genomic_coord;
                    let coord_i_end =
                        nodes[i].genomic_coord + nodes[i].len.saturating_sub(1);
                    for j in i..nodes.len() {
                        acc_mask &= node_masks[j];
                        if nodes[j].right_edge().is_exon_stop() {
                            let coords = if is_pos {
                                (
                                    coord_i_start,
                                    nodes[j].genomic_coord + nodes[j].len.saturating_sub(1),
                                )
                            } else {
                                (nodes[j].genomic_coord, coord_i_end)
                            };
                            append_exon_line(
                                &mut buf,
                                &gene_prefix,
                                strand_suffix,
                                coords,
                                (i, j),
                                acc_mask != 0,
                            );
                            if buf.len() >= AUX_BUF_FLUSH_BYTES {
                                w.write_all(&buf)?;
                                buf.clear();
                            }
                        }
                        if nodes[j].right_edge().is_hard_edge() {
                            break;
                        }
                    }
                }
            }
        } else {
            let words = txs.len().div_ceil(64);
            wide_masks.clear();
            wide_masks.resize(nodes.len() * words, 0u64);
            let tx_off = gene.tx_offset as usize;
            for t in 0..txs.len() {
                let word = t >> 6;
                let bit = 1u64 << (t & 63);
                for &nid in aux.transcript_nodes(tx_off + t) {
                    wide_masks[(nid as usize) * words + word] |= bit;
                }
            }

            for i in 0..nodes.len() {
                if nodes[i].left_edge().is_exon_start() {
                    let row_i = &wide_masks[i * words..(i + 1) * words];
                    acc_wide.clear();
                    acc_wide.extend_from_slice(row_i);
                    let mut any_nz = acc_wide.iter().any(|&v| v != 0);
                    let coord_i_start = nodes[i].genomic_coord;
                    let coord_i_end =
                        nodes[i].genomic_coord + nodes[i].len.saturating_sub(1);
                    for j in i..nodes.len() {
                        if j > i && any_nz {
                            let row_j = &wide_masks[j * words..(j + 1) * words];
                            let mut nz = 0u64;
                            for (a, &r) in acc_wide.iter_mut().zip(row_j.iter()) {
                                *a &= r;
                                nz |= *a;
                            }
                            any_nz = nz != 0;
                        }
                        if nodes[j].right_edge().is_exon_stop() {
                            let coords = if is_pos {
                                (
                                    coord_i_start,
                                    nodes[j].genomic_coord + nodes[j].len.saturating_sub(1),
                                )
                            } else {
                                (nodes[j].genomic_coord, coord_i_end)
                            };
                            append_exon_line(
                                &mut buf,
                                &gene_prefix,
                                strand_suffix,
                                coords,
                                (i, j),
                                any_nz,
                            );
                            if buf.len() >= AUX_BUF_FLUSH_BYTES {
                                w.write_all(&buf)?;
                                buf.clear();
                            }
                        }
                        if nodes[j].right_edge().is_hard_edge() {
                            break;
                        }
                    }
                }
            }
        }
    }
    if !buf.is_empty() {
        w.write_all(&buf)?;
    }
    let mut bw = w.finish()?;
    bw.flush()?;
    Ok(())
}

/// Write Whippet2-compatible `<prefix>.paths.tsv.gz` directly from an open `MmapIndex`.
pub fn write_paths_tsv_gz(path: &Path, idx: &MmapIndex) -> Result<()> {
    write_paths_tsv_gz_from_tables(path, &AuxTableView::from_mmap(idx))
}

fn write_paths_tsv_gz_from_tables(path: &Path, aux: &AuxTableView<'_>) -> Result<()> {
    let file = File::create(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let out_buf_cap = aux.genes.len().saturating_mul(512).clamp(8 * 1024, 512 * 1024);
    let stage_cap = aux
        .genes
        .len()
        .saturating_mul(256)
        .min(AUX_BUF_FLUSH_BYTES + 4096);
    let mut w = GzEncoder::new(BufWriter::with_capacity(out_buf_cap, file), Compression::fast());
    let mut buf: Vec<u8> = Vec::with_capacity(stage_cap);
    buf.extend_from_slice(b"Gene\tIsoform\tPath\tEdges\n");

    for gene in aux.genes {
        let gname = aux.get_gene_str(gene.gene_id).as_bytes();
        let txs = aux.gene_transcripts(gene);
        let tx_off = gene.tx_offset as usize;
        for (rel, tx) in txs.iter().enumerate() {
            let tx_name = aux.get_gene_str(tx.tx_id).as_bytes();
            let tnodes = aux.transcript_nodes(tx_off + rel);
            buf.extend_from_slice(gname);
            buf.push(b'\t');
            buf.extend_from_slice(tx_name);
            buf.push(b'\t');
            if let Some((&first, rest)) = tnodes.split_first() {
                push_u32(&mut buf, (first as u32) + 1);
                for &n in rest {
                    buf.push(b'-');
                    push_u32(&mut buf, (n as u32) + 1);
                }
            }
            buf.push(b'\t');
            if tnodes.len() >= 2 {
                push_u32(&mut buf, (tnodes[0] as u32) + 1);
                buf.push(b'-');
                push_u32(&mut buf, (tnodes[1] as u32) + 1);
                for win in tnodes[1..].windows(2) {
                    buf.push(b',');
                    push_u32(&mut buf, (win[0] as u32) + 1);
                    buf.push(b'-');
                    push_u32(&mut buf, (win[1] as u32) + 1);
                }
            }
            buf.push(b'\n');
            if buf.len() >= AUX_BUF_FLUSH_BYTES {
                w.write_all(&buf)?;
                buf.clear();
            }
        }
    }
    if !buf.is_empty() {
        w.write_all(&buf)?;
    }
    let mut bw = w.finish()?;
    bw.flush()?;
    Ok(())
}
