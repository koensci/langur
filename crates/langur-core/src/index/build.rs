//! End-to-end `langur index` builder pipeline:
//! GTF2.2 (+ optional BAM supplementation) + Genome FASTA -> `.lidx` + `.exons.tsv.gz` + `.paths.tsv.gz`.

use crate::annotation::bam::{supplement_refset_from_bam, BamSupplementOptions};
use crate::annotation::sj::{supplement_refset_from_sj, SjSupplementOptions};
use crate::annotation::{load_gtf_file, GtfOptions, RefGene, RefSet};
use crate::error::{Result, LangurError};
use crate::graph::{build_splice_graph, BuiltSpliceGraph, GC_BINS, GC_WINDOW_LEN};
use crate::index::decoy::{
    extract_chrom_decoys, extract_external_decoy_seq, DecoyExtractConfig,
};
use crate::index::format::{
    write_index_file, AnnoJunctionRecord, ChromRecord, DecoyRecord, GeneRecord, IndexBuffers,
    IndexHeader, MmapIndex, NodeRecord, PackedSeedHit, SectionTag, StrRef, StringPoolBuilder,
    TranscriptRecord, FLAG_HAS_BAM_NOVEL, FLAG_HAS_DECOYS, FLAG_HAS_JNC_SEEDS,
    FLAG_HASH_MAY_COLLIDE, FLAG_KEY_LO_U16, LIDX_MAGIC, LIDX_VERSION,
};
use crate::index::minimizer::{
    build_minimizer_table_from_sorted_csg, choose_bucket_bits, extract_csg_postings, PostingVec,
    SelectiveCsgFilter,
};
use crate::seq::is_bijective_hash;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use needletail::{parse_fastx_reader, FastxReader};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

/// Open a plain or gzip/bgzip/multi-member-gzip FASTA file using explicit `MultiGzDecoder`
/// so concatenated multi-member `.fa.gz` and `bgzip` streams never silently truncate after member 1.
fn open_fasta_reader(path: &Path) -> Result<Box<dyn FastxReader>> {
    let mut f = File::open(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    drop(f);

    let f = File::open(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let stream: Box<dyn Read + Send> = if n == 2 && magic == [0x1F, 0x8B] {
        Box::new(MultiGzDecoder::new(BufReader::with_capacity(256 * 1024, f)))
    } else {
        Box::new(BufReader::with_capacity(256 * 1024, f))
    };
    parse_fastx_reader(stream)
        .map_err(|e| LangurError::Fasta(format!("failed to open FASTA {}: {e}", path.display())))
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

    // Pass 1 over genome FASTA: build CSGs per chromosome in parallel, drop chrom seq immediately.
    let mut chrom_list: Vec<(String, u32)> = Vec::new();
    let mut all_graphs: Vec<BuiltSpliceGraph> = Vec::new();
    let mut chrom_gene_ranges: Vec<(u32, u32)> = Vec::new();

    let mut fa_reader = open_fasta_reader(fasta_path)?;

    while let Some(rec_res) = fa_reader.next() {
        let rec = rec_res.map_err(|e| LangurError::Fasta(format!("FASTA record error: {e}")))?;
        let chrom_name = extract_fasta_id(rec.id());
        let seq = rec.seq();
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
            .map(|gene| build_splice_graph(gene, seq.as_ref()))
            .collect();
        let mut built = built_res?;
        // Sort genes deterministically on each chromosome by (genomic_start, genomic_end, gene_id)
        built.sort_by(|a, b| {
            (a.genomic_start, a.genomic_end)
                .cmp(&(b.genomic_start, b.genomic_end))
                .then_with(|| a.gene_id.cmp(&b.gene_id))
        });

        let first_gene = all_graphs.len() as u32;
        let num_genes = built.len() as u32;
        chrom_list.push((chrom_name, chrom_len));
        chrom_gene_ranges.push((first_gene, num_genes));
        all_graphs.extend(built);
    }

    if all_graphs.is_empty() {
        return Err(LangurError::NoMatchingGenes);
    }

    // Estimate unique minimizers to choose optimal `(bucket_bits, key_lo_u16)` BEFORE extracting hashes
    let total_csg_bases: usize = all_graphs.iter().map(|g| g.seq.len()).sum();
    let est_unique = (total_csg_bases * 2) / (cfg.minimizer_w + 1);
    let (bucket_bits, key_lo_u16) = choose_bucket_bits(cfg.minimizer_k, est_unique, cfg.bucket_bits);
    let key_lo_bits: u32 = if key_lo_u16 { 16 } else { 32 };
    let hash_bits = (bucket_bits as u32) + key_lo_bits;
    let bijective = is_bijective_hash(cfg.minimizer_k, hash_bits);

    // Extract and sort CSG (+ annotated junction bridge) minimizer postings once.
    // Reusing sorted `csg_postings` eliminates the ~1.3 GB `FxHashMap` + `FxHashSet` decoy filter!
    let mut csg_postings = extract_csg_postings(
        &all_graphs,
        cfg.minimizer_k,
        cfg.minimizer_w,
        hash_bits,
        cfg.include_jnc_seeds,
    );
    csg_postings.sort_parallel();

    // Build selective decoys (Pass 2 over FASTA or external FASTA)
    let mut decoys: Vec<DecoyRecord> = Vec::new();
    let mut decoy_seq_2bit: Vec<u8> = Vec::new();
    let mut decoy_postings = PostingVec::empty(bijective);

    if cfg.decoy_mode != DecoyMode::None {
        let csg_filter = SelectiveCsgFilter::build_from_sorted(
            &csg_postings,
            bucket_bits,
            key_lo_u16,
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
                let chrom_to_idx: FxHashMap<&str, usize> = chrom_list
                    .iter()
                    .enumerate()
                    .map(|(i, (name, _))| (name.as_str(), i))
                    .collect();

                let mut fa_reader2 = open_fasta_reader(fasta_path)?;

                while let Some(rec_res) = fa_reader2.next() {
                    let rec = rec_res
                        .map_err(|e| LangurError::Fasta(format!("FASTA record error: {e}")))?;
                    let chrom_name = extract_fasta_id(rec.id());
                    let seq = rec.seq();

                    if let Some(&cidx) = chrom_to_idx.get(chrom_name.as_str()) {
                        let (fg, ng) = chrom_gene_ranges[cidx];
                        let graphs_ref: Vec<&BuiltSpliceGraph> = all_graphs
                            [fg as usize..(fg + ng) as usize]
                            .iter()
                            .collect();
                        extract_chrom_decoys(
                            seq.as_ref(),
                            &graphs_ref,
                            &csg_filter,
                            cfg.minimizer_k,
                            cfg.minimizer_w,
                            hash_bits,
                            &decoy_cfg,
                            &mut decoys,
                            &mut decoy_seq_2bit,
                            &mut decoy_postings,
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
                        extract_chrom_decoys(
                            seq.as_ref(),
                            &[],
                            &csg_filter,
                            cfg.minimizer_k,
                            cfg.minimizer_w,
                            hash_bits,
                            &decoy_cfg,
                            &mut decoys,
                            &mut decoy_seq_2bit,
                            &mut decoy_postings,
                        );
                    }
                }
            }
            DecoyMode::ExternalFasta(decoy_fa) => {
                let mut d_reader = open_fasta_reader(decoy_fa)?;
                while let Some(rec_res) = d_reader.next() {
                    let rec = rec_res.map_err(|e| {
                        LangurError::Fasta(format!("decoy FASTA record error: {e}"))
                    })?;
                    extract_external_decoy_seq(
                        rec.seq().as_ref(),
                        &csg_filter,
                        cfg.minimizer_k,
                        cfg.minimizer_w,
                        hash_bits,
                        &mut decoys,
                        &mut decoy_seq_2bit,
                        &mut decoy_postings,
                    );
                }
            }
            DecoyMode::None => {}
        }
    }

    // Drop GTF `RefSet` before finalizing large output tables to minimize peak RSS.
    drop(chrom_genes);
    drop(refset);

    finalize_and_write_index(
        out_idx_path,
        aux_paths,
        &chrom_list,
        &chrom_gene_ranges,
        all_graphs,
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

    let mut chrom_list: Vec<(String, u32)> = Vec::new();
    let mut chrom_gene_ranges: Vec<(u32, u32)> = Vec::new();
    let mut all_graphs: Vec<BuiltSpliceGraph> = Vec::new();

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
        let fg = all_graphs.len() as u32;
        let ng = built.len() as u32;
        chrom_list.push((cname.to_owned(), chrom_len_u32));
        chrom_gene_ranges.push((fg, ng));
        all_graphs.extend(built);
    }

    if all_graphs.is_empty() {
        return Err(LangurError::NoMatchingGenes);
    }

    let total_csg_bases: usize = all_graphs.iter().map(|g| g.seq.len()).sum();
    let est_unique = (total_csg_bases * 2) / (cfg.minimizer_w + 1);
    let (bucket_bits, key_lo_u16) = choose_bucket_bits(cfg.minimizer_k, est_unique, cfg.bucket_bits);
    let key_lo_bits: u32 = if key_lo_u16 { 16 } else { 32 };
    let hash_bits = (bucket_bits as u32) + key_lo_bits;
    let bijective = is_bijective_hash(cfg.minimizer_k, hash_bits);

    let mut csg_postings = extract_csg_postings(
        &all_graphs,
        cfg.minimizer_k,
        cfg.minimizer_w,
        hash_bits,
        cfg.include_jnc_seeds,
    );
    csg_postings.sort_parallel();

    let mut decoys: Vec<DecoyRecord> = Vec::new();
    let mut decoy_seq_2bit: Vec<u8> = Vec::new();
    let mut decoy_postings = PostingVec::empty(bijective);

    match &cfg.decoy_mode {
        DecoyMode::SelectiveGenome => {
            let csg_filter = SelectiveCsgFilter::build_from_sorted(
                &csg_postings,
                bucket_bits,
                key_lo_u16,
                cfg.decoy_max_csg_occ,
            );
            let decoy_cfg = DecoyExtractConfig {
                decoy_window_pad: cfg.decoy_window_pad,
                min_decoy_len: cfg.minimizer_k,
                min_cluster_hits: cfg.decoy_min_cluster_hits,
                cluster_span_bp: cfg.decoy_cluster_span_bp,
            };
            let chrom_to_idx: FxHashMap<&str, usize> = chrom_list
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
                    let (fg, ng) = chrom_gene_ranges[cidx];
                    let graphs_ref: Vec<&BuiltSpliceGraph> =
                        all_graphs[fg as usize..(fg + ng) as usize].iter().collect();
                    extract_chrom_decoys(
                        cseq,
                        &graphs_ref,
                        &csg_filter,
                        cfg.minimizer_k,
                        cfg.minimizer_w,
                        hash_bits,
                        &decoy_cfg,
                        &mut decoys,
                        &mut decoy_seq_2bit,
                        &mut decoy_postings,
                    );
                } else {
                    extract_chrom_decoys(
                        cseq,
                        &[],
                        &csg_filter,
                        cfg.minimizer_k,
                        cfg.minimizer_w,
                        hash_bits,
                        &decoy_cfg,
                        &mut decoys,
                        &mut decoy_seq_2bit,
                        &mut decoy_postings,
                    );
                }
            }
        }
        DecoyMode::ExternalFasta(decoy_fa) => {
            let csg_filter = SelectiveCsgFilter::build_from_sorted(
                &csg_postings,
                bucket_bits,
                key_lo_u16,
                cfg.decoy_max_csg_occ,
            );
            let mut d_reader = open_fasta_reader(decoy_fa)?;
            while let Some(rec_res) = d_reader.next() {
                let rec = rec_res
                    .map_err(|e| LangurError::Fasta(format!("decoy FASTA record error: {e}")))?;
                extract_external_decoy_seq(
                    rec.seq().as_ref(),
                    &csg_filter,
                    cfg.minimizer_k,
                    cfg.minimizer_w,
                    hash_bits,
                    &mut decoys,
                    &mut decoy_seq_2bit,
                    &mut decoy_postings,
                );
            }
        }
        DecoyMode::None => {}
    }

    finalize_and_write_index(
        out_idx_path,
        None,
        &chrom_list,
        &chrom_gene_ranges,
        all_graphs,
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
fn finalize_and_write_index(
    out_idx_path: &Path,
    aux_paths: Option<(&Path, &Path)>,
    chrom_list: &[(String, u32)],
    chrom_gene_ranges: &[(u32, u32)],
    all_graphs: Vec<BuiltSpliceGraph>,
    csg_postings: PostingVec,
    decoys: Vec<DecoyRecord>,
    decoy_seq_2bit: Vec<u8>,
    decoy_postings: PostingVec,
    bucket_bits: u16,
    key_lo_u16: bool,
    bam_novel_ss: usize,
    sj_novel_ss: usize,
    sj_junctions_loaded: usize,
    cfg: &IndexBuildConfig,
) -> Result<IndexBuildStats> {
    if all_graphs.len() > (PackedSeedHit::MAX_GENE_ID as usize) + 1 {
        return Err(LangurError::InvalidParam(format!(
            "index gene count {} exceeds 20-bit PackedSeedHit limit ({})",
            all_graphs.len(),
            (PackedSeedHit::MAX_GENE_ID as usize) + 1
        )));
    }
    let mut tot_nodes = 0usize;
    let mut tot_jncs = 0usize;
    let mut tot_tx = 0usize;
    let mut tot_tx_nodes = 0usize;
    let mut tot_tx_gc = 0usize;
    let mut tot_csg_seq = 0usize;
    for sg in &all_graphs {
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
        tot_nodes += sg.nodes.len();
        tot_jncs += sg.anno_junctions.len();
        tot_tx += sg.transcripts.len();
        tot_csg_seq += sg.seq.len();
        for tx in &sg.transcripts {
            tot_tx_nodes += tx.nodes.len();
            tot_tx_gc += tx.expected_gc.len();
        }
    }
    if decoys.len() > (PackedSeedHit::MAX_DECOY_ID as usize) + 1 {
        return Err(LangurError::InvalidParam(format!(
            "decoy count {} exceeds 24-bit PackedSeedHit limit",
            decoys.len()
        )));
    }

    let min_table = build_minimizer_table_from_sorted_csg(
        &csg_postings,
        decoy_postings,
        cfg.minimizer_k,
        bucket_bits,
        key_lo_u16,
        cfg.max_csg_occ,
        cfg.max_decoy_occ,
    );
    // Free raw CSG postings immediately before flattening splice-graph tables!
    drop(csg_postings);

    let mut str_pool = StringPoolBuilder::default();
    let mut chrom_records = Vec::with_capacity(chrom_list.len());
    for ((cname, clen), &(fg, ng)) in chrom_list.iter().zip(chrom_gene_ranges.iter()) {
        chrom_records.push(ChromRecord {
            name: str_pool.push(cname),
            length: *clen,
            first_gene: fg,
            num_genes: ng,
            _pad: 0,
        });
    }

    let mut genes = Vec::with_capacity(all_graphs.len());
    let mut gene_prefix_max_end = vec![0u32; all_graphs.len()];
    let mut nodes: Vec<NodeRecord> = Vec::with_capacity(tot_nodes);
    let mut node_tx_mask: Vec<u64> = Vec::with_capacity(tot_nodes);
    let mut anno_junctions: Vec<AnnoJunctionRecord> = Vec::with_capacity(tot_jncs);
    let mut anno_junctions_by_dst: Vec<AnnoJunctionRecord> = Vec::with_capacity(tot_jncs);
    let mut transcripts: Vec<TranscriptRecord> = Vec::with_capacity(tot_tx);
    let mut tx_nodes: Vec<u16> = Vec::with_capacity(tot_tx_nodes);
    let mut tx_node_prefix_len: Vec<u32> = Vec::with_capacity(tot_tx_nodes);
    let mut tx_expected_gc: Vec<f32> = Vec::with_capacity(tot_tx_gc);
    let mut csg_seq: Vec<u8> = Vec::with_capacity(tot_csg_seq);

    let mut graphs_iter = all_graphs.into_iter();
    for (cidx, &(fg, ng)) in chrom_gene_ranges.iter().enumerate() {
        let mut running_max_end = 0u32;
        for (off, pmax_slot) in gene_prefix_max_end[(fg as usize)..((fg + ng) as usize)]
            .iter_mut()
            .enumerate()
        {
            let gidx = (fg as usize) + off;
            let sg = graphs_iter.next().expect("graph count matches chrom ranges");
            if sg.genomic_end > running_max_end {
                running_max_end = sg.genomic_end;
            }
            *pmax_slot = running_max_end;

            let seq_offset = csg_seq.len() as u64;
            csg_seq.extend_from_slice(&sg.seq);

            let node_offset = nodes.len() as u32;
            let num_nodes_g = sg.nodes.len();
            for nd in &sg.nodes {
                let edges_packed = nd.left_edge.as_u8() | (nd.right_edge.as_u8() << 4);
                let splice_meta = (nd.acc_dinuc as u8)
                    | ((nd.don_dinuc as u8) << 2)
                    | ((nd.is_novel_acc as u8) << 4)
                    | ((nd.is_novel_don as u8) << 5)
                    | ((nd.has_ambig as u8) << 6);
                nodes.push(NodeRecord {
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

            // Precompute per-node 64-bit transcript membership bitmask for genes with <= 64 transcripts
            let mask_start = node_tx_mask.len();
            node_tx_mask.resize(mask_start + num_nodes_g, 0u64);
            if sg.transcripts.len() <= 64 {
                let masks = &mut node_tx_mask[mask_start..mask_start + num_nodes_g];
                for (rel_tx, tx) in sg.transcripts.iter().enumerate() {
                    let bit = 1u64 << rel_tx;
                    for &nid in &tx.nodes {
                        masks[nid as usize] |= bit;
                    }
                }
            }

            let anno_jnc_offset = anno_junctions.len() as u32;
            let dst_jnc_start = anno_junctions_by_dst.len();
            for j in &sg.anno_junctions {
                let rec = AnnoJunctionRecord {
                    src_node: j.src_node,
                    dst_node: j.dst_node,
                    flags: j.flags,
                    tx_support: j.tx_support,
                };
                anno_junctions.push(rec);
                anno_junctions_by_dst.push(rec);
            }
            anno_junctions_by_dst[dst_jnc_start..]
                .sort_unstable_by_key(|j| (j.dst_node, j.src_node));

            let tx_offset = transcripts.len() as u32;
            for tx in &sg.transcripts {
                let tx_node_off = tx_nodes.len() as u32;
                tx_nodes.extend_from_slice(&tx.nodes);
                tx_node_prefix_len.extend_from_slice(&tx.node_prefix_len);
                tx_expected_gc.extend_from_slice(&tx.expected_gc);

                let tx_flags = (tx.is_basic as u32) | (((tx.tsl as u32) & 0x07) << 1);
                transcripts.push(TranscriptRecord {
                    tx_id: str_pool.push(&tx.tx_id),
                    gene_id: gidx as u32,
                    tx_node_offset: tx_node_off,
                    num_nodes: tx.nodes.len() as u32,
                    seq_len: tx.seq_len,
                    genomic_start: tx.tx_start,
                    genomic_end: tx.tx_end,
                    flags: tx_flags,
                });
            }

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

            genes.push(GeneRecord {
                gene_id: str_pool.push(&sg.gene_id),
                gene_name: str_pool.push(&sg.gene_name),
                seq_offset,
                chrom_id: cidx as u32,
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
            // `sg` drops here, releasing per-gene heap vectors incrementally.
        }
    }

    let decoy_seq_bases: u64 = decoys.iter().map(|d| d.seq_len as u64).sum();
    let mut header_flags = 0u32;
    if !decoys.is_empty() {
        header_flags |= FLAG_HAS_DECOYS;
    }
    if cfg.include_jnc_seeds {
        header_flags |= FLAG_HAS_JNC_SEEDS;
    }
    if bam_novel_ss > 0 || sj_novel_ss > 0 {
        header_flags |= FLAG_HAS_BAM_NOVEL;
    }
    if min_table.hash_may_collide {
        header_flags |= FLAG_HASH_MAY_COLLIDE;
    }
    if min_table.key_lo_u16 {
        header_flags |= FLAG_KEY_LO_U16;
    }

    let header = IndexHeader {
        magic: LIDX_MAGIC,
        format_version: LIDX_VERSION,
        flags: header_flags,
        minimizer_k: cfg.minimizer_k as u16,
        minimizer_w: cfg.minimizer_w as u16,
        min_bucket_bits: min_table.bucket_bits,
        gc_bins: GC_BINS as u16,
        gc_window_len: GC_WINDOW_LEN as u16,
        max_csg_occ: cfg.max_csg_occ as u16,
        max_decoy_occ: cfg.max_decoy_occ as u16,
        section_count: SectionTag::COUNT as u16,
        num_chroms: chrom_records.len() as u32,
        num_genes: genes.len() as u32,
        num_nodes: nodes.len() as u32,
        num_transcripts: transcripts.len() as u32,
        num_anno_junctions: anno_junctions.len() as u32,
        num_decoys: decoys.len() as u32,
        csg_seq_len: csg_seq.len() as u64,
        decoy_seq_bases,
        num_min_keys: min_table.num_min_keys,
        num_min_postings: (min_table.postings.len() + min_table.decoy_postings.len()) as u64,
        num_hash_collisions: min_table.num_hash_collisions,
        header_crc32: 0,
        _reserved: [0u32; 7],
    };

    let buffers = IndexBuffers {
        header,
        string_pool: str_pool.into_bytes(),
        chroms: chrom_records,
        genes,
        gene_prefix_max_end,
        nodes,
        anno_junctions,
        anno_junctions_by_dst,
        node_tx_mask,
        transcripts,
        tx_nodes,
        tx_node_prefix_len,
        tx_expected_gc,
        csg_seq,
        min_bucket_offsets: min_table.bucket_offsets,
        min_buckets: min_table.min_buckets,
        min_postings: min_table.postings,
        decoy_min_bucket_offsets: min_table.decoy_bucket_offsets,
        decoy_min_buckets: min_table.decoy_min_buckets,
        decoy_min_postings: min_table.decoy_postings,
        decoys,
        decoy_seq_2bit,
    };

    let file_size_bytes = write_index_file(out_idx_path, &buffers)?;

    let stats = IndexBuildStats {
        num_chroms: buffers.chroms.len(),
        num_genes: buffers.genes.len(),
        num_nodes: buffers.nodes.len(),
        num_transcripts: buffers.transcripts.len(),
        num_anno_junctions: buffers.anno_junctions.len(),
        num_decoys: buffers.decoys.len(),
        csg_seq_len: buffers.csg_seq.len() as u64,
        decoy_seq_bases,
        num_min_keys: buffers.header.num_min_keys,
        num_min_postings: buffers.header.num_min_postings,
        num_hash_collisions: buffers.header.num_hash_collisions,
        bam_novel_ss,
        sj_novel_ss,
        sj_junctions_loaded,
        file_size_bytes,
    };

    if let Some((exons_path, paths_path)) = aux_paths {
        // Release large minimizer/decoy/sequence buffers before opening gzip writers.
        let (string_pool, chroms, genes, nodes, transcripts, tx_nodes) = {
            let b = buffers;
            (
                b.string_pool,
                b.chroms,
                b.genes,
                b.nodes,
                b.transcripts,
                b.tx_nodes,
            )
        };
        let aux = AuxTableView {
            string_pool: &string_pool,
            chroms: &chroms,
            genes: &genes,
            nodes: &nodes,
            transcripts: &transcripts,
            tx_nodes: &tx_nodes,
        };
        write_exons_tsv_gz_from_tables(exons_path, &aux)?;
        write_paths_tsv_gz_from_tables(paths_path, &aux)?;
    }

    Ok(stats)
}

fn extract_fasta_id(raw: &[u8]) -> String {
    let s = std::str::from_utf8(raw).unwrap_or("");
    s.split_whitespace().next().unwrap_or(s).to_owned()
}

struct AuxTableView<'a> {
    string_pool: &'a [u8],
    chroms: &'a [ChromRecord],
    genes: &'a [GeneRecord],
    nodes: &'a [NodeRecord],
    transcripts: &'a [TranscriptRecord],
    tx_nodes: &'a [u16],
}

impl<'a> AuxTableView<'a> {
    fn from_mmap(idx: &'a MmapIndex) -> Self {
        Self {
            string_pool: idx.string_pool(),
            chroms: idx.chroms(),
            genes: idx.genes(),
            nodes: idx.nodes(),
            transcripts: idx.transcripts(),
            tx_nodes: idx.tx_nodes(),
        }
    }

    fn get_str(&self, s: StrRef) -> &'a str {
        let start = s.offset as usize;
        let end = start + (s.len as usize);
        std::str::from_utf8(&self.string_pool[start..end]).unwrap_or("")
    }

    fn gene_nodes(&self, gene: &GeneRecord) -> &'a [NodeRecord] {
        let s = gene.node_offset as usize;
        &self.nodes[s..s + (gene.num_nodes as usize)]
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

/// Write Whippet2-compatible `<prefix>.exons.tsv.gz` directly from an open `MmapIndex`.
pub fn write_exons_tsv_gz(path: &Path, idx: &MmapIndex) -> Result<()> {
    write_exons_tsv_gz_from_tables(path, &AuxTableView::from_mmap(idx))
}

fn write_exons_tsv_gz_from_tables(path: &Path, aux: &AuxTableView<'_>) -> Result<()> {
    let file = File::create(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut w = GzEncoder::new(BufWriter::with_capacity(512 * 1024, file), Compression::fast());
    writeln!(w, "Gene\tPotential_Exon\tWhippet_Nodes\tIs_Annotated")?;

    for gene in aux.genes {
        let gname = aux.get_str(gene.gene_id);
        let chrom = aux.get_str(aux.chroms[gene.chrom_id as usize].name);
        let strand_ch = if gene.is_pos_strand() { '+' } else { '-' };
        let nodes = aux.gene_nodes(gene);
        let txs = aux.gene_transcripts(gene);

        for i in 0..nodes.len() {
            if nodes[i].left_edge().is_exon_start() {
                for j in i..nodes.len() {
                    if nodes[j].right_edge().is_exon_stop() {
                        let is_anno = is_range_in_any_tx(
                            aux,
                            gene.tx_offset as usize,
                            txs.len(),
                            i as u16,
                            j as u16,
                        );
                        let (coord_s, coord_e) = if gene.is_pos_strand() {
                            (nodes[i].genomic_coord, nodes[j].genomic_coord + nodes[j].len.saturating_sub(1))
                        } else {
                            (nodes[j].genomic_coord, nodes[i].genomic_coord + nodes[i].len.saturating_sub(1))
                        };
                        write!(w, "{gname}\t{chrom}:{coord_s}-{coord_e}:{strand_ch}\t")?;
                        for k in i..=j {
                            if k > i {
                                write!(w, ",")?;
                            }
                            write!(w, "{}", k + 1)?; // 1-based node numbering for Whippet2 parity
                        }
                        writeln!(w, "\t{}", if is_anno { "Y" } else { "N" })?;
                    }
                    if nodes[j].right_edge().is_hard_edge() {
                        break;
                    }
                }
            }
        }
    }
    let mut bw = w.finish()?;
    bw.flush()?;
    Ok(())
}

fn is_range_in_any_tx(
    aux: &AuxTableView<'_>,
    tx_off: usize,
    num_tx: usize,
    lo: u16,
    hi: u16,
) -> bool {
    for t in 0..num_tx {
        let tnodes = aux.transcript_nodes(tx_off + t);
        if let Ok(pos) = tnodes.binary_search(&lo) {
            let span = (hi - lo + 1) as usize;
            if pos + span <= tnodes.len()
                && (0..span).all(|d| tnodes[pos + d] == lo + (d as u16))
            {
                return true;
            }
        }
    }
    false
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
    let mut w = GzEncoder::new(BufWriter::with_capacity(512 * 1024, file), Compression::fast());
    writeln!(w, "Gene\tIsoform\tPath\tEdges")?;

    for gene in aux.genes {
        let gname = aux.get_str(gene.gene_id);
        let txs = aux.gene_transcripts(gene);
        for (rel, tx) in txs.iter().enumerate() {
            let tx_name = aux.get_str(tx.tx_id);
            let tnodes = aux.transcript_nodes(gene.tx_offset as usize + rel);
            write!(w, "{gname}\t{tx_name}\t")?;
            for (k, &n) in tnodes.iter().enumerate() {
                if k > 0 {
                    write!(w, "-")?;
                }
                write!(w, "{}", (n as u32) + 1)?;
            }
            write!(w, "\t")?;
            for (k, win) in tnodes.windows(2).enumerate() {
                if k > 0 {
                    write!(w, ",")?;
                }
                write!(w, "{}-{}", (win[0] as u32) + 1, (win[1] as u32) + 1)?;
            }
            writeln!(w)?;
        }
    }
    let mut bw = w.finish()?;
    bw.flush()?;
    Ok(())
}
