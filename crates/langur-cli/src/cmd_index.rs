use clap::Args;
use std::path::PathBuf;
use std::time::Instant;
use langur_core::annotation::{BamSupplementOptions, GtfOptions, SjFormat, SjSupplementOptions};
use langur_core::index::{build_index_with_aux_from_files, DecoyMode, IndexBuildConfig};
use langur_core::Result;

#[derive(Args)]
pub struct IndexArgs {
    /// Genome FASTA file (.fa, .fa.gz)
    #[arg(long = "fasta", help_heading = "Inputs & Outputs")]
    pub fasta: PathBuf,

    /// Gene annotation file in GTF2.2 format (.gtf, .gtf.gz)
    #[arg(long = "gtf", help_heading = "Inputs & Outputs")]
    pub gtf: PathBuf,

    /// Output index prefix (writes <prefix>.lidx, .exons.tsv.gz, and .paths.tsv.gz)
    #[arg(short = 'x', long = "index", default_value = "langur_graph", help_heading = "Inputs & Outputs")]
    pub index: PathBuf,

    /// Odd minimizer k-mer size (13..=31; k <= 27 is mathematically collision-free at 54 bits)
    #[arg(short = 'k', long = "kmer", default_value_t = 17, help_heading = "Index Parameters")]
    pub kmer: usize,

    /// Minimizer window size (exact-match seed guarantee = k + w - 1 bp)
    #[arg(short = 'w', long = "window", default_value_t = 8, help_heading = "Index Parameters")]
    pub window: usize,

    /// Disable genomic decoy indexing
    #[arg(long = "no-decoys", conflicts_with = "decoys", help_heading = "Index Parameters")]
    pub no_decoys: bool,

    /// Optional explicit external decoy FASTA file (instead of genome-derived selective decoys)
    #[arg(long = "decoys", conflicts_with = "no_decoys", help_heading = "Index Parameters")]
    pub decoys: Option<PathBuf>,

    /// Reuse selective genomic decoys from an existing `.lidx` index (zero-copy delta-augment for
    /// `--sj` / `--bam`: skips Pass-2 full-genome decoy rescan and cuts peak RAM by ~2–3×)
    #[arg(
        long = "augment-from",
        conflicts_with_all = ["no_decoys", "decoys"],
        help_heading = "Index Parameters"
    )]
    pub augment_from: Option<PathBuf>,

    /// Restrict transcripts to GENCODE tag "basic" while using other transcripts for splice sites
    #[arg(long = "basic-or-ss-only", help_heading = "Annotation & Supplementation")]
    pub basic_or_ss_only: bool,

    /// Ignore low-quality transcripts with TSL 3+
    #[arg(long = "suppress-low-tsl", help_heading = "Annotation & Supplementation")]
    pub suppress_low_tsl: bool,

    /// Splice-junction table(s) for novel/cryptic splice-site supplementation
    /// (supports `langur discover` TSV, STAR SJ.out.tab, regtools BED12, .jnc.gz, or BED6; repeatable or comma-separated)
    #[arg(long = "sj", value_delimiter = ',', help_heading = "Annotation & Supplementation")]
    pub sj: Vec<PathBuf>,

    /// Minimum aggregated spliced read support required to incorporate a novel --sj splice site
    #[arg(long = "sj-min-reads", default_value_t = 1, help_heading = "Annotation & Supplementation")]
    pub sj_min_reads: usize,

    /// Minimum depth-invariant anchor junction fraction required to incorporate a novel --sj junction (0.0 = off)
    #[arg(long = "sj-min-frac", default_value_t = 0.0, help_heading = "Annotation & Supplementation")]
    pub sj_min_frac: f64,

    /// Allow --sj splice junctions where neither donor nor acceptor is annotated
    #[arg(long = "sj-both-novel", help_heading = "Annotation & Supplementation")]
    pub sj_both_novel: bool,

    /// Format of --sj input file(s): auto (default), star, bed12, bed, jnc, or tsv
    #[arg(long = "sj-format", default_value = "auto", help_heading = "Annotation & Supplementation")]
    pub sj_format: String,

    /// Optional PAS cleavage-site BED file (PolyASite 2.0 / PolyA_DB / `discover --pas-out`; plain or .gz)
    /// used alongside --sj to bound orphan intronic spliced-IPA acceptors into exact `AL` terminal exons
    #[arg(long = "pas", help_heading = "Annotation & Supplementation")]
    pub pas: Option<PathBuf>,

    /// Minimum BED col-5 score floor for --pas sites when bounding orphan intronic spliced IPA (default: 0.0)
    #[arg(long = "pas-min-score", default_value_t = 0.0, help_heading = "Annotation & Supplementation")]
    pub pas_min_score: f64,

    /// Optional coordinate-sorted and indexed (.bai) BAM file for de novo splice-site supplementation
    #[arg(long = "bam", help_heading = "Annotation & Supplementation")]
    pub bam: Option<PathBuf>,

    /// Minimum spliced read support required to incorporate a novel BAM splice site
    #[arg(long = "bam-min-reads", default_value_t = 1, help_heading = "Annotation & Supplementation")]
    pub bam_min_reads: usize,

    /// Allow BAM splice junctions where neither donor nor acceptor is annotated
    #[arg(long = "bam-both-novel", help_heading = "Annotation & Supplementation")]
    pub bam_both_novel: bool,
}

pub fn run(args: IndexArgs) -> Result<()> {
    let t0 = Instant::now();

    let decoy_mode = if args.no_decoys {
        DecoyMode::None
    } else if let Some(ref dfa) = args.decoys {
        DecoyMode::ExternalFasta(dfa.clone())
    } else {
        DecoyMode::SelectiveGenome
    };

    let sj_format = SjFormat::parse_flag(&args.sj_format)?;
    if !args.pas_min_score.is_finite() || args.pas_min_score < 0.0 {
        return Err(langur_core::LangurError::InvalidParam(format!(
            "--pas-min-score must be finite and >= 0, got {}",
            args.pas_min_score
        )));
    }
    if let Some(ref pas_path) = args.pas {
        if !pas_path.is_file() {
            return Err(langur_core::LangurError::InvalidParam(format!(
                "--pas BED file not found: '{}'",
                pas_path.display()
            )));
        }
        if args.sj.is_empty() {
            eprintln!(
                "langur index: WARNING — --pas '{}' is only used alongside --sj to bound orphan intronic spliced-IPA acceptors; ignoring --pas because no --sj files were provided.",
                pas_path.display()
            );
        }
    }

    let cfg = IndexBuildConfig {
        minimizer_k: args.kmer,
        minimizer_w: args.window,
        decoy_mode,
        gtf: GtfOptions {
            basic_or_ss_only: args.basic_or_ss_only,
            suppress_low_tsl: args.suppress_low_tsl,
        },
        bam_path: args.bam,
        bam_opts: BamSupplementOptions {
            min_reads: args.bam_min_reads,
            allow_both_novel: args.bam_both_novel,
            unstranded_fallback: true,
        },
        sj_paths: args.sj.clone(),
        sj_opts: SjSupplementOptions {
            min_reads: args.sj_min_reads,
            min_frac: args.sj_min_frac,
            allow_both_novel: args.sj_both_novel,
            format: sj_format,
            pas_bed: args.pas.clone(),
            pas_min_score: args.pas_min_score,
        },
        augment_from: args.augment_from.clone(),
        ..Default::default()
    };

    let prefix_str = args.index.to_string_lossy();
    let idx_path = if prefix_str.ends_with(".lidx") {
        args.index.clone()
    } else {
        PathBuf::from(format!("{prefix_str}.lidx"))
    };
    let aux_prefix = prefix_str.strip_suffix(".lidx").unwrap_or(&prefix_str);

    eprintln!(
        "langur index: building {} (k={}, w={})...",
        idx_path.display(),
        cfg.minimizer_k,
        cfg.minimizer_w
    );

    let exons_path = PathBuf::from(format!("{aux_prefix}.exons.tsv.gz"));
    let paths_path = PathBuf::from(format!("{aux_prefix}.paths.tsv.gz"));
    let stats = build_index_with_aux_from_files(
        &args.fasta,
        &args.gtf,
        &idx_path,
        &exons_path,
        &paths_path,
        &cfg,
    )?;

    let elapsed = t0.elapsed().as_secs_f64();
    if stats.sj_junctions_loaded > 0 || !args.sj.is_empty() {
        eprintln!(
            "  --sj supplementation: {} novel splice sites added from {} unique junctions ({} file(s), min_reads={})",
            stats.sj_novel_ss,
            stats.sj_junctions_loaded,
            args.sj.len(),
            args.sj_min_reads,
        );
    }
    if stats.bam_novel_ss > 0 {
        eprintln!("  --bam supplementation: {} novel splice sites added", stats.bam_novel_ss);
    }
    eprintln!(
        "Built {} in {:.2}s ({:.2} MB): {} chroms, {} genes, {} nodes, {} transcripts, {} anno junctions, {} decoys ({:.2} Mb), {} unique minimizers ({} postings, {} hash collisions).",
        idx_path.display(),
        elapsed,
        (stats.file_size_bytes as f64) / (1024.0 * 1024.0),
        stats.num_chroms,
        stats.num_genes,
        stats.num_nodes,
        stats.num_transcripts,
        stats.num_anno_junctions,
        stats.num_decoys,
        (stats.decoy_seq_bases as f64) / 1e6,
        stats.num_min_keys,
        stats.num_min_postings,
        stats.num_hash_collisions,
    );
    Ok(())
}
