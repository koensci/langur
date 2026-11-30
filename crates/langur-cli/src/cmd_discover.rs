use clap::Args;
use langur_core::align::StrandMode;
use langur_core::discover::{
    discover_novel_junctions, parse_discover_manifest, write_discovered_sj_tsv, DiscoverConfig,
    DiscoverSample,
};
use langur_core::index::MmapIndex;
use langur_core::{LangurError, Result};
use std::path::PathBuf;
use std::time::Instant;

#[derive(Args)]
pub struct DiscoverArgs {
    /// Path to .lidx splice-graph index
    #[arg(short = 'x', long = "index")]
    pub index: PathBuf,

    /// Reference genome FASTA file (plain or .gz) matching the index
    #[arg(long = "fasta")]
    pub fasta: PathBuf,

    /// Output splice-junction TSV path (1-based closed introns; directly consumable by `langur index --sj`)
    #[arg(short = 'o', long = "out", default_value = "./discovered.sj.tsv")]
    pub out: PathBuf,

    /// Minimum supporting soft-clipped reads required to emit a novel splice junction
    #[arg(long = "min-reads", default_value_t = 3)]
    pub min_reads: u32,

    /// Minimum soft-clip overhang length (bp) at an annotated splice boundary (>= 10)
    #[arg(long = "min-clip", default_value_t = 12)]
    pub min_clip: u32,

    /// Minimum aligned anchor length (bp) on the annotated exon side (>= 12)
    #[arg(long = "min-anchor", default_value_t = 20)]
    pub min_anchor: u32,

    /// Minimum intronic length (bp) for discovered splice junctions
    #[arg(long = "min-intron", default_value_t = 20)]
    pub min_intron: u32,

    /// Maximum intronic search distance (bp) from the anchored splice boundary
    #[arg(long = "max-intron", default_value_t = 500_000)]
    pub max_intron: u32,

    /// Strandedness mode: `--stranded` (FR), `--stranded fr|rf|auto|unstranded` (default: auto)
    #[arg(long = "stranded", num_args = 0..=1, default_missing_value = "fr", conflicts_with = "stranded_reverse")]
    pub stranded: Option<String>,

    /// Reverse-stranded RF / TruSeq dUTP reads (alias for `--stranded rf`)
    #[arg(long = "stranded-reverse", conflicts_with = "stranded")]
    pub stranded_reverse: bool,

    /// Mate 2 is on the same strand as Mate 1 (default: mate 2 is reverse-complemented)
    #[arg(long = "pair-same-strand")]
    pub pair_same_strand: bool,

    /// Force gzip decompression for FASTQ input(s) regardless of file extension
    #[arg(long = "force-gz")]
    pub force_gz: bool,

    /// CSV/TSV batch manifest of FASTQ samples (aggregates junction support across all samples into one .sj.tsv)
    #[arg(long = "batch", conflicts_with_all = ["r1", "r2"])]
    pub batch: Option<PathBuf>,

    /// Input FASTQ file (single-end or paired-end R1; omit when using --batch)
    pub r1: Option<PathBuf>,

    /// Optional paired-end R2 FASTQ file
    pub r2: Option<PathBuf>,
}

pub fn run(mut args: DiscoverArgs) -> Result<()> {
    let t0 = Instant::now();

    // Handle `--stranded r1.fq` where clap's num_args=0..=1 greedily consumes positional R1
    let strand_mode = if args.stranded_reverse {
        StrandMode::ReverseRF
    } else if let Some(raw_val) = args.stranded.take() {
        if let Some(m) = StrandMode::parse_keyword(&raw_val) {
            m
        } else {
            let p = PathBuf::from(&raw_val);
            if args.r2.is_none() && args.batch.is_none() {
                if let Some(prev_r1) = args.r1.take() {
                    args.r2 = Some(prev_r1);
                }
                args.r1 = Some(p);
                StrandMode::ForwardFR
            } else {
                return Err(LangurError::InvalidParam(format!(
                    "invalid --stranded mode '{raw_val}' (expected auto, fr, rf, or unstranded)"
                )));
            }
        }
    } else {
        StrandMode::Auto
    };

    let samples = if let Some(ref manifest) = args.batch {
        parse_discover_manifest(manifest)?
    } else {
        let Some(r1) = args.r1.clone() else {
            return Err(LangurError::InvalidParam(
                "must provide either <R1> [R2] or --batch <manifest.csv>".into(),
            ));
        };
        vec![DiscoverSample {
            r1,
            r2: args.r2.clone(),
        }]
    };

    let cfg = DiscoverConfig {
        min_reads: args.min_reads,
        min_clip: args.min_clip,
        min_anchor: args.min_anchor,
        min_intron: args.min_intron,
        max_intron: args.max_intron,
        strand_mode,
        pair_is_rc: !args.pair_same_strand,
        force_gz: args.force_gz,
        ..Default::default()
    };
    cfg.validate()?;

    let t_load = Instant::now();
    let idx_path = {
        let s = args.index.to_string_lossy();
        if s.ends_with(".lidx") || s.ends_with(".w3idx") || args.index.exists() {
            args.index.clone()
        } else {
            PathBuf::from(format!("{s}.lidx"))
        }
    };
    let idx = MmapIndex::open(&idx_path)?;
    eprintln!(
        "langur discover: loaded {} in {:.2} ms ({} genes, {} samples)",
        idx_path.display(),
        t_load.elapsed().as_secs_f64() * 1000.0,
        idx.header().num_genes,
        samples.len(),
    );

    let (jncs, summary) = discover_novel_junctions(&idx, &args.fasta, &samples, &cfg)?;
    write_discovered_sj_tsv(&args.out, &jncs)?;

    eprintln!(
        "langur discover: wrote {} novel canonical junctions -> {} in {:.2}s \
         [mates={}, clips={}, cand_genes={}, pass1={:.2}s, pass2={:.2}s]",
        summary.novel_junctions,
        args.out.display(),
        t0.elapsed().as_secs_f64(),
        summary.total_mates_scanned,
        summary.boundary_clips_collected,
        summary.candidate_genes,
        summary.pass1_secs,
        summary.pass2_secs,
    );
    Ok(())
}
