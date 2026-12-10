use clap::Args;
use langur_core::align::StrandMode;
use langur_core::discover::{
    discover_novel_features, parse_discover_manifest, write_discovered_pas_bed,
    write_discovered_sj_tsv, DiscoverConfig, DiscoverSample,
};
use langur_core::index::MmapIndex;
use langur_core::{LangurError, Result};
use std::path::PathBuf;
use std::time::Instant;

#[derive(Args)]
pub struct DiscoverArgs {
    /// Path to .lidx splice-graph index
    #[arg(short = 'x', long = "index", help_heading = "Inputs & Outputs")]
    pub index: PathBuf,

    /// Reference genome FASTA file (plain or .gz) matching the index
    #[arg(long = "fasta", help_heading = "Inputs & Outputs")]
    pub fasta: PathBuf,

    /// Output splice-junction TSV path (1-based closed introns; directly consumable by `langur index --sj`)
    #[arg(short = 'o', long = "out", default_value = "./discovered.sj.tsv", help_heading = "Inputs & Outputs")]
    pub out: PathBuf,

    /// Optional output BED6+3 path for de novo poly(A)-clipped cleavage sites (use with `langur quant --pas <bed>`, optionally with `--pas-merge-gtf`)
    #[arg(long = "pas-out", help_heading = "Inputs & Outputs")]
    pub pas_out: Option<PathBuf>,

    /// CSV/TSV batch manifest of FASTQ samples (aggregates junction support across all samples into one .sj.tsv)
    #[arg(long = "batch", conflicts_with_all = ["r1", "r2"], help_heading = "Inputs & Outputs")]
    pub batch: Option<PathBuf>,

    /// Input FASTQ file (single-end or paired-end R1; omit when using --batch)
    pub r1: Option<PathBuf>,

    /// Optional paired-end R2 FASTQ file
    pub r2: Option<PathBuf>,

    /// Minimum aggregated supporting soft-clipped reads required to emit a novel splice junction (or PAS cluster)
    #[arg(long = "min-reads", default_value_t = 3, help_heading = "Filtering")]
    pub min_reads: u32,

    /// Minimum number of distinct batch samples independently supporting a novel junction (or PAS cluster)
    #[arg(long = "min-samples", default_value_t = 1, help_heading = "Filtering")]
    pub min_samples: usize,

    /// Minimum supporting reads required per qualifying sample for --min-samples (0 = >= 1 read per sample)
    #[arg(long = "min-sample-reads", default_value_t = 0, help_heading = "Filtering")]
    pub min_sample_reads: u32,

    /// Minimum depth-invariant anchor junction fraction novel/(annotated+novel) per qualifying sample (0.0 = off)
    #[arg(long = "min-frac", default_value_t = 0.0, help_heading = "Filtering")]
    pub min_frac: f64,

    /// Library strandedness: auto (default), fr, rf, or unstranded (bare --stranded sets fr)
    #[arg(long = "stranded", num_args = 0..=1, default_missing_value = "fr", conflicts_with = "stranded_reverse", help_heading = "Library")]
    pub stranded: Option<String>,

    /// Hidden compatibility alias for `--stranded rf`
    #[arg(long = "stranded-reverse", hide = true, conflicts_with = "stranded")]
    pub stranded_reverse: bool,

    /// Mate 2 is on the same strand as Mate 1 (default: mate 2 is reverse-complemented)
    #[arg(long = "pair-same-strand", help_heading = "Library")]
    pub pair_same_strand: bool,

    /// Force gzip decompression for FASTQ input(s) regardless of file extension
    #[arg(long = "force-gz", help_heading = "Library")]
    pub force_gz: bool,

    /// Disable automatic suppression of raw-3' adapter / poly-G soft-clips in Pass 1 (enabled by default)
    #[arg(long = "no-adapter-rescue", help_heading = "Library")]
    pub no_adapter_rescue: bool,

    /// Minimum soft-clip overhang length (bp) at an annotated splice boundary (>= 10)
    #[arg(long = "min-clip", default_value_t = 12, help_heading = "Splice Search")]
    pub min_clip: u32,

    /// Minimum aligned anchor length (bp) on the annotated exon side (>= 12)
    #[arg(long = "min-anchor", default_value_t = 20, help_heading = "Splice Search")]
    pub min_anchor: u32,

    /// Minimum intronic length (bp) for discovered splice junctions
    #[arg(long = "min-intron", default_value_t = 20, help_heading = "Splice Search")]
    pub min_intron: u32,

    /// Maximum intronic search distance (bp) from the anchored splice boundary
    #[arg(long = "max-intron", default_value_t = 500_000, help_heading = "Splice Search")]
    pub max_intron: u32,

    /// Upstream/downstream genomic flank padding (bp) beyond annotated gene span for cryptic first/last exons (0 = off)
    #[arg(long = "flank-pad", default_value_t = 10_000, help_heading = "Splice Search")]
    pub flank_pad: u32,
}

pub fn run(mut args: DiscoverArgs) -> Result<()> {
    let t0 = Instant::now();

    // Handle bare `--stranded <R1> [R2]` and `<R1> --stranded <R2>` without swapping R1/R2
    // while rejecting unknown mode keywords like `--stranded badmode`.
    let strand_mode = if args.stranded_reverse {
        StrandMode::ReverseRF
    } else if let Some(raw_val) = args.stranded.take() {
        if let Some(m) = StrandMode::parse_keyword(&raw_val) {
            m
        } else {
            let argv: Vec<std::ffi::OsString> = std::env::args_os().collect();
            let used_equals = argv.iter().any(|a| {
                a.to_str()
                    .is_some_and(|s| s.starts_with("--stranded="))
            });
            let cand = PathBuf::from(&raw_val);
            let looks_like_fastq_path = (cand.exists() && !cand.is_dir())
                || raw_val.contains('/')
                || raw_val.contains('\\')
                || raw_val.ends_with(".fq")
                || raw_val.ends_with(".fastq")
                || raw_val.ends_with(".gz")
                || raw_val.ends_with(".fa")
                || raw_val.ends_with(".fasta");
            if !used_equals && looks_like_fastq_path && args.r2.is_none() && args.batch.is_none() {
                if let Some(existing_r1) = args.r1.take() {
                    let pos_flag = argv.iter().position(|a| a == "--stranded");
                    let pos_ex = argv.iter().rposition(|a| a == existing_r1.as_os_str());
                    if matches!((pos_ex, pos_flag), (Some(pe), Some(pf)) if pe < pf) {
                        args.r1 = Some(existing_r1);
                        args.r2 = Some(cand);
                    } else {
                        args.r1 = Some(cand);
                        args.r2 = Some(existing_r1);
                    }
                } else {
                    args.r1 = Some(cand);
                }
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
        min_frac: args.min_frac,
        min_sample_reads: args.min_sample_reads,
        min_samples: args.min_samples,
        discover_pas: args.pas_out.is_some(),
        min_clip: args.min_clip,
        min_anchor: args.min_anchor,
        min_intron: args.min_intron,
        max_intron: args.max_intron,
        flank_pad: args.flank_pad,
        strand_mode,
        pair_is_rc: !args.pair_same_strand,
        force_gz: args.force_gz,
        adapter_rescue: !args.no_adapter_rescue,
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
    let idx = MmapIndex::open_no_decoys(&idx_path)?;
    eprintln!(
        "langur discover: loaded {} in {:.2} ms ({} genes, {} samples)",
        idx_path.display(),
        t_load.elapsed().as_secs_f64() * 1000.0,
        idx.header().num_genes,
        samples.len(),
    );

    let (jncs, pas_sites, summary) = discover_novel_features(&idx, &args.fasta, &samples, &cfg)?;
    write_discovered_sj_tsv(&args.out, &jncs)?;
    if let Some(ref pas_path) = args.pas_out {
        write_discovered_pas_bed(pas_path, &pas_sites)?;
    }

    let pas_note = if let Some(ref pas_path) = args.pas_out {
        format!(
            ", {} de novo PAS clusters ({} polyA clips) -> {}",
            summary.pas_sites,
            summary.polya_clips_collected,
            pas_path.display()
        )
    } else {
        String::new()
    };
    eprintln!(
        "langur discover: wrote {} novel canonical junctions (GT-AG={}, GC-AG={}, AT-AC={}) -> {}{pas_note} in {:.2}s \
         [mates={}, clips={}, mate_rescued={}, cand_genes={}, pass1={:.2}s, pass2={:.2}s]",
        summary.novel_junctions,
        summary.gt_ag_junctions,
        summary.gc_ag_junctions,
        summary.at_ac_junctions,
        args.out.display(),
        t0.elapsed().as_secs_f64(),
        summary.total_mates_scanned,
        summary.boundary_clips_collected,
        summary.mate_rescued_clips,
        summary.candidate_genes,
        summary.pass1_secs,
        summary.pass2_secs,
    );
    Ok(())
}
