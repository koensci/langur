use clap::Args;
use langur_core::align::{AlignConfig, StrandMode};
use langur_core::events::EventConfig;
use langur_core::index::MmapIndex;
use langur_core::io::{quantify_batch_manifest_with_qc, quantify_sample, QuantConfig};
use langur_core::quant::{ApaConfig, VbemConfig};
use langur_core::{LangurError, Result};
use std::path::PathBuf;
use std::time::Instant;

#[derive(Args)]
pub struct QuantArgs {
    /// Input FASTQ/FASTA file (R1 for paired-end, interleaved with --interleaved, or single-end; pass '-' for stdin)
    pub r1: Option<PathBuf>,

    /// Optional mate-2 FASTQ file (R2 for paired-end)
    pub r2: Option<PathBuf>,

    /// Path to .lidx splice-graph index (also accepts legacy .w3idx indexes)
    #[arg(short = 'x', long = "index", help_heading = "Inputs & Outputs")]
    pub index: PathBuf,

    /// Optional companion annotation DB (.gann / .lann / .sann) overriding the built-in QC panel
    /// with full DepMap fingerprinting, reference-free contamination estimation, and expanded microbial/viral screening
    #[arg(short = 'd', long = "db", conflicts_with = "no_qc", help_heading = "Inputs & Outputs")]
    pub db: Option<PathBuf>,

    /// Disable built-in forensic QC (DepMap cell-line authentication, reference-free contamination estimation,
    /// unmapped Mycoplasma/viral/vector screening, and .fp_sites.tsv.gz / .qc.tsv outputs)
    #[arg(long = "no-qc", default_value_t = false, conflicts_with = "db", help_heading = "Modalities")]
    pub no_qc: bool,

    /// Output prefix (default: ./output), or output directory when --batch omits out_prefix
    #[arg(short = 'o', long = "out", help_heading = "Inputs & Outputs")]
    pub out: Option<PathBuf>,

    /// Batch manifest CSV/TSV (sample,r1[,r2][,out_prefix][,metadata...]; loads index once)
    #[arg(long = "batch", help_heading = "Inputs & Outputs")]
    pub batch: Option<PathBuf>,

    /// Output path for cohort-wide QC table in --batch mode (default: <out_dir>/cohort_qc.tsv or <manifest_dir>/cohort_qc.tsv)
    #[arg(long = "qc-out", help_heading = "Inputs & Outputs")]
    pub qc_out: Option<PathBuf>,

    /// Stream SAM alignments to stdout (single-sample mode only)
    #[arg(long = "sam", help_heading = "Inputs & Outputs")]
    pub sam: bool,

    /// Gzip compression level (0-9) for output .gz tables (default: 1 = fast; 0 = uncompressed RFC 1952 gzip)
    #[arg(long = "gzip-level", default_value_t = 1, help_heading = "Inputs & Outputs")]
    pub gzip_level: u32,

    /// Library strandedness: auto (default), fr, rf, or unstranded (bare --stranded sets fr)
    #[arg(
        long = "stranded",
        num_args = 0..=1,
        default_missing_value = "fr",
        conflicts_with = "stranded_reverse",
        help_heading = "Library"
    )]
    pub stranded: Option<String>,

    /// Hidden compatibility alias for `--stranded rf`
    #[arg(long = "stranded-reverse", hide = true, conflicts_with = "stranded")]
    pub stranded_reverse: bool,

    /// Paired reads are on the same strand (fwd/fwd or rev/rev instead of fwd/rev)
    #[arg(long = "pair-same-strand", help_heading = "Library")]
    pub pair_same_strand: bool,

    /// Input <R1> is interleaved paired-end FASTQ/FASTA (R1/R2 alternating; pass '-' to stream from stdin)
    #[arg(long = "interleaved", help_heading = "Library")]
    pub interleaved: bool,

    /// Force gzip decompression regardless of file extension
    #[arg(long = "force-gz", help_heading = "Library")]
    pub force_gz: bool,

    /// Curated PAS cleavage-site BED file (PolyASite 2.0 / PolyA_DB / `discover --pas-out`; plain or .gz)
    #[arg(long = "pas", conflicts_with = "no_apa", help_heading = "Modalities")]
    pub pas: Option<PathBuf>,

    /// Minimum BED col-5 score floor for --pas sites (default: 0.0; weighted BEDs also apply adaptive gene-relative pruning)
    #[arg(long = "pas-min-score", default_value_t = 0.0, help_heading = "Modalities")]
    pub pas_min_score: f64,

    /// Opt-in gene-selective GTF fallback for genes with 0 passing --pas BED hits (useful for sparse `discover --pas-out` BEDs on shallow cohorts)
    #[arg(long = "pas-merge-gtf", requires = "pas", conflicts_with = "no_apa", help_heading = "Modalities")]
    pub pas_merge_gtf: bool,

    /// Enable circular back-splicing (`BS`) detection and quantification
    #[arg(long = "circ", help_heading = "Modalities")]
    pub circ: bool,

    /// Disable Alternative Polyadenylation (APA) quantification (enabled by default; emits <out>.apa.gz)
    #[arg(long = "no-apa", conflicts_with_all = ["apa", "pas"], help_heading = "Modalities")]
    pub no_apa: bool,

    /// Hidden compatibility no-op (APA is enabled by default)
    #[arg(long = "apa", hide = true, conflicts_with = "no_apa")]
    pub apa: bool,

    /// Disable 5'-hexamer + fragment GC bias correction (enabled by default)
    #[arg(long = "no-biascorrect", conflicts_with = "biascorrect", help_heading = "Modalities")]
    pub no_biascorrect: bool,

    /// Hidden compatibility no-op (bias correction is enabled by default)
    #[arg(long = "biascorrect", hide = true, conflicts_with = "no_biascorrect")]
    pub biascorrect: bool,

    /// Maximum transcriptomic fragment length for concordant mate pairs
    #[arg(long = "max-frag-len", default_value_t = 2000, help_heading = "Alignment")]
    pub max_frag_len: u32,

    /// Minimum alignment score fraction of read_len * match_score
    #[arg(short = 'S', long = "score-min", default_value_t = 0.65, help_heading = "Alignment")]
    pub score_min: f32,

    /// Disable automatic Wave-0 3'-adapter / poly-G detection and deferred soft-clip rescue (enabled by default)
    #[arg(long = "no-adapter-rescue", help_heading = "Alignment")]
    pub no_adapter_rescue: bool,
}

pub fn run(mut args: QuantArgs) -> Result<()> {
    // Preserve backward compatibility for bare `--stranded <R1> [R2]` (and `<R1> --stranded <R2>`)
    // while defaulting to `auto` and rejecting unknown mode keywords.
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
            let looks_like_fastq_path = raw_val == "-"
                || (cand.exists() && !cand.is_dir())
                || raw_val.contains('/')
                || raw_val.contains('\\')
                || raw_val.ends_with(".fq")
                || raw_val.ends_with(".fastq")
                || raw_val.ends_with(".gz")
                || raw_val.ends_with(".fa")
                || raw_val.ends_with(".fasta");
            if !used_equals && looks_like_fastq_path && args.batch.is_none() && args.r2.is_none() {
                if let Some(existing_r1) = args.r1.take() {
                    // Locate the standalone `--stranded` flag so an earlier `-o` never confuses order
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
                    "unknown --stranded mode '{raw_val}' (expected auto, fr, rf, or unstranded)"
                )));
            }
        }
    } else {
        StrandMode::Auto
    };

    if args.batch.is_some() && (args.r1.is_some() || args.r2.is_some()) {
        return Err(LangurError::InvalidParam(
            "cannot combine --batch with positional <R1>/<R2> FASTQ arguments".into(),
        ));
    }
    if args.interleaved && args.batch.is_some() {
        return Err(LangurError::InvalidParam(
            "cannot combine --interleaved with --batch".into(),
        ));
    }
    if args.interleaved && args.r2.is_some() {
        return Err(LangurError::InvalidParam(
            "cannot combine --interleaved with a second <R2> FASTQ argument".into(),
        ));
    }
    if args.batch.is_some() && args.sam {
        return Err(LangurError::InvalidParam(
            "cannot combine --batch with --sam (stdout SAM streaming requires single-sample mode)"
                .into(),
        ));
    }
    if args.batch.is_none() && args.qc_out.is_some() {
        return Err(LangurError::InvalidParam(
            "--qc-out requires --batch <manifest.csv>".into(),
        ));
    }
    if args.batch.is_none() && args.r1.is_none() {
        return Err(LangurError::InvalidParam(
            "must provide input FASTQ (<R1> [R2]) or --batch <manifest.csv>".into(),
        ));
    }
    if !args.score_min.is_finite() || args.score_min <= 0.0 || args.score_min > 1.0 {
        return Err(LangurError::InvalidParam(format!(
            "--score-min must be finite and in (0, 1], got {}",
            args.score_min
        )));
    }
    if args.max_frag_len == 0 {
        return Err(LangurError::InvalidParam(
            "--max-frag-len must be >= 1".into(),
        ));
    }
    if args.gzip_level > 9 {
        return Err(LangurError::InvalidParam(format!(
            "--gzip-level must be in 0..=9, got {}",
            args.gzip_level
        )));
    }
    if !args.pas_min_score.is_finite() || args.pas_min_score < 0.0 {
        return Err(LangurError::InvalidParam(format!(
            "--pas-min-score must be finite and >= 0, got {}",
            args.pas_min_score
        )));
    }
    if let Some(ref pas_path) = args.pas {
        if !pas_path.is_file() {
            return Err(LangurError::InvalidParam(format!(
                "--pas BED file not found: '{}'",
                pas_path.display()
            )));
        }
    }
    if let Some(ref db_path) = args.db {
        if !db_path.is_file() {
            return Err(LangurError::InvalidParam(format!(
                "--db companion DB file not found: '{}'",
                db_path.display()
            )));
        }
    }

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
        "langur quant: loaded {} in {:.2} ms ({} genes, {} transcripts, {} decoys)",
        idx_path.display(),
        t_load.elapsed().as_secs_f64() * 1000.0,
        idx.header().num_genes,
        idx.header().num_transcripts,
        idx.header().num_decoys,
    );

    let align_cfg = AlignConfig {
        strand_mode,
        allow_circ: args.circ,
        pair_is_rc: !args.pair_same_strand,
        max_frag_len: args.max_frag_len,
        min_score_frac: args.score_min,
        adapter_rescue: !args.no_adapter_rescue,
        ..Default::default()
    };

    let vbem_cfg = VbemConfig::default();

    let event_cfg = EventConfig {
        allow_circ: args.circ,
        ..Default::default()
    };

    let apa_cfg = ApaConfig {
        enabled: !args.no_apa,
        pas_bed: args.pas.clone(),
        min_pas_score: args.pas_min_score,
        merge_gtf_pas: args.pas_merge_gtf,
        ..Default::default()
    };

    // In --batch mode, leave out_prefix empty when `-o` was omitted so manifests without an
    // out_prefix column auto-default to `<manifest_dir>/quant/<sample>` while explicit `-o <dir>`
    // routes outputs into `<dir>/<sample>`.
    let out_prefix = if args.batch.is_some() {
        args.out.clone().unwrap_or_default()
    } else {
        args.out.clone().unwrap_or_else(|| PathBuf::from("./output"))
    };

    let base_cfg = QuantConfig {
        r1: args.r1.clone().unwrap_or_default(),
        r2: args.r2.clone(),
        interleaved: args.interleaved,
        out_prefix,
        index_label: idx_path.display().to_string(),
        force_gz: args.force_gz,
        bias_correct: !args.no_biascorrect,
        emit_sam: args.sam,
        align: align_cfg,
        vbem: vbem_cfg,
        events: event_cfg,
        apa: apa_cfg,
        gzip_level: args.gzip_level,
        db_path: args.db.clone(),
        enable_builtin_qc: !args.no_qc && args.db.is_none(),
        ..Default::default()
    };

    if let Some(ref manifest) = args.batch {
        let t0 = Instant::now();
        let (results, qc_path) =
            quantify_batch_manifest_with_qc(&idx, manifest, &base_cfg, args.qc_out.as_deref())?;
        eprintln!(
            "langur quant --batch: quantified {} samples in {:.2}s (cohort QC -> {})",
            results.len(),
            t0.elapsed().as_secs_f64(),
            qc_path.display()
        );
        for (sample, s) in results {
            let apa_note = if base_cfg.apa.enabled {
                format!(", {} APA genes", s.num_apa_genes)
            } else {
                String::new()
            };
            eprintln!(
                "  {sample}: {}/{} mapped ({:.1}%), {} decoy-filtered, {} events{apa_note} [align={:.2}s, vbem={:.2}s, events={:.2}s, write={:.2}s]",
                s.mapped_reads,
                s.total_reads,
                (s.mapped_reads as f64 / s.total_reads.max(1) as f64) * 100.0,
                s.decoy_filtered_reads,
                s.num_events,
                s.align_secs,
                s.vbem_secs,
                s.events_secs,
                s.write_secs,
            );
        }
        return Ok(());
    }

    let t0 = Instant::now();
    let s = quantify_sample(&idx, &base_cfg)?;
    let apa_note = if base_cfg.apa.enabled {
        format!(", {} APA genes", s.num_apa_genes)
    } else {
        String::new()
    };
    eprintln!(
        "langur quant: finished in {:.2}s [align={:.2}s, vbem={:.2}s, events={:.2}s, write={:.2}s] — {}/{} mapped ({:.1}%), {} multimap, {} decoy-filtered, {} events{apa_note} (VBEM: {} comps, pass1={} iters, pass2={} iters)",
        t0.elapsed().as_secs_f64(),
        s.align_secs,
        s.vbem_secs,
        s.events_secs,
        s.write_secs,
        s.mapped_reads,
        s.total_reads,
        (s.mapped_reads as f64 / s.total_reads.max(1) as f64) * 100.0,
        s.multimap_reads,
        s.decoy_filtered_reads,
        s.num_events,
        s.num_vbem_components,
        s.vbem_pass1_iters,
        s.vbem_pass2_iters,
    );
    Ok(())
}
