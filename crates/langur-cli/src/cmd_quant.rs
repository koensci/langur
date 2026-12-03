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
    /// Input FASTQ file (R1 for paired-end, or single-end FASTQ; supports .fq / .fq.gz)
    pub r1: Option<PathBuf>,

    /// Optional mate-2 FASTQ file (R2 for paired-end)
    pub r2: Option<PathBuf>,

    /// Path to .lidx splice-graph index (also accepts legacy .w3idx indexes)
    #[arg(short = 'x', long = "index")]
    pub index: PathBuf,

    /// Output file prefix (writes .psi.gz, .gene.tpm.gz, .isoform.tpm.gz, .jnc.gz, .map.gz)
    #[arg(short = 'o', long = "out", default_value = "./output")]
    pub out: PathBuf,

    /// Batch manifest CSV (columns: sample,r1,r2,out_prefix or sample,r1,out_prefix; loads index once)
    #[arg(long = "batch")]
    pub batch: Option<PathBuf>,

    /// Output path for cohort-wide QC table in --batch mode (default: <manifest_dir>/cohort_qc.tsv)
    #[arg(long = "qc-out")]
    pub qc_out: Option<PathBuf>,

    /// Library strandness: omit for unstranded, `--stranded` / `--stranded fr` for FR,
    /// `--stranded rf` (or `--stranded-reverse`) for RF / TruSeq dUTP, or `--stranded auto` to auto-detect
    #[arg(
        long = "stranded",
        num_args = 0..=1,
        default_missing_value = "fr",
        conflicts_with = "stranded_reverse"
    )]
    pub stranded: Option<String>,

    /// Reverse-stranded library (RF / Illumina TruSeq dUTP: R1 antisense, R2 sense)
    #[arg(long = "stranded-reverse", conflicts_with = "stranded")]
    pub stranded_reverse: bool,

    /// Paired reads are on the same strand (fwd/fwd or rev/rev instead of fwd/rev)
    #[arg(long = "pair-same-strand")]
    pub pair_same_strand: bool,

    /// Enable unified 5'-hexamer + 20-bin fragment GC bias correction (feeds into both TPM and PSI)
    #[arg(long = "biascorrect")]
    pub biascorrect: bool,

    /// Enable circular back-splicing (`BS`) detection and quantification
    #[arg(long = "circ")]
    pub circ: bool,

    /// Enable PAS-anchored Alternative Polyadenylation (APA) quantification (emits `<out>.apa.gz`)
    #[arg(long = "apa")]
    pub apa: bool,

    /// Curated PAS cleavage-site BED file (PolyASite 2.0 / PolyA_DB / BED3–12; plain or .gz; implies --apa)
    #[arg(long = "pas")]
    pub pas: Option<PathBuf>,

    /// Minimum spacing (bp) between clustered PAS sites for APA quantification (default 100)
    #[arg(long = "pas-min-sep", default_value_t = 100)]
    pub pas_min_sep: u32,

    /// Minimum BED column-5 score required to retain an external --pas site (default 0.0 = keep all)
    #[arg(long = "pas-min-score", default_value_t = 0.0)]
    pub pas_min_score: f64,

    /// Disable genomic downstream A-rich internal-priming tract masking for proximal PAS sites
    #[arg(long = "no-apa-priming-mask")]
    pub no_apa_priming_mask: bool,

    /// Stream SAM alignments to stdout
    #[arg(long = "sam")]
    pub sam: bool,

    /// Force gzip decompression regardless of file extension
    #[arg(long = "force-gz")]
    pub force_gz: bool,

    /// Sparse Dirichlet prior alpha_0 for Stage 1 transcript VBEM (default 0.01)
    #[arg(long = "vb-prior", default_value_t = 0.01)]
    pub vb_prior: f64,

    /// Use standard MLE EM instead of Variational Bayes EM in Stage 1
    #[arg(long = "use-em")]
    pub use_em: bool,

    /// Optional sparse Dirichlet prior for complex (K_n >= 2) local PSI events
    #[arg(long = "complex-vb-prior")]
    pub complex_vb_prior: Option<f64>,

    /// Number of targeted two-block data-augmented Gibbs posterior draws for complex (K_n >= 2) events (0 = disable)
    #[arg(long = "gibbs-samples", default_value_t = 100)]
    pub gibbs_samples: usize,

    /// Deterministic RNG seed for per-event complex Gibbs sampling
    #[arg(long = "seed", default_value_t = 42)]
    pub seed: u64,

    /// Disable MAJIQ-style single-position PCR-stack soft-capping on novel/RI junctions
    #[arg(long = "no-stack-filter")]
    pub no_stack_filter: bool,

    /// Effective read cap applied when single-position PCR-stack soft-capping triggers
    #[arg(long = "stack-cap", default_value_t = 2.0)]
    pub stack_cap: f64,

    /// Maximum transcriptomic fragment length for concordant mate pairs
    #[arg(long = "max-frag-len", default_value_t = 2000)]
    pub max_frag_len: u32,

    /// Minimum alignment score fraction of read_len * match_score
    #[arg(short = 'S', long = "score-min", default_value_t = 0.65)]
    pub score_min: f32,
}

pub fn run(mut args: QuantArgs) -> Result<()> {
    // Preserve backward compatibility for bare `--stranded <R1> [R2]` (and `<R1> --stranded <R2>`)
    // while supporting `--stranded auto|fr|rf|unstranded` and rejecting unknown mode keywords.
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
        StrandMode::Unstranded
    };

    if args.batch.is_some() && (args.r1.is_some() || args.r2.is_some()) {
        return Err(LangurError::InvalidParam(
            "cannot combine --batch with positional <R1>/<R2> FASTQ arguments".into(),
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
    if !args.vb_prior.is_finite() || args.vb_prior < 0.0 {
        return Err(LangurError::InvalidParam(format!(
            "--vb-prior must be finite and >= 0, got {}",
            args.vb_prior
        )));
    }
    if let Some(p) = args.complex_vb_prior {
        if !p.is_finite() || p < 0.0 {
            return Err(LangurError::InvalidParam(format!(
                "--complex-vb-prior must be finite and >= 0, got {p}"
            )));
        }
    }
    if !args.stack_cap.is_finite() || args.stack_cap <= 0.0 {
        return Err(LangurError::InvalidParam(format!(
            "--stack-cap must be finite and > 0, got {}",
            args.stack_cap
        )));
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
    if args.pas_min_sep < 10 {
        return Err(LangurError::InvalidParam(format!(
            "--pas-min-sep must be >= 10, got {}",
            args.pas_min_sep
        )));
    }
    if !args.pas_min_score.is_finite() || args.pas_min_score < 0.0 {
        return Err(LangurError::InvalidParam(format!(
            "--pas-min-score must be finite and >= 0, got {}",
            args.pas_min_score
        )));
    }
    if let Some(ref pas_path) = args.pas {
        if !pas_path.exists() {
            return Err(LangurError::InvalidParam(format!(
                "--pas BED file not found: '{}'",
                pas_path.display()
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
        ..Default::default()
    };

    let vbem_cfg = VbemConfig {
        vb_prior: args.vb_prior,
        use_em: args.use_em,
        ..Default::default()
    };

    let event_cfg = EventConfig {
        allow_circ: args.circ,
        stack_filter: !args.no_stack_filter,
        stack_cap_reads: args.stack_cap,
        complex_vb_prior: args.complex_vb_prior,
        gibbs_samples: args.gibbs_samples,
        gibbs_seed: args.seed,
        ..Default::default()
    };

    let apa_cfg = ApaConfig {
        enabled: args.apa || args.pas.is_some(),
        pas_bed: args.pas.clone(),
        min_sep_bp: args.pas_min_sep,
        min_pas_score: args.pas_min_score,
        priming_mask: !args.no_apa_priming_mask,
        seed: args.seed,
        ..Default::default()
    };

    let base_cfg = QuantConfig {
        r1: args.r1.clone().unwrap_or_default(),
        r2: args.r2.clone(),
        out_prefix: args.out.clone(),
        index_label: idx_path.display().to_string(),
        force_gz: args.force_gz,
        bias_correct: args.biascorrect,
        emit_sam: args.sam,
        align: align_cfg,
        vbem: vbem_cfg,
        events: event_cfg,
        apa: apa_cfg,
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

    if args.r1.is_none() {
        return Err(LangurError::InvalidParam(
            "must provide input FASTQ (<R1> [R2]) or --batch <manifest.csv>".into(),
        ));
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
