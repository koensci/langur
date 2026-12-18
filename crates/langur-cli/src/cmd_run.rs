use crate::cmd_annotate::{self, AnnotateArgs};
use crate::cmd_delta::{self, DeltaArgs};
use crate::cmd_index::{self, IndexArgs};
use crate::cmd_report::{self, ReportArgs};
use clap::Args;
use langur_core::align::{AlignConfig, StrandMode};
use langur_core::delta::parse_formula_terms;
use langur_core::discover::{
    discover_novel_features, parse_discover_manifest, write_discovered_pas_bed,
    write_discovered_sj_tsv, DiscoverConfig,
};
use langur_core::events::EventConfig;
use langur_core::index::MmapIndex;
use langur_core::io::{quantify_batch_manifest_with_qc, QuantConfig};
use langur_core::quant::{ApaConfig, VbemConfig};
use langur_core::{LangurError, Result};
use std::path::PathBuf;
use std::time::Instant;

#[derive(Args)]
pub struct RunArgs {
    /// Sample sheet CSV/TSV (`sample,r1[,r2],<covariates...>`; `out_prefix` column optional)
    #[arg(long = "samples", help_heading = "Inputs & Outputs")]
    pub samples: PathBuf,

    /// DESeq2-style model formula (e.g. "~ condition" or "~ batch + condition")
    #[arg(short = 'f', long = "formula", help_heading = "Inputs & Outputs")]
    pub formula: String,

    /// Term or contrast to test (e.g. "condition:KD_vs_Ctrl"; defaults to last formula term)
    #[arg(long = "test", default_value = "", help_heading = "Inputs & Outputs")]
    pub test: String,

    /// Output directory for all pipeline stages (index, discover, quant, delta, report)
    #[arg(short = 'o', long = "out-dir", default_value = "./langur_run", help_heading = "Inputs & Outputs")]
    pub out_dir: PathBuf,

    /// Existing .lidx splice-graph index (skips base index build when provided)
    #[arg(short = 'x', long = "index", help_heading = "Reference")]
    pub index: Option<PathBuf>,

    /// Reference genome FASTA (.fa, .fa.gz; required if building index, --discover, or ORF/NMD annotation)
    #[arg(long = "fasta", help_heading = "Reference")]
    pub fasta: Option<PathBuf>,

    /// Reference gene annotation GTF (.gtf, .gtf.gz; required if building index, --discover, or ORF/NMD annotation)
    #[arg(long = "gtf", help_heading = "Reference")]
    pub gtf: Option<PathBuf>,

    /// Disable genomic decoy indexing when building an index
    #[arg(long = "no-decoys", help_heading = "Reference")]
    pub no_decoys: bool,

    /// Discover novel/cryptic splice junctions (and de novo PAS if --pas omitted) and augment index before quant
    #[arg(long = "discover", help_heading = "Discovery & Modalities")]
    pub discover: bool,

    /// Minimum aggregated supporting reads for --discover
    #[arg(long = "discover-min-reads", default_value_t = 3, help_heading = "Discovery & Modalities")]
    pub discover_min_reads: u32,

    /// Minimum distinct samples independently supporting a novel junction/PAS in --discover
    #[arg(long = "discover-min-samples", default_value_t = 2, help_heading = "Discovery & Modalities")]
    pub discover_min_samples: usize,

    /// Minimum depth-invariant anchor junction fraction in --discover (default: 0.0 = disabled)
    #[arg(long = "discover-min-frac", default_value_t = 0.0, help_heading = "Discovery & Modalities")]
    pub discover_min_frac: f64,

    /// Curated PAS cleavage-site BED file (PolyASite 2.0 / PolyA_DB; plain or .gz)
    #[arg(long = "pas", conflicts_with = "no_apa", help_heading = "Discovery & Modalities")]
    pub pas: Option<PathBuf>,

    /// Minimum BED col-5 score floor for --pas sites (weighted BEDs also apply adaptive pruning)
    #[arg(long = "pas-min-score", default_value_t = 0.0, help_heading = "Discovery & Modalities")]
    pub pas_min_score: f64,

    /// Opt-in gene-selective GTF fallback for genes with 0 passing --pas / discovered BED hits (requires --pas or --discover)
    #[arg(long = "pas-merge-gtf", conflicts_with = "no_apa", help_heading = "Discovery & Modalities")]
    pub pas_merge_gtf: bool,

    /// Enable circular back-splicing (`BS`) quantification and differential testing
    #[arg(long = "circ", help_heading = "Discovery & Modalities")]
    pub circ: bool,

    /// Disable Alternative Polyadenylation (APA) quantification and differential testing
    #[arg(long = "no-apa", conflicts_with = "pas", help_heading = "Discovery & Modalities")]
    pub no_apa: bool,

    /// Disable 5'-hexamer + fragment GC bias correction during quantification
    #[arg(long = "no-biascorrect", help_heading = "Discovery & Modalities")]
    pub no_biascorrect: bool,

    /// Library strandedness: auto (default), fr, rf, or unstranded
    #[arg(long = "stranded", default_value = "auto", help_heading = "Library & Report")]
    pub stranded: String,

    /// Paired reads are on the same strand (fwd/fwd or rev/rev instead of fwd/rev)
    #[arg(long = "pair-same-strand", help_heading = "Library & Report")]
    pub pair_same_strand: bool,

    /// Force gzip decompression for FASTQ inputs regardless of file extension
    #[arg(long = "force-gz", help_heading = "Library & Report")]
    pub force_gz: bool,

    /// Disable automatic Wave-0 3'-adapter / poly-G detection and deferred soft-clip rescue (enabled by default)
    #[arg(long = "no-adapter-rescue", help_heading = "Library & Report")]
    pub no_adapter_rescue: bool,

    /// Skip generating the interactive Marimo report (<out-dir>/langur_report.py)
    #[arg(long = "no-report", help_heading = "Library & Report")]
    pub no_report: bool,

    /// Custom title for the generated Marimo report
    #[arg(long = "title", help_heading = "Library & Report")]
    pub title: Option<String>,
}

fn resolve_lidx_path(path: &std::path::Path) -> PathBuf {
    let s = path.to_string_lossy();
    if s.ends_with(".lidx") || s.ends_with(".w3idx") || path.exists() {
        path.to_path_buf()
    } else {
        PathBuf::from(format!("{s}.lidx"))
    }
}

pub fn run(args: RunArgs) -> Result<()> {
    let t0 = Instant::now();

    // --- Upfront validation ---
    if !args.samples.is_file() {
        return Err(LangurError::InvalidParam(format!(
            "--samples file not found: '{}'",
            args.samples.display()
        )));
    }
    parse_formula_terms(&args.formula)?;

    let strand_mode = StrandMode::parse_keyword(&args.stranded).ok_or_else(|| {
        LangurError::InvalidParam(format!(
            "unknown --stranded mode '{}' (expected auto, fr, rf, or unstranded)",
            args.stranded
        ))
    })?;

    if !args.discover_min_frac.is_finite()
        || args.discover_min_frac < 0.0
        || args.discover_min_frac >= 1.0
    {
        return Err(LangurError::InvalidParam(format!(
            "--discover-min-frac must be finite and in [0.0, 1.0), got {}",
            args.discover_min_frac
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
    if args.index.is_none() && (args.fasta.is_none() || args.gtf.is_none()) {
        return Err(LangurError::InvalidParam(
            "must provide either -x/--index <file.lidx> OR both --fasta and --gtf".into(),
        ));
    }
    if args.discover && (args.fasta.is_none() || args.gtf.is_none()) {
        return Err(LangurError::InvalidParam(
            "--discover requires both --fasta and --gtf (for splice verification and augmented index rebuild)"
                .into(),
        ));
    }
    if let Some(ref fa) = args.fasta {
        if !fa.is_file() {
            return Err(LangurError::InvalidParam(format!(
                "--fasta file not found: '{}'",
                fa.display()
            )));
        }
    }
    if let Some(ref gtf) = args.gtf {
        if !gtf.is_file() {
            return Err(LangurError::InvalidParam(format!(
                "--gtf file not found: '{}'",
                gtf.display()
            )));
        }
    }

    let existing_idx = match args.index {
        Some(ref p) => {
            let resolved = resolve_lidx_path(p);
            if !resolved.is_file() {
                return Err(LangurError::InvalidParam(format!(
                    "-x/--index file not found: '{}'",
                    resolved.display()
                )));
            }
            Some(resolved)
        }
        None => None,
    };

    std::fs::create_dir_all(&args.out_dir).map_err(|source| LangurError::IoPath {
        path: args.out_dir.clone(),
        source,
    })?;

    let will_annotate = args.fasta.is_some() && args.gtf.is_some();
    let total_steps = 1usize // base index
        + usize::from(args.discover)
        + 1 // quant
        + 1 // delta
        + usize::from(will_annotate)
        + usize::from(!args.no_report);
    let mut step = 0usize;

    // --- Stage 1: Base Index ---
    step += 1;
    let base_idx_path = if let Some(idx_p) = existing_idx {
        eprintln!(
            "=== [{step}/{total_steps}] Index: reusing {} ===",
            idx_p.display()
        );
        idx_p
    } else {
        let index_dir = args.out_dir.join("index");
        std::fs::create_dir_all(&index_dir).map_err(|source| LangurError::IoPath {
            path: index_dir.clone(),
            source,
        })?;
        let idx_prefix = index_dir.join("langur");
        eprintln!(
            "=== [{step}/{total_steps}] Index: building {}.lidx ===",
            idx_prefix.display()
        );
        cmd_index::run(IndexArgs {
            fasta: args.fasta.clone().expect("validated above"),
            gtf: args.gtf.clone().expect("validated above"),
            index: idx_prefix.clone(),
            kmer: 17,
            window: 8,
            no_decoys: args.no_decoys,
            decoys: None,
            augment_from: None,
            basic_or_ss_only: false,
            suppress_low_tsl: false,
            sj: Vec::new(),
            sj_min_reads: 1,
            sj_min_frac: 0.0,
            sj_both_novel: false,
            sj_format: "auto".to_owned(),
            pas: None,
            pas_min_score: 0.0,
            bam: None,
            bam_min_reads: 1,
            bam_both_novel: false,
        })?;
        index_dir.join("langur.lidx")
    };

    if args.pas_merge_gtf && args.pas.is_none() && !args.discover {
        return Err(LangurError::InvalidParam(
            "--pas-merge-gtf requires --pas or --discover".into(),
        ));
    }

    // --- Stage 2: Optional De Novo Discovery + Index Augmentation ---
    let mut active_idx_path = base_idx_path.clone();
    let mut active_pas_bed = args.pas.clone();
    let merge_gtf_pas = args.pas_merge_gtf;

    if args.discover {
        step += 1;
        eprintln!("=== [{step}/{total_steps}] Discover: scanning FASTQs for novel junctions ===");
        let discover_dir = args.out_dir.join("discover");
        std::fs::create_dir_all(&discover_dir).map_err(|source| LangurError::IoPath {
            path: discover_dir.clone(),
            source,
        })?;

        let discover_samples = parse_discover_manifest(&args.samples)?;
        let eff_min_samples = args.discover_min_samples.min(discover_samples.len()).max(1);
        if eff_min_samples < args.discover_min_samples {
            eprintln!(
                "  note: clamping --discover-min-samples from {} to {} (cohort size)",
                args.discover_min_samples, eff_min_samples
            );
        }
        let want_pas = args.pas.is_none() && !args.no_apa;
        let dcfg = DiscoverConfig {
            min_reads: args.discover_min_reads,
            min_frac: args.discover_min_frac,
            min_samples: eff_min_samples,
            discover_pas: want_pas,
            strand_mode,
            pair_is_rc: !args.pair_same_strand,
            force_gz: args.force_gz,
            adapter_rescue: !args.no_adapter_rescue,
            ..Default::default()
        };
        dcfg.validate()?;

        let fasta = args.fasta.as_ref().expect("validated above");
        let gtf = args.gtf.as_ref().expect("validated above");
        let ((jncs, pas_sites, dsum), base_k, base_w) = {
            let idx = MmapIndex::open_no_decoys(&base_idx_path)?;
            let bk = idx.header().minimizer_k as usize;
            let bw = idx.header().minimizer_w as usize;
            (discover_novel_features(&idx, fasta, &discover_samples, &dcfg)?, bk, bw)
        };

        let sj_out = discover_dir.join("discovered.sj.tsv");
        write_discovered_sj_tsv(&sj_out, &jncs)?;
        eprintln!(
            "  discovered {} novel canonical junctions -> {}",
            dsum.novel_junctions,
            sj_out.display()
        );

        if want_pas {
            let pas_out = discover_dir.join("discovered.pas.bed");
            write_discovered_pas_bed(&pas_out, &pas_sites)?;
            eprintln!(
                "  discovered {} de novo PAS clusters -> {}",
                dsum.pas_sites,
                pas_out.display()
            );
            if dsum.pas_sites > 0 {
                active_pas_bed = Some(pas_out);
            }
        }
        // Release discovery results before rebuilding the augmented index.
        drop(jncs);
        drop(pas_sites);

        if dsum.novel_junctions > 0 {
            let index_dir = args.out_dir.join("index");
            std::fs::create_dir_all(&index_dir).map_err(|source| LangurError::IoPath {
                path: index_dir.clone(),
                source,
            })?;
            let aug_prefix = index_dir.join("langur_aug");
            eprintln!(
                "  rebuilding augmented index with discovered junctions -> {}.lidx",
                aug_prefix.display()
            );
            cmd_index::run(IndexArgs {
                fasta: fasta.clone(),
                gtf: gtf.clone(),
                index: aug_prefix,
                kmer: base_k,
                window: base_w,
                no_decoys: args.no_decoys,
                decoys: None,
                augment_from: if args.no_decoys {
                    None
                } else {
                    Some(base_idx_path.clone())
                },
                basic_or_ss_only: false,
                suppress_low_tsl: false,
                sj: vec![sj_out],
                sj_min_reads: 1,
                sj_min_frac: 0.0,
                sj_both_novel: false,
                sj_format: "auto".to_owned(),
                pas: active_pas_bed.clone(),
                pas_min_score: args.pas_min_score,
                bam: None,
                bam_min_reads: 1,
                bam_both_novel: false,
            })?;
            active_idx_path = index_dir.join("langur_aug.lidx");
        }
    }

    // --- Stage 3: Batch Quantification ---
    step += 1;
    let quant_dir = args.out_dir.join("quant");
    std::fs::create_dir_all(&quant_dir).map_err(|source| LangurError::IoPath {
        path: quant_dir.clone(),
        source,
    })?;
    let qc_path = quant_dir.join("cohort_qc.tsv");
    eprintln!(
        "=== [{step}/{total_steps}] Quant: quantifying cohort -> {} ===",
        quant_dir.display()
    );
    {
        let idx = MmapIndex::open(&active_idx_path)?;
        let base_cfg = QuantConfig {
            r1: PathBuf::new(),
            r2: None,
            out_prefix: quant_dir.clone(),
            index_label: active_idx_path.display().to_string(),
            force_gz: args.force_gz,
            bias_correct: !args.no_biascorrect,
            emit_sam: false,
            align: AlignConfig {
                strand_mode,
                allow_circ: args.circ,
                pair_is_rc: !args.pair_same_strand,
                adapter_rescue: !args.no_adapter_rescue,
                ..Default::default()
            },
            vbem: VbemConfig::default(),
            events: EventConfig {
                allow_circ: args.circ,
                ..Default::default()
            },
            apa: ApaConfig {
                enabled: !args.no_apa,
                pas_bed: active_pas_bed,
                min_pas_score: args.pas_min_score,
                merge_gtf_pas,
                ..Default::default()
            },
            ..Default::default()
        };
        let (results, written_qc) =
            quantify_batch_manifest_with_qc(&idx, &args.samples, &base_cfg, Some(&qc_path))?;
        eprintln!(
            "  quantified {} samples (cohort QC -> {})",
            results.len(),
            written_qc.display()
        );
    }

    // --- Stage 4: Multi-Modal Differential Analysis ---
    step += 1;
    let delta_dir = args.out_dir.join("delta");
    std::fs::create_dir_all(&delta_dir).map_err(|source| LangurError::IoPath {
        path: delta_dir.clone(),
        source,
    })?;
    let delta_prefix = delta_dir.join("langur");
    let manifest_path = delta_dir.join("langur.manifest.json");
    eprintln!(
        "=== [{step}/{total_steps}] Delta: running multi-modal GLM ('{}') ===",
        args.formula
    );
    cmd_delta::run(DeltaArgs {
        design: Some(qc_path.clone()),
        formula: Some(args.formula),
        test: args.test,
        file_col: None,
        a: None,
        b: None,
        directory: PathBuf::from("."),
        index: Some(active_idx_path),
        qc: None,
        out: delta_prefix,
        all: false,
        dge: true,
        dge_only: false,
        apa: !args.no_apa,
        apa_only: false,
        gene_summary: true,
        eb_posterior: true,
        include_circ: args.circ,
        include_utr: false,
        min_reads: 5,
        min_samples: 1,
        dge_min_count: 10.0,
        apa_min_reads: 20,
        delta_thresh: 0.10,
        lfc_thresh: 0.5,
    })?;

    // --- Stage 5: Optional ORF/NMD Consequence Annotation ---
    let annotated_path = delta_dir.join("langur.annotated.diff.gz");
    if will_annotate {
        step += 1;
        eprintln!(
            "=== [{step}/{total_steps}] Annotate: ORF/frameshift/NMD-PTC consequences ==="
        );
        let dge_sibling = Some(delta_dir.join("langur.dge.diff.gz")).filter(|p| p.is_file());
        cmd_annotate::run(AnnotateArgs {
            gtf: args.gtf.expect("checked above"),
            fasta: args.fasta.expect("checked above"),
            input: manifest_path.clone(),
            out: annotated_path.clone(),
            ejc_dist: 50,
            dge: dge_sibling,
            fdr_cut: 0.05,
            dpsi_cut: 0.10,
            lfc_cut: 0.50,
        })?;
    } else {
        eprintln!("  note: skipping ORF/NMD annotation (pass --gtf and --fasta to enable)");
    }

    // --- Stage 6: Optional Marimo Interactive Report ---
    let report_path = args.out_dir.join("langur_report.py");
    if !args.no_report {
        step += 1;
        eprintln!(
            "=== [{step}/{total_steps}] Report: generating {} ===",
            report_path.display()
        );
        cmd_report::run(ReportArgs {
            manifest: manifest_path.clone(),
            out: report_path.clone(),
            title: args.title,
            no_pep723: false,
        })?;
    }

    eprintln!(
        "\nlangur run completed in {:.2}s:\n  cohort QC : {}\n  manifest  : {}",
        t0.elapsed().as_secs_f64(),
        qc_path.display(),
        manifest_path.display(),
    );
    if will_annotate {
        eprintln!("  annotated : {}", annotated_path.display());
    }
    if !args.no_report {
        eprintln!(
            "  report    : {}  (open with: uvx marimo edit --sandbox {})",
            report_path.display(),
            report_path.display()
        );
    }

    Ok(())
}
