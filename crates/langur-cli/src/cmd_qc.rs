use clap::Args;
use genomics_anno::ann::MmapAnn;
use genomics_core::types::MicrobialCategory;
use genomics_qc::fastq_qc::{
    scan_fastq_qc, write_fastq_qc_outputs, FastqQcConfig, FastqQcExternalPanels, FastqQcInput,
    QcAssayMode,
};
use genomics_qc::fingerprint::FingerprintPanel;
use genomics_qc::microbial::{MicrobialPanelView, MicrobialScreenIndex, MicrobialTaxonInfo};
use langur_core::quant::AnnFingerprintPanel;
use langur_core::{LangurError, Result};
use std::path::PathBuf;
use std::time::Instant;

#[derive(Args)]
pub struct QcArgs {
    /// Input R1 (or single-end / interleaved) FASTQ/FASTA file (.gz/BGZF or '-' for stdin)
    #[arg(short = '1', long = "r1", required = true)]
    pub r1: PathBuf,

    /// Optional input R2 FASTQ/FASTA file for paired-end libraries
    #[arg(short = '2', long = "r2", conflicts_with = "interleaved")]
    pub r2: Option<PathBuf>,

    /// Treat -1/--r1 as an interleaved paired-end stream
    #[arg(long = "interleaved", default_value_t = false)]
    pub interleaved: bool,

    /// Optional .gann / .lann companion annotation DB (built-in DepMap + Mycoplasma/viral/vector panels used when omitted)
    #[arg(short = 'd', long = "db")]
    pub db: Option<PathBuf>,

    /// Output file prefix (writes <out>.qc.tsv, <out>.fp_sites.tsv.gz, <out>.fingerprint.tsv, <out>.microbial.tsv)
    #[arg(short = 'o', long = "out", required = true)]
    pub out: PathBuf,

    /// Sample name emitted in output tables (defaults to basename of -o/--out)
    #[arg(long = "sample-name")]
    pub sample_name: Option<String>,

    /// Maximum reads (SE) or read pairs (PE/interleaved) to scan (0 = unlimited)
    #[arg(long = "max-reads", default_value_t = 5_000_000)]
    pub max_reads: usize,

    /// Assay classification mode (auto, rna, or dna)
    #[arg(long = "assay", default_value = "auto")]
    pub assay: String,

    /// Minimum Phred base quality at the SNP base position (ignored for FASTA)
    #[arg(long = "min-bq", default_value_t = 20)]
    pub min_bq: u8,
}

pub fn run(args: QcArgs, threads: Option<usize>) -> Result<()> {
    let t0 = Instant::now();

    let assay = QcAssayMode::parse(&args.assay).ok_or_else(|| {
        LangurError::InvalidParam(format!(
            "invalid --assay {:?} (expected auto, rna, or dna)",
            args.assay
        ))
    })?;

    let sample_name = args.sample_name.unwrap_or_else(|| {
        args.out
            .file_name()
            .and_then(|s| s.to_str())
            .filter(|s| !s.is_empty())
            .unwrap_or("SAMPLE")
            .to_owned()
    });

    let input = if args.interleaved {
        FastqQcInput::Interleaved(args.r1)
    } else if let Some(r2) = args.r2 {
        FastqQcInput::PairedEnd { r1: args.r1, r2 }
    } else {
        FastqQcInput::SingleEnd(args.r1)
    };

    let cfg = FastqQcConfig {
        sample_name,
        max_reads: args.max_reads,
        threads: threads.unwrap_or(4).max(1),
        min_bq: args.min_bq,
        assay,
        ..FastqQcConfig::default()
    };

    let ann = match &args.db {
        Some(path) => Some(MmapAnn::open(path).map_err(|e| {
            LangurError::InvalidParam(format!("failed to open companion DB {}: {e}", path.display()))
        })?),
        None => None,
    };

    let fp_adapter = ann
        .as_ref()
        .filter(|a| a.has_cell_lines() && !a.fp_snps().is_empty())
        .map(AnnFingerprintPanel::new);

    let ext_micro = ann
        .as_ref()
        .filter(|a| a.has_microbial() && !a.microbial_kmers().is_empty())
        .map(|a| {
            let taxa: Vec<MicrobialTaxonInfo> = a
                .microbial_taxa()
                .iter()
                .map(|t| MicrobialTaxonInfo {
                    name: a.get_str(t.name).to_owned(),
                    accession: a.get_str(t.accession).to_owned(),
                    category: MicrobialCategory::from_u32(t.category),
                    indexed_kmers: t.indexed_kmers,
                })
                .collect();
            let view = MicrobialPanelView {
                k: a.microbial_k(),
                stride_shift: a.microbial_stride_shift(),
                taxa,
                kmers: a.microbial_kmers(),
            };
            MicrobialScreenIndex::new(Some(view), |_, _| None)
        });

    let fp_panel_ref: Option<&dyn FingerprintPanel> = fp_adapter
        .as_ref()
        .map(|a| a as &dyn FingerprintPanel);

    let panels = FastqQcExternalPanels {
        fp_panel: fp_panel_ref,
        microbial_index: ext_micro.as_ref(),
    };

    let report = scan_fastq_qc(&input, &cfg, panels)?;
    let paths = write_fastq_qc_outputs(&args.out, &report, fp_panel_ref)?;

    let top_match = report
        .fingerprint
        .top_matches
        .first()
        .map(|m| format!("{} (LOD={:.1})", m.name, m.lod_score))
        .unwrap_or_else(|| "None".to_owned());

    eprintln!(
        "langur qc: sample={} assay={} scanned={} fp_snps={} (mean_dp={:.1}) fp={} top={} contam={:.4}({}) sex={} myco={} vec={} micro={} elapsed={:.2}s -> {}",
        report.sample_name,
        report.assay_inferred.as_str(),
        report.reads_scanned,
        report.fp_covered_snps,
        report.fp_mean_dp,
        report.fingerprint.status.as_str(),
        top_match,
        report.fingerprint.ref_free_contam.estimated_alpha,
        report.contam_status,
        report.sex.inferred_sex,
        report.microbial.mycoplasma_status,
        report.vector_top_hit,
        report.microbial_top_hit,
        t0.elapsed().as_secs_f64(),
        paths.qc_tsv.display(),
    );

    Ok(())
}
