use clap::Args;
use langur_core::annotate::{annotate_diff_file, AnnotateConfig};
use langur_core::Result;
use std::path::PathBuf;
use std::time::Instant;

#[derive(Args)]
pub struct AnnotateArgs {
    /// Reference annotation GTF file (plain or .gtf.gz) containing exon and CDS features
    #[arg(short = 'g', long = "gtf")]
    pub gtf: PathBuf,

    /// Reference genome FASTA file (plain or .fa.gz) matching the GTF
    #[arg(short = 'f', long = "fasta")]
    pub fasta: PathBuf,

    /// Input differential splicing table (<out>.diff.gz) or Langur manifest (<out>.manifest.json)
    #[arg(short = 'i', long = "input")]
    pub input: PathBuf,

    /// Output annotated differential table (e.g. <out>.annotated.diff.gz; gzipped if ending in .gz)
    #[arg(short = 'o', long = "out")]
    pub out: PathBuf,

    /// Distance threshold (nt) upstream of the last exon-exon junction (dist > ejc_dist triggers NMD/PTC)
    #[arg(long = "ejc-dist", default_value_t = 50)]
    pub ejc_dist: usize,

    /// Optional sibling differential gene expression table (<out>.dge.diff.gz) to append
    /// DGE_Log2FC, DGE_Pvalue, DGE_FDR, and event-level Splicing × DGE Mechanism_Tag columns
    #[arg(long = "dge")]
    pub dge: Option<PathBuf>,

    /// FDR significance threshold used for Mechanism_Tag when --dge is provided (default: 0.05)
    #[arg(long = "fdr-cut", default_value_t = 0.05)]
    pub fdr_cut: f64,

    /// Minimum |DeltaPsi| threshold for 2-group splicing significance in Mechanism_Tag (default: 0.10)
    #[arg(long = "dpsi-cut", default_value_t = 0.10)]
    pub dpsi_cut: f64,

    /// Minimum |Log2FC| threshold for non-NMD/non-IPA DGE significance in Mechanism_Tag (default: 0.50)
    #[arg(long = "lfc-cut", default_value_t = 0.50)]
    pub lfc_cut: f64,
}

pub fn run(args: AnnotateArgs) -> Result<()> {
    let t0 = Instant::now();
    let cfg = AnnotateConfig {
        ejc_dist: args.ejc_dist,
        dge_path: args.dge,
        fdr_cut: args.fdr_cut,
        dpsi_cut: args.dpsi_cut,
        lfc_cut: args.lfc_cut,
    };
    cfg.validate()?;

    let sum = annotate_diff_file(&args.gtf, &args.fasta, &args.input, &args.out, &cfg)?;

    eprintln!(
        "langur annotate: {} events annotated in {:.2}s -> {}",
        sum.total_events,
        t0.elapsed().as_secs_f64(),
        args.out.display()
    );
    eprintln!(
        "  CDS: {} (NMD_on_Inclusion={}, NMD_on_Exclusion={}, PTC_Both={}, In-frame_CDS={}, Frameshift_NoNMD={}, Start_or_Stop_Altered={}) | 3UTR_NMD: inc={}, exc={} | UTR_Only={} | Non-coding={} | Circular_RNA={} | NA={}",
        sum.annotated_coding,
        sum.nmd_on_inclusion,
        sum.nmd_on_exclusion,
        sum.ptc_both,
        sum.in_frame_cds,
        sum.frameshift_no_nmd,
        sum.start_or_stop_altered,
        sum.utr3_nmd_inc,
        sum.utr3_nmd_exc,
        sum.utr_only,
        sum.non_coding,
        sum.circular_rna,
        sum.unannotated_na
    );
    if let Some(ref mpath) = sum.updated_manifest {
        eprintln!("  updated manifest: {}", mpath.display());
    }
    Ok(())
}
