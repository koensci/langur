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
}

pub fn run(args: AnnotateArgs) -> Result<()> {
    let t0 = Instant::now();
    let cfg = AnnotateConfig {
        ejc_dist: args.ejc_dist,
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
        "  CDS: {} (NMD_on_Inclusion={}, NMD_on_Exclusion={}, PTC_Both={}, In-frame_CDS={}, Frameshift_NoNMD={}, Start_or_Stop_Altered={}) | UTR_Only={} | Non-coding={} | Circular_RNA={} | NA={}",
        sum.annotated_coding,
        sum.nmd_on_inclusion,
        sum.nmd_on_exclusion,
        sum.ptc_both,
        sum.in_frame_cds,
        sum.frameshift_no_nmd,
        sum.start_or_stop_altered,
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
