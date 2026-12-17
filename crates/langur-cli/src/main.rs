#![forbid(unsafe_code)]

mod cmd_annotate;
mod cmd_cohort_qc;
mod cmd_delta;
mod cmd_discover;
mod cmd_index;
mod cmd_inspect;
mod cmd_qc;
mod cmd_quant;
mod cmd_report;
mod cmd_run;

use clap::{Parser, Subcommand};
use std::process::ExitCode;

#[derive(Parser)]
#[command(
    name = "langur",
    version,
    about = "Langur — fast, statistically calibrated RNA-seq splicing, DGE, and APA analysis engine"
)]
struct Cli {
    /// Number of worker threads (default: all logical cores)
    #[arg(short = 't', long = "threads", global = true)]
    threads: Option<usize>,

    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// Run the complete end-to-end RNA-seq pipeline (index -> [discover] -> quant -> delta -> annotate -> report)
    Run(cmd_run::RunArgs),

    /// Build a zero-copy mmap-able splice-graph + minimizer + selective-decoy index (.lidx)
    Index(cmd_index::IndexArgs),

    /// Inspect metadata, magic header, section layout, and load latency of a .lidx index
    Inspect(cmd_inspect::InspectArgs),

    /// Quantify single-end or paired-end FASTQ reads against a .lidx index
    Quant(cmd_quant::QuantArgs),

    /// De novo cryptic-exon, novel splice-junction, and poly(A)-site discovery without STAR or BAMs
    Discover(cmd_discover::DiscoverArgs),

    /// Differential splicing, gene expression (NB-QLF), and alternative polyadenylation (BB-QLF) analysis
    Delta(cmd_delta::DeltaArgs),

    /// Biological consequence annotation (ORF, frameshift, 50-nt EJC NMD-PTC) for differential splicing events
    Annotate(cmd_annotate::AnnotateArgs),

    /// Generate a self-contained PEP 723 Marimo reactive multi-modal report (.py) from <out>.manifest.json
    Report(cmd_report::ReportArgs),

    /// Fast, alignment-free, zero-index forensic QC on raw FASTQ/FASTA streams (cell-line auth, contamination, Mycoplasma/viral/vector screen, sex QC, and cohort-qc .fp_sites.tsv.gz)
    Qc(cmd_qc::QcArgs),

    /// Cross-assay cohort QC, pairwise donor-identity kinship, and sample-swap detection across .qc.tsv / .fp_sites.tsv.gz outputs
    CohortQc(cmd_cohort_qc::CohortQcArgs),
}

fn main() -> ExitCode {
    let cli = Cli::parse();

    if let Some(t) = cli.threads {
        if let Err(e) = rayon::ThreadPoolBuilder::new()
            .num_threads(t)
            .build_global()
        {
            eprintln!("warning: failed to configure thread pool ({e})");
        }
    }

    let res = match cli.command {
        Commands::Run(args) => cmd_run::run(args),
        Commands::Index(args) => cmd_index::run(args),
        Commands::Inspect(args) => cmd_inspect::run(args),
        Commands::Quant(args) => cmd_quant::run(args),
        Commands::Discover(args) => cmd_discover::run(args),
        Commands::Delta(args) => cmd_delta::run(args),
        Commands::Annotate(args) => cmd_annotate::run(args),
        Commands::Report(args) => cmd_report::run(args),
        Commands::Qc(args) => cmd_qc::run(args, cli.threads),
        Commands::CohortQc(args) => cmd_cohort_qc::run(args),
    };

    match res {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}
