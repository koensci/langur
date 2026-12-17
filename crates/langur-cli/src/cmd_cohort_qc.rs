use clap::Args;
use genomics_qc::cohort::{run_cohort_qc, CohortQcConfig};
use langur_core::{LangurError, Result};
use std::path::PathBuf;
use std::time::Instant;

#[derive(Args)]
pub struct CohortQcArgs {
    /// Input directories, sample output prefixes, .qc.tsv / .fp_sites.tsv.gz files, or manifest files
    #[arg(short = 'i', long = "inputs", num_args = 1.., required = true)]
    pub inputs: Vec<PathBuf>,

    /// Output prefix for <out>.cohort_qc.tsv, <out>.cohort_kinship.tsv, and <out>.cohort_swaps.tsv
    #[arg(short = 'o', long = "out")]
    pub out: PathBuf,

    /// Minimum read depth per site from .fp_sites.tsv.gz to include in pairwise kinship
    #[arg(long = "kinship-min-dp", default_value_t = 10)]
    pub kinship_min_dp: u32,

    /// Minimum shared fingerprint sites required to classify a sample pair
    #[arg(long = "min-shared-sites", default_value_t = 15)]
    pub min_shared_sites: usize,
}

pub fn run(args: CohortQcArgs) -> Result<()> {
    if args.kinship_min_dp == 0 {
        return Err(LangurError::InvalidParam(
            "--kinship-min-dp must be >= 1".into(),
        ));
    }
    if args.min_shared_sites == 0 {
        return Err(LangurError::InvalidParam(
            "--min-shared-sites must be >= 1".into(),
        ));
    }

    let t0 = Instant::now();
    let cfg = CohortQcConfig {
        min_dp: args.kinship_min_dp,
        min_shared_sites: args.min_shared_sites,
        ..Default::default()
    };
    let stats = run_cohort_qc(&args.inputs, &args.out, &cfg)?;
    eprintln!(
        "langur cohort-qc: finished in {:.2}s — {} samples ({} with FP sites), {} pairs tested, {} same-donor, {} flagged swaps -> {}.cohort_{{qc,kinship,swaps}}.tsv",
        t0.elapsed().as_secs_f64(),
        stats.num_samples,
        stats.num_fp_samples,
        stats.num_pairs_tested,
        stats.num_same_donor_pairs,
        stats.num_flagged_swaps,
        args.out.display(),
    );
    Ok(())
}
