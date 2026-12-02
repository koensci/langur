//! Covariate-aware Beta-Binomial GLM differential splicing engine (`langur delta`):
//! 3-pass Cox-Reid Adjusted Profile Likelihood + Empirical Bayes dispersion shrinkage,
//! Smyth finite-df log-chi2 median bias correction, finite-sample F-LRT, BH FDR,
//! DESeq2-style formula parser, per-event pivoted-QR collinearity handling, and
//! inferential variance (`Inf_Var`) propagation.

pub mod apa;
pub mod cohort;
pub mod design;
pub mod dge;
pub mod eb_posterior;
pub mod gene_summary;
pub mod glm;
pub mod manifest;
pub mod math;

pub use apa::{
    process_apa_files_glm, read_apa_cohort, resolve_apa_paths, try_resolve_apa_paths,
    write_apa_diff_gz, ApaDeltaOptions, ApaDeltaOutput, ApaMeta,
};
pub use cohort::{read_psi_cohort, CohortReadOptions, GlmEventData};
pub use design::{
    build_design_from_table, build_design_from_table_for_mode, build_design_from_table_with_exts,
    build_two_group_design, parse_formula_terms, resolve_glob_or_list,
    resolve_glob_or_list_with_suffix, DesignSpec,
};
pub use dge::{
    fit_dge_cohort, process_dge_files_glm, process_dge_files_glm_with_names,
    read_gene_tpm_cohort, resolve_gene_tpm_paths, write_dge_diff_gz,
    write_dge_diff_gz_with_names, DgeCohortData, DgeOptions, DgePriorSummary, DgeResult,
    NbDispersionTrend,
};
pub use eb_posterior::{
    compute_eb_posteriors, compute_eb_posteriors_unbounded, EbEffectPrior, EbPosteriorResult,
};
pub use gene_summary::{
    compute_gene_summaries, simes_pvalue, write_gene_summary_gz, write_gene_summary_gz_full,
    write_gene_summary_gz_with_dge, GeneDiffSummary,
};
pub use glm::{
    fit_glm_cohort, output_diff_glm, output_diff_glm_with_posteriors, process_psi_files_glm,
    process_psi_files_glm_full, process_psi_files_glm_with_dge, EbPriorSummary, GlmOptions,
    GlmResult,
};
pub use manifest::{
    relative_path_string, resolve_manifest_member, strip_delta_output_suffix, DeltaManifest,
    ManifestDesign, ManifestFiles, ManifestModalities, ManifestSample, ManifestSummary,
    MANIFEST_SCHEMA_VERSION,
};
pub use math::{
    bb_cox_reid_apl, bb_loglik, bh_fdr, fit_bb_beta, logistic, logit, trigamma, Matrix,
};
