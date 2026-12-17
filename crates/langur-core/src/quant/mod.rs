//! Quantification engine: deterministic sparse sharding, empirical fragment-length
//! modeling, unified 5'-hexamer + 20-bin GC bias (2-pass feedback), Union-Find
//! connected-component transcript VBEM + SQUAREM, and Stage 1 -> Stage 2 routing.

pub mod apa;
pub mod bias;
pub mod fld;
pub mod forensic;
pub mod qc;
pub mod shard;
pub mod vbem;

pub use apa::{
    build_apa_eff_len_matrix, build_apa_eff_len_matrix_with_bias, build_apa_index,
    is_internal_priming_tract, quantify_all_apa, record_paired_apa, record_single_apa,
    solve_apa_em, write_apa_gz, write_apa_gz_with_compression, ApaBlock, ApaConfig, ApaEndProfile,
    ApaEndProfileAccum, ApaGene,
    ApaHexamerStrand, ApaIndex, ApaQuantRow, ApaType,
};
pub use bias::{BiasAccum, BiasModel, FeatureBias, GcArena, GcSlot};
pub use fld::{FragLenAccum, FragLenDist};
pub use forensic::{
    write_sample_qc_tsv, AnnFingerprintPanel, ForensicAccum, ForensicDb, ForensicQcSummary,
    FpSiteLookup,
};
pub use qc::{
    classify_apa_viable, classify_inferred_sex, classify_inferred_sex_with_floors,
    compute_binary_ce_frac, compute_junction_complexity, compute_sample_qc,
    compute_sample_qc_precomputed, compute_sample_qc_with_jnc_complexity, sanitize_tsv_cell,
    write_cohort_qc_tsv, ApaQcSignal, CohortQcRow, SampleQcMetrics, FORENSIC_QC_HEADERS,
    RESERVED_QC_HEADERS,
};
pub use shard::{
    JunctionStats, MultiAlignCandidate, MultiCandView, MultiGroupKey, PosArena, PosSlice, PosSlot,
    PrimerCount, QuantShard, SampleCounts, SampleMapStats,
};
pub use vbem::{
    route_multimappers_to_stage2, route_multimappers_to_stage2_owned, solve_cc_vbem, VbemConfig,
    VbemResult,
};
pub(crate) use vbem::{VbemCcGraph, WeightedEc};
