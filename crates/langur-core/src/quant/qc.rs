//! Lightweight, deterministic per-sample library QC metrics (`Decay_3p_5p`,
//! `Median_RI_Psi`, `Inferred_Sex`, `Strand_Sense_Pct`, `FLD_Mean`/`FLD_SD`)
//! and automatic cohort-wide `cohort_qc.tsv` emission for `langur quant --batch`.

use crate::align::{AdapterProfile, StrandMode};
use crate::error::{LangurError, Result};
use crate::events::EventRecord;
use crate::index::{MmapIndex, NodeRecord};
use crate::quant::fld::FragLenAccum;
use crate::quant::forensic::ForensicQcSummary;
use crate::quant::shard::{JunctionStats, SampleMapStats};
use crate::quant::vbem::VbemResult;
use rustc_hash::FxHashMap;
use std::fmt::Write as FmtWrite;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

/// Per-sample library QC summary emitted to `.map.gz` and aggregated in `cohort_qc.tsv`.
#[derive(Clone, Debug)]
pub struct SampleQcMetrics {
    pub resolved_strand: StrandMode,
    /// Percentage of uniquely mapped R1 reads/pairs on transcript sense strand (`0..=100`).
    pub strand_sense_pct: Option<f64>,
    pub fld_mean: Option<f64>,
    pub fld_sd: Option<f64>,
    /// Median 3'-quartile / 5'-quartile coverage ratio across expressed long (`>= 1,000 bp`) genes.
    /// `~1.0` indicates uniform coverage; `> 1.0` indicates 3'-biased / degraded RNA.
    pub decay_3p_5p: Option<f64>,
    /// Median `Psi` across quantified (`>= 10` total reads) retained-intron (`RI`) events.
    pub median_ri_psi: Option<f64>,
    /// Summed TPM of `XIST`/`Xist` marker gene(s) if present in the `.lidx` index.
    pub xist_tpm: Option<f64>,
    /// Summed TPM of non-PAR chrY MSY marker genes (`UTY`/`Uty`, `DDX3Y`/`Ddx3y`,
    /// `KDM5D`/`Kdm5d`, `RPS4Y1`, `EIF2S3Y`/`Eif2s3y`, `ZFY`/`Zfy1`/`Zfy2`, `USP9Y`/`Usp9y`,
    /// `EIF1AY`, `TXLNGY`, `TMSB4Y`, `NLGN4Y`) if present in the `.lidx` index.
    pub chry_tpm: Option<f64>,
    /// Inferred biological sex: `"F"`, `"M"`, `"Mixed"` (both `XIST` and chrY clearly expressed
    /// within the 5x ambiguity band, flagging cross-sex contamination or XXY), or `"NA"`
    /// (silenced/lost markers, low-level noise, or non-mammalian index).
    pub inferred_sex: &'static str,
    /// Percentage of Wave-0 probed reads/pairs exhibiting a known or auto-detected 3' adapter (`0..=100`).
    pub adapter_pct: Option<f64>,
    /// Percentage of Wave-0 probed reads/pairs exhibiting a 3' poly-G tail (`0..=100`).
    pub polyg_pct: Option<f64>,
    /// Total reads/pairs rescued via deferred verified 3' adapter/poly-G/dovetail rescue.
    pub adapter_rescued_reads: u64,
    /// Percentage of total reads/pairs rescued via deferred 3' adapter/poly-G/dovetail rescue (`0..=100`).
    pub adapter_rescued_pct: Option<f64>,
    /// Median normalized Shannon entropy of read start-overhang positions across qualifying
    /// (`raw_reads >= 20`, non-contiguous) splice junctions (`[0.0, 1.0]`). Low values flag
    /// PCR jackpotting in ultra-low-input / FFPE libraries without requiring a BAM.
    pub junction_start_entropy: Option<f64>,
    /// Median coupon-collector-normalized unique overhang ratio `D / [M * (1 - (1 - 1/M)^N)]`
    /// across qualifying (`raw_reads >= 20`, non-contiguous) splice junctions (`[0.0, 1.0]`).
    /// Stays `~1.0` across depths on complex libraries; collapses (`~0.05–0.30`) under PCR jackpotting.
    pub unique_start_ratio: Option<f64>,
    /// Fraction of quantified (`Total_Reads >= 20`) cassette-exon (`CE`) events with strictly
    /// binary PSI (`0.0` or `1.0`). Elevated together with low `Junction_Start_Entropy` in
    /// PCR-jackpotted FFPE biopsies.
    pub binary_ce_frac: Option<f64>,
    /// Whether the library has sufficient 3'-UTR coverage for reliable APA quantification:
    /// `"true"`, `"false"`, or `"NA"` (insufficient data). Flags exome-capture / 3'-depleted
    /// libraries while avoiding false warnings on mildly 5'-biased total RNA with strong 3'-UTR depth.
    pub apa_viable: &'static str,
    /// Opt-in forensic QC summary populated only when `langur quant -d/--db <file.gann>` is used.
    pub forensic: Option<ForensicQcSummary>,
}

impl Default for SampleQcMetrics {
    fn default() -> Self {
        Self {
            resolved_strand: StrandMode::Unstranded,
            strand_sense_pct: None,
            fld_mean: None,
            fld_sd: None,
            decay_3p_5p: None,
            median_ri_psi: None,
            xist_tpm: None,
            chry_tpm: None,
            inferred_sex: "NA",
            adapter_pct: None,
            polyg_pct: None,
            adapter_rescued_reads: 0,
            adapter_rescued_pct: None,
            junction_start_entropy: None,
            unique_start_ratio: None,
            binary_ce_frac: None,
            apa_viable: "NA",
            forensic: None,
        }
    }
}

/// Summary of 3'-UTR APA read coverage passed to [`compute_sample_qc`] when APA is enabled.
#[derive(Clone, Copy, Debug, Default)]
pub struct ApaQcSignal {
    /// Total multi-PAS APA genes present in the active `ApaIndex`.
    pub indexed_apa_genes: usize,
    /// Total single-PAS 3'-end calibration genes present in the active `ApaIndex`.
    pub indexed_cal_genes: usize,
    /// Multi-PAS APA genes reaching `>= 20` raw 3'-UTR reads (matching `delta --apa-min-reads`).
    pub apa_active_genes: usize,
    /// Total reads assigned to multi-PAS 3'-UTR segments (`apa_counts`).
    pub apa_utr_reads: f64,
    /// Total reads assigned to terminal 1 kb single-PAS 3'-UTR calibration bins (`apa_end_profile.total`).
    pub apa_end_reads: f64,
}

impl ApaQcSignal {
    /// Deterministically summarize `apa_counts` and `apa_end_profile.total` in O(#active segments).
    pub fn from_sample_counts(
        indexed_apa_genes: usize,
        indexed_cal_genes: usize,
        apa_counts: &FxHashMap<(u32, u8), f64>,
        apa_end_reads: f64,
    ) -> Self {
        let mut per_gene: FxHashMap<u32, f64> = FxHashMap::default();
        let mut apa_utr_reads = 0.0f64;
        for (&(apa_gid, _), &cnt) in apa_counts {
            if cnt.is_finite() && cnt > 0.0 {
                apa_utr_reads += cnt;
                *per_gene.entry(apa_gid).or_insert(0.0) += cnt;
            }
        }
        let apa_active_genes = per_gene.values().filter(|&&tot| tot >= 20.0).count();
        Self {
            indexed_apa_genes,
            indexed_cal_genes,
            apa_active_genes,
            apa_utr_reads,
            apa_end_reads: if apa_end_reads.is_finite() && apa_end_reads > 0.0 {
                apa_end_reads
            } else {
                0.0
            },
        }
    }
}

fn exact_median(mut vals: Vec<f64>) -> Option<f64> {
    if vals.is_empty() {
        return None;
    }
    vals.sort_by(f64::total_cmp);
    let n = vals.len();
    if n % 2 == 1 {
        Some(vals[n / 2])
    } else {
        Some(0.5 * (vals[n / 2 - 1] + vals[n / 2]))
    }
}

#[inline]
fn is_xist_symbol(name: &str) -> bool {
    name.eq_ignore_ascii_case("XIST")
}

#[inline]
fn is_chry_symbol(name: &str) -> bool {
    name.eq_ignore_ascii_case("UTY")
        || name.eq_ignore_ascii_case("DDX3Y")
        || name.eq_ignore_ascii_case("KDM5D")
        || name.eq_ignore_ascii_case("RPS4Y1")
        || name.eq_ignore_ascii_case("EIF2S3Y")
        || name.eq_ignore_ascii_case("ZFY")
        || name.eq_ignore_ascii_case("ZFY1")
        || name.eq_ignore_ascii_case("ZFY2")
        || name.eq_ignore_ascii_case("USP9Y")
        || name.eq_ignore_ascii_case("EIF1AY")
        || name.eq_ignore_ascii_case("TXLNGY")
        || name.eq_ignore_ascii_case("TMSB4Y")
        || name.eq_ignore_ascii_case("NLGN4Y")
}

/// Reserved column names emitted by `write_cohort_qc_tsv`; extra user metadata columns
/// from `--batch` manifests must not collide with these (case-insensitively).
pub const RESERVED_QC_HEADERS: &[&str] = &[
    "Sample",
    "Total_Reads",
    "Mapped_Pct",
    "Decoy_Filtered_Pct",
    "Resolved_Strand",
    "Strand_Sense_Pct",
    "FLD_Mean",
    "FLD_SD",
    "Decay_3p_5p",
    "Median_RI_Psi",
    "Inferred_Sex",
    "Adapter_Pct",
    "PolyG_Pct",
    "Adapter_Rescued_Pct",
    "Junction_Start_Entropy",
    "Unique_Start_Ratio",
    "Binary_CE_Frac",
    "APA_Viable",
    "Out_Prefix",
];

/// Additional forensic QC columns appended to `cohort_qc.tsv` in `--batch` mode when `-d/--db` is passed.
pub const FORENSIC_QC_HEADERS: &[&str] = &[
    "Contam_Alpha",
    "Contam_Status",
    "FP_Status",
    "FP_TopMatch",
    "Mycoplasma_Status",
    "Viral_Hits",
    "Cross_Species_Hits",
    "Vector_Hits",
];

#[inline]
fn nodes_contiguous_qc(prev: &NodeRecord, next: &NodeRecord, is_pos_strand: bool) -> bool {
    if is_pos_strand {
        prev.genomic_coord + prev.len == next.genomic_coord
    } else {
        next.genomic_coord + next.len == prev.genomic_coord
    }
}

/// Minimum raw read depth on a non-contiguous splice junction to contribute to complexity QC.
const QC_MIN_JNC_READS: u64 = 20;
/// Minimum total read depth on a `CE` event to contribute to `Binary_CE_Frac`.
const QC_MIN_CE_READS: f64 = 20.0;

/// Compute depth-invariant BAM-free splice-junction complexity metrics:
/// `(Junction_Start_Entropy, Unique_Start_Ratio)` across all non-contiguous linear splice
/// junctions with `raw_reads >= 20`.
///
/// Both metrics are exact medians (sorted with `f64::total_cmp`), guaranteeing bit-for-bit
/// thread determinism regardless of `FxHashMap` iteration order.
pub fn compute_junction_complexity(
    idx: &MmapIndex,
    edge_counts: &FxHashMap<(u32, u16, u16), JunctionStats>,
    pos_arena: &[Vec<(u16, u32)>],
    mean_read_len: f64,
    min_anno_overhang: u32,
    min_novel_overhang: u32,
) -> (Option<f64>, Option<f64>) {
    if edge_counts.is_empty() || !mean_read_len.is_finite() || mean_read_len <= 0.0 {
        return (None, None);
    }
    let r_int = mean_read_len.floor();
    let genes = idx.genes();
    let mut entropies: Vec<f64> = Vec::new();
    let mut uniq_ratios: Vec<f64> = Vec::new();

    for (&(gid, u, v), st) in edge_counts {
        if u >= v || (st.raw_reads as u64) < QC_MIN_JNC_READS || st.pos.is_empty() {
            continue;
        }
        let Some(gene) = genes.get(gid as usize) else {
            continue;
        };
        let nodes = idx.gene_nodes(gid);
        let (Some(nu), Some(nv)) = (nodes.get(u as usize), nodes.get(v as usize)) else {
            continue;
        };
        if v == u + 1 && nodes_contiguous_qc(nu, nv, gene.is_pos_strand()) {
            continue;
        }
        let pos_view = st.pos_slice(pos_arena);
        let pos_counts = pos_view.as_slice();
        let n_u64: u64 = pos_counts.iter().map(|&(_, c)| c as u64).sum();
        if n_u64 < QC_MIN_JNC_READS {
            continue;
        }
        let is_anno = idx
            .gene_anno_junctions(gid)
            .binary_search_by_key(&(u, v), |j| (j.src_node, j.dst_node))
            .is_ok();
        let min_ov = if is_anno {
            min_anno_overhang
        } else {
            min_novel_overhang
        };
        let d_pos = pos_counts.iter().filter(|&&(_, c)| c > 0).count() as f64;
        let m_geom = (r_int - 2.0 * (min_ov as f64) + 1.0).max(1.0);
        let m_eff = m_geom.max(d_pos);
        if m_eff < 2.0 {
            continue;
        }

        let n_f = n_u64 as f64;
        let mut h = 0.0f64;
        for &(_, c) in pos_counts {
            if c > 0 {
                let p = (c as f64) / n_f;
                h -= p * p.log2();
            }
        }
        let max_k = n_f.min(m_eff);
        let h_norm = (h / max_k.log2()).clamp(0.0, 1.0);
        if h_norm.is_finite() {
            entropies.push(h_norm);
        }

        // Exact coupon-collector expectation: E[D | N, M] = M * (1 - (1 - 1/M)^N)
        // Computed via `ln_1p` + `exp_m1` to avoid catastrophic cancellation at large M or N.
        let one_minus_prob = -(n_f * (-1.0 / m_eff).ln_1p()).exp_m1();
        let expected_d = m_eff * one_minus_prob;
        if expected_d.is_finite() && expected_d > 0.0 {
            let ratio = (d_pos / expected_d).max(0.0);
            if ratio.is_finite() {
                uniq_ratios.push(ratio);
            }
        }
    }

    let med_ent = exact_median(entropies).map(|v| v.clamp(0.0, 1.0));
    let med_ratio = exact_median(uniq_ratios).map(|v| v.clamp(0.0, 1.0));
    (med_ent, med_ratio)
}

/// Fraction of quantified (`Total_Reads >= 20`) cassette-exon (`CE`) events with strictly binary
/// `PSI == 0.0` or `PSI == 1.0`.
pub fn compute_binary_ce_frac(events: &[EventRecord]) -> Option<f64> {
    let mut qual = 0usize;
    let mut binary = 0usize;
    for ev in events {
        if ev.event_type != "CE"
            || !ev.total_reads.is_finite()
            || ev.total_reads < QC_MIN_CE_READS
        {
            continue;
        }
        let Some(p) = ev.psi.filter(|v| v.is_finite()) else {
            continue;
        };
        qual += 1;
        if p <= 1e-6 || p >= 1.0 - 1e-6 {
            binary += 1;
        }
    }
    if qual == 0 {
        None
    } else {
        Some((binary as f64) / (qual as f64))
    }
}

/// Classify whether a library is viable for 3'-UTR Alternative Polyadenylation (`"true"`, `"false"`,
/// or `"NA"`), combining `Decay_3p_5p >= 0.25` with direct 3'-UTR APA read coverage when available.
///
/// - Flags exome-capture / 3'-depleted libraries (`Decay_3p_5p ~ 0.03`, collapsed 3'-UTR signal)
///   and CDS-only panels (normal `Decay_3p_5p` but zero active APA 3'-UTR genes) as `"false"`.
/// - Avoids false warnings on mildly 5'-biased total RNA (`0.15 <= Decay_3p_5p < 0.25`) that still
///   carries robust 3'-UTR APA read depth (`>= 500` calibration end reads, `>= 50` active APA genes,
///   and `>= 1%` of mapped reads in 3'-UTRs).
pub fn classify_apa_viable(
    decay_3p_5p: Option<f64>,
    mapped_reads: u64,
    apa_signal: Option<ApaQcSignal>,
) -> &'static str {
    const DECAY_MIN: f64 = 0.25;
    const DECAY_RESCUE_MIN: f64 = 0.15;

    if mapped_reads == 0 {
        return "NA";
    }
    let decay = decay_3p_5p.filter(|v| v.is_finite() && *v >= 0.0);

    if let Some(sig) = apa_signal.filter(|s| s.indexed_apa_genes > 0) {
        let total_3p = sig.apa_utr_reads + sig.apa_end_reads;
        let utr_frac = total_3p / (mapped_reads as f64);
        let has_3p_signal = sig.apa_active_genes >= 1
            && total_3p >= 20.0
            && (mapped_reads < 10_000 || utr_frac >= 0.002);
        return match decay {
            Some(d) if d >= DECAY_MIN => {
                if has_3p_signal {
                    "true"
                } else {
                    "false"
                }
            }
            Some(d) => {
                // Mildly 5'-biased total RNA rescue: require strong, unambiguous 3'-UTR APA signal
                // (use single-PAS end calibration depth when calibration genes exist in the index;
                // fall back to multi-PAS 3'-UTR depth for short-UTR species / dense --pas atlases).
                let end_depth_ok = if sig.indexed_cal_genes > 0 {
                    sig.apa_end_reads >= 500.0
                } else {
                    sig.apa_utr_reads >= 2_000.0
                };
                let strong_utr_rescue = d >= DECAY_RESCUE_MIN
                    && end_depth_ok
                    && sig.apa_active_genes >= 50
                    && utr_frac >= 0.01;
                if strong_utr_rescue {
                    "true"
                } else {
                    "false"
                }
            }
            None => {
                if has_3p_signal {
                    "true"
                } else if mapped_reads >= 10_000 {
                    "false"
                } else {
                    "NA"
                }
            }
        };
    }

    // Fallback when `--no-apa` was passed or index has no multi-PAS APA genes
    match decay {
        Some(d) if d >= DECAY_MIN => "true",
        Some(_) => "false",
        None => "NA",
    }
}

/// Sanitize a single TSV field so embedded tabs or line breaks never corrupt column layout.
pub fn sanitize_tsv_cell(raw: &str) -> String {
    if !raw.bytes().any(|b| matches!(b, b'\t' | b'\r' | b'\n')) {
        return raw.to_owned();
    }
    raw.chars()
        .map(|c| match c {
            '\t' | '\r' | '\n' => ' ',
            other => other,
        })
        .collect()
}

/// Classify biological sex from `XIST` TPM and non-PAR chrY MSY marker TPM sum with explicit
/// per-marker expression floors (`>= 1.0` TPM baseline, optionally elevated in `--batch` mode to
/// guard against patterned-flowcell index hopping) and a `5x` disambiguation band.
///
/// Returns:
/// - `"F"` if excess `XIST >= 1.0` and `>= 5x` excess chrY
/// - `"M"` if excess chrY `>= 1.0` and `>= 5x` excess `XIST`
/// - `"Mixed"` if both excess `XIST >= 1.0` and excess chrY `>= 1.0` within `5x` of each other
///   (cross-sex contamination or XXY)
/// - `"NA"` otherwise (silenced/lost markers, sub-threshold noise, or non-mammalian index).
pub fn classify_inferred_sex_with_floors(
    xist_tpm: Option<f64>,
    chry_tpm: Option<f64>,
    xist_floor: f64,
    chry_floor: f64,
) -> &'static str {
    if xist_tpm.is_none() && chry_tpm.is_none() {
        return "NA";
    }
    let x = xist_tpm.unwrap_or(0.0);
    let y = chry_tpm.unwrap_or(0.0);
    if !x.is_finite() || !y.is_finite() || x < 0.0 || y < 0.0 {
        return "NA";
    }
    const MIN_TPM: f64 = 1.0;
    const AMBIG_RATIO: f64 = 5.0;

    let x_hop = if xist_floor.is_finite() {
        (xist_floor - MIN_TPM).max(0.0)
    } else {
        0.0
    };
    let y_hop = if chry_floor.is_finite() {
        (chry_floor - MIN_TPM).max(0.0)
    } else {
        0.0
    };
    let x_adj = (x - x_hop).max(0.0);
    let y_adj = (y - y_hop).max(0.0);

    let f_call = x_adj >= MIN_TPM && x_adj >= AMBIG_RATIO * y_adj;
    let m_call = y_adj >= MIN_TPM && y_adj >= AMBIG_RATIO * x_adj;
    match (f_call, m_call) {
        (true, false) => "F",
        (false, true) => "M",
        _ if x_adj >= MIN_TPM && y_adj >= MIN_TPM => "Mixed",
        _ => "NA",
    }
}

/// Classify biological sex from `XIST` TPM and non-PAR chrY MSY marker TPM sum with the default
/// single-sample `1.0` TPM floor and `5x` disambiguation band.
pub fn classify_inferred_sex(xist_tpm: Option<f64>, chry_tpm: Option<f64>) -> &'static str {
    classify_inferred_sex_with_floors(xist_tpm, chry_tpm, 1.0, 1.0)
}

/// Deterministic linear-interpolated percentile on a non-empty slice (sorted via `f64::total_cmp`).
fn linear_percentile(mut vals: Vec<f64>, q: f64) -> Option<f64> {
    if vals.is_empty() {
        return None;
    }
    vals.sort_by(f64::total_cmp);
    let n = vals.len();
    if n == 1 {
        return Some(vals[0]);
    }
    let pos = q.clamp(0.0, 1.0) * ((n - 1) as f64);
    let lo = pos.floor() as usize;
    let hi = (lo + 1).min(n - 1);
    let frac = pos - (lo as f64);
    Some(vals[lo] + frac * (vals[hi] - vals[lo]))
}

/// Compute cohort-wide symmetric index-hopping floors `(xist_floor, chry_floor)` for `--batch` QC:
/// `max(1.0, 0.02 * cohort_p90)` when at least 2 samples report finite non-negative marker TPMs.
/// Guards patterned-flowcell cohorts (`0.5–1.5%` index hopping from 200–400 TPM samples) against
/// false `"Mixed"` downgrades on females/males and false `"M"`/`"F"` calls on silenced/LOY lines,
/// while staying at `1.0` TPM whenever cohort p90 <= `50` TPM or `n < 2`.
fn cohort_sex_hopping_floors(rows: &[CohortQcRow]) -> (f64, f64) {
    const MIN_TPM: f64 = 1.0;
    const HOP_FRAC: f64 = 0.02;
    if rows.len() < 2 {
        return (MIN_TPM, MIN_TPM);
    }
    let x_vals: Vec<f64> = rows
        .iter()
        .filter_map(|r| r.qc.xist_tpm.filter(|v| v.is_finite() && *v >= 0.0))
        .collect();
    let y_vals: Vec<f64> = rows
        .iter()
        .filter_map(|r| r.qc.chry_tpm.filter(|v| v.is_finite() && *v >= 0.0))
        .collect();
    let x_floor = if x_vals.len() >= 2 {
        linear_percentile(x_vals, 0.90)
            .map_or(MIN_TPM, |p90| (HOP_FRAC * p90).max(MIN_TPM))
    } else {
        MIN_TPM
    };
    let y_floor = if y_vals.len() >= 2 {
        linear_percentile(y_vals, 0.90)
            .map_or(MIN_TPM, |p90| (HOP_FRAC * p90).max(MIN_TPM))
    } else {
        MIN_TPM
    };
    (x_floor, y_floor)
}

/// Compute exact empirical fragment-length mean and unbiased sample SD from `FragLenAccum`:
/// - `count == 0` -> `(None, None)`
/// - `count == 1` -> `(Some(mean), None)`
/// - `count >= 2` -> `(Some(mean), Some(unbiased_sd))`
fn empirical_fld_mean_sd(acc: &FragLenAccum) -> (Option<f64>, Option<f64>) {
    if acc.count == 0 {
        return (None, None);
    }
    let n = acc.count as f64;
    let mean = (acc.sum as f64) / n;
    if acc.count == 1 {
        return (Some(mean), None);
    }
    let mut ss = 0.0f64;
    for (d, &cnt) in acc.hist.iter().enumerate() {
        if cnt > 0 {
            let diff = (d as f64) - mean;
            ss += (cnt as f64) * diff * diff;
        }
    }
    let sd = (ss / (n - 1.0)).max(0.0).sqrt();
    (Some(mean), Some(sd))
}

/// Deterministically compute all sample-level QC diagnostics after Stage 1 VBEM and Stage 2 PSI.
#[allow(clippy::too_many_arguments)]
pub fn compute_sample_qc(
    idx: &MmapIndex,
    resolved_strand: StrandMode,
    stats: &SampleMapStats,
    strand_probe_counts: Option<(u64, u64)>,
    adapter_profile: Option<&AdapterProfile>,
    fld_accum: Option<&FragLenAccum>,
    decay_quartiles: &FxHashMap<u32, (u32, u32)>,
    edge_counts: &FxHashMap<(u32, u16, u16), JunctionStats>,
    pos_arena: &[Vec<(u16, u32)>],
    min_anno_overhang: u32,
    min_novel_overhang: u32,
    apa_signal: Option<ApaQcSignal>,
    vbem: &VbemResult,
    events: &[EventRecord],
) -> SampleQcMetrics {
    let jnc_complexity = compute_junction_complexity(
        idx,
        edge_counts,
        pos_arena,
        stats.mean_read_len(),
        min_anno_overhang,
        min_novel_overhang,
    );
    compute_sample_qc_with_jnc_complexity(
        idx,
        resolved_strand,
        stats,
        strand_probe_counts,
        adapter_profile,
        fld_accum,
        decay_quartiles,
        jnc_complexity,
        apa_signal,
        vbem,
        events,
    )
}

/// Same as [`compute_sample_qc`], taking precomputed `(Junction_Start_Entropy, Unique_Start_Ratio)`
/// so `sample_counts.edge_counts` can be freed before Stage-2 event quantification.
#[allow(clippy::too_many_arguments)]
pub fn compute_sample_qc_with_jnc_complexity(
    idx: &MmapIndex,
    resolved_strand: StrandMode,
    stats: &SampleMapStats,
    strand_probe_counts: Option<(u64, u64)>,
    adapter_profile: Option<&AdapterProfile>,
    fld_accum: Option<&FragLenAccum>,
    decay_quartiles: &FxHashMap<u32, (u32, u32)>,
    jnc_complexity: (Option<f64>, Option<f64>),
    apa_signal: Option<ApaQcSignal>,
    vbem: &VbemResult,
    events: &[EventRecord],
) -> SampleQcMetrics {
    let ri_psis: Vec<f64> = events
        .iter()
        .filter(|ev| ev.event_type == "RI" && ev.total_reads >= 10.0)
        .filter_map(|ev| ev.psi.filter(|p| p.is_finite()))
        .collect();
    let binary_ce_frac = compute_binary_ce_frac(events);
    compute_sample_qc_precomputed(
        idx,
        resolved_strand,
        stats,
        strand_probe_counts,
        adapter_profile,
        fld_accum,
        decay_quartiles,
        jnc_complexity,
        ri_psis,
        binary_ce_frac,
        apa_signal,
        vbem,
    )
}

/// Same as [`compute_sample_qc_with_jnc_complexity`], taking precomputed streaming event QC
/// summaries (`ri_psis`, `binary_ce_frac`) so `.psi.gz` can stream out without holding all
/// `EventRecord`s in memory.
#[allow(clippy::too_many_arguments)]
pub fn compute_sample_qc_precomputed(
    idx: &MmapIndex,
    resolved_strand: StrandMode,
    stats: &SampleMapStats,
    strand_probe_counts: Option<(u64, u64)>,
    adapter_profile: Option<&AdapterProfile>,
    fld_accum: Option<&FragLenAccum>,
    decay_quartiles: &FxHashMap<u32, (u32, u32)>,
    jnc_complexity: (Option<f64>, Option<f64>),
    ri_psis: Vec<f64>,
    binary_ce_frac: Option<f64>,
    apa_signal: Option<ApaQcSignal>,
    vbem: &VbemResult,
) -> SampleQcMetrics {
    // Prefer unstranded Wave-0 probe counts when `--stranded auto` resolved to a stranded
    // protocol (FR/RF) so Strand_Sense_Pct reflects true library bias rather than post-filter
    // 100%/0%; when resolved to Unstranded, full-sample unstranded `stats` covers all reads.
    let (sense_n, anti_n) = match strand_probe_counts {
        Some((ns, na)) if resolved_strand != StrandMode::Unstranded && ns + na > 0 => (ns, na),
        _ => (stats.unique_r1_sense, stats.unique_r1_anti),
    };
    let strand_tot = sense_n + anti_n;
    let strand_sense_pct = if strand_tot > 0 {
        Some((sense_n as f64 / strand_tot as f64) * 100.0)
    } else {
        None
    };

    // 1. 3'/5' coverage-decay index across expressed long (>= 1000 bp) genes.
    //    Prefer single-isoform / compact genes (`num_tx == 1` or `seq_len <= 1.25 * mean_tx_len`)
    //    so unexpressed alternative promoters/distal UTRs do not distort quartiles, falling back
    //    to all long genes only when too few compact genes are expressed.
    //    Iterate in deterministic gene order (0..G) rather than HashMap iteration order.
    let mut compact_strict: Vec<f64> = Vec::new();
    let mut compact_relaxed: Vec<f64> = Vec::new();
    let mut all_strict: Vec<f64> = Vec::new();
    let mut all_relaxed: Vec<f64> = Vec::new();
    for (gidx, gene) in idx.genes().iter().enumerate() {
        if gene.seq_len < 1000 || gene.mean_tx_len < 1000.0 {
            continue;
        }
        let Some(&(q5, q3)) = decay_quartiles.get(&(gidx as u32)) else {
            continue;
        };
        let q_tot = q5.saturating_add(q3);
        if q_tot < 4 {
            continue;
        }
        let ratio = (q3 as f64 + 0.5) / (q5 as f64 + 0.5);
        let is_compact = gene.num_tx <= 1 || (gene.seq_len as f64) <= 1.25 * (gene.mean_tx_len as f64);
        let is_strict = vbem.gene_counts[gidx] >= 10.0 && q_tot >= 8;
        if is_compact {
            if is_strict {
                compact_strict.push(ratio);
            }
            compact_relaxed.push(ratio);
        }
        if is_strict {
            all_strict.push(ratio);
        }
        all_relaxed.push(ratio);
    }
    let decay_3p_5p = if compact_strict.len() >= 5 || (!compact_strict.is_empty() && all_strict.len() < 5) {
        exact_median(compact_strict)
    } else if !all_strict.is_empty() {
        exact_median(all_strict)
    } else if !compact_relaxed.is_empty() {
        exact_median(compact_relaxed)
    } else {
        exact_median(all_relaxed)
    };

    // 2. Median RI PSI across quantified (>= 10 total reads) RI events
    let median_ri_psi = exact_median(ri_psis);

    // 3. Sex-marker TPM sum in deterministic gene order (case-insensitive human + mouse symbols;
    //    falls back to `gene_id` when `gene_name` is absent or `"_"`).
    let mut has_xist = false;
    let mut has_chry = false;
    let mut xist_sum = 0.0f64;
    let mut chry_sum = 0.0f64;
    for (gidx, gene) in idx.genes().iter().enumerate() {
        let gname = idx.get_str(gene.gene_name);
        let sym = if !gname.is_empty() && gname != "_" {
            gname
        } else {
            idx.get_str(gene.gene_id)
        };
        if sym.is_empty() || sym == "_" {
            continue;
        }
        if is_xist_symbol(sym) {
            has_xist = true;
            xist_sum += vbem.gene_tpm[gidx];
        } else if is_chry_symbol(sym) {
            has_chry = true;
            chry_sum += vbem.gene_tpm[gidx];
        }
    }
    let xist_tpm = if has_xist { Some(xist_sum) } else { None };
    let chry_tpm = if has_chry { Some(chry_sum) } else { None };
    let inferred_sex = classify_inferred_sex(xist_tpm, chry_tpm);

    let (fld_mean, fld_sd) = match fld_accum {
        Some(acc) => empirical_fld_mean_sd(acc),
        None => (None, None),
    };
    let adapter_pct = adapter_profile.and_then(AdapterProfile::adapter_pct);
    let polyg_pct = adapter_profile.and_then(AdapterProfile::polyg_pct);
    let adapter_rescued_reads = stats.adapter_rescued_reads;
    let adapter_rescued_pct = if stats.total_reads > 0 {
        Some((adapter_rescued_reads as f64 / stats.total_reads as f64) * 100.0)
    } else {
        None
    };

    // 4. Zero-BAM clinical / FFPE complexity & APA viability diagnostics
    let (junction_start_entropy, unique_start_ratio) = jnc_complexity;
    let apa_viable = classify_apa_viable(decay_3p_5p, stats.mapped_reads, apa_signal);

    SampleQcMetrics {
        resolved_strand,
        strand_sense_pct,
        fld_mean,
        fld_sd,
        decay_3p_5p,
        median_ri_psi,
        xist_tpm,
        chry_tpm,
        inferred_sex,
        adapter_pct,
        polyg_pct,
        adapter_rescued_reads,
        adapter_rescued_pct,
        junction_start_entropy,
        unique_start_ratio,
        binary_ce_frac,
        apa_viable,
        forensic: None,
    }
}

/// One row of the cohort-wide QC TSV emitted automatically by `langur quant --batch`.
#[derive(Clone, Debug)]
pub struct CohortQcRow {
    pub sample: String,
    pub total_reads: u64,
    pub mapped_reads: u64,
    pub decoy_filtered_reads: u64,
    pub qc: SampleQcMetrics,
    pub out_prefix: PathBuf,
    /// Extra user metadata column values carried through verbatim from the `--batch` manifest.
    pub extra_cols: Vec<String>,
}

fn fmt_opt_f64(val: Option<f64>, prec: usize) -> String {
    match val {
        Some(v) if v.is_finite() => format!("{v:.prec$}"),
        _ => "NA".to_owned(),
    }
}

/// Write a deterministic cohort-wide QC table (`cohort_qc.tsv`) in manifest sample order.
pub fn write_cohort_qc_tsv(
    path: &Path,
    rows: &[CohortQcRow],
    extra_headers: &[String],
) -> Result<()> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|source| LangurError::IoPath {
                path: parent.to_path_buf(),
                source,
            })?;
        }
    }
    let file = File::create(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut bw = BufWriter::new(file);

    let has_forensic = rows.iter().any(|r| r.qc.forensic.is_some());
    let mut hdr = String::from(
        "Sample\tTotal_Reads\tMapped_Pct\tDecoy_Filtered_Pct\tResolved_Strand\tStrand_Sense_Pct\tFLD_Mean\tFLD_SD\tDecay_3p_5p\tMedian_RI_Psi\tInferred_Sex\tAdapter_Pct\tPolyG_Pct\tAdapter_Rescued_Pct\tJunction_Start_Entropy\tUnique_Start_Ratio\tBinary_CE_Frac\tAPA_Viable\tOut_Prefix",
    );
    if has_forensic {
        for fh in FORENSIC_QC_HEADERS {
            hdr.push('\t');
            hdr.push_str(fh);
        }
    }
    for eh in extra_headers {
        hdr.push('\t');
        hdr.push_str(&sanitize_tsv_cell(eh));
    }
    hdr.push('\n');
    bw.write_all(hdr.as_bytes())?;

    let (x_floor, y_floor) = cohort_sex_hopping_floors(rows);
    let mut line = String::with_capacity(256);
    for row in rows {
        line.clear();
        let denom = row.total_reads.max(1) as f64;
        let mapped_pct = (row.mapped_reads as f64 / denom) * 100.0;
        let decoy_pct = (row.decoy_filtered_reads as f64 / denom) * 100.0;
        let sample_clean = sanitize_tsv_cell(&row.sample);
        let prefix_clean = sanitize_tsv_cell(&row.out_prefix.to_string_lossy());
        let cohort_sex = if row.qc.xist_tpm.is_some() || row.qc.chry_tpm.is_some() {
            classify_inferred_sex_with_floors(row.qc.xist_tpm, row.qc.chry_tpm, x_floor, y_floor)
        } else {
            row.qc.inferred_sex
        };
        let _ = write!(
            line,
            "{}\t{}\t{:.2}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            sample_clean,
            row.total_reads,
            mapped_pct,
            decoy_pct,
            row.qc.resolved_strand.short_code(),
            fmt_opt_f64(row.qc.strand_sense_pct, 2),
            fmt_opt_f64(row.qc.fld_mean, 2),
            fmt_opt_f64(row.qc.fld_sd, 2),
            fmt_opt_f64(row.qc.decay_3p_5p, 4),
            fmt_opt_f64(row.qc.median_ri_psi, 4),
            cohort_sex,
            fmt_opt_f64(row.qc.adapter_pct, 2),
            fmt_opt_f64(row.qc.polyg_pct, 2),
            fmt_opt_f64(row.qc.adapter_rescued_pct, 2),
            fmt_opt_f64(row.qc.junction_start_entropy, 4),
            fmt_opt_f64(row.qc.unique_start_ratio, 4),
            fmt_opt_f64(row.qc.binary_ce_frac, 4),
            row.qc.apa_viable,
            prefix_clean,
        );
        if has_forensic {
            if let Some(ref f) = row.qc.forensic {
                let _ = write!(
                    line,
                    "\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    f.contam_alpha,
                    f.contam_status,
                    f.fp_status,
                    sanitize_tsv_cell(&f.fp_top_match),
                    f.mycoplasma_status,
                    sanitize_tsv_cell(&f.viral_hits),
                    sanitize_tsv_cell(&f.cross_species_hits),
                    sanitize_tsv_cell(&f.vector_hits),
                );
            } else {
                line.push_str("\tNA\tNA\tNA\t.\tNA\tNA\tNA\tNA");
            }
        }
        for val in &row.extra_cols {
            line.push('\t');
            line.push_str(&sanitize_tsv_cell(val));
        }
        line.push('\n');
        bw.write_all(line.as_bytes())?;
    }
    bw.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_classify_inferred_sex_human_mouse_and_ambiguous_cases() {
        assert_eq!(classify_inferred_sex(None, None), "NA");
        assert_eq!(classify_inferred_sex(Some(45.0), Some(0.02)), "F");
        assert_eq!(classify_inferred_sex(Some(80.0), Some(1.5)), "F"); // >= 5x ratio
        assert_eq!(classify_inferred_sex(Some(0.1), Some(22.0)), "M");
        assert_eq!(classify_inferred_sex(Some(1.5), Some(20.0)), "M"); // >= 5x ratio
        // Silenced / lost markers (e.g. K562, HeLa)
        assert_eq!(classify_inferred_sex(Some(0.2), Some(0.1)), "NA");
        assert_eq!(classify_inferred_sex(Some(0.0), Some(0.0)), "NA");
        // Dual-positive ambiguous / cross-sex contamination / XXY -> "Mixed"
        assert_eq!(classify_inferred_sex(Some(12.0), Some(8.0)), "Mixed");
        assert_eq!(classify_inferred_sex(Some(4.0), Some(1.0)), "Mixed"); // both >= 1.0, 4x < 5x
        // Sub-threshold weaker marker failing 5x ratio guard -> "NA" (low-level noise)
        assert_eq!(classify_inferred_sex(Some(1.05), Some(0.99)), "NA");
        assert_eq!(classify_inferred_sex(Some(0.99), Some(1.05)), "NA");
        // Negative / non-finite guard
        assert_eq!(classify_inferred_sex(Some(-5.0), Some(10.0)), "NA");
        assert_eq!(classify_inferred_sex(Some(f64::NAN), Some(10.0)), "NA");
        // Single-sided presence in annotation
        assert_eq!(classify_inferred_sex(Some(10.0), None), "F");
        assert_eq!(classify_inferred_sex(None, Some(10.0)), "M");
        assert_eq!(classify_inferred_sex(Some(0.5), None), "NA");
    }

    #[test]
    fn test_sex_inference_expanded_msy_and_batch_index_hopping_guard() {
        // Expanded non-PAR chrY MSY panel (human + mouse orthologs)
        for sym in [
            "UTY", "Uty", "DDX3Y", "Ddx3y", "KDM5D", "Kdm5d", "RPS4Y1", "EIF2S3Y", "Eif2s3y",
            "ZFY", "Zfy1", "Zfy2", "USP9Y", "Usp9y", "EIF1AY", "TXLNGY", "TMSB4Y", "NLGN4Y",
        ] {
            assert!(is_chry_symbol(sym), "expected MSY marker {sym}");
        }
        for non_msy in ["XIST", "TMSB4X", "EIF1AX", "ZFX", "USP9X", "GAPDH"] {
            assert!(!is_chry_symbol(non_msy), "unexpected chrY match {non_msy}");
        }

        // Batch index-hopping guard in `write_cohort_qc_tsv`:
        // 2 high-chrY males (350, 400 TPM) -> p90 ~ 365 TPM -> y_floor ~ 7.3 TPM (y_hop ~ 6.3 TPM).
        let mk_row = |name: &str, xist: f64, chry: f64| {
            let qc = SampleQcMetrics {
                xist_tpm: Some(xist),
                chry_tpm: Some(chry),
                inferred_sex: classify_inferred_sex(Some(xist), Some(chry)),
                ..Default::default()
            };
            CohortQcRow {
                sample: name.to_owned(),
                total_reads: 1_000_000,
                mapped_reads: 900_000,
                decoy_filtered_reads: 10_000,
                qc,
                out_prefix: PathBuf::from(name),
                extra_cols: Vec::new(),
            }
        };
        let rows = vec![
            mk_row("male_hi1", 0.01, 350.0),
            mk_row("male_hi2", 0.02, 400.0),
            // Female with moderate XIST (10 TPM) + ~1% index-hopped chrY (3.5 TPM):
            // single-sample would call "Mixed", cohort hopping guard preserves "F".
            mk_row("female_hopped", 10.0, 3.5),
            // XIST-silenced female / LOY male with ~1% index-hopped chrY (3.5 TPM):
            // single-sample would miscall "M", cohort hopping guard preserves "NA".
            mk_row("silenced_hopped", 0.0, 3.5),
            // Real male+female cross-contamination (40 XIST, 35 chrY): still "Mixed"!
            mk_row("contaminated", 40.0, 35.0),
        ];
        assert_eq!(rows[2].qc.inferred_sex, "Mixed");
        assert_eq!(rows[3].qc.inferred_sex, "M");

        let dir = tempfile::tempdir().unwrap();
        let qc_tsv = dir.path().join("cohort_qc.tsv");
        write_cohort_qc_tsv(&qc_tsv, &rows, &[]).unwrap();
        let text = std::fs::read_to_string(&qc_tsv).unwrap();
        let mut by_sample: FxHashMap<String, String> = FxHashMap::default();
        for ln in text.lines().skip(1) {
            let cols: Vec<&str> = ln.split('\t').collect();
            by_sample.insert(cols[0].to_owned(), cols[10].to_owned());
        }
        assert_eq!(by_sample["male_hi1"], "M");
        assert_eq!(by_sample["male_hi2"], "M");
        assert_eq!(by_sample["female_hopped"], "F");
        assert_eq!(by_sample["silenced_hopped"], "NA");
        assert_eq!(by_sample["contaminated"], "Mixed");
    }

    #[test]
    fn test_sanitize_tsv_cell_replaces_tabs_and_newlines() {
        assert_eq!(sanitize_tsv_cell("clean_val"), "clean_val");
        assert_eq!(sanitize_tsv_cell("a\tb\nc\rd"), "a b c d");
    }

    #[test]
    fn test_empirical_fld_mean_sd_handles_zero_one_and_small_counts() {
        let mut acc = FragLenAccum::default();
        assert_eq!(empirical_fld_mean_sd(&acc), (None, None));
        acc.record(200);
        assert_eq!(empirical_fld_mean_sd(&acc), (Some(200.0), None));
        acc.record(220);
        let (m, sd) = empirical_fld_mean_sd(&acc);
        assert!((m.unwrap() - 210.0).abs() < 1e-9);
        // Unbiased sample SD of [200, 220] is sqrt(((10^2 + 10^2) / 1)) = sqrt(200) ~ 14.1421
        assert!((sd.unwrap() - 200.0f64.sqrt()).abs() < 1e-9);
    }

    #[test]
    fn test_milestone1_junction_complexity_depth_invariance_binary_ce_and_apa_viable() {
        use crate::index::{build_index_from_files, DecoyMode, IndexBuildConfig};

        // Build a tiny 2-gene index: G1 has 3 exons (E0: 101..300, E1: 501..600, E2: 901..1100)
        // plus an alternative donor splitting E0 into contiguous sub-nodes (101..250, 251..300)
        // so we verify contiguous edges are excluded while spliced junctions are measured.
        let dir = tempfile::tempdir().unwrap();
        let seq = "ACGT".repeat(400);
        let fa = dir.path().join("qc.fa");
        let gtf = dir.path().join("qc.gtf");
        let lidx = dir.path().join("qc.lidx");
        std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
        std::fs::write(
            &gtf,
            "chr1\tT\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
             chr1\tT\texon\t501\t600\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
             chr1\tT\texon\t901\t1100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
             chr1\tT\texon\t101\t250\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\";\n\
             chr1\tT\texon\t901\t1100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\";\n",
        )
        .unwrap();
        let bcfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa, &gtf, &lidx, &bcfg).unwrap();
        let idx = MmapIndex::open(&lidx).unwrap();
        // Nodes for G1: 0=(101..250), 1=(251..300 contiguous with 0!), 2=(501..600), 3=(901..1100).
        // Annotated spliced junctions include (1, 2) and (2, 3) and (0, 3).

        // 1a. PCR-jackpotted junction: 100 reads all at overhang=40 on (1, 2); plus a contiguous
        //     edge (0, 1) with 100 uniform positions that MUST be ignored!
        let mut edges_jp: FxHashMap<(u32, u16, u16), JunctionStats> = FxHashMap::default();
        let mut pos_arena = crate::quant::shard::PosArena::new();
        let mut st_jp = JunctionStats::default();
        for _ in 0..100 {
            st_jp.record_overhang(40, &mut pos_arena);
        }
        edges_jp.insert((0, 1, 2), st_jp);
        let mut st_contig = JunctionStats::default();
        for p in 10..60 {
            st_contig.record_overhang(p, &mut pos_arena);
        }
        edges_jp.insert((0, 0, 1), st_contig);
        // Sub-threshold spliced junction (19 reads) and circular BS edge (2, 1) must also be ignored
        let mut st_low = JunctionStats::default();
        for p in 10..29 {
            st_low.record_overhang(p, &mut pos_arena);
        }
        edges_jp.insert((0, 2, 3), st_low);
        let mut st_bs = JunctionStats::default();
        for p in 10..40 {
            st_bs.record_overhang(p, &mut pos_arena);
        }
        edges_jp.insert((0, 2, 1), st_bs);

        let (ent_jp, ratio_jp) =
            compute_junction_complexity(&idx, &edges_jp, &pos_arena, 100.0, 8, 10);
        assert_eq!(ent_jp.unwrap(), 0.0, "single-stack PCR jackpot must have entropy 0.0");
        assert!(
            ratio_jp.unwrap() < 0.03,
            "single-stack PCR jackpot must have tiny unique_start_ratio, got {:?}",
            ratio_jp
        );

        // 1b. Depth-invariance on high-complexity uniform libraries:
        //     N = 20 distinct positions vs N = 850 (10 reads at each of all 85 positions, M = 85 for R=100, min_ov=8)
        let mut edges_lo_d: FxHashMap<(u32, u16, u16), JunctionStats> = FxHashMap::default();
        let mut pos_lo = crate::quant::shard::PosArena::new();
        let mut st_lo = JunctionStats::default();
        for p in 8..28 {
            st_lo.record_overhang(p, &mut pos_lo);
        }
        edges_lo_d.insert((0, 1, 2), st_lo);
        let (ent_lo, rat_lo) =
            compute_junction_complexity(&idx, &edges_lo_d, &pos_lo, 100.0, 8, 10);
        assert!((ent_lo.unwrap() - 1.0).abs() < 1e-9);
        assert!((rat_lo.unwrap() - 1.0).abs() < 1e-9);

        let mut edges_hi_d: FxHashMap<(u32, u16, u16), JunctionStats> = FxHashMap::default();
        let mut pos_hi = crate::quant::shard::PosArena::new();
        let mut st_hi = JunctionStats::default();
        for p in 8..=92 {
            for _ in 0..10 {
                st_hi.record_overhang(p, &mut pos_hi);
            }
        }
        edges_hi_d.insert((0, 1, 2), st_hi);
        let (ent_hi, rat_hi) =
            compute_junction_complexity(&idx, &edges_hi_d, &pos_hi, 100.0, 8, 10);
        assert!((ent_hi.unwrap() - 1.0).abs() < 1e-9);
        assert!((rat_hi.unwrap() - 1.0).abs() < 1e-6);

        // 2. compute_binary_ce_frac
        let mk_evt = |etype: &'static str, psi: Option<f64>, reads: f64| EventRecord {
            gene_id: 0,
            node_1based: 1,
            chrom_id: 0,
            coord_start: 1,
            coord_end: 100,
            is_pos_strand: true,
            event_type: etype,
            psi,
            ci_lo: None,
            ci_hi: None,
            total_reads: reads,
            complexity: 0,
            entropy: 0.0,
            inc_paths: Vec::new(),
            exc_paths: Vec::new(),
            edges: Vec::new(),
            inf_var: None,
        };
        let evts = vec![
            mk_evt("CE", Some(0.0), 25.0),  // binary #1
            mk_evt("CE", Some(1.0), 40.0),  // binary #2
            mk_evt("CE", Some(0.5), 30.0),  // non-binary
            mk_evt("CE", Some(1.0), 19.0),  // < 20 reads -> ignored
            mk_evt("RI", Some(0.0), 100.0), // non-CE -> ignored
            mk_evt("CE", None, 50.0),       // NA -> ignored
            mk_evt("CE", Some(1.0), f64::NAN), // NaN reads -> ignored
        ];
        let bcf = compute_binary_ce_frac(&evts).unwrap();
        assert!((bcf - (2.0 / 3.0)).abs() < 1e-9, "expected 2/3, got {bcf}");

        // 3. classify_apa_viable across clinical failure modes & edge cases
        let sig_empty = ApaQcSignal {
            indexed_apa_genes: 5000,
            indexed_cal_genes: 1000,
            apa_active_genes: 0,
            apa_utr_reads: 10.0,
            apa_end_reads: 5.0,
        };
        let sig_healthy = ApaQcSignal {
            indexed_apa_genes: 5000,
            indexed_cal_genes: 1000,
            apa_active_genes: 1200,
            apa_utr_reads: 150_000.0,
            apa_end_reads: 40_000.0,
        };
        let sig_no_cal_short_utr = ApaQcSignal {
            indexed_apa_genes: 500,
            indexed_cal_genes: 0,
            apa_active_genes: 120,
            apa_utr_reads: 50_000.0,
            apa_end_reads: 0.0,
        };
        // Exome-capture FFPE (Decay ~ 0.03, collapsed 3'-UTR) -> false
        assert_eq!(classify_apa_viable(Some(0.03), 1_000_000, Some(sig_empty)), "false");
        // Healthy poly-A RNA-seq -> true
        assert_eq!(classify_apa_viable(Some(1.05), 1_000_000, Some(sig_healthy)), "true");
        // Mildly 5'-biased total RNA (Decay = 0.20) with strong 3'-UTR APA signal -> true (no false alarm)
        assert_eq!(classify_apa_viable(Some(0.20), 1_000_000, Some(sig_healthy)), "true");
        // Short-UTR species / dense --pas atlas with indexed_cal_genes == 0 still rescues on strong apa_utr_reads
        assert_eq!(classify_apa_viable(Some(0.20), 1_000_000, Some(sig_no_cal_short_utr)), "true");
        // Shallow sample (mapped_reads = 500) with Decay = None -> "NA" (not false alarm!)
        assert_eq!(classify_apa_viable(None, 500, Some(sig_empty)), "NA");
        // Deep sample (mapped_reads = 100_000) with Decay = None and 0 active APA genes -> "false"
        assert_eq!(classify_apa_viable(None, 100_000, Some(sig_empty)), "false");
        // Severe 3'-depletion (Decay = 0.05) -> false even if stray reads exist
        assert_eq!(classify_apa_viable(Some(0.05), 1_000_000, Some(sig_healthy)), "false");
        // Targeted CDS panel (normal Decay = 0.90, 0 active APA genes) -> false
        assert_eq!(classify_apa_viable(Some(0.90), 1_000_000, Some(sig_empty)), "false");
        // `--no-apa` fallback (apa_signal = None)
        assert_eq!(classify_apa_viable(Some(0.80), 100_000, None), "true");
        assert_eq!(classify_apa_viable(Some(0.04), 100_000, None), "false");
        assert_eq!(classify_apa_viable(None, 100_000, None), "NA");
        // Zero mapped reads -> NA
        assert_eq!(classify_apa_viable(Some(1.0), 0, Some(sig_healthy)), "NA");
    }
}
