//! Lightweight, deterministic per-sample library QC metrics (`Decay_3p_5p`,
//! `Median_RI_Psi`, `Inferred_Sex`, `Strand_Sense_Pct`, `FLD_Mean`/`FLD_SD`)
//! and automatic cohort-wide `cohort_qc.tsv` emission for `langur quant --batch`.

use crate::align::{AdapterProfile, StrandMode};
use crate::error::{LangurError, Result};
use crate::events::EventRecord;
use crate::index::MmapIndex;
use crate::quant::fld::FragLenAccum;
use crate::quant::shard::SampleMapStats;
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
    /// Summed TPM of chrY marker genes (`UTY`/`Uty`, `DDX3Y`/`Ddx3y`, `KDM5D`/`Kdm5d`,
    /// `RPS4Y1`, `Eif2s3y`) if present in the `.lidx` index.
    pub chry_tpm: Option<f64>,
    /// Inferred biological sex: `"F"`, `"M"`, or `"NA"` (ambiguous, silenced/lost, or non-mammalian).
    pub inferred_sex: &'static str,
    /// Percentage of Wave-0 probed reads/pairs exhibiting a known or auto-detected 3' adapter (`0..=100`).
    pub adapter_pct: Option<f64>,
    /// Percentage of Wave-0 probed reads/pairs exhibiting a 3' poly-G tail (`0..=100`).
    pub polyg_pct: Option<f64>,
    /// Total reads/pairs rescued via deferred verified 3' adapter/poly-G/dovetail rescue.
    pub adapter_rescued_reads: u64,
    /// Percentage of total reads/pairs rescued via deferred 3' adapter/poly-G/dovetail rescue (`0..=100`).
    pub adapter_rescued_pct: Option<f64>,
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
    "Out_Prefix",
];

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

/// Classify biological sex from `XIST` TPM and chrY marker TPM sum with explicit
/// expression floor (`>= 1.0` TPM) and `5x` disambiguation band.
pub fn classify_inferred_sex(xist_tpm: Option<f64>, chry_tpm: Option<f64>) -> &'static str {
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

    let f_call = x >= MIN_TPM && x >= AMBIG_RATIO * y;
    let m_call = y >= MIN_TPM && y >= AMBIG_RATIO * x;
    match (f_call, m_call) {
        (true, false) => "F",
        (false, true) => "M",
        _ => "NA",
    }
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
    vbem: &VbemResult,
    events: &[EventRecord],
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
    let ri_psis: Vec<f64> = events
        .iter()
        .filter(|ev| ev.event_type == "RI" && ev.total_reads >= 10.0)
        .filter_map(|ev| ev.psi.filter(|p| p.is_finite()))
        .collect();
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

    let mut hdr = String::from(
        "Sample\tTotal_Reads\tMapped_Pct\tDecoy_Filtered_Pct\tResolved_Strand\tStrand_Sense_Pct\tFLD_Mean\tFLD_SD\tDecay_3p_5p\tMedian_RI_Psi\tInferred_Sex\tAdapter_Pct\tPolyG_Pct\tAdapter_Rescued_Pct\tOut_Prefix",
    );
    for eh in extra_headers {
        hdr.push('\t');
        hdr.push_str(&sanitize_tsv_cell(eh));
    }
    hdr.push('\n');
    bw.write_all(hdr.as_bytes())?;

    let mut line = String::with_capacity(256);
    for row in rows {
        line.clear();
        let denom = row.total_reads.max(1) as f64;
        let mapped_pct = (row.mapped_reads as f64 / denom) * 100.0;
        let decoy_pct = (row.decoy_filtered_reads as f64 / denom) * 100.0;
        let sample_clean = sanitize_tsv_cell(&row.sample);
        let prefix_clean = sanitize_tsv_cell(&row.out_prefix.to_string_lossy());
        let _ = write!(
            line,
            "{}\t{}\t{:.2}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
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
            row.qc.inferred_sex,
            fmt_opt_f64(row.qc.adapter_pct, 2),
            fmt_opt_f64(row.qc.polyg_pct, 2),
            fmt_opt_f64(row.qc.adapter_rescued_pct, 2),
            prefix_clean,
        );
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
        // Ambiguous / mixed (including weaker marker < 1.0 TPM failing 5x ratio guard!)
        assert_eq!(classify_inferred_sex(Some(12.0), Some(8.0)), "NA");
        assert_eq!(classify_inferred_sex(Some(4.0), Some(1.0)), "NA"); // 4x < 5x ambiguity band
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
}
