//! Gene-level differential splicing aggregation (`--gene-summary`) for `langur delta`.
//!
//! Aggregates event-level `BB-QLF` statistics into per-gene Simes (1986) p-values and
//! Benjamini-Hochberg `Gene_FDR` using the same condition-blind polymorphic filter and
//! canonical Spliced vs. Tandem UTR (`TS/TE`) stratification as event-level testing,
//! preserving bit-for-bit parity on canonical genes when `--include-utr` is enabled.

use crate::delta::cohort::GlmEventData;
use crate::delta::dge::DgeResult;
use crate::delta::eb_posterior::EbPosteriorResult;
use crate::delta::glm::GlmResult;
use crate::delta::math::bh_fdr;
use crate::error::{LangurError, Result};
use flate2::write::GzEncoder;
use flate2::Compression;
use rustc_hash::FxHashMap;
use std::fmt::Write as FmtWrite;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// Aggregated gene-level differential splicing summary row.
#[derive(Clone, Debug)]
pub struct GeneDiffSummary {
    pub gene: String,
    pub num_tested: usize,
    pub num_poly: usize,
    pub num_sig_events: usize,
    pub top_node: String,
    pub top_coord: String,
    pub top_strand: String,
    pub top_type: String,
    pub top_delta_psi: f64,
    pub top_pvalue: f64,
    pub top_fdr: f64,
    pub gene_pvalue: f64,
    pub gene_fdr: f64,
    pub top_post_delta_psi: f64,
    pub top_post_sd: f64,
    pub min_lfsr: f64,
    pub min_svalue: f64,
    pub max_prob_dpsi: f64,
}

#[inline]
fn is_utr_event(ev: &GlmEventData) -> bool {
    matches!(ev.etype.as_str(), "TS" | "TE")
}

/// Exact Simes (1986) combined p-value over a non-empty slice of finite p-values.
#[inline]
pub fn simes_pvalue(pvals: &[f64]) -> f64 {
    if pvals.is_empty() {
        return 1.0;
    }
    let mut sorted: Vec<f64> = pvals
        .iter()
        .copied()
        .filter(|p| p.is_finite())
        .collect();
    if sorted.is_empty() {
        return f64::NAN;
    }
    sorted.sort_by(f64::total_cmp);
    let m = sorted.len() as f64;
    let mut best = 1.0f64;
    for (rank0, &p) in sorted.iter().enumerate() {
        let cand = p * m / ((rank0 + 1) as f64);
        if cand < best {
            best = cand;
        }
    }
    best.clamp(0.0, 1.0)
}

/// Aggregate event-level GLM (and optional EB posterior) results into per-gene summaries
/// with Simes `Gene_Pvalue` and Benjamini-Hochberg `Gene_FDR`.
pub fn compute_gene_summaries(
    events: &[GlmEventData],
    results: &[GlmResult],
    fdr: &[f64],
    is_poly: &[bool],
    stratify_eb: bool,
    posteriors: Option<&[EbPosteriorResult]>,
) -> Vec<GeneDiffSummary> {
    // Group tested event indices by gene
    let mut by_gene: FxHashMap<&str, Vec<usize>> = FxHashMap::default();
    for (i, (ev, res)) in events.iter().zip(results.iter()).enumerate() {
        if !res.tested || !res.pvalue.is_finite() {
            continue;
        }
        by_gene.entry(ev.gene.as_str()).or_default().push(i);
    }

    let mut gene_names: Vec<&str> = by_gene.keys().copied().collect();
    gene_names.sort_unstable();

    let mut summaries: Vec<GeneDiffSummary> = Vec::with_capacity(gene_names.len());
    let mut sp_poly_gene_idx: Vec<usize> = Vec::new();
    let mut utr_poly_gene_idx: Vec<usize> = Vec::new();

    for gene in gene_names {
        let all_idx = &by_gene[gene];
        // Preserve strict --include-utr bit-for-bit parity on canonical polymorphic genes:
        // when stratify_eb is enabled, genes with >=1 polymorphic canonical event aggregate
        // canonical events in the canonical stratum; genes whose ONLY polymorphic events are
        // TS/TE (even if they also have constitutive canonical exons) aggregate TS/TE in the
        // UTR stratum so constitutive exons never suppress significant TS/TE calls.
        let has_poly_canonical = stratify_eb
            && all_idx
                .iter()
                .any(|&i| !is_utr_event(&events[i]) && is_poly[i]);
        let has_poly_utr = stratify_eb
            && all_idx
                .iter()
                .any(|&i| is_utr_event(&events[i]) && is_poly[i]);
        let has_any_canonical = stratify_eb && all_idx.iter().any(|&i| !is_utr_event(&events[i]));
        let (active_idx, is_utr_only): (Vec<usize>, bool) = if has_poly_canonical {
            (
                all_idx
                    .iter()
                    .copied()
                    .filter(|&i| !is_utr_event(&events[i]))
                    .collect(),
                false,
            )
        } else if has_poly_utr {
            (
                all_idx
                    .iter()
                    .copied()
                    .filter(|&i| is_utr_event(&events[i]))
                    .collect(),
                true,
            )
        } else if has_any_canonical {
            (
                all_idx
                    .iter()
                    .copied()
                    .filter(|&i| !is_utr_event(&events[i]))
                    .collect(),
                false,
            )
        } else {
            let utr_only = stratify_eb && all_idx.iter().all(|&i| is_utr_event(&events[i]));
            (all_idx.clone(), utr_only)
        };

        let poly_idx: Vec<usize> = active_idx
            .iter()
            .copied()
            .filter(|&i| is_poly[i])
            .collect();

        // Pick top event: smallest FDR first (so under per-event-type stratified BH, `Top_FDR <= 0.05`
        // iff `Num_Sig_Events > 0`), tie-broken by smallest p-value, largest |DeltaPsi|, and index.
        let pool = if !poly_idx.is_empty() {
            &poly_idx
        } else {
            &active_idx
        };
        let top_i = *pool
            .iter()
            .min_by(|&&a, &&b| {
                let fa = if fdr[a].is_finite() { fdr[a] } else { f64::INFINITY };
                let fb = if fdr[b].is_finite() { fdr[b] } else { f64::INFINITY };
                fa.total_cmp(&fb)
                    .then_with(|| results[a].pvalue.total_cmp(&results[b].pvalue))
                    .then_with(|| {
                        let da = if results[a].delta_psi.is_finite() {
                            results[a].delta_psi.abs()
                        } else {
                            -1.0
                        };
                        let db = if results[b].delta_psi.is_finite() {
                            results[b].delta_psi.abs()
                        } else {
                            -1.0
                        };
                        db.total_cmp(&da)
                    })
                    .then_with(|| a.cmp(&b))
            })
            .expect("non-empty active event pool");

        let num_sig_events = poly_idx
            .iter()
            .filter(|&&i| fdr[i].is_finite() && fdr[i] <= 0.05)
            .count();

        let gene_pvalue = if poly_idx.is_empty() {
            1.0
        } else {
            let pvals: Vec<f64> = poly_idx.iter().map(|&i| results[i].pvalue).collect();
            simes_pvalue(&pvals)
        };

        let (top_post_delta_psi, top_post_sd, min_lfsr, min_svalue, max_prob_dpsi) =
            if let Some(posts) = posteriors {
                let tp = posts[top_i].post_delta_psi;
                let tsd = posts[top_i].post_sd;
                if poly_idx.is_empty() {
                    let top_p = posts[top_i];
                    (tp, tsd, top_p.lfsr, top_p.svalue, top_p.prob_dpsi)
                } else {
                    let mut ml = f64::INFINITY;
                    let mut ms = f64::INFINITY;
                    let mut mp = f64::NEG_INFINITY;
                    for &i in &poly_idx {
                        let p = posts[i];
                        if p.lfsr.is_finite() && p.lfsr < ml {
                            ml = p.lfsr;
                        }
                        if p.svalue.is_finite() && p.svalue < ms {
                            ms = p.svalue;
                        }
                        if p.prob_dpsi.is_finite() && p.prob_dpsi > mp {
                            mp = p.prob_dpsi;
                        }
                    }
                    (
                        tp,
                        tsd,
                        if ml.is_finite() { ml } else { f64::NAN },
                        if ms.is_finite() { ms } else { f64::NAN },
                        if mp.is_finite() { mp } else { f64::NAN },
                    )
                }
            } else {
                (f64::NAN, f64::NAN, f64::NAN, f64::NAN, f64::NAN)
            };

        let row_idx = summaries.len();
        if !poly_idx.is_empty() && gene_pvalue.is_finite() {
            if is_utr_only {
                utr_poly_gene_idx.push(row_idx);
            } else {
                sp_poly_gene_idx.push(row_idx);
            }
        }

        let top_ev = &events[top_i];
        let top_res = &results[top_i];
        summaries.push(GeneDiffSummary {
            gene: gene.to_owned(),
            num_tested: active_idx.len(),
            num_poly: poly_idx.len(),
            num_sig_events,
            top_node: top_ev.node.clone(),
            top_coord: top_ev.coord.clone(),
            top_strand: top_ev.strand.clone(),
            top_type: top_ev.etype.clone(),
            top_delta_psi: top_res.delta_psi,
            top_pvalue: top_res.pvalue,
            top_fdr: fdr[top_i],
            gene_pvalue,
            gene_fdr: 1.0,
            top_post_delta_psi,
            top_post_sd,
            min_lfsr,
            min_svalue,
            max_prob_dpsi,
        });
    }

    // Benjamini-Hochberg adjustment over polymorphic genes per stratum
    for group in [&sp_poly_gene_idx, &utr_poly_gene_idx] {
        if group.is_empty() {
            continue;
        }
        let pvals: Vec<f64> = group.iter().map(|&idx| summaries[idx].gene_pvalue).collect();
        let adj = bh_fdr(&pvals);
        for (&idx, q) in group.iter().zip(adj) {
            summaries[idx].gene_fdr = q;
        }
    }

    summaries
}

#[inline]
fn fmt_num(x: f64, digits: usize) -> String {
    if x.is_finite() {
        format!("{x:.digits$}")
    } else {
        "NA".into()
    }
}

#[inline]
fn fmt_pval(x: f64) -> String {
    if !x.is_finite() {
        "NA".into()
    } else if x == 0.0 {
        "0.0".into()
    } else if x < 1e-4 {
        format!("{x:.4e}")
    } else {
        format!("{x:.6}")
    }
}

/// Write per-gene differential splicing summaries to `<out>.gene.diff.gz`.
pub fn write_gene_summary_gz(
    outfile: &Path,
    summaries: &[GeneDiffSummary],
    has_eb: bool,
) -> Result<()> {
    write_gene_summary_gz_with_dge(outfile, summaries, has_eb, None)
}

/// Write per-gene differential splicing summaries to `<out>.gene.diff.gz`, optionally appending
/// coupled NB-QLF differential gene expression columns (`Gene_BaseMean`, `Gene_Log2FC`,
/// `Gene_DGE_Pvalue`, `Gene_DGE_FDR`) when `--dge` and `--gene-summary` are both enabled.
pub fn write_gene_summary_gz_with_dge(
    outfile: &Path,
    summaries: &[GeneDiffSummary],
    has_eb: bool,
    dge_results: Option<&[DgeResult]>,
) -> Result<()> {
    write_gene_summary_gz_full(outfile, summaries, has_eb, dge_results, None)
}

/// Write per-gene differential splicing summaries to `<out>.gene.diff.gz` with `Gene_Name`
/// resolved from an optional `.lidx` `gene_id -> gene_name` map (falling back to `Gene`).
pub fn write_gene_summary_gz_full(
    outfile: &Path,
    summaries: &[GeneDiffSummary],
    has_eb: bool,
    dge_results: Option<&[DgeResult]>,
    gene_names: Option<&FxHashMap<String, String>>,
) -> Result<()> {
    let file = File::create(outfile).map_err(|source| LangurError::IoPath {
        path: outfile.to_path_buf(),
        source,
    })?;
    let bw = BufWriter::with_capacity(512 * 1024, file);
    let mut enc = GzEncoder::new(bw, Compression::fast());

    let dge_map: Option<FxHashMap<&str, &DgeResult>> = dge_results.map(|slice| {
        let mut m = FxHashMap::with_capacity_and_hasher(slice.len(), Default::default());
        for r in slice {
            m.insert(r.gene.as_str(), r);
        }
        m
    });

    match (has_eb, dge_map.is_some()) {
        (false, false) => enc.write_all(
            b"Gene\tGene_Name\tNum_Tested\tNum_Poly\tNum_Sig_Events\tTop_Node\tTop_Coord\tTop_Strand\tTop_Type\tTop_DeltaPsi\tTop_Pvalue\tTop_FDR\tGene_Pvalue\tGene_FDR\n",
        )?,
        (true, false) => enc.write_all(
            b"Gene\tGene_Name\tNum_Tested\tNum_Poly\tNum_Sig_Events\tTop_Node\tTop_Coord\tTop_Strand\tTop_Type\tTop_DeltaPsi\tTop_Pvalue\tTop_FDR\tGene_Pvalue\tGene_FDR\tTop_Post_DeltaPsi\tTop_Post_SD\tMin_LFSR\tMin_Svalue\tMax_Prob_Dpsi\n",
        )?,
        (false, true) => enc.write_all(
            b"Gene\tGene_Name\tNum_Tested\tNum_Poly\tNum_Sig_Events\tTop_Node\tTop_Coord\tTop_Strand\tTop_Type\tTop_DeltaPsi\tTop_Pvalue\tTop_FDR\tGene_Pvalue\tGene_FDR\tGene_BaseMean\tGene_Log2FC\tGene_DGE_Pvalue\tGene_DGE_FDR\n",
        )?,
        (true, true) => enc.write_all(
            b"Gene\tGene_Name\tNum_Tested\tNum_Poly\tNum_Sig_Events\tTop_Node\tTop_Coord\tTop_Strand\tTop_Type\tTop_DeltaPsi\tTop_Pvalue\tTop_FDR\tGene_Pvalue\tGene_FDR\tTop_Post_DeltaPsi\tTop_Post_SD\tMin_LFSR\tMin_Svalue\tMax_Prob_Dpsi\tGene_BaseMean\tGene_Log2FC\tGene_DGE_Pvalue\tGene_DGE_FDR\n",
        )?,
    }

    let mut line = String::with_capacity(320);
    for g in summaries {
        line.clear();
        let gsym = gene_names
            .and_then(|m| m.get(g.gene.as_str()))
            .filter(|s| !s.is_empty() && *s != "_")
            .map(String::as_str)
            .unwrap_or(g.gene.as_str());
        let _ = write!(
            line,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            g.gene,
            gsym,
            g.num_tested,
            g.num_poly,
            g.num_sig_events,
            g.top_node,
            g.top_coord,
            g.top_strand,
            g.top_type,
            fmt_num(g.top_delta_psi, 5),
            fmt_pval(g.top_pvalue),
            fmt_pval(g.top_fdr),
            fmt_pval(g.gene_pvalue),
            fmt_pval(g.gene_fdr),
        );
        if has_eb {
            let _ = write!(
                line,
                "\t{}\t{}\t{}\t{}\t{}",
                fmt_num(g.top_post_delta_psi, 5),
                fmt_num(g.top_post_sd, 5),
                fmt_pval(g.min_lfsr),
                fmt_pval(g.min_svalue),
                fmt_num(g.max_prob_dpsi, 5),
            );
        }
        if let Some(ref map) = dge_map {
            if let Some(d) = map.get(g.gene.as_str()).filter(|d| d.tested) {
                let _ = write!(
                    line,
                    "\t{}\t{}\t{}\t{}",
                    fmt_num(d.base_mean, 3),
                    fmt_num(d.log2_fc, 5),
                    fmt_pval(d.pvalue),
                    fmt_pval(d.fdr),
                );
            } else {
                line.push_str("\tNA\tNA\tNA\tNA");
            }
        }
        line.push('\n');
        enc.write_all(line.as_bytes())?;
    }
    let mut bw = enc.finish()?;
    bw.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_simes_pvalue_exact() {
        // 3 events: [0.01, 0.04, 0.50] -> min(3*0.01/1=0.03, 3*0.04/2=0.06, 3*0.50/3=0.50) = 0.03
        let p = simes_pvalue(&[0.50, 0.01, 0.04]);
        assert!((p - 0.03).abs() < 1e-12, "got {p}");
        // Single event returns exact p-value
        assert!((simes_pvalue(&[0.123]) - 0.123).abs() < 1e-12);
        // Empty returns 1.0
        assert_eq!(simes_pvalue(&[]), 1.0);
    }

    #[test]
    fn test_gene_summary_constitutive_canonical_does_not_suppress_significant_utr_and_writes_gz() {
        use flate2::read::MultiGzDecoder;
        use std::io::Read;

        let mk_ev = |gene: &str, node: &str, etype: &str| GlmEventData {
            gene: gene.into(),
            node: node.into(),
            coord: "chr1:100-200".into(),
            strand: "+".into(),
            etype: etype.into(),
            complexity: 0,
            entropy: 0.4,
            valid_idx: vec![0, 1],
            psi: vec![0.1, 0.9],
            eff_reads: vec![40.0, 40.0],
            samp_a: 1,
            samp_b: 1,
            mean_reads_a: 40.0,
            mean_reads_b: 40.0,
        };
        let mk_res = |dpsi: f64, pv: f64| GlmResult {
            tested: true,
            psi_a: 0.5 + 0.5 * dpsi,
            psi_b: 0.5 - 0.5 * dpsi,
            delta_psi: dpsi,
            log_odds: dpsi * 3.0,
            se: 0.2,
            dispersion: 0.02,
            lrt: 12.0,
            df: 1,
            pvalue: pv,
        };

        // G_CANON has polymorphic CE + polymorphic TE -> must report CE only (canonical parity)
        // G_UTR_HIT has constitutive CE (is_poly=false) + significant polymorphic TE -> must report TE!
        let events = vec![
            mk_ev("G_CANON", "2", "CE"),
            mk_ev("G_CANON", "5", "TE"),
            mk_ev("G_UTR_HIT", "1", "CE"),
            mk_ev("G_UTR_HIT", "4", "TE"),
        ];
        let results = vec![
            mk_res(0.40, 1e-4),
            mk_res(0.60, 1e-9),
            mk_res(0.00, 1.0),
            mk_res(0.55, 1e-7),
        ];
        let fdr = vec![1e-3, 1e-8, 1.0, 1e-6];
        let is_poly = vec![true, true, false, true];

        // Parity check: G_CANON must be identical without vs with stratify_eb UTR events
        let canon_only = compute_gene_summaries(
            &events[0..1],
            &results[0..1],
            &fdr[0..1],
            &is_poly[0..1],
            false,
            None,
        );
        let with_utr = compute_gene_summaries(&events, &results, &fdr, &is_poly, true, None);
        assert_eq!(with_utr.len(), 2);
        let g_canon = with_utr.iter().find(|g| g.gene == "G_CANON").unwrap();
        let g_utr = with_utr.iter().find(|g| g.gene == "G_UTR_HIT").unwrap();
        assert_eq!(g_canon.top_type, "CE");
        assert_eq!(g_canon.gene_pvalue.to_bits(), canon_only[0].gene_pvalue.to_bits());
        assert_eq!(g_canon.gene_fdr.to_bits(), canon_only[0].gene_fdr.to_bits());

        assert_eq!(g_utr.top_type, "TE");
        assert_eq!(g_utr.num_poly, 1);
        assert_eq!(g_utr.num_sig_events, 1);
        assert!(g_utr.gene_pvalue < 1e-6);
        assert!(g_utr.gene_fdr < 1e-6);

        // Verify .gene.diff.gz writer schema and content
        let dir = tempfile::tempdir().unwrap();
        let out_path = dir.path().join("test.gene.diff.gz");
        write_gene_summary_gz(&out_path, &with_utr, false).unwrap();
        let mut gz = MultiGzDecoder::new(File::open(&out_path).unwrap());
        let mut txt = String::new();
        gz.read_to_string(&mut txt).unwrap();
        let lines: Vec<&str> = txt.lines().collect();
        assert_eq!(lines.len(), 3);
        assert!(lines[0].starts_with("Gene\tGene_Name\tNum_Tested\tNum_Poly\tNum_Sig_Events\tTop_Node\t"));
        assert!(lines[1].starts_with("G_CANON\tG_CANON\t1\t1\t1\t2\t"));
        assert!(lines[2].starts_with("G_UTR_HIT\tG_UTR_HIT\t1\t1\t1\t4\t"));

        // Omnibus (df >= 2) constitutive-only gene must preserve NaN EB fields rather than 0/1 defaults
        let omni_posts = vec![EbPosteriorResult::nan()];
        let omni_sum = compute_gene_summaries(
            &events[2..3],
            &results[2..3],
            &fdr[2..3],
            &is_poly[2..3],
            false,
            Some(&omni_posts),
        );
        assert!(omni_sum[0].min_lfsr.is_nan());
        assert!(omni_sum[0].min_svalue.is_nan());
        assert!(omni_sum[0].max_prob_dpsi.is_nan());
    }

    #[test]
    fn test_milestone4_stratified_bh_top_node_prioritizes_fdr_over_raw_pvalue() {
        // Under per-event-type stratified BH, an RI event can have a slightly smaller raw p-value
        // (p=0.0015, FDR=0.12) than a CE event in the same gene (p=0.0020, FDR=0.03).
        // `Top_Node` MUST pick the FDR-significant CE event so `Top_FDR <= 0.05` never contradicts
        // `Num_Sig_Events == 1`!
        let mk_ev = |gene: &str, node: &str, etype: &str| GlmEventData {
            gene: gene.into(),
            node: node.into(),
            coord: "chr1:100-200".into(),
            strand: "+".into(),
            etype: etype.into(),
            complexity: 1,
            entropy: 0.5,
            valid_idx: vec![0, 1, 2, 3],
            psi: vec![0.2, 0.2, 0.7, 0.7],
            eff_reads: vec![50.0; 4],
            samp_a: 2,
            samp_b: 2,
            mean_reads_a: 50.0,
            mean_reads_b: 50.0,
        };
        let mk_res = |pv: f64, dpsi: f64| GlmResult {
            tested: true,
            psi_a: 0.2,
            psi_b: 0.2 + dpsi,
            delta_psi: dpsi,
            log_odds: 1.0,
            se: 0.3,
            dispersion: 0.02,
            lrt: 10.0,
            df: 1,
            pvalue: pv,
        };

        let events = vec![
            mk_ev("G_MIX", "1", "RI"),
            mk_ev("G_MIX", "2", "CE"),
            // Second gene: both events have FDR = 1.0 -> must tie-break by smallest p-value!
            mk_ev("G_TIE", "1", "RI"),
            mk_ev("G_TIE", "2", "CE"),
        ];
        let results = vec![
            mk_res(0.0015, 0.25),
            mk_res(0.0020, 0.30),
            mk_res(0.40, 0.05),
            mk_res(0.04, 0.15),
        ];
        let fdr = vec![0.12, 0.03, 1.0, 1.0];
        let is_poly = vec![true; 4];

        let summary = compute_gene_summaries(&events, &results, &fdr, &is_poly, true, None);
        let g_mix = summary.iter().find(|r| r.gene == "G_MIX").unwrap();
        assert_eq!(g_mix.num_sig_events, 1);
        assert_eq!(g_mix.top_node, "2");
        assert_eq!(g_mix.top_type, "CE");
        assert!((g_mix.top_fdr - 0.03).abs() < 1e-12);

        let g_tie = summary.iter().find(|r| r.gene == "G_TIE").unwrap();
        assert_eq!(g_tie.num_sig_events, 0);
        assert_eq!(g_tie.top_node, "2", "tied FDR=1.0 must still pick smaller raw p-value");
        assert!((g_tie.top_pvalue - 0.04).abs() < 1e-12);
    }
}
