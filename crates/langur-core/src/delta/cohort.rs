//! Lockstep streaming `.psi` / `.psi.gz` cohort loader supporting both 14-column
//! Whippet2 and 15-column Langur (`Inf_Var`) outputs, with safe `Inf_Var`
//! effective-depth scaling (`n_eff = max(1.0, raw_reads * clamp(v_nom / v_j, 0.1, 1.0))`).

use crate::delta::design::DesignSpec;
use crate::error::{Result, LangurError};
use crate::events::psi::beta_posterior_var;
use flate2::read::MultiGzDecoder;
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

/// Default canonical spliced + composite-IPA event types included in `langur delta`.
/// Tandem UTR (`TS`/`TE`) nodes are excluded by default because exon-body coverage
/// autocorrelation and 3'/5' decay produce 4.4-8.4x higher overdispersion; pass
/// `--include-utr` (`include_utr: true`) to include them in a separate stratified EB/BH stratum.
/// Composite donor-readthrough intronic polyadenylation (`IPA`, `(LL, SR)`) gets its own isolated
/// per-event-type BH stratum in `delta/glm.rs` so it never dilutes spliced `AL` power.
pub const DEFAULT_WHITELIST_EVENTS: [&str; 7] = ["AF", "AL", "RI", "CE", "AA", "AD", "IPA"];

#[derive(Clone, Debug)]
pub struct CohortReadOptions {
    /// Minimum raw `Total_Reads` required for an event in a sample to be included (default `5`).
    pub min_reads: u32,
    /// Minimum valid samples (per group in 2-group/contrast mode, or total in general GLM mode; default `1`).
    pub min_samples: usize,
    /// Include circular back-splicing (`BS`) events in differential testing (default `false`).
    pub include_circ: bool,
    /// Include exploratory tandem UTR (`TS`/`TE`) events in a separate stratified EB/BH stratum (default `false`).
    pub include_utr: bool,
    /// Disable `Inf_Var` effective-depth scaling even when column 15 `Inf_Var` is present (default `false`).
    pub ignore_inf_var: bool,
}

impl Default for CohortReadOptions {
    fn default() -> Self {
        Self {
            min_reads: 5,
            min_samples: 1,
            include_circ: false,
            include_utr: false,
            ignore_inf_var: false,
        }
    }
}

/// One testable splicing event assembled across all valid samples in the cohort.
#[derive(Clone, Debug)]
pub struct GlmEventData {
    pub gene: String,
    pub node: String,
    pub coord: String,
    pub strand: String,
    pub etype: String,
    pub complexity: usize,
    pub entropy: f64,
    /// 0-based sample indices into `DesignSpec::files` / `DesignSpec::x`.
    pub valid_idx: Vec<usize>,
    /// Observed PSI values in `[0.0, 1.0]` for `valid_idx`.
    pub psi: Vec<f64>,
    /// Effective read depth (`n_eff`) used in Beta-Binomial likelihood (`<= raw_reads`, `>= 1.0`).
    pub eff_reads: Vec<f64>,
    pub samp_a: usize,
    pub samp_b: usize,
    /// Mean raw `Total_Reads` in group A (or overall in general GLM mode).
    pub mean_reads_a: f64,
    /// Mean raw `Total_Reads` in group B (0.0 in general GLM mode).
    pub mean_reads_b: f64,
}

struct PsiStream {
    reader: Box<dyn BufRead>,
    inf_var_col: Option<usize>,
    line_buf: String,
}

impl PsiStream {
    fn open(path: &Path) -> Result<Self> {
        let mut f = File::open(path).map_err(|source| LangurError::IoPath {
            path: path.to_path_buf(),
            source,
        })?;
        let mut magic = [0u8; 2];
        let n = f.read(&mut magic)?;
        drop(f);

        let f = File::open(path).map_err(|source| LangurError::IoPath {
            path: path.to_path_buf(),
            source,
        })?;
        let mut reader: Box<dyn BufRead> = if n == 2 && magic == [0x1F, 0x8B] {
            Box::new(BufReader::with_capacity(
                128 * 1024,
                MultiGzDecoder::new(f),
            ))
        } else {
            Box::new(BufReader::with_capacity(128 * 1024, f))
        };

        // Read header line and locate optional `Inf_Var` column by header name
        let mut hdr = String::new();
        reader.read_line(&mut hdr)?;
        let inf_var_col = hdr
            .trim_end_matches(['\r', '\n'])
            .split('\t')
            .position(|c| c == "Inf_Var");

        Ok(Self {
            reader,
            inf_var_col,
            line_buf: String::with_capacity(512),
        })
    }

    /// Read next non-empty line into `self.line_buf`. Returns `Ok(false)` on EOF.
    fn next_line(&mut self) -> Result<bool> {
        loop {
            self.line_buf.clear();
            let n = self.reader.read_line(&mut self.line_buf)?;
            if n == 0 {
                return Ok(false);
            }
            if !self.line_buf.trim().is_empty() {
                return Ok(true);
            }
        }
    }
}

/// Invert `beta_posterior_var(p, n_eff) == iv` monotonically on `[raw_reads * 0.10, raw_reads]`.
/// Exact across `[0, 1]`, including near `0`/`1` where `beta_posterior_var` scales as `1 / n^2`
/// (avoiding quadratic over-down-weighting at boundaries).
#[inline]
fn invert_beta_posterior_n_eff(p_clamped: f64, raw_reads: f64, iv: f64) -> f64 {
    let hi = raw_reads;
    let lo = raw_reads * 0.10;
    let v_hi = beta_posterior_var(p_clamped, hi);
    if !v_hi.is_finite() || iv <= v_hi {
        return hi;
    }
    let v_lo = beta_posterior_var(p_clamped, lo);
    if !v_lo.is_finite() || iv >= v_lo {
        return lo;
    }
    let mut a = lo;
    let mut b = hi;
    for _ in 0..24 {
        let mid = 0.5 * (a + b);
        if beta_posterior_var(p_clamped, mid) > iv {
            a = mid;
        } else {
            b = mid;
        }
    }
    0.5 * (a + b)
}

/// Compute `Inf_Var`-adjusted effective depth from raw `Total_Reads` and observed `Inf_Var`.
///
/// - Only shrinks depth when inferential variance `v_j` exceeds the nominal Beta variance `v_nom`
///   (e.g. complex `K_n >= 2` multi-path events or Gibbs/bootstrap variance).
/// - Uses exact monotone inversion of `beta_posterior_var(psi, n_eff) == v_j` (avoiding quadratic
///   boundary over-down-weighting near `0`/`1`), clamps effective depth to `[0.10 * raw_reads, raw_reads]`,
///   and floors `n_eff >= raw_reads.min(1.0)`.
#[inline]
pub fn scale_effective_reads(
    psi: f64,
    raw_reads: f64,
    inf_var: Option<f64>,
    ignore_inf_var: bool,
) -> f64 {
    if raw_reads <= 0.0 || ignore_inf_var {
        return raw_reads.max(0.0);
    }
    let Some(v_j) = inf_var else {
        return raw_reads;
    };
    let psi_c = psi.clamp(0.0, 1.0);
    // Any probability distribution on [0, 1] has variance <= 0.25 (Popoviciu's inequality);
    // Bessel-corrected sample variance over b=100 Gibbs draws can reach 0.25 * 100/99 ≈ 0.2525,
    // so accept finite Inf_Var up to 0.26 while ignoring corrupt/malformed values.
    if v_j.is_finite() && v_j > 1e-15 && v_j <= 0.26 {
        invert_beta_posterior_n_eff(psi_c, raw_reads, v_j).max(raw_reads.min(1.0))
    } else {
        raw_reads
    }
}

/// Parsed single-sample observation from a `.psi`/`.psi.gz` row that passed `--min-reads`.
struct ParsedSampleRow {
    psi: f64,
    raw_reads: f64,
    /// `Some(scale)` for valid finite `Inf_Var` or unscaled fallback, `None` when a boundary
    /// replicate (`psi <= 1e-4 || psi >= 1 - 1e-4`) has `Inf_Var in [0, 1e-12]` and should
    /// inherit the median scale of valid peers.
    scale_opt: Option<f64>,
    /// `true` iff `Inf_Var` was finite and in `(1e-12, 0.26]` (contributing to peer scale).
    is_valid_peer: bool,
    complexity: usize,
    entropy: f64,
}

#[derive(Clone, Copy)]
struct SampleObs {
    sample_idx: usize,
    psi: f64,
    raw_reads: f64,
    scale_opt: Option<f64>,
    is_valid_peer: bool,
}

#[inline]
fn parse_psi_row(
    fields: &[&str],
    inf_var_col: Option<usize>,
    min_r: f64,
    ignore_inf_var: bool,
) -> Option<ParsedSampleRow> {
    let psi_str = fields[5];
    let num_str = fields[8];
    if psi_str == "NA" || num_str == "NA" {
        return None;
    }
    let psi_v = psi_str.parse::<f64>().ok()?;
    let num_v = num_str.parse::<f64>().ok()?;
    // Apply --min-reads strictly on RAW Total_Reads before Inf_Var scaling (and reject out-of-range PSI / zero reads).
    if !psi_v.is_finite()
        || !num_v.is_finite()
        || psi_v < -1e-6
        || psi_v > 1.0 + 1e-6
        || num_v <= 0.0
        || num_v < min_r
    {
        return None;
    }
    let psi_c = psi_v.clamp(0.0, 1.0);
    let inf_var = inf_var_col
        .and_then(|ci| fields.get(ci).copied())
        .filter(|&v| v != "NA")
        .and_then(|v| v.parse::<f64>().ok());
    let (scale_opt, is_valid_peer) = if ignore_inf_var {
        (Some(1.0), false)
    } else if let Some(v_j) = inf_var {
        if v_j.is_finite() && v_j > 1e-12 && v_j <= 0.26 {
            let n_inv = invert_beta_posterior_n_eff(psi_c, num_v, v_j);
            let s = (n_inv / num_v).clamp(0.10, 1.0);
            (Some(s), true)
        } else if (psi_c <= 1e-4 || psi_c >= 1.0 - 1e-4)
            && v_j.is_finite()
            && (0.0..=1e-12).contains(&v_j)
        {
            (None, false)
        } else {
            (Some(1.0), false)
        }
    } else {
        (Some(1.0), false)
    };

    let complexity = fields[9]
        .strip_prefix('K')
        .and_then(|rest| rest.parse::<usize>().ok())
        .unwrap_or(0);
    let entropy = if fields[10] != "NA" {
        fields[10]
            .parse::<f64>()
            .ok()
            .filter(|v| v.is_finite() && *v > 0.0)
            .unwrap_or(0.0)
    } else {
        0.0
    };

    Some(ParsedSampleRow {
        psi: psi_c,
        raw_reads: num_v,
        scale_opt,
        is_valid_peer,
        complexity,
        entropy,
    })
}

/// Sparse accumulator for sample-specific circular back-splicing (`BS`) events.
struct CircEventAccum {
    max_comp: usize,
    max_ent: f64,
    /// Valid samples passing `--min-reads`.
    samples: Vec<SampleObs>,
}

type CircKey = (String, String, String, String);

fn siphon_bs_row(
    circ_map: &mut FxHashMap<CircKey, CircEventAccum>,
    sample_idx: usize,
    fields: &[&str],
    inf_var_col: Option<usize>,
    min_r: f64,
    ignore_inf_var: bool,
) {
    let Some(obs) = parse_psi_row(fields, inf_var_col, min_r, ignore_inf_var) else {
        return;
    };
    let key: CircKey = (
        fields[0].to_owned(),
        fields[1].to_owned(),
        fields[2].to_owned(),
        fields[3].to_owned(),
    );
    let entry = circ_map.entry(key).or_insert_with(|| CircEventAccum {
        max_comp: 0,
        max_ent: 0.0,
        samples: Vec::new(),
    });
    if obs.complexity > entry.max_comp {
        entry.max_comp = obs.complexity;
    }
    if obs.entropy > entry.max_ent {
        entry.max_ent = obs.entropy;
    }
    let rec = SampleObs {
        sample_idx,
        psi: obs.psi,
        raw_reads: obs.raw_reads,
        scale_opt: obs.scale_opt,
        is_valid_peer: obs.is_valid_peer,
    };
    if let Some(existing) = entry.samples.iter_mut().find(|x| x.sample_idx == sample_idx) {
        *existing = rec;
    } else {
        entry.samples.push(rec);
    }
}

#[inline]
fn median_peer_scale(samples: &[SampleObs], ignore_inf_var: bool) -> f64 {
    if ignore_inf_var {
        return 1.0;
    }
    let mut scales: Vec<f64> = samples
        .iter()
        .filter_map(|o| if o.is_valid_peer { o.scale_opt } else { None })
        .collect();
    if scales.is_empty() {
        return 1.0;
    }
    scales.sort_by(f64::total_cmp);
    let mid = scales.len() / 2;
    if scales.len() % 2 == 1 {
        scales[mid]
    } else {
        0.5 * (scales[mid - 1] + scales[mid])
    }
}

#[allow(clippy::too_many_arguments)]
fn finalize_event_from_samples(
    design: &DesignSpec,
    opts: &CohortReadOptions,
    gene: String,
    node: String,
    coord: String,
    strand: String,
    etype: String,
    max_comp: usize,
    max_ent: f64,
    samples: &[SampleObs],
) -> Option<GlmEventData> {
    if design.is_two_group {
        let mut na = 0usize;
        let mut nb = 0usize;
        let mut sum_ra = 0.0f64;
        let mut sum_rb = 0.0f64;
        for o in samples {
            if design.group_a_mask[o.sample_idx] {
                na += 1;
                sum_ra += o.raw_reads;
            } else if design.group_b_mask[o.sample_idx] {
                nb += 1;
                sum_rb += o.raw_reads;
            }
        }
        let min_s = opts.min_samples.max(1);
        if na < min_s || nb < min_s {
            return None;
        }
        let peer_s = median_peer_scale(samples, opts.ignore_inf_var);
        let mut vidx = Vec::with_capacity(samples.len());
        let mut vpsi = Vec::with_capacity(samples.len());
        let mut veff = Vec::with_capacity(samples.len());
        for o in samples {
            vidx.push(o.sample_idx);
            vpsi.push(o.psi);
            let scale = o.scale_opt.unwrap_or(peer_s);
            veff.push((o.raw_reads * scale).max(o.raw_reads.min(1.0)));
        }
        Some(GlmEventData {
            gene,
            node,
            coord,
            strand,
            etype,
            complexity: max_comp,
            entropy: max_ent,
            valid_idx: vidx,
            psi: vpsi,
            eff_reads: veff,
            samp_a: na,
            samp_b: nb,
            mean_reads_a: sum_ra / (na as f64),
            mean_reads_b: sum_rb / (nb as f64),
        })
    } else {
        let nv = samples.len();
        if nv < opts.min_samples.max(2) {
            return None;
        }
        let peer_s = median_peer_scale(samples, opts.ignore_inf_var);
        let mut sum_r = 0.0f64;
        let mut vidx = Vec::with_capacity(nv);
        let mut vpsi = Vec::with_capacity(nv);
        let mut veff = Vec::with_capacity(nv);
        for o in samples {
            sum_r += o.raw_reads;
            vidx.push(o.sample_idx);
            vpsi.push(o.psi);
            let scale = o.scale_opt.unwrap_or(peer_s);
            veff.push((o.raw_reads * scale).max(o.raw_reads.min(1.0)));
        }
        Some(GlmEventData {
            gene,
            node,
            coord,
            strand,
            etype,
            complexity: max_comp,
            entropy: max_ent,
            valid_idx: vidx,
            psi: vpsi,
            eff_reads: veff,
            samp_a: nv,
            samp_b: 0,
            mean_reads_a: sum_r / (nv as f64),
            mean_reads_b: 0.0,
        })
    }
}

/// Read all `.psi`/`.psi.gz` files in lockstep, filtering to whitelisted canonical events passing
/// `--min-reads` (on raw `Total_Reads`) and `--min-samples`.
///
/// Sample-specific circular back-splicing (`BS`) rows are siphoned into a side map during streaming
/// (when `opts.include_circ` is true) so lockstep alignment of the 8 canonical event types is never
/// disturbed, then appended in deterministic sorted order after EOF. Truncated files with missing
/// canonical rows raise an explicit error naming the truncated/mismatched sample.
pub fn read_psi_cohort(design: &DesignSpec, opts: &CohortReadOptions) -> Result<Vec<GlmEventData>> {
    let ns = design.files.len();
    if ns == 0 {
        return Ok(Vec::new());
    }
    let mut streams: Vec<PsiStream> = design
        .files
        .iter()
        .map(|p| PsiStream::open(p))
        .collect::<Result<Vec<_>>>()?;

    let mut canonical_whitelist: FxHashSet<&'static str> =
        DEFAULT_WHITELIST_EVENTS.into_iter().collect();
    if opts.include_utr {
        canonical_whitelist.insert("TS");
        canonical_whitelist.insert("TE");
    }

    let min_r = opts.min_reads as f64;
    let mut events = Vec::new();
    let mut circ_map: FxHashMap<CircKey, CircEventAccum> = FxHashMap::default();
    let mut row_samples: Vec<SampleObs> = Vec::with_capacity(ns);

    loop {
        let mut ref_gene = String::new();
        let mut ref_node = String::new();
        let mut ref_coord = String::new();
        let mut ref_strand = String::new();
        let mut ref_type = String::new();
        let mut s0_eof = false;
        let mut max_comp: usize = 0;
        let mut max_ent: f64 = 0.0;
        row_samples.clear();

        for s in 0..ns {
            let inf_var_col = streams[s].inf_var_col;
            loop {
                if !streams[s].next_line()? {
                    if s == 0 {
                        s0_eof = true;
                        break;
                    } else {
                        return Err(LangurError::InvalidParam(format!(
                            "truncated PSI file '{}': reached EOF early while '{}' still has event ({ref_gene}, {ref_node}, {ref_type})",
                            design.sample_names[s], design.sample_names[0]
                        )));
                    }
                }
                let line = streams[s].line_buf.trim_end_matches(['\r', '\n']);
                let fields: Vec<&str> = line.split('\t').collect();
                if fields.len() < 11 {
                    continue;
                }
                let etype = fields[4];
                if etype == "BS" {
                    if opts.include_circ {
                        siphon_bs_row(
                            &mut circ_map,
                            s,
                            &fields,
                            inf_var_col,
                            min_r,
                            opts.ignore_inf_var,
                        );
                    }
                    continue;
                }
                if !canonical_whitelist.contains(etype) {
                    continue;
                }

                if s == 0 {
                    ref_gene = fields[0].to_owned();
                    ref_node = fields[1].to_owned();
                    ref_coord = fields[2].to_owned();
                    ref_strand = fields[3].to_owned();
                    ref_type = etype.to_owned();
                } else if fields[0] != ref_gene || fields[1] != ref_node || fields[4] != ref_type {
                    return Err(LangurError::InvalidParam(format!(
                        "mismatched events across PSI files: expected ({ref_gene}, {ref_node}, {ref_type}) from {}, got ({}, {}, {}) in {}",
                        design.sample_names[0],
                        fields[0],
                        fields[1],
                        fields[4],
                        design.sample_names[s]
                    )));
                }

                if let Some(obs) = parse_psi_row(&fields, inf_var_col, min_r, opts.ignore_inf_var) {
                    row_samples.push(SampleObs {
                        sample_idx: s,
                        psi: obs.psi,
                        raw_reads: obs.raw_reads,
                        scale_opt: obs.scale_opt,
                        is_valid_peer: obs.is_valid_peer,
                    });
                    if obs.complexity > max_comp {
                        max_comp = obs.complexity;
                    }
                    if obs.entropy > max_ent {
                        max_ent = obs.entropy;
                    }
                }
                break;
            }
            if s0_eof {
                break;
            }
        }

        if s0_eof {
            // Sample 0 hit EOF: drain any trailing BS rows from samples 1..ns and verify no
            // remaining canonical rows exist (which would indicate sample 0 was truncated).
            for s in 1..ns {
                let inf_var_col = streams[s].inf_var_col;
                while streams[s].next_line()? {
                    let line = streams[s].line_buf.trim_end_matches(['\r', '\n']);
                    let fields: Vec<&str> = line.split('\t').collect();
                    if fields.len() < 11 {
                        continue;
                    }
                    let etype = fields[4];
                    if etype == "BS" {
                        if opts.include_circ {
                            siphon_bs_row(
                                &mut circ_map,
                                s,
                                &fields,
                                inf_var_col,
                                min_r,
                                opts.ignore_inf_var,
                            );
                        }
                        continue;
                    }
                    if canonical_whitelist.contains(etype) {
                        return Err(LangurError::InvalidParam(format!(
                            "truncated PSI file '{}': reached EOF early while '{}' still has event ({}, {}, {})",
                            design.sample_names[0],
                            design.sample_names[s],
                            fields[0],
                            fields[1],
                            fields[4]
                        )));
                    }
                }
            }
            break;
        }

        if let Some(ev) = finalize_event_from_samples(
            design,
            opts,
            ref_gene,
            ref_node,
            ref_coord,
            ref_strand,
            ref_type,
            max_comp,
            max_ent,
            &row_samples,
        ) {
            events.push(ev);
        }
    }

    if opts.include_circ && !circ_map.is_empty() {
        let mut circ_entries: Vec<(CircKey, CircEventAccum)> = circ_map.into_iter().collect();
        circ_entries.sort_by(|a, b| a.0.cmp(&b.0));
        for ((gene, node, coord, strand), mut acc) in circ_entries {
            acc.samples.sort_by_key(|x| x.sample_idx);
            if let Some(ev) = finalize_event_from_samples(
                design,
                opts,
                gene,
                node,
                coord,
                strand,
                "BS".to_owned(),
                acc.max_comp,
                acc.max_ent,
                &acc.samples,
            ) {
                events.push(ev);
            }
        }
    }

    Ok(events)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_scale_effective_reads_guards_zero_reads_and_bessel_inf_var() {
        // Zero raw reads must NEVER be inflated to 1.0
        assert_eq!(scale_effective_reads(0.5, 0.0, Some(0.05), false), 0.0);
        // Bessel-corrected Gibbs variance up to 0.2525 must be accepted (not rejected at 0.25)
        let scaled = scale_effective_reads(0.5, 100.0, Some(0.2525), false);
        assert!(
            (10.0..100.0).contains(&scaled),
            "expected Bessel Inf_Var=0.2525 to down-weight 100 reads, got {scaled}"
        );
    }

    #[test]
    fn test_boundary_inf_var_inversion_peer_scale_and_psi_range_guard() {
        use crate::delta::design::build_two_group_design;
        use std::path::PathBuf;

        // 1. Exact beta_posterior_var inversion at boundary psi = 0.01 (no quadratic over-down-weighting)
        let target_n = 40.0;
        let iv = beta_posterior_var(0.01, target_n);
        let got_n = scale_effective_reads(0.01, 100.0, Some(iv), false);
        assert!(
            (got_n - target_n).abs() < 0.05,
            "exact boundary inversion failed: expected {target_n}, got {got_n}"
        );

        // 2. parse_psi_row rejects out-of-range Psi (> 1.0 or < 0.0)
        let row_gt1 = ["G1", "1", "chr1:1-10", "+", "CE", "1.05", "0.0", "0-1", "100", "K0", "0.0", "0.001"];
        let row_lt0 = ["G1", "1", "chr1:1-10", "+", "CE", "-0.05", "0.0", "0-1", "100", "K0", "0.0", "0.001"];
        assert!(parse_psi_row(&row_gt1, Some(11), 10.0, false).is_none());
        assert!(parse_psi_row(&row_lt0, Some(11), 10.0, false).is_none());

        // 3. Peer-scale inheritance on boundary Inf_Var == 0 replicate in finalize_event_from_samples
        //    (and negative Inf_Var must NOT inherit peer scale!)
        let design = build_two_group_design(
            vec![PathBuf::from("a0.psi"), PathBuf::from("a1.psi")],
            vec![PathBuf::from("b0.psi"), PathBuf::from("b1.psi")],
            "A",
            "B",
        )
        .unwrap();
        let opts = CohortReadOptions {
            min_samples: 1,
            min_reads: 10,
            ..Default::default()
        };
        let r0 = parse_psi_row(
            &["G1", "1", "chr1:1-10", "+", "CE", "0.0", "0.0", "0-0", "100", "K0", "0.0", "0.0"],
            Some(11),
            10.0,
            false,
        )
        .unwrap();
        let r1 = parse_psi_row(
            &["G1", "1", "chr1:1-10", "+", "CE", "0.0", "0.0", "0-0", "100", "K0", "0.0", "-0.001"],
            Some(11),
            10.0,
            false,
        )
        .unwrap();
        let iv_25 = format!("{:.8}", beta_posterior_var(0.5, 25.0));
        let r2 = parse_psi_row(
            &["G1", "1", "chr1:1-10", "+", "CE", "0.5", "0.0", "0-1", "100", "K0", "0.0", &iv_25],
            Some(11),
            10.0,
            false,
        )
        .unwrap();
        let r3 = parse_psi_row(
            &["G1", "1", "chr1:1-10", "+", "CE", "0.5", "0.0", "0-1", "100", "K0", "0.0", &iv_25],
            Some(11),
            10.0,
            false,
        )
        .unwrap();
        let mk_obs = |i: usize, r: ParsedSampleRow| SampleObs {
            sample_idx: i,
            psi: r.psi,
            raw_reads: r.raw_reads,
            scale_opt: r.scale_opt,
            is_valid_peer: r.is_valid_peer,
        };
        let samples = vec![mk_obs(0, r0), mk_obs(1, r1), mk_obs(2, r2), mk_obs(3, r3)];
        let ev = finalize_event_from_samples(
            &design,
            &opts,
            "G1".into(),
            "1".into(),
            "chr1:1-100".into(),
            "+".into(),
            "CE".into(),
            0,
            0.5,
            &samples,
        )
        .unwrap();
        assert!(
            (ev.eff_reads[0] - 25.0).abs() < 0.05,
            "boundary Inf_Var=0 sample must inherit median peer scale (~25.0), got {}",
            ev.eff_reads[0]
        );
        assert!(
            (ev.eff_reads[1] - 100.0).abs() < 1e-6,
            "negative Inf_Var sample must NOT inherit peer scale (expected 100.0), got {}",
            ev.eff_reads[1]
        );
    }
}
