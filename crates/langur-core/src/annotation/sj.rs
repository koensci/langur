//! Lightweight splice-junction table supplementation (`--sj`) for `langur index`.
//!
//! Ingests one or more plain or gzipped splice-junction tables — auto-detecting:
//! - **STAR `SJ.out.tab`** (9 cols, 1-based closed intron `[start, end]`, strand `0/1/2`, col 7 unique reads)
//! - **`regtools junctions extract` BED12** (12 cols, 0-based with anchor block overhangs `blockSizes`/`blockStarts`)
//! - **Langur / Whippet `.jnc` / `.jnc.gz`** (`CHROM\tDONOR_COORD\tACCEPTOR_COORD\t...\tREADCOUNT\tSTRAND`, 1-based exon edges)
//! - **BED6 intron files** (`>= 6` cols, 0-based half-open intron `[start, end)`, col 5 score, col 6 strand)
//! - **Simple 4–5 column TSV** (`chrom\tstart\tend\tstrand[\treads]`, 1-based closed intron, or 0-based if `.bed`/`.bed.gz`)
//!
//! Aggregates read counts across multiple input files, assigns junctions to overlapping genes
//! in `O(J log J + G log J)` via binary search, honors strand strictly when present, and
//! keeps annotated splice sites immutable during counting (matching `bam.rs` semantics).

use crate::annotation::RefSet;
use crate::error::{LangurError, Result};
use crate::quant::apa::{parse_pas_bed, strip_chr_prefix, BedPasMap};
use rustc_hash::{FxHashMap, FxHashSet};
use std::io::BufRead;
use std::path::{Path, PathBuf};

/// Explicit or auto-detected input format for `--sj` junction tables.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Default)]
pub enum SjFormat {
    #[default]
    Auto,
    /// STAR `SJ.out.tab` (9 columns, 1-based closed intron `[start, end]`).
    Star,
    /// `regtools junctions extract` BED12 (12 columns, 0-based with anchor overhangs).
    Bed12,
    /// 0-based half-open BED intron file (4–6+ columns, `[intron_start_0b, intron_end_0b)`).
    Bed,
    /// Langur / Whippet `.jnc` / `.jnc.gz` (1-based exon donor/acceptor coordinates).
    Jnc,
    /// Generic 4–5 column 1-based closed intron TSV (`chrom\tstart\tend\tstrand[\treads]`).
    Tsv,
}

impl SjFormat {
    pub fn parse_flag(s: &str) -> Result<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "auto" => Ok(Self::Auto),
            "star" | "sj" | "sj.out.tab" => Ok(Self::Star),
            "bed12" | "regtools" => Ok(Self::Bed12),
            "bed" | "bed6" => Ok(Self::Bed),
            "jnc" | "langur" | "whippet" => Ok(Self::Jnc),
            "tsv" | "tab" => Ok(Self::Tsv),
            other => Err(LangurError::InvalidParam(format!(
                "unknown --sj-format '{other}' (expected auto, star, bed12, bed, jnc, or tsv)"
            ))),
        }
    }
}

/// Options controlling splice-junction table supplementation (`--sj`).
#[derive(Clone, Debug)]
pub struct SjSupplementOptions {
    /// Minimum aggregated spliced read support required to add a novel splice site (default 1).
    pub min_reads: usize,
    /// Minimum depth-invariant fraction of reads at the annotated donor/acceptor anchor
    /// required to admit a novel junction (default `0.0` = disabled; must be in `[0.0, 1.0)`).
    pub min_frac: f64,
    /// If `true`, allow junctions where neither donor nor acceptor is annotated (`--sj-both-novel`).
    /// Default `false` (requires at least one annotated splice site in the gene, matching `--bam`).
    pub allow_both_novel: bool,
    /// Input table format (default `Auto`).
    pub format: SjFormat,
    /// Optional PAS cleavage-site BED file (PolyASite 2.0 / PolyA_DB / `discover --pas-out`;
    /// plain or `.gz`) used alongside `--sj` to bound orphan intronic spliced-IPA acceptors
    /// (e.g. *STMN2* cryptic exon 2a) into exact `AL` terminal exons instead of stretching to
    /// the next exon as `AA`.
    pub pas_bed: Option<PathBuf>,
    /// Minimum BED column-5 score required for `--pas` sites when bounding orphan spliced IPA
    /// (default `0.0` = keep all).
    pub pas_min_score: f64,
}

impl Default for SjSupplementOptions {
    fn default() -> Self {
        Self {
            min_reads: 1,
            min_frac: 0.0,
            allow_both_novel: false,
            format: SjFormat::Auto,
            pas_bed: None,
            pas_min_score: 0.0,
        }
    }
}

/// Minimum distance (bp) from an orphan intronic novel acceptor to the next downstream boundary
/// before searching `--pas` for spliced-IPA termination (protects proximal *SF3B1*/U2AF1 `AA` sites).
const SPLICED_IPA_MIN_NEXT_BOUNDARY_DIST: u32 = 250;
/// Minimum synthesized spliced-IPA terminal exon span (bp) from orphan splice site to PAS cleavage.
const SPLICED_IPA_MIN_EXON_LEN: u32 = 50;
/// Maximum synthesized spliced-IPA terminal exon span (bp) from orphan splice site to PAS cleavage.
const SPLICED_IPA_MAX_EXON_LEN: u32 = 3_000;
/// Minimum intronic clearance (bp) between synthesized spliced-IPA PAS and the next downstream boundary.
const SPLICED_IPA_MIN_BOUNDARY_GAP: u32 = 100;

#[inline]
fn pos_in_merged_exons(merged_exons: &[(u32, u32)], pos: u32) -> bool {
    let idx = merged_exons.partition_point(|&(s, _)| s <= pos);
    idx > 0 && merged_exons[idx - 1].1 >= pos
}

fn build_merged_exons(exons: &[(u32, u32)]) -> Vec<(u32, u32)> {
    let mut sorted: Vec<(u32, u32)> = exons.to_vec();
    sorted.sort_unstable();
    let mut merged: Vec<(u32, u32)> = Vec::with_capacity(sorted.len());
    for (s, e) in sorted {
        if let Some(last) = merged.last_mut() {
            if s <= last.1.saturating_add(1) {
                last.1 = last.1.max(e);
                continue;
            }
        }
        merged.push((s, e));
    }
    merged
}

#[derive(Copy, Clone, Debug, Eq, PartialEq)]
struct ParsedJunction {
    /// 1-based genomic coordinate of the left flanking exon's last base (`intron_start_1b - 1`).
    donor: u32,
    /// 1-based genomic coordinate of the right flanking exon's first base (`intron_end_1b + 1`).
    accep: u32,
    /// `Some(true)` for `+`, `Some(false)` for `-`, `None` for unstranded/unknown.
    strand: Option<bool>,
    /// Supporting spliced read count.
    reads: usize,
}

fn open_text_or_gz(path: &Path) -> Result<std::io::BufReader<Box<dyn std::io::Read + Send>>> {
    crate::annotate::open_text_or_gz_fifo_safe(path)
}

#[inline]
fn parse_strand_token(tok: &str) -> Option<Option<bool>> {
    match tok.trim() {
        "+" => Some(Some(true)),
        "-" => Some(Some(false)),
        "." | "?" | "NA" | "*" => Some(None),
        _ => None,
    }
}

#[inline]
fn parse_read_count(tok: &str) -> Option<usize> {
    let t = tok.trim();
    if let Ok(u) = t.parse::<usize>() {
        return Some(u);
    }
    if let Ok(f) = t.parse::<f64>() {
        if f.is_finite() && f >= 0.0 {
            return Some(if f > 0.0 && f < 1.0 {
                1
            } else if f >= (u64::MAX as f64) {
                usize::MAX
            } else {
                (f.round() as u64).min(usize::MAX as u64) as usize
            });
        }
    }
    None
}

fn path_looks_like_bed(path: &Path) -> bool {
    let s = path.to_string_lossy().to_ascii_lowercase();
    s.ends_with(".bed") || s.ends_with(".bed.gz")
}

fn path_looks_like_jnc(path: &Path) -> bool {
    let s = path.to_string_lossy().to_ascii_lowercase();
    s.ends_with(".jnc") || s.ends_with(".jnc.gz")
}

fn looks_like_header(cols: &[&str]) -> bool {
    if cols.len() < 3 {
        return false;
    }
    let c0 = cols[0].trim().to_ascii_lowercase();
    let c1_num = cols[1].trim().parse::<u64>().is_ok();
    let c2_num = cols[2].trim().parse::<u64>().is_ok();
    if c1_num && c2_num {
        return false;
    }
    matches!(
        c0.as_str(),
        "chr" | "chrom" | "chromosome" | "seqname" | "contig" | "rname"
    ) || (!c1_num && !c2_num)
}

fn header_indicates_jnc(cols: &[&str]) -> bool {
    if cols.len() < 3 {
        return false;
    }
    let c1 = cols[1].trim().to_ascii_lowercase();
    let c2 = cols[2].trim().to_ascii_lowercase();
    c1.contains("donor") && c2.contains("acceptor")
}

fn detect_row_format(cols: &[&str], path: &Path, saw_jnc_header: bool) -> SjFormat {
    if saw_jnc_header || (path_looks_like_jnc(path) && cols.len() >= 6) {
        return SjFormat::Jnc;
    }
    // regtools BED12: >= 12 cols with valid strand, thickStart/thickEnd, and integer blockCount
    // (allows row 1 to have blockCount != 2 without misclassifying the whole file as BED6)
    if cols.len() >= 12
        && matches!(cols[5].trim(), "+" | "-" | "." | "?")
        && cols[6].trim().parse::<u32>().is_ok()
        && cols[7].trim().parse::<u32>().is_ok()
        && cols[9].trim().parse::<u32>().is_ok()
    {
        return SjFormat::Bed12;
    }
    // STAR SJ.out.tab: exactly 9 cols, col3 in 0..=2, col4 in 0..=6, col5 in 0..=1, cols 6..9 numeric
    if cols.len() == 9
        && matches!(cols[3].trim(), "0" | "1" | "2")
        && matches!(cols[4].trim(), "0" | "1" | "2" | "3" | "4" | "5" | "6")
        && matches!(cols[5].trim(), "0" | "1")
        && cols[6].trim().parse::<usize>().is_ok()
        && cols[7].trim().parse::<usize>().is_ok()
        && cols[8].trim().parse::<usize>().is_ok()
    {
        return SjFormat::Star;
    }
    // Standard 0-based BED6 (col 5 is strand +/-/./?)
    if cols.len() >= 6 && matches!(cols[5].trim(), "+" | "-" | "." | "?") {
        return SjFormat::Bed;
    }
    if path_looks_like_bed(path) {
        return SjFormat::Bed;
    }
    SjFormat::Tsv
}

fn parse_sj_row(
    cols: &[&str],
    fmt: SjFormat,
    path: &Path,
    line_no: usize,
) -> Result<Option<(String, ParsedJunction)>> {
    if cols.len() < 3 {
        return Err(LangurError::InvalidParam(format!(
            "SJ parse error {} line {}: expected at least 3 tab-separated columns, found {}",
            path.display(),
            line_no,
            cols.len()
        )));
    }
    let chrom = cols[0].trim();
    if chrom.is_empty() {
        return Ok(None);
    }
    let start: u32 = cols[1].trim().parse().map_err(|_| {
        LangurError::InvalidParam(format!(
            "SJ parse error {} line {}: invalid start coordinate '{}'",
            path.display(),
            line_no,
            cols[1]
        ))
    })?;
    let end: u32 = cols[2].trim().parse().map_err(|_| {
        LangurError::InvalidParam(format!(
            "SJ parse error {} line {}: invalid end coordinate '{}'",
            path.display(),
            line_no,
            cols[2]
        ))
    })?;

    let (donor, accep, strand, reads) = match fmt {
        SjFormat::Star => {
            if cols.len() < 7 {
                return Err(LangurError::InvalidParam(format!(
                    "STAR SJ parse error {} line {}: expected >= 7 columns, found {}",
                    path.display(),
                    line_no,
                    cols.len()
                )));
            }
            if start < 2 || end < start {
                return Ok(None);
            }
            let donor = start - 1;
            let Some(accep) = end.checked_add(1) else {
                return Ok(None);
            };
            let strand = match cols[3].trim() {
                "1" => Some(true),
                "2" => Some(false),
                _ => None,
            };
            let reads = cols[6].trim().parse::<usize>().unwrap_or(0);
            (donor, accep, strand, reads)
        }
        SjFormat::Bed12 => {
            if cols.len() < 12 {
                return Err(LangurError::InvalidParam(format!(
                    "BED12 SJ parse error {} line {}: expected 12 columns, found {}",
                    path.display(),
                    line_no,
                    cols.len()
                )));
            }
            if cols[9].trim() != "2" {
                return Ok(None);
            }
            let bs: Vec<u32> = cols[10]
                .trim()
                .trim_end_matches(',')
                .split(',')
                .filter_map(|t| t.trim().parse::<u32>().ok())
                .collect();
            let bstarts: Vec<u32> = cols[11]
                .trim()
                .trim_end_matches(',')
                .split(',')
                .filter_map(|t| t.trim().parse::<u32>().ok())
                .collect();
            if bs.len() < 2 || bstarts.len() < 2 {
                return Err(LangurError::InvalidParam(format!(
                    "BED12 SJ parse error {} line {}: malformed blockSizes/blockStarts",
                    path.display(),
                    line_no
                )));
            }
            // 0-based block1 = [start, start + bs[0]) -> 1-based last exon base = start + bs[0]
            // 0-based block2 = [start + bstarts[1], ...) -> 1-based first exon base = start + bstarts[1] + 1
            let Some(donor) = start.checked_add(bs[0]) else {
                return Ok(None);
            };
            let Some(accep) = start.checked_add(bstarts[1]).and_then(|v| v.checked_add(1)) else {
                return Ok(None);
            };
            if donor == u32::MAX || accep <= donor + 1 {
                return Ok(None);
            }
            let strand = parse_strand_token(cols[5]).unwrap_or(None);
            let reads = parse_read_count(cols[4]).unwrap_or(1);
            (donor, accep, strand, reads)
        }
        SjFormat::Jnc => {
            if cols.len() < 6 {
                return Err(LangurError::InvalidParam(format!(
                    "JNC parse error {} line {}: expected >= 6 columns, found {}",
                    path.display(),
                    line_no,
                    cols.len()
                )));
            }
            // Skip circular back-splicing junctions (donor >= accep or :CIRC_BS)
            if cols[3].ends_with(":CIRC_BS") || start == u32::MAX || end <= start + 1 {
                return Ok(None);
            }
            let reads = parse_read_count(cols[4]).unwrap_or(1);
            let strand = parse_strand_token(cols[5]).unwrap_or(None);
            (start, end, strand, reads)
        }
        SjFormat::Bed => {
            // 0-based half-open intron [start, end) -> donor = start, accep = end + 1
            if start == 0 || end <= start {
                return Ok(None);
            }
            let donor = start;
            let Some(accep) = end.checked_add(1) else {
                return Ok(None);
            };
            let (strand, reads) = if cols.len() >= 6 {
                let st = parse_strand_token(cols[5]).unwrap_or(None);
                let rd = parse_read_count(cols[4]).unwrap_or(1);
                (st, rd)
            } else if cols.len() >= 4 {
                if let Some(st) = parse_strand_token(cols[3]) {
                    let rd = cols.get(4).and_then(|s| parse_read_count(s)).unwrap_or(1);
                    (st, rd)
                } else {
                    let rd = cols.get(4).and_then(|s| parse_read_count(s)).unwrap_or(1);
                    (None, rd)
                }
            } else {
                (None, 1)
            };
            (donor, accep, strand, reads)
        }
        SjFormat::Tsv | SjFormat::Auto => {
            // 1-based closed intron [start, end] -> donor = start - 1, accep = end + 1
            if start < 2 || end < start {
                return Ok(None);
            }
            let donor = start - 1;
            let Some(accep) = end.checked_add(1) else {
                return Ok(None);
            };
            let strand = cols
                .get(3)
                .and_then(|s| parse_strand_token(s))
                .unwrap_or(None);
            let reads = cols
                .get(4)
                .and_then(|s| parse_read_count(s))
                .unwrap_or(1);
            (donor, accep, strand, reads)
        }
    };

    if donor == 0 || donor == u32::MAX || accep <= donor + 1 || reads == 0 {
        return Ok(None);
    }

    Ok(Some((
        chrom.to_owned(),
        ParsedJunction {
            donor,
            accep,
            strand,
            reads,
        },
    )))
}

/// Supplement a `RefSet` in place with novel donor/acceptor splice sites from one or more
/// splice-junction tables (`STAR SJ.out.tab`, `regtools` BED12, Langur `.jnc.gz`, BED6, or TSV).
///
/// Aggregates read support across all provided files, assigns junctions to overlapping genes
/// via binary search, and appends novel sites cleanly (composing with `--bam` if both are used).
/// Returns `(total_novel_ss_added, total_unique_junctions_loaded)`.
pub fn supplement_refset_from_sj(
    refset: &mut RefSet,
    sj_paths: &[PathBuf],
    opts: &SjSupplementOptions,
) -> Result<(usize, usize)> {
    if !opts.min_frac.is_finite() || opts.min_frac < 0.0 || opts.min_frac >= 1.0 {
        return Err(LangurError::InvalidParam(format!(
            "--sj-min-frac must be in [0.0, 1.0), got {}",
            opts.min_frac
        )));
    }
    if !opts.pas_min_score.is_finite() || opts.pas_min_score < 0.0 {
        return Err(LangurError::InvalidParam(format!(
            "--pas-min-score must be finite and >= 0, got {}",
            opts.pas_min_score
        )));
    }
    if sj_paths.is_empty() {
        return Ok((0, 0));
    }
    let pas_map: Option<BedPasMap> = match opts.pas_bed.as_ref() {
        Some(p) => Some(parse_pas_bed(p)?),
        None => None,
    };

    // Aggregate read counts across all input files by (chrom, donor, accep, strand_code).
    // When `opts.min_frac > 0.0`, also track per-file maximum anchor fractions (`max_don_frac_pos`,
    // `max_don_frac_neg`, `max_acc_frac_pos`, `max_acc_frac_neg`) so multi-file cohorts never
    // dilute condition-specific cryptic exons across control samples.
    // strand_code: 0 = unstranded, 1 = '+', 2 = '-'
    #[derive(Default)]
    struct AggJnc {
        reads: usize,
        max_don_frac_pos: f64,
        max_don_frac_neg: f64,
        max_acc_frac_pos: f64,
        max_acc_frac_neg: f64,
    }
    let mut agg: FxHashMap<(String, u32, u32, u8), AggJnc> = FxHashMap::default();

    for path in sj_paths {
        let reader = open_text_or_gz(path)?;
        let mut resolved_fmt = opts.format;
        let mut saw_jnc_header = false;
        let mut saw_first_data = false;
        let mut file_jncs: FxHashMap<(String, u32, u32, u8), usize> = FxHashMap::default();

        for (idx, line_res) in reader.lines().enumerate() {
            let line_no = idx + 1;
            let mut line = line_res?;
            if idx == 0 {
                if let Some(stripped) = line.strip_prefix('\u{FEFF}') {
                    line = stripped.to_owned();
                }
            }
            let trimmed = line.trim();
            if trimmed.is_empty()
                || trimmed.starts_with('#')
                || trimmed.starts_with("track ")
                || trimmed.starts_with("browser ")
            {
                continue;
            }
            let cols: Vec<&str> = trimmed.split('\t').collect();
            if !saw_first_data && looks_like_header(&cols) {
                if header_indicates_jnc(&cols) {
                    saw_jnc_header = true;
                }
                continue;
            }
            saw_first_data = true;
            if resolved_fmt == SjFormat::Auto {
                resolved_fmt = detect_row_format(&cols, path, saw_jnc_header);
            }
            if let Some((chrom, jnc)) = parse_sj_row(&cols, resolved_fmt, path, line_no)? {
                let sc: u8 = match jnc.strand {
                    Some(true) => 1,
                    Some(false) => 2,
                    None => 0,
                };
                let entry = file_jncs
                    .entry((chrom, jnc.donor, jnc.accep, sc))
                    .or_insert(0);
                *entry = entry.saturating_add(jnc.reads);
            }
        }

        if opts.min_frac > 0.0 && !file_jncs.is_empty() {
            // Compute per-file strand-aware donor and acceptor totals: [unstranded, +, -]
            let mut file_don_tot: FxHashMap<(&str, u32), [usize; 3]> = FxHashMap::default();
            let mut file_acc_tot: FxHashMap<(&str, u32), [usize; 3]> = FxHashMap::default();
            for ((chrom, don, acc, sc), &r) in &file_jncs {
                let slot = (*sc as usize).min(2);
                let dt = file_don_tot.entry((chrom.as_str(), *don)).or_insert([0; 3]);
                dt[slot] = dt[slot].saturating_add(r);
                let at = file_acc_tot.entry((chrom.as_str(), *acc)).or_insert([0; 3]);
                at[slot] = at[slot].saturating_add(r);
            }
            for ((chrom, don, acc, sc), &r) in &file_jncs {
                let dt = file_don_tot[&(chrom.as_str(), *don)];
                let at = file_acc_tot[&(chrom.as_str(), *acc)];
                let d_pos = (dt[1].saturating_add(dt[0])).max(1) as f64;
                let d_neg = (dt[2].saturating_add(dt[0])).max(1) as f64;
                let a_pos = (at[1].saturating_add(at[0])).max(1) as f64;
                let a_neg = (at[2].saturating_add(at[0])).max(1) as f64;
                let e = agg
                    .entry((chrom.clone(), *don, *acc, *sc))
                    .or_default();
                e.reads = e.reads.saturating_add(r);
                e.max_don_frac_pos = e.max_don_frac_pos.max((r as f64) / d_pos);
                e.max_don_frac_neg = e.max_don_frac_neg.max((r as f64) / d_neg);
                e.max_acc_frac_pos = e.max_acc_frac_pos.max((r as f64) / a_pos);
                e.max_acc_frac_neg = e.max_acc_frac_neg.max((r as f64) / a_neg);
            }
        } else {
            for ((chrom, don, acc, sc), r) in file_jncs {
                let e = agg.entry((chrom, don, acc, sc)).or_default();
                e.reads = e.reads.saturating_add(r);
            }
        }
    }

    let total_jncs = agg.len();
    if total_jncs == 0 {
        return Ok((0, 0));
    }

    struct IndexedJunction {
        donor: u32,
        accep: u32,
        strand: Option<bool>,
        reads: usize,
        max_don_frac_pos: f64,
        max_don_frac_neg: f64,
        max_acc_frac_pos: f64,
        max_acc_frac_neg: f64,
    }

    // Group aggregated junctions by chromosome and sort by donor coordinate for O(log J) gene queries
    let mut by_chrom: FxHashMap<String, Vec<IndexedJunction>> = FxHashMap::default();
    for ((chrom, donor, accep, sc), a) in agg {
        let strand = match sc {
            1 => Some(true),
            2 => Some(false),
            _ => None,
        };
        by_chrom.entry(chrom).or_default().push(IndexedJunction {
            donor,
            accep,
            strand,
            reads: a.reads,
            max_don_frac_pos: a.max_don_frac_pos,
            max_don_frac_neg: a.max_don_frac_neg,
            max_acc_frac_pos: a.max_acc_frac_pos,
            max_acc_frac_neg: a.max_acc_frac_neg,
        });
    }
    for list in by_chrom.values_mut() {
        list.sort_unstable_by_key(|j| (j.donor, j.accep, j.strand));
    }

    let one_known_required = !opts.allow_both_novel;
    let mut total_novel_ss = 0usize;
    let mut saw_annotated_intron = false;

    for gene in &mut refset.genes {
        let Some(jncs) = by_chrom.get(&gene.chrom) else {
            continue;
        };
        let (min_s, max_e) = gene.genomic_span();
        if min_s == 0 || max_e < min_s {
            continue;
        }

        // Keep known donor/acceptor sets separate and immutable during accumulation
        // (prevents low-count noise chaining and cross-role donor/acceptor anchor mismatches).
        let anno_don_set: FxHashSet<u32> = gene.don.iter().copied().collect();
        let anno_acc_set: FxHashSet<u32> = gene.acc.iter().copied().collect();
        let anno_introns: FxHashSet<(u32, u32)> = if opts.min_frac > 0.0 && !saw_annotated_intron {
            let mut s = FxHashSet::default();
            for tx in &gene.reftx {
                let n_ex = tx.don.len().min(tx.acc.len());
                for k in 0..n_ex.saturating_sub(1) {
                    s.insert((tx.don[k], tx.acc[k + 1]));
                }
            }
            s
        } else {
            FxHashSet::default()
        };
        let mut novel_don_counts: FxHashMap<u32, usize> = FxHashMap::default();
        let mut novel_acc_counts: FxHashMap<u32, usize> = FxHashMap::default();

        // Allow flanking junctions (e.g. `langur discover --flank-pad`) anchored at a known
        // splice site inside `[min_s, max_e]` whose novel partner extends outside the gene span.
        const FLANK_SJ_MAX_DIST: u32 = 250_000;
        const SYNTH_FLANK_EXON_LEN: u32 = 150;
        let scan_lo = min_s.saturating_sub(FLANK_SJ_MAX_DIST);
        let scan_hi = max_e.saturating_add(FLANK_SJ_MAX_DIST);

        let start_idx = jncs.partition_point(|j| j.donor < scan_lo);

        for j in &jncs[start_idx..] {
            if j.donor > max_e {
                break;
            }
            if j.accep < min_s || j.accep > scan_hi {
                continue;
            }
            // Honor explicit junction strand strictly; accept unstranded (None) junctions
            // if they fall within the gene span and pass known-site filtering.
            if let Some(j_pos) = j.strand {
                if j_pos != gene.strand {
                    continue;
                }
            }
            if opts.min_frac > 0.0 && !saw_annotated_intron && anno_introns.contains(&(j.donor, j.accep)) {
                saw_annotated_intron = true;
            }
            let d_known = anno_don_set.contains(&j.donor);
            let a_known = anno_acc_set.contains(&j.accep);
            // Flanking junctions extending outside `[min_s, max_e]` MUST be anchored at a known
            // splice site on the inside end so unrelated neighboring genes' junctions are never pulled in.
            if j.donor < min_s && !a_known {
                continue;
            }
            if j.accep > max_e && !d_known {
                continue;
            }
            if one_known_required && !d_known && !a_known {
                continue;
            }
            if opts.min_frac > 0.0 {
                let frac_d = if gene.strand {
                    j.max_don_frac_pos
                } else {
                    j.max_don_frac_neg
                };
                let frac_a = if gene.strand {
                    j.max_acc_frac_pos
                } else {
                    j.max_acc_frac_neg
                };
                let pass = match (d_known, a_known) {
                    (true, false) => frac_d >= opts.min_frac,
                    (false, true) => frac_a >= opts.min_frac,
                    (true, true) => frac_d.max(frac_a) >= opts.min_frac,
                    (false, false) => true,
                };
                if !pass {
                    continue;
                }
            }
            let d_cnt = novel_don_counts.entry(j.donor).or_insert(0);
            *d_cnt = d_cnt.saturating_add(j.reads);
            let a_cnt = novel_acc_counts.entry(j.accep).or_insert(0);
            *a_cnt = a_cnt.saturating_add(j.reads);
        }

        if novel_don_counts.is_empty() && novel_acc_counts.is_empty() {
            continue;
        }

        let mut new_don: Vec<u32> = novel_don_counts
            .into_iter()
            .filter(|&(pos, cnt)| cnt >= opts.min_reads && pos >= scan_lo && pos <= max_e)
            .map(|(pos, _)| pos)
            .collect();
        let mut new_acc: Vec<u32> = novel_acc_counts
            .into_iter()
            .filter(|&(pos, cnt)| cnt >= opts.min_reads && pos >= min_s && pos <= scan_hi)
            .map(|(pos, _)| pos)
            .collect();

        if new_don.is_empty() && new_acc.is_empty() {
            continue;
        }

        new_don.sort_unstable();
        new_acc.sort_unstable();

        // Synthesize flanking terminal exons (AF/AL) for novel sites outside `[min_s, max_e]`
        let mut added_flank_exons = false;
        for &d in &new_don {
            if d < min_s {
                let flank_s = d.saturating_sub(SYNTH_FLANK_EXON_LEN - 1).max(1);
                gene.txst.push(flank_s);
                gene.exons.push((flank_s, d));
                added_flank_exons = true;
            }
        }
        for &a in &new_acc {
            if a > max_e {
                let flank_e = a.saturating_add(SYNTH_FLANK_EXON_LEN - 1);
                gene.txen.push(flank_e);
                gene.exons.push((a, flank_e));
                added_flank_exons = true;
            }
        }
        if added_flank_exons {
            gene.txst.sort_unstable();
            gene.txst.dedup();
            gene.txen.sort_unstable();
            gene.txen.dedup();
            gene.exons.sort_unstable();
            let mut merged: Vec<(u32, u32)> = Vec::with_capacity(gene.exons.len());
            for (s, e) in gene.exons.drain(..) {
                if let Some(last) = merged.last_mut() {
                    if s <= last.1.saturating_add(1) {
                        last.1 = last.1.max(e);
                        continue;
                    }
                }
                merged.push((s, e));
            }
            gene.exons = merged;
        }

        let prev_don_len = gene.don.len();
        let prev_acc_len = gene.acc.len();

        gene.don.extend_from_slice(&new_don);
        gene.don.sort_unstable();
        gene.don.dedup();
        gene.acc.extend_from_slice(&new_acc);
        gene.acc.sort_unstable();
        gene.acc.dedup();

        // Bound orphan intronic spliced-IPA acceptors (e.g. STMN2 cryptic exon 2a) via `--pas`:
        // - `+` strand: strictly novel internal intronic `a` in `new_acc` whose next downstream
        //   boundary is NOT a `don`/`txen` (so paired cryptic `CE`s are never split) and lies
        //   `>= 250 bp` away (protecting proximal *SF3B1*/U2AF1 novel `AA` sites).
        // - `-` strand: exact genomic mirror — strictly novel internal intronic `d` in `new_don`
        //   (transcript 3'SS acceptor) whose next upstream-genomic boundary is NOT an `acc`/`txst`
        //   and lies `>= 250 bp` away.
        // Synthesizes `(a, pas)` / `(pas, d)` with `txen`/`txst` so `builder.rs` emits `(LR, SR)` = `AL`.
        if let Some(ref pmap) = pas_map {
            let chrom_key = strip_chr_prefix(&gene.chrom).to_owned();
            if let Some(sites) = pmap.get(&(chrom_key, gene.strand)) {
                // Keep `merged_exons`, `gene.txst`, `gene.txen`, `gene.don`, and `gene.acc`
                // strictly immutable and sorted throughout the bounding loop so `partition_point`
                // and `binary_search` invariants always hold across multi-isoform and multi-site genes.
                let merged_exons = build_merged_exons(&gene.exons);
                let mut all_bounds: Vec<u32> = Vec::with_capacity(
                    gene.acc.len() + gene.don.len() + gene.txst.len() + gene.txen.len(),
                );
                all_bounds.extend_from_slice(&gene.acc);
                all_bounds.extend_from_slice(&gene.don);
                all_bounds.extend_from_slice(&gene.txst);
                all_bounds.extend_from_slice(&gene.txen);
                all_bounds.sort_unstable();
                all_bounds.dedup();

                let mut pending_txst: Vec<u32> = Vec::new();
                let mut pending_txen: Vec<u32> = Vec::new();
                let mut pending_exons: Vec<(u32, u32)> = Vec::new();

                if gene.strand {
                    for &a in &new_acc {
                        if anno_acc_set.contains(&a)
                            || a <= min_s
                            || a >= max_e
                            || pos_in_merged_exons(&merged_exons, a)
                            || gene.don.binary_search(&a).is_ok()
                            || gene.txen.binary_search(&a).is_ok()
                        {
                            continue;
                        }
                        let nb_idx = all_bounds.partition_point(|&b| b <= a);
                        if nb_idx >= all_bounds.len() {
                            continue;
                        }
                        let next_b = all_bounds[nb_idx];
                        if next_b.saturating_sub(a) < SPLICED_IPA_MIN_NEXT_BOUNDARY_DIST {
                            continue;
                        }
                        // Skip if `a` is already closed by a downstream donor (cryptic CE) or txen
                        if gene.don.binary_search(&next_b).is_ok()
                            || gene.txen.binary_search(&next_b).is_ok()
                        {
                            continue;
                        }
                        let win_lo = a.saturating_add(SPLICED_IPA_MIN_EXON_LEN);
                        let win_hi = a
                            .saturating_add(SPLICED_IPA_MAX_EXON_LEN)
                            .min(next_b.saturating_sub(SPLICED_IPA_MIN_BOUNDARY_GAP));
                        if win_lo > win_hi {
                            continue;
                        }
                        let lo_idx = sites.partition_point(|s| s.cleavage_1based < win_lo);
                        let mut best: Option<(u32, f64)> = None;
                        for s in &sites[lo_idx..] {
                            if s.cleavage_1based > win_hi {
                                break;
                            }
                            if s.score < opts.pas_min_score {
                                continue;
                            }
                            let better = match best {
                                None => true,
                                Some((bp, bs)) => {
                                    s.score > bs
                                        || (s.score == bs && s.cleavage_1based < bp)
                                }
                            };
                            if better {
                                best = Some((s.cleavage_1based, s.score));
                            }
                        }
                        if let Some((pas_pos, _)) = best {
                            pending_txen.push(pas_pos);
                            pending_exons.push((a, pas_pos));
                        }
                    }
                } else {
                    for &d in &new_don {
                        if anno_don_set.contains(&d)
                            || d <= min_s
                            || d >= max_e
                            || pos_in_merged_exons(&merged_exons, d)
                            || gene.acc.binary_search(&d).is_ok()
                            || gene.txst.binary_search(&d).is_ok()
                        {
                            continue;
                        }
                        let pb_idx = all_bounds.partition_point(|&b| b < d);
                        if pb_idx == 0 {
                            continue;
                        }
                        let prev_b = all_bounds[pb_idx - 1];
                        if d.saturating_sub(prev_b) < SPLICED_IPA_MIN_NEXT_BOUNDARY_DIST {
                            continue;
                        }
                        // Skip if `d` is already closed on its 3'-transcript (genomic-left) side by an acc (CE) or txst
                        if gene.acc.binary_search(&prev_b).is_ok()
                            || gene.txst.binary_search(&prev_b).is_ok()
                        {
                            continue;
                        }
                        let win_lo = d
                            .saturating_sub(SPLICED_IPA_MAX_EXON_LEN)
                            .max(prev_b.saturating_add(SPLICED_IPA_MIN_BOUNDARY_GAP));
                        let win_hi = d.saturating_sub(SPLICED_IPA_MIN_EXON_LEN);
                        if win_lo > win_hi {
                            continue;
                        }
                        let lo_idx = sites.partition_point(|s| s.cleavage_1based < win_lo);
                        let mut best: Option<(u32, f64)> = None;
                        for s in &sites[lo_idx..] {
                            if s.cleavage_1based > win_hi {
                                break;
                            }
                            if s.score < opts.pas_min_score {
                                continue;
                            }
                            let better = match best {
                                None => true,
                                Some((bp, bs)) => {
                                    s.score > bs
                                        || (s.score == bs && s.cleavage_1based > bp)
                                }
                            };
                            if better {
                                best = Some((s.cleavage_1based, s.score));
                            }
                        }
                        if let Some((pas_pos, _)) = best {
                            pending_txst.push(pas_pos);
                            pending_exons.push((pas_pos, d));
                        }
                    }
                }

                if !pending_exons.is_empty() {
                    gene.txst.extend_from_slice(&pending_txst);
                    gene.txst.sort_unstable();
                    gene.txst.dedup();
                    gene.txen.extend_from_slice(&pending_txen);
                    gene.txen.sort_unstable();
                    gene.txen.dedup();
                    gene.exons.extend_from_slice(&pending_exons);
                    gene.exons = build_merged_exons(&gene.exons);
                }
            }
        }

        // Re-clean txst/txen against updated splice sites
        let updated_acc: FxHashSet<u32> = gene.acc.iter().copied().collect();
        let updated_don: FxHashSet<u32> = gene.don.iter().copied().collect();
        gene.txst.retain(|x| !updated_acc.contains(x));
        gene.txen.retain(|x| !updated_don.contains(x));

        // Append newly added sites (preserving any previously added `--bam` novel sites)
        for x in new_don {
            if !anno_don_set.contains(&x) {
                gene.novel_don.push(x);
            }
        }
        gene.novel_don.sort_unstable();
        gene.novel_don.dedup();

        for x in new_acc {
            if !anno_acc_set.contains(&x) {
                gene.novel_acc.push(x);
            }
        }
        gene.novel_acc.sort_unstable();
        gene.novel_acc.dedup();

        total_novel_ss += (gene.don.len() - prev_don_len) + (gene.acc.len() - prev_acc_len);
    }

    if opts.min_frac > 0.0 && !saw_annotated_intron {
        eprintln!(
            "langur index: WARNING — --sj-min-frac {:.4} saw 0 annotated junctions across --sj inputs \
             (novel-only tables such as `langur discover` output lack annotated anchor counts; filter with `langur discover --min-frac` instead).",
            opts.min_frac
        );
    }

    Ok((total_novel_ss, total_jncs))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::annotation::{load_gtf_file, GtfOptions};
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::io::Write;

    /// Build a minimal 2-gene GTF (+ strand G_POS, - strand G_NEG), each with exons
    /// [101, 300] and [701, 900], so a cryptic exon [451, 550] connects via junctions:
    ///   intron 1: 1-based [301, 450] -> donor=300, accep=451
    ///   intron 2: 1-based [551, 700] -> donor=550, accep=701
    fn write_test_gtf(path: &Path) {
        let gtf = "\
chr1\tsrc\texon\t101\t300\t.\t+\t.\tgene_id \"G_POS\"; transcript_id \"T1\";\n\
chr1\tsrc\texon\t701\t900\t.\t+\t.\tgene_id \"G_POS\"; transcript_id \"T1\";\n\
chr2\tsrc\texon\t101\t300\t.\t-\t.\tgene_id \"G_NEG\"; transcript_id \"T2\";\n\
chr2\tsrc\texon\t701\t900\t.\t-\t.\tgene_id \"G_NEG\"; transcript_id \"T2\";\n";
        std::fs::write(path, gtf).unwrap();
    }

    #[test]
    fn test_all_five_sj_formats_resolve_exact_cryptic_exon_coordinates() {
        let dir = tempfile::tempdir().unwrap();
        let gtf_path = dir.path().join("genes.gtf");
        write_test_gtf(&gtf_path);

        // 1. STAR SJ.out.tab (1-based closed intron [301, 450] and [551, 700])
        let star_path = dir.path().join("sample.SJ.out.tab");
        std::fs::write(
            &star_path,
            "chr1\t301\t450\t1\t1\t0\t12\t0\t35\n\
             chr1\t551\t700\t1\t1\t0\t10\t0\t30\n\
             chr1\t301\t450\t2\t2\t0\t99\t0\t40\n\
             chr2\t301\t450\t2\t2\t0\t15\t0\t35\n\
             chr2\t551\t700\t2\t2\t0\t14\t0\t35\n",
        )
        .unwrap();

        // 2. regtools BED12 (0-based with 20bp & 25bp overhangs:
        //    intron [301,450] -> block1=[280,300), block2=[450,475) => start=280, end=475, sizes=20,25, starts=0,170
        //    intron [551,700] -> block1=[530,550), block2=[700,725) => start=530, end=725, sizes=20,25, starts=0,170)
        let bed12_path = dir.path().join("regtools.bed");
        std::fs::write(
            &bed12_path,
            "chr1\t280\t475\tJUNC1\t12\t+\t280\t475\t255,0,0\t2\t20,25\t0,170\n\
             chr1\t530\t725\tJUNC2\t10\t+\t530\t725\t255,0,0\t2\t20,25\t0,170\n\
             chr2\t280\t475\tJUNC3\t15\t-\t280\t475\t255,0,0\t2\t20,25\t0,170\n\
             chr2\t530\t725\tJUNC4\t14\t-\t530\t725\t255,0,0\t2\t20,25\t0,170\n",
        )
        .unwrap();

        // 3. Langur .jnc.gz (1-based exon donor/acceptor: 300/451 and 550/701, plus CIRC_BS skipped)
        let jnc_path = dir.path().join("sample.jnc.gz");
        {
            let f = std::fs::File::create(&jnc_path).unwrap();
            let mut enc = GzEncoder::new(f, Compression::fast());
            enc.write_all(
                b"CHROM\tDONOR_COORD\tACCEPTOR_COORD\tGENEID:NODES:TYPE\tREADCOUNT\tSTRAND\tDistinct_Pos\tMax_Stack\n\
                  chr1\t300\t451\tG_POS:1-2:ALT_UNIQ\t12.00\t+\t5\t3\n\
                  chr1\t550\t701\tG_POS:2-3:ALT_UNIQ\t10.00\t+\t4\t3\n\
                  chr1\t700\t101\tG_POS:3-1:CIRC_BS\t50.00\t+\t5\t10\n\
                  chr2\t300\t451\tG_NEG:2-3:ALT_UNIQ\t15.00\t-\t6\t4\n\
                  chr2\t550\t701\tG_NEG:1-2:ALT_UNIQ\t14.00\t-\t5\t4\n",
            )
            .unwrap();
            enc.finish().unwrap();
        }

        // 4. BED6 0-based half-open introns [300, 450) and [550, 700)
        let bed6_path = dir.path().join("introns.bed");
        std::fs::write(
            &bed6_path,
            "track name=junctions\n\
             chr1\t300\t450\tj1\t12\t+\n\
             chr1\t550\t700\tj2\t10\t+\n\
             chr2\t300\t450\tj3\t15\t-\n\
             chr2\t550\t700\tj4\t14\t-\n",
        )
        .unwrap();

        // 5. Simple 5-col TSV (1-based closed introns [301, 450] and [551, 700]) with UTF-8 BOM + header
        let tsv_path = dir.path().join("simple.tsv");
        std::fs::write(
            &tsv_path,
            "\u{FEFF}chrom\tstart\tend\tstrand\treads\n\
             chr1\t301\t450\t+\t12\n\
             chr1\t551\t700\t+\t10\n\
             chr2\t301\t450\t-\t15\n\
             chr2\t551\t700\t-\t14\n",
        )
        .unwrap();

        let opts = SjSupplementOptions {
            min_reads: 5,
            allow_both_novel: false,
            format: SjFormat::Auto,
            ..Default::default()
        };

        for path in [&star_path, &bed12_path, &jnc_path, &bed6_path, &tsv_path] {
            let mut refset = load_gtf_file(&gtf_path, &GtfOptions::default()).unwrap();
            let (added, n_jnc) =
                supplement_refset_from_sj(&mut refset, std::slice::from_ref(path), &opts).unwrap();
            assert_eq!(added, 4, "format {:?} should add 4 novel splice sites", path);
            assert!(n_jnc >= 4);

            for g in &refset.genes {
                assert_eq!(g.don, vec![300, 550], "gene {} don mismatch for {:?}", g.gene_id, path);
                assert_eq!(g.acc, vec![451, 701], "gene {} acc mismatch for {:?}", g.gene_id, path);
                assert_eq!(g.novel_don, vec![550]);
                assert_eq!(g.novel_acc, vec![451]);
            }
        }
    }

    #[test]
    fn test_multi_file_read_aggregation_and_min_reads_threshold() {
        let dir = tempfile::tempdir().unwrap();
        let gtf_path = dir.path().join("genes.gtf");
        write_test_gtf(&gtf_path);

        // Split 3 + 4 = 7 reads across two STAR files; min_reads=6 should pass ONLY when both are combined!
        let f1 = dir.path().join("s1.SJ.out.tab");
        let f2 = dir.path().join("s2.SJ.out.tab");
        std::fs::write(&f1, "chr1\t301\t450\t1\t1\t0\t3\t0\t25\n").unwrap();
        std::fs::write(&f2, "chr1\t301\t450\t1\t1\t0\t4\t0\t25\n").unwrap();

        let opts = SjSupplementOptions {
            min_reads: 6,
            allow_both_novel: false,
            format: SjFormat::Auto,
            ..Default::default()
        };

        let mut rs_single = load_gtf_file(&gtf_path, &GtfOptions::default()).unwrap();
        let (added_1, _) =
            supplement_refset_from_sj(&mut rs_single, std::slice::from_ref(&f1), &opts).unwrap();
        assert_eq!(added_1, 0, "single file with 3 reads must not pass min_reads=6");

        let mut rs_both = load_gtf_file(&gtf_path, &GtfOptions::default()).unwrap();
        let (added_2, _) = supplement_refset_from_sj(&mut rs_both, &[f1, f2], &opts).unwrap();
        assert_eq!(added_2, 1, "aggregated 3+4=7 reads must pass min_reads=6");
        assert_eq!(rs_both.genes[0].novel_acc, vec![451]);
    }

    #[test]
    fn test_bed4_bed5_numeric_names_not_misparsed_as_strand_and_bed12_first_row_skip() {
        let dir = tempfile::tempdir().unwrap();
        let gtf_path = dir.path().join("genes.gtf");
        write_test_gtf(&gtf_path);

        // BED5 with numeric names "1" and "2" on a minus-strand gene (chr2) and plus-strand gene (chr1):
        // "1" must NOT be treated as '+' strand (which would reject chr2 G_NEG!), and "2" must NOT be '-'.
        let bed5 = dir.path().join("numeric_names.bed");
        std::fs::write(
            &bed5,
            "chr1\t300\t450\t2\t15\n\
             chr2\t300\t450\t1\t15\n",
        )
        .unwrap();

        let opts = SjSupplementOptions {
            min_reads: 5,
            allow_both_novel: false,
            format: SjFormat::Auto,
            ..Default::default()
        };
        let mut rs = load_gtf_file(&gtf_path, &GtfOptions::default()).unwrap();
        let (added, _) =
            supplement_refset_from_sj(&mut rs, std::slice::from_ref(&bed5), &opts).unwrap();
        assert_eq!(
            added, 2,
            "BED5 numeric names '1'/'2' must stay unstranded and match both genes"
        );

        // BED12 whose FIRST data row has blockCount=1 (not 2) followed by a valid blockCount=2 junction
        let bed12_mixed = dir.path().join("mixed_blocks.bed");
        std::fs::write(
            &bed12_mixed,
            "chr1\t100\t200\tSINGLE\t50\t+\t100\t200\t0\t1\t100\t0\n\
             chr1\t280\t475\tJUNC1\t12\t+\t280\t475\t255,0,0\t2\t20,25\t0,170\n",
        )
        .unwrap();
        let mut rs2 = load_gtf_file(&gtf_path, &GtfOptions::default()).unwrap();
        let (added2, _) =
            supplement_refset_from_sj(&mut rs2, std::slice::from_ref(&bed12_mixed), &opts).unwrap();
        assert_eq!(added2, 1);
        assert_eq!(rs2.genes[0].novel_acc, vec![451]);

        // Overflowing coordinates (u32::MAX) and giant float read counts must not panic
        let edge_tsv = dir.path().join("edge.tsv");
        std::fs::write(
            &edge_tsv,
            format!(
                "chr1\t{}\t{}\t+\t1e30\nchr1\t301\t450\t+\t1e30\n",
                u32::MAX - 5,
                u32::MAX
            ),
        )
        .unwrap();
        let mut rs3 = load_gtf_file(&gtf_path, &GtfOptions::default()).unwrap();
        let (added3, _) =
            supplement_refset_from_sj(&mut rs3, std::slice::from_ref(&edge_tsv), &opts).unwrap();
        assert_eq!(added3, 1);
        assert_eq!(rs3.genes[0].novel_acc, vec![451]);
    }

    #[test]
    fn test_sj_min_frac_filters_high_depth_noise_while_retaining_cryptic_exon() {
        use crate::annotation::{load_gtf_file, GtfOptions};

        let dir = tempfile::tempdir().unwrap();
        let gtf_path = dir.path().join("g.gtf");
        std::fs::write(
            &gtf_path,
            "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t901\t1100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
        )
        .unwrap();

        // STAR SJ.out.tab with:
        // - Annotated canonical intron 301..900 (1000 reads, col6 = 1)
        // - Real cryptic exon intron 301..450 (50 reads -> frac at donor 300 = 50 / 1055 = 0.0474 >= 0.02)
        // - Low-fraction noise intron 301..650 (5 reads -> frac at donor 300 = 5 / 1055 = 0.0047 < 0.02)
        let sj_path = dir.path().join("SJ.out.tab");
        std::fs::write(
            &sj_path,
            "chr1\t301\t900\t1\t1\t1\t1000\t0\t40\n\
             chr1\t301\t450\t1\t1\t0\t50\t0\t35\n\
             chr1\t301\t650\t1\t1\t0\t5\t0\t30\n",
        )
        .unwrap();

        // Default min_frac = 0.0 admits both novel acceptors (451 and 651)
        let mut rs_all = load_gtf_file(&gtf_path, &GtfOptions::default()).unwrap();
        let (added_all, _) = supplement_refset_from_sj(
            &mut rs_all,
            std::slice::from_ref(&sj_path),
            &SjSupplementOptions {
                min_reads: 3,
                min_frac: 0.0,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(added_all, 2);
        assert_eq!(rs_all.genes[0].novel_acc, vec![451, 651]);

        // min_frac = 0.02 retains real cryptic acceptor 451 and filters noise acceptor 651
        let mut rs_filt = load_gtf_file(&gtf_path, &GtfOptions::default()).unwrap();
        let (added_filt, _) = supplement_refset_from_sj(
            &mut rs_filt,
            std::slice::from_ref(&sj_path),
            &SjSupplementOptions {
                min_reads: 3,
                min_frac: 0.02,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(added_filt, 1);
        assert_eq!(rs_filt.genes[0].novel_acc, vec![451]);

        // Invalid min_frac rejected cleanly
        for bad in [-0.1, 1.0, f64::NAN] {
            let mut rs_bad = load_gtf_file(&gtf_path, &GtfOptions::default()).unwrap();
            let err = supplement_refset_from_sj(
                &mut rs_bad,
                std::slice::from_ref(&sj_path),
                &SjSupplementOptions {
                    min_frac: bad,
                    ..Default::default()
                },
            );
            assert!(err.is_err());
        }

        // Multi-file heterogeneous cohort (1 KD + 9 Ctrl) must NOT dilute a condition-specific cryptic exon!
        // KD has 100 anno + 30 cryptic (frac = 30/130 = 23.1% >= 5%); 9 Ctrl files each have 1000 anno + 0 cryptic
        // (pooled frac would be 30/9130 = 0.33% < 5%, but per-file max_file_frac preserves it!)
        let kd_sj = dir.path().join("kd.SJ.out.tab");
        std::fs::write(
            &kd_sj,
            "chr1\t301\t900\t1\t1\t1\t100\t0\t40\n\
             chr1\t301\t450\t1\t1\t0\t30\t0\t35\n",
        )
        .unwrap();
        let ctrl_sj = dir.path().join("ctrl.SJ.out.tab");
        std::fs::write(&ctrl_sj, "chr1\t301\t900\t1\t1\t1\t9000\t0\t40\n").unwrap();
        let mut rs_cohort = load_gtf_file(&gtf_path, &GtfOptions::default()).unwrap();
        let (added_cohort, _) = supplement_refset_from_sj(
            &mut rs_cohort,
            &[kd_sj, ctrl_sj],
            &SjSupplementOptions {
                min_reads: 5,
                min_frac: 0.05,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(added_cohort, 1);
        assert_eq!(rs_cohort.genes[0].novel_acc, vec![451]);

        // Minus-strand acceptor-anchored cryptic junction test:
        // Exon 1 (high coord): 1901..2100, Exon 2 (low coord): 1101..1300 -> annotated intron 1301..1900 (strand=2='-')
        // Novel junction anchored on annotated acceptor 1300 (col3=1900 is donor on '-', col2=1301 is acc+1 -> wait:
        // STAR intron 1301..1650 has donor=1300 [known on '-'!], accep=1651 [novel]).
        let gtf_neg = dir.path().join("neg.gtf");
        std::fs::write(
            &gtf_neg,
            "chr1\tt\texon\t1101\t1300\t.\t-\t.\tgene_id \"GNEG\"; transcript_id \"TN1\";\n\
             chr1\tt\texon\t1901\t2100\t.\t-\t.\tgene_id \"GNEG\"; transcript_id \"TN1\";\n",
        )
        .unwrap();
        let sj_neg = dir.path().join("neg.SJ.out.tab");
        std::fs::write(
            &sj_neg,
            "chr1\t1301\t1900\t2\t2\t1\t1000\t0\t40\n\
             chr1\t1301\t1650\t2\t2\t0\t40\t0\t35\n\
             chr1\t1301\t1550\t2\t2\t0\t4\t0\t30\n",
        )
        .unwrap();
        let mut rs_neg = load_gtf_file(&gtf_neg, &GtfOptions::default()).unwrap();
        let (added_neg, _) = supplement_refset_from_sj(
            &mut rs_neg,
            std::slice::from_ref(&sj_neg),
            &SjSupplementOptions {
                min_reads: 3,
                min_frac: 0.02,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(added_neg, 1);
        assert_eq!(rs_neg.genes[0].novel_acc, vec![1651]);
    }

    #[test]
    fn test_spliced_ipa_pas_bounding_plus_minus_and_negative_controls() {
        use crate::graph::EdgeMotif;
        use crate::index::{build_index_from_files, DecoyMode, IndexBuildConfig, MmapIndex};

        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("ipa_c1.fa");
        let gtf = dir.path().join("ipa_c1.gtf");
        let sj = dir.path().join("ipa_c1.SJ.out.tab");
        let pas = dir.path().join("ipa_c1.pas.bed");
        let lidx = dir.path().join("ipa_c1.lidx");

        // 45 kb synthetic chromosome
        let mut seq = vec![b'C'; 45_000];
        let bases = *b"ACGT";
        let mut x = 0xCAFE_BABE_1234_5678_u64;
        for b in &mut seq {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            *b = bases[((x >> 32) & 3) as usize];
        }
        std::fs::write(&fa, format!(">chr1\n{}\n", std::str::from_utf8(&seq).unwrap())).unwrap();

        // 6 genes:
        // 1. G_POS_IPA (+): E1 101..300, E2 5001..5300; orphan novel_acc=1501, PAS at 1700 (score 2) & 1800 (score 10) -> AL 1501..1800
        // 2. G_NEG_IPA (-): E_down 6101..6400, E_up 11001..11300; orphan novel_don=9500 (transcript acc!),
        //    equal-score PAS at 9250 (score 5) & 9100 (score 5) -> nearest (9250) wins -> AL 9250..9500
        // 3. G_SF3B1_AA (+): E1 12101..12300, E2 13501..13800; novel_acc=13483 (18 bp before E2) -> stays AA
        // 4. G_PAIR_CE (+): E1 15101..15300, E2 18501..18800; paired cryptic CE 16501..16900 with BED PAS at 16700 -> stays CE (not split!)
        // 5. G_MID_EXON (+): E1 20101..20300, E2 21001..22500; novel_acc=21501 inside annotated E2 with BED PAS at 21800 -> NOT split into AL!
        // 6. G_FAR_PAS (+): E1 25101..25300, E2 35001..35300; orphan novel_acc=26001, only PAS at 29500 (> 3000 bp) -> stays AA
        std::fs::write(
            &gtf,
            "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_POS_IPA\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t5001\t5300\t.\t+\t.\tgene_id \"G_POS_IPA\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t6101\t6400\t.\t-\t.\tgene_id \"G_NEG_IPA\"; transcript_id \"T2\";\n\
             chr1\tt\texon\t11001\t11300\t.\t-\t.\tgene_id \"G_NEG_IPA\"; transcript_id \"T2\";\n\
             chr1\tt\texon\t12101\t12300\t.\t+\t.\tgene_id \"G_SF3B1_AA\"; transcript_id \"T3\";\n\
             chr1\tt\texon\t13501\t13800\t.\t+\t.\tgene_id \"G_SF3B1_AA\"; transcript_id \"T3\";\n\
             chr1\tt\texon\t15101\t15300\t.\t+\t.\tgene_id \"G_PAIR_CE\"; transcript_id \"T4\";\n\
             chr1\tt\texon\t18501\t18800\t.\t+\t.\tgene_id \"G_PAIR_CE\"; transcript_id \"T4\";\n\
             chr1\tt\texon\t20101\t20300\t.\t+\t.\tgene_id \"G_MID_EXON\"; transcript_id \"T5\";\n\
             chr1\tt\texon\t21001\t22500\t.\t+\t.\tgene_id \"G_MID_EXON\"; transcript_id \"T5\";\n\
             chr1\tt\texon\t25101\t25300\t.\t+\t.\tgene_id \"G_FAR_PAS\"; transcript_id \"T6\";\n\
             chr1\tt\texon\t35001\t35300\t.\t+\t.\tgene_id \"G_FAR_PAS\"; transcript_id \"T6\";\n",
        )
        .unwrap();

        std::fs::write(
            &sj,
            // G_POS_IPA (+): 300 -> 1501 (intron 301..1500)
            "chr1\t301\t1500\t1\t1\t0\t20\t0\t35\n\
             chr1\t9501\t11000\t2\t2\t0\t20\t0\t35\n\
             chr1\t12301\t13482\t1\t1\t0\t20\t0\t35\n\
             chr1\t15301\t16500\t1\t1\t0\t20\t0\t35\n\
             chr1\t16901\t18500\t1\t1\t0\t20\t0\t35\n\
             chr1\t20301\t21500\t1\t1\t0\t20\t0\t35\n\
             chr1\t25301\t26000\t1\t1\t0\t20\t0\t35\n",
        )
        .unwrap();

        // BED6 0-based: '+' cleavage = end_1; '-' cleavage = start_0 + 1
        std::fs::write(
            &pas,
            // G_POS_IPA: low score at 1700, high score at 1800 -> 1800 wins
            "1\t1699\t1700\tp_lo\t2.0\t+\n\
             1\t1799\t1800\tp_hi\t10.0\t+\n\
             chr1\t9249\t9250\tneg_near\t5.0\t-\n\
             chr1\t9099\t9100\tneg_far\t5.0\t-\n\
             chr1\t13494\t13495\taa_near\t50.0\t+\n\
             chr1\t16699\t16700\tce_inner\t50.0\t+\n\
             chr1\t21799\t21800\tmid_ex\t50.0\t+\n\
             chr1\t29499\t29500\tfar_pas\t50.0\t+\n",
        )
        .unwrap();

        let cfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            sj_paths: vec![sj],
            sj_opts: SjSupplementOptions {
                min_reads: 1,
                pas_bed: Some(pas),
                pas_min_score: 1.0,
                ..Default::default()
            },
            ..Default::default()
        };
        build_index_from_files(&fa, &gtf, &lidx, &cfg).unwrap();
        let idx = MmapIndex::open_no_decoys(&lidx).unwrap();

        let gene_nodes = |name: &str| {
            let gid = (0..idx.genes().len())
                .find(|&i| idx.get_str(idx.genes()[i].gene_id) == name)
                .unwrap_or_else(|| panic!("missing gene {name}")) as u32;
            idx.gene_nodes(gid)
        };

        // 1. G_POS_IPA (+): bounded AL node 1501..1800 (len=300), NOT 3500-bp AA!
        let pos_n = gene_nodes("G_POS_IPA");
        assert!(
            pos_n.iter().any(|n| n.genomic_coord == 1501 && n.len == 300 && n.motif() == EdgeMotif::AL),
            "expected + strand bounded AL 1501..1800, got: {pos_n:?}"
        );

        // 2. G_NEG_IPA (-): bounded AL node 9250..9500 (len=251), nearest tie-breaker wins!
        let neg_n = gene_nodes("G_NEG_IPA");
        assert!(
            neg_n.iter().any(|n| n.genomic_coord == 9250 && n.len == 251 && n.motif() == EdgeMotif::AL),
            "expected - strand bounded AL 9250..9500, got: {neg_n:?}"
        );

        // 3. G_SF3B1_AA (+): 18-bp proximal novel AA stays AA
        let aa_n = gene_nodes("G_SF3B1_AA");
        assert!(
            aa_n.iter().any(|n| n.genomic_coord == 13483 && n.len == 18 && n.motif() == EdgeMotif::AA),
            "expected SF3B1 proximal AA to stay AA, got: {aa_n:?}"
        );

        // 4. G_PAIR_CE (+): paired cryptic CE 16501..16900 (len=400) must NOT be split into AL
        let ce_n = gene_nodes("G_PAIR_CE");
        assert!(
            ce_n.iter().any(|n| n.genomic_coord == 16501 && n.len == 400 && n.motif() == EdgeMotif::CE),
            "paired cryptic CE must not be split by internal BED PAS, got: {ce_n:?}"
        );

        // 5. G_MID_EXON (+): mid-exon acceptor at 21501 must NOT emit AL or split E2 with txen
        let mid_n = gene_nodes("G_MID_EXON");
        assert!(
            !mid_n.iter().any(|n| n.motif() == EdgeMotif::AL),
            "mid-exon acceptor must not create AL, got: {mid_n:?}"
        );

        // 6. G_FAR_PAS (+): PAS > 3000 bp away ignored -> stays AA
        let far_n = gene_nodes("G_FAR_PAS");
        assert!(
            far_n.iter().any(|n| n.genomic_coord == 26001 && n.motif() == EdgeMotif::AA),
            "distant PAS > 3000 bp must be ignored, got: {far_n:?}"
        );

        // 7. Milestone 6 Audit Regressions (High #1, High #2, Low #3):
        //    - G_OVLP_EXON (High #1): overlapping annotated exons (1001..2500) and (1201..1500)
        //      from two isoforms; mid-exon novel_acc=1801 lies in (1500, 2500] -> must NOT split!
        //    - G_MULTI_SITE (High #2): orphan novel_acc=1501 synthesizes AL 1501..1800, AND a
        //      second novel_acc=5100 inside Exon 2 (5001..6000) in the SAME gene must still be
        //      recognized as exonic (immutable sorted snapshot) and NOT split Exon 2!
        //    - G_1BP_CE (Low #3): 1-bp novel cryptic CE (a == d == 1501) with downstream PAS at 1700
        //      must stay a 1-bp CE and NOT get a spurious IPA txen!
        let gtf_aud = dir.path().join("ipa_aud.gtf");
        let sj_aud = dir.path().join("ipa_aud.SJ.out.tab");
        let pas_aud = dir.path().join("ipa_aud.pas.bed");
        let lidx_aud = dir.path().join("ipa_aud.lidx");
        std::fs::write(
            &gtf_aud,
            "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_OVLP_EXON\"; transcript_id \"TO1\";\n\
             chr1\tt\texon\t1001\t2500\t.\t+\t.\tgene_id \"G_OVLP_EXON\"; transcript_id \"TO1\";\n\
             chr1\tt\texon\t2801\t3000\t.\t+\t.\tgene_id \"G_OVLP_EXON\"; transcript_id \"TO1\";\n\
             chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_OVLP_EXON\"; transcript_id \"TO2\";\n\
             chr1\tt\texon\t1201\t1500\t.\t+\t.\tgene_id \"G_OVLP_EXON\"; transcript_id \"TO2\";\n\
             chr1\tt\texon\t2801\t3000\t.\t+\t.\tgene_id \"G_OVLP_EXON\"; transcript_id \"TO2\";\n\
             chr1\tt\texon\t4101\t4300\t.\t+\t.\tgene_id \"G_MULTI_SITE\"; transcript_id \"TM1\";\n\
             chr1\tt\texon\t9001\t10000\t.\t+\t.\tgene_id \"G_MULTI_SITE\"; transcript_id \"TM1\";\n\
             chr1\tt\texon\t11101\t11300\t.\t+\t.\tgene_id \"G_1BP_CE\"; transcript_id \"TC1\";\n\
             chr1\tt\texon\t15001\t15300\t.\t+\t.\tgene_id \"G_1BP_CE\"; transcript_id \"TC1\";\n",
        )
        .unwrap();
        std::fs::write(
            &sj_aud,
            // G_OVLP_EXON: mid-exon novel_acc=1801 inside (1001..2500) after shorter (1201..1500)
            "chr1\t301\t1800\t1\t1\t0\t20\t0\t35\n\
             chr1\t4301\t5500\t1\t1\t0\t20\t0\t35\n\
             chr1\t4301\t9100\t1\t1\t0\t20\t0\t35\n\
             chr1\t11301\t12500\t1\t1\t0\t20\t0\t35\n\
             chr1\t12502\t15000\t1\t1\t0\t20\t0\t35\n",
        )
        .unwrap();
        std::fs::write(
            &pas_aud,
            "chr1\t2099\t2100\tovlp_mid\t50.0\t+\n\
             chr1\t5799\t5800\tmulti_ipa\t50.0\t+\n\
             chr1\t9399\t9400\tmulti_mid\t50.0\t+\n\
             chr1\t12799\t12800\tce1bp_pas\t50.0\t+\n",
        )
        .unwrap();
        let cfg_aud = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            sj_paths: vec![sj_aud],
            sj_opts: SjSupplementOptions {
                min_reads: 1,
                pas_bed: Some(pas_aud),
                pas_min_score: 1.0,
                ..Default::default()
            },
            ..Default::default()
        };
        build_index_from_files(&fa, &gtf_aud, &lidx_aud, &cfg_aud).unwrap();
        let idx_aud = MmapIndex::open_no_decoys(&lidx_aud).unwrap();
        let nodes_aud = |name: &str| {
            let gid = (0..idx_aud.genes().len())
                .find(|&i| idx_aud.get_str(idx_aud.genes()[i].gene_id) == name)
                .unwrap() as u32;
            idx_aud.gene_nodes(gid)
        };
        assert!(
            !nodes_aud("G_OVLP_EXON").iter().any(|n| n.motif() == EdgeMotif::AL),
            "High #1: overlapping multi-isoform exon must NOT be split into AL: {:?}",
            nodes_aud("G_OVLP_EXON")
        );
        let multi_n = nodes_aud("G_MULTI_SITE");
        assert!(
            multi_n.iter().any(|n| n.genomic_coord == 5501 && n.len == 300 && n.motif() == EdgeMotif::AL),
            "High #2: first orphan site 5501..5800 must still produce AL: {multi_n:?}"
        );
        assert!(
            !multi_n.iter().any(|n| n.genomic_coord == 9101 && n.motif() == EdgeMotif::AL),
            "High #2: second mid-exon site 9101 must NOT be split into AL: {multi_n:?}"
        );
        let ce1_n = nodes_aud("G_1BP_CE");
        assert!(
            ce1_n.iter().any(|n| n.genomic_coord == 12501 && n.len == 1 && n.motif() == EdgeMotif::CE),
            "Low #3: 1-bp novel CE at 12501 must stay 1-bp CE and not get IPA txen: {ce1_n:?}"
        );
        assert!(
            !ce1_n.iter().any(|n| n.motif() == EdgeMotif::IPA || n.motif() == EdgeMotif::AL),
            "Low #3: 1-bp novel CE must not synthesize IPA/AL: {ce1_n:?}"
        );
    }
}
