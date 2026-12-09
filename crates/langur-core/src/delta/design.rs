//! DESeq2-style formula parser (`~ batch + condition`, `*`/`:` interactions,
//! continuous numeric covariates, explicit `var:levelA_vs_levelB` contrasts),
//! CSV/TSV auto-delimiter metadata loader with `NA` sample filtering, classic
//! `-a`/`-b` glob/list resolution, and per-event pivoted-QR collinearity handling.

use crate::delta::math::{matrix_rank_pivoted_qr, Matrix};
use crate::error::{Result, LangurError};
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

/// Complete design specification for Beta-Binomial GLM differential splicing.
#[derive(Clone, Debug)]
pub struct DesignSpec {
    pub files: Vec<PathBuf>,
    pub sample_names: Vec<String>,
    pub x: Matrix,
    pub col_names: Vec<String>,
    /// Exact constituent `(var_idx, subcol_idx)` factor provenance for each column in `x`
    /// (empty for intercept or manually constructed designs without interactions).
    pub col_factors: Vec<Vec<(usize, usize)>>,
    /// 0-based column indices in `x` being tested (dropped in the null model).
    pub test_cols: Vec<usize>,
    /// `true` when comparing two explicit levels (A vs B) so `Psi_A`, `Psi_B`, `DeltaPsi = Psi_A - Psi_B` are reported.
    pub is_two_group: bool,
    pub group_a_mask: Vec<bool>,
    pub group_b_mask: Vec<bool>,
    pub group_a_label: String,
    pub group_b_label: String,
    pub test_label: String,
    /// `true` when testing a single continuous numeric covariate (reports average marginal slope).
    pub is_continuous_test: bool,
}

/// Build classic 2-group design matrix for `-a` / `-b` mode.
/// Column 0 = `(Intercept)` (group B baseline); Column 1 = `1.0` for Group A, `0.0` for Group B.
/// Consequently `LogOddsRatio = beta[1] > 0` iff `DeltaPsi = Psi_A - Psi_B > 0`.
pub fn build_two_group_design(
    files_a: Vec<PathBuf>,
    files_b: Vec<PathBuf>,
    label_a: &str,
    label_b: &str,
) -> Result<DesignSpec> {
    if files_a.is_empty() || files_b.is_empty() {
        return Err(LangurError::InvalidParam(
            "2-group mode requires at least 1 file in both -a and -b".into(),
        ));
    }
    let na = files_a.len();
    let nb = files_b.len();
    let ns = na + nb;
    let mut files = Vec::with_capacity(ns);
    files.extend(files_a);
    files.extend(files_b);

    let sample_names: Vec<String> = files
        .iter()
        .map(|p| {
            p.file_name()
                .map(|s| s.to_string_lossy().into_owned())
                .unwrap_or_else(|| p.display().to_string())
        })
        .collect();

    let mut x = Matrix::zeros(ns, 2);
    let mut mask_a = vec![false; ns];
    let mut mask_b = vec![false; ns];
    for i in 0..ns {
        x.set(i, 0, 1.0);
        if i < na {
            x.set(i, 1, 1.0);
            mask_a[i] = true;
        } else {
            mask_b[i] = true;
        }
    }

    let tlabel = format!("{label_a}_vs_{label_b}");
    Ok(DesignSpec {
        files,
        sample_names,
        x,
        col_names: vec!["(Intercept)".into(), tlabel.clone()],
        col_factors: vec![Vec::new(), vec![(0, 0)]],
        test_cols: vec![1],
        is_two_group: true,
        group_a_mask: mask_a,
        group_b_mask: mask_b,
        group_a_label: label_a.to_owned(),
        group_b_label: label_b.to_owned(),
        test_label: tlabel,
        is_continuous_test: false,
    })
}

/// Resolve a `-a` / `-b` argument string (either a comma-delimited list of file paths/basenames
/// or a substring pattern matching `*<pattern>*.psi*` inside `dir`).
pub fn resolve_glob_or_list(pattern: &str, dir: &Path) -> Result<Vec<PathBuf>> {
    resolve_glob_or_list_with_suffix(pattern, dir, ".psi")
}

/// Resolve a `-a` / `-b` argument string matching `*<pattern>*<suffix_marker>*` inside `dir`
/// (e.g. `".psi"` for splicing or `".gene.tpm"` for `--dge-only`).
pub fn resolve_glob_or_list_with_suffix(
    pattern: &str,
    dir: &Path,
    suffix_marker: &str,
) -> Result<Vec<PathBuf>> {
    let trimmed = pattern.trim();
    if trimmed.is_empty() {
        return Ok(Vec::new());
    }
    if trimmed.contains(',') {
        let mut out = Vec::new();
        for tok in trimmed.split(',') {
            let s = tok.trim();
            if s.is_empty() {
                continue;
            }
            let p = PathBuf::from(s);
            let resolved = if p.is_absolute() { p } else { dir.join(p) };
            if !resolved.is_file() {
                return Err(LangurError::InvalidParam(format!(
                    "input file not found: {}",
                    resolved.display()
                )));
            }
            out.push(resolved);
        }
        return Ok(out);
    }

    // Check if it's a direct single file path first
    let direct = {
        let p = PathBuf::from(trimmed);
        if p.is_absolute() { p } else { dir.join(p) }
    };
    if direct.is_file() {
        return Ok(vec![direct]);
    }

    // Otherwise scan `dir` matching `*<pattern>*<suffix_marker>*` (sorted deterministically)
    let mut matches = Vec::new();
    let entries = std::fs::read_dir(dir).map_err(|source| LangurError::IoPath {
        path: dir.to_path_buf(),
        source,
    })?;
    for entry_res in entries {
        let entry = entry_res?;
        let path = entry.path();
        if !path.is_file() {
            continue;
        }
        let Some(fname) = path.file_name().and_then(|s| s.to_str()) else {
            continue;
        };
        let matched_ext = match suffix_marker {
            ".psi" => fname.ends_with(".psi.gz") || fname.ends_with(".psi"),
            ".gene.tpm" => fname.ends_with(".gene.tpm.gz") || fname.ends_with(".gene.tpm"),
            ".apa" => fname.ends_with(".apa.gz") || fname.ends_with(".apa"),
            _ => fname.contains(suffix_marker),
        };
        if fname.contains(trimmed) && matched_ext {
            matches.push(path);
        }
    }
    matches.sort();
    Ok(matches)
}

/// Parse a DESeq2-style formula like `~ batch + donor + condition` or `~ batch * condition`
/// into an ordered, deduplicated list of additive terms (each term is a list of interacting variables).
pub fn parse_formula_terms(formula: &str) -> Result<Vec<Vec<String>>> {
    let mut s = formula.trim();
    if let Some(rest) = s.strip_prefix('~') {
        s = rest.trim();
    }
    if s.is_empty() {
        return Err(LangurError::InvalidParam(format!(
            "empty model formula: '{formula}'"
        )));
    }

    let mut terms: Vec<Vec<String>> = Vec::new();
    let mut seen: FxHashSet<Vec<String>> = FxHashSet::default();

    let mut add_term = |vars: Vec<String>| {
        let mut canon = vars.clone();
        canon.sort();
        canon.dedup();
        if seen.insert(canon) {
            terms.push(vars);
        }
    };

    for raw_part in s.split('+') {
        let part = raw_part.trim();
        if part.is_empty() || part == "1" {
            continue;
        }
        if part.contains('*') {
            let factors: Vec<String> = part
                .split('*')
                .map(|x| x.trim().to_owned())
                .filter(|x| !x.is_empty())
                .collect();
            let k = factors.len();
            if k > 8 {
                return Err(LangurError::InvalidParam(format!(
                    "interaction order too high ({k}) in '{part}'"
                )));
            }
            for mask in 1usize..(1usize << k) {
                let mut sub = Vec::new();
                for (bit, factor) in factors.iter().enumerate() {
                    if ((mask >> bit) & 1) == 1 {
                        sub.push(factor.clone());
                    }
                }
                add_term(sub);
            }
        } else if part.contains(':') {
            let factors: Vec<String> = part
                .split(':')
                .map(|x| x.trim().to_owned())
                .filter(|x| !x.is_empty())
                .collect();
            if !factors.is_empty() {
                add_term(factors);
            }
        } else {
            add_term(vec![part.to_owned()]);
        }
    }

    if terms.is_empty() {
        return Err(LangurError::InvalidParam(format!(
            "formula '{formula}' contains no predictor terms"
        )));
    }
    Ok(terms)
}

#[inline]
fn is_missing_token(s: &str) -> bool {
    let t = s.trim();
    t.is_empty()
        || t.eq_ignore_ascii_case("NA")
        || t.eq_ignore_ascii_case("NaN")
        || t.eq_ignore_ascii_case("null")
        || t == "."
}

/// Split one CSV or TSV line respecting double quotes.
fn split_delimited_line(line: &str, delim: char) -> Vec<String> {
    let mut fields = Vec::new();
    let mut cur = String::new();
    let mut in_quotes = false;
    let mut chars = line.chars().peekable();
    while let Some(ch) = chars.next() {
        if ch == '"' {
            if in_quotes && chars.peek() == Some(&'"') {
                cur.push('"');
                chars.next();
            } else {
                in_quotes = !in_quotes;
            }
        } else if ch == delim && !in_quotes {
            fields.push(cur.trim().to_owned());
            cur.clear();
        } else {
            cur.push(ch);
        }
    }
    fields.push(cur.trim().to_owned());
    fields
}

/// Auto-detect delimiter (TSV if header contains `\t`, else CSV `,`).
fn detect_delimiter(header_line: &str) -> char {
    if header_line.contains('\t') {
        '\t'
    } else {
        ','
    }
}

/// Load a CSV/TSV sample metadata table and build the full `DesignSpec` from `formula` & `test_spec`.
///
/// - Auto-detects CSV/TSV delimiter.
/// - Resolves relative PSI paths against `dir`, falling back to `design_path`'s parent directory.
/// - Drops samples with missing/`NA` values in any formula-referenced covariate (logging a warning
///   to stderr rather than silently treating `"NA"` as a categorical level).
/// - Guarantees `DeltaPsi = Psi_A - Psi_B` and `LogOddsRatio` share identical sign for both
///   explicit `var:levelA_vs_levelB` contrasts and binary categorical variables.
pub fn build_design_from_table(
    design_path: &Path,
    formula: &str,
    test_spec: &str,
    dir: &Path,
    file_col: &str,
) -> Result<DesignSpec> {
    build_design_from_table_for_mode(design_path, formula, test_spec, dir, file_col, false)
}

/// Same as `build_design_from_table`, with explicit `prefer_dge` mode so bare `Out_Prefix`
/// entries (e.g. from `cohort_qc.tsv`) resolve `.gene.tpm.gz`/`.gene.tpm` under `--dge-only`
/// and `.psi.gz`/`.psi` under splicing modes cleanly without cross-modality fallback accidents.
pub fn build_design_from_table_for_mode(
    design_path: &Path,
    formula: &str,
    test_spec: &str,
    dir: &Path,
    file_col: &str,
    prefer_dge: bool,
) -> Result<DesignSpec> {
    let exts: &[&str] = if prefer_dge {
        &[".gene.tpm.gz", ".gene.tpm", ".psi.gz", ".psi"]
    } else {
        &[".psi.gz", ".psi"]
    };
    build_design_from_table_with_exts(design_path, formula, test_spec, dir, file_col, exts)
}

/// Same as `build_design_from_table_for_mode`, accepting an explicit ordered list of suffix
/// extensions to probe when resolving bare `Out_Prefix` entries (e.g. `.apa.gz` for `--apa-only`).
pub fn build_design_from_table_with_exts(
    design_path: &Path,
    formula: &str,
    test_spec: &str,
    dir: &Path,
    file_col: &str,
    prefix_exts: &[&str],
) -> Result<DesignSpec> {
    let f = File::open(design_path).map_err(|source| LangurError::IoPath {
        path: design_path.to_path_buf(),
        source,
    })?;
    let reader = BufReader::new(f);
    let mut lines = reader.lines();

    let mut is_first_line = true;
    let header_line = loop {
        match lines.next() {
            Some(Ok(mut l)) => {
                if is_first_line {
                    is_first_line = false;
                    if let Some(stripped) = l.strip_prefix('\u{FEFF}') {
                        l = stripped.to_owned();
                    }
                }
                let t = l.trim();
                if !t.is_empty() && !t.starts_with('#') {
                    break l;
                }
            }
            Some(Err(e)) => return Err(e.into()),
            None => {
                return Err(LangurError::InvalidParam(format!(
                    "design table '{}' is empty",
                    design_path.display()
                )))
            }
        }
    };

    let delim = detect_delimiter(&header_line);
    let headers = split_delimited_line(&header_line, delim);
    let mut col_idx_map: FxHashMap<String, usize> = FxHashMap::default();
    for (i, h) in headers.iter().enumerate() {
        col_idx_map.insert(h.clone(), i);
    }

    let file_cidx = if file_col.trim().is_empty() {
        col_idx_map
            .get("file")
            .or_else(|| col_idx_map.get("Out_Prefix"))
            .copied()
            .or_else(|| {
                headers.iter().position(|h| {
                    matches!(
                        h.to_ascii_lowercase().as_str(),
                        "file" | "out_prefix" | "output_prefix" | "psi_file"
                    )
                })
            })
            .ok_or_else(|| {
                LangurError::InvalidParam(format!(
                    "design table '{}' missing file column (expected 'file' or 'Out_Prefix'; available: {:?}; override with --file-col)",
                    design_path.display(),
                    headers
                ))
            })?
    } else {
        *col_idx_map.get(file_col).ok_or_else(|| {
            LangurError::InvalidParam(format!(
                "design table '{}' missing file column '{}' (available: {:?})",
                design_path.display(),
                file_col,
                headers
            ))
        })?
    };
    let sample_cidx = col_idx_map
        .get("sample")
        .or_else(|| col_idx_map.get("Sample"))
        .or_else(|| col_idx_map.get("sample_id"))
        .copied();

    let terms = parse_formula_terms(formula)?;

    // Parse all referenced variable names and verify they exist in the table
    let mut all_vars: Vec<String> = Vec::new();
    for term in &terms {
        for v in term {
            if !all_vars.contains(v) {
                if !col_idx_map.contains_key(v) {
                    return Err(LangurError::InvalidParam(format!(
                        "formula variable '{v}' not found in design table columns: {:?}",
                        headers
                    )));
                }
                all_vars.push(v.clone());
            }
        }
    }

    // Strict canonicalizer for interaction terms: rejects empty segments (":cond:", "a::b")
    // and duplicate factors ("cond:cond") rather than silently collapsing them.
    let canonicalize_term = |raw: &str| -> Option<String> {
        let mut parts: Vec<&str> = raw.split(':').map(str::trim).collect();
        if parts.is_empty() || parts.iter().any(|p| p.is_empty()) {
            return None;
        }
        parts.sort_unstable();
        if parts.windows(2).any(|w| w[0] == w[1]) {
            return None;
        }
        Some(parts.join(":"))
    };

    let formula_canon_terms: FxHashSet<String> = terms
        .iter()
        .filter_map(|t| canonicalize_term(&t.join(":")))
        .collect();

    // Parse test_spec: "", "var", "varA:varB", or "var:levelA_vs_levelB".
    // Check formula term membership FIRST so columns named `*_vs_*` in an interaction
    // (e.g. `--formula "~ a_vs_b * cond" --test "a_vs_b:cond"`) are not misparsed as contrasts!
    let ts_trimmed = test_spec.trim();
    let (test_var, contrast_num, contrast_den) = if ts_trimmed.is_empty() {
        (terms.last().unwrap().join(":"), None, None)
    } else if canonicalize_term(ts_trimmed).is_some_and(|c| formula_canon_terms.contains(&c)) {
        (ts_trimmed.to_owned(), None, None)
    } else if let Some((v, rhs)) = ts_trimmed.split_once(':').filter(|&(_, rhs)| rhs.contains("_vs_")) {
        let parts: Vec<&str> = rhs.split("_vs_").collect();
        if parts.len() != 2 {
            return Err(LangurError::InvalidParam(format!(
                "invalid contrast '{test_spec}' (expected 'column:LevelA_vs_LevelB')"
            )));
        }
        (
            v.trim().to_owned(),
            Some(parts[0].trim().to_owned()),
            Some(parts[1].trim().to_owned()),
        )
    } else {
        (ts_trimmed.to_owned(), None, None)
    };

    // Read rows, dropping any sample with NA/missing values in file_col or formula variables
    let design_parent = design_path.parent().unwrap_or_else(|| Path::new("."));
    let mut kept_rows: Vec<Vec<String>> = Vec::new();
    let mut files: Vec<PathBuf> = Vec::new();
    let mut sample_names: Vec<String> = Vec::new();
    let mut dropped_na = 0usize;

    for (row_no, line_res) in lines.enumerate() {
        let line = line_res?;
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        let fields = split_delimited_line(&line, delim);
        if fields.len() < headers.len() {
            return Err(LangurError::InvalidParam(format!(
                "design table row {} has {} columns, expected {}",
                row_no + 2,
                fields.len(),
                headers.len()
            )));
        }

        // Check for missing values in file column or any formula variable
        let mut missing_var: Option<&str> = None;
        if is_missing_token(&fields[file_cidx]) {
            missing_var = Some(headers[file_cidx].as_str());
        } else {
            for v in &all_vars {
                let ci = col_idx_map[v];
                if is_missing_token(&fields[ci]) {
                    missing_var = Some(v.as_str());
                    break;
                }
            }
        }
        if let Some(mv) = missing_var {
            dropped_na += 1;
            let sname = sample_cidx
                .map(|ci| fields[ci].as_str())
                .unwrap_or(fields[file_cidx].as_str());
            eprintln!(
                "warning: dropping sample '{sname}' (row {}) due to missing/NA value in '{mv}'",
                row_no + 2
            );
            continue;
        }

        let raw_f = &fields[file_cidx];
        let resolve_candidate = |base: PathBuf| -> Option<PathBuf> {
            if base.is_file() {
                return Some(base);
            }
            // Support bare Langur Out_Prefix entries (e.g. `cohort_qc.tsv` `--file-col Out_Prefix`)
            // using `OsString::push` to remain lossless on non-UTF-8 paths.
            let s = base.to_string_lossy();
            if !s.ends_with(".psi.gz")
                && !s.ends_with(".psi")
                && !s.ends_with(".gene.tpm.gz")
                && !s.ends_with(".gene.tpm")
                && !s.ends_with(".apa.gz")
                && !s.ends_with(".apa")
            {
                for ext in prefix_exts {
                    let mut os = base.as_os_str().to_os_string();
                    os.push(ext);
                    let cand = PathBuf::from(os);
                    if cand.is_file() {
                        return Some(cand);
                    }
                }
            }
            None
        };

        let p = PathBuf::from(raw_f);
        let resolved = if p.is_absolute() {
            resolve_candidate(p.clone()).unwrap_or(p)
        } else {
            resolve_candidate(dir.join(&p))
                .or_else(|| resolve_candidate(design_parent.join(&p)))
                .unwrap_or_else(|| dir.join(&p))
        };
        if !resolved.is_file() {
            return Err(LangurError::InvalidParam(format!(
                "input file not found: '{}' (from design table entry '{}')",
                resolved.display(),
                raw_f
            )));
        }

        let sname = sample_cidx
            .map(|ci| fields[ci].clone())
            .filter(|s| !s.is_empty())
            .unwrap_or_else(|| {
                resolved
                    .file_name()
                    .map(|s| s.to_string_lossy().into_owned())
                    .unwrap_or_else(|| raw_f.clone())
            });

        files.push(resolved);
        sample_names.push(sname);
        kept_rows.push(fields);
    }

    if dropped_na > 0 {
        eprintln!(
            "warning: dropped {dropped_na} sample(s) with missing/NA covariates; {} sample(s) retained.",
            kept_rows.len()
        );
    }
    let ns = kept_rows.len();
    if ns < 2 {
        return Err(LangurError::InvalidParam(format!(
            "design table has fewer than 2 valid samples ({ns})"
        )));
    }

    // Encode each referenced variable into numeric (1 col) or categorical dummy (K-1 cols)
    struct EncodedVar {
        cols: Vec<Vec<f64>>,
        col_names: Vec<String>,
        is_cat: bool,
        levels: Vec<String>,
    }

    let mut var_enc: FxHashMap<String, EncodedVar> = FxHashMap::default();
    for v in &all_vars {
        let ci = col_idx_map[v];
        let raw_vals: Vec<&str> = kept_rows.iter().map(|r| r[ci].as_str()).collect();
        let force_cat = *v == test_var && contrast_den.is_some();

        let numeric_vals: Option<Vec<f64>> = if force_cat {
            None
        } else {
            raw_vals
                .iter()
                .map(|s| s.parse::<f64>().ok().filter(|x| x.is_finite()))
                .collect()
        };

        if let Some(nums) = numeric_vals {
            var_enc.insert(
                v.clone(),
                EncodedVar {
                    cols: vec![nums],
                    col_names: vec![v.clone()],
                    is_cat: false,
                    levels: Vec::new(),
                },
            );
        } else {
            let mut levels: Vec<String> = raw_vals.iter().map(|s| (*s).to_owned()).collect();
            levels.sort();
            levels.dedup();
            if levels.len() < 2 {
                return Err(LangurError::InvalidParam(format!(
                    "categorical variable '{v}' has fewer than 2 levels: {:?}",
                    levels
                )));
            }

            let ordered_levels = if *v == test_var {
                if let Some(ref ref_lv) = contrast_den {
                    if !levels.contains(ref_lv) {
                        return Err(LangurError::InvalidParam(format!(
                            "reference level '{ref_lv}' not found in '{v}' (available: {:?})",
                            levels
                        )));
                    }
                    let mut ord = Vec::with_capacity(levels.len());
                    ord.push(ref_lv.clone());
                    for lv in &levels {
                        if lv != ref_lv {
                            ord.push(lv.clone());
                        }
                    }
                    ord
                } else {
                    levels
                }
            } else {
                levels
            };

            let mut cols = Vec::with_capacity(ordered_levels.len() - 1);
            let mut cnames = Vec::with_capacity(ordered_levels.len() - 1);
            for lv in &ordered_levels[1..] {
                cnames.push(format!("{v}:{lv}"));
                let col: Vec<f64> = raw_vals
                    .iter()
                    .map(|&s| if s == lv.as_str() { 1.0 } else { 0.0 })
                    .collect();
                cols.push(col);
            }
            var_enc.insert(
                v.clone(),
                EncodedVar {
                    cols,
                    col_names: cnames,
                    is_cat: true,
                    levels: ordered_levels,
                },
            );
        }
    }

    // Assign deterministic variable indices for exact interaction-column provenance
    let var_id_map: FxHashMap<String, usize> = all_vars
        .iter()
        .enumerate()
        .map(|(idx, name)| (name.clone(), idx))
        .collect();

    // Assemble full design matrix X with intercept column 0
    let mut all_cols: Vec<Vec<f64>> = vec![vec![1.0; ns]];
    let mut col_names: Vec<String> = vec!["(Intercept)".into()];
    let mut col_factors: Vec<Vec<(usize, usize)>> = vec![Vec::new()];
    let mut term_col_map: FxHashMap<String, Vec<usize>> = FxHashMap::default();
    let mut canon_term_map: FxHashMap<String, (String, Vec<usize>)> = FxHashMap::default();

    for term in &terms {
        let tname = term.join(":");
        let (term_cols, term_cnames, term_factors) = if term.len() == 1 {
            let v0 = &term[0];
            let vid = var_id_map[v0];
            let ev = &var_enc[v0];
            let facs: Vec<Vec<(usize, usize)>> =
                (0..ev.cols.len()).map(|si| vec![(vid, si)]).collect();
            (ev.cols.clone(), ev.col_names.clone(), facs)
        } else {
            let v0 = &term[0];
            let vid0 = var_id_map[v0];
            let ev0 = &var_enc[v0];
            let mut cur_cols = ev0.cols.clone();
            let mut cur_names = ev0.col_names.clone();
            let mut cur_factors: Vec<Vec<(usize, usize)>> =
                (0..ev0.cols.len()).map(|si| vec![(vid0, si)]).collect();
            for v in &term[1..] {
                let vid2 = var_id_map[v];
                let ev2 = &var_enc[v];
                let cap = cur_cols.len() * ev2.cols.len();
                let mut next_cols = Vec::with_capacity(cap);
                let mut next_names = Vec::with_capacity(cap);
                let mut next_factors = Vec::with_capacity(cap);
                for ((c1, n1), f1) in cur_cols.iter().zip(cur_names.iter()).zip(cur_factors.iter()) {
                    for (si2, (c2, n2)) in ev2.cols.iter().zip(ev2.col_names.iter()).enumerate() {
                        let prod: Vec<f64> =
                            c1.iter().zip(c2.iter()).map(|(&a, &b)| a * b).collect();
                        next_cols.push(prod);
                        next_names.push(format!("{n1}:{n2}"));
                        let mut f = f1.clone();
                        f.push((vid2, si2));
                        next_factors.push(f);
                    }
                }
                cur_cols = next_cols;
                cur_names = next_names;
                cur_factors = next_factors;
            }
            (cur_cols, cur_names, cur_factors)
        };

        let start_col = all_cols.len();
        let ncols = term_cols.len();
        all_cols.extend(term_cols);
        col_names.extend(term_cnames);
        col_factors.extend(term_factors);
        let col_range: Vec<usize> = (start_col..(start_col + ncols)).collect();
        if let Some(canon) = canonicalize_term(&tname) {
            canon_term_map.insert(canon, (tname.clone(), col_range.clone()));
        }
        term_col_map.insert(tname, col_range);
    }

    let x = Matrix::from_cols(ns, &all_cols);

    let (resolved_term_name, mut test_cols) = if let Some(cols) = term_col_map.get(&test_var) {
        (test_var.clone(), cols.clone())
    } else if let Some((orig_name, cols)) = canonicalize_term(&test_var)
        .and_then(|c| canon_term_map.get(&c))
    {
        (orig_name.clone(), cols.clone())
    } else {
        return Err(LangurError::InvalidParam(format!(
            "test term '{test_var}' not found in formula terms: {:?}",
            term_col_map.keys().collect::<Vec<_>>()
        )));
    };
    let test_var = resolved_term_name;

    let mut is_two_group = false;
    let mut mask_a = vec![false; ns];
    let mut mask_b = vec![false; ns];
    let mut label_a = "A".to_owned();
    let mut label_b = "B".to_owned();
    let mut is_continuous_test = false;
    let mut test_label = test_var.clone();

    if let Some(ev) = var_enc.get(&test_var) {
        if !ev.is_cat {
            is_continuous_test = true;
        } else {
            let ci = col_idx_map[&test_var];
            let raw_vals: Vec<&str> = kept_rows.iter().map(|r| r[ci].as_str()).collect();
            if let (Some(ref c_num), Some(ref c_den)) = (contrast_num, contrast_den) {
                if !ev.levels.contains(c_num) {
                    return Err(LangurError::InvalidParam(format!(
                        "contrast level '{c_num}' not found in '{test_var}' (available: {:?})",
                        ev.levels
                    )));
                }
                let target_col = format!("{test_var}:{c_num}");
                let cidx = col_names
                    .iter()
                    .position(|n| n == &target_col)
                    .ok_or_else(|| {
                        LangurError::InvalidParam(format!(
                            "could not locate contrast column '{target_col}'"
                        ))
                    })?;
                test_cols = vec![cidx];
                is_two_group = true;
                for i in 0..ns {
                    mask_a[i] = raw_vals[i] == c_num.as_str();
                    mask_b[i] = raw_vals[i] == c_den.as_str();
                }
                label_a = c_num.clone();
                label_b = c_den.clone();
                test_label = format!("{test_var}:{c_num}_vs_{c_den}");
            } else if ev.levels.len() == 2 {
                // Binary categorical: levels[0] = reference (B, 0), levels[1] = tested (A, 1)
                is_two_group = true;
                for i in 0..ns {
                    mask_a[i] = raw_vals[i] == ev.levels[1].as_str();
                    mask_b[i] = raw_vals[i] == ev.levels[0].as_str();
                }
                label_a = ev.levels[1].clone();
                label_b = ev.levels[0].clone();
                test_label = format!("{test_var}:{}_vs_{}", ev.levels[1], ev.levels[0]);
            }
        }
    }

    Ok(DesignSpec {
        files,
        sample_names,
        x,
        col_names,
        col_factors,
        test_cols,
        is_two_group,
        group_a_mask: mask_a,
        group_b_mask: mask_b,
        group_a_label: label_a,
        group_b_label: label_b,
        test_label,
        is_continuous_test,
    })
}

/// Numerically condition a non-intercept design column by centering & scaling `(x - mean) / sd`
/// ONLY when it is non-binary (not strictly in `{0.0, 1.0}`) and either extreme in magnitude or
/// heavily offset relative to its spread (e.g. `[1e9, 1e9+1, ...]`, `[0, 1, ..., 1e9]`, or `[1e-8, ...]`).
///
/// Uses shifted two-pass arithmetic around `col[0]` to avoid catastrophic cancellation on
/// huge-offset covariates. Returns `(conditioned_col, scale_factor, zero_val)` where
/// `x = mean + scale * z` and `zero_val` is the conditioned coordinate corresponding to raw `x = 0.0`
/// (`-mean / sd` when centered, `0.0` when uncentered), preserving `span(1, x) == span(1, z)`
/// identically while leaving `{0, 1}` dummy columns untouched (`scale_factor == 1.0`, `zero_val == 0.0`).
fn condition_non_intercept_col(col: Vec<f64>) -> (Vec<f64>, f64, f64) {
    let m = col.len();
    if m == 0 {
        return (col, 1.0, 0.0);
    }
    let is_binary_01 = col.iter().all(|&v| v == 0.0 || v == 1.0);
    if is_binary_01 {
        return (col, 1.0, 0.0);
    }
    // Two-pass shifted mean & variance around col[0] (exact even at 1e9 + {0..5}!)
    let x0 = col[0];
    let mut sum_d = 0.0f64;
    let mut max_abs = 0.0f64;
    for &v in &col {
        sum_d += v - x0;
        let a = v.abs();
        if a > max_abs {
            max_abs = a;
        }
    }
    let mean_d = sum_d / (m as f64);
    let mean = x0 + mean_d;
    let mut ss = 0.0f64;
    for &v in &col {
        let diff = (v - x0) - mean_d;
        ss += diff * diff;
    }
    let sd = (ss / (m as f64)).sqrt();
    if !sd.is_finite() || sd == 0.0 {
        // Constant non-binary column -> linearly dependent on intercept; zero it cleanly
        return (vec![0.0; m], 1.0, 0.0);
    }
    if max_abs > 10.0 || max_abs < 0.1 || mean.abs() > 10.0 * sd {
        let inv_sd = 1.0 / sd;
        let z: Vec<f64> = col.iter().map(|&v| ((v - x0) - mean_d) * inv_sd).collect();
        let zero_val = (-x0 - mean_d) * inv_sd;
        (z, sd, zero_val)
    } else {
        (col, 1.0, 0.0)
    }
}

/// Full-rank event sub-matrices `(x_full, x_null, p0, keep_test, col_scales)` returned by
/// [`build_event_matrices_scaled`].
pub type ScaledEventMatrices = (Matrix, Matrix, usize, Vec<usize>, Vec<f64>);

/// Detailed full-rank event sub-matrices including kept original nuisance column indices
/// and conditioned zero-reference coordinates (`col_zeros[c]` = conditioned value of raw `0.0`).
pub struct EventMatrices {
    pub x_full: Matrix,
    pub x_null: Matrix,
    pub p0: usize,
    pub keep_nuis: Vec<usize>,
    pub keep_test: Vec<usize>,
    pub col_scales: Vec<f64>,
    pub col_zeros: Vec<f64>,
}

/// Full-rank event sub-matrices including kept original nuisance column indices `keep_nuis`
/// (aligned with columns `0..p0` of `x_full` / `x_null`) and `col_zeros` for exact counterfactual
/// evaluation of centered interaction columns.
pub fn build_event_matrices_detailed(
    x: &Matrix,
    valid_idx: &[usize],
    test_cols: &[usize],
) -> Option<EventMatrices> {
    let m = valid_idx.len();
    let p_all = x.cols;
    if m == 0 || p_all == 0 {
        return None;
    }

    let test_set: FxHashSet<usize> = test_cols.iter().copied().collect();
    let nuis_cols: Vec<usize> = (0..p_all).filter(|c| !test_set.contains(c)).collect();

    let extract_col = |c: usize| -> Vec<f64> { valid_idx.iter().map(|&r| x.get(r, c)).collect() };

    let adds_rank = |base_cols: &[Vec<f64>], cand_col: &[f64]| -> bool {
        let mut all = Vec::with_capacity(base_cols.len() + 1);
        all.extend_from_slice(base_cols);
        all.push(cand_col.to_vec());
        let mat = Matrix::from_cols(m, &all);
        matrix_rank_pivoted_qr(&mat) > base_cols.len()
    };

    // 1. Linearly independent nuisance columns (intercept first; condition non-intercept continuous cols)
    let mut x0_cols: Vec<Vec<f64>> = Vec::new();
    let mut keep_nuis: Vec<usize> = Vec::new();
    let mut col_scales: Vec<f64> = Vec::new();
    let mut col_zeros: Vec<f64> = Vec::new();
    let has_intercept = nuis_cols.first().copied() == Some(0)
        && valid_idx.iter().all(|&r| (x.get(r, 0) - 1.0).abs() < 1e-12);
    for nc in nuis_cols {
        let raw_col = extract_col(nc);
        let (col, sc, z0) = if has_intercept && nc > 0 {
            condition_non_intercept_col(raw_col)
        } else {
            (raw_col, 1.0, 0.0)
        };
        if adds_rank(&x0_cols, &col) {
            keep_nuis.push(nc);
            x0_cols.push(col);
            col_scales.push(sc);
            col_zeros.push(z0);
        }
    }
    let p0 = x0_cols.len();

    // 2. Tested columns adding independent rank beyond X0
    let mut cur_cols = x0_cols.clone();
    let mut keep_test = Vec::new();
    for &tc in test_cols {
        let raw_col = extract_col(tc);
        let (col, sc, z0) = if has_intercept && tc > 0 {
            condition_non_intercept_col(raw_col)
        } else {
            (raw_col, 1.0, 0.0)
        };
        if adds_rank(&cur_cols, &col) {
            keep_test.push(tc);
            cur_cols.push(col);
            col_scales.push(sc);
            col_zeros.push(z0);
        }
    }

    if keep_test.is_empty() || m < cur_cols.len() {
        return None;
    }

    let x_null = Matrix::from_cols(m, &x0_cols);
    let x_full = Matrix::from_cols(m, &cur_cols);
    Some(EventMatrices {
        x_full,
        x_null,
        p0,
        keep_nuis,
        keep_test,
        col_scales,
        col_zeros,
    })
}

/// Full-rank event sub-matrices `(x_full, x_null, p0, keep_test, col_scales)` after subsetting
/// `design.x` to `valid_idx`, conditioning ill-scaled continuous columns, and dropping collinear
/// nuisance columns via column-pivoted Householder QR.
/// Always keeps `(Intercept)` (column 0) first; returns `None` if the tested contrast becomes unidentifiable.
pub fn build_event_matrices_scaled(
    x: &Matrix,
    valid_idx: &[usize],
    test_cols: &[usize],
) -> Option<ScaledEventMatrices> {
    let em = build_event_matrices_detailed(x, valid_idx, test_cols)?;
    Some((em.x_full, em.x_null, em.p0, em.keep_test, em.col_scales))
}

/// Full-rank event sub-matrices `(x_full, x_null, p0, keep_test)` after subsetting `design.x`
/// to `valid_idx` and dropping collinear nuisance columns via column-pivoted Householder QR.
/// Always keeps `(Intercept)` (column 0) first; returns `None` if the tested contrast becomes unidentifiable.
pub fn build_event_matrices(
    x: &Matrix,
    valid_idx: &[usize],
    test_cols: &[usize],
) -> Option<(Matrix, Matrix, usize, Vec<usize>)> {
    let (xf, xn, p0, kt, _) = build_event_matrices_scaled(x, valid_idx, test_cols)?;
    Some((xf, xn, p0, kt))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_resolve_glob_strict_psi_suffix_matching() {
        let dir = tempfile::tempdir().unwrap();
        for name in [
            "s1.psi.gz",
            "s2.psi",
            "s3.psi.gz.tmp",
            "s4.psi.bak",
            "s5.psi.diff.gz",
            "s6.apa.gz",
            "s7.gene.tpm.gz",
        ] {
            std::fs::write(dir.path().join(name), "").unwrap();
        }
        let got = resolve_glob_or_list("s", dir.path()).unwrap();
        let names: Vec<String> = got
            .iter()
            .map(|p| p.file_name().unwrap().to_string_lossy().into_owned())
            .collect();
        assert_eq!(names, vec!["s1.psi.gz", "s2.psi"]);
    }
}
