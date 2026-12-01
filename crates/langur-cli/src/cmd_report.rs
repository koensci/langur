use clap::Args;
use langur_core::delta::{relative_path_string, DeltaManifest};
use langur_core::{LangurError, Result};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

#[derive(Args)]
pub struct ReportArgs {
    /// Path to <out>.manifest.json emitted by `langur delta` (and optionally updated by `langur annotate`)
    pub manifest: PathBuf,

    /// Output Marimo reactive notebook path (.py)
    #[arg(short = 'o', long = "out", default_value = "./langur_report.py")]
    pub out: PathBuf,

    /// Custom report title (defaults to "Langur Multi-Modal RNA-seq Report — <test_label>")
    #[arg(long = "title")]
    pub title: Option<String>,

    /// Omit the PEP 723 `# /// script` inline dependency header
    #[arg(long = "no-pep723")]
    pub no_pep723: bool,
}

fn py_str_literal(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for ch in s.chars() {
        match ch {
            '\\' => out.push_str("\\\\"),
            '"' => out.push_str("\\\""),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                use std::fmt::Write as _;
                let _ = write!(out, "\\x{:02x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

pub fn render_marimo_notebook(
    rel_manifest: &str,
    title: &str,
    include_pep723: bool,
) -> String {
    let mut out = String::with_capacity(20_000);
    if include_pep723 {
        out.push_str(
            "# /// script\n\
             # requires-python = \">=3.10\"\n\
             # dependencies = [\n\
             #     \"marimo>=0.11.0\",\n\
             #     \"polars>=1.0.0\",\n\
             #     \"altair>=5.5.0\",\n\
             # ]\n\
             # ///\n\n",
        );
    }

    let title_lit = py_str_literal(title);
    let manifest_lit = py_str_literal(rel_manifest);

    // Single-pass template substitution so `--title` containing `__LANGUR_MANIFEST__` cannot
    // inject tokens into the generated Python notebook.
    let mut rest = MARIMO_TEMPLATE;
    while !rest.is_empty() {
        let i_title = rest.find("__LANGUR_TITLE__");
        let i_man = rest.find("__LANGUR_MANIFEST__");
        match (i_title, i_man) {
            (Some(a), Some(b)) if a <= b => {
                out.push_str(&rest[..a]);
                out.push_str(&title_lit);
                rest = &rest[a + "__LANGUR_TITLE__".len()..];
            }
            (Some(_), Some(b)) | (None, Some(b)) => {
                out.push_str(&rest[..b]);
                out.push_str(&manifest_lit);
                rest = &rest[b + "__LANGUR_MANIFEST__".len()..];
            }
            (Some(a), None) => {
                out.push_str(&rest[..a]);
                out.push_str(&title_lit);
                rest = &rest[a + "__LANGUR_TITLE__".len()..];
            }
            (None, None) => {
                out.push_str(rest);
                break;
            }
        }
    }
    out
}

const MARIMO_TEMPLATE: &str = r####"import marimo

__generated_with = "0.11.0"
app = marimo.App(width="full", app_title=__LANGUR_TITLE__)


@app.cell
def _():
    import html
    import json
    import math
    from pathlib import Path

    import altair as alt
    import marimo as mo
    import polars as pl

    alt.data_transformers.disable_max_rows()

    DEFAULT_MANIFEST_REL = __LANGUR_MANIFEST__
    REPORT_TITLE = __LANGUR_TITLE__
    NULL_VALUES = ["NA", "NaN", "nan", "null", ""]

    def fmt_sig(v):
        if v is None:
            return "NA"
        try:
            fv = float(v)
        except (TypeError, ValueError):
            return str(v)
        if math.isnan(fv):
            return "NA"
        if fv == 0.0:
            return "<1e-300"
        if abs(fv) < 1e-3:
            return f"{fv:.2e}"
        return f"{fv:.4f}"

    def fmt_num(v, digits=3):
        if v is None:
            return "NA"
        try:
            fv = float(v)
        except (TypeError, ValueError):
            return str(v)
        if math.isnan(fv):
            return "NA"
        return f"{fv:.{digits}f}"

    def fmt_int(v):
        if v is None:
            return "NA"
        try:
            fv = float(v)
        except (TypeError, ValueError):
            return str(v)
        if math.isnan(fv):
            return "NA"
        return f"{int(round(fv)):,}"

    _SCI_COLS = {
        "Pvalue", "FDR", "Top_Pvalue", "Top_FDR", "Gene_Pvalue", "Gene_FDR",
        "Svalue", "Min_Svalue", "LFSR", "Min_LFSR",
        "DGE_Pvalue", "DGE_FDR", "DGE_Svalue", "Gene_DGE_Pvalue", "Gene_DGE_FDR",
    }
    _DEC3_COLS = {
        "DeltaPsi", "Post_DeltaPsi", "Post_SD", "Top_DeltaPsi",
        "Top_Post_DeltaPsi", "Top_Post_SD", "Psi_A", "Psi_B",
        "Log2FC", "Post_Log2FC", "DGE_Log2FC", "DGE_Post_Log2FC",
        "Gene_Log2FC", "LogOddsRatio", "SE", "Dispersion", "LRT",
        "Prob_Dpsi", "Max_Prob_Dpsi", "Prob_LFC", "Entropy",
        "Decay_3p_5p", "Median_RI_Psi",
    }
    _DEC1_COLS = {
        "BaseMean", "DGE_BaseMean", "Gene_BaseMean", "MeanReads_A", "MeanReads_B",
        "Mapped_Pct", "Decoy_Filtered_Pct", "Strand_Sense_Pct",
        "FLD_Mean", "FLD_SD", "XIST_TPM", "ChrY_TPM",
    }
    _INT_COLS = {
        "Total_Reads", "Event_Len_bp", "Delta_AA", "Num_Tested",
        "Num_Poly", "Num_Sig_Events", "SampleCnt_A", "SampleCnt_B",
    }

    def build_fmt_map(cols):
        fmap = {}
        for c in cols:
            if c in _SCI_COLS:
                fmap[c] = fmt_sig
            elif c in _DEC3_COLS:
                fmap[c] = lambda v: fmt_num(v, 3)
            elif c in _DEC1_COLS:
                fmap[c] = lambda v: fmt_num(v, 1)
            elif c in _INT_COLS:
                fmap[c] = fmt_int
        return fmap

    def select_display_df(df, priority_cols, drop_cols=None):
        drop_set = set(drop_cols or [])
        present = [c for c in df.columns if c not in drop_set]
        present_set = set(present)
        ordered = []
        seen = set()
        for c in priority_cols:
            if c in present_set and c not in seen:
                ordered.append(c)
                seen.add(c)
        for c in present:
            if c not in seen:
                ordered.append(c)
                seen.add(c)
        return df.select(ordered)

    def _fval(row, key):
        v = row.get(key)
        if v is None:
            return None
        try:
            fv = float(v)
        except (TypeError, ValueError):
            return None
        return None if math.isnan(fv) else fv

    def _truthy(val):
        return str(val).strip().lower() in ("true", "yes", "1")

    def render_mini_sashimi_svg(row, label_a="Group A", label_b="Group B"):
        """Render a lightweight inline-SVG splice-graph Sashimi schematic from event stats."""
        gname = str(row.get("Gene_Name") or row.get("Gene") or "")
        etype = str(row.get("Type") or "CE")
        coord = str(row.get("Coord") or "")
        strand = str(row.get("Strand") or "?")
        node = str(row.get("Node") or "")
        cons = str(row.get("Consequence") or "")
        frame = str(row.get("Frame_Effect") or "")
        elen = _fval(row, "Event_Len_bp")
        daa = _fval(row, "Delta_AA")
        psi_a = _fval(row, "Psi_A")
        psi_b = _fval(row, "Psi_B")
        dpsi = _fval(row, "DeltaPsi")
        post_dpsi = _fval(row, "Post_DeltaPsi")
        reads_a = _fval(row, "MeanReads_A")
        reads_b = _fval(row, "MeanReads_B")
        fdr = _fval(row, "FDR")
        sval = _fval(row, "Svalue")
        ptc_inc = _truthy(row.get("PTC_Inc")) or cons in ("NMD_on_Inclusion", "PTC_Both")
        ptc_exc = _truthy(row.get("PTC_Exc")) or cons in ("NMD_on_Exclusion", "PTC_Both")

        len_txt = f"{int(round(elen)):,} bp" if elen is not None else ""
        cons_parts = [p for p in [cons, frame, (f"ΔAA {int(round(daa))}" if daa is not None else "")] if p and p != "NA"]
        meta_left = " · ".join(p for p in [gname, f"Node {node}" if node else "", etype, f"{coord} ({strand})" if coord else "", len_txt] if p)
        stat_parts = []
        if dpsi is not None:
            stat_parts.append(f"ΔΨ {dpsi:+.3f}")
        if post_dpsi is not None:
            stat_parts.append(f"EB {post_dpsi:+.3f}")
        if sval is not None:
            stat_parts.append(f"S-val {fmt_sig(sval)}")
        elif fdr is not None:
            stat_parts.append(f"FDR {fmt_sig(fdr)}")
        meta_right = " | ".join(stat_parts)
        cons_badge = " · ".join(cons_parts)

        W, H = 780, 236
        tracks = [
            (label_a, psi_a, reads_a, "#2563eb", 92),
            (label_b, psi_b, reads_b, "#64748b", 180),
        ]

        def _sw(frac):
            if frac is None:
                return 1.6
            return 1.0 + 4.5 * max(0.0, min(1.0, frac))

        def _op(frac):
            if frac is None:
                return 0.45
            return 0.25 + 0.75 * max(0.0, min(1.0, frac))

        parts = [
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" '
            f'style="width:100%;max-width:{W}px;height:auto;background:#f8fafc;border:1px solid #e2e8f0;border-radius:10px;font-family:-apple-system,BlinkMacSystemFont,Segoe UI,sans-serif;">',
            f'<text x="16" y="22" font-size="12.5" font-weight="700" fill="#0f172a">{html.escape(meta_left)}</text>',
            f'<text x="{W - 16}" y="22" font-size="11.5" font-weight="600" fill="#334155" text-anchor="end">{html.escape(meta_right)}</text>',
        ]
        if cons_badge:
            badge_col = "#dc2626" if (ptc_inc or ptc_exc) else ("#0284c7" if cons == "In-frame_CDS" else "#475569")
            parts.append(f'<text x="16" y="38" font-size="11" font-weight="600" fill="{badge_col}">{html.escape(cons_badge)}</text>')

        parts.append(f'<line x1="16" y1="47" x2="{W - 16}" y2="47" stroke="#e2e8f0" stroke-width="1"/>')

        for t_label, psi, reads, col, cy in tracks:
            inc = max(0.0, min(1.0, psi)) if psi is not None else None
            exc = (1.0 - inc) if inc is not None else None
            inc_r = f" (~{int(round(reads * inc)):,} r)" if (reads is not None and inc is not None) else ""
            exc_r = f" (~{int(round(reads * exc)):,} r)" if (reads is not None and exc is not None) else ""
            psi_txt = f"Ψ = {inc:.3f}" if inc is not None else "Ψ = NA"
            rds_txt = f"{reads:,.1f} reads" if reads is not None else "reads NA"

            # Track label & right stats
            parts.append(f'<text x="16" y="{cy - 2}" font-size="12" font-weight="700" fill="{col}">{html.escape(t_label[:16])}</text>')
            parts.append(f'<text x="16" y="{cy + 13}" font-size="10.5" fill="#475569">{html.escape(psi_txt)}</text>')
            parts.append(f'<text x="{W - 16}" y="{cy + 4}" font-size="10.5" fill="#475569" text-anchor="end">{html.escape(rds_txt)}</text>')

            # Intron baseline
            x0, x1 = 128, 636
            parts.append(f'<line x1="{x0}" y1="{cy}" x2="{x1}" y2="{cy}" stroke="#cbd5e1" stroke-width="2"/>')

            alt_fill = "#ef4444" if ptc_inc else "#f59e0b"
            alt_stroke = "#b91c1c" if ptc_inc else "#d97706"

            if etype == "RI":
                # Retained intron: left exon, intron fill scaled by Psi, right exon, spliced-out arc
                ri_op = (0.15 + 0.70 * inc) if inc is not None else 0.35
                parts.append(f'<rect x="135" y="{cy - 11}" width="115" height="22" rx="3" fill="#334155"/>')
                parts.append(f'<rect x="250" y="{cy - 7}" width="260" height="14" fill="{alt_fill}" fill-opacity="{ri_op:.2f}" stroke="{alt_stroke}" stroke-dasharray="3,2"/>')
                parts.append(f'<rect x="510" y="{cy - 11}" width="115" height="22" rx="3" fill="#334155"/>')
                parts.append(f'<path d="M 250 {cy - 11} Q 380 {cy - 44} 510 {cy - 11}" fill="none" stroke="{col}" stroke-width="{_sw(exc):.2f}" stroke-opacity="{_op(exc):.2f}"/>')
                exc_lbl = f"spliced {exc:.2f}{exc_r}" if exc is not None else "spliced"
                parts.append(f'<text x="380" y="{cy - 30}" font-size="10" fill="{col}" text-anchor="middle">{html.escape(exc_lbl)}</text>')
                if inc is not None:
                    parts.append(f'<text x="380" y="{cy + 20}" font-size="10" fill="#92400e" text-anchor="middle">retained Ψ={inc:.2f}{html.escape(inc_r)}</text>')
            elif etype in ("AA", "AD"):
                # Alternative 3' / 5' splice site
                parts.append(f'<rect x="135" y="{cy - 11}" width="105" height="22" rx="3" fill="#334155"/>')
                if etype == "AA":
                    parts.append(f'<rect x="405" y="{cy - 11}" width="85" height="22" rx="2" fill="{alt_fill}" stroke="{alt_stroke}"/>')
                    parts.append(f'<rect x="490" y="{cy - 11}" width="135" height="22" rx="3" fill="#334155"/>')
                    parts.append(f'<path d="M 240 {cy - 11} Q 322 {cy - 42} 405 {cy - 11}" fill="none" stroke="{col}" stroke-width="{_sw(inc):.2f}" stroke-opacity="{_op(inc):.2f}"/>')
                    parts.append(f'<path d="M 240 {cy + 11} Q 365 {cy + 40} 490 {cy + 11}" fill="none" stroke="#94a3b8" stroke-width="{_sw(exc):.2f}" stroke-opacity="{_op(exc):.2f}"/>')
                else:
                    parts.append(f'<rect x="240" y="{cy - 11}" width="85" height="22" rx="2" fill="{alt_fill}" stroke="{alt_stroke}"/>')
                    parts.append(f'<rect x="515" y="{cy - 11}" width="110" height="22" rx="3" fill="#334155"/>')
                    parts.append(f'<path d="M 325 {cy - 11} Q 420 {cy - 42} 515 {cy - 11}" fill="none" stroke="{col}" stroke-width="{_sw(inc):.2f}" stroke-opacity="{_op(inc):.2f}"/>')
                    parts.append(f'<path d="M 240 {cy + 11} Q 377 {cy + 40} 515 {cy + 11}" fill="none" stroke="#94a3b8" stroke-width="{_sw(exc):.2f}" stroke-opacity="{_op(exc):.2f}"/>')
                if inc is not None:
                    parts.append(f'<text x="375" y="{cy - 30}" font-size="10" fill="{col}" text-anchor="middle">prox {inc:.2f}{html.escape(inc_r)}</text>')
                    parts.append(f'<text x="375" y="{cy + 36}" font-size="10" fill="#64748b" text-anchor="middle">dist {exc:.2f}{html.escape(exc_r)}</text>')
            elif etype == "BS":
                # Back-splice / circRNA loop
                parts.append(f'<rect x="220" y="{cy - 11}" width="120" height="22" rx="3" fill="{alt_fill}" stroke="{alt_stroke}"/>')
                parts.append(f'<rect x="420" y="{cy - 11}" width="120" height="22" rx="3" fill="{alt_fill}" stroke="{alt_stroke}"/>')
                parts.append(f'<path d="M 540 {cy - 11} C 540 {cy - 48}, 220 {cy - 48}, 220 {cy - 11}" fill="none" stroke="{col}" stroke-width="{_sw(inc):.2f}" stroke-opacity="{_op(inc):.2f}"/>')
                lbl = f"back-splice circ Ψ={inc:.2f}{inc_r}" if inc is not None else "back-splice"
                parts.append(f'<text x="380" y="{cy - 32}" font-size="10" fill="{col}" text-anchor="middle">{html.escape(lbl)}</text>')
            elif etype in ("AF", "AL", "TS", "TE"):
                # Alternative first/last exon or TSS/APA
                parts.append(f'<rect x="145" y="{cy - 11}" width="110" height="22" rx="3" fill="{alt_fill}" stroke="{alt_stroke}"/>')
                parts.append(f'<rect x="315" y="{cy - 11}" width="110" height="22" rx="3" fill="#94a3b8"/>')
                parts.append(f'<rect x="505" y="{cy - 11}" width="120" height="22" rx="3" fill="#334155"/>')
                parts.append(f'<path d="M 255 {cy - 11} Q 380 {cy - 44} 505 {cy - 11}" fill="none" stroke="{col}" stroke-width="{_sw(inc):.2f}" stroke-opacity="{_op(inc):.2f}"/>')
                parts.append(f'<path d="M 425 {cy + 11} Q 465 {cy + 36} 505 {cy + 11}" fill="none" stroke="#94a3b8" stroke-width="{_sw(exc):.2f}" stroke-opacity="{_op(exc):.2f}"/>')
                if inc is not None:
                    parts.append(f'<text x="380" y="{cy - 31}" font-size="10" fill="{col}" text-anchor="middle">isoform A {inc:.2f}{html.escape(inc_r)}</text>')
                    parts.append(f'<text x="465" y="{cy + 34}" font-size="10" fill="#64748b" text-anchor="middle">alt {exc:.2f}</text>')
            else:
                # Default: Cassette Exon (CE) — flanking constitutive exons + central alt exon
                parts.append(f'<rect x="135" y="{cy - 11}" width="100" height="22" rx="3" fill="#334155"/>')
                parts.append(f'<rect x="330" y="{cy - 11}" width="100" height="22" rx="3" fill="{alt_fill}" stroke="{alt_stroke}" stroke-width="1.5"/>')
                parts.append(f'<rect x="525" y="{cy - 11}" width="100" height="22" rx="3" fill="#334155"/>')
                # Inclusion arcs (top)
                parts.append(f'<path d="M 235 {cy - 11} Q 282 {cy - 40} 330 {cy - 11}" fill="none" stroke="{col}" stroke-width="{_sw(inc):.2f}" stroke-opacity="{_op(inc):.2f}"/>')
                parts.append(f'<path d="M 430 {cy - 11} Q 477 {cy - 40} 525 {cy - 11}" fill="none" stroke="{col}" stroke-width="{_sw(inc):.2f}" stroke-opacity="{_op(inc):.2f}"/>')
                # Exclusion arc (bottom)
                exc_col = "#dc2626" if ptc_exc else "#94a3b8"
                parts.append(f'<path d="M 235 {cy + 11} Q 380 {cy + 40} 525 {cy + 11}" fill="none" stroke="{exc_col}" stroke-width="{_sw(exc):.2f}" stroke-opacity="{_op(exc):.2f}"/>')
                if inc is not None:
                    parts.append(f'<text x="380" y="{cy - 28}" font-size="10" font-weight="600" fill="{col}" text-anchor="middle">incl {inc:.2f}{html.escape(inc_r)}</text>')
                    skip_note = " · PTC on skip" if ptc_exc else ""
                    parts.append(f'<text x="380" y="{cy + 36}" font-size="10" fill="{exc_col}" text-anchor="middle">skip {exc:.2f}{html.escape(exc_r)}{skip_note}</text>')
                if ptc_inc:
                    parts.append(f'<text x="380" y="{cy + 4}" font-size="9.5" font-weight="700" fill="#ffffff" text-anchor="middle">PTC</text>')
                elif len_txt:
                    parts.append(f'<text x="380" y="{cy + 4}" font-size="9.5" font-weight="700" fill="#ffffff" text-anchor="middle">{html.escape(len_txt)}</text>')

        parts.append("</svg>")
        return "".join(parts)

    def padded_domain(series, pad_low=0.14, pad_high=0.14, min_span=1e-3, floor_val=None):
        vals = series.drop_nulls()
        if vals.len() == 0:
            return None
        lo = float(vals.min())
        hi = float(vals.max())
        if math.isnan(lo) or math.isnan(hi):
            return None
        span = max(hi - lo, min_span)
        d_lo = lo - span * pad_low
        d_hi = hi + span * pad_high
        if floor_val is not None:
            d_lo = max(floor_val, d_lo)
        return [d_lo, d_hi]

    def inward_label_layers(
        df,
        x_col,
        y_col,
        text_col,
        mid_x=0.0,
        dx=7,
        dy=-5,
        font_size=10,
        font_weight="bold",
        color="#334155",
    ):
        if df is None or df.height == 0:
            return []
        layers = []
        left_df = df.filter(pl.col(x_col) <= mid_x)
        right_df = df.filter(pl.col(x_col) > mid_x)
        if left_df.height > 0:
            layers.append(
                alt.Chart(left_df)
                .mark_text(align="left", dx=dx, dy=dy, fontSize=font_size, fontWeight=font_weight, color=color)
                .encode(x=alt.X(f"{x_col}:Q"), y=alt.Y(f"{y_col}:Q"), text=f"{text_col}:N")
            )
        if right_df.height > 0:
            layers.append(
                alt.Chart(right_df)
                .mark_text(align="right", dx=-dx, dy=dy, fontSize=font_size, fontWeight=font_weight, color=color)
                .encode(x=alt.X(f"{x_col}:Q"), y=alt.Y(f"{y_col}:Q"), text=f"{text_col}:N")
            )
        return layers

    def extract_pick_keys(selections, param_name="pick", field="_row_key"):
        if not isinstance(selections, dict):
            return []
        entry = selections.get(param_name)
        if not isinstance(entry, dict):
            return []
        vals = entry.get(field)
        if isinstance(vals, list):
            return [str(v) for v in vals if v is not None]
        vl = entry.get("vlPoint")
        if isinstance(vl, dict) and isinstance(vl.get("or"), list):
            out = []
            for item in vl["or"]:
                if isinstance(item, dict) and field in item and item[field] is not None:
                    out.append(str(item[field]))
            return out
        return []

    return (
        DEFAULT_MANIFEST_REL,
        NULL_VALUES,
        Path,
        REPORT_TITLE,
        alt,
        build_fmt_map,
        extract_pick_keys,
        fmt_int,
        fmt_num,
        fmt_sig,
        html,
        inward_label_layers,
        json,
        math,
        mo,
        padded_domain,
        pl,
        render_mini_sashimi_svg,
        select_display_df,
    )


@app.cell
def _(DEFAULT_MANIFEST_REL, Path, REPORT_TITLE, mo):
    _nb_dir = Path(__file__).resolve().parent
    _default_path = str((_nb_dir / DEFAULT_MANIFEST_REL).resolve())
    manifest_path_ui = mo.ui.text(
        value=_default_path,
        label="Manifest JSON",
        full_width=True,
    )
    mo.vstack(
        [
            mo.md(f"# {REPORT_TITLE}"),
            mo.accordion({"Data Source (Manifest JSON)": manifest_path_ui}),
        ],
        gap=0.25,
    )
    return (manifest_path_ui,)


@app.cell
def _(NULL_VALUES, Path, json, manifest_path_ui, mo, pl):
    manifest_file = Path(manifest_path_ui.value).expanduser()
    mo.stop(
        not manifest_file.is_file(),
        mo.callout(
            mo.md(f"Manifest file not found: `{manifest_file}`"),
            kind="danger",
        ),
    )

    manifest = json.loads(manifest_file.read_text(encoding="utf-8-sig"))
    base_dir = manifest_file.parent

    def _resolve_existing_file(key):
        rel = manifest.get("files", {}).get(key)
        if not rel:
            return None
        p = Path(rel)
        cand = p if p.is_absolute() else (base_dir / p)
        return cand if cand.is_file() else None

    _STR_COLS = {
        "Gene", "Gene_Name", "Node", "Top_Node", "Coord", "Top_Coord",
        "Strand", "Top_Strand", "Type", "Top_Type", "Ref_Tx", "Region",
        "Frame_Effect", "Consequence", "Sample", "Resolved_Strand",
        "Inferred_Sex", "Out_Prefix", "Complexity", "PTC_Inc", "PTC_Exc",
    }
    _FLOAT_COLS = {
        "Psi_A", "Psi_B", "DeltaPsi", "Top_DeltaPsi", "Post_DeltaPsi",
        "Top_Post_DeltaPsi", "Post_SD", "Top_Post_SD", "LogOddsRatio",
        "Log2FC", "Post_Log2FC", "BaseMean", "Pvalue", "FDR",
        "Gene_Pvalue", "Gene_FDR", "Top_FDR", "LFSR", "Min_LFSR",
        "Svalue", "Min_Svalue", "Prob_Dpsi", "Max_Prob_Dpsi", "Prob_LFC",
        "Mapped_Pct", "Decoy_Filtered_Pct", "Strand_Sense_Pct",
        "FLD_Mean", "FLD_SD", "Decay_3p_5p", "Median_RI_Psi",
        "Delta_AA", "Event_Len_bp", "Num_Tested", "Num_Sig_Events",
        "Total_Reads", "XIST_TPM", "ChrY_TPM", "MeanReads_A", "MeanReads_B",
        "SE", "Dispersion", "LRT", "Entropy", "Gene_BaseMean", "Gene_Log2FC",
        "Gene_DGE_Pvalue", "Gene_DGE_FDR", "Top_Pvalue",
    }

    def _read_tsv(path):
        if path is None or not path.is_file():
            return None
        hdr = pl.read_csv(
            path,
            separator="\t",
            n_rows=0,
            null_values=NULL_VALUES,
        ).columns
        overrides = {}
        for col in hdr:
            if col in _STR_COLS:
                overrides[col] = pl.Utf8
            elif col in _FLOAT_COLS:
                overrides[col] = pl.Float64
        return pl.read_csv(
            path,
            separator="\t",
            null_values=NULL_VALUES,
            infer_schema_length=None,
            schema_overrides=overrides,
            ignore_errors=False,
        )

    diff_path = _resolve_existing_file("annotated") or _resolve_existing_file("diff")
    gene_path = _resolve_existing_file("gene")
    dge_path = _resolve_existing_file("dge")
    qc_path = _resolve_existing_file("qc")

    df_diff = _read_tsv(diff_path)
    df_gene = _read_tsv(gene_path)
    df_dge = _read_tsv(dge_path)
    df_qc = _read_tsv(qc_path)

    # Enrich event-level splicing table with HGNC Gene_Name from gene/DGE tables when available
    if df_diff is not None and df_diff.height > 0 and "Gene" in df_diff.columns and "Gene_Name" not in df_diff.columns:
        _name_frames = []
        for _src in (df_gene, df_dge):
            if _src is not None and "Gene" in _src.columns and "Gene_Name" in _src.columns:
                _name_frames.append(
                    _src.select(["Gene", "Gene_Name"]).filter(pl.col("Gene_Name").is_not_null())
                )
        if _name_frames:
            _gname_lut = pl.concat(_name_frames, how="vertical").unique(subset=["Gene"], keep="first")
            df_diff = df_diff.join(_gname_lut, on="Gene", how="left").with_columns(
                pl.coalesce([pl.col("Gene_Name"), pl.col("Gene")]).alias("Gene_Name")
            )
            _cols = ["Gene_Name"] + [c for c in df_diff.columns if c != "Gene_Name"]
            df_diff = df_diff.select(_cols)

    has_diff = df_diff is not None and df_diff.height > 0
    has_gene = df_gene is not None and df_gene.height > 0
    has_dge = df_dge is not None and df_dge.height > 0
    has_qc = df_qc is not None and df_qc.height > 0
    has_annot = has_diff and ("Consequence" in df_diff.columns)
    has_eb_diff = has_diff and ("Post_DeltaPsi" in df_diff.columns)
    has_eb_dge = has_dge and ("Post_Log2FC" in df_dge.columns)
    return (
        base_dir,
        df_dge,
        df_diff,
        df_gene,
        df_qc,
        dge_path,
        diff_path,
        gene_path,
        has_annot,
        has_dge,
        has_diff,
        has_eb_dge,
        has_eb_diff,
        has_gene,
        has_qc,
        manifest,
        manifest_file,
        qc_path,
    )


@app.cell
def _(df_diff, has_annot, has_diff, has_eb_dge, has_eb_diff, mo):
    fdr_slider = mo.ui.slider(
        start=0.001,
        stop=0.25,
        step=0.001,
        value=0.05,
        show_value=True,
        label="Significance (FDR / S-value)",
    )
    dpsi_slider = mo.ui.slider(
        start=0.0,
        stop=0.50,
        step=0.01,
        value=0.10,
        show_value=True,
        label="Min |DeltaPsi|",
    )
    lfc_slider = mo.ui.slider(
        start=0.0,
        stop=3.0,
        step=0.1,
        value=0.5,
        show_value=True,
        label="Min |Log2FC|",
    )
    max_bg_slider = mo.ui.slider(
        start=500,
        stop=15000,
        step=500,
        value=5000,
        show_value=True,
        label="Max background points",
    )
    use_eb_toggle = mo.ui.switch(
        value=bool(has_eb_diff or has_eb_dge),
        label="Use EB shrunken effect sizes & S-values",
    )

    _types = (
        sorted(df_diff["Type"].drop_nulls().unique().to_list())
        if has_diff and "Type" in df_diff.columns
        else []
    )
    event_type_ms = mo.ui.multiselect(
        options=_types,
        value=_types,
        label="Event Types",
    )

    _cons = (
        sorted(df_diff["Consequence"].fill_null("NA").unique().to_list())
        if has_annot
        else []
    )
    consequence_ms = mo.ui.multiselect(
        options=_cons,
        value=_cons,
        label="Consequence",
    )

    controls_panel = mo.vstack(
        [
            mo.hstack([fdr_slider, dpsi_slider, lfc_slider, max_bg_slider], justify="start", wrap=True, gap=1.25),
            mo.hstack([use_eb_toggle, event_type_ms, consequence_ms], justify="start", wrap=True, gap=1.25),
        ],
        gap=0.5,
    )
    return (
        consequence_ms,
        controls_panel,
        dpsi_slider,
        event_type_ms,
        fdr_slider,
        lfc_slider,
        max_bg_slider,
        use_eb_toggle,
    )


@app.cell
def _(
    df_dge,
    df_diff,
    df_gene,
    dpsi_slider,
    fdr_slider,
    has_annot,
    has_dge,
    has_diff,
    has_eb_dge,
    has_eb_diff,
    has_gene,
    lfc_slider,
    pl,
    use_eb_toggle,
):
    def _build_coupled_table():
        if not has_gene and not has_dge:
            return None

        if has_gene and has_dge:
            g_cols = [
                c for c in [
                    "Gene", "Gene_Name", "Num_Tested", "Num_Sig_Events",
                    "Top_Node", "Top_Coord", "Top_Strand", "Top_Type",
                    "Top_DeltaPsi", "Top_Post_DeltaPsi", "Top_FDR",
                    "Gene_Pvalue", "Gene_FDR", "Min_Svalue",
                ]
                if c in df_gene.columns
            ]
            d_cols = [
                c for c in [
                    "Gene", "Gene_Name", "BaseMean", "Log2FC", "Pvalue",
                    "FDR", "Post_Log2FC", "Svalue",
                ]
                if c in df_dge.columns
            ]
            g_sub = df_gene.select(g_cols)
            d_sub = df_dge.select(d_cols).rename(
                {
                    c: f"DGE_{c}"
                    for c in d_cols
                    if c not in ("Gene", "Gene_Name")
                }
            )
            coupled = g_sub.join(
                d_sub.rename({"Gene_Name": "DGE_Gene_Name"}) if "Gene_Name" in d_sub.columns else d_sub,
                on="Gene",
                how="full",
                coalesce=True,
            )
            if "Gene_Name" in coupled.columns and "DGE_Gene_Name" in coupled.columns:
                coupled = coupled.with_columns(
                    pl.coalesce([pl.col("Gene_Name"), pl.col("DGE_Gene_Name"), pl.col("Gene")]).alias("Gene_Name")
                ).drop("DGE_Gene_Name")
            elif "Gene_Name" not in coupled.columns:
                coupled = coupled.with_columns(pl.col("Gene").alias("Gene_Name"))
        elif has_gene:
            coupled = df_gene.clone()
            if "Gene_Name" not in coupled.columns:
                coupled = coupled.with_columns(pl.col("Gene").alias("Gene_Name"))
            coupled = coupled.with_columns(
                pl.lit(None, dtype=pl.Float64).alias("DGE_Log2FC"),
                pl.lit(None, dtype=pl.Float64).alias("DGE_FDR"),
            )
        else:
            coupled = df_dge.rename(
                {
                    c: f"DGE_{c}"
                    for c in df_dge.columns
                    if c not in ("Gene", "Gene_Name")
                }
            )
            if "Gene_Name" not in coupled.columns:
                coupled = coupled.with_columns(pl.col("Gene").alias("Gene_Name"))
            coupled = coupled.with_columns(
                pl.lit(None, dtype=pl.Float64).alias("Top_DeltaPsi"),
                pl.lit(None, dtype=pl.Float64).alias("Gene_FDR"),
            )

        if has_annot and "Top_Node" in coupled.columns and "Top_Coord" in coupled.columns:
            ann_keys = (
                df_diff.select(["Gene", "Node", "Coord", "Strand", "Type", "Consequence", "Frame_Effect", "Delta_AA"])
                .unique(subset=["Gene", "Node", "Coord", "Strand", "Type"], keep="first")
                .rename(
                    {
                        "Node": "Top_Node",
                        "Coord": "Top_Coord",
                        "Strand": "Top_Strand",
                        "Type": "Top_Type",
                    }
                )
            )
            coupled = coupled.with_columns(
                pl.col("Top_Node").cast(pl.Utf8),
            ).join(
                ann_keys.with_columns(pl.col("Top_Node").cast(pl.Utf8)),
                on=["Gene", "Top_Node", "Top_Coord", "Top_Strand", "Top_Type"],
                how="left",
            )
        else:
            coupled = coupled.with_columns(pl.lit("NA").alias("Consequence"))

        use_eb = bool(use_eb_toggle.value)
        sp_eff_col = (
            "Top_Post_DeltaPsi"
            if (use_eb and has_eb_diff and "Top_Post_DeltaPsi" in coupled.columns and coupled["Top_Post_DeltaPsi"].is_not_null().sum() > 0)
            else "Top_DeltaPsi"
        )
        sp_sig_col = (
            "Min_Svalue"
            if (use_eb and has_eb_diff and "Min_Svalue" in coupled.columns and coupled["Min_Svalue"].is_not_null().sum() > 0)
            else "Gene_FDR"
        )
        dge_eff_col = (
            "DGE_Post_Log2FC"
            if (use_eb and has_eb_dge and "DGE_Post_Log2FC" in coupled.columns and coupled["DGE_Post_Log2FC"].is_not_null().sum() > 0)
            else "DGE_Log2FC"
        )
        dge_sig_col = (
            "DGE_Svalue"
            if (use_eb and has_eb_dge and "DGE_Svalue" in coupled.columns and coupled["DGE_Svalue"].is_not_null().sum() > 0)
            else "DGE_FDR"
        )

        fdr_cut = float(fdr_slider.value)
        dpsi_cut = float(dpsi_slider.value)
        lfc_cut = float(lfc_slider.value)

        sp_has_eff = sp_eff_col in coupled.columns and coupled[sp_eff_col].is_not_null().sum() > 0
        dge_has_eff = dge_eff_col in coupled.columns and coupled[dge_eff_col].is_not_null().sum() > 0

        sig_sp = (
            (pl.col(sp_sig_col).is_not_null() & (pl.col(sp_sig_col) <= fdr_cut))
            if sp_sig_col in coupled.columns
            else pl.lit(False)
        )
        if sp_has_eff:
            sig_sp = sig_sp & pl.col(sp_eff_col).is_not_null() & (pl.col(sp_eff_col).abs() >= dpsi_cut)

        sig_dge = (
            (pl.col(dge_sig_col).is_not_null() & (pl.col(dge_sig_col) <= fdr_cut))
            if dge_sig_col in coupled.columns
            else pl.lit(False)
        )
        if dge_has_eff:
            sig_dge = sig_dge & pl.col(dge_eff_col).is_not_null() & (pl.col(dge_eff_col).abs() >= lfc_cut)

        cons = pl.col("Consequence").fill_null("NA")
        coupled = coupled.with_columns(
            (pl.col(sp_eff_col) if sp_eff_col in coupled.columns else pl.lit(None, dtype=pl.Float64)).alias("Plot_DeltaPsi"),
            (pl.col(dge_eff_col) if dge_eff_col in coupled.columns else pl.lit(None, dtype=pl.Float64)).alias("Plot_Log2FC"),
        )

        tag_expr = (
            pl.when(
                sig_sp
                & sig_dge
                & pl.col("Plot_DeltaPsi").is_not_null()
                & pl.col("Plot_Log2FC").is_not_null()
                & (
                    ((cons == "NMD_on_Inclusion") & (pl.col("Plot_DeltaPsi") > 0) & (pl.col("Plot_Log2FC") < 0))
                    | ((cons == "NMD_on_Exclusion") & (pl.col("Plot_DeltaPsi") < 0) & (pl.col("Plot_Log2FC") < 0))
                )
            )
            .then(pl.lit("Poison_Exon_NMD_Down"))
            .when(
                sig_sp
                & sig_dge
                & pl.col("Plot_DeltaPsi").is_not_null()
                & pl.col("Plot_Log2FC").is_not_null()
                & (
                    ((cons == "NMD_on_Inclusion") & (pl.col("Plot_DeltaPsi") < 0) & (pl.col("Plot_Log2FC") > 0))
                    | ((cons == "NMD_on_Exclusion") & (pl.col("Plot_DeltaPsi") > 0) & (pl.col("Plot_Log2FC") > 0))
                )
            )
            .then(pl.lit("NMD_Rescue_Up"))
            .when(sig_sp & (~sig_dge) & (cons == "In-frame_CDS"))
            .then(pl.lit("Protein_Isoform_Switch"))
            .when(sig_sp & sig_dge)
            .then(pl.lit("Complex_Coupled"))
            .when(sig_sp)
            .then(pl.lit("Splicing_Only"))
            .when(sig_dge)
            .then(pl.lit("DGE_Only"))
            .otherwise(pl.lit("Background"))
            .alias("Mechanism_Tag")
        )
        return coupled.with_columns(tag_expr)

    df_coupled = _build_coupled_table()
    return (df_coupled,)


@app.cell
def _(df_dge, df_diff, df_gene, get_coup_gene, has_dge, has_diff, has_gene, mo, pl):
    # Build inspector dropdown directly from base tables so dragging sliders never resets selection
    _choices = {}
    if has_gene:
        _ranked = df_gene.sort(
            by=[c for c in ["Gene_FDR", "Gene"] if c in df_gene.columns],
            nulls_last=True,
        ).head(2000)
        _has_gn = "Gene_Name" in _ranked.columns
        for _row in _ranked.select(["Gene", "Gene_Name"] if _has_gn else ["Gene"]).iter_rows():
            _gid = str(_row[0])
            _gname = str(_row[1]) if _has_gn and _row[1] is not None else _gid
            _label = f"{_gname} ({_gid})" if _gname and _gname != _gid else _gid
            _choices[_label] = _gid
    if has_dge and len(_choices) < 2000:
        _seen_gids = set(_choices.values())
        _ranked_d = df_dge.sort(
            by=[c for c in ["FDR", "Gene"] if c in df_dge.columns],
            nulls_last=True,
        ).head(2000)
        _has_gn = "Gene_Name" in _ranked_d.columns
        for _row in _ranked_d.select(["Gene", "Gene_Name"] if _has_gn else ["Gene"]).iter_rows():
            _gid = str(_row[0])
            if _gid in _seen_gids:
                continue
            _seen_gids.add(_gid)
            _gname = str(_row[1]) if _has_gn and _row[1] is not None else _gid
            _label = f"{_gname} ({_gid})" if _gname and _gname != _gid else _gid
            _choices[_label] = _gid
            if len(_choices) >= 2000:
                break
    if not _choices and has_diff:
        _ranked = df_diff.sort(by=["FDR", "Gene"], nulls_last=True).select("Gene").unique(maintain_order=True).head(2000)
        for (_gid,) in _ranked.iter_rows():
            _choices[str(_gid)] = str(_gid)

    _default_key = next(iter(_choices.keys()), None)
    _, _clicked_gid = get_coup_gene()
    if _clicked_gid:
        _clicked_gid = str(_clicked_gid)
        _matched_lbl = next((lbl for lbl, gid in _choices.items() if gid == _clicked_gid), None)
        if _matched_lbl is None:
            _gname_hit = None
            for _src in (df_gene, df_dge):
                if _src is not None and "Gene" in _src.columns and "Gene_Name" in _src.columns:
                    _sub = _src.filter(pl.col("Gene") == _clicked_gid)
                    if _sub.height > 0 and _sub["Gene_Name"][0] is not None:
                        _gname_hit = str(_sub["Gene_Name"][0])
                        break
            _matched_lbl = f"{_gname_hit} ({_clicked_gid})" if (_gname_hit and _gname_hit != _clicked_gid) else _clicked_gid
            _choices = {_matched_lbl: _clicked_gid, **_choices}
        _default_key = _matched_lbl

    gene_inspector_ui = mo.ui.dropdown(
        options=_choices,
        value=_default_key,
        label="Inspect Gene (top 2,000)",
        searchable=True,
    )
    return (gene_inspector_ui,)


@app.cell
def _(build_fmt_map, df_diff, fmt_num, fmt_sig, gene_inspector_ui, has_diff, mo, pl, select_display_df):
    # Separate cell for event picker + selectable events table so clicking a row updates the Mini-Sashimi cleanly
    _evt_choices = {}
    _sel_gid = gene_inspector_ui.value
    gene_events_df = None
    gene_events_table_ui = None
    if has_diff and _sel_gid:
        _sort_cols = [c for c in ["Svalue", "FDR", "Pvalue"] if c in df_diff.columns]
        _g_evts = df_diff.filter(pl.col("Gene") == _sel_gid)
        if _sort_cols:
            _g_evts = _g_evts.sort(_sort_cols[0], nulls_last=True)
        gene_events_df = _g_evts
        for _i, _r in enumerate(_g_evts.iter_rows(named=True)):
            _etype = _r.get("Type") or "?"
            _coord = _r.get("Coord") or ""
            _dpsi = _r.get("DeltaPsi")
            _dpsi_s = f"ΔΨ {fmt_num(_dpsi, 3)}" if _dpsi is not None else ""
            _fdr_s = f"FDR {fmt_sig(_r.get('FDR'))}" if _r.get("FDR") is not None else ""
            _cons = _r.get("Consequence") or ""
            _parts = [p for p in [f"#{_i + 1} {_etype}", _coord, _dpsi_s, _fdr_s, _cons] if p and p != "NA"]
            _evt_choices[" | ".join(_parts)] = _i
        _ev_priority = [
            "Node", "Type", "Coord", "Strand", "Post_DeltaPsi", "DeltaPsi",
            "Svalue", "FDR", "Psi_A", "Psi_B", "MeanReads_A", "MeanReads_B",
            "Consequence", "Frame_Effect", "Delta_AA", "Event_Len_bp", "Pvalue",
        ]
        _ev_disp = select_display_df(_g_evts, _ev_priority, drop_cols=["Gene", "Gene_Name"])
        gene_events_table_ui = mo.ui.table(
            _ev_disp,
            selection="single",
            freeze_columns_left=[c for c in ["Node", "Type"] if c in _ev_disp.columns] or None,
            format_mapping=build_fmt_map(_ev_disp.columns),
        )
    _def_evt = next(iter(_evt_choices.keys()), None)
    event_inspector_ui = (
        mo.ui.dropdown(
            options=_evt_choices,
            value=_def_evt,
            label="Sashimi Event",
            searchable=True,
        )
        if _evt_choices
        else None
    )
    return event_inspector_ui, gene_events_df, gene_events_table_ui


@app.cell
def _(build_fmt_map, df_qc, has_qc, manifest, mo, pl):
    # Prepare Cohort QC table + selectable widget in its own cell so selecting samples highlights plots cleanly
    df_qc_flagged = None
    qc_table_ui = None
    if has_qc:
        _samples_meta = manifest.get("design", {}).get("samples", [])
        _flag_parts = []
        if "Decay_3p_5p" in df_qc.columns:
            _flag_parts.append(
                pl.when(pl.col("Decay_3p_5p") > 2.0).then(pl.lit("3p_decay")).otherwise(pl.lit(""))
            )
        if "Median_RI_Psi" in df_qc.columns:
            _ri_vals = df_qc["Median_RI_Psi"].drop_nulls()
            _ri_med = float(_ri_vals.median()) if _ri_vals.len() > 0 else 0.0
            _flag_parts.append(
                pl.when((pl.col("Median_RI_Psi") > (_ri_med + 0.15)) | (pl.col("Median_RI_Psi") > 0.60))
                .then(pl.lit("high_RI"))
                .otherwise(pl.lit(""))
            )
        if "Mapped_Pct" in df_qc.columns:
            _flag_parts.append(
                pl.when(pl.col("Mapped_Pct") < 50.0).then(pl.lit("low_map")).otherwise(pl.lit(""))
            )
        if _flag_parts:
            df_qc_flagged = df_qc.with_columns(
                pl.concat_str(_flag_parts, separator=";")
                .str.replace_all(r";+", ";")
                .str.strip_chars(";")
                .alias("QC_Flags")
            )
        else:
            df_qc_flagged = df_qc.with_columns(pl.lit("").alias("QC_Flags"))

        if "Sample" in df_qc_flagged.columns and "Group" not in df_qc_flagged.columns and _samples_meta:
            _grp_df = pl.DataFrame(
                {
                    "Sample": [str(s.get("sample", "")) for s in _samples_meta],
                    "Group": [str(s.get("group", "")) for s in _samples_meta],
                }
            ).unique(subset=["Sample"], keep="first")
            df_qc_flagged = df_qc_flagged.join(_grp_df, on="Sample", how="left")

        qc_table_ui = mo.ui.table(
            df_qc_flagged,
            selection="multi",
            freeze_columns_left=[c for c in ["Sample"] if c in df_qc_flagged.columns] or None,
            format_mapping=build_fmt_map(df_qc_flagged.columns),
        )
    return df_qc_flagged, qc_table_ui


@app.cell
def _(alt, df_qc_flagged, has_qc, inward_label_layers, manifest, mo, padded_domain, pl, qc_table_ui):
    design_info = manifest.get("design", {})
    summary_info = manifest.get("summary", {})
    mods_info = manifest.get("modalities", {})

    _nmd_val = (
        f"{summary_info.get('events_nmd_inc', 0):,} / {summary_info.get('events_nmd_exc', 0):,}"
        if mods_info.get("annotated")
        else "N/A"
    )
    kpi_row = mo.hstack(
        [
            mo.stat(label="Samples", value=f"{design_info.get('n_samples', 0):,}"),
            mo.stat(label="Events Tested", value=f"{summary_info.get('events_tested', 0):,}"),
            mo.stat(label="Events FDR <= 0.05", value=f"{summary_info.get('events_fdr_05', 0):,}"),
            mo.stat(label="DGE FDR <= 0.05", value=f"{summary_info.get('genes_dge_fdr_05', 0):,}"),
            mo.stat(label="Annotated NMD (Inc / Exc)", value=_nmd_val),
        ],
        widths="equal",
        wrap=True,
        gap=0.75,
    )

    _samples_meta = design_info.get("samples", [])
    _group_counts = {}
    for _s in _samples_meta:
        _g = str(_s.get("group") or "unassigned")
        _group_counts[_g] = _group_counts.get(_g, 0) + 1
    _groups_str = ", ".join(f"{k} (n={v})" for k, v in _group_counts.items()) if _group_counts else "N/A"
    _enabled_mods = ", ".join(f"`{k}`" for k, v in mods_info.items() if v)

    meta_md = mo.md(
        f"**Langur** `v{manifest.get('langur_version', '?')}` &nbsp;|&nbsp; "
        f"**Mode:** `{design_info.get('mode', '?')}` &nbsp;|&nbsp; "
        f"**Test:** `{design_info.get('test_label', '?')}` &nbsp;|&nbsp; "
        f"**Formula:** `{design_info.get('formula') or '2-group'}` &nbsp;|&nbsp; "
        f"**Groups:** {_groups_str} &nbsp;|&nbsp; "
        f"**Modalities:** {_enabled_mods}"
    )

    if has_qc and df_qc_flagged is not None:
        # Extract selected Sample names from qc_table_ui
        _sel_samples = set()
        if qc_table_ui is not None and qc_table_ui.value is not None:
            _qv = qc_table_ui.value
            if isinstance(_qv, pl.DataFrame) and _qv.height > 0 and "Sample" in _qv.columns:
                _sel_samples = set(str(x) for x in _qv["Sample"].drop_nulls().to_list())
            elif isinstance(_qv, list) and len(_qv) > 0:
                _sel_samples = {str(r["Sample"]) for r in _qv if isinstance(r, dict) and "Sample" in r}
        _has_sel_qc = len(_sel_samples) > 0
        _qc_plot_df = df_qc_flagged.with_columns(
            pl.col("Sample").cast(pl.Utf8).is_in(list(_sel_samples)).alias("_is_sel")
            if ("Sample" in df_qc_flagged.columns and _has_sel_qc)
            else pl.lit(False).alias("_is_sel")
        )
        _qc_sel_df = _qc_plot_df.filter(pl.col("_is_sel")) if _has_sel_qc else None

        _color_col = None
        for _cand in ("Group", "condition", "Condition", "Inferred_Sex"):
            if _cand in _qc_plot_df.columns and _qc_plot_df[_cand].drop_nulls().n_unique() > 1:
                _color_col = _cand
                break
        if _color_col is None and "Group" in _qc_plot_df.columns and _qc_plot_df["Group"].is_not_null().any():
            _color_col = "Group"

        qc_charts = []
        if "Decay_3p_5p" in _qc_plot_df.columns and "Median_RI_Psi" in _qc_plot_df.columns:
            _qc_x_dom = padded_domain(_qc_plot_df["Decay_3p_5p"], pad_low=0.22, pad_high=0.22, min_span=0.1)
            _qc_y_dom = padded_domain(_qc_plot_df["Median_RI_Psi"], pad_low=0.22, pad_high=0.22, min_span=0.05, floor_val=0.0)
            _qc_mid_x = 0.5 * (_qc_x_dom[0] + _qc_x_dom[1]) if _qc_x_dom else 1.0
            _pts = (
                alt.Chart(_qc_plot_df)
                .mark_circle(size=110)
                .encode(
                    x=alt.X("Decay_3p_5p:Q", title="3'/5' Coverage Decay Ratio", scale=alt.Scale(domain=_qc_x_dom, zero=False) if _qc_x_dom else alt.Scale(zero=False)),
                    y=alt.Y("Median_RI_Psi:Q", title="Median RI PSI", scale=alt.Scale(domain=_qc_y_dom, zero=False) if _qc_y_dom else alt.Scale(zero=False)),
                    color=alt.Color(f"{_color_col}:N") if _color_col else alt.value("#2563eb"),
                    opacity=(
                        alt.condition(alt.datum._is_sel, alt.value(1.0), alt.value(0.32))
                        if _has_sel_qc
                        else alt.value(0.9)
                    ),
                    tooltip=[c for c in ["Sample", "Group", "Mapped_Pct", "Decay_3p_5p", "Median_RI_Psi", "Inferred_Sex", "QC_Flags"] if c in _qc_plot_df.columns],
                )
            )
            _c1_layers = []
            if _qc_x_dom is not None and _qc_x_dom[0] <= 1.0 <= _qc_x_dom[1]:
                _c1_layers.append(
                    alt.Chart(pl.DataFrame({"x": [1.0]}))
                    .mark_rule(strokeDash=[4, 4], color="#94a3b8", opacity=0.75)
                    .encode(x="x:Q")
                )
            _decay_vals = _qc_plot_df["Decay_3p_5p"].drop_nulls()
            if _decay_vals.len() > 0 and float(_decay_vals.max()) > 1.6:
                _c1_layers.append(
                    alt.Chart(pl.DataFrame({"x": [2.0]}))
                    .mark_rule(strokeDash=[4, 4], color="#f59e0b", opacity=0.75)
                    .encode(x="x:Q")
                )
            _c1_layers.append(_pts)
            if "Sample" in _qc_plot_df.columns and _qc_plot_df.height <= 30:
                _unsel_df = _qc_plot_df.filter(~pl.col("_is_sel")) if _has_sel_qc else _qc_plot_df
                _c1_layers.extend(
                    inward_label_layers(
                        _unsel_df,
                        "Decay_3p_5p",
                        "Median_RI_Psi",
                        "Sample",
                        mid_x=_qc_mid_x,
                        dx=8,
                        dy=-6,
                        font_size=11,
                        font_weight="normal",
                        color="#64748b" if _has_sel_qc else "#334155",
                    )
                )
            if _qc_sel_df is not None and _qc_sel_df.height > 0:
                _c1_layers.append(
                    alt.Chart(_qc_sel_df)
                    .mark_point(size=240, filled=False, stroke="#0f172a", strokeWidth=2.8)
                    .encode(x=alt.X("Decay_3p_5p:Q"), y=alt.Y("Median_RI_Psi:Q"))
                )
                if "Sample" in _qc_sel_df.columns:
                    _c1_layers.extend(
                        inward_label_layers(
                            _qc_sel_df,
                            "Decay_3p_5p",
                            "Median_RI_Psi",
                            "Sample",
                            mid_x=_qc_mid_x,
                            dx=10,
                            dy=-7,
                            font_size=12,
                            font_weight="bold",
                            color="#b91c1c",
                        )
                    )
            _c1 = alt.layer(*_c1_layers).properties(title="RNA Integrity (3'/5' Decay vs. Intron Retention)", width=430, height=270).interactive()
            qc_charts.append(mo.ui.altair_chart(_c1, chart_selection=None, legend_selection=False))

        if "Mapped_Pct" in _qc_plot_df.columns:
            _c2_bars = (
                alt.Chart(_qc_plot_df)
                .mark_bar()
                .encode(
                    x=alt.X("Sample:N", sort=None, axis=alt.Axis(labelAngle=-25)),
                    y=alt.Y("Mapped_Pct:Q", title="Mapped Reads (%)", scale=alt.Scale(domain=[0, 108])),
                    color=alt.Color(f"{_color_col}:N") if _color_col else alt.value("#2563eb"),
                    opacity=(
                        alt.condition(alt.datum._is_sel, alt.value(1.0), alt.value(0.32))
                        if _has_sel_qc
                        else alt.value(0.92)
                    ),
                    stroke=(
                        alt.condition(alt.datum._is_sel, alt.value("#0f172a"), alt.value(None))
                        if _has_sel_qc
                        else alt.value(None)
                    ),
                    strokeWidth=(
                        alt.condition(alt.datum._is_sel, alt.value(2.5), alt.value(0))
                        if _has_sel_qc
                        else alt.value(0)
                    ),
                    tooltip=[c for c in ["Sample", "Group", "Total_Reads", "Mapped_Pct", "Decoy_Filtered_Pct", "Resolved_Strand", "Inferred_Sex"] if c in _qc_plot_df.columns],
                )
            )
            _c2_layers = [
                _c2_bars,
                alt.Chart(pl.DataFrame({"y": [50.0]}))
                .mark_rule(strokeDash=[4, 4], color="#ef4444", opacity=0.55)
                .encode(y="y:Q"),
            ]
            if _qc_plot_df.height <= 20:
                _unsel_b = _qc_plot_df.filter(~pl.col("_is_sel")) if _has_sel_qc else _qc_plot_df
                if _unsel_b.height > 0:
                    _c2_layers.append(
                        alt.Chart(_unsel_b)
                        .mark_text(dy=-6, fontSize=11, color="#64748b" if _has_sel_qc else "#334155")
                        .encode(
                            x=alt.X("Sample:N", sort=None),
                            y=alt.Y("Mapped_Pct:Q"),
                            text=alt.Text("Mapped_Pct:Q", format=".1f"),
                        )
                    )
                if _qc_sel_df is not None and _qc_sel_df.height > 0:
                    _c2_layers.append(
                        alt.Chart(_qc_sel_df)
                        .mark_text(dy=-8, fontSize=12, fontWeight="bold", color="#b91c1c")
                        .encode(
                            x=alt.X("Sample:N", sort=None),
                            y=alt.Y("Mapped_Pct:Q"),
                            text=alt.Text("Mapped_Pct:Q", format=".1f"),
                        )
                    )
            _c2 = alt.layer(*_c2_layers).properties(title="Per-Sample Alignment Rate", width=430, height=270)
            qc_charts.append(mo.ui.altair_chart(_c2, chart_selection=None, legend_selection=False))

        qc_section = mo.vstack(
            [
                mo.md("### Cohort Library QC"),
                mo.hstack(qc_charts, justify="start", align="start", wrap=True, gap=1.0) if qc_charts else mo.md(""),
                mo.md("*Check sample(s) in the table below to highlight them on the QC charts.*"),
                qc_table_ui,
            ]
        )
    else:
        qc_section = mo.callout(
            mo.md(
                "No `cohort_qc.tsv` linked in this manifest. Pass `--qc cohort_qc.tsv` to `langur delta` "
                "(or use `cohort_qc.tsv` from `langur quant --batch` as `--design`) to enable Cohort QC charts."
            ),
            kind="info",
        )

    tab_overview = mo.vstack([meta_md, kpi_row, qc_section], gap=0.75)
    return (tab_overview,)


@app.cell
def _(mo):
    # Track chart-clicked points across Discovery volcanoes and Coupling scatter
    get_sp_pick, set_sp_pick = mo.state((0, []))
    get_dge_pick, set_dge_pick = mo.state((0, []))
    get_coup_gene, set_coup_gene = mo.state((0, None))
    return get_coup_gene, get_dge_pick, get_sp_pick, set_coup_gene, set_dge_pick, set_sp_pick


@app.cell
def _(
    build_fmt_map,
    consequence_ms,
    df_dge,
    df_diff,
    dpsi_slider,
    event_type_ms,
    fdr_slider,
    get_dge_pick,
    get_sp_pick,
    has_annot,
    has_dge,
    has_diff,
    has_eb_dge,
    has_eb_diff,
    lfc_slider,
    math,
    max_bg_slider,
    mo,
    pl,
    select_display_df,
    use_eb_toggle,
):
    def _cap_points(df, sig_col, max_bg):
        sig_df = df.filter(pl.col(sig_col))
        bg_df = df.filter(~pl.col(sig_col))
        if bg_df.height > max_bg:
            bg_df = bg_df.sample(n=max_bg, seed=42)
        return pl.concat([sig_df, bg_df], how="vertical")

    fdr_cut = float(fdr_slider.value)
    dpsi_cut = float(dpsi_slider.value)
    lfc_cut = float(lfc_slider.value)
    max_bg = int(max_bg_slider.value)
    use_eb = bool(use_eb_toggle.value)
    y_cap = 30.0
    sig_line_y = -math.log10(max(fdr_cut, 1e-300))

    filtered_diff = None
    filtered_dge = None
    sp_ctx = None
    dge_ctx = None
    sp_table_ui = None
    dge_table_ui = None

    if has_diff:
        d_eff_col = "Post_DeltaPsi" if (use_eb and has_eb_diff) else "DeltaPsi"
        d_sig_col = "Svalue" if (use_eb and has_eb_diff and "Svalue" in df_diff.columns) else "FDR"
        sub = df_diff
        if event_type_ms.value and "Type" in sub.columns:
            sub = sub.filter(pl.col("Type").is_in(list(event_type_ms.value)))
        if has_annot and consequence_ms.value:
            sub = sub.filter(pl.col("Consequence").fill_null("NA").is_in(list(consequence_ms.value)))

        if d_eff_col == "Post_DeltaPsi" and (d_eff_col not in sub.columns or sub[d_eff_col].is_not_null().sum() == 0):
            d_eff_col = "DeltaPsi"
        if d_sig_col == "Svalue" and (d_sig_col not in sub.columns or sub[d_sig_col].is_not_null().sum() == 0):
            d_sig_col = "FDR"
        d_eff_ok = d_eff_col in sub.columns and sub[d_eff_col].is_not_null().sum() > 0
        d_sig_ok = d_sig_col in sub.columns and sub[d_sig_col].is_not_null().sum() > 0

        _sp_priority = [
            "Gene_Name", "Type", "Coord", "Strand", d_eff_col, "DeltaPsi",
            d_sig_col, "FDR", "Consequence", "Frame_Effect", "Delta_AA",
            "Psi_A", "Psi_B", "MeanReads_A", "MeanReads_B", "Event_Len_bp", "Node", "Gene",
        ]

        if d_eff_ok and d_sig_ok:
            _label_expr = (
                (pl.col("Gene_Name").fill_null(pl.col("Gene")) + pl.lit(" (") + pl.col("Type").fill_null("?") + pl.lit(")"))
                if ("Gene_Name" in sub.columns and "Type" in sub.columns)
                else pl.col("Gene")
            )
            _sp_key_cols = [c for c in ["Gene", "Node", "Coord", "Type"] if c in sub.columns]
            _sp_key_expr = (
                pl.concat_str([pl.col(c).cast(pl.Utf8).fill_null("") for c in _sp_key_cols], separator="|")
                if _sp_key_cols
                else pl.col("Gene").cast(pl.Utf8).fill_null("")
            )
            sub_plot = sub.filter(pl.col(d_eff_col).is_not_null() & pl.col(d_sig_col).is_not_null()).with_columns(
                (-pl.col(d_sig_col).clip(lower_bound=1e-300).log10()).alias("neg_log10_sig"),
                ((pl.col(d_sig_col) <= fdr_cut) & (pl.col(d_eff_col).abs() >= dpsi_cut)).alias("is_sig"),
                _label_expr.alias("Point_Label"),
                _sp_key_expr.alias("_row_key"),
            )
            _max_y = float(sub_plot["neg_log10_sig"].max()) if sub_plot.height > 0 else 0.0
            _is_capped = _max_y > y_cap
            sub_plot = sub_plot.with_columns(
                pl.col("neg_log10_sig").clip(upper_bound=y_cap).alias("neg_log10_plot"),
            )

            _helper_cols = ["neg_log10_sig", "neg_log10_plot", "is_sig", "Point_Label", "_row_key"]
            filtered_diff = select_display_df(
                sub_plot.filter(pl.col("is_sig")).sort(d_sig_col),
                _sp_priority,
                drop_cols=_helper_cols,
            )
            capped = _cap_points(sub_plot, "is_sig", max_bg)
            # Balanced top-5 up + top-5 down auto-labels by combined volcano score |effect| * -log10(sig)
            _scored_sp = (
                sub_plot.filter(pl.col("is_sig"))
                .with_columns((pl.col(d_eff_col).abs() * pl.col("neg_log10_plot")).alias("_vscore"))
                .sort("_vscore", descending=True)
                .unique(subset=["Gene"], keep="first", maintain_order=True)
            )
            _auto_sp_lbls = pl.concat(
                [
                    _scored_sp.filter(pl.col(d_eff_col) > 0).head(5),
                    _scored_sp.filter(pl.col(d_eff_col) < 0).head(5),
                ],
                how="vertical",
            )
            _sp_base = sub_plot.filter(pl.col("is_sig")).sort(d_sig_col).head(2000)
            _, _sp_pick_keys = get_sp_pick()
            _sp_init_sel = None
            if _sp_pick_keys:
                _pinned_sp = sub_plot.filter(pl.col("_row_key").is_in(_sp_pick_keys))
                if _pinned_sp.height > 0:
                    _rest_sp = _sp_base.filter(~pl.col("_row_key").is_in(_sp_pick_keys))
                    _sp_base = pl.concat([_pinned_sp, _rest_sp], how="vertical")
                    _sp_init_sel = list(range(_pinned_sp.height))
            _sp_disp = select_display_df(_sp_base, _sp_priority, drop_cols=_helper_cols)
            _sp_freeze = [c for c in ["Gene_Name", "Type"] if c in _sp_disp.columns]
            if "Gene_Name" not in _sp_freeze and "Gene" in _sp_disp.columns:
                _sp_freeze = ["Gene"] + _sp_freeze
            sp_table_ui = mo.ui.table(
                _sp_disp,
                selection="multi",
                initial_selection=_sp_init_sel,
                freeze_columns_left=_sp_freeze or None,
                format_mapping=build_fmt_map(_sp_disp.columns),
            )
            sp_ctx = {
                "mode": "volcano",
                "sub_plot": sub_plot,
                "capped": capped,
                "auto_lbls": _auto_sp_lbls,
                "eff_col": d_eff_col,
                "sig_col": d_sig_col,
                "eff_cut": dpsi_cut,
                "sig_line_y": sig_line_y,
                "y_cap": y_cap,
                "is_capped": _is_capped,
                "n_sig": filtered_diff.height,
                "n_tested": sub_plot.height,
            }
        else:
            filtered_diff = select_display_df(
                sub.filter(pl.col("FDR").is_not_null() & (pl.col("FDR") <= fdr_cut)).sort("FDR", nulls_last=True)
                if "FDR" in sub.columns
                else sub,
                _sp_priority,
            )
            _sp_disp = select_display_df(
                sub.sort("FDR", nulls_last=True).head(2000) if "FDR" in sub.columns else sub.head(2000),
                _sp_priority,
            )
            _sp_freeze = [c for c in ["Gene_Name", "Type"] if c in _sp_disp.columns]
            if "Gene_Name" not in _sp_freeze and "Gene" in _sp_disp.columns:
                _sp_freeze = ["Gene"] + _sp_freeze
            sp_table_ui = mo.ui.table(
                _sp_disp,
                selection=None,
                freeze_columns_left=_sp_freeze or None,
                format_mapping=build_fmt_map(_sp_disp.columns),
            )
            sp_ctx = {
                "mode": "omnibus",
                "n_sig": filtered_diff.height,
                "fdr_cut": fdr_cut,
            }

    if has_dge:
        g_eff_col = "Post_Log2FC" if (use_eb and has_eb_dge) else "Log2FC"
        g_sig_col = "Svalue" if (use_eb and has_eb_dge and "Svalue" in df_dge.columns) else "FDR"
        if g_eff_col == "Post_Log2FC" and (g_eff_col not in df_dge.columns or df_dge[g_eff_col].is_not_null().sum() == 0):
            g_eff_col = "Log2FC"
        if g_sig_col == "Svalue" and (g_sig_col not in df_dge.columns or df_dge[g_sig_col].is_not_null().sum() == 0):
            g_sig_col = "FDR"
        g_eff_ok = g_eff_col in df_dge.columns and df_dge[g_eff_col].is_not_null().sum() > 0
        g_sig_ok = g_sig_col in df_dge.columns and df_dge[g_sig_col].is_not_null().sum() > 0

        _dge_priority = ["Gene_Name", g_eff_col, "Log2FC", g_sig_col, "FDR", "BaseMean", "Pvalue", "Gene"]

        if g_eff_ok and g_sig_ok:
            _dge_lbl_expr = (
                pl.col("Gene_Name").fill_null(pl.col("Gene"))
                if "Gene_Name" in df_dge.columns
                else pl.col("Gene")
            )
            dge_plot = df_dge.filter(pl.col(g_eff_col).is_not_null() & pl.col(g_sig_col).is_not_null()).with_columns(
                (-pl.col(g_sig_col).clip(lower_bound=1e-300).log10()).alias("neg_log10_sig"),
                ((pl.col(g_sig_col) <= fdr_cut) & (pl.col(g_eff_col).abs() >= lfc_cut)).alias("is_sig"),
                _dge_lbl_expr.alias("Point_Label"),
                pl.col("Gene").cast(pl.Utf8).fill_null("").alias("_row_key"),
            )
            _dge_max_y = float(dge_plot["neg_log10_sig"].max()) if dge_plot.height > 0 else 0.0
            _dge_capped = _dge_max_y > y_cap
            dge_plot = dge_plot.with_columns(
                pl.col("neg_log10_sig").clip(upper_bound=y_cap).alias("neg_log10_plot"),
            )

            _dge_helpers = ["neg_log10_sig", "neg_log10_plot", "is_sig", "Point_Label", "_row_key"]
            filtered_dge = select_display_df(
                dge_plot.filter(pl.col("is_sig")).sort(g_sig_col),
                _dge_priority,
                drop_cols=_dge_helpers,
            )
            capped_dge = _cap_points(dge_plot, "is_sig", max_bg)
            # Balanced top-5 up + top-5 down auto-labels by combined volcano score |Log2FC| * -log10(sig)
            _scored_dge = (
                dge_plot.filter(pl.col("is_sig"))
                .with_columns((pl.col(g_eff_col).abs() * pl.col("neg_log10_plot")).alias("_vscore"))
                .sort("_vscore", descending=True)
            )
            _auto_dge_lbls = pl.concat(
                [
                    _scored_dge.filter(pl.col(g_eff_col) > 0).head(5),
                    _scored_dge.filter(pl.col(g_eff_col) < 0).head(5),
                ],
                how="vertical",
            )
            _dge_base = dge_plot.filter(pl.col("is_sig")).sort(g_sig_col).head(2000)
            _, _dge_pick_keys = get_dge_pick()
            _dge_init_sel = None
            if _dge_pick_keys:
                _pinned_dge = dge_plot.filter(pl.col("_row_key").is_in(_dge_pick_keys))
                if _pinned_dge.height > 0:
                    _rest_dge = _dge_base.filter(~pl.col("_row_key").is_in(_dge_pick_keys))
                    _dge_base = pl.concat([_pinned_dge, _rest_dge], how="vertical")
                    _dge_init_sel = list(range(_pinned_dge.height))
            _dge_disp = select_display_df(_dge_base, _dge_priority, drop_cols=_dge_helpers)
            _dge_freeze = ["Gene_Name"] if "Gene_Name" in _dge_disp.columns else (["Gene"] if "Gene" in _dge_disp.columns else None)
            dge_table_ui = mo.ui.table(
                _dge_disp,
                selection="multi",
                initial_selection=_dge_init_sel,
                freeze_columns_left=_dge_freeze,
                format_mapping=build_fmt_map(_dge_disp.columns),
            )
            dge_ctx = {
                "mode": "volcano",
                "sub_plot": dge_plot,
                "capped": capped_dge,
                "auto_lbls": _auto_dge_lbls,
                "eff_col": g_eff_col,
                "sig_col": g_sig_col,
                "eff_cut": lfc_cut,
                "sig_line_y": sig_line_y,
                "y_cap": y_cap,
                "is_capped": _dge_capped,
                "n_sig": filtered_dge.height,
                "n_tested": dge_plot.height,
            }
        else:
            filtered_dge = select_display_df(
                df_dge.filter(pl.col("FDR").is_not_null() & (pl.col("FDR") <= fdr_cut)).sort("FDR", nulls_last=True)
                if "FDR" in df_dge.columns
                else df_dge,
                _dge_priority,
            )
            _dge_disp = select_display_df(
                df_dge.sort("FDR", nulls_last=True).head(2000) if "FDR" in df_dge.columns else df_dge.head(2000),
                _dge_priority,
            )
            _dge_freeze = ["Gene_Name"] if "Gene_Name" in _dge_disp.columns else (["Gene"] if "Gene" in _dge_disp.columns else None)
            dge_table_ui = mo.ui.table(
                _dge_disp,
                selection=None,
                freeze_columns_left=_dge_freeze,
                format_mapping=build_fmt_map(_dge_disp.columns),
            )
            dge_ctx = {
                "mode": "omnibus",
                "n_sig": filtered_dge.height,
                "fdr_cut": fdr_cut,
            }

    return dge_ctx, dge_table_ui, filtered_dge, filtered_diff, sp_ctx, sp_table_ui


@app.cell
def _(
    alt,
    controls_panel,
    dge_ctx,
    dge_table_ui,
    extract_pick_keys,
    has_annot,
    inward_label_layers,
    manifest,
    mo,
    padded_domain,
    pl,
    render_mini_sashimi_svg,
    set_dge_pick,
    set_sp_pick,
    sp_ctx,
    sp_table_ui,
):
    def _selected_rows(tbl_ui):
        if tbl_ui is None:
            return None
        val = tbl_ui.value
        if val is None:
            return None
        if isinstance(val, pl.DataFrame):
            return val if val.height > 0 else None
        if isinstance(val, list) and len(val) > 0:
            return pl.DataFrame(val)
        return None

    def _semi_and_anti(sub_plot, auto_lbls, sel_df, key_candidates):
        if sel_df is None or sel_df.height == 0:
            return None, auto_lbls
        keys = [c for c in key_candidates if c in sel_df.columns and c in sub_plot.columns]
        if not keys:
            return None, auto_lbls
        sel_keys = sel_df.select([pl.col(c).cast(pl.Utf8) for c in keys]).unique()
        sp_cast = sub_plot.with_columns([pl.col(c).cast(pl.Utf8).alias(f"__k_{c}") for c in keys])
        rk_map = {c: f"__k_{c}" for c in keys}
        sel_keys_r = sel_keys.rename(rk_map)
        join_cols = list(rk_map.values())
        sel_pts = sp_cast.join(sel_keys_r, on=join_cols, how="semi").drop(join_cols)
        if auto_lbls is not None and auto_lbls.height > 0:
            al_cast = auto_lbls.with_columns([pl.col(c).cast(pl.Utf8).alias(f"__k_{c}") for c in keys])
            dedup_auto = al_cast.join(sel_keys_r, on=join_cols, how="anti").drop(join_cols)
        else:
            dedup_auto = auto_lbls
        return (sel_pts if sel_pts.height > 0 else None), dedup_auto

    _discovery_blocks = [controls_panel]

    if sp_ctx is not None:
        if sp_ctx["mode"] == "volcano":
            _d_eff_col = sp_ctx["eff_col"]
            _d_sig_col = sp_ctx["sig_col"]
            _capped = sp_ctx["capped"]
            _sub_plot = sp_ctx["sub_plot"]
            _sel_sp_pts, _auto_sp_lbls = _semi_and_anti(
                _sub_plot,
                sp_ctx["auto_lbls"],
                _selected_rows(sp_table_ui),
                ["Gene", "Node", "Coord", "Type"],
            )
            _color_enc = (
                alt.Color("Consequence:N", legend=alt.Legend(orient="bottom", columns=4, title=None))
                if has_annot
                else alt.Color(
                    "is_sig:N",
                    scale=alt.Scale(domain=[False, True], range=["#94a3b8", "#dc2626"]),
                    legend=alt.Legend(orient="bottom", title="Significant"),
                )
            )
            _tip_cols = [c for c in ["Gene_Name", "Gene", "Node", "Coord", "Type", _d_eff_col, _d_sig_col, "Consequence", "Delta_AA"] if c in _capped.columns]
            _y_title = f"-log10({_d_sig_col})" + (" [capped at 30]" if sp_ctx["is_capped"] else "")

            _sp_x_dom = padded_domain(_capped[_d_eff_col], pad_low=0.16, pad_high=0.16, min_span=0.2)
            _sp_y_dom = padded_domain(_capped["neg_log10_plot"], pad_low=0.04, pad_high=0.15, min_span=1.0)
            _sp_pick = alt.selection_point(name="pick", on="click", fields=["_row_key"], empty=False)
            _sp_layers = [
                alt.Chart(_capped)
                .mark_circle(size=55, opacity=0.78)
                .encode(
                    x=alt.X(f"{_d_eff_col}:Q", title=_d_eff_col, scale=alt.Scale(domain=_sp_x_dom) if _sp_x_dom else alt.Undefined),
                    y=alt.Y("neg_log10_plot:Q", title=_y_title, scale=alt.Scale(domain=_sp_y_dom) if _sp_y_dom else alt.Undefined),
                    color=_color_enc,
                    tooltip=_tip_cols,
                )
                .add_params(_sp_pick)
            ]
            if sp_ctx["eff_cut"] > 0:
                _sp_layers.append(
                    alt.Chart(pl.DataFrame({"x": [-sp_ctx["eff_cut"], sp_ctx["eff_cut"]]}))
                    .mark_rule(strokeDash=[4, 4], color="#94a3b8", opacity=0.7)
                    .encode(x="x:Q")
                )
            if sp_ctx["sig_line_y"] <= sp_ctx["y_cap"]:
                _sp_layers.append(
                    alt.Chart(pl.DataFrame({"y": [sp_ctx["sig_line_y"]]}))
                    .mark_rule(strokeDash=[4, 4], color="#94a3b8", opacity=0.7)
                    .encode(y="y:Q")
                )
            if sp_ctx["is_capped"]:
                _sp_layers.append(
                    alt.Chart(pl.DataFrame({"y": [sp_ctx["y_cap"]]}))
                    .mark_rule(strokeDash=[2, 2], color="#ef4444", opacity=0.55)
                    .encode(y="y:Q")
                )
            _sp_layers.extend(
                inward_label_layers(_auto_sp_lbls, _d_eff_col, "neg_log10_plot", "Point_Label", mid_x=0.0, dx=7, dy=-5, font_size=10, color="#334155")
            )
            if _sel_sp_pts is not None:
                _sp_layers.append(
                    alt.Chart(_sel_sp_pts)
                    .mark_point(size=185, filled=False, stroke="#0f172a", strokeWidth=2.5)
                    .encode(x=alt.X(f"{_d_eff_col}:Q"), y=alt.Y("neg_log10_plot:Q"))
                )
                _sp_layers.extend(
                    inward_label_layers(_sel_sp_pts, _d_eff_col, "neg_log10_plot", "Point_Label", mid_x=0.0, dx=9, dy=-7, font_size=11, color="#b91c1c")
                )

            _sel_note = f" · {_sel_sp_pts.height} selected" if _sel_sp_pts is not None else ""
            _sp_chart = (
                alt.layer(*_sp_layers)
                .properties(
                    title=f"Differential Splicing Volcano ({sp_ctx['n_sig']:,} sig / {sp_ctx['n_tested']:,} tested{_sel_note})",
                    width=470,
                    height=320,
                )
                .interactive()
            )
            if _sel_sp_pts is not None and _sel_sp_pts.height > 0:
                _sp_tl = str(manifest.get("design", {}).get("test_label") or "")
                _sp_tl_clean = _sp_tl.split(":", 1)[1] if ":" in _sp_tl else _sp_tl
                if "_vs_" in _sp_tl_clean:
                    _sp_la, _sp_lb = _sp_tl_clean.split("_vs_", 1)
                else:
                    _sp_la, _sp_lb = "Group A", "Group B"
                _max_sashimi = 2
                _sashimi_items = [
                    mo.Html(
                        f'<div style="width:575px;max-width:100%;">'
                        + render_mini_sashimi_svg(_sr, label_a=_sp_la, label_b=_sp_lb)
                        + "</div>"
                    )
                    for _sr in _sel_sp_pts.head(_max_sashimi).iter_rows(named=True)
                ]
                if _sel_sp_pts.height > _max_sashimi:
                    _sashimi_items.append(
                        mo.md(f"*Showing Sashimi for first {_max_sashimi} of {_sel_sp_pts.height} selected events.*")
                    )
                _sashimi_side = mo.vstack(_sashimi_items, gap=0.5)
            else:
                _sashimi_side = mo.Html(
                    '<div style="width:575px;max-width:100%;min-height:190px;display:flex;align-items:center;'
                    'justify-content:center;text-align:center;padding:24px;box-sizing:border-box;'
                    'background:#f8fafc;border:1.5px dashed #cbd5e1;border-radius:10px;color:#64748b;'
                    'font-size:13.5px;line-height:1.55;font-family:-apple-system,BlinkMacSystemFont,Segoe UI,sans-serif;">'
                    '<div><strong style="color:#334155;">Event Sashimi Preview</strong><br/>'
                    'Check one or more rows in the table below to highlight them on the volcano '
                    'and inspect their splice-graph Sashimi diagram here.</div></div>'
                )

            _sp_ui_box = [None]

            def _on_sp_pick(_val):
                if _sp_ui_box[0] is None:
                    return
                _keys = extract_pick_keys(_sp_ui_box[0].selections)
                set_sp_pick(lambda prev: (prev[0] + 1, _keys) if (_keys or prev[1]) else prev)

            _sp_chart_ui = mo.ui.altair_chart(
                _sp_chart,
                chart_selection=False,
                legend_selection=False,
                on_change=_on_sp_pick,
            )
            _sp_ui_box[0] = _sp_chart_ui

            _discovery_blocks.append(mo.md("### Differential Splicing"))
            _discovery_blocks.append(
                mo.hstack(
                    [
                        _sp_chart_ui,
                        _sashimi_side,
                    ],
                    justify="start",
                    align="center",
                    wrap=True,
                    gap=1.0,
                )
            )
            _discovery_blocks.append(
                mo.md("*Click any point on the volcano to pin & select it at the top of the table (Shift+click for multiple; double-click empty space or uncheck below to clear), or check rows directly.*")
            )
            _discovery_blocks.append(sp_table_ui)
        else:
            _discovery_blocks.append(
                mo.md(f"### Differential Splicing (Omnibus / Multi-df Table — {sp_ctx['n_sig']:,} sig at FDR <= {sp_ctx['fdr_cut']})")
            )
            _discovery_blocks.append(sp_table_ui)

    if dge_ctx is not None:
        if dge_ctx["mode"] == "volcano":
            _g_eff_col = dge_ctx["eff_col"]
            _g_sig_col = dge_ctx["sig_col"]
            _capped_dge = dge_ctx["capped"]
            _dge_plot = dge_ctx["sub_plot"]
            _sel_dge_pts, _auto_dge_lbls = _semi_and_anti(
                _dge_plot,
                dge_ctx["auto_lbls"],
                _selected_rows(dge_table_ui),
                ["Gene"],
            )
            _tip_dge = list(dict.fromkeys(c for c in ["Gene_Name", "Gene", "BaseMean", _g_eff_col, _g_sig_col, "FDR"] if c in _capped_dge.columns))
            _dy_title = f"-log10({_g_sig_col})" + (" [capped at 30]" if dge_ctx["is_capped"] else "")

            _dge_x_dom = padded_domain(_capped_dge[_g_eff_col], pad_low=0.16, pad_high=0.16, min_span=1.0)
            _dge_y_dom = padded_domain(_capped_dge["neg_log10_plot"], pad_low=0.04, pad_high=0.15, min_span=1.0)
            _dge_pick = alt.selection_point(name="pick", on="click", fields=["_row_key"], empty=False)
            _dge_layers = [
                alt.Chart(_capped_dge)
                .mark_circle(size=55, opacity=0.75)
                .encode(
                    x=alt.X(f"{_g_eff_col}:Q", title=_g_eff_col, scale=alt.Scale(domain=_dge_x_dom) if _dge_x_dom else alt.Undefined),
                    y=alt.Y("neg_log10_plot:Q", title=_dy_title, scale=alt.Scale(domain=_dge_y_dom) if _dge_y_dom else alt.Undefined),
                    color=alt.Color("is_sig:N", scale=alt.Scale(domain=[False, True], range=["#94a3b8", "#2563eb"]), legend=alt.Legend(title="Significant")),
                    tooltip=_tip_dge,
                )
                .add_params(_dge_pick)
            ]
            if dge_ctx["eff_cut"] > 0:
                _dge_layers.append(
                    alt.Chart(pl.DataFrame({"x": [-dge_ctx["eff_cut"], dge_ctx["eff_cut"]]}))
                    .mark_rule(strokeDash=[4, 4], color="#94a3b8", opacity=0.7)
                    .encode(x="x:Q")
                )
            if dge_ctx["sig_line_y"] <= dge_ctx["y_cap"]:
                _dge_layers.append(
                    alt.Chart(pl.DataFrame({"y": [dge_ctx["sig_line_y"]]}))
                    .mark_rule(strokeDash=[4, 4], color="#94a3b8", opacity=0.7)
                    .encode(y="y:Q")
                )
            if dge_ctx["is_capped"]:
                _dge_layers.append(
                    alt.Chart(pl.DataFrame({"y": [dge_ctx["y_cap"]]}))
                    .mark_rule(strokeDash=[2, 2], color="#ef4444", opacity=0.55)
                    .encode(y="y:Q")
                )
            _dge_layers.extend(
                inward_label_layers(_auto_dge_lbls, _g_eff_col, "neg_log10_plot", "Point_Label", mid_x=0.0, dx=7, dy=-5, font_size=10, color="#334155")
            )
            if _sel_dge_pts is not None:
                _dge_layers.append(
                    alt.Chart(_sel_dge_pts)
                    .mark_point(size=185, filled=False, stroke="#0f172a", strokeWidth=2.5)
                    .encode(x=alt.X(f"{_g_eff_col}:Q"), y=alt.Y("neg_log10_plot:Q"))
                )
                _dge_layers.extend(
                    inward_label_layers(_sel_dge_pts, _g_eff_col, "neg_log10_plot", "Point_Label", mid_x=0.0, dx=9, dy=-7, font_size=11, color="#b91c1c")
                )

            _sel_dge_note = f" · {_sel_dge_pts.height} selected" if _sel_dge_pts is not None else ""
            _dge_chart = (
                alt.layer(*_dge_layers)
                .properties(
                    title=f"Differential Gene Expression Volcano ({dge_ctx['n_sig']:,} sig / {dge_ctx['n_tested']:,} tested{_sel_dge_note})",
                    width=580,
                    height=350,
                )
                .interactive()
            )
            _dge_ui_box = [None]

            def _on_dge_pick(_val):
                if _dge_ui_box[0] is None:
                    return
                _keys = extract_pick_keys(_dge_ui_box[0].selections)
                set_dge_pick(lambda prev: (prev[0] + 1, _keys) if (_keys or prev[1]) else prev)

            _dge_chart_ui = mo.ui.altair_chart(
                _dge_chart,
                chart_selection=False,
                legend_selection=False,
                on_change=_on_dge_pick,
            )
            _dge_ui_box[0] = _dge_chart_ui

            _discovery_blocks.append(mo.md("### Differential Gene Expression (NB-QLF)"))
            _discovery_blocks.append(_dge_chart_ui)
            _discovery_blocks.append(
                mo.md("*Click any point on the volcano to pin & select it at the top of the table (Shift+click for multiple; double-click empty space or uncheck below to clear), or check rows directly.*")
            )
            _discovery_blocks.append(dge_table_ui)
        else:
            _discovery_blocks.append(
                mo.md(f"### Differential Gene Expression (Omnibus Table — {dge_ctx['n_sig']:,} sig at FDR <= {dge_ctx['fdr_cut']})")
            )
            _discovery_blocks.append(dge_table_ui)

    tab_discovery = mo.vstack(_discovery_blocks, gap=0.75)
    return (tab_discovery,)


@app.cell
def _(
    alt,
    df_coupled,
    event_inspector_ui,
    extract_pick_keys,
    fmt_num,
    fmt_sig,
    gene_events_df,
    gene_events_table_ui,
    gene_inspector_ui,
    has_dge,
    has_diff,
    has_gene,
    inward_label_layers,
    manifest,
    max_bg_slider,
    mo,
    padded_domain,
    pl,
    render_mini_sashimi_svg,
    set_coup_gene,
):
    coupling_blocks = []
    sel_gid = gene_inspector_ui.value

    # Derive readable Group A / Group B labels for Sashimi from test_label (e.g. "condition:KD_vs_Ctrl")
    _tl = str(manifest.get("design", {}).get("test_label") or "")
    _tl_clean = _tl.split(":", 1)[1] if ":" in _tl else _tl
    if "_vs_" in _tl_clean:
        _label_a, _label_b = _tl_clean.split("_vs_", 1)
    else:
        _label_a, _label_b = "Group A", "Group B"

    _TAG_DOMAIN = [
        "Poison_Exon_NMD_Down",
        "NMD_Rescue_Up",
        "Protein_Isoform_Switch",
        "Complex_Coupled",
        "Splicing_Only",
        "DGE_Only",
        "Background",
    ]
    _TAG_COLORS = [
        "#dc2626",  # Poison_Exon_NMD_Down
        "#0d9488",  # NMD_Rescue_Up
        "#2563eb",  # Protein_Isoform_Switch
        "#9333ea",  # Complex_Coupled
        "#f59e0b",  # Splicing_Only
        "#64748b",  # DGE_Only
        "#cbd5e1",  # Background
    ]

    if df_coupled is not None and has_gene and has_dge:
        both = df_coupled.filter(
            pl.col("Plot_DeltaPsi").is_not_null() & pl.col("Plot_Log2FC").is_not_null()
        )
        tag_counts = (
            df_coupled.group_by("Mechanism_Tag")
            .len()
            .rename({"len": "Genes"})
            .sort("Genes", descending=True)
        )
        if both.height > 0:
            sig_both = both.filter(pl.col("Mechanism_Tag") != "Background")
            bg_both = both.filter(pl.col("Mechanism_Tag") == "Background")
            if bg_both.height > int(max_bg_slider.value):
                bg_both = bg_both.sample(n=int(max_bg_slider.value), seed=42)
            plot_df = pl.concat([bg_both, sig_both], how="vertical")

            _coup_x_dom = padded_domain(plot_df["Plot_DeltaPsi"], pad_low=0.16, pad_high=0.16, min_span=0.2)
            _coup_y_dom = padded_domain(plot_df["Plot_Log2FC"], pad_low=0.12, pad_high=0.16, min_span=1.0)
            _coup_pick = alt.selection_point(name="pick", on="click", fields=["Gene"], empty=False)
            _base_coup = (
                alt.Chart(plot_df)
                .mark_circle(size=55)
                .encode(
                    x=alt.X("Plot_DeltaPsi:Q", title="Top Splicing Event DeltaPsi", scale=alt.Scale(domain=_coup_x_dom) if _coup_x_dom else alt.Undefined),
                    y=alt.Y("Plot_Log2FC:Q", title="Gene Expression Log2FC", scale=alt.Scale(domain=_coup_y_dom) if _coup_y_dom else alt.Undefined),
                    color=alt.Color(
                        "Mechanism_Tag:N",
                        scale=alt.Scale(domain=_TAG_DOMAIN, range=_TAG_COLORS),
                        legend=alt.Legend(orient="bottom", columns=4, title=None),
                    ),
                    opacity=alt.condition(
                        alt.datum.Mechanism_Tag == "Background",
                        alt.value(0.28),
                        alt.value(0.85),
                    ),
                    tooltip=[c for c in ["Gene_Name", "Gene", "Mechanism_Tag", "Top_Type", "Plot_DeltaPsi", "Gene_FDR", "Plot_Log2FC", "DGE_FDR", "Consequence"] if c in plot_df.columns],
                )
                .add_params(_coup_pick)
            )
            _coup_layers = [
                alt.Chart(pl.DataFrame({"x": [0.0]})).mark_rule(strokeDash=[4, 4], color="#94a3b8").encode(x="x:Q"),
                alt.Chart(pl.DataFrame({"y": [0.0]})).mark_rule(strokeDash=[4, 4], color="#94a3b8").encode(y="y:Q"),
                _base_coup,
            ]

            # Auto-label NMD coupled outliers + top isoform-switch / complex-coupled hits
            _nmd_hits = sig_both.filter(
                pl.col("Mechanism_Tag").is_in(["Poison_Exon_NMD_Down", "NMD_Rescue_Up"])
            ).head(15)
            _other_hits = (
                sig_both.filter(
                    pl.col("Mechanism_Tag").is_in(["Protein_Isoform_Switch", "Complex_Coupled"])
                )
                .sort(pl.col("Plot_DeltaPsi").abs(), descending=True)
                .head(6)
            )
            _lbl_df = pl.concat([_nmd_hits, _other_hits], how="vertical").unique(
                subset=["Gene"], keep="first", maintain_order=True
            )
            if sel_gid:
                _lbl_df = _lbl_df.filter(pl.col("Gene") != sel_gid)
            _coup_layers.extend(
                inward_label_layers(_lbl_df, "Plot_DeltaPsi", "Plot_Log2FC", "Gene_Name", mid_x=0.0, dx=7, dy=-6, font_size=10.5, color="#0f172a")
            )

            # Highlight currently inspected gene on the scatter plot
            if sel_gid:
                _sel_pt = both.filter(pl.col("Gene") == sel_gid)
                if _sel_pt.height > 0:
                    _coup_layers.append(
                        alt.Chart(_sel_pt)
                        .mark_point(size=200, filled=False, stroke="#0f172a", strokeWidth=2.5)
                        .encode(x=alt.X("Plot_DeltaPsi:Q"), y=alt.Y("Plot_Log2FC:Q"))
                    )
                    _coup_layers.extend(
                        inward_label_layers(_sel_pt, "Plot_DeltaPsi", "Plot_Log2FC", "Gene_Name", mid_x=0.0, dx=10, dy=12, font_size=11.5, color="#0f172a")
                    )

            coup_chart = (
                alt.layer(*_coup_layers)
                .properties(
                    title="Cross-Layer Splicing-to-Expression Coupling (DeltaPsi vs. Log2FC)",
                    width=540,
                    height=340,
                )
                .interactive()
            )
            _coup_ui_box = [None]

            def _on_coup_click(_val):
                if _coup_ui_box[0] is None:
                    return
                _keys = extract_pick_keys(_coup_ui_box[0].selections, field="Gene")
                if _keys:
                    set_coup_gene(lambda prev: (prev[0] + 1, _keys[0]))

            _coup_chart_ui = mo.ui.altair_chart(
                coup_chart,
                chart_selection=False,
                legend_selection=False,
                on_change=_on_coup_click,
            )
            _coup_ui_box[0] = _coup_chart_ui

            _tag_tbl = mo.ui.table(
                tag_counts,
                selection=None,
                pagination=False,
                show_column_summaries=False,
                show_download=False,
                show_search=False,
                format_mapping={"Genes": lambda v: f"{int(v):,}"},
            )
            coupling_blocks.extend(
                [
                    mo.md("### Splicing-DGE Mechanistic Coupling"),
                    mo.hstack(
                        [_coup_chart_ui, _tag_tbl],
                        widths=[3, 2],
                        justify="start",
                        align="center",
                        wrap=True,
                        gap=1.25,
                    ),
                    mo.md("*Click any gene point on the scatter plot above (or pick from the dropdown below) to inspect its KPI cards, Sashimi schematic, and splicing events.*"),
                ]
            )
        else:
            coupling_blocks.extend(
                [
                    mo.md("### Splicing-DGE Mechanistic Coupling (Omnibus / Multi-df)"),
                    mo.callout(
                        mo.md("Directional `DeltaPsi` / `Log2FC` quadrant scatter is not applicable to multi-df omnibus or interaction contrasts; Mechanism Tag counts are shown below."),
                        kind="info",
                    ),
                    mo.ui.table(tag_counts, selection=None, format_mapping={"Genes": lambda v: f"{int(v):,}"}),
                ]
            )
    else:
        coupling_blocks.append(
            mo.callout(
                mo.md(
                    "Cross-layer coupling scatter requires both `.gene.diff.gz` and `.dge.diff.gz` "
                    "(run `langur delta --all -x <index.lidx>`)."
                ),
                kind="info",
            )
        )

    coupling_blocks.append(mo.md("### Gene Drill-Down Inspector"))
    _pickers = [gene_inspector_ui] + ([event_inspector_ui] if event_inspector_ui is not None else [])
    coupling_blocks.append(mo.hstack(_pickers, justify="start", wrap=True, gap=1.0))

    if sel_gid:
        _g_display = sel_gid
        if df_coupled is not None:
            _gs = df_coupled.filter(pl.col("Gene") == sel_gid)
            if _gs.height > 0:
                _gr = _gs.row(0, named=True)
                _g_sym = str(_gr.get("Gene_Name") or sel_gid)
                _g_display = f"{_g_sym} ({sel_gid})" if _g_sym != sel_gid else sel_gid
                _top_dpsi = _gr.get("Top_DeltaPsi")
                _top_post = _gr.get("Top_Post_DeltaPsi")
                _dge_lfc = _gr.get("DGE_Log2FC")
                _dge_post = _gr.get("DGE_Post_Log2FC")
                _sp_cap_parts = [
                    p for p in [
                        f"EB {fmt_num(_top_post, 3)}" if _top_post is not None else "",
                        str(_gr.get("Top_Type") or ""),
                        f"Gene FDR {fmt_sig(_gr.get('Gene_FDR'))}" if _gr.get("Gene_FDR") is not None else "",
                    ] if p
                ]
                _dge_cap_parts = [
                    p for p in [
                        f"EB {fmt_num(_dge_post, 3)}" if _dge_post is not None else "",
                        f"FDR {fmt_sig(_gr.get('DGE_FDR'))}" if _gr.get("DGE_FDR") is not None else "",
                    ] if p
                ]
                _orf_cap_parts = [
                    p for p in [
                        str(_gr.get("Frame_Effect") or ""),
                        f"ΔAA {int(round(float(_gr['Delta_AA']))):,}" if _gr.get("Delta_AA") is not None else "",
                    ] if p and p != "NA"
                ]
                _gene_cards = mo.hstack(
                    [
                        mo.stat(
                            label="Mechanism",
                            value=str(_gr.get("Mechanism_Tag") or "N/A"),
                            caption=_g_display,
                        ),
                        mo.stat(
                            label="Top Splicing ΔΨ",
                            value=fmt_num(_top_dpsi, 3) if _top_dpsi is not None else "N/A",
                            caption=" | ".join(_sp_cap_parts) or None,
                        ),
                        mo.stat(
                            label="Gene DGE Log2FC",
                            value=fmt_num(_dge_lfc, 3) if _dge_lfc is not None else "N/A",
                            caption=" | ".join(_dge_cap_parts) or None,
                        ),
                        mo.stat(
                            label="ORF / NMD Impact",
                            value=str(_gr.get("Consequence") or "N/A"),
                            caption=" | ".join(_orf_cap_parts) or None,
                        ),
                    ],
                    widths="equal",
                    wrap=True,
                    gap=0.75,
                )
                coupling_blocks.append(_gene_cards)

        if has_diff and gene_events_df is not None:
            if gene_events_df.height > 0:
                _sel_evt_row = None
                if gene_events_table_ui is not None and gene_events_table_ui.value is not None:
                    _tv = gene_events_table_ui.value
                    _sel_tbl_df = _tv if isinstance(_tv, pl.DataFrame) else (pl.DataFrame(_tv) if isinstance(_tv, list) and len(_tv) > 0 else None)
                    if _sel_tbl_df is not None and _sel_tbl_df.height > 0:
                        _mkeys = [c for c in ["Node", "Coord", "Type"] if c in _sel_tbl_df.columns and c in gene_events_df.columns]
                        if _mkeys:
                            _r0 = _sel_tbl_df.row(0, named=True)
                            _cond = pl.lit(True)
                            for _mk in _mkeys:
                                _cond = _cond & (pl.col(_mk).cast(pl.Utf8) == str(_r0[_mk]))
                            _matched = gene_events_df.filter(_cond)
                            if _matched.height > 0:
                                _sel_evt_row = _matched.row(0, named=True)
                        if _sel_evt_row is None:
                            _sel_evt_row = _sel_tbl_df.row(0, named=True)
                if _sel_evt_row is None:
                    _evt_idx = int(event_inspector_ui.value) if (event_inspector_ui is not None and event_inspector_ui.value is not None) else 0
                    if _evt_idx < 0 or _evt_idx >= gene_events_df.height:
                        _evt_idx = 0
                    _sel_evt_row = gene_events_df.row(_evt_idx, named=True)
                coupling_blocks.append(
                    mo.Html(render_mini_sashimi_svg(_sel_evt_row, label_a=_label_a, label_b=_label_b))
                )

            coupling_blocks.append(
                mo.md(
                    f"**All Quantified Splicing Events in `{_g_display}` ({gene_events_df.height})** "
                    f"— *select a row below (or use the Sashimi Event dropdown) to update the Sashimi diagram.*"
                )
            )
            if gene_events_table_ui is not None:
                coupling_blocks.append(gene_events_table_ui)

    tab_coupling = mo.vstack(coupling_blocks, gap=0.75)
    return (tab_coupling,)


@app.cell
def _(df_coupled, filtered_dge, filtered_diff, mo, pl):
    downloads = []
    if filtered_diff is not None and filtered_diff.height > 0:
        downloads.append(
            mo.download(
                data=filtered_diff.write_csv().encode("utf-8"),
                filename="langur_filtered_splicing_events.csv",
                mimetype="text/csv",
                label=f"Splicing CSV ({filtered_diff.height:,})",
            )
        )
    if df_coupled is not None and df_coupled.height > 0:
        _dual_tags = ["Poison_Exon_NMD_Down", "NMD_Rescue_Up", "Protein_Isoform_Switch", "Complex_Coupled"]
        dual_genes = df_coupled.filter(pl.col("Mechanism_Tag").is_in(_dual_tags)).drop(
            [c for c in ["Plot_DeltaPsi", "Plot_Log2FC"] if c in df_coupled.columns]
        )
        if dual_genes.height > 0:
            downloads.append(
                mo.download(
                    data=dual_genes.write_csv().encode("utf-8"),
                    filename="langur_splicing_coupled_genes.csv",
                    mimetype="text/csv",
                    label=f"Splicing-Coupled Genes CSV ({dual_genes.height:,})",
                )
            )
        sig_genes = df_coupled.filter(pl.col("Mechanism_Tag") != "Background").drop(
            [c for c in ["Plot_DeltaPsi", "Plot_Log2FC"] if c in df_coupled.columns]
        )
        if sig_genes.height > 0:
            downloads.append(
                mo.download(
                    data=sig_genes.write_csv().encode("utf-8"),
                    filename="langur_all_significant_genes.csv",
                    mimetype="text/csv",
                    label=f"All Sig Genes CSV ({sig_genes.height:,})",
                )
            )
            _sym_list = sig_genes["Gene_Name"].drop_nulls().unique(maintain_order=True).to_list()
            if _sym_list:
                downloads.append(
                    mo.download(
                        data="\n".join(_sym_list).encode("utf-8"),
                        filename="langur_significant_gene_symbols.txt",
                        mimetype="text/plain",
                        label=f"Gene Symbols .txt ({len(_sym_list):,})",
                    )
                )
    if filtered_dge is not None and filtered_dge.height > 0:
        downloads.append(
            mo.download(
                data=filtered_dge.write_csv().encode("utf-8"),
                filename="langur_filtered_dge.csv",
                mimetype="text/csv",
                label=f"DGE CSV ({filtered_dge.height:,})",
            )
        )

    _tag_note = ""
    if df_coupled is not None and df_coupled.height > 0:
        _cnts = df_coupled.filter(pl.col("Mechanism_Tag") != "Background").group_by("Mechanism_Tag").len().sort("len", descending=True)
        if _cnts.height > 0:
            _tag_note = "Current non-background counts: " + ", ".join(
                f"`{r[0]}` ({r[1]:,})" for r in _cnts.iter_rows()
            ) + ".\n\n"

    starter_code = (
        _tag_note
        + """```python
# Run in `uvx marimo edit --sandbox` (with `gseapy` installed):
import gseapy as gp

spliced_genes = (
    df_coupled.filter(
        pl.col("Mechanism_Tag").is_in([
            "Poison_Exon_NMD_Down",
            "NMD_Rescue_Up",
            "Protein_Isoform_Switch",
            "Complex_Coupled",
            "Splicing_Only",
        ])
    )["Gene_Name"]
    .drop_nulls()
    .unique()
    .to_list()
)
enr = gp.enrichr(
    gene_list=spliced_genes,
    gene_sets=["GO_Biological_Process_2023", "Reactome_2022"],
    organism="human",
)
enr.results.head(15)
```"""
    )

    tab_export = mo.vstack(
        [
            mo.md("### Export Filtered Results"),
            mo.hstack(downloads, justify="start", wrap=True, gap=0.75) if downloads else mo.md("No significant hits at current slider thresholds."),
            mo.md("### Follow-Up GO / Pathway Enrichment Starter"),
            mo.md(starter_code),
        ],
        gap=0.75,
    )
    return (tab_export,)


@app.cell
def _(mo, tab_coupling, tab_discovery, tab_export, tab_overview):
    mo.ui.tabs(
        {
            "Overview & Cohort QC": tab_overview,
            "Multi-Modal Discovery": tab_discovery,
            "Cross-Layer Coupling & Gene Drill-Down": tab_coupling,
            "Export & Follow-Up": tab_export,
        }
    )
    return


if __name__ == "__main__":
    app.run()
"####;

pub fn run(args: ReportArgs) -> Result<()> {
    // Validate manifest upfront so `langur report` fails fast on missing or corrupted JSON
    let manifest = DeltaManifest::read(&args.manifest)?;

    if let Some(parent) = args.out.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).map_err(|source| LangurError::IoPath {
                path: parent.to_path_buf(),
                source,
            })?;
        }
    }

    let out_dir = args
        .out
        .parent()
        .filter(|d| !d.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    let abs_out_dir = out_dir
        .canonicalize()
        .unwrap_or_else(|_| out_dir.to_path_buf());
    let abs_manifest = args
        .manifest
        .canonicalize()
        .unwrap_or_else(|_| args.manifest.clone());
    let rel_manifest = relative_path_string(&abs_out_dir, &abs_manifest);

    let title = args.title.unwrap_or_else(|| {
        if manifest.design.test_label.is_empty() {
            "Langur Multi-Modal RNA-seq Report".to_owned()
        } else {
            format!(
                "Langur Multi-Modal RNA-seq Report — {}",
                manifest.design.test_label
            )
        }
    });

    let notebook_src = render_marimo_notebook(&rel_manifest, &title, !args.no_pep723);

    let f = File::create(&args.out).map_err(|source| LangurError::IoPath {
        path: args.out.clone(),
        source,
    })?;
    let mut bw = BufWriter::new(f);
    bw.write_all(notebook_src.as_bytes())?;
    bw.flush()?;

    eprintln!(
        "langur report: wrote Marimo notebook -> {} (manifest: {})",
        args.out.display(),
        rel_manifest
    );
    eprintln!(
        "  Launch interactively: uvx marimo edit --sandbox {}",
        args.out.display()
    );
    Ok(())
}
