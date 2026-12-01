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
    import json
    from pathlib import Path

    import altair as alt
    import marimo as mo
    import polars as pl

    alt.data_transformers.disable_max_rows()

    DEFAULT_MANIFEST_REL = __LANGUR_MANIFEST__
    REPORT_TITLE = __LANGUR_TITLE__
    NULL_VALUES = ["NA", "NaN", "nan", "null", ""]
    return (
        DEFAULT_MANIFEST_REL,
        NULL_VALUES,
        Path,
        REPORT_TITLE,
        alt,
        json,
        mo,
        pl,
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
            manifest_path_ui,
        ]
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
        "Total_Reads", "XIST_TPM", "ChrY_TPM",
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
        label="Significance threshold (FDR / S-value)",
    )
    dpsi_slider = mo.ui.slider(
        start=0.0,
        stop=0.50,
        step=0.01,
        value=0.10,
        label="Min |DeltaPsi|",
    )
    lfc_slider = mo.ui.slider(
        start=0.0,
        stop=3.0,
        step=0.1,
        value=0.5,
        label="Min |Log2FC|",
    )
    max_bg_slider = mo.ui.slider(
        start=500,
        stop=15000,
        step=500,
        value=5000,
        label="Max background points per scatter (all sig hits retained)",
    )
    use_eb_toggle = mo.ui.switch(
        value=bool(has_eb_diff or has_eb_dge),
        label="Use EB shrunken effect sizes & S-values (when available)",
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
            mo.hstack([fdr_slider, dpsi_slider, lfc_slider, max_bg_slider], justify="start"),
            mo.hstack([use_eb_toggle, event_type_ms, consequence_ms], justify="start"),
        ]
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
def _(df_dge, df_diff, df_gene, has_dge, has_diff, has_gene, mo):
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
    gene_inspector_ui = mo.ui.dropdown(
        options=_choices,
        value=_default_key,
        label="Inspect Gene (top 2,000 by significance)",
        searchable=True,
    )
    return (gene_inspector_ui,)


@app.cell
def _(alt, df_qc, has_qc, manifest, mo, pl):
    design_info = manifest.get("design", {})
    summary_info = manifest.get("summary", {})
    mods_info = manifest.get("modalities", {})

    _nmd_val = (
        f"{summary_info.get('events_nmd_inc', 0)} / {summary_info.get('events_nmd_exc', 0)}"
        if mods_info.get("annotated")
        else "N/A"
    )
    kpi_row = mo.hstack(
        [
            mo.stat(label="Samples", value=str(design_info.get("n_samples", 0))),
            mo.stat(label="Events Tested", value=f"{summary_info.get('events_tested', 0):,}"),
            mo.stat(label="Events FDR <= 0.05", value=f"{summary_info.get('events_fdr_05', 0):,}"),
            mo.stat(label="DGE FDR <= 0.05", value=f"{summary_info.get('genes_dge_fdr_05', 0):,}"),
            mo.stat(label="Annotated NMD (Inc / Exc)", value=_nmd_val),
        ],
        widths="equal",
    )

    meta_md = mo.md(
        f"**Langur** `v{manifest.get('langur_version', '?')}` | "
        f"**Mode:** `{design_info.get('mode', '?')}` | "
        f"**Test:** `{design_info.get('test_label', '?')}` | "
        f"**Formula:** `{design_info.get('formula') or '2-group'}` | "
        f"**Modalities:** "
        + ", ".join(k for k, v in mods_info.items() if v)
    )

    if has_qc:
        flag_parts = []
        if "Decay_3p_5p" in df_qc.columns:
            flag_parts.append(
                pl.when(pl.col("Decay_3p_5p") > 2.0).then(pl.lit("3p_decay")).otherwise(pl.lit(""))
            )
        if "Median_RI_Psi" in df_qc.columns:
            flag_parts.append(
                pl.when(pl.col("Median_RI_Psi") > 0.15).then(pl.lit("high_RI")).otherwise(pl.lit(""))
            )
        if "Mapped_Pct" in df_qc.columns:
            flag_parts.append(
                pl.when(pl.col("Mapped_Pct") < 50.0).then(pl.lit("low_map")).otherwise(pl.lit(""))
            )
        if flag_parts:
            df_qc_flagged = df_qc.with_columns(
                pl.concat_str(flag_parts, separator=";")
                .str.replace_all(r";+", ";")
                .str.strip_chars(";")
                .alias("QC_Flags")
            )
        else:
            df_qc_flagged = df_qc.with_columns(pl.lit("").alias("QC_Flags"))

        qc_charts = []
        if "Decay_3p_5p" in df_qc.columns and "Median_RI_Psi" in df_qc.columns:
            _c1 = (
                alt.Chart(df_qc_flagged)
                .mark_circle(size=90)
                .encode(
                    x=alt.X("Decay_3p_5p:Q", title="3'/5' Coverage Decay Ratio"),
                    y=alt.Y("Median_RI_Psi:Q", title="Median RI PSI"),
                    color=alt.Color("Inferred_Sex:N") if "Inferred_Sex" in df_qc.columns else alt.value("#2563eb"),
                    tooltip=[c for c in ["Sample", "Mapped_Pct", "Decay_3p_5p", "Median_RI_Psi", "Inferred_Sex", "QC_Flags"] if c in df_qc_flagged.columns],
                )
                .properties(title="RNA Integrity (3'/5' Decay vs. Intron Retention)", width=420, height=280)
                .interactive()
            )
            qc_charts.append(mo.ui.altair_chart(_c1))
        if "Mapped_Pct" in df_qc.columns:
            _c2 = (
                alt.Chart(df_qc_flagged)
                .mark_bar()
                .encode(
                    x=alt.X("Sample:N", sort=None),
                    y=alt.Y("Mapped_Pct:Q", title="Mapped Reads (%)", scale=alt.Scale(domain=[0, 100])),
                    tooltip=[c for c in ["Sample", "Total_Reads", "Mapped_Pct", "Decoy_Filtered_Pct", "Resolved_Strand"] if c in df_qc_flagged.columns],
                )
                .properties(title="Per-Sample Alignment Rate", width=420, height=280)
            )
            qc_charts.append(mo.ui.altair_chart(_c2))

        qc_section = mo.vstack(
            [
                mo.md("### Cohort Library QC"),
                mo.hstack(qc_charts) if qc_charts else mo.md(""),
                mo.ui.table(df_qc_flagged, selection=None),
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

    tab_overview = mo.vstack([meta_md, kpi_row, qc_section])
    return (tab_overview,)


@app.cell
def _(
    alt,
    consequence_ms,
    controls_panel,
    df_dge,
    df_diff,
    dpsi_slider,
    event_type_ms,
    fdr_slider,
    has_annot,
    has_dge,
    has_diff,
    has_eb_dge,
    has_eb_diff,
    lfc_slider,
    max_bg_slider,
    mo,
    pl,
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

    discovery_blocks = [controls_panel]
    filtered_diff = None
    filtered_dge = None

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

        if d_eff_ok and d_sig_ok:
            sub_plot = sub.filter(pl.col(d_eff_col).is_not_null() & pl.col(d_sig_col).is_not_null()).with_columns(
                (-pl.col(d_sig_col).clip(lower_bound=1e-300).log10()).alias("neg_log10_sig"),
                ((pl.col(d_sig_col) <= fdr_cut) & (pl.col(d_eff_col).abs() >= dpsi_cut)).alias("is_sig"),
            )
            filtered_diff = sub_plot.filter(pl.col("is_sig")).sort(d_sig_col)
            capped = _cap_points(sub_plot, "is_sig", max_bg)
            color_enc = (
                alt.Color("Consequence:N")
                if has_annot
                else alt.Color("is_sig:N", scale=alt.Scale(domain=[False, True], range=["#94a3b8", "#dc2626"]))
            )
            tip_cols = [c for c in ["Gene", "Node", "Coord", "Type", d_eff_col, d_sig_col, "Consequence", "Delta_AA"] if c in capped.columns]
            sp_chart = (
                alt.Chart(capped)
                .mark_circle(size=45, opacity=0.75)
                .encode(
                    x=alt.X(f"{d_eff_col}:Q", title=d_eff_col),
                    y=alt.Y("neg_log10_sig:Q", title=f"-log10({d_sig_col})"),
                    color=color_enc,
                    tooltip=tip_cols,
                )
                .properties(
                    title=f"Differential Splicing Volcano ({filtered_diff.height:,} sig / {sub_plot.height:,} plotted)",
                    width=520,
                    height=340,
                )
                .interactive()
            )
            discovery_blocks.append(mo.md("### Differential Splicing"))
            discovery_blocks.append(mo.ui.altair_chart(sp_chart))
            discovery_blocks.append(mo.ui.table(filtered_diff.head(2000), selection=None))
        else:
            filtered_diff = (
                sub.filter(pl.col("FDR").is_not_null() & (pl.col("FDR") <= fdr_cut)).sort("FDR", nulls_last=True)
                if "FDR" in sub.columns
                else sub
            )
            discovery_blocks.append(mo.md(f"### Differential Splicing (Omnibus / Multi-df Table — {filtered_diff.height:,} sig at FDR <= {fdr_cut})"))
            discovery_blocks.append(mo.ui.table(sub.sort("FDR", nulls_last=True).head(2000) if "FDR" in sub.columns else sub.head(2000), selection=None))

    if has_dge:
        g_eff_col = "Post_Log2FC" if (use_eb and has_eb_dge) else "Log2FC"
        g_sig_col = "Svalue" if (use_eb and has_eb_dge and "Svalue" in df_dge.columns) else "FDR"
        if g_eff_col == "Post_Log2FC" and (g_eff_col not in df_dge.columns or df_dge[g_eff_col].is_not_null().sum() == 0):
            g_eff_col = "Log2FC"
        if g_sig_col == "Svalue" and (g_sig_col not in df_dge.columns or df_dge[g_sig_col].is_not_null().sum() == 0):
            g_sig_col = "FDR"
        g_eff_ok = g_eff_col in df_dge.columns and df_dge[g_eff_col].is_not_null().sum() > 0
        g_sig_ok = g_sig_col in df_dge.columns and df_dge[g_sig_col].is_not_null().sum() > 0

        if g_eff_ok and g_sig_ok:
            dge_plot = df_dge.filter(pl.col(g_eff_col).is_not_null() & pl.col(g_sig_col).is_not_null()).with_columns(
                (-pl.col(g_sig_col).clip(lower_bound=1e-300).log10()).alias("neg_log10_sig"),
                ((pl.col(g_sig_col) <= fdr_cut) & (pl.col(g_eff_col).abs() >= lfc_cut)).alias("is_sig"),
            )
            filtered_dge = dge_plot.filter(pl.col("is_sig")).sort(g_sig_col)
            capped_dge = _cap_points(dge_plot, "is_sig", max_bg)
            tip_dge = [c for c in ["Gene", "Gene_Name", "BaseMean", g_eff_col, g_sig_col] if c in capped_dge.columns]
            dge_chart = (
                alt.Chart(capped_dge)
                .mark_circle(size=45, opacity=0.75)
                .encode(
                    x=alt.X(f"{g_eff_col}:Q", title=g_eff_col),
                    y=alt.Y("neg_log10_sig:Q", title=f"-log10({g_sig_col})"),
                    color=alt.Color("is_sig:N", scale=alt.Scale(domain=[False, True], range=["#94a3b8", "#2563eb"])),
                    tooltip=tip_dge,
                )
                .properties(
                    title=f"Differential Gene Expression Volcano ({filtered_dge.height:,} sig / {dge_plot.height:,} plotted)",
                    width=520,
                    height=340,
                )
                .interactive()
            )
            discovery_blocks.append(mo.md("### Differential Gene Expression (NB-QLF)"))
            discovery_blocks.append(mo.ui.altair_chart(dge_chart))
            discovery_blocks.append(mo.ui.table(filtered_dge.head(2000), selection=None))
        else:
            filtered_dge = (
                df_dge.filter(pl.col("FDR").is_not_null() & (pl.col("FDR") <= fdr_cut)).sort("FDR", nulls_last=True)
                if "FDR" in df_dge.columns
                else df_dge
            )
            discovery_blocks.append(mo.md(f"### Differential Gene Expression (Omnibus Table — {filtered_dge.height:,} sig at FDR <= {fdr_cut})"))
            discovery_blocks.append(mo.ui.table(df_dge.sort("FDR", nulls_last=True).head(2000) if "FDR" in df_dge.columns else df_dge.head(2000), selection=None))

    tab_discovery = mo.vstack(discovery_blocks)
    return filtered_dge, filtered_diff, tab_discovery


@app.cell
def _(
    alt,
    df_coupled,
    df_diff,
    gene_inspector_ui,
    has_dge,
    has_diff,
    has_gene,
    max_bg_slider,
    mo,
    pl,
):
    coupling_blocks = []

    if df_coupled is not None and has_gene and has_dge:
        both = df_coupled.filter(
            pl.col("Plot_DeltaPsi").is_not_null() & pl.col("Plot_Log2FC").is_not_null()
        )
        tag_counts = (
            df_coupled.group_by("Mechanism_Tag")
            .len()
            .sort("len", descending=True)
        )
        if both.height > 0:
            sig_both = both.filter(pl.col("Mechanism_Tag") != "Background")
            bg_both = both.filter(pl.col("Mechanism_Tag") == "Background")
            if bg_both.height > int(max_bg_slider.value):
                bg_both = bg_both.sample(n=int(max_bg_slider.value), seed=42)
            plot_df = pl.concat([sig_both, bg_both], how="vertical")

            coup_chart = (
                alt.Chart(plot_df)
                .mark_circle(size=55, opacity=0.8)
                .encode(
                    x=alt.X("Plot_DeltaPsi:Q", title="Top Splicing Event DeltaPsi"),
                    y=alt.Y("Plot_Log2FC:Q", title="Gene Expression Log2FC"),
                    color=alt.Color("Mechanism_Tag:N"),
                    tooltip=[c for c in ["Gene", "Gene_Name", "Mechanism_Tag", "Top_Type", "Plot_DeltaPsi", "Gene_FDR", "Plot_Log2FC", "DGE_FDR", "Consequence"] if c in plot_df.columns],
                )
                .properties(
                    title="Cross-Layer Splicing-to-Expression Coupling (DeltaPsi vs. Log2FC)",
                    width=580,
                    height=380,
                )
                .interactive()
            )
            coupling_blocks.extend(
                [
                    mo.md("### Splicing-DGE Mechanistic Coupling"),
                    mo.hstack([mo.ui.altair_chart(coup_chart), mo.ui.table(tag_counts, selection=None)]),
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
                    mo.ui.table(tag_counts, selection=None),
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
    coupling_blocks.append(gene_inspector_ui)
    sel_gid = gene_inspector_ui.value
    if sel_gid:
        if df_coupled is not None:
            g_summary = df_coupled.filter(pl.col("Gene") == sel_gid)
            if g_summary.height > 0:
                coupling_blocks.append(mo.md("**Gene-Level Summary**"))
                coupling_blocks.append(mo.ui.table(g_summary, selection=None))
        if has_diff:
            g_events = df_diff.filter(pl.col("Gene") == sel_gid).sort("Pvalue", nulls_last=True)
            coupling_blocks.append(mo.md(f"**All Quantified Splicing Events in `{sel_gid}` ({g_events.height})**"))
            coupling_blocks.append(mo.ui.table(g_events, selection=None))

    tab_coupling = mo.vstack(coupling_blocks)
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
                label=f"Download Filtered Splicing Events CSV ({filtered_diff.height:,} rows)",
            )
        )
    if df_coupled is not None and df_coupled.height > 0:
        sig_genes = df_coupled.filter(pl.col("Mechanism_Tag") != "Background")
        if sig_genes.height > 0:
            downloads.append(
                mo.download(
                    data=sig_genes.write_csv().encode("utf-8"),
                    filename="langur_coupled_genes.csv",
                    mimetype="text/csv",
                    label=f"Download Coupled Genes CSV ({sig_genes.height:,} genes)",
                )
            )
            top_syms = "\n".join(
                sig_genes["Gene_Name"].drop_nulls().unique(maintain_order=True).to_list()
            )
            if top_syms:
                downloads.append(
                    mo.download(
                        data=top_syms.encode("utf-8"),
                        filename="langur_significant_gene_symbols.txt",
                        mimetype="text/plain",
                        label="Download Significant Gene Symbols (.txt)",
                    )
                )
    if filtered_dge is not None and filtered_dge.height > 0:
        downloads.append(
            mo.download(
                data=filtered_dge.write_csv().encode("utf-8"),
                filename="langur_filtered_dge.csv",
                mimetype="text/csv",
                label=f"Download Filtered DGE CSV ({filtered_dge.height:,} rows)",
            )
        )

    starter_code = """```python
# Starter pathway enrichment snippet (e.g. with gseapy / Enrichr):
# import gseapy as gp
# genes = df_coupled.filter(pl.col("Mechanism_Tag") == "Poison_Exon_NMD_Down")["Gene_Name"].to_list()
# enr = gp.enrichr(gene_list=genes, gene_sets=["GO_Biological_Process_2023", "Reactome_2022"], organism="human")
# enr.results.head(15)
```"""

    tab_export = mo.vstack(
        [
            mo.md("### Export Filtered Results"),
            mo.hstack(downloads) if downloads else mo.md("No significant hits at current slider thresholds."),
            mo.md("### Follow-Up GO / Pathway Enrichment Starter"),
            mo.md(starter_code),
        ]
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
