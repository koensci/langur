---
name: langur
description: >-
  Use this skill when building splice-graph indexes (.lidx), discovering novel
  cryptic splice junctions without STAR, quantifying bulk short-read RNA-seq
  alternative splicing (PSI), circular RNA, cohort library QC, or gene/isoform
  TPMs, running covariate-aware Beta-Binomial GLM differential splicing and
  NB-QLF differential gene expression, annotating ORF/frameshift/50-nt EJC
  NMD-PTC consequences, or generating interactive Marimo multi-modal reports
  with Langur (`langur discover`, `langur index`, `langur inspect`, `langur
  quant`, `langur delta`, `langur annotate`, `langur report`).
---

# Langur Splice-Graph RNA-seq Workflow

Langur (`v1.4.0`) is a multithreaded, deterministic Rust engine (`discover`, `index`, `inspect`, `quant`, `delta`, `annotate`, `report`) for alignment-free Contiguous Splice Graph (CSG) splicing, circular RNA (`--circ`), zero-STAR novel junction discovery (`langur discover`), gene/isoform expression, automatic sample/cohort library QC (`cohort_qc.tsv`), covariate-aware differential splicing (`BB-QLF`) + differential gene expression (`NB-QLF` `--dge` / `--all`), ORF/frameshift/50-nt EJC NMD-PTC biological consequence annotation (`langur annotate`), and zero-install PEP 723 interactive Marimo reporting (`langur report`) directly from bulk short-read FASTQ files (~1.1–1.9 GiB private heap, zero BAMs).

## Scope & Tool Selection

- **Use Langur for:** Bulk paired-end or single-end Illumina RNA-seq splicing (`CE`, `AA`, `AD`, `RI`, `AF`, `AL`, `TS`, `TE`, optional `BS`), zero-STAR cryptic-exon discovery (`langur discover`), gene/isoform TPMs, sample & cohort library QC (`cohort_qc.tsv`), multivariable differential splicing (`BB-QLF`) + integrated `tximport`-style length-offset DGE (`--dge` / `--dge-only` / `--all`), ORF/NMD-PTC consequence annotation (`langur annotate`), and reactive interactive reporting (`langur report`).
- **Zero-STAR & hybrid novel/cryptic splicing:** Run `langur discover` directly on single or `--batch` FASTQs (~0.7 GiB heap, `97–98%` 1-bp precision vs. STAR, with depth-invariant `--min-frac` / `--min-sample-reads`) to emit STAR-compatible `.sj.tsv` tables, or pass external `STAR SJ.out.tab` / `regtools` BED12 / `.jnc.gz` / BED6 / TSV tables to `langur index --sj` (`--sj-min-reads`, `--sj-min-frac`) or a coordinate-sorted `.bai` BAM to `--bam` to compile novel splice sites once into `.lidx`, then quantify the full cohort alignment-free.
- **Do not use for:** Single-cell RNA-seq or full-length long-read (PacBio HiFi / ONT) quantification (use Isosceles, Oarfish, or IsoQuant).

## 1. Build and Verify a `.lidx` Index (Optional Zero-STAR Discovery First)

Ensure chromosome naming matches between genome FASTA and GTF (e.g., both `chr1` or both `1`).

```bash
# Standard annotation index (includes selective genomic decoys by default)
langur index \
  --fasta genome.fa.gz \
  --gtf annotations.gtf.gz \
  -x index/my_index \
  -t 16

# Optional: zero-STAR cryptic-exon discovery on a cohort, then rebuild index with --sj
langur discover \
  -x index/my_index.lidx \
  --fasta genome.fa.gz \
  --batch cohort.csv \
  --stranded auto \
  --min-reads 5 --min-sample-reads 3 --min-frac 0.01 \
  -o results/discovered.sj.tsv \
  -t 16

langur index \
  --fasta genome.fa.gz \
  --gtf annotations.gtf.gz \
  --sj results/discovered.sj.tsv \
  --sj-min-reads 5 --sj-min-frac 0.01 \
  -x index/my_index_sj \
  -t 16

# Optional: augment from a sorted+indexed BAM instead of --sj
langur index \
  --fasta genome.fa.gz \
  --gtf annotations.gtf.gz \
  --bam discovery.sorted.bam \
  --bam-min-reads 3 \
  -x index/my_index_bam \
  -t 16

# Verify the index (NOTE: --index / -x flag is required; not positional!)
langur inspect --index index/my_index.lidx
```

Confirm `langur inspect` reports `CRC32` OK, `decoys=true`, `jnc_seeds=true`, expected gene/transcript counts, and `0 hash collisions`.

## 2. Quantify Samples & Generate Cohort QC (`langur quant`)

Always pass `--biascorrect` (unified 5'-hexamer + 20-bin GC bias) for real bulk RNA-seq.

### Strandness Selection (Critical)

| Library Protocol | Flag |
|---|---|
| Auto-detect per library (recommended when unsure) | `--stranded auto` |
| Unstranded | *(omit strand flag)* |
| Reverse-stranded RF (Illumina TruSeq / dUTP; kallisto `--rf-stranded`; Salmon `-l ISR`; STAR/MAJIQ `REVERSE`) | `--stranded-reverse` (or `--stranded rf`) |
| Forward-stranded FR (kallisto `--fr-stranded`; Salmon `-l ISF`) | `--stranded` (or `--stranded fr`) |

Pass `--stranded auto` to auto-detect `IU`, `FR`, or `RF` deterministically per sample (100% bit-identical to explicit flags); add `--circ` to quantify circular RNA back-splice junctions (`BS`).

### Single Sample vs. Multi-Sample Batch Mode (`cohort_qc.tsv`)

For cohorts, prefer `--batch` so the `.lidx` index is memory-mapped once across all samples and a cohort-wide `cohort_qc.tsv` (mapping rate, decoy rate, resolved strandness, empirical FLD mean/SD, `Decay_3p_5p`, `Median_RI_Psi`, `Inferred_Sex`, `Out_Prefix`, plus any extra metadata columns) is emitted automatically:

```bash
# Single paired-end sample
langur quant \
  -x index/my_index.lidx \
  --biascorrect \
  --stranded auto \
  -t 16 \
  -o results/sample1 \
  sample1_R1.fastq.gz sample1_R2.fastq.gz

# Single-end sample
langur quant \
  -x index/my_index.lidx \
  --biascorrect \
  -t 16 \
  -o results/sample1 \
  sample1.fastq.gz
```

**Batch manifest format** (CSV or TSV; header optional if first column is `sample` or `sample_id`; 4 base columns for paired-end, 3 for single-end; extra metadata columns such as `batch`, `donor`, `condition` carry straight into `cohort_qc.tsv`):

```csv
sample,r1,r2,out_prefix,batch,donor,condition
S1,/path/to/S1_1.fastq.gz,/path/to/S1_2.fastq.gz,/path/to/results/S1,B1,D1,ctrl
S2,/path/to/S2_1.fastq.gz,/path/to/S2_2.fastq.gz,/path/to/results/S2,B1,D2,treated
```

```bash
langur quant \
  -x index/my_index.lidx \
  --batch manifest.csv \
  --qc-out results/cohort_qc.tsv \
  --biascorrect \
  --stranded auto \
  -t 16
```

Each sample writes `<out_prefix>.psi.gz`, `.jnc.gz`, `.gene.tpm.gz`, `.isoform.tpm.gz`, and `.map.gz` (plus `<manifest_dir>/cohort_qc.tsv` or `--qc-out` in `--batch` mode).

## 3. Multi-Modal Differential Splicing & DGE (`langur delta`)

`langur delta` fits a depth-trended Beta-Binomial QLF GLM (`BB-QLF`) with Lun–Smyth exact zero-boundary $d_{\text{eff}}$, Phipson–Smyth robust moderation, condition-blind independent filtering, and column-15 `Inf_Var` weighting for complex ($K_n \ge 2$) events. By default it tests canonical spliced events (`CE`, `AA`, `AD`, `RI`, `AF`, `AL`, plus `--include-circ` for `BS`); pass `--include-utr` to include exploratory tandem UTR (`TS`/`TE`) nodes in a separate stratified EB/BH stratum.

### Two-Group Comparison (`DeltaPsi = Psi_A - Psi_B`)

```bash
langur delta \
  -a treated_1.psi.gz,treated_2.psi.gz,treated_3.psi.gz \
  -b ctrl_1.psi.gz,ctrl_2.psi.gz,ctrl_3.psi.gz \
  -x index/my_index.lidx \
  --all \
  -r 5 -s 2 \
  -t 16 \
  -o results/treated_vs_ctrl
```

### Covariate-Aware Multivariable GLM (`--design` directly from `cohort_qc.tsv`)

```bash
langur delta \
  --design results/cohort_qc.tsv \
  --file-col Out_Prefix \
  --formula "~ batch + donor + condition" \
  --test condition:treated_vs_ctrl \
  -x index/my_index.lidx \
  --qc results/cohort_qc.tsv \
  --all \
  -r 5 -s 2 \
  -t 16 \
  -o results/treated_vs_ctrl_adj
```

- `--file-col Out_Prefix` resolves `.psi.gz` (splicing) or `.gene.tpm.gz` (`--dge-only`) automatically from `cohort_qc.tsv`. You can also pass any TSV/CSV with a `file` column of `.psi.gz` paths.
- `--test` accepts a factor name (`condition`), explicit contrast (`condition:treated_vs_ctrl`, positive `DeltaPsi` = higher in `treated`), interaction (`batch:condition` — canonical factor-order-independent matching against `~ condition * batch`), or continuous predictor (`age`). Defaults to the last term in `--formula`.
- `--all` is shorthand for `--dge --eb-posterior --gene-summary`. Pass `-x <index.lidx>` (`< 1 ms` mmap) to resolve human-readable HGNC `Gene_Name` symbols in `.gene.diff.gz` and `.dge.diff.gz`.
- Writes `<out>.diff.gz`, `<out>.manifest.json` (`schema_version = 1`), plus `<out>.dge.diff.gz` and `<out>.gene.diff.gz` when enabled.

## 4. ORF/NMD Consequence Annotation (`langur annotate`) & Interactive Report (`langur report`)

```bash
# Predict coding region, Frame_Effect, Delta_AA, and 50-nt EJC NMD-PTC consequences
# Accepts <out>.manifest.json (atomically updates it) or <out>.diff.gz
langur annotate \
  -g annotations.gtf.gz \
  -f genome.fa.gz \
  -i results/treated_vs_ctrl_adj.manifest.json \
  -o results/treated_vs_ctrl_adj.annotated.diff.gz \
  -t 16

# Generate a self-contained PEP 723 Marimo reactive multi-modal report (zero Python setup)
langur report results/treated_vs_ctrl_adj.manifest.json \
  -o results/report.py

# Launch read-only interactive app or editable notebook
uvx marimo run --sandbox results/report.py
# uvx marimo edit --sandbox results/report.py
```

The generated notebook (`marimo>=0.14.0`, `polars`, `altair` via Narwhals — zero `pyarrow`/`pandas` dependency) provides four reactive tabs: **Overview & Cohort QC** (with reference cutoff guides and two-way table/plot linking), **Discovery Explorer** (splicing & DGE volcanos with two-way table linking and zero-dependency inline-SVG Mini-Sashimi schematics across all 9 event types `CE`/`RI`/`AA`/`AD`/`AF`/`AL`/`TS`/`TE`/`BS`), **Cross-Layer Coupling** (`Poison_Exon_NMD_Down`, `NMD_Rescue_Up`, `Protein_Isoform_Switch`, `Complex_Coupled`, `Splicing_Only`, `DGE_Only` + Gene Drill-Down), and **Export & Provenance** (lazy CSV and gene-symbol downloads).

## 5. Verification & Common Pitfalls

1. **Validate outputs & QC before deleting FASTQs:** Check non-empty `.psi.gz` with `gzip -t <file>.psi.gz` and review `cohort_qc.tsv` (mapping rate, `Resolved_Strand`, `Decay_3p_5p`, `Median_RI_Psi`, and `Inferred_Sex` for sample swaps).
2. **Canonical splicing vs. tandem UTRs:** `.psi.gz` retains full Whippet schema parity (`CE`, `AA`, `AD`, `RI`, `AF`, `AL`, `TS`, `TE`, optional `BS`). `langur delta` tests canonical spliced events only by default (skipping `TS`/`TE` due to 4.4–8.4× higher exon-body overdispersion); pass `--include-utr` to test `TS`/`TE` in a separate stratified EB/BH stratum, and treat `--include-utr` `TS`/`TE` calls as exploratory.
3. **Never mix `.psi.gz` files across different indexes or tools** (e.g., Langur vs. legacy Whippet.jl) in a single `langur delta` run—node numbering must match and `Inf_Var` is Langur-specific.
4. **Preserve `-i <out>.manifest.json` when running `langur annotate`:** Passing the manifest (rather than bare `.diff.gz`) atomically links `.annotated.diff.gz` so `langur report` automatically unlocks NMD/PTC badges, Mini-Sashimi PTC pills, and cross-layer `Poison_Exon_NMD_Down` / `NMD_Rescue_Up` classification.
5. **macOS Bash scripting gotcha:** When wrapping `langur quant` in `#!/usr/bin/env bash` with `set -u`, expand optional flag arrays as `${STRAND_FLAGS[@]+"${STRAND_FLAGS[@]}"}` for macOS Bash 3.2 compatibility.

## Detailed Reference

For full column schemas (`.psi.gz`, `cohort_qc.tsv`, `.diff.gz`, `.gene.diff.gz`, `.dge.diff.gz`, `.annotated.diff.gz`, `.manifest.json`, `.jnc.gz`, `.tpm.gz`), consequence/mechanism taxonomies, and advanced CLI flags across all 7 subcommands, read [references/outputs-and-flags.md](./references/outputs-and-flags.md).
