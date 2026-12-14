---
name: langur
description: >-
  Use this skill when building splice-graph indexes (.lidx v2), discovering novel
  cryptic splice junctions and de novo poly(A) cleavage sites without STAR,
  quantifying bulk short-read RNA-seq alternative splicing (PSI), 3'-UTR
  alternative polyadenylation (APA), circular RNA, cohort library QC, or
  gene/isoform TPMs, running covariate-aware Beta-Binomial GLM differential
  splicing / APA and NB-QLF differential gene expression, annotating
  ORF/frameshift/50-nt EJC NMD-PTC consequences, or generating interactive
  Marimo multi-modal reports with Langur (`langur run`, `langur discover`,
  `langur index`, `langur inspect`, `langur quant`, `langur delta`,
  `langur annotate`, `langur report`).
---

# Langur Splice-Graph RNA-seq Workflow

Langur (`v1.6.1`) is a multithreaded, deterministic Rust engine (`run`, `index`, `inspect`, `quant`, `discover`, `delta`, `annotate`, `report`) for alignment-free Contiguous Splice Graph (CSG) splicing (including composite intronic polyadenylation `IPA`), PAS-anchored 3'-UTR alternative polyadenylation (APA, ON by default), circular RNA (`--circ`), zero-STAR novel junction / `6–36 bp` microexon / de novo PAS discovery (`langur discover`), gene/isoform expression, automatic sample/cohort & clinical/FFPE library QC (`cohort_qc.tsv`), covariate-aware differential splicing & APA (`BB-QLF`) + differential gene expression (`NB-QLF` `--dge` / `--all`), ORF/frameshift/50-nt EJC & 3'-UTR dEJC NMD annotation with `NMD_Escape` and `--dge` `Mechanism_Tag` (`langur annotate`), and zero-install PEP 723 interactive Marimo reporting (`langur report`) directly from bulk short-read FASTQ/FASTA files or stdin pipes (~0.8–1.0 GiB private heap for `quant`, ~0.2–0.3 GiB for `discover`, zero BAMs).

## Quickstart: One-Command End-to-End Pipeline (`langur run`)

For most bulk RNA-seq studies, prepare a simple sample sheet (`samples.csv`, CSV or TSV; `out_prefix` column is optional):

```csv
sample,r1,r2,batch,condition
S1,/path/to/S1_1.fastq.gz,/path/to/S1_2.fastq.gz,B1,ctrl
S2,/path/to/S2_1.fastq.gz,/path/to/S2_2.fastq.gz,B1,treated
```

Then run the full pipeline (`index` → optional `discover` + augmented `--sj` index → `quant` → `delta --all` → `annotate` → `report`) in one command:

```bash
langur run \
  --fasta genome.fa \
  --gtf annotations.gtf.gz \
  --samples samples.csv \
  --formula "~ batch + condition" \
  --test condition:treated_vs_ctrl \
  --discover \
  --pas atlas.clusters.2.0.GRCh38.bed.gz \
  -o results/study \
  -t 16
```

- Pass `-x index/my_index.lidx` to reuse an existing index (skip base `index` build).
- Omit `--discover` for annotated-only runs; when `--discover` is enabled and `--pas` is omitted, `langur run` automatically extracts de novo poly(A) cleavage sites alongside cryptic junctions and uses them directly for APA (add opt-in `--pas-merge-gtf` on shallow cohorts to fall back to GTF terminal ends on genes with 0 passing discovered PAS hits).
- Opens directly with `uvx marimo run --sandbox results/study/langur_report.py` (or `uvx marimo edit --sandbox`).

For Snakemake/Nextflow/HPC pipelines or custom stage parameters, all modular subcommands remain available below.

## Scope & Tool Selection

- **Use Langur for:** Bulk paired-end or single-end Illumina RNA-seq splicing (`CE`, `AA`, `AD`, `RI`, `AF`, `AL`, `IPA`, `TS`, `TE`, optional `BS`), dedicated PAS-anchored 3'-UTR APA (ON by default; optional `--pas` + `--pas-merge-gtf`), zero-STAR cryptic-exon, `6–36 bp` microexon & de novo PAS discovery (`langur discover` with `--pas-out` / `--min-samples`), gene/isoform TPMs, sample/cohort & clinical FFPE library QC (`cohort_qc.tsv`), multivariable differential splicing & APA (`BB-QLF`) + integrated `tximport`-style length-offset DGE (`--dge` / `--dge-only` / `--all`), ORF/NMD-PTC & `NMD_Escape` consequence annotation with `--dge` `Mechanism_Tag` (`langur annotate`), and reactive interactive reporting (`langur report`).
- **Zero-STAR & hybrid novel/cryptic splicing + de novo PAS:** Run `langur discover` directly on single or `--batch` FASTQs (~0.26–0.7 GiB heap, `97–98%` 1-bp precision vs. STAR, with `--min-frac` / `--min-sample-reads` / `--min-samples` recurrence filters and optional `--pas-out` for PolyASite-2.0 BED6+3 de novo PAS sites) to emit STAR-compatible `.sj.tsv` tables, or pass external `STAR SJ.out.tab` / `regtools` BED12 / `.jnc.gz` / BED6 / TSV tables to `langur index --sj` (`--sj-min-reads`, `--sj-min-frac`) or a coordinate-sorted `.bai` BAM to `--bam` to compile novel splice sites once into `.lidx` v2, then quantify the full cohort alignment-free.
- **Do not use for:** Single-cell RNA-seq or full-length long-read (PacBio HiFi / ONT) quantification (use Isosceles, Oarfish, or IsoQuant).

## 1. Build and Verify a `.lidx` v2 Index (Optional Zero-STAR Discovery First)

Ensure chromosome naming matches between genome FASTA and GTF (e.g., both `chr1` or both `1`). Note: `v1.5.0+` uses `.lidx` v2 (100% binary compatible across `v1.5.0`–`v1.6.1`; rebuild older v1 `.lidx` files with `langur index`).

```bash
# Standard annotation index (includes lazy selective genomic decoys by default)
langur index \
  --fasta genome.fa.gz \
  --gtf annotations.gtf.gz \
  -x index/my_index \
  -t 16

# Optional: zero-STAR cryptic-exon + de novo PAS discovery on a cohort, then rebuild index with --sj
# (Provide plain FASTA + .fai for 25x faster parallel Pass 2)
langur discover \
  -x index/my_index.lidx \
  --fasta genome.fa \
  --batch cohort.csv \
  --stranded auto \
  --min-reads 5 --min-sample-reads 3 --min-samples 2 --min-frac 0.01 \
  -o results/discovered.sj.tsv \
  --pas-out results/discovered.pas.bed \
  -t 16

langur index \
  --fasta genome.fa.gz \
  --gtf annotations.gtf.gz \
  --sj results/discovered.sj.tsv \
  --sj-min-reads 5 \
  --pas atlas.clusters.2.0.GRCh38.bed.gz \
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

`langur quant` ships with production-ready defaults: **strandedness auto-detection (`--stranded auto`)**, **5'-hexamer + 20-bin GC bias correction** (opt out with `--no-biascorrect`), and **PAS-anchored 3'-UTR APA quantification** (opt out with `--no-apa`; pass `--pas <atlas.bed.gz>` for curated PolyASite 2.0 / PolyA_DB atlases, or `--pas <discovered.pas.bed> --pas-merge-gtf` when using sparse de novo `discover --pas-out` BEDs).

### Strandness Selection

| Library Protocol | Flag |
|---|---|
| Auto-detect per library (default) | *(omit or `--stranded auto`)* |
| Reverse-stranded RF (Illumina TruSeq / dUTP; kallisto `--rf-stranded`; Salmon `-l ISR`; STAR/MAJIQ `REVERSE`) | `--stranded rf` |
| Forward-stranded FR (kallisto `--fr-stranded`; Salmon `-l ISF`) | `--stranded fr` (or `--stranded`) |
| Unstranded | `--stranded unstranded` |

Auto-detection resolves `IU`, `FR`, or `RF` deterministically per sample (bit-identical to explicit flags). Add `--circ` to quantify circular RNA back-splice junctions (`BS`).

### Single Sample vs. Multi-Sample Batch Mode (`cohort_qc.tsv`)

For cohorts, prefer `--batch` so the `.lidx` index is memory-mapped once across all samples and a cohort-wide `cohort_qc.tsv` (mapping rate, decoy rate, resolved strandness, empirical FLD mean/SD, `Decay_3p_5p`, `Median_RI_Psi`, `Inferred_Sex`, `Adapter_Pct`, `PolyG_Pct`, `Adapter_Rescued_Pct`, `Junction_Start_Entropy`, `Unique_Start_Ratio`, `Binary_CE_Frac`, `APA_Viable`, `Out_Prefix`, plus any extra metadata columns) is emitted automatically:

```bash
# Single paired-end sample (auto-strand, bias correction, and APA ON by default)
langur quant \
  -x index/my_index.lidx \
  -t 16 \
  -o results/sample1 \
  sample1_R1.fastq.gz sample1_R2.fastq.gz

# Single-end sample
langur quant \
  -x index/my_index.lidx \
  -t 16 \
  -o results/sample1 \
  sample1.fastq.gz

# Zero-disk interleaved PE streaming from stdin (e.g., piped from sracha)
sracha fastq SRR123456.sra --split interleaved --fasta -Z --no-progress -t 4 | \
  langur quant -x index/my_index.lidx -t 8 --interleaved -o results/SRR123456 -
```

**Batch manifest format** (CSV or TSV; `out_prefix` column is optional when a header starting with `sample`/`sample_id` is present — extra metadata columns such as `batch`, `donor`, `condition` carry straight into `cohort_qc.tsv`):

```csv
sample,r1,r2,batch,donor,condition
S1,/path/to/S1_1.fastq.gz,/path/to/S1_2.fastq.gz,B1,D1,ctrl
S2,/path/to/S2_1.fastq.gz,/path/to/S2_2.fastq.gz,B1,D2,treated
```

```bash
langur quant \
  -x index/my_index.lidx \
  --batch manifest.csv \
  -o results/quant \
  --pas atlas.clusters.2.0.GRCh38.bed.gz \
  -t 16
```

When `out_prefix` is omitted from the manifest, `-o <dir>` sets the output directory (`<dir>/<sample>.*` plus `<dir>/cohort_qc.tsv`; defaults to `<manifest_dir>/quant/<sample>` if `-o` is omitted). Each sample writes `<prefix>.psi.gz`, `.jnc.gz`, `.gene.tpm.gz`, `.isoform.tpm.gz`, `.map.gz`, and `.apa.gz` (unless `--no-apa`).

> **High-throughput SRA/EC2 tip (FASTA & stdin streaming):** `langur quant` ignores FASTQ quality scores (unless `--sam` is requested) and natively auto-detects FASTA (`>` vs `@`) and uncompressed streams. In `v1.6.1+`, pass `--interleaved -` (PE) or `-` (SE) to pipe uncompressed FASTA/FASTQ directly from `sracha fastq --split interleaved --fasta -Z` with zero temp files on disk and overlapped decode/quant CPU (and optionally tune output compression with `--gzip-level 0..9`, default `1` fast `zlib-ng`). For joint single-pass genomic profiling (`SNV/indel/fusion/ASE/CNV/cell-line/microbial` + `langur quant` + `novel-SJ/PAS` in one alignment pass), pipe `sracha` into `loris profile --interleaved -1 - --emit-langur-quant ... --emit-novel-sj ...`.

## 3. Multi-Modal Differential Splicing, APA & DGE (`langur delta`)

`langur delta` fits a depth-trended Beta-Binomial QLF GLM (`BB-QLF`) with Lun–Smyth exact zero-boundary $d_{\text{eff}}$, Phipson–Smyth robust moderation, condition-blind independent filtering, isolated `IPA`/`UTR` BH strata, and column-15 `Inf_Var` weighting for complex ($K_n \ge 2$) events. By default it tests canonical spliced + composite-IPA events (`CE`, `AA`, `AD`, `RI`, `AF`, `AL`, `IPA`, plus `--include-circ` for `BS`); pass `--include-utr` to include exploratory tandem UTR (`TS`/`TE`) nodes in a separate stratified EB/BH stratum.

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
  --design results/quant/cohort_qc.tsv \
  --formula "~ batch + donor + condition" \
  --test condition:treated_vs_ctrl \
  -x index/my_index.lidx \
  --all \
  -r 5 -s 2 \
  -t 16 \
  -o results/treated_vs_ctrl_adj
```

- When `--design` is `cohort_qc.tsv`, `langur delta` automatically detects `Out_Prefix` (override with `--file-col` only for custom column names) and auto-links `cohort_qc.tsv` into `<out>.manifest.json` for `langur report` (no `--qc` flag needed).
- `--test` accepts a factor name (`condition`), explicit contrast (`condition:treated_vs_ctrl`, positive `DeltaPsi` = higher in `treated`), interaction (`batch:condition` — canonical factor-order-independent matching against `~ condition * batch`), or continuous predictor (`age`). Defaults to the last term in `--formula`.
- `--all` is shorthand for `--dge --eb-posterior --gene-summary` (and automatically enables `--apa` whenever sibling `.apa.gz` files are present). Pass `-x <index.lidx>` (`< 1 ms` mmap) to resolve human-readable HGNC `Gene_Name` symbols in `.gene.diff.gz`, `.dge.diff.gz`, and `.apa.diff.gz`.
- Writes `<out>.diff.gz`, `<out>.manifest.json` (`schema_version = 1`), plus `<out>.dge.diff.gz`, `<out>.gene.diff.gz`, and `<out>.apa.diff.gz` when enabled.

## 4. ORF/NMD Consequence Annotation (`langur annotate`) & Interactive Report (`langur report`)

```bash
# Predict coding region, Frame_Effect, Delta_AA, 50-nt EJC & 3'-UTR dEJC NMD, NMD_Escape,
# and optional --dge event-level Mechanism_Tag classifications.
# Accepts <out>.manifest.json (atomically updates it) or <out>.diff.gz
langur annotate \
  -g annotations.gtf.gz \
  -f genome.fa.gz \
  -i results/treated_vs_ctrl_adj.manifest.json \
  --dge results/treated_vs_ctrl_adj.dge.diff.gz \
  -o results/treated_vs_ctrl_adj.annotated.diff.gz \
  -t 16

# Generate a self-contained PEP 723 Marimo reactive multi-modal report (zero Python setup)
langur report results/treated_vs_ctrl_adj.manifest.json \
  -o results/report.py

# Launch read-only interactive app or editable notebook
uvx marimo run --sandbox results/report.py
# uvx marimo edit --sandbox results/report.py
```

The generated notebook (`marimo>=0.14.0`, `polars`, `altair` via Narwhals — zero `pyarrow`/`pandas` dependency) provides four reactive tabs: **Overview & Cohort QC** (with reference cutoff guides, FFPE complexity/APA-viability badges, and two-way table/plot linking), **Discovery Explorer** (splicing & DGE volcanos with two-way table linking and zero-dependency inline-SVG Mini-Sashimi schematics across all 10 event types `CE`/`RI`/`AA`/`AD`/`AF`/`AL`/`IPA`/`TS`/`TE`/`BS`), **Cross-Layer Coupling** (decoupled 13-class `Mechanism_Tag` taxonomy including `Poison_Exon_NMD_Down`, `NMD_Rescue_Up`, `IPA_Truncated_Down`, `IPA_Rescue_Up`, `NMD_Discordant`, `Poison_Exon_NMD_Likely`, `NMD_Rescue_Likely`, `Protein_Isoform_Switch`, `Termini_or_Cterm_Switch`, `Complex_Coupled`, `Splicing_Only`, `DGE_Only`, `Background` + Gene Drill-Down), and **Export & Provenance** (lazy CSV and gene-symbol downloads).

## 5. Verification & Common Pitfalls

1. **Validate outputs & QC before deleting FASTQs:** Check non-empty `.psi.gz` with `gzip -t <file>.psi.gz` and review `cohort_qc.tsv` (mapping rate, `Resolved_Strand`, `Decay_3p_5p`, `Median_RI_Psi`, `Junction_Start_Entropy`, `Unique_Start_Ratio`, `Binary_CE_Frac`, `APA_Viable`, and `Inferred_Sex` for sample swaps).
2. **Canonical splicing vs. tandem UTRs / APA:** `.psi.gz` retains full Whippet schema parity (`CE`, `AA`, `AD`, `RI`, `AF`, `AL`, `IPA`, `TS`, `TE`, optional `BS`). `langur delta` tests canonical spliced + composite `IPA` events by default (skipping `TS`/`TE` due to 4.4–8.4× higher exon-body overdispersion). For 3'-UTR alternative polyadenylation, use dedicated `--apa` / `--pas` (`quant`) + `--apa` / `--all` (`delta`) rather than `--include-utr`.
3. **Never mix `.psi.gz` files across different indexes or tools** (e.g., Langur vs. legacy Whippet.jl) in a single `langur delta` run—node numbering must match and `Inf_Var` is Langur-specific.
4. **Preserve `-i <out>.manifest.json` when running `langur annotate`:** Passing the manifest (rather than bare `.diff.gz`) atomically links `.annotated.diff.gz` so `langur report` automatically unlocks NMD/PTC badges, Mini-Sashimi PTC pills, and cross-layer `Poison_Exon_NMD_Down` / `NMD_Rescue_Up` classification.
5. **macOS Bash scripting gotcha:** When wrapping `langur quant` in `#!/usr/bin/env bash` with `set -u`, expand optional flag arrays as `${STRAND_FLAGS[@]+"${STRAND_FLAGS[@]}"}` for macOS Bash 3.2 compatibility.

## Detailed Reference

For full column schemas (`.psi.gz`, `.apa.gz`, `cohort_qc.tsv`, `.diff.gz`, `.apa.diff.gz`, `.gene.diff.gz`, `.dge.diff.gz`, `.annotated.diff.gz`, `.manifest.json`, `.jnc.gz`, `.tpm.gz`), consequence/mechanism taxonomies, and CLI flags across all 8 subcommands, read [references/outputs-and-flags.md](./references/outputs-and-flags.md).
