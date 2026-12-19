---
name: langur
description: >-
  Use this skill when building splice-graph indexes (.lidx v2), discovering novel
  cryptic splice junctions, 6-36 bp microexons, and de novo poly(A) cleavage sites
  without STAR, quantifying bulk short-read RNA-seq alternative splicing (PSI),
  3'-UTR alternative polyadenylation (APA), circular RNA, gene/isoform TPMs, and
  built-in forensic sample QC (DepMap cell-line authentication, reference-free
  contamination estimation, Mycoplasma/viral/vector screening, RNA sex QC), running 4-way
  cross-assay cohort QC & sample-swap kinship, covariate-aware Beta-Binomial GLM
  differential splicing / APA and NB-QLF differential gene expression, annotating
  ORF/frameshift/50-nt EJC NMD-PTC consequences, or generating interactive Marimo
  multi-modal reports with Langur (`langur run`, `langur discover`, `langur index`,
  `langur inspect`, `langur quant`, `langur qc`, `langur cohort-qc`, `langur delta`,
  `langur annotate`, `langur report`).
---

# Langur Splice-Graph RNA-seq Workflow (`v1.8.1`)

Langur (`v1.8.1`) is a multithreaded, 100% thread-deterministic pure-Rust engine built on `genomics-rs 0.2.1` (`#![forbid(unsafe_code)]`, zero direct `memmap2`, `statrs`-free, `needletail`-free, Rust `1.87` MSRV, optional `default = ["bam"]` feature gate on `noodles` in `langur-core`, and SAMv1 BGZF writers across all `.gz` outputs). Across **10 subcommands** (`run`, `index`, `inspect`, `quant`, `discover`, `qc`, `cohort-qc`, `delta`, `annotate`, `report`), it delivers BAM-free Contiguous Splice Graph (CSG) splicing (including composite intronic polyadenylation `IPA`), PAS-anchored 3'-UTR APA (ON by default), circular RNA (`--circ`), zero-STAR novel junction / `6–36 bp` microexon / de novo PAS discovery, gene/isoform TPMs, alignment-free zero-index forensic QC (`langur qc`, ~2.4 s / ~28 MB RSS on 5M PE), built-in `quant` forensic QC + 4-way cross-assay kinship, covariate-aware `BB-QLF` / `NB-QLF` differential testing, ORF/NMD-PTC annotation, and zero-install PEP 723 Marimo reporting directly from FASTQ/FASTA files or stdin pipes (~0.8–1.0 GiB private heap for `quant`, ~0.2–0.3 GiB for `discover`, zero BAMs).

## Quickstart: One-Command End-to-End Pipeline (`langur run`)

Prepare a sample sheet (`samples.csv`, CSV or TSV; `out_prefix` column is optional):

```csv
sample,r1,r2,batch,condition
S1,/path/to/S1_1.fastq.gz,/path/to/S1_2.fastq.gz,B1,ctrl
S2,/path/to/S2_1.fastq.gz,/path/to/S2_2.fastq.gz,B1,treated
```

Run the full pipeline (`index` → optional `discover` + augmented `--sj` index → `quant` → `delta --all` → `annotate` → `report`):

```bash
langur -t 16 run \
  --fasta genome.fa \
  --gtf annotations.gtf.gz \
  --samples samples.csv \
  --formula "~ batch + condition" \
  --test condition:treated_vs_ctrl \
  --discover \
  --pas atlas.clusters.2.0.GRCh38.bed.gz \
  -o results/study
```

- Pass `-x index/my_index.lidx` to reuse an existing index (skips base `index` build).
- Omit `--discover` for annotated-only runs. When `--discover` is set and `--pas` is omitted, `langur run` automatically extracts de novo poly(A) cleavage sites alongside cryptic junctions for APA (add `--pas-merge-gtf` on shallow cohorts for GTF fallback on 0-BED genes).
- Open the report directly with `uvx marimo run --sandbox results/study/langur_report.py` (or `uvx marimo edit --sandbox`).

For Snakemake/Nextflow/HPC pipelines, forensic QC overrides (`-d/--db`, `--no-qc`), or cross-assay `cohort-qc`, use the modular subcommands below.

## Scope & Tool Selection

- **Use Langur for:** Bulk paired-end or single-end Illumina RNA-seq splicing (`CE`, `AA`, `AD`, `RI`, `AF`, `AL`, `IPA`, `TS`, `TE`, optional `BS`), PAS-anchored 3'-UTR APA (ON by default; optional `--pas` + `--pas-merge-gtf`), zero-STAR cryptic-exon / `6–36 bp` microexon / de novo PAS discovery (`langur discover`), gene/isoform TPMs, zero-setup forensic QC & clinical/FFPE library QC, 4-way cross-assay cohort kinship (`langur cohort-qc`), multivariable differential splicing/APA (`BB-QLF`) + length-offset DGE (`NB-QLF` `--dge` / `--dge-only` / `--all`), ORF/NMD-PTC & `NMD_Escape` annotation with `--dge` `Mechanism_Tag` (`langur annotate`), and interactive Marimo reports (`langur report`).
- **Zero-STAR & hybrid novel/cryptic splicing + de novo PAS:** Run `langur discover` on single or `--batch` FASTQs (`--min-reads`, `--min-sample-reads`, `--min-samples`, `--min-frac`, optional `--pas-out`) to emit STAR-compatible `.sj.tsv` + PolyASite-2.0 BED6+3 PAS sites, or pass external `STAR SJ.out.tab` / `regtools` BED12 / `.jnc.gz` / BED6 / TSV tables to `langur index --sj` (or a coordinate-sorted `.bai` BAM to `--bam`) to compile novel splice sites once into `.lidx` v2.
- **Do not use for:** Single-cell RNA-seq or full-length long-read (PacBio HiFi / ONT) quantification (use Isosceles, Oarfish, or IsoQuant).

## 1. Build and Verify a `.lidx` v2 Index (Optional Zero-STAR Discovery First)

Ensure chromosome naming matches between genome FASTA and GTF (both `chr1` or both `1`). `.lidx` v2 is 100% binary compatible across `v1.5.0`–`v1.7.6`.

```bash
# Standard annotation index (includes selective genomic decoys by default)
langur -t 16 index \
  --fasta genome.fa.gz \
  --gtf annotations.gtf.gz \
  -x index/my_index

# Optional: zero-STAR cryptic-exon + de novo PAS discovery, then rebuild index with --sj
# (Provide plain FASTA + .fai for fast parallel Pass 2)
langur -t 16 discover \
  -x index/my_index.lidx \
  --fasta genome.fa \
  --batch cohort.csv \
  --stranded auto \
  --min-reads 5 --min-sample-reads 3 --min-samples 2 --min-frac 0.01 \
  -o results/discovered.sj.tsv \
  --pas-out results/discovered.pas.bed

langur -t 16 index \
  --fasta genome.fa.gz \
  --gtf annotations.gtf.gz \
  --sj results/discovered.sj.tsv \
  --sj-min-reads 5 \
  --pas atlas.clusters.2.0.GRCh38.bed.gz \
  -x index/my_index_sj

# Optional: augment from a coordinate-sorted + indexed (.bai) BAM instead of --sj
langur -t 16 index \
  --fasta genome.fa.gz \
  --gtf annotations.gtf.gz \
  --bam discovery.sorted.bam \
  --bam-min-reads 3 \
  -x index/my_index_bam

# Verify the index (NOTE: -x / --index flag is required; not positional!)
langur inspect -x index/my_index.lidx
```

Confirm `langur inspect` reports `CRC32` OK, `decoys=true`, `jnc_seeds=true`, expected gene/transcript counts, and `0 hash collisions`.

## 2. Quantify Samples & Built-In Forensic QC (`langur quant`)

`langur quant` enables four production defaults out of the box:
1. **Strandedness auto-detection (`--stranded auto`)** — resolves `IU`, `FR`, or `RF` deterministically per sample (bit-identical to explicit flags).
2. **5'-hexamer + 20-bin GC bias correction** — opt out with `--no-biascorrect`.
3. **PAS-anchored 3'-UTR APA** — opt out with `--no-apa`; pass `--pas <atlas.bed.gz>` (and `--pas-merge-gtf` for sparse discovered BEDs).
4. **Zero-setup built-in forensic QC (`v1.7.1`)** — runs automatically with no external downloads using `genomics-qc`'s embedded `OnceLock` panel:
   - **DepMap/CCLE cell-line authentication + reference-free contamination estimation** (`2,000` GRCh38 FP SNPs × `1,067` cell lines: 1,042 DepMap + 15 workhorse incl. HeLa/HEK293T/GM12878 + 10 Ewing sarcoma lines; `<0.1%` of aligned reads enter the lookup).
   - **Unmapped-read microbial/vector screening** (`8` lab *Mycoplasma*/*Acholeplasma* species + `6` oncogenic/lab viruses + `17` PerturbAtlas CRISPR/selection vector cassettes).
   - **RNA genetic sex QC** (`XIST` + `chrY` TPMs + non-PAR `chrX` het-SNP rate).
   - **Full override / opt-out:** Pass `-d/--db <file.gann>` (also `.lann`/`.sann`) to override with the full companion annotation DB, or pass `--no-qc` to disable forensic QC completely (zero overhead, zero extra forensic files; conflicts with `-d/--db`). Note: `QuantConfig::default().enable_builtin_qc` is `false` so library callers (`loris --emit-langur-quant`) never double-run QC.

### Strandness Selection

| Library Protocol | Flag |
|---|---|
| Auto-detect per library (default) | *(omit or `--stranded auto`)* |
| Reverse-stranded RF (Illumina TruSeq / dUTP; kallisto `--rf-stranded`; Salmon `-l ISR`; STAR/MAJIQ `REVERSE`) | `--stranded rf` |
| Forward-stranded FR (kallisto `--fr-stranded`; Salmon `-l ISF`) | `--stranded fr` (or `--stranded`) |
| Unstranded | `--stranded unstranded` |

Add `--circ` to quantify circular RNA back-splice junctions (`BS`).

### Single Sample, Stdin Streaming, and `--batch` Mode

```bash
# Fast zero-index, alignment-free forensic QC on raw FASTQ/FASTA/stdin (~2.4 s / ~28 MB RSS on 5M PE)
langur qc \
  -1 sample1_R1.fastq.gz -2 sample1_R2.fastq.gz \
  -o results/sample1_qc \
  --max-reads 5000000 --assay auto --min-bq 20 -t 4
# (Supports --interleaved, -1 - for stdin, --sample-name, optional -d <.gann/.lann>; emits .qc.tsv, .fp_sites.tsv.gz, .fingerprint.tsv, .microbial.tsv)

# Single paired-end sample (auto-strand, bias correction, APA, and built-in forensic QC ON)
langur -t 16 quant \
  -x index/my_index.lidx \
  -o results/sample1 \
  sample1_R1.fastq.gz sample1_R2.fastq.gz

# Single-end sample with full companion DB override
langur -t 16 quant \
  -x index/my_index.lidx \
  -d db/human_grch38.gann \
  -o results/sample1 \
  sample1.fastq.gz

# Disable forensic QC (e.g., non-human/toy runs wanting minimal files)
langur -t 16 quant \
  -x index/my_index.lidx \
  --no-qc \
  -o results/sample1 \
  sample1_R1.fastq.gz sample1_R2.fastq.gz

# Zero-disk stdin streaming from sracha (always pass --split interleaved -Z to sracha even for SE; omit --interleaved on langur for SE)
sracha fastq SRR123456.sra --split interleaved --fasta -Z --no-progress -t 4 | \
  langur -t 8 quant -x index/my_index.lidx --interleaved -o results/SRR123456 -
```

**Batch manifest format** (CSV or TSV; `out_prefix` is optional when a header starting with `sample`/`sample_id` is present; extra metadata columns carry into `cohort_qc.tsv`):

```csv
sample,r1,r2,batch,donor,condition
S1,/path/to/S1_1.fastq.gz,/path/to/S1_2.fastq.gz,B1,D1,ctrl
S2,/path/to/S2_1.fastq.gz,/path/to/S2_2.fastq.gz,B1,D2,treated
```

```bash
langur -t 16 quant \
  -x index/my_index.lidx \
  --batch manifest.csv \
  -o results/quant \
  --pas atlas.clusters.2.0.GRCh38.bed.gz
```

In `--batch` mode, `.lidx` (and `-d/--db` if passed) is memory-mapped once across all samples. Each sample emits SAMv1 BGZF `<prefix>.psi.gz`, `.jnc.gz`, `.gene.tpm.gz`, `.isoform.tpm.gz`, `.map.gz`, `.apa.gz` (unless `--no-apa`), plus forensic QC outputs (unless `--no-qc`):
- `<prefix>.fp_sites.tsv.gz` — SAMv1 BGZF bare-chrom normalized (`1..22, X, Y, MT`) `Chrom\tPos\tGT\tVAF\tDP`.
- `<prefix>.fingerprint.tsv` — DepMap/CCLE cell-line authentication, 2-line mixture deconvolution, reference-free contamination `Contam_Alpha`, and sex QC.
- `<prefix>.microbial.tsv` — *Mycoplasma*, viral, cross-species, and 17-cassette PerturbAtlas vector calls.
- `<prefix>.qc.tsv` — deterministic 2-line horizontal QC summary starting with the 10 canonical cross-assay columns (`Sample`, `Total_Fragments`, `Mapped_Pct`, `Duplicate_Pct`, `Inferred_Sex`, `Contam_Alpha`, `Contam_Status`, `FP_Status`, `FP_TopMatch`, `Mycoplasma_Status`) followed by Langur alignment/quant metrics.

> **High-throughput SRA/EC2 tip:** `langur quant` ignores FASTQ quality scores (unless `--sam` is requested) and natively auto-detects `>` FASTA and uncompressed streams via `genomics_core::io::fastq`. Pipe `sracha fastq --split interleaved --fasta -Z` into `langur quant --interleaved -` (or `--gzip-level 0..9`, default `1`). For joint single-pass variant/fusion/ASE/CNV + Langur splicing/APA/novel-SJ/PAS profiling, use `loris profile --interleaved -1 - --emit-langur-quant ...`.

## 3. Cross-Assay Cohort QC & Sample-Swap Kinship (`langur cohort-qc`)

`langur cohort-qc` aggregates any mix of directories, sample output prefixes, `.qc.tsv` / `.fp_sites.tsv.gz` files, or manifests across **all four suite tools** (`langur` RNA-seq, `loris` RNA-seq, `spurfowl` WES/DNA, and `drongo` ATAC/CUT&RUN/ChIP/Hi-C) using harmonized CLI flags:

```bash
langur cohort-qc \
  -i results/quant other_assay_dir/ \
  -o results/study_qc \
  --kinship-min-dp 10 \
  --min-shared-sites 15
```

Writes three deterministic TSV reports:
- `<out>.cohort_qc.tsv` — unified table with the 10 canonical QC columns + `Assay` + `FP_Sites_Loaded`.
- `<out>.cohort_kinship.tsv` — all-vs-all pairwise `Shared_Sites`, `Discordant_Hom`, `Concordant_Sites`, `IBS_Rate`, KING-robust `Kinship_Phi`, and `Relationship` (`Same_Donor_or_CellLine`, `Related_or_Contaminated`, `Distinct`, `Insufficient_Overlap`).
- `<out>.cohort_swaps.tsv` — flagged identity matches / potential sample swaps with `Flag_Reason`.

## 4. Multi-Modal Differential Splicing, APA & DGE (`langur delta`)

`langur delta` fits a depth-trended Beta-Binomial QLF GLM (`BB-QLF`) with Lun–Smyth exact zero-boundary $d_{\text{eff}}$, Phipson–Smyth outlier moderation, condition-blind independent filtering, isolated `IPA`/`UTR` BH strata, and column-15 `Inf_Var` weighting for complex ($K_n \ge 2$) events. By default it tests canonical spliced + composite-IPA events (`CE`, `AA`, `AD`, `RI`, `AF`, `AL`, `IPA`, plus `--include-circ` for `BS`); pass `--include-utr` for exploratory tandem UTR (`TS`/`TE`) nodes.

```bash
# Two-group comparison (DeltaPsi = Psi_A - Psi_B)
langur -t 16 delta \
  -a treated_1.psi.gz,treated_2.psi.gz,treated_3.psi.gz \
  -b ctrl_1.psi.gz,ctrl_2.psi.gz,ctrl_3.psi.gz \
  -x index/my_index.lidx \
  --all -r 5 -s 2 \
  -o results/treated_vs_ctrl

# Covariate-aware multivariable GLM directly from cohort_qc.tsv
langur -t 16 delta \
  --design results/quant/cohort_qc.tsv \
  --formula "~ batch + donor + condition" \
  --test condition:treated_vs_ctrl \
  -x index/my_index.lidx \
  --all -r 5 -s 2 \
  -o results/treated_vs_ctrl_adj
```

- When `--design` is `cohort_qc.tsv`, `langur delta` auto-detects `Out_Prefix` (override with `--file-col`) and auto-links `cohort_qc.tsv` into `<out>.manifest.json`.
- `--test` accepts a factor (`condition`), explicit contrast (`condition:treated_vs_ctrl`), interaction (`batch:condition`), or continuous predictor (`age`); defaults to the last formula term.
- `--all` enables `--dge --eb-posterior --gene-summary` (and `--apa` automatically when sibling `.apa.gz` files exist). Pass `-x <index.lidx>` to resolve HGNC `Gene_Name` symbols.
- Writes `<out>.diff.gz`, `<out>.manifest.json`, plus `<out>.dge.diff.gz`, `<out>.gene.diff.gz`, and `<out>.apa.diff.gz` when enabled.

## 5. ORF/NMD Annotation (`langur annotate`) & Interactive Report (`langur report`)

```bash
# Predict coding region, Frame_Effect, Delta_AA, 50-nt EJC & 3'-UTR dEJC NMD, NMD_Escape,
# and optional --dge Mechanism_Tag. Passing <out>.manifest.json atomically updates it.
langur -t 16 annotate \
  -g annotations.gtf.gz \
  -f genome.fa.gz \
  -i results/treated_vs_ctrl_adj.manifest.json \
  --dge results/treated_vs_ctrl_adj.dge.diff.gz \
  -o results/treated_vs_ctrl_adj.annotated.diff.gz

# Generate a self-contained PEP 723 Marimo reactive report (zero Python setup)
langur report results/treated_vs_ctrl_adj.manifest.json -o results/report.py

# Launch read-only app or editable notebook
uvx marimo run --sandbox results/report.py
```

The generated notebook (`marimo`, `polars`, `altair` via Narwhals) provides four reactive tabs: **Overview & Cohort QC**, **Discovery Explorer** (volcanos + inline-SVG Mini-Sashimi schematics across all 10 event types), **Cross-Layer Coupling** (13-class `Mechanism_Tag` taxonomy + Gene Drill-Down), and **Export & Provenance**.

## 6. Verification & Common Pitfalls

1. **Validate outputs & forensic QC before deleting FASTQs:** Check `.psi.gz` / `.fp_sites.tsv.gz` with `gzip -t`, inspect `cohort_qc.tsv` and `*.qc.tsv` (`Mapped_Pct`, `Resolved_Strand`, `Decay_3p_5p`, `Inferred_Sex`, `Contam_Alpha`, `FP_Status`, `FP_TopMatch`, `Mycoplasma_Status`), and run `langur cohort-qc` to verify donor identity / catch swaps.
2. **Canonical splicing vs. tandem UTRs / APA:** Use dedicated APA (`--apa` / `--pas` + `delta --all`/`--apa`) for 3'-UTR shortening/lengthening rather than `--include-utr`.
3. **Never mix `.psi.gz` files across different indexes or tools** in a single `langur delta` run — node numbering must match and `Inf_Var` is Langur-specific.
4. **Pass `-i <out>.manifest.json` to `langur annotate`:** Atomically links `.annotated.diff.gz` so `langur report` unlocks NMD/PTC badges and `Mechanism_Tag` coupling.
5. **macOS Bash 3.2 scripting gotcha:** Under `set -u`, expand optional flag arrays as `${STRAND_FLAGS[@]+"${STRAND_FLAGS[@]}"}`.

## Detailed Reference

For full column schemas, consequence/mechanism taxonomies, and CLI flags across all 9 subcommands, read [references/outputs-and-flags.md](./references/outputs-and-flags.md).
