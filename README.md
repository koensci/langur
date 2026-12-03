# Langur

[![CI](https://github.com/koensci/langur/actions/workflows/ci.yml/badge.svg)](https://github.com/koensci/langur/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24615835.svg)](https://doi.org/10.5281/zenodo.24615835)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Fast, statistically calibrated Contiguous Splice Graph (CSG) quantification, alternative polyadenylation, and differential RNA processing for bulk short-read RNA-seq in Rust.**

`langur` (`discover`, `index`, `inspect`, `quant`, `delta`, `annotate`, `report`) profiles binary ($K_1$) and complex ($K_n \ge 2$) alternative splicing, circular RNA back-splicing (`--circ`), PAS-anchored 3'-UTR alternative polyadenylation (`--apa` / `--pas`), and gene/isoform expression + differential gene expression (`--dge`) directly from raw FASTQ files in ~0.8–1.8 GiB of private memory, with zero BAM files and 100% bit-for-bit determinism.

- **Zero-STAR cryptic-exon & de novo PAS discovery (`langur discover`):** Discovers unannotated canonical splice junctions (`GT-AG`, `GC-AG`, `AT-AC`, including 48 bp clips, mid-exon `AD`/`AA`, microexon 2-step jumps, `--flank-pad`, and mate rescue) AND de novo poly(A)-clip cleavage sites (`--pas-out`, PolyASite-2.0 BED6+3) directly from single or `--batch` FASTQs in `~0.26–0.7 GiB` private heap (`97.0%–97.8%` exact 1-bp precision vs. STAR, `2.19×` faster in `v1.5.0` via validated `.fai` seeking & `NO_CLIP` batching), with depth-invariant `--min-frac`, `--min-sample-reads`, and `--min-samples` recurrence filtering.
- **Instant memory-mapped index (`.lidx` v2, `< 1 ms` load):** Combines canonical minimizers, annotated junction-bridge seeds, decoupled lazy genomic decoys, precomputed `AnnoJunctionsByDst`/`NodeTxMask`, per-section `CRC32`, and optional `--sj` (`langur discover`, `STAR SJ.out.tab`, `regtools` BED12, `.jnc.gz`, BED6, TSV) or `--bam` augmentation into a compact `~1.0 GB` GRCh38 index.
- **High-throughput gapped, strand-aware spliced & circular alignment (`2.38×` faster in `v1.5.0`):** Pairs single-pass SWAR ungapped matching, single-exon exact fast paths, and bit-parallel indel pre-screening with in-place banded Gotoh recovery, paired-end mate rescue, 1-SNP splice-boundary tolerance, strict-inequality pseudogene filtering, in-process `zlib-ng` gzip streaming, automatic strandness detection (`--stranded auto` for IU/FR/RF), and strand-exact circular RNA back-splicing (`--circ`).
- **Joint expression, local splicing, PAS-anchored APA & cohort QC (`quant`):** Uses parallel connected-component variational Bayes EM with 5'-hexamer and GC bias correction (`--biascorrect`), unbiased 3–27 bp microexon scoring, two-block data-augmented Gibbs inferential variance (`Inf_Var`) at complex splice hubs, dedicated CSG terminal-3'-UTR segment EM for Alternative Polyadenylation (`--apa` / `--pas <BED>`, internal-priming masking, D3 dead-tail trimming, `.apa.gz`), and automatic `--batch` library QC (`cohort_qc.tsv`: mapping/decoy rates, Wave-0 strandness, empirical FLD, `Decay_3p_5p`, `Median_RI_Psi`, and `Inferred_Sex`).
- **Calibrated differential splicing, APA & DGE (`delta`):** Fits covariate-aware Beta-Binomial GLMs (`BB-QLF` with Lun–Smyth exact zero-boundary $d_{\text{eff}}$, Phipson–Smyth robust moderation, canonical order-independent interaction matching, condition-blind independent filtering, `--eb-posterior`, `--gene-summary`, `--include-circ`, and opt-in `--include-utr`), differential APA (`--apa` / `--apa-only`, `<out>.apa.diff.gz`), and `tximport`-style length-offset Negative-Binomial QLF differential gene expression (`--dge` / `--dge-only`, matching `edgeR::glmQLFTest`), unified via `--all`, `-x <index.lidx>` HGNC `Gene_Name` lookup, and a deterministic `<out>.manifest.json`.
- **ORF, frameshift & 50-nt EJC NMD annotation (`annotate`):** Predicts coding region (`5UTR`/`CDS`/`3UTR`/`ncRNA`), reading-frame impact, `Delta_AA`, and 50-nt exon-junction-complex NMD-triggering PTCs (`NMD_on_Inclusion`, `NMD_on_Exclusion`, `PTC_Both`, `In-frame_CDS`, `Frameshift_NoNMD`, `Start_or_Stop_Altered`, `UTR_Only`, `Non-coding`, `Circular_RNA`) for both annotated events and novel cryptic exons in ~5 s at `< 500 MB` RAM.
- **Zero-install reactive multi-modal report (`report`):** Emits a self-contained PEP 723 Marimo workbook (`uvx marimo run --sandbox report.py`, `marimo>=0.14.0`, Polars, Altair—zero `pyarrow`/`pandas` required) with Cohort QC reference guides, volcano/table two-way linking, inline-SVG Mini-Sashimi schematics across all 9 event types (`CE`/`RI`/`AA`/`AD`/`AF`/`AL`/`TS`/`TE`/`BS`), interactive 3'-UTR APA explorer, cross-layer splicing × DGE × NMD mechanism coupling, and lazy CSV/gene-symbol exports.

For full algorithmic details, mathematical derivations, and complete benchmark tables, see **[docs/WHITEPAPER.md](docs/WHITEPAPER.md)**.

---

## Build & Test

Requires Rust Edition 2021 (`cargo >= 1.75`). Built-in `zlib-ng` streams `.fq.gz` directly in-process with zero external runtime dependencies.

```bash
# Recommended: enable host-native CPU optimizations (Apple Silicon arm64 or x86_64 AVX2)
RUSTFLAGS="-C target-cpu=native" cargo build --release
cargo test --workspace   # 146 unit, integration & adversarial stress tests
./target/release/langur --help
```

---

## Quick Start

### 1. Build & Inspect Index (`.lidx`)

```bash
langur -t 16 index \
  --fasta Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz \
  --gtf Homo_sapiens.GRCh38.gtf.gz \
  -x human_grch38
# Optional novel/cryptic splice sites without BAMs: add --sj cohort_SJ.out.tab --sj-min-reads 5
# (or from aligned BAMs: add --bam cohort_merged.bam --bam-min-reads 3)
# Writes human_grch38.{lidx,exons.tsv.gz,paths.tsv.gz}

langur inspect -x human_grch38.lidx
```

### 2. Quantify Single Sample or Cohort (`--batch`, Optional `--apa`/`--pas` & `cohort_qc.tsv`)

```bash
# Single sample (auto-detects IU/FR/RF with --stranded auto; add --apa or --pas PolyASite2.0.bed.gz for 3'-UTR APA)
langur -t 16 quant sample1_R1.fq.gz sample1_R2.fq.gz \
  -x human_grch38.lidx --stranded auto --biascorrect --apa -o results/sample1
# Writes results/sample1.{psi,gene.tpm,isoform.tpm,jnc,map,apa}.gz

# Cohort --batch mode (maps .lidx once via mmap; writes <manifest_dir>/cohort_qc.tsv automatically)
langur -t 16 quant --batch cohort.csv -x human_grch38.lidx \
  --stranded auto --biascorrect --pas atlas.clusters.2.0.GRCh38.bed.gz \
  --qc-out results/cohort_qc.tsv
```

<details>
<summary><b>Example <code>cohort.csv</code> (extra columns carry into <code>cohort_qc.tsv</code>) &amp; <code>design.tsv</code></b></summary>

```csv
sample,r1,r2,out_prefix,batch,donor,condition
S1,fastq/S1_1.fq.gz,fastq/S1_2.fq.gz,results/S1,B1,D1,ctrl
S2,fastq/S2_1.fq.gz,fastq/S2_2.fq.gz,results/S2,B1,D2,ctrl
S3,fastq/S3_1.fq.gz,fastq/S3_2.fq.gz,results/S3,B2,D3,ctrl
S4,fastq/S4_1.fq.gz,fastq/S4_2.fq.gz,results/S4,B1,D1,treated
S5,fastq/S5_1.fq.gz,fastq/S5_2.fq.gz,results/S5,B1,D2,treated
S6,fastq/S6_1.fq.gz,fastq/S6_2.fq.gz,results/S6,B2,D3,treated
```

```tsv
file	batch	donor	condition
S1.psi.gz	B1	D1	ctrl
S2.psi.gz	B1	D2	ctrl
S3.psi.gz	B2	D3	ctrl
S4.psi.gz	B1	D1	treated
S5.psi.gz	B1	D2	treated
S6.psi.gz	B2	D3	treated
```

</details>

### 3. Multi-Modal Differential Splicing, APA & DGE (`delta`)

```bash
# Two-group comparison (DeltaPsi = Psi_A - Psi_B; --all enables --dge --eb-posterior --gene-summary + --apa if .apa.gz exist)
langur -t 16 delta \
  -a S1.psi.gz,S2.psi.gz,S3.psi.gz \
  -b S4.psi.gz,S5.psi.gz,S6.psi.gz \
  -x human_grch38.lidx --all \
  -d results/ -r 5 -s 2 -o results/treated_vs_ctrl

# Covariate-adjusted GLM directly from cohort_qc.tsv
langur -t 16 delta \
  --design results/cohort_qc.tsv --file-col Out_Prefix \
  --formula "~ batch + donor + condition" \
  --test condition:treated_vs_ctrl \
  -x human_grch38.lidx --qc results/cohort_qc.tsv --all \
  -r 5 -s 2 -o results/treated_vs_ctrl_adjusted
# Writes .diff.gz, .gene.diff.gz, .dge.diff.gz, .apa.diff.gz (when .apa.gz exist), and .manifest.json
```

### 4. Annotate ORF/NMD Consequences & Launch Interactive Report (`annotate` & `report`)

```bash
# Predict coding impact, Delta_AA, and 50-nt EJC NMD-PTC consequences (atomically updates .manifest.json)
langur -t 16 annotate \
  -g Homo_sapiens.GRCh38.gtf.gz \
  -f Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz \
  -i results/treated_vs_ctrl_adjusted.manifest.json \
  -o results/treated_vs_ctrl_adjusted.annotated.diff.gz

# Generate a self-contained PEP 723 Marimo reactive workbook and open with zero Python setup
langur report results/treated_vs_ctrl_adjusted.manifest.json \
  -o results/report.py
uvx marimo run --sandbox results/report.py      # read-only interactive app (or `edit` for notebook mode)
```

---

## Benchmark Highlights

All full-human GRCh38 benchmarks (GENCODE v38 basic, 60,649 genes) were run on a 16-core Apple M4 Max (64 GB RAM; 16 threads for multithreaded tools; disk sizes in decimal GB, $1\text{ GB} = 10^9$ bytes) and independently verified on Linux `x86_64` (AWS `m7i.4xlarge`, Intel Xeon Platinum 8488C, 8 physical cores / 16 vCPUs, 61 GiB RAM, `gp3` EBS, with legacy `Whippet.jl` executing natively on `x86_64` without Rosetta 2). Exact software versions and full commands are documented in [docs/WHITEPAPER.md](docs/WHITEPAPER.md).

### 1. Real Human Long-Read Validation (LRGASP WTC11, 6-Way)

Evaluated on real human WTC11 paired-end RNA-seq (ENCODE `ENCSR673UKZ` Rep 1, 91.6M reads, `--biascorrect`) against pooled 3-replicate matched PacBio HiFi Iso-Seq alignments (ENCODE `ENCSR507JOF`; PSI accuracy reported as `r / ρ / MAE`):

| Metric (GRCh38 / WTC11) | **Langur** *(16T)* | `Whippet2-turbo` *(16T)* | `Whippet.jl` *(1T)* | `Salmon 2 + SUPPA2` *(16T)* | `STAR + MAJIQ v3` *(16T)* | `STAR + rMATS-turbo` *(16T)* |
|---|---:|---:|---:|---:|---:|---:|
| **Index time / disk** *(M4 Max)* | **14.8 s / 1.06 GB** | 28.6 s / 0.69 GB | 753.8 s / 0.63 GB | 110.8 s / 8.51 GB | 700.7 s / 29.5 GB | 683.1 s / 29.5 GB |
| **End-to-end time / RAM** *(M4 Max)* | **72.7 s / 1.35 GB** | 82.3 s / 9.10 GB | 1,467.4 s / 7.00 GB | 190.5 s / 12.24 GB | 370.9 s¹ / 31.64 GB *(+5.1 GB BAM)* | 526.1 s / 31.64 GB *(+5.1 GB BAM)* |
| **Index time** *(Linux `x86_64`)* | **29.2 s** | 60.6 s | 1,101.5 s *(native)* | 325.3 s | 1,184.8 s | 1,167.3 s |
| **End-to-end time / RAM** *(Linux `x86_64`)*³ | **153.1 s** *(162.1 s cold)* · **1.49 GB** `RssAnon` *(2.60 GB RSS)* | 216.5 s · 9.36 GB | 1,903.9 s *(native)* · 6.65 GB | 377.6 s · 9.12 GB | 628.5 s · 32.29 GB *(+4.7 GB BAM)* | 746.7 s · 32.29 GB *(+4.7 GB BAM)* |
| **Mapped pairs** *(of 45.78M)* | **30.00M (65.5%)** | 24.70M (53.9%) | 24.70M (53.9%) | **30.44M (66.5%)** | 30.55M (66.7%) uniq. + 1.87M multi | 30.55M (66.7%) uniq. + 1.87M multi |
| **3-way CSG non-constitutive** (`n = 13,359`, 6 event types) | **0.9338 / 0.8715 / 0.0789** | 0.9316 / 0.8689 / 0.0821 | 0.9064 / 0.8473 / 0.1023 | — | *(LSV junctions + IR; no TPMs)* | *(no `AF`/`AL`/`TS`/`TE` or TPMs)* |
| **6-way shared non-constitutive** (`n = 3,672`) | **0.9568 / 0.9402 / 0.0653** | 0.9518 / 0.9350 / 0.0697 | 0.9188 / 0.9052 / 0.0966 | 0.6980 / 0.6802 / 0.1694 | 0.8924 / 0.8755 / 0.0948 | 0.9186 / 0.8876 / 0.0854 *(`JC`)* |
| **6-way binary (`K0/K1`, `n = 1,635`)** | **0.9540 / 0.9365 / 0.0693** | 0.9492 / 0.9330 / 0.0734 | 0.9198 / 0.9064 / 0.0976 | 0.7403 / 0.7297 / 0.1560 | 0.9431 / 0.9259 / 0.0718 | 0.9499 / 0.9266 / 0.0719 *(`JC`)* |
| **6-way complex (`K_n ≥ 2`, `n = 2,037`)** | **0.9604 / 0.9445 / 0.0621** | 0.9551 / 0.9376 / 0.0668 | 0.9181 / 0.9039 / 0.0958 | 0.6643 / 0.6390 / 0.1802 | 0.8569 / 0.8379 / 0.1133 | 0.8940 / 0.8549 / 0.0963 *(`JC`)* |
| **MAJIQ v3 native SJ LSVs** (`n = 12,899`)² | **0.9602 / 0.9445 / 0.0645** *(`.jnc`)* | 0.9458 / 0.9289 / 0.0747 *(`.jnc`)* | — | — | **0.9603 / 0.9455 / 0.0632** | — |
| **Gene / Isoform MedARD vs. `Salmon 2`** (`TPM ≥ 1`) | **0.0410 / 0.0678** *(3.2× / 2.1× closer)* | 0.1305 / 0.1399 | 0.1402 / 0.1557 | *(reference)* | *(no TPM output)* | *(no TPM output)* |

*¹ `STAR + MAJIQ v3`: `357.0 s` STAR + `13.9 s` MAJIQ v3 on M4 Max (`599.2 s` STAR + `4.9 s` index + `24.4 s` MAJIQ v3 on Linux `x86_64`). ² Evaluated on MAJIQ v3's own 6,194 non-constitutive annotated splice-junction LSVs (12,899 connections, including 4,343 complex `K ≥ 3`). On SUPPA2's exact binary PacBio truth (`n = 2,339`), Langur cuts MAE by 53% (`0.0734` vs. `0.1563`). ³ On Linux `x86_64`, dropping OS page caches (`drop_caches`) before Langur adds only `9.0 s` (`162.1 s` cold vs. `153.1 s` warm `mmap`); native `x86_64` legacy `Whippet.jl` is actually slower than under Rosetta 2 on M4 Max (`31m 44s` vs. `25m 02s`), making Langur `12.4×` faster on quant and `37.8×` faster on indexing natively on 8 Xeon cores.*

### 2. Real Human Cohort Scaling, Null Calibration & Multivariable Adjustment (Geuvadis, 14 & 100 Donors)

Evaluated on 14 human LCL donors (`ERP001942`, 706.9M reads, imbalanced across two sequencing centers `UNIGE` and `ICMB`) across all 10 exact 3v3 same-condition null splits and multivariable batch adjustment (`~ center + sex`), alongside genome-aligned `STAR + MAJIQ v3`, `STAR + LeafCutter v0.2.9`, and `STAR + rMATS-turbo v4.3.0` on Linux `x86_64`:

| Metric (Geuvadis 14-Donor Cohort) | **Langur** *(16T)* | `Whippet2-turbo` *(16T)* | `STAR + MAJIQ v3` *(16T)* | `STAR + LeafCutter` *(16T)* | `STAR + rMATS-turbo` *(16T)* | Legacy `Whippet.jl` *(1T)*¹ |
|---|---:|---:|---:|---:|---:|---:|
| **14-sample quant / align** | **5m 47s** *(M4)* / **11m 34s** *(`x86_64`)* · **1.39–1.76 GB** | 7m 09s *(M4)* · 9.88 GB | ~55 min *(`x86_64`)* · 32.1 GB | ~61 min *(`x86_64`)* · 32.1 GB | ~54 min *(`x86_64`)* · 32.1 GB | 3h 06m serial · 6.30 GB |
| **10 null splits — mean / med FPs** (`FDR ≤ 0.05`) | **0.0 / 0.0** (`0/10` splits; `1.2` w/ `--include-utr`) | 0.8 / 0.0 *(0.3 sp.)* | **0.0 / 0.0** *(`heterogen`)* | **7.4 / 3.0** *(max 38)* | **199.1 / 205.0** *(154.9 `\|ΔΨ\|≥0.1`)* | **1,508.9 / 1,402.0** *(92% `TS`/`TE`)* |
| **10 null splits — FPR `@p≤0.05` / `@p≤0.01`** | **1.35% / 0.05%** *(non-const. sp.)* · **0.35% / 0.01%** *(all sp.)* | 1.44% / 0.22% | 2.97% / 0.52% *(junc)* · 4.61% / 0.85% *(LSV)* | **8.53% / 2.38%** *(1.7–2.4× inflated)* | 4.85% / **2.20%** *(2.2× inflated)* | 1.11% *(call rate; 120.1 sp. FPs)* |
| **14-sample `~ center + sex` (`FDR ≤ 0.05` auto. / `chrX/Y` `@p≤0.01`)** | **`0` auto.** (`7` `chrX/Y` sp.) · **3.6 s**, `134 MB` | `0` auto. sp. (`6` `chrX/Y`) · 46.5 s | `3` auto. LSVs (`16` `chrX/Y`, `MOCCASIN`) | `4` auto. clusters (`6` `chrX/Y`) | **`91` auto. (`15` center leaks; no GLM)** | 88 auto. (`0` `chrX/Y` sp.; no GLM) |

*¹ Legacy `Whippet.jl` crashed on raw SRA FASTQ headers and required line-3 header stripping; `Whippet2-turbo` and `Langur` parse raw SRA FASTQs natively.*

**100-Donor Multi-Center Cohort Scaling (`ERP001942`, 5.211 billion reads, 7 centers, 5 populations, `51F / 49M`):**
- **Quantification (`AWS m7i.4xlarge`, 8 cores / 16 vCPUs, 5 × 20-donor `--batch`):** All **100 donors** (`2.605B` pairs, **87.7%** mapped) completed in **89.5 min (1.49 h; 53.7 s/donor)** at a completely flat **1.73 GB `RssAnon`** (`2.87 GB` Max RSS) and **1.68 GB** total `.psi.gz` disk output with **zero BAM files**.
- **Multivariable `langur delta` (`~ center + pop + sex`, 12–13 parameters, `35.5 s` / `0.44 GB` default on M4 Max; `65–78 s` / `507 MB` `RssAnon` w/ `--include-utr`):** Across 10 stratified `50v50` nulls, interior polymorphic spliced events achieved **exact nominal asymptotic calibration (`4.53%` at $p \le 0.05$, `0.90%` at $p \le 0.01$, `0.40` mean FPs; `1.00` mean FP across all spliced events at `FDR ≤ 0.05, |ΔΨ| ≥ 0.05`)**. On real biological contrasts, default `langur delta` sex (`51F vs 49M`) recovered **2/2 (100%) `chrX` spliced hits** (*MSL3*, `0` autosomal FPs across `131,235` events), ancestry (`Yoruba vs. Utah`) identified **156 canonical spliced events across 133 genes** (`113` with $|\Delta\Psi| \ge 0.05$), and sequencing center (`ICMB vs. UNIGE`, `--include-utr`) flagged `54` spliced plus `1,479` `TS`/`TE` batch calls (`96.5%` UTRs).

### 3. Real Reverse-Stranded PTBP1 Knockdown & eCLIP Validation (ENCODE K562, 5-Way)

Evaluated on RF-stranded ENCODE `PTBP1` shRNA knockdown vs. control in K562 (`ENCSR527IVX` vs. `ENCSR129RWD`, 2 vs. 2 replicates, 255.3M reads) using orthogonal **ENCODE K562 `PTBP1` eCLIP peaks** (`ENCFF907HNN`) and upstream CU-rich tetramer enrichment:

| Pipeline (`PTBP1` KD, 2 vs. 2) | End-to-End Time | Peak Quant RAM / Disk | Default `ΔΨ>0` CU Motif *(Fold)* | Top-100 CU Motif *(Fold)* | Top-100 eCLIP Up / Flank² | Top-100 Consensus (`n=55`) | `MAP4K4` 9 bp / `PTBP2` ex10 |
|---|---:|---:|---:|---:|---:|---:|---|
| **`Langur`** (`--stranded-reverse`, `114` sp. / `0` UTR) | **3m 17s** | **1.35 GB / 1.1 GB (0 BAM)** | **5.42 (2.11×)** | **4.53 (1.77×)** | **6.0% / 8.0%** | **53/55 (96.4%)** | **`#1` (`+0.74`) / `#30` (`+0.71`)** |
| `Whippet2-turbo` *(unstranded¹)* | 4m 06s | 8.80 GB / 0.7 GB (0 BAM) | 5.66 (2.21×) | 4.62 (1.81×) | 6.0% / 7.0% | 53/55 (96.4%) | `#2` / `#38` *(201 phantom genes)* |
| `STAR + MAJIQ v3` (`REVERSE`) | 23m 11s | 31.64 GB / 45.6 GB | 4.37 (1.74×) | 4.21 (1.68×) | 5.0% / 7.0% | 48/55 (87.3%) | `#9` (`+0.71`) / *filtered³* |
| `STAR + rMATS-turbo` (`fr-first`) | 24m 56s | 31.64 GB / 45.6 GB | 3.55 (1.39×) | 4.24 (1.66×) | 5.0% / 10.0% | 45/55 (81.8%) | `#7` (`+0.76`) / `#92` (`+0.68`) |
| `Salmon 2 + SUPPA2` (`-l ISR`) | 6m 44s | 12.13 GB / 8.5 GB (0 BAM) | 3.28 (1.22×) | 2.78 (1.04× ns) | 1.0% / 3.0% ns | 3/55 (5.5%) | `#272` (`+0.37`) / *missed* |

*¹ `Whippet2-turbo` lacks `--stranded-reverse`, losing 12.2M pairs and creating 201 phantom antisense-bleed genes; Langur's `--stranded-reverse` separates correct vs. wrong strand 18.7-fold. ² Background upstream eCLIP overlap is 0.3% (CSG), 0.6% (MAJIQ LSVs), and 0.4% (rMATS/SUPPA2); CU-motif background is ~2.55/100 bp across all tools. ³ `MAJIQ v3` filtered `PTBP2` exon 10 because NMD reduced control reads below its 10-read threshold; `MAJIQ heterogen` (designed for larger cohorts) called 0 events at `BH FDR ≤ 0.05` on this 2-versus-2 design.*

### 4. Dedicated 3'-UTR Alternative Polyadenylation (ENCODE K562 `CPSF6` KD, 5-Way)

Evaluated on ENCODE K562 `CPSF6` shRNA knockdown vs. control (`4` libraries = `140.5M` PE pairs, M4 Max 16T; `CPSF6` depletion triggers global 3'-UTR shortening) against orthogonal **K562 `CPSF6` eCLIP IDR peaks** (`ENCFF635NZZ`) and 4-tool consensus shortening targets (`n = 34`):

| Pipeline (`CPSF6` KD, 2 vs. 2) | End-to-End Time | Peak RAM (Footprint) | FDR ≤ 0.05 Calls (`% Short`) | eCLIP 3'-UTR OR (`p`) | Top-100 `% Short` / eCLIP OR | Shared-5 Top-300 Consensus (`≥1` other) | Strong 4-Tool Recall (`n=34`) |
|---|---:|---:|---:|---:|---|---:|---:|
| **`Langur` (`--pas` PolyASite 2.0)** | **85.0 s** | **0.86 GB** *(0 BAM)* | **942 (91.8%)** | **2.66 (`1.9e-7`)** | **99.0% / 4.30 (`5.1e-4`)** | **86.3%** *(259/300)* | **33/34 (97.1%)** |
| **`Langur` (`--apa` GTF-only)** | **80.6 s** | **0.89 GB** *(0 BAM)* | 695 (89.6%) | **3.39 (`9.2e-7`)** | **100.0% / 4.69 (`6.9e-4`)** | — | — |
| `QAPA` *(Salmon + `qapa quant`)* | 137.5 s | 0.91 GB *(0 BAM)* | 44 *(56 EB; 80.4%)* | 0.00 *(n.s.)* | 84.0% / 0.95 *(n.s.)* | 56.3% | — |
| `LABRAT` *(Salmon + `calcpsi`)* | 272.0 s | 12.19 GB *(0 BAM)* | 1,534 (74.5%) | 2.30 (`5.3e-6`) | 80.0% / 3.19 (`1.6e-2`) | 69.0% | — |
| `STAR + APAlyzer` | 1,115.9 s | 31.64 GB *(+BAM)* | 0 *(130 EB; 93.1%)* | 2.55 (`1.9e-2`) | 94.0% / 2.44 (`4.6e-2`) | 78.3% | — |
| `STAR + DaPars2` | 1,493.8 s | 31.64 GB *(+BAM)* | 161 (75.8%) | *(0 EB)* | 90.0% / 1.79 *(n.s.)* | 72.3% | — |

### Additional Production Checks & `v1.5.0` Engine Speedups
- **Bit-exact `v1.5.0` engine acceleration (3M PE WTC11, M4 Max 16T):** `langur quant` runs **`2.38×` faster** (`4.913 s → 2.066 s`, `-16.0%` peak footprint `872 → 733 MB`, `vbem` `5×` faster) and `langur discover` (SJ + `--pas-out`) runs **`2.19×` faster** (`3.927 s → 1.796 s`, `pass2` `25×` faster `1.75 s → 0.07 s`, `3.86×` lower peak footprint `1,008 → 261 MB`), both with **0 bitwise mismatches** vs. baseline.
- **3–27 bp microexons:** Unbiased across standard microexons (`90/90` captured, `-0.0024` mean bias under boundary SNPs) and 7–33× cleaner than `Whippet2-turbo` / 3.4–5.0× cleaner than `STAR + rMATS-turbo` on adversarial competing `AD`/`AA` loci.
- **Hybrid *de novo* BAM augmentation (`index --bam`):** Augmenting GRCh38 with WTC11 PacBio Rep 1 (`--bam-min-reads 3 --bam-both-novel`, `180 s`, `1.45 GB` index) lifted held-out PacBio Reps 2+3 *de novo* intron recovery **3.7×** (`14.9% → 55.9%`) and *de novo* anchor $\Psi$ concordance to **`r = 0.872` (`MAE = 0.074`)** alignment-free at `1.42 GB` RAM.
- **Single-end & trimmed FASTQs:** Single-end WTC11 (`45.8M` reads) finishes in `76.8 s` at `0.97 GB` RAM (`r = 0.9234` vs. PacBio); variable-length `10–100 bp` trimmed FASTQs run with zero numerical failures.
- **Cross-platform CI & memory safety:** Verified on Linux (`x86_64`) and macOS (`arm64`) with **`146/146` workspace tests** (including adversarial, CLI, SWAR-vs-fallback differential fuzzing, APA EM/FLD/BB-QLF suites, and `5` `proptest` property suites verified at `PROPTEST_CASES=1000` across `5,000` randomized cases), zero Clippy warnings (`-D warnings`), and compiler-enforced `#![forbid(unsafe_code)]` (`langur-cli`) / `#![deny(unsafe_code)]` (`langur-core`, single read-only `Mmap::map`).

---

## AI Agent Skill (Claude, Codex, Gemini)

This repository includes a portable Agent Skill at [`.agents/skills/langur/`](.agents/skills/langur/SKILL.md) (exact CLI flags, strandness rules, `--batch` manifests, `--design` GLM formulas, and output schemas) compatible with Claude Code, OpenAI Codex, Gemini CLI / Antigravity, and Cursor:

```bash
# Auto-discovered inside this repo by Antigravity / Gemini, Codex, and Cursor.
# To install globally across all projects:
mkdir -p ~/.agents/skills ~/.claude/skills ~/.gemini/config/skills
ln -s "$(pwd)/.agents/skills/langur" ~/.agents/skills/langur
ln -s "$(pwd)/.agents/skills/langur" ~/.claude/skills/langur
ln -s "$(pwd)/.agents/skills/langur" ~/.gemini/config/skills/langur
```

---

## Attribution, Citation & License

- **Credit & Lineage:** Independent Rust re-architecture building on the Contiguous Splice Graph representation and event taxonomy pioneered by **Tim Sterne-Weiler** and colleagues in **Whippet** (*Molecular Cell*, 2018), alongside independent implementations of published statistical methods from Salmon, edgeR, DESeq2, and MAJIQ. For a modernized Julia 1.9 Whippet2 implementation (which requires a Julia 1.9 `.jls` index rather than legacy Whippet v1.6 `.jls` files), see **[Whippet2-turbo](https://github.com/koensci/Whippet2.jl)** ([DOI: 10.5281/zenodo.24519354](https://doi.org/10.5281/zenodo.24519354)).
- **AI-Assisted Development:** Developed with AI-assisted design, coding, and debugging (**Google Gemini via Google Antigravity**), with software behavior validated empirically via automated unit and parity tests and orthogonal long-read, eCLIP, and real-cohort benchmarks.
- **Archive / Citation:** *Langur* (`v1.5.0`), Zenodo: https://doi.org/10.5281/zenodo.24615835.
- **License:** MIT — see [LICENSE](LICENSE).
