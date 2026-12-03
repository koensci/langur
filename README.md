# Langur

[![CI](https://github.com/koensci/langur/actions/workflows/ci.yml/badge.svg)](https://github.com/koensci/langur/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24615835.svg)](https://doi.org/10.5281/zenodo.24615835)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Fast, statistically calibrated RNA splicing, alternative polyadenylation, and differential RNA processing directly from FASTQ files — in Rust, with zero BAMs and ~1 GB RAM.**

`langur` quantifies binary and complex alternative splicing, cryptic exons, PAS-anchored 3'-UTR alternative polyadenylation (APA), circular RNAs, gene/isoform TPMs, library QC, and ORF/NMD consequences from raw `.fq.gz` files with **100% bit-for-bit determinism**.

### Why Langur?

- **One command, start to interactive report:** `langur run` orchestrates indexing, optional cryptic-exon/PAS discovery, cohort quantification, covariate-aware differential testing, NMD annotation, and a zero-install Marimo workbook.
- **Laptop-scale speed & memory:** Indexes GRCh38 in **9.5 s** (`1.04 GB`, `< 1 ms` `mmap` load) and quantifies 91.6M human reads (splicing + APA + TPMs + QC) in **26.7 s at 0.95 GB RAM** — **14–20× faster** and **33× lighter** than STAR-based pipelines.
- **Zero-STAR discovery:** `langur discover` detects unannotated cryptic splice junctions (`97.0%–97.8%` exact 1-bp precision vs. STAR) and *de novo* poly(A) cleavage sites (`--pas-out`) directly from FASTQs.
- **Smart, resilient defaults:** Auto-detects library strandedness (`--stranded auto`), applies 5'-hexamer + GC bias correction, rescues 3'-adapter / NovaSeq poly-G read-through tails automatically, and screens pseudogenes via selective genomic decoys.
- **Statistically calibrated across cohorts:** Covariate-aware depth-trended Beta-Binomial QLF (`BB-QLF`) for splicing and APA plus length-offset `NB-QLF` DGE (matching `edgeR::glmQLFTest`), achieving `0.00` mean false positives across 100-donor Geuvadis nulls (`|ΔΨ| ≥ 0.05`).

---

## Install

Requires Rust (`cargo >= 1.75`). Built-in `zlib-ng` streams `.fq.gz` directly in-process with zero external runtime dependencies.

```bash
RUSTFLAGS="-C target-cpu=native" cargo build --release
cargo test --workspace   # 157 unit, integration & adversarial stress tests
./target/release/langur --help
```

---

## Quick Start

Prepare a sample sheet (`samples.csv`, CSV or TSV):

```csv
sample,r1,r2,batch,donor,condition
S1,fastq/S1_1.fq.gz,fastq/S1_2.fq.gz,B1,D1,ctrl
S2,fastq/S2_1.fq.gz,fastq/S2_2.fq.gz,B1,D2,ctrl
S3,fastq/S3_1.fq.gz,fastq/S3_2.fq.gz,B2,D3,ctrl
S4,fastq/S4_1.fq.gz,fastq/S4_2.fq.gz,B1,D1,treated
S5,fastq/S5_1.fq.gz,fastq/S5_2.fq.gz,B1,D2,treated
S6,fastq/S6_1.fq.gz,fastq/S6_2.fq.gz,B2,D3,treated
```

Run the full pipeline end-to-end (`index` → optional `--discover` → `quant` → `delta --all` → `annotate` → `report`):

```bash
langur -t 16 run \
  --fasta Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz \
  --gtf Homo_sapiens.GRCh38.gtf.gz \
  --samples samples.csv \
  --formula "~ batch + donor + condition" \
  --test condition:treated_vs_ctrl \
  --discover \
  --pas atlas.clusters.2.0.GRCh38.bed.gz \
  -o results/study

# Open the interactive multi-modal report (zero Python setup)
uvx marimo run --sandbox results/study/langur_report.py
```

> Pass `-x human_grch38.lidx` to reuse an existing index; omit `--discover` for annotated-only runs; omit `--pas` to use automatic GTF/discovered cleavage sites.

<details>
<summary><b>Modular Subcommands (for Snakemake, Nextflow, or HPC pipelines)</b></summary>

```bash
# 1. Build (once) & inspect the .lidx v2 index
langur -t 16 index --fasta GRCh38.fa.gz --gtf GENCODE.gtf.gz -x human_grch38
# Optional: discover novel junctions & PAS without STAR, then rebuild with --sj
# langur -t 16 discover --batch samples.csv -x human_grch38.lidx --fasta GRCh38.fa -o novel.sj.tsv --pas-out novel.pas.bed

# 2. Quantify a cohort (--stranded auto, bias correction, and APA are ON by default)
langur -t 16 quant --batch samples.csv -x human_grch38.lidx \
  --pas atlas.clusters.2.0.GRCh38.bed.gz -o results/quant

# 3. Run covariate-adjusted differential splicing, APA & DGE directly from cohort_qc.tsv
langur -t 16 delta \
  --design results/quant/cohort_qc.tsv \
  --formula "~ batch + donor + condition" \
  --test condition:treated_vs_ctrl \
  -x human_grch38.lidx --all -r 5 -s 2 -o results/treated_vs_ctrl

# 4. Annotate ORF / 50-nt EJC NMD-PTC consequences & generate the interactive Marimo report
langur -t 16 annotate -g GENCODE.gtf.gz -f GRCh38.fa.gz \
  -i results/treated_vs_ctrl.manifest.json -o results/treated_vs_ctrl.annotated.diff.gz
langur report results/treated_vs_ctrl.manifest.json -o results/report.py
```

</details>

### Key Outputs

| File | Contents |
|---|---|
| `*.psi.gz` | Whippet-compatible local splicing $\Psi$ (`CE`, `AA`, `AD`, `RI`, `AF`, `AL`, `TS`, `TE`, optional `BS`) + Gibbs `Inf_Var` |
| `*.apa.gz` | PAS-anchored 3'-UTR APA (`Psi_Distal` / WUI, proximal/distal PAU, per-PAS coordinates, bootstrap `Inf_Var`) |
| `*.gene.tpm.gz` / `*.isoform.tpm.gz` | `CC-VBEM` gene & isoform TPMs, expected counts, and `tximport`-compatible effective lengths |
| `cohort_qc.tsv` | Mapping/decoy rates, auto-detected strandness, FLD, `Decay_3p_5p`, `Median_RI_Psi`, `Inferred_Sex`, `Adapter_Pct`, `PolyG_Pct`, `Adapter_Rescued_Pct` |
| `*.diff.gz` / `*.apa.diff.gz` / `*.dge.diff.gz` | Covariate-adjusted `BB-QLF` splicing & APA, `NB-QLF` DGE, optional Student-$t_2$ EB posteriors & Simes gene summaries |
| `*.annotated.diff.gz` & `langur_report.py` | ORF/frameshift/50-nt EJC NMD-PTC predictions + interactive Marimo app with inline-SVG Mini-Sashimi schematics |

---

## Benchmarks

Full methodology, exact software versions, Linux `x86_64` verification, and complete multi-way tables are documented in **[docs/WHITEPAPER.md](docs/WHITEPAPER.md)**.

![Langur v1.5.0 architecture, GRCh38 indexing, WTC11 speed/memory Pareto frontier, and human cohort scaling](docs/figures/overview_speed_memory.png)

### 1. Speed, Memory & Long-Read Accuracy (GRCh38 · LRGASP WTC11, 91.6M reads)

Measured on 16-core Apple M4 Max (`16T`; PacBio HiFi ground truth `ENCSR507JOF`, `n = 3,672` shared non-constitutive events):

| Pipeline | GRCh38 Index | WTC11 Time | Peak RAM | BAM Disk | Shared PacBio `r / MAE` |
|---|---:|---:|---:|---:|---:|
| **Langur `v1.5.0`** *(incl. APA + QC)* | **9.5 s** (`1.04 GB`) | **26.7 s** | **0.95 GB** | **0 GB** | **0.957 / 0.065** |
| `Whippet2-turbo` (`v2.0.1-turbo`) | 28.6 s (`0.69 GB`) | 82.3 s | 9.10 GB | 0 GB | 0.952 / 0.070 |
| `Salmon 2 + SUPPA2` | 110.8 s (`8.51 GB`) | 190.5 s | 12.24 GB | 0 GB | 0.698 / 0.169 |
| `STAR + MAJIQ v3` | 700.7 s (`29.5 GB`) | 370.9 s | 31.64 GB | 5.1 GB | 0.892 / 0.095¹ |
| `STAR + rMATS-turbo` | 683.1 s (`29.5 GB`) | 526.1 s | 31.64 GB | 5.1 GB | 0.919 / 0.085 |
| Legacy `Whippet.jl` (`1T`) | 753.8 s (`0.63 GB`) | 1,467.4 s | 7.00 GB | 0 GB | 0.919 / 0.097 |

*¹ On MAJIQ v3's own 6,194 non-constitutive annotated splice-junction LSVs (`n = 12,899`), Langur `.jnc.gz` ratios match `STAR + MAJIQ v3` head-to-head (`r = 0.9602 / MAE = 0.0645` vs. `0.9603 / 0.0632`). Full-depth zero-STAR `langur discover` (SJ + `--pas-out`) on WTC11 completes in **27.2 s** (`2.10 GB`).*

### 2. Five-Way 3'-UTR Alternative Polyadenylation (ENCODE K562 `CPSF6` KD, 140.5M PE pairs)

![Five-way ENCODE K562 CPSF6 knockdown APA benchmark: runtime/RAM, matched eCLIP enrichment, directional purity, and cross-tool consensus](docs/figures/apa_cpsf6_5way.png)

| Pipeline (`CPSF6` KD, `2 vs. 2`) | Total Time | Peak RAM | FDR ≤ 0.05 (`% Short`) | eCLIP OR (`p`) | Top-100 `% Short` / OR | Shared-5 Top-300 Consensus |
|---|---:|---:|---:|---:|---|---:|
| **`Langur` (`--pas` PolyASite 2.0)** | **89.1 s** | **0.83 GB** | **1,294 (`89.3%`)** | **2.53 (`5.0e-8`)** | **99.0% / 3.64 (`2.7e-3`)** | **83.0%** *(+ `32/34` consensus recall)* |
| **`Langur` (default GTF-only APA)** | **86.2 s** | **0.85 GB** | 763 (`80.6%`) | **2.52 (`5.8e-5`)** | **89.0% / 3.91 (`3.5e-3`)** | — |
| `QAPA` (`Salmon 2` + `qapa`) | 137.5 s | 0.91 GB | 44 *(56 EB)* | 0.00 *(n.s.)* | 84.0% / 0.95 *(n.s.)* | 58.7% |
| `LABRAT` (`Salmon 2` + `calcpsi`) | 272.0 s | 12.19 GB | 1,534 (`74.5%`) | 2.30 (`5.3e-6`) | 80.0% / 3.19 (`1.6e-2`) | 70.7% |
| `STAR + APAlyzer` | 1,115.9 s | 31.64 GB | 0 *(130 EB)* | 2.55 (`1.9e-2`) | 94.0% / 2.44 (`4.6e-2`) | 77.3% |
| `STAR + DaPars2` | 1,493.8 s | 31.64 GB | 161 (`75.8%`) | *(0 EB)* | 90.0% / 1.79 *(n.s.)* | 73.7% |

### 3. Additional Validated Modalities

- **100-Donor Geuvadis Scaling (`5.21B` reads, Linux `x86_64`):** Quantifies all 100 donors at a flat **`1.44–1.48 GiB`** private heap (`1.68 GB` `.psi.gz`, 0 BAMs); multivariable `BB-QLF` achieves **`0.00` mean FPs/split** across 10 stratified `50v50` nulls (`|ΔΨ| ≥ 0.05`) and **`2/2` (`100%`)** `chrX` spliced sex hits with `0` autosomal FPs.
- **Zero-STAR Cryptic Exons & NMD (`SH-SY5Y TDP-43` KD):** `langur discover` recovers unannotated cryptic exons (*STMN2*, *STRA6*, *ELAVL3*, *PFKP*) at **`97.0%–97.8%`** exact 1-bp precision vs. STAR (`eCLIP OR = 7.20–8.82`), automatically linking `STMN2` cryptic inclusion (`+0.611`) with `NB-QLF` DGE downregulation (`-2.28`, `Poison_Exon_NMD_Down`).
- **Integrated DGE (`--dge`), Circular RNA (`--circ`) & Microexons:** `NB-QLF` matches `edgeR::glmQLFTest` across four human cohorts (`r = 0.983–0.9999`, `100%` sign concordance, `3.3 s` for 100 donors); `--circ` matches `CIRI2` (`r = 0.930`) and `CIRCexplorer2` (`99.8%` Top-500) symmetrically on `+`/`-` strands; `3–27 bp` microexons achieve `-0.0024` mean bias.
- **Safety & Determinism:** `157/157` CI tests on Linux `x86_64` and macOS `arm64`, `0` Clippy warnings, `5,000` `proptest` property cases, `#![forbid(unsafe_code)]` (`langur-cli`) / `#![deny(unsafe_code)]` (`langur-core`).

<details>
<summary><b>More Validation Figures (PacBio HiFi Accuracy &amp; Zero-STAR TDP-43 Cryptic Exons / DGE)</b></summary>

![LRGASP WTC11 PacBio HiFi accuracy and Salmon 2 expression parity](docs/figures/pacbio_validation.png)

![Zero-STAR TDP-43 cryptic-exon discovery, eCLIP enrichment, and integrated NB-QLF DGE](docs/figures/tdp43_discover_dge.png)

</details>

---

## AI Agent Skill

Langur ships a portable Agent Skill at [`.agents/skills/langur/`](.agents/skills/langur/SKILL.md) (exact CLI workflows, schemas, and statistical defaults) for Claude Code, Codex, Gemini CLI / Antigravity, and Cursor:

```bash
mkdir -p ~/.agents/skills ~/.claude/skills ~/.gemini/config/skills
ln -s "$(pwd)/.agents/skills/langur" ~/.agents/skills/langur
ln -s "$(pwd)/.agents/skills/langur" ~/.claude/skills/langur
ln -s "$(pwd)/.agents/skills/langur" ~/.gemini/config/skills/langur
```

---

## Attribution, Citation & License

- **Lineage:** Independent Rust re-architecture building on the Contiguous Splice Graph framework pioneered by **Tim Sterne-Weiler** and colleagues in **Whippet** (*Molecular Cell*, 2018), alongside independent implementations of published methods from Salmon, edgeR, DESeq2, and MAJIQ. See **[Whippet2-turbo](https://github.com/koensci/Whippet2.jl)** ([DOI: 10.5281/zenodo.24519354](https://doi.org/10.5281/zenodo.24519354)) for the modernized Julia 1.9 baseline.
- **AI-Assisted Development:** Developed with human-in-the-loop AI-assisted design, coding, and auditing (**Google Gemini via Google Antigravity**), empirically verified by automated test suites and orthogonal long-read, eCLIP, and real-cohort benchmarks.
- **Citation:** *Langur* (`v1.5.0`), Zenodo: https://doi.org/10.5281/zenodo.24615835 · Full technical report: [docs/WHITEPAPER.md](docs/WHITEPAPER.md).
- **License:** MIT — see [LICENSE](LICENSE).
