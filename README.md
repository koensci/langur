# Langur

<img src="docs/figures/langur_logo.png" align="right" width="165" alt="Langur logo" />

[![CI](https://github.com/koensci/langur/actions/workflows/ci.yml/badge.svg)](https://github.com/koensci/langur/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24615835.svg)](https://doi.org/10.5281/zenodo.24615835)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Fast, BAM-free alternative splicing, 3'-UTR APA, and gene expression profiling from bulk RNA-seq in pure Rust, using 1–2 GB RAM (`<6 GB` with *de novo* discovery).**

`langur` combines BAM-free discovery (cryptic junctions, 6–36 bp microexons, poly(A) sites), local splicing ($\Psi$ and `IPA`), PAS-anchored APA, circular RNA back-splicing, gene/isoform TPMs, built-in forensic sample QC, covariate-aware differential testing, ORF/NMD annotation, and interactive Marimo reporting in a single deterministic binary. Every output is **100% bit-for-bit reproducible across thread counts**.

<br clear="right" />

![Langur BAM-free multi-modal architecture](docs/figures/fig1_overview.png)

### Highlights

- **Single command, FASTQ to report:** `langur run` executes indexing, optional BAM-free discovery, quantification, covariate-aware differential testing, NMD annotation, and a zero-install Marimo workbook.
- **Scales to `GENCODE v50` (347,111 transcripts):** Builds a decoy-aware GRCh38 index in **12.6 s / 5.38 GB RAM** (`1.42 GB` `.lidx`, `< 1 ms` `mmap` load) and quantifies 773 M LongBench reads in **5.4 min / 2.1 GB RAM** (**5.4×–11.2× faster** and **12×–32× leaner** than `STAR`-based and `Salmon 2 + SUPPA2` pipelines).
- **Long-read validated splicing, microexons, and APA:** Recovers unannotated 6–12 bp microexons missed by default 1-pass `STAR` (`55.0%` recall on `1–9 bp`, `94.2%` long-read precision) and tracks 472.9 M PacBio Kinnex + ONT direct RNA reads (`r = 0.902` splicing, `r = 0.750` / `AUPRC = 0.940` APA).
- **Zero-setup forensic QC & cross-assay kinship (`v1.8.1`):** Run standalone alignment-free, zero-index `langur qc` directly on raw FASTQ/FASTA/stdin streams (**~2.4 s / ~28 MB RSS** on 5 M PE reads) or get automatic built-in forensic QC inside `langur quant` (`2,000` GRCh38 SNPs × `1,067` cell lines: 1,042 DepMap + 15 workhorse lines incl. HeLa/HEK293T/GM12878 + 10 Ewing sarcoma lines, native pure-Rust reference-free contamination MLE analogous to the sequence-only likelihood model of VerifyBamID with no BAM or external dependency, *Mycoplasma*/viral/17-vector screening, sex QC). Outputs feed directly into `langur cohort-qc` for 4-way cross-assay sample-swap detection alongside [Loris](https://github.com/koensci/loris), Spurfowl, and Drongo.
- **Calibrated cohort statistics & safe pure Rust:** Depth-trended `BB-QLF` (splicing/APA), length-offset `NB-QLF` (DGE), and Student-$t_2$ EB shrinkage achieve **0.00 mean null FPs** (`|ΔΨ| ≥ 0.10`) across 100-donor Geuvadis splits. Built with `#![forbid(unsafe_code)]`, Rust `1.87` MSRV, and zero external runtime dependencies.

---

## Install

```bash
# From crates.io (requires Rust >= 1.87)
cargo install langur
```

Or build from source with native CPU tuning:

```bash
RUSTFLAGS="-C target-cpu=native" cargo build --release
cargo test --workspace   # 210 tests (including 6 proptest suites)
./target/release/langur --help
```

Prebuilt Linux (`x86_64`, `aarch64`) and macOS (`arm64`, `x86_64`) binaries are attached to [GitHub Releases](https://github.com/koensci/langur/releases). Built-in `zlib-ng` streams `.fq.gz` and SAMv1 BGZF directly in-process.

---

## Quick Start

1. Prepare a sample sheet (`samples.csv`, CSV or TSV):

```csv
sample,r1,r2,batch,donor,condition
S1,fastq/S1_1.fq.gz,fastq/S1_2.fq.gz,B1,D1,ctrl
S2,fastq/S2_1.fq.gz,fastq/S2_2.fq.gz,B1,D2,ctrl
S3,fastq/S3_1.fq.gz,fastq/S3_2.fq.gz,B2,D3,ctrl
S4,fastq/S4_1.fq.gz,fastq/S4_2.fq.gz,B1,D1,treated
S5,fastq/S5_1.fq.gz,fastq/S5_2.fq.gz,B1,D2,treated
S6,fastq/S6_1.fq.gz,fastq/S6_2.fq.gz,B2,D3,treated
```

2. Run the full pipeline and open the interactive report:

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

# Launch the reactive report (zero Python setup)
uvx marimo run --sandbox results/study/langur_report.py
```

> Reuse an existing index with `-x human_grch38.lidx`; omit `--discover` for annotated-only runs; omit `--pas` to use GTF or discovered cleavage sites.

<details>
<summary><b>Modular Subcommands (Snakemake, Nextflow, HPC, and Cross-Assay Cohort QC)</b></summary>

```bash
# 1. Build the .lidx index once
langur -t 16 index --fasta GRCh38.fa.gz --gtf GENCODE.gtf.gz -x human_grch38

# Optional: BAM-free discovery of novel junctions, 6-36 bp microexons & PAS, then rebuild with --sj
langur -t 16 discover --batch samples.csv -x human_grch38.lidx \
  --fasta GRCh38.fa -o novel.sj.tsv --pas-out novel.pas.bed

# 2. Quantify (--stranded auto, bias correction, APA & built-in forensic QC are ON by default)
#    Use `-d human_grch38.gann` for the full companion panel, or `--no-qc` to disable forensic QC.
langur -t 16 quant --batch samples.csv -x human_grch38.lidx \
  --pas atlas.clusters.2.0.GRCh38.bed.gz -o results/quant

# Optional: fast, zero-index alignment-free forensic QC on raw FASTQ/FASTA/stdin (~2.4 s / ~28 MB RSS on 5M PE)
langur qc -1 sample_R1.fq.gz -2 sample_R2.fq.gz -o results/sample_qc -t 4

# Optional: cross-assay cohort QC, KING-robust kinship & sample-swap detection
langur cohort-qc -i results/quant -o results/study_qc

# 3. Covariate-adjusted differential splicing, APA & DGE directly from cohort_qc.tsv
langur -t 16 delta \
  --design results/quant/cohort_qc.tsv \
  --formula "~ batch + donor + condition" \
  --test condition:treated_vs_ctrl \
  -x human_grch38.lidx --all -r 5 -s 2 -o results/treated_vs_ctrl

# 4. ORF / 50-nt EJC NMD consequence annotation & Marimo report
langur -t 16 annotate -g GENCODE.gtf.gz -f GRCh38.fa.gz \
  -i results/treated_vs_ctrl.manifest.json -o results/treated_vs_ctrl.annotated.diff.gz
langur report results/treated_vs_ctrl.manifest.json -o results/report.py
```

</details>

### Key Outputs

| File | Contents |
|---|---|
| `*.psi.gz` | Local splicing $\Psi$ (`CE`, `AA`, `AD`, `RI`, `AF`, `AL`, `IPA`, `TS`, `TE`, optional `BS`) + Gibbs `Inf_Var` |
| `*.apa.gz` | PAS-anchored 3'-UTR APA (`Psi_Distal` / WUI, per-PAS coordinates, Dirichlet-bootstrap `Inf_Var`) |
| `*.gene.tpm.gz`, `*.isoform.tpm.gz` | `CC-VBEM` gene and isoform TPMs, expected counts, and `tximport`-compatible effective lengths |
| `cohort_qc.tsv` | Mapping/decoy rates, strandness, FLD, `Decay_3p_5p`, `Median_RI_Psi`, sex, adapter/poly-G, junction complexity, `APA_Viable`, and forensic QC columns |
| `*.fp_sites.tsv.gz`, `*.fingerprint.tsv`, `*.microbial.tsv`, `*.qc.tsv` | Built-in forensic QC (DepMap cell-line auth, reference-free contamination estimation, *Mycoplasma*/viral/17-vector screening, RNA sex QC; override with `-d <.gann>` or disable with `--no-qc`) |
| `*.cohort_{qc,kinship,swaps}.tsv` | Cross-assay cohort QC table, pairwise IBS / KING-robust kinship matrix, and swap alerts from `langur cohort-qc` |
| `*.diff.gz`, `*.apa.diff.gz`, `*.dge.diff.gz` | Covariate-adjusted `BB-QLF` splicing/APA, `NB-QLF` DGE, optional Student-$t_2$ EB posteriors, and Simes gene summaries |
| `*.annotated.diff.gz`, `langur_report.py` | ORF/frameshift/50-nt EJC & 3'-UTR dEJC NMD predictions, `Mechanism_Tag`, and reactive Marimo notebook with Mini-Sashimi SVGs |

---

## Benchmarks

### 1. Direct 472.9 M-Read Long-Read Validation & `GENCODE v50` Scaling (LongBench)

Evaluated on LongBench (`3 LUAD` vs. `3 SCLC-A`, `773 M` PE reads, `GRCh38 GENCODE v50 basic`, `347,111` transcripts; 16 threads, Apple M4 Max `arm64`, prebuilt `STAR` index, `v1.6.0` baseline) against `305.45 M` PacBio Kinnex and `167.49 M` ONT direct RNA reads (`Shared-6` cassette exons `n = 13,538`, `TP = 110 / TN = 9,583`; multi-PAS genes `n = 1,595`, `TP = 72 / TN = 224`):

![Direct 473 M-read PacBio Kinnex and ONT direct RNA validation on LongBench v50](docs/figures/fig4_longread_validation.png)

| Pipeline (`GENCODE v50`) | Wall Time | Peak RAM | Splicing dRNA `r` | Splicing `AUPRC` | APA dRNA `r` / `ρ(ΔL)` | APA `AUPRC` (`P@R70`) |
|---|---:|---:|---:|---:|---:|---:|
| **`langur` (`Discover`)** | 393.6 s | 5.57 GB | **0.9016** | **0.8669** | 0.7425 / 0.6501 | 0.8906 (`0.879`) |
| **`langur` (`PAS`)** | **322.7 s** | 2.14 GB | 0.8996 | **0.8680** | **0.7503 / 0.6856** | **0.9395** (`0.981`) |
| `STAR + MAJIQ v3` *(native `arm64`)* | 1,728.2 s | 32.45 GB | 0.8551 | 0.7682 | — | — |
| `Whippet.jl v1.6.2` *(`6×1T` Rosetta)* | 3,121.0 s | 49.19 GB | 0.8274 | 0.6987 | — | — |
| `STAR + rMATS --novelSS` *(native `arm64`)* | 1,923.5 s | 32.45 GB | 0.4754 | 0.8020 | — | — |
| `Salmon 2 + SUPPA2` | 2,347.8 s | 15.09 GB | 0.5066 | 0.3986 | — | — |
| `MicroExonator` | ~19,080 s | ~49.0 GB | — | — | — | — |
| `vast-tools` (`VastDB hg38`, `3×5T`) | 27,482.7 s | 21.6 GB/w | — | — | — | — |
| `QAPA` | 521.3 s | **1.39 GB** | — | — | 0.4831 / 0.5090 | 0.7642 (`0.773`) |
| `LABRAT` | 1,089.6 s | 69.36 GB | — | — | 0.3616 / 0.4086 | 0.6121 (`0.464`) |
| `STAR + APAlyzer` *(stranded `invert`)* | 2,572.6 s | 32.45 GB | — | — | 0.3648 / 0.4450 | 0.7534 (`0.718`) |
| `STAR + DaPars2` *(native `arm64`)* | 3,598.6 s | 32.45 GB | — | — | 0.6199 / 0.5172 | 0.6728 (`0.646`) |

> Index build comparison (`GENCODE v50`): `langur index` builds in **12.6 s / 5.38 GB RAM** (`1.42 GB` `.lidx`) vs. `143.1 s / 24.7 GB` for decoy-aware `Salmon 2`.

### 2. Unannotated Microexons & ENCODE K562 *CPSF6* KD APA (`ENCSR384BDV`)

![Empirical v50 microexon recovery, scaling, and 7-arm ENCODE CPSF6 KD APA enrichment](docs/figures/fig3_longbench_microexon_perf.png)

- **Retrospective `v38 → v50` & long-read microexons:** Indexed on `GENCODE v38`, `langur Discover` recovered `14` intronic unannotated `≤ 12 bp` microexons (`p ≤ 0.05`, all `SCLC-A`-enriched), with **`13/14` (`92.9%`)** confirmed by `GENCODE v50` curation (`7/14` exact `0 bp`: *EMC1*, *CARMIL1*, *HOOK3*, *ANK3*, *MADD*, *EVI5*, *RPGRIP1L*) or matched Kinnex/ONT reads (`6/7` still unannotated: *PACSIN2*, *CLIP1*, *FRYL*, *ASAP2*, *NINL*, *SYPL1*).
- **Ultra-short `≤ 30 bp` recall & precision:** Across `155` dual-platform long-read novel intronic microexons, `langur discover` ranks #1 on `1–9 bp` (**`55.0%`** recall vs. `45.0%` `vast-tools`, `20.0%` `MicroExonator`, `5.0%` `STAR + rMATS --novelSS`) with **`94.2%`** long-read precision (vs. `57.6%–86.5%`). Default 1-pass `STAR + MAJIQ v3` and `STAR + rMATS --novelSS` recovered `0` unannotated `≤ 12 bp` microexons on `v50`.

Seven-arm ENCODE K562 *CPSF6* KD APA (`GENCODE v50`, `ENCSR384BDV`, `140.5 M` PE pairs / `281.1 M` reads, Apple M4 Max `arm64`, `FDR ≤ 0.05, |Δ| ≥ 0.10`):

| Pipeline (`CPSF6` KD, `v50`) | Time | Peak RAM | Sig. Genes (`FDR ≤ 0.05, \|Δ\| ≥ 0.10`) | `% Shortened` (Sig.) | Top-200 Ranked `% Short` | Strict 3'-UTR eCLIP OR (`p`) |
|---|---:|---:|---:|---:|---:|---:|
| **`langur` (`PAS`)** | **118.9 s** | 1.24 GB | **673** (529 TUTR + 136 Comp. + 8 ALE) | **92.9%** (**95.3%** TUTR) | **96.5%** | 2.78 (`1.7e-5`) |
| **`langur` (`Discover`)** | 190.0 s | 5.91 GB | 339 (177 TUTR + 115 Comp. + 47 ALE) | 85.0% (93.8% TUTR) | 90.0% | 2.06 (`3.2e-3`) |
| **`langur` (`GTF-only`)** | 121.1 s | 1.28 GB | 291 (134 TUTR) | 83.2% (91.0% TUTR) | 85.0% | **3.13 (`2.8e-6`)** |
| `LABRAT` | 549.8 s | 69.36 GB | 379 | 77.8% | 81.0% | 1.49 |
| `STAR + APAlyzer` *(stranded `invert`)* | 928.0 s | 32.47 GB | 0 native / 147 `limma` | 91.2% (`limma`) | 91.5% | 1.44 |
| `QAPA` | 153.0 s | **0.98 GB** | NA native / 74 `limma` | 90.5% (`limma`) | 85.0% | 1.93 |
| `STAR + DaPars2` *(native `arm64`)* | 1,364.1 s | 32.47 GB | 0 native / 0 `limma` | — | 84.5% | 0.59 |

### 3. Additional Validated Cohorts & Performance

- **100-Donor Geuvadis (`5.211 B` reads, `GENCODE v50`, AWS `m7i.4xlarge`):** Quantifies 100 donors in **39.8 min** (`23.9 s/donor`) at **1.59 GB** `RssAnon` (`44.4 s / 0.61 GB` for covariate delta). Ten stratified `50 vs. 50` null splits yield **0.00 mean FPs/split** (`|ΔΨ| ≥ 0.10`), while `~ center + sex` recovers `2/2` `chrX` spliced hits (*MSL3*) and matches `edgeR` DGE across `72/73` shared sex genes (`r = 0.998`).
- **Zero-STAR *TDP-43* Cryptic Exons (`PRJEB42763`, `779.7 M` reads, `GENCODE v50`):** `langur run --pas --discover` finishes in **10.5 min** at **5.2 GB** peak RSS (**5.5×–7.3× faster** and **6.2× lower RAM** than `STAR` + `LeafCutter`/`MAJIQ v3`/`rMATS-turbo`), with `95.9%` exact SJ concordance vs. `STAR`. Ranks *STMN2* **#1 by `|ΔΨ|`** (`+0.806`, `FDR = 2.59e-5`) among `246` significant events alongside *POLDIP3*, *AGRN*, *PFKP*, *KCNQ2*, *ELAVL3*, *CEP72*, and *STRA6* (`(UG)5+`/`(UG)6+` `OR = 1.96 / 2.23`).
- **LRGASP WTC11 PacBio HiFi (`91.6 M` reads, `GENCODE v38`):** Runs in **32.2 s / 1.16 GB RAM** (auto-rescuing `+4.25 M` Nextera adapter pairs; `27.1 s / 0.98 GB` with `--no-adapter-rescue`), **11.5×–16.3× faster** than `STAR + MAJIQ v3 / rMATS-turbo`. Matches PacBio HiFi across `3,672` 6-way shared events (`r = 0.957`, `MAE = 0.065`) and MAJIQ's `12,899` SJ LSVs (`MAE = 0.065` vs. `0.063`).
- **Stranded *PTBP1* KD, DGE, Circular RNA & Synthetic Microexons:** On K562 *PTBP1* KD (`255.3 M` reads, `v38`), finishes in **94.3 s / 1.02 GB RAM** (`eCLIP OR = 10.4, p = 2.7e-8`) while eliminating `201` antisense-bleed genes. Built-in `NB-QLF` tracks `edgeR::glmQLFTest` (`r = 0.948–0.9999`), `--circ` on HeLa RiboMinus (`234.9 M` reads) matches `CIRCexplorer2` (`499/500 = 99.8%`) and `CIRI2` (`r = 0.973`) in `114.6 s`, and `3–27 bp` synthetic microexons achieve `MAE = 0.0192` (`r = 0.9952`).
- **Post-`v1.6.0` Speed, Memory & Architecture (`v1.6.1` → `v1.8.1`):** Cut `quant` peak footprint by **−47–49%** (`SRR8615581`) and `quant` wall time by **−22.2% at `-t 4`** (`33.96 → 26.41 s`) / **−28.0% at `-t 16`** (`14.55 → 10.50 s` on 10 M PE GM12878 with parallel Stage-8 writers cutting `write` **3.3×**), migrated onto `genomics-rs 0.2.1` (`#![forbid(unsafe_code)]`, zero direct `memmap2`, zero `needletail`, zero `statrs`), added zero-index `langur qc` (`~2.4 s / ~28 MB RSS` on 5 M PE), built-in forensic QC (`2,000` SNPs × `1,067` cell lines) + parallel `langur cohort-qc`, zero-copy `--augment-from` delta indexing, pooled intron-body `RI` quantification (`−26.1%` narrower 90% CIs), improved `16–30 bp` *de novo* microexon recall, and hardened local splice-graph bubble-closure pruning & EM/Gibbs rate capping (`−21%` faster `events`). See [CHANGELOG.md](CHANGELOG.md) for full release notes.

---

## AI Agent Skill

Langur ships a portable Agent Skill at [`.agents/skills/langur/`](.agents/skills/langur/SKILL.md) (CLI workflows, output schemas, and statistical defaults) for Claude Code, Codex, Gemini CLI / Antigravity, and Cursor:

```bash
mkdir -p ~/.agents/skills ~/.claude/skills ~/.gemini/config/skills
ln -s "$(pwd)/.agents/skills/langur" ~/.agents/skills/langur
ln -s "$(pwd)/.agents/skills/langur" ~/.claude/skills/langur
ln -s "$(pwd)/.agents/skills/langur" ~/.gemini/config/skills/langur
```

---

## Attribution, Citation & License

- **Companion Tool — [Loris](https://github.com/koensci/loris):** Built on `langur-core`, Loris adds zero-BAM expressed SNV/indel/ITD calling, exon-boundary fusions, WASP-verified ASE/cis-ASTS, and arm-level CNVs, and supports single-pass `--emit-langur-quant` + `--emit-novel-sj`/`--emit-novel-pas`.
- **Lineage:** Independent Rust re-architecture building on the Contiguous Splice Graph framework pioneered by **Tim Sterne-Weiler** and colleagues in **Whippet** (*Molecular Cell*, 2018), alongside independent implementations of methods from Salmon, edgeR, DESeq2, and MAJIQ. See **[Whippet2-turbo](https://github.com/koensci/Whippet2.jl)** ([DOI: 10.5281/zenodo.24519354](https://doi.org/10.5281/zenodo.24519354)) for the companion Julia 1.9 baseline.
- **AI-Assisted Development:** Google's Gemini models were used via Google Antigravity in implementing, optimizing, and testing the `langur` codebase and benchmarks.
- **Citation:** *Langur* (`v1.7.6`), Zenodo: https://doi.org/10.5281/zenodo.24615835.
- **License:** MIT (see [LICENSE](LICENSE)).
