# Langur

<img src="docs/figures/langur_logo.png" align="right" width="165" alt="Langur logo" />

[![CI](https://github.com/koensci/langur/actions/workflows/ci.yml/badge.svg)](https://github.com/koensci/langur/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24615835.svg)](https://doi.org/10.5281/zenodo.24615835)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Rapid, BAM-free profiling of alternative splicing, alternative polyadenylation (APA), and gene expression from short-read bulk RNA-seq in Rust, using 1–2 GB RAM (`<6 GB` with discovery).**

`langur` unifies BAM-free *de novo* discovery (cryptic splice junctions, 6–36 bp microexons, and poly(A) cleavage sites), binary and complex local splicing ($\Psi$, including composite intronic polyadenylation `IPA`), PAS-anchored 3'-UTR APA, circular RNA back-splicing, gene/isoform TPMs, clinical/FFPE library QC, covariate-aware differential testing, ORF / 50-nt EJC & 3'-UTR dEJC NMD annotation with Splicing × DGE `Mechanism_Tag` coupling, and interactive reporting in a single deterministic executable with **100% bit-for-bit reproducibility across thread counts**.

<br clear="right" />

![Langur BAM-free multi-modal architecture](docs/figures/fig1_overview.png)

### Why Langur?

- **One command, start to interactive report:** `langur run` orchestrates indexing, optional BAM-free discovery, cohort quantification, covariate-aware differential testing, NMD annotation, and a zero-install Marimo workbook.
- **Scales cleanly to modern `GENCODE v50` (347,111 transcripts):** Builds the decoy-aware GRCh38 `v50` index in **12.6 s at 5.38 GB RAM** (`1.42 GB` `.lidx`, `< 1 ms` lazy `mmap` load; vs. `143.1 s / 24.7 GB` for decoy-aware `Salmon 2`) and quantifies 773 M LongBench reads (splicing + APA + TPMs + QC) in **5.4 min at 2.1 GB RAM** (`6.6 min` at `5.6 GB` with discovery): **5.4×–11.2× faster** than native `arm64` `STAR`-based and `Salmon 2 + SUPPA2` pipelines (`1.6×–3.4×` faster than `QAPA` and `LABRAT`, **48×–70× faster** than `MicroExonator` and `vast-tools`) and **12×–32× leaner** in peak memory depending on metric. **`v1.6.1`** further cuts peak physical footprint by **47–49%** in `quant`, **32%** in `discover`, and **34%** in `annotate`, accelerates `quant` post-alignment by **24%** (`events` −33%, `vbem` −11%) with 0-bit output changes, and adds `--interleaved` / stdin (`-`) streaming, configurable `--gzip-level`, and single-pass `langur-core` library hooks (powering joint single-pass profiling in **[Loris](https://github.com/koensci/loris)**).
- **BAM-free discovery of cryptic exons, 6–36 bp microexons, spliced IPA, and poly(A) sites:** `langur discover` uses a two-step soft-clip jump to recover unannotated 6–12 bp neural microexons missed by default 1-pass `STAR` overhang heuristics (e.g., *PACSIN2*, *CLIP1*, and *FRYL*, confirmed in 472.9 M matched long reads) alongside cryptic splice junctions (`95.9%` exact-coordinate concordance vs. `STAR` on *TDP-43* KD) and *de novo* poly(A) cleavage sites (`--pas-out`), with `--sj --pas` bounding *STMN2*-style spliced IPA exons into exact `AL` nodes and opt-in gene-selective `--pas-merge-gtf` available for shallow cohorts needing GTF fallback on 0-BED genes. Against 155 unbiased dual-platform long-read novel intronic microexons (`<= 30 bp`), `langur discover` ranks #1 on `1–9 bp` ultra-short microexons (**`55.0%`** recall vs. `45.0%` `vast-tools`, `20.0%` `MicroExonator`, and `5.0%` `STAR + rMATS --novelSS`) and leads in LR-validated precision (**`94.2%`** vs. `57.6%–86.5%`).
- **Validated against 472.9 M PacBio Kinnex + ONT direct RNA reads:** Achieves `r = 0.902` across all shared exons (`r = 0.978` on differential exons), `AUPRC = 0.87` in splicing and `r = 0.750`, `AUPRC = 0.940` (`98.1%` precision at `70%` recall) in native RT-free APA on LongBench `GENCODE v50`.
- **Smart, resilient defaults:** Auto-detects library strandness (`--stranded auto`), applies unified 5'-hexamer + 20-bin GC bias correction, rescues 3'-adapter / 2-color poly-G tails automatically, and filters processed pseudogenes via decoupled selective genomic decoys.
- **Statistically calibrated across cohorts:** Covariate-aware depth-trended Beta-Binomial QLF (`BB-QLF`) with active residual degrees of freedom, isolated `IPA`/`UTR` BH strata, and optional Student-$t_2$ Empirical Bayes shrinkage for splicing and APA, plus length-offset `NB-QLF` DGE matching `edgeR::glmQLFTest`, achieving `0.00` mean null false positives (`|ΔΨ| ≥ 0.10`) across 100-donor Geuvadis permutations.

---

## Install

Requires Rust (`cargo >= 1.87`) if building from source; built-in `zlib-ng` streams `.fq.gz` directly in-process with zero external runtime dependencies.

**From crates.io:**

```bash
cargo install langur
```

**From source (native CPU optimization):**

```bash
RUSTFLAGS="-C target-cpu=native" cargo build --release
cargo test --workspace   # 204 workspace tests (including 6 proptest suites)
./target/release/langur --help
```

Prebuilt Linux (`x86_64`, `aarch64`) and macOS (`arm64`, `x86_64`) binaries are attached to [GitHub Releases](https://github.com/koensci/langur/releases).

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

> Pass `-x human_grch38.lidx` to reuse an existing index; omit `--discover` for annotated-only runs; omit `--pas` to use automatic GTF or discovered cleavage sites.

<details>
<summary><b>Modular Subcommands (for Snakemake, Nextflow, or HPC pipelines)</b></summary>

```bash
# 1. Build (once) & inspect the .lidx index
langur -t 16 index --fasta GRCh38.fa.gz --gtf GENCODE.gtf.gz -x human_grch38
# Optional: discover novel junctions, 6-36 bp microexons & PAS without STAR, then rebuild with --sj
# langur -t 16 discover --batch samples.csv -x human_grch38.lidx --fasta GRCh38.fa -o novel.sj.tsv --pas-out novel.pas.bed

# 2. Quantify a cohort (--stranded auto, bias correction, APA, and built-in DepMap +
#    lab Mycoplasma/viral/vector forensic QC are ON by default; pass `-d human_grch38.gann`
#    for the full companion panel, or `--no-qc` to disable forensic QC)
langur -t 16 quant --batch samples.csv -x human_grch38.lidx \
  --pas atlas.clusters.2.0.GRCh38.bed.gz -o results/quant
# Optional: cross-assay cohort QC & sample-swap kinship (compatible with Loris / Spurfowl / Drongo)
# langur cohort-qc -i results/quant -o results/study_qc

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
| `*.psi.gz` | Whippet-compatible local splicing $\Psi$ (`CE`, `AA`, `AD`, `RI`, `AF`, `AL`, `IPA`, `TS`, `TE`, optional `BS`) + Gibbs `Inf_Var` |
| `*.apa.gz` | PAS-anchored 3'-UTR APA (`Psi_Distal` / WUI, proximal/distal PAU, per-PAS coordinates, Dirichlet-bootstrap `Inf_Var`) |
| `*.gene.tpm.gz` / `*.isoform.tpm.gz` | `CC-VBEM` gene & isoform TPMs, expected counts, and `tximport`-compatible effective lengths |
| `cohort_qc.tsv` | Mapping/decoy rates, auto-detected strandness, FLD, `Decay_3p_5p`, `Median_RI_Psi`, `Inferred_Sex`, `Adapter_Pct`, `PolyG_Pct`, `Adapter_Rescued_Pct`, `Junction_Start_Entropy`, `Unique_Start_Ratio`, `Binary_CE_Frac`, `APA_Viable` + forensic QC columns (omit with `--no-qc`) |
| `*.fp_sites.tsv.gz`, `*.fingerprint.tsv`, `*.microbial.tsv`, `*.qc.tsv` | Default built-in forensic QC (180 GRCh38 DepMap/CCLE SNPs × 1,042 cell lines, VerifyBamID contamination, 8 lab *Mycoplasma* + 6 viruses + 17 PerturbAtlas vectors, RNA sex QC, and 4-way cross-assay `langur cohort-qc` kinship inputs; override with `-d <.gann>` or disable with `--no-qc`) |
| `*.diff.gz` / `*.apa.diff.gz` / `*.dge.diff.gz` | Covariate-adjusted `BB-QLF` splicing & APA, `NB-QLF` DGE, optional Student-$t_2$ EB posteriors & Simes gene summaries |
| `*.annotated.diff.gz` & `langur_report.py` | ORF/frameshift/50-nt EJC & 3'-UTR dEJC NMD predictions, `NMD_Escape`, optional `--dge` `Mechanism_Tag` + interactive Marimo app with inline-SVG Mini-Sashimi schematics |

---

## Benchmarks (`v1.6.0`)

### 1. Direct 472.9 M-Read Long-Read Validation & `GENCODE v50` Scaling (LongBench, 773 M Short Reads)

Evaluated on LongBench (`3 LUAD` vs. `3 SCLC-A`, `773 M` PE reads, `GRCh38 GENCODE v50 basic` with `347,111` transcripts, 16 threads on Apple M4 Max using native `arm64` binaries and a prebuilt `v50` `STAR` index) directly against `305.45 M` mapped PacBio Kinnex and `167.49 M` ONT direct RNA reads (`Shared-6` cassette exons `n = 13,538`, `TP = 110 / TN = 9,583`; `Shared-6` multi-PAS genes `n = 1,595`, `TP = 72 / TN = 224`):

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

### 2. Unannotated 6–12 bp Microexon Recovery & `GENCODE v50` *CPSF6* APA Benchmark

![Empirical v50 microexon recovery, scaling, and 7-arm ENCODE CPSF6 KD APA enrichment](docs/figures/fig3_longbench_microexon_perf.png)

- **Retrospective `v38 → v50` & Long-Read Microexon Validation:** Indexed on `GENCODE v38`, `langur Discover` recovered `14` truly intronic unannotated `≤ 12 bp` microexons (`p ≤ 0.05`, all `14/14` `SCLC-A`-enriched), of which **`13/14` (`92.9%`)** are supported by `GENCODE v50` curation (`7/14` at exact `0 bp` coordinates: *EMC1*, *CARMIL1*, *HOOK3*, *ANK3*, *MADD*, *EVI5*, *RPGRIP1L*) and/or dual-platform PacBio Kinnex and ONT direct RNA reads (`6/7` still-unannotated loci: *PACSIN2*, *CLIP1*, *FRYL*, *ASAP2*, *NINL*, *SYPL1*; `6/6` of Empirical Bayes `S ≤ 0.05` calls; `5/6` of `v50` `p ≤ 0.05` novel `6–9 bp` calls). On `GENCODE v50`, both default 1-pass `STAR + MAJIQ v3` and `STAR + rMATS --novelSS` recovered `5/5` consensus `18–27 bp` novel microexons (matching `langur`) but `0` unannotated `≤ 12 bp` microexons (aggressively tuned 2-pass `STAR` on `H146` bootstrapped `7/8` high-depth loci at `2.2×` default single-pass alignment time and `188,855` Pass-1 novel junctions, still missing the upstream flank of 6 bp *HOOK3*).
- **Seven-Arm ENCODE K562 *CPSF6* KD APA (`GENCODE v50`, `ENCSR384BDV`, 140.5 M PE pairs / 281.1 M PE reads, Apple M4 Max `arm64`, frozen `v1.6.0` `FDR ≤ 0.05, |Δ| ≥ 0.10`):**

| Pipeline (`CPSF6` KD, `v50`) | Time | Peak RAM | Sig. Genes (`FDR ≤ 0.05, \|Δ\| ≥ 0.10`) | `% Shortened` (Sig.) | Top-200 Ranked `% Short` | Strict 3'-UTR eCLIP OR (`p`) |
|---|---:|---:|---:|---:|---:|---:|
| **`langur` (`PAS`)** | **118.9 s** | 1.24 GB | **673** (529 TUTR + 136 Comp. + 8 ALE) | **92.9%** (**95.3%** TUTR) | **96.5%** | 2.78 (`1.7e-5`) |
| **`langur` (`Discover`)** | 190.0 s | 5.91 GB | 339 (177 TUTR + 115 Comp. + 47 ALE) | 85.0% (93.8% TUTR) | 90.0% | 2.06 (`3.2e-3`) |
| **`langur` (`GTF-only`)** | 121.1 s | 1.28 GB | 291 (134 TUTR) | 83.2% (91.0% TUTR) | 85.0% | **3.13 (`2.8e-6`)** |
| `LABRAT` | 549.8 s | 69.36 GB | 379 | 77.8% | 81.0% | 1.49 |
| `STAR + APAlyzer` *(stranded `invert`)* | 928.0 s | 32.47 GB | 0 native / 147 `limma` | 91.2% (`limma`) | 91.5% | 1.44 |
| `QAPA` | 153.0 s | **0.98 GB** | NA native / 74 `limma` | 90.5% (`limma`) | 85.0% | 1.93 |
| `STAR + DaPars2` *(native `arm64`)* | 1,364.1 s | 32.47 GB | 0 native / 0 `limma` | — | 84.5% | 0.59 |

### 3. Cohort Calibration (`GENCODE v50`) & Additional Validated Regimes

- **100-Donor Geuvadis Scaling (`5.211 B` reads, `GENCODE v50`, AWS EC2 `m7i.4xlarge` Linux `x86_64`):** Quantifies all 100 donors in **39.8 min** (`23.9 s/donor`) at a flat **1.59 GB** anonymous RSS (`1.69 GB` `.psi.gz`, `0` BAMs; `44.4 s / 0.61 GB` for covariate delta). Ten center- and sex-stratified `50 vs. 50` null splits (`~ center + sex + null_grp`) yield **0.00 mean FPs/split** at `FDR ≤ 0.05, |ΔΨ| ≥ 0.10` (`0.30` at `|ΔΨ| ≥ 0.05`); biological contrast (`~ center + sex`) recovers `2/2` (`100%`) `chrX` spliced hits (*MSL3*) with `0` autosomal calls and matches `edgeR` DGE across `72/73` shared sex-associated genes (`r = 0.998`).
- **Zero-STAR *TDP-43* Cryptic Exons (`PRJEB42763`, `779.7 M` reads, `GENCODE v50`, AWS EC2 `m7i.4xlarge`/`m7i.8xlarge` Linux `x86_64`):** `langur run --pas --discover` completes discovery, quantification, differential testing, and ORF/NMD annotation in **10.5 min** at **5.2 GB** peak RSS (`3.7 GB` `RssAnon`, **5.5×–7.3× faster** and **6.2× lower RAM** than `STAR` + `LeafCutter`/`MAJIQ v3`/`rMATS-turbo`), returning a focused set of `246` significant events with the ALS-associated *STMN2* cryptic exon ranked **#1 by `|ΔΨ|`** (`+0.806`, `FDR = 2.59e-5`) alongside canonical targets (*POLDIP3*, *AGRN*, *PFKP*, *KCNQ2*, *ELAVL3*) and NMD cryptic exons (*CEP72*, *STRA6*), with the highest raw flanking ±300 bp `(UG)5+`/`(UG)6+` incidence (`4.1% / 2.8%`; `OR = 1.96 / 2.23`).
- **LRGASP WTC11 PacBio HiFi (`91.6 M` raw reads, `GENCODE v38`):** Builds the `v38` index in **9.5 s** (`1.04 GB`) and runs in **32.2 s at 1.16 GB RAM** (auto-rescuing `+4.25 M` Nextera adapter-contaminated pairs; `27.1 s / 0.98 GB` with `--no-adapter-rescue`), `11.5×–16.3×` faster than `STAR + MAJIQ v3 / rMATS-turbo` (`10.0×–11.8×` faster at `12.3×` lower max RSS / `20.6×` lower `RssAnon` on Linux `x86_64`). Achieves `r = 0.957 / MAE = 0.065` across `3,672` 6-way shared PacBio HiFi events (and matches `STAR + MAJIQ v3` on MAJIQ's own 12,899 SJ LSVs: `MAE = 0.065` vs. `0.063`).
- **Stranded *PTBP1* KD (`255.3 M` reads, `GENCODE v38`):** On K562 *PTBP1* KD, finishes in `94.3 s` at `1.02 GB RAM` (`eCLIP OR = 10.4, p = 2.7e-8`) while eliminating `201` antisense-bleed genes.
- **Integrated DGE (`--dge`), Circular RNA (`--circ`) & Synthetic Microexons:** Built-in `NB-QLF` tracks `edgeR::glmQLFTest` across four human cohorts (`r = 0.948–0.9999`, `3.29 s` for 100 donors); `--circ` on HeLa RiboMinus (`234.9 M` reads) matches `CIRCexplorer2` (`499/500 = 99.8%`) and `CIRI2` (`r = 0.973` linear) in `114.6 s`; `3–27 bp` synthetic microexons achieve `MAE = 0.0192` (`r = 0.9952`).
- **`v1.7.1` Built-In Forensic QC by Default, `cohort-qc`, & Pure-Rust Stats (`genomics-rs 0.1.2`):** Drops `statrs` completely (pure-Rust `genomics_core::stats`), feature-gates `noodles` behind `langur-core`'s optional `default = ["bam"]` feature, and enables zero-download built-in forensic QC out of the box in `langur quant` (`180` GRCh38 DepMap/CCLE SNPs × `1,042` cell lines, VerifyBamID contamination, 8 lab *Mycoplasma* + 6 viruses + 17 PerturbAtlas vector cassettes, RNA sex QC, SAMv1 BGZF `.fp_sites.tsv.gz`, and canonical 2-line `.qc.tsv`; override with `-d/--db <.gann>` for the full companion panel, or disable with `--no-qc`), plus `langur cohort-qc` (`-i/--inputs`, `-o/--out`, `--kinship-min-dp`, `--min-shared-sites`) for 4-way cross-assay kinship alongside `loris`, `spurfowl`, and `drongo`.
- **`v1.7.0` `genomics-core 0.1.1` Architecture Upgrade:** Migrates shared container, BGZF, FASTQ/FASTA streaming, sequence, and stats primitives onto [`genomics-core 0.1.1`](https://crates.io/crates/genomics-core), achieving workspace-wide **`#![forbid(unsafe_code)]`** with **zero direct `memmap2`** and **dropping `needletail`** completely; backs `.lidx` with `ContainerReader` selective parallel CRC32 (`verify_sections_parallel_where`), routes all non-`--sam` SE/PE/interleaved/stdin/FIFO/FASTA streams through `PairedFastqReader::fill_seq_wave_unchecked` with automatic `>` FASTA sniffing, upgrades all `.gz` writers to SAMv1 `tabix`-indexable BGZF with Drop-guard EOF safety, and enforces Rust `1.87` MSRV with **0 bitwise changes** across all `quant` data tables (10M PE `-t 4`: `26.55 s` / `662 MB` peak footprint; 1M SE `-t 4`: `2.97 s`, `−0.82%` instructions; `delta -t 4`: `−8.9%` wall).
- **`v1.6.2` Bit-Exact Speed Upgrade (10 M PE `2×150 bp` GM12878, `GENCODE v50`, M4 Max, 0-bit output diffs):** Cuts end-to-end `langur quant` wall time by **−22.2% at `-t 4`** (`33.96 → 26.41 s` median, `1.29×` faster; paired `−7.13 s`, `9/9`, `p = 0.0039`) and **−28.0% at `-t 16`** (`14.55 → 10.48 s`, `1.39×` faster) via anti-diagonal & `i8` difference-encoded banded Gotoh, branchless/Bloom two-stage seeding, fused clean-ACGT minimizers (`align −14.5%`), degree-sorted SELL-4 parallel VBEM (`vbem −42.0%`), and intra-gene parallel event quantification (`events −46.2%`), accelerating both standalone `langur quant` and joint `langur-core` callers (`loris profile --emit-langur-quant`).
- **`v1.6.1` Performance & Memory Improvements (32.75 M PE `SRR8615581`, M4 Max 8T, 0-bit output diffs):** Cuts `langur quant` peak physical footprint by **−47.1%** (`1,546 → 817 MB`, **−49.2%** at 16T: `1,735 → 882 MB`) and `post_align` time by **−23.8%** (`13.81 → 10.53 s`), cuts `langur discover` peak footprint by **−31.7%** (`283 → 193 MB`, `−9.5%` wall), and cuts `langur annotate` peak footprint by **−34.4%** (`528 → 346 MB`, `−15.5%` wall).
- **Safety & Determinism:** `204/204` workspace tests on Linux `x86_64` and macOS `arm64`, `0` Clippy warnings, `6` `proptest` suites (`5,000` stress cases via `PROPTEST_CASES=1000`), Rust `1.87` MSRV, and workspace-wide `#![forbid(unsafe_code)]` across both `langur` and `langur-core` (zero direct `memmap2`, zero `needletail`, zero `statrs`).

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

- **Companion Tool — [Loris](https://github.com/koensci/loris):** Built directly on `langur-core`, **Loris** (`cargo install loris`) adds zero-BAM expressed SNV/indel/ITD calling, exon-boundary gene fusions, WASP-verified ASE & cis-ASTS, arm-level CNVs/amplicons, DepMap/CCLE cell-line authentication, and microbial/viral contamination screening — and supports single-pass `--emit-langur-quant` + `--emit-novel-sj` / `--emit-novel-pas` to run both pipelines from one alignment pass (including zero-disk stdin piping).
- **Lineage:** Independent Rust re-architecture building on the Contiguous Splice Graph framework pioneered by **Tim Sterne-Weiler** and colleagues in **Whippet** (*Molecular Cell*, 2018), alongside independent implementations of published methods from Salmon, edgeR, DESeq2, and MAJIQ. See **[Whippet2-turbo](https://github.com/koensci/Whippet2.jl)** ([DOI: 10.5281/zenodo.24519354](https://doi.org/10.5281/zenodo.24519354)) for the companion Julia 1.9 baseline.
- **AI-Assisted Development:** Google's Gemini models were used via Google Antigravity in implementing, optimizing, and testing the `langur` codebase and benchmarks.
- **Citation:** *Langur* (`v1.7.1`), Zenodo: https://doi.org/10.5281/zenodo.24615835.
- **License:** MIT (see [LICENSE](LICENSE)).
