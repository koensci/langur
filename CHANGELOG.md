# Changelog

## v1.0.1

Hardened multivariable Beta-Binomial GLM optimization for large human cohorts, gated tandem UTR (`TS`/`TE`) differential testing behind opt-in `--include-utr`, enforced workspace-wide `unsafe_code` lints with a 66-test adversarial and property-based verification suite, and fixed a debug-mode CI timeout. Maintains full `.lidx` binary index and `.psi.gz` schema compatibility with `v1.0.0`.

### Differential Splicing (`langur delta`)
* **Opt-in tandem UTR testing (`--include-utr`; `crates/langur-core/src/delta/cohort.rs`, `crates/langur-cli/src/cmd_delta.rs`):**
  * `langur delta` now tests canonical spliced event types (`CE`, `AA`, `AD`, `RI`, `AF`, `AL`, plus optional `--include-circ` for `BS`) by default while retaining `TS`/`TE` rows in `.psi.gz` for full Whippet schema parity.
  * Exploratory `TS`/`TE` testing is gated behind `--include-utr` in an independent Empirical Bayes and Benjamini–Hochberg stratum, leaving all canonical spliced statistics 100% bit-for-bit identical while accelerating 100-donor `delta` runs by 46%.
* **Safeguarded multivariable GLM optimization (`crates/langur-core/src/delta/glm.rs`, `crates/langur-core/src/delta/math.rs`):**
  * Fits the nested null GLM first and warm-starts the full model from $[\hat{\beta}_0, 0]$ to eliminate multivariable quasi-separation likelihood-ratio blowups.
  * Added Fisher-safeguarded exact observed Newton–Raphson curvature weights and gradient-ascent fallback for fast, reliable convergence on high-precision near-boundary events.
  * Capped subtracted Empirical Bayes sampling variance by Smyth's finite-df trigamma bound $\psi_1(\bar{d}_{\text{res}}/2)$ for cohort-size-invariant dispersion shrinkage.
  * Added automatic centering/scaling for ill-scaled continuous covariates and UTF-8 BOM/whitespace sanitization in design matrices (`crates/langur-core/src/delta/design.rs`).

### Safety, Hardening & Verification
* **Compiler-enforced memory safety (`crates/langur-cli/src/main.rs`, `crates/langur-core/src/lib.rs`):** Enforced `#![forbid(unsafe_code)]` across `langur-cli` and `#![deny(unsafe_code)]` across `langur-core` (leaving only a single scoped `unsafe` block for read-only `.lidx` `mmap` loading, immediately validated by magic header, section bounds, and payload `CRC32`).
* **Edge-case hardening (`annotation/`, `events/`, `graph/`, `index/`, `io/`):** Hardened GTF/FASTA parsing, BAM record filtering, `.lidx` binary header/offset/alignment validation, hostile/multi-member `.gz` FASTQ streaming, and `--batch` manifest parsing.
* **Test suite & CI (`crates/langur-core/tests/stress_edge_cases.rs`, `crates/langur-cli/tests/cli_edge_cases.rs`, `crates/langur-core/tests/delta_glm.rs`):**
  * Expanded workspace verification to **66 automated tests** (including 5 `proptest` property-based suites across all four subsystems, verified at `PROPTEST_CASES=1000` / 5,000 randomized cases) with zero Clippy warnings (`-D warnings`).
  * Relaxed the *TTN*-scale mega-gene stress-test wall-clock budget under `cfg!(debug_assertions)` (`120 s` debug vs. `15 s` release) to eliminate shared GitHub Actions runner debug flakes.

### Documentation & Tooling
* **100-donor Geuvadis & Linux `x86_64` benchmarks (`README.md`, `docs/WHITEPAPER.md`):** Added 100-donor multi-center Geuvadis scalability and asymptotic calibration benchmarks (5.21 billion reads, 1.49 h, 1.73 GB flat `RssAnon`, 4.53% / 0.90% empirical FPR on 10 stratified 50v50 nulls) and independent Linux `x86_64` (`m7i.4xlarge`) verification.
* **Agent skill (`.agents/skills/langur/`):** Added the `langur` agent skill and reference documentation, updated for `v1.0.1` and `--include-utr`.

---

## v1.0.0

Initial stable release of **Langur**, a clean-room Rust Contiguous Splice Graph (CSG) RNA-seq quantification and differential splicing engine.

### Core Pipeline (`langur index`, `langur quant`, `langur delta`, `langur inspect`)
* **Zero-copy `.lidx` splice-graph indexing (`langur index`):** Partitions annotated exons (plus optional `--bam` novel splice junctions) into minimal $5' \to 3'$ CSG nodes covering `CE`, `AA`, `AD`, `RI`, `AF`, `AL`, optional `BS`, and `TS`/`TE`, indexed with canonical odd-$k$ minimizers ($k = 17, w = 8$) and selective genomic decoys into a 64-byte-aligned `CRC32`-checksummed `mmap` file (`< 1 ms` load time, ~1.1 GB on GRCh38).
* **Deterministic hybrid alignment & two-stage quantification (`langur quant`):**
  * Parallel FASTQ streaming (`igzip -dc` with `zlib-ng` fallback) with strict file-order merging for bit-for-bit determinism across thread counts and `--batch` runs, supporting single-end, paired-end, unstranded, FR (`--stranded`), and RF (`--stranded-reverse`) libraries.
  * Hybrid SIMD ungapped + stack-banded Gotoh affine-gap X-drop alignment with 1-SNP splice-boundary jumps, exact microexon boundary scoring, and strict-inequality genomic decoy screening ($S_{\text{decoy}} > S_{\text{CSG}}$).
  * Stage 1 SQUAREM-accelerated joint connected-component variational Bayes EM (`CC-VBEM`) with unified 5'-hexamer and 20-bin GC bias correction for Salmon-concordant gene and isoform TPMs; Stage 2 local CSG $\Psi$ quantification with targeted collapsed Gibbs sampling (`Inf_Var`, column 15) at complex ($K_n \ge 2$) splice hubs.
* **Covariate-aware Beta-Binomial GLM (`langur delta`):** Arbitrary DESeq2-style multivariable formulas (`--design`, `--formula`, `--test`), complex-hub `Inf_Var` observation down-weighting, Cox–Reid Empirical Bayes dispersion shrinkage, condition-blind non-constitutive independent filtering, and finite-sample $F$-LRT p-values with Benjamini–Hochberg FDR.
* **Cross-platform CI & benchmarks:** Added Linux (`x86_64`) and macOS (`arm64`) GitHub Actions CI and full GRCh38 benchmarks across LRGASP WTC11 (PacBio HiFi ground truth), Geuvadis multi-center cohorts, ENCODE K562 PTBP1 KD + eCLIP, and 3–27 bp microexon stress tests.
