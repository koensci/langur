# Changelog

## v1.8.1

Syncs **[`genomics-core 0.2.1`](https://crates.io/crates/genomics-core)**, **[`genomics-qc 0.2.1`](https://crates.io/crates/genomics-qc)**, and **[`genomics-anno 0.2.1`](https://crates.io/crates/genomics-anno)**, expanding the zero-setup built-in GRCh38 forensic panel to **2,000 SNPs × 1,067 cell lines** (1,042 DepMap + 15 workhorse lines incl. HeLa/HEK293T/GM12878 + 10 Ewing sarcoma lines) across `langur quant`, `langur qc`, and `langur cohort-qc`.

---

## v1.8.0

Major accuracy, memory, and throughput release synced with **[`genomics-core 0.1.7`](https://crates.io/crates/genomics-core)**, **[`genomics-qc 0.1.7`](https://crates.io/crates/genomics-qc)**, and **[`genomics-anno 0.1.7`](https://crates.io/crates/genomics-anno)** (`213/213` release tests, `0` Clippy/MSRV warnings, strict `-t 1 == -t 8 == -t 16` SHA-256 bit-identity):

* **Retained Intron (`RI`) Intron-Body Pooling & Symmetric PCR-Stack Capping (`events/psi.rs`, `io/pipeline.rs`):** Pools length-normalized intron-body reads (`local_node_cnt`) with exact SE/PE fragment-start effective length (`EventConfig::mean_frag_len`) and unobserved-boundary accounting on clean `RI` nodes, guarded by mandatory boundary support and a smooth quadratic snoRNA/internal-exon spike & 5'-IPA bleed cap; removes asymmetric PCR-stack capping on annotated `RI` boundaries. On 10M PE GM12878, narrows median RI 90% CI width by **−26.1%** (`0.1024 → 0.0757`) while keeping 99.993% of non-RI events and all 7 non-PSI data/forensic files 100% SHA-256 bit-identical.
* **`16–30 bp` *De Novo* Microexon Recall (`discover.rs`):** P1 partner completion now combines existing 1-step intronic junction support with spanning clips, allows `<= 1` mismatch across `>= 28 bp` clips (keeping `0-mm` on `< 10 bp` suffixes) and canonical `GC-AG` in addition to `GT-AG`, and defers `mm1 > 0` 1-step hits so strictly lower-mismatch canonical 2-step microexon rescue wins.
* **Zero-Copy Delta-Augment Indexing (`index/build.rs`, `index/minimizer.rs`, `cmd_index.rs`, `cmd_run.rs`):** Adds `langur index --augment-from <base.lidx>` (auto-wired in `langur run --discover`) to reuse mmap'd selective decoy sequences and minimizers directly while purging only decoys colliding with newly added CSG nodes, skipping the Pass-2 full-genome decoy rescan (`5.5×` fewer instructions, `-43%` peak footprint on synthetic 40 Mb benchmark) and lowering `DECOY_COMPACT_BASE_WATERMARK` from `1_048_576` to `262_144`.
* **Parallel Stage-8 Output Writers & Worker-Side PSI Formatting (`events/psi.rs`, `io/writers.rs`, `io/pipeline.rs`, `quant/shard.rs`):** Moves `.psi.gz` TSV formatting onto Rayon event workers (`stream_all_events_formatted`), runs independent Stage-8 BGZF/forensic writers concurrently via `rayon::scope`, and parallelizes `.jnc.gz` sorting and Wave-0 hexamer collapse — cutting `write` wall time **3.3×** (`0.96 → 0.29 s` at `-t 16` on 10M PE GM12878, `10.50 s` total with built-in QC).
* **Forensic QC Sync (`genomics-rs 0.1.7`):** Inherits all `genomics-core`/`genomics-qc`/`genomics-anno 0.1.7` forensic QC accuracy fixes across `langur quant`, `langur qc`, and `langur cohort-qc`.

---

## v1.7.6

Syncs **`genomics-core 0.1.6`**, **`genomics-qc 0.1.6`**, and **`genomics-anno 0.1.6`**, upgrading the built-in DepMap/CCLE authentication panel to **1,057 cell lines** (adding 15 common workhorse lines including HeLa, HEK293T, and GM12878 with `ACH-*` → canonical `CellLineName` resolution), `--interleaved` FASTQ singleton re-sync, and SV40 `Immortalization_Vector` separation in `langur quant`, `langur qc`, and `langur cohort-qc`.

---

## v1.7.5

Syncs **`genomics-core 0.1.5`**, **`genomics-qc 0.1.5`**, and **`genomics-anno 0.1.5`** and updates the bundled agent skill (`.agents/skills/langur/SKILL.md`).

---

## v1.7.4

Syncs **`genomics-core 0.1.4`**, **`genomics-qc 0.1.4`**, and **`genomics-anno 0.1.4`**, bringing deep-WES mixture gating, cross-species breadth floor, `Assay_Inferred` parsing, low-depth cross-assay kinship, tightened RNA `male_y` sex floor, non-`Trace` `Mouse_Pct` reporting, and parallel `cohort-qc` to `langur quant`, `langur qc`, and `langur cohort-qc`.

---

## v1.7.3

Adopts **[`genomics-core 0.1.3`](https://crates.io/crates/genomics-core)**, **[`genomics-qc 0.1.3`](https://crates.io/crates/genomics-qc)**, and **[`genomics-anno 0.1.3`](https://crates.io/crates/genomics-anno)** and adds **`langur qc`** — a fast, alignment-free, zero-index forensic QC subcommand for raw FASTQ/FASTA/stdin streams (`~2.4 s / ~28 MB RSS` on 5M PE reads, `-t 1 == -t 4` bit-identical, `210/210` release tests, `0` Clippy/MSRV warnings).

### Alignment-Free Forensic QC (`cmd_qc.rs`, `quant/forensic.rs`)
* **New `langur qc` subcommand (`cmd_qc.rs`, `main.rs`):** Runs zero-index, alignment-free DepMap/CCLE cell-line authentication, reference-free contamination estimation, *Mycoplasma*/viral/17-cassette vector screening, and genetic sex QC directly on raw SE, PE (`-1/-2`), `--interleaved`, or stdin (`-`) FASTQ/FASTA streams (`--max-reads`, `--assay auto|rna|dna`, `--min-bq`, `--sample-name`, optional `-d/--db <.gann/.lann>`, global `-t/--threads`), emitting `.qc.tsv`, SAMv1 BGZF `.fp_sites.tsv.gz`, `.fingerprint.tsv`, and `.microbial.tsv` directly compatible with `langur cohort-qc`.
* **`FingerprintPanel::snp_ref_alt_bases` (`quant/forensic.rs`):** Implements `snp_ref_alt_bases` on `AnnFingerprintPanel` and `BareOwnedFpPanel` for full `genomics-qc 0.1.3` compatibility.

---

## v1.7.2

Fixes a local splice-graph quantification bug where unclosed 5'-/3'-UTR bridge tails or strong 3'-coverage gradients across long shared constitutive trunks could hijack local EM/Gibbs path weights (e.g., `CTNNB1` Node 17 dropping from `~0.99` to `0.40–0.52` on 1–3 reads of a long-range skipping edge), while accelerating the `events` stage by **−21%** (`1.01 → 0.80 s` at `-t 8` on 10M PE GM12878) and keeping `.apa.gz`, `.gene.tpm.gz`, `.isoform.tpm.gz`, and `.jnc.gz` 100% SHA-256 bit-identical (`209/209` release tests, `0` Clippy/MSRV warnings, strict `-t` bitwise determinism).

### Local Splice-Graph Topology & EM/Gibbs Robustness (`events/psi.rs`, `events/gibbs.rs`)
* **Exact DAG bubble-closure pruning (`quantify_spliced_node`):** Buffers left/right outward bridge sweeps and retains only bridges reachable from initial anchor vertices (`src < node` ascending for left; `dst > node` descending for right), cleanly pruning dead-end open 5'-UTR TSS ladders and 3'-UTR APA tails while preserving all closed multi-exon skips (`LTBP2` `15..34`).
* **Unique-edge + event-edge-bottleneck Poisson rate cap (`solve_local_path_em_with_plan`, `sample_complex_event_gibbs_runs_with_plan`):** Caps per-path EM/Gibbs rates using each path's gradient-aware Poisson upper bound anchored to its own unique edges (preventing downstream shared APA drops from crushing high-coverage unique edges) or, for zero-unique-edge combinatorial paths, its tightest event-defining edge (preventing 1-read junctions from stealing constitutive upstream/downstream trunks while leaving balanced `K3+` paths uncapped), preserving `ci_lo <= psi <= ci_hi` and 100% backwards-compatible `langur-core` public API.
* **Universally-shared edge exclusion (`quantify_spliced_node`):** Excludes edges shared by every inclusion and exclusion path (`num_compat == n_tot`) from `eff_len` and `ambig_groups` (retaining them in column 14 `Edges`).
* **Genome-wide verification (10M PE GM12878, GENCODE v50):** Across `200,825` quantified events (`Total_Reads >= 10`), median `|ΔPSI| = 0.0000`, `94.25%` exact-identical, p99 `|ΔPSI| = 0.0188`, and all top 10 shifts (`RACK1`, `PRDX1`, `FTH1`, `RPL31`, `HNRNPA1`, etc.) verified as genuine open-tail or shared-trunk artifact fixes.

---

## v1.7.1

Adopts **[`genomics-core 0.1.2`](https://crates.io/crates/genomics-core)**, **[`genomics-qc 0.1.2`](https://crates.io/crates/genomics-qc)**, and **[`genomics-anno 0.1.2`](https://crates.io/crates/genomics-anno)**: drops `statrs` completely in favor of pure-Rust stats, feature-gates `noodles` behind `langur-core`'s optional `default = ["bam"]` feature, enables zero-download built-in DepMap + lab *Mycoplasma*/viral/17-vector forensic QC by default in `langur quant` (with `--no-qc` opt-out and `-d/--db <.gann>` full override), and adds unified `langur cohort-qc` for 4-way cross-assay donor-identity kinship alongside `loris`, `spurfowl`, and `drongo` (`204/204` release tests, `0` Clippy/MSRV warnings, `0`-bit quant table drift).

### `genomics-rs 0.1.2` Pure-Rust Stats, Optional `bam` Feature, Built-In Forensic QC & `cohort-qc`
* **Complete `statrs` removal (`quant/vbem.rs`, `events/psi.rs`, `delta/{math,glm,dge,eb_posterior}.rs`):** Migrates all remaining `digamma`, `FisherSnedecor`, `Beta`, and `Normal` calls to pure-Rust `genomics_core::stats::{digamma, normal_cdf, normal_inverse_cdf, f_dist_sf, beta_inverse_cdf}`, removing `statrs` entirely from `Cargo.lock`.
* **Optional `bam` feature gate in `langur-core` (`crates/langur-core/Cargo.toml`, `annotation/bam.rs`):** Moves `noodles` behind `default = ["bam"]` so downstream library callers (`loris`) can depend on `langur-core` with `default-features = false` while the `langur` CLI keeps full `langur index --bam` support unchanged.
* **Built-in forensic QC by default in `langur quant` (`quant/forensic.rs`, `io/pipeline.rs`, `cmd_quant.rs`):** Runs zero-download DepMap/CCLE cell-line authentication (`180` GRCh38 SNPs × `1,042` cell lines), reference-free contamination estimation, unmapped-read *Mycoplasma* (8 lab species) / viral (6 viruses) / 17-cassette PerturbAtlas vector screening, and RNA genetic sex QC out of the box, emitting SAMv1 BGZF `.fp_sites.tsv.gz` (bare-chrom normalized), `.fingerprint.tsv`, `.microbial.tsv`, and deterministic 2-line horizontal `.qc.tsv` (10 canonical leading columns). Pass `-d/--db <file.gann>` (also `.lann`/`.sann`) to override with the full companion panel, or `--no-qc` to disable (`QuantConfig::default().enable_builtin_qc` remains `false` so library callers never double-run QC).
* **Unified `langur cohort-qc` (`cmd_cohort_qc.rs`, `main.rs`):** Adds `langur cohort-qc -i/--inputs <INPUTS>... -o/--out <OUT> [--kinship-min-dp 10] [--min-shared-sites 15]` delegating directly to `genomics_qc::cohort::run_cohort_qc` for 4-way cross-assay cohort QC, KING-robust pairwise kinship, and sample-swap detection.

---

## v1.7.0

Migrates Langur's shared binary container, SAMv1 BGZF writers, flat-buffer FASTQ/FASTA streaming, SIMD DNA sequence kernels, and pure-Rust statistical primitives onto **[`genomics-core 0.1.1`](https://crates.io/crates/genomics-core)**, achieving workspace-wide **`#![forbid(unsafe_code)]`** with **zero direct `memmap2`**, **dropping `needletail` completely**, and enforcing **Rust `1.87` MSRV** across all targets (`202/202` release tests, `0` Clippy warnings, strict `-t` bitwise determinism across compressed `.gz` outputs, and 100% `.lidx` v2 binary compatibility).

### `genomics-core 0.1.1` Consolidation & Zero-`unsafe` Safety
* **Workspace-wide `#![forbid(unsafe_code)]` & `ContainerReader` (`index/format.rs`, `lib.rs`):** Drops direct `memmap2` and backs `MmapIndex` with `genomics_core::container::ContainerReader<IndexHeader>`, delegating decoy-aware selective parallel CRC32 validation to `ContainerReader::verify_sections_parallel_where` while preserving O(1) `[SectionEntry; 22]` hot-path lookups, 0-byte `InvalidIndex` pre-checks, and inter-section/trailing 64-byte zero-padding verification via `ContainerReader::as_bytes()`.
* **Wave-batched FASTQ/FASTA streaming & `needletail` removal (`io/fastq.rs`, `io/pipeline.rs`, `discover.rs`):** Routes all non-`--sam` single-end and paired-end inputs (separate R1/R2, `--interleaved`, stdin `-`, FIFOs, multi-lane `,`, plain/gzip, `--force-gz`, and `>` FASTA) unconditionally through `genomics_core::io::fastq` (`*_with_force_gz`, automatic `>` FASTA sniffing, and `PairedFastqReader::fill_seq_wave_unchecked`), replacing the sole `--sam` FASTA fallback with a lightweight streaming `FastFastaReader` and removing `needletail` from the dependency tree.
* **SAMv1 BGZF writers, SIMD `seq`, and pure-Rust `stats` (`io/writers.rs`, `seq.rs`, `delta/{math,glm,dge}.rs`, `quant/vbem.rs`):** Upgrades all `.gz` outputs across `quant`, `delta`, `annotate`, and `index` to `genomics_core::io::bgzf::BgzfWriter` (with 28-byte SAMv1 EOF Drop guard); delegates `is_clean_upper_acgt`, `revcomp_clean_upper_acgt_into`, `append_revcomp_normalized`, `revcomp`, and 32-base unrolled `unpack_2bit_into` to `genomics_core::seq`; adopts unrolled Lanczos `ln_gamma`, NaN/Inf-safe `benjamini_hochberg`, and `chi2_sf` (replacing all `statrs::distribution::ChiSquared` sites).
* **Rust `1.87` MSRV (`Cargo.toml`, `crates/*/Cargo.toml`):** Declares `rust-version = "1.87"` workspace-wide and replaces post-1.87 `slice::as_chunks` / `as_rchunks` calls with MSRV-clean `chunks_exact` / `rchunks_exact`.

---

## v1.6.2

Delivers a **drop-in, 100% bit-exact `-22.2%` wall-clock speedup at `-t 4` (`33.96 → 26.41 s` median; `-7.13 s`, `9/9`, `p = 0.0039` paired) and `-28.0%` at `-t 16` (`14.55 → 10.48 s`)** on `10M` PE `2×150 bp` GM12878 (`GENCODE v50`) across both standalone `langur quant` and joint `langur-core` callers (including `loris profile --emit-langur-quant`). Maintains **0 bitwise output differences** across all `.gz` outputs, **100% `.lidx` v2 binary index compatibility**, **100% backwards-compatible `langur-core` public API**, zero new dependencies, and `#![deny(unsafe_code)]` / `#![forbid(unsafe_code)]`.

### Alignment, Seeding & Sequence Unpacking (`align_secs`: `23.46 → 20.06 s`, `−14.5%`)
* **Anti-diagonal & `i8` difference-encoded banded Gotoh DP (`align/extend.rs`):** Replaces the row-wise 3×8 Kogge-Stone prefix-max DP with an anti-diagonal banded Gotoh kernel (`−1.12 s`) plus an exact `i8` difference-encoded banded Gotoh kernel (`−0.37 s`) and specialized clean-exon ungapped scan / shift screening (`−0.41 s`).
* **Two-stage seeding & paired fast-path batching (`align/seed.rs`, `align/paired.rs`, `align/adapter.rs`):** Adds upfront branchless Pass-1 and selective Bloom Pass-2 candidate filling (`−0.51 s`), batches paired fast-path minimizer lookups in `try_fast_inline_pair` (`−0.48 s`), and caches per-candidate normal-loop pass status to accelerate deferred paired-end adapter rescue (`−0.49 s`).
* **Fused clean-ACGT minimizer extraction & SIMD revcomp (`seq.rs`):** Fuses clean-ACGT verification into `w=8` minimizer extraction and vectorizes reverse-complement normalization (`−0.51 s`).

### Post-Alignment Parallelism & VBEM (`vbem_secs`: `−42.0%`, `events_secs`: `−46.2%`)
* **Degree-sorted SELL-4 parallel VBEM (`quant/vbem.rs`):** Reorganizes parallel VBEM SpMV layout/indexing/reductions (`−0.64 s`) and packs equivalence classes into degree-sorted SELL-4 processing 4 independent ECs per step (`−1.31 s`), cutting `vbem_secs` from `4.41 → 2.56 s` (`1.72×` faster).
* **Intra-gene parallel event quantification (`events/psi.rs`):** Parallelizes independent per-node splicing quantification inside large genes (`−1.71 s`), cutting `events_secs` from `4.76 → 2.56 s` (`1.86×` faster).

---

## v1.6.1

Delivers **bit-exact peak physical footprint reductions across `quant` (−47.1% at 8T / −49.2% at 16T), `discover` (−31.7%), and `annotate` (−34.4%)**, **`-23.8%` faster `langur quant` post-alignment (`events` −32.8%, `vbem` −11.0%)**, **zero-overhead single-pass `langur-core` library hooks** enabling joint `Loris + Langur quant + novel-SJ/PAS` profiling from one alignment pass, **`SeedScratch` Pass-1 summary & `decoy_mins_fresh` flags**, and **configurable output gzip compression (`QuantConfig::gzip_level` / `langur quant --gzip-level`)**. Maintains **100% `.lidx` v2 binary index compatibility**, **0 bitwise output differences** on standalone subcommands, and `#![deny(unsafe_code)]` / `#![forbid(unsafe_code)]`.

### Memory & Post-Alignment Speed (`quant`, `discover`, `annotate`, `index`, `run`)
* **`langur quant` memory & post-alignment acceleration (`quant/`, `events/`, `io/pipeline.rs`):** Cuts peak physical dirty footprint on 32.75M PE `SRR8615581` by **−47.1% at 8T (`1,545.6 → 817.4 MB`)** and **−49.2% at 16T (`1,735.2 → 881.9 MB`)**, and reduces `post_align_secs` by **−23.8% (`13.81 → 10.53 s`, paired verified 9/9 `p = 0.0039` at both 8T and 1T)** via `EventRng`/Gibbs acceleration (`events_secs` `8.66 → 5.82 s`, −32.8%) and `VbZeroCache` VBEM optimization (`vbem_secs` `3.63 → 3.23 s`, −11.0%), with 0-bit output diffs across all 6 `.gz` tables.
* **`langur discover`, `langur annotate`, `index` & `run` peak footprint cuts (`discover.rs`, `annotate.rs`, `index/build.rs`, `cmd_run.rs`):** Cuts `discover` (32.75M PE + `--pas-out`, 8T) peak footprint by **−31.7% (`282.7 → 193.2 MB`)** and wall time by **−9.5% (`11.61 → 10.51 s`)**; cuts `annotate` (248k GRCh38 events + GENCODE v50) peak footprint by **−34.4% (`527.6 → 345.9 MB`)** and wall time by **−15.5% (`3.93 → 3.32 s`)**; drops Pass-1 structures early in `index/build.rs` and `cmd_run.rs`.
* **Configurable `.gz` compression (`io/writers.rs`, `io/pipeline.rs`, `quant/apa.rs`, `cmd_quant.rs`):** Exposes `QuantConfig::gzip_level` (`0..=9`, default `1` = `flate2::Compression::fast()` via `zlib-ng`), `*_with_compression` writer variants, and `langur quant --gzip-level <0-9>` while keeping default `.gz` outputs bit-identical to `v1.6.0`.

### Single-Pass `langur-core` Library Hooks & `SeedScratch` Metadata
* **Streaming `quant` hooks (`io/pipeline.rs`, `quant/shard.rs`):** Exposes `probe_strand_and_adapters_{paired,single}[_with_counts]`, shared-reference `record_{paired,single}_outcome_into_shard`, `SampleCounts::{new, lock_primer_weights}`, and owned-count `finish_quant_from_counts` (zero logic duplication with `quantify_sample_with_apa`, verified byte-identical on all 6 `.gz` outputs).
* **Single-pass `discover` sidecar hooks with `pass1_gene_count == 0` fast-skip (`discover.rs`):** Exposes `SinglePassDiscoverCollector`, `SinglePassDiscoverWorker`, `build_discover_{paired,single}_align_cfgs`, `observe_{paired,single}_outcome_for_discover`, and `resolve_single_pass_discover` (0-ns skip on clean unclipped `Mapped` reads, explicit `pass1_gene_counts: Option<(u32, u32)>` / `Option<u32>` skipping redundant fallback re-alignment on 0-hit `Unmapped` mates — including one-sided intronic/cryptic pairs — while preserving full fallback on `DecoyFiltered` and `< 12 bp` short-mate pairs).
* **Zero-cost `SeedScratch` summary fields (`align/seed.rs`, `align/paired.rs`, `align/extend.rs`):** Adds `pub pass1_gene_count: u32`, `pub pass1_max_hits: u32`, and `pub decoy_mins_fresh: bool` so downstream callers (such as Loris `0.2.0`) can skip redundant `.lidx` minimizer and decoy table re-probing.

---

## v1.6.0

Delivers **zero-BAM clinical/FFPE complexity & APA-viability QC**, **expanded `6–36 bp` microexon discovery (`P1, P2, P4, P5`) and exact `3–12 bp` double-junction microexon PSI calibration**, **Intronic Polyadenylation (`IPA`) support** (`EdgeMotif::IPA` with isolated BH stratum for annotated composite donor-readthrough + `langur index --sj --pas` for *STMN2*-style de novo spliced IPA), **opt-in gene-selective `GTF + Discovered PAS` APA fallback (`--pas-merge-gtf`)**, **3'-UTR dEJC NMD, Lindeboom `NMD_Escape`, and decoupled Splicing × DGE `Mechanism_Tag` annotation** across `annotate` and `report`, **FDR-first gene-summary `Top_Node` selection**, and **bit-exact `2.48×` lower peak RSS / `2.20×` faster `langur index`** (`7.23 → 2.91 GB` / `17.64 → 8.02 s` on full `GRCh38 + GENCODE v50`) plus shared single-buffer `StreamingFastaReader` (`index`/`discover`/`annotate`) and byte-level `annotate` GTF scanning. Maintains **100% `.lidx` v2 binary index compatibility** with `v1.5.0`. Independently audited across every milestone (**`188/188` workspace tests**, `0` Clippy warnings).

### Intronic Polyadenylation (`IPA`) & Atlas-Free Hybrid `GTF + Discovered PAS` APA
* **Annotated composite / donor-readthrough IPA (`EdgeMotif::IPA`, `"IPA"`):** Reclassifies `(LL, SR)` intronic readthrough tails (previously `NA`) dynamically from packed `.lidx` v2 `EdgeType`s with zero index rebuild required, adds single-position PCR-stack capping alongside `RI` (`events/psi.rs`), isolates `"IPA"` in its own BH stratum when `>= 20` events (`delta/cohort.rs`, `delta/glm.rs`), adds a dedicated contiguous donor-readthrough Mini-Sashimi schematic in `langur report`, and fixes `5UTR` `AL`/`IPA` annotation in `annotate.rs` so premature polyadenylation upstream of the start codon reports `Start_or_Stop_Altered` instead of `UTR_Only`. Keeps terminal 3'-UTR APA (`quant/apa.rs` Rule `D1`) completely uncontaminated.
* **De novo spliced IPA bounding (`langur index --sj ... --pas <bed>`):** Accepts optional `--pas` / `--pas-min-score` alongside `--sj` (auto-wired in `langur run --discover`) to bound strictly novel intronic orphan acceptors (`+` `novel_acc`, `-` `novel_don`) into exact `AL` terminal exons instead of stretching 10–100 kb to the next exon as `AA`, guarded by immutable merged-exon checks (protecting mid-exon acceptors), 1-bp cryptic CE exclusion, `>= 250 bp` downstream boundary clearance (protecting *SF3B1*/U2AF1 novel `AA` sites), and bounded `[+50, min(+3000, boundary - 100)]` PAS windows.
* **Opt-in gene-selective `GTF + Discovered PAS` APA fallback (`--pas-merge-gtf`):** Adds opt-in `ApaConfig::merge_gtf_pas` (`--pas-merge-gtf` on `langur quant` and `langur run --discover` / `--pas`, off by default). When enabled, genes with `>= 1` unmasked passing BED PAS site on a valid exclusive 3'-UTR block stay purely BED-anchored, while genes with `0` passing exclusive-block BED hits fall back cleanly to annotated GTF terminal ends (useful for shallow cohorts with sparse `discover --pas-out` BEDs), while keeping default `langur run --discover` and curated external `--pas` atlases purely BED-anchored.

### Refined NMD/ORF Classifications & Splicing × DGE `Mechanism_Tag` (`annotate` + `report`)
* **Guarded 3'-UTR dEJC NMD (`annotate.rs`, `cmd_report.rs`):** Evaluates downstream 3'-UTR EJC-triggered NMD (`3UTR_NMD_on_Inclusion`, `3UTR_NMD_on_Exclusion`, `Frame_Effect = "3UTR_EJC"`, `Delta_AA = 0`) strictly on `RI`, non-interior `CE`, `AA`, and `AD` events downstream of an intact identical native stop codon (explicitly keeping `TS`/`TE`/`AF`/`AL`/`IPA`, interior `CE`, missing-FASTA, and constitutive both-PTC 3'-UTR events as `UTR_Only`), summed into `manifest.summary.events_nmd_{inc,exc}` and highlighted in Mini-Sashimi `PTC` pills.
* **Additive non-breaking `NMD_Escape` column (`annotate.rs`):** Appends `NMD_Escape` (`None`, `Start_Proximal`, `Long_Exon`, `Start_Proximal;Long_Exon`, `NA`) right after `Consequence` without mutating any existing `Consequence` strings — requiring phase-0 `ATG` (`<= 150 nt`) for `Start_Proximal`, excluding merged `RI` inclusion exons from `Long_Exon` (`> 407 nt`), and using conservative intersection on `PTC_Both`.
* **Decoupled & tiered `Mechanism_Tag` + opt-in `langur annotate --dge`:** Decouples NMD and truncating-IPA concordance from `|Log2FC| >= 0.5` across both `langur annotate --dge` (`--fdr-cut`, `--dpsi-cut`, `--lfc-cut`, auto-wired in `langur run`, clobber-guarded) and live reactive sliders in `langur report` (`Poison_Exon_NMD_Down`, `NMD_Rescue_Up`, `IPA_Truncated_Down`, `IPA_Rescue_Up`, `NMD_Discordant`, `Poison_Exon_NMD_Likely`, `NMD_Rescue_Likely`, `Protein_Isoform_Switch`, `Termini_or_Cterm_Switch`, `Complex_Coupled`, `Splicing_Only`, `DGE_Only`, `Background`), with omnibus (`DF > 1`), continuous (`MeanPsi`/`Mean_TPM`), and partial-modality Marimo safety.

### Microexon Discovery (`6–36 bp`), Ultra-Short (`3–12 bp`) PSI Calibration & `delta` Refinement
* **Expanded `langur discover` microexon recall (`P1, P2, P4, P5`):** Adds adaptive `6 bp` exact partner-exon suffix for `12–36 bp` microexons (`GT-AG` only when suffix `< 10 bp`), lifts direct microexon scan span from `100 kb → cfg.max_intron` via early-exiting inline scan, adds 1-sided → 2-sided microexon completion (`>= 2` reads, `0 mm` partner suffix, skipping `> 36 bp` cryptic exons; keeping `MICROEXON_MIN_LEN = 6` to preserve `94%+` intronic microexon precision), and prevents CSG flank bleeding across spliceable `AA`/`AD`/`RI` boundaries (`graph/builder.rs`).
* **Ultra-short (`3–12 bp`) microexon PSI calibration (`events/psi.rs`, `align/extend.rs`, `quant/shard.rs`, `quant/vbem.rs`):** Implements exact double-junction overhang effective lengths (`edge_effective_length_with_jncs` with `hard_left`/`hard_right` guards and $O(1)$ short-flank extent capping), `3–7 bp` microexon 1-SNP passthrough, `AnnoJunction` `seen_diags` isolation, and bias-tracked `node_double_jnc` deduplication for physical `Total_Reads` and Kish variance-equivalent `CI_Lo/CI_Hi`, `Inf_Var`, and `K_n >= 2` Gibbs inputs (`0.0000` synthetic bias across `3–21 bp` annotated and `--sj` novel microexons).
* **`langur delta` hardening (`delta/glm.rs`, `delta/gene_summary.rs`):** Preserves `v1.5.0`'s battle-tested median depth-trended `BB-QLF` with `.max(s0_sq)` lower-floor moderation while isolating `"IPA"` into its own BH stratum (with `< 20`-event canonical pooling so tiny classes retain multiplicity control) and updating `gene_summary.rs` `Top_Node` selection to prioritize `FDR` before raw `Pvalue`.

### Bit-Exact `langur index`, `StreamingFastaReader` & `annotate` Performance
* **`2.48×` lower peak RSS & `2.20×` faster `langur index` (`index/build.rs`, `index/format.rs`, `index/minimizer.rs`, `index/decoy.rs`, `annotation/gtf.rs`, `graph/gc.rs`, `seq.rs`):** Streams `.lidx` v2 sections with incremental CRC32 and Windows-safe `Drop` cleanup, writes `.exons.tsv.gz`/`.paths.tsv.gz` concurrently from in-memory flat tables without reopening `.lidx`, radix-partitions and compacts CSG/decoy postings in 64 hash buckets, flattens Pass 1 splice graphs per chromosome, streams 8-wide SWAR/van Herk minimizers, switches `SelectiveCsgFilter` to a 64-bit word-blocked 4-bit Bloom filter, caches per-node GC histograms, and parses GTFs via zero-copy `fill_buf` + `memchr` + `u32` interning — cutting full `GRCh38 + GENCODE v50` (`644k` tx, `16T`) from `7.23 → 2.91 GB` peak RSS and `17.64 → 8.02 s` (`v50 basic`: `7.17 s` / `2.15 GB`) with 100% bit-identical outputs.
* **Cross-module `StreamingFastaReader` & `annotate` GTF acceleration (`io/fasta.rs`, `discover.rs`, `annotate.rs`):** Promotes the single-buffer FIFO-/BOM-/multi-member-bgzip-safe `StreamingFastaReader` into `io/fasta.rs` across `index`, `discover`, and `annotate` (eliminating `needletail`'s ~500 MB chr1 double-buffering), ports byte-level GTF scanning + gene-base filtering + `EINTR` retry into `annotate.rs`, and batches `.annotated.diff.gz` writes into 256 KiB buffers.

### Zero-BAM Clinical / FFPE Complexity QC & Bugfix Sweep
* **Clinical / FFPE complexity & `APA_Viable` QC (`quant/qc.rs`, `cmd_report.rs`):** Emits depth-invariant `Junction_Start_Entropy`, coupon-collector `Unique_Start_Ratio`, `Binary_CE_Frac`, and `APA_Viable` in `cohort_qc.tsv`, `.map.gz`, and `langur report` to flag PCR-jackpotted ultra-low-input FFPE and 3'-UTR-depleted exome-capture libraries automatically.
* **Correctness & CLI sweep (Milestone 0):** Fixed `langur run --no-apa` stale `.apa.gz` auto-loading, marginal `Psi_A`/`Psi_B` in interaction GLMs, GTF PAR_Y `(chrom, tx_id)` collisions / comma-separated tags / UTF-8 BOM, BAM cross-role & strand supplementation, strict `.psi`/`.psi.gz` glob matching, exact boundary `Inf_Var` inversion in `delta/cohort.rs`, anchor-side minimum splice overhang in `align/extend.rs`, untested row filtering & post-QR `df` in `.apa.diff.gz`, `--discover-min-frac` exposure on `langur run`, and `.lidx` auto-appending in `inspect`/`delta`.

---

## v1.5.0

Introduces the one-command end-to-end pipeline (**`langur run`**), streamlined CLI defaults & auto-wiring (removing 19 dev/ablation flags while defaulting `quant` to `--stranded auto`, bias correction ON, and APA ON), built-in **Wave-0 3'-adapter & 2-color NovaSeq poly-G detection, deferred soft-clip rescue, and `discover` clip suppression** (`Adapter_Pct`, `PolyG_Pct`, `Adapter_Rescued_Pct` in `cohort_qc.tsv`), dedicated **PAS-anchored 3'-UTR Alternative Polyadenylation (APA)** across `quant`, `delta`, `<out>.manifest.json`, and `report`, expanded zero-STAR `langur discover` with **de novo poly(A)-clip PAS discovery (`--pas-out`)**, cohort recurrence filtering (`--min-samples`), and 48 bp/minor-intron/microexon/mate-rescue cryptic sensitivity, **`.lidx` v2**, and bit-exact **`2.38×` faster `langur quant`** and **`2.19×` faster `langur discover`** (`3.86×` lower peak physical footprint). Audited across multiple adversarial rounds (**`157/157` workspace tests**, `0` Clippy warnings).

> **Index format note (`.lidx` v2):** `v1.5.0` upgrades the binary `.lidx` container to v2 (bucket-packed `u16` keys+slots, 8-byte compact decoys, decoupled lazy decoy table, precomputed `AnnoJunctionsByDst` and `NodeTxMask`, and per-section `CRC32`). Rebuild `.lidx` indexes with `langur index`; all downstream `.psi.gz`, `.gene.tpm.gz`, `.isoform.tpm.gz`, `.jnc.gz`, `.diff.gz`, `.gene.diff.gz`, and `.dge.diff.gz` schemas remain 100% backward compatible with `v1.1.0`–`v1.4.0`.

### One-Command Pipeline (`langur run`), Smart Defaults & Streamlined CLI
* **End-to-end orchestrator (`crates/langur-cli/src/cmd_run.rs`):** `langur run --samples samples.csv --formula "~ batch + condition" -o results/` orchestrates `index` (or reuses `-x`) → optional `--discover` (novel junctions + de novo PAS when `--pas` omitted + augmented `--sj` index) → `quant --batch` → `delta --all` → `annotate` (when `--gtf` + `--fasta` provided) → `report` in one command, while keeping all modular subcommands first-class for Snakemake/Nextflow/HPC pipelines.
* **Zero-boilerplate Layer 1 auto-wiring (`io/pipeline.rs`, `delta/design.rs`, `cmd_quant.rs`, `cmd_delta.rs`):**
  * `langur quant` now defaults to `--stranded auto`, 5'-hexamer + GC bias correction ON (`--no-biascorrect` to opt out), and PAS-anchored APA ON (`--no-apa` to opt out); hidden compatibility aliases (`--biascorrect`, `--apa`, `--stranded-reverse`) preserve existing scripts.
  * `langur quant --batch` supports minimal sample sheets without an `out_prefix` column (e.g., `sample,r1,r2,condition`), auto-deriving `<out_dir>/<sample>.*` and `<out_dir>/cohort_qc.tsv` via `-o <dir>` and resolving both cwd-relative and manifest-relative FASTQ paths.
  * `langur delta --design` auto-detects `file` / `Out_Prefix` when `--file-col` is omitted and auto-links `cohort_qc.tsv` into `<out>.manifest.json` without `--qc`.
* **Focused CLI surface & depth-conserving bias weights:** Removed 19 internal dev/ablation flags across `index`, `quant`, and `delta` (keeping all `langur-core` config fields intact), grouped all subcommand options into scannable `help_heading` sections, and renormalized foreground-weighted `primer_weight` and `gc_weight` means to `1.0` in `quant/bias.rs` so total read depth is conserved on shallow or low-diversity libraries.

### Dedicated PAS-Anchored 3'-UTR Alternative Polyadenylation (`quant`, `--pas`, `delta --apa`, `report`)
* **Terminal-3'-UTR segment EM quantification (`crates/langur-core/src/quant/apa.rs`):** Enabled by default in `langur quant` (automatic GTF terminal-exon PAS discovery; pass `--pas <PolyASite2.0/BED>` plain or `.gz` for curated/discovered cleavage atlases, or `--no-apa` to opt out). Performs CSG terminal-exon calibration (protecting upstream exons, exonic `RR` A3SS sites, and retained introns, while filtering donor-readthrough bleed when an exclusive multi-PAS `TUTR` exists), `100 bp` sliver clustering, gene-level adaptive relative BED score pruning, genomic downstream A-rich internal-priming masking, FLD-exact end-profile effective lengths, SQUAREM-accelerated monotonic-suffix EM, and deterministic Dirichlet-bootstrap `Inf_Var` to emit `<out>.apa.gz` (`Psi_Distal`, `PAU_Proximal`, `PAU_Distal`, `PAS_Coords`, `PAS_PAUs`, `APA_Type`).
* **Covariate-aware differential APA (`crates/langur-core/src/delta/apa.rs`):** `langur delta --apa` (auto-included by `--all` whenever sibling `.apa.gz` files exist) or `--apa-only` performs bidirectional cohort-wide active-span trimming (dead proximal heads and dead distal tails on `TUTR` genes with exact prefix read merging and `Inf_Var` re-estimation) and fits depth-trended `BB-QLF` with `Inf_Var` weighting, Student-$t_2$ `--eb-posterior`, and full multivariable/continuous/omnibus GLM support (`<out>.apa.diff.gz`), integrated directly into `<out>.manifest.json` and the interactive Marimo report's APA explorer tab (`langur report`).
* **5-Way ENCODE K562 CPSF6 KD Benchmark (`4` libraries = `140.5M` PE pairs, M4 Max 16T):** `Langur_PAS` led across sensitivity, directional purity, and orthogonal eCLIP support — **`8,113` tested**, **`1,294` FDR ≤ 0.05 calls (`89.3%` shortening)**, matched K562 CPSF6 eCLIP 3'-UTR enrichment **`OR = 2.53` (`p = 5.0e-8`)** (Top-100: **`99.0%` short, `OR = 3.64`, `p = 2.7e-3`**; Top-1000: **`92.2%` short, `OR = 3.07`, `p = 2.9e-10`**), **#1 Shared-5 AUROC (`0.5271`)**, **#1 Shared-5 Top-250 eCLIP OR (`2.31`)**, **`83.0%`** Shared-5 Top-300 consensus support, and **`32/34` (`94.1%`)** strong 4-tool consensus recall, completing quant + delta in **`89.1 s`** (`86.6 + 2.5 s`) at **`0.83 GB`** peak physical footprint (and default GTF-only APA tested `5,708` genes with `763` calls [`80.6%` short, eCLIP `OR = 2.52`, `p = 5.8e-5`], Top-100 eCLIP `OR = 3.91`, Top-250 `OR = 3.88` / `UGUA` `p = 6.1e-5` in `86.2 s` / `0.85 GB`, vs. QAPA `137.5 s`, LABRAT `272.0 s / 12.19 GB`, APAlyzer `1,115.9 s / 31.64 GB` incl. STAR, DaPars2 `1,493.8 s / 31.64 GB` incl. STAR).

### Zero-STAR Discovery v2 (`--pas-out`, `--min-samples`, Cryptic Sensitivity & `2.19×` Speedup)
* **De novo poly(A)-clip PAS discovery (`--pas-out`):** Detects unaligned 3' poly(A) clips in Pass 1 (filtering annotated splice-donor overhangs into A-rich exons and deduplicating short paired-end fragments), filters genomic internal priming across `[-9,+10]`/`[+1,+20]` in Pass 2, clusters cleavage peaks within ±15 bp (with sample-set union across overlapping genes), annotates canonical 12-hexamer PAS motifs in `[-40,-10]`, and writes PolyASite-2.0-compatible BED6+3 files directly consumable by `langur quant --pas`.
* **Cohort recurrence & expanded cryptic discovery (`--min-samples`, `--flank-pad`):** Added `--min-samples` joint per-sample `(sample_reads, sample_max_frac)` recurrence filtering for both novel junctions and de novo PAS clusters, plus 48 bp `u128` clips, `AT-AC` minor-intron motifs, mid-exon `AD`/`AA` clips, 2-step microexon jumps, `--flank-pad` (default `10,000 bp`) for cryptic first/last exons, and paired-end mate rescue.
* **Bit-exact `2.19×` speedup & `3.86×` lower peak memory (`discover.rs`, `align/extend.rs`):** Concurrent FASTQ chunk streaming with persistent workers, lossless `min_score_abs` pruning, strip-batched `NO_CLIP` early-out in Pass 1, single-pass SWAR ungapped segment scan, validated `.fai` per-thread seeking with flattened Rayon Pass 2 (`pass2: 1.75 s → 0.07 s`, `25×`), and query-filtered 20-bit bitset k-mer scanning. On 3M PE WTC11 (`16T`, SJ + `--pas-out`), total wall clock drops **`3.927 s → 1.796 s` (`-54.3%`, `2.19×`)** and peak physical footprint drops **`1,008 → 261 MB` (`3.86×`)** with zero bitwise output differences (`1T`: `8.302 s → 3.440 s`, `2.41×`).

### `.lidx` v2 Binary Index & `2.38×`+ Faster `langur quant`
* **`.lidx` v2 container (`index/{format,build}.rs`):** Bucket-packed `u16` keys+slots, 8-byte compact decoys, decoupled lazy decoy table (`open_no_decoys` for `discover`/`delta`), precomputed `AnnoJunctionsByDst` + `NodeTxMask`, per-section `CRC32`, and fast parallel index builder.
* **Bit-exact `langur quant` acceleration (`align/`, `quant/vbem.rs`, `io/`, `seq.rs`):** Compact SoA gene-candidate seeding with L1-resident `64`-slot `u64` gene table, 3-stage prefetch-batched minimizer lookup, compact branchless read-path minimizer extractor, bit-parallel small-indel shift pre-screen, in-process `zlib-ng` gzip streaming (removing subprocess pipe overhead), streamed chunk-pair workers with overlapped shard reductions, in-place banded Gotoh prefix DP with `i16` prefix-max, single-pass SWAR ungapped scan, minimum-viable-score pruning, single-exon exact fast path, weaker-mate-first extension, pair-batched decoy seeding, and parallel large-component CC-VBEM with reused CC graphs (`vbem: 0.35 s → 0.07 s`, `5×`). On 3M PE WTC11 (`16T`), `langur quant` drops **`4.913 s → 2.066 s` (`-57.9%`, `2.38×` faster)** with **`-16.0%`** lower peak physical footprint (`872 → 733 MB`) and zero bitwise mismatches; on full-depth WTC11 (`91.6M` reads, M4 Max `16T`), `langur index` builds GRCh38 `.lidx` v2 in **`9.51 s`** (`1.04 GB` disk), `langur quant` completes end-to-end (with default `--stranded auto`, `--biascorrect`, and 11,784-gene APA) in **`26.66 s`** (`3.43M reads/s`) at **`0.95 GB`** peak physical footprint (`26.09 s` with `--no-apa`), and full-depth `langur discover` (SJ + `--pas-out`) completes in **`27.18 s`** (`pass2 = 0.26 s`, `2.10 GB` footprint).
* **Built-in Wave-0 3'-adapter & 2-color NovaSeq poly-G rescue (`align/adapter.rs`, `align/{extend,paired}.rs`, `io/pipeline.rs`, `quant/qc.rs`, `discover.rs`):**
  * **Zero overhead on clean reads:** Deterministically probes the first `<= 50,000` reads/pairs in Wave 0 to emit library-level `Adapter_Pct`, `PolyG_Pct`, and `Adapter_Rescued_Pct` in `cohort_qc.tsv` / `.map.gz` / `langur report` and auto-learn custom 12-mer 3'-adapter consensuses (`detected_r1`, `detected_r2`) from exact PE read-through dovetails without alignment.
  * **Deferred rescue & bias isolation:** Runs *only* on reads/pairs that would otherwise be `Unmapped`, verifying raw-3' soft-clipped tails against built-in universal adapters (Illumina TruSeq, Nextera, Small RNA, BGI/MGI DNBSEQ), Wave-0 auto-detected custom adapters, 2-color NovaSeq/NextSeq poly-G tails (`>= 10 bp`, `>= 85%` `G`, resilient to trailing low-quality miscalls via reverse suffix-density scanning), or exact paired inward dovetail path/span matches (`<= 2 bp`), while slicing off verified synthetic tails before `--biascorrect` GC/hexamer observation.
  * **Symmetric `discover` clip suppression:** Suppresses raw-3' adapter and poly-G soft-clips identically on sense and antisense strands (down to `12 bp` cores) so read-through adapters and poly-G tails never trigger false cryptic junctions or spurious poly(A) clips.
* **Verification:** Expanded workspace test suite to **`157/157` passing tests** (including Wave-0 adapter/poly-G detection, deferred rescue, dovetail path parity, bias-tail stripping, and symmetric `discover` suppression regression tests, end-to-end `langur run --discover` and Layer 1 auto-wiring tests, randomized SWAR-vs-fallback differential fuzzing, `.fai` corruption/truncation validation, APA EM/FLD/BB-QLF suites, and multi-pass adversarial audits) with zero Clippy warnings (`-D warnings`).

---

## v1.4.0

Adds sample-level library QC and automatic `--batch` `cohort_qc.tsv` generation (`langur quant`), fast ORF / frameshift / 50-nt EJC NMD-PTC biological consequence annotation (`langur annotate`), deterministic `<out>.manifest.json` run manifests (`langur delta --all`, `-x <index.lidx>`), zero-install PEP 723 interactive Marimo multi-modal reporting with inline-SVG Mini-Sashimi schematics and two-way plot/table linking (`langur report`), and depth-invariant novel junction filtering (`langur discover --min-frac` / `--min-sample-reads`, `langur index --sj-min-frac`) plus canonical order-independent interaction `--test` matching. Audited across all subsystems (`114/114` workspace tests, `0` Clippy warnings). Maintains full `.lidx`, `.psi.gz`, `.gene.tpm.gz`, `.isoform.tpm.gz`, `.jnc.gz`, and `.diff.gz` backward compatibility with `v1.1.0`–`v1.3.1`.

> **Schema note (`Gene_Name`):** `.dge.diff.gz` and `.gene.diff.gz` now include a `Gene_Name` column immediately after `Gene` (resolved from `.lidx` when `-x <index.lidx>` is passed to `langur delta`, falling back to `Gene` when omitted) to support clean cross-modality joins and reporting. Core `.diff.gz`, `.psi.gz`, `.gene.tpm.gz`, `.isoform.tpm.gz`, and `.jnc.gz` schemas remain 100% column-invariant.

### Sample-Level QC & Cohort QC (`langur quant`)
* **Per-sample diagnostics (`.map.gz` & `cohort_qc.tsv`):** Computes deterministic 3'/5' coverage-decay index (`Decay_3p_5p`, prioritizing compact/single-isoform long genes), retained-intron median PSI (`Median_RI_Psi`), case-insensitive human/mouse sex inference (`Inferred_Sex` with `>= 1.0` TPM floor and `5×` ratio guard), Wave-0 unstranded `Strand_Sense_Pct` under `--stranded auto`, and empirical `FLD_Mean`/`FLD_SD` from aligned pairs (`NA` when 0 pairs map).
* **Automatic `--batch` `cohort_qc.tsv` (`--qc-out`):** Carries extra user metadata columns through cleanly (with reserved/duplicate header validation and TSV sanitization) and plugs directly into `langur delta --design cohort_qc.tsv --file-col Out_Prefix` (mode-aware resolution for splicing vs. `--dge-only`).

### Biological Consequence & NMD-PTC Annotation (`langur annotate`)
* **ORF, frameshift & 50-nt EJC NMD classification (`crates/langur-core/src/annotate.rs`):** Streams genome FASTA chromosome-by-chromosome (`< 500 MB` RAM; ~5 s across 109k–169k human events) with `(chrom, transcript_id)` PAR/alt-contig isolation, `protein_coding` over NMD/NSD biotype ranking, `MANE_Select` / `Ensembl_canonical` / `appris_principal_1` transcript priority (including `transcript`-feature lines and GFF3 comma-separated tags), GENCODE `stop_codon` ORF extension, spliced `is_mod3` & `Delta_AA` calculation, strand-aware `AF`/`AL` exon clipping/edge trimming and tandem `AA`/`AD` trimming, unannotated intronic cryptic exon splicing, `BS` (`Circular_RNA`), explicit `PTC_Both` handling, and configurable `--ejc-dist` (default `50` nt). Atomically updates `<out>.manifest.json`.

### Run Manifest (`<out>.manifest.json`) & Interactive Marimo Report (`langur report`)
* **Unified multi-modal run manifest (`crates/langur-core/src/delta/manifest.rs`):** `langur delta` writes a deterministic, relative-path `<out>.manifest.json` (`schema_version = 1`), adds `--all` shorthand (`--dge --eb-posterior --gene-summary`), resolves HGNC `Gene_Name` symbols via `-x <index.lidx>`, and links optional `--qc <cohort_qc.tsv>`.
* **Zero-install PEP 723 Marimo reactive workbook (`crates/langur-cli/src/cmd_report.rs`):** `langur report <out.manifest.json> -o report.py` emits a `marimo check`-clean 4-tab reactive notebook (`uvx marimo run --sandbox report.py`, pinned to `marimo>=0.14.0`, `polars`, `altair` via Narwhals with zero `pyarrow`/`pandas` dependency) featuring:
  * **Zero-dependency inline-SVG Mini-Sashimi schematics:** Distinct junction/exon diagrams for all 9 event types (`CE`, `RI`, `AA`, `AD`, `AF`, `AL`, `TS`, `TE`, and `BS` circular back-splice with directional `3'→5'` arrowhead + linear reference), `5' → 3'` orientation cue, `PTC`/length pills, and single-track `"Cohort Mean"` omnibus fallback (`MeanPsi`/`MeanReads`).
  * **Two-way reactive plot ↔ table linking:** Cohort QC table checkboxes highlight RNA Integrity & Alignment Rate; Discovery volcano dot clicks pin & pre-select Row 1 and display a side-by-side Mini-Sashimi (zero vertical table shift) while table checkboxes highlight/label points on the volcano; Cross-Layer Coupling scatter clicks update the Gene Drill-Down inspector; pan/zoom preserves active picks and tab state persists across reactive updates.
  * **QC reference guides & mechanistic analysis:** Dashed QC guides (`50%` alignment floor, `x = 1.0` uniform decay, conditional `x = 2.0` 3'-bias guide, cohort-relative `high_RI` guide), server-side point capping, EB shrinkage toggle propagation, omnibus/interaction GLM fallback, cross-layer `Mechanism_Tag` classification (`Poison_Exon_NMD_Down`, `NMD_Rescue_Up`, `Protein_Isoform_Switch`, `Complex_Coupled`, `Splicing_Only`, `DGE_Only`), scientific/omnibus table formatting, and lazy `mo.download` CSV and gene-symbol exports.

### Discovery Depth-Scaling & Design Formula Polish (`discover`, `index`, `delta`)
* **Depth-invariant novel junction filtering (`--min-frac`, `--min-sample-reads`, `--sj-min-frac`):** Tracks per-node annotated splice support in `langur discover` and evaluates `(sample_reads, sample_max_frac)` jointly per sample so trace noise is filtered without diluting condition-specific cryptic exons; `langur index --sj-min-frac` evaluates per-file `max_file_frac` across multi-file STAR `SJ.out.tab` cohorts.
* **Canonical interaction `--test` matching:** Matches reversed interaction factor order (`--test "treatment:genotype"` vs. `--formula "~ genotype * treatment"`), prioritizes formula terms over `_vs_` contrast splitting, rejects duplicate/empty tokens, and adds 4-archetype `BB-QLF`/`NB-QLF` interaction regression tests.
* **Verification:** Expanded workspace test suite to **114/114 passing tests** with zero Clippy warnings (`-D warnings`).

---

## v1.3.1

Surgical post-audit alignment & documentation patch (`100/100` workspace tests, `0` Clippy warnings). Maintains full `.lidx` binary index and `.psi.gz` schema compatibility with `v1.1.0`–`v1.3.0`.

* **Exact pigeonhole spacing in paired-end inline fast-path (`crates/langur-core/src/align/paired.rs`):** Restored `min_spacing = k + 2*(w - 1)` in `try_fast_inline_pair` so adjacent counted unique-CSG minimizers have strictly disjoint minimizer windows `[pos_a, pos_a + k + w - 2]` and `[pos_b - (w - 1), pos_b + k - 1]`, preserving exact 1-SNP pigeonhole equivalence for `>= 80 bp` read pairs.
* **Contained trimmed `mate_3p` & symmetric novel dovetail guard (`crates/langur-core/src/align/paired.rs`):** Fixed `compute_pair_fragment_length` to accept strictly contained quality-trimmed `mate_3p` pairs (`left_over == 0`) with exact fragment span `pos_3p_end.max(pos_5p_end) - pos_5p` on both annotated and novel paths, while enforcing the symmetric `right_over <= max_dovetail_right` guard on genuine left-overhanging dovetails (`left_over > 0`) across both paths, with regression unit tests.
* **Documentation & comment precision (`dge.rs`, `fld.rs`, `CHANGELOG.md`):** Documented the Salmon-exact `cdf[L] == 1e-3` transition in `FragLenDist::effective_length`, corrected `dge.rs` / `CHANGELOG.md` normalization wording from `TMM` to **DESeq2 geometric median-of-ratios** (with `poscounts` and library-size fallbacks), clarified `52/73 [71.2%]` overall vs. `52/72 [72.2%]` shared `chrX`/`chrY` denominators and `6.92 s 16T / 46.52 s 1T DESeq2`, and removed the unreachable `75 bp fast-path` claim from the `v1.3.0` notes.

---

## v1.3.0

Introduces self-contained zero-STAR cryptic-exon discovery (`langur discover`), automatic library-strandedness detection (`--stranded auto`), integrated `tximport`-style length-offset Negative-Binomial Quasi-Likelihood differential gene expression (`langur delta --dge` / `--dge-only`), paired-end mate rescue with dovetail pairing and conditional FLD effective lengths, and strand-exact circular RNA back-splice (`--circ`) quantification validated across a 4-way benchmark. Audited across all subsystems (`100/100` workspace tests, `0` Clippy warnings). Maintains full `.lidx` binary index and `.psi.gz` schema compatibility with `v1.1.0` and `v1.2.0`.

### Zero-STAR Cryptic-Exon Discovery (`langur discover`)
* **Self-contained novel splice-junction discovery (`crates/langur-core/src/discover.rs`, `crates/langur-cli/src/cmd_discover.rs`):**
  * Scans single-sample or `--batch` FASTQ cohorts directly against per-gene intronic genomic sequence in `~0.67–0.74 GiB` private heap (no STAR or BAMs), validating canonical splice dinucleotides (`GT-AG`, `GC-AG`, `AT-AC`), handling `AD`/`RI` boundary spillover, and emitting STAR-compatible `SJ.out.tab` tables consumed directly by `langur index --sj`.
  * Achieves `97.0%–97.8%` exact 1-bp precision vs. STAR on neuroblastoma TDP-43 KD (`ERR5296646`, `11.3 min` at `0.67 GiB` private heap), recovering unannotated cryptic exons in *STMN2* (`+0.759`, `FDR = 1.0e-9`), *STRA6* (`+0.611`), *ELAVL3* (`+0.421`), and *PFKP* (`+0.172`) with `eCLIP OR = 7.20` (`8.82` on 6-sample cohort `--batch`, beating `STAR + MAJIQ v3` at Top-100/200/500).

### Integrated Differential Gene Expression (`langur delta --dge` / `--dge-only`)
* **Length-offset `NB-QLF` DGE (`crates/langur-core/src/delta/dge.rs`):**
  * Runs `tximport`-style effective-length-offset Negative-Binomial Quasi-Likelihood $F$-testing (DESeq2 geometric median-of-ratios size factors with `poscounts` and library-size fallbacks, Cox–Reid APL trended NB dispersion, Lun–Smyth zero-boundary $d_{\text{eff}}$, Phipson–Smyth robust QL moderation, and optional `--eb-posterior` Student-$t_2$ shrinkage) directly on Langur `.gene.tpm.gz` tables in the same `delta` command.
  * Matches Bioconductor `edgeR::glmQLFTest` (+offsets) across four real human cohorts (`Log2FC` $r = 0.9999$ on ENCODE `PTBP1`, `0.9987` on SH-SY5Y `TDP-43` [`71/71`], `0.9831` on Geuvadis 14 [`16/16`], and `0.9480` / $\rho = 0.9524$ on Geuvadis 100 [`72/73` shared at $r = 0.9975$, `52/73` (`71.2%`) of Langur DEGs and `52/72` (`72.2%`) of shared DEGs on `chrX`/`chrY` vs. `101/108` (`93.5%`) autosomal in `edgeR`-only calls, `100%` sign concordance]), completing 100-donor multivariable DGE in `3.29 s` at 16T (`34.90 s` 1T, vs. `6.92 s` 16T / `46.52 s` 1T `DESeq2` and `19.76 s` 1T `edgeR`).
  * Appends `tximport`-compatible `Length` and `EffectiveLength` columns to `.isoform.tpm.gz`.

### Quantification, Alignment & Circular RNA (`langur quant`)
* **Automatic strandness detection (`--stranded auto`):** Probes initial read waves to classify `IU`, `FR`, or `RF` per library automatically with 100% bit-identical output vs. explicit flags (verified across unstranded WTC11, RF ENCODE `PTBP1`, and mixed RF/unstranded HeLa circRNA libraries).
* **Paired-end mate rescue, dovetail pairing, and conditional FLD (`align/paired.rs`, `quant/fld.rs`):** Added local `k=9` partner mate rescue, read-through dovetail pairing, and Salmon-style conditional fragment-length effective lengths, bringing WTC11 M4 Max runtime down to `66.1 s` at `1.29 GB` footprint (`17.2 s` GRCh38 index) and 100-donor Geuvadis (`5.21B` reads) to `2.05 h` at `1.44–1.48 GiB` flat `RssAnon`.
* **4-way circular RNA validation (`--circ`, `delta --include-circ`):** On HeLa RiboMinus $\pm$ RNase R (`PRJNA266072`), Langur quantifies all 4 libraries in `7.8 min` at `1.08 GiB` `RssAnon`, matching `CIRCexplorer2` symmetrically on `+`/`-` strands (`88.2%` / `88.6%`; `99.8%` of Top-500) and `CIRI2` ($r = 0.930$, $\rho = 0.840$), with `langur delta --include-circ` calling `142/142` (`100%`) significant `BS` events enriched in RNase R⁺ in `1.0 s`.

---

## v1.2.0

Adds lightweight splice-junction table index augmentation (`langur index --sj`), opt-in Empirical Bayes effect-size shrinkage (`langur delta --eb-posterior`) and gene-level Simes aggregation (`langur delta --gene-summary`), a zero-copy SIMD `memchr` FASTQ block scanner, and comprehensive scientific, statistical, safety, and CLI hardening audited across the entire Rust codebase (`93/93` tests, `0` Clippy warnings). Maintains full `.lidx` binary index and `.psi.gz` schema compatibility with `v1.1.0`.

### Index Augmentation (`langur index --sj`)
* **Multi-format splice-junction table supplementation (`crates/langur-core/src/annotation/sj.rs`, `crates/langur-cli/src/cmd_index.rs`):**
  * Auto-detects and ingests **STAR `SJ.out.tab`**, **`regtools junctions extract` BED12**, **Langur/Whippet `.jnc`/`.jnc.gz`**, **BED6**, and **4–5 column TSV** tables (repeatable or comma-separated `--sj`, `--sj-min-reads`, `--sj-both-novel`, `--sj-format`), aggregating read support across files in $O(J \log J + G \log J)$ without needing raw BAM files.
  * Composes cleanly with `--bam`, preserves exact strand semantics, sets `FLAG_HAS_BAM_NOVEL` in `.lidx`, and guards coordinate/read-count overflows.

### Differential Splicing (`langur delta`)
* **Opt-in Empirical Bayes effect-size posteriors (`--eb-posterior`, `--delta-thresh`; `crates/langur-core/src/delta/eb_posterior.rs`):**
  * Fits a zero-centered Student-$t_2$ scale-mixture (`ET`) prior on `BB-QLF` $F$-calibrated signed $z$-scores via SQUAREM + Böhning VEM with exact KKT certification and deterministic chunked parallel reductions.
  * Appends `Post_DeltaPsi`, `Post_SD`, `LFSR`, `Svalue`, and `Prob_Dpsi` (`P(|DeltaPsi| >= delta | data)`), preserving strict bit-for-bit canonical `Svalue` invariance under `--include-utr`.
* **Gene-level Simes aggregation (`--gene-summary`; `crates/langur-core/src/delta/gene_summary.rs`):**
  * Writes companion `<out>.gene.diff.gz` summarizing per-gene Simes `Gene_Pvalue`, stratified `Gene_FDR`, top event metadata, and (when combined with `--eb-posterior`) `Top_Post_DeltaPsi`, `Top_Post_SD`, `Min_LFSR`, `Min_Svalue`, and `Max_Prob_Dpsi`.
* **Exact Lun–Smyth zero-boundary residual df (`crates/langur-core/src/delta/glm.rs`):**
  * Upgraded `d_eff` to exact `n_active - rank(X_active)` via pivoted QR so all-zero replicate groups (e.g., cryptic exons) absorb their own group parameter rather than over-subtracting 1 df. On 100-donor Geuvadis `10× 50v50` nulls, `BH FDR <= 0.05` false positives dropped to **`0.00`/split at `|ΔΨ| >= 0.05`** (`0.80`/split unfiltered vs. `1.50` in `v1.1.0`), while SH-SY5Y TDP-43 KD gained +9 boundary/cryptic calls (`PFKP` FDR `0.0300 → 0.0192`, 0 lost).

### FASTQ I/O Performance & Reliability
* **Zero-copy SIMD `memchr` 4-line FASTQ scanner (`crates/langur-core/src/io/fastq.rs`, `crates/langur-core/src/io/pipeline.rs`):**
  * Single 2 MB `BufReader` with in-slice SIMD newline scanning, recycled flat-buffer `FastqChunk` pools, non-seekable FIFO / process substitution `<(...)` support with `EINTR`/short-read handling, trailing blank-line tolerance, and guaranteed producer/merger thread joining on all error paths.

### Scientific, Algorithmic & Safety Fixes
* **Local splicing & alignment accuracy (`events/psi.rs`, `quant/shard.rs`, `align/{paired,extend,seed}.rs`, `graph/builder.rs`):**
  * Classified contiguous `(u, u+1)` `AA`/`AD`/`RI` transitions with exact 1-bp overhang effective lengths and exempted canonical `AA`/`AD` contiguous edges from PCR-stack capping (while retaining `RI` capping).
  * Unclamped `JunctionStats` overhang tracking to `u16` so 100–300 bp reads with `left_overhang >= 63` remain distinct; deduplicated `[TS, NA, TE]` intronless gene rows; normalized circular `BS` flanking linear junctions by `0.5×`; fixed 1-bp single/terminal exon `EdgeType` tie-breaking.
  * Hardened paired-end fragment length validation (`compat_txs` gating, novel-junction overlapping splice-path consistency, annotated minimum inner gap across intervening skipped/`RI` nodes, `--circ` partner span check and `FragLenAccum` exclusion, `--pair-same-strand` ordering, decoy inward orientation, `k + 2*(w-1)` fast-inline spacing), aligned (non-soft-clipped) splice overhang enforcement, exact indel `div` offsets, strict `max_multi_hits` enforcement, and strand-filtered repetitive seed cutoffs.
* **Quantitative models, `.lidx` soundness & CLI validation (`quant/{fld,bias,vbem}.rs`, `graph/gc.rs`, `index/{format,build}.rs`, `annotation/{gtf,bam}.rs`, `io/writers.rs`, `langur-cli`):**
  * Eliminated `FragLenDist::effective_length` discontinuity (`eff.max(1.0)`), unified exact integer GC binning across index and quant, deferred empty-Wave-0 primer locking with an absolute pseudocount floor, added exact monotone EM/VBEM SQUAREM objective checks, clamped `Inf_Var` to `[0.0, 0.25]`, anchored `RefGene::genomic_span()` to `reftx`, completed `.lidx` cross-table bounds validation and explicit `GzEncoder::finish()?.flush()?`, excluded contiguous non-splice edges from `.map.gz` junction totals, and added strict CLI parameter/conflict validation.
* **Verification:** Expanded workspace test suite to **93/93 passing tests** with zero Clippy warnings (`-D warnings`).

---

## v1.1.0

Introduced depth-trended Beta-Binomial Quasi-Likelihood F-testing (`BB-QLF`) and `2×150 bp` alignment optimizations.

* **Depth-trended `BB-QLF` (`crates/langur-core/src/delta/`):** Added mean-depth trended Empirical Bayes dispersion shrinkage with Lun–Smyth quasi-likelihood $F$-test variance moderation (`d_0`), cutting 100-donor Geuvadis `50v50` null false positives from `6.80 → 1.50` unfiltered (`1.00 → 0.20` at `|ΔΨ| >= 0.05`).
* **`2×150 bp` alignment speedups (`crates/langur-core/src/align/`):** Added fast inline paired-end minimizer certification, deferred decoy seed collection when CSG alignments are exact, and 3-tier repetitive seed screening.

---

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
