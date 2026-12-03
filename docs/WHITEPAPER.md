# Langur: Fast, Statistically Calibrated Splice-Graph Quantification, Multi-Modal Differential Analysis, and Functional Reporting in Rust

*Version: `v1.5.0` · CLI binary: `langur` · Index format: `.lidx` v2 · Source: [github.com/koensci/langur](https://github.com/koensci/langur) · Archive: [DOI 10.5281/zenodo.24615835](https://doi.org/10.5281/zenodo.24615835)*  
*Companion Julia baseline: `Whippet2-turbo` (`v2.0.1-turbo`, [github.com/koensci/Whippet2.jl](https://github.com/koensci/Whippet2.jl), [DOI 10.5281/zenodo.24519354](https://doi.org/10.5281/zenodo.24519354))*

---

## Abstract

Alignment-free quantification on **Contiguous Splice Graphs (CSGs)**, pioneered by Whippet (Sterne-Weiler *et al.*, *Molecular Cell* 2018), profiles both simple ($K_0/K_1$) and complex ($K_n \ge 2$) alternative splicing directly from FASTQ files without genome alignment or BAM generation. Scaling legacy CSG software to modern human cohorts, however, exposes recurring limitations: single-threaded execution and slow per-sample index reloads; ungapped transcriptome-only mapping that loses reads near small indels, splice-proximal variants, and microexons while allowing pseudogene and intronic reads to force-map onto parent genes; inability to discover unannotated cryptic exons or cleavage sites without STAR/BAM alignment; unpropagated path ambiguity at complex splice hubs; pooled two-group differential testing (`whippet-delta`) that cannot adjust for covariates and suffers severe false-discovery inflation under biological overdispersion; and fragmented downstream workflows that require separate tools for differential gene expression, 3'-UTR alternative polyadenylation (APA), sample QC, ORF/NMD-PTC prediction, and interactive inspection.

**Langur** (`v1.5.0`) is a ground-up Rust re-architecture (`run`, `index`, `inspect`, `quant`, `discover`, `delta`, `annotate`, `report`) that runs in **~0.8–1.8 GB** of private memory with 100% bit-for-bit determinism—either via the one-command `langur run` pipeline or modular subcommands. It combines optional zero-STAR cryptic-exon and de novo poly(A)-clip cleavage-site discovery (`discover` with `--pas-out` and `--min-samples`), a zero-copy `mmap` `.lidx` v2 splice-graph and lazy selective genomic decoy index (`< 1 ms` load, with `--sj` / `--bam` supplementation), hybrid single-pass SWAR ungapped and in-place banded Gotoh spliced alignment with paired-end mate rescue, in-process `zlib-ng` streaming, automatic strandness detection (`--stranded auto` by default), circular RNA back-splicing (`--circ`), joint parallel Connected-Component Variational Bayes EM (`CC-VBEM`) with depth-conserving 5'-hexamer/GC bias correction (ON by default), targeted collapsed Gibbs inferential variance (`Inf_Var`), dedicated PAS-anchored 3'-UTR Alternative Polyadenylation (ON by default; optional `--pas`, `.apa.gz`), and automatic per-sample and cohort library QC (`cohort_qc.tsv`). Its unified statistical engine (`delta --all`) fits depth-trended covariate-aware Beta-Binomial Quasi-Likelihood GLMs (`BB-QLF` with Lun–Smyth exact zero-boundary $d_{\text{eff}}$, Phipson–Smyth robust moderation, Student-$t_2$ Empirical Bayes effect-size posteriors, Simes gene-level aggregation, opt-in stratified tandem UTR testing, and differential APA `--apa`) alongside `tximport`-style length-offset Negative-Binomial QLF differential gene expression (`--dge`), emits a deterministic `<out>.manifest.json`, annotates coding frameshifts and 50-nt EJC NMD-triggering PTCs (`annotate`), and generates a zero-install PEP 723 reactive Marimo multi-modal report (`report`) featuring zero-dependency inline-SVG Mini-Sashimi schematics across all 9 event types, interactive APA exploration, and two-way plot/table linking. Across PacBio HiFi-validated human RNA-seq (LRGASP WTC11, 91.6M reads), multi-center donor cohorts (Geuvadis, 14 and 100 donors, up to 5.21 billion reads), reverse-stranded ENCODE `PTBP1` knockdown (K562, 255.3M reads), ENCODE `CPSF6` knockdown 5-way APA (K562, 140.5M PE pairs), neuroblastoma `TDP-43` cryptic-exon knockdown (SH-SY5Y), HeLa $\pm$ RNase R circular RNA libraries, and targeted 3–27 bp microexon benchmarks, Langur outperforms legacy Whippet and Whippet2-turbo, matches `STAR + MAJIQ v3` and `edgeR::glmQLFTest` head-to-head while outperforming `STAR + rMATS-turbo`, `Salmon 2 + SUPPA2`, `QAPA`, `LABRAT`, `DaPars2`, and `APAlyzer`, reduces 100-donor 50v50 null false positives to `0.00`/split at $|\Delta\Psi| \ge 0.05$, and accelerates `quant` by **`2.38×`** and `discover` by **`2.19×`** in `v1.5.0` with zero bitwise output differences.

---

## 1. Motivation, Lineage & Scope

Bulk RNA-seq splicing workflows typically trade off between two paradigms:
1. **Genome-aligned callers (`STAR` + `MAJIQ`, `rMATS`, `LeafCutter`):** Strong local junction accuracy and de novo splice discovery, at the cost of large genome indices, high alignment memory footprints, large intermediate sorted BAMs, and binary-only event definitions in `rMATS` (omitting `AF`/`AL`, complex $K_n \ge 2$ hubs, and expression TPMs).
2. **Alignment-free tools (`Whippet.jl`, `Salmon` + `SUPPA2`):** Eliminate BAM generation, but `SUPPA2` derives event PSI solely from full-length isoform TPMs—propagating isoform deconvolution error into local splice sites—while legacy `Whippet.jl` is limited by single-threaded execution, ungapped matching, pseudogene force-mapping, and uncalibrated pooled Beta Monte Carlo testing.

**Attribution, Scope & Transparency:**
- **Attribution & Companion Baseline:** Langur is an independent Rust re-architecture building on the CSG representation and event taxonomy introduced by Tim Sterne-Weiler and colleagues (*Molecular Cell*, 2018), alongside independent implementations of published statistical concepts from `Salmon` (selective decoys, VBEM, Gibbs uncertainty) and `edgeR`/`DESeq2` (Cox–Reid Empirical Bayes GLMs), plus overhang-diversity QC for PCR junction-stack artifacts highlighted in `MAJIQ`. Its companion baseline, **Whippet2-turbo** (`v2.0.1-turbo`), modernizes legacy Julia Whippet2 so all architectural benchmarks compare Langur against an optimized multithreaded CSG implementation.
- **Scope:** Purpose-built for **bulk short-read RNA-seq** (paired-end or single-end Illumina). When novel or cryptic exons are expected across a cohort, **`langur discover`** detects unannotated canonical splice junctions (`GT-AG`, `GC-AG`, `AT-AC`) directly from raw FASTQs in `~0.7 GiB` private heap without STAR or BAMs and writes STAR-compatible `.sj.tsv` tables for **`langur index --sj`** (which also ingests STAR `SJ.out.tab`, `regtools` BED12, `.jnc.gz`, BED6, or TSV tables alongside optional `index --bam` supplementation). For single-cell or full-length long-read (PacBio HiFi / ONT) isoform analysis, use dedicated frameworks such as **Isosceles** (Kabza, Sterne-Weiler *et al.*, *Nature Communications* 2024), **Oarfish**, or **IsoQuant**.
- **License & Transparency:** MIT License. Developed iteratively with AI-assisted coding, review, and drafting (**Google Gemini 4 Neon via Google Antigravity**), with every biological invariant, statistical claim, and benchmark verified via automated unit, parity, and full-human test suites.

---

## 2. Pipeline Architecture

```mermaid
flowchart LR
    A["Genome FASTA + GTF"] --> B["index: CSG + Minimizers + Lazy Decoys (.lidx v2)"]
    D["FASTQ (.fq / .fq.gz)"] -->|"Optional zero-STAR"| V["discover: Intronic SJ (.sj.tsv) + Poly(A) PAS (.pas.bed)"]
    V -->|"--sj / --bam"| B
    V -->|"--pas"| E
    B -->|"mmap (< 1 ms)"| C["quant (Stage 1): SWAR/Gotoh Aligner + Decoys + CC-VBEM"]
    D --> C
    C --> T[".gene.tpm.gz · .isoform.tpm.gz"]
    C -->|"Routed Counts"| E["quant (Stage 2): Local PSI + Stack Cap + Gibbs + APA + QC"]
    E --> P[".psi.gz · .apa.gz · .jnc.gz · .map.gz · cohort_qc.tsv"]
    P --> F["delta --all: BB-QLF Splicing + APA + NB-QLF DGE + EB + Simes"]
    T --> F
    G["Design / cohort_qc.tsv + Formula"] --> F
    F --> M[".diff.gz · .apa.diff.gz · .gene.diff.gz · .dge.diff.gz · .manifest.json"]
    M --> N["annotate: ORF / Frameshift / 50-nt EJC NMD-PTC"]
    N --> R["report: PEP 723 Marimo Workbook + Mini-Sashimi SVG + APA Tab"]
```

| Bottleneck | Legacy Whippet (`Whippet.jl` / `Whippet2`) | Langur `v1.5.0` (Rust) |
|---|---|---|
| **Index loading** | Full heap deserialization every run (`1.7–7.3 s`) | Zero-copy `mmap` `.lidx` v2 (`0.03–0.3 ms`, lazy decoys) |
| **Novel / cryptic exons & PAS** | Requires full STAR/BAM alignment | Built-in zero-STAR `langur discover` (`~0.26–0.7 GiB` RAM, `--pas-out`, `--min-samples`) + `index --sj` / `--bam` |
| **Pseudogene / intronic noise** | Transcriptome-only index | Selective genomic decoys with strict-inequality filter (`decoy > CSG`) |
| **Indels, boundary SNPs & pairing** | Ungapped matching only | Single-pass SWAR + in-place banded Gotoh + 1-SNP jumps + mate rescue + `--stranded auto` + `--circ` |
| **Multi-gene ambiguity** | Equal pre-splitting across genes | Parallel Connected-Component Variational Bayes EM across paralog families |
| **Complex $K_n \ge 2$ & 3'-UTR APA** | Closed-form Beta variance only; noisy `TS`/`TE` | Collapsed Gibbs `Inf_Var` + dedicated PAS-anchored 3'-UTR segment EM (`--apa` / `--pas`, `.apa.gz`) |
| **Differential splicing, APA & DGE** | Pooled 2-group Beta MC (no covariates/APA/DGE) | Depth-trended `BB-QLF` (splicing + APA) + Student-$t_2$ EB + Simes + length-offset `NB-QLF` DGE (`--all`) |
| **QC, NMD & interactive inspection** | External ad-hoc scripts | Built-in `cohort_qc.tsv`, `langur annotate` (ORF/NMD), `<out>.manifest.json`, and `langur report` |
| **Reproducibility** | Minor MC/thread drift | 100% bit-for-bit identical across thread counts and `--batch` runs |

---

## 3. Zero-Copy Splice-Graph Index (`index`) & Zero-STAR Discovery (`discover`)

- **CSG & Event-Type Parity:** Partitions each gene's overlapping exons (plus optional `--sj` or `--bam` novel junctions) into minimal non-overlapping sub-intervals ordered $5' \to 3'$, preserving Whippet's canonical event types (`CE`, `AA`, `AD`, `RI`, `AF`, `AL`, optional `BS`, and tandem UTRs `TS`/`TE`).
- **Exon + Junction-Bridge Minimizers:** Indexes canonical minimizers across both exonic nodes and exact sequence bridges spanning every annotated splice junction, enabling single-lookup splice jumping even across microexons.
- **Selective Genomic Decoys:** Following Salmon's selective alignment strategy (Srivastava et al., 2020), scans non-exonic intervals in parallel and retains only genomic windows sharing seeds with exons—capturing processed pseudogenes and paralogous repeats without indexing the full 3 Gb genome.
- **Zero-STAR Cryptic-Exon Discovery (`langur discover`) & Multi-Format `--sj` Supplementation:** For cohorts with unannotated cryptic exons (e.g., `TDP-43` depletion), `langur discover` streams single or `--batch` FASTQs directly against an existing `.lidx` and chromosome-streamed genome FASTA (`~0.67–0.74 GiB` private heap, zero BAMs). Soft-clipped overhangs at annotated splice boundaries (`--min-clip 12`, `--min-anchor 20`) are aligned locally within per-gene intronic spans (`20 bp–500 kb`), validating canonical splice dinucleotides (`GT-AG`, `GC-AG`, `AT-AC`), handling `AD`/`RI` boundary spillover, and emitting STAR-compatible `.sj.tsv` tables. To scale cleanly to deeply sequenced multi-sample cohorts without diluting condition-specific cryptic exons, `langur discover` tracks per-node annotated splice support and evaluates depth-invariant filters jointly per sample (`--min-sample-reads` and `--min-frac`, requiring $\text{novel}/(\text{annotated}+\text{novel}) \ge f$ in $\ge 1$ sample); `langur index --sj` similarly auto-detects **STAR `SJ.out.tab`**, **`regtools` BED12**, **Langur `.jnc.gz`**, **BED6**, and **4–5 column TSV** inputs and evaluates `--sj-min-frac` per input file (`max_file_frac`) alongside aggregated `--sj-min-reads`.
- **Instant `mmap` Loading:** Writes a 64-byte-aligned binary container mapped directly into virtual memory (`0.03–0.3 ms` load, shared zero-copy across `--batch` cohorts).

<details>
<summary><b>Technical Details: Minimizer Table, Flank Encoding & Binary Format</b></summary>

- **Minimizers:** Canonical odd-$k$ minimizers (default $k = 17$, window $w = 8$, invertible Wang64 hash) in a 2-level radix-bucketed open table (`MinBucketOffsets`, `MinKeyLo`, `MinSlots`, `MinPostings`) with inline single-hit fast-path slots (`MinimizerLookup::Inline`).
- **Annotated junction seeds:** Extracted from the $(k-1)+(k-1)$ sequence across every annotated splice edge `(src_node, dst_node)` with exact `left_overhang` $\in [1, k-1]$.
- **Precomputed node metadata:** 2-bit 16-bp acceptor/donor boundary flanks with explicit valid base counts (`0..=16`) for single-instruction XOR + popcount 1-SNP matching; canonical splice dinucleotide flags (`GT-AG`, `GC-AG`, `AT-AC`); cumulative transcript prefix lengths (`tx_node_prefix_len`) for $O(\log N_t)$ fragment-length queries; and 20-bin expected transcript GC profiles (`tx_expected_gc`).
- **Selective decoys:** Non-CSG hits expanded by `decoy_window_pad = 250 bp`, merged, split at `N`/IUPAC runs (preventing spurious poly-`A` runs in 2-bit encoding), and indexed with `max_decoy_occ = 32`.
- **Container (`.lidx` v2):** `#[repr(C)]` `bytemuck::Pod` sections aligned to 64-byte boundaries with bucket-packed `u16` keys+slots, 8-byte compact decoys, decoupled lazy decoy table (`open_no_decoys`), precomputed `AnnoJunctionsByDst` + `NodeTxMask`, and per-section `CRC32` checksums.

</details>

---

## 4. Hybrid Spliced Alignment & Decoy Screening (`quant` — Alignment)

- **Two-tier seeding, fast-inline pairing & zero-allocation gapped recovery:** Reads with $\ge 2$ low-copy CSG minimizers ($\le 64$ postings) automatically skip repetitive Alu/poly-A postings (falling back to all postings for high-copy paralog families); long `>= 80 bp` read pairs additionally exploit a fast inline minimizer certification path with exact pigeonhole spacing $k + 2(w - 1)$. Clean reads run a fast SIMD `memcmp` / ungapped scan; genuine small-indel mismatch clusters (complexity-guarded against homopolymer tails) invoke a zero-allocation stack-banded Gotoh affine-gap X-drop aligner (`HALF_BAND = 12`, `X_DROP = 24`), paired with exact score upper-bound candidate pruning, local $k = 9$ partner mate rescue, and read-through dovetail pairing (preserving contained quality-trimmed mates while enforcing symmetric overhang guards).
- **Boundary-proximal SNPs & annotated-first splice jumping:** Retains near-optimal boundary extensions so SNPs 1–3 bp from donor/acceptor sites never block splice jumping; evaluates annotated junctions first with **zero splice penalty** (`min_anno_overhang = 4 bp`), falling back to 1-SNP-tolerant novel splice-flank matching (`min_novel_overhang = 8 bp`, prioritizing canonical `GT-AG`/`GC-AG`/`AT-AC`).
- **Strict-inequality pseudogene immunity:** Perfect CSG hits skip decoy alignment completely. On imperfect hits sharing decoy seeds, decoys are scored under the identical matrix; because annotated junctions incur zero penalty, an intronless processed pseudogene can at most *tie* spliced parent-gene mRNA. Langur filters a read as `DecoyFiltered` **only when** $S_{\text{decoy}} > S_{\text{CSG}}$—discarding diverged pseudogene/intronic reads while preserving true parent-gene reads on exact ties.
- **Automatic strandness (`--stranded auto`, default), built-in 3'-adapter/poly-G rescue & circular back-splicing (`--circ`):** Supports automatic Wave-0 strandness classification (`--stranded auto`, default in `quant` and `discover`, verified 100% bit-identical to explicit flags) as well as explicit unstranded (`IU`), forward-stranded (`FR`), and reverse-stranded (`RF`) modes with exact spliced transcriptomic fragment lengths across compatible isoforms. Wave-0 probing (`<= 50,000` reads/pairs) also computes library-level `Adapter_Pct` and `PolyG_Pct` and learns custom 12-mer 3'-adapter consensuses from exact PE dovetail overlaps with zero overhead on clean reads; deferred rescue runs *only* on reads/pairs that would otherwise fail `--score-min`, verifying raw-3' soft-clipped tails against universal adapters (TruSeq, Nextera, Small RNA, BGI/MGI DNBSEQ), Wave-0 custom adapters, 2-color NovaSeq/NextSeq poly-G tails (`>= 10 bp`, `>= 85%` `G`, resilient to trailing low-quality miscalls), or exact paired inward dovetail node-path/span matches (`<= 2 bp`), while slicing verified synthetic tails before `--biascorrect` observation and suppressing raw-3' adapter/poly-G clips symmetrically on both strands in `langur discover` (reporting `Adapter_Pct`, `PolyG_Pct`, and `Adapter_Rescued_Pct` in `cohort_qc.tsv`). Enabling `--circ` detects strand-exact circular RNA back-splice junctions (`BS`, `dst <= src`, normalized against flanking linear junctions with `0.5×` weight and excluded from `FragLenAccum`).

<details>
<summary><b>Technical Details: Scoring Matrix, Deferred Decoys & Streaming I/O</b></summary>

- **Scoring:** Match `+2`, mismatch `-4`, `'N'` `-1`, gap open `-6`, gap extend `-1`; non-canonical novel splice penalty `-2`; optional `--circ` back-splices (`dst <= src`, `min_ov = 10 bp`); boundary extension retained within `12` points of prefix peak.
- **Deferred decoy seeding:** Primary seeding sets only `has_any_decoy_posting`; decoy seeds (bucketed by `(decoy_id, strand, diag_bucket)`) are collected only if `best_csg_score < max_possible_score`, and mate 2 / gapped decoy alignment is skipped whenever exact score upper bounds cannot beat `best_csg_score`.
- **Exact transcriptomic fragment length:**

  $$
  d_t = \left(\text{prefix}_t[i_{3'}] + \text{end}_{3'}\right) - \left(\text{prefix}_t[i_{5'}] + \text{start}_{5'}\right).
  $$

- **I/O:** Zero-copy SIMD `memchr` 4-line FASTQ block scanner (2 MB `BufReader` with recycled flat-buffer `FastqChunk` pools and non-seekable FIFO / process-substitution support), direct in-process `flate2`/`zlib-ng` `MultiGzDecoder` streaming (eliminating subprocess pipe overhead), validated `.fai` per-thread FASTA seeking in `discover`, and parallel RFC 1952 multi-member gzip output writing.

</details>

---

## 5. Two-Stage Quantification, Sample QC & Cohort Diagnostics (`quant`)

Reads stream in parallel waves into sparse thread-local counters merged in strict file order, ensuring **100% bit-for-bit determinism** across thread counts at **~1.1–1.9 GB** peak private RAM on human libraries.

### Stage 1: Transcript & Gene Abundance (Global Routing)
1. **Post-pass Conditional FLD:** Fits one smoothed sample-wide empirical fragment-length distribution after alignment (Salmon-exact `cdf[L] == 1e-3` transition with `eff.max(1.0)` floor) so effective lengths are exact, continuous, and order-independent, emitting `tximport`-compatible `Length` and `EffectiveLength` columns in `.isoform.tpm.gz`.
2. **Joint CC-VBEM:** Groups transcripts sharing multi-mapping reads (paralog families and annotated pseudogenes) into connected components and solves them jointly with sparse Variational Bayes EM, routing ambiguous reads to expressed parents rather than silent paralogs.
3. **Unified 5'-hexamer + 20-bin GC bias (ON by default; `--no-biascorrect` to opt out):** Fits 5'-hexamer weights deterministically from Wave 0 (~1.6M pairs), solves Pass 1 CC-VBEM on primer-weighted counts to fit 20-bin GC bias (renormalizing foreground-weighted means to `1.0` so sample read depth is conserved), then folds GC weights directly into transcript effective lengths in Pass 2 (avoiding GC double-counting).

### Stage 2: Local Splice-Graph PSI, Artifact Control & Gibbs `Inf_Var`
Routing ambiguous reads via converged Stage 1 posteriors into each gene's CSG:
- **Microexon-safe effective lengths:** Preserves full mappable overhang spans on internal splice junctions (clamping by single-node length only at true 5'/3' ends), preventing PSI inflation on short microexons (e.g., 15 bp `CE`). Contiguous `(u, u+1)` `AA`/`AD`/`RI` transitions use exact 1-bp overhang effective lengths.
- **Overhang-diversity PCR-stack soft-capping:** Tracks `Distinct_Pos` and `Max_Stack` (unclamped `u16` overhangs) in `.jnc.gz`; on **novel or `RI`-touching junctions only**, pileups of $\ge 10$ reads at one overhang coordinate are softly capped to `2.0` (canonical `AA`/`AD` contiguous edges exempted).
- **Targeted collapsed Gibbs (`Inf_Var`):** Binary ($K_1$) and unambiguous events (~80–85%) use exact closed-form Beta variance; complex ($K_n \ge 2$) ambiguous events run a deterministic collapsed Gibbs sampler (`~59 µs`/event, group-balanced prior) to report posterior variance (`Inf_Var`, col. 15 of `.psi.gz`, clamped to $[0, 0.25]$, backward-compatible with Whippet 2 cols. 1–14).

### Sample-Level & Cohort Library QC (`.map.gz` & `cohort_qc.tsv`)
Without requiring BAM alignment or a separate QC tool, `langur quant` computes deterministic library diagnostics emitted into every `.map.gz` and aggregated automatically across `--batch` cohorts into `cohort_qc.tsv` (customizable via `--qc-out`):
- **Mapping, strandness & fragment size:** `Total_Reads`, `Mapped_Pct`, `Decoy_Filtered_Pct`, `Resolved_Strand` (`IU`/`FR`/`RF`), Wave-0 `Strand_Sense_Pct`, and empirical `FLD_Mean` / `FLD_SD` from aligned pairs (`NA` when 0 pairs map).
- **3'/5' Coverage Decay (`Decay_3p_5p`):** Ratios 3'-end vs. 5'-end exonic coverage across expressed long genes (prioritizing compact/single-isoform genes to avoid alternative-TSS confounding); values near `1.0` indicate uniform coverage while `> 2.0` flags 3'-biased/degraded poly-A RNA.
- **Retained-Intron Median $\Psi$ (`Median_RI_Psi`):** Median $\Psi$ across expressed `RI` nodes (`Total_Reads >= 10`), flagging elevated unspliced pre-mRNA, nuclear enrichment, or ribosomal-depletion vs. poly-A batch mixing.
- **Biological Sex Inference (`Inferred_Sex`):** Evaluates case-insensitive human (`XIST` vs. `RPS4Y1`/`DDX3Y`/`KDM5D`/`UTY`/`USP9Y`/`ZFY`/`EIF1AY`) and mouse (`Xist` vs. `Ddx3y`/`Kdm5d`/`Uty`/`Eif2s3y`/`Zfy1`/`Zfy2`) marker TPMs with a `>= 1.0` TPM floor and `5×` dominance ratio guard (`F`, `M`, or `Unknown`) to catch sample swaps before differential modeling.
- **Zero-friction `delta` handoff & `langur run`:** Batch manifests accept minimal `sample,r1[,r2],<covariates...>` schemas without an `out_prefix` column (auto-deriving per-sample outputs under `-o <dir>`), carrying extra metadata columns into `cohort_qc.tsv`, which plugs directly into `langur delta --design cohort_qc.tsv` (auto-detecting `Out_Prefix` and auto-linking QC for `langur report`)—or end-to-end in one command via `langur run`.

<details>
<summary><b>Mathematical Details: Effective Length, CC-VBEM, Unified GC Pass & Gibbs Sampler</b></summary>

- **Post-pass effective length:** From the 5-point Gaussian-smoothed empirical FLD PMF $p(d)$, CDF $F(L)$, and first moment $M_1(L) = \sum_{d=1}^L d\,p(d)$:

  $$
  \ell_t = (L_t + 1)\,F(\min(L_t, D_{\max})) - M_1(\min(L_t, D_{\max})).
  $$

- **CC-VBEM + SQUAREM** (sparse Dirichlet prior $\alpha_0 = 0.01$; $\psi(\cdot)$ denotes digamma, distinct from splicing $\Psi$):

  $$
  w_t^{(k)} = \frac{\exp\!\left(\psi(\alpha_0 + c_t^{(k)})\right)}{\ell_t}, \qquad c_t^{(k+1)} = c_t^{\text{uniq}} + \sum_{e \ni t} n_e \frac{w_t^{(k)}}{\sum_{u \in e} w_u^{(k)}}.
  $$

- **Pass 2 GC effective-length update** (run on primer-only counts, with $w_{\text{GC}}[b] = \text{expected}[b] / \text{observed}[b] \in [0.15, 6.0]$):

  $$
  \ell_t^{\text{GC}} = \ell_t \cdot \sum_{b=0}^{19} \frac{E_{\text{GC}}[t, b]}{w_{\text{GC}}[b]}.
  $$

- **Targeted collapsed Gibbs (`K_n >= 2`):** Group-balanced Dirichlet prior ($\alpha_p = 1/n_{\text{inc}}$ on inclusion paths, $1/n_{\text{exc}}$ on exclusion paths $\implies$ marginal $\text{Beta}(1,1)$ on $\Psi$), deterministic `Xoshiro256++` seeded from `(seed, gene_id, node_1based)`, `100` draws (`32` burn-in, thin `2`):

  $$
  \theta_p^{(b)} \sim \text{Gamma}\!\left(\alpha_p + z_p^{(b)},\; \text{rate} = \ell_p\right), \qquad \Psi^{(b)} = \frac{\sum_{p \in \text{Inc}} \theta_p^{(b)}}{\sum_q \theta_q^{(b)}}, \qquad \text{InfVar} = \widehat{\text{Var}}(\Psi^{(1..B)}).
  $$

</details>

---

## 6. Multi-Modal Differential Analysis (`delta`), Functional Annotation (`annotate`) & Interactive Reporting (`report`)

### 6.1 Covariate-Aware Differential Splicing (`BB-QLF`, `--eb-posterior`, `--gene-summary`)

`delta` replaces pooled two-group Beta Monte Carlo testing with a multithreaded **depth-trended Beta-Binomial Quasi-Likelihood GLM (`BB-QLF`)** featuring Cox–Reid Empirical Bayes dispersion shrinkage and Phipson–Smyth robust quasi-likelihood variance moderation—analogous to `edgeR::glmQLFTest`, tailored for fractional splicing proportions ($\Psi_{ij}, N_{ij}$):

1. **Multivariable designs, canonical interaction matching & collinearity resilience:** Supports two-group (`-a`/`-b`) and DESeq2-style formulas (`--design`, `--formula "~ batch + donor + condition"`, `--test`, continuous covariates, `*`/`:` interactions with canonical order-independent factor matching such as `--test "treatment:genotype"` against `~ genotype * treatment`); per-event pivoted-QR drops only collinear nuisance columns on partial missingness.
2. **Propagating complex-event uncertainty (`Inf_Var`):** Filters on raw `Total_Reads >= --min-reads`, then smoothly down-weights complex $K_n \ge 2$ observations whose Gibbs `Inf_Var` exceeds nominal Beta variance (floor `0.1×`, $K_1$ untouched), tightening dispersion estimates and simultaneously boosting power and FDR calibration.
3. **Condition-blind constitutive exclusion & stratified BH:** ~63–75% of human CSG nodes are constitutive (`0.0` or `1.0` across samples) and carry zero variance information; including them causes the Cox–Reid penalty to peak near $\phi \approx 0.64$, collapsing the EB prior. Condition-blind exclusion ($\sum k < 1$, $\sum r < 1$, pooled $\bar\Psi \le 0.01$ or $\ge 0.99$, or $\text{range} < 10^{-4}$) restores dispersion accuracy, speeds up `delta` ~3× (to **1.4–3.6 s** on 4–14 human samples and **35.5 s** on 100 donors by default; `65–78 s` with `--include-utr`), and removes constitutive nodes from the BH denominator (`FDR = 1.0`, preserving Type I error control).
4. **Opt-in stratified Tandem UTR testing (`--include-utr`, Spliced vs. `TS`/`TE`):** Tandem UTR ends (`TS`/`TE`) exhibit **4.4×–8.4× higher median overdispersion** than canonical splice junctions across real human cohorts (100-donor Geuvadis: `phi = 0.2501` vs. `0.0300` = **8.3×**; `50v50` nulls: **8.4×**; 14-donor Geuvadis: `0.2441` vs. `0.0358` = **6.8×**; ENCODE `PTBP1` KD: `0.1305` vs. `0.0296` = **4.4×**), and spatially autocorrelated exon-body fragments violate Beta-Binomial assumptions even at $N = 100$. Accordingly, `langur delta` tests canonical spliced event types (`CE/AA/AD/RI/AF/AL`, plus `--include-circ` for `BS`) by default while retaining `TS`/`TE` in `.psi.gz` for Whippet schema parity and gating exploratory `TS`/`TE` testing behind `--include-utr` in a separate EB/BH stratum, leaving all canonical spliced statistics 100% bit-for-bit identical while cutting 100-donor `delta` runtime by 46% (`65.2 s → 35.5 s`).
5. **Depth-trended `BB-QLF` with exact Lun–Smyth zero-boundary $d_{\text{eff}}$ & Phipson–Smyth moderation:** Fits the nested null model first and warm-starts the full model from $[\hat\beta_0, 0]$ via Fisher-safeguarded exact observed Newton–Raphson with gradient-ascent fallback; shrinks per-event Cox–Reid APL dispersions toward a mean-depth spline trend; computes exact active residual degrees of freedom $d_{\text{eff}} = n_{\text{active}} - \operatorname{rank}(X_{\text{active}})$ via pivoted QR so all-zero replicate groups (e.g., cryptic exons) absorb their own group parameter without over-subtracting 1 df; moderates residual quasi-dispersions via Phipson–Smyth robust EB ($d_0$); evaluates $F(\text{df},\, d_{\text{eff}} + d_0)$ p-values; and computes marginal covariate-adjusted `Psi_A`, `Psi_B`, and `DeltaPsi` sharing exact sign with `LogOddsRatio`.
6. **Empirical Bayes effect-size posteriors (`--eb-posterior`) & gene-level Simes aggregation (`--gene-summary`):** Fitting a zero-centered Student-$t_2$ scale-mixture (`ET`) prior on `BB-QLF` $F$-calibrated signed $z$-scores via SQUAREM + Böhning VEM (with exact KKT certification) appends shrunk `Post_DeltaPsi`, `Post_SD`, `LFSR`, `Svalue`, and `Prob_Dpsi` ($P(|\Delta\Psi| \ge \delta \mid \text{data})$), ranking true biological hits above low-count boundary noise while preserving strict canonical invariance under `--include-utr`. Enabling `--gene-summary` writes `<out>.gene.diff.gz` with per-gene Simes `Gene_Pvalue`, stratified `Gene_FDR`, top event metadata, HGNC `Gene_Name` (when `-x <index.lidx>` is supplied), and joined DGE summaries when run with `--dge` / `--all`.

### 6.2 Integrated Length-Offset Differential Gene Expression (`--dge` / `--dge-only`)

To unify splicing and expression inside one covariate design, `langur delta --dge` (or `--all` for `--dge --eb-posterior --gene-summary`, or `--dge-only` to skip splicing) reads sibling `.gene.tpm.gz` and `.isoform.tpm.gz` files and runs `tximport`-style length-offset **Negative-Binomial Quasi-Likelihood $F$-testing (`NB-QLF`)**:
- **Normalization & offsets:** Computes abundance-weighted per-gene effective-length offsets $\log(\tilde{\ell}_{gj})$ from `.isoform.tpm.gz` and **DESeq2 geometric median-of-ratios** size factors (with automatic `poscounts` and library-size fallbacks for sparse cohorts), filtering genes below `--dge-min-count` (default `10`).
- **Dispersion & QL inference:** Estimates trended NB dispersions via Cox–Reid adjusted profile likelihood, evaluates Lun–Smyth exact zero-boundary $d_{\text{eff}}$, moderates QL dispersions via Phipson–Smyth robust EB, and computes `NB-QLF` $F$-tests with BH FDR (plus Student-$t_2$ `Post_Log2FC`, `Post_SD`, `LFSR`, `Svalue`, and `Prob_LFC` at `--lfc-thresh 0.5` under `--eb-posterior`).
- **Output (`<out>.dge.diff.gz`):** Emits `Gene`, `Gene_Name` (resolved via `-x <index.lidx>`), `BaseMean`, `Mean_TPM_A`, `Mean_TPM_B`, `Log2FC`, `SE`, `NB_Disp`, `QL_Disp`, `F_Stat`, `DF`, `Pvalue`, `FDR`, and optional EB columns.

### 6.3 ORF, Frameshift & 50-nt EJC NMD-PTC Annotation (`langur annotate`)

Alternative splicing frequently regulates gene expression by toggling premature termination codons (PTCs) that trigger nonsense-mediated decay (NMD). `langur annotate` predicts coding and NMD consequences directly from `<out>.diff.gz` (or `<out>.manifest.json`), GTF, and genome FASTA, streaming FASTA chromosome-by-chromosome at `< 500 MB` peak RAM (~5 s across `109k–169k` human events):
- **Reference transcript selection:** Isolates PAR/alt-contig transcripts by `(chrom, transcript_id)`, ranks `protein_coding` ahead of NMD/NSD/retained-intron biotypes, prioritizes `MANE_Select` > `Ensembl_canonical` > `appris_principal_1` > longest CDS (supporting both `exon` and `transcript` GTF lines and GFF3 comma-separated tags), and extends GENCODE `CDS` intervals through explicit `stop_codon` features.
- **Isoform reconstruction & 50-nt EJC rule:** For each event (`CE`, `RI`, `AA`, `AD`, `AF`, `AL`, `TS`, `TE`, `BS`), constructs both the included and excluded spliced mRNA sequences—including unannotated intronic cryptic exons, strand-aware `AF`/`AL` terminal clipping, and tandem `AA`/`AD` edge trimming—translates from the canonical start codon, computes spliced `is_mod3` (`In-frame` / `Frameshift` / `In-frame_PTC`) and `Delta_AA`, and tests whether the first in-frame stop codon lies strictly more than `--ejc-dist` nt (default `50` nt; Nagy & Maquat, 1998) upstream of the last exon-exon junction (`PTC_Inc`, `PTC_Exc`).
- **Consequence taxonomy:** Appends `Ref_Tx`, `Region` (`5UTR`/`CDS`/`3UTR`/`ncRNA`), `Event_Len_bp`, `Frame_Effect`, `Delta_AA`, `PTC_Inc`, `PTC_Exc`, and `Consequence` (`NMD_on_Inclusion`, `NMD_on_Exclusion`, `PTC_Both`, `In-frame_CDS`, `Frameshift_NoNMD`, `Start_or_Stop_Altered`, `UTR_Only`, `Non-coding`, `Circular_RNA`), and atomically registers the annotated table in `<out>.manifest.json`.

### 6.4 Dedicated PAS-Anchored 3'-UTR Alternative Polyadenylation (`quant`, `--pas`, `delta --apa`)

Tandem 3'-UTR exon-body `TS`/`TE` nodes exhibit 4.4×–8.4× higher overdispersion than canonical splice junctions because fragment starts are spatially autocorrelated across terminal exons and split across dense `< 100 bp` poly(A) slivers. `v1.5.0` introduces a dedicated **PAS-anchored 3'-UTR APA module** enabled by default in `quant` (`--no-apa` to opt out) and decoupled from splicing:
- **CSG terminal-exon calibration & PAS clustering (`crates/langur-core/src/quant/apa.rs`):** Accepts curated cleavage atlases (`--pas`, e.g., PolyASite 2.0, PolyA_DB, or `langur discover --pas-out`, plain or `.gz`) or automatically extracts GTF terminal-exon cleavage sites by default. Walks the CSG terminal exon (distinguishing exonic `RR` A3SS acceptors from retained introns and filtering donor-readthrough bleed when an exclusive multi-PAS `TUTR` exists), applies gene-level adaptive relative BED score pruning, collapses dense PAS clusters within `100 bp`, and masks proximal internal-priming A-rich tracts.
- **Monotonic-suffix segment EM & `Inf_Var`:** Tallies fragment 3' / 5' positions across consecutive inter-PAS segments using FLD-exact end-profile effective lengths, solves PAS usage proportions $\pi_1, \dots, \pi_K$ via SQUAREM-accelerated monotonic-suffix EM, computes the length-weighted distal usage index (`Psi_Distal` / WUI $\in [0, 1]$), `PAU_Proximal`, `PAU_Distal`, and deterministic Dirichlet-bootstrap `Inf_Var`, and writes `<out>.apa.gz`.
- **Covariate-aware differential APA (`crates/langur-core/src/delta/apa.rs`):** `langur delta --apa` (auto-enabled by `--all` when sibling `.apa.gz` files exist) or `--apa-only` performs bidirectional cohort-wide active-span trimming (dead proximal heads and dead distal tails on `TUTR` genes with exact prefix read merging and Dirichlet-bootstrap `Inf_Var` re-estimation) and models `Psi_Distal` with depth-trended `BB-QLF` (incorporating `Inf_Var` effective-read scaling, `--apa-min-reads 20`, optional `--eb-posterior`, and full multivariable/continuous/omnibus designs), emitting `<out>.apa.diff.gz` (`DeltaPsi_Distal`, `APA_Shift`, `Pvalue`, `FDR`, and EB posteriors) linked in `<out>.manifest.json` and rendered in the interactive Marimo report's APA tab.

### 6.5 Deterministic Run Manifest & Zero-Install Marimo Report (`langur report`)

Every `langur delta` run writes a deterministic, relative-path **`<out>.manifest.json`** (`schema_version = 1`) cataloging design metadata, active modalities, summary counts, and links to `.diff.gz`, `.gene.diff.gz`, `.dge.diff.gz`, `.annotated.diff.gz`, and `cohort_qc.tsv`. Passing this manifest to `langur report <out>.manifest.json -o report.py` generates a self-contained, `marimo check`-clean **PEP 723 reactive Marimo notebook** (`uvx marimo run --sandbox report.py`; pinned to `marimo>=0.14.0`, `polars`, `altair` via Narwhals with zero `pyarrow`/`pandas` dependency) organized into four interactive tabs:
1. **Overview & Cohort QC:** Automated QC status checks, interactive Cohort QC table linked two-way to Alignment Rate and RNA Integrity (`Decay_3p_5p` vs. `Median_RI_Psi`) plots with reference cutoff guides (`50%` alignment floor, `x = 1.0` uniform decay, conditional `x = 2.0` 3'-bias guide, cohort-relative elevated-RI guide).
2. **Discovery Explorer (Splicing & DGE):** Reactive FDR/effect-size sliders, EB shrinkage toggle, omnibus GLM fallback, server-side Altair point capping, and full two-way plot ↔ table linking—clicking a splicing volcano dot pins & pre-selects Row 1 of the table and renders a **zero-dependency inline-SVG Mini-Sashimi schematic** side-by-side (supporting all 9 event types `CE`/`RI`/`AA`/`AD`/`AF`/`AL`/`TS`/`TE`/`BS`, `5' → 3'` transcript orientation, `PTC`/length pills, and single-track `"Cohort Mean"` omnibus mode), while checking table rows highlights and labels them back on the volcano without losing pan/zoom or tab state.
3. **Cross-Layer Coupling (Splicing × DGE × NMD):** Joins gene-level splicing, DGE `Log2FC`, and `langur annotate` PTC calls into mechanistic categories (**`Poison_Exon_NMD_Down`**, **`NMD_Rescue_Up`**, **`Protein_Isoform_Switch`**, **`Complex_Coupled`**, **`Splicing_Only`**, **`DGE_Only`**), with click-to-inspect Gene Drill-Down.
4. **Export & Provenance:** Lazy `mo.download` CSV and gene-symbol list exports plus full manifest provenance.

<details>
<summary><b>Mathematical Details: Beta-Binomial QLF GLM, Cox–Reid APL, Exact Zero-Boundary df &amp; EB Shrinkage</b></summary>

- **Effective depth & continuous Beta-Binomial log-likelihood:** With $v_j = \text{InfVar}_j$ and nominal Beta variance $v_{\text{nom}}(\Psi_j, n_j) = (\Psi_j n_j + 1)((1-\Psi_j)n_j + 1)/((n_j+2)^2(n_j+3))$,

  $$
  n_{\text{eff}, j} = \max\!\left(1.0,\; n_j \cdot \text{clamp}\!\left(\frac{v_{\text{nom}}(\Psi_j, n_j)}{v_j},\; 0.1,\; 1.0\right)\right), \qquad k_j = \Psi_j n_{\text{eff}, j}, \qquad r_j = n_{\text{eff}, j} - k_j,
  $$

  precision $M = (1-\phi)/\phi = e^\theta$, and $\mu_j = \text{logistic}(x_j^\top \beta)$:

  $$
  \ell(\beta, M) = \sum_{j=1}^{m} \left[\ln\Gamma(k_j + M\mu_j) + \ln\Gamma(r_j + M(1-\mu_j)) - \ln\Gamma(n_{\text{eff},j} + M) + \ln\Gamma(M) - \ln\Gamma(M\mu_j) - \ln\Gamma(M(1-\mu_j))\right].
  $$

  Solved via damped IRLS (`< 1e-14` `trigamma`, adaptive Cholesky damping, backtracking line search, ridge $\lambda = 10^{-4}$, intercept $10^{-6}$) for guaranteed finite convergence under complete separation.

- **Constitutive exclusion:** Events with $\sum k_j < 1$, $\sum r_j < 1$, pooled $\bar{\Psi} \le 0.01$ or $\ge 0.99$, or $\max \Psi_j - \min \Psi_j < 10^{-4}$ receive their stratum prior $\mu_\theta$ directly.

- **Depth-trended Cox–Reid APL & exact Lun–Smyth zero-boundary $d_{\text{eff}}$:** Within each stratum (**Spliced** vs. **Tandem UTR**, fallback if $< 20$ interior events) on $\theta \in [-4.0, 11.5]$, Cox–Reid APL dispersions are shrunk toward a mean-depth trend $\mu_\theta(\bar{n}_i)$ with robust Phipson–Smyth EB variance moderation ($d_0$), and exact active residual degrees of freedom are computed via pivoted QR on non-boundary observations:

  $$
  \text{APL}(\theta) = \ell(\hat{\beta}(\theta), e^\theta) - \tfrac{1}{2}\ln\det\!\left(X^\top W X + 10^{-8} I\right), \qquad d_{\text{eff}, i} = n_{\text{active}, i} - \operatorname{rank}(X_{\text{active}, i}).
  $$

- **Pass 3 `BB-QLF` inference & Student-$t_2$ EB posteriors:** Evaluates moderated quasi-likelihood $F$-statistics $F_i = (\text{LRT}_i / \text{df}) / \tilde{s}_i^2$ against $F_{\text{df},\; d_{\text{eff},i} + d_0}$ (and similarly for length-offset `NB-QLF` in `--dge`). Under `--eb-posterior`, $F$-calibrated signed $z$-scores are shrunk under a zero-centered Student-$t_2$ scale-mixture (`ET`) prior solved via SQUAREM + Böhning VEM with KKT certification to produce `Post_DeltaPsi` / `Post_Log2FC`, `Post_SD`, `LFSR`, `Svalue`, and `Prob_Dpsi` / `Prob_LFC`.
- **Numerical safeguards:** The `0.1` variance-ratio floor keeps highly ambiguous observations from collapsing to zero weight; bounding $\theta \in [-4.0, 11.5]$ spans $\phi \approx 10^{-5}$ to $0.98$ without overflow; robust prior-df moderation prevents outlier events from distorting cohort-wide shrinkage; and weak ridge penalties ($\lambda = 10^{-4}$, intercept $10^{-6}$) ensure finite IRLS estimates under complete separation without distorting interior log-odds ratios.

</details>

---

## 7. Benchmarks & Validation

> **Benchmark Environment & Exact Tool Versions:** All wall-clock timings and peak memory footprints (`peak memory footprint` and `max RSS` via `/usr/bin/time -l`) were measured on an Apple MacBook Pro 16-inch (Nov 2024; Apple M4 Max, `arm64`, 16-core [12P/4E], 64 GB unified memory, NVMe SSD, macOS) using 16 threads (`Whippet.jl` single-threaded under Rosetta 2). Disk sizes are reported in decimal GB (`1 GB = 10^9 bytes`) throughout. Core 6-way WTC11, Geuvadis 14/100, and ENCODE `PTBP1` baselines were established on **Langur `v1.0.1`** and extended across **`v1.1.0–v1.5.0`** (Section 7.5) with full `.psi.gz` / `.tpm.gz` / `.jnc.gz` / `.diff.gz` backward compatibility (`.lidx` upgraded to v2 in `v1.5.0`); competitor versions: **`Whippet2-turbo` `v2.0.1-turbo`** (Julia 1.9), **`Whippet.jl` `v1.6.2`** (Julia 1.6), **`STAR` `2.7.11b`**, **`MAJIQ` `v3.0.25`** (native `arm64` C++17 `majiq-v3`), **`rMATS-turbo` `v4.3.0`**, **`Salmon` `2.12.0`** (native `arm64` Rust, selective decoys + `--gcBias --seqBias`), **`SUPPA2` `2.4`**, **`edgeR`**, **`DESeq2`**, **`CIRCexplorer2`**, **`CIRI2`**, **`QAPA`**, **`LABRAT`**, **`DaPars2`**, and **`APAlyzer`**. Cross-platform compilation and automated unit/parity tests are verified continuously on both Linux `x86_64` and macOS `arm64` via GitHub Actions.

### 7.1 Real-Data Long-Read Validation: LRGASP WTC11 (GRCh38, 6-Way Illumina vs. PacBio HiFi)

Following MAJIQ V3 (Aicher *et al.*, 2026), we benchmarked all three CSG generations alongside **`Salmon 2 + SUPPA2`**, **`STAR + MAJIQ v3`** (official GENCODE v38 basic GFF3), and **`STAR + rMATS-turbo`** on real human WTC11 RNA-seq (LRGASP, Pardo-Palacios *et al.*, 2024; ENCODE `ENCSR673UKZ` Rep 1: **45.78M pairs = 91.57M unstranded 100 bp reads**, 16T, `--biascorrect`) on full **GRCh38 + GENCODE v38 basic** (**60,649 genes**, **111,832 transcripts**). Orthogonal ground-truth PSI was tallied directly from pooled 3-replicate matched WTC11 PacBio HiFi FLNC alignments (ENCODE `ENCSR507JOF`: `6.79M` reads, `MAPQ >= 20`, minimap2 `ts`-tag strand-oriented; requiring $\text{LR} \ge 20$, $\text{SR} \ge 10$).

#### A. GRCh38 Index Build & WTC11 End-to-End Performance (6-Way)
| Stage (GRCh38 GENCODE v38) | **Langur** *(Rust, 16T)* | `Whippet2-turbo` *(`v2.0.1-turbo`, 16T)* | `Whippet.jl` *(1T)* | `Salmon 2 + SUPPA2` *(16T)* | `STAR + MAJIQ v3` *(16T)* | `STAR + rMATS-turbo` *(16T)* |
|---|---:|---:|---:|---:|---:|---:|
| **Index / Setup** *(uncompressed FASTA)* | **9.51 s** · **3.47 GB** *(4.26 GB RSS)* · **1.04 GB** *(incl. 1.31 Gb decoys; `.lidx` v2)* | 28.6 s · 5.33 GB · 0.69 GB | 753.8 s · 9.87 GB · 0.63 GB | **110.8 s** *(`102.0 s` + `8.8 s`)* · **17.93 GB** *(25.56 GB RSS)* · **8.51 GB** | **700.7 s** *(`683.1 s` STAR + `17.6 s` `gff3`)* · **35.09 GB** · **29.5 GB** | **683.1 s** *(11m 23s)* · **35.09 GB** *(35.02 GB RSS)* · **29.5 GB** |
| **Index Load** | **< 1 ms** (`mmap`) | 1.83 s | 1.71 s | 1.02 s | 14.0 s *(STAR)* | 14.0 s |
| **End-to-End** *(91.6M reads)* | **26.66 s** (`3.43M/s`) · **0.95 GB** *(2.10 GB RSS; incl. APA; `26.09 s` `--no-apa`)* | 82.3 s (`1.11M/s`) · 9.10 GB | 1,467.4 s (`62.4k/s`) · 7.00 GB | **190.5 s** *(`188.7 s` + `1.8 s`)* · **12.24 GB** | **370.9 s** *(`357.0 s` STAR + `13.9 s` MAJIQ¹)* · **31.64 GB** *(STAR)* / 653 MB *(MAJIQ)* | **526.1 s** *(`357.0 s` + `169.1 s`)* · **31.64 GB** *(STAR)* / 493 MB *(rMATS)* |
| **BAM Disk** | **0 GB** | 0 GB | 0 GB | **0 GB** | **5.1 GB** *(sorted BAM + `.bai`)* | **5.1 GB** *(sorted BAM)* |
| **Mapped Pairs** *(of 45.78M)* | **29.99M (65.5%)** *(387k decoy-filtered)* | 24.70M (53.9%) | 24.70M (53.9%) | **30.44M (66.5%)** | 30.55M (66.7%) unique + 1.87M multi *(genome)* | 30.55M (66.7%) unique + 1.87M multi *(genome)* |
| **Event & Quant Scope** | `CE/AA/AD/RI/AF/AL`, `TS/TE`, $K_n \ge 2$, APA, `BS`, TPMs | Same *(no APA)* | Same *(no APA)* | `SE/A3/A5/RI/AF/AL/MX` *(from TPMs)*, TPMs | LSV junctions + IR + *de novo* *(no TPMs)* | Binary `SE/A3SS/A5SS/RI/MXE` only *(no `AF`/`AL`/TPMs)* |

*`Langur v1.5.0` accelerates WTC11 `quant` 2.7× over `v1.0.1` (`72.7 s → 26.66 s`, retired instructions `10.6T → 3.56T` vs. `30.4T` in `Salmon 2`, **8.5× fewer instructions**) while adding default `--stranded auto`, 11,784-gene APA, and QC; full-depth zero-STAR `discover` (SJ + `--pas-out`) completes in `27.18 s` (`pass2 = 0.26 s`, `2.10 GB` footprint). ¹ `majiq-v3` post-BAM stages are fast (`sj 8.88 s · build 1.39 s · psi-coverage 1.66 s · quantify 1.94 s` = `13.9 s`, plus `~10 s` `samtools index`), with total runtime and memory dominated by `STAR`.*

#### A2. Linux `x86_64` Six-Way Verification (`AWS m7i.4xlarge`, Intel Xeon Platinum 8488C, 8 cores / 16 vCPU, 61 GiB RAM, `gp3` EBS)
To verify scaling on standard Linux `x86_64` cloud/HPC hardware and eliminate Rosetta 2 confounding for legacy `Whippet.jl` (executing natively on `x86_64` under Julia 1.6.7), all six WTC11 pipelines were timed via `/usr/bin/time -v` alongside `/proc` private heap (`RssAnon`) polling:

| Pipeline (Linux `x86_64`, GRCh38 + WTC11 91.6M reads) | Threads | Index Wall Time | Index Max RSS / Disk | WTC11 Quant Wall Time | Quant Max RSS (`RssAnon`) | Output / BAM Disk | Langur Speedup |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Langur v1.0.1** | `16T` | **29.2 s** | 4.40 GB (`4.33`) / 1.11 GB | **153.1 s** warm *(162.1 s cold `mmap`)*¹ | **2.60 GB (`1.49 GB` anon)** | `19.2 MB` *(no BAM)* | `1.0×` |
| `Whippet2-turbo v2.0.1-turbo` | `16T` | 60.6 s | 3.36 GB (`2.20`) / 0.72 GB | 216.5 s | 9.36 GB (`9.16 GB` anon) | `~14 MB` *(no BAM)* | `1.4×` |
| `Salmon 2.12.0 + SUPPA2 v2.4` | `16T` | 325.3 s | 17.48 GB / 8.50 GB | 377.6 s *(373.7 s + 3.9 s)* | 9.12 GB (`9.11 GB` anon) | `~12 MB` *(no BAM)* | **2.5×** |
| `STAR 2.7.11b + MAJIQ v3` | `16T` | 1,184.8 s | 36.24 GB / 29.54 GB | 628.5 s *(599.2 s + 4.9 s + 24.4 s)* | 32.29 GB (`32.28 GB` anon) | `4.67 GB` BAM+BAI | **4.1×** *(3.9× cold)* |
| `STAR 2.7.11b + rMATS-turbo v4.3.0` | `16T` | 1,167.3 s | 36.24 GB / 29.53 GB | 746.7 s *(599.2 s + 4.9 s + 142.6 s)* | 32.29 GB (`32.28 GB` anon) | `4.67 GB` BAM+BAI | **4.9×** *(4.6× cold)* |
| Legacy `Whippet.jl` *(native `x86_64`, zero Rosetta 2)* | `1T` | 1,101.5 s | 4.46 GB / 0.67 GB | **1,903.9 s** *(31m 44s)* | 6.65 GB (`6.51 GB` anon) | `~14 MB` *(no BAM)* | **12.4×** *(37.8× index)* |

*¹ Cold `mmap` measured immediately after `sync && echo 3 > /proc/sys/vm/drop_caches` (`9.0 s` page-in overhead on `gp3` EBS). Private `RssAnon` (`1.49 GB`) matches macOS peak physical footprint (`1.35–1.44 GB`), while total Linux Max RSS (`2.60 GB`) includes the `1.11 GB` shared read-only `.lidx` page cache. Native `x86_64` legacy `Whippet.jl` ran slower than under Rosetta 2 on Apple M4 Max (`18m 21s` vs. `12m 34s` indexing; `31m 44s` vs. `24m 27s` quant), confirming Rosetta 2 did not inflate legacy Whippet's baseline runtime.*

#### B. 3-Way CSG Stratified PacBio HiFi Concordance (Non-Constitutive, $n = 13{,}359$)
| Stratum ($0.05 \le \Psi_{\text{LR}} \le 0.95$) | $n$ | **Langur ($r$ / $\rho$ / MAE)** | `Whippet2-turbo` ($r$ / $\rho$ / MAE) | Original `Whippet.jl` ($r$ / $\rho$ / MAE) |
|---|---:|---|---|---|
| **All canonical** | 13,359 | **0.9338 / 0.8715 / 0.0789** | 0.9316 / 0.8689 / 0.0821 | 0.9064 / 0.8473 / 0.1023 |
| **CE** (Core exon) | 8,704 | **0.9251 / 0.7852 / 0.0761** | 0.9217 / 0.7822 / 0.0783 | 0.9121 / 0.7644 / 0.0870 |
| **AA** (Alt. acceptor) | 1,699 | **0.9266 / 0.9145 / 0.0758** | 0.9247 / 0.9143 / 0.0808 | 0.8440 / 0.8517 / 0.1494 |
| **AD** (Alt. donor) | 1,390 | **0.9221 / 0.9079 / 0.0821** | 0.9154 / 0.8988 / 0.0870 | 0.8567 / 0.8425 / 0.1289 |
| **RI** (Retained intron) | 815 | **0.9029 / 0.8862 / 0.0899** | 0.8996 / 0.8787 / 0.0955 | 0.8760 / 0.8537 / 0.1109 |
| **AF** (Alt. first exon) | 489 | **0.9088 / 0.8535 / 0.0965** | 0.9062 / 0.8388 / 0.0992 | 0.8936 / 0.8158 / 0.1096 |
| **AL** (Alt. last exon) | 262 | **0.8425 / 0.7417 / 0.1098** | 0.8281 / 0.7071 / 0.1183 | 0.8248 / 0.7168 / 0.1232 |
| **Binary ($K_0 / K_1$)** | 6,065 | **0.9332 / 0.8260 / 0.0841** | 0.9304 / 0.8229 / 0.0870 | 0.9107 / 0.8117 / 0.1030 |
| **Complex ($K_n \ge 2$)** | 7,294 | **0.9352 / 0.8995 / 0.0746** | 0.9333 / 0.8974 / 0.0780 | 0.9018 / 0.8662 / 0.1017 |

<details>
<summary><b>All-Matched 3-Way CSG Table (n = 117,719) &amp; Per-Tool Own-Coverage</b></summary>

| Stratum (All Matched) | $n$ | **Langur ($r$ / $\rho$ / MAE)** | `Whippet2-turbo` ($r$ / $\rho$ / MAE) | Original `Whippet.jl` ($r$ / $\rho$ / MAE) |
|---|---:|---|---|---|
| **All canonical** | 117,719 | **0.9801** / 0.6774 / **0.0162** | 0.9790 / **0.6825** / 0.0165 | 0.9738 / 0.6631 / 0.0185 |
| **CE** | 106,036 | **0.9682** / 0.5697 / **0.0128** | 0.9664 / **0.5758** / 0.0130 | 0.9649 / 0.5438 / 0.0132 |
| **AA** | 3,587 | **0.9676 / 0.9409 / 0.0491** | 0.9651 / 0.9372 / 0.0513 | 0.9352 / 0.9216 / 0.0855 |
| **AD** | 2,988 | **0.9644 / 0.9393 / 0.0527** | 0.9614 / 0.9381 / 0.0558 | 0.9394 / 0.9163 / 0.0778 |
| **RI** | 2,004 | **0.9720** / 0.9341 / 0.0533 | 0.9704 / **0.9376** / **0.0509** | 0.9599 / 0.9272 / 0.0599 |
| **AF** | 2,255 | **0.9777 / 0.8147 / 0.0280** | 0.9772 / 0.7923 / 0.0289 | 0.9735 / 0.7751 / 0.0318 |
| **AL** | 849 | **0.9500** / 0.7729 / **0.0480** | 0.9434 / **0.7730** / 0.0500 | 0.9422 / 0.7585 / 0.0519 |
| **Binary ($K_0 / K_1$)** | 91,814 | **0.9806 / 0.5518 / 0.0114** | 0.9790 / 0.5505 / 0.0118 | 0.9763 / 0.5391 / 0.0125 |
| **Complex ($K_n \ge 2$)** | 25,905 | **0.9765** / 0.8589 / 0.0330 | 0.9760 / **0.8667** / **0.0328** | 0.9666 / 0.8384 / 0.0396 |

*Per-tool own-coverage ($\text{LR} \ge 20$, tool $\text{SR} \ge 10$): Langur `120,127` events (`14,004` non-constitutive: `0.9286 / 0.8663 / 0.0821`), `Whippet2-turbo` `119,842` (`13,848`: `0.9289 / 0.8666 / 0.0842`), `Whippet.jl` `124,279` (`14,775`: `0.9003 / 0.8386 / 0.1073`).*

</details>

#### C. 6-Way Paradigm Comparison & Exact-Event Sensitivity Checks

**Strictly matched 6-way non-constitutive intersection (`CE/AA/AD/RI`, $n = 3{,}672$, Node-Level PacBio Truth):**

| Stratum | $n$ | **Langur** ($r$ / $\rho$ / MAE) | `Whippet2-turbo` | `Whippet.jl` | **`STAR + MAJIQ v3`** | **`STAR + rMATS JC`** | **`Salmon 2 + SUPPA2`** |
|---|---:|---|---|---|---|---|---|
| **All 6-way shared** | 3,672 | **0.9568 / 0.9402 / 0.0653** | 0.9518 / 0.9350 / 0.0697 | 0.9188 / 0.9052 / 0.0966 | 0.8924 / 0.8755 / 0.0948 | 0.9186 / 0.8876 / 0.0854 | 0.6980 / 0.6802 / 0.1694 |
| **`CE / SE`** | 2,473 | **0.9595 / 0.9351 / 0.0656** | 0.9532 / 0.9277 / 0.0698 | 0.9462 / 0.9152 / 0.0793 | 0.9152 / 0.8902 / 0.0886 | 0.9477 / 0.9104 / 0.0762 | 0.7015 / 0.6803 / 0.1695 |
| **`AA / A3`** | 860 | **0.9528 / 0.9459 / 0.0622** | 0.9469 / 0.9401 / 0.0683 | 0.8664 / 0.8812 / 0.1452 | 0.8534 / 0.8430 / 0.0998 | 0.8676 / 0.8450 / 0.0949 | 0.6958 / 0.6805 / 0.1672 |
| **`AD / A5`** | 175 | 0.9532 / **0.9482 / 0.0676** | **0.9584 / 0.9510** / 0.0677 | 0.8982 / 0.8952 / 0.1090 | 0.7622 / 0.7436 / 0.1581 | 0.8082 / 0.7733 / 0.1299 | 0.7290 / 0.7230 / 0.1626 |
| **`RI`** | 164 | **0.9375 / 0.9183 / 0.0742** | 0.9335 / 0.9105 / 0.0781 | 0.9160 / 0.8978 / 0.0903 | 0.8689 / 0.8334 / 0.0954 | 0.8312 / 0.8212 / 0.1270 | 0.6297 / 0.6120 / 0.1876 |
| **Binary ($K_0 / K_1$)** *(identical estimand)* | 1,635 | **0.9540 / 0.9365 / 0.0693** | 0.9492 / 0.9330 / 0.0734 | 0.9198 / 0.9064 / 0.0976 | 0.9431 / 0.9259 / 0.0718 | 0.9499 / 0.9266 / 0.0719 | 0.7403 / 0.7297 / 0.1560 |
| **Complex ($K_n \ge 2$)** *(node vs. LSV/binary)* | 2,037 | **0.9604 / 0.9445 / 0.0621** | 0.9551 / 0.9376 / 0.0668 | 0.9181 / 0.9039 / 0.0958 | 0.8569 / 0.8379 / 0.1133 | 0.8940 / 0.8549 / 0.0963 | 0.6643 / 0.6390 / 0.1802 |

**Exact-event sensitivity checks (`MAJIQ v3`, `SUPPA2`, and `rMATS` under their own exact PacBio estimands):**

| Sensitivity Check (Non-Constitutive, Exact Competitor-Event Truth) | $n$ | **Langur ($r$ / $\rho$ / MAE)** | `Whippet2-turbo` | `Whippet.jl` | Target Baseline ($r$ / $\rho$ / MAE) |
|---|---:|---|---|---|---|
| **vs. `STAR + MAJIQ v3`** — All annotated SJ LSVs (`6,194` LSVs, `.jnc` ratio) | 12,899 | **0.9602 / 0.9445 / 0.0645** | 0.9458 / 0.9289 / 0.0747 | — | **0.9603 / 0.9455 / 0.0632** *(`MAJIQ v3`)* |
| **vs. `STAR + MAJIQ v3`** — Binary SJ LSVs (`K = 2`, `4,278` LSVs, `.jnc` ratio) | 8,556 | **0.9633** / 0.9470 / 0.0637 | 0.9484 / 0.9302 / 0.0741 | — | 0.9629 / **0.9477 / 0.0622** *(`MAJIQ v3`)* |
| **vs. `STAR + MAJIQ v3`** — Complex SJ LSVs (`K ≥ 3`, `1,916` LSVs, `.jnc` ratio) | 4,343 | **0.9525 / 0.9350 / 0.0661** | 0.9389 / 0.9202 / 0.0761 | — | **0.9538 / 0.9365 / 0.0651** *(`MAJIQ v3`)* |
| **vs. `Salmon 2 + SUPPA2`** — Binary ($K_0/K_1$, identical estimand) | 2,339 | **0.9403 / 0.9232 / 0.0734** | 0.9349 / 0.9193 / 0.0773 | 0.8884 / 0.8778 / 0.1083 | 0.7393 / 0.7299 / 0.1563 *(`SUPPA2`)* |
| **vs. `Salmon 2 + SUPPA2`** — Complex ($K_n \ge 2$) | 2,971 | **0.8180 / 0.8062 / 0.1179** | 0.8168 / 0.8053 / 0.1207 | 0.7793 / 0.7706 / 0.1478 | 0.7262 / 0.7203 / 0.1602 *(`SUPPA2`)* |
| **vs. `Salmon 2 + SUPPA2`** — All 6 event types (`SE/A3/A5/RI/AF/AL`) | 5,310 | **0.8718 / 0.8589 / 0.0983** | 0.8686 / 0.8565 / 0.1016 | 0.8281 / 0.8194 / 0.1304 | 0.7322 / 0.7255 / 0.1585 *(`SUPPA2`)* |
| **vs. `STAR + rMATS JC`** — Binary ($K_0/K_1$, identical estimand) | 2,747 | **0.9398 / 0.8728 / 0.0692** | 0.9356 / 0.8712 / 0.0726 | 0.9094 / 0.8514 / 0.0931 | **0.9507 / 0.8892 / 0.0665** *(`rMATS JC`)* |
| **vs. `STAR + rMATS JC`** — Complex ($K_n \ge 2$, different estimands) | 3,744 | 0.7942 / 0.7190 / 0.1216 | 0.7906 / 0.7158 / 0.1245 | 0.7616 / 0.6979 / 0.1449 | 0.8732 / 0.8110 / 0.0979 *(`rMATS JC`)* |

*Reference intersections: 5-way excluding MAJIQ (`n = 4,693` non-constitutive, node truth): Langur `0.9507 / 0.9350 / 0.0688` vs. `Whippet2-turbo` `0.9456 / 0.0728`, `STAR + rMATS JC` `0.9099 / 0.0896` (`Complex K_n >= 2`, `n = 2,685`: `0.9551 / 0.0648` vs. `0.8863 / 0.0993`, -35% MAE), `Salmon 2 + SUPPA2` `0.6832 / 0.1747`. All `16,591` non-constitutive `MAJIQ v3` LSVs (`35,917` connections incl. IR & `9,254` de novo connections): `0.9491 / 0.9272 / 0.0689` (`Splice junctions`: `0.9535 / 0.0670`; `IR`: `0.8466 / 0.0867`; `De novo`: `0.8523 / 0.0702`). 4-way alignment-free across all 6 event types (`n = 6,436` non-constitutive, node truth): Langur `0.9408 / 0.9257 / 0.0749` vs. `Salmon 2 + SUPPA2` `0.6515 / 0.6379 / 0.1863`.*

#### D. Real-Data Gene & Isoform Expression Concordance vs. `Salmon 2`
Stage 1 abundance across `60,649` GENCODE v38 genes (`15,378` at $\text{TPM} \ge 1$) and `111,334` non-duplicate transcripts (`27,220` at $\text{TPM} \ge 1$) vs. selective-alignment `Salmon 2` (`--gcBias --seqBias`):

| Tool (WTC11 Rep 1, `--biascorrect`) | Gene $\rho$ (all / $\ge 1$) | Gene $\log_2 r$ | **Gene MedARD ($\ge 1$)** | Isoform $\rho$ (all / $\ge 1$) | Isoform $\log_2 r$ | **Isoform MedARD ($\ge 1$)** |
|---|---:|---:|---:|---:|---:|---:|
| **Langur (CC-VBEM)** | **0.9244 / 0.9684** | **0.9675** | **0.0410** *(3.2×–3.4× closer)* | **0.8989 / 0.9211** | **0.9518** | **0.0678** *(2.1×–2.3× closer)* |
| `Whippet2-turbo` | 0.9019 / 0.9607 | 0.9638 | 0.1305 | 0.8188 / 0.8991 | 0.9367 | 0.1399 |
| Original `Whippet.jl` | 0.9017 / 0.9595 | 0.9624 | 0.1402 | 0.8127 / 0.8780 | 0.9266 | 0.1557 |

**Key findings:**
1. **27/27 clean sweep across CSG generations:** Langur ranks #1 across every non-constitutive event type and complexity stratum, cutting `AA` MAE **-49%**, `AD` **-36%**, and complex $K_n \ge 2$ MAE **-27%** vs. `Whippet.jl` while improving every stratum over `Whippet2-turbo`.
2. **Expression parity with `Salmon 2`, decisive splicing win over `Salmon 2 + SUPPA2`:** Langur's CC-VBEM tracks `Salmon 2` **3.2×–3.4× closer** at the gene level and **2.1×–2.3× closer** at the isoform level than legacy Whippet, yet avoids the isoform-deconvolution error that leaks into `SUPPA2` PSI—beating `Salmon 2 + SUPPA2` across **27/27 strata** even under SUPPA2's own exact-event truth (**-53% MAE** on binary $K_0/K_1$) while indexing **7.5× faster**, running **2.6× faster**, and using **9.1× less memory**.
3. **Parity with `STAR + MAJIQ v3` and `STAR + rMATS-turbo` at order-of-magnitude lower cost:** Even on MAJIQ v3's own `6,194` non-constitutive annotated splice-junction LSVs (`12,899` connections, including `4,343` complex `K ≥ 3`), alignment-free Langur `.jnc.gz` ratios match `STAR + MAJIQ v3` head-to-head (`ΔMAE = 0.0013`), while beating both genome-aligned tools on shared binary CSG events and `RI`. On complex hubs, both CSG nodes (Langur) and LSV junctions (`MAJIQ v3`) excel on their respective estimands, with Langur building the index **46–47× faster** (**28×** smaller), running **5.1–7.2× faster** at **23.5× less memory** with **zero BAM files**, and quantifying `AF`/`AL`, tandem UTRs, and TPMs in one pass (`STAR + MAJIQ v3` remains uniquely suited for BAM-direct *de novo* junction discovery without `index --bam`).

### 7.2 Real-Cohort Null Calibration & Multivariable Batch Adjustment: Geuvadis (`ERP001942`)

Following MAJIQ V2 (Vaquero-Garcia et al., 2023), we evaluated empirical null calibration and real-world batch-confounding adjustment across **14 real human CEU LCL donors** from Geuvadis (Lappalainen et al., 2013; `ERP001942`, **353.4M PE pairs = 706.9M 75 bp reads**, GRCh38 GENCODE v38, 16T, `--biascorrect`), intentionally imbalanced across two sequencing centers (`UNIGE`: `6F + 2M`; `ICMB`: `2F + 4M`).

#### A. 14-Sample Cohort Runtime, Memory & Alignment
| Tool (14 Geuvadis Donors, GRCh38) | 14-Sample `quant` | Throughput | Peak Footprint / RSS | Mapped Pairs (of 353.4M) | 6-Sample `delta` *(10-split mean)* | 14-Sample `delta` *(`~ center + sex`)* | `delta` Peak Footprint |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Langur** *(Rust, 16T, `--batch`)* | **347.3 s** *(5m 47s)* | **2.03M/s** | **1.39 GB** / 2.92 GB | **86.05%** *(304.2M; 74.4–93.2%)* | **1.93 s** | **3.63 s** *(7.02 s w/ `--include-utr`)* | **134 MB** *(177 MB UTR)* |
| **`Whippet2-turbo`** *(Julia 1.9, 16T, `--batch`)* | 429.2 s *(7m 09s)* | 1.65M/s | 9.88 GB / 10.13 GB | 73.66% *(260.3M; 65.1–80.4%)* | 20.77 s *(10.8×)* | 46.51 s *(30.93 s unadj.)* | 2.86 GB *(16.2×)* |
| **Original `Whippet.jl` v1.6.2** *(Julia 1.6, 1T)*¹ | **11,145.4 s** *(3h 06m serial)*² | **63.4k/s** *(Solo D1: 52.8k/s)* | **6.30 GB** / 6.37 GB *(Solo D1: 5.53 GB)* | **73.66%** *(260.3M; exact W2 parity)* | **57.74 s** *(29.9×)* | **104.85 s** *(unadj. only)* | **1.23 GB** *(6-samp: 660 MB)* |

*¹ Original `Whippet.jl` v1.6.2 `whippet-quant.jl` fails on raw SRA FASTQs (`ERR188086_1.fastq.gz`) with `Cannot encode 78` (`timbitz/Whippet.jl#135`); stripping line-3 `+ERR...` headers to bare `+` (without modifying any sequences or quality scores) resolved the error cleanly across all 14 samples (whereas `Whippet2-turbo` and `Langur` parse raw SRA FASTQs natively). ² Donor 1 (`ERR188086`) was timed strictly solo (`928.39 s` = `15m 28s`, `52.8k reads/s`, `5.53 GB` footprint / `5.26 GB` RSS, `71.32%` mapped); the remaining 13 donors (`685.5–907.7 s` each at 4× concurrency) summed to `11,145.44 s` (`3.10 h`) serial wall time, mapping the exact same `260,345,641 / 353,445,768` pairs as `Whippet2-turbo`.*

#### B. Real-Data Same-Condition Null Calibration (10 Exact Distinct 3v3 Splits, 6 Female UNIGE Donors)
All $\binom{6}{3}/2 = 10$ unique 3v3 partitions of the 6 same-sex, same-center donors (`-r 5 -s 2`, each tool's own native `.psi.gz` outputs):

| Method | Event Set (mean $n$) | FPR @ $p \le 0.05$ *(mean / med)* | FPR @ $p \le 0.01$ *(mean / med)* | FP @ $\text{FDR} \le 0.05$ *(mean / med)* | Per-Split FPs (`10` splits) |
|---|---:|---:|---:|---:|---|
| **Langur (`Inf_Var`, default Non-const. Spliced)** | Non-const. Sp. (`27,487`) | **1.35%** | **0.05%** | **0.0 / 0.0** | `[0,0,0,0,0,0,0,0,0,0]` (`0` in all `10/10` splits) |
| **Langur (`Inf_Var`, `--include-utr` All Nodes)** | All (`147,196`) | **0.95%** | **0.11%** | **1.2 / 0.0** | `[0,0,12,0,0,0,0,0,0,0]` (`0` in `9/10` splits; `0.0` Sp. + `1.2` UTR) |
| Langur *(ablation: no `Inf_Var`)* | Non-const. / All Sp. | 1.56% / 0.42% *(mean)* | 0.05% / 0.01% *(mean)* | 1.2 / 0.0 *(All / Sp.)* | `[0,0,12,0,0,0,0,0,0,0]` All; `[0,0,0,0,0,0,0,0,0,0]` Sp. (`K2+` FPR `-17.6%` with `Inf_Var`) |
| `Whippet2-turbo` (Strat. GLM) | All (`144,093`) | 1.44% / 1.38% | 0.22% / 0.19% | 0.8 / 0.0 | `[0,0,0,0,0,0,0,0,8,0]` (`8` total) |
| `Whippet2-turbo` (Spliced) | Spliced (`102,539`) | 0.83% / 0.84% | 0.05% / 0.06% | 0.3 / 0.0 | `[0,0,0,0,0,0,0,0,3,0]` (`3` total) |
| `STAR + MAJIQ v3 heterogen` *(Linux `x86_64`)* | Junc (`58,410`) / LSV (`23,671`) | 2.97% / 4.61% *(mean)* | 0.52% / 0.85% *(mean)* | **0.0 / 0.0** | `0` in all 10 splits (`ttest` approx. p-value) |
| `STAR + LeafCutter v0.2.9` *(Linux `x86_64`)* | Clusters (`4,041`) | **8.53% / 9.03%** *(1.7×)* | **2.38% / 2.44%** *(2.4×)* | **7.4 / 3.0** | `0–38` (`3.7` mean with `\|ΔΨ\| ≥ 0.10`; med $p = 0.445$) |
| `STAR + rMATS-turbo v4.3.0` *(Linux `x86_64`)* | 5 canonical (`41,836`) | 4.85% / 4.89% | **2.20% / 2.26%** *(2.2×)* | **199.1 / 205.0** | `100–279` (`154.9` mean with `\|ΔΨ\| ≥ 0.10`) |
| Original `Whippet.jl` v1.6.2 (`Prob ≥ 0.95`) | All (`136,507`) | 1.11% *(call rate)* | — | **1,508.9 / 1,402.0** | `1,014–2,494` (`92.0%` `TS`/`TE`; `120.1` Spliced) |
| Original `Whippet.jl` v1.6.2 (`P ≥ 0.95 & \|ΔΨ\| ≥ 0.1`) | All (`136,507`) | 0.88% *(call rate)* | — | **1,202.9 / 1,099.5** | `851–1,996` (`63.4` Spliced) |

#### C. Multivariable Batch Confounding (`~ center + sex`, 14 Imbalanced CEU Donors)
| Model | Spliced Median $\hat{\phi}$ | Pure Center Artifacts (`FDR ≤ 0.05` Leaks) | `chrX`/`chrY` Hits @ $p \le 0.01$ *(or `Prob ≥ 0.95`)* | `chrX`/`chrY` Enrichment vs. Autosomes | Total Calls (`FDR ≤ 0.05` or `Prob ≥ 0.95`) |
|---|---:|---:|---:|---:|---:|
| **Langur unadjusted (`M vs F`)** | `0.0395` | `0` *(med `\|ΔΨ\| = 0.080`)* | `13` All / `4` Spliced | `1.31×` / `1.20×` | `0` (`0` Spliced) |
| **Langur adjusted (`~ center + sex`)** | **`0.0358`** *(-9.4%)* | **`0`** *(med `\|ΔΨ\| = 0.052`, -35%)* | **`7` Spliced** *(`21` w/ UTR)* | **`1.58×` Spliced** *(`1.41×` w/ UTR)* | **`0` default** *(`13` `TS/TE` w/ `--include-utr`)*³ |
| `Whippet2-turbo` unadjusted (`M vs F`) | `0.0417` | `0` | `17` All / `4` Spliced | `1.61×` / `1.08×` | `0` (`0` Spliced) |
| `Whippet2-turbo` adjusted (`~ center + sex`) | `0.0359` *(-13.9%)* | `0` | `27` All / `6` Spliced | `1.70×` / `1.09×` | `2` (`0` Spliced) |
| `STAR + MAJIQ v3 heterogen` *(unadj., `x86_64`)* | — | `0` | `6` LSVs | — | `0` LSVs |
| `STAR + MAJIQ v3 + MOCCASIN` *(`center`-adj., `x86_64`)* | — | `0` | **`16` LSVs** | — | `3` autosomal LSVs (`0` `chrX/Y`) |
| `STAR + LeafCutter v0.2.9` *(unadj., `x86_64`)* | — | `0` | `3` clusters | — | `5` autosomal clusters (`0` `chrX/Y`) |
| `STAR + LeafCutter v0.2.9` *(`~ center + sex`, `x86_64`)* | — | `0` | `6` clusters | — | `4` autosomal clusters (`0` `chrX/Y`) |
| `STAR + rMATS-turbo v4.3.0` *(unadj., no GLM, `x86_64`)* | — | **`15`** *(same-sex `UNIGE` vs `ICMB`)* | `14` events (`1` `FDR≤0.05`) | — | **`92`** (`91` auto., `56` `\|ΔΨ\|≥0.1`) |
| Original `Whippet.jl` v1.6.2 (`Prob ≥ 0.95`) | — *(no $\phi$)* | `0` | `2` All / `0` Spliced | `0.68×` / `0.00×` *(depleted)* | **90** *(88 auto., 87 `TS`/`TE`, 3 Spliced)* |

**Key findings:**
1. **Cohort speed, memory & alignment recovery:** Langur quantifies all 14 human donors in `5m 47s` (`1.39 GB`) on M4 Max and `11m 34s` (`1.76 GB` `RssAnon` / `2.90 GB` RSS) on 8-core Linux `x86_64`—**32× faster** at **4.5× lower peak memory** than legacy `Whippet.jl` and **4.7–5.3× faster** at **11–18× lower memory** than `STAR + MAJIQ v3 / rMATS-turbo / LeafCutter` (~54–61 min on the same `m7i.4xlarge` node)—while recovering **+43.8M** more mapped pairs (`+12.4 pp`) than legacy Whippet / Whippet2-turbo.
2. **Cross-paradigm human null calibration:** Default `langur delta` (`Inf_Var`, canonical spliced) produces **zero false positives in all 10/10 splits** (`0.0` mean / `0.0` median; `1.2` mean / `0.0` median with `--include-utr`, `0` in `9/10`)—matching `STAR + MAJIQ v3 heterogen` (`0.0` mean FPs/split) without BAMs, while eliminating spliced false positives completely relative to native `Whippet.jl` (`120.1` spliced / `1,508.9` all-event mean), `STAR + rMATS-turbo` (`199.1`), and `STAR + LeafCutter` (`7.4`, which exhibits 1.7–2.4× anti-conservative null tail inflation at $p \le 0.05$ and $p \le 0.01$).
3. **Batch debiasing & `chrX`/`chrY` signal recovery:** Adjusting for `~ center + sex` cuts residual spliced overdispersion $\hat\phi$ by **9.4%** (`0.0395 → 0.0358`; `TS`/`TE` `0.2441` under `--include-utr`), lowers apparent sex `|ΔΨ|` bias across `87` pure concordant autosomal center artifacts by **35%** (`0.080 → 0.052`, `0` leaks at `FDR ≤ 0.05`; e.g., center-driven `ZNF302` drops from unadjusted sex bias `-0.155` to `+0.067`, `FDR = 1.000`), emits **0 autosomal FDR calls by default** (`3.63 s`, `134 MB` peak RSS), and enriches `chrX`/`chrY` spliced hits at $p \le 0.01$ (`4 → 7`, fold-enrichment `1.20× → 1.58×`, recovering X-linked `UBE2A`, `KDM6A`, `ENOX2`, `ARHGEF6`, `CDK16`, `HDAC6`), whereas native `Whippet.jl` calls `90` unadjusted events that are `96.7%` `TS`/`TE` noise (`88` autosomal, `0.68×` depleted on `chrX`/`chrY`). *³ Under `--include-utr`, all `13` `FDR ≤ 0.05` `TS`/`TE` calls (`0` Spliced) are single-stratum (2-donor) `UNIGE_M` or `ICMB_F` tandem UTR/TSS corner outliers (8/9 loci `< 20 bp` terminal slivers), motivating opt-in `--include-utr` gating.*

#### D. 100-Donor Multi-Center, Multi-Population Scaling & Differential Splicing (`ERP001942`, `5.211B` Reads)
To evaluate real large-cohort scaling and asymptotic GLM calibration across 7 sequencing centers (`UNIGE` 20, `ICMB` 18, `CNAG_CRG` 14, `HMGU` 12, `LUMC` 12, `MPIMG` 12, `UU` 12) and 5 populations (`Utah` 29, `Finnish` 19, `British` 18, `Tuscan` 18, `Yoruba` 16; `51F / 49M`):
- **`langur quant --batch` (`AWS m7i.4xlarge`, 5 × 20-donor chunks):** Quantified all **100 donors (`2.605B` pairs = `5.211B` reads, `87.7%` mapped)** in **89.5 min (`1.49 h`; `53.7 s`/donor)** at a flat **`1.73 GB` `RssAnon`** (`2.87 GB` Max RSS) and **`1.68 GB`** total `.psi.gz` disk output with **zero BAMs**.
- **10× stratified `50v50` nulls (`~ center + pop + sex + null_grp`, 13 params, `77.9 s`/split w/ `--include-utr`, `507 MB` `RssAnon`):** Interior polymorphic spliced events (`n ≈ 31,000`/split) converged asymptotically to exact nominal calibration (**`4.53%`** at $p \le 0.05$, **`0.90%`** at $p \le 0.01$, **`0.40`** mean `FDR ≤ 0.05` FPs, `0` in `7/10` splits). Across all ~130,400 spliced events at `FDR ≤ 0.05 & |ΔΨ| ≥ 0.05`, Langur averaged **`1.00` FP/split** (`0` in `5/10`, max `4`; `6.80` without $|\Delta\Psi|$ threshold), while `--include-utr` `TS`/`TE` (`49.5` mean FPs; median $\hat\phi = 0.245$ vs. `0.029` spliced = `8.4×`) remained strictly isolated in its own stratum.
- **Biological contrasts (`~ center + pop + sex`, `35.5 s` / `0.44 GB` default on M4 Max; `65–72 s` w/ `--include-utr`, 100% bit-for-bit spliced parity):** Default `langur delta` sex (`51F vs 49M`) called **2/2 (`100%`) `chrX` spliced hits** (*MSL3* `AD` & `RI`, $p \le 1.8\times 10^{-8}$, **`0` autosomal FPs** across `131,235` events; `63` `TS`/`TE` appear only under `--include-utr`); ancestry (`Yoruba vs. Utah`) identified **156 canonical spliced events across 133 genes** (`113` with $|\Delta\Psi| \ge 0.05$, `70` with $|\Delta\Psi| \ge 0.10$, e.g., *PSMG4*, *IMMP1L*, *ADAM8*, *NDUFS5*, *IFT122*, *UBC*, *EMID1*, *BTN3A3*, *CENPN*, *GEMIN6*, *ARL6IP4*, *SLC3A2* $\Delta\Psi = +0.491$); and sequencing center (`ICMB vs. UNIGE`, `--include-utr`) confirmed `54` spliced plus **`1,479` `TS`/`TE` batch calls (`96.5%` UTRs)**.

### 7.3 Real RF-Stranded Differential Splicing & Orthogonal eCLIP Validation (`ENCODE PTBP1` KD, 5-Way)

To benchmark real biological differential splicing, strand-specific antisense separation, and orthogonal RBP-binding validation on GRCh38 GENCODE v38 basic, we ran all five modern pipelines on an RF-stranded ENCODE K562 `PTBP1` shRNA knockdown cohort (`ENCSR527IVX` vs. matched non-target control `ENCSR129RWD`; 2 vs. 2 replicates, **127.6M PE pairs = 255.3M 100 bp reads**, 16T), aligned to identical directionality (`ΔΨ = Ψ_KD - Ψ_Ctrl`, where `ΔΨ > 0` = de-repression of `PTBP1`-repressed exons). Orthogonal validation used official **ENCODE K562 `PTBP1` eCLIP IDR peaks** (`ENCFF907HNN`, `7,797` peaks) in canonical upstream repression zone `[-300, 0]` and flanking `±300 bp`, plus strand-aware upstream `[-250, -20]` CU-rich PTBP1 tetramer density (`TCTC`/`CTCT`/`TCTT`/`TTCT` per 100 bp). Stage 1 TPM controls confirmed `PTBP1` knockdown (`3.21×` in Langur `157.0 → 48.9 TPM`; `3.03×` `Whippet2-turbo`; `3.34×` `Salmon 2`) and canonical `PTBP2` NMD escape (`8.26×` in Langur `11.5 → 94.8 TPM`; `8.07×` `Whippet2-turbo`; `8.67×` `Salmon 2`).

#### A. 5-Way Runtime, Peak Memory & Disk (`PTBP1` KD `2 vs. 2`, 255.3M Reads, 16T)
| Pipeline | Strand Mode | Index / Setup | 4-Sample Quant / Align | DS Testing | End-to-End Total | Peak Quant/Align RAM (Foot / RSS) | Index / BAM Disk |
|---|---|---:|---:|---:|---:|---:|---:|
| **`Langur`** (`--batch`) | `--stranded-reverse` | **14.8 s** | **180.8 s** *(3m 01s)* | **1.41 s** | **197.0 s** *(3m 17s)* | **1.35** / 3.02 GB | 1.06 GB / **0** |
| `Whippet2-turbo` (`--batch`) | unstranded¹ | 28.6 s | 196.8 s *(3m 17s)* | 20.7 s | 246.1 s *(4m 06s)* | 8.80 / 9.08 GB | 0.69 GB / 0 |
| `Salmon 2 + SUPPA2` | `-l ISR` | 130.7 s | 255.8 s *(4m 16s)* | 17.4 s | 403.9 s *(6m 44s)* | 12.13 / 12.23 GB | 8.51 GB / 0 |
| `STAR + MAJIQ v3` | `--strandness REVERSE` | 697.9 s | 645.5 s *(10m 45s)* | 47.7 s² | 1,391.1 s *(23m 11s)* | **31.64** / 31.57 GB | **29.5 GB / 16.1 GB** |
| `STAR + rMATS-turbo` | `fr-firststrand` | 692.6 s | 645.5 s *(10m 45s)* | 158.2 s | 1,496.3 s *(24m 56s)* | **31.64** / 31.57 GB | **29.5 GB / 16.1 GB** |

*¹ `Whippet2-turbo` supports only forward `--stranded`, not `--stranded-reverse`; running unstranded drops `12.2M` mapped pairs (`63.2%` vs. Langur `72.8%`), bleeds sense genes into overlapping antisense partners (`TUBA1C`: `897 → 568 TPM`, `UBB`: `1,048 → 410 TPM`), and creates `201` phantom antisense-bleed genes (`Langur < 1 TPM` vs. `Whippet2-turbo > 20 TPM`). In a 1M-pair diagnostic slice, Langur `--stranded-reverse` (`73.1%`) collapses **18.7×** under wrong-strand `--stranded` (`3.9%`) and eliminates antisense bleed (`TUBA1C`/`RP11-161H23.5`: `100.9 → 1.0`, `UBB`/`RP11-138I1.4`: `83.8 → 2.0`, `RBBP4`/`SYNC`: `26.7 → 0.0`, `PIEZO1`/`RP5-1142A6.9`: `20.0 → 0.0`, `FDPS`/`RUSC1-AS1`: `18.2 → 0.0`). ² `MAJIQ v3` DS = `sj` (`31.8 s`) + `build` (`1.53 s`) + 4× per-sample `psi-coverage` (`7.38 s`) + `deltapsi` (`7.00 s`); `majiq-v3 heterogen` (`7.62 s`) called `0` events at `BH FDR ≤ 0.05`, which is expected because `heterogen` is designed for larger heterogeneous cohorts rather than 2 vs. 2 replicate comparisons (where MAJIQ recommends `deltapsi`).*

#### B. Default Operating Points & Threshold-Free Matched Top-100 Orthogonal Validation
| Method & Operating Point | Sig Events *(CE/SE · `% ΔΨ>0`)* | Default `ΔΨ>0` Up CU `/100bp` *(Fold, MW $p$)* | Default `ΔΨ>0` eCLIP Up / Flank | Top-100 Up CU `/100bp` *(Fold, MW $p$)* | Top-100 eCLIP Up / Flank³ | Top-100 Consensus (`≥3/5`, `n=55`) | Default Consensus Precision |
|---|---:|---|---|---|---|---:|---:|
| **`Langur`** (`FDR ≤ 0.05`, non-const. strat. BH) | **114** *(88 · **69.3%**; `0` TS/TE)* | **5.42** (**2.11×**, `1.4e-22`) | **6.6% / 8.2%** *(`p=4.7e-5`)* | **4.53** (**1.77×**, `8.9e-18`) | **6.0% / 8.0%** *(OR `24.1`)* | **53/55 (96.4%)** | **81.6%** (`80/98` in rMATS) |
| `Whippet2-turbo` (`FDR ≤ 0.05`, unstr.) | 70 *(55 · 74.5%)* | 5.66 (2.21×, `1.3e-16`) | 7.3% / 7.3% | 4.62 (1.81×, `6.5e-16`) | 6.0% / 7.0% *(OR `23.4`)* | 53/55 (96.4%) | 88.1% (`52/59`) |
| `STAR + MAJIQ v3` (`P(\|ΔΨ\|≥0.20)≥0.95`) | 359 *(149 · 75.2%)* | 4.37 (1.74×, `4.8e-17`) | 5.4% / 8.0% | 4.21 (1.68×, `2.1e-14`) | 5.0% / 7.0% *(OR `8.8`)* | 48/55 (87.3%) | 28.4% *(at `≥0.10`)* |
| `STAR + rMATS-turbo JC` (`FDR≤0.05, \|ΔΨ\|≥0.1`) | 2,130 *(1,489 · **49.7%**)* | 3.55 (1.39×, `1.8e-31`) | 2.0% / 2.7% | 4.24 (1.66×, `1.4e-10`) | 5.0% / 10.0% *(OR `11.9`)* | 45/55 (81.8%) | **10.0%** (`147/1463`) |
| `Salmon 2 + SUPPA2` (`p≤0.05, \|ΔΨ\|≥0.1`) | 1,518 *(578 · 57.6%)* | 3.28 (1.22×, `5.3e-5`) | 0.6% / 1.5% *(n.s.)* | 2.78 (1.04×, `0.92` n.s.) | 1.0% / 3.0% *(n.s.)* | **3/55 (5.5%)** | **12.5%** (`128/1024`) |

*³ Background note: upstream CU-motif baselines are nearly identical across all 5 tools (`2.51–2.68/100bp`), and `ΔΨ < 0` negative controls are `0.91×–1.07×` (n.s., $p > 0.47$) in every tool. Tool-matched expressed background eCLIP Up `[-300,0]` hit rates reflect each tool's tested exon universe (`0.3%` across `67,709` CSG exons in Langur/W2 vs. `0.6%` across `11,440` alternative LSV exons in MAJIQ v3 vs. `0.4%` in rMATS/SUPPA2); raw hit rates (`6.0%` Langur Top-100 vs. `5.0%` MAJIQ/rMATS vs. `1.0%` SUPPA2) are reported alongside ORs for full transparency. Langur `delta` dispersion split (`--include-utr`): `spliced median φ = 0.0296 (d0 = 25.0)` vs. `TS/TE median φ = 0.1305 (d0 = 1.0)` (`4.4×`), yielding `114/114` Spliced hits and `0` spurious `TS`/`TE` calls.*

#### C. Canonical RT-PCR-Validated `PTBP1` Targets & `MAP4K4` 9 bp Microexon Recovery
| Target Gene & Exon (GRCh38) | **Langur** (`ΔΨ`, rank, `FDR`) | `Whippet2-turbo` | `STAR + MAJIQ v3` (`P(\|ΔΨ\|≥0.1)`) | `STAR + rMATS JC` (`FDR`) | `Salmon + SUPPA2` (`p`) |
|---|---|---|---|---|---|
| **`MAP4K4` 9 bp microexon** (`chr2:101868029-101868037`) | **`+0.742` (`#1`, `8.6e-6`)** | `+0.720` (`#2`, `2.0e-5`) | `+0.709` (`#9`, `1.000`) | `+0.760` (`#7`, `0.0`) | `+0.370` (`#272`, `2.8e-3`) |
| **`PTBP2` ex10 NMD** (`34 bp`, `chr1:96806419-96806452`) | **`+0.714` (`#30`, `4.6e-3`)** | `+0.664` (`#38`, `1.2e-2`) | *filtered* (`passed=0`)⁴ | `+0.679` (`#92`, `1.1e-13`) | *missed as SE* |
| **`SMAP1`** (`81 bp`, `chr6:70791689-70791769`) | **`+0.873` (`#3`, `8.8e-6`)** | `+0.833` (`#6`, `1.2e-4`) | `+0.916` (`#8`, `1.000`) | `+0.903` (`#1`, `0.0`) | `+0.421` (`#237`, `2.0e-3`) |
| **`GABBR1`** (`151 bp`, `chr6:29609229-29609379`) | **`+0.778` (`#5`, `8.8e-6`)** | `+0.791` (`#4`, `2.0e-5`) | `+0.689` (`#6`, `1.000`) | `+0.778` (`#6`, `0.0`) | `+0.087` (`#3085`, `0.089` n.s.) |
| **`RTN4`** (`2400 bp`, `chr2:55025086-55027485`) | **`+0.619` (`#9`, `1.2e-4`)** | `+0.485` (`#9`, `1.4e-3`) | `+0.818` (`#23`, `1.000`) | `+0.673` (`#10`, `0.0`) | `+0.906` (`#109` `AF`, `0.0`) |
| **`CTNND1`** (`119 bp`, `chr11:57789037-57789155`) | **`+0.671` (`#12`, `7.4e-4`)** | `+0.627` (`#10`, `1.9e-3`) | `+0.646` (`#35`, `1.000`) | `+0.694` (`#8` adj., `0.0`) | `-0.565` (`#6954` `AF`, `0.17` n.s.) |
| **`TPM1`** (`76 bp`, `chr15:63061713-63061788`) | **`+0.596` (`#14`, `1.4e-3`)** | `+0.560` (`#29`, `8.4e-3`) | `+0.646` (`#17`, `1.000`) | `+0.523` (`#24`, `0.0`) | `-0.365` (`#710` `MX`, `0.016`) |
| **`PICALM`** (`129 bp`, `chr11:85990250-85990378`) | **`+0.499` (`#24`, `2.1e-3`)** | `+0.502` (`#22`, `4.7e-3`) | `+0.453` (`#43`, `1.000`) | `+0.587` (`#17`, `0.0`) | `+0.371` (`#149`, `0.0`) |

*⁴ `MAJIQ v3` filtered out `PTBP2` exon 10 (`passed = 0`) because NMD in control K562 cells reduced exon-10 inclusion reads to `2.0` and `8.0` in control replicates (`< quantify_minreads = 10`) vs. `340.0` and `382.0` in KD. Pairwise dynamic cassette-exon (`|ΔΨ| ≥ 0.1`) concordance: Langur vs. Whippet2 `r = 0.888` (`n = 3,740`), Langur vs. MAJIQ v3 `r = 0.769` (`n = 1,932`), Langur vs. rMATS `r = 0.583–0.613` (`n = 4,283–4,500`), Langur vs. SUPPA2 `r = 0.471` (`n = 1,832`).*

**Additional production robustness checks:**
- **Single-end real human WTC11 (`ENCFF766OAK_R1.fastq.gz`, `45.8M` reads, GRCh38, `-t 16 --biascorrect`):** Completes in **`76.8 s`** at **`0.97 GB` peak RAM** (`67.4%` mapped, `717k` decoy-filtered), achieving non-constitutive PacBio HiFi concordance **`r = 0.9234 / ρ = 0.8618 / MAE = 0.0875`** (`n = 12,670`, `LR ≥ 20, SR ≥ 10`; all-matched `n = 112,048`: `r = 0.9757 / MAE = 0.0181`) and **`r = 0.9799`** direct SE-vs-PE concordance (`n = 12,600`).
- **Variable-length messy FASTQ stress test:** `200k` uncompressed post-`fastp` pairs mixing `10/16/17/25/50/75/100 bp` reads, all-`'N'` reads, lowercase bases, and custom `+header` lines complete in `1.25 s` (PE) / `1.22 s` (SE) with **`0` NaNs / `0` Infs** across all `.psi.gz`/`.tpm.gz` tables and high concordance vs. full WTC11 PE (`r = 0.9929` PE / `0.9779` SE).
- **Real ENCODE `index --bam` supplementation:** Full GRCh38 `index --bam` (`ENCFF436JMY` `chr21`/`chr22` slice, `--bam-min-reads 3`, incl. `ERCC-*` contigs and secondary/supplementary records) builds in **`19.94 s`** with zero panics (`+615` CSG nodes: `417,213 → 417,828`), passes `inspect` `mmap + CRC32` in **`0.038 ms`** (`bam_novel=true`), and yields **`389` supported new/updated PSI rows** (of `799`) plus **`100` `ALT_UNIQ` novel junctions** (`117.8` reads) in `500k` pairs (`3.34 s` 4-sample `quant`, `0.58 s` `delta`).
- **Cross-platform CI & memory safety:** Automated GitHub Actions workflow (`.github/workflows/ci.yml`) runs `cargo test --workspace` (`157/157` tests, including Wave-0 3'-adapter/poly-G rescue, adversarial, CLI, and `5` `proptest` property suites verified at `PROPTEST_CASES=1000` across `5,000` randomized cases), `cargo clippy --workspace --all-targets -- -D warnings` (`0` warnings), and `cargo build --release` on both `ubuntu-latest` (`x86_64`) and `macos-latest` (`arm64`), with compiler-enforced `#![forbid(unsafe_code)]` (`langur-cli`) and `#![deny(unsafe_code)]` (`langur-core`).

### 7.4 Five-Way Synthetic `3–27 bp` Microexon & Adversarial `AD`/`AA` Benchmark

To dissect microexon boundary behavior across all five modern pipelines against exact ground truth, we simulated `100` 3-exon genes (`10` genes per length $L \in \{3, 6, 9, 12, 15, 18, 21, 24, 27, 100\}\text{ bp}$, balanced strands) plus `5` adversarial `4–8 bp` microexon genes ($\text{ME} = 0.900$) competing with a `1–2 bp`-mismatched contiguous `AD`/`AA` extension ($\text{Alt} = 0.000$; `500` PE `2×100 bp` fragments/gene; **Clean** `0%` error and **Realistic** `0.3%` error + `20%` boundary SNPs within `3 bp`).

| Pipeline (100% paired Clean & Realistic) | `3–27 bp` Capture | Clean `3–27 bp` Bias / MAE / $r$ | Realistic `3–27 bp` Bias / MAE / $r$ | Realistic `3 / 6 / 9 bp` Inc. Jnc Reads | Adv. Clean `ME` / `Alt` PSI *(Truth: `0.90 / 0.00`)* | Adv. Realistic `ME` / `Alt` PSI |
|---|---:|---|---|---|---|---|
| **`Langur`** | **90/90** | **`-0.0030` / `0.0188` / `0.9954`** | **`-0.0024` / `0.0197` / `0.9951`** | **`176.1 / 171.1 / 188.2`** | **`0.901` / `0.032`** | **`0.843` / `0.063`** |
| `Whippet2-turbo` | 90/90 | `+0.0007` / `0.0198` / `0.9947` | `+0.0112` / `0.0210` / `0.9952` *(+0.024 @3bp)* | `162.8 / 154.0 / 145.4` | `0.485` / **`0.418`** *(0.42 MAE)* | `0.487` / **`0.425`** *(0.42 MAE)* |
| `STAR + MAJIQ v3` | 90/90 | `-0.0043` / `0.0194` / `0.9952` | `-0.0009` / `0.0186` / `0.9952` | `170.7 / 167.2 / 172.6` | **`0.900` / `0.002`** | **`0.888` / `0.013`** |
| `STAR + rMATS-turbo` (`JC`) | 90/90 | `-0.0100` / `0.0213` / `0.9950` *(-0.020 @3bp)* | `-0.0078` / `0.0172` / `0.9961` | *(86.8 / 94.5 / 97.7 IJC)* | `0.903` / **`0.159`** | `0.900` / **`0.216`** |
| `Salmon 2 + SUPPA2` | 90/90 | `-0.0036` / `0.0180` / `0.9961` | `+0.0002` / `0.0169` / `0.9962` | *(isoform TPMs)* | `0.908` / `0.000` | `0.906` / `0.019` |

*Key insights: (1) On `3–9 bp` realistic microexons, Langur recovers `+8.2%` to `+29.4%` more flanking inclusion junction reads than `Whippet2-turbo` (matching raw `STAR SJ` `182–189` and slightly exceeding `MAJIQ v3` filtered junction reads) while eliminating `Whippet2-turbo`'s `+0.024` upward bias and `rMATS`'s `-0.020` negative bias. (2) On the 5 adversarial `4–8 bp` loci, shared-graph denominators (`STAR + MAJIQ v3` and alignment-free `Langur`) avoid both `Whippet2-turbo`'s catastrophic collapse (`0.42 MAE`) and `STAR + rMATS-turbo`'s `0.159–0.216` false-positive `A3SS`/`A5SS` leak caused by its isolated binary `IJC / (IJC + SJC)` denominator; meanwhile, `Salmon 2 + SUPPA2`'s clean accuracy on isolated 3-isoform genes confirms that its real-data drop on WTC11 (`r = 0.698`) and `PTBP1` (`1.04×` CU motif n.s.) stems from human multi-isoform deconvolution complexity rather than microexon length.*

### 7.5 Multi-Modal `v1.2–v1.5` Validation: Cryptic Exons, `NB-QLF` DGE, Circular RNA, PAS-Anchored APA, Cohort QC, NMD-PTC & Engine Speedups

1. **Zero-STAR cryptic-exon discovery (`langur discover`, SH-SY5Y `TDP-43` KD):** On human neuroblastoma `TDP-43` depletion (`ERR5296646`, `11.3 min` at `0.67 GiB` private heap; zero STAR or BAMs), `langur discover` achieved **`97.0%–97.8%` exact 1-bp junction precision vs. STAR**, recovering unannotated cryptic exons in *STMN2*, *STRA6*, *ELAVL3*, and *PFKP* with matched `TDP-43` eCLIP enrichment **`OR = 7.20`** (**`8.82`** on the 6-sample `--batch` cohort, outperforming `STAR + MAJIQ v3` at Top-100/200/500).
2. **`BB-QLF` + Lun–Smyth exact zero-boundary $d_{\text{eff}}$ calibration:** Upgrading from global EB dispersion (`v1.0.1`) to depth-trended `BB-QLF` (`v1.1.0`) and exact pivoted-QR active residual df $d_{\text{eff}} = n_{\text{active}} - \operatorname{rank}(X_{\text{active}})$ (`v1.2.0`) reduced 100-donor Geuvadis `10× 50v50` null false positives (`BH FDR <= 0.05`) monotonically from `6.80 → 1.50 → 0.80` unfiltered and **`1.00 → 0.20 → 0.00` FPs/split at $|\Delta\Psi| \ge 0.05$**, while increasing boundary/cryptic power on SH-SY5Y `TDP-43` KD (`+9` calls, *PFKP* FDR `0.0300 → 0.0192`, `0` lost).
3. **Integrated `NB-QLF` DGE parity vs. `edgeR::glmQLFTest` (+offsets):** Across four real human cohorts, `langur delta --dge` matched `edgeR::glmQLFTest` with `Log2FC` **`r = 0.9999`** (ENCODE `PTBP1`), **`0.9987`** (SH-SY5Y `TDP-43`, `71/71` DEGs), **`0.9831`** (Geuvadis 14, `16/16`), and **`0.9480` / $\rho = 0.9524$** (Geuvadis 100, `72/73` shared DEGs at `r = 0.9975`, `52/73` [`71.2%`] of Langur DEGs on `chrX`/`chrY`, `100%` sign concordance), running 100-donor multivariable DGE in **`3.29 s`** at 16T (`34.90 s` 1T, vs. `6.92 s` 16T / `46.52 s` 1T `DESeq2` and `19.76 s` 1T `edgeR`).
4. **4-way circular RNA validation (`--circ`, HeLa RiboMinus $\pm$ RNase R, `PRJNA266072`):** Quantified all 4 libraries in **`7.8 min`** at **`1.08 GiB` `RssAnon`** with symmetric `+`/`-` strand concordance vs. `CIRCexplorer2` (`88.2%` / `88.6%`; **`99.8%`** of Top-500) and `CIRI2` ($r = 0.930$, $\rho = 0.840$), with `langur delta --include-circ` calling **`142/142` (`100%`)** significant `BS` events enriched in RNase R⁺ in `1.0 s`.
5. **End-to-end `v1.4.0` QC, ORF/NMD-PTC annotation & cross-layer coupling:**
   - **ENCODE K562 `PTBP1` KD (`2 vs. 2`, `--batch --stranded auto --biascorrect` → `delta --all -x` → `annotate` → `report`):** Automatic `cohort_qc.tsv` verified all 4 libraries (`30.5M–33.1M` reads, `72.2%–73.5%` mapped, `0.42%–0.45%` decoy, `RF` `1.55%–2.01%` sense, `FLD 173–182 ± 88–94 bp`, `Decay_3p_5p 0.96–1.16`, `Median_RI_Psi 0.40–0.46`, `Inferred_Sex = F`). `langur annotate` classified all `109,720` tested events in **`5.21 s`** (`0` NAs: `1,800` `NMD_on_Inclusion`, `46,964` `NMD_on_Exclusion`, `417` `PTC_Both`, `37,301` `In-frame_CDS`), and `langur report` automatically confirmed `PTBP1` knockdown (`Log2FC = -1.77`, `FDR = 5.60e-15`), coupled `PTBP2` exon 10 (`34 bp` `CE`, $\Delta\Psi = +0.722$, `Post_DeltaPsi = +0.575`, `FDR = 1.06e-3`, `Frameshift` / `NMD_on_Exclusion`) with `PTBP2` upregulation (`Log2FC = +2.96`, `FDR = 1.02e-17`) as **`NMD_Rescue_Up`**, and separated `MAP4K4` (`9 bp` `CE`, $\Delta\Psi = +0.741$, `FDR = 6.26e-9`, `In-frame_CDS`, DGE `Log2FC = -0.08`, `FDR = 0.31`) as **`Protein_Isoform_Switch`**.
   - **SH-SY5Y `TDP-43` KD (`3 vs. 3`, zero-STAR cryptic exons):** `langur annotate` classified all `169,468` tested events in **`5.42 s`** (`0` NAs: `16,030` `NMD_on_Inclusion`, `61,683` `NMD_on_Exclusion`, `774` `PTC_Both`), identifying unannotated cryptic exons in **`STMN2`** (`111 bp` `CE`, $\Delta\Psi = +0.611$, `FDR = 2.63e-5`, `In-frame_PTC` / `NMD_on_Inclusion`, coupled with `STMN2` DGE `Log2FC = -2.28`, `FDR = 6.45e-3` as **`Poison_Exon_NMD_Down`**), **`STRA6`** (`70 bp` `CE`, `+0.614`, `FDR = 8.83e-6`, `Frameshift` / `NMD_on_Inclusion`), **`ELAVL3`** (`167 bp` `CE`, `+0.421`, `FDR = 4.46e-3`, `Frameshift` / `NMD_on_Inclusion`), and **`PFKP`** (`263 bp` `CE`, `+0.171`, `FDR = 3.49e-2`, `Frameshift` / `NMD_on_Inclusion`), while confirming `TARDBP` knockdown (`Log2FC = -1.16`, `FDR = 3.80e-2`). Both generated Marimo notebooks pass `marimo check` with `0` errors and `0` warnings.
6. **5-Way Dedicated 3'-UTR APA Benchmark (ENCODE K562 `CPSF6` KD, `4` libraries = `140.5M` PE pairs, M4 Max 16T):**
   Evaluated against matched K562 `CPSF6` eCLIP IDR peaks (`ENCFF635NZZ`, `246` genes with 3'-UTR peaks), distal `[-100, -1]` `UGUA` motifs, strand symmetry, and 4-tool strong consensus targets (`n = 34`, genes in Top-300 of $\ge 3$ of 4 competing tools):

| Pipeline (`CPSF6` KD, 2 vs. 2, 16T) | Quant + Delta Time | Peak RAM (Footprint) | FDR ≤ 0.05 Calls (`% Short`) | eCLIP 3'-UTR OR (`p`) | Top-100 `% Short` / eCLIP OR | Shared-5 Top-300 (`≥1` other) / AUROC | Strong 4-Tool Recall (`n=34`) |
|---|---:|---:|---:|---:|---|---|---:|
| **`Langur_PAS`** (`--pas` PolyASite 2.0) | **89.1 s** (`86.6 + 2.5`) | **0.83 GB** *(0 BAM)* | **1,294 (`89.3%`)** | **2.53 (`5.0e-8`)** | **99.0% / 3.64 (`2.7e-3`)** | **83.0%** / **`0.5271`** (#1) | **32/34 (`94.1%`)** |
| **`Langur_GTF`** (default GTF-only APA) | **86.2 s** (`86.1 + 0.17`) | **0.85 GB** *(0 BAM)* | 763 (`80.6%`) | **2.52 (`5.8e-5`)** | **89.0% / 3.91 (`3.5e-3`)** | — | — |
| `QAPA` *(Salmon + `qapa quant`)* | 137.5 s (`130.9 + 6.6`) | 0.91 GB *(0 BAM)* | 44 *(56 EB; `80.4%`)* | 0.00 *(n.s.)* | 84.0% / 0.95 *(n.s.)* | 58.7% / 0.4662 | — |
| `LABRAT` *(Salmon + `calcpsi`)* | 272.0 s (`125.6 + 146.4`) | 12.19 GB *(0 BAM)* | 1,534 (`74.5%`) | 2.30 (`5.3e-6`) | 80.0% / 3.19 (`1.6e-2`) | 70.7% / 0.5158 | — |
| `STAR + APAlyzer` | 1,115.9 s (`748.2 + 367.7`) | 31.64 GB *(+BAM)* | 0 *(130 EB; `93.1%`)* | 2.55 (`1.9e-2`) | 94.0% / 2.44 (`4.6e-2`) | 77.3% / 0.5035 | — |
| `STAR + DaPars2` | 1,493.8 s (`748.2 + 745.6`) | 31.64 GB *(+BAM)* | 161 (`75.8%`) | *(0 EB)* | 90.0% / 1.79 *(n.s.)* | 73.7% / 0.5099 | — |

   *`Langur_PAS` tested `8,113` genes (Top-1000 `92.2%` short / eCLIP `OR = 3.07`, `p = 2.9e-10`, distal eCLIP `OR = 2.57`, `UGUA` `p = 5.0e-6`, #1 Shared-5 AUROC `0.5271`, #1 Shared-5 Top-250 eCLIP `OR = 2.31`, and `32/34` [`94.1%`] strong 4-tool consensus recall), while default GTF-only `Langur_GTF` tested `5,708` genes (exceeding LABRAT `5,570` and APAlyzer `5,603`) with Top-250 eCLIP `OR = 3.88` (`p = 2.0e-5`) and Top-250 distal `UGUA` enrichment `p = 6.1e-5`, running `1.5×–16.8×` faster at `0.83–0.85 GB` peak physical footprint.*
7. **Bit-exact `v1.5.0` `.lidx` v2, `quant`, and `discover` performance verification (M4 Max 16T, paired Wilcoxon $p = 0.0039$, `0` bitwise mismatches):**
   - **Full-depth WTC11 (`91.57M` reads, `GRCh38` `.lidx` v2):** `langur index` builds GRCh38 in **`9.51 s`** (`3.47 GB` footprint / `1.04 GB` disk); `langur quant` finishes end-to-end (default `--stranded auto`, `--biascorrect`, 11,784-gene APA) in **`26.66 s`** (`3.43M reads/s`, **`0.95 GB`** peak physical footprint, `3.56T` retired instructions; `26.09 s` with `--no-apa`; PacBio HiFi non-constitutive `n = 14,334`: `r = 0.9289, ρ = 0.8687, MAE = 0.0830`); and full-depth zero-STAR `langur discover` (SJ + `--pas-out`) finishes in **`27.18 s`** (`pass2 = 0.26 s`, `2.10 GB` footprint, `9,960` novel junctions + `12,257` de novo PAS clusters).
   - **Paired 3M PE WTC11 `langur quant`:** `4.913 s → 2.066 s` (**`-57.9%`, `2.38×` faster**; `1T`: `7.774 s → 4.006 s`; `vbem`: `0.35 s → 0.07 s` [`5×`]; peak physical footprint `872 → 733 MB`, `-16.0%`), driven by SoA/L1-resident seeding, 3-stage prefetch-batched lookup, branchless read-path minimizers, bit-parallel indel pre-screening, in-process `zlib-ng`, streamed chunk-pair workers, in-place banded Gotoh DP, single-pass SWAR ungapped scanning, minimum-viable-score pruning, parallel CC-VBEM, and `.lidx` v2 lazy decoys.
   - **Paired 3M PE WTC11 `langur discover` (SJ + `--pas-out`):** `3.927 s → 1.796 s` (**`-54.3%`, `2.19×` faster**; `1T`: `8.302 s → 3.440 s` [`2.41×`]; `pass2`: `1.75 s → 0.07 s` [`25×`]; peak physical footprint `1,008 → 261 MB`, **`3.86×` lower**), driven by validated `.fai` per-thread seeking with flattened Rayon Pass 2, query-filtered 20-bit bitset k-mer scanning, strip-batched `NO_CLIP` Pass-1 early-out, and single-pass SWAR ungapped scanning.

### 7.6 Automated Verification Suite, Adversarial Testing & Synthetic Cohorts
- **157/157 tests pass** (`cargo test --workspace`, zero Clippy warnings; `PROPTEST_CASES=1000` passes `5,000/5,000` randomized property cases in `2.4 s`), covering Whippet 2 CSG/event-type parity (`ENSMUSG00000038685` 18-path, `nrf2test` 6-path), bounded bridge sweeps (`LTBP2`), FR/RF/unstranded/`--stranded auto` pairing, exact `k + 2*(w-1)` pigeonhole fast-inline spacing and dovetail guards, Wave-0 3'-adapter & 2-color NovaSeq poly-G probing/deferred rescue/bias-tail stripping/symmetric `discover` clip suppression, pseudogene decoy ties vs. diverged decoys, 1-SNP splice jumps, banded Gotoh indels, single-pass SWAR-vs-fallback randomized differential fuzzing (including ref-`'N'` X-drop recovery), circular RNA `--circ`, zero-STAR `discover` (SJ + `--pas-out` + `--min-samples` + `.fai` corruption/truncation validation) + multi-format `--sj` depth-invariant filtering, `.lidx` v2 `open_no_decoys` & per-section `CRC32`, CC-VBEM paralog routing (`>99.5%`), 15 bp microexon PSI, PCR-stack soft-capping, Gibbs ~90% CI coverage across 200 $K_2$ replicates, dedicated PAS-anchored APA (CSG terminal-exon calibration, donor-readthrough filtering, gene-relative BED pruning, internal-priming masking, FLD end-profile EM, bidirectional dead-head/tail trimming, `BB-QLF` differential APA), sample/cohort QC (`Decay_3p_5p`, `Median_RI_Psi`, `Inferred_Sex`, `Adapter_Pct`, `PolyG_Pct`, `Adapter_Rescued_Pct`, `cohort_qc.tsv`), end-to-end `langur run --discover` and Layer 1 auto-wiring (`--batch` without `out_prefix`, auto `--file-col`), constitutive exclusion + stratified EB/BH + `--include-utr` spliced bit-parity, `BB-QLF` & `NB-QLF` multivariable/interaction/continuous/collinear/near-boundary Newton convergence designs, `--eb-posterior` & `--gene-summary`, `langur annotate` ORF/frameshift/50-nt EJC NMD edge cases, `<out>.manifest.json` & `langur report` generation, 100% thread determinism, and adversarial, CLI, and `proptest` property-test suites across malformed GTF/FASTA/BAM, multi-member `.gz`/`bgzip`, *TTN*-scale mega-genes, abutting exons, `.lidx` binary corruptions, hostile FASTQs/`--batch` manifests, and UTF-8 BOM/ill-scaled GLM edge cases.
- **200-gene 3v3 synthetic cohort (600k reads, 4T):** `index` `0.032 s` (185× faster than `Whippet2-turbo`), 6-sample `--batch` `0.377 s` (126× faster, 17× less memory), `delta` `0.039 s` (122× faster, 95× less memory); **100% TPR (100/100)** at **0.00% FDR** ($\Delta\Psi$, $r = 0.9935$).
- **Replicate-scaling power/FDR sweep ($\phi = 0.030$, mean 100 reads/event, $N = 2, 3, 5, 10$ per group):** EB $\hat\phi$ stays within `0.029–0.033`, empirical FDR remains strictly `< 0.02` (`0.011, 0.000, 0.000, 0.018`), while TPR scales monotonically (`|ΔΨ| = 0.20`: `11% → 19% → 65% → 93%`; `|ΔΨ| = 0.40`: `82% → 92% → 100% → 100%`).

---

## 8. Key References

1. Aicher J.K., Slaff B., Jewell S., Gazzara M.R., Bhoj E.J.K., Barash Y. (2026). MAJIQ V3: Scalable and accurate RNA splicing analysis with splicegraph algebra and improved intron retention modeling. *NAR Genomics and Bioinformatics*, 8(4):lqag126.
2. Benjamini Y., Hochberg Y. (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society: Series B (Methodological)*, 57(1):289–300.
3. Bray N.L., Pimentel H., Melsted P., Pachter L. (2016). Near-optimal probabilistic RNA-seq quantification. *Nature Biotechnology*, 34(5):525–527.
4. Cox D.R., Reid N. (1987). Parameter orthogonality and approximate conditional inference. *Journal of the Royal Statistical Society: Series B (Methodological)*, 49(1):1–39.
5. Dobin A., Davis C.A., Schlesinger F., *et al.* (2013). STAR: ultrafast universal RNA-seq aligner. *Bioinformatics*, 29(1):15–21.
6. Frankish A., Diekhans M., Jungreis I., *et al.* (2021). GENCODE 2021. *Nucleic Acids Research*, 49(D1):D916–D923.
7. Gotoh O. (1982). An improved algorithm for matching biological sequences. *Journal of Molecular Biology*, 162(3):705–708.
8. Hansen K.D., Brenner S.E., Dudoit S. (2010). Biases in Illumina transcriptome sequencing caused by random hexamer priming. *Nucleic Acids Research*, 38(12):e131.
9. Kabza M., Ritter A., Byrne A., Sereti K., Le D., Stephenson W., Sterne-Weiler T. (2024). Accurate long-read transcript discovery and quantification at single-cell, pseudo-bulk and bulk resolution with Isosceles. *Nature Communications*, 15:7316.
10. Lappalainen T., Sammeth M., Friedländer M.R., *et al.* (2013). Transcriptome and genome sequencing uncovers functional variation in humans. *Nature*, 501:506–511.
11. Li H. (2018). Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics*, 34(18):3094–3100.
12. Li Y.I., Knowles D.A., Humphrey J., Barbeira A.N., Dickinson S.P., Im H.K., Pritchard J.K. (2018). Annotation-free quantification of RNA splicing using LeafCutter. *Nature Genetics*, 50(1):151–158.
13. Love M.I., Huber W., Anders S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15(12):550.
14. Lun A.T.L., Chen Y., Smyth G.K. (2016). It's DE-licious: a recipe for differential expression analyses of RNA-seq experiments using quasi-likelihood methods in edgeR. *Methods in Molecular Biology*, 1418:391–416.
15. McCarthy D.J., Chen Y., Smyth G.K. (2012). Differential expression analysis of multifactor RNA-Seq experiments with respect to biological variation. *Nucleic Acids Research*, 40(10):4288–4297.
16. Nagy E., Maquat L.E. (1998). A rule for termination-codon position within intron-containing genes: when nonsense affects RNA abundance. *Trends in Biochemical Sciences*, 23(6):198–199.
17. Nariai N., Hirose O., Kojima K., Nagasaki M. (2013). TIGAR: transcript isoform abundance estimation method with gapped alignment of RNA-Seq data by variational Bayesian inference. *Bioinformatics*, 29(18):2292–2299.
18. Pardo-Palacios F.J., Wang D., Reese F., *et al.* (2024). Systematic assessment of long-read RNA-seq methods for transcript identification and quantification (LRGASP). *Nature Methods*, 21:1349–1363.
19. Patro R., Duggal G., Love M.I., Irizarry R.A., Kingsford C. (2017). Salmon provides fast and bias-aware quantification of transcript expression. *Nature Methods*, 14:417–419.
20. Phipson B., Lee S., Majewski I.J., Alexander W.S., Smyth G.K. (2016). Robust hyperparameter estimation protects against hypervariable genes and improves power to detect differential expression. *Annals of Applied Statistics*, 10(2):946–963.
21. Prjibelski A.D., Mikheenko A., Joglekar A., Smetanin A., Jarroux J., Lapidus A.L., Tilgner H.U. (2023). Accurate isoform discovery with IsoQuant using long reads. *Nature Biotechnology*, 41(7):915–918.
22. Roberts M., Hayes W., Hunt B.R., Mount S.M., Yorke J.A. (2004). Reducing storage requirements for biological sequence comparison. *Bioinformatics*, 20(18):3363–3369.
23. Simes R.J. (1986). An improved Bonferroni procedure for multiple tests of significance. *Biometrika*, 73(3):751–754.
24. Smyth G.K. (2004). Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. *Statistical Applications in Genetics and Molecular Biology*, 3(1):Article 3.
25. Soneson C., Love M.I., Robinson M.D. (2015). Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences. *F1000Research*, 4:1521.
26. Srivastava A., Malik L., Sarkar H., Zakeri M., Almodaresi F., Soneson C., Love M.I., Kingsford C., Patro R. (2020). Alignment and mapping methodology influence transcript abundance estimation. *Genome Biology*, 21:239.
27. Stephens M. (2017). False discovery rates: a new deal. *Biostatistics*, 18(2):275–294.
28. Sterne-Weiler T., Weatheritt R.J., Best A.J., Ha K.C.H., Blencowe B.J. (2018). Efficient and accurate quantitative profiling of alternative splicing patterns of any complexity on a laptop. *Molecular Cell*, 72(1):187–200.e6.
29. Trincado J.L., Entizne J.C., Hysenaj G., *et al.* (2018). SUPPA2: fast, accurate, and uncertainty-aware differential splicing analysis across multiple conditions. *Genome Biology*, 19:40.
30. Van Nostrand E.L., Freese P., Pratt G.A., *et al.* (2020). A large-scale binding and functional map of human RNA-binding proteins. *Nature*, 583:711–719.
31. Vaquero-Garcia J., Aicher J.K., Jewell S., *et al.* (2023). RNA splicing analysis using heterogeneous and large RNA-seq datasets. *Nature Communications*, 14:1230.
32. Varadhan R., Roland C. (2008). Simple and globally convergent methods for accelerating the convergence of any EM algorithm. *Scandinavian Journal of Statistics*, 35(2):335–353.
33. Wang Y., Xie Z., Kutschera E., Adams J.I., Kadash-Edmondson K.E., Xing Y. (2024). rMATS-turbo: an efficient and flexible computational tool for alternative splicing analysis of large-scale RNA-seq data. *Nature Protocols*, 19:1083–1104.
34. Zare Jousheghani Z., Singh N.P., Patro R. (2025). Oarfish: enhanced probabilistic modeling leads to improved accuracy in long read transcriptome quantification. *Bioinformatics*, 41(Supplement_1):i304–i313.
