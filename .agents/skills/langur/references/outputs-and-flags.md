# Langur `v1.5.0` Output Schemas & Advanced Flags

## Output File Schemas

### `.psi.gz` (15 tab-separated columns; Whippet2 cols 1–14 + `Inf_Var`)

```text
Gene  Node  Coord  Strand  Type  Psi  CI_Width  CI_Lo,Hi  Total_Reads  Complexity  Entropy  Inc_Paths  Exc_Paths  Edges  Inf_Var
```

- **`Type`:** `CE` (core/cassette exon), `AA` (alt. 3' acceptor), `AD` (alt. 5' donor), `RI` (retained intron), `AF` (alt. first exon), `AL` (alt. last exon), `TS` (tandem TSS), `TE` (tandem APA/3' end), `BS` (back-splice/circRNA, requires `--circ`).
- **`Complexity`:** `K0`/`K1` (binary, ≤ 2 paths) vs. `K2+` (complex multi-path hub; $K_n = \lceil\log_2(\text{paths})\rceil$).
- **`Inf_Var`:** Posterior variance of $\Psi$ (exact Beta variance for binary/unambiguous nodes; targeted collapsed Gibbs variance for ambiguous $K_n \ge 2$ nodes, clamped to $[0, 0.25]$). Automatically propagated by `langur delta`.

### `cohort_qc.tsv` (auto-emitted by `langur quant --batch`; customizable via `--qc-out`)

```text
Sample  Total_Reads  Mapped_Pct  Decoy_Filtered_Pct  Resolved_Strand  Strand_Sense_Pct  FLD_Mean  FLD_SD  Decay_3p_5p  Median_RI_Psi  Inferred_Sex  Out_Prefix  [...custom batch metadata columns]
```

- **`Decay_3p_5p`:** 3'/5' coverage-decay ratio across expressed long genes (prioritizing compact/single-isoform genes); `~1.0` = uniform, `> 2.0` = 3'-biased/degraded.
- **`Median_RI_Psi`:** Median retained-intron $\Psi$ across expressed `RI` nodes (`Total_Reads >= 10`).
- **`Inferred_Sex`:** `F`, `M`, or `Unknown` from case-insensitive human (`XIST` vs. chrY markers) or mouse (`Xist` vs. chrY markers) TPMs (`>= 1.0` TPM floor, `5×` dominance ratio guard).
- **`Out_Prefix`:** Directly usable via `langur delta --design cohort_qc.tsv --file-col Out_Prefix` (mode-aware resolution for splicing `.psi.gz` vs. `--dge-only` `.gene.tpm.gz`).

### `.diff.gz` (from `langur delta`)

**Two-group (`-a`/`-b`) or explicit 2-level contrast (`--test cond:A_vs_B`, 20 base columns + 5 optional `--eb-posterior` columns):**
```text
Gene  Node  Coord  Strand  Type  Complexity  Entropy  SampleCnt_A  SampleCnt_B  MeanReads_A  MeanReads_B  Psi_A  Psi_B  DeltaPsi  LogOddsRatio  SE  Dispersion  LRT  Pvalue  FDR  [Post_DeltaPsi  Post_SD  LFSR  Svalue  Prob_Dpsi]
```
- `DeltaPsi = Psi_A - Psi_B` (covariate-adjusted marginal $\Psi$ in `--design` mode, sharing the exact sign of `LogOddsRatio`).
- `Dispersion` is the depth-trended shrunk Beta-Binomial overdispersion $\tilde{\phi}$.

**General GLM mode (continuous covariate or multi-df omnibus test, 18 base columns + 5 optional `--eb-posterior` columns):**
```text
Gene  Node  Coord  Strand  Type  Complexity  Entropy  SampleCnt  MeanReads  MeanPsi  DeltaPsi  LogOddsRatio  SE  Dispersion  LRT  DF  Pvalue  FDR  [Post_DeltaPsi  Post_SD  LFSR  Svalue  Prob_Dpsi]
```

### `.annotated.diff.gz` (from `langur annotate`)

Appends 8 columns to `.diff.gz`:
```text
...  Ref_Tx  Region  Event_Len_bp  Frame_Effect  Delta_AA  PTC_Inc  PTC_Exc  Consequence
```
- **`Region`:** `5UTR`, `CDS`, `3UTR`, `ncRNA`, or `NA` (when unmapped/`BS`).
- **`Frame_Effect`:** `In-frame`, `Frameshift`, `In-frame_PTC`, `Start_or_Stop_Altered`, `UTR_Only`, `Circular_RNA`, or `NA`.
- **`Consequence`:** `NMD_on_Inclusion`, `NMD_on_Exclusion`, `PTC_Both`, `In-frame_CDS`, `Frameshift_NoNMD`, `Start_or_Stop_Altered`, `UTR_Only`, `Non-coding`, `Circular_RNA`.

### `.gene.diff.gz` (from `langur delta --gene-summary` / `--all`)

```text
Gene  Gene_Name  Num_Tested  Num_Poly  Num_Sig_Events  Top_Node  Top_Coord  Top_Strand  Top_Type  Top_DeltaPsi  Top_Pvalue  Top_FDR  Gene_Pvalue  Gene_FDR  [Top_Post_DeltaPsi  Top_Post_SD  Min_LFSR  Min_Svalue  Max_Prob_Dpsi]  [Gene_BaseMean  Gene_Log2FC  Gene_DGE_Pvalue  Gene_DGE_FDR]
```
- `Gene_Name` resolves HGNC/symbol names from `-x <index.lidx>` (falling back to `Gene` when `-x` is omitted).

### `.apa.gz` (from `langur quant --apa` / `--pas`; 17 tab-separated columns)

```text
Gene  Gene_Name  Coord  Strand  Num_PAS  Proximal_PAS  Distal_PAS  UTR_Span_bp  Psi_Distal  PAU_Proximal  PAU_Distal  Total_Reads  Seg_Reads  Inf_Var  PAS_Coords  PAS_PAUs  APA_Type
```

- **`Psi_Distal`:** Length-weighted distal polyadenylation usage index (WUI $\in [0, 1]$); `0.0` = 100% proximal, `1.0` = 100% distal.
- **`Inf_Var`:** Deterministic Dirichlet-bootstrap inferential variance of `Psi_Distal` propagated by `langur delta --apa`.

### `.apa.diff.gz` (from `langur delta --apa` / `--apa-only` / `--all`)

**Two-group or 2-level contrast (23 base columns + 5 optional `--eb-posterior` columns):**
```text
Gene  Gene_Name  Coord  Strand  Num_PAS  Proximal_PAS  Distal_PAS  UTR_Span_bp  Psi_Distal_A  Psi_Distal_B  DeltaPsi_Distal  LogOddsRatio  SE  Dispersion  F_Stat  DF  Pvalue  FDR  APA_Shift  Samples_A  Samples_B  Mean_Reads_A  Mean_Reads_B  [Post_DeltaPsi_Distal  Post_SD  LFSR  Svalue  Prob_Dpsi]
```
- Negative `DeltaPsi_Distal` (`APA_Shift = Shortening`) = shorter 3'-UTR in Group A; positive (`Lengthening`) = longer 3'-UTR in Group A. General/omnibus GLM modes emit `Mean_Psi_Distal` (+ `Effect`/`LogOddsRatio`/`SE` for continuous predictors), `Samples`, and `Mean_Reads`.

### `.dge.diff.gz` (from `langur delta --dge` / `--dge-only` / `--all`)

```text
Gene  Gene_Name  BaseMean  Mean_TPM_A  Mean_TPM_B  Log2FC  SE  NB_Disp  QL_Disp  F_Stat  DF  Pvalue  FDR  [Post_Log2FC  Post_SD  LFSR  Svalue  Prob_LFC]
```
- General/omnibus GLM mode omits `Mean_TPM_A`/`Mean_TPM_B` in favor of `Mean_TPM`.

### `<out>.manifest.json` (emitted by `langur delta`, updated atomically by `langur annotate`)

Deterministic relative-path JSON (`schema_version: 1`) containing `langur_version`, `design` (`mode`, `formula`, `test_label`, `is_omnibus`, `n_samples`, `samples`), `files` (`diff`, `gene`, `dge`, `annotated`, `qc`, `apa`), `modalities`, and `summary` counts. Consumed directly by `langur annotate -i` and `langur report`.

### `.jnc.gz` (8 tab-separated columns)
```text
CHROM  DONOR_COORD  ACCEPTOR_COORD  GENEID:NODES:TYPE  READCOUNT  STRAND  Distinct_Pos  Max_Stack
```
- `Distinct_Pos` and `Max_Stack` report overhang-position diversity (unclamped `u16`) for PCR-stack QC.

### `.gene.tpm.gz` & `.isoform.tpm.gz`
```text
Gene     TpM  Read_Counts
Isoform  TpM  Read_Counts  Length  EffectiveLength
```

## Key Optional CLI Flags

### `langur discover`
- `-x <index.lidx>`, `--fasta <genome.fa[.gz]>`: Required base `.lidx` v2 index and matching reference genome FASTA (provide plain FASTA + `.fai` for `25×` faster parallel Pass 2).
- `--batch <cohort.csv>`: Aggregate soft-clipped novel junctions (and optional `--pas-out` poly(A) cleavage sites) across a multi-sample cohort.
- `--pas-out <discovered.pas.bed>`: Emit de novo poly(A)-clipped cleavage sites in PolyASite-2.0-compatible BED6+3 format (filtered for genomic A-rich internal priming and annotated with canonical `[-40,-10]` 12-hexamer motifs; directly consumable by `langur quant --pas`).
- `--min-reads <3>`: Minimum aggregated supporting reads across the run.
- `--min-sample-reads <0>`, `--min-samples <1>`, `--min-frac <0.0>`: Joint per-sample depth-invariant & cohort recurrence filters requiring at least `--min-samples` distinct samples with `reads >= min_sample_reads` and `novel / (annotated + novel) >= min_frac`.
- `--min-clip <12>`, `--min-anchor <20>`, `--min-intron <20>`, `--max-intron <500000>`, `--flank-pad <10000>`: Overhang, intronic span, and cryptic first/last-exon flank padding bounds.
- `--stranded [auto|fr|rf|unstranded]` / `--stranded-reverse` / `--pair-same-strand`: Strandness (defaults to `auto`).

### `langur index`
- `-k <17>`, `-w <8>`: Minimizer k-mer and window size (`k <= 27` is 54-bit collision-free).
- `--basic-or-ss-only`: Restrict transcripts to GENCODE `basic` while using other transcripts for splice sites.
- `--suppress-low-tsl`: Drop low-quality TSL 3+ transcripts.
- `--sj <table[,table2]>`, `--sj-min-reads <1>`, `--sj-min-frac <0.0>`, `--sj-both-novel`, `--sj-format <auto|star|bed12|bed|jnc|tsv>`: Supplement index with lightweight junction tables (per-file anti-dilution `--sj-min-frac`).
- `--bam <sorted.bam>` + `--bam-min-reads <1>` + `--bam-both-novel`: Supplement index with BAM-supported novel splice sites.
- `--no-decoys` / `--decoys <fa>` / `--decoy-pad <120>`: Customize selective genomic decoy screening.
- `--skip-aux-tsv`: Skip writing `.exons.tsv.gz` and `.paths.tsv.gz`.

### `langur quant`
- `--batch <manifest.csv>` + `--qc-out <cohort_qc.tsv>`: Cohort mode (maps `.lidx` once, emits `cohort_qc.tsv`).
- `--biascorrect`: Unified 5'-hexamer + 20-bin GC bias correction (recommended).
- `--stranded [auto|fr|rf]` / `--stranded-reverse` / `--pair-same-strand`: Library strand orientation.
- `--circ`: Enable circular back-splicing (`BS`) detection.
- `--apa` / `--pas <BED[.gz]>` + `--pas-min-sep <100>` + `--pas-min-score <0>` + `--no-apa-priming-mask`: Enable PAS-anchored 3'-UTR APA quantification (`<out>.apa.gz`; `--pas` accepts PolyASite 2.0 / PolyA_DB / `discover --pas-out` BED and implies `--apa`).
- `--sam`: Stream SAM alignments to stdout (cannot be combined with `--batch`).
- `--vb-prior <0.01>` / `--use-em`: Stage 1 transcript VBEM prior or MLE EM.
- `--gibbs-samples <100>` / `--seed <42>`: Complex-node Gibbs posterior draws (`0` disables).
- `--no-stack-filter` / `--stack-cap <2>`: Control PCR-stack soft-capping on novel/`RI` junctions.
- `--max-frag-len <2000>`, `-S / --score-min <0.65>`: Paired fragment-length and alignment-score thresholds.

### `langur delta`
- `--all`: Shorthand for `--dge --eb-posterior --gene-summary` (plus `--apa` automatically when sibling `.apa.gz` files exist).
- `-x / --index <index.lidx>`: Resolve human-readable `Gene_Name` symbols in `.gene.diff.gz` and `.dge.diff.gz`.
- `--qc <cohort_qc.tsv>`: Link cohort QC table into `<out>.manifest.json` for `langur report`.
- `-r / --min-reads <5>`, `-s / --min-samples <1>`: Minimum raw `Total_Reads` and valid sample counts (recommend `-s 2` or higher for replicated studies).
- `--directory <dir>`: Base directory for relative paths or `-a`/`-b` glob patterns.
- `--eb-posterior` + `--delta-thresh <0.1>` / `--lfc-thresh <0.5>`: Student-$t_2$ Empirical Bayes effect-size shrinkage (`Post_DeltaPsi`/`Post_Log2FC`/`Post_DeltaPsi_Distal`, `LFSR`, `Svalue`, `Prob_Dpsi`/`Prob_LFC`).
- `--gene-summary`: Emit `<out>.gene.diff.gz` with per-gene Simes `Gene_Pvalue` / `Gene_FDR`.
- `--dge` / `--dge-only` + `--dge-min-count <10>`: Length-offset `NB-QLF` differential gene expression.
- `--apa` / `--apa-only` + `--apa-min-reads <20>`: Covariate-aware `BB-QLF` differential 3'-UTR APA (`<out>.apa.diff.gz`).
- `--include-circ`: Include circular back-splicing (`BS`) events.
- `--include-utr`: Include exploratory tandem UTR (`TS`/`TE`) events in a separate stratified EB/BH stratum (excluded by default; canonical spliced results remain bit-for-bit identical).
- `--no-shrink`, `--no-stratify-eb`, `--fixed-dispersion <phi>`, `--ignore-inf-var`: Statistical ablations (keep defaults for production runs).

### `langur annotate`
- `-g / --gtf <annotations.gtf[.gz]>`, `-f / --fasta <genome.fa[.gz]>`: Reference annotation (exon + CDS/stop_codon) and genome FASTA (streamed per chromosome, `< 500 MB` RAM).
- `-i / --input <out.manifest.json | out.diff.gz>`: Input manifest (recommended — atomically updated with annotated table) or splicing diff table.
- `-o / --out <out.annotated.diff.gz>`: Output path (auto-gzipped when ending in `.gz`).
- `--ejc-dist <50>`: Distance (nt) upstream of the last exon-exon junction triggering NMD (`dist > ejc_dist`).

### `langur report`
- `<MANIFEST>`: Path to `<out>.manifest.json` from `langur delta` (optionally updated by `langur annotate`).
- `-o / --out <./langur_report.py>`: Output self-contained PEP 723 Marimo reactive notebook (`marimo>=0.14.0`, `polars`, `altair`).
- `--title <TITLE>`: Custom report header title.
- `--no-pep723`: Omit the `# /// script` inline dependency block for pre-provisioned environments.
