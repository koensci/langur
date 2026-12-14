# Langur `v1.6.1` Output Schemas & Advanced Flags

## Output File Schemas

### `.psi.gz` (15 tab-separated columns; Whippet2 cols 1–14 + `Inf_Var`)

```text
Gene  Node  Coord  Strand  Type  Psi  CI_Width  CI_Lo,Hi  Total_Reads  Complexity  Entropy  Inc_Paths  Exc_Paths  Edges  Inf_Var
```

- **`Type`:** `CE` (core/cassette exon), `AA` (alt. 3' acceptor), `AD` (alt. 5' donor), `RI` (retained intron), `AF` (alt. first exon), `AL` (alt. last exon), `IPA` (composite donor-readthrough intronic polyadenylation, `(LL, SR)`), `TS` (tandem TSS), `TE` (tandem APA/3' end), `BS` (back-splice/circRNA, requires `--circ`).
- **`Complexity`:** `K0`/`K1` (binary, ≤ 2 paths) vs. `K2+` (complex multi-path hub; $K_n = \lceil\log_2(\text{paths})\rceil$).
- **`Inf_Var`:** Posterior variance of $\Psi$ (exact Beta variance for binary/unambiguous nodes; targeted collapsed Gibbs variance for ambiguous $K_n \ge 2$ nodes, clamped to $[0, 0.25]$). Automatically propagated by `langur delta`.

### `cohort_qc.tsv` (auto-emitted by `langur quant --batch`; customizable via `--qc-out`)

```text
Sample  Total_Reads  Mapped_Pct  Decoy_Filtered_Pct  Resolved_Strand  Strand_Sense_Pct  FLD_Mean  FLD_SD  Decay_3p_5p  Median_RI_Psi  Inferred_Sex  Adapter_Pct  PolyG_Pct  Adapter_Rescued_Pct  Junction_Start_Entropy  Unique_Start_Ratio  Binary_CE_Frac  APA_Viable  Out_Prefix  [...custom batch metadata columns]
```

- **`Decay_3p_5p`:** 3'/5' coverage-decay ratio across expressed long genes (prioritizing compact/single-isoform genes); `~1.0` = uniform, `> 2.0` = 3'-biased/degraded.
- **`Median_RI_Psi`:** Median retained-intron $\Psi$ across expressed `RI` nodes (`Total_Reads >= 10`).
- **`Inferred_Sex`:** `F`, `M`, `Mixed`, or `NA` from case-insensitive human (`XIST` vs. expanded non-PAR chrY MSY panel) or mouse (`Xist` vs. chrY markers) TPMs (`>= 1.0` TPM floor, `5×` dominance ratio guard, plus batch index-hopping guard).
- **`Adapter_Pct` / `PolyG_Pct` / `Adapter_Rescued_Pct`:** Wave-0 (`<= 50,000` reads/pairs) detected 3'-adapter rate, 2-color NovaSeq/NextSeq poly-G tail rate (`>= 10 bp`, `>= 85%` `G`), and percentage of total reads/pairs rescued via deferred verified raw-3' soft-clip/dovetail rescue (verified synthetic tails are stripped before `--biascorrect` and suppressed symmetrically in `discover`).
- **`Junction_Start_Entropy` / `Unique_Start_Ratio` / `Binary_CE_Frac` / `APA_Viable`:** Zero-BAM clinical/FFPE library diagnostics — median normalized junction overhang Shannon entropy, coupon-collector depth-invariant unique overhang ratio (`~1.0` high complexity vs `~0.05–0.30` PCR-jackpotted FFPE), fraction of `N >= 20` `CE` events strictly binary (`0.0`/`1.0`), and 3'-UTR APA viability (`true` / `false` / `NA`, flagging exome-capture or 3'-depleted libraries).
- **`Out_Prefix`:** Directly usable via `langur delta --design cohort_qc.tsv` (`Out_Prefix` auto-detected when `--file-col` is omitted; mode-aware resolution for splicing `.psi.gz` vs. `--dge-only` `.gene.tpm.gz`).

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

Appends 9 base columns to `.diff.gz` (plus 4 optional `--dge` columns):
```text
...  Ref_Tx  Region  Event_Len_bp  Frame_Effect  Delta_AA  PTC_Inc  PTC_Exc  Consequence  NMD_Escape  [DGE_Log2FC  DGE_Pvalue  DGE_FDR  Mechanism_Tag]
```
- **`Region`:** `5UTR`, `CDS`, `3UTR`, `ncRNA`, or `NA` (when unmapped/`BS`).
- **`Frame_Effect`:** `In-frame`, `Frameshift`, `In-frame_PTC`, `3UTR_EJC`, `Start_or_Stop_Altered`, `UTR_Only`, `Circular_RNA`, or `NA`.
- **`Consequence`:** `NMD_on_Inclusion`, `NMD_on_Exclusion`, `3UTR_NMD_on_Inclusion`, `3UTR_NMD_on_Exclusion`, `PTC_Both`, `In-frame_CDS`, `Frameshift_NoNMD`, `Start_or_Stop_Altered`, `UTR_Only`, `Non-coding`, `Circular_RNA`.
- **`NMD_Escape`:** Lindeboom escape heuristics for CDS NMD/PTC calls (`None`, `Start_Proximal` [phase-0 `ATG` <= 150 nt], `Long_Exon` [> 407 nt, excluding `RI` inclusion], `Start_Proximal;Long_Exon`, or `NA`).
- **`Mechanism_Tag` (when `--dge` is passed):** `Poison_Exon_NMD_Down`, `NMD_Rescue_Up`, `IPA_Truncated_Down`, `IPA_Rescue_Up`, `NMD_Discordant`, `Poison_Exon_NMD_Likely`, `NMD_Rescue_Likely`, `Protein_Isoform_Switch`, `Termini_or_Cterm_Switch`, `Complex_Coupled`, `Splicing_Only`, `DGE_Only`, `Background`.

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

### `langur run`
- `--samples <samples.csv>`, `-f / --formula <FORMULA>`, `--test <TERM>`, `-o / --out-dir <./langur_run>`: Sample sheet (`sample,r1[,r2],<covariates...>`), DESeq2-style formula, contrast/term, and pipeline output root.
- `-x / --index <index.lidx>` or `--fasta <genome.fa[.gz]> --gtf <annotations.gtf[.gz]>`: Reuse an existing index or build one automatically (providing `--fasta` + `--gtf` also enables ORF/NMD annotation and `--discover`).
- `--discover`, `--discover-min-reads <3>`, `--discover-min-samples <2>`, `--discover-min-frac <0.0>`: Run zero-STAR cryptic-exon (and de novo PAS if `--pas` omitted, auto-merging with GTF ends) discovery and rebuild an augmented index automatically.
- `--pas <BED[.gz]>`, `--pas-min-score <0.0>`, `--pas-merge-gtf`, `--circ`, `--no-apa`, `--no-biascorrect`: Modality controls.
- `--stranded <auto|fr|rf|unstranded>`, `--pair-same-strand`, `--force-gz`, `--no-report`, `--title <TITLE>`: Library & Marimo report controls.

### `langur discover`
- `-x <index.lidx>`, `--fasta <genome.fa[.gz]>`: Required base `.lidx` v2 index and matching reference genome FASTA (provide plain FASTA + `.fai` for `25×` faster parallel Pass 2).
- `--batch <cohort.csv>`: Aggregate soft-clipped novel junctions (and optional `--pas-out` poly(A) cleavage sites) across a multi-sample cohort.
- `--pas-out <discovered.pas.bed>`: Emit de novo poly(A)-clipped cleavage sites in PolyASite-2.0-compatible BED6+3 format (filtered for genomic A-rich internal priming and annotated with canonical `[-40,-10]` 12-hexamer motifs; use with `langur quant --pas <bed> --pas-merge-gtf`).
- `--min-reads <3>`: Minimum aggregated supporting reads across the run.
- `--min-sample-reads <0>`, `--min-samples <1>`, `--min-frac <0.0>`: Joint per-sample depth-invariant & cohort recurrence filters requiring at least `--min-samples` distinct samples with `reads >= min_sample_reads` and `novel / (annotated + novel) >= min_frac`.
- `--min-clip <12>`, `--min-anchor <20>`, `--min-intron <20>`, `--max-intron <500000>`, `--flank-pad <10000>`: Overhang, intronic span, and cryptic first/last-exon flank padding bounds.
- `--stranded [auto|fr|rf|unstranded]` / `--pair-same-strand` / `--force-gz`: Strandness (defaults to `auto`).

### `langur index`
- `-k <17>`, `-w <8>`: Minimizer k-mer and window size (`k <= 27` is 54-bit collision-free).
- `--basic-or-ss-only`: Restrict transcripts to GENCODE `basic` while using other transcripts for splice sites.
- `--suppress-low-tsl`: Drop low-quality TSL 3+ transcripts.
- `--sj <table[,table2]>`, `--sj-min-reads <1>`, `--sj-min-frac <0.0>`, `--sj-both-novel`, `--sj-format <auto|star|bed12|bed|jnc|tsv>`: Supplement index with lightweight junction tables (per-file anti-dilution `--sj-min-frac`).
- `--pas <BED[.gz]>`, `--pas-min-score <0.0>`: Optional PAS BED used alongside `--sj` to bound orphan intronic spliced-IPA acceptors (*STMN2*-style) into exact `AL` terminal exons.
- `--bam <sorted.bam>` + `--bam-min-reads <1>` + `--bam-both-novel`: Supplement index with BAM-supported novel splice sites.
- `--no-decoys` / `--decoys <fa>`: Customize selective genomic decoy screening.

### `langur quant`
- `--batch <manifest.csv>` + `-o <out_dir>` + `--qc-out <cohort_qc.tsv>`: Cohort mode (maps `.lidx` once, emits `cohort_qc.tsv`; `out_prefix` column optional in headered manifests).
- `--stranded [auto|fr|rf|unstranded]` / `--pair-same-strand` / `--interleaved` / `--force-gz`: Library strand orientation (defaults to `auto`), interleaved paired-end input (pass `-` as `<R1>` to stream PE/SE from stdin), and forced gzip decompression.
- `--gzip-level <1>`: Output RFC 1952 gzip compression level (`0–9`; default `1` = fast `zlib-ng`; `0` = uncompressed valid gzip).
- `--pas <BED[.gz]>` + `--pas-min-score <0.0>` + `--pas-merge-gtf`: External curated PAS cleavage-site BED for APA (weighted BEDs also apply adaptive gene-relative pruning; opt-in `--pas-merge-gtf` keeps BED-covered genes purely poly(A)-anchored while falling back to GTF ends on genes with 0 passing exclusive-block BED hits, useful for shallow cohorts with sparse `discover --pas-out` BEDs).
- `--circ`: Enable circular back-splicing (`BS`) detection.
- `--no-apa`, `--no-biascorrect`, `--no-adapter-rescue`: Opt out of APA quantification, 5'-hexamer + 20-bin GC bias correction, or Wave-0 3'-adapter / poly-G deferred rescue (all ON by default).
- `--sam`: Stream SAM alignments to stdout (cannot be combined with `--batch`).
- `--max-frag-len <2000>`, `-S / --score-min <0.65>`: Paired fragment-length and alignment-score thresholds.

### `langur delta`
- `--all`: Shorthand for `--dge --eb-posterior --gene-summary` (plus `--apa` automatically when sibling `.apa.gz` files exist).
- `--design <table|cohort_qc.tsv>`, `-f / --formula <FORMULA>`, `--test <TERM>`, `--file-col <COL>`: Covariate-aware GLM (`--file-col` auto-detects `file` or `Out_Prefix`; `cohort_qc.tsv` is auto-linked for `langur report`).
- `-x / --index <index.lidx>`: Resolve human-readable `Gene_Name` symbols in `.gene.diff.gz`, `.dge.diff.gz`, and `.apa.diff.gz`.
- `--qc <cohort_qc.tsv>`: Explicitly link cohort QC table into `<out>.manifest.json` (automatic when `--design` is `cohort_qc.tsv`).
- `-r / --min-reads <5>`, `-s / --min-samples <1>`: Minimum raw `Total_Reads` and valid sample counts (recommend `-s 2` or higher for replicated studies).
- `--directory <dir>`: Base directory for relative paths or `-a`/`-b` glob patterns.
- `--eb-posterior` + `--delta-thresh <0.1>` / `--lfc-thresh <0.5>`: Student-$t_2$ Empirical Bayes effect-size shrinkage (`Post_DeltaPsi`/`Post_Log2FC`/`Post_DeltaPsi_Distal`, `LFSR`, `Svalue`, `Prob_Dpsi`/`Prob_LFC`).
- `--gene-summary`: Emit `<out>.gene.diff.gz` with per-gene Simes `Gene_Pvalue` / `Gene_FDR`.
- `--dge` / `--dge-only` + `--dge-min-count <10>`: Length-offset `NB-QLF` differential gene expression.
- `--apa` / `--apa-only` + `--apa-min-reads <20>`: Covariate-aware `BB-QLF` differential 3'-UTR APA (`<out>.apa.diff.gz`).
- `--include-circ`: Include circular back-splicing (`BS`) events.
- `--include-utr`: Include exploratory tandem UTR (`TS`/`TE`) events in a separate stratified EB/BH stratum (excluded by default; canonical spliced results remain bit-for-bit identical).

### `langur annotate`
- `-g / --gtf <annotations.gtf[.gz]>`, `-f / --fasta <genome.fa[.gz]>`: Reference annotation (exon + CDS/stop_codon) and genome FASTA (streamed per chromosome, `< 500 MB` RAM).
- `-i / --input <out.manifest.json | out.diff.gz>`: Input manifest (recommended — atomically updated with annotated table) or splicing diff table.
- `-o / --out <out.annotated.diff.gz>`: Output path (auto-gzipped when ending in `.gz`).
- `--ejc-dist <50>`: Distance (nt) upstream of the last exon-exon junction triggering NMD (`dist > ejc_dist`).
- `--dge <out.dge.diff.gz>`, `--fdr-cut <0.05>`, `--dpsi-cut <0.10>`, `--lfc-cut <0.50>`: Optional sibling DGE join appending `DGE_Log2FC`, `DGE_Pvalue`, `DGE_FDR`, and decoupled event-level `Mechanism_Tag` (auto-wired by `langur run`).

### `langur report`
- `<MANIFEST>`: Path to `<out>.manifest.json` from `langur delta` (optionally updated by `langur annotate`).
- `-o / --out <./langur_report.py>`: Output self-contained PEP 723 Marimo reactive notebook (`marimo>=0.14.0`, `polars`, `altair`).
- `--title <TITLE>`: Custom report header title.
- `--no-pep723`: Omit the `# /// script` inline dependency block for pre-provisioned environments.
