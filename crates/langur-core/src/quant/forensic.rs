//! Opt-in forensic QC engine (`langur quant -d/--db <file.gann>`) powered by `genomics-anno`
//! and `genomics-qc`:
//! 1. **Targeted 2,000-site DepMap/CCLE cell-line authentication + native pure-Rust reference-free
//!    contamination MLE** (analogous to the sequence-only likelihood model of VerifyBamID, with no
//!    BAM or external dependency) directly from uniquely mapped alignments overlapping companion-DB
//!    FP SNPs (<0.1% of reads enter the lookup; zero overhead when `--db` is omitted).
//! 2. **Unmapped-read microbial / *Mycoplasma* / viral / cross-species / 17-cassette PerturbAtlas
//!    vector screening** (sequence-only, runs strictly on unmapped reads/pairs).
//! 3. **RNA genetic sex QC** (`XIST` + `chrY` TPMs + non-PAR `chrX` het-SNP rate).
//! 4. **Standardized 4-way cross-assay outputs** (`.fp_sites.tsv.gz` SAMv1 BGZF, `.fingerprint.tsv`,
//!    `.microbial.tsv`, and 2-line horizontal `.qc.tsv` starting with `CANONICAL_QC_COLUMNS`)
//!    directly consumable by `langur cohort-qc`, `loris cohort-qc`, `spurfowl cohort-qc`, and
//!    `drongo cohort-merge`.

use crate::align::{PairedAlignOutcome, ReadAlignment, SingleAlignOutcome};
use crate::error::{LangurError, Result};
use crate::index::MmapIndex;
use crate::quant::qc::{sanitize_tsv_cell, SampleQcMetrics};
use crate::quant::shard::SampleMapStats;
use genomics_anno::ann::MmapAnn;
use genomics_core::seq::{canonical_chrom_bare, ASCII_NORM, ASCII_RC_NORM};
use genomics_core::types::{CellLineGenotype, MicrobialCategory};
use genomics_qc::cohort::CANONICAL_QC_COLUMNS;
use genomics_qc::fingerprint::{
    authenticate_sample, builtin_depmap_panel, write_fingerprint_tsv, write_fp_sites_tsv_gz,
    AssayProfile, CellLineInfo, FingerprintConfig, FingerprintPanel, FingerprintStatus,
    OwnedFpPanel, SiteCounts,
};
use genomics_qc::microbial::{
    builtin_microbial_screen, summarize_microbial, write_microbial_tsv, MicrobialAccum,
    MicrobialPanelView, MicrobialScreenIndex, MicrobialTaxonInfo, SpikeInSpecies,
};
use genomics_qc::sex::{classify_dna_sex, is_grch38_chrx_non_par_pos1, DnaSexInput};
use rustc_hash::FxHashMap;
use smallvec::SmallVec;
use std::fmt::Write as FmtWrite;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

/// Summary of opt-in `-d/--db` forensic QC metrics attached to [`SampleQcMetrics`] when enabled.
#[derive(Clone, Debug)]
pub struct ForensicQcSummary {
    pub inferred_sex: &'static str,
    pub contam_alpha: f64,
    pub contam_status: &'static str,
    pub fp_status: &'static str,
    pub fp_top_match: String,
    pub fp_sites_covered: usize,
    pub fp_total_snps: usize,
    pub mycoplasma_status: &'static str,
    pub mycoplasma_reads: u64,
    pub mycoplasma_rpm: f64,
    pub viral_hits: String,
    pub cross_species_hits: String,
    pub vector_hits: String,
}

/// Thin zero-copy [`FingerprintPanel`] adapter over [`MmapAnn`] (`.gann` / `.lann` / `.sann`)
/// exposing bare canonical chromosome names (`1..22, X, Y, MT`) for cross-assay `.fp_sites.tsv.gz`.
pub struct AnnFingerprintPanel<'a> {
    ann: &'a MmapAnn,
}

impl<'a> AnnFingerprintPanel<'a> {
    #[inline]
    pub fn new(ann: &'a MmapAnn) -> Self {
        Self { ann }
    }
}

impl FingerprintPanel for AnnFingerprintPanel<'_> {
    #[inline]
    fn num_snps(&self) -> usize {
        self.ann.fp_snps().len()
    }

    #[inline]
    fn snp_maf(&self, snp_idx: usize) -> f32 {
        self.ann.fp_snps()[snp_idx].maf
    }

    #[inline]
    fn snp_is_chrx(&self, snp_idx: usize) -> bool {
        let rec = &self.ann.fp_snps()[snp_idx];
        if rec.is_chrx() {
            return true;
        }
        let chrom = self
            .ann
            .chrom_canonical_names()
            .get(rec.chrom_id as usize)
            .map(String::as_str)
            .unwrap_or("");
        chrom == "X" && is_grch38_chrx_non_par_pos1(rec.pos)
    }

    #[inline]
    fn snp_chrom_pos(&self, snp_idx: usize) -> (&str, u32) {
        let rec = &self.ann.fp_snps()[snp_idx];
        let chrom = self
            .ann
            .chrom_canonical_names()
            .get(rec.chrom_id as usize)
            .map(String::as_str)
            .unwrap_or(".");
        (chrom, rec.pos)
    }

    #[inline]
    fn snp_ref_alt_bases(&self, snp_idx: usize) -> Option<(u8, u8)> {
        let rec = &self.ann.fp_snps()[snp_idx];
        Some((rec.ref_base(), rec.alt_base()))
    }

    #[inline]
    fn num_cell_lines(&self) -> usize {
        self.ann.cell_lines().len()
    }

    #[inline]
    fn cell_line_info(&self, cl_idx: usize) -> CellLineInfo<'_> {
        let cl = &self.ann.cell_lines()[cl_idx];
        CellLineInfo {
            model_id: self.ann.get_str(cl.model_id),
            name: self.ann.get_str(cl.name),
            patient_id: self.ann.get_str(cl.patient_id),
            lineage: self.ann.get_str(cl.lineage),
            synonyms: self.ann.get_str(cl.synonyms),
        }
    }

    #[inline]
    fn cell_line_genotype(&self, cl_idx: usize, snp_idx: usize) -> CellLineGenotype {
        self.ann.cell_line_genotype(cl_idx, snp_idx)
    }
}

/// Thin wrapper over [`OwnedFpPanel`] ensuring [`FingerprintPanel::snp_chrom_pos`] always emits
/// bare canonical chromosome names (`1..22, X, Y, MT`) in `.fp_sites.tsv.gz`.
struct BareOwnedFpPanel<'a>(&'a OwnedFpPanel);

impl FingerprintPanel for BareOwnedFpPanel<'_> {
    #[inline]
    fn num_snps(&self) -> usize {
        self.0.num_snps()
    }

    #[inline]
    fn snp_maf(&self, snp_idx: usize) -> f32 {
        self.0.snp_maf(snp_idx)
    }

    #[inline]
    fn snp_is_chrx(&self, snp_idx: usize) -> bool {
        if self.0.snp_is_chrx(snp_idx) {
            return true;
        }
        let rec = &self.0.fp_snps()[snp_idx];
        self.0.chrom_canonical_name(rec.chrom_id) == "X" && is_grch38_chrx_non_par_pos1(rec.pos)
    }

    #[inline]
    fn snp_chrom_pos(&self, snp_idx: usize) -> (&str, u32) {
        let rec = &self.0.fp_snps()[snp_idx];
        let chrom = self.0.chrom_canonical_name(rec.chrom_id);
        (if chrom.is_empty() { "." } else { chrom }, rec.pos)
    }

    #[inline]
    fn snp_ref_alt_bases(&self, snp_idx: usize) -> Option<(u8, u8)> {
        self.0.snp_ref_alt_bases(snp_idx)
    }

    #[inline]
    fn num_cell_lines(&self) -> usize {
        self.0.num_cell_lines()
    }

    #[inline]
    fn cell_line_info(&self, cl_idx: usize) -> CellLineInfo<'_> {
        self.0.cell_line_info(cl_idx)
    }

    #[inline]
    fn cell_line_genotype(&self, cl_idx: usize, snp_idx: usize) -> CellLineGenotype {
        self.0.cell_line_genotype(cl_idx, snp_idx)
    }
}

/// Compact 12-byte fingerprint SNP descriptor projected onto a `.lidx` gene.
#[derive(Copy, Clone, Debug)]
struct GeneFpSite {
    /// 1-based genomic coordinate (sorted ascending within each gene).
    pos: u32,
    /// Global index into `MmapAnn::fp_snps()`.
    fp_idx: u32,
    /// Genomic `+`-strand REF base (`b'A'|b'C'|b'G'|b'T'`).
    ref_base: u8,
    /// Genomic `+`-strand ALT base (`b'A'|b'C'|b'G'|b'T'`).
    alt_base: u8,
}

/// Read-only per-gene lookup table mapping `.gann` fingerprint SNPs onto `.lidx` genes.
///
/// Over 99.9% of genes have `gene_ranges[gid].1 == 0`, so the alignment hot-path check
/// exits after a single array load.
pub struct FpSiteLookup {
    sites: Vec<GeneFpSite>,
    /// Per-gene `(start, len)` into `sites`, indexed by `.lidx` `gene_id`.
    gene_ranges: Vec<(u32, u32)>,
    num_fp_snps: usize,
    genes_with_sites: usize,
}

impl FpSiteLookup {
    /// Project companion-DB fingerprint SNPs onto `.lidx` exon nodes (matching chroms via
    /// bare canonical names so `chr1` and `1` match seamlessly).
    pub fn build(idx: &MmapIndex, ann: &MmapAnn) -> Self {
        let fp_snps = ann.fp_snps();
        let num_fp_snps = fp_snps.len();
        if num_fp_snps == 0 || idx.genes().is_empty() {
            return Self::empty(idx.genes().len(), num_fp_snps);
        }

        let ann_bare = ann.chrom_canonical_names();
        let mut by_chrom: FxHashMap<String, Vec<GeneFpSite>> = FxHashMap::default();
        for (fi, rec) in fp_snps.iter().enumerate() {
            let Some(bare) = ann_bare.get(rec.chrom_id as usize) else {
                continue;
            };
            by_chrom.entry(bare.clone()).or_default().push(GeneFpSite {
                pos: rec.pos,
                fp_idx: fi as u32,
                ref_base: rec.ref_base(),
                alt_base: rec.alt_base(),
            });
        }
        Self::build_from_by_chrom(idx, by_chrom, num_fp_snps)
    }

    /// Project the embedded built-in GRCh38 DepMap [`OwnedFpPanel`] SNPs onto `.lidx` exon nodes.
    pub fn from_owned_panel(idx: &MmapIndex, panel: &OwnedFpPanel) -> Self {
        let fp_snps = panel.fp_snps();
        let num_fp_snps = fp_snps.len();
        if num_fp_snps == 0 || idx.genes().is_empty() {
            return Self::empty(idx.genes().len(), num_fp_snps);
        }

        let mut by_chrom: FxHashMap<String, Vec<GeneFpSite>> = FxHashMap::default();
        for (fi, rec) in fp_snps.iter().enumerate() {
            let bare = panel.chrom_canonical_name(rec.chrom_id);
            if bare.is_empty() {
                continue;
            }
            let (ref_base, alt_base) = panel.snp_ref_alt(fi);
            by_chrom
                .entry(bare.to_owned())
                .or_default()
                .push(GeneFpSite {
                    pos: rec.pos,
                    fp_idx: fi as u32,
                    ref_base,
                    alt_base,
                });
        }
        Self::build_from_by_chrom(idx, by_chrom, num_fp_snps)
    }

    fn empty(num_genes: usize, num_fp_snps: usize) -> Self {
        Self {
            sites: Vec::new(),
            gene_ranges: vec![(0, 0); num_genes],
            num_fp_snps,
            genes_with_sites: 0,
        }
    }

    fn build_from_by_chrom(
        idx: &MmapIndex,
        mut by_chrom: FxHashMap<String, Vec<GeneFpSite>>,
        num_fp_snps: usize,
    ) -> Self {
        let num_genes = idx.genes().len();
        for v in by_chrom.values_mut() {
            v.sort_unstable_by_key(|s| (s.pos, s.fp_idx));
        }

        let idx_chroms = idx.chroms();
        let idx_bare: Vec<String> = idx_chroms
            .iter()
            .map(|c| canonical_chrom_bare(idx.get_str(c.name)))
            .collect();

        let mut sites: Vec<GeneFpSite> = Vec::new();
        let mut gene_ranges: Vec<(u32, u32)> = vec![(0, 0); num_genes];
        let mut genes_with_sites = 0usize;

        for (gid, gene) in idx.genes().iter().enumerate() {
            let Some(cbare) = idx_bare.get(gene.chrom_id as usize) else {
                continue;
            };
            let Some(c_sites) = by_chrom.get(cbare) else {
                continue;
            };
            let nodes = idx.gene_nodes(gid as u32);
            if nodes.is_empty() {
                continue;
            }
            let mut min_pos = u32::MAX;
            let mut max_pos = 0u32;
            for nd in nodes {
                if nd.len == 0 {
                    continue;
                }
                let s = nd.genomic_coord;
                let e = nd.genomic_coord.saturating_add(nd.len - 1);
                if s < min_pos {
                    min_pos = s;
                }
                if e > max_pos {
                    max_pos = e;
                }
            }
            if min_pos > max_pos {
                continue;
            }
            let lo = c_sites.partition_point(|s| s.pos < min_pos);
            let hi = c_sites.partition_point(|s| s.pos <= max_pos);
            if lo >= hi {
                continue;
            }

            let start_idx = sites.len() as u32;
            for &cand in &c_sites[lo..hi] {
                let in_exon = nodes.iter().any(|nd| {
                    nd.len > 0
                        && cand.pos >= nd.genomic_coord
                        && cand.pos <= nd.genomic_coord.saturating_add(nd.len - 1)
                });
                if in_exon {
                    sites.push(cand);
                }
            }
            let added = (sites.len() as u32) - start_idx;
            if added > 0 {
                gene_ranges[gid] = (start_idx, added);
                genes_with_sites += 1;
            }
        }

        Self {
            sites,
            gene_ranges,
            num_fp_snps,
            genes_with_sites,
        }
    }

    #[inline]
    pub fn num_fp_snps(&self) -> usize {
        self.num_fp_snps
    }

    #[inline]
    pub fn genes_with_sites(&self) -> usize {
        self.genes_with_sites
    }

    #[inline]
    fn gene_sites(&self, gene_id: u32) -> &[GeneFpSite] {
        let Some(&(start, len)) = self.gene_ranges.get(gene_id as usize) else {
            return &[];
        };
        if len == 0 {
            return &[];
        }
        let s = start as usize;
        &self.sites[s..s + (len as usize)]
    }

    /// Accumulate REF/ALT strand-resolved allele counts at any FP SNPs overlapped by one
    /// uniquely mapped read alignment (skipping indel-bearing segments to prevent offset drift).
    #[inline]
    fn observe_alignment(
        &self,
        idx: &MmapIndex,
        aln: &ReadAlignment,
        raw_seq: &[u8],
        counts: &mut [SiteCounts],
        mut seen_sites: Option<&mut SmallVec<[u32; 4]>>,
    ) {
        let sites = self.gene_sites(aln.gene_id);
        if sites.is_empty() || raw_seq.is_empty() {
            return;
        }
        let gene = &idx.genes()[aln.gene_id as usize];
        let pos_strand = gene.is_pos_strand();
        let genomic_fwd = aln.read_is_sense == pos_strand;
        let nodes = idx.gene_nodes(aln.gene_id);
        let seq_len = raw_seq.len();

        let mut read_cursor = 0u32;
        for seg in &aln.segs {
            if seg.indels == 0 && seg.read_len == seg.ref_len && seg.ref_len > 0 {
                if let Some(nd) = nodes.get(seg.node_id as usize) {
                    if seg.node_offset.saturating_add(seg.ref_len) <= nd.len {
                        let (g_lo, g_hi) = if pos_strand {
                            let lo = nd.genomic_coord.saturating_add(seg.node_offset);
                            let hi = lo.saturating_add(seg.ref_len - 1);
                            (lo, hi)
                        } else {
                            let end_in_node = seg.node_offset.saturating_add(seg.ref_len);
                            let lo = nd
                                .genomic_coord
                                .saturating_add(nd.len.saturating_sub(end_in_node));
                            let hi = nd
                                .genomic_coord
                                .saturating_add(nd.len - 1 - seg.node_offset);
                            (lo, hi)
                        };

                        let start_i = if sites.len() <= 8 {
                            0
                        } else {
                            sites.partition_point(|s| s.pos < g_lo)
                        };
                        for &s in &sites[start_i..] {
                            if s.pos < g_lo {
                                continue;
                            }
                            if s.pos > g_hi {
                                break;
                            }
                            if let Some(ref mut seen) = seen_sites {
                                if seen.contains(&s.fp_idx) {
                                    continue;
                                }
                                seen.push(s.fp_idx);
                            }
                            let seg_rel = if pos_strand {
                                s.pos - g_lo
                            } else {
                                g_hi - s.pos
                            };
                            let oriented_pos =
                                (aln.soft_left as usize) + (read_cursor as usize) + (seg_rel as usize);
                            if oriented_pos >= seq_len {
                                continue;
                            }
                            let raw_i = if aln.read_is_sense {
                                oriented_pos
                            } else {
                                seq_len - 1 - oriented_pos
                            };
                            let raw_b = raw_seq[raw_i] as usize;
                            let g_base = if genomic_fwd {
                                ASCII_NORM[raw_b]
                            } else {
                                ASCII_RC_NORM[raw_b]
                            };
                            let slot = &mut counts[s.fp_idx as usize];
                            if g_base == s.ref_base {
                                if genomic_fwd {
                                    slot.ref_fwd = slot.ref_fwd.saturating_add(1);
                                } else {
                                    slot.ref_rev = slot.ref_rev.saturating_add(1);
                                }
                            } else if g_base == s.alt_base {
                                if genomic_fwd {
                                    slot.alt_fwd = slot.alt_fwd.saturating_add(1);
                                } else {
                                    slot.alt_rev = slot.alt_rev.saturating_add(1);
                                }
                            }
                        }
                    }
                }
            }
            read_cursor = read_cursor.saturating_add(seg.read_len);
        }
    }
}

/// Shard-local deterministic accumulator for opt-in `-d/--db` forensic QC.
#[derive(Clone, Debug)]
pub struct ForensicAccum {
    pub fp_counts: Vec<SiteCounts>,
    pub microbial: MicrobialAccum,
}

impl ForensicAccum {
    pub fn new(num_fp_snps: usize, num_taxa: usize) -> Self {
        Self {
            fp_counts: vec![SiteCounts::default(); num_fp_snps],
            microbial: MicrobialAccum::new(num_taxa),
        }
    }

    pub fn merge_from(&mut self, other: Self) {
        if other.fp_counts.len() > self.fp_counts.len() {
            self.fp_counts
                .resize(other.fp_counts.len(), SiteCounts::default());
        }
        for (dst, src) in self.fp_counts.iter_mut().zip(other.fp_counts) {
            dst.merge_from(src);
        }
        self.microbial.merge_from(other.microbial);
    }
}

enum ForensicSource<'a> {
    External {
        ann: &'a MmapAnn,
        microbial: MicrobialScreenIndex<'a>,
    },
    Builtin {
        fp_panel: &'static OwnedFpPanel,
        microbial: &'static MicrobialScreenIndex<'static>,
    },
}

/// Shared read-only forensic QC context built once per index (from an external `.gann`/`.lann`/`.sann`
/// or from `genomics-qc`'s embedded built-in DepMap + lab *Mycoplasma*/viral/vector panel) and
/// reused across all samples in `--batch` mode.
pub struct ForensicDb<'a> {
    source: ForensicSource<'a>,
    fp_lookup: FpSiteLookup,
}

impl<'a> ForensicDb<'a> {
    /// Build the targeted FP SNP lookup table and unmapped microbial/vector Bloom index from an
    /// already-open [`MmapAnn`] (`.gann` / `.lann` / `.sann`).
    pub fn build(idx: &MmapIndex, ann: &'a MmapAnn) -> Self {
        let fp_lookup = FpSiteLookup::build(idx, ann);
        let microbial = if ann.has_microbial() {
            let taxa: Vec<MicrobialTaxonInfo> = ann
                .microbial_taxa()
                .iter()
                .map(|t| MicrobialTaxonInfo {
                    name: ann.get_str(t.name).to_owned(),
                    accession: ann.get_str(t.accession).to_owned(),
                    category: MicrobialCategory::from_u32(t.category),
                    indexed_kmers: t.indexed_kmers,
                })
                .collect();
            let view = MicrobialPanelView {
                k: ann.microbial_k(),
                stride_shift: ann.microbial_stride_shift(),
                taxa,
                kmers: ann.microbial_kmers(),
            };
            // RNA-seq treats all indexed organisms as contaminants (no chromatin spike-in scaling).
            MicrobialScreenIndex::new(Some(view), |_, _| None)
        } else {
            MicrobialScreenIndex::new(None, |_, _| None)
        };
        Self {
            source: ForensicSource::External { ann, microbial },
            fp_lookup,
        }
    }

    /// Build a zero-download forensic QC context backed by `genomics-qc`'s embedded `OnceLock`
    /// GRCh38 DepMap/CCLE panel (2,000 SNPs × 1,067 cell lines: 1,042 DepMap + 15 workhorse +
    /// 10 Ewing sarcoma lines) and built-in microbial/viral/vector screen (8 lab *Mycoplasma* +
    /// 6 oncogenic/lab viruses + 17 PerturbAtlas vector cassettes).
    pub fn from_builtin(idx: &MmapIndex) -> Self {
        let fp_panel = builtin_depmap_panel();
        let microbial = builtin_microbial_screen();
        let fp_lookup = FpSiteLookup::from_owned_panel(idx, fp_panel);
        Self {
            source: ForensicSource::Builtin {
                fp_panel,
                microbial,
            },
            fp_lookup,
        }
    }

    #[inline]
    fn microbial(&self) -> &MicrobialScreenIndex<'_> {
        match &self.source {
            ForensicSource::External { microbial, .. } => microbial,
            ForensicSource::Builtin { microbial, .. } => microbial,
        }
    }

    #[inline]
    pub fn num_fp_snps(&self) -> usize {
        self.fp_lookup.num_fp_snps()
    }

    #[inline]
    pub fn genes_with_fp_sites(&self) -> usize {
        self.fp_lookup.genes_with_sites()
    }

    #[inline]
    pub fn num_cell_lines(&self) -> usize {
        match &self.source {
            ForensicSource::External { ann, .. } => ann.cell_lines().len(),
            ForensicSource::Builtin { fp_panel, .. } => fp_panel.num_cell_lines(),
        }
    }

    #[inline]
    pub fn num_microbial_taxa(&self) -> usize {
        self.microbial().num_taxa()
    }

    #[inline]
    pub fn new_accum(&self) -> ForensicAccum {
        ForensicAccum::new(self.fp_lookup.num_fp_snps(), self.microbial().num_taxa())
    }

    /// Observe one single-end alignment outcome on the hot path.
    #[inline]
    pub fn observe_single(
        &self,
        idx: &MmapIndex,
        outcome: &SingleAlignOutcome,
        seq: &[u8],
        acc: &mut ForensicAccum,
    ) {
        match outcome {
            SingleAlignOutcome::Mapped(alns) if alns.len() == 1 => {
                self.fp_lookup
                    .observe_alignment(idx, &alns[0], seq, &mut acc.fp_counts, None);
            }
            SingleAlignOutcome::Unmapped => {
                self.microbial()
                    .screen_unmapped_pair(seq, &[], &mut acc.microbial);
            }
            _ => {}
        }
    }

    /// Observe one paired-end alignment outcome on the hot path (deduplicating overlapping mates
    /// covering the same FP SNP so each fragment contributes at most once per locus).
    #[inline]
    pub fn observe_paired(
        &self,
        idx: &MmapIndex,
        outcome: &PairedAlignOutcome,
        s1: &[u8],
        s2: &[u8],
        acc: &mut ForensicAccum,
    ) {
        match outcome {
            PairedAlignOutcome::Mapped(pairs) if pairs.len() == 1 => {
                let p = &pairs[0];
                if self.fp_lookup.gene_sites(p.gene_id).is_empty() {
                    return;
                }
                let (a1, a2) = if p.r1_is_5p {
                    (&p.mate_5p, &p.mate_3p)
                } else {
                    (&p.mate_3p, &p.mate_5p)
                };
                let mut seen: SmallVec<[u32; 4]> = SmallVec::new();
                self.fp_lookup
                    .observe_alignment(idx, a1, s1, &mut acc.fp_counts, Some(&mut seen));
                self.fp_lookup
                    .observe_alignment(idx, a2, s2, &mut acc.fp_counts, Some(&mut seen));
            }
            PairedAlignOutcome::Unmapped => {
                self.microbial()
                    .screen_unmapped_pair(s1, s2, &mut acc.microbial);
            }
            _ => {}
        }
    }

    /// Finalize authentication, reference-free contamination estimation, RNA sex QC, and microbial screening,
    /// and write `<out_prefix>.fp_sites.tsv.gz`, `<out_prefix>.fingerprint.tsv`,
    /// `<out_prefix>.microbial.tsv`, and `<out_prefix>.qc.tsv`.
    pub fn finalize_and_write(
        &self,
        out_prefix: &Path,
        sample_name: &str,
        stats: &SampleMapStats,
        qc: &SampleQcMetrics,
        acc: &ForensicAccum,
    ) -> Result<ForensicQcSummary> {
        match &self.source {
            ForensicSource::External { ann, microbial } => {
                let panel = AnnFingerprintPanel::new(ann);
                finalize_with_panel(&panel, microbial, out_prefix, sample_name, stats, qc, acc)
            }
            ForensicSource::Builtin {
                fp_panel,
                microbial,
            } => {
                let panel = BareOwnedFpPanel(fp_panel);
                finalize_with_panel(&panel, microbial, out_prefix, sample_name, stats, qc, acc)
            }
        }
    }
}

fn finalize_with_panel<P: FingerprintPanel>(
    panel: &P,
    microbial: &MicrobialScreenIndex<'_>,
    out_prefix: &Path,
    sample_name: &str,
    stats: &SampleMapStats,
    qc: &SampleQcMetrics,
    acc: &ForensicAccum,
) -> Result<ForensicQcSummary> {
    let fp_cfg = FingerprintConfig::for_profile(AssayProfile::RnaSeq);

    // Non-PAR chrX heterozygous SNP rate from FP sites (DP >= 10, VAF in [0.20, 0.80]).
    let n_avail = panel.num_snps().min(acc.fp_counts.len());
    let mut chrx_covered_snps = 0usize;
    let mut chrx_het_snps = 0usize;
    for (fi, &c) in acc.fp_counts[..n_avail].iter().enumerate() {
        if !panel.snp_is_chrx(fi) {
            continue;
        }
        let dp = c.depth();
        if dp < 10 {
            continue;
        }
        chrx_covered_snps += 1;
        let vaf = (c.alt_total() as f64) / (dp as f64);
        if (0.20..=0.80).contains(&vaf) {
            chrx_het_snps += 1;
        }
    }

    let sex_report = classify_dna_sex(&DnaSexInput {
        auto_frags: 0,
        chrx_het_snps,
        chrx_covered_snps,
        xist_tpm: Some(qc.xist_tpm.unwrap_or(0.0)),
        chry_tpm_sum: Some(qc.chry_tpm.unwrap_or(0.0)),
        ..Default::default()
    });

    let fp_report = authenticate_sample(panel, &acc.fp_counts, &fp_cfg, Some(sex_report.clone()));
    let mic_report = summarize_microbial(
        microbial,
        &acc.microbial,
        stats.total_reads,
        SpikeInSpecies::None,
        0,
    );

    let prefix = out_prefix.to_string_lossy();
    let fp_sites_path = PathBuf::from(format!("{prefix}.fp_sites.tsv.gz"));
    let fp_path = PathBuf::from(format!("{prefix}.fingerprint.tsv"));
    let mic_path = PathBuf::from(format!("{prefix}.microbial.tsv"));
    let qc_path = PathBuf::from(format!("{prefix}.qc.tsv"));

    write_fp_sites_tsv_gz(&fp_sites_path, panel, &acc.fp_counts, fp_cfg.min_dp)?;
    write_fingerprint_tsv(&fp_path, sample_name, &fp_report)?;
    write_microbial_tsv(&mic_path, &mic_report)?;

    let fp_top_match = match fp_report.status {
        FingerprintStatus::InsufficientCoverage => ".".to_owned(),
        _ => fp_report
            .top_matches
            .first()
            .map(|m| {
                if !m.name.is_empty() {
                    m.name.clone()
                } else {
                    m.model_id.clone()
                }
            })
            .unwrap_or_else(|| ".".to_owned()),
    };

    let summary = ForensicQcSummary {
        inferred_sex: sex_report.inferred_sex,
        contam_alpha: fp_report.ref_free_contam.estimated_alpha,
        contam_status: fp_report.ref_free_contam.status,
        fp_status: fp_report.status.as_str(),
        fp_top_match,
        fp_sites_covered: fp_report.sites_covered,
        fp_total_snps: fp_report.total_fp_snps,
        mycoplasma_status: mic_report.mycoplasma_status,
        mycoplasma_reads: mic_report.mycoplasma_reads,
        mycoplasma_rpm: mic_report.mycoplasma_rpm,
        viral_hits: mic_report.viral_hits_summary,
        cross_species_hits: mic_report.cross_species_hits_summary,
        vector_hits: mic_report.vector_hits_summary,
    };

    write_sample_qc_tsv(&qc_path, sample_name, stats, qc, &summary)?;
    Ok(summary)
}

fn fmt_opt(v: Option<f64>, prec: usize) -> String {
    match v {
        Some(x) if x.is_finite() => format!("{x:.prec$}"),
        _ => "NA".to_owned(),
    }
}

/// Write standardized 2-line horizontal `<out_prefix>.qc.tsv` starting with the exact 10
/// [`CANONICAL_QC_COLUMNS`] followed by Langur alignment/quantification diagnostics
/// (100% deterministic; no wall-clock timing columns).
pub fn write_sample_qc_tsv(
    path: &Path,
    sample_name: &str,
    stats: &SampleMapStats,
    qc: &SampleQcMetrics,
    forensic: &ForensicQcSummary,
) -> Result<()> {
    let f = File::create(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut bw = BufWriter::new(f);

    let mut hdr = String::with_capacity(384);
    for (i, col) in CANONICAL_QC_COLUMNS.iter().enumerate() {
        if i > 0 {
            hdr.push('\t');
        }
        hdr.push_str(col);
    }
    hdr.push_str(
        "\tDecoy_Filtered_Pct\tResolved_Strand\tStrand_Sense_Pct\tFLD_Mean\tFLD_SD\tDecay_3p_5p\tMedian_RI_Psi\tAdapter_Pct\tPolyG_Pct\tAdapter_Rescued_Pct\tJunction_Start_Entropy\tUnique_Start_Ratio\tBinary_CE_Frac\tAPA_Viable\tFP_Sites_Covered\tViral_Hits\tCross_Species_Hits\tVector_Hits\n",
    );
    bw.write_all(hdr.as_bytes())?;

    let denom = stats.total_reads.max(1) as f64;
    let mapped_pct = (stats.mapped_reads as f64 / denom) * 100.0;
    let decoy_pct = (stats.decoy_filtered_reads as f64 / denom) * 100.0;

    let mut row = String::with_capacity(384);
    let _ = writeln!(
        row,
        "{}\t{}\t{:.2}\tNA\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        sanitize_tsv_cell(sample_name),
        stats.total_reads,
        mapped_pct,
        forensic.inferred_sex,
        forensic.contam_alpha,
        forensic.contam_status,
        forensic.fp_status,
        sanitize_tsv_cell(&forensic.fp_top_match),
        forensic.mycoplasma_status,
        decoy_pct,
        qc.resolved_strand.short_code(),
        fmt_opt(qc.strand_sense_pct, 2),
        fmt_opt(qc.fld_mean, 2),
        fmt_opt(qc.fld_sd, 2),
        fmt_opt(qc.decay_3p_5p, 4),
        fmt_opt(qc.median_ri_psi, 4),
        fmt_opt(qc.adapter_pct, 2),
        fmt_opt(qc.polyg_pct, 2),
        fmt_opt(qc.adapter_rescued_pct, 2),
        fmt_opt(qc.junction_start_entropy, 4),
        fmt_opt(qc.unique_start_ratio, 4),
        fmt_opt(qc.binary_ce_frac, 4),
        qc.apa_viable,
        forensic.fp_sites_covered,
        sanitize_tsv_cell(&forensic.viral_hits),
        sanitize_tsv_cell(&forensic.cross_species_hits),
        sanitize_tsv_cell(&forensic.vector_hits),
    );
    bw.write_all(row.as_bytes())?;
    bw.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::{align_paired_reads, align_single_read, AlignConfig, AlignScratch};
    use crate::index::{build_index_from_files, DecoyMode, IndexBuildConfig};
    use crate::seq::revcomp;
    use genomics_anno::ann::{
        write_gann, CellLineRecord, FpSnpRecord, GannBuffers, GannChromRecord,
        MicrobialTaxonRecord,
    };
    use genomics_core::container::StringPoolBuilder;
    use genomics_core::seq::{base_to_2bit, for_each_sampled_canonical_kmer, mix64};
    use genomics_core::types::pack_microbial_entry;

    fn pseudo_dna(seed: u64, len: usize) -> Vec<u8> {
        let bases = *b"ACGT";
        let mut x = seed;
        (0..len)
            .map(|_| {
                x = mix64(x);
                bases[(x & 3) as usize]
            })
            .collect()
    }

    #[test]
    fn test_fp_site_counting_both_strands_and_paired_mate_dedup_plus_microbial() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("ref.fa");
        let gtf_path = dir.path().join("ref.gtf");
        let lidx_path = dir.path().join("ref.lidx");
        let gann_path = dir.path().join("test.gann");

        let seq = pseudo_dna(0xCAFE_BABE_1234_5678, 3000);
        std::fs::write(
            &fa_path,
            format!(">chr1\n{}\n", std::str::from_utf8(&seq).unwrap()),
        )
        .unwrap();
        // G_POS on + strand: exon 101..500; G_NEG on - strand: exon 1201..1600
        std::fs::write(
            &gtf_path,
            "chr1\tt\texon\t101\t500\t.\t+\t.\tgene_id \"G_POS\"; gene_name \"GPOS\"; transcript_id \"TP1\";\n\
             chr1\tt\texon\t1201\t1600\t.\t-\t.\tgene_id \"G_NEG\"; gene_name \"GNEG\"; transcript_id \"TN1\";\n",
        )
        .unwrap();
        let icfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa_path, &gtf_path, &lidx_path, &icfg).unwrap();
        let idx = MmapIndex::open(&lidx_path).unwrap();

        // Pick 1 SNP in G_POS (pos 250, 1-based) and 1 SNP in G_NEG (pos 1400, 1-based).
        let pos_p: u32 = 250;
        let ref_p = seq[(pos_p - 1) as usize];
        let alt_p = match ref_p {
            b'A' => b'G',
            b'C' => b'T',
            b'G' => b'A',
            _ => b'C',
        };
        let pos_n: u32 = 1400;
        let ref_n = seq[(pos_n - 1) as usize];
        let alt_n = match ref_n {
            b'A' => b'G',
            b'C' => b'T',
            b'G' => b'A',
            _ => b'C',
        };

        // Build synthetic microbial genome & k-mers for Mycoplasma_test
        let myco_genome = pseudo_dna(0x9999_8888_7777_6666, 4000);
        let mut mic_kmers: Vec<u64> = Vec::new();
        for_each_sampled_canonical_kmer(&myco_genome, 25, 0, |km| {
            mic_kmers.push(pack_microbial_entry(km, 0));
        });
        mic_kmers.sort_unstable();
        mic_kmers.dedup();

        // Build synthetic .gann with Ensembl bare chrom "1" to also test chr1 <-> 1 normalization!
        let mut pool = StringPoolBuilder::new();
        let c1_ref = pool.push("1");
        let cl_id = pool.push("ACH-000001");
        let cl_name = pool.push("TESTLINE");
        let empty = pool.push("");
        let tax_name = pool.push("Mycoplasma_test");
        let tax_acc = pool.push("NC_TEST");

        let fp_snps = vec![
            FpSnpRecord::new(0, pos_p, 0.4, base_to_2bit(ref_p), base_to_2bit(alt_p), 0),
            FpSnpRecord::new(0, pos_n, 0.4, base_to_2bit(ref_n), base_to_2bit(alt_n), 0),
        ];
        // Cell line genotype: site 0 = Het (1), site 1 = HomAlt (2) -> byte = 1 | (2 << 2) = 9
        let gts = vec![1u8 | (2u8 << 2)];
        let gann_buf = GannBuffers {
            flags: 0,
            string_pool: pool.into_bytes(),
            chroms: vec![GannChromRecord {
                name: c1_ref,
                canonical_name: c1_ref,
                gnomad_offset: 0,
                gnomad_count: 0,
                redi_offset: 0,
                redi_count: 0,
                hotspot_offset: 0,
                hotspot_count: 0,
                pon_offset: 0,
                pon_count: 0,
                fp_offset: 0,
                fp_count: 2,
                mask_offset: 0,
                mask_count: 0,
                flank_offset: 0,
                flank_count: 0,
            }],
            fp_snps,
            cell_lines: vec![CellLineRecord::new_gann(
                cl_id, cl_name, empty, empty, empty, 0, 0,
            )],
            cell_line_genotypes: gts,
            gt_stride_bytes: 1,
            microbial_k: 25,
            microbial_stride_shift: 0,
            microbial_taxa: vec![MicrobialTaxonRecord {
                name: tax_name,
                accession: tax_acc,
                category: MicrobialCategory::Mycoplasma as u32,
                indexed_kmers: mic_kmers.len() as u32,
            }],
            microbial_kmers: mic_kmers,
            ..Default::default()
        };
        write_gann(&gann_path, &gann_buf).unwrap();

        let ann = MmapAnn::open(&gann_path).unwrap();
        let fdb = ForensicDb::build(&idx, &ann);
        assert_eq!(fdb.num_fp_snps(), 2);
        assert_eq!(fdb.genes_with_fp_sites(), 2);

        let acfg = AlignConfig::default();
        let mut scratch = AlignScratch::new(&acfg);
        let mut acc = fdb.new_accum();

        // 1. + strand gene, sense read carrying REF -> ref_fwd += 1
        let read_p_ref = seq[200..300].to_vec(); // covers 201..300 including 250
        let out1 = align_single_read(&idx, &read_p_ref, &acfg, &mut scratch);
        fdb.observe_single(&idx, &out1, &read_p_ref, &mut acc);

        // 2. + strand gene, antisense read carrying ALT -> alt_rev += 1
        let mut read_p_alt_fwd = seq[200..300].to_vec();
        read_p_alt_fwd[(pos_p - 201) as usize] = alt_p;
        let read_p_alt_rc = revcomp(&read_p_alt_fwd);
        let out2 = align_single_read(&idx, &read_p_alt_rc, &acfg, &mut scratch);
        fdb.observe_single(&idx, &out2, &read_p_alt_rc, &mut acc);

        // 3. - strand gene, genomic-plus read (= antisense to CSG) carrying REF -> ref_fwd += 1
        let read_n_ref_plus = seq[1350..1450].to_vec(); // covers 1351..1450 including 1400
        let out3 = align_single_read(&idx, &read_n_ref_plus, &acfg, &mut scratch);
        fdb.observe_single(&idx, &out3, &read_n_ref_plus, &mut acc);

        // 4. - strand gene, CSG-sense read (= genomic RC) carrying ALT -> alt_rev += 1
        let mut read_n_alt_plus = seq[1350..1450].to_vec();
        read_n_alt_plus[(pos_n - 1351) as usize] = alt_n;
        let read_n_alt_csg = revcomp(&read_n_alt_plus);
        let out4 = align_single_read(&idx, &read_n_alt_csg, &acfg, &mut scratch);
        fdb.observe_single(&idx, &out4, &read_n_alt_csg, &mut acc);

        assert_eq!(acc.fp_counts[0].ref_fwd, 1);
        assert_eq!(acc.fp_counts[0].ref_rev, 0);
        assert_eq!(acc.fp_counts[0].alt_fwd, 0);
        assert_eq!(acc.fp_counts[0].alt_rev, 1);

        assert_eq!(acc.fp_counts[1].ref_fwd, 1);
        assert_eq!(acc.fp_counts[1].ref_rev, 0);
        assert_eq!(acc.fp_counts[1].alt_fwd, 0);
        assert_eq!(acc.fp_counts[1].alt_rev, 1);

        // 5. Overlapping PE pair on + strand both covering pos 250 -> must count ONLY ONCE!
        let r1 = seq[200..300].to_vec();
        let r2 = revcomp(&seq[210..310]);
        let pout = align_paired_reads(&idx, &r1, &r2, &acfg, &mut scratch);
        fdb.observe_paired(&idx, &pout, &r1, &r2, &mut acc);
        assert_eq!(
            acc.fp_counts[0].depth(),
            3,
            "overlapping PE mates must count site once per fragment"
        );

        // 6. Unmapped Mycoplasma read -> screened by companion DB microbial index
        let myco_read = &myco_genome[100..200];
        let uout = align_single_read(&idx, myco_read, &acfg, &mut scratch);
        assert!(matches!(uout, SingleAlignOutcome::Unmapped));
        fdb.observe_single(&idx, &uout, myco_read, &mut acc);
        assert_eq!(acc.microbial.unmapped_screened, 1);
        assert_eq!(acc.microbial.taxon_reads[0], 1);

        // 7. Built-in panel loads cleanly via OnceLock and QuantConfig::default() keeps it disabled for library callers
        assert!(!crate::io::QuantConfig::default().enable_builtin_qc);
        let bdb = ForensicDb::from_builtin(&idx);
        assert_eq!(bdb.num_fp_snps(), 2000);
        assert!(bdb.num_cell_lines() >= 1067);
        assert_eq!(bdb.num_microbial_taxa(), 14);
        assert_eq!(bdb.genes_with_fp_sites(), 0); // synthetic coordinates don't overlap GRCh38 FP SNPs
    }
}
