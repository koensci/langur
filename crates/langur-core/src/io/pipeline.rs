//! End-to-end deterministic `langur quant` sample pipeline and `--batch`
//! cohort runner (loads `.lidx` once via `mmap` across all samples).

use crate::align::adapter::{
    pack_non_homopolymer_12mer, probe_wave0_adapters_pe, probe_wave0_adapters_pe_slices,
    probe_wave0_adapters_se, probe_wave0_adapters_se_slices, select_consensus_12mer,
    AdapterProfile, MAX_WAVE0_ADAPTER_PROBE,
};
use crate::align::{
    align_paired_reads, align_single_read, AlignConfig, AlignScratch, PairedAlignOutcome,
    SingleAlignOutcome, StrandMode,
};
use crate::error::{Result, LangurError};
use crate::events::{stream_all_events_formatted, EventConfig};
use crate::index::MmapIndex;
use crate::io::fastq::{spawn_core_paired_fastq_reader, FastqBatchReader, FastqChunk};
use crate::io::writers::{
    format_sam_line, write_gene_tpm_gz_with_compression, write_isoform_tpm_gz_with_compression,
    write_jnc_gz_with_compression, write_map_gz_with_compression, write_sam_header,
    StreamingPsiGzWriter,
};
use crate::quant::bias::{BiasAccum, BiasModel};
use crate::quant::fld::{
    single_end_effective_length, FLD_EC_MAX_BIN, FLD_EC_NONE_BIN,
};
use crate::quant::shard::{ReadBiasObs, WeightedEcKey};
use crate::quant::{
    build_apa_index, compute_junction_complexity, compute_sample_qc_precomputed,
    quantify_all_apa, record_paired_apa, record_single_apa, route_multimappers_to_stage2_owned,
    sanitize_tsv_cell, write_apa_gz_with_compression, write_cohort_qc_tsv, ApaConfig,
    ApaHexamerStrand, ApaIndex, ApaQcSignal, CohortQcRow, ForensicDb, QuantShard, SampleCounts,
    SampleQcMetrics, VbemCcGraph, VbemConfig, WeightedEc, FORENSIC_QC_HEADERS, RESERVED_QC_HEADERS,
};
use flate2::Compression;
use genomics_anno::ann::MmapAnn;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use smallvec::SmallVec;
use std::collections::{BTreeMap, VecDeque};
use std::fs::File;
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{mpsc, Arc, Condvar, Mutex};
use std::time::{Duration, Instant};

#[derive(Clone, Debug)]
pub struct QuantConfig {
    pub r1: PathBuf,
    pub r2: Option<PathBuf>,
    /// When `true`, `r1` is an interleaved paired-end FASTQ/FASTA stream (R1/R2 alternating; `"-"` reads stdin).
    pub interleaved: bool,
    pub out_prefix: PathBuf,
    pub index_label: String,
    pub force_gz: bool,
    pub bias_correct: bool,
    pub emit_sam: bool,
    pub align: AlignConfig,
    pub vbem: VbemConfig,
    pub events: EventConfig,
    /// Optional PAS-anchored Alternative Polyadenylation (APA) quantification config.
    pub apa: ApaConfig,
    /// Number of reads (or read pairs) per sub-chunk processed in parallel (default `16384`).
    pub chunk_size: usize,
    /// Number of parallel chunks per deterministic merge wave (default `32`).
    pub chunks_per_wave: usize,
    /// RFC 1952 gzip compression level for `.psi.gz`, `.gene.tpm.gz`, `.isoform.tpm.gz`,
    /// `.jnc.gz`, `.map.gz`, and `.apa.gz` (`0..=9`; default `1` = `flate2::Compression::fast()`).
    /// Values `> 9` are clamped to `9`; `0` writes valid uncompressed RFC 1952 gzip blocks.
    pub gzip_level: u32,
    /// Optional companion annotation DB (`.gann` / `.lann` / `.sann`) enabling full forensic QC
    /// (cell-line authentication, reference-free contamination estimation, unmapped microbial/vector screening,
    /// RNA genetic sex QC, and `.fp_sites.tsv.gz`/`.qc.tsv` emission). Overrides `enable_builtin_qc`.
    pub db_path: Option<PathBuf>,
    /// Enable zero-download built-in GRCh38 DepMap (2,000 SNPs × 1,067 cell lines: 1,042 DepMap +
    /// 15 workhorse + 10 Ewing sarcoma lines) + lab *Mycoplasma*/viral/17-vector forensic QC when
    /// `db_path` is `None`.
    ///
    /// Defaults to `false` in [`QuantConfig::default`] so library callers (such as `loris`) never
    /// double-run forensic QC; enabled by default in the standalone `langur quant` CLI unless
    /// `--no-qc` is passed.
    pub enable_builtin_qc: bool,
}

impl Default for QuantConfig {
    fn default() -> Self {
        Self {
            r1: PathBuf::new(),
            r2: None,
            interleaved: false,
            out_prefix: PathBuf::from("./output"),
            index_label: String::from("graph.lidx"),
            force_gz: false,
            bias_correct: false,
            emit_sam: false,
            align: AlignConfig::default(),
            vbem: VbemConfig::default(),
            events: EventConfig::default(),
            apa: ApaConfig::default(),
            chunk_size: 16384,
            chunks_per_wave: 32,
            gzip_level: 1,
            db_path: None,
            enable_builtin_qc: false,
        }
    }
}

#[derive(Clone, Debug)]
pub struct QuantSummary {
    pub total_reads: u64,
    pub mapped_reads: u64,
    pub multimap_reads: u64,
    pub decoy_filtered_reads: u64,
    pub mean_read_len: f64,
    pub mean_frag_len: Option<f64>,
    pub num_events: usize,
    pub num_apa_genes: usize,
    pub num_vbem_components: usize,
    pub vbem_pass1_iters: usize,
    pub vbem_pass2_iters: usize,
    pub align_secs: f64,
    pub vbem_secs: f64,
    pub events_secs: f64,
    pub write_secs: f64,
    pub resolved_strand_mode: StrandMode,
    pub qc: SampleQcMetrics,
}

const AUTO_STRAND_MAX_PROBE_READS: usize = 50_000;

/// Deterministically resolve `StrandMode::Auto` from unique sense vs. antisense R1 counts.
#[inline]
fn classify_auto_strand(n_sense: u64, n_anti: u64) -> StrandMode {
    let tot = n_sense + n_anti;
    if tot < 20 {
        return StrandMode::Unstranded;
    }
    let frac = (n_sense as f64) / (tot as f64);
    if frac >= 0.85 {
        StrandMode::ForwardFR
    } else if frac <= 0.15 {
        StrandMode::ReverseRF
    } else {
        StrandMode::Unstranded
    }
}

fn probe_strand_paired_with_limit(
    idx: &MmapIndex,
    wave: &[(FastqChunk, FastqChunk)],
    cfg: &QuantConfig,
    max_probe_reads: usize,
) -> (StrandMode, u64, u64, Option<[u8; 12]>) {
    let mut probe_align = cfg.align.clone();
    probe_align.strand_mode = StrandMode::Unstranded;
    // Cap probe budget across chunks deterministically in wave order
    let mut budgets: Vec<usize> = Vec::with_capacity(wave.len());
    let mut rem = max_probe_reads;
    for (c1, _) in wave {
        let take = c1.len().min(rem);
        budgets.push(take);
        rem -= take;
    }
    let counts: Vec<(u64, u64)> = wave
        .par_iter()
        .zip(budgets.par_iter())
        .map_init(
            || AlignScratch::new(&probe_align),
            |scratch, ((c1, c2), &take)| {
                let mut ns = 0u64;
                let mut na = 0u64;
                for i in 0..take {
                    if let PairedAlignOutcome::Mapped(pairs) =
                        align_paired_reads(idx, c1.seq(i), c2.seq(i), &probe_align, scratch)
                    {
                        if pairs.len() == 1 {
                            let p = &pairs[0];
                            let r1_sense = if probe_align.pair_is_rc {
                                p.r1_is_5p
                            } else {
                                p.mate_5p.read_is_sense
                            };
                            if r1_sense {
                                ns += 1;
                            } else {
                                na += 1;
                            }
                        }
                    }
                }
                (ns, na)
            },
        )
        .collect();
    let (mut tot_s, mut tot_a) = (0u64, 0u64);
    for (s, a) in counts {
        tot_s += s;
        tot_a += a;
    }
    (classify_auto_strand(tot_s, tot_a), tot_s, tot_a, None)
}

fn probe_strand_single_with_limit(
    idx: &MmapIndex,
    wave: &[FastqChunk],
    cfg: &QuantConfig,
    max_probe_reads: usize,
) -> (StrandMode, u64, u64, Option<[u8; 12]>) {
    let mut probe_align = cfg.align.clone();
    probe_align.strand_mode = StrandMode::Unstranded;
    let harvest_clips = cfg.align.adapter_rescue && cfg.align.adapter_profile.detected_r1.is_none();
    let mut budgets: Vec<usize> = Vec::with_capacity(wave.len());
    let mut rem = max_probe_reads;
    for c in wave {
        let take = c.len().min(rem);
        budgets.push(take);
        rem -= take;
    }
    let counts: Vec<(u64, u64, u64, rustc_hash::FxHashMap<u32, u64>)> = wave
        .par_iter()
        .zip(budgets.par_iter())
        .map_init(
            || AlignScratch::new(&probe_align),
            |scratch, (c, &take)| {
                let mut ns = 0u64;
                let mut na = 0u64;
                let mut clip_kmers: rustc_hash::FxHashMap<u32, u64> =
                    rustc_hash::FxHashMap::default();
                for i in 0..take {
                    let seq = c.seq(i);
                    if let SingleAlignOutcome::Mapped(alns) =
                        align_single_read(idx, seq, &probe_align, scratch)
                    {
                        if alns.len() == 1 {
                            let a = &alns[0];
                            if a.read_is_sense {
                                ns += 1;
                            } else {
                                na += 1;
                            }
                            if harvest_clips {
                                let (raw_5p, raw_3p) = if a.read_is_sense {
                                    (a.soft_left, a.soft_right)
                                } else {
                                    (a.soft_right, a.soft_left)
                                };
                                if raw_5p <= 5 && raw_3p >= 12 && (raw_3p as usize) < seq.len() {
                                    let tail = &seq[seq.len() - (raw_3p as usize)..];
                                    if let Some(code) = pack_non_homopolymer_12mer(tail) {
                                        *clip_kmers.entry(code).or_insert(0) += 1;
                                    }
                                }
                            }
                        }
                    }
                }
                (ns, na, take as u64, clip_kmers)
            },
        )
        .collect();
    let (mut tot_s, mut tot_a, mut tot_probed) = (0u64, 0u64, 0u64);
    let mut merged_kmers: rustc_hash::FxHashMap<u32, u64> = rustc_hash::FxHashMap::default();
    for (s, a, n, km) in counts {
        tot_s += s;
        tot_a += a;
        tot_probed += n;
        for (k, v) in km {
            *merged_kmers.entry(k).or_insert(0) += v;
        }
    }
    let custom_se = if harvest_clips {
        select_consensus_12mer(&merged_kmers, tot_probed)
    } else {
        None
    };
    (classify_auto_strand(tot_s, tot_a), tot_s, tot_a, custom_se)
}

/// Deterministic Wave-0 strand and 3'-adapter/poly-G detection from in-memory paired-end slices
/// (avoids seeking/reopening streaming stdin pipes).
///
/// Matches `quantify_sample`'s Wave-0 detection:
/// - When `cfg.align.adapter_rescue` is enabled, runs `probe_wave0_adapters_pe_slices` capped at
///   `limit.min(MAX_WAVE0_ADAPTER_PROBE)` (preserving any pre-populated `detected_r1`/`detected_r2`).
/// - When `cfg.align.strand_mode == StrandMode::Auto`, probes up to `limit` pairs (expanding to
///   all supplied `pairs` if fewer than 20 uniquely mapped pairs are seen in `limit`).
/// - When `cfg.align.strand_mode != StrandMode::Auto`, preserves `cfg.align.strand_mode` without
///   re-aligning probe pairs.
pub fn probe_strand_and_adapters_paired_with_counts(
    idx: &MmapIndex,
    pairs: &[(&[u8], &[u8])],
    cfg: &QuantConfig,
    limit: usize,
) -> (StrandMode, AdapterProfile, Option<(u64, u64)>) {
    let mut profile = cfg.align.adapter_profile.clone();
    if cfg.align.adapter_rescue {
        let prev_r1 = profile.detected_r1;
        let prev_r2 = profile.detected_r2;
        let mut prof = probe_wave0_adapters_pe_slices(
            pairs,
            cfg.align.pair_is_rc,
            limit.min(MAX_WAVE0_ADAPTER_PROBE),
        );
        if prof.detected_r1.is_none() {
            prof.detected_r1 = prev_r1;
        }
        if prof.detected_r2.is_none() {
            prof.detected_r2 = prev_r2;
        }
        profile = prof;
    }

    if cfg.align.strand_mode != StrandMode::Auto {
        return (cfg.align.strand_mode, profile, None);
    }

    let mut probe_align = cfg.align.clone();
    probe_align.strand_mode = StrandMode::Unstranded;
    probe_align.adapter_profile = profile.clone();

    let run_probe = |slice: &[(&[u8], &[u8])]| -> (u64, u64) {
        let partials: Vec<(u64, u64)> = slice
            .par_chunks(1024)
            .map_init(
                || AlignScratch::new(&probe_align),
                |scratch, chunk| {
                    let mut ns = 0u64;
                    let mut na = 0u64;
                    for &(s1, s2) in chunk {
                        if let PairedAlignOutcome::Mapped(alns) =
                            align_paired_reads(idx, s1, s2, &probe_align, scratch)
                        {
                            if alns.len() == 1 {
                                let p = &alns[0];
                                let r1_sense = if probe_align.pair_is_rc {
                                    p.r1_is_5p
                                } else {
                                    p.mate_5p.read_is_sense
                                };
                                if r1_sense {
                                    ns += 1;
                                } else {
                                    na += 1;
                                }
                            }
                        }
                    }
                    (ns, na)
                },
            )
            .collect();
        let (mut s, mut a) = (0u64, 0u64);
        for (ps, pa) in partials {
            s += ps;
            a += pa;
        }
        (s, a)
    };

    let cap = pairs.len().min(limit);
    let (mut ns, mut na) = run_probe(&pairs[..cap]);
    if ns + na < 20 && cap < pairs.len() {
        let (extra_s, extra_a) = run_probe(&pairs[cap..]);
        ns += extra_s;
        na += extra_a;
    }
    (classify_auto_strand(ns, na), profile, Some((ns, na)))
}

/// Convenience wrapper around [`probe_strand_and_adapters_paired_with_counts`] returning
/// `(StrandMode, AdapterProfile)`.
pub fn probe_strand_and_adapters_paired(
    idx: &MmapIndex,
    pairs: &[(&[u8], &[u8])],
    cfg: &QuantConfig,
    limit: usize,
) -> (StrandMode, AdapterProfile) {
    let (mode, prof, _) = probe_strand_and_adapters_paired_with_counts(idx, pairs, cfg, limit);
    (mode, prof)
}

/// Deterministic Wave-0 strand and 3'-adapter/poly-G detection from in-memory single-end slices.
pub fn probe_strand_and_adapters_single_with_counts(
    idx: &MmapIndex,
    seqs: &[&[u8]],
    cfg: &QuantConfig,
    limit: usize,
) -> (StrandMode, AdapterProfile, Option<(u64, u64)>) {
    let mut profile = cfg.align.adapter_profile.clone();
    if cfg.align.adapter_rescue {
        let prev_r1 = profile.detected_r1;
        let mut prof =
            probe_wave0_adapters_se_slices(seqs, prev_r1, limit.min(MAX_WAVE0_ADAPTER_PROBE));
        if prof.detected_r1.is_none() {
            prof.detected_r1 = prev_r1;
        }
        profile = prof;
    }

    if cfg.align.strand_mode != StrandMode::Auto {
        return (cfg.align.strand_mode, profile, None);
    }

    let mut probe_align = cfg.align.clone();
    probe_align.strand_mode = StrandMode::Unstranded;
    probe_align.adapter_profile = profile.clone();
    let harvest_clips = cfg.align.adapter_rescue && profile.detected_r1.is_none();

    let run_probe = |slice: &[&[u8]]| -> (u64, u64, u64, FxHashMap<u32, u64>) {
        let partials: Vec<(u64, u64, u64, FxHashMap<u32, u64>)> = slice
            .par_chunks(1024)
            .map_init(
                || AlignScratch::new(&probe_align),
                |scratch, chunk| {
                    let mut ns = 0u64;
                    let mut na = 0u64;
                    let mut clip_kmers: FxHashMap<u32, u64> = FxHashMap::default();
                    for &seq in chunk {
                        if let SingleAlignOutcome::Mapped(alns) =
                            align_single_read(idx, seq, &probe_align, scratch)
                        {
                            if alns.len() == 1 {
                                let a = &alns[0];
                                if a.read_is_sense {
                                    ns += 1;
                                } else {
                                    na += 1;
                                }
                                if harvest_clips {
                                    let (raw_5p, raw_3p) = if a.read_is_sense {
                                        (a.soft_left, a.soft_right)
                                    } else {
                                        (a.soft_right, a.soft_left)
                                    };
                                    if raw_5p <= 5
                                        && raw_3p >= 12
                                        && (raw_3p as usize) < seq.len()
                                    {
                                        let tail = &seq[seq.len() - (raw_3p as usize)..];
                                        if let Some(code) = pack_non_homopolymer_12mer(tail) {
                                            *clip_kmers.entry(code).or_insert(0) += 1;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    (ns, na, chunk.len() as u64, clip_kmers)
                },
            )
            .collect();
        let (mut tot_s, mut tot_a, mut tot_n) = (0u64, 0u64, 0u64);
        let mut merged_kmers: FxHashMap<u32, u64> = FxHashMap::default();
        for (s, a, n, km) in partials {
            tot_s += s;
            tot_a += a;
            tot_n += n;
            for (k, v) in km {
                *merged_kmers.entry(k).or_insert(0) += v;
            }
        }
        (tot_s, tot_a, tot_n, merged_kmers)
    };

    let cap = seqs.len().min(limit);
    let (mut ns, mut na, mut tot_n, mut kmers) = run_probe(&seqs[..cap]);
    if ns + na < 20 && cap < seqs.len() {
        let (es, ea, en, ekm) = run_probe(&seqs[cap..]);
        ns += es;
        na += ea;
        tot_n += en;
        for (k, v) in ekm {
            *kmers.entry(k).or_insert(0) += v;
        }
    }
    if harvest_clips {
        if let Some(kmer) = select_consensus_12mer(&kmers, tot_n) {
            profile = probe_wave0_adapters_se_slices(
                seqs,
                Some(kmer),
                limit.min(MAX_WAVE0_ADAPTER_PROBE),
            );
        }
    }
    (classify_auto_strand(ns, na), profile, Some((ns, na)))
}

/// Convenience wrapper around [`probe_strand_and_adapters_single_with_counts`] returning
/// `(StrandMode, AdapterProfile)`.
pub fn probe_strand_and_adapters_single(
    idx: &MmapIndex,
    seqs: &[&[u8]],
    cfg: &QuantConfig,
    limit: usize,
) -> (StrandMode, AdapterProfile) {
    let (mode, prof, _) = probe_strand_and_adapters_single_with_counts(idx, seqs, cfg, limit);
    (mode, prof)
}

type ShardResult = (QuantShard, Vec<String>);
type MergerOut = Result<(SampleCounts, Option<std::io::BufWriter<std::io::Stdout>>)>;

struct WavePermit(Arc<InFlightGate>);

impl Drop for WavePermit {
    fn drop(&mut self) {
        self.0.release();
    }
}

struct MergedWaveMsg {
    wave_id: usize,
    shard: QuantShard,
    sam_lines: Vec<String>,
    collapse_pw: Option<Arc<Vec<f64>>>,
    _wave_permit: Option<WavePermit>,
}

enum TreeAction {
    Stored,
    Merge {
        lvl: usize,
        parent_idx: usize,
        left: Box<ShardResult>,
        right: Box<ShardResult>,
    },
    WaveDone(Box<ShardResult>),
}

/// Incremental deterministic left-aligned binary-tree reducer matching `reduce_wave_shards`
/// (`(0+1), (2+3), ...` pairwise at each level, promoting any odd rightmost orphan unchanged)
/// regardless of chunk completion order or when `seal(m)` is called.
struct WaveTree {
    levels: Vec<Vec<Option<ShardResult>>>,
    final_count: Option<usize>,
}

impl WaveTree {
    fn new(max_slots: usize) -> Self {
        let cap = max_slots.max(1);
        let mut levels = Vec::new();
        let mut n = cap;
        loop {
            let mut row = Vec::with_capacity(n);
            row.resize_with(n, || None);
            levels.push(row);
            if n == 1 {
                break;
            }
            n = n.div_ceil(2);
        }
        Self {
            levels,
            final_count: None,
        }
    }

    #[inline]
    fn count_at_level(m: usize, lvl: usize) -> usize {
        let mut c = m;
        for _ in 0..lvl {
            c = c.div_ceil(2);
        }
        c
    }

    fn insert(&mut self, mut lvl: usize, mut idx: usize, val: ShardResult) -> TreeAction {
        loop {
            if let Some(m) = self.final_count {
                let c = Self::count_at_level(m, lvl);
                if c == 1 {
                    debug_assert_eq!(idx, 0);
                    return TreeAction::WaveDone(Box::new(val));
                }
                if c % 2 == 1 && idx == c - 1 {
                    lvl += 1;
                    idx /= 2;
                    continue;
                }
            } else {
                let sib = idx ^ 1;
                if sib >= self.levels[lvl].len() {
                    self.levels[lvl][idx] = Some(val);
                    return TreeAction::Stored;
                }
            }
            let sib = idx ^ 1;
            if let Some(other) = self.levels[lvl][sib].take() {
                let (left, right) = if idx.is_multiple_of(2) {
                    (val, other)
                } else {
                    (other, val)
                };
                return TreeAction::Merge {
                    lvl: lvl + 1,
                    parent_idx: idx / 2,
                    left: Box::new(left),
                    right: Box::new(right),
                };
            }
            self.levels[lvl][idx] = Some(val);
            return TreeAction::Stored;
        }
    }

    fn seal(&mut self, m: usize) -> SmallVec<[TreeAction; 4]> {
        debug_assert!(m >= 1 && m <= self.levels[0].len());
        self.final_count = Some(m);
        let mut actions = SmallVec::new();
        let mut lvl = 0usize;
        let mut c = m;
        loop {
            if c == 1 {
                if let Some(root) = self.levels[lvl][0].take() {
                    actions.push(TreeAction::WaveDone(Box::new(root)));
                }
                break;
            }
            if c % 2 == 1 {
                let last = c - 1;
                if let Some(orphan) = self.levels[lvl][last].take() {
                    let act = self.insert(lvl + 1, last / 2, orphan);
                    if !matches!(act, TreeAction::Stored) {
                        actions.push(act);
                    }
                }
            }
            c = c.div_ceil(2);
            lvl += 1;
        }
        actions
    }
}

/// Exact integer accumulator for Wave-0 5'-hexamer primer weights so Wave 1..N alignment
/// can unlock the moment Wave 0's chunks finish aligning, without waiting for Wave 0's
/// HashMap binary-tree reduction or `collapse_wave0_hexamers`.
struct PrimerWaveState {
    aligned_count: usize,
    sealed_count: Option<usize>,
    accum: BiasAccum,
    result: Option<Option<Arc<Vec<f64>>>>,
    aborted: bool,
}

impl PrimerWaveState {
    fn new() -> Self {
        Self {
            aligned_count: 0,
            sealed_count: None,
            accum: BiasAccum::default(),
            result: None,
            aborted: false,
        }
    }

    fn abort(&mut self) {
        self.aborted = true;
    }

    fn record_chunk(&mut self, bias: &BiasAccum) -> bool {
        if !bias.primer_fore.is_empty() {
            for (a, &b) in self
                .accum
                .primer_fore
                .iter_mut()
                .zip(bias.primer_fore.iter())
            {
                *a += b;
            }
            for (a, &b) in self
                .accum
                .primer_back
                .iter_mut()
                .zip(bias.primer_back.iter())
            {
                *a += b;
            }
        }
        self.aligned_count += 1;
        self.try_finalize()
    }

    fn seal(&mut self, m: usize) -> bool {
        self.sealed_count = Some(m);
        self.try_finalize()
    }

    fn try_finalize(&mut self) -> bool {
        if self.result.is_none() && self.sealed_count == Some(self.aligned_count) {
            let pw = if self.accum.has_primer_obs() {
                Some(Arc::new(self.accum.finalize_primer().primer_weight))
            } else {
                None
            };
            self.result = Some(pw);
            return true;
        }
        false
    }
}

struct WaveContext {
    wave_id: usize,
    tree: Mutex<WaveTree>,
    primer: Option<(Mutex<PrimerWaveState>, Condvar)>,
    permit: Mutex<Option<WavePermit>>,
}

struct InFlightGate {
    count: Mutex<usize>,
    cv: Condvar,
    limit: usize,
    aborted: AtomicBool,
}

impl InFlightGate {
    fn new(limit: usize) -> Self {
        Self {
            count: Mutex::new(0),
            cv: Condvar::new(),
            limit: limit.max(1),
            aborted: AtomicBool::new(false),
        }
    }

    /// Acquire one permit; returns `false` without acquiring if aborted (e.g. merger exited or worker panicked).
    fn acquire(&self, in_rayon_pool: bool) -> bool {
        let mut g = self.count.lock().unwrap_or_else(|e| e.into_inner());
        while *g >= self.limit && !self.aborted.load(Ordering::Acquire) {
            if in_rayon_pool {
                drop(g);
                if rayon::yield_now() != Some(rayon::Yield::Executed) {
                    let g2 = self.count.lock().unwrap_or_else(|e| e.into_inner());
                    if *g2 >= self.limit && !self.aborted.load(Ordering::Acquire) {
                        let (g3, _) = self
                            .cv
                            .wait_timeout(g2, Duration::from_micros(100))
                            .unwrap_or_else(|e| e.into_inner());
                        g = g3;
                    } else {
                        g = g2;
                    }
                } else {
                    g = self.count.lock().unwrap_or_else(|e| e.into_inner());
                }
            } else {
                g = self.cv.wait(g).unwrap_or_else(|e| e.into_inner());
            }
        }
        if self.aborted.load(Ordering::Acquire) {
            return false;
        }
        *g += 1;
        true
    }

    fn release(&self) {
        let mut g = self.count.lock().unwrap_or_else(|e| e.into_inner());
        *g = g.saturating_sub(1);
        self.cv.notify_one();
    }

    fn abort(&self) {
        let _g = self.count.lock().unwrap_or_else(|e| e.into_inner());
        self.aborted.store(true, Ordering::Release);
        self.cv.notify_all();
    }
}

struct ChunkTaskGuard<'a> {
    gate: &'a InFlightGate,
    wave_gate: &'a InFlightGate,
    wctx: &'a WaveContext,
    panicked: &'a AtomicBool,
    released: bool,
}

impl ChunkTaskGuard<'_> {
    fn release_gate(&mut self) {
        if !self.released {
            self.released = true;
            self.gate.release();
        }
    }
}

impl Drop for ChunkTaskGuard<'_> {
    fn drop(&mut self) {
        if !self.released {
            self.released = true;
            self.gate.release();
        }
        if std::thread::panicking() {
            self.panicked.store(true, Ordering::Release);
            self.gate.abort();
            self.wave_gate.abort();
            if let Some((ref pm, ref pcv)) = self.wctx.primer {
                pm.lock().unwrap_or_else(|e| e.into_inner()).abort();
                pcv.notify_all();
            }
        }
    }
}

fn wait_primer_ready(
    pm: &Mutex<PrimerWaveState>,
    pcv: &Condvar,
    in_rayon_pool: bool,
) -> Option<Arc<Vec<f64>>> {
    let mut g = pm.lock().unwrap_or_else(|e| e.into_inner());
    while g.result.is_none() && !g.aborted {
        if in_rayon_pool {
            drop(g);
            if rayon::yield_now() != Some(rayon::Yield::Executed) {
                let g2 = pm.lock().unwrap_or_else(|e| e.into_inner());
                if g2.result.is_none() && !g2.aborted {
                    let (g3, _) = pcv
                        .wait_timeout(g2, Duration::from_micros(100))
                        .unwrap_or_else(|e| e.into_inner());
                    g = g3;
                } else {
                    g = g2;
                }
            } else {
                g = pm.lock().unwrap_or_else(|e| e.into_inner());
            }
        } else {
            g = pcv.wait(g).unwrap_or_else(|e| e.into_inner());
        }
    }
    if g.aborted {
        return None;
    }
    g.result.clone().flatten()
}

fn complete_tree_action(
    wave_ctx: &WaveContext,
    mut action: TreeAction,
    tx_merge: &mpsc::Sender<MergedWaveMsg>,
    merge_closed: &AtomicBool,
) {
    loop {
        match action {
            TreeAction::Stored => break,
            TreeAction::Merge {
                lvl,
                parent_idx,
                mut left,
                right,
            } => {
                let (b_sh, b_sam) = *right;
                left.0.merge_from(b_sh);
                if !b_sam.is_empty() {
                    left.1.extend(b_sam);
                }
                action = wave_ctx.tree.lock().unwrap().insert(lvl, parent_idx, *left);
            }
            TreeAction::WaveDone(root) => {
                let (shard, sam_lines) = *root;
                let collapse_pw = wave_ctx
                    .primer
                    .as_ref()
                    .and_then(|(m, _)| m.lock().unwrap().result.clone().flatten());
                let wave_permit = wave_ctx.permit.lock().unwrap().take();
                if tx_merge
                    .send(MergedWaveMsg {
                        wave_id: wave_ctx.wave_id,
                        shard,
                        sam_lines,
                        collapse_pw,
                        _wave_permit: wave_permit,
                    })
                    .is_err()
                {
                    merge_closed.store(true, Ordering::Relaxed);
                }
                break;
            }
        }
    }
}

fn spawn_merger_thread(
    mut init_sc: SampleCounts,
    mut stdout_handle: Option<std::io::BufWriter<std::io::Stdout>>,
    rx_merge: mpsc::Receiver<MergedWaveMsg>,
    wave_gate: Arc<InFlightGate>,
) -> std::thread::JoinHandle<MergerOut> {
    std::thread::spawn(move || -> MergerOut {
        struct MergerAbortOnDrop(Arc<InFlightGate>);
        impl Drop for MergerAbortOnDrop {
            fn drop(&mut self) {
                self.0.abort();
            }
        }
        let _abort_on_exit = MergerAbortOnDrop(wave_gate);
        let mut pending: BTreeMap<usize, MergedWaveMsg> = BTreeMap::new();
        let mut next_wave_id = 0usize;
        for msg in rx_merge {
            pending.insert(msg.wave_id, msg);
            while let Some(mut ready) = pending.remove(&next_wave_id) {
                if let Some(ref pw) = ready.collapse_pw {
                    ready.shard.collapse_wave0_hexamers(pw);
                }
                init_sc.merge_shard(ready.shard);
                if let Some(ref mut out) = stdout_handle {
                    for line in ready.sam_lines {
                        out.write_all(line.as_bytes())?;
                    }
                }
                // Dropping `_wave_permit` here releases the wave slot, unblocking the next wave.
                drop(ready._wave_permit);
                next_wave_id += 1;
            }
        }
        Ok((init_sc, stdout_handle))
    })
}

fn spawn_fastq_reader(
    path: PathBuf,
    force_gz: bool,
    emit_sam: bool,
    chunk_size: usize,
    tx_chunk: mpsc::SyncSender<Result<FastqChunk>>,
    rx_free: mpsc::Receiver<FastqChunk>,
) -> std::thread::JoinHandle<()> {
    std::thread::spawn(move || {
        let mut reader = match FastqBatchReader::open(&path, force_gz, emit_sam) {
            Ok(r) => r,
            Err(e) => {
                let _ = tx_chunk.send(Err(e));
                return;
            }
        };
        loop {
            let mut chunk = rx_free
                .try_recv()
                .unwrap_or_else(|_| FastqChunk::with_capacity(chunk_size, emit_sam));
            match reader.fill_chunk(&mut chunk, chunk_size) {
                Ok(()) if chunk.is_empty() => break,
                Ok(()) => {
                    if tx_chunk.send(Ok(chunk)).is_err() {
                        break;
                    }
                }
                Err(e) => {
                    let _ = tx_chunk.send(Err(e));
                    break;
                }
            }
        }
    })
}

fn spawn_interleaved_fastq_reader(
    path: PathBuf,
    force_gz: bool,
    emit_sam: bool,
    chunk_size: usize,
    tx_pair: mpsc::SyncSender<Result<(FastqChunk, FastqChunk)>>,
    rx_free1: mpsc::Receiver<FastqChunk>,
    rx_free2: mpsc::Receiver<FastqChunk>,
) -> std::thread::JoinHandle<()> {
    std::thread::spawn(move || {
        let mut reader = match FastqBatchReader::open(&path, force_gz, emit_sam) {
            Ok(r) => r,
            Err(e) => {
                let _ = tx_pair.send(Err(e));
                return;
            }
        };
        loop {
            let mut c1 = rx_free1
                .try_recv()
                .unwrap_or_else(|_| FastqChunk::with_capacity(chunk_size, emit_sam));
            let mut c2 = rx_free2
                .try_recv()
                .unwrap_or_else(|_| FastqChunk::with_capacity(chunk_size, emit_sam));
            match reader.fill_paired_interleaved_chunks(&mut c1, &mut c2, chunk_size) {
                Ok(()) if c1.is_empty() => break,
                Ok(()) => {
                    if tx_pair.send(Ok((c1, c2))).is_err() {
                        break;
                    }
                }
                Err(e) => {
                    let _ = tx_pair.send(Err(e));
                    break;
                }
            }
        }
    })
}

struct StreamState<'a> {
    active_cfg: &'a mut QuantConfig,
    strand_resolved: &'a mut bool,
    strand_probe_counts: &'a mut Option<(u64, u64)>,
    locked_primer: &'a mut Option<Arc<Vec<f64>>>,
    chunks_per_wave: usize,
    n_threads: usize,
    max_in_flight: usize,
    is_paired: bool,
}

#[allow(clippy::too_many_arguments)]
fn stream_chunks_into_merger<T, FNext, FLen, FAdap, FProbe, FProc, FRec>(
    state: &mut StreamState<'_>,
    tx_merge: &mpsc::Sender<MergedWaveMsg>,
    wave_gate: &Arc<InFlightGate>,
    mut next_chunk: FNext,
    chunk_len: FLen,
    probe_adapters: FAdap,
    probe_strand: FProbe,
    process_chunk: FProc,
    recycle_chunk: FRec,
) -> Option<LangurError>
where
    T: Send,
    FNext: FnMut() -> Option<Result<T>>,
    FLen: Fn(&T) -> usize,
    FAdap: Fn(&[T], &QuantConfig, Option<[u8; 12]>, usize) -> AdapterProfile,
    FProbe: Fn(&[T], &QuantConfig, usize) -> (StrandMode, u64, u64, Option<[u8; 12]>),
    FProc: Fn(&T, &QuantConfig, Option<&[f64]>, &mut AlignScratch) -> ShardResult + Sync,
    FRec: Fn(T) + Sync,
{
    let chunks_per_wave = state.chunks_per_wave;
    let mut initial_buf: Vec<T> = Vec::new();
    let mut initial_eof = false;

    let need_strand_probe = !*state.strand_resolved;
    let need_adapter_probe = state.active_cfg.align.adapter_rescue;
    if need_strand_probe || need_adapter_probe {
        let probe_cap = AUTO_STRAND_MAX_PROBE_READS.max(MAX_WAVE0_ADAPTER_PROBE);
        let mut probed_reads = 0usize;
        while initial_buf.len() < chunks_per_wave && probed_reads < probe_cap {
            match next_chunk() {
                Some(Ok(item)) => {
                    probed_reads += chunk_len(&item);
                    initial_buf.push(item);
                }
                Some(Err(e)) => {
                    for item in initial_buf {
                        recycle_chunk(item);
                    }
                    return Some(e);
                }
                None => {
                    initial_eof = true;
                    break;
                }
            }
        }
        if initial_buf.is_empty() {
            return None;
        }
        if need_adapter_probe {
            let prev_r1 = state.active_cfg.align.adapter_profile.detected_r1;
            let prev_r2 = state.active_cfg.align.adapter_profile.detected_r2;
            let mut prof =
                probe_adapters(&initial_buf, state.active_cfg, prev_r1, MAX_WAVE0_ADAPTER_PROBE);
            if prof.detected_r1.is_none() {
                prof.detected_r1 = prev_r1;
            }
            if prof.detected_r2.is_none() {
                prof.detected_r2 = prev_r2;
            }
            state.active_cfg.align.adapter_profile = prof;
        }
        if need_strand_probe {
            let (mut detected, mut ns, mut na, mut custom_se) =
                probe_strand(&initial_buf, state.active_cfg, AUTO_STRAND_MAX_PROBE_READS);
            if ns + na < 20 {
                while !initial_eof && initial_buf.len() < chunks_per_wave {
                    match next_chunk() {
                        Some(Ok(item)) => initial_buf.push(item),
                        Some(Err(e)) => {
                            for item in initial_buf {
                                recycle_chunk(item);
                            }
                            return Some(e);
                        }
                        None => {
                            initial_eof = true;
                            break;
                        }
                    }
                }
                let (d_full, ns_full, na_full, c_full) =
                    probe_strand(&initial_buf, state.active_cfg, usize::MAX);
                detected = d_full;
                ns = ns_full;
                na = na_full;
                if custom_se.is_none() {
                    custom_se = c_full;
                }
            }
            if need_adapter_probe
                && state.active_cfg.align.adapter_profile.detected_r1.is_none()
            {
                if let Some(kmer) = custom_se {
                    state.active_cfg.align.adapter_profile = probe_adapters(
                        &initial_buf,
                        state.active_cfg,
                        Some(kmer),
                        MAX_WAVE0_ADAPTER_PROBE,
                    );
                }
            }
            let tot = ns + na;
            *state.strand_probe_counts = Some((ns, na));
            state.active_cfg.align.strand_mode = if tot >= 20 {
                detected
            } else {
                StrandMode::Unstranded
            };
            *state.strand_resolved = true;
            let noun = if state.is_paired {
                "R1 sense over"
            } else {
                "sense over"
            };
            let unit = if state.is_paired { "pairs" } else { "reads" };
            if tot >= 20 {
                let pct = (ns as f64 / tot as f64) * 100.0;
                eprintln!(
                    "langur quant: --stranded auto detected {} ({pct:.1}% {noun} {tot} unique probe {unit})",
                    detected.as_str()
                );
            } else {
                eprintln!(
                    "langur quant: --stranded auto found only {tot} unique probe {unit} in Wave 0; locking unstranded"
                );
            }
        }
        if need_adapter_probe && state.active_cfg.align.adapter_profile.has_notable_signal() {
            let prof = &state.active_cfg.align.adapter_profile;
            let unit = if state.is_paired { "pairs" } else { "reads" };
            let adap_pct = prof.adapter_pct().unwrap_or(0.0);
            let polyg_pct = prof.polyg_pct().unwrap_or(0.0);
            let mut extra = String::new();
            if let Some(ref r1) = prof.detected_r1 {
                extra.push_str(&format!(" R1={}", AdapterProfile::format_12mer(r1)));
            }
            if let Some(ref r2) = prof.detected_r2 {
                extra.push_str(&format!(" R2={}", AdapterProfile::format_12mer(r2)));
            }
            eprintln!(
                "langur quant: Wave-0 QC detected 3' adapter={adap_pct:.2}%, poly-G={polyg_pct:.2}% ({} probe {unit}{extra}; deferred rescue active, disable with --no-adapter-rescue)",
                prof.probe_reads
            );
        }
    }

    let mut queued: VecDeque<T> = VecDeque::from(initial_buf);
    let mut eof = initial_eof;
    let mut pull = || -> Option<Result<T>> {
        if let Some(item) = queued.pop_front() {
            return Some(Ok(item));
        }
        if eof {
            return None;
        }
        match next_chunk() {
            Some(res) => Some(res),
            None => {
                eof = true;
                None
            }
        }
    };

    let wave_cfg: &QuantConfig = state.active_cfg;

    if state.n_threads <= 1 {
        let mut scratch = AlignScratch::new(&wave_cfg.align);
        let mut wave_id = 0usize;
        loop {
            let mut tree = WaveTree::new(chunks_per_wave);
            let mut wave_count = 0usize;
            let mut hit_eof = false;
            let need_primer = wave_cfg.bias_correct && state.locked_primer.is_none();
            let mut primer_accum = if need_primer {
                Some(BiasAccum::default())
            } else {
                None
            };
            for slot in 0..chunks_per_wave {
                let item = match pull() {
                    Some(Ok(it)) => it,
                    Some(Err(e)) => return Some(e),
                    None => {
                        hit_eof = true;
                        break;
                    }
                };
                let pw_slice = state.locked_primer.as_deref().map(|v| v.as_slice());
                let res = process_chunk(&item, wave_cfg, pw_slice, &mut scratch);
                recycle_chunk(item);
                if let Some(ref mut pa) = primer_accum {
                    if !res.0.bias.primer_fore.is_empty() {
                        for (a, &b) in pa.primer_fore.iter_mut().zip(res.0.bias.primer_fore.iter()) {
                            *a += b;
                        }
                        for (a, &b) in pa.primer_back.iter_mut().zip(res.0.bias.primer_back.iter()) {
                            *a += b;
                        }
                    }
                }
                wave_count += 1;
                let mut act = tree.insert(0, slot, res);
                while let TreeAction::Merge {
                    lvl,
                    parent_idx,
                    mut left,
                    right,
                } = act
                {
                    let (b_sh, b_sam) = *right;
                    left.0.merge_from(b_sh);
                    if !b_sam.is_empty() {
                        left.1.extend(b_sam);
                    }
                    act = tree.insert(lvl, parent_idx, *left);
                }
            }
            if wave_count == 0 {
                break;
            }
            let collapse_pw = if let Some(pa) = primer_accum {
                if pa.has_primer_obs() {
                    let pw = Arc::new(pa.finalize_primer().primer_weight);
                    *state.locked_primer = Some(Arc::clone(&pw));
                    Some(pw)
                } else {
                    None
                }
            } else {
                None
            };
            let mut wave_done: Option<ShardResult> = None;
            for mut act in tree.seal(wave_count) {
                loop {
                    match act {
                        TreeAction::Stored => break,
                        TreeAction::Merge {
                            lvl,
                            parent_idx,
                            mut left,
                            right,
                        } => {
                            let (b_sh, b_sam) = *right;
                            left.0.merge_from(b_sh);
                            if !b_sam.is_empty() {
                                left.1.extend(b_sam);
                            }
                            act = tree.insert(lvl, parent_idx, *left);
                        }
                        TreeAction::WaveDone(root) => {
                            wave_done = Some(*root);
                            break;
                        }
                    }
                }
            }
            if let Some((shard, sam_lines)) = wave_done {
                if !wave_gate.acquire(false) {
                    break;
                }
                let permit = WavePermit(Arc::clone(wave_gate));
                if tx_merge
                    .send(MergedWaveMsg {
                        wave_id,
                        shard,
                        sam_lines,
                        collapse_pw,
                        _wave_permit: Some(permit),
                    })
                    .is_err()
                {
                    break;
                }
            }
            wave_id += 1;
            if hit_eof {
                break;
            }
        }
        return None;
    }

    let scratch_pool: Mutex<Vec<AlignScratch>> = Mutex::new(Vec::with_capacity(state.n_threads));
    let gate = InFlightGate::new(state.max_in_flight);
    let in_rayon_pool = rayon::current_thread_index().is_some();
    let merge_closed = AtomicBool::new(false);
    let worker_panicked = AtomicBool::new(false);
    let mut wave_err: Option<LangurError> = None;

    let scratch_pool_ref = &scratch_pool;
    let gate_ref = &gate;
    let wave_gate_ref = wave_gate.as_ref();
    let merge_closed_ref = &merge_closed;
    let worker_panicked_ref = &worker_panicked;
    let process_ref = &process_chunk;
    let recycle_ref = &recycle_chunk;

    rayon::in_place_scope(|s| {
        let mut wave_id = 0usize;
        loop {
            if merge_closed_ref.load(Ordering::Relaxed)
                || worker_panicked_ref.load(Ordering::Acquire)
            {
                break;
            }
            let need_primer = wave_cfg.bias_correct && state.locked_primer.is_none();
            let mut wave_ctx: Option<Arc<WaveContext>> = None;
            let mut wave_count = 0usize;
            let mut hit_eof = false;

            for slot in 0..chunks_per_wave {
                if merge_closed_ref.load(Ordering::Relaxed)
                    || worker_panicked_ref.load(Ordering::Acquire)
                {
                    break;
                }
                let item = match pull() {
                    Some(Ok(it)) => it,
                    Some(Err(e)) => {
                        wave_err = Some(e);
                        break;
                    }
                    None => {
                        hit_eof = true;
                        break;
                    }
                };
                if wave_ctx.is_none() {
                    if !wave_gate_ref.acquire(in_rayon_pool) {
                        recycle_ref(item);
                        merge_closed_ref.store(true, Ordering::Relaxed);
                        break;
                    }
                    wave_ctx = Some(Arc::new(WaveContext {
                        wave_id,
                        tree: Mutex::new(WaveTree::new(chunks_per_wave)),
                        primer: if need_primer {
                            Some((Mutex::new(PrimerWaveState::new()), Condvar::new()))
                        } else {
                            None
                        },
                        permit: Mutex::new(Some(WavePermit(Arc::clone(wave_gate)))),
                    }));
                }
                let wctx = wave_ctx.as_ref().unwrap();
                if !gate_ref.acquire(in_rayon_pool) {
                    recycle_ref(item);
                    break;
                }
                if merge_closed_ref.load(Ordering::Relaxed)
                    || worker_panicked_ref.load(Ordering::Acquire)
                {
                    recycle_ref(item);
                    gate_ref.release();
                    break;
                }
                let wctx_task = Arc::clone(wctx);
                let pw_task = state.locked_primer.clone();
                let tx_m = tx_merge.clone();
                s.spawn(move |_| {
                    let mut guard = ChunkTaskGuard {
                        gate: gate_ref,
                        wave_gate: wave_gate_ref,
                        wctx: &wctx_task,
                        panicked: worker_panicked_ref,
                        released: false,
                    };
                    let mut scratch = scratch_pool_ref
                        .lock()
                        .unwrap()
                        .pop()
                        .unwrap_or_else(|| AlignScratch::new(&wave_cfg.align));
                    let res = process_ref(
                        &item,
                        wave_cfg,
                        pw_task.as_deref().map(|v| v.as_slice()),
                        &mut scratch,
                    );
                    scratch_pool_ref.lock().unwrap().push(scratch);
                    recycle_ref(item);

                    if let Some((ref pm, ref pcv)) = wctx_task.primer {
                        let finalized = pm.lock().unwrap().record_chunk(&res.0.bias);
                        if finalized {
                            pcv.notify_all();
                        }
                    }
                    let action = wctx_task.tree.lock().unwrap().insert(0, slot, res);
                    complete_tree_action(&wctx_task, action, &tx_m, merge_closed_ref);
                    guard.release_gate();
                });
                wave_count += 1;
            }

            if wave_err.is_some()
                || merge_closed_ref.load(Ordering::Relaxed)
                || worker_panicked_ref.load(Ordering::Acquire)
            {
                break;
            }
            let Some(wctx) = wave_ctx else {
                break;
            };
            debug_assert!(wave_count > 0);

            if let Some((ref pm, ref pcv)) = wctx.primer {
                let finalized = pm
                    .lock()
                    .unwrap_or_else(|e| e.into_inner())
                    .seal(wave_count);
                if finalized {
                    pcv.notify_all();
                }
            }
            if worker_panicked_ref.load(Ordering::Acquire) {
                break;
            }
            let actions = wctx
                .tree
                .lock()
                .unwrap_or_else(|e| e.into_inner())
                .seal(wave_count);
            for action in actions {
                match action {
                    TreeAction::WaveDone(root) => {
                        let (shard, sam_lines) = *root;
                        let collapse_pw = wctx.primer.as_ref().and_then(|(m, _)| {
                            m.lock()
                                .unwrap_or_else(|e| e.into_inner())
                                .result
                                .clone()
                                .flatten()
                        });
                        let wave_permit = wctx
                            .permit
                            .lock()
                            .unwrap_or_else(|e| e.into_inner())
                            .take();
                        if tx_merge
                            .send(MergedWaveMsg {
                                wave_id,
                                shard,
                                sam_lines,
                                collapse_pw,
                                _wave_permit: wave_permit,
                            })
                            .is_err()
                        {
                            merge_closed_ref.store(true, Ordering::Relaxed);
                        }
                    }
                    TreeAction::Merge { .. } => {
                        let wctx_m = Arc::clone(&wctx);
                        let tx_m = tx_merge.clone();
                        s.spawn(move |_| {
                            let _guard = ChunkTaskGuard {
                                gate: gate_ref,
                                wave_gate: wave_gate_ref,
                                wctx: &wctx_m,
                                panicked: worker_panicked_ref,
                                released: true,
                            };
                            complete_tree_action(&wctx_m, action, &tx_m, merge_closed_ref);
                        });
                    }
                    TreeAction::Stored => {}
                }
            }

            if let Some((ref pm, ref pcv)) = wctx.primer {
                *state.locked_primer = wait_primer_ready(pm, pcv, in_rayon_pool);
            }

            wave_id += 1;
            if hit_eof {
                break;
            }
        }
    });

    wave_err
}

/// Run complete end-to-end short-read quantification for one sample against an open `MmapIndex`.
pub fn quantify_sample(idx: &MmapIndex, cfg: &QuantConfig) -> Result<QuantSummary> {
    quantify_sample_with_apa_and_db(idx, cfg, None, None)
}

/// Same as [`quantify_sample`], accepting an optional prebuilt [`ApaIndex`] (shared across samples
/// in `--batch` mode to avoid re-parsing `--pas` BED files per sample).
pub fn quantify_sample_with_apa(
    idx: &MmapIndex,
    cfg: &QuantConfig,
    prebuilt_apa: Option<&ApaIndex>,
) -> Result<QuantSummary> {
    quantify_sample_with_apa_and_db(idx, cfg, prebuilt_apa, None)
}

/// Same as [`quantify_sample_with_apa`], accepting an optional prebuilt [`ForensicDb`] (shared
/// across samples in `--batch` mode so `.gann` is memory-mapped and indexed once).
pub fn quantify_sample_with_apa_and_db(
    idx: &MmapIndex,
    cfg: &QuantConfig,
    prebuilt_apa: Option<&ApaIndex>,
    prebuilt_forensic: Option<&ForensicDb<'_>>,
) -> Result<QuantSummary> {
    quantify_sample_inner(idx, cfg, prebuilt_apa, prebuilt_forensic, None)
}

fn derive_sample_name(out_prefix: &Path) -> String {
    out_prefix
        .file_name()
        .and_then(|s| s.to_str())
        .filter(|s| !s.is_empty())
        .unwrap_or("sample")
        .to_owned()
}

fn quantify_sample_inner(
    idx: &MmapIndex,
    cfg: &QuantConfig,
    prebuilt_apa: Option<&ApaIndex>,
    prebuilt_forensic: Option<&ForensicDb<'_>>,
    sample_label: Option<&str>,
) -> Result<QuantSummary> {
    // Ensure output parent directory exists upfront before spending time aligning reads
    if let Some(parent) = cfg.out_prefix.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|source| LangurError::IoPath {
                path: parent.to_path_buf(),
                source,
            })?;
        }
    }

    let owned_ann = match (prebuilt_forensic, cfg.db_path.as_ref()) {
        (None, Some(db_path)) => {
            let ann = MmapAnn::open(db_path)?;
            Some(ann)
        }
        _ => None,
    };
    let owned_forensic = if let Some(ref ann) = owned_ann {
        let fdb = ForensicDb::build(idx, ann);
        eprintln!(
            "langur quant: loaded {} forensic DB ({} FP SNPs across {} genes, {} cell lines, {} microbial taxa)",
            ann.format().as_str(),
            fdb.num_fp_snps(),
            fdb.genes_with_fp_sites(),
            fdb.num_cell_lines(),
            fdb.num_microbial_taxa(),
        );
        Some(fdb)
    } else if prebuilt_forensic.is_none() && cfg.enable_builtin_qc {
        let fdb = ForensicDb::from_builtin(idx);
        eprintln!(
            "langur quant: built-in forensic QC active ({} GRCh38 FP SNPs across {} genes, {} DepMap cell lines, {} microbial/viral taxa + 17 vectors; disable with --no-qc)",
            fdb.num_fp_snps(),
            fdb.genes_with_fp_sites(),
            fdb.num_cell_lines(),
            fdb.num_microbial_taxa(),
        );
        Some(fdb)
    } else {
        None
    };
    let forensic_ref: Option<&ForensicDb<'_>> = prebuilt_forensic.or(owned_forensic.as_ref());

    let owned_apa = if cfg.apa.enabled && prebuilt_apa.is_none() {
        let a = build_apa_index(idx, &cfg.apa)?;
        eprintln!(
            "langur quant: APA index built ({} multi-PAS genes, {} raw PAS, {} internal-priming masked)",
            a.genes.len(),
            a.total_raw_pas,
            a.masked_priming_pas,
        );
        Some(a)
    } else {
        None
    };
    let apa_ref: Option<&ApaIndex> = if cfg.apa.enabled {
        prebuilt_apa.or(owned_apa.as_ref())
    } else {
        None
    };

    let t_align0 = Instant::now();
    let is_paired = cfg.r2.is_some() || cfg.interleaved;
    if cfg.interleaved && cfg.r2.is_some() {
        return Err(LangurError::InvalidParam(
            "cannot combine interleaved mode with a second R2 input file".into(),
        ));
    }
    let mut active_cfg = cfg.clone();
    let mut strand_resolved = cfg.align.strand_mode != StrandMode::Auto;
    let mut strand_probe_counts: Option<(u64, u64)> = None;
    let sample_counts;
    let mut locked_primer: Option<Arc<Vec<f64>>> = None;

    let mut stdout_handle = if cfg.emit_sam {
        let mut h = std::io::BufWriter::new(std::io::stdout());
        write_sam_header(&mut h, idx)?;
        Some(h)
    } else {
        None
    };

    let chunk_size = cfg.chunk_size.max(1);
    let chunks_per_wave = cfg.chunks_per_wave.max(1);
    let n_threads = rayon::current_num_threads().max(1);
    let max_in_flight = n_threads + 1;
    let chan_cap = (n_threads / 2).clamp(3, 6).min(chunks_per_wave.max(3));
    let free_cap = chan_cap + 4;
    const MAX_ACTIVE_WAVES: usize = 2;

    // 1. 3-stage streaming overlapped pipeline:
    //    - Stage A: Concurrent flat-buffer R1/R2 `zlib-ng` decompression streaming individual chunks
    //    - Stage B: Immediate `rayon` chunk dispatch + incremental deterministic binary-tree reduction
    //               with early Wave-0 primer unlock and overlapped Wave k reduction / Wave k+1 alignment
    //    - Stage C: Dedicated merger thread collapses Wave 0 hexamers and merges waves in strict order
    if is_paired {
        let (tx_free1, rx_free1) = mpsc::sync_channel::<FastqChunk>(free_cap);
        let (tx_free2, rx_free2) = mpsc::sync_channel::<FastqChunk>(free_cap);

        enum PairedReaderSource {
            Separate {
                rx1: mpsc::Receiver<Result<FastqChunk>>,
                rx2: mpsc::Receiver<Result<FastqChunk>>,
                t1: std::thread::JoinHandle<()>,
                t2: std::thread::JoinHandle<()>,
            },
            Interleaved {
                rx: mpsc::Receiver<Result<(FastqChunk, FastqChunk)>>,
                t: std::thread::JoinHandle<()>,
            },
        }

        let source = if cfg.interleaved {
            let (tx_pair, rx_pair) =
                mpsc::sync_channel::<Result<(FastqChunk, FastqChunk)>>(chan_cap);
            let t = if !cfg.emit_sam {
                spawn_core_paired_fastq_reader(
                    cfg.r1.clone(),
                    None,
                    cfg.force_gz,
                    chunk_size,
                    tx_pair,
                    rx_free1,
                    rx_free2,
                )
            } else {
                spawn_interleaved_fastq_reader(
                    cfg.r1.clone(),
                    cfg.force_gz,
                    cfg.emit_sam,
                    chunk_size,
                    tx_pair,
                    rx_free1,
                    rx_free2,
                )
            };
            PairedReaderSource::Interleaved { rx: rx_pair, t }
        } else {
            let r2_path = cfg.r2.as_ref().expect("r2 set when not interleaved");
            if !cfg.emit_sam {
                let (tx_pair, rx_pair) =
                    mpsc::sync_channel::<Result<(FastqChunk, FastqChunk)>>(chan_cap);
                let t = spawn_core_paired_fastq_reader(
                    cfg.r1.clone(),
                    Some(r2_path.clone()),
                    cfg.force_gz,
                    chunk_size,
                    tx_pair,
                    rx_free1,
                    rx_free2,
                );
                PairedReaderSource::Interleaved { rx: rx_pair, t }
            } else {
                let (tx1, rx1) = mpsc::sync_channel::<Result<FastqChunk>>(chan_cap);
                let (tx2, rx2) = mpsc::sync_channel::<Result<FastqChunk>>(chan_cap);
                let t1 = spawn_fastq_reader(
                    cfg.r1.clone(),
                    cfg.force_gz,
                    cfg.emit_sam,
                    chunk_size,
                    tx1,
                    rx_free1,
                );
                let t2 = spawn_fastq_reader(
                    r2_path.clone(),
                    cfg.force_gz,
                    cfg.emit_sam,
                    chunk_size,
                    tx2,
                    rx_free2,
                );
                PairedReaderSource::Separate { rx1, rx2, t1, t2 }
            }
        };

        let init_sc = SampleCounts::with_index_capacity(idx);
        let (tx_merge, rx_merge) = mpsc::channel::<MergedWaveMsg>();
        let wave_gate = Arc::new(InFlightGate::new(MAX_ACTIVE_WAVES));
        let merger = spawn_merger_thread(init_sc, stdout_handle, rx_merge, Arc::clone(&wave_gate));

        let mut stream_state = StreamState {
            active_cfg: &mut active_cfg,
            strand_resolved: &mut strand_resolved,
            strand_probe_counts: &mut strand_probe_counts,
            locked_primer: &mut locked_primer,
            chunks_per_wave,
            n_threads,
            max_in_flight,
            is_paired: true,
        };
        let wave_err = stream_chunks_into_merger(
            &mut stream_state,
            &tx_merge,
            &wave_gate,
            || match &source {
                PairedReaderSource::Interleaved { rx, .. } => rx.recv().ok(),
                PairedReaderSource::Separate { rx1, rx2, .. } => {
                    let r1 = rx1.recv();
                    if let Ok(Err(e)) = r1 {
                        return Some(Err(e));
                    }
                    let r2 = rx2.recv();
                    match (r1, r2) {
                        (Ok(Ok(c1)), Ok(Ok(c2))) => {
                            if c1.len() != c2.len() {
                                Some(Err(LangurError::Fasta(
                                    "paired FASTQ files have different numbers of reads".into(),
                                )))
                            } else {
                                Some(Ok((c1, c2)))
                            }
                        }
                        (Err(_), Err(_)) => None,
                        (_, Ok(Err(e))) => Some(Err(e)),
                        _ => Some(Err(LangurError::Fasta(
                            "paired FASTQ files have different numbers of reads".into(),
                        ))),
                    }
                }
            },
            |(c1, _)| c1.len(),
            |wave, qcfg, _se_kmer, limit| {
                probe_wave0_adapters_pe(wave, qcfg.align.pair_is_rc, limit)
            },
            |wave, qcfg, limit| probe_strand_paired_with_limit(idx, wave, qcfg, limit),
            |(c1, c2), qcfg, pw, scratch| {
                process_paired_chunk(idx, c1, c2, qcfg, pw, apa_ref, forensic_ref, scratch)
            },
            |(c1, c2)| {
                let _ = tx_free1.try_send(c1);
                let _ = tx_free2.try_send(c2);
            },
        );

        drop(tx_free1);
        drop(tx_free2);
        drop(tx_merge);
        let reader_panicked = match source {
            PairedReaderSource::Separate { rx1, rx2, t1, t2 } => {
                drop(rx1);
                drop(rx2);
                t1.join().is_err() || t2.join().is_err()
            }
            PairedReaderSource::Interleaved { rx, t } => {
                drop(rx);
                t.join().is_err()
            }
        };
        let merger_res = merger
            .join()
            .map_err(|_| LangurError::InvalidParam("merger thread panicked".into()))?;
        if reader_panicked {
            return Err(LangurError::InvalidParam(
                "paired FASTQ reader thread panicked".into(),
            ));
        }
        if let Some(e) = wave_err {
            return Err(e);
        }
        let (merged_sc, out_h) = merger_res?;
        sample_counts = merged_sc;
        stdout_handle = out_h;
    } else {
        let (tx1, rx1) = mpsc::sync_channel::<Result<FastqChunk>>(chan_cap);
        let (tx_free, rx_free) = mpsc::sync_channel::<FastqChunk>(free_cap);
        let t1 = spawn_fastq_reader(
            cfg.r1.clone(),
            cfg.force_gz,
            cfg.emit_sam,
            chunk_size,
            tx1,
            rx_free,
        );

        let init_sc = SampleCounts::with_index_capacity(idx);
        let (tx_merge, rx_merge) = mpsc::channel::<MergedWaveMsg>();
        let wave_gate = Arc::new(InFlightGate::new(MAX_ACTIVE_WAVES));
        let merger = spawn_merger_thread(init_sc, stdout_handle, rx_merge, Arc::clone(&wave_gate));

        let mut stream_state = StreamState {
            active_cfg: &mut active_cfg,
            strand_resolved: &mut strand_resolved,
            strand_probe_counts: &mut strand_probe_counts,
            locked_primer: &mut locked_primer,
            chunks_per_wave,
            n_threads,
            max_in_flight,
            is_paired: false,
        };
        let wave_err = stream_chunks_into_merger(
            &mut stream_state,
            &tx_merge,
            &wave_gate,
            || rx1.recv().ok(),
            FastqChunk::len,
            |wave, _qcfg, se_kmer, limit| probe_wave0_adapters_se(wave, se_kmer, limit),
            |wave, qcfg, limit| probe_strand_single_with_limit(idx, wave, qcfg, limit),
            |chunk, qcfg, pw, scratch| {
                process_single_chunk(idx, chunk, qcfg, pw, apa_ref, forensic_ref, scratch)
            },
            |chunk| {
                let _ = tx_free.try_send(chunk);
            },
        );

        drop(rx1);
        drop(tx_free);
        drop(tx_merge);
        let prod_join = t1.join();
        let merger_res = merger
            .join()
            .map_err(|_| LangurError::InvalidParam("merger thread panicked".into()))?;
        prod_join
            .map_err(|_| LangurError::InvalidParam("FASTQ producer thread panicked".into()))?;
        if let Some(e) = wave_err {
            return Err(e);
        }
        let (merged_sc, out_h) = merger_res?;
        sample_counts = merged_sc;
        stdout_handle = out_h;
    }

    if !strand_resolved {
        active_cfg.align.strand_mode = StrandMode::Unstranded;
    }

    if let Some(mut out) = stdout_handle {
        out.flush()?;
    }
    let align_secs = t_align0.elapsed().as_secs_f64();

    finish_quant_from_counts_inner(
        idx,
        sample_counts,
        locked_primer,
        apa_ref,
        forensic_ref,
        sample_label,
        &active_cfg,
        is_paired,
        align_secs,
        strand_probe_counts,
    )
}

/// Run post-alignment VBEM, Stage-2 splice-graph PSI/APA quantification, library QC, and
/// parallel-gzip output writing from a finalized [`SampleCounts`].
///
/// Takes `sample_counts` by value so single-pass callers (such as Loris) can finalize and drop
/// their own pileup/depth memory before handing `SampleCounts` here, keeping Peak #2 dirty
/// memory footprint cleanly separated.
pub fn finish_quant_from_counts(
    idx: &MmapIndex,
    sample_counts: SampleCounts,
    locked_primer: Option<Arc<Vec<f64>>>,
    apa_idx: Option<&ApaIndex>,
    active_cfg: &QuantConfig,
    is_paired: bool,
    align_secs: f64,
) -> Result<QuantSummary> {
    if let Some(parent) = active_cfg.out_prefix.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|source| LangurError::IoPath {
                path: parent.to_path_buf(),
                source,
            })?;
        }
    }
    finish_quant_from_counts_inner(
        idx,
        sample_counts,
        locked_primer,
        apa_idx,
        None,
        None,
        active_cfg,
        is_paired,
        align_secs,
        None,
    )
}

#[allow(clippy::too_many_arguments)]
fn finish_quant_from_counts_inner(
    idx: &MmapIndex,
    mut sample_counts: SampleCounts,
    locked_primer: Option<Arc<Vec<f64>>>,
    apa_ref: Option<&ApaIndex>,
    forensic_ref: Option<&ForensicDb<'_>>,
    sample_label: Option<&str>,
    active_cfg: &QuantConfig,
    is_paired: bool,
    align_secs: f64,
    strand_probe_counts: Option<(u64, u64)>,
) -> Result<QuantSummary> {
    let resolved_strand_mode = if active_cfg.align.strand_mode == StrandMode::Auto {
        StrandMode::Unstranded
    } else {
        active_cfg.align.strand_mode
    };
    // Warn if running unstranded (explicit default or auto fallback) on a strongly stranded library
    if resolved_strand_mode == StrandMode::Unstranded {
        let ns = sample_counts.stats.unique_r1_sense;
        let na = sample_counts.stats.unique_r1_anti;
        let tot = ns + na;
        if tot >= 200 {
            let frac_s = (ns as f64) / (tot as f64);
            if frac_s >= 0.90 {
                eprintln!(
                    "langur quant: WARNING — library appears strongly FR-stranded ({:.1}% R1 sense across {tot} unique reads), but running unstranded! Consider --stranded fr or --stranded auto.",
                    frac_s * 100.0
                );
            } else if frac_s <= 0.10 {
                eprintln!(
                    "langur quant: WARNING — library appears strongly RF-stranded ({:.1}% R1 antisense across {tot} unique reads), but running unstranded! Consider --stranded-reverse or --stranded auto.",
                    (1.0 - frac_s) * 100.0
                );
            }
        }
    }

    let cfg = active_cfg;
    let t_vbem0 = Instant::now();

    // 2. Finalize deterministic post-pass FragLenDist & base transcript effective lengths (Safeguard #2)
    let mean_read_len = sample_counts.stats.mean_read_len();
    let fld = if is_paired {
        Some(sample_counts.fld.finalize((mean_read_len * 2.0).max(150.0), 40.0))
    } else {
        None
    };

    let mut base_eff_lens: Vec<f64> = if rayon::current_num_threads() > 1 {
        idx.transcripts()
            .par_iter()
            .map(|t| match fld {
                Some(ref f) => f.effective_length(t.seq_len),
                None => single_end_effective_length(t.seq_len, mean_read_len),
            })
            .collect()
    } else {
        idx.transcripts()
            .iter()
            .map(|t| match fld {
                Some(ref f) => f.effective_length(t.seq_len),
                None => single_end_effective_length(t.seq_len, mean_read_len),
            })
            .collect()
    };

    // 3. Finalize 5'-hexamer primer weights (reusing deterministic Wave 0 locked primer weights
    //    paired with full-sample observed GC counts `sample_counts.bias.gc_fore`)
    let mut bias_model = if cfg.bias_correct {
        if let Some(pw) = locked_primer {
            let pw_vec = Arc::try_unwrap(pw).unwrap_or_else(|a| (*a).clone());
            BiasModel::with_locked_primer(pw_vec, sample_counts.bias.gc_fore)
        } else {
            sample_counts.bias.finalize_primer()
        }
    } else {
        BiasModel::default()
    };
    if cfg.bias_correct {
        sample_counts.collapse_wave0_hexamers(&bias_model.primer_weight);
    } else {
        sample_counts.wave0_hex = None;
    }

    // 4. Stage 1 Pass 1: Connected-Component Transcript VBEM + SQUAREM (primer-weighted).
    //    Consume `sample_counts.ec_counts` and `sample_counts.weighted_ec_counts` concurrently
    //    (zero key cloning, single parallel sort per map) and build the connected-component graph
    //    once for reuse in Pass 2.
    let ec_map = std::mem::take(&mut sample_counts.ec_counts);
    let wec_map = std::mem::take(&mut sample_counts.weighted_ec_counts);
    let multi_thread = rayon::current_num_threads() > 1;
    let (mut ecs_pass1, mut raw_wecs) = if multi_thread {
        rayon::join(
            || {
                ec_map
                    .into_iter()
                    .filter_map(|(k, fc)| {
                        if k.is_empty() {
                            return None;
                        }
                        let w = fc.primer_adjusted(&bias_model, cfg.bias_correct);
                        (w > 0.0).then_some((k, w))
                    })
                    .collect::<Vec<(SmallVec<[u32; 4]>, f64)>>()
            },
            || {
                wec_map
                    .into_iter()
                    .filter_map(|(k, fc)| {
                        if k.is_empty() {
                            return None;
                        }
                        let w = fc.primer_adjusted(&bias_model, cfg.bias_correct);
                        (w > 0.0).then_some((k, w))
                    })
                    .collect::<Vec<(WeightedEcKey, f64)>>()
            },
        )
    } else {
        let ecs: Vec<(SmallVec<[u32; 4]>, f64)> = ec_map
            .into_iter()
            .filter_map(|(k, fc)| {
                if k.is_empty() {
                    return None;
                }
                let w = fc.primer_adjusted(&bias_model, cfg.bias_correct);
                (w > 0.0).then_some((k, w))
            })
            .collect();
        let wecs: Vec<(WeightedEcKey, f64)> = wec_map
            .into_iter()
            .filter_map(|(k, fc)| {
                if k.is_empty() {
                    return None;
                }
                let w = fc.primer_adjusted(&bias_model, cfg.bias_correct);
                (w > 0.0).then_some((k, w))
            })
            .collect();
        (ecs, wecs)
    };
    if multi_thread {
        ecs_pass1.par_sort_unstable_by(|a, b| a.0.cmp(&b.0));
        raw_wecs.par_sort_unstable_by(|a, b| a.0.cmp(&b.0));
    } else {
        ecs_pass1.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        raw_wecs.sort_unstable_by(|a, b| a.0.cmp(&b.0));
    }

    // Resolve rich weighted ECs (alignment score drop + empirical FLD probability) into canonical order.
    // Under default scoring (+2 match / -4 mismatch => 6 pts per mismatch), SCORE_LAMBDA = 0.5 yields
    // exp(-3.0) ~= 0.05 (20x downweight) per mismatch and exp(-6.0) ~= 0.0025 (400x) per 2 mismatches,
    // collapsing suboptimal processed-pseudogene / paralog hits while preserving SNP/error rescue.
    const SCORE_LAMBDA: f64 = 0.5;
    const MIN_AUX_WEIGHT: f64 = 1e-6;

    let score_lut: [f64; 256] =
        std::array::from_fn(|ds| (-SCORE_LAMBDA * (ds as f64)).exp());
    let fl_lut: [f64; (FLD_EC_MAX_BIN as usize) + 1] = std::array::from_fn(|b| {
        fld.as_ref()
            .map_or(1.0, |f| f.frag_len_bin_prob(b as u8))
    });
    // Pure Salmon-style Rich Equivalence Classes (Patro et al., Nature Methods 2017):
    // collapse weighted ECs sharing the same sorted transcript set `txs` into a single
    // `(txs, avg_aux_weights, total_count)` entry, then merge any matching unweighted EC.
    type TxKey = SmallVec<[u32; 4]>;
    type AuxVec = SmallVec<[f64; 4]>;
    let mut rich_collapsed: FxHashMap<TxKey, (f64, AuxVec)> =
        FxHashMap::with_capacity_and_hasher(raw_wecs.len() / 4 + 16, Default::default());
    let mut aux_buf: AuxVec = SmallVec::new();
    for (k, cnt) in raw_wecs {
        let mut txs: TxKey = SmallVec::with_capacity(k.len());
        aux_buf.clear();
        let mut max_w = 0.0f64;
        for &(tid, ds, fl_bin) in &k {
            txs.push(tid);
            let sw = score_lut[ds as usize];
            let fw = if fl_bin == FLD_EC_NONE_BIN {
                1.0
            } else {
                fl_lut[(fl_bin as usize).min(FLD_EC_MAX_BIN as usize)]
            };
            let w = sw * fw;
            if w > max_w {
                max_w = w;
            }
            aux_buf.push(w);
        }
        if max_w > 0.0 {
            let inv_max = 1.0 / max_w;
            for v in &mut aux_buf {
                *v = (*v * inv_max).max(MIN_AUX_WEIGHT);
            }
        } else {
            aux_buf.fill(1.0);
        }
        match rich_collapsed.entry(txs) {
            std::collections::hash_map::Entry::Occupied(mut e) => {
                let (sum_c, sum_w) = e.get_mut();
                *sum_c += cnt;
                for (sw, &w) in sum_w.iter_mut().zip(aux_buf.iter()) {
                    *sw += cnt * w;
                }
            }
            std::collections::hash_map::Entry::Vacant(e) => {
                let weighted: AuxVec = aux_buf.iter().map(|&w| cnt * w).collect();
                e.insert((cnt, weighted));
            }
        }
    }
    if !rich_collapsed.is_empty() {
        ecs_pass1.retain(|(txs, u_cnt)| {
            if let Some((sum_c, sum_w)) = rich_collapsed.get_mut(txs) {
                *sum_c += *u_cnt;
                for sw in sum_w.iter_mut() {
                    *sw += *u_cnt;
                }
                false
            } else {
                true
            }
        });
    }
    let mut collapsed_vec: Vec<WeightedEc> = rich_collapsed
        .into_iter()
        .map(|(txs, (sum_c, mut sum_w))| {
            let inv_c = 1.0 / sum_c;
            for w in &mut sum_w {
                *w = (*w * inv_c).max(MIN_AUX_WEIGHT);
            }
            (txs, sum_w, sum_c)
        })
        .collect();
    if multi_thread {
        collapsed_vec.par_sort_unstable_by(|a, b| a.0.cmp(&b.0));
    } else {
        collapsed_vec.sort_unstable_by(|a, b| a.0.cmp(&b.0));
    }
    let mut weighted_ecs_pass1: Vec<WeightedEc> = Vec::with_capacity(collapsed_vec.len());
    let mut promoted_unweighted = false;
    for (txs, aux, cnt) in collapsed_vec {
        let min_w = aux.iter().copied().fold(f64::INFINITY, f64::min);
        if min_w >= 0.92 {
            // Near-uniform collapsed EC: move into unweighted fast path (zero aux storage/bandwidth).
            ecs_pass1.push((txs, cnt));
            promoted_unweighted = true;
        } else {
            weighted_ecs_pass1.push((txs, aux, cnt));
        }
    }
    if promoted_unweighted {
        if rayon::current_num_threads() > 1 {
            ecs_pass1.par_sort_unstable_by(|a, b| a.0.cmp(&b.0));
        } else {
            ecs_pass1.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        }
    }

    // Build CC graph directly on the calling thread (`rayon::current_thread_index().is_none()`)
    // so `VbemCcGraph::build_with_weighted` constructs the intra-component parallel CSC tables
    // for giant components, then solve Pass 1 & Pass 2 VBEM.
    let cc_graph = VbemCcGraph::build_with_weighted(idx, &ecs_pass1, &weighted_ecs_pass1);
    drop(ecs_pass1);
    drop(weighted_ecs_pass1);

    let vbem_pass1 = if cfg.bias_correct {
        cc_graph.solve(idx, base_eff_lens.clone(), &cfg.vbem, None)
    } else {
        cc_graph.solve(idx, std::mem::take(&mut base_eff_lens), &cfg.vbem, None)
    };
    let pass1_iters = vbem_pass1.total_iters;

    // 5. Stage 1 Pass 2 (when --biascorrect): fit 20-bin GC weights against tx_expected_gc
    //    and run warm-started VBEM reusing Pass 1's connected-component graph + GC-adjusted
    //    `gc_eff_lens` (avoiding GC double-counting while keeping `tx_counts` on the observed-read scale!).
    let (vbem_final, pass2_iters) = if cfg.bias_correct {
        bias_model.fit_gc_from_tx_counts(idx, &vbem_pass1.tx_counts);

        let gc_eff_lens: Vec<f64> = if multi_thread {
            base_eff_lens
                .par_iter()
                .enumerate()
                .map(|(t, &l)| (l * bias_model.transcript_gc_capture_rate(idx, t)).max(1.0))
                .collect()
        } else {
            base_eff_lens
                .iter()
                .enumerate()
                .map(|(t, &l)| (l * bias_model.transcript_gc_capture_rate(idx, t)).max(1.0))
                .collect()
        };
        drop(base_eff_lens);

        let warm_start = if cfg.vbem.use_em {
            None
        } else {
            Some(vbem_pass1.tx_counts.as_slice())
        };
        let res2 = cc_graph.solve(idx, gc_eff_lens, &cfg.vbem, warm_start);
        drop(vbem_pass1);
        let it2 = res2.total_iters;
        (res2, it2)
    } else {
        drop(base_eff_lens);
        (vbem_pass1, 0)
    };
    drop(cc_graph);

    // 5b. Precompute splice-junction complexity QC from `sample_counts.edge_counts` before
    //     consuming Stage-1 count maps by value in `route_multimappers_to_stage2_owned`.
    let jnc_complexity = compute_junction_complexity(
        idx,
        &sample_counts.edge_counts,
        &sample_counts.pos_arena,
        sample_counts.stats.mean_read_len(),
        active_cfg.align.min_anno_overhang,
        active_cfg.align.min_novel_overhang,
    );

    // 6. Stage 1 -> Stage 2 routing (converged transcript/gene posteriors -> per-gene nodes/edges/double-jnc)
    let (final_nodes, final_edges, final_double_jnc) = route_multimappers_to_stage2_owned(
        idx,
        &mut sample_counts,
        &vbem_final,
        &bias_model,
        cfg.bias_correct,
    );
    let vbem_secs = t_vbem0.elapsed().as_secs_f64();

    // 7. Stage 2: Bounded-memory streaming local splice-graph event PSI quantification -> `.psi.gz`
    //    (quantifies genes in 2048-gene batches and flushes exact 2048-event RFC 1952 gzip members
    //    without ever materializing ~700k `EventRecord`s in memory at once).
    let t_ev0 = Instant::now();
    let mut ev_cfg = cfg.events.clone();
    ev_cfg.allow_circ = cfg.align.allow_circ;
    ev_cfg.mean_read_len = mean_read_len;
    ev_cfg.mean_frag_len = fld.as_ref().map(|f| f.mean);
    ev_cfg.min_anno_overhang = cfg.align.min_anno_overhang;
    ev_cfg.min_overhang = cfg.align.min_novel_overhang;

    let gz_compression = Compression::new(cfg.gzip_level.min(9));
    let prefix = cfg.out_prefix.to_string_lossy();
    let psi_path = PathBuf::from(format!("{prefix}.psi.gz"));
    let mut psi_writer = StreamingPsiGzWriter::create_with_compression(&psi_path, gz_compression)?;
    let mut psi_write_secs = 0.0f64;
    let ev_summary = stream_all_events_formatted(
        idx,
        &final_nodes,
        &final_edges,
        &final_double_jnc,
        &ev_cfg,
        |evs| StreamingPsiGzWriter::format_events_bytes(idx, evs),
        |bytes| {
            let tw = Instant::now();
            psi_writer.write_formatted_bytes(bytes)?;
            psi_write_secs += tw.elapsed().as_secs_f64();
            Ok::<(), LangurError>(())
        },
    )?;
    let tw_fin = Instant::now();
    psi_writer.finish(idx)?;
    psi_write_secs += tw_fin.elapsed().as_secs_f64();
    drop(final_double_jnc);
    let events_secs = (t_ev0.elapsed().as_secs_f64() - psi_write_secs).max(0.0);
    let num_events = ev_summary.num_events;
    let binary_ce_frac = if ev_summary.qual_ce > 0 {
        Some((ev_summary.binary_ce as f64) / (ev_summary.qual_ce as f64))
    } else {
        None
    };

    // 7b. Compute deterministic per-sample library QC metrics
    let apa_qc_sig = apa_ref.map(|apa| {
        ApaQcSignal::from_sample_counts(
            apa.genes.len(),
            apa.single_pas_cal.len(),
            &sample_counts.apa_counts,
            sample_counts.apa_end_profile.total,
        )
    });
    let mut qc = compute_sample_qc_precomputed(
        idx,
        resolved_strand_mode,
        &sample_counts.stats,
        strand_probe_counts,
        if active_cfg.align.adapter_rescue {
            Some(&active_cfg.align.adapter_profile)
        } else {
            None
        },
        if is_paired {
            Some(&sample_counts.fld)
        } else {
            None
        },
        &sample_counts.decay_quartiles,
        jnc_complexity,
        ev_summary.ri_psis,
        binary_ce_frac,
        apa_qc_sig,
        &vbem_final,
    );

    // 7c. Optional Stage 2b: PAS-anchored Alternative Polyadenylation (APA)
    let apa_rows = if let Some(apa) = apa_ref {
        let eff_frag_len = qc
            .fld_mean
            .unwrap_or(mean_read_len)
            .max(mean_read_len)
            .max(1.0);
        let end_profile = sample_counts.apa_end_profile.finalize();
        let apa_bias = if cfg.bias_correct {
            Some(&bias_model)
        } else {
            None
        };
        let apa_hex_strand = if (is_paired && active_cfg.align.pair_is_rc)
            || matches!(
                resolved_strand_mode,
                StrandMode::Unstranded | StrandMode::Auto
            )
        {
            ApaHexamerStrand::Both
        } else if resolved_strand_mode == StrandMode::ReverseRF {
            ApaHexamerStrand::Antisense
        } else {
            ApaHexamerStrand::Sense
        };
        Some(quantify_all_apa(
            idx,
            apa,
            &sample_counts.apa_counts,
            eff_frag_len,
            fld.as_ref(),
            end_profile.as_ref(),
            apa_bias,
            apa_hex_strand,
            cfg.apa.seed,
        ))
    } else {
        None
    };

    // 8. Write remaining independent BGZF & forensic output files concurrently via `rayon::scope`
    //    (100% deterministic & SHA-256 bit-identical across thread counts).
    let t_wr0 = Instant::now();
    let g_tpm_path = PathBuf::from(format!("{prefix}.gene.tpm.gz"));
    let i_tpm_path = PathBuf::from(format!("{prefix}.isoform.tpm.gz"));
    let jnc_path = PathBuf::from(format!("{prefix}.jnc.gz"));
    let map_path = PathBuf::from(format!("{prefix}.map.gz"));
    let apa_path = PathBuf::from(format!("{prefix}.apa.gz"));

    let forensic_task = forensic_ref.map(|fdb| {
        let acc = sample_counts
            .forensic
            .take()
            .map(|b| *b)
            .unwrap_or_else(|| fdb.new_accum());
        let sname = sample_label
            .map(str::to_owned)
            .unwrap_or_else(|| derive_sample_name(&cfg.out_prefix));
        (fdb, acc, sname)
    });

    if multi_thread {
        let mut r_gtpm: Result<()> = Ok(());
        let mut r_itpm: Result<()> = Ok(());
        let mut r_jnc: Result<()> = Ok(());
        let mut r_map: Result<()> = Ok(());
        let mut r_apa: Result<()> = Ok(());
        let mut r_forensic: Result<Option<crate::quant::forensic::ForensicQcSummary>> = Ok(None);

        let qc_ref = &qc;
        let stats_ref = &sample_counts.stats;
        let fld_ref = fld.as_ref();
        let vbem_ref = &vbem_final;
        let fnodes_ref = &final_nodes;
        let fedges_ref = &final_edges;
        let apa_rows_ref = apa_rows.as_deref();
        let index_label_ref = &cfg.index_label;
        let out_prefix_ref = &cfg.out_prefix;

        rayon::scope(|s| {
            s.spawn(|_| {
                r_gtpm =
                    write_gene_tpm_gz_with_compression(&g_tpm_path, idx, vbem_ref, gz_compression);
            });
            s.spawn(|_| {
                r_itpm = write_isoform_tpm_gz_with_compression(
                    &i_tpm_path,
                    idx,
                    vbem_ref,
                    gz_compression,
                );
            });
            s.spawn(|_| {
                r_jnc =
                    write_jnc_gz_with_compression(&jnc_path, idx, fedges_ref, gz_compression);
            });
            s.spawn(|_| {
                r_map = write_map_gz_with_compression(
                    &map_path,
                    index_label_ref,
                    stats_ref,
                    fld_ref,
                    vbem_ref,
                    fnodes_ref,
                    fedges_ref,
                    idx,
                    qc_ref,
                    gz_compression,
                );
            });
            if let Some(rows) = apa_rows_ref {
                s.spawn(|_| {
                    r_apa = write_apa_gz_with_compression(idx, rows, &apa_path, gz_compression);
                });
            }
            if let Some((fdb, acc, sname)) = forensic_task {
                let r_forensic_slot = &mut r_forensic;
                s.spawn(move |_| {
                    *r_forensic_slot = fdb
                        .finalize_and_write(out_prefix_ref, &sname, stats_ref, qc_ref, &acc)
                        .map(Some);
                });
            }
        });
        r_gtpm?;
        r_itpm?;
        r_jnc?;
        r_map?;
        r_apa?;
        if let Some(summary) = r_forensic? {
            qc.forensic = Some(summary);
        }
    } else {
        write_gene_tpm_gz_with_compression(&g_tpm_path, idx, &vbem_final, gz_compression)?;
        write_isoform_tpm_gz_with_compression(&i_tpm_path, idx, &vbem_final, gz_compression)?;
        write_jnc_gz_with_compression(&jnc_path, idx, &final_edges, gz_compression)?;
        write_map_gz_with_compression(
            &map_path,
            &cfg.index_label,
            &sample_counts.stats,
            fld.as_ref(),
            &vbem_final,
            &final_nodes,
            &final_edges,
            idx,
            &qc,
            gz_compression,
        )?;
        if let Some(ref rows) = apa_rows {
            write_apa_gz_with_compression(idx, rows, &apa_path, gz_compression)?;
        }
        if let Some((fdb, acc, sname)) = forensic_task {
            let summary = fdb.finalize_and_write(
                &cfg.out_prefix,
                &sname,
                &sample_counts.stats,
                &qc,
                &acc,
            )?;
            qc.forensic = Some(summary);
        }
    }
    let write_secs = psi_write_secs + t_wr0.elapsed().as_secs_f64();

    Ok(QuantSummary {
        total_reads: sample_counts.stats.total_reads,
        mapped_reads: sample_counts.stats.mapped_reads,
        multimap_reads: sample_counts.stats.multimap_reads,
        decoy_filtered_reads: sample_counts.stats.decoy_filtered_reads,
        mean_read_len,
        mean_frag_len: qc.fld_mean,
        num_events,
        num_apa_genes: apa_rows.as_ref().map_or(0, Vec::len),
        num_vbem_components: vbem_final.num_components,
        vbem_pass1_iters: pass1_iters,
        vbem_pass2_iters: pass2_iters,
        align_secs,
        vbem_secs,
        events_secs,
        write_secs,
        resolved_strand_mode,
        qc,
    })
}

/// Strip the verified raw-3' adapter/poly-G tail from a rescued alignment before observing
/// background hexamers & GC bin so synthetic tails never bias `--biascorrect` (zero-cost no-op
/// on normal non-rescued reads).
#[inline]
fn bias_seq_for_aln<'a>(seq: &'a [u8], aln: &crate::align::ReadAlignment) -> &'a [u8] {
    if !aln.adapter_rescued {
        return seq;
    }
    let clip3 = if aln.read_is_sense {
        aln.soft_right as usize
    } else {
        aln.soft_left as usize
    };
    &seq[..seq.len().saturating_sub(clip3)]
}

#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn record_single_outcome_inner(
    idx: &MmapIndex,
    outcome: &SingleAlignOutcome,
    seq: &[u8],
    cfg: &QuantConfig,
    locked_primer: Option<&[f64]>,
    apa_idx: Option<&ApaIndex>,
    shard: &mut QuantShard,
    sam_ctx: Option<(&[u8], &[u8], &mut Vec<String>)>,
) {
    shard.stats.total_reads += 1;
    shard.stats.read_len_sum += seq.len() as u64;
    shard.stats.read_len_cnt += 1;

    match outcome {
        SingleAlignOutcome::Unmapped => {}
        SingleAlignOutcome::DecoyFiltered => {
            shard.stats.decoy_filtered_reads += 1;
        }
        SingleAlignOutcome::Mapped(alns) => {
            shard.stats.mapped_reads += 1;
            let any_rescued = alns.iter().any(|a| a.adapter_rescued);
            if any_rescued {
                shard.stats.adapter_rescued_reads += 1;
            }
            let bias_seq = bias_seq_for_aln(seq, &alns[0]);
            let hex_buf: SmallVec<[u16; 2]>;
            let bias_obs = if !cfg.bias_correct {
                ReadBiasObs::None
            } else if let Some(pw) = locked_primer {
                let (w_sum, n_hex, gc_bin) = shard.bias.observe_read_fast(bias_seq, pw);
                let primer_w = if n_hex > 0 {
                    Some(w_sum / (n_hex as f64))
                } else {
                    None
                };
                ReadBiasObs::Fast { primer_w, gc_bin }
            } else {
                let (h, gc_bin) = shard.bias.observe_read(bias_seq);
                hex_buf = h;
                ReadBiasObs::Wave0 {
                    hexamers: &hex_buf,
                    gc_bin,
                }
            };

            if alns.len() == 1 {
                if alns[0].read_is_sense {
                    shard.stats.unique_r1_sense += 1;
                } else {
                    shard.stats.unique_r1_anti += 1;
                }
                shard.record_single_unique(idx, &alns[0], bias_obs);
                if let Some(apa) = apa_idx {
                    record_single_apa(
                        apa,
                        &alns[0],
                        1.0,
                        &mut shard.apa_counts,
                        &mut shard.apa_end_profile,
                    );
                }
            } else {
                shard.stats.multimap_reads += 1;
                shard.record_single_multi(idx, alns, bias_obs);
            }

            if let Some((id, qual, sam_lines)) = sam_ctx {
                for (ai, a) in alns.iter().enumerate() {
                    sam_lines.push(format_sam_line(
                        idx,
                        id,
                        seq,
                        qual,
                        a,
                        false,
                        true,
                        ai > 0,
                    ));
                }
            }
        }
    }
}

/// Record one single-end alignment outcome into `shard` by shared reference (zero clones, never
/// mutates `AlignScratch`, so single-pass callers can consume the owned `outcome` + `scratch`
/// immediately afterward).
#[allow(clippy::too_many_arguments)]
#[inline]
pub fn record_single_outcome_into_shard(
    idx: &MmapIndex,
    outcome: &SingleAlignOutcome,
    seq: &[u8],
    cfg: &QuantConfig,
    locked_primer: Option<&[f64]>,
    apa_idx: Option<&ApaIndex>,
    shard: &mut QuantShard,
    sam_lines: Option<&mut Vec<String>>,
) {
    let sam_ctx = if cfg.emit_sam {
        sam_lines.map(|out| (&b"read"[..], &b""[..], out))
    } else {
        None
    };
    record_single_outcome_inner(idx, outcome, seq, cfg, locked_primer, apa_idx, shard, sam_ctx);
}

#[allow(clippy::too_many_arguments)]
fn process_single_chunk(
    idx: &MmapIndex,
    chunk: &FastqChunk,
    cfg: &QuantConfig,
    locked_primer: Option<&[f64]>,
    apa_idx: Option<&ApaIndex>,
    forensic_db: Option<&ForensicDb<'_>>,
    scratch: &mut AlignScratch,
) -> (QuantShard, Vec<String>) {
    let mut shard =
        QuantShard::with_chunk_hint(locked_primer.is_some() || !cfg.bias_correct, chunk.len());
    if let Some(fdb) = forensic_db {
        shard.forensic = Some(Box::new(fdb.new_accum()));
    }
    let mut sam_lines = Vec::new();

    for i in 0..chunk.len() {
        let seq = chunk.seq(i);
        let outcome = align_single_read(idx, seq, &cfg.align, scratch);
        let sam_ctx = if cfg.emit_sam {
            Some((chunk.id(i), chunk.qual(i), &mut sam_lines))
        } else {
            None
        };
        record_single_outcome_inner(
            idx,
            &outcome,
            seq,
            cfg,
            locked_primer,
            apa_idx,
            &mut shard,
            sam_ctx,
        );
        if let Some(fdb) = forensic_db {
            if let Some(ref mut acc) = shard.forensic {
                fdb.observe_single(idx, &outcome, seq, acc);
            }
        }
    }

    (shard, sam_lines)
}

#[allow(clippy::too_many_arguments, clippy::type_complexity)]
#[inline(always)]
fn record_paired_outcome_inner(
    idx: &MmapIndex,
    outcome: &PairedAlignOutcome,
    s1: &[u8],
    s2: &[u8],
    cfg: &QuantConfig,
    locked_primer: Option<&[f64]>,
    apa_idx: Option<&ApaIndex>,
    shard: &mut QuantShard,
    sam_ctx: Option<(&[u8], &[u8], &[u8], &[u8], &mut Vec<String>)>,
) {
    shard.stats.total_reads += 1;
    shard.stats.read_len_sum += (s1.len() + s2.len()) as u64;
    shard.stats.read_len_cnt += 2;

    match outcome {
        PairedAlignOutcome::Unmapped => {}
        PairedAlignOutcome::DecoyFiltered => {
            shard.stats.decoy_filtered_reads += 1;
        }
        PairedAlignOutcome::Mapped(pairs) => {
            shard.stats.mapped_reads += 1;
            let any_rescued = pairs
                .iter()
                .any(crate::align::PairedAlignment::is_adapter_rescued);
            if any_rescued {
                shard.stats.adapter_rescued_reads += 1;
            }
            let (b_s1, b_s2): (&[u8], &[u8]) = if pairs[0].is_adapter_rescued() {
                let (a1, a2) = if pairs[0].r1_is_5p {
                    (&pairs[0].mate_5p, &pairs[0].mate_3p)
                } else {
                    (&pairs[0].mate_3p, &pairs[0].mate_5p)
                };
                (bias_seq_for_aln(s1, a1), bias_seq_for_aln(s2, a2))
            } else {
                (s1, s2)
            };
            let mut hex_buf: SmallVec<[u16; 4]> = SmallVec::new();
            let bias_obs = if !cfg.bias_correct {
                ReadBiasObs::None
            } else if let Some(pw) = locked_primer {
                let (w1, n1, g1) = shard.bias.observe_read_fast(b_s1, pw);
                let (w2, n2, g2) = shard.bias.observe_read_fast(b_s2, pw);
                let n_tot = n1 + n2;
                let primer_w = if n_tot > 0 {
                    Some((w1 + w2) / (n_tot as f64))
                } else {
                    None
                };
                let gc_bin = match (g1, g2) {
                    (Some(a), Some(b)) => Some((a + b) / 2),
                    (Some(a), None) => Some(a),
                    (None, Some(b)) => Some(b),
                    (None, None) => None,
                };
                ReadBiasObs::Fast { primer_w, gc_bin }
            } else {
                let (h1, g1) = shard.bias.observe_read(b_s1);
                let (h2, g2) = shard.bias.observe_read(b_s2);
                hex_buf.extend_from_slice(&h1);
                for x in h2 {
                    if hex_buf.len() < 4 {
                        hex_buf.push(x);
                    }
                }
                let gc_bin = match (g1, g2) {
                    (Some(a), Some(b)) => Some((a + b) / 2),
                    (Some(a), None) => Some(a),
                    (None, Some(b)) => Some(b),
                    (None, None) => None,
                };
                ReadBiasObs::Wave0 {
                    hexamers: &hex_buf,
                    gc_bin,
                }
            };

            if pairs.len() == 1 {
                let r1_sense = if cfg.align.pair_is_rc {
                    pairs[0].r1_is_5p
                } else {
                    pairs[0].mate_5p.read_is_sense
                };
                if r1_sense {
                    shard.stats.unique_r1_sense += 1;
                } else {
                    shard.stats.unique_r1_anti += 1;
                }
                shard.record_paired_unique(idx, &pairs[0], bias_obs);
                if let Some(apa) = apa_idx {
                    record_paired_apa(
                        apa,
                        &pairs[0],
                        1.0,
                        &mut shard.apa_counts,
                        &mut shard.apa_end_profile,
                    );
                }
            } else {
                shard.stats.multimap_reads += 1;
                shard.record_paired_multi(pairs, bias_obs);
            }

            if let Some((id1, q1, id2, q2, sam_lines)) = sam_ctx {
                for (pi, p) in pairs.iter().enumerate() {
                    let (a1, a2) = if p.r1_is_5p {
                        (&p.mate_5p, &p.mate_3p)
                    } else {
                        (&p.mate_3p, &p.mate_5p)
                    };
                    sam_lines.push(format_sam_line(
                        idx,
                        id1,
                        s1,
                        q1,
                        a1,
                        true,
                        true,
                        pi > 0,
                    ));
                    sam_lines.push(format_sam_line(
                        idx,
                        id2,
                        s2,
                        q2,
                        a2,
                        true,
                        false,
                        pi > 0,
                    ));
                }
            }
        }
    }
}

/// Record one paired-end alignment outcome into `shard` by shared reference (zero clones, never
/// mutates `AlignScratch`, so single-pass callers can consume the owned `outcome` + `scratch`
/// immediately afterward).
#[allow(clippy::too_many_arguments)]
#[inline]
pub fn record_paired_outcome_into_shard(
    idx: &MmapIndex,
    outcome: &PairedAlignOutcome,
    s1: &[u8],
    s2: &[u8],
    cfg: &QuantConfig,
    locked_primer: Option<&[f64]>,
    apa_idx: Option<&ApaIndex>,
    shard: &mut QuantShard,
    sam_lines: Option<&mut Vec<String>>,
) {
    let sam_ctx = if cfg.emit_sam {
        sam_lines.map(|out| (&b"read"[..], &b""[..], &b"read"[..], &b""[..], out))
    } else {
        None
    };
    record_paired_outcome_inner(
        idx,
        outcome,
        s1,
        s2,
        cfg,
        locked_primer,
        apa_idx,
        shard,
        sam_ctx,
    );
}

#[allow(clippy::too_many_arguments)]
fn process_paired_chunk(
    idx: &MmapIndex,
    c1: &FastqChunk,
    c2: &FastqChunk,
    cfg: &QuantConfig,
    locked_primer: Option<&[f64]>,
    apa_idx: Option<&ApaIndex>,
    forensic_db: Option<&ForensicDb<'_>>,
    scratch: &mut AlignScratch,
) -> (QuantShard, Vec<String>) {
    let mut shard =
        QuantShard::with_chunk_hint(locked_primer.is_some() || !cfg.bias_correct, c1.len());
    if let Some(fdb) = forensic_db {
        shard.forensic = Some(Box::new(fdb.new_accum()));
    }
    let mut sam_lines = Vec::new();

    for i in 0..c1.len() {
        let s1 = c1.seq(i);
        let s2 = c2.seq(i);
        let outcome = align_paired_reads(idx, s1, s2, &cfg.align, scratch);
        let sam_ctx = if cfg.emit_sam {
            Some((c1.id(i), c1.qual(i), c2.id(i), c2.qual(i), &mut sam_lines))
        } else {
            None
        };
        record_paired_outcome_inner(
            idx,
            &outcome,
            s1,
            s2,
            cfg,
            locked_primer,
            apa_idx,
            &mut shard,
            sam_ctx,
        );
        if let Some(fdb) = forensic_db {
            if let Some(ref mut acc) = shard.forensic {
                fdb.observe_paired(idx, &outcome, s1, s2, acc);
            }
        }
    }

    (shard, sam_lines)
}

/// Split one CSV or TSV manifest line respecting double quotes and stripping surrounding whitespace.
fn split_manifest_line(line: &str, delim: char) -> Vec<String> {
    let mut fields = Vec::new();
    let mut cur = String::new();
    let mut in_quotes = false;
    let mut chars = line.chars().peekable();
    while let Some(ch) = chars.next() {
        if ch == '"' {
            if in_quotes && chars.peek() == Some(&'"') {
                cur.push('"');
                chars.next();
            } else {
                in_quotes = !in_quotes;
            }
        } else if ch == delim && !in_quotes {
            fields.push(cur.trim().to_owned());
            cur.clear();
        } else {
            cur.push(ch);
        }
    }
    fields.push(cur.trim().to_owned());
    fields
}

/// Quantify a multi-sample cohort from a CSV/TSV manifest (`sample,r1,r2,out_prefix[,extra...]` or
/// `sample,r1,out_prefix[,extra...]`) while holding a single zero-copy `MmapIndex` open across all
/// samples, emitting a deterministic cohort-wide `cohort_qc.tsv` table (at `qc_out` or defaulting
/// to `<manifest_dir>/cohort_qc.tsv`).
pub fn quantify_batch_manifest(
    idx: &MmapIndex,
    manifest_path: &Path,
    base_cfg: &QuantConfig,
) -> Result<Vec<(String, QuantSummary)>> {
    let (results, _qc_path) =
        quantify_batch_manifest_with_qc(idx, manifest_path, base_cfg, None)?;
    Ok(results)
}

/// Same as [`quantify_batch_manifest`], with optional explicit `--qc-out` path and returning the
/// written `cohort_qc.tsv` path alongside per-sample summaries.
pub fn quantify_batch_manifest_with_qc(
    idx: &MmapIndex,
    manifest_path: &Path,
    base_cfg: &QuantConfig,
    qc_out: Option<&Path>,
) -> Result<(Vec<(String, QuantSummary)>, PathBuf)> {
    let f = File::open(manifest_path).map_err(|source| LangurError::IoPath {
        path: manifest_path.to_path_buf(),
        source,
    })?;
    let reader = BufReader::new(f);

    struct BatchRow {
        row_no: usize,
        sample_name: String,
        cfg: QuantConfig,
        extra_cols: Vec<String>,
    }

    let manifest_dir = manifest_path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    let explicit_out_dir = if !base_cfg.out_prefix.as_os_str().is_empty()
        && base_cfg.out_prefix != Path::new("./output")
    {
        Some(base_cfg.out_prefix.clone())
    } else {
        None
    };
    let auto_out_dir = explicit_out_dir
        .clone()
        .unwrap_or_else(|| manifest_dir.join("quant"));
    let resolve_fastq = |raw: &str| -> PathBuf {
        let p = PathBuf::from(raw);
        if p.is_absolute() || p.exists() {
            p
        } else {
            let rel = manifest_dir.join(&p);
            if rel.exists() {
                rel
            } else {
                p
            }
        }
    };
    let sanitize_sample_filename = |sample: &str| -> Result<String> {
        let mut out = String::with_capacity(sample.len());
        for ch in sample.chars() {
            if ch.is_ascii_alphanumeric() || matches!(ch, '_' | '-' | '.') {
                out.push(ch);
            } else {
                out.push('_');
            }
        }
        let trimmed = out.trim_matches('.');
        if trimmed.is_empty() {
            return Err(LangurError::InvalidParam(format!(
                "cannot derive safe output filename from sample name '{sample}'"
            )));
        }
        Ok(trimmed.to_owned())
    };

    let mut parsed_rows: Vec<BatchRow> = Vec::new();
    let mut seen_prefixes: rustc_hash::FxHashMap<PathBuf, usize> =
        rustc_hash::FxHashMap::default();
    let mut seen_samples: rustc_hash::FxHashMap<String, usize> =
        rustc_hash::FxHashMap::default();
    let mut saw_first_content = false;
    let mut delim: Option<char> = None;
    let mut header_has_r2: Option<bool> = None;
    let mut header_has_out_prefix: Option<bool> = None;
    let mut extra_headers: Vec<String> = Vec::new();
    let mut extra_col_indices: Vec<usize> = Vec::new();

    for (line_idx, line_res) in reader.lines().enumerate() {
        let mut line = line_res?;
        if line_idx == 0 {
            if let Some(stripped) = line.strip_prefix('\u{FEFF}') {
                line = stripped.to_owned();
            }
        }
        // Strip only trailing line endings so leading/trailing TSV tab delimiters are preserved
        let raw_line = line.trim_end_matches(['\r', '\n']);
        if raw_line.trim().is_empty() || raw_line.trim_start().starts_with('#') {
            continue;
        }
        let d = *delim.get_or_insert_with(|| if raw_line.contains('\t') { '\t' } else { ',' });
        let cols = split_manifest_line(raw_line, d);

        if !saw_first_content {
            saw_first_content = true;
            if matches!(
                cols[0].to_ascii_lowercase().as_str(),
                "sample" | "sample_id"
            ) {
                let col2_lc = cols.get(2).map(|s| s.to_ascii_lowercase());
                let has_r2 = matches!(
                    col2_lc.as_deref(),
                    Some(
                        "r2" | "fastq_2"
                            | "fastq2"
                            | "read2"
                            | "read_2"
                            | "mate2"
                            | "mate_2"
                            | "fq2"
                            | "fq_2"
                    )
                );
                let after_fq_idx = if has_r2 { 3usize } else { 2usize };
                let has_out_prefix = cols
                    .get(after_fq_idx)
                    .map(|s| s.to_ascii_lowercase())
                    .is_some_and(|s| {
                        matches!(
                            s.as_str(),
                            "out_prefix" | "output_prefix" | "prefix" | "out" | "output"
                        )
                    });
                let core_n = if has_out_prefix {
                    after_fq_idx + 1
                } else {
                    after_fq_idx
                };
                header_has_r2 = Some(has_r2);
                header_has_out_prefix = Some(has_out_prefix);
                if cols.len() > core_n {
                    let mut seen_extra_lc: rustc_hash::FxHashSet<String> =
                        rustc_hash::FxHashSet::default();
                    for (ci, h) in cols.iter().enumerate().skip(core_n) {
                        let clean_h = sanitize_tsv_cell(h.trim());
                        if clean_h.is_empty() {
                            continue;
                        }
                        let h_lc = clean_h.to_ascii_lowercase();
                        if RESERVED_QC_HEADERS
                            .iter()
                            .any(|&r| r.eq_ignore_ascii_case(&clean_h))
                            || ((base_cfg.db_path.is_some() || base_cfg.enable_builtin_qc)
                                && FORENSIC_QC_HEADERS
                                    .iter()
                                    .any(|&r| r.eq_ignore_ascii_case(&clean_h)))
                        {
                            return Err(LangurError::InvalidParam(format!(
                                "batch manifest extra metadata column '{clean_h}' collides with reserved cohort_qc.tsv column"
                            )));
                        }
                        if !seen_extra_lc.insert(h_lc) {
                            return Err(LangurError::InvalidParam(format!(
                                "duplicate extra metadata column '{clean_h}' in batch manifest header"
                            )));
                        }
                        extra_headers.push(clean_h);
                        extra_col_indices.push(ci);
                    }
                }
                continue;
            }
        }

        let row_no = line_idx + 1;
        let row_has_out_prefix = header_has_out_prefix.unwrap_or(true);
        let row_has_r2 = match header_has_r2 {
            Some(true) => {
                if row_has_out_prefix {
                    cols.len() >= 4
                } else {
                    cols.len() >= 3
                }
            }
            Some(false) => false,
            None => cols.len() >= 4,
        };
        let min_cols = if row_has_out_prefix { 3 } else { 2 };
        if cols.len() < min_cols {
            return Err(LangurError::InvalidParam(format!(
                "manifest line {row_no} needs at least {min_cols} columns"
            )));
        }

        let sample_name = sanitize_tsv_cell(&cols[0]);
        if sample_name.is_empty() {
            return Err(LangurError::InvalidParam(format!(
                "manifest line {row_no} has empty sample name"
            )));
        }
        if let Some(&prev_row) = seen_samples.get(&sample_name) {
            return Err(LangurError::InvalidParam(format!(
                "duplicate sample name '{sample_name}' in batch manifest (lines {prev_row} and {row_no})"
            )));
        }
        seen_samples.insert(sample_name.clone(), row_no);

        let mut scfg = base_cfg.clone();
        scfg.r1 = resolve_fastq(&cols[1]);

        if row_has_r2 {
            let r2s = cols[2].as_str();
            scfg.r2 = if r2s.is_empty() || r2s == "-" || r2s.eq_ignore_ascii_case("NA") {
                None
            } else {
                Some(resolve_fastq(r2s))
            };
        } else {
            scfg.r2 = None;
        }
        scfg.out_prefix = if row_has_out_prefix {
            PathBuf::from(&cols[if row_has_r2 { 3 } else { 2 }])
        } else {
            auto_out_dir.join(sanitize_sample_filename(&sample_name)?)
        };

        let mut row_extra: Vec<String> = Vec::with_capacity(extra_col_indices.len());
        for &ci in &extra_col_indices {
            let val = cols
                .get(ci)
                .map(|s| sanitize_tsv_cell(s))
                .filter(|s| !s.is_empty())
                .unwrap_or_else(|| "NA".to_owned());
            row_extra.push(val);
        }

        if scfg.out_prefix.as_os_str().is_empty() {
            return Err(LangurError::InvalidParam(format!(
                "manifest line {row_no} (sample '{sample_name}') has empty out_prefix"
            )));
        }

        // Detect duplicate out_prefix collisions upfront before wasting alignment work
        let norm_prefix: PathBuf = scfg.out_prefix.components().collect();
        if let Some(&prev_row) = seen_prefixes.get(&norm_prefix) {
            return Err(LangurError::InvalidParam(format!(
                "duplicate out_prefix '{}' in batch manifest (lines {prev_row} and {row_no}, sample '{sample_name}')",
                scfg.out_prefix.display()
            )));
        }
        seen_prefixes.insert(norm_prefix, row_no);

        // Fail fast if an input FASTQ does not exist
        if !scfg.r1.exists() {
            return Err(LangurError::InvalidParam(format!(
                "manifest line {row_no} (sample '{sample_name}'): R1 FASTQ not found: '{}'",
                scfg.r1.display()
            )));
        }
        if let Some(ref r2p) = scfg.r2 {
            if !r2p.exists() {
                return Err(LangurError::InvalidParam(format!(
                    "manifest line {row_no} (sample '{sample_name}'): R2 FASTQ not found: '{}'",
                    r2p.display()
                )));
            }
        }

        // Auto-create output parent directories upfront before aligning any sample
        if let Some(parent) = scfg.out_prefix.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent).map_err(|source| LangurError::IoPath {
                    path: parent.to_path_buf(),
                    source,
                })?;
            }
        }

        parsed_rows.push(BatchRow {
            row_no,
            sample_name,
            cfg: scfg,
            extra_cols: row_extra,
        });
    }

    // Resolve cohort_qc.tsv destination upfront and ensure its parent directory is creatable
    let qc_path = match qc_out {
        Some(p) => p.to_path_buf(),
        None => {
            if header_has_out_prefix == Some(false) && explicit_out_dir.is_some() {
                auto_out_dir.join("cohort_qc.tsv")
            } else {
                match manifest_path.parent() {
                    Some(p) if !p.as_os_str().is_empty() => p.join("cohort_qc.tsv"),
                    _ => PathBuf::from("cohort_qc.tsv"),
                }
            }
        }
    };
    if let Some(parent) = qc_path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|source| LangurError::IoPath {
                path: parent.to_path_buf(),
                source,
            })?;
        }
    }
    // Verify qc_path is writable upfront so read-only manifest directories fail immediately
    let qc_raw_str = qc_path.to_string_lossy();
    if qc_path.is_dir()
        || qc_raw_str
            .chars()
            .last()
            .is_some_and(std::path::is_separator)
    {
        return Err(LangurError::InvalidParam(format!(
            "cohort QC output path '{}' is a directory",
            qc_path.display()
        )));
    }
    if qc_path.symlink_metadata().is_ok() {
        std::fs::OpenOptions::new()
            .append(true)
            .open(&qc_path)
            .map_err(|source| LangurError::IoPath {
                path: qc_path.clone(),
                source,
            })?;
    } else {
        use std::sync::atomic::{AtomicU64, Ordering};
        static PROBE_SEQ: AtomicU64 = AtomicU64::new(0);
        let seq = PROBE_SEQ.fetch_add(1, Ordering::Relaxed);
        let probe = qc_path.with_extension(format!("qc_probe_{}_{}.tmp", std::process::id(), seq));
        std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&probe)
            .map_err(|source| LangurError::IoPath {
                path: qc_path.clone(),
                source,
            })?;
        let _ = std::fs::remove_file(&probe);
    }

    let batch_apa = if base_cfg.apa.enabled {
        let a = build_apa_index(idx, &base_cfg.apa)?;
        eprintln!(
            "langur quant --batch: APA index built once ({} multi-PAS genes, {} raw PAS, {} internal-priming masked)",
            a.genes.len(),
            a.total_raw_pas,
            a.masked_priming_pas,
        );
        Some(a)
    } else {
        None
    };

    let batch_ann = match base_cfg.db_path.as_ref() {
        Some(db_path) => Some(MmapAnn::open(db_path)?),
        None => None,
    };
    let batch_forensic = if let Some(ref ann) = batch_ann {
        let fdb = ForensicDb::build(idx, ann);
        eprintln!(
            "langur quant --batch: loaded {} forensic DB once ({} FP SNPs across {} genes, {} cell lines, {} microbial taxa)",
            ann.format().as_str(),
            fdb.num_fp_snps(),
            fdb.genes_with_fp_sites(),
            fdb.num_cell_lines(),
            fdb.num_microbial_taxa(),
        );
        Some(fdb)
    } else if base_cfg.enable_builtin_qc {
        let fdb = ForensicDb::from_builtin(idx);
        eprintln!(
            "langur quant --batch: built-in forensic QC active once ({} GRCh38 FP SNPs across {} genes, {} DepMap cell lines, {} microbial/viral taxa + 17 vectors; disable with --no-qc)",
            fdb.num_fp_snps(),
            fdb.genes_with_fp_sites(),
            fdb.num_cell_lines(),
            fdb.num_microbial_taxa(),
        );
        Some(fdb)
    } else {
        None
    };

    let mut results = Vec::with_capacity(parsed_rows.len());
    let mut qc_rows = Vec::with_capacity(parsed_rows.len());
    for row in parsed_rows {
        let summary = quantify_sample_inner(
            idx,
            &row.cfg,
            batch_apa.as_ref(),
            batch_forensic.as_ref(),
            Some(&row.sample_name),
        )
        .map_err(|e| {
            LangurError::InvalidParam(format!(
                "batch manifest line {} (sample '{}'): {e}",
                row.row_no, row.sample_name
            ))
        })?;
        qc_rows.push(CohortQcRow {
            sample: row.sample_name.clone(),
            total_reads: summary.total_reads,
            mapped_reads: summary.mapped_reads,
            decoy_filtered_reads: summary.decoy_filtered_reads,
            qc: summary.qc.clone(),
            out_prefix: row.cfg.out_prefix.clone(),
            extra_cols: row.extra_cols,
        });
        results.push((row.sample_name, summary));
    }

    write_cohort_qc_tsv(&qc_path, &qc_rows, &extra_headers)?;

    Ok((results, qc_path))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::{build_index_from_files, DecoyMode, IndexBuildConfig};
    use crate::seq::revcomp;

    #[test]
    fn test_stranded_auto_detects_fr_rf_and_unstranded_identically() {
        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("g.fa");
        let gtf = dir.path().join("g.gtf");
        let idx_p = dir.path().join("g.lidx");

        let mut seq = String::with_capacity(2000);
        let bases = ['A', 'C', 'G', 'T'];
        let mut x = 0x1122_3344_5566_7788u64;
        for _ in 0..2000 {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            seq.push(bases[((x >> 32) & 3) as usize]);
        }
        std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
        std::fs::write(
            &gtf,
            "chr1\tt\texon\t101\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t701\t1000\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
        )
        .unwrap();
        let icfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa, &gtf, &idx_p, &icfg).unwrap();
        let idx = MmapIndex::open(&idx_p).unwrap();

        let tx = format!("{}{}", &seq[100..400], &seq[700..1000]);
        let q80 = "I".repeat(80);
        let mut r1_rf = String::new();
        let mut r2_rf = String::new();
        let mut r1_fr = String::new();
        let mut r2_fr = String::new();
        let mut r1_un = String::new();
        let mut r2_un = String::new();
        for i in 0..40usize {
            let s = i * 5;
            let mate5 = &tx[s..s + 80];
            let mate3_rc =
                String::from_utf8(revcomp(&tx.as_bytes()[s + 140..s + 220])).unwrap();
            r1_fr.push_str(&format!("@fr{i}\n{mate5}\n+\n{q80}\n"));
            r2_fr.push_str(&format!("@fr{i}\n{mate3_rc}\n+\n{q80}\n"));
            r1_rf.push_str(&format!("@rf{i}\n{mate3_rc}\n+\n{q80}\n"));
            r2_rf.push_str(&format!("@rf{i}\n{mate5}\n+\n{q80}\n"));
            if i.is_multiple_of(2) {
                r1_un.push_str(&format!("@un{i}\n{mate5}\n+\n{q80}\n"));
                r2_un.push_str(&format!("@un{i}\n{mate3_rc}\n+\n{q80}\n"));
            } else {
                r1_un.push_str(&format!("@un{i}\n{mate3_rc}\n+\n{q80}\n"));
                r2_un.push_str(&format!("@un{i}\n{mate5}\n+\n{q80}\n"));
            }
        }

        for (tag, b1, b2, expected) in [
            ("fr", r1_fr, r2_fr, StrandMode::ForwardFR),
            ("rf", r1_rf, r2_rf, StrandMode::ReverseRF),
            ("un", r1_un, r2_un, StrandMode::Unstranded),
        ] {
            let p1 = dir.path().join(format!("{tag}_1.fq"));
            let p2 = dir.path().join(format!("{tag}_2.fq"));
            std::fs::write(&p1, b1).unwrap();
            std::fs::write(&p2, b2).unwrap();
            let mut qcfg = QuantConfig {
                r1: p1,
                r2: Some(p2),
                out_prefix: dir.path().join(format!("out_{tag}")),
                ..Default::default()
            };
            qcfg.align.strand_mode = StrandMode::Auto;
            let sum = quantify_sample(&idx, &qcfg).unwrap();
            assert_eq!(
                sum.resolved_strand_mode, expected,
                "auto-strand mismatch on {tag}"
            );
            assert_eq!(sum.mapped_reads, 40);
        }
    }

    #[test]
    fn test_batch_manifest_hardening_empty_header_collisions_tabs_and_zero_fld() {
        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("g.fa");
        let gtf = dir.path().join("g.gtf");
        let idx_p = dir.path().join("g.lidx");

        let mut seq = String::with_capacity(2000);
        let bases = ['A', 'C', 'G', 'T'];
        let mut x = 0xDEAD_BEEF_1122_3344u64;
        for _ in 0..2000 {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            seq.push(bases[((x >> 32) & 3) as usize]);
        }
        std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
        std::fs::write(
            &gtf,
            "chr1\tt\texon\t101\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t701\t1000\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
        )
        .unwrap();
        let icfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa, &gtf, &idx_p, &icfg).unwrap();
        let idx = MmapIndex::open(&idx_p).unwrap();

        let fq_empty = dir.path().join("empty.fq");
        std::fs::write(&fq_empty, "").unwrap();
        let fq_empty2 = dir.path().join("empty2.fq");
        std::fs::write(&fq_empty2, "").unwrap();

        // 1. Empty header column before non-empty extra column + short 4-col row must NOT panic!
        //    Also test embedded tab inside quoted CSV metadata cell is sanitized.
        let m1 = dir.path().join("m_empty_hdr.csv");
        let out1 = dir.path().join("s1");
        let out2 = dir.path().join("s2");
        std::fs::write(
            &m1,
            format!(
                "sample,r1,out_prefix,,condition\n\
                 S1,{},{},ignored\n\
                 S2,{},{},ignored,\"ctrl\twith_tab\"\n",
                fq_empty.display(),
                out1.display(),
                fq_empty.display(),
                out2.display()
            ),
        )
        .unwrap();
        let base_cfg = QuantConfig::default();
        let (res, qc_path) = quantify_batch_manifest_with_qc(&idx, &m1, &base_cfg, None).unwrap();
        assert_eq!(res.len(), 2);
        let qc_txt = std::fs::read_to_string(&qc_path).unwrap();
        let lines: Vec<&str> = qc_txt.lines().collect();
        assert_eq!(lines.len(), 3);
        let r1_cols: Vec<&str> = lines[1].split('\t').collect();
        let r2_cols: Vec<&str> = lines[2].split('\t').collect();
        assert_eq!(r1_cols.len(), RESERVED_QC_HEADERS.len() + 1);
        assert_eq!(r1_cols[RESERVED_QC_HEADERS.len()], "NA");
        assert_eq!(r2_cols.len(), RESERVED_QC_HEADERS.len() + 1);
        assert_eq!(r2_cols[RESERVED_QC_HEADERS.len()], "ctrl with_tab");

        // 2. Reserved QC column collision must be rejected upfront
        let m_res = dir.path().join("m_reserved.csv");
        std::fs::write(
            &m_res,
            format!(
                "sample,r1,out_prefix,Decay_3p_5p\nS1,{},{},1.0\n",
                fq_empty.display(),
                dir.path().join("r1").display()
            ),
        )
        .unwrap();
        assert!(quantify_batch_manifest_with_qc(&idx, &m_res, &base_cfg, None).is_err());

        // 3. Duplicate sample name must be rejected upfront
        let m_dup = dir.path().join("m_dup.csv");
        std::fs::write(
            &m_dup,
            format!(
                "sample,r1,out_prefix\nS1,{},{}\nS1,{},{}\n",
                fq_empty.display(),
                dir.path().join("d1").display(),
                fq_empty.display(),
                dir.path().join("d2").display()
            ),
        )
        .unwrap();
        assert!(quantify_batch_manifest_with_qc(&idx, &m_dup, &base_cfg, None).is_err());

        // 4. 0-pair mapped paired-end library must report FLD_Mean = None, FLD_SD = None (NA)
        let qcfg_pe = QuantConfig {
            r1: fq_empty.clone(),
            r2: Some(fq_empty2.clone()),
            out_prefix: dir.path().join("zero_pe"),
            ..Default::default()
        };
        let sum_zero = quantify_sample(&idx, &qcfg_pe).unwrap();
        assert!(sum_zero.qc.fld_mean.is_none());
        assert!(sum_zero.qc.fld_sd.is_none());

        // 5. `--stranded auto` on 95% FR / 5% antisense library preserves Wave-0 ~95% Strand_Sense_Pct
        let tx = format!("{}{}", &seq[100..400], &seq[700..1000]);
        let q80 = "I".repeat(80);
        let mut r1_mix = String::new();
        let mut r2_mix = String::new();
        for i in 0..40usize {
            let s = i * 5;
            let mate5 = &tx[s..s + 80];
            let mate3_rc =
                String::from_utf8(revcomp(&tx.as_bytes()[s + 140..s + 220])).unwrap();
            if i < 38 {
                r1_mix.push_str(&format!("@m{i}\n{mate5}\n+\n{q80}\n"));
                r2_mix.push_str(&format!("@m{i}\n{mate3_rc}\n+\n{q80}\n"));
            } else {
                r1_mix.push_str(&format!("@m{i}\n{mate3_rc}\n+\n{q80}\n"));
                r2_mix.push_str(&format!("@m{i}\n{mate5}\n+\n{q80}\n"));
            }
        }
        let pm1 = dir.path().join("mix_1.fq");
        let pm2 = dir.path().join("mix_2.fq");
        std::fs::write(&pm1, r1_mix).unwrap();
        std::fs::write(&pm2, r2_mix).unwrap();
        let mut qcfg_mix = QuantConfig {
            r1: pm1,
            r2: Some(pm2),
            out_prefix: dir.path().join("out_mix"),
            ..Default::default()
        };
        qcfg_mix.align.strand_mode = StrandMode::Auto;
        let sum_mix = quantify_sample(&idx, &qcfg_mix).unwrap();
        assert_eq!(sum_mix.resolved_strand_mode, StrandMode::ForwardFR);
        let spct = sum_mix.qc.strand_sense_pct.unwrap();
        assert!(
            (spct - 95.0).abs() < 1.0,
            "expected ~95.0% Wave-0 Strand_Sense_Pct under --stranded auto, got {spct:.2}%"
        );
    }
}
