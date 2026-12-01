//! End-to-end deterministic `langur quant` sample pipeline and `--batch`
//! cohort runner (loads `.lidx` once via `mmap` across all samples).

use crate::align::{
    align_paired_reads, align_single_read, AlignConfig, AlignScratch, PairedAlignOutcome,
    SingleAlignOutcome, StrandMode,
};
use crate::error::{Result, LangurError};
use crate::events::{quantify_all_events, EventConfig};
use crate::index::MmapIndex;
use crate::io::fastq::{FastqBatchReader, FastqChunk};
use crate::io::writers::{
    format_sam_line, write_gene_tpm_gz, write_isoform_tpm_gz, write_jnc_gz, write_map_gz,
    write_psi_gz, write_sam_header,
};
use crate::quant::bias::BiasModel;
use crate::quant::fld::single_end_effective_length;
use crate::quant::shard::ReadBiasObs;
use crate::quant::{
    compute_sample_qc, route_multimappers_to_stage2, sanitize_tsv_cell, solve_cc_vbem,
    write_cohort_qc_tsv, CohortQcRow, QuantShard, SampleCounts, SampleQcMetrics, VbemConfig,
    RESERVED_QC_HEADERS,
};
use rayon::prelude::*;
use smallvec::SmallVec;
use std::fs::File;
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

#[derive(Clone, Debug)]
pub struct QuantConfig {
    pub r1: PathBuf,
    pub r2: Option<PathBuf>,
    pub out_prefix: PathBuf,
    pub index_label: String,
    pub force_gz: bool,
    pub bias_correct: bool,
    pub emit_sam: bool,
    pub align: AlignConfig,
    pub vbem: VbemConfig,
    pub events: EventConfig,
    /// Number of reads (or read pairs) per sub-chunk processed in parallel (default `4096`).
    pub chunk_size: usize,
    /// Number of parallel chunks per deterministic merge wave (default `32`).
    pub chunks_per_wave: usize,
}

impl Default for QuantConfig {
    fn default() -> Self {
        Self {
            r1: PathBuf::new(),
            r2: None,
            out_prefix: PathBuf::from("./output"),
            index_label: String::from("graph.lidx"),
            force_gz: false,
            bias_correct: false,
            emit_sam: false,
            align: AlignConfig::default(),
            vbem: VbemConfig::default(),
            events: EventConfig::default(),
            chunk_size: 16384,
            chunks_per_wave: 32,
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

fn probe_strand_paired(
    idx: &MmapIndex,
    wave: &[(FastqChunk, FastqChunk)],
    cfg: &QuantConfig,
) -> (StrandMode, u64, u64) {
    probe_strand_paired_with_limit(idx, wave, cfg, AUTO_STRAND_MAX_PROBE_READS)
}

fn probe_strand_paired_with_limit(
    idx: &MmapIndex,
    wave: &[(FastqChunk, FastqChunk)],
    cfg: &QuantConfig,
    max_probe_reads: usize,
) -> (StrandMode, u64, u64) {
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
    (classify_auto_strand(tot_s, tot_a), tot_s, tot_a)
}

fn probe_strand_single(
    idx: &MmapIndex,
    wave: &[FastqChunk],
    cfg: &QuantConfig,
) -> (StrandMode, u64, u64) {
    probe_strand_single_with_limit(idx, wave, cfg, AUTO_STRAND_MAX_PROBE_READS)
}

fn probe_strand_single_with_limit(
    idx: &MmapIndex,
    wave: &[FastqChunk],
    cfg: &QuantConfig,
    max_probe_reads: usize,
) -> (StrandMode, u64, u64) {
    let mut probe_align = cfg.align.clone();
    probe_align.strand_mode = StrandMode::Unstranded;
    let mut budgets: Vec<usize> = Vec::with_capacity(wave.len());
    let mut rem = max_probe_reads;
    for c in wave {
        let take = c.len().min(rem);
        budgets.push(take);
        rem -= take;
    }
    let counts: Vec<(u64, u64)> = wave
        .par_iter()
        .zip(budgets.par_iter())
        .map_init(
            || AlignScratch::new(&probe_align),
            |scratch, (c, &take)| {
                let mut ns = 0u64;
                let mut na = 0u64;
                for i in 0..take {
                    if let SingleAlignOutcome::Mapped(alns) =
                        align_single_read(idx, c.seq(i), &probe_align, scratch)
                    {
                        if alns.len() == 1 {
                            if alns[0].read_is_sense {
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
    (classify_auto_strand(tot_s, tot_a), tot_s, tot_a)
}

/// Run complete end-to-end short-read quantification for one sample against an open `MmapIndex`.
pub fn quantify_sample(idx: &MmapIndex, cfg: &QuantConfig) -> Result<QuantSummary> {
    // Ensure output parent directory exists upfront before spending time aligning reads
    if let Some(parent) = cfg.out_prefix.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|source| LangurError::IoPath {
                path: parent.to_path_buf(),
                source,
            })?;
        }
    }

    let t_align0 = Instant::now();
    let is_paired = cfg.r2.is_some();
    let mut active_cfg = cfg.clone();
    let mut strand_resolved = cfg.align.strand_mode != StrandMode::Auto;
    let mut strand_probe_counts: Option<(u64, u64)> = None;
    let sample_counts;
    let mut locked_primer: Option<Vec<f64>> = None;
    let mut init_sc = SampleCounts::with_index_capacity(idx);

    let mut stdout_handle = if cfg.emit_sam {
        let mut h = std::io::BufWriter::new(std::io::stdout());
        write_sam_header(&mut h, idx)?;
        Some(h)
    } else {
        None
    };

    // 1. 3-stage overlapped pipeline:
    //    - Stage A: Concurrent flat-buffer R1/R2 `zlib-ng` decompression -> bounded `sync_channel(1)`
    //    - Stage B: `rayon` parallel alignment + deterministic binary-tree shard reduction (32 -> 1)
    //    - Stage C: Dedicated merger thread merges 1 reduced wave shard into `SampleCounts`
    if let Some(ref r2_path) = cfg.r2 {
        let r1_p = cfg.r1.clone();
        let r2_p = r2_path.clone();
        let force_gz = cfg.force_gz;
        let emit_sam = cfg.emit_sam;
        let chunk_size = cfg.chunk_size;
        let chunks_per_wave = cfg.chunks_per_wave;

        let (tx_wave, rx_wave) =
            std::sync::mpsc::sync_channel::<Result<Vec<(FastqChunk, FastqChunk)>>>(2);
        let pool_cap = chunks_per_wave * 4;
        let (tx_free1, rx_free1) = std::sync::mpsc::sync_channel::<FastqChunk>(pool_cap);
        let (tx_free2, rx_free2) = std::sync::mpsc::sync_channel::<FastqChunk>(pool_cap);

        let producer = std::thread::spawn(move || -> Result<()> {
            let (tx1, rx1) = std::sync::mpsc::sync_channel::<Result<FastqChunk>>(chunks_per_wave);
            let (tx2, rx2) = std::sync::mpsc::sync_channel::<Result<FastqChunk>>(chunks_per_wave);

            let t1 = std::thread::spawn(move || {
                let mut r1 = match FastqBatchReader::open(&r1_p, force_gz, emit_sam) {
                    Ok(r) => r,
                    Err(e) => {
                        let _ = tx1.send(Err(e));
                        return;
                    }
                };
                loop {
                    let mut chunk = rx_free1
                        .try_recv()
                        .unwrap_or_else(|_| FastqChunk::with_capacity(chunk_size, emit_sam));
                    match r1.fill_chunk(&mut chunk, chunk_size) {
                        Ok(()) if chunk.is_empty() => break,
                        Ok(()) => {
                            if tx1.send(Ok(chunk)).is_err() {
                                break;
                            }
                        }
                        Err(e) => {
                            let _ = tx1.send(Err(e));
                            break;
                        }
                    }
                }
            });

            let t2 = std::thread::spawn(move || {
                let mut r2 = match FastqBatchReader::open(&r2_p, force_gz, emit_sam) {
                    Ok(r) => r,
                    Err(e) => {
                        let _ = tx2.send(Err(e));
                        return;
                    }
                };
                loop {
                    let mut chunk = rx_free2
                        .try_recv()
                        .unwrap_or_else(|_| FastqChunk::with_capacity(chunk_size, emit_sam));
                    match r2.fill_chunk(&mut chunk, chunk_size) {
                        Ok(()) if chunk.is_empty() => break,
                        Ok(()) => {
                            if tx2.send(Ok(chunk)).is_err() {
                                break;
                            }
                        }
                        Err(e) => {
                            let _ = tx2.send(Err(e));
                            break;
                        }
                    }
                }
            });

            loop {
                let mut wave: Vec<(FastqChunk, FastqChunk)> = Vec::with_capacity(chunks_per_wave);
                let mut err_opt: Option<LangurError> = None;
                for _ in 0..chunks_per_wave {
                    match (rx1.recv(), rx2.recv()) {
                        (Ok(Ok(c1)), Ok(Ok(c2))) => {
                            if c1.len() != c2.len() {
                                err_opt = Some(LangurError::Fasta(
                                    "paired FASTQ files have different numbers of reads".into(),
                                ));
                                break;
                            }
                            wave.push((c1, c2));
                        }
                        (Err(_), Err(_)) => break,
                        (Ok(Err(e)), _) | (_, Ok(Err(e))) => {
                            err_opt = Some(e);
                            break;
                        }
                        _ => {
                            err_opt = Some(LangurError::Fasta(
                                "paired FASTQ files have different numbers of reads".into(),
                            ));
                            break;
                        }
                    }
                }
                if let Some(e) = err_opt {
                    let _ = tx_wave.send(Err(e));
                    break;
                }
                if wave.is_empty() {
                    break;
                }
                if tx_wave.send(Ok(wave)).is_err() {
                    break;
                }
            }
            drop(rx1);
            drop(rx2);
            let r1_join = t1.join();
            let r2_join = t2.join();
            if r1_join.is_err() || r2_join.is_err() {
                return Err(LangurError::InvalidParam(
                    "paired FASTQ reader thread panicked".into(),
                ));
            }
            Ok(())
        });

        let (tx_merge, rx_merge) = std::sync::mpsc::sync_channel::<(QuantShard, Vec<String>)>(2);
        let merger = std::thread::spawn(
            move || -> Result<(SampleCounts, Option<std::io::BufWriter<std::io::Stdout>>)> {
                for (wave_shard, sam_lines) in rx_merge {
                    init_sc.merge_shard(wave_shard);
                    if let Some(ref mut out) = stdout_handle {
                        for line in sam_lines {
                            out.write_all(line.as_bytes())?;
                        }
                    }
                }
                Ok((init_sc, stdout_handle))
            },
        );

        let mut wave_err: Option<LangurError> = None;
        for wave_res in rx_wave {
            let wave = match wave_res {
                Ok(w) => w,
                Err(e) => {
                    wave_err = Some(e);
                    break;
                }
            };
            if !strand_resolved {
                let (mut detected, mut ns, mut na) = probe_strand_paired(idx, &wave, &active_cfg);
                if ns + na < 20 {
                    // Fallback: probe the full Wave 0 if the first 50k reads had <20 unique hits
                    let (d_full, ns_full, na_full) =
                        probe_strand_paired_with_limit(idx, &wave, &active_cfg, usize::MAX);
                    detected = d_full;
                    ns = ns_full;
                    na = na_full;
                }
                let tot = ns + na;
                strand_probe_counts = Some((ns, na));
                // Always lock strand mode on Wave 0 so Wave 0 and Waves 1..N never mix strand protocols
                active_cfg.align.strand_mode = if tot >= 20 {
                    detected
                } else {
                    StrandMode::Unstranded
                };
                strand_resolved = true;
                if tot >= 20 {
                    let pct = (ns as f64 / tot as f64) * 100.0;
                    eprintln!(
                        "langur quant: --stranded auto detected {} ({pct:.1}% R1 sense over {tot} unique probe pairs)",
                        detected.as_str()
                    );
                } else {
                    eprintln!(
                        "langur quant: --stranded auto found only {tot} unique probe pairs in Wave 0; locking unstranded"
                    );
                }
            }
            let wave_cfg = &active_cfg;
            let pw_ref: Option<&[f64]> = locked_primer.as_deref();
            let wave_results: Vec<(QuantShard, Vec<String>)> = wave
                .par_iter()
                .map_init(
                    || AlignScratch::new(&wave_cfg.align),
                    |scratch, (c1, c2)| process_paired_chunk(idx, c1, c2, wave_cfg, pw_ref, scratch),
                )
                .collect();
            for (c1, c2) in wave {
                let _ = tx_free1.try_send(c1);
                let _ = tx_free2.try_send(c2);
            }
            let mut reduced = reduce_wave_shards(wave_results);
            if cfg.bias_correct && locked_primer.is_none() && reduced.0.bias.has_primer_obs() {
                let w0_model = reduced.0.bias.finalize_primer();
                reduced.0.collapse_wave0_hexamers(&w0_model.primer_weight);
                locked_primer = Some(w0_model.primer_weight);
            }
            if tx_merge.send(reduced).is_err() {
                break;
            }
        }
        drop(tx_free1);
        drop(tx_free2);
        drop(tx_merge);
        let prod_join = producer.join();
        let merger_res = merger
            .join()
            .map_err(|_| LangurError::InvalidParam("merger thread panicked".into()))?;
        let prod_res = prod_join
            .map_err(|_| LangurError::InvalidParam("FASTQ producer thread panicked".into()))?;
        prod_res?;
        if let Some(e) = wave_err {
            return Err(e);
        }
        let (merged_sc, out_h) = merger_res?;
        sample_counts = merged_sc;
        stdout_handle = out_h;
    } else {
        let r1_p = cfg.r1.clone();
        let force_gz = cfg.force_gz;
        let emit_sam = cfg.emit_sam;
        let chunk_size = cfg.chunk_size;
        let chunks_per_wave = cfg.chunks_per_wave;

        let (tx_wave, rx_wave) = std::sync::mpsc::sync_channel::<Result<Vec<FastqChunk>>>(2);
        let (tx_free, rx_free) = std::sync::mpsc::sync_channel::<FastqChunk>(chunks_per_wave * 4);
        let producer = std::thread::spawn(move || {
            let mut reader = match FastqBatchReader::open(&r1_p, force_gz, emit_sam) {
                Ok(r) => r,
                Err(e) => {
                    let _ = tx_wave.send(Err(e));
                    return;
                }
            };
            loop {
                let mut wave: Vec<FastqChunk> = Vec::with_capacity(chunks_per_wave);
                let mut err_opt: Option<LangurError> = None;
                for _ in 0..chunks_per_wave {
                    let mut chunk = rx_free
                        .try_recv()
                        .unwrap_or_else(|_| FastqChunk::with_capacity(chunk_size, emit_sam));
                    match reader.fill_chunk(&mut chunk, chunk_size) {
                        Ok(()) if chunk.is_empty() => break,
                        Ok(()) => wave.push(chunk),
                        Err(e) => {
                            err_opt = Some(e);
                            break;
                        }
                    }
                }
                if let Some(e) = err_opt {
                    let _ = tx_wave.send(Err(e));
                    break;
                }
                if wave.is_empty() {
                    break;
                }
                if tx_wave.send(Ok(wave)).is_err() {
                    break;
                }
            }
        });

        let (tx_merge, rx_merge) = std::sync::mpsc::sync_channel::<(QuantShard, Vec<String>)>(2);
        let merger = std::thread::spawn(
            move || -> Result<(SampleCounts, Option<std::io::BufWriter<std::io::Stdout>>)> {
                for (wave_shard, sam_lines) in rx_merge {
                    init_sc.merge_shard(wave_shard);
                    if let Some(ref mut out) = stdout_handle {
                        for line in sam_lines {
                            out.write_all(line.as_bytes())?;
                        }
                    }
                }
                Ok((init_sc, stdout_handle))
            },
        );

        let mut wave_err: Option<LangurError> = None;
        for wave_res in rx_wave {
            let wave = match wave_res {
                Ok(w) => w,
                Err(e) => {
                    wave_err = Some(e);
                    break;
                }
            };
            if !strand_resolved {
                let (mut detected, mut ns, mut na) = probe_strand_single(idx, &wave, &active_cfg);
                if ns + na < 20 {
                    let (d_full, ns_full, na_full) =
                        probe_strand_single_with_limit(idx, &wave, &active_cfg, usize::MAX);
                    detected = d_full;
                    ns = ns_full;
                    na = na_full;
                }
                let tot = ns + na;
                strand_probe_counts = Some((ns, na));
                active_cfg.align.strand_mode = if tot >= 20 {
                    detected
                } else {
                    StrandMode::Unstranded
                };
                strand_resolved = true;
                if tot >= 20 {
                    let pct = (ns as f64 / tot as f64) * 100.0;
                    eprintln!(
                        "langur quant: --stranded auto detected {} ({pct:.1}% sense over {tot} unique probe reads)",
                        detected.as_str()
                    );
                } else {
                    eprintln!(
                        "langur quant: --stranded auto found only {tot} unique probe reads in Wave 0; locking unstranded"
                    );
                }
            }
            let wave_cfg = &active_cfg;
            let pw_ref: Option<&[f64]> = locked_primer.as_deref();
            let wave_results: Vec<(QuantShard, Vec<String>)> = wave
                .par_iter()
                .map_init(
                    || AlignScratch::new(&wave_cfg.align),
                    |scratch, chunk| process_single_chunk(idx, chunk, wave_cfg, pw_ref, scratch),
                )
                .collect();
            for chunk in wave {
                let _ = tx_free.try_send(chunk);
            }
            let mut reduced = reduce_wave_shards(wave_results);
            if cfg.bias_correct && locked_primer.is_none() && reduced.0.bias.has_primer_obs() {
                let w0_model = reduced.0.bias.finalize_primer();
                reduced.0.collapse_wave0_hexamers(&w0_model.primer_weight);
                locked_primer = Some(w0_model.primer_weight);
            }
            if tx_merge.send(reduced).is_err() {
                break;
            }
        }
        drop(tx_free);
        drop(tx_merge);
        let prod_join = producer.join();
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
    // Warn if running unstranded (explicit default or auto fallback) on a strongly stranded library
    if active_cfg.align.strand_mode == StrandMode::Unstranded {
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

    if let Some(mut out) = stdout_handle {
        out.flush()?;
    }
    let align_secs = t_align0.elapsed().as_secs_f64();
    let t_vbem0 = Instant::now();

    // 2. Finalize deterministic post-pass FragLenDist & base transcript effective lengths (Safeguard #2)
    let mean_read_len = sample_counts.stats.mean_read_len();
    let fld = if is_paired {
        Some(sample_counts.fld.finalize((mean_read_len * 2.0).max(150.0), 40.0))
    } else {
        None
    };

    let base_eff_lens: Vec<f64> = idx
        .transcripts()
        .iter()
        .map(|t| match fld {
            Some(ref f) => f.effective_length(t.seq_len),
            None => single_end_effective_length(t.seq_len, mean_read_len),
        })
        .collect();

    // 3. Finalize 5'-hexamer primer weights (reusing deterministic Wave 0 locked primer weights
    //    paired with full-sample observed GC counts `sample_counts.bias.gc_fore`)
    let mut bias_model = if cfg.bias_correct {
        if let Some(pw) = locked_primer {
            BiasModel::with_locked_primer(pw, sample_counts.bias.gc_fore)
        } else {
            sample_counts.bias.finalize_primer()
        }
    } else {
        BiasModel::default()
    };

    // 4. Stage 1 Pass 1: Connected-Component Transcript VBEM + SQUAREM (primer-weighted)
    let mut sorted_ec_keys: Vec<SmallVec<[u32; 4]>> =
        sample_counts.ec_counts.keys().cloned().collect();
    sorted_ec_keys.sort_unstable();

    let ecs_pass1: Vec<(SmallVec<[u32; 4]>, f64)> = sorted_ec_keys
        .iter()
        .map(|k| {
            let w = sample_counts.ec_counts[k].primer_adjusted(&bias_model, cfg.bias_correct);
            (k.clone(), w)
        })
        .collect();

    let vbem_pass1 = solve_cc_vbem(idx, &ecs_pass1, base_eff_lens.clone(), &cfg.vbem, None);
    let pass1_iters = vbem_pass1.total_iters;

    // 5. Stage 1 Pass 2 (when --biascorrect): fit 20-bin GC weights against tx_expected_gc
    //    and run warm-started VBEM using primer-only `ecs_pass1` + GC-adjusted `gc_eff_lens`
    //    (avoiding GC double-counting while keeping `tx_counts` on the observed-read scale!).
    let (vbem_final, pass2_iters) = if cfg.bias_correct {
        bias_model.fit_gc_from_tx_counts(idx, &vbem_pass1.tx_counts);

        let gc_eff_lens: Vec<f64> = base_eff_lens
            .iter()
            .enumerate()
            .map(|(t, &l)| (l * bias_model.transcript_gc_capture_rate(idx, t)).max(1.0))
            .collect();

        // Under `--use-em`, 0.0 is an absorbing state so start Pass 2 fresh (no absorbing zeros from Pass 1).
        let warm_start = if cfg.vbem.use_em {
            None
        } else {
            Some(vbem_pass1.tx_counts.as_slice())
        };
        let res2 = solve_cc_vbem(
            idx,
            &ecs_pass1,
            gc_eff_lens,
            &cfg.vbem,
            warm_start,
        );
        let it2 = res2.total_iters;
        (res2, it2)
    } else {
        (vbem_pass1, 0)
    };

    // 6. Stage 1 -> Stage 2 routing (converged transcript/gene posteriors -> per-gene nodes/edges)
    let (final_nodes, final_edges) = route_multimappers_to_stage2(
        idx,
        &sample_counts,
        &vbem_final,
        &bias_model,
        cfg.bias_correct,
    );
    let vbem_secs = t_vbem0.elapsed().as_secs_f64();

    // 7. Stage 2: Local splice-graph event PSI quantification (with PCR-stack soft-capping & Inf_Var)
    let t_ev0 = Instant::now();
    let mut ev_cfg = cfg.events.clone();
    ev_cfg.allow_circ = cfg.align.allow_circ;
    ev_cfg.mean_read_len = mean_read_len;
    ev_cfg.min_anno_overhang = cfg.align.min_anno_overhang;
    ev_cfg.min_overhang = cfg.align.min_novel_overhang;

    let events = quantify_all_events(idx, &final_nodes, &final_edges, &ev_cfg);
    let events_secs = t_ev0.elapsed().as_secs_f64();

    // 7b. Compute deterministic per-sample library QC metrics
    let qc = compute_sample_qc(
        idx,
        active_cfg.align.strand_mode,
        &sample_counts.stats,
        strand_probe_counts,
        if is_paired {
            Some(&sample_counts.fld)
        } else {
            None
        },
        &sample_counts.decay_quartiles,
        &vbem_final,
        &events,
    );

    // 8. Write all 5 parallel-gzip output files
    let t_wr0 = Instant::now();
    let prefix = cfg.out_prefix.to_string_lossy();
    let psi_path = PathBuf::from(format!("{prefix}.psi.gz"));
    let g_tpm_path = PathBuf::from(format!("{prefix}.gene.tpm.gz"));
    let i_tpm_path = PathBuf::from(format!("{prefix}.isoform.tpm.gz"));
    let jnc_path = PathBuf::from(format!("{prefix}.jnc.gz"));
    let map_path = PathBuf::from(format!("{prefix}.map.gz"));

    write_psi_gz(&psi_path, idx, &events)?;
    write_gene_tpm_gz(&g_tpm_path, idx, &vbem_final)?;
    write_isoform_tpm_gz(&i_tpm_path, idx, &vbem_final)?;
    write_jnc_gz(&jnc_path, idx, &final_edges)?;
    write_map_gz(
        &map_path,
        &cfg.index_label,
        &sample_counts.stats,
        fld.as_ref(),
        &vbem_final,
        &final_nodes,
        &final_edges,
        idx,
        &qc,
    )?;
    let write_secs = t_wr0.elapsed().as_secs_f64();

    Ok(QuantSummary {
        total_reads: sample_counts.stats.total_reads,
        mapped_reads: sample_counts.stats.mapped_reads,
        multimap_reads: sample_counts.stats.multimap_reads,
        decoy_filtered_reads: sample_counts.stats.decoy_filtered_reads,
        mean_read_len,
        mean_frag_len: qc.fld_mean,
        num_events: events.len(),
        num_vbem_components: vbem_final.num_components,
        vbem_pass1_iters: pass1_iters,
        vbem_pass2_iters: pass2_iters,
        align_secs,
        vbem_secs,
        events_secs,
        write_secs,
        resolved_strand_mode: active_cfg.align.strand_mode,
        qc,
    })
}

/// Deterministically reduce a wave's shards pairwise in parallel (`(0+1), (2+3), ...`) inside
/// `rayon` until a single merged wave shard remains, preserving fixed tree order across thread counts.
fn reduce_wave_shards(mut shards: Vec<(QuantShard, Vec<String>)>) -> (QuantShard, Vec<String>) {
    if shards.is_empty() {
        return (QuantShard::default(), Vec::new());
    }
    while shards.len() > 1 {
        let mut pairs = Vec::with_capacity(shards.len().div_ceil(2));
        let mut iter = shards.into_iter();
        while let Some(a) = iter.next() {
            pairs.push((a, iter.next()));
        }
        shards = pairs
            .into_par_iter()
            .map(|((mut a_sh, mut a_sam), b_opt)| {
                if let Some((b_sh, b_sam)) = b_opt {
                    a_sh.merge_from(b_sh);
                    if !b_sam.is_empty() {
                        a_sam.extend(b_sam);
                    }
                }
                (a_sh, a_sam)
            })
            .collect();
    }
    shards.pop().unwrap()
}

fn process_single_chunk(
    idx: &MmapIndex,
    chunk: &FastqChunk,
    cfg: &QuantConfig,
    locked_primer: Option<&[f64]>,
    scratch: &mut AlignScratch,
) -> (QuantShard, Vec<String>) {
    let mut shard = QuantShard::with_chunk_hint(locked_primer.is_some() || !cfg.bias_correct, chunk.len());
    let mut sam_lines = Vec::new();

    for i in 0..chunk.len() {
        let seq = chunk.seq(i);
        shard.stats.total_reads += 1;
        shard.stats.read_len_sum += seq.len() as u64;
        shard.stats.read_len_cnt += 1;

        match align_single_read(idx, seq, &cfg.align, scratch) {
            SingleAlignOutcome::Unmapped => {}
            SingleAlignOutcome::DecoyFiltered => {
                shard.stats.decoy_filtered_reads += 1;
            }
            SingleAlignOutcome::Mapped(alns) => {
                shard.stats.mapped_reads += 1;
                let hex_buf: SmallVec<[u16; 2]>;
                let bias_obs = if !cfg.bias_correct {
                    ReadBiasObs::None
                } else if let Some(pw) = locked_primer {
                    let (w_sum, n_hex, gc_bin) = shard.bias.observe_read_fast(seq, pw);
                    let primer_w = if n_hex > 0 {
                        Some(w_sum / (n_hex as f64))
                    } else {
                        None
                    };
                    ReadBiasObs::Fast { primer_w, gc_bin }
                } else {
                    let (h, gc_bin) = shard.bias.observe_read(seq);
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
                } else {
                    shard.stats.multimap_reads += 1;
                    shard.record_single_multi(idx, &alns, bias_obs);
                }

                if cfg.emit_sam {
                    let id = chunk.id(i);
                    let qual = chunk.qual(i);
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

    (shard, sam_lines)
}

fn process_paired_chunk(
    idx: &MmapIndex,
    c1: &FastqChunk,
    c2: &FastqChunk,
    cfg: &QuantConfig,
    locked_primer: Option<&[f64]>,
    scratch: &mut AlignScratch,
) -> (QuantShard, Vec<String>) {
    let mut shard = QuantShard::with_chunk_hint(locked_primer.is_some() || !cfg.bias_correct, c1.len());
    let mut sam_lines = Vec::new();

    for i in 0..c1.len() {
        let s1 = c1.seq(i);
        let s2 = c2.seq(i);
        shard.stats.total_reads += 1;
        shard.stats.read_len_sum += (s1.len() + s2.len()) as u64;
        shard.stats.read_len_cnt += 2;

        match align_paired_reads(idx, s1, s2, &cfg.align, scratch) {
            PairedAlignOutcome::Unmapped => {}
            PairedAlignOutcome::DecoyFiltered => {
                shard.stats.decoy_filtered_reads += 1;
            }
            PairedAlignOutcome::Mapped(pairs) => {
                shard.stats.mapped_reads += 1;
                let mut hex_buf: SmallVec<[u16; 4]> = SmallVec::new();
                let bias_obs = if !cfg.bias_correct {
                    ReadBiasObs::None
                } else if let Some(pw) = locked_primer {
                    let (w1, n1, g1) = shard.bias.observe_read_fast(s1, pw);
                    let (w2, n2, g2) = shard.bias.observe_read_fast(s2, pw);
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
                    let (h1, g1) = shard.bias.observe_read(s1);
                    let (h2, g2) = shard.bias.observe_read(s2);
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
                } else {
                    shard.stats.multimap_reads += 1;
                    shard.record_paired_multi(&pairs, bias_obs);
                }

                if cfg.emit_sam {
                    let id1 = c1.id(i);
                    let q1 = c1.qual(i);
                    let id2 = c2.id(i);
                    let q2 = c2.qual(i);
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

    let mut parsed_rows: Vec<BatchRow> = Vec::new();
    let mut seen_prefixes: rustc_hash::FxHashMap<PathBuf, usize> =
        rustc_hash::FxHashMap::default();
    let mut seen_samples: rustc_hash::FxHashMap<String, usize> =
        rustc_hash::FxHashMap::default();
    let mut saw_first_content = false;
    let mut delim: Option<char> = None;
    let mut header_has_r2: Option<bool> = None;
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
                let core_n = if has_r2 { 4usize } else { 3usize };
                header_has_r2 = Some(has_r2);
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
        if cols.len() < 3 {
            return Err(LangurError::InvalidParam(format!(
                "manifest line {row_no} needs at least 3 columns (sample,r1,out_prefix or sample,r1,r2,out_prefix)"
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
        scfg.r1 = PathBuf::from(&cols[1]);

        let row_has_r2 = match header_has_r2 {
            Some(true) => cols.len() >= 4,
            Some(false) => false,
            None => cols.len() >= 4,
        };
        if row_has_r2 {
            let r2s = cols[2].as_str();
            scfg.r2 = if r2s.is_empty() || r2s == "-" || r2s.eq_ignore_ascii_case("NA") {
                None
            } else {
                Some(PathBuf::from(r2s))
            };
            scfg.out_prefix = PathBuf::from(&cols[3]);
        } else {
            scfg.r2 = None;
            scfg.out_prefix = PathBuf::from(&cols[2]);
        }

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
        None => match manifest_path.parent() {
            Some(p) if !p.as_os_str().is_empty() => p.join("cohort_qc.tsv"),
            _ => PathBuf::from("cohort_qc.tsv"),
        },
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

    let mut results = Vec::with_capacity(parsed_rows.len());
    let mut qc_rows = Vec::with_capacity(parsed_rows.len());
    for row in parsed_rows {
        let summary = quantify_sample(idx, &row.cfg).map_err(|e| {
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
        assert_eq!(r1_cols.len(), 13);
        assert_eq!(r1_cols[12], "NA");
        assert_eq!(r2_cols.len(), 13);
        assert_eq!(r2_cols[12], "ctrl with_tab");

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
