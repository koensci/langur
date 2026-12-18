//! Stage 2: Local splice-graph event PSI quantification across all Whippet motifs
//! (`CE`, `AA`, `AD`, `RI`, `TS`, `TE`, `AF`, `AL`, and `BS` with `--circ`),
//! true junction-overhang effective lengths, MAJIQ-style PCR-stack soft-capping,
//! neutral `K_1` EM / optional complex VBEM, and Beta/Dirichlet `Inf_Var` + 90% CIs.

use crate::events::gibbs::{
    sample_complex_event_gibbs_runs_with_plan, AmbigRuns, DenomPlan, GroupKind,
    DEFAULT_GIBBS_BURN_IN, DEFAULT_GIBBS_THIN,
};
use crate::events::reduce::{complexity, reduce_graph, shannon_entropy, PathEdge, ReducedPath};
use crate::graph::EdgeMotif;
use crate::index::{MmapIndex, NodeRecord};
use genomics_core::stats::{beta_inverse_cdf, digamma};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use smallvec::{smallvec, SmallVec};

#[derive(Clone, Debug)]
pub struct EventConfig {
    /// Emit circular back-splicing (`BS`) events.
    pub allow_circ: bool,
    /// Minimum relative edge weight vs max edge in gene (matches Whippet2 `0.0001`).
    pub min_edge_weight: f64,
    /// Enable MAJIQ-style PCR-stack soft-capping on novel/`RI`/`IPA` junctions (default `true`).
    pub stack_filter: bool,
    /// Minimum count threshold to trigger single-position PCR-stack soft-capping (default `10.0`).
    pub stack_min_count: f64,
    /// Effective read cap applied when single-position PCR-stack filter triggers (default `2.0`).
    pub stack_cap_reads: f64,
    /// Minimum overhang for annotated junctions (default `4`).
    pub min_anno_overhang: u32,
    /// Minimum overhang for novel junctions & stack geometry checks (default `8`).
    pub min_overhang: u32,
    /// Mean read length observed in the sample.
    pub mean_read_len: f64,
    /// Optional mean paired-end fragment length (`None` for single-end) used for exact SE/PE
    /// intron-body effective length normalization on `RI` events.
    pub mean_frag_len: Option<f64>,
    /// Optional sparse VBEM prior for complex (`K_n >= 2`) multi-path events (default `None` = neutral EM).
    pub complex_vb_prior: Option<f64>,
    /// Number of targeted two-block data-augmented Gibbs posterior draws for complex (`K_n >= 2`) events with
    /// ambiguous shared edges (default `100`; `0` disables Gibbs and uses closed-form variance).
    pub gibbs_samples: usize,
    /// Deterministic RNG seed for per-event complex Gibbs sampling (default `42`).
    pub gibbs_seed: u64,
}

impl Default for EventConfig {
    fn default() -> Self {
        Self {
            allow_circ: false,
            min_edge_weight: 0.0001,
            stack_filter: true,
            stack_min_count: 10.0,
            stack_cap_reads: 2.0,
            min_anno_overhang: 4,
            min_overhang: 8,
            mean_read_len: 100.0,
            mean_frag_len: None,
            complex_vb_prior: None,
            gibbs_samples: 100,
            gibbs_seed: 42,
        }
    }
}

/// One quantified alternative-splicing event row corresponding to `.psi.gz`
/// (exact 14 Whippet2 columns + column 15 `Inf_Var`).
#[derive(Clone, Debug)]
pub struct EventRecord {
    pub gene_id: u32,
    /// 1-based CSG node index (matching Whippet2 `.psi.gz`).
    pub node_1based: u32,
    pub chrom_id: u32,
    pub coord_start: u32,
    pub coord_end: u32,
    pub is_pos_strand: bool,
    pub event_type: &'static str, // "CE", "AA", "AD", "RI", "TS", "TE", "AF", "AL", "IPA", "BS", "NA"
    pub psi: Option<f64>,
    pub ci_lo: Option<f64>,
    pub ci_hi: Option<f64>,
    pub total_reads: f64,
    pub complexity: usize,
    pub entropy: f64,
    pub inc_paths: Vec<(Vec<u16>, f64)>, // 1-based node lists + path psi
    pub exc_paths: Vec<(Vec<u16>, f64)>,
    pub edges: Vec<(u16, u16, f64)>,     // 1-based (u, v, count)
    /// Posterior inferential variance on `Psi` (column 15 `Inf_Var`).
    pub inf_var: Option<f64>,
}

/// Quantify all splice-graph events across every gene in deterministic gene order (parallelized with `rayon`).
pub fn quantify_all_events(
    idx: &MmapIndex,
    final_nodes: &FxHashMap<(u32, u16), f64>,
    final_edges: &FxHashMap<(u32, u16, u16), (f64, u32, u32)>,
    cfg: &EventConfig,
) -> Vec<EventRecord> {
    let empty_dj: FxHashMap<(u32, u16), f64> = FxHashMap::default();
    quantify_all_events_with_double_jnc(idx, final_nodes, final_edges, &empty_dj, cfg)
}

/// Compact QC summary collected on the fly while streaming Stage-2 PSI events directly to `.psi.gz`,
/// avoiding materializing ~700k `EventRecord`s (~350 MB) in memory at once.
#[derive(Clone, Debug, Default)]
pub struct PsiEventQcSummary {
    pub num_events: usize,
    pub ri_psis: Vec<f64>,
    pub qual_ce: usize,
    pub binary_ce: usize,
}

/// Flat CSR grouping of sparse per-gene `(node_id, count)` or `(u, v, count, dpos, mstack)`
/// records (zero per-gene `Vec` mallocs, contiguous L2/L3-friendly slices).
struct GeneCsr<T> {
    offsets: Vec<u32>,
    data: Vec<T>,
}

impl<T: Copy + Default> GeneCsr<T> {
    fn from_iter<I>(n_genes: usize, iter: I) -> Self
    where
        I: Iterator<Item = (u32, T)> + Clone,
    {
        let mut counts = vec![0u32; n_genes];
        let mut total = 0usize;
        for (gid, _) in iter.clone() {
            if (gid as usize) < n_genes {
                counts[gid as usize] += 1;
                total += 1;
            }
        }
        let mut offsets = Vec::with_capacity(n_genes + 1);
        let mut acc = 0u32;
        offsets.push(0);
        for &c in &counts {
            acc += c;
            offsets.push(acc);
        }
        let mut data = vec![T::default(); total];
        let mut cursor = offsets[..n_genes].to_vec();
        for (gid, val) in iter {
            let g = gid as usize;
            if g < n_genes {
                let pos = cursor[g] as usize;
                data[pos] = val;
                cursor[g] += 1;
            }
        }
        Self { offsets, data }
    }

    #[inline]
    fn get(&self, gid: usize) -> &[T] {
        let s = self.offsets[gid] as usize;
        let e = self.offsets[gid + 1] as usize;
        &self.data[s..e]
    }
}

/// Quantify all splice-graph events with per-node double-junction overlap counts so reads spanning
/// both flanking junctions of a short microexon do not inflate `Total_Reads` or halve `Inf_Var`.
pub fn quantify_all_events_with_double_jnc(
    idx: &MmapIndex,
    final_nodes: &FxHashMap<(u32, u16), f64>,
    final_edges: &FxHashMap<(u32, u16, u16), (f64, u32, u32)>,
    final_double_jnc: &FxHashMap<(u32, u16), f64>,
    cfg: &EventConfig,
) -> Vec<EventRecord> {
    let n_genes = idx.genes().len();
    let gene_nodes = GeneCsr::from_iter(
        n_genes,
        final_nodes
            .iter()
            .filter(|(_, &cnt)| cnt > 0.0)
            .map(|(&(gid, nid), &cnt)| (gid, (nid, cnt))),
    );
    let gene_edges = GeneCsr::from_iter(
        n_genes,
        final_edges
            .iter()
            .filter(|(_, &(cnt, _, _))| cnt > 0.0)
            .map(|(&(gid, u, v), &(cnt, dpos, mstack))| (gid, (u, v, cnt, dpos, mstack))),
    );
    let gene_dj = GeneCsr::from_iter(
        n_genes,
        final_double_jnc
            .iter()
            .filter(|(_, &cnt)| cnt > 0.0)
            .map(|(&(gid, nid), &cnt)| (gid, (nid, cnt))),
    );

    let per_gene: Vec<Vec<EventRecord>> = (0..n_genes)
        .into_par_iter()
        .map(|gidx| {
            let gid = gidx as u32;
            quantify_gene_events(
                idx,
                gid,
                gene_nodes.get(gidx),
                gene_edges.get(gidx),
                gene_dj.get(gidx),
                cfg,
            )
        })
        .collect();

    let total: usize = per_gene.iter().map(Vec::len).sum();
    let mut out = Vec::with_capacity(total);
    for mut v in per_gene {
        out.append(&mut v);
    }
    out
}

/// Bounded-memory streaming Stage-2 event quantifier: schedules 16-gene units in ascending order
/// across Rayon workers with zero batch barriers (preventing straggler genes like TTN from
/// stalling other cores), reorders completed units in real time on the calling thread, invokes
/// `on_batch` in exact `0..n_genes` order, and returns the exact QC summary without ever holding
/// all ~700k `EventRecord`s in RAM.
pub fn stream_all_events_with_double_jnc<E, F>(
    idx: &MmapIndex,
    final_nodes: &FxHashMap<(u32, u16), f64>,
    final_edges: &FxHashMap<(u32, u16, u16), (f64, u32, u32)>,
    final_double_jnc: &FxHashMap<(u32, u16), f64>,
    cfg: &EventConfig,
    mut on_batch: F,
) -> std::result::Result<PsiEventQcSummary, E>
where
    F: FnMut(Vec<EventRecord>) -> std::result::Result<(), E>,
{
    use std::collections::BTreeMap;
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::mpsc;

    let n_genes = idx.genes().len();
    let gene_nodes = GeneCsr::from_iter(
        n_genes,
        final_nodes
            .iter()
            .filter(|(_, &cnt)| cnt > 0.0)
            .map(|(&(gid, nid), &cnt)| (gid, (nid, cnt))),
    );
    let gene_edges = GeneCsr::from_iter(
        n_genes,
        final_edges
            .iter()
            .filter(|(_, &(cnt, _, _))| cnt > 0.0)
            .map(|(&(gid, u, v), &(cnt, dpos, mstack))| (gid, (u, v, cnt, dpos, mstack))),
    );
    let gene_dj = GeneCsr::from_iter(
        n_genes,
        final_double_jnc
            .iter()
            .filter(|(_, &cnt)| cnt > 0.0)
            .map(|(&(gid, nid), &cnt)| (gid, (nid, cnt))),
    );

    let mut summary = PsiEventQcSummary::default();
    if n_genes == 0 {
        return Ok(summary);
    }

    let flush_events = |batch_events: Vec<EventRecord>,
                            summary: &mut PsiEventQcSummary,
                            on_batch: &mut F|
     -> std::result::Result<(), E> {
        for ev in &batch_events {
            if ev.event_type == "RI" && ev.total_reads >= 10.0 {
                if let Some(p) = ev.psi.filter(|v| v.is_finite()) {
                    summary.ri_psis.push(p);
                }
            } else if ev.event_type == "CE"
                && ev.total_reads.is_finite()
                && ev.total_reads >= 20.0
            {
                if let Some(p) = ev.psi.filter(|v| v.is_finite()) {
                    summary.qual_ce += 1;
                    if p == 0.0 || p == 1.0 {
                        summary.binary_ce += 1;
                    }
                }
            }
        }
        summary.num_events += batch_events.len();
        on_batch(batch_events)
    };

    const UNIT_GENES: usize = 16;
    let n_workers = rayon::current_num_threads().max(1);
    let target_workers = if rayon::current_thread_index().is_some() {
        n_workers.saturating_sub(1)
    } else {
        n_workers
    };
    if target_workers <= 1 || n_genes <= UNIT_GENES {
        let mut g_start = 0usize;
        while g_start < n_genes {
            let g_end = (g_start + UNIT_GENES).min(n_genes);
            let mut batch_events = Vec::new();
            for gidx in g_start..g_end {
                let gid = gidx as u32;
                batch_events.extend(quantify_gene_events(
                    idx,
                    gid,
                    gene_nodes.get(gidx),
                    gene_edges.get(gidx),
                    gene_dj.get(gidx),
                    cfg,
                ));
            }
            flush_events(batch_events, &mut summary, &mut on_batch)?;
            g_start = g_end;
        }
        return Ok(summary);
    }

    let num_units = n_genes.div_ceil(UNIT_GENES);
    let next_unit = AtomicUsize::new(0);
    // Defer intra-gene `par_iter()` until every spawned worker loop has started so a nested
    // Rayon work-steal can never pull an unclaimed outer worker loop onto an inner task's stack.
    let started_workers = AtomicUsize::new(0);
    // Count very large genes currently running intra-gene `par_iter()`; when the ordered flush
    // buffer backs up behind one, other workers cooperatively yield to steal its remaining nodes.
    let heavy_active = AtomicUsize::new(0);
    let ready_len = AtomicUsize::new(0);
    let yield_ready_threshold = 4 * target_workers;
    let (tx, rx) = mpsc::channel::<(usize, Vec<EventRecord>)>();
    let mut first_err: Option<E> = None;

    let gn_ref = &gene_nodes;
    let ge_ref = &gene_edges;
    let dj_ref = &gene_dj;
    let next_ref = &next_unit;
    let started_ref = &started_workers;
    let heavy_ref = &heavy_active;
    let ready_ref = &ready_len;

    rayon::in_place_scope(|s| {
        for _ in 0..target_workers {
            let tx_w = tx.clone();
            s.spawn(move |_| {
                started_ref.fetch_add(1, Ordering::AcqRel);
                loop {
                    if started_ref.load(Ordering::Acquire) >= target_workers
                        && ready_ref.load(Ordering::Relaxed) >= yield_ready_threshold
                    {
                        while heavy_ref.load(Ordering::Acquire) > 0 {
                            if rayon::yield_now() != Some(rayon::Yield::Executed) {
                                break;
                            }
                        }
                    }
                    let u = next_ref.fetch_add(1, Ordering::Relaxed);
                    if u >= num_units {
                        break;
                    }
                    let g_start = u * UNIT_GENES;
                    let g_end = (g_start + UNIT_GENES).min(n_genes);
                    let mut evs = Vec::new();
                    for gidx in g_start..g_end {
                        let gid = gidx as u32;
                        let allow_intra_par =
                            started_ref.load(Ordering::Acquire) >= target_workers;
                        evs.extend(quantify_gene_events_inner(
                            idx,
                            gid,
                            gn_ref.get(gidx),
                            ge_ref.get(gidx),
                            dj_ref.get(gidx),
                            cfg,
                            allow_intra_par,
                            Some(heavy_ref),
                        ));
                    }
                    if tx_w.send((u, evs)).is_err() {
                        break;
                    }
                }
            });
        }
        drop(tx);

        let mut ready: BTreeMap<usize, Vec<EventRecord>> = BTreeMap::new();
        let mut next_flush = 0usize;
        let mut pending_batch: Vec<EventRecord> = Vec::with_capacity(4096);
        while let Ok((u, evs)) = rx.recv() {
            if first_err.is_some() {
                continue;
            }
            if u == next_flush {
                pending_batch.extend(evs);
                next_flush += 1;
                while let Some(more) = ready.remove(&next_flush) {
                    pending_batch.extend(more);
                    next_flush += 1;
                }
                ready_ref.store(ready.len(), Ordering::Relaxed);
                if pending_batch.len() >= 2048 {
                    let to_flush = std::mem::take(&mut pending_batch);
                    if let Err(e) = flush_events(to_flush, &mut summary, &mut on_batch) {
                        first_err = Some(e);
                    }
                }
            } else {
                ready.insert(u, evs);
                ready_ref.store(ready.len(), Ordering::Relaxed);
            }
        }
        if first_err.is_none() && !pending_batch.is_empty() {
            if let Err(e) = flush_events(pending_batch, &mut summary, &mut on_batch) {
                first_err = Some(e);
            }
        }
    });

    if let Some(e) = first_err {
        return Err(e);
    }
    Ok(summary)
}

/// Parallel streaming variant of [`stream_all_events_with_double_jnc`] that quantifies and
/// formats each 16-gene unit into UTF-8 TSV bytes directly on the Rayon worker threads while the
/// calling thread overlaps ordered BGZF writes (zero wave barriers, zero Rayon pool contention,
/// zero `EventRecord` queuing, and 100% SHA-256 bit-identical `.psi.gz` across thread counts).
#[allow(clippy::too_many_arguments)]
pub fn stream_all_events_formatted<E, Fmt, OnBytes>(
    idx: &MmapIndex,
    final_nodes: &FxHashMap<(u32, u16), f64>,
    final_edges: &FxHashMap<(u32, u16, u16), (f64, u32, u32)>,
    final_double_jnc: &FxHashMap<(u32, u16), f64>,
    cfg: &EventConfig,
    fmt_batch: Fmt,
    mut on_bytes: OnBytes,
) -> std::result::Result<PsiEventQcSummary, E>
where
    Fmt: Fn(&[EventRecord]) -> Vec<u8> + Sync,
    OnBytes: FnMut(&[u8]) -> std::result::Result<(), E>,
{
    use std::collections::BTreeMap;
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::mpsc;

    let n_genes = idx.genes().len();
    let n_workers = rayon::current_num_threads().max(1);
    let build_nodes = || {
        GeneCsr::from_iter(
            n_genes,
            final_nodes
                .iter()
                .filter(|(_, &cnt)| cnt > 0.0)
                .map(|(&(gid, nid), &cnt)| (gid, (nid, cnt))),
        )
    };
    let build_edges = || {
        GeneCsr::from_iter(
            n_genes,
            final_edges
                .iter()
                .filter(|(_, &(cnt, _, _))| cnt > 0.0)
                .map(|(&(gid, u, v), &(cnt, dpos, mstack))| (gid, (u, v, cnt, dpos, mstack))),
        )
    };
    let build_dj = || {
        GeneCsr::from_iter(
            n_genes,
            final_double_jnc
                .iter()
                .filter(|(_, &cnt)| cnt > 0.0)
                .map(|(&(gid, nid), &cnt)| (gid, (nid, cnt))),
        )
    };
    let (gene_nodes, gene_edges, gene_dj) = if n_workers > 1 {
        let (gn, (ge, dj)) = rayon::join(build_nodes, || rayon::join(build_edges, build_dj));
        (gn, ge, dj)
    } else {
        (build_nodes(), build_edges(), build_dj())
    };

    let mut summary = PsiEventQcSummary::default();
    if n_genes == 0 {
        return Ok(summary);
    }

    let summarize_unit = |batch_events: &[EventRecord]| -> PsiEventQcSummary {
        let mut s = PsiEventQcSummary {
            num_events: batch_events.len(),
            ..Default::default()
        };
        for ev in batch_events {
            if ev.event_type == "RI" && ev.total_reads >= 10.0 {
                if let Some(p) = ev.psi.filter(|v| v.is_finite()) {
                    s.ri_psis.push(p);
                }
            } else if ev.event_type == "CE"
                && ev.total_reads.is_finite()
                && ev.total_reads >= 20.0
            {
                if let Some(p) = ev.psi.filter(|v| v.is_finite()) {
                    s.qual_ce += 1;
                    if p == 0.0 || p == 1.0 {
                        s.binary_ce += 1;
                    }
                }
            }
        }
        s
    };

    const UNIT_GENES: usize = 16;
    let target_workers = if rayon::current_thread_index().is_some() {
        n_workers.saturating_sub(1)
    } else {
        n_workers
    };
    if target_workers <= 1 || n_genes <= UNIT_GENES {
        let mut g_start = 0usize;
        while g_start < n_genes {
            let g_end = (g_start + UNIT_GENES).min(n_genes);
            let mut batch_events = Vec::new();
            for gidx in g_start..g_end {
                let gid = gidx as u32;
                batch_events.extend(quantify_gene_events(
                    idx,
                    gid,
                    gene_nodes.get(gidx),
                    gene_edges.get(gidx),
                    gene_dj.get(gidx),
                    cfg,
                ));
            }
            let unit_s = summarize_unit(&batch_events);
            summary.num_events += unit_s.num_events;
            summary.qual_ce += unit_s.qual_ce;
            summary.binary_ce += unit_s.binary_ce;
            summary.ri_psis.extend(unit_s.ri_psis);
            let bytes = fmt_batch(&batch_events);
            if !bytes.is_empty() {
                on_bytes(&bytes)?;
            }
            g_start = g_end;
        }
        return Ok(summary);
    }

    let num_units = n_genes.div_ceil(UNIT_GENES);
    let next_unit = AtomicUsize::new(0);
    let started_workers = AtomicUsize::new(0);
    let heavy_active = AtomicUsize::new(0);
    let ready_len = AtomicUsize::new(0);
    let yield_ready_threshold = 4 * target_workers;
    let (tx, rx) = mpsc::channel::<(usize, Vec<u8>, PsiEventQcSummary)>();
    let mut first_err: Option<E> = None;

    let gn_ref = &gene_nodes;
    let ge_ref = &gene_edges;
    let dj_ref = &gene_dj;
    let next_ref = &next_unit;
    let started_ref = &started_workers;
    let heavy_ref = &heavy_active;
    let ready_ref = &ready_len;
    let fmt_ref = &fmt_batch;

    rayon::in_place_scope(|s| {
        for _ in 0..target_workers {
            let tx_w = tx.clone();
            s.spawn(move |_| {
                started_ref.fetch_add(1, Ordering::AcqRel);
                loop {
                    if started_ref.load(Ordering::Acquire) >= target_workers
                        && ready_ref.load(Ordering::Relaxed) >= yield_ready_threshold
                    {
                        while heavy_ref.load(Ordering::Acquire) > 0 {
                            if rayon::yield_now() != Some(rayon::Yield::Executed) {
                                break;
                            }
                        }
                    }
                    let u = next_ref.fetch_add(1, Ordering::Relaxed);
                    if u >= num_units {
                        break;
                    }
                    let g_start = u * UNIT_GENES;
                    let g_end = (g_start + UNIT_GENES).min(n_genes);
                    let mut evs = Vec::new();
                    for gidx in g_start..g_end {
                        let gid = gidx as u32;
                        let allow_intra_par =
                            started_ref.load(Ordering::Acquire) >= target_workers;
                        evs.extend(quantify_gene_events_inner(
                            idx,
                            gid,
                            gn_ref.get(gidx),
                            ge_ref.get(gidx),
                            dj_ref.get(gidx),
                            cfg,
                            allow_intra_par,
                            Some(heavy_ref),
                        ));
                    }
                    let unit_s = summarize_unit(&evs);
                    let bytes = if evs.is_empty() {
                        Vec::new()
                    } else {
                        fmt_ref(&evs)
                    };
                    drop(evs);
                    if tx_w.send((u, bytes, unit_s)).is_err() {
                        break;
                    }
                }
            });
        }
        drop(tx);

        let mut ready: BTreeMap<usize, (Vec<u8>, PsiEventQcSummary)> = BTreeMap::new();
        let mut next_flush = 0usize;
        let emit_unit = |bytes: Vec<u8>,
                         unit_s: PsiEventQcSummary,
                         summary: &mut PsiEventQcSummary,
                         on_bytes: &mut OnBytes|
         -> std::result::Result<(), E> {
            summary.num_events += unit_s.num_events;
            summary.qual_ce += unit_s.qual_ce;
            summary.binary_ce += unit_s.binary_ce;
            summary.ri_psis.extend(unit_s.ri_psis);
            if !bytes.is_empty() {
                on_bytes(&bytes)?;
            }
            Ok(())
        };
        while let Ok((u, bytes, unit_s)) = rx.recv() {
            if first_err.is_some() {
                continue;
            }
            if u == next_flush {
                if let Err(e) = emit_unit(bytes, unit_s, &mut summary, &mut on_bytes) {
                    first_err = Some(e);
                    continue;
                }
                next_flush += 1;
                while let Some((mb, ms)) = ready.remove(&next_flush) {
                    if first_err.is_none() {
                        if let Err(e) = emit_unit(mb, ms, &mut summary, &mut on_bytes) {
                            first_err = Some(e);
                        }
                    }
                    next_flush += 1;
                }
                ready_ref.store(ready.len(), Ordering::Relaxed);
            } else {
                ready.insert(u, (bytes, unit_s));
                ready_ref.store(ready.len(), Ordering::Relaxed);
            }
        }
    });

    if let Some(e) = first_err {
        return Err(e);
    }
    Ok(summary)
}

/// Apply MAJIQ-style single-position PCR-stack soft-capping ONLY to novel or RI/IPA-touching
/// junctions when read geometry allows multiple overhang positions (`mean_read_len >= 2*min_ov + 4`).
/// Annotated non-RI/non-IPA junctions are NEVER capped.
#[inline]
pub fn apply_pcr_stack_cap(
    count: f64,
    distinct_pos: u32,
    is_annotated: bool,
    touches_ri: bool,
    cfg: &EventConfig,
) -> f64 {
    if !cfg.stack_filter {
        return count;
    }
    if is_annotated && !touches_ri {
        return count;
    }
    let geometry_allows_multi = cfg.mean_read_len >= (2 * cfg.min_overhang + 4) as f64;
    if geometry_allows_multi && distinct_pos == 1 && count >= cfg.stack_min_count {
        count.min(cfg.stack_cap_reads)
    } else {
        count
    }
}

#[inline]
fn nodes_contiguous_psi(prev: &NodeRecord, next: &NodeRecord, is_pos_strand: bool) -> bool {
    if is_pos_strand {
        prev.genomic_coord + prev.len == next.genomic_coord
    } else {
        next.genomic_coord + next.len == prev.genomic_coord
    }
}

#[inline]
fn has_anno_outgoing(anno_jncs: &[crate::index::AnnoJunctionRecord], node: u16) -> bool {
    let p = anno_jncs.partition_point(|j| j.src_node < node);
    for j in &anno_jncs[p..] {
        if j.src_node != node {
            break;
        }
        if j.dst_node > node {
            return true;
        }
    }
    false
}

#[inline]
fn has_anno_incoming(anno_jncs_by_dst: &[crate::index::AnnoJunctionRecord], node: u16) -> bool {
    let p = anno_jncs_by_dst.partition_point(|j| j.dst_node < node);
    for j in &anno_jncs_by_dst[p..] {
        if j.dst_node != node {
            break;
        }
        if j.src_node < node {
            return true;
        }
    }
    false
}

/// Compute true junction-overhang effective length for an edge `(u, v)`.
///
/// Walks contiguous upstream exonic nodes from `u` (stopping at `rlen` or an upstream splice
/// acceptor) and contiguous downstream exonic nodes from `v` (stopping at `rlen` or a
/// downstream splice donor), and models exact double-junction overhang shrinkage whenever a
/// spliced microexon's contiguous exonic extent is strictly shorter than `min_ov` (so no
/// single-junction read can terminate inside the microexon and every read must clear both
/// flanking splice overhangs simultaneously).
#[inline]
pub fn edge_effective_length(
    nodes: &[NodeRecord],
    is_pos_strand: bool,
    u: u16,
    v: u16,
    is_annotated: bool,
    cfg: &EventConfig,
) -> f64 {
    edge_effective_length_with_jncs(nodes, None, None, is_pos_strand, u, v, is_annotated, cfg)
}

/// Exact junction-overhang effective length using optional per-gene annotated junction slices
/// (`anno_jncs` sorted by `(src, dst)` and `anno_jncs_by_dst` sorted by `(dst, src)`) to resolve
/// annotated vs novel partner overhangs on ultra-short (`len < min_ov`) microexons.
#[allow(clippy::too_many_arguments)]
#[inline]
pub fn edge_effective_length_with_jncs(
    nodes: &[NodeRecord],
    anno_jncs: Option<&[crate::index::AnnoJunctionRecord]>,
    anno_jncs_by_dst: Option<&[crate::index::AnnoJunctionRecord]>,
    is_pos_strand: bool,
    u: u16,
    v: u16,
    is_annotated: bool,
    cfg: &EventConfig,
) -> f64 {
    let rlen = cfg.mean_read_len;
    let is_contiguous =
        v == u + 1 && nodes_contiguous_psi(&nodes[u as usize], &nodes[v as usize], is_pos_strand);
    let min_ov = if is_contiguous {
        1.0
    } else if is_annotated {
        cfg.min_anno_overhang as f64
    } else {
        cfg.min_overhang as f64
    };
    let ref_span = (rlen - 2.0 * (cfg.min_anno_overhang as f64) + 1.0).max(1.0);

    // Walk contiguous upstream exonic extent ending at u's 3' boundary
    let mut cu = 0.0f64;
    let mut cur_u = u as usize;
    let mut hit_acceptor = false;
    loop {
        cu += nodes[cur_u].len as f64;
        if nodes[cur_u].left_edge().is_acceptor() {
            hit_acceptor = true;
            break;
        }
        if cu >= rlen {
            break;
        }
        if cur_u > 0 && nodes_contiguous_psi(&nodes[cur_u - 1], &nodes[cur_u], is_pos_strand) {
            cur_u -= 1;
        } else {
            break;
        }
    }

    // Walk contiguous downstream exonic extent starting at v's 5' boundary
    let mut cv = 0.0f64;
    let mut cur_v = v as usize;
    let mut hit_donor = false;
    loop {
        cv += nodes[cur_v].len as f64;
        if nodes[cur_v].right_edge().is_donor() {
            hit_donor = true;
            break;
        }
        if cv >= rlen {
            break;
        }
        if cur_v + 1 < nodes.len()
            && nodes_contiguous_psi(&nodes[cur_v], &nodes[cur_v + 1], is_pos_strand)
        {
            cur_v += 1;
        } else {
            break;
        }
    }

    // Exact double-junction overhang shrinkage for ultra-short microexons (extent < min_ov):
    // single-junction reads ending inside the microexon cannot satisfy `min_ov`, so every read
    // crossing `(u, v)` must also traverse the opposite HARD (non-contiguous) splice boundary
    // with its partner overhang. Guarding on `hard_left` / `hard_right` avoids falsely shrinking
    // soft contiguous AA/AD/RI sub-nodes where reads can walk contiguously across the boundary.
    let hard_left =
        cur_u == 0 || !nodes_contiguous_psi(&nodes[cur_u - 1], &nodes[cur_u], is_pos_strand);
    let hard_right = cur_v + 1 >= nodes.len()
        || !nodes_contiguous_psi(&nodes[cur_v], &nodes[cur_v + 1], is_pos_strand);
    let mut l_min = min_ov;
    let mut r_min = min_ov;
    if !is_contiguous && hit_acceptor && hard_left && cu < min_ov {
        let m_in = match anno_jncs_by_dst {
            Some(jncs_dst) => {
                if has_anno_incoming(jncs_dst, cur_u as u16) {
                    cfg.min_anno_overhang as f64
                } else {
                    cfg.min_overhang as f64
                }
            }
            None => min_ov,
        };
        l_min = l_min.max(cu + m_in);
        r_min = r_min.max(m_in - cu);
    }
    if !is_contiguous && hit_donor && hard_right && cv < min_ov {
        let m_out = match anno_jncs {
            Some(jncs_src) => {
                if has_anno_outgoing(jncs_src, cur_v as u16) {
                    cfg.min_anno_overhang as f64
                } else {
                    cfg.min_overhang as f64
                }
            }
            None => min_ov,
        };
        r_min = r_min.max(cv + m_out);
        l_min = l_min.max(m_out - cv);
    }

    let max_span = (rlen - l_min - r_min + 1.0).max(1.0);
    let max_side_u = (rlen - r_min).max(1.0);
    let max_side_v = (rlen - l_min).max(1.0);

    // If `u` is an internal microexon preceded only by a short terminal exon (total upstream
    // exonic span < max_side_u - cu), cap `lu` by the true available upstream exonic extent
    // (early-exiting as soon as `tot >= max_side_u` for O(1) cost on large multi-exon genes),
    // and symmetrically cap `lv` for short downstream terminal flanks.
    let lu = if hit_acceptor {
        if cur_u > 0 && cu < max_side_u {
            let mut tot = cu;
            for n in nodes[..cur_u].iter().rev() {
                tot += n.len as f64;
                if tot >= max_side_u {
                    tot = max_side_u;
                    break;
                }
            }
            tot
        } else {
            max_side_u
        }
    } else {
        cu.min(max_side_u)
    };
    let lv = if hit_donor {
        if cur_v + 1 < nodes.len() && cv < max_side_v {
            let mut tot = cv;
            for n in &nodes[cur_v + 1..] {
                tot += n.len as f64;
                if tot >= max_side_v {
                    tot = max_side_v;
                    break;
                }
            }
            tot
        } else {
            max_side_v
        }
    } else {
        cv.min(max_side_v)
    };

    let avail = (lu + lv - rlen + 1.0).clamp(1.0, max_span);
    (avail / ref_span).max(0.15)
}

/// Minimum active forward edges in a gene before exposing per-node intra-gene Rayon parallelism.
const INTRA_GENE_PAR_MIN_EDGES: usize = 16;
/// Minimum active forward edges in a gene before marking it as heavy for cooperative worker yielding.
const HEAVY_GENE_YIELD_MIN_EDGES: usize = 64;

#[derive(Clone, Copy)]
enum GeneNodeTask {
    Empty(usize),
    TandemUtr { start_idx: usize, motif: EdgeMotif },
    Spliced { node: u16, motif: EdgeMotif },
}

enum GeneTaskOutput {
    One(EventRecord),
    Many(Vec<EventRecord>),
}

struct ActiveCounterGuard<'a>(&'a std::sync::atomic::AtomicUsize);

impl Drop for ActiveCounterGuard<'_> {
    #[inline]
    fn drop(&mut self) {
        self.0.fetch_sub(1, std::sync::atomic::Ordering::Release);
    }
}

#[inline]
fn tandem_utr_span(
    nodes: &[NodeRecord],
    start_idx: usize,
    motif: EdgeMotif,
) -> (usize, bool, usize) {
    let n_nodes = nodes.len();
    let mut cur = start_idx;
    while cur < n_nodes && nodes[cur].motif() == motif {
        cur += 1;
    }
    let emit_anchor_ts = motif == EdgeMotif::TS
        && cur < n_nodes
        && nodes[cur].motif() == EdgeMotif::NA
        && !(cur + 1 < n_nodes && nodes[cur + 1].motif() == EdgeMotif::TE);
    let next_i = if emit_anchor_ts { cur + 1 } else { cur };
    (cur, emit_anchor_ts, next_i)
}

fn quantify_gene_events(
    idx: &MmapIndex,
    gene_id: u32,
    node_counts_raw: &[(u16, f64)],
    edge_counts_raw: &[(u16, u16, f64, u32, u32)],
    node_double_jnc_raw: &[(u16, f64)],
    cfg: &EventConfig,
) -> Vec<EventRecord> {
    quantify_gene_events_inner(
        idx,
        gene_id,
        node_counts_raw,
        edge_counts_raw,
        node_double_jnc_raw,
        cfg,
        true,
        None,
    )
}

#[allow(clippy::too_many_arguments)]
fn quantify_gene_events_inner(
    idx: &MmapIndex,
    gene_id: u32,
    node_counts_raw: &[(u16, f64)],
    edge_counts_raw: &[(u16, u16, f64, u32, u32)],
    node_double_jnc_raw: &[(u16, f64)],
    cfg: &EventConfig,
    allow_intra_par: bool,
    heavy_active: Option<&std::sync::atomic::AtomicUsize>,
) -> Vec<EventRecord> {
    let gene = &idx.genes()[gene_id as usize];
    let nodes = idx.gene_nodes(gene_id);
    let n_nodes = nodes.len();
    if n_nodes <= 1 {
        return Vec::new();
    }
    let anno_jncs = idx.gene_anno_junctions(gene_id);
    let anno_jncs_by_dst = idx.gene_anno_junctions_by_dst(gene_id);

    // Build local node count & double-junction overlap slices for O(1) lookup
    let mut local_node_cnt = vec![0.0f64; n_nodes];
    for &(nid, c) in node_counts_raw {
        if (nid as usize) < n_nodes {
            local_node_cnt[nid as usize] += c;
        }
    }
    let mut local_double_jnc = vec![0.0f64; n_nodes];
    for &(nid, c) in node_double_jnc_raw {
        if (nid as usize) < n_nodes {
            local_double_jnc[nid as usize] += c;
        }
    }

    // Separate linear forward edges (u < v) from circular back-splice edges (u >= v)
    let mut linear_edges: Vec<PathEdge> = Vec::new();
    let mut circ_edges: Vec<(u16, u16, f64)> = Vec::new();

    for &(u, v, raw_cnt, dpos, _mstack) in edge_counts_raw {
        if (u as usize) >= n_nodes || (v as usize) >= n_nodes {
            continue;
        }
        if u < v {
            let is_contiguous = v == u + 1
                && nodes_contiguous_psi(
                    &nodes[u as usize],
                    &nodes[v as usize],
                    gene.is_pos_strand(),
                );
            let is_anno = is_contiguous
                || anno_jncs
                    .binary_search_by_key(&(u, v), |j| (j.src_node, j.dst_node))
                    .is_ok();
            let touches_ipa = matches!(nodes[u as usize].motif(), EdgeMotif::IPA)
                || matches!(nodes[v as usize].motif(), EdgeMotif::IPA);
            let adj_cnt = apply_pcr_stack_cap(raw_cnt, dpos, is_anno, touches_ipa, cfg);
            let eff_len = edge_effective_length_with_jncs(
                nodes,
                Some(anno_jncs),
                Some(anno_jncs_by_dst),
                gene.is_pos_strand(),
                u,
                v,
                is_anno,
                cfg,
            );
            linear_edges.push(PathEdge {
                src: u,
                dst: v,
                count: adj_cnt,
                eff_len,
            });
        } else if cfg.allow_circ {
            let adj_cnt = apply_pcr_stack_cap(raw_cnt, dpos, false, false, cfg);
            circ_edges.push((u, v, adj_cnt));
        }
    }
    linear_edges.sort_unstable_by_key(|e| (e.src, e.dst));
    circ_edges.sort_unstable_by_key(|e| (e.0, e.1));

    let max_edge_val = linear_edges
        .iter()
        .map(|e| e.count)
        .fold(0.0f64, f64::max);

    let mut out = if allow_intra_par
        && linear_edges.len() >= INTRA_GENE_PAR_MIN_EDGES
        && max_edge_val > 0.0
        && n_nodes >= 4
        && rayon::current_num_threads() > 1
    {
        let mut tasks: Vec<GeneNodeTask> = Vec::with_capacity(n_nodes);
        let mut active_tasks = 0usize;
        let mut i = 0usize;
        while i < n_nodes {
            let motif = nodes[i].motif();
            let next_is_te = i + 1 < n_nodes && nodes[i + 1].motif() == EdgeMotif::TE;
            match motif {
                EdgeMotif::NA => {
                    if !next_is_te {
                        tasks.push(GeneNodeTask::Empty(i));
                    }
                    i += 1;
                }
                EdgeMotif::TS | EdgeMotif::TE => {
                    tasks.push(GeneNodeTask::TandemUtr {
                        start_idx: i,
                        motif,
                    });
                    active_tasks += 1;
                    let (_, _, next_i) = tandem_utr_span(nodes, i, motif);
                    i = next_i.max(i + 1);
                }
                _ => {
                    tasks.push(GeneNodeTask::Spliced {
                        node: i as u16,
                        motif,
                    });
                    active_tasks += 1;
                    i += 1;
                }
            }
        }
        if active_tasks >= 2 {
            let _guard = if linear_edges.len() >= HEAVY_GENE_YIELD_MIN_EDGES {
                heavy_active.map(|h| {
                    h.fetch_add(1, std::sync::atomic::Ordering::Release);
                    ActiveCounterGuard(h)
                })
            } else {
                None
            };
            let results: Vec<GeneTaskOutput> = tasks
                .par_iter()
                .with_max_len(1)
                .map(|&task| match task {
                    GeneNodeTask::Empty(idx_i) => GeneTaskOutput::One(empty_event(
                        gene_id,
                        gene,
                        nodes,
                        idx_i,
                        EdgeMotif::NA.as_str(),
                    )),
                    GeneNodeTask::TandemUtr { start_idx, motif } => {
                        let (evts, _) = quantify_tandem_utr(
                            gene_id,
                            gene,
                            nodes,
                            &local_node_cnt,
                            &linear_edges,
                            start_idx,
                            motif,
                            cfg,
                        );
                        GeneTaskOutput::Many(evts)
                    }
                    GeneNodeTask::Spliced { node, motif } => {
                        GeneTaskOutput::One(quantify_spliced_node_with_body(
                            gene_id,
                            gene,
                            nodes,
                            &linear_edges,
                            max_edge_val,
                            node,
                            motif,
                            local_node_cnt[node as usize],
                            local_double_jnc[node as usize],
                            cfg,
                        ))
                    }
                })
                .collect();
            let total_evts: usize = results
                .iter()
                .map(|r| match r {
                    GeneTaskOutput::One(_) => 1,
                    GeneTaskOutput::Many(v) => v.len(),
                })
                .sum();
            let mut v = Vec::with_capacity(total_evts + circ_edges.len());
            for r in results {
                match r {
                    GeneTaskOutput::One(evt) => v.push(evt),
                    GeneTaskOutput::Many(evts) => v.extend(evts),
                }
            }
            v
        } else {
            let mut v = Vec::with_capacity(n_nodes);
            for task in tasks {
                match task {
                    GeneNodeTask::Empty(idx_i) => {
                        v.push(empty_event(
                            gene_id,
                            gene,
                            nodes,
                            idx_i,
                            EdgeMotif::NA.as_str(),
                        ));
                    }
                    GeneNodeTask::TandemUtr { start_idx, motif } => {
                        let (evts, _) = quantify_tandem_utr(
                            gene_id,
                            gene,
                            nodes,
                            &local_node_cnt,
                            &linear_edges,
                            start_idx,
                            motif,
                            cfg,
                        );
                        v.extend(evts);
                    }
                    GeneNodeTask::Spliced { node, motif } => {
                        v.push(quantify_spliced_node_with_body(
                            gene_id,
                            gene,
                            nodes,
                            &linear_edges,
                            max_edge_val,
                            node,
                            motif,
                            local_node_cnt[node as usize],
                            local_double_jnc[node as usize],
                            cfg,
                        ));
                    }
                }
            }
            v
        }
    } else {
        let mut v = Vec::new();
        let mut i = 0usize;

        while i < n_nodes {
            let motif = nodes[i].motif();
            let next_is_te = i + 1 < n_nodes && nodes[i + 1].motif() == EdgeMotif::TE;

            match motif {
                EdgeMotif::NA => {
                    if !next_is_te {
                        v.push(empty_event(gene_id, gene, nodes, i, motif.as_str()));
                    }
                    i += 1;
                }
                EdgeMotif::TS | EdgeMotif::TE => {
                    let (evts, next_i) = quantify_tandem_utr(
                        gene_id,
                        gene,
                        nodes,
                        &local_node_cnt,
                        &linear_edges,
                        i,
                        motif,
                        cfg,
                    );
                    v.extend(evts);
                    i = next_i.max(i + 1);
                }
                _ => {
                    // Spliced / boundary event: CE, AA, AD, RI, AF, AL, IPA
                    let evt = quantify_spliced_node_with_body(
                        gene_id,
                        gene,
                        nodes,
                        &linear_edges,
                        max_edge_val,
                        i as u16,
                        motif,
                        local_node_cnt[i],
                        local_double_jnc[i],
                        cfg,
                    );
                    v.push(evt);
                    i += 1;
                }
            }
        }
        v
    };

    // Emit back-splicing (BS) events when `--circ` is enabled
    if cfg.allow_circ && !circ_edges.is_empty() {
        for (u, v, bs_cnt) in circ_edges {
            // Linear reads flanking the two circularized exon boundaries (`upstream -> v` and
            // `u -> downstream`): internal circularized spans have 2 linear flanking splice sites
            // per linear transcript (scale by 0.5), whereas terminal exons with only one spliceable
            // flank (`v == 0` / non-acceptor or `u == n_nodes - 1` / non-donor) have only 1 flank.
            let lin_raw: f64 = linear_edges
                .iter()
                .filter(|e| (e.src == u && e.dst > u) || (e.dst == v && e.src < v))
                .map(|e| e.count)
                .sum();
            let has_left_flank = v > 0 && nodes[v as usize].left_edge().is_acceptor();
            let has_right_flank =
                ((u as usize) + 1 < n_nodes) && nodes[u as usize].right_edge().is_donor();
            let lin_scale = if has_left_flank && has_right_flank {
                0.5
            } else {
                1.0
            };
            let lin_cnt = lin_scale * lin_raw;
            let total = bs_cnt + lin_cnt;
            let (coord_s, coord_e) = if gene.is_pos_strand() {
                (
                    nodes[v as usize].genomic_coord,
                    nodes[u as usize].genomic_coord + nodes[u as usize].len.saturating_sub(1),
                )
            } else {
                (
                    nodes[u as usize].genomic_coord,
                    nodes[v as usize].genomic_coord + nodes[v as usize].len.saturating_sub(1),
                )
            };
            let psi = if total > 0.0 { Some(bs_cnt / total) } else { None };
            let (ci_lo, ci_hi, inf_var) = match psi {
                Some(p) => {
                    let (lo, hi) = beta_posterior_ci_90(p, total);
                    (Some(lo), Some(hi), Some(beta_posterior_var(p, total)))
                }
                None => (None, None, None),
            };
            out.push(EventRecord {
                gene_id,
                node_1based: (v as u32) + 1,
                chrom_id: gene.chrom_id,
                coord_start: coord_s,
                coord_end: coord_e,
                is_pos_strand: gene.is_pos_strand(),
                event_type: "BS",
                psi,
                ci_lo,
                ci_hi,
                total_reads: total,
                complexity: if lin_cnt > 0.0 { 1 } else { 0 },
                entropy: psi.map_or(0.0, |p| shannon_entropy(&[p, 1.0 - p])),
                inc_paths: vec![(vec![u + 1, v + 1], psi.unwrap_or(0.0))],
                exc_paths: Vec::new(),
                edges: vec![(u + 1, v + 1, bs_cnt)],
                inf_var,
            });
        }
    }

    out
}

/// Compute guarded, length-normalized intron-body `(body_cnt, body_eff_len, missing_bnd_eff_len)`
/// for a clean retained-intron (`EdgeMotif::RI`) node.
///
/// Pools strictly internal intron-body reads (`local_node_cnt[ri_node]`) on the exact same
/// `ref_span`-normalized scale as junction edges (`rMATS-turbo JCEC`-style, accounting for SE vs
/// PE fragment geometry), while guarding against:
/// 1. Unannotated internal snoRNAs / ncRNAs / cryptic exons (zero boundary reads -> zero body
///    weight; extreme body-vs-boundary density spike `> max(5 * bnd_rate, 4-sigma Poisson upper
///    bound)` -> smoothly attenuated / zeroed so boundary-only rate governs).
/// 2. 5'-IPA / co-transcriptional pre-mRNA bleed (when only one contiguous boundary has reads,
///    `missing_bnd_eff_len` accounts for the unobserved opposite boundary alongside the body).
#[allow(clippy::too_many_arguments)]
fn compute_ri_body_contribution(
    nodes: &[NodeRecord],
    is_pos_strand: bool,
    node: u16,
    raw_body_cnt: f64,
    inc_in_val: f64,
    inc_out_val: f64,
    inc_edges: &[PathEdge],
    cfg: &EventConfig,
) -> (f64, f64, f64) {
    let r = node as usize;
    if r == 0 || r + 1 >= nodes.len() {
        return (0.0, 0.0, 0.0);
    }
    let left_contig = nodes_contiguous_psi(&nodes[r - 1], &nodes[r], is_pos_strand);
    let right_contig = nodes_contiguous_psi(&nodes[r], &nodes[r + 1], is_pos_strand);
    if !left_contig || !right_contig {
        return (0.0, 0.0, 0.0);
    }

    let bnd_cnt = inc_in_val + inc_out_val;
    if bnd_cnt <= 0.0 {
        return (0.0, 0.0, 0.0);
    }

    let rlen = cfg.mean_read_len.max(1.0);
    let ov = cfg.min_anno_overhang as f64;
    let ri_len = nodes[r].len as f64;
    let ref_se = (rlen - 2.0 * ov + 1.0).max(1.0);
    let (s_eff, b_eff_raw, single_bnd_eff) = match cfg.mean_frag_len {
        Some(f) if f.is_finite() && f > rlen => {
            let s_pe = (f - 2.0 * ov + 1.0).min(2.0 * ref_se).max(1.0);
            let b_pe = if ri_len >= rlen {
                (ri_len - rlen + 1.0) + (f - 2.0 * rlen + 1.0).max(0.0)
            } else {
                0.0
            };
            let e_pe = (f - 1.0).min(2.0 * (rlen - 1.0).max(1.0)).max(1.0);
            (s_pe, b_pe, e_pe / s_pe)
        }
        _ => {
            let b_se = (ri_len - rlen + 1.0).max(0.0);
            let e_se = (rlen - 1.0).max(1.0);
            (ref_se, b_se, e_se / ref_se)
        }
    };

    let has_left_contig_edge = inc_edges.iter().any(|e| e.src == node - 1 && e.dst == node);
    let has_right_contig_edge = inc_edges.iter().any(|e| e.src == node && e.dst == node + 1);
    let missing_bnd_eff = if has_left_contig_edge ^ has_right_contig_edge {
        single_bnd_eff
    } else {
        0.0
    };

    if b_eff_raw <= 0.0 {
        return (0.0, 0.0, missing_bnd_eff);
    }

    let body_eff_len = b_eff_raw / s_eff;
    let body_cnt = raw_body_cnt.max(0.0);
    let two_bnd_eff = (2.0 * single_bnd_eff).max(1.0);
    let bnd_rate = bnd_cnt / two_bnd_eff;
    let body_rate = body_cnt / body_eff_len;

    let bnd_rate_hi = (bnd_cnt + 4.0 * bnd_cnt.sqrt() + 6.0) / two_bnd_eff;
    let spike_cap = (5.0 * bnd_rate).max(bnd_rate_hi);
    if body_rate <= spike_cap {
        (body_cnt, body_eff_len, missing_bnd_eff)
    } else if body_rate >= 5.0 * spike_cap {
        (0.0, 0.0, missing_bnd_eff)
    } else {
        let w = (spike_cap / body_rate).powi(2);
        (body_cnt * w, body_eff_len * w, missing_bnd_eff)
    }
}

#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn quantify_spliced_node(
    gene_id: u32,
    gene: &crate::index::GeneRecord,
    nodes: &[NodeRecord],
    all_edges: &[PathEdge],
    max_edge_val: f64,
    node: u16,
    motif: EdgeMotif,
    double_jnc_cnt: f64,
    cfg: &EventConfig,
) -> EventRecord {
    quantify_spliced_node_with_body(
        gene_id,
        gene,
        nodes,
        all_edges,
        max_edge_val,
        node,
        motif,
        0.0,
        double_jnc_cnt,
        cfg,
    )
}

#[allow(clippy::too_many_arguments)]
fn quantify_spliced_node_with_body(
    gene_id: u32,
    gene: &crate::index::GeneRecord,
    nodes: &[NodeRecord],
    all_edges: &[PathEdge],
    max_edge_val: f64,
    node: u16,
    motif: EdgeMotif,
    node_body_cnt: f64,
    double_jnc_cnt: f64,
    cfg: &EventConfig,
) -> EventRecord {
    if all_edges.is_empty() || max_edge_val <= 0.0 {
        return empty_event(gene_id, gene, nodes, node as usize, motif.as_str());
    }

    let mut inc_edges: Vec<PathEdge> = Vec::new();
    let mut exc_edges: Vec<PathEdge> = Vec::new();
    let mut local_edges: Vec<PathEdge> = Vec::new();
    let mut connecting_val = 0.0f64;
    let mut inc_in_val = 0.0f64;
    let mut inc_out_val = 0.0f64;
    let mut spanning_val = 0.0f64;

    for &e in all_edges {
        if e.count / max_edge_val < cfg.min_edge_weight {
            continue;
        }
        if e.src == node || e.dst == node {
            inc_edges.push(e);
            local_edges.push(e);
            connecting_val += e.count;
            if e.dst == node {
                inc_in_val += e.count;
            } else {
                inc_out_val += e.count;
            }
        } else if e.src < node && node < e.dst {
            exc_edges.push(e);
            local_edges.push(e);
            spanning_val += e.count;
        }
    }

    let (ri_body_cnt, ri_body_eff_len, ri_missing_bnd_eff) = if motif == EdgeMotif::RI {
        compute_ri_body_contribution(
            nodes,
            gene.is_pos_strand(),
            node,
            node_body_cnt,
            inc_in_val,
            inc_out_val,
            &inc_edges,
            cfg,
        )
    } else {
        (0.0, 0.0, 0.0)
    };
    let ri_extra_eff_len = ri_body_eff_len + ri_missing_bnd_eff;

    // Deduplicate physical reads/fragments that simultaneously traversed BOTH an incoming edge
    // `(u, node)` and an outgoing edge `(node, w)` (e.g. double-junction microexon reads):
    // - `total_reads` reports physical distinct reads (`S1 + S2 + D + Y` + RI body reads) instead of `S1 + S2 + 2D + Y`.
    // - `n_inc_eff = X^2 / (X + 2D)` gives the exact Poisson-sum variance-equivalent inclusion count
    //   (`Var(S1 + S2 + 2D) = S1 + S2 + 4D = X + 2D`), matching `D` at 100% overlap and `X` at 0% overlap.
    let d_eff = double_jnc_cnt.max(0.0).min(inc_in_val.min(inc_out_val));
    let physical_connecting = (connecting_val - d_eff).max(0.0);
    let total_reads = physical_connecting + ri_body_cnt + spanning_val;
    let n_inc_eff = if connecting_val > 0.0 && d_eff > 0.0 {
        (connecting_val * connecting_val) / (connecting_val + 2.0 * d_eff)
    } else {
        connecting_val
    };
    let n_eff_var = n_inc_eff + ri_body_cnt + spanning_val;
    let inc_var_scale = if connecting_val > 0.0 && d_eff > 0.0 {
        (n_inc_eff / connecting_val).clamp(0.5, 1.0)
    } else {
        1.0
    };
    let is_alt_ss = matches!(motif, EdgeMotif::AA | EdgeMotif::AD);

    // Pure inclusion (no skipping edges)
    if exc_edges.is_empty() {
        let valid = !inc_edges.is_empty()
            && (connecting_val + ri_body_cnt >= 2.0 || (connecting_val >= 1.0 && is_alt_ss));
        if !valid {
            return empty_event(gene_id, gene, nodes, node as usize, motif.as_str());
        }
        let mut inc_paths = reduce_graph(&inc_edges, 64, 1024);
        normalize_single_side_path_psi(&mut inc_paths);
        let (ci_lo, ci_hi) = beta_posterior_ci_90(1.0, n_eff_var);
        let inf_var = beta_posterior_var(1.0, n_eff_var);
        return build_event_record(
            gene_id,
            gene,
            nodes,
            node as usize,
            motif.as_str(),
            1.0,
            ci_lo,
            ci_hi,
            inf_var,
            total_reads,
            &inc_paths,
            &[],
            &local_edges,
        );
    }

    // Pure exclusion (no inclusion edges)
    if inc_edges.is_empty() {
        if spanning_val < 1.0 {
            return empty_event(gene_id, gene, nodes, node as usize, motif.as_str());
        }
        let mut exc_paths = reduce_graph(&exc_edges, 64, 1024);
        normalize_single_side_path_psi(&mut exc_paths);
        let (ci_lo, ci_hi) = beta_posterior_ci_90(0.0, total_reads);
        let inf_var = beta_posterior_var(0.0, total_reads);
        return build_event_record(
            gene_id,
            gene,
            nodes,
            node as usize,
            motif.as_str(),
            0.0,
            ci_lo,
            ci_hi,
            inf_var,
            total_reads,
            &[],
            &exc_paths,
            &local_edges,
        );
    }

    // Both inclusion and exclusion edges present: perform two outward sweeps strictly
    // bounded by the initial [min_v, max_v] extent (matching Whippet2 `extend_edges!`).
    let min_v = inc_edges
        .iter()
        .chain(exc_edges.iter())
        .map(|e| e.src)
        .min()
        .unwrap_or(node);
    let max_v = inc_edges
        .iter()
        .chain(exc_edges.iter())
        .map(|e| e.dst)
        .max()
        .unwrap_or(node);

    let span = (max_v - min_v) as usize + 1;
    let mut inc_nodes = vec![false; span];
    let mut exc_nodes = vec![false; span];
    let mut init_left_anchors = vec![false; span];
    let mut init_right_anchors = vec![false; span];
    for e in &inc_edges {
        inc_nodes[(e.src - min_v) as usize] = true;
        inc_nodes[(e.dst - min_v) as usize] = true;
        if e.src < node {
            init_left_anchors[(e.src - min_v) as usize] = true;
        }
        if e.dst < node {
            init_left_anchors[(e.dst - min_v) as usize] = true;
        }
        if e.src > node {
            init_right_anchors[(e.src - min_v) as usize] = true;
        }
        if e.dst > node {
            init_right_anchors[(e.dst - min_v) as usize] = true;
        }
    }
    for e in &exc_edges {
        exc_nodes[(e.src - min_v) as usize] = true;
        exc_nodes[(e.dst - min_v) as usize] = true;
        if e.src < node {
            init_left_anchors[(e.src - min_v) as usize] = true;
        }
        if e.dst < node {
            init_left_anchors[(e.dst - min_v) as usize] = true;
        }
        if e.src > node {
            init_right_anchors[(e.src - min_v) as usize] = true;
        }
        if e.dst > node {
            init_right_anchors[(e.dst - min_v) as usize] = true;
        }
    }

    let mut left_cands: Vec<PathEdge> = Vec::new();
    let mut right_cands: Vec<PathEdge> = Vec::new();
    for &e in all_edges {
        if e.count / max_edge_val < cfg.min_edge_weight {
            continue;
        }
        if e.src >= min_v && e.dst > min_v && e.dst < node {
            left_cands.push(e);
        } else if e.src > node && e.src < max_v && e.dst <= max_v {
            right_cands.push(e);
        }
    }
    left_cands.sort_unstable_by(|a, b| b.dst.cmp(&a.dst).then_with(|| a.src.cmp(&b.src)));
    right_cands.sort_unstable_by(|a, b| a.src.cmp(&b.src).then_with(|| a.dst.cmp(&b.dst)));

    // Left outward sweep: propagate from `node - 1` down to `min_v + 1`, deferring graph
    // insertion until exact bubble-closure pruning removes dead-end open tails (e.g., 5'-UTR
    // TSS ladders that never reconnect to an initial left anchor).
    let mut left_swept: Vec<(PathEdge, bool, bool)> = Vec::new();
    for e in left_cands {
        let dst_off = (e.dst - min_v) as usize;
        let touches_inc = inc_nodes[dst_off];
        let touches_exc = exc_nodes[dst_off];
        if touches_inc {
            inc_nodes[(e.src - min_v) as usize] = true;
        }
        if touches_exc {
            exc_nodes[(e.src - min_v) as usize] = true;
        }
        if touches_inc || touches_exc {
            left_swept.push((e, touches_inc, touches_exc));
        }
    }
    // Right outward sweep: propagate from `node + 1` up to `max_v - 1`, deferring graph
    // insertion until exact right bubble-closure pruning removes dead-end downstream tails.
    let mut right_swept: Vec<(PathEdge, bool, bool)> = Vec::new();
    for e in right_cands {
        let src_off = (e.src - min_v) as usize;
        let touches_inc = inc_nodes[src_off];
        let touches_exc = exc_nodes[src_off];
        if touches_inc {
            inc_nodes[(e.dst - min_v) as usize] = true;
        }
        if touches_exc {
            exc_nodes[(e.dst - min_v) as usize] = true;
        }
        if touches_inc || touches_exc {
            right_swept.push((e, touches_inc, touches_exc));
        }
    }

    let mut bridge_edges: Vec<PathEdge> = Vec::new();
    // Exact left bubble-closure check: because the graph is a DAG (src < dst), a single pass in
    // ascending `src` order keeps precisely the swept left bridges reachable from an initial
    // left anchor (`init_left_anchors`), pruning any dead-end open upstream tail.
    left_swept.sort_unstable_by_key(|(e, _, _)| (e.src, e.dst));
    let mut reaches_left_anchor = init_left_anchors;
    for (e, touches_inc, touches_exc) in left_swept {
        if reaches_left_anchor[(e.src - min_v) as usize] {
            reaches_left_anchor[(e.dst - min_v) as usize] = true;
            if touches_inc {
                inc_edges.push(e);
            }
            if touches_exc {
                exc_edges.push(e);
            }
            bridge_edges.push(e);
        }
    }
    // Exact right bubble-closure check (exact mirror): a single pass in descending `dst` order
    // keeps precisely the swept right bridges that can reach an initial right anchor.
    right_swept.sort_unstable_by(|(a, _, _), (b, _, _)| {
        b.dst.cmp(&a.dst).then_with(|| b.src.cmp(&a.src))
    });
    let mut reaches_right_anchor = init_right_anchors;
    for (e, touches_inc, touches_exc) in right_swept {
        if reaches_right_anchor[(e.dst - min_v) as usize] {
            reaches_right_anchor[(e.src - min_v) as usize] = true;
            if touches_inc {
                inc_edges.push(e);
            }
            if touches_exc {
                exc_edges.push(e);
            }
            bridge_edges.push(e);
        }
    }

    local_edges.extend_from_slice(&bridge_edges);
    local_edges.sort_unstable_by_key(|e| (e.src, e.dst));
    local_edges.dedup_by_key(|e| (e.src, e.dst));

    let mut inc_paths = reduce_graph(&inc_edges, 64, 1024);
    let mut exc_paths = reduce_graph(&exc_edges, 64, 1024);
    // Keep only valid inclusion paths containing `node` and valid exclusion paths that
    // actually skip `node` (preventing dead-end upstream bridge fragments from polluting exc_paths).
    inc_paths.retain(|p| p.nodes.contains(&node));
    exc_paths.retain(|p| p.nodes.windows(2).any(|w| w[0] < node && node < w[1]));
    if inc_paths.is_empty() || exc_paths.is_empty() {
        return empty_event(gene_id, gene, nodes, node as usize, motif.as_str());
    }
    // Reset counts/lengths to accumulate exact per-edge assignments
    for p in inc_paths.iter_mut().chain(exc_paths.iter_mut()) {
        p.count = 0.0;
        p.eff_len = 0.0;
    }

    let n_inc = inc_paths.len();
    let n_exc = exc_paths.len();
    let n_tot = n_inc + n_exc;

    let mut ambig_groups = AmbigRuns::new();
    let mut cur_runs: Vec<(u16, u16)> = Vec::new();
    let mut scratch_ids: Vec<u16> = Vec::new();
    let mut uniq_eff_len = vec![0.0f64; n_tot];
    let mut min_event_edge_rhi = vec![f64::INFINITY; n_tot];
    let mut min_event_edge_cl = vec![(0.0f64, 0.0f64); n_tot];
    let mut ambig_read_sum = 0.0f64;
    let mut ambig_eff_len_sum = 0.0f64;

    for e in &local_edges {
        // Scale both `count` and `eff_len` on edges touching `node` by `inc_var_scale` so
        // `count / eff_len` (and hence mean PSI) is invariant while path counts enter EM/Gibbs
        // on the independent-read scale (preserving unscaled `local_edges` for column 14 `Edges`).
        let is_event_edge =
            e.src == node || e.dst == node || (e.src < node && node < e.dst);
        let edge_scale = if e.src == node || e.dst == node {
            inc_var_scale
        } else {
            1.0
        };
        let eff_c = e.count * edge_scale;
        let eff_l = e.eff_len * edge_scale;
        cur_runs.clear();
        let mut run_lo = 0u16;
        let mut run_hi = 0u16;
        let mut num_compat = 0usize;
        for (pi, p) in inc_paths.iter().enumerate() {
            if p.contains_edge(e.src, e.dst) {
                let pid16 = pi as u16;
                num_compat += 1;
                if run_lo == run_hi {
                    run_lo = pid16;
                    run_hi = pid16 + 1;
                } else if pid16 == run_hi {
                    run_hi = pid16 + 1;
                } else {
                    cur_runs.push((run_lo, run_hi));
                    run_lo = pid16;
                    run_hi = pid16 + 1;
                }
            }
        }
        for (pi, p) in exc_paths.iter().enumerate() {
            if p.contains_edge(e.src, e.dst) {
                let pid16 = (n_inc + pi) as u16;
                num_compat += 1;
                if run_lo == run_hi {
                    run_lo = pid16;
                    run_hi = pid16 + 1;
                } else if pid16 == run_hi {
                    run_hi = pid16 + 1;
                } else {
                    cur_runs.push((run_lo, run_hi));
                    run_lo = pid16;
                    run_hi = pid16 + 1;
                }
            }
        }
        if num_compat == 1 {
            let pid = run_lo as usize;
            uniq_eff_len[pid] += eff_l;
            if pid < n_inc {
                inc_paths[pid].count += eff_c;
                inc_paths[pid].eff_len += eff_l;
            } else {
                exc_paths[pid - n_inc].count += eff_c;
                exc_paths[pid - n_inc].eff_len += eff_l;
            }
        } else if num_compat > 1 && num_compat < n_tot {
            // Exclude universally shared edges (`num_compat == n_tot`) from `eff_len` and
            // `ambig_groups` (while preserving them in `local_edges` for column 14 `Edges`):
            // an edge present on every inclusion and exclusion path carries zero differential
            // information between paths.
            let event_edge_rhi = if is_event_edge && eff_l > 0.0 {
                let ec = eff_c.max(0.0);
                Some((ec, (ec + 4.0 * ec.sqrt() + 6.0) / eff_l))
            } else {
                None
            };
            for &(lo, hi) in &cur_runs {
                for pid in (lo as usize)..(hi as usize) {
                    if pid < n_inc {
                        inc_paths[pid].eff_len += eff_l;
                    } else {
                        exc_paths[pid - n_inc].eff_len += eff_l;
                    }
                    if let Some((ec, r_hi)) = event_edge_rhi {
                        if r_hi < min_event_edge_rhi[pid] {
                            min_event_edge_rhi[pid] = r_hi;
                            min_event_edge_cl[pid] = (ec, eff_l);
                        }
                    }
                }
            }
            for pid in (run_lo as usize)..(run_hi as usize) {
                if pid < n_inc {
                    inc_paths[pid].eff_len += eff_l;
                } else {
                    exc_paths[pid - n_inc].eff_len += eff_l;
                }
                if let Some((ec, r_hi)) = event_edge_rhi {
                    if r_hi < min_event_edge_rhi[pid] {
                        min_event_edge_rhi[pid] = r_hi;
                        min_event_edge_cl[pid] = (ec, eff_l);
                    }
                }
            }
            if eff_c > 0.0 {
                ambig_read_sum += eff_c;
                ambig_eff_len_sum += eff_l;
                if cur_runs.is_empty() {
                    ambig_groups.add_single_run_merged(run_lo, run_hi, eff_c);
                } else {
                    cur_runs.push((run_lo, run_hi));
                    ambig_groups.add_runs_merged(&cur_runs, num_compat, eff_c, &mut scratch_ids);
                }
            }
        }
    }

    // Incorporate length-normalized RI intron-body counts and any unobserved opposite contiguous
    // boundary onto all inclusion paths (strictly compatible with `0..n_inc` and zero exc paths).
    if ri_extra_eff_len > 0.0 {
        if n_inc == 1 {
            inc_paths[0].count += ri_body_cnt;
            inc_paths[0].eff_len += ri_extra_eff_len;
            uniq_eff_len[0] += ri_extra_eff_len;
        } else {
            for p in &mut inc_paths {
                p.eff_len += ri_extra_eff_len;
            }
            if ri_body_cnt > 0.0 {
                ambig_read_sum += ri_body_cnt;
                ambig_eff_len_sum += ri_extra_eff_len;
                ambig_groups.add_single_run_merged(0, n_inc as u16, ri_body_cnt);
            }
        }
    }

    // Ensure every path has positive effective length
    for p in inc_paths.iter_mut().chain(exc_paths.iter_mut()) {
        if p.eff_len <= 0.0 {
            p.eff_len = 1.0;
        }
    }

    // Layer 2 (defense-in-depth): compute a conservative per-path Poisson upper rate cap when
    // ambiguous shared edges are present:
    //   - Paths with unique edges (`uniq_eff_len[p] > 0.0`) are bounded strictly by their own
    //     unique edges (so downstream APA coverage drops on shared bridges never crush a
    //     high-coverage path).
    //   - Paths with zero unique edges (`uniq_eff_len[p] == 0.0`) are bounded ONLY by their
    //     tightest event-defining edge (touching or skipping `node`), preventing a combinatorial
    //     path traversing a 1-read splice junction from stealing a 1,500-read upstream constitutive
    //     edge while leaving balanced combinatorial K3+ paths completely uncapped.
    let rate_max: Option<Vec<f64>> = if !ambig_groups.is_empty() {
        let all_have_uniq = uniq_eff_len.iter().all(|&l| l > 0.0);
        let g_est = if all_have_uniq && ambig_eff_len_sum > 0.0 {
            let sum_u_rate: f64 = inc_paths
                .iter()
                .chain(exc_paths.iter())
                .zip(uniq_eff_len.iter())
                .map(|(p, &lu)| p.count.max(0.0) / lu)
                .sum();
            if sum_u_rate >= 10.0 {
                ((ambig_read_sum / ambig_eff_len_sum) / sum_u_rate).clamp(1.0, 20.0)
            } else {
                1.0
            }
        } else {
            1.0
        };
        let bounds: Vec<f64> = inc_paths
            .iter()
            .chain(exc_paths.iter())
            .enumerate()
            .map(|(idx, p)| {
                let lu = uniq_eff_len[idx];
                if lu > 0.0 {
                    let u_p = p.count.max(0.0);
                    let l_s = (p.eff_len - lu).max(0.0);
                    let scale = (lu + g_est * l_s) / p.eff_len;
                    (scale * u_p + 4.0 * u_p.sqrt() + 6.0) / lu
                } else {
                    let (ce, le) = min_event_edge_cl[idx];
                    if le > 0.0 {
                        let l_s = (p.eff_len - le).max(0.0);
                        let scale = (le + g_est * l_s) / p.eff_len;
                        (scale * ce + 4.0 * ce.sqrt() + 6.0) / le
                    } else {
                        f64::INFINITY
                    }
                }
            })
            .collect();
        Some(bounds)
    } else {
        None
    };

    // Run local EM (neutral EM for binary K_1 events; optional VBEM for complex K_n >= 2 events),
    // building a shared DenomPlan once when G >= 4 so complex Gibbs reuses it without rebuilding.
    let k_n = complexity(n_tot);
    let vb_prior = if k_n >= 2 { cfg.complex_vb_prior } else { None };
    let mut denom_plan =
        (ambig_groups.groups.len() >= 4).then(|| DenomPlan::new(&ambig_groups));
    let (all_psi, converged_counts) = solve_local_path_em_with_plan(
        &inc_paths,
        &exc_paths,
        &ambig_groups,
        vb_prior,
        750,
        denom_plan.as_mut(),
        rate_max.as_deref(),
    );

    for i in 0..n_inc {
        inc_paths[i].psi = all_psi[i];
    }
    for i in 0..n_exc {
        exc_paths[i].psi = all_psi[n_inc + i];
    }

    let psi: f64 = inc_paths.iter().map(|p| p.psi).sum::<f64>().clamp(0.0, 1.0);
    if !psi.is_finite() || total_reads <= 0.0 {
        return empty_event(gene_id, gene, nodes, node as usize, motif.as_str());
    }

    // For RI events pooling long intron-body coverage (unequal inc vs exc effective lengths),
    // use exact delta-method Fisher effective depth `1 / (p(1-p) * (1/C_inc + 1/C_exc))` so
    // the 90% CI reflects true sampling uncertainty without becoming overconfident when
    // skipping junction counts are the statistical bottleneck.
    let ci_eff_n = if ri_extra_eff_len > 0.0 && psi > 1e-6 && psi < 1.0 - 1e-6 {
        let c_inc = (n_inc_eff + ri_body_cnt).max(1.0);
        let c_exc = spanning_val.max(1.0);
        let n_delta = 1.0 / (psi * (1.0 - psi) * (1.0 / c_inc + 1.0 / c_exc));
        n_delta.clamp(1.0, total_reads.max(n_eff_var) * 4.0)
    } else {
        n_eff_var
    };

    let (ci_lo, ci_hi, inf_var) = if k_n >= 2
        && !ambig_groups.is_empty()
        && cfg.gibbs_samples >= 2
    {
        if let Some(gs) = sample_complex_event_gibbs_runs_with_plan(
            &inc_paths,
            &exc_paths,
            &ambig_groups,
            &all_psi,
            vb_prior,
            cfg.gibbs_samples,
            DEFAULT_GIBBS_BURN_IN,
            DEFAULT_GIBBS_THIN,
            cfg.gibbs_seed,
            gene_id,
            (node as u32) + 1,
            denom_plan.as_mut(),
            rate_max.as_deref(),
        ) {
            if rate_max.is_some() {
                (gs.ci_lo.min(psi), gs.ci_hi.max(psi), gs.inf_var)
            } else {
                (gs.ci_lo, gs.ci_hi, gs.inf_var)
            }
        } else {
            let (lo, hi) = beta_posterior_ci_90(psi, ci_eff_n);
            let iv = compute_inferential_var(
                psi,
                ci_eff_n,
                &converged_counts[..n_inc],
                &converged_counts[n_inc..],
                ambig_read_sum,
                k_n,
            );
            (lo, hi, iv)
        }
    } else {
        // Binary K_1 events (or unambiguous events, or --gibbs-samples 0): exact closed-form O(1)
        let (lo, hi) = beta_posterior_ci_90(psi, ci_eff_n);
        let iv = compute_inferential_var(
            psi,
            ci_eff_n,
            &converged_counts[..n_inc],
            &converged_counts[n_inc..],
            ambig_read_sum,
            k_n,
        );
        (lo, hi, iv)
    };

    build_event_record(
        gene_id,
        gene,
        nodes,
        node as usize,
        motif.as_str(),
        psi,
        ci_lo,
        ci_hi,
        inf_var,
        total_reads,
        &inc_paths,
        &exc_paths,
        &local_edges,
    )
}

/// Populate normalized path `psi` proportions (summing to 1.0) on pure-inclusion or
/// pure-exclusion reduced paths so `.psi.gz` never prints `:0.0000` for a 100% path.
fn normalize_single_side_path_psi(paths: &mut [ReducedPath]) {
    if paths.is_empty() {
        return;
    }
    let mut sum = 0.0f64;
    for p in paths.iter_mut() {
        let rate = p.count.max(0.0) / p.eff_len.max(1e-6);
        p.psi = rate;
        sum += rate;
    }
    if sum > 0.0 {
        for p in paths.iter_mut() {
            p.psi /= sum;
        }
    } else {
        let unif = 1.0 / (paths.len() as f64);
        for p in paths.iter_mut() {
            p.psi = unif;
        }
    }
}

/// Planned 4-way lockstep E-step over flat run-encoded [`AmbigRuns`]:
/// 1. Sums `denom` in 4-way register-local lockstep across `SingleRun`, `Runs`, and `Ids` groups
///    via shared [`DenomPlan::compute_denoms`] (breaking the scalar `fadd` dependency chain while
///    preserving exact left-to-right IEEE-754 summation per group), and copies linked duplicate
///    `denom`s from `quantify_tandem_utr`.
/// 2. Pipelines all `weight / denom` divisions in one decoupled pass.
/// 3. Applies `counts` updates in exact `0..G` group order, fusing 4 consecutive overlapping
///    `SingleRun` groups over their common `[lo_max, hi_min)` intersection.
fn local_em_e_step_planned(
    ambig: &AmbigRuns,
    plan: &mut DenomPlan,
    prev_psi: &[f64],
    counts: &mut [f64],
) {
    let n_tot = prev_psi.len();
    let prev = &prev_psi[..n_tot];
    let cnt = &mut counts[..n_tot];
    let groups = &ambig.groups;
    let g_len = groups.len();

    plan.compute_denoms(ambig, prev);
    let denoms = &plan.denoms.as_slice()[..g_len];
    let scales = &mut plan.scales.as_mut_slice()[..g_len];

    // Decoupled pipelined divisions
    let mut has_nonpos_denom = false;
    for ((g, &d), s_out) in groups.iter().zip(denoms.iter()).zip(scales.iter_mut()) {
        if d > 0.0 {
            *s_out = g.weight / d;
        } else {
            *s_out = g.weight / (g.num_paths as f64);
            has_nonpos_denom = true;
        }
    }

    // Phase B: exact `0..G` group-order `counts` accumulation
    if !has_nonpos_denom {
        let mut gi = 0;
        while gi < g_len {
            let g = &groups[gi];
            let scale = scales[gi];
            let start = g.start as usize;
            let end = g.end as usize;
            match g.kind {
                GroupKind::SingleRun => {
                    if gi + 4 <= g_len
                        && groups[gi + 1].kind == GroupKind::SingleRun
                        && groups[gi + 2].kind == GroupKind::SingleRun
                        && groups[gi + 3].kind == GroupKind::SingleRun
                    {
                        let (lo0, hi0, s0) = (start, end, scale);
                        let (lo1, hi1, s1) = (
                            groups[gi + 1].start as usize,
                            groups[gi + 1].end as usize,
                            scales[gi + 1],
                        );
                        let (lo2, hi2, s2) = (
                            groups[gi + 2].start as usize,
                            groups[gi + 2].end as usize,
                            scales[gi + 2],
                        );
                        let (lo3, hi3, s3) = (
                            groups[gi + 3].start as usize,
                            groups[gi + 3].end as usize,
                            scales[gi + 3],
                        );
                        let lo_max = lo0.max(lo1).max(lo2).max(lo3);
                        let hi_min = hi0.min(hi1).min(hi2).min(hi3);
                        if lo_max < hi_min {
                            if lo0 < lo_max {
                                let e = hi0.min(lo_max);
                                for (c, &p) in cnt[lo0..e].iter_mut().zip(&prev[lo0..e]) {
                                    *c += p * s0;
                                }
                            }
                            if lo1 < lo_max {
                                let e = hi1.min(lo_max);
                                for (c, &p) in cnt[lo1..e].iter_mut().zip(&prev[lo1..e]) {
                                    *c += p * s1;
                                }
                            }
                            if lo2 < lo_max {
                                let e = hi2.min(lo_max);
                                for (c, &p) in cnt[lo2..e].iter_mut().zip(&prev[lo2..e]) {
                                    *c += p * s2;
                                }
                            }
                            if lo3 < lo_max {
                                let e = hi3.min(lo_max);
                                for (c, &p) in cnt[lo3..e].iter_mut().zip(&prev[lo3..e]) {
                                    *c += p * s3;
                                }
                            }
                            for (c, &p) in cnt[lo_max..hi_min].iter_mut().zip(&prev[lo_max..hi_min])
                            {
                                let mut v = *c;
                                v += p * s0;
                                v += p * s1;
                                v += p * s2;
                                v += p * s3;
                                *c = v;
                            }
                            if hi0 > hi_min {
                                let s = lo0.max(hi_min);
                                for (c, &p) in cnt[s..hi0].iter_mut().zip(&prev[s..hi0]) {
                                    *c += p * s0;
                                }
                            }
                            if hi1 > hi_min {
                                let s = lo1.max(hi_min);
                                for (c, &p) in cnt[s..hi1].iter_mut().zip(&prev[s..hi1]) {
                                    *c += p * s1;
                                }
                            }
                            if hi2 > hi_min {
                                let s = lo2.max(hi_min);
                                for (c, &p) in cnt[s..hi2].iter_mut().zip(&prev[s..hi2]) {
                                    *c += p * s2;
                                }
                            }
                            if hi3 > hi_min {
                                let s = lo3.max(hi_min);
                                for (c, &p) in cnt[s..hi3].iter_mut().zip(&prev[s..hi3]) {
                                    *c += p * s3;
                                }
                            }
                            gi += 4;
                            continue;
                        }
                    }
                    for (c, &p) in cnt[start..end].iter_mut().zip(&prev[start..end]) {
                        *c += p * scale;
                    }
                }
                GroupKind::Runs => {
                    for &(lo, hi) in &ambig.runs[start..end] {
                        let (lo, hi) = (lo as usize, hi as usize);
                        for (c, &p) in cnt[lo..hi].iter_mut().zip(&prev[lo..hi]) {
                            *c += p * scale;
                        }
                    }
                }
                GroupKind::Ids => {
                    for &pid in &ambig.ids[start..end] {
                        let idx = pid as usize;
                        cnt[idx] += prev[idx] * scale;
                    }
                }
            }
            gi += 1;
        }
    } else {
        for ((g, &d), &scale) in groups.iter().zip(denoms.iter()).zip(scales.iter()) {
            let start = g.start as usize;
            let end = g.end as usize;
            match g.kind {
                GroupKind::SingleRun => {
                    if d > 0.0 {
                        for (c, &p) in cnt[start..end].iter_mut().zip(&prev[start..end]) {
                            *c += p * scale;
                        }
                    } else {
                        for c in &mut cnt[start..end] {
                            *c += scale;
                        }
                    }
                }
                GroupKind::Runs => {
                    if d > 0.0 {
                        for &(lo, hi) in &ambig.runs[start..end] {
                            let (lo, hi) = (lo as usize, hi as usize);
                            for (c, &p) in cnt[lo..hi].iter_mut().zip(&prev[lo..hi]) {
                                *c += p * scale;
                            }
                        }
                    } else {
                        for &(lo, hi) in &ambig.runs[start..end] {
                            for c in &mut cnt[lo as usize..hi as usize] {
                                *c += scale;
                            }
                        }
                    }
                }
                GroupKind::Ids => {
                    if d > 0.0 {
                        for &pid in &ambig.ids[start..end] {
                            let idx = pid as usize;
                            cnt[idx] += prev[idx] * scale;
                        }
                    } else {
                        for &pid in &ambig.ids[start..end] {
                            cnt[pid as usize] += scale;
                        }
                    }
                }
            }
        }
    }
}

/// E-step over flat run-encoded [`AmbigRuns`]: exact left-to-right `denom` accumulation and
/// contiguous slice updates (`counts[lo..hi] += prev_psi[lo..hi] * scale`).
#[inline]
fn local_em_e_step(ambig: &AmbigRuns, prev_psi: &[f64], counts: &mut [f64]) {
    let n_tot = prev_psi.len();
    let prev = &prev_psi[..n_tot];
    let cnt = &mut counts[..n_tot];
    for g in &ambig.groups {
        let start = g.start as usize;
        let end = g.end as usize;
        match g.kind {
            GroupKind::SingleRun => {
                let p_slice = &prev[start..end];
                let mut denom = 0.0;
                for &p in p_slice {
                    denom += p;
                }
                let c_slice = &mut cnt[start..end];
                if denom > 0.0 {
                    let scale = g.weight / denom;
                    for (c, &p) in c_slice.iter_mut().zip(p_slice) {
                        *c += p * scale;
                    }
                } else {
                    let share = g.weight / (g.num_paths as f64);
                    for c in c_slice.iter_mut() {
                        *c += share;
                    }
                }
            }
            GroupKind::Runs => {
                let run_slice = &ambig.runs[start..end];
                let mut denom = 0.0;
                for &(lo, hi) in run_slice {
                    for &p in &prev[lo as usize..hi as usize] {
                        denom += p;
                    }
                }
                if denom > 0.0 {
                    let scale = g.weight / denom;
                    for &(lo, hi) in run_slice {
                        let (lo, hi) = (lo as usize, hi as usize);
                        for (c, &p) in cnt[lo..hi].iter_mut().zip(&prev[lo..hi]) {
                            *c += p * scale;
                        }
                    }
                } else {
                    let share = g.weight / (g.num_paths as f64);
                    for &(lo, hi) in run_slice {
                        for c in &mut cnt[lo as usize..hi as usize] {
                            *c += share;
                        }
                    }
                }
            }
            GroupKind::Ids => {
                let id_slice = &ambig.ids[start..end];
                let mut denom = 0.0;
                for &pid in id_slice {
                    denom += prev[pid as usize];
                }
                if denom > 0.0 {
                    let scale = g.weight / denom;
                    for &pid in id_slice {
                        let idx = pid as usize;
                        cnt[idx] += prev[idx] * scale;
                    }
                } else {
                    let share = g.weight / (g.num_paths as f64);
                    for &pid in id_slice {
                        cnt[pid as usize] += share;
                    }
                }
            }
        }
    }
}

/// Solve local splice-graph path proportions via neutral EM (or optional VBEM for `K_n >= 2`).
fn solve_local_path_em(
    inc: &[ReducedPath],
    exc: &[ReducedPath],
    ambig: &AmbigRuns,
    vb_prior: Option<f64>,
    max_iters: usize,
) -> (Vec<f64>, Vec<f64>) {
    solve_local_path_em_with_plan(inc, exc, ambig, vb_prior, max_iters, None, None)
}

/// Solve local splice-graph path proportions reusing an optional caller-owned [`DenomPlan`]
/// and an optional per-path Poisson upper rate cap (`rate_max`).
fn solve_local_path_em_with_plan(
    inc: &[ReducedPath],
    exc: &[ReducedPath],
    ambig: &AmbigRuns,
    vb_prior: Option<f64>,
    max_iters: usize,
    mut plan: Option<&mut DenomPlan>,
    rate_max: Option<&[f64]>,
) -> (Vec<f64>, Vec<f64>) {
    let n_inc = inc.len();
    let n_tot = n_inc + exc.len();
    let mut uniq = vec![0.0f64; n_tot];
    let mut eff_len = vec![1.0f64; n_tot];
    for (i, p) in inc.iter().enumerate() {
        uniq[i] = p.count;
        eff_len[i] = p.eff_len.max(1e-6);
    }
    for (i, p) in exc.iter().enumerate() {
        uniq[n_inc + i] = p.count;
        eff_len[n_inc + i] = p.eff_len.max(1e-6);
    }

    // Initialize counts uniformly across ambiguous groups
    let mut counts = uniq.clone();
    for g in &ambig.groups {
        let share = g.weight / (g.num_paths as f64);
        let start = g.start as usize;
        let end = g.end as usize;
        match g.kind {
            GroupKind::SingleRun => {
                for c in &mut counts[start..end] {
                    *c += share;
                }
            }
            GroupKind::Runs => {
                for &(lo, hi) in &ambig.runs[start..end] {
                    for c in &mut counts[lo as usize..hi as usize] {
                        *c += share;
                    }
                }
            }
            GroupKind::Ids => {
                for &pid in &ambig.ids[start..end] {
                    counts[pid as usize] += share;
                }
            }
        }
    }

    let mut psi = vec![0.0f64; n_tot];

    if let Some(a0) = vb_prior {
        let mut s = 0.0;
        for (p, ((out_v, &c), &el)) in psi.iter_mut().zip(&counts).zip(&eff_len).enumerate() {
            let alpha = a0 + c.max(0.0);
            let mut v = if alpha > 1e-12 {
                digamma(alpha).exp() / el
            } else {
                0.0
            };
            if let Some(rm) = rate_max {
                if let Some(&cap) = rm.get(p) {
                    if v > cap {
                        v = cap;
                    }
                }
            }
            *out_v = v;
            s += v;
        }
        if s > 0.0 {
            for v in &mut psi {
                *v /= s;
            }
        }
        if ambig.is_empty() {
            return (psi, counts);
        }

        let mut prev_psi = vec![0.0f64; n_tot];
        let mut owned_plan = if plan.is_none() && ambig.groups.len() >= 4 {
            Some(DenomPlan::new(ambig))
        } else {
            None
        };
        let mut plan_ref = plan.take().or(owned_plan.as_mut());
        for _ in 0..max_iters {
            std::mem::swap(&mut prev_psi, &mut psi);
            counts.copy_from_slice(&uniq);
            if let Some(p) = plan_ref.as_deref_mut() {
                local_em_e_step_planned(ambig, p, &prev_psi, &mut counts);
            } else {
                local_em_e_step(ambig, &prev_psi, &mut counts);
            }

            let mut s = 0.0;
            for (p, ((out_v, &c), &el)) in psi.iter_mut().zip(&counts).zip(&eff_len).enumerate() {
                let alpha = a0 + c.max(0.0);
                let mut v = if alpha > 1e-12 {
                    digamma(alpha).exp() / el
                } else {
                    0.0
                };
                if let Some(rm) = rate_max {
                    if let Some(&cap) = rm.get(p) {
                        if v > cap {
                            v = cap;
                        }
                    }
                }
                *out_v = v;
                s += v;
            }
            let mut max_d = 0.0f64;
            if s > 0.0 {
                for (v, &prev) in psi.iter_mut().zip(&prev_psi) {
                    let nv = *v / s;
                    *v = nv;
                    max_d = max_d.max((nv - prev).abs());
                }
            } else {
                for (&v, &prev) in psi.iter().zip(&prev_psi) {
                    max_d = max_d.max((v - prev).abs());
                }
            }
            if max_d < 1e-6 {
                break;
            }
        }
    } else {
        let mut s = 0.0;
        for (p, ((out_v, &c), &el)) in psi.iter_mut().zip(&counts).zip(&eff_len).enumerate() {
            let mut v = c.max(0.0) / el;
            if let Some(rm) = rate_max {
                if let Some(&cap) = rm.get(p) {
                    if v > cap {
                        v = cap;
                    }
                }
            }
            *out_v = v;
            s += v;
        }
        if s > 0.0 {
            for v in &mut psi {
                *v /= s;
            }
        }
        if ambig.is_empty() {
            return (psi, counts);
        }

        let mut prev_psi = vec![0.0f64; n_tot];
        let mut owned_plan = if plan.is_none() && ambig.groups.len() >= 4 {
            Some(DenomPlan::new(ambig))
        } else {
            None
        };
        let mut plan_ref = plan.take().or(owned_plan.as_mut());
        for _ in 0..max_iters {
            std::mem::swap(&mut prev_psi, &mut psi);
            counts.copy_from_slice(&uniq);
            if let Some(p) = plan_ref.as_deref_mut() {
                local_em_e_step_planned(ambig, p, &prev_psi, &mut counts);
            } else {
                local_em_e_step(ambig, &prev_psi, &mut counts);
            }

            let mut s = 0.0;
            for (p, ((out_v, &c), &el)) in psi.iter_mut().zip(&counts).zip(&eff_len).enumerate() {
                let mut v = c.max(0.0) / el;
                if let Some(rm) = rate_max {
                    if let Some(&cap) = rm.get(p) {
                        if v > cap {
                            v = cap;
                        }
                    }
                }
                *out_v = v;
                s += v;
            }
            let mut max_d = 0.0f64;
            if s > 0.0 {
                for (v, &prev) in psi.iter_mut().zip(&prev_psi) {
                    let nv = *v / s;
                    *v = nv;
                    max_d = max_d.max((nv - prev).abs());
                }
            } else {
                for (&v, &prev) in psi.iter().zip(&prev_psi) {
                    max_d = max_d.max((v - prev).abs());
                }
            }
            if max_d < 1e-6 {
                break;
            }
        }
    }

    (psi, counts)
}

#[allow(clippy::too_many_arguments)]
fn quantify_tandem_utr(
    gene_id: u32,
    gene: &crate::index::GeneRecord,
    nodes: &[NodeRecord],
    local_node_cnt: &[f64],
    linear_edges: &[PathEdge],
    start_idx: usize,
    motif: EdgeMotif,
    cfg: &EventConfig,
) -> (Vec<EventRecord>, usize) {
    let n_nodes = nodes.len();
    let start_n = if motif == EdgeMotif::TE && start_idx > 0 {
        start_idx - 1
    } else {
        start_idx
    };

    let (cur, emit_anchor_ts, next_i) = tandem_utr_span(nodes, start_idx, motif);
    let end_n = if motif == EdgeMotif::TS && cur < n_nodes {
        cur
    } else {
        cur.saturating_sub(1)
    };
    // Prevent duplicate node rows when `TS` incorporates the downstream anchor `nodes[cur]`
    // (or `TE` incorporates the upstream anchor `nodes[start_n]`):
    // - For `TS`: if `nodes[cur]` is `NA`, emit it inside the `TS` batch and advance `next_i = cur + 1`.
    //   If `nodes[cur]` has its own active splicing motif (e.g. `CE`), omit emitting it here and
    //   return `next_i = cur` so the outer loop quantifies it under its own motif.
    // - For `TE`: `nodes[start_n]` was skipped in the outer loop iff its motif was `NA` (`next_is_te`);
    //   if it had an active motif, it was already emitted at `i = start_idx - 1`, so omit duplicating it!
    let emit_anchor_te =
        motif == EdgeMotif::TE && start_idx > 0 && nodes[start_n].motif() == EdgeMotif::NA;

    let should_emit_node = |n_idx: usize| -> bool {
        if motif == EdgeMotif::TS && cur < n_nodes && n_idx == cur {
            emit_anchor_ts
        } else if motif == EdgeMotif::TE && start_idx > 0 && n_idx == start_n {
            emit_anchor_te
        } else {
            true
        }
    };

    let seg_len = end_n - start_n + 1;
    if seg_len < 2 {
        return (
            vec![empty_event(gene_id, gene, nodes, start_idx, motif.as_str())],
            next_i,
        );
    }

    // Nested UTR paths are suffix ranges:
    // - TS: path `pi` covers `[end_n - pi ..= end_n]`, so node `n` belongs to `pi in (end_n - n)..seg_len`
    //   and adjacent edge `(src, src+1)` belongs to `pi in (end_n - src)..seg_len`.
    // - TE: path `pi` covers `[start_n ..= start_n + pi]`, so node `n` belongs to `pi in (n - start_n)..seg_len`
    //   and adjacent edge `(src, src+1)` belongs to `pi in (dst - start_n)..seg_len`.
    let mut eff_lens = vec![0.0f64; seg_len];
    let mut uniq_cnt = vec![0.0f64; seg_len];
    let mut node_grp_by_lo: SmallVec<[u16; 64]> = smallvec![u16::MAX; seg_len];
    let mut ambig = AmbigRuns::new();
    let mut total_cnt = 0.0f64;

    for n in start_n..=end_n {
        let c = local_node_cnt[n];
        total_cnt += c;
        let lo = if motif == EdgeMotif::TS {
            end_n - n
        } else {
            n - start_n
        };
        let n_len = nodes[n].len as f64;
        for el in &mut eff_lens[lo..seg_len] {
            *el += n_len;
        }
        let cnt_compat = seg_len - lo;
        if cnt_compat == 1 {
            uniq_cnt[lo] += c;
        } else if cnt_compat > 1 && c > 0.0 {
            let gi = ambig.groups.len();
            ambig.push_single_run(lo as u32, seg_len as u32, c);
            if gi < u16::MAX as usize {
                node_grp_by_lo[lo] = gi as u16;
            }
        }
    }

    for e in linear_edges {
        let src = e.src as usize;
        let dst = e.dst as usize;
        if src >= start_n && dst <= end_n && dst == src + 1 {
            let lo = if motif == EdgeMotif::TS {
                end_n - src
            } else {
                dst - start_n
            };
            total_cnt += e.count;
            let cnt_compat = seg_len - lo;
            if cnt_compat == 1 {
                uniq_cnt[lo] += e.count;
            } else if cnt_compat > 1 && e.count > 0.0 {
                ambig.push_single_run_with_denom_src(
                    lo as u32,
                    seg_len as u32,
                    e.count,
                    node_grp_by_lo[lo],
                );
            }
        }
    }

    if total_cnt <= 2.0 {
        let evts = (start_n..=end_n)
            .filter(|&n| should_emit_node(n))
            .map(|n| empty_event(gene_id, gene, nodes, n, motif.as_str()))
            .collect();
        return (evts, next_i);
    }

    let paths: Vec<Vec<u16>> = (0..seg_len)
        .map(|step| {
            if motif == EdgeMotif::TS {
                ((end_n - step) as u16..=end_n as u16).collect()
            } else {
                (start_n as u16..=(start_n + step) as u16).collect()
            }
        })
        .collect();

    let reduced: Vec<ReducedPath> = paths
        .iter()
        .enumerate()
        .map(|(i, p)| ReducedPath {
            nodes: p.clone(),
            count: uniq_cnt[i],
            eff_len: (eff_lens[i] - cfg.mean_read_len + 1.0).max(1.0),
            psi: 0.0,
        })
        .collect();

    let (psi_vec, _counts) = solve_local_path_em(&reduced, &[], &ambig, None, 1000);
    let comp_k = complexity(seg_len);
    let ent = shannon_entropy(&psi_vec);

    let mut evts = Vec::with_capacity(seg_len);
    for step in 0..seg_len {
        let n_idx = if motif == EdgeMotif::TS {
            end_n - step
        } else {
            start_n + step
        };
        if !should_emit_node(n_idx) {
            continue;
        }
        let p = psi_vec[step].clamp(0.0, 1.0);
        let (ci_lo, ci_hi) = beta_posterior_ci_90(p, total_cnt);
        let inf_var = beta_posterior_var(p, total_cnt);
        let nd = &nodes[n_idx];
        let inc_1b: Vec<(Vec<u16>, f64)> = paths
            .iter()
            .zip(psi_vec.iter())
            .map(|(pt, &pv)| (pt.iter().map(|&x| x + 1).collect(), pv))
            .collect();
        evts.push(EventRecord {
            gene_id,
            node_1based: (n_idx as u32) + 1,
            chrom_id: gene.chrom_id,
            coord_start: nd.genomic_coord,
            coord_end: nd.genomic_coord + nd.len.saturating_sub(1),
            is_pos_strand: gene.is_pos_strand(),
            event_type: motif.as_str(),
            psi: Some(p),
            ci_lo: Some(ci_lo),
            ci_hi: Some(ci_hi),
            total_reads: total_cnt,
            complexity: comp_k,
            entropy: ent,
            inc_paths: inc_1b,
            exc_paths: Vec::new(),
            edges: Vec::new(),
            inf_var: Some(inf_var),
        });
    }
    // Sort UTR rows in ascending node order for deterministic `.psi.gz` output
    evts.sort_by_key(|e| e.node_1based);
    (evts, next_i)
}

#[allow(clippy::too_many_arguments)]
fn build_event_record(
    gene_id: u32,
    gene: &crate::index::GeneRecord,
    nodes: &[NodeRecord],
    node_idx: usize,
    event_type: &'static str,
    psi: f64,
    ci_lo: f64,
    ci_hi: f64,
    inf_var: f64,
    total_reads: f64,
    inc_paths: &[ReducedPath],
    exc_paths: &[ReducedPath],
    local_edges: &[PathEdge],
) -> EventRecord {
    let nd = &nodes[node_idx];
    let n_paths = inc_paths.len() + exc_paths.len();
    let all_probs: Vec<f64> = inc_paths
        .iter()
        .chain(exc_paths.iter())
        .map(|p| p.psi)
        .collect();
    let ent = if all_probs.iter().sum::<f64>() > 0.0 {
        shannon_entropy(&all_probs)
    } else {
        shannon_entropy(&[psi, 1.0 - psi])
    };

    EventRecord {
        gene_id,
        node_1based: (node_idx as u32) + 1,
        chrom_id: gene.chrom_id,
        coord_start: nd.genomic_coord,
        coord_end: nd.genomic_coord + nd.len.saturating_sub(1),
        is_pos_strand: gene.is_pos_strand(),
        event_type,
        psi: Some(psi),
        ci_lo: Some(ci_lo),
        ci_hi: Some(ci_hi),
        total_reads,
        complexity: complexity(n_paths),
        entropy: ent,
        inc_paths: inc_paths
            .iter()
            .map(|p| (p.nodes.iter().map(|&x| x + 1).collect(), p.psi))
            .collect(),
        exc_paths: exc_paths
            .iter()
            .map(|p| (p.nodes.iter().map(|&x| x + 1).collect(), p.psi))
            .collect(),
        edges: local_edges
            .iter()
            .map(|e| (e.src + 1, e.dst + 1, e.count))
            .collect(),
        inf_var: Some(inf_var),
    }
}

fn empty_event(
    gene_id: u32,
    gene: &crate::index::GeneRecord,
    nodes: &[NodeRecord],
    node_idx: usize,
    event_type: &'static str,
) -> EventRecord {
    let nd = &nodes[node_idx];
    EventRecord {
        gene_id,
        node_1based: (node_idx as u32) + 1,
        chrom_id: gene.chrom_id,
        coord_start: nd.genomic_coord,
        coord_end: nd.genomic_coord + nd.len.saturating_sub(1),
        is_pos_strand: gene.is_pos_strand(),
        event_type,
        psi: None,
        ci_lo: None,
        ci_hi: None,
        total_reads: 0.0,
        complexity: 0,
        entropy: 0.0,
        inc_paths: Vec::new(),
        exc_paths: Vec::new(),
        edges: Vec::new(),
        inf_var: None,
    }
}

/// 90% Beta posterior credible interval `[0.05, 0.95]` matching `Whippet2.jl::beta_posterior_ci`.
#[inline]
pub fn beta_posterior_ci_90(p: f64, n: f64) -> (f64, f64) {
    let a = (p * n + 1.0).max(1e-6);
    let b = ((1.0 - p) * n + 1.0).max(1e-6);
    if a.is_finite() && b.is_finite() {
        (beta_inverse_cdf(0.05, a, b), beta_inverse_cdf(0.95, a, b))
    } else {
        (0.0, 1.0)
    }
}

/// Beta posterior variance `alpha * beta / ((alpha + beta)^2 * (alpha + beta + 1))`.
#[inline]
pub fn beta_posterior_var(p: f64, n: f64) -> f64 {
    let a = (p * n + 1.0).max(1e-6);
    let b = ((1.0 - p) * n + 1.0).max(1e-6);
    let s = a + b;
    (a * b) / (s * s * (s + 1.0))
}

/// Variational Dirichlet/Beta inferential variance on `Psi` (propagated into `.psi.gz` column 15).
fn compute_inferential_var(
    psi: f64,
    total_reads: f64,
    inc_counts: &[f64],
    exc_counts: &[f64],
    ambig_reads: f64,
    k_n: usize,
) -> f64 {
    if k_n <= 1 || ambig_reads <= 0.0 {
        return beta_posterior_var(psi, total_reads);
    }
    let a_inc = inc_counts.iter().sum::<f64>() + 1.0;
    let a_exc = exc_counts.iter().sum::<f64>() + 1.0;
    let s = a_inc + a_exc;
    let base_var = (a_inc * a_exc) / (s * s * (s + 1.0));
    // Inflate variance modestly by fraction of path-ambiguous reads (up to 2x) to reflect
    // inferential assignment uncertainty across complex K_n >= 2 splice graphs.
    let ambig_frac = (ambig_reads / total_reads.max(1.0)).clamp(0.0, 1.0);
    base_var * (1.0 + ambig_frac)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::GeneRecord;
    use bytemuck::Zeroable;

    fn make_dummy_gene_and_nodes(n_nodes: usize) -> (GeneRecord, Vec<NodeRecord>) {
        let mut gene = GeneRecord::zeroed();
        gene.flags = GeneRecord::FLAG_POS_STRAND;
        let nodes: Vec<NodeRecord> = (0..n_nodes)
            .map(|i| {
                let mut nd = NodeRecord::zeroed();
                nd.genomic_coord = (i as u32) * 1000 + 100;
                nd.len = 100;
                nd
            })
            .collect();
        (gene, nodes)
    }

    #[test]
    fn test_ltbp2_multi_exon_skip_outward_bridge_sweeps() {
        // Model the LTBP2 (ENSG00000119681) multi-exon skip topology around 1-based node 18
        // (0-based index 17):
        //   - High-depth constitutive chain: 14->15->16->17->18->19->...->34 (~650 reads each)
        //   - 1-read multi-exon skipping junction: 15->34 (0-based 14->33)
        // Verify:
        //   1. Upstream edge (14, 15) outside [15, 34] is NOT attached to exc_paths,
        //   2. inc_paths chains 15-16-17-18-...-34 cleanly back to 15,
        //   3. PSI stays > 0.99 (instead of dropping to ~0.65 under the old single forward pass),
        //   4. Even when an alt-TSS edge (1, 18) expands min_v to 1 so (14, 15) lies inside [1, 34],
        //      BOTH inc_paths and exc_paths share (14, 15) symmetrically and PSI still stays > 0.99.
        let (gene, nodes) = make_dummy_gene_and_nodes(36);
        let cfg = EventConfig::default();

        // 0-based indices for 1-based nodes 14..=34 are 13..=33; target node 18 is 0-based 17.
        let mut edges: Vec<PathEdge> = Vec::new();
        for u in 13u16..33u16 {
            edges.push(PathEdge {
                src: u,
                dst: u + 1,
                count: 650.0,
                eff_len: 1.0,
            });
        }
        // 1-read multi-exon skip 15 -> 34 (0-based 14 -> 33)
        edges.push(PathEdge {
            src: 14,
            dst: 33,
            count: 1.0,
            eff_len: 1.0,
        });
        edges.sort_unstable_by_key(|e| (e.src, e.dst));

        let ev = quantify_spliced_node(0, &gene, &nodes, &edges, 650.0, 17, EdgeMotif::CE, 0.0, &cfg);
        let psi = ev.psi.expect("valid PSI");
        assert!(
            psi > 0.99,
            "expected PSI > 0.99 for 650 vs 1-read skip, got {psi:.4} (inc={:?}, exc={:?})",
            ev.inc_paths,
            ev.exc_paths
        );
        // (14, 15) is outside [15, 34] and must NOT appear in exc_paths or inc_paths
        assert!(
            ev.exc_paths.iter().all(|(p, _)| !p.contains(&14)),
            "upstream edge (14,15) outside [15,34] leaked into exc_paths: {:?}",
            ev.exc_paths
        );
        // inc_paths must chain cleanly all the way back to 1-based node 15 and forward to 34
        assert_eq!(ev.inc_paths.len(), 1);
        assert_eq!(ev.inc_paths[0].0.first().copied(), Some(15));
        assert_eq!(ev.inc_paths[0].0.last().copied(), Some(34));
        assert_eq!(ev.exc_paths.len(), 1);
        assert_eq!(ev.exc_paths[0].0, vec![15, 34]);

        // Case 2: add alt-TSS edge 1 -> 18 (0-based 0 -> 17, 40 reads) so min_v = 1 and
        // (14, 15) lies inside [1, 34]. Because node 14 cannot reach any initial left anchor
        // ({1, 15, 17}), exact bubble-closure pruning drops the dead-end edge (14, 15) cleanly
        // so both inc and exc start symmetrically at 15 and PSI stays > 0.99.
        let mut edges_tss = edges.clone();
        edges_tss.push(PathEdge {
            src: 0,
            dst: 17,
            count: 40.0,
            eff_len: 1.0,
        });
        edges_tss.sort_unstable_by_key(|e| (e.src, e.dst));

        let ev2 = quantify_spliced_node(0, &gene, &nodes, &edges_tss, 650.0, 17, EdgeMotif::CE, 0.0, &cfg);
        let psi2 = ev2.psi.expect("valid PSI with alt-TSS");
        assert!(
            psi2 > 0.99,
            "expected PSI > 0.99 with alt-TSS + pruned dead-end (14,15), got {psi2:.4} (inc={:?}, exc={:?})",
            ev2.inc_paths,
            ev2.exc_paths
        );
        assert!(
            ev2.inc_paths.iter().all(|(p, _)| !p.contains(&14))
                && ev2.exc_paths.iter().all(|(p, _)| !p.contains(&14)),
            "dead-end upstream node 14 should be pruned from inc/exc paths: inc={:?}, exc={:?}",
            ev2.inc_paths,
            ev2.exc_paths
        );
        assert!(
            ev2.inc_paths
                .iter()
                .any(|(p, _)| p.first().copied() == Some(15) && p.last().copied() == Some(34)),
            "expected inclusion path starting at 15 and ending at 34, got {:?}",
            ev2.inc_paths
        );
    }

    #[test]
    fn test_ctnnb1_node17_open_tss_ladder_and_shared_trunk() {
        // Reproduce the exact CTNNB1 (ENSG00000168036.21) Node 17 (AD, 0-based index 16)
        // empirical graphs from EF_NT_1 and EV_N_1 where an unclosed 5'-UTR TSS ladder
        // (8..15 -> 16) plus a 1..3.4-read long-range upstream edge (7 -> 27) and a 1-read
        // downstream edge (17 -> 38) previously caused EM/Gibbs to drop PSI from ~0.99 to
        // 0.40–0.52.
        let (gene, nodes) = make_dummy_gene_and_nodes(40);
        let cfg = EventConfig::default();

        // Build EF_NT_1 (1-based nodes mapped to 0-based indices by subtracting 1)
        let build_ctnnb1_edges = |c_7_27: f64, include_8_10: bool| -> Vec<PathEdge> {
            let mut edges = vec![
                // Initial inclusion edges around 1-based node 17 (0-based 16)
                PathEdge { src: 15, dst: 16, count: 1192.4, eff_len: 1.0 }, // 16-17
                PathEdge { src: 16, dst: 26, count: 1103.1, eff_len: 1.0 }, // 17-27
                PathEdge { src: 16, dst: 37, count: 1.0, eff_len: 1.0 },    // 17-38
                // Initial exclusion edges skipping 1-based node 17
                PathEdge { src: 15, dst: 26, count: 8.9, eff_len: 1.0 },    // 16-27
                PathEdge { src: 6, dst: 26, count: c_7_27, eff_len: 1.0 },  // 7-27
                // Unclosed 5'-UTR TSS ladder 10-11..15-16 (never reconnects to node 7)
                PathEdge { src: 14, dst: 15, count: 1201.9, eff_len: 1.0 }, // 15-16
                PathEdge { src: 13, dst: 14, count: 402.0, eff_len: 1.0 },  // 14-15
                PathEdge { src: 12, dst: 13, count: 171.3, eff_len: 1.0 },  // 13-14
                PathEdge { src: 11, dst: 12, count: 15.4, eff_len: 1.0 },   // 12-13
                PathEdge { src: 10, dst: 11, count: 13.3, eff_len: 1.0 },   // 11-12
                PathEdge { src: 9, dst: 10, count: 2.0, eff_len: 1.0 },     // 10-11
            ];
            if include_8_10 {
                // Additional EV_N_1 open TSS ladder rungs (8-9, 9-10)
                edges.push(PathEdge { src: 8, dst: 9, count: 0.9, eff_len: 1.0 }); // 9-10
                edges.push(PathEdge { src: 7, dst: 8, count: 0.9, eff_len: 1.0 }); // 8-9
            }
            // High-coverage constitutive downstream trunk 27-28..37-38 (0-based 26..37)
            for u in 26u16..37u16 {
                edges.push(PathEdge {
                    src: u,
                    dst: u + 1,
                    count: 1033.0,
                    eff_len: 1.0,
                });
            }
            edges.sort_unstable_by_key(|e| (e.src, e.dst));
            edges
        };

        for (label, c_7_27, include_8_10) in [
            ("EF_NT_1", 1.0, false),
            ("EV_N_1", 3.4, true),
        ] {
            let edges = build_ctnnb1_edges(c_7_27, include_8_10);
            let ev = quantify_spliced_node(
                0,
                &gene,
                &nodes,
                &edges,
                1201.9,
                16, // 1-based node 17
                EdgeMotif::AD,
                0.0,
                &cfg,
            );
            let psi = ev.psi.expect("valid PSI");
            let ci_lo = ev.ci_lo.expect("valid ci_lo");
            let ci_hi = ev.ci_hi.expect("valid ci_hi");
            assert!(
                psi > 0.98,
                "{label}: expected PSI > 0.98, got {psi:.4} [{ci_lo:.4}, {ci_hi:.4}] (inc={:?}, exc={:?})",
                ev.inc_paths,
                ev.exc_paths
            );
            assert!(
                ci_lo <= psi && psi <= ci_hi,
                "{label}: expected ci_lo ({ci_lo:.4}) <= psi ({psi:.4}) <= ci_hi ({ci_hi:.4})"
            );
            // Open TSS-ladder nodes (1-based 8..=15) must never appear in inc_paths or exc_paths
            for (p, _) in ev.inc_paths.iter().chain(ev.exc_paths.iter()) {
                assert!(
                    p.iter().all(|&v| !(8..=15).contains(&v)),
                    "{label}: open TSS-ladder node leaked into path {p:?}"
                );
            }
            // Path starting at 1-based node 7 (7-27-...) must have weight < 0.01
            let w_7: f64 = ev
                .exc_paths
                .iter()
                .filter(|(p, _)| p.first().copied() == Some(7))
                .map(|&(_, w)| w)
                .sum();
            assert!(
                w_7 < 0.01,
                "{label}: expected path 7-27-... weight < 0.01, got {w_7:.4} (exc={:?})",
                ev.exc_paths
            );
        }
    }

    #[test]
    fn test_3prime_coverage_gradient_shared_trunk_rate_cap() {
        // Closed bubble with 3x 3'-coverage bias on a long constitutive downstream trunk:
        //   16-17: 600, 17-27: 600, 16-27: 5, 7-27: 1.0, plus a 1-read downstream closing edge
        //   (both 17-42 closing all 15 edges 27..42 and 17-38 closing 11 edges 27..38) with
        //   downstream constitutive edges 27..42 at 1,800 reads/edge.
        // Without Layer 2 rate capping, EM/Gibbs dump ~30% weight onto 16-27 and 7-27 (PSI ~0.70).
        let (gene, nodes) = make_dummy_gene_and_nodes(45);
        let cfg = EventConfig::default();

        for (label, right_anchor_1based) in [("17-42_15edges", 42u16), ("17-38_11edges", 38u16)] {
            let mut edges = vec![
                PathEdge { src: 15, dst: 16, count: 600.0, eff_len: 1.0 }, // 16-17
                PathEdge { src: 16, dst: 26, count: 600.0, eff_len: 1.0 }, // 17-27
                PathEdge { src: 15, dst: 26, count: 5.0, eff_len: 1.0 },   // 16-27
                PathEdge { src: 6, dst: 26, count: 1.0, eff_len: 1.0 },    // 7-27
                PathEdge {
                    src: 16,
                    dst: right_anchor_1based - 1,
                    count: 1.0,
                    eff_len: 1.0,
                },
            ];
            // 15 downstream constitutive edges 27..42 (0-based 26..41) at 1,800 reads/edge (3x bias)
            for u in 26u16..41u16 {
                edges.push(PathEdge {
                    src: u,
                    dst: u + 1,
                    count: 1800.0,
                    eff_len: 1.0,
                });
            }
            edges.sort_unstable_by_key(|e| (e.src, e.dst));

            let ev = quantify_spliced_node(
                0,
                &gene,
                &nodes,
                &edges,
                1800.0,
                16, // 1-based node 17
                EdgeMotif::AD,
                0.0,
                &cfg,
            );
            let psi = ev.psi.expect("valid PSI");
            let ci_lo = ev.ci_lo.expect("valid ci_lo");
            let ci_hi = ev.ci_hi.expect("valid ci_hi");
            assert!(
                psi > 0.97,
                "{label}: expected PSI > 0.97 under 3x 3'-gradient, got {psi:.4} [{ci_lo:.4}, {ci_hi:.4}] (inc={:?}, exc={:?})",
                ev.inc_paths,
                ev.exc_paths
            );
            assert!(
                ci_lo <= psi && psi <= ci_hi,
                "{label}: expected ci_lo ({ci_lo:.4}) <= psi ({psi:.4}) <= ci_hi ({ci_hi:.4})"
            );
        }
    }

    #[test]
    fn test_k3_zero_unique_edges_path_remains_uncapped() {
        // Combinatorial K_3 event around 0-based node 2 (1-based node 3) with 2 upstream donors
        // (0, 1) and 2 downstream acceptors (3, 4):
        //   - Inclusion edges: 0->2 (500), 1->2 (500), 2->3 (500), 2->4 (500)
        //     => 4 inclusion paths [0,2,3], [0,2,4], [1,2,3], [1,2,4], EVERY edge shared by 2
        //        paths, so all 4 inclusion paths have `uniq_eff_len == 0.0` (`u_p == 0`).
        //   - Exclusion edges: 0->3 (500), 1->4 (500)
        //     => 2 exclusion paths [0,3], [1,4], each with `uniq_eff_len == 1.0` (`u_p == 500`),
        //        so `rate_max` is `Some(...)` with finite caps on exc paths and `f64::INFINITY`
        //        on all 4 zero-unique-edge inc paths.
        // True rates: sum(inc) = 4 * 250 = 1000, sum(exc) = 2 * 500 = 1000 => PSI = 0.50.
        // If zero-unique-edge paths were mistakenly capped at `6.0`, PSI would collapse to ~0.023.
        let (gene, nodes) = make_dummy_gene_and_nodes(6);
        let cfg = EventConfig::default();

        let mut edges = vec![
            PathEdge { src: 0, dst: 2, count: 500.0, eff_len: 1.0 },
            PathEdge { src: 1, dst: 2, count: 500.0, eff_len: 1.0 },
            PathEdge { src: 2, dst: 3, count: 500.0, eff_len: 1.0 },
            PathEdge { src: 2, dst: 4, count: 500.0, eff_len: 1.0 },
            PathEdge { src: 0, dst: 3, count: 500.0, eff_len: 1.0 },
            PathEdge { src: 1, dst: 4, count: 500.0, eff_len: 1.0 },
        ];
        edges.sort_unstable_by_key(|e| (e.src, e.dst));

        let ev = quantify_spliced_node(0, &gene, &nodes, &edges, 500.0, 2, EdgeMotif::CE, 0.0, &cfg);
        let psi = ev.psi.expect("valid PSI");
        let ci_lo = ev.ci_lo.expect("valid ci_lo");
        let ci_hi = ev.ci_hi.expect("valid ci_hi");
        assert_eq!(ev.inc_paths.len(), 4);
        assert_eq!(ev.exc_paths.len(), 2);
        assert!(
            (psi - 0.50).abs() < 0.02,
            "zero-unique-edge K3+ inc paths must remain uncapped (~0.50), got {psi:.4} (inc={:?}, exc={:?})",
            ev.inc_paths,
            ev.exc_paths
        );
        assert!(
            ci_lo <= psi && psi <= ci_hi,
            "expected ci_lo ({ci_lo:.4}) <= psi ({psi:.4}) <= ci_hi ({ci_hi:.4})"
        );
    }

    #[test]
    fn test_zero_unique_edge_path_respects_shared_bottleneck_edge() {
        // Empirical GM12878 edge graph from ENSG00000175061.21 Node 13 (CE, 0-based 12):
        //   - Huge upstream constitutive edge 10-11 (1578.9 reads) shared by inc and exc.
        //   - Local junctions around node 13 are balanced (~5 inc vs 6.3 exc):
        //     10-13: 1.3, 11-13: 4.7, 13-14: 4.1, 14-15: 4.6, 14-19: 1.6, 15-19: 2.6, 11-19: 6.3.
        //   - None of the 4 inc paths has a single-path unique edge, while exc (10-11-19) has
        //     unique edge 11-19 (6.3). Without bottleneck-edge capping, capping only unique-edge
        //     paths lets inc steal all 1,578.9 reads of 10-11 (flipping PSI from 0.015 to 0.946).
        //     With bottleneck-edge capping, every inc path is bounded by its traversed low-count
        //     junction (14-19 / 15-19 / 13-14), keeping PSI balanced (~0.56).
        let (gene, nodes) = make_dummy_gene_and_nodes(22);
        let cfg = EventConfig::default();

        let mut edges = vec![
            PathEdge { src: 9, dst: 10, count: 1578.9, eff_len: 1.0 },  // 10-11
            PathEdge { src: 9, dst: 12, count: 1.3, eff_len: 1.0 },     // 10-13
            PathEdge { src: 10, dst: 12, count: 4.7, eff_len: 1.0 },    // 11-13
            PathEdge { src: 10, dst: 18, count: 6.3, eff_len: 1.0 },    // 11-19
            PathEdge { src: 12, dst: 13, count: 4.1, eff_len: 1.0 },    // 13-14
            PathEdge { src: 13, dst: 14, count: 4.6, eff_len: 1.0 },    // 14-15
            PathEdge { src: 13, dst: 18, count: 1.6, eff_len: 1.0 },    // 14-19
            PathEdge { src: 14, dst: 18, count: 2.6, eff_len: 1.0 },    // 15-19
        ];
        edges.sort_unstable_by_key(|e| (e.src, e.dst));

        let ev = quantify_spliced_node(0, &gene, &nodes, &edges, 1578.9, 12, EdgeMotif::CE, 0.0, &cfg);
        let psi = ev.psi.expect("valid PSI");
        let ci_lo = ev.ci_lo.expect("valid ci_lo");
        let ci_hi = ev.ci_hi.expect("valid ci_hi");
        assert!(
            psi > 0.30 && psi < 0.70,
            "expected balanced PSI in (0.30, 0.70) despite 1578.9-read shared 10-11, got {psi:.4} [{ci_lo:.4}, {ci_hi:.4}] (inc={:?}, exc={:?})",
            ev.inc_paths,
            ev.exc_paths
        );
        assert!(
            ci_lo <= psi && psi <= ci_hi,
            "expected ci_lo ({ci_lo:.4}) <= psi ({psi:.4}) <= ci_hi ({ci_hi:.4})"
        );
    }

    #[test]
    fn test_downstream_shared_apa_drop_never_crushes_high_coverage_unique_edge() {
        // Empirical GM12878 edge graph from ENSG00000140264.24 Node 14 (AA, 0-based 13):
        //   - High-coverage unique exclusion edge 12-15: 2765.2 vs inclusion 12-14: 44.9 / 14-15: 80.9
        //     (true PSI ~0.025).
        //   - Shared downstream constitutive chain 15..27 (closed by 12-27: 0.8) undergoes a sharp
        //     3'-APA coverage drop from 2,746 down to 10.8 at edge 25-26.
        //   - Verify that the shared downstream drop at 25-26 NEVER crushes exc's unique-edge rate
        //     bound (derived from 12-15: 2765.2), keeping PSI ~0.025 (< 0.05).
        let (gene, nodes) = make_dummy_gene_and_nodes(30);
        let cfg = EventConfig::default();

        let mut edges = vec![
            PathEdge { src: 11, dst: 12, count: 0.5, eff_len: 1.0 },    // 12-13
            PathEdge { src: 11, dst: 13, count: 44.9, eff_len: 1.0 },   // 12-14
            PathEdge { src: 11, dst: 14, count: 2765.2, eff_len: 1.0 }, // 12-15
            PathEdge { src: 11, dst: 26, count: 0.8, eff_len: 1.0 },    // 12-27
            PathEdge { src: 12, dst: 13, count: 9.9, eff_len: 1.0 },    // 13-14
            PathEdge { src: 13, dst: 14, count: 80.9, eff_len: 1.0 },   // 14-15
            PathEdge { src: 14, dst: 15, count: 2746.3, eff_len: 1.0 }, // 15-16
            PathEdge { src: 15, dst: 16, count: 2600.6, eff_len: 1.0 }, // 16-17
            PathEdge { src: 16, dst: 17, count: 2589.6, eff_len: 1.0 }, // 17-18
            PathEdge { src: 17, dst: 18, count: 2553.2, eff_len: 1.0 }, // 18-19
            PathEdge { src: 18, dst: 19, count: 2432.5, eff_len: 1.0 }, // 19-20
            PathEdge { src: 19, dst: 20, count: 2425.4, eff_len: 1.0 }, // 20-21
            PathEdge { src: 20, dst: 21, count: 745.4, eff_len: 1.0 },  // 21-22
            PathEdge { src: 21, dst: 22, count: 128.5, eff_len: 1.0 },  // 22-23
            PathEdge { src: 22, dst: 23, count: 25.8, eff_len: 1.0 },   // 23-24
            PathEdge { src: 23, dst: 24, count: 13.3, eff_len: 1.0 },   // 24-25
            PathEdge { src: 24, dst: 25, count: 10.8, eff_len: 1.0 },   // 25-26
            PathEdge { src: 25, dst: 26, count: 18.6, eff_len: 1.0 },   // 26-27
        ];
        edges.sort_unstable_by_key(|e| (e.src, e.dst));

        let ev = quantify_spliced_node(0, &gene, &nodes, &edges, 2765.2, 13, EdgeMotif::AA, 0.0, &cfg);
        let psi = ev.psi.expect("valid PSI");
        let ci_lo = ev.ci_lo.expect("valid ci_lo");
        let ci_hi = ev.ci_hi.expect("valid ci_hi");
        assert!(
            psi < 0.05,
            "shared downstream APA drop at 25-26 must not crush unique 12-15 (2765 reads): got PSI={psi:.4} [{ci_lo:.4}, {ci_hi:.4}]"
        );
        assert!(
            ci_lo <= psi && psi <= ci_hi,
            "expected ci_lo ({ci_lo:.4}) <= psi ({psi:.4}) <= ci_hi ({ci_hi:.4})"
        );
    }

    #[test]
    fn test_contiguous_aa_ad_effective_length_unbiased_and_exempt_from_pcr_cap() {
        use crate::graph::EdgeType;

        let mk_node = |coord: u32, len: u32, l: EdgeType, r: EdgeType| NodeRecord {
            gene_seq_offset: 0,
            genomic_coord: coord,
            len,
            acceptor_flank_2bit: 0,
            donor_flank_2bit: 0,
            edges_packed: l.as_u8() | (r.as_u8() << 4),
            splice_meta: 0,
            acceptor_flank_len: 0,
            donor_flank_len: 0,
        };
        // Contiguous AD split: node 0 [101..300] (SL, LL) + contiguous node 1 [301..400] (LL, LR)
        // + downstream exon node 2 [701..900] (LR, RS).
        let nodes = vec![
            mk_node(101, 200, EdgeType::SL, EdgeType::LL),
            mk_node(301, 100, EdgeType::LL, EdgeType::LR),
            mk_node(701, 200, EdgeType::LR, EdgeType::RS),
        ];
        let cfg = EventConfig {
            mean_read_len: 100.0,
            min_anno_overhang: 4,
            min_overhang: 8,
            ..Default::default()
        };
        // Contiguous edge (0, 1) requires 1 bp overhang -> 99/93 ≈ 1.0645 relative eff_len!
        let eff_contig = edge_effective_length(&nodes, true, 0, 1, true, &cfg);
        assert!(
            (eff_contig - (99.0 / 93.0)).abs() < 1e-6,
            "expected contiguous AD eff_len = 99/93, got {eff_contig}"
        );
        // Annotated spliced junction (0, 2) requires 4 bp overhang -> 93/93 = 1.0
        let eff_anno = edge_effective_length(&nodes, true, 0, 2, true, &cfg);
        assert!((eff_anno - 1.0).abs() < 1e-6, "got {eff_anno}");
        // Canonical contiguous AD edge is exempt from PCR-stack cap (is_anno=true, touches_ri=false)
        assert_eq!(apply_pcr_stack_cap(50.0, 1, true, false, &cfg), 50.0);
        // Contiguous RI edge (touches_ri=true) is STILL capped at stack_cap_reads=2.0
        assert_eq!(apply_pcr_stack_cap(50.0, 1, true, true, &cfg), 2.0);
    }

    #[test]
    fn test_intronless_ts_na_te_emits_no_duplicate_nodes() {
        use crate::graph::EdgeType;
        use crate::index::{GeneRecord, StrRef};

        let mk_node = |coord: u32, len: u32, l: EdgeType, r: EdgeType| NodeRecord {
            gene_seq_offset: 0,
            genomic_coord: coord,
            len,
            acceptor_flank_2bit: 0,
            donor_flank_2bit: 0,
            edges_packed: l.as_u8() | (r.as_u8() << 4),
            splice_meta: 0,
            acceptor_flank_len: 0,
            donor_flank_len: 0,
        };
        // Intronless gene with alt-TSS + alt-TES: [TS (SL,SL), NA (SL,RS), TE (RS,RS)]
        let nodes = vec![
            mk_node(101, 100, EdgeType::SL, EdgeType::SL),
            mk_node(201, 300, EdgeType::SL, EdgeType::RS),
            mk_node(501, 100, EdgeType::RS, EdgeType::RS),
        ];
        assert_eq!(nodes[0].motif(), EdgeMotif::TS);
        assert_eq!(nodes[1].motif(), EdgeMotif::NA);
        assert_eq!(nodes[2].motif(), EdgeMotif::TE);

        let gene = GeneRecord {
            gene_id: StrRef { offset: 0, len: 0 },
            gene_name: StrRef { offset: 0, len: 0 },
            seq_offset: 0,
            chrom_id: 0,
            genomic_start: 101,
            genomic_end: 600,
            seq_len: 500,
            node_offset: 0,
            num_nodes: 3,
            tx_offset: 0,
            num_tx: 0,
            anno_jnc_offset: 0,
            num_anno_jnc: 0,
            mean_tx_len: 300.0,
            flags: GeneRecord::FLAG_POS_STRAND,
        };
        let cfg = EventConfig::default();
        let node_cnts = [50.0, 100.0, 50.0];
        let edges = Vec::new();
        let (ts_evts, next_after_ts) =
            quantify_tandem_utr(0, &gene, &nodes, &node_cnts, &edges, 0, EdgeMotif::TS, &cfg);
        assert_eq!(ts_evts.len(), 1, "TS before [NA, TE] must emit only node 1");
        assert_eq!(ts_evts[0].node_1based, 1);
        assert_eq!(next_after_ts, 1);
        let (te_evts, next_after_te) =
            quantify_tandem_utr(0, &gene, &nodes, &node_cnts, &edges, 2, EdgeMotif::TE, &cfg);
        assert_eq!(te_evts.len(), 2, "TE must emit anchor node 2 and node 3");
        assert_eq!(te_evts[0].node_1based, 2);
        assert_eq!(te_evts[1].node_1based, 3);
        assert_eq!(next_after_te, 3);
    }

    #[test]
    fn test_milestone0_tandem_utr_skips_incompat_edges_and_terminal_bs_flank_scaling() {
        use crate::graph::EdgeType;
        use crate::index::{GeneRecord, StrRef};

        let mk_node = |coord: u32, len: u32, l: EdgeType, r: EdgeType| NodeRecord {
            gene_seq_offset: 0,
            genomic_coord: coord,
            len,
            acceptor_flank_2bit: 0,
            donor_flank_2bit: 0,
            edges_packed: l.as_u8() | (r.as_u8() << 4),
            splice_meta: 0,
            acceptor_flank_len: 0,
            donor_flank_len: 0,
        };

        // 1. Tandem TE UTR: [NA (SL,RS), TE (RS,RS), TE (RS,RS)] with a huge incompatible skipping
        //    edge (0 -> 2, count=500.0) that is NOT compatible with any contiguous prefix path!
        //    total_cnt must sum ONLY compatible node counts (10 + 20 + 0 = 30), NOT 530!
        let nodes = vec![
            mk_node(101, 200, EdgeType::SL, EdgeType::RS),
            mk_node(301, 200, EdgeType::RS, EdgeType::RS),
            mk_node(501, 200, EdgeType::RS, EdgeType::RS),
        ];
        let gene = GeneRecord {
            gene_id: StrRef { offset: 0, len: 0 },
            gene_name: StrRef { offset: 0, len: 0 },
            seq_offset: 0,
            chrom_id: 0,
            genomic_start: 101,
            genomic_end: 700,
            seq_len: 600,
            node_offset: 0,
            num_nodes: 3,
            tx_offset: 0,
            num_tx: 0,
            anno_jnc_offset: 0,
            num_anno_jnc: 0,
            mean_tx_len: 400.0,
            flags: GeneRecord::FLAG_POS_STRAND,
        };
        let cfg = EventConfig::default();
        let node_cnts = [10.0, 20.0, 0.0];
        let edges = vec![PathEdge {
            src: 0,
            dst: 2,
            count: 500.0,
            eff_len: 100.0,
        }];
        let (te_evts, _) =
            quantify_tandem_utr(0, &gene, &nodes, &node_cnts, &edges, 1, EdgeMotif::TE, &cfg);
        assert_eq!(te_evts.len(), 3);
        assert!(
            (te_evts[0].total_reads - 30.0).abs() < 1e-6,
            "incompatible skipping edge leaked into tandem UTR total_reads: {}",
            te_evts[0].total_reads
        );

        // 2. Terminal-exon BS scaling via full MmapIndex: 2-exon gene (E0 -> E1), back-splice E0 -> E0 (u=0, v=0).
        //    E0 has only ONE spliceable flank (right donor -> E1; no left acceptor since v == 0).
        //    With bs_cnt = 20 and linear edge (0->1) = 20, terminal BS uses lin_scale = 1.0 -> Psi = 20/(20+20) = 0.50
        //    (NOT 20/(20+10) = 0.667 from halving a single flank!).
        let tmp = tempfile::tempdir().unwrap();
        let seq = "ACGT".repeat(400);
        let fa = tmp.path().join("bs.fa");
        let gtf = tmp.path().join("bs.gtf");
        let lidx = tmp.path().join("bs.lidx");
        std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
        std::fs::write(
            &gtf,
            "chr1\tT\texon\t101\t300\t.\t+\t.\tgene_id \"GBS\"; transcript_id \"T1\";\n\
             chr1\tT\texon\t601\t800\t.\t+\t.\tgene_id \"GBS\"; transcript_id \"T1\";\n",
        )
        .unwrap();
        let bcfg = crate::index::IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: crate::index::DecoyMode::None,
            ..Default::default()
        };
        crate::index::build_index_from_files(&fa, &gtf, &lidx, &bcfg).unwrap();
        let idx = crate::index::MmapIndex::open(&lidx).unwrap();
        let ecfg = EventConfig {
            allow_circ: true,
            ..Default::default()
        };
        let evts = quantify_gene_events(
            &idx,
            0,
            &[(0, 20.0), (1, 20.0)],
            &[(0, 1, 20.0, 10, 2), (0, 0, 20.0, 10, 2)],
            &[],
            &ecfg,
        );
        let bs = evts.iter().find(|e| e.event_type == "BS").expect("missing BS event");
        assert!(
            (bs.psi.unwrap() - 0.50).abs() < 1e-6 && (bs.total_reads - 40.0).abs() < 1e-6,
            "terminal-exon BS must use lin_scale=1.0 (psi=0.50, total=40.0), got psi={:?}, total={}",
            bs.psi,
            bs.total_reads
        );
    }

    #[test]
    fn test_milestone3_edge_effective_length_microexon_asymmetric_tandem_and_double_jnc() {
        use crate::graph::EdgeType;
        use crate::index::AnnoJunctionRecord;

        let mk_node = |coord: u32, len: u32, l: EdgeType, r: EdgeType| NodeRecord {
            gene_seq_offset: 0,
            genomic_coord: coord,
            len,
            acceptor_flank_2bit: 0,
            donor_flank_2bit: 0,
            edges_packed: l.as_u8() | (r.as_u8() << 4),
            splice_meta: 0,
            acceptor_flank_len: 0,
            donor_flank_len: 0,
        };
        let cfg = EventConfig {
            mean_read_len: 101.0,
            min_anno_overhang: 4,
            min_overhang: 8,
            ..Default::default()
        };

        // 1. Half-annotated 3 bp microexon: E1 (250) -> ME (3, anno) -> E2 (250, novel)
        //    Check exact algebraic count = 101 - 5 - 11 + 1 = 86 on BOTH edges!
        let nodes_asym = [
            mk_node(101, 250, EdgeType::SL, EdgeType::LR),
            mk_node(601, 3, EdgeType::LR, EdgeType::LR),
            mk_node(901, 250, EdgeType::LR, EdgeType::RS),
        ];
        let jnc_src = [AnnoJunctionRecord {
            src_node: 0,
            dst_node: 1,
            flags: 0,
            tx_support: 1,
        }];
        let jnc_dst = jnc_src;
        let e01 = edge_effective_length_with_jncs(
            &nodes_asym,
            Some(&jnc_src),
            Some(&jnc_dst),
            true,
            0,
            1,
            true,
            &cfg,
        );
        let e12 = edge_effective_length_with_jncs(
            &nodes_asym,
            Some(&jnc_src),
            Some(&jnc_dst),
            true,
            1,
            2,
            false,
            &cfg,
        );
        assert!((e01 - 86.0 / 94.0).abs() < 1e-6, "expected 86/94, got {e01}");
        assert!((e12 - 86.0 / 94.0).abs() < 1e-6, "expected 86/94, got {e12}");

        // 2. Tandem 3 bp + 3 bp novel microexons: E1 -> ME1(3) -> ME2(3) -> E2 => avail = 101 - 11 - 11 + 1 = 80
        let nodes_tandem = [
            mk_node(101, 250, EdgeType::SL, EdgeType::LR),
            mk_node(601, 3, EdgeType::LR, EdgeType::LR),
            mk_node(901, 3, EdgeType::LR, EdgeType::LR),
            mk_node(1201, 250, EdgeType::LR, EdgeType::RS),
        ];
        let e_mid = edge_effective_length_with_jncs(
            &nodes_tandem,
            Some(&[]),
            Some(&[]),
            true,
            1,
            2,
            false,
            &cfg,
        );
        assert!(
            (e_mid - 80.0 / 94.0).abs() < 1e-6,
            "tandem 3+3 bp novel microexons must give 80/94, got {e_mid}"
        );

        // 3. Short terminal E1 (50 bp) + 6 bp novel ME + E2 (200 bp): both (0,1) and (1,2) have avail = 43
        let nodes_short = [
            mk_node(101, 50, EdgeType::SL, EdgeType::LR),
            mk_node(451, 6, EdgeType::LR, EdgeType::LR),
            mk_node(757, 200, EdgeType::LR, EdgeType::RS),
        ];
        let s01 = edge_effective_length_with_jncs(
            &nodes_short,
            Some(&[]),
            Some(&[]),
            true,
            0,
            1,
            false,
            &cfg,
        );
        let s12 = edge_effective_length_with_jncs(
            &nodes_short,
            Some(&[]),
            Some(&[]),
            true,
            1,
            2,
            false,
            &cfg,
        );
        assert!((s01 - 43.0 / 94.0).abs() < 1e-6, "got {s01}");
        assert!((s12 - 43.0 / 94.0).abs() < 1e-6, "got {s12}");

        // 4. Audit Finding 3: 12 bp novel microexon split by a contiguous 6 bp AA sub-node
        //    (Node 1: LR..RR len=6, Node 2: RR..LR len=6, contiguous). Both outer edges (0,1) and
        //    (2,3) must stay symmetric at 86/94 (hard_left=false on Node 2 prevents false shrinkage!).
        let nodes_aa = [
            mk_node(101, 250, EdgeType::SL, EdgeType::LR),
            mk_node(601, 6, EdgeType::LR, EdgeType::RR),
            mk_node(607, 6, EdgeType::RR, EdgeType::LR),
            mk_node(901, 250, EdgeType::LR, EdgeType::RS),
        ];
        let aa_01 = edge_effective_length_with_jncs(&nodes_aa, Some(&[]), Some(&[]), true, 0, 1, false, &cfg);
        let aa_23 = edge_effective_length_with_jncs(&nodes_aa, Some(&[]), Some(&[]), true, 2, 3, false, &cfg);
        assert!(
            (aa_01 - 86.0 / 94.0).abs() < 1e-6 && (aa_23 - 86.0 / 94.0).abs() < 1e-6,
            "contiguous AA-split 12 bp microexon must keep symmetric 86/94 eff_len (got {aa_01}, {aa_23})"
        );

        // 5. Double-junction deduplication in quantify_spliced_node:
        //    80 double-junction inc reads + 94 exc reads -> physical total = 174, Inf_Var = Beta(0.5, 174)
        let (gene, nodes_dummy) = make_dummy_gene_and_nodes(3);
        let edges = [
            PathEdge { src: 0, dst: 1, count: 80.0, eff_len: 80.0 / 94.0 },
            PathEdge { src: 0, dst: 2, count: 94.0, eff_len: 1.0 },
            PathEdge { src: 1, dst: 2, count: 80.0, eff_len: 80.0 / 94.0 },
        ];
        let ev = quantify_spliced_node(0, &gene, &nodes_dummy, &edges, 94.0, 1, EdgeMotif::CE, 80.0, &cfg);
        assert!((ev.psi.unwrap() - 0.50).abs() < 1e-6);
        assert!((ev.total_reads - 174.0).abs() < 1e-6);
        assert!((ev.inf_var.unwrap() - beta_posterior_var(0.50, 174.0)).abs() < 1e-9);
    }

    #[test]
    fn test_milestone6_composite_ipa_quant_pcr_cap_and_neg_strand() {
        use crate::index::{build_index_from_files, DecoyMode, IndexBuildConfig, MmapIndex};

        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("ipa_m6.fa");
        let gtf = dir.path().join("ipa_m6.gtf");
        let lidx = dir.path().join("ipa_m6.lidx");

        let mut seq = vec![b'C'; 12_000];
        let bases = *b"ACGT";
        let mut x = 0x1122_3344_5566_7788_u64;
        for b in &mut seq {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            *b = bases[((x >> 32) & 3) as usize];
        }
        std::fs::write(&fa, format!(">chr1\n{}\n", std::str::from_utf8(&seq).unwrap())).unwrap();

        // 1. G_IPA_POS (+): E1 101..300, E2 501..650 (shared), T1 readthrough tail 651..1200 -> (LL, SR) = IPA,
        //    T2 canonical splice 650 -> 2001..2500.
        // 2. G_IPA_NEG (-): mirror on '-' strand (E1_up 5101..5300, E2_shared 4501..4650, T1 readthrough 4001..4500,
        //    T2 canonical splice to 3001..3500).
        // 3. G_MULTI_PAS_IPA (+): two tandem PASs in intronic tail (7651..8000 and 7651..8400) -> first sub-node is
        //    (LL, RS) which MUST remain EdgeMotif::NA (never triggering reduce_graph halving).
        std::fs::write(
            &gtf,
            "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_IPA_POS\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t501\t1200\t.\t+\t.\tgene_id \"G_IPA_POS\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_IPA_POS\"; transcript_id \"T2\";\n\
             chr1\tt\texon\t501\t650\t.\t+\t.\tgene_id \"G_IPA_POS\"; transcript_id \"T2\";\n\
             chr1\tt\texon\t2001\t2500\t.\t+\t.\tgene_id \"G_IPA_POS\"; transcript_id \"T2\";\n\
             chr1\tt\texon\t5101\t5300\t.\t-\t.\tgene_id \"G_IPA_NEG\"; transcript_id \"TN1\";\n\
             chr1\tt\texon\t4001\t4650\t.\t-\t.\tgene_id \"G_IPA_NEG\"; transcript_id \"TN1\";\n\
             chr1\tt\texon\t5101\t5300\t.\t-\t.\tgene_id \"G_IPA_NEG\"; transcript_id \"TN2\";\n\
             chr1\tt\texon\t4501\t4650\t.\t-\t.\tgene_id \"G_IPA_NEG\"; transcript_id \"TN2\";\n\
             chr1\tt\texon\t3001\t3500\t.\t-\t.\tgene_id \"G_IPA_NEG\"; transcript_id \"TN2\";\n\
             chr1\tt\texon\t7101\t7300\t.\t+\t.\tgene_id \"G_MULTI_PAS_IPA\"; transcript_id \"TM1\";\n\
             chr1\tt\texon\t7501\t8000\t.\t+\t.\tgene_id \"G_MULTI_PAS_IPA\"; transcript_id \"TM1\";\n\
             chr1\tt\texon\t7101\t7300\t.\t+\t.\tgene_id \"G_MULTI_PAS_IPA\"; transcript_id \"TM2\";\n\
             chr1\tt\texon\t7501\t8400\t.\t+\t.\tgene_id \"G_MULTI_PAS_IPA\"; transcript_id \"TM2\";\n\
             chr1\tt\texon\t7101\t7300\t.\t+\t.\tgene_id \"G_MULTI_PAS_IPA\"; transcript_id \"TM3\";\n\
             chr1\tt\texon\t7501\t7650\t.\t+\t.\tgene_id \"G_MULTI_PAS_IPA\"; transcript_id \"TM3\";\n\
             chr1\tt\texon\t9001\t9500\t.\t+\t.\tgene_id \"G_MULTI_PAS_IPA\"; transcript_id \"TM3\";\n",
        )
        .unwrap();

        let icfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa, &gtf, &lidx, &icfg).unwrap();
        let idx = MmapIndex::open_no_decoys(&lidx).unwrap();
        let cfg = EventConfig {
            mean_read_len: 100.0,
            min_anno_overhang: 4,
            ..Default::default()
        };

        for name in ["G_IPA_POS", "G_IPA_NEG"] {
            let gid = (0..idx.genes().len())
                .find(|&i| idx.get_str(idx.genes()[i].gene_id) == name)
                .unwrap() as u32;
            let nodes = idx.gene_nodes(gid);
            let ipa_idx = nodes
                .iter()
                .position(|n| n.motif() == EdgeMotif::IPA)
                .unwrap_or_else(|| panic!("{name}: expected an EdgeMotif::IPA node, got {nodes:?}"));
            assert_eq!(ipa_idx, 2, "{name}: IPA tail should be node 2");

            // Balanced readthrough (99 reads over avail=99) vs canonical spliced (93 reads over avail=93) -> Psi = 0.50
            let empty_nodes: FxHashMap<(u32, u16), f64> = FxHashMap::default();
            let mut edges_map: FxHashMap<(u32, u16, u16), (f64, u32, u32)> = FxHashMap::default();
            edges_map.insert((gid, 1, 2), (99.0, 40, 3));
            edges_map.insert((gid, 1, 3), (93.0, 40, 3));
            let evs = quantify_all_events(&idx, &empty_nodes, &edges_map, &cfg);
            let ipa_ev = evs
                .iter()
                .find(|e| e.gene_id == gid && e.node_1based == 3)
                .unwrap(); // 1-based node 3 = idx 2
            assert_eq!(ipa_ev.event_type, "IPA");
            assert!(
                (ipa_ev.psi.unwrap() - 0.50).abs() < 1e-6,
                "{name}: expected unbiased Psi=0.50, got {:?}",
                ipa_ev.psi
            );

            // PCR-stack capping on IPA contiguous edge: distinct_pos=1, raw=50 -> capped (much lower than 50)
            let mut edges_stack: FxHashMap<(u32, u16, u16), (f64, u32, u32)> = FxHashMap::default();
            edges_stack.insert((gid, 1, 2), (50.0, 1, 50));
            edges_stack.insert((gid, 1, 3), (50.0, 30, 2));
            let evs_stack = quantify_all_events(&idx, &empty_nodes, &edges_stack, &cfg);
            let ipa_stack = evs_stack
                .iter()
                .find(|e| e.gene_id == gid && e.node_1based == 3)
                .unwrap();
            assert!(
                ipa_stack.psi.unwrap() < 0.25,
                "{name}: 1-position PCR stack on IPA boundary must be capped, got {:?}",
                ipa_stack.psi
            );
        }

        // Verify (LL, RS) multi-PAS composite IPA sub-node stays NA
        let multi_gid = (0..idx.genes().len())
            .find(|&i| idx.get_str(idx.genes()[i].gene_id) == "G_MULTI_PAS_IPA")
            .unwrap() as u32;
        let multi_nodes = idx.gene_nodes(multi_gid);
        assert!(
            !multi_nodes.iter().any(|n| n.motif() == EdgeMotif::IPA),
            "(LL, RS) multi-PAS intronic tail must NOT be classified as EdgeMotif::IPA: {multi_nodes:?}"
        );
    }

    #[test]
    fn test_ri_intron_body_pooling_snorna_guard_and_5p_ipa_bleed() {
        use crate::graph::EdgeType;
        use crate::index::{GeneRecord, StrRef};

        let mk_node = |coord: u32, len: u32, l: EdgeType, r: EdgeType| NodeRecord {
            gene_seq_offset: 0,
            genomic_coord: coord,
            len,
            acceptor_flank_2bit: 0,
            donor_flank_2bit: 0,
            edges_packed: l.as_u8() | (r.as_u8() << 4),
            splice_meta: 0,
            acceptor_flank_len: 0,
            donor_flank_len: 0,
        };
        let gene = GeneRecord {
            gene_id: StrRef { offset: 0, len: 0 },
            gene_name: StrRef { offset: 0, len: 0 },
            seq_offset: 0,
            chrom_id: 0,
            genomic_start: 1001,
            genomic_end: 2400,
            seq_len: 1400,
            node_offset: 0,
            num_nodes: 3,
            tx_offset: 0,
            num_tx: 2,
            anno_jnc_offset: 0,
            num_anno_jnc: 1,
            mean_tx_len: 900.0,
            flags: GeneRecord::FLAG_POS_STRAND,
        };
        // Exon 1 (200 bp) -> RI node 1 (1,000 bp, (LL, RR)) -> Exon 2 (200 bp)
        let nodes = vec![
            mk_node(1001, 200, EdgeType::SL, EdgeType::LL),
            mk_node(1201, 1000, EdgeType::LL, EdgeType::RR),
            mk_node(2201, 200, EdgeType::RR, EdgeType::RS),
        ];
        let cfg = EventConfig {
            mean_read_len: 100.0,
            min_anno_overhang: 4,
            min_overhang: 8,
            ..Default::default()
        };
        let bnd_eff = edge_effective_length(&nodes, true, 0, 1, true, &cfg); // 99/93
        let skip_eff = edge_effective_length(&nodes, true, 0, 2, true, &cfg); // 1.0

        // 1. True retained intron (1,000 bp, 50% retention, SE):
        //    rate = 20 per ref_span (93 bp) => left=20*(99/93)=21.29, right=21.29,
        //    body=20*(901/93)=193.76, skip=20.0.
        let edges_true_ri = vec![
            PathEdge { src: 0, dst: 1, count: 20.0 * bnd_eff, eff_len: bnd_eff },
            PathEdge { src: 1, dst: 2, count: 20.0 * bnd_eff, eff_len: bnd_eff },
            PathEdge { src: 0, dst: 2, count: 20.0, eff_len: skip_eff },
        ];
        let body_expected = 20.0 * (901.0 / 93.0);
        let ev_body = quantify_spliced_node_with_body(
            0, &gene, &nodes, &edges_true_ri, 200.0, 1, EdgeMotif::RI, body_expected, 0.0, &cfg,
        );
        let psi_body = ev_body.psi.expect("true RI must quantify");
        assert!(
            (psi_body - 0.50).abs() < 0.01,
            "true 50% RI must recover PSI ≈ 0.50, got {psi_body:.4}"
        );
        let width_body = ev_body.ci_hi.unwrap() - ev_body.ci_lo.unwrap();
        // Compare CI width against boundary-only (62.6 reads, equal counts, no body)
        let (b_lo, b_hi) = beta_posterior_ci_90(0.50, 40.0 * bnd_eff + 20.0);
        let width_bnd_only = b_hi - b_lo;
        assert!(
            width_body < width_bnd_only,
            "RI body pooling must tighten 90% CI ({width_body:.4} vs boundary-only {width_bnd_only:.4})"
        );
        assert!(ev_body.ci_lo.unwrap() <= psi_body && psi_body <= ev_body.ci_hi.unwrap());

        // 1b. True retained intron in PE mode (2x150, F=250): verify exact PE effective length
        let cfg_pe = EventConfig {
            mean_read_len: 150.0,
            mean_frag_len: Some(250.0),
            min_anno_overhang: 4,
            min_overhang: 8,
            ..Default::default()
        };
        let bnd_eff_pe = edge_effective_length(&nodes, true, 0, 1, true, &cfg_pe);
        let s_pe = 250.0 - 8.0 + 1.0; // 243
        let b_pe = 1000.0 - 150.0 + 1.0; // 851
        let edges_pe = vec![
            PathEdge { src: 0, dst: 1, count: 20.0 * bnd_eff_pe, eff_len: bnd_eff_pe },
            PathEdge { src: 1, dst: 2, count: 20.0 * bnd_eff_pe, eff_len: bnd_eff_pe },
            PathEdge { src: 0, dst: 2, count: 20.0, eff_len: 1.0 },
        ];
        let ev_pe = quantify_spliced_node_with_body(
            0, &gene, &nodes, &edges_pe, 200.0, 1, EdgeMotif::RI, 20.0 * (b_pe / s_pe), 0.0, &cfg_pe,
        );
        let psi_pe = ev_pe.psi.expect("PE RI must quantify");
        assert!(
            (psi_pe - 0.50).abs() < 0.015,
            "PE 50% RI must recover PSI ≈ 0.50 without PE bias, got {psi_pe:.4}"
        );

        // 2a. Internal snoRNA / unannotated exon spike with 0 boundary reads -> PSI must stay 0.0!
        let edges_snorna_zero = vec![
            PathEdge { src: 0, dst: 2, count: 100.0, eff_len: skip_eff },
        ];
        let ev_snorna0 = quantify_spliced_node_with_body(
            0, &gene, &nodes, &edges_snorna_zero, 100.0, 1, EdgeMotif::RI, 5000.0, 0.0, &cfg,
        );
        assert_eq!(
            ev_snorna0.psi, Some(0.0),
            "0-boundary snoRNA body spike must stay PSI=0.0, got {:?}",
            ev_snorna0.psi
        );

        // 2b. Internal snoRNA spike with 2 background boundary reads & 1,000 body reads -> guarded!
        let edges_snorna_bg = vec![
            PathEdge { src: 0, dst: 1, count: 1.0, eff_len: bnd_eff },
            PathEdge { src: 1, dst: 2, count: 1.0, eff_len: bnd_eff },
            PathEdge { src: 0, dst: 2, count: 100.0, eff_len: skip_eff },
        ];
        let ev_snorna_bg = quantify_spliced_node_with_body(
            0, &gene, &nodes, &edges_snorna_bg, 100.0, 1, EdgeMotif::RI, 1000.0, 0.0, &cfg,
        );
        assert!(
            ev_snorna_bg.psi.unwrap() < 0.05,
            "extreme snoRNA body spike with 2 background boundary reads must be guarded (<0.05), got {:?}",
            ev_snorna_bg.psi
        );

        // 3. 5'-IPA / pre-mRNA asymmetric bleed (left=80, right=0, sparse body=10, skip=100)
        //    Previously boundary-only inflated this to PSI=0.43; body + missing 3' boundary keeps it low (<0.12).
        let edges_5p_bleed = vec![
            PathEdge { src: 0, dst: 1, count: 80.0, eff_len: bnd_eff },
            PathEdge { src: 0, dst: 2, count: 100.0, eff_len: skip_eff },
        ];
        let ev_bleed = quantify_spliced_node_with_body(
            0, &gene, &nodes, &edges_5p_bleed, 100.0, 1, EdgeMotif::RI, 10.0, 0.0, &cfg,
        );
        assert!(
            ev_bleed.psi.unwrap() < 0.12,
            "5'-IPA asymmetric bleed with sparse body must stay calibrated (<0.12), got {:?}",
            ev_bleed.psi
        );
    }
}
