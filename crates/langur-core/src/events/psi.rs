//! Stage 2: Local splice-graph event PSI quantification across all Whippet motifs
//! (`CE`, `AA`, `AD`, `RI`, `TS`, `TE`, `AF`, `AL`, and `BS` with `--circ`),
//! true junction-overhang effective lengths, MAJIQ-style PCR-stack soft-capping,
//! neutral `K_1` EM / optional complex VBEM, and Beta/Dirichlet `Inf_Var` + 90% CIs.

use crate::events::gibbs::{
    sample_complex_event_gibbs_runs, AmbigGroup, AmbigRuns, GroupKind, DEFAULT_GIBBS_BURN_IN,
    DEFAULT_GIBBS_THIN,
};
use crate::events::reduce::{complexity, reduce_graph, shannon_entropy, PathEdge, ReducedPath};
use crate::graph::EdgeMotif;
use crate::index::{MmapIndex, NodeRecord};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use smallvec::{smallvec, SmallVec};
use statrs::distribution::{Beta, ContinuousCDF};
use statrs::function::gamma::digamma;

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

/// Bounded-memory streaming Stage-2 event quantifier: schedules 64-gene units in ascending order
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

    const UNIT_GENES: usize = 64;
    let n_workers = rayon::current_num_threads().max(1);
    if n_workers <= 1 || n_genes <= UNIT_GENES {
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
    let (tx, rx) = mpsc::channel::<(usize, Vec<EventRecord>)>();
    let mut first_err: Option<E> = None;

    let gn_ref = &gene_nodes;
    let ge_ref = &gene_edges;
    let dj_ref = &gene_dj;
    let next_ref = &next_unit;

    rayon::in_place_scope(|s| {
        for _ in 0..n_workers {
            let tx_w = tx.clone();
            s.spawn(move |_| loop {
                let u = next_ref.fetch_add(1, Ordering::Relaxed);
                if u >= num_units {
                    break;
                }
                let g_start = u * UNIT_GENES;
                let g_end = (g_start + UNIT_GENES).min(n_genes);
                let mut evs = Vec::new();
                for gidx in g_start..g_end {
                    let gid = gidx as u32;
                    evs.extend(quantify_gene_events(
                        idx,
                        gid,
                        gn_ref.get(gidx),
                        ge_ref.get(gidx),
                        dj_ref.get(gidx),
                        cfg,
                    ));
                }
                if tx_w.send((u, evs)).is_err() {
                    break;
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
                if pending_batch.len() >= 2048 {
                    let to_flush = std::mem::take(&mut pending_batch);
                    if let Err(e) = flush_events(to_flush, &mut summary, &mut on_batch) {
                        first_err = Some(e);
                    }
                }
            } else {
                ready.insert(u, evs);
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

fn quantify_gene_events(
    idx: &MmapIndex,
    gene_id: u32,
    node_counts_raw: &[(u16, f64)],
    edge_counts_raw: &[(u16, u16, f64, u32, u32)],
    node_double_jnc_raw: &[(u16, f64)],
    cfg: &EventConfig,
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
            let touches_ri_or_ipa = matches!(
                nodes[u as usize].motif(),
                EdgeMotif::RI | EdgeMotif::IPA
            ) || matches!(
                nodes[v as usize].motif(),
                EdgeMotif::RI | EdgeMotif::IPA
            );
            let adj_cnt = apply_pcr_stack_cap(raw_cnt, dpos, is_anno, touches_ri_or_ipa, cfg);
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

    let mut out = Vec::new();
    let mut i = 0usize;

    while i < n_nodes {
        let motif = nodes[i].motif();
        let next_is_te = i + 1 < n_nodes && nodes[i + 1].motif() == EdgeMotif::TE;

        match motif {
            EdgeMotif::NA => {
                if !next_is_te {
                    out.push(empty_event(gene_id, gene, nodes, i, motif.as_str()));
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
                out.extend(evts);
                i = next_i.max(i + 1);
            }
            _ => {
                // Spliced / boundary event: CE, AA, AD, RI, AF, AL, IPA
                let evt = quantify_spliced_node(
                    gene_id,
                    gene,
                    nodes,
                    &linear_edges,
                    max_edge_val,
                    i as u16,
                    motif,
                    local_double_jnc[i],
                    cfg,
                );
                out.push(evt);
                i += 1;
            }
        }
    }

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

    // Deduplicate physical reads/fragments that simultaneously traversed BOTH an incoming edge
    // `(u, node)` and an outgoing edge `(node, w)` (e.g. double-junction microexon reads):
    // - `total_reads` reports physical distinct reads (`S1 + S2 + D + Y`) instead of `S1 + S2 + 2D + Y`.
    // - `n_inc_eff = X^2 / (X + 2D)` gives the exact Poisson-sum variance-equivalent inclusion count
    //   (`Var(S1 + S2 + 2D) = S1 + S2 + 4D = X + 2D`), matching `D` at 100% overlap and `X` at 0% overlap.
    let d_eff = double_jnc_cnt.max(0.0).min(inc_in_val.min(inc_out_val));
    let physical_connecting = (connecting_val - d_eff).max(0.0);
    let total_reads = physical_connecting + spanning_val;
    let n_inc_eff = if connecting_val > 0.0 && d_eff > 0.0 {
        (connecting_val * connecting_val) / (connecting_val + 2.0 * d_eff)
    } else {
        connecting_val
    };
    let n_eff_var = n_inc_eff + spanning_val;
    let inc_var_scale = if connecting_val > 0.0 && d_eff > 0.0 {
        (n_inc_eff / connecting_val).clamp(0.5, 1.0)
    } else {
        1.0
    };
    let is_alt_ss = matches!(motif, EdgeMotif::AA | EdgeMotif::AD);

    // Pure inclusion (no skipping edges)
    if exc_edges.is_empty() {
        let valid = !inc_edges.is_empty()
            && (connecting_val >= 2.0 || (connecting_val >= 1.0 && is_alt_ss));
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
    for e in &inc_edges {
        inc_nodes[(e.src - min_v) as usize] = true;
        inc_nodes[(e.dst - min_v) as usize] = true;
    }
    for e in &exc_edges {
        exc_nodes[(e.src - min_v) as usize] = true;
        exc_nodes[(e.dst - min_v) as usize] = true;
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

    let mut bridge_edges: Vec<PathEdge> = Vec::new();
    // Left outward sweep: propagate from `node - 1` down to `min_v + 1`
    for e in left_cands {
        let dst_off = (e.dst - min_v) as usize;
        let touches_inc = inc_nodes[dst_off];
        let touches_exc = exc_nodes[dst_off];
        if touches_inc {
            inc_edges.push(e);
            inc_nodes[(e.src - min_v) as usize] = true;
        }
        if touches_exc {
            exc_edges.push(e);
            exc_nodes[(e.src - min_v) as usize] = true;
        }
        if touches_inc || touches_exc {
            bridge_edges.push(e);
        }
    }
    // Right outward sweep: propagate from `node + 1` up to `max_v - 1`
    for e in right_cands {
        let src_off = (e.src - min_v) as usize;
        let touches_inc = inc_nodes[src_off];
        let touches_exc = exc_nodes[src_off];
        if touches_inc {
            inc_edges.push(e);
            inc_nodes[(e.dst - min_v) as usize] = true;
        }
        if touches_exc {
            exc_edges.push(e);
            exc_nodes[(e.dst - min_v) as usize] = true;
        }
        if touches_inc || touches_exc {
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
    let mut ambig_read_sum = 0.0f64;

    for e in &local_edges {
        // Scale both `count` and `eff_len` on edges touching `node` by `inc_var_scale` so
        // `count / eff_len` (and hence mean PSI) is invariant while path counts enter EM/Gibbs
        // on the independent-read scale (preserving unscaled `local_edges` for column 14 `Edges`).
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
        for (pi, p) in inc_paths.iter_mut().enumerate() {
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
                p.eff_len += eff_l;
            }
        }
        for (pi, p) in exc_paths.iter_mut().enumerate() {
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
                p.eff_len += eff_l;
            }
        }
        if num_compat == 1 {
            let pid = run_lo as usize;
            if pid < n_inc {
                inc_paths[pid].count += eff_c;
            } else {
                exc_paths[pid - n_inc].count += eff_c;
            }
        } else if num_compat > 1 && eff_c > 0.0 {
            ambig_read_sum += eff_c;
            if cur_runs.is_empty() {
                ambig_groups.add_single_run_merged(run_lo, run_hi, eff_c);
            } else {
                cur_runs.push((run_lo, run_hi));
                ambig_groups.add_runs_merged(&cur_runs, num_compat, eff_c, &mut scratch_ids);
            }
        }
    }

    // Ensure every path has positive effective length
    for p in inc_paths.iter_mut().chain(exc_paths.iter_mut()) {
        if p.eff_len <= 0.0 {
            p.eff_len = 1.0;
        }
    }

    // Run local EM (neutral EM for binary K_1 events; optional VBEM for complex K_n >= 2 events)
    let k_n = complexity(n_tot);
    let vb_prior = if k_n >= 2 { cfg.complex_vb_prior } else { None };
    let (all_psi, converged_counts) =
        solve_local_path_em(&inc_paths, &exc_paths, &ambig_groups, vb_prior, 750);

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

    let (ci_lo, ci_hi, inf_var) = if k_n >= 2
        && !ambig_groups.is_empty()
        && cfg.gibbs_samples >= 2
    {
        if let Some(gs) = sample_complex_event_gibbs_runs(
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
        ) {
            (gs.ci_lo, gs.ci_hi, gs.inf_var)
        } else {
            let (lo, hi) = beta_posterior_ci_90(psi, n_eff_var);
            let iv = compute_inferential_var(
                psi,
                n_eff_var,
                &converged_counts[..n_inc],
                &converged_counts[n_inc..],
                ambig_read_sum,
                k_n,
            );
            (lo, hi, iv)
        }
    } else {
        // Binary K_1 events (or unambiguous events, or --gibbs-samples 0): exact closed-form O(1)
        let (lo, hi) = beta_posterior_ci_90(psi, n_eff_var);
        let iv = compute_inferential_var(
            psi,
            n_eff_var,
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

/// Pre-built per-event execution plan for `local_em_e_step_planned`, amortized across all EM
/// iterations of a `solve_local_path_em` call (`SmallVec` avoids heap allocations for `G <= 64`).
///
/// Groups are partitioned by kind and sorted descending by `num_paths` so 4-way lockstep `denom`
/// batches have matched lengths while preserving exact left-to-right IEEE-754 summation per group
/// and exact original `0..G` group order during `counts` updates.
struct LocalEmPlan {
    sr_idxs: SmallVec<[u32; 32]>,
    runs_idxs: SmallVec<[u32; 32]>,
    id_idxs: SmallVec<[u32; 32]>,
    dup_pairs: SmallVec<[(u32, u32); 32]>,
    denoms: SmallVec<[f64; 64]>,
    scales: SmallVec<[f64; 64]>,
}

impl LocalEmPlan {
    fn new(ambig: &AmbigRuns) -> Self {
        let g_len = ambig.groups.len();
        let mut sr_idxs: SmallVec<[u32; 32]> = SmallVec::new();
        let mut runs_idxs: SmallVec<[u32; 32]> = SmallVec::new();
        let mut id_idxs: SmallVec<[u32; 32]> = SmallVec::new();
        let mut dup_pairs: SmallVec<[(u32, u32); 32]> = SmallVec::new();
        for (i, g) in ambig.groups.iter().enumerate() {
            if g.denom_src != u16::MAX && (g.denom_src as usize) < i {
                dup_pairs.push((i as u32, g.denom_src as u32));
                continue;
            }
            match g.kind {
                GroupKind::SingleRun => sr_idxs.push(i as u32),
                GroupKind::Runs => runs_idxs.push(i as u32),
                GroupKind::Ids => id_idxs.push(i as u32),
            }
        }
        sr_idxs.sort_unstable_by(|&a, &b| {
            ambig.groups[b as usize]
                .num_paths
                .cmp(&ambig.groups[a as usize].num_paths)
        });
        if !runs_idxs.is_empty() {
            // Fold trailing `sr_idxs.len() % 4` SingleRun groups into `runs_idxs` so leftover
            // SingleRun groups pair with Runs groups into full 4-way lockstep batches.
            let sr_rem = sr_idxs.len() % 4;
            if sr_rem != 0 {
                let keep = sr_idxs.len() - sr_rem;
                runs_idxs.extend_from_slice(&sr_idxs[keep..]);
                sr_idxs.truncate(keep);
            }
            runs_idxs.sort_unstable_by(|&a, &b| {
                ambig.groups[b as usize]
                    .num_paths
                    .cmp(&ambig.groups[a as usize].num_paths)
            });
        }
        id_idxs.sort_unstable_by(|&a, &b| {
            ambig.groups[b as usize]
                .num_paths
                .cmp(&ambig.groups[a as usize].num_paths)
        });
        Self {
            sr_idxs,
            runs_idxs,
            id_idxs,
            dup_pairs,
            denoms: smallvec![0.0; g_len],
            scales: smallvec![0.0; g_len],
        }
    }
}

#[inline]
fn init_contig_stream<'a>(
    g: &AmbigGroup,
    prev: &'a [f64],
    runs: &'a [(u16, u16)],
) -> (&'a [f64], &'a [(u16, u16)]) {
    let start = g.start as usize;
    let end = g.end as usize;
    if g.kind == GroupKind::SingleRun {
        (&prev[start..end], &[])
    } else {
        (&[], &runs[start..end])
    }
}

#[inline]
fn sum_runs_into(mut d: f64, prev: &[f64], runs: &[(u16, u16)]) -> f64 {
    for &(lo, hi) in runs {
        for &p in &prev[lo as usize..hi as usize] {
            d += p;
        }
    }
    d
}

/// Planned 4-way lockstep E-step over flat run-encoded [`AmbigRuns`]:
/// 1. Sums `denom` in 4-way register-local lockstep across `SingleRun`, `Runs`, and `Ids` groups
///    (breaking the scalar `fadd` dependency chain while preserving exact left-to-right IEEE-754
///    summation per group), and copies linked duplicate `denom`s from `quantify_tandem_utr`.
/// 2. Pipelines all `weight / denom` divisions in one decoupled pass.
/// 3. Applies `counts` updates in exact `0..G` group order, fusing 4 consecutive overlapping
///    `SingleRun` groups over their common `[lo_max, hi_min)` intersection.
fn local_em_e_step_planned(
    ambig: &AmbigRuns,
    plan: &mut LocalEmPlan,
    prev_psi: &[f64],
    counts: &mut [f64],
) {
    let n_tot = prev_psi.len();
    let prev = &prev_psi[..n_tot];
    let cnt = &mut counts[..n_tot];
    let groups = &ambig.groups;
    let g_len = groups.len();
    let denoms = &mut plan.denoms[..g_len];
    let scales = &mut plan.scales[..g_len];

    // Denom pass (SingleRun): 4-way (and 2-way tail) lockstep summation
    let sr = &plan.sr_idxs;
    let mut i = 0;
    while i + 4 <= sr.len() {
        let (i0, i1, i2, i3) = (
            sr[i] as usize,
            sr[i + 1] as usize,
            sr[i + 2] as usize,
            sr[i + 3] as usize,
        );
        let (g0, g1, g2, g3) = (&groups[i0], &groups[i1], &groups[i2], &groups[i3]);
        let p0 = &prev[g0.start as usize..g0.end as usize];
        let p1 = &prev[g1.start as usize..g1.end as usize];
        let p2 = &prev[g2.start as usize..g2.end as usize];
        let p3 = &prev[g3.start as usize..g3.end as usize];
        let m = p0.len().min(p1.len()).min(p2.len()).min(p3.len());
        let (s0, r0) = p0.split_at(m);
        let (s1, r1) = p1.split_at(m);
        let (s2, r2) = p2.split_at(m);
        let (s3, r3) = p3.split_at(m);
        let (mut d0, mut d1, mut d2, mut d3) = (0.0, 0.0, 0.0, 0.0);
        for k in 0..m {
            d0 += s0[k];
            d1 += s1[k];
            d2 += s2[k];
            d3 += s3[k];
        }
        for &p in r0 {
            d0 += p;
        }
        for &p in r1 {
            d1 += p;
        }
        for &p in r2 {
            d2 += p;
        }
        for &p in r3 {
            d3 += p;
        }
        denoms[i0] = d0;
        denoms[i1] = d1;
        denoms[i2] = d2;
        denoms[i3] = d3;
        i += 4;
    }
    while i + 2 <= sr.len() {
        let (i0, i1) = (sr[i] as usize, sr[i + 1] as usize);
        let (g0, g1) = (&groups[i0], &groups[i1]);
        let p0 = &prev[g0.start as usize..g0.end as usize];
        let p1 = &prev[g1.start as usize..g1.end as usize];
        let m = p0.len().min(p1.len());
        let (s0, r0) = p0.split_at(m);
        let (s1, r1) = p1.split_at(m);
        let (mut d0, mut d1) = (0.0, 0.0);
        for k in 0..m {
            d0 += s0[k];
            d1 += s1[k];
        }
        for &p in r0 {
            d0 += p;
        }
        for &p in r1 {
            d1 += p;
        }
        denoms[i0] = d0;
        denoms[i1] = d1;
        i += 2;
    }
    if i < sr.len() {
        let i0 = sr[i] as usize;
        let g0 = &groups[i0];
        let mut d0 = 0.0;
        for &p in &prev[g0.start as usize..g0.end as usize] {
            d0 += p;
        }
        denoms[i0] = d0;
    }

    // Denom pass (Runs + any folded SingleRun remainder): 4-way / 2-way register-local lockstep
    let rg = &plan.runs_idxs;
    let mut i = 0;
    while i + 4 <= rg.len() {
        let (i0, i1, i2, i3) = (
            rg[i] as usize,
            rg[i + 1] as usize,
            rg[i + 2] as usize,
            rg[i + 3] as usize,
        );
        let (mut c0, mut r0) = init_contig_stream(&groups[i0], prev, &ambig.runs);
        let (mut c1, mut r1) = init_contig_stream(&groups[i1], prev, &ambig.runs);
        let (mut c2, mut r2) = init_contig_stream(&groups[i2], prev, &ambig.runs);
        let (mut c3, mut r3) = init_contig_stream(&groups[i3], prev, &ambig.runs);
        let (mut d0, mut d1, mut d2, mut d3) = (0.0, 0.0, 0.0, 0.0);
        'batch4: loop {
            while c0.is_empty() {
                if let Some((&(lo, hi), rest)) = r0.split_first() {
                    r0 = rest;
                    c0 = &prev[lo as usize..hi as usize];
                } else {
                    break 'batch4;
                }
            }
            while c1.is_empty() {
                if let Some((&(lo, hi), rest)) = r1.split_first() {
                    r1 = rest;
                    c1 = &prev[lo as usize..hi as usize];
                } else {
                    break 'batch4;
                }
            }
            while c2.is_empty() {
                if let Some((&(lo, hi), rest)) = r2.split_first() {
                    r2 = rest;
                    c2 = &prev[lo as usize..hi as usize];
                } else {
                    break 'batch4;
                }
            }
            while c3.is_empty() {
                if let Some((&(lo, hi), rest)) = r3.split_first() {
                    r3 = rest;
                    c3 = &prev[lo as usize..hi as usize];
                } else {
                    break 'batch4;
                }
            }
            let m = c0.len().min(c1.len()).min(c2.len()).min(c3.len());
            let (s0, t0) = c0.split_at(m);
            let (s1, t1) = c1.split_at(m);
            let (s2, t2) = c2.split_at(m);
            let (s3, t3) = c3.split_at(m);
            for k in 0..m {
                d0 += s0[k];
                d1 += s1[k];
                d2 += s2[k];
                d3 += s3[k];
            }
            c0 = t0;
            c1 = t1;
            c2 = t2;
            c3 = t3;
        }
        for &p in c0 {
            d0 += p;
        }
        d0 = sum_runs_into(d0, prev, r0);
        for &p in c1 {
            d1 += p;
        }
        d1 = sum_runs_into(d1, prev, r1);
        for &p in c2 {
            d2 += p;
        }
        d2 = sum_runs_into(d2, prev, r2);
        for &p in c3 {
            d3 += p;
        }
        d3 = sum_runs_into(d3, prev, r3);
        denoms[i0] = d0;
        denoms[i1] = d1;
        denoms[i2] = d2;
        denoms[i3] = d3;
        i += 4;
    }
    while i + 2 <= rg.len() {
        let (i0, i1) = (rg[i] as usize, rg[i + 1] as usize);
        let (mut c0, mut r0) = init_contig_stream(&groups[i0], prev, &ambig.runs);
        let (mut c1, mut r1) = init_contig_stream(&groups[i1], prev, &ambig.runs);
        let (mut d0, mut d1) = (0.0, 0.0);
        'batch2: loop {
            while c0.is_empty() {
                if let Some((&(lo, hi), rest)) = r0.split_first() {
                    r0 = rest;
                    c0 = &prev[lo as usize..hi as usize];
                } else {
                    break 'batch2;
                }
            }
            while c1.is_empty() {
                if let Some((&(lo, hi), rest)) = r1.split_first() {
                    r1 = rest;
                    c1 = &prev[lo as usize..hi as usize];
                } else {
                    break 'batch2;
                }
            }
            let m = c0.len().min(c1.len());
            let (s0, t0) = c0.split_at(m);
            let (s1, t1) = c1.split_at(m);
            for k in 0..m {
                d0 += s0[k];
                d1 += s1[k];
            }
            c0 = t0;
            c1 = t1;
        }
        for &p in c0 {
            d0 += p;
        }
        d0 = sum_runs_into(d0, prev, r0);
        for &p in c1 {
            d1 += p;
        }
        d1 = sum_runs_into(d1, prev, r1);
        denoms[i0] = d0;
        denoms[i1] = d1;
        i += 2;
    }
    if i < rg.len() {
        let i0 = rg[i] as usize;
        let (c0, r0) = init_contig_stream(&groups[i0], prev, &ambig.runs);
        let mut d0 = 0.0;
        for &p in c0 {
            d0 += p;
        }
        denoms[i0] = sum_runs_into(d0, prev, r0);
    }

    // Denom pass (Ids): 4-way (and 2-way tail) lockstep summation
    let ig = &plan.id_idxs;
    let mut i = 0;
    while i + 4 <= ig.len() {
        let (i0, i1, i2, i3) = (
            ig[i] as usize,
            ig[i + 1] as usize,
            ig[i + 2] as usize,
            ig[i + 3] as usize,
        );
        let (g0, g1, g2, g3) = (&groups[i0], &groups[i1], &groups[i2], &groups[i3]);
        let p0 = &ambig.ids[g0.start as usize..g0.end as usize];
        let p1 = &ambig.ids[g1.start as usize..g1.end as usize];
        let p2 = &ambig.ids[g2.start as usize..g2.end as usize];
        let p3 = &ambig.ids[g3.start as usize..g3.end as usize];
        let m = p0.len().min(p1.len()).min(p2.len()).min(p3.len());
        let (s0, r0) = p0.split_at(m);
        let (s1, r1) = p1.split_at(m);
        let (s2, r2) = p2.split_at(m);
        let (s3, r3) = p3.split_at(m);
        let (mut d0, mut d1, mut d2, mut d3) = (0.0, 0.0, 0.0, 0.0);
        for k in 0..m {
            d0 += prev[s0[k] as usize];
            d1 += prev[s1[k] as usize];
            d2 += prev[s2[k] as usize];
            d3 += prev[s3[k] as usize];
        }
        for &pid in r0 {
            d0 += prev[pid as usize];
        }
        for &pid in r1 {
            d1 += prev[pid as usize];
        }
        for &pid in r2 {
            d2 += prev[pid as usize];
        }
        for &pid in r3 {
            d3 += prev[pid as usize];
        }
        denoms[i0] = d0;
        denoms[i1] = d1;
        denoms[i2] = d2;
        denoms[i3] = d3;
        i += 4;
    }
    while i + 2 <= ig.len() {
        let (i0, i1) = (ig[i] as usize, ig[i + 1] as usize);
        let (g0, g1) = (&groups[i0], &groups[i1]);
        let p0 = &ambig.ids[g0.start as usize..g0.end as usize];
        let p1 = &ambig.ids[g1.start as usize..g1.end as usize];
        let m = p0.len().min(p1.len());
        let (s0, r0) = p0.split_at(m);
        let (s1, r1) = p1.split_at(m);
        let (mut d0, mut d1) = (0.0, 0.0);
        for k in 0..m {
            d0 += prev[s0[k] as usize];
            d1 += prev[s1[k] as usize];
        }
        for &pid in r0 {
            d0 += prev[pid as usize];
        }
        for &pid in r1 {
            d1 += prev[pid as usize];
        }
        denoms[i0] = d0;
        denoms[i1] = d1;
        i += 2;
    }
    if i < ig.len() {
        let i0 = ig[i] as usize;
        let g0 = &groups[i0];
        let mut d0 = 0.0;
        for &pid in &ambig.ids[g0.start as usize..g0.end as usize] {
            d0 += prev[pid as usize];
        }
        denoms[i0] = d0;
    }

    // Reuse bit-identical denoms for linked duplicate groups (e.g. tandem UTR node/edge pairs)
    for &(dup, src) in &plan.dup_pairs {
        denoms[dup as usize] = denoms[src as usize];
    }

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
        for ((out_v, &c), &el) in psi.iter_mut().zip(&counts).zip(&eff_len) {
            let alpha = a0 + c.max(0.0);
            let v = if alpha > 1e-12 {
                digamma(alpha).exp() / el
            } else {
                0.0
            };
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
        let mut plan = (ambig.groups.len() >= 4).then(|| LocalEmPlan::new(ambig));
        for _ in 0..max_iters {
            std::mem::swap(&mut prev_psi, &mut psi);
            counts.copy_from_slice(&uniq);
            if let Some(p) = plan.as_mut() {
                local_em_e_step_planned(ambig, p, &prev_psi, &mut counts);
            } else {
                local_em_e_step(ambig, &prev_psi, &mut counts);
            }

            let mut s = 0.0;
            for ((out_v, &c), &el) in psi.iter_mut().zip(&counts).zip(&eff_len) {
                let alpha = a0 + c.max(0.0);
                let v = if alpha > 1e-12 {
                    digamma(alpha).exp() / el
                } else {
                    0.0
                };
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
        for ((out_v, &c), &el) in psi.iter_mut().zip(&counts).zip(&eff_len) {
            let v = c.max(0.0) / el;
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
        let mut plan = (ambig.groups.len() >= 4).then(|| LocalEmPlan::new(ambig));
        for _ in 0..max_iters {
            std::mem::swap(&mut prev_psi, &mut psi);
            counts.copy_from_slice(&uniq);
            if let Some(p) = plan.as_mut() {
                local_em_e_step_planned(ambig, p, &prev_psi, &mut counts);
            } else {
                local_em_e_step(ambig, &prev_psi, &mut counts);
            }

            let mut s = 0.0;
            for ((out_v, &c), &el) in psi.iter_mut().zip(&counts).zip(&eff_len) {
                let v = c.max(0.0) / el;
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

    let mut cur = start_idx;
    while cur < n_nodes && nodes[cur].motif() == motif {
        cur += 1;
    }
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
    let emit_anchor_ts = motif == EdgeMotif::TS
        && cur < n_nodes
        && nodes[cur].motif() == EdgeMotif::NA
        && !(cur + 1 < n_nodes && nodes[cur + 1].motif() == EdgeMotif::TE);
    let emit_anchor_te = motif == EdgeMotif::TE && start_idx > 0 && nodes[start_n].motif() == EdgeMotif::NA;
    let next_i = if emit_anchor_ts { cur + 1 } else { cur };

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
    if let Ok(dist) = Beta::new(a, b) {
        (dist.inverse_cdf(0.05), dist.inverse_cdf(0.95))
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
        // (14, 15) lies inside [1, 34]. Both inc and exc must share (14, 15) symmetrically!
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
            "expected PSI > 0.99 with alt-TSS + shared (14,15), got {psi2:.4} (inc={:?}, exc={:?})",
            ev2.inc_paths,
            ev2.exc_paths
        );
        assert!(
            ev2.inc_paths.iter().any(|(p, _)| p.first().copied() == Some(14) && p.last().copied() == Some(34)),
            "expected inclusion path starting at 14 sharing (14,15), got {:?}",
            ev2.inc_paths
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
}
