//! Hybrid ungapped + zero-allocation stack-banded Gotoh affine-gap X-drop spliced extension,
//! SNP-tolerant splice-edge jumping (including SNPs 1–3 bp before exon boundaries),
//! strict-inequality selective decoy validation, and zero-clone reusable scratch buffers.

use crate::align::seed::{
    collect_decoy_seeds, collect_seeds_normalized, DecoyCandidate, GeneAnchor, SeedScratch,
};
use crate::align::{AlignConfig, AlignedNodeSeg, ReadAlignment, SingleAlignOutcome, StrandMode};
use crate::index::{MmapIndex, NodeRecord};
use crate::seq::{
    append_normalized, append_revcomp_normalized, encode_flank_lsb_from_end, encode_flank_msb,
    ASCII_NORM,
};
use rustc_hash::FxHashMap;
use smallvec::SmallVec;

/// Reusable scratch buffers for extension, banded Gotoh DP traceback, and decoy unpacking
/// (split from `SeedScratch` and normalized read buffers so zero `.clone()` or per-read
/// heap allocations happen on the hot path).
pub struct AlignWorkBuf {
    pub decoy_buf: Vec<u8>,
    pub rev_q_buf: Vec<u8>,
    pub rev_r_buf: Vec<u8>,
    pub dp_trace: Vec<u8>,
}

/// Reusable per-thread scratch space for single-end and paired-end alignment.
pub struct AlignScratch {
    pub seed: SeedScratch,
    pub seed_r2: SeedScratch,
    pub fwd_norm: Vec<u8>,
    pub rc_norm: Vec<u8>,
    pub r2_fwd_norm: Vec<u8>,
    pub r2_rc_norm: Vec<u8>,
    pub r2_lookup: FxHashMap<u32, usize>,
    pub work: AlignWorkBuf,
}

impl AlignScratch {
    pub fn new(_cfg: &AlignConfig) -> Self {
        Self {
            seed: SeedScratch::default(),
            seed_r2: SeedScratch::default(),
            fwd_norm: Vec::with_capacity(256),
            rc_norm: Vec::with_capacity(256),
            r2_fwd_norm: Vec::with_capacity(256),
            r2_rc_norm: Vec::with_capacity(256),
            r2_lookup: FxHashMap::default(),
            work: AlignWorkBuf {
                decoy_buf: Vec::with_capacity(512),
                rev_q_buf: Vec::with_capacity(256),
                rev_r_buf: Vec::with_capacity(256),
                dp_trace: Vec::with_capacity(160 * 33),
            },
        }
    }
}

/// Align a single-end read to the `.lidx` splice-graph index with zero per-read scratch clones
/// and strict-inequality selective decoy validation.
pub fn align_single_read(
    idx: &MmapIndex,
    raw_seq: &[u8],
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> SingleAlignOutcome {
    if raw_seq.len() < (idx.header().minimizer_k as usize) {
        return SingleAlignOutcome::Unmapped;
    }

    scratch.fwd_norm.clear();
    let q_has_n = append_normalized(raw_seq, &mut scratch.fwd_norm);

    let (allow_sense, allow_antisense) = match cfg.strand_mode {
        StrandMode::Unstranded | StrandMode::Auto => (true, true),
        StrandMode::ForwardFR => (true, false),
        StrandMode::ReverseRF => (false, true),
    };

    // Disjoint field borrows: zero `.clone()` allocations; compute `rc_norm` & decoy seeds lazily!
    collect_seeds_normalized(
        idx,
        &scratch.fwd_norm,
        q_has_n,
        allow_sense,
        allow_antisense,
        cfg.max_gene_candidates,
        &mut scratch.seed,
    );

    if scratch.seed.gene_candidates.is_empty() {
        return SingleAlignOutcome::Unmapped;
    }

    let read_len = scratch.fwd_norm.len();
    let max_possible = (read_len as i32) * cfg.match_score;
    let min_score = min_valid_score(read_len, cfg);
    let score_tol = score_tolerance(read_len, cfg);

    let mut alignments: SmallVec<[ReadAlignment; 2]> = SmallVec::new();
    let mut best_score = i32::MIN;
    let mut best_hit_count = 0u32;
    let mut rc_ready = false;

    for cand in &scratch.seed.gene_candidates {
        let hit_count = cand.hit_count();
        // Once a multi-hit (>= 4 minimizers) candidate achieved the mathematical maximum score,
        // single-minimizer (hit_count == 1) noise candidates cannot be exact-match paralogs.
        if best_score >= max_possible && best_hit_count >= 4 && hit_count <= 1 {
            break;
        }
        let read_is_sense = cand.read_is_sense();
        let q: &[u8] = if read_is_sense {
            &scratch.fwd_norm
        } else {
            if !rc_ready {
                scratch.rc_norm.clear();
                append_revcomp_normalized(raw_seq, &mut scratch.rc_norm);
                rc_ready = true;
            }
            &scratch.rc_norm
        };
        if let Some(aln) = extend_gene_candidate(
            idx,
            cand.gene_id(),
            read_is_sense,
            scratch.seed.candidate_anchors(cand),
            q,
            q_has_n,
            cfg,
            &mut scratch.work,
        ) {
            if aln.score >= min_score {
                if aln.score > best_score
                    || (aln.score == best_score && hit_count > best_hit_count)
                {
                    best_hit_count = hit_count;
                }
                push_scored_alignment(
                    &mut alignments,
                    &mut best_score,
                    aln,
                    score_tol,
                    cfg.max_multi_hits,
                );
            }
        }
    }

    if alignments.is_empty() {
        return SingleAlignOutcome::Unmapped;
    }

    // Selective decoy validation (Safeguard #1: strict `>` discard!).
    // Mathematically impossible for any decoy to exceed `max_possible`, so defer decoy seed
    // collection completely until `best_score < max_possible && scratch.seed.has_any_decoy_posting`.
    if best_score < max_possible && scratch.seed.has_any_decoy_posting && cfg.max_decoy_candidates > 0 {
        collect_decoy_seeds(
            idx,
            read_len as u32,
            cfg.max_decoy_candidates,
            &mut scratch.seed,
        );
        if !scratch.seed.decoy_candidates.is_empty() {
            if !rc_ready
                && scratch
                    .seed
                    .decoy_candidates
                    .iter()
                    .any(|d| !d.read_is_fwd_on_decoy)
            {
                scratch.rc_norm.clear();
                append_revcomp_normalized(raw_seq, &mut scratch.rc_norm);
            }
            let best_decoy = score_decoy_candidates(
                idx,
                &scratch.seed.decoy_candidates,
                &scratch.fwd_norm,
                &scratch.rc_norm,
                q_has_n,
                cfg,
                &mut scratch.work,
            );
            if best_decoy > best_score {
                return SingleAlignOutcome::DecoyFiltered;
            }
        }
    }

    SingleAlignOutcome::Mapped(alignments)
}

#[inline]
pub fn min_valid_score(read_len: usize, cfg: &AlignConfig) -> i32 {
    ((read_len as f32) * (cfg.match_score as f32) * cfg.min_score_frac).floor() as i32
}

#[inline]
pub fn score_tolerance(read_len: usize, cfg: &AlignConfig) -> i32 {
    ((read_len as f32) * (cfg.match_score as f32) * cfg.score_range_frac)
        .ceil()
        .max(0.0) as i32
}

#[inline]
pub fn push_scored_alignment(
    alns: &mut SmallVec<[ReadAlignment; 2]>,
    best_score: &mut i32,
    aln: ReadAlignment,
    score_tol: i32,
    max_multi: usize,
) {
    for existing in alns.iter_mut() {
        if existing.gene_id == aln.gene_id
            && existing.read_is_sense == aln.read_is_sense
            && existing.segs.len() == aln.segs.len()
            && existing
                .segs
                .iter()
                .zip(aln.segs.iter())
                .all(|(a, b)| a.node_id == b.node_id)
        {
            if aln.score > existing.score {
                *existing = aln;
                if existing.score > *best_score {
                    *best_score = existing.score;
                    let cutoff = *best_score - score_tol;
                    alns.retain(|x| x.score >= cutoff);
                }
            }
            return;
        }
    }

    if aln.score > *best_score {
        *best_score = aln.score;
        let cutoff = *best_score - score_tol;
        alns.retain(|x| x.score >= cutoff);
        if alns.len() < max_multi {
            alns.push(aln);
        } else if let Some((min_idx, _)) = alns.iter().enumerate().min_by_key(|(_, x)| x.score) {
            alns[min_idx] = aln;
        }
    } else if aln.score >= *best_score - score_tol {
        if alns.len() < max_multi {
            alns.push(aln);
        } else if let Some((min_idx, min_aln)) = alns
            .iter()
            .enumerate()
            .min_by_key(|(_, x)| x.score)
        {
            if aln.score > min_aln.score {
                alns[min_idx] = aln;
            }
        }
    }
}

/// Extend all seed anchors belonging to one `(gene_id, read_is_sense)` candidate and return
/// the highest-scoring alignment on that gene.
#[allow(clippy::too_many_arguments)]
pub fn extend_gene_candidate<I>(
    idx: &MmapIndex,
    gene_id: u32,
    read_is_sense: bool,
    anchors: I,
    q: &[u8],
    q_has_n: bool,
    cfg: &AlignConfig,
    work: &mut AlignWorkBuf,
) -> Option<ReadAlignment>
where
    I: IntoIterator<Item = GeneAnchor>,
{
    let nodes = idx.gene_nodes(gene_id);
    if nodes.is_empty() {
        return None;
    }
    let gene_seq = idx.gene_seq(gene_id);
    let anno_jncs = idx.gene_anno_junctions(gene_id);
    let is_pos_strand = idx.genes()[gene_id as usize].is_pos_strand();

    let max_possible = (q.len() as i32) * cfg.match_score;
    let mut best: Option<ReadAlignment> = None;
    let mut seen_diags: SmallVec<[(u16, i32); 16]> = SmallVec::new();
    let mut seen_jncs: SmallVec<[(u16, u16, u32); 8]> = SmallVec::new();
    let mut local_cfg = cfg.clone();

    for anchor in anchors {
        let aln_opt = match anchor {
            GeneAnchor::CsgNode {
                node_id,
                node_offset,
                oriented_read_pos,
            } => {
                let diag = (node_offset as i32) - (oriented_read_pos as i32);
                if seen_diags.contains(&(node_id, diag)) {
                    continue;
                }
                seen_diags.push((node_id, diag));
                extend_from_node_anchor(
                    gene_id,
                    read_is_sense,
                    is_pos_strand,
                    nodes,
                    gene_seq,
                    anno_jncs,
                    node_id,
                    node_offset,
                    oriented_read_pos,
                    q,
                    q_has_n,
                    &local_cfg,
                    work,
                )
            }
            GeneAnchor::AnnoJunction {
                local_jnc_idx,
                oriented_jnc_pos,
            } => {
                let jnc = anno_jncs.get(local_jnc_idx as usize)?;
                if seen_jncs.contains(&(jnc.src_node, jnc.dst_node, oriented_jnc_pos)) {
                    continue;
                }
                seen_jncs.push((jnc.src_node, jnc.dst_node, oriented_jnc_pos));
                extend_from_jnc_anchor(
                    gene_id,
                    read_is_sense,
                    is_pos_strand,
                    nodes,
                    gene_seq,
                    anno_jncs,
                    jnc.src_node,
                    jnc.dst_node,
                    oriented_jnc_pos,
                    q,
                    q_has_n,
                    &local_cfg,
                    work,
                )
            }
        };

        if let Some(aln) = aln_opt {
            // Register every ungapped segment diagonal and traversed splice junction from `aln`
            // so downstream anchors on the exact same spliced alignment path are skipped in O(1)
            // (eliminating 4-12x redundant re-extensions on 150 bp spliced reads with >= 1 SNP!).
            let mut rpos = aln.soft_left;
            for (si, seg) in aln.segs.iter().enumerate() {
                if seg.indels == 0 && seg.read_len > 0 {
                    let d = (seg.node_offset as i32) - (rpos as i32);
                    if !seen_diags.contains(&(seg.node_id, d)) {
                        seen_diags.push((seg.node_id, d));
                    }
                }
                if si > 0 {
                    let prev_node = aln.segs[si - 1].node_id;
                    if !seen_jncs.contains(&(prev_node, seg.node_id, rpos)) {
                        seen_jncs.push((prev_node, seg.node_id, rpos));
                    }
                }
                rpos += seg.read_len;
            }

            let is_perfect = aln.score >= max_possible;
            if best.as_ref().is_none_or(|b| aln.score > b.score) {
                if aln.score >= max_possible + cfg.gap_open {
                    // Exact guard: any alignment with >= 1 gap scores <= max_possible + gap_open,
                    // so gapped DP cannot strictly beat `aln.score` on remaining anchors.
                    local_cfg.enable_gapped = false;
                }
                best = Some(aln);
            }
            if is_perfect {
                break;
            }
        }
    }

    best
}

#[inline]
fn nodes_contiguous_rec(prev: &NodeRecord, next: &NodeRecord, is_pos_strand: bool) -> bool {
    if is_pos_strand {
        prev.genomic_coord + prev.len == next.genomic_coord
    } else {
        next.genomic_coord + next.len == prev.genomic_coord
    }
}

#[derive(Copy, Clone, Debug)]
struct SegResult {
    score: i32,
    ref_used: u32,
    read_used: u32,
    matches: u32,
    mismatches: u32,
    indels: u32,
}

#[derive(Clone, Debug)]
struct ExtBranch {
    score: i32,
    segs: SmallVec<[AlignedNodeSeg; 4]>,
    soft_clip: u32,
    has_circ: bool,
}

#[allow(clippy::too_many_arguments)]
fn extend_from_node_anchor(
    gene_id: u32,
    read_is_sense: bool,
    is_pos_strand: bool,
    nodes: &[NodeRecord],
    gene_seq: &[u8],
    anno_jncs: &[crate::index::AnnoJunctionRecord],
    anchor_node: u16,
    anchor_node_off: u32,
    anchor_rpos: u32,
    q: &[u8],
    q_has_n: bool,
    cfg: &AlignConfig,
    work: &mut AlignWorkBuf,
) -> Option<ReadAlignment> {
    let fwd = extend_forward(
        is_pos_strand,
        nodes,
        gene_seq,
        anno_jncs,
        anchor_node,
        anchor_node_off,
        anchor_rpos,
        q,
        q_has_n,
        cfg,
        work,
        0,
    );

    let rev = if anchor_rpos > 0 {
        extend_backward(
            is_pos_strand,
            nodes,
            gene_seq,
            anno_jncs,
            anchor_node,
            anchor_node_off,
            anchor_rpos,
            q,
            q_has_n,
            cfg,
            work,
            0,
        )
    } else {
        ExtBranch {
            score: 0,
            segs: SmallVec::new(),
            soft_clip: 0,
            has_circ: false,
        }
    };

    let mut segs: SmallVec<[AlignedNodeSeg; 4]> = SmallVec::new();
    for s in rev.segs.into_iter().rev() {
        segs.push(s);
    }
    for s in fwd.segs {
        if let Some(last) = segs.last_mut() {
            if last.node_id == s.node_id && last.node_offset + last.ref_len == s.node_offset {
                last.ref_len += s.ref_len;
                last.read_len += s.read_len;
                last.matches += s.matches;
                last.mismatches += s.mismatches;
                last.indels += s.indels;
                continue;
            }
        }
        segs.push(s);
    }

    if segs.is_empty() {
        return None;
    }

    Some(ReadAlignment {
        gene_id,
        read_is_sense,
        soft_left: rev.soft_clip,
        soft_right: fwd.soft_clip,
        score: rev.score + fwd.score,
        segs,
        has_circ: rev.has_circ || fwd.has_circ,
    })
}

#[allow(clippy::too_many_arguments)]
fn extend_from_jnc_anchor(
    gene_id: u32,
    read_is_sense: bool,
    is_pos_strand: bool,
    nodes: &[NodeRecord],
    gene_seq: &[u8],
    anno_jncs: &[crate::index::AnnoJunctionRecord],
    src_node: u16,
    dst_node: u16,
    jnc_rpos: u32,
    q: &[u8],
    q_has_n: bool,
    cfg: &AlignConfig,
    work: &mut AlignWorkBuf,
) -> Option<ReadAlignment> {
    let min_ov = if dst_node <= src_node {
        cfg.min_circ_overhang
    } else {
        cfg.min_anno_overhang
    };
    let rem_right = (q.len() as u32).saturating_sub(jnc_rpos);
    if jnc_rpos < min_ov || rem_right < min_ov {
        return None;
    }

    let src_len = nodes[src_node as usize].len;
    let rev = extend_backward(
        is_pos_strand,
        nodes,
        gene_seq,
        anno_jncs,
        src_node,
        src_len,
        jnc_rpos,
        q,
        q_has_n,
        cfg,
        work,
        0,
    );
    let fwd = extend_forward(
        is_pos_strand,
        nodes,
        gene_seq,
        anno_jncs,
        dst_node,
        0,
        jnc_rpos,
        q,
        q_has_n,
        cfg,
        work,
        0,
    );

    if rev.segs.is_empty() || fwd.segs.is_empty() {
        return None;
    }
    // Enforce minimum overhang on BOTH sides of the anchored junction
    let left_used: u32 = rev.segs.iter().map(|s| s.read_len).sum();
    let right_used: u32 = fwd.segs.iter().map(|s| s.read_len).sum();
    if left_used < min_ov || right_used < min_ov {
        return None;
    }

    let mut segs: SmallVec<[AlignedNodeSeg; 4]> = SmallVec::new();
    for s in rev.segs.into_iter().rev() {
        segs.push(s);
    }
    for s in fwd.segs {
        segs.push(s);
    }

    Some(ReadAlignment {
        gene_id,
        read_is_sense,
        soft_left: rev.soft_clip,
        soft_right: fwd.soft_clip,
        score: rev.score + fwd.score,
        segs,
        has_circ: rev.has_circ || fwd.has_circ || dst_node <= src_node,
    })
}

const MAX_SPLICE_DEPTH: usize = 6;

/// Bitmask with 1 at bit `3 * i` for `i in 0..12` (12 three-bit base lanes).
const SHIFT_MASK_12: u64 = 0x0000_0002_4924_9249u64;

/// Pack 8 normalized ASCII DNA bytes (`A/C/G/T/N`) in little-endian lane order into 24 bits
/// (3 bits per base: `A=0, C=1, T=2, G=3, N=7` for reference slices).
#[inline]
fn pack8_r_3bit(w: u64) -> u64 {
    let mut x = (w >> 1) & 0x0707_0707_0707_0707u64;
    x = (x | (x >> 5)) & 0x003F_003F_003F_003Fu64;
    x = (x | (x >> 10)) & 0x0000_0FFF_0000_0FFFu64;
    (x | (x >> 20)) & 0x00FF_FFFFu64
}

/// Pack 8 normalized ASCII DNA bytes (`A/C/G/T/N`) in little-endian lane order into 24 bits
/// (3 bits per base: `A=0, C=1, T=2, G=3, N=4` for query slices so `N` never matches `N=7`
/// or any valid base `0..=3`).
#[inline]
fn pack8_q_3bit(w: u64) -> u64 {
    let c = (w >> 1) & 0x0707_0707_0707_0707u64;
    let n = (c >> 2) & 0x0101_0101_0101_0101u64;
    let mut x = c ^ (n | (n << 1));
    x = (x | (x >> 5)) & 0x003F_003F_003F_003Fu64;
    x = (x | (x >> 10)) & 0x0000_0FFF_0000_0FFFu64;
    (x | (x >> 20)) & 0x00FF_FFFFu64
}

/// Pack 4 normalized ASCII DNA bytes (`A/C/G/T/N`) into 12 bits (`A=0, C=1, T=2, G=3, N=7`).
#[inline]
fn pack4_r_3bit(w: u32) -> u64 {
    let mut x = (w >> 1) & 0x0707_0707u32;
    x = (x | (x >> 5)) & 0x003F_003Fu32;
    ((x | (x >> 10)) & 0x0FFFu32) as u64
}

/// Pack 4 normalized ASCII DNA bytes (`A/C/G/T/N`) into 12 bits (`A=0, C=1, T=2, G=3, N=4`).
#[inline]
fn pack4_q_3bit(w: u32) -> u64 {
    let c = (w >> 1) & 0x0707_0707u32;
    let n = (c >> 2) & 0x0101_0101u32;
    let mut x = c ^ (n | (n << 1));
    x = (x | (x >> 5)) & 0x003F_003Fu32;
    ((x | (x >> 10)) & 0x0FFFu32) as u64
}

#[inline]
fn load_u64_le(s: &[u8]) -> u64 {
    u64::from_le_bytes([s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7]])
}

#[inline]
fn load_u32_le(s: &[u8]) -> u32 {
    u32::from_le_bytes([s[0], s[1], s[2], s[3]])
}

#[inline]
fn load_u64_be(s: &[u8]) -> u64 {
    u64::from_be_bytes([s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7]])
}

#[inline]
fn load_u32_be(s: &[u8]) -> u32 {
    u32::from_be_bytes([s[0], s[1], s[2], s[3]])
}

/// Returns `true` iff the matched positions marked in `eq` (1 at bit `3 * i` for each matched
/// valid base) span at least 3 distinct nucleotides in `bases` (2-bit values at bits `3*i..3*i+2`).
#[inline]
fn has_3_distinct_3bit(eq: u64, bases: u64) -> bool {
    let b0 = bases & eq;
    let b1 = (bases >> 1) & eq;
    let has_00 = (eq & !(b0 | b1)) != 0;
    let has_01 = (b0 & !b1) != 0;
    let has_10 = (b1 & !b0) != 0;
    let has_11 = (b0 & b1) != 0;
    (has_00 as u32) + (has_01 as u32) + (has_10 as u32) + (has_11 as u32) >= 3
}

/// Evaluate all 16 shifts (`1..=8` in both directions) when both slices have `>= 20` bases
/// (so every shift window has exact length 12 and uniform threshold `req = 9.max(m0 + 4)`).
#[inline]
fn check_shifts_3bit_full(qw: u64, rw: u64, req: u32) -> bool {
    let mut hit_q = 0u32;
    let mut hit_r = 0u32;
    for shift in 1..=8u32 {
        let sh = shift * 3;
        let dq = (qw >> sh) ^ rw;
        let eq_q = !(dq | (dq >> 1) | (dq >> 2)) & SHIFT_MASK_12;
        let dr = qw ^ (rw >> sh);
        let eq_r = !(dr | (dr >> 1) | (dr >> 2)) & SHIFT_MASK_12;
        hit_q |= ((eq_q.count_ones() >= req) as u32) << shift;
        hit_r |= ((eq_r.count_ones() >= req) as u32) << shift;
    }
    if (hit_q | hit_r) == 0 {
        return false;
    }
    while hit_q != 0 {
        let shift = hit_q.trailing_zeros();
        hit_q &= hit_q - 1;
        let dq = (qw >> (shift * 3)) ^ rw;
        let eq_q = !(dq | (dq >> 1) | (dq >> 2)) & SHIFT_MASK_12;
        if has_3_distinct_3bit(eq_q, rw) {
            return true;
        }
    }
    while hit_r != 0 {
        let shift = hit_r.trailing_zeros();
        hit_r &= hit_r - 1;
        let dr = qw ^ (rw >> (shift * 3));
        let eq_r = !(dr | (dr >> 1) | (dr >> 2)) & SHIFT_MASK_12;
        if has_3_distinct_3bit(eq_r, qw) {
            return true;
        }
    }
    false
}

/// Evaluate shifts `1..=8` in both directions when at least one slice has `< 20` bases.
#[inline]
fn check_shifts_3bit_general(qw: u64, rw: u64, qn: usize, rn: usize, m0: u32) -> bool {
    let need_len = ((m0 + 4) as usize).max(8);
    if rn >= need_len {
        let max_s = 8.min(qn.saturating_sub(need_len));
        for shift in 1..=max_s {
            let len = (qn - shift).min(rn).min(12);
            let min_req = if len >= 12 { 9u32 } else { 7u32 };
            let req = min_req.max(m0 + 4);
            let mask = SHIFT_MASK_12 >> (3 * (12 - len));
            let d = (qw >> (3 * shift)) ^ rw;
            let eq = !(d | (d >> 1) | (d >> 2)) & mask;
            if eq.count_ones() >= req && has_3_distinct_3bit(eq, rw) {
                return true;
            }
        }
    }
    if qn >= need_len {
        let max_s = 8.min(rn.saturating_sub(need_len));
        for shift in 1..=max_s {
            let len = qn.min(rn - shift).min(12);
            let min_req = if len >= 12 { 9u32 } else { 7u32 };
            let req = min_req.max(m0 + 4);
            let mask = SHIFT_MASK_12 >> (3 * (12 - len));
            let d = qw ^ (rw >> (3 * shift));
            let eq = !(d | (d >> 1) | (d >> 2)) & mask;
            if eq.count_ones() >= req && has_3_distinct_3bit(eq, qw) {
                return true;
            }
        }
    }
    false
}

/// Fast O(1) small-indel pre-screen around a mismatch/divergence offset:
/// returns `true` iff a 1–8 bp insertion or deletion shift yields a high-complexity
/// match improvement (`>= 9/12` or `>= 7/len`, strictly beating unshifted matches by `>= 4`,
/// with `>= 3` distinct nucleotides matched so homopolymer/poly-A/dinucleotide slices never
/// trigger spurious gapped DP calls).
#[inline]
fn has_small_shift_support(q_slice: &[u8], r_slice: &[u8]) -> bool {
    let qn = q_slice.len();
    let rn = r_slice.len();
    if qn < 8 || rn < 8 || qn.max(rn) < 9 {
        return false;
    }
    if qn >= 20 && rn >= 20 {
        let qw12 = pack8_q_3bit(load_u64_le(&q_slice[0..8]))
            | (pack4_q_3bit(load_u32_le(&q_slice[8..12])) << 24);
        let rw12 = pack8_r_3bit(load_u64_le(&r_slice[0..8]))
            | (pack4_r_3bit(load_u32_le(&r_slice[8..12])) << 24);
        let d0 = qw12 ^ rw12;
        let m0 = (!(d0 | (d0 >> 1) | (d0 >> 2)) & SHIFT_MASK_12).count_ones();
        if m0 >= 9 {
            return false;
        }
        let qw = qw12 | (pack8_q_3bit(load_u64_le(&q_slice[12..20])) << 36);
        let rw = rw12 | (pack8_r_3bit(load_u64_le(&r_slice[12..20])) << 36);
        return check_shifts_3bit_full(qw, rw, 9u32.max(m0 + 4));
    }

    let base_len = qn.min(rn).min(12);
    let q12 = if qn >= 12 {
        pack8_q_3bit(load_u64_le(&q_slice[0..8]))
            | (pack4_q_3bit(load_u32_le(&q_slice[8..12])) << 24)
    } else {
        pack8_q_3bit(load_u64_le(&q_slice[0..8]))
            | ((pack4_q_3bit(load_u32_le(&q_slice[qn - 4..qn])) >> (3 * (12 - qn))) << 24)
    };
    let r12 = if rn >= 12 {
        pack8_r_3bit(load_u64_le(&r_slice[0..8]))
            | (pack4_r_3bit(load_u32_le(&r_slice[8..12])) << 24)
    } else {
        pack8_r_3bit(load_u64_le(&r_slice[0..8]))
            | ((pack4_r_3bit(load_u32_le(&r_slice[rn - 4..rn])) >> (3 * (12 - rn))) << 24)
    };
    let mask0 = SHIFT_MASK_12 >> (3 * (12 - base_len));
    let d0 = q12 ^ r12;
    let m0 = (!(d0 | (d0 >> 1) | (d0 >> 2)) & mask0).count_ones();
    if m0 >= 9 {
        return false;
    }
    let qw = if qn >= 20 {
        q12 | (pack8_q_3bit(load_u64_le(&q_slice[12..20])) << 36)
    } else if qn > 12 {
        q12 | ((pack8_q_3bit(load_u64_le(&q_slice[qn - 8..qn])) >> (3 * (20 - qn))) << 36)
    } else {
        q12
    };
    let rw = if rn >= 20 {
        r12 | (pack8_r_3bit(load_u64_le(&r_slice[12..20])) << 36)
    } else if rn > 12 {
        r12 | ((pack8_r_3bit(load_u64_le(&r_slice[rn - 8..rn])) >> (3 * (20 - rn))) << 36)
    } else {
        r12
    };
    check_shifts_3bit_general(qw, rw, qn, rn, m0)
}

/// Backward counterpart of `has_small_shift_support`: packs up to 20 bases from the end of
/// `q_slice` and `r_slice` directly in reverse via big-endian word loads so `extend_backward`
/// only reverse-copies full slices when pre-screening actually passes.
#[inline]
fn has_small_shift_support_rev(q_slice: &[u8], r_slice: &[u8]) -> bool {
    let qn = q_slice.len();
    let rn = r_slice.len();
    if qn < 8 || rn < 8 || qn.max(rn) < 9 {
        return false;
    }
    if qn >= 20 && rn >= 20 {
        let qw12 = pack8_q_3bit(load_u64_be(&q_slice[qn - 8..qn]))
            | (pack4_q_3bit(load_u32_be(&q_slice[qn - 12..qn - 8])) << 24);
        let rw12 = pack8_r_3bit(load_u64_be(&r_slice[rn - 8..rn]))
            | (pack4_r_3bit(load_u32_be(&r_slice[rn - 12..rn - 8])) << 24);
        let d0 = qw12 ^ rw12;
        let m0 = (!(d0 | (d0 >> 1) | (d0 >> 2)) & SHIFT_MASK_12).count_ones();
        if m0 >= 9 {
            return false;
        }
        let qw = qw12 | (pack8_q_3bit(load_u64_be(&q_slice[qn - 20..qn - 12])) << 36);
        let rw = rw12 | (pack8_r_3bit(load_u64_be(&r_slice[rn - 20..rn - 12])) << 36);
        return check_shifts_3bit_full(qw, rw, 9u32.max(m0 + 4));
    }

    let base_len = qn.min(rn).min(12);
    let q12 = if qn >= 12 {
        pack8_q_3bit(load_u64_be(&q_slice[qn - 8..qn]))
            | (pack4_q_3bit(load_u32_be(&q_slice[qn - 12..qn - 8])) << 24)
    } else {
        pack8_q_3bit(load_u64_be(&q_slice[qn - 8..qn]))
            | ((pack4_q_3bit(load_u32_be(&q_slice[0..4])) >> (3 * (12 - qn))) << 24)
    };
    let r12 = if rn >= 12 {
        pack8_r_3bit(load_u64_be(&r_slice[rn - 8..rn]))
            | (pack4_r_3bit(load_u32_be(&r_slice[rn - 12..rn - 8])) << 24)
    } else {
        pack8_r_3bit(load_u64_be(&r_slice[rn - 8..rn]))
            | ((pack4_r_3bit(load_u32_be(&r_slice[0..4])) >> (3 * (12 - rn))) << 24)
    };
    let mask0 = SHIFT_MASK_12 >> (3 * (12 - base_len));
    let d0 = q12 ^ r12;
    let m0 = (!(d0 | (d0 >> 1) | (d0 >> 2)) & mask0).count_ones();
    if m0 >= 9 {
        return false;
    }
    let qw = if qn >= 20 {
        q12 | (pack8_q_3bit(load_u64_be(&q_slice[qn - 20..qn - 12])) << 36)
    } else if qn > 12 {
        q12 | ((pack8_q_3bit(load_u64_be(&q_slice[0..8])) >> (3 * (20 - qn))) << 36)
    } else {
        q12
    };
    let rw = if rn >= 20 {
        r12 | (pack8_r_3bit(load_u64_be(&r_slice[rn - 20..rn - 12])) << 36)
    } else if rn > 12 {
        r12 | ((pack8_r_3bit(load_u64_be(&r_slice[0..8])) >> (3 * (20 - rn))) << 36)
    } else {
        r12
    };
    check_shifts_3bit_general(qw, rw, qn, rn, m0)
}

/// Score a single segment inside one CSG node (forward direction) using fast ungapped scan
/// with automatic zero-allocation banded Gotoh gapped fallback on genuine small-indel clusters.
///
/// Returns `(peak_prefix, optional_to_boundary)`:
/// When `r_slice.len() <= q_slice.len()` and a SNP 1–3 bp before the exon boundary caused
/// `peak_prefix.ref_used < r_slice.len()` (with boundary score within 12 of peak), `optional_to_boundary`
/// provides the full-to-boundary segment so the caller can evaluate crossing the splice junction!
fn align_node_segment_fwd(
    q_slice: &[u8],
    r_slice: &[u8],
    q_has_n: bool,
    need_counts: bool,
    allow_gapped: bool,
    cfg: &AlignConfig,
    dp_trace: &mut Vec<u8>,
) -> (SegResult, Option<SegResult>) {
    let max_n = q_slice.len().min(r_slice.len());
    // Fast SIMD memcmp path: if `!q_has_n` and `q_slice[..max_n] == r_slice[..max_n]`,
    // then `r_slice[..max_n]` is mathematically guaranteed to contain no `'N'` either!
    if !q_has_n && max_n > 0 && q_slice[..max_n] == r_slice[..max_n] {
        let m = max_n as u32;
        return (
            SegResult {
                score: (max_n as i32) * cfg.match_score,
                ref_used: m,
                read_used: m,
                matches: m,
                mismatches: 0,
                indels: 0,
            },
            None,
        );
    }
    let mut score: i32 = 0;
    let mut best_score: i32 = 0;
    let mut best_len: usize = 0;
    let mut matches: u32 = 0;
    let mut mismatches: u32 = 0;
    let mut best_m: u32 = 0;
    let mut best_mm: u32 = 0;
    let mut consec_mm: u32 = 0;
    let mut max_consec_mm: u32 = 0;
    let mut first_mm_pos: Option<usize> = None;
    let mut first_non_match: Option<usize> = None;

    let mut stopped_early = false;
    for i in 0..max_n {
        let qb = q_slice[i];
        let rb = r_slice[i];
        if qb == b'N' || rb == b'N' {
            score += cfg.ambig_score;
            consec_mm = 0;
            if first_non_match.is_none() {
                first_non_match = Some(i);
            }
        } else if qb == rb {
            score += cfg.match_score;
            matches += 1;
            consec_mm = 0;
        } else {
            score += cfg.mismatch_penalty;
            mismatches += 1;
            consec_mm += 1;
            if first_mm_pos.is_none() {
                first_mm_pos = Some(i);
            }
            if first_non_match.is_none() {
                first_non_match = Some(i);
            }
            if consec_mm > max_consec_mm {
                max_consec_mm = consec_mm;
            }
            // X-drop on hopelessly diverging ungapped extensions (e.g. decoy/random 17-mer hits).
            // Requires score <= best_score - 36 (so `to_boundary` within -12 of peak is unaffected).
            if score < best_score - 36 {
                stopped_early = true;
                break;
            }
        }
        if score >= best_score {
            best_score = score;
            best_len = i + 1;
            best_m = matches;
            best_mm = mismatches;
        }
    }

    let mut peak = SegResult {
        score: best_score,
        ref_used: best_len as u32,
        read_used: best_len as u32,
        matches: best_m,
        mismatches: best_mm,
        indels: 0,
    };

    // If a SNP sits 1–3 bp before an exon boundary (r_slice.len() <= q_slice.len()),
    // retain the full-to-boundary candidate so we can still jump across the splice site!
    let mut to_boundary = if !stopped_early
        && r_slice.len() <= q_slice.len()
        && best_len < max_n
        && (max_n - best_len) <= 3
        && score >= best_score - 12
    {
        Some(SegResult {
            score,
            ref_used: max_n as u32,
            read_used: max_n as u32,
            matches,
            mismatches,
            indels: 0,
        })
    } else {
        None
    };

    // Trigger zero-allocation banded Gotoh gapped fallback only when a genuine small-indel shift is supported
    let reached_end = best_len == max_n;
    let needs_gapped = cfg.enable_gapped
        && allow_gapped
        && q_slice.len() >= 10
        && r_slice.len() >= 10
        && ((!reached_end && to_boundary.is_none()) || max_consec_mm >= 2 || mismatches >= 3);

    if needs_gapped {
        let div = if !reached_end {
            best_len
        } else {
            first_mm_pos.unwrap_or(0)
        };
        if has_small_shift_support(&q_slice[div..], &r_slice[div..]) {
            // Skip exact-matching prefix (minus 4 bp margin) so Gotoh DP only runs around the indel!
            let prefix = first_non_match.unwrap_or(max_n).min(div).saturating_sub(4);
            let pref_score = (prefix as i32) * cfg.match_score;
            if let Some(mut g) = banded_gapped_prefix(
                &q_slice[prefix..],
                &r_slice[prefix..],
                cfg,
                peak.score - pref_score,
                need_counts,
                dp_trace,
            ) {
                g.score += pref_score;
                g.ref_used += prefix as u32;
                g.read_used += prefix as u32;
                g.matches += prefix as u32;
                if g.score > peak.score {
                    peak = g;
                    if (g.ref_used as usize) == r_slice.len() {
                        to_boundary = None;
                    }
                }
            }
        }
    }

    (peak, to_boundary)
}

/// Zero-allocation stack-banded Gotoh affine-gap X-drop prefix aligner (`HALF_BAND = 12`,
/// band width `25`, X-drop `24`). Uses the exact `open + (len - 1) * extend` affine gap penalty.
/// Runs traceback ONLY when `need_counts` is true AND `best_score > ungapped_peak_score`.
fn banded_gapped_prefix(
    q_slice: &[u8],
    r_slice: &[u8],
    cfg: &AlignConfig,
    ungapped_peak_score: i32,
    need_counts: bool,
    dp_trace: &mut Vec<u8>,
) -> Option<SegResult> {
    const HALF_BAND: usize = 12;
    const BW: usize = 2 * HALF_BAND + 1; // 25
    const NEG_INF: i32 = -1_000_000_000;
    const X_DROP: i32 = 24;

    let qlen = q_slice.len();
    let rlen = r_slice.len().min(qlen + HALF_BAND);
    if qlen == 0 || rlen == 0 {
        return None;
    }

    let match_sc = cfg.match_score;
    let mm_pen = cfg.mismatch_penalty;
    let ambig_sc = cfg.ambig_score;
    let gap_open = cfg.gap_open;
    let gap_ext = cfg.gap_extend;

    if need_counts {
        let needed = (qlen + 1) * BW;
        if dp_trace.len() < needed {
            dp_trace.resize(needed, 0);
        }
    }

    let mut prev_h = [NEG_INF; BW];
    let mut prev_f = [NEG_INF; BW];
    let mut cur_h = [NEG_INF; BW];
    let mut cur_e = [NEG_INF; BW];
    let mut cur_f = [NEG_INF; BW];

    // Row 0: (0, 0) = 0, (0, j) = gap_open + (j - 1) * gap_ext
    prev_h[HALF_BAND] = 0;
    if need_counts {
        dp_trace[HALF_BAND] = 0;
    }
    let j0_hi = rlen.min(HALF_BAND);
    for j in 1..=j0_hi {
        let sc = gap_open + ((j - 1) as i32) * gap_ext;
        let off = HALF_BAND + j;
        prev_h[off] = sc;
        if need_counts {
            dp_trace[off] = 1 | if j > 1 { 4 } else { 0 };
        }
    }

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    for i in 1..=qlen {
        let qb = q_slice[i - 1];
        let j_lo = i.saturating_sub(HALF_BAND);
        let j_hi = (i + HALF_BAND).min(rlen);
        if j_lo > j_hi {
            break;
        }
        cur_h.fill(NEG_INF);
        cur_e.fill(NEG_INF);
        cur_f.fill(NEG_INF);

        let row_off = i * BW;
        let mut row_max = NEG_INF;

        for j in j_lo..=j_hi {
            let off = (j + HALF_BAND) - i;
            if j == 0 {
                let f_sc = gap_open + ((i - 1) as i32) * gap_ext;
                cur_f[off] = f_sc;
                cur_h[off] = f_sc;
                if f_sc > row_max {
                    row_max = f_sc;
                }
                if need_counts {
                    dp_trace[row_off + off] = 2 | if i > 1 { 8 } else { 0 };
                }
                continue;
            }

            // Diagonal (i-1, j-1) lives at the exact same slot `off` in `prev_h`
            let rb = r_slice[j - 1];
            let sub = if qb == b'N' || rb == b'N' {
                ambig_sc
            } else if qb == rb {
                match_sc
            } else {
                mm_pen
            };
            let diag = prev_h[off] + sub;

            // Horizontal E from (i, j-1) -> slot `off - 1` in cur_h / cur_e
            let (e_sc, e_ext) = if off > 0 {
                let open_e = cur_h[off - 1] + gap_open;
                let ext_e = cur_e[off - 1] + gap_ext;
                if ext_e >= open_e {
                    (ext_e, 4u8)
                } else {
                    (open_e, 0u8)
                }
            } else {
                (NEG_INF, 0u8)
            };
            cur_e[off] = e_sc;

            // Vertical F from (i-1, j) -> slot `off + 1` in prev_h / prev_f
            let (f_sc, f_ext) = if off + 1 < BW {
                let open_f = prev_h[off + 1] + gap_open;
                let ext_f = prev_f[off + 1] + gap_ext;
                if ext_f >= open_f {
                    (ext_f, 8u8)
                } else {
                    (open_f, 0u8)
                }
            } else {
                (NEG_INF, 0u8)
            };
            cur_f[off] = f_sc;

            let (h_sc, h_src) = if diag >= e_sc && diag >= f_sc {
                (diag, 0u8)
            } else if e_sc >= f_sc {
                (e_sc, 1u8)
            } else {
                (f_sc, 2u8)
            };
            cur_h[off] = h_sc;

            if need_counts {
                dp_trace[row_off + off] = h_src | e_ext | f_ext;
            }
            if h_sc > row_max {
                row_max = h_sc;
            }
            if h_sc > best_score {
                best_score = h_sc;
                best_i = i;
                best_j = j;
            }
        }

        prev_h = cur_h;
        prev_f = cur_f;

        // Exact mathematical upper-bound pruning: if even matching every remaining query base
        // from `row_max` cannot strictly beat `ungapped_peak_score`, terminate DP immediately.
        let rem_max = ((qlen - i) as i32) * match_sc;
        if row_max < best_score - X_DROP || (best_score <= ungapped_peak_score && row_max + rem_max <= ungapped_peak_score) {
            break;
        }
    }

    if best_score <= ungapped_peak_score || best_i == 0 || best_j == 0 {
        return None;
    }

    if !need_counts {
        return Some(SegResult {
            score: best_score,
            ref_used: best_j as u32,
            read_used: best_i as u32,
            matches: 0,
            mismatches: 0,
            indels: 0,
        });
    }

    let mut matches: u32 = 0;
    let mut mismatches: u32 = 0;
    let mut indels: u32 = 0;
    let mut ci = best_i;
    let mut cj = best_j;
    let mut state = 0u8; // 0 = H, 1 = E, 2 = F

    while ci > 0 || cj > 0 {
        let off = (cj + HALF_BAND) - ci;
        let tb = dp_trace[ci * BW + off];
        if state == 0 {
            let h_src = tb & 3;
            if h_src == 0 {
                let qb = q_slice[ci - 1];
                let rb = r_slice[cj - 1];
                if qb == rb && qb != b'N' {
                    matches += 1;
                } else {
                    mismatches += 1;
                }
                ci -= 1;
                cj -= 1;
            } else if h_src == 1 {
                state = 1;
            } else {
                state = 2;
            }
        } else if state == 1 {
            indels += 1;
            cj -= 1;
            if (tb & 4) == 0 {
                state = 0;
            }
        } else {
            indels += 1;
            ci -= 1;
            if (tb & 8) == 0 {
                state = 0;
            }
        }
    }

    Some(SegResult {
        score: best_score,
        ref_used: best_j as u32,
        read_used: best_i as u32,
        matches,
        mismatches,
        indels,
    })
}

#[allow(clippy::too_many_arguments)]
fn extend_forward(
    is_pos_strand: bool,
    nodes: &[NodeRecord],
    gene_seq: &[u8],
    anno_jncs: &[crate::index::AnnoJunctionRecord],
    node_id: u16,
    node_off: u32,
    rpos: u32,
    q: &[u8],
    q_has_n: bool,
    cfg: &AlignConfig,
    work: &mut AlignWorkBuf,
    depth: usize,
) -> ExtBranch {
    let rem_q = q.len() - (rpos as usize);
    if rem_q == 0 {
        return ExtBranch {
            score: 0,
            segs: SmallVec::new(),
            soft_clip: 0,
            has_circ: false,
        };
    }

    let nd = &nodes[node_id as usize];
    let avail_ref = (nd.len.saturating_sub(node_off)) as usize;
    let q_slice = &q[rpos as usize..];

    let (peak, to_boundary) = if avail_ref > 0 {
        let s0 = (nd.gene_seq_offset + node_off) as usize;
        let r_slice = &gene_seq[s0..s0 + avail_ref];
        align_node_segment_fwd(q_slice, r_slice, q_has_n, true, true, cfg, &mut work.dp_trace)
    } else {
        (
            SegResult {
                score: 0,
                ref_used: 0,
                read_used: 0,
                matches: 0,
                mismatches: 0,
                indels: 0,
            },
            None,
        )
    };

    let mut peak_segs: SmallVec<[AlignedNodeSeg; 4]> = SmallVec::new();
    if peak.ref_used > 0 || peak.read_used > 0 {
        peak_segs.push(AlignedNodeSeg {
            node_id,
            node_offset: node_off,
            ref_len: peak.ref_used,
            read_len: peak.read_used,
            matches: peak.matches,
            mismatches: peak.mismatches,
            indels: peak.indels,
        });
    }

    let mut best = ExtBranch {
        score: peak.score,
        segs: peak_segs,
        soft_clip: (q.len() as u32) - (rpos + peak.read_used),
        has_circ: false,
    };

    // Determine which segment reaches the 3' node boundary (either `peak` or `to_boundary`)
    let boundary_seg = if (node_off + peak.ref_used) == nd.len {
        Some(peak)
    } else {
        to_boundary
    };

    let Some(bseg) = boundary_seg else {
        return best;
    };

    let next_rpos = rpos + bseg.read_used;
    let rem_after = (q.len() as u32) - next_rpos;
    if rem_after == 0 || depth >= MAX_SPLICE_DEPTH {
        return best;
    }

    let mut base_segs: SmallVec<[AlignedNodeSeg; 4]> = SmallVec::new();
    if bseg.ref_used > 0 || bseg.read_used > 0 {
        base_segs.push(AlignedNodeSeg {
            node_id,
            node_offset: node_off,
            ref_len: bseg.ref_used,
            read_len: bseg.read_used,
            matches: bseg.matches,
            mismatches: bseg.mismatches,
            indels: bseg.indels,
        });
    }
    let seg_score = bseg.score;
    let rem_slice = &q[next_rpos as usize..];
    let max_rem_score = (rem_after as i32) * cfg.match_score;

    // 1. Contiguous soft-edge continuation into `node_id + 1` (e.g. AA/AD/RI)
    let next_idx = (node_id as usize) + 1;
    if next_idx < nodes.len() && nodes_contiguous_rec(nd, &nodes[next_idx], is_pos_strand) {
        let sub = extend_forward(
            is_pos_strand,
            nodes,
            gene_seq,
            anno_jncs,
            next_idx as u16,
            0,
            next_rpos,
            q,
            q_has_n,
            cfg,
            work,
            depth,
        );
        if seg_score + sub.score > best.score {
            let mut merged = base_segs.clone();
            merged.extend(sub.segs);
            best = ExtBranch {
                score: seg_score + sub.score,
                segs: merged,
                soft_clip: sub.soft_clip,
                has_circ: sub.has_circ,
            };
        }
        // Short-circuit: a perfect contiguous continuation cannot be beaten by any splice jump
        if sub.score >= max_rem_score {
            return best;
        }
    }

    // 2. Splice-edge jump (only if `node_id` ends at a donor boundary)
    if nd.right_edge().is_donor() {
        let (q_msb, q_msb_len) = encode_flank_msb(rem_slice);
        let mut tried_anno: SmallVec<[u16; 8]> = SmallVec::new();

        // Priority 1: Annotated outgoing junctions (ZERO splice penalty!)
        let j_start = anno_jncs.partition_point(|j| j.src_node < node_id);
        for j in &anno_jncs[j_start..] {
            if j.src_node != node_id {
                break;
            }
            let dst = j.dst_node;
            tried_anno.push(dst);
            if rem_after < cfg.min_anno_overhang {
                continue;
            }
            if !flank_matches_acceptor(
                &nodes[dst as usize],
                rem_slice,
                q_msb,
                q_msb_len,
                true,
                rem_after,
            ) {
                continue;
            }
            let sub = extend_forward(
                is_pos_strand,
                nodes,
                gene_seq,
                anno_jncs,
                dst,
                0,
                next_rpos,
                q,
                q_has_n,
                cfg,
                work,
                depth + 1,
            );
            // Enforce minimum aligned (non-soft-clipped) splice overhang on the acceptor side
            if rem_after.saturating_sub(sub.soft_clip) < cfg.min_anno_overhang {
                continue;
            }
            if seg_score + sub.score > best.score {
                let mut merged = base_segs.clone();
                merged.extend(sub.segs);
                best = ExtBranch {
                    score: seg_score + sub.score,
                    segs: merged,
                    soft_clip: sub.soft_clip,
                    has_circ: sub.has_circ,
                };
            }
            if sub.score >= max_rem_score {
                return best;
            }
        }

        // Priority 2: Novel / combinatorial acceptor nodes in the same gene (1-SNP tolerant!)
        // Skip full-gene novel scan ONLY when Priority 1 / contiguous already reached or exceeded
        // the maximum algebraically possible novel canonical score (preserving 0-MM novel MXEs!).
        if rem_after >= cfg.min_novel_overhang
            && best.score < seg_score + max_rem_score + cfg.novel_canonical_penalty
        {
            let start_v = if cfg.allow_circ { 0 } else { (node_id as usize) + 1 };
            for (v_idx, v_nd) in nodes.iter().enumerate().skip(start_v) {
                let v = v_idx as u16;
                if !v_nd.left_edge().is_acceptor() {
                    continue;
                }
                let is_circ = v <= node_id;
                let req_ov = if is_circ {
                    cfg.min_circ_overhang
                } else {
                    cfg.min_novel_overhang
                };
                if rem_after < req_ov {
                    continue;
                }
                if tried_anno.contains(&v) {
                    continue;
                }
                if v_idx == next_idx && nodes_contiguous_rec(nd, v_nd, is_pos_strand) {
                    continue;
                }
                if !flank_matches_acceptor(v_nd, rem_slice, q_msb, q_msb_len, false, rem_after) {
                    continue;
                }
                let is_canon = is_canonical_pair(nd.don_dinuc(), v_nd.acc_dinuc());
                let jnc_pen = if is_canon {
                    cfg.novel_canonical_penalty
                } else {
                    cfg.novel_noncanonical_penalty
                };
                let sub = extend_forward(
                    is_pos_strand,
                    nodes,
                    gene_seq,
                    anno_jncs,
                    v,
                    0,
                    next_rpos,
                    q,
                    q_has_n,
                    cfg,
                    work,
                    depth + 1,
                );
                if rem_after.saturating_sub(sub.soft_clip) < req_ov {
                    continue;
                }
                let total_sc = seg_score + sub.score + jnc_pen;
                if total_sc > best.score {
                    let mut merged = base_segs.clone();
                    merged.extend(sub.segs);
                    best = ExtBranch {
                        score: total_sc,
                        segs: merged,
                        soft_clip: sub.soft_clip,
                        has_circ: sub.has_circ || is_circ,
                    };
                }
            }
        }
    }

    best
}

/// Backward extension (right-to-left) ending just before `(node_id, node_end_off, rpos_end)`.
#[allow(clippy::too_many_arguments)]
fn extend_backward(
    is_pos_strand: bool,
    nodes: &[NodeRecord],
    gene_seq: &[u8],
    anno_jncs: &[crate::index::AnnoJunctionRecord],
    node_id: u16,
    node_end_off: u32,
    rpos_end: u32,
    q: &[u8],
    q_has_n: bool,
    cfg: &AlignConfig,
    work: &mut AlignWorkBuf,
    depth: usize,
) -> ExtBranch {
    if rpos_end == 0 {
        return ExtBranch {
            score: 0,
            segs: SmallVec::new(),
            soft_clip: 0,
            has_circ: false,
        };
    }

    let nd = &nodes[node_id as usize];
    let avail_ref = node_end_off as usize;
    let r_end = rpos_end as usize;

    let (peak, to_boundary) = if avail_ref > 0 {
        let s0 = nd.gene_seq_offset as usize;
        let max_n = r_end.min(avail_ref);
        // Zero-copy, zero-reverse SIMD memcmp fast path!
        // Avoids reversing multi-kilobase 3' UTR exons into `rev_r_buf` on exact matches.
        if !q_has_n && max_n > 0 && q[r_end - max_n..r_end] == gene_seq[s0 + avail_ref - max_n..s0 + avail_ref] {
            let m = max_n as u32;
            (
                SegResult {
                    score: (max_n as i32) * cfg.match_score,
                    ref_used: m,
                    read_used: m,
                    matches: m,
                    mismatches: 0,
                    indels: 0,
                },
                None,
            )
        } else {
            // Direct zero-copy backward ungapped scan (avoids reversing 150+ bp into rev_q_buf /
            // rev_r_buf on ordinary SNP reads; only reverses when Gotoh gapped DP is actually needed!).
            let q_seg = &q[r_end - max_n..r_end];
            let r_seg = &gene_seq[s0 + avail_ref - max_n..s0 + avail_ref];
            let mut sc: i32 = 0;
            let mut best_sc: i32 = 0;
            let mut best_l: usize = 0;
            let mut m_cnt: u32 = 0;
            let mut mm_cnt: u32 = 0;
            let mut best_m: u32 = 0;
            let mut best_mm: u32 = 0;
            let mut consec_mm: u32 = 0;
            let mut max_consec_mm: u32 = 0;
            let mut first_mm_dist: Option<usize> = None;
            let mut first_non_match_dist: Option<usize> = None;
            let mut stopped_early = false;

            for d in 0..max_n {
                let idx_b = max_n - 1 - d;
                let qb = q_seg[idx_b];
                let rb = r_seg[idx_b];
                if qb == b'N' || rb == b'N' {
                    sc += cfg.ambig_score;
                    consec_mm = 0;
                    if first_non_match_dist.is_none() {
                        first_non_match_dist = Some(d);
                    }
                } else if qb == rb {
                    sc += cfg.match_score;
                    m_cnt += 1;
                    consec_mm = 0;
                } else {
                    sc += cfg.mismatch_penalty;
                    mm_cnt += 1;
                    consec_mm += 1;
                    if first_mm_dist.is_none() {
                        first_mm_dist = Some(d);
                    }
                    if first_non_match_dist.is_none() {
                        first_non_match_dist = Some(d);
                    }
                    if consec_mm > max_consec_mm {
                        max_consec_mm = consec_mm;
                    }
                    if sc < best_sc - 36 {
                        stopped_early = true;
                        break;
                    }
                }
                if sc >= best_sc {
                    best_sc = sc;
                    best_l = d + 1;
                    best_m = m_cnt;
                    best_mm = mm_cnt;
                }
            }

            let mut pk = SegResult {
                score: best_sc,
                ref_used: best_l as u32,
                read_used: best_l as u32,
                matches: best_m,
                mismatches: best_mm,
                indels: 0,
            };
            let mut tb = if !stopped_early
                && avail_ref <= r_end
                && best_l < max_n
                && (max_n - best_l) <= 3
                && sc >= best_sc - 12
            {
                Some(SegResult {
                    score: sc,
                    ref_used: max_n as u32,
                    read_used: max_n as u32,
                    matches: m_cnt,
                    mismatches: mm_cnt,
                    indels: 0,
                })
            } else {
                None
            };

            let reached_end = best_l == max_n;
            let needs_gapped = cfg.enable_gapped
                && r_end >= 10
                && avail_ref >= 10
                && ((!reached_end && tb.is_none()) || max_consec_mm >= 2 || mm_cnt >= 3);

            if needs_gapped {
                let div = if !reached_end {
                    best_l
                } else {
                    first_mm_dist.unwrap_or(0)
                };
                let prefix = first_non_match_dist.unwrap_or(max_n).min(div).saturating_sub(4);
                let q_rem = r_end.saturating_sub(prefix);
                let r_rem = avail_ref.saturating_sub(prefix);
                if q_rem >= 10
                    && r_rem >= 10
                    && has_small_shift_support_rev(
                        &q[..r_end - div],
                        &gene_seq[s0..s0 + avail_ref - div],
                    )
                {
                    work.rev_q_buf.clear();
                    work.rev_q_buf.extend(q[..q_rem].iter().rev().copied());
                    work.rev_r_buf.clear();
                    let r_take = r_rem.min(q_rem + 32);
                    work.rev_r_buf.extend(
                        gene_seq[s0 + r_rem - r_take..s0 + r_rem]
                            .iter()
                            .rev()
                            .copied(),
                    );
                    let pref_score = (prefix as i32) * cfg.match_score;
                    if let Some(mut g) = banded_gapped_prefix(
                        &work.rev_q_buf,
                        &work.rev_r_buf,
                        cfg,
                        pk.score - pref_score,
                        true,
                        &mut work.dp_trace,
                    ) {
                        g.score += pref_score;
                        g.ref_used += prefix as u32;
                        g.read_used += prefix as u32;
                        g.matches += prefix as u32;
                        if g.score > pk.score {
                            pk = g;
                            if (g.ref_used as usize) == avail_ref {
                                tb = None;
                            }
                        }
                    }
                }
            }
            (pk, tb)
        }
    } else {
        (
            SegResult {
                score: 0,
                ref_used: 0,
                read_used: 0,
                matches: 0,
                mismatches: 0,
                indels: 0,
            },
            None,
        )
    };

    let mut peak_segs: SmallVec<[AlignedNodeSeg; 4]> = SmallVec::new();
    if peak.ref_used > 0 || peak.read_used > 0 {
        peak_segs.push(AlignedNodeSeg {
            node_id,
            node_offset: node_end_off - peak.ref_used,
            ref_len: peak.ref_used,
            read_len: peak.read_used,
            matches: peak.matches,
            mismatches: peak.mismatches,
            indels: peak.indels,
        });
    }

    let mut best = ExtBranch {
        score: peak.score,
        segs: peak_segs,
        soft_clip: rpos_end - peak.read_used,
        has_circ: false,
    };

    let boundary_seg = if peak.ref_used == node_end_off {
        Some(peak)
    } else {
        to_boundary
    };

    let Some(bseg) = boundary_seg else {
        return best;
    };

    let rem_left = rpos_end - bseg.read_used;
    if rem_left == 0 || depth >= MAX_SPLICE_DEPTH {
        return best;
    }

    let mut base_segs: SmallVec<[AlignedNodeSeg; 4]> = SmallVec::new();
    if bseg.ref_used > 0 || bseg.read_used > 0 {
        base_segs.push(AlignedNodeSeg {
            node_id,
            node_offset: node_end_off - bseg.ref_used,
            ref_len: bseg.ref_used,
            read_len: bseg.read_used,
            matches: bseg.matches,
            mismatches: bseg.mismatches,
            indels: bseg.indels,
        });
    }
    let seg_score = bseg.score;
    let rem_slice = &q[..rem_left as usize];
    let max_rem_score = (rem_left as i32) * cfg.match_score;

    // 1. Contiguous soft-edge continuation backward into `node_id - 1`
    if node_id > 0 {
        let prev_id = node_id - 1;
        if nodes_contiguous_rec(&nodes[prev_id as usize], nd, is_pos_strand) {
            let sub = extend_backward(
                is_pos_strand,
                nodes,
                gene_seq,
                anno_jncs,
                prev_id,
                nodes[prev_id as usize].len,
                rem_left,
                q,
                q_has_n,
                cfg,
                work,
                depth,
            );
            if seg_score + sub.score > best.score {
                let mut merged = base_segs.clone();
                merged.extend(sub.segs);
                best = ExtBranch {
                    score: seg_score + sub.score,
                    segs: merged,
                    soft_clip: sub.soft_clip,
                    has_circ: sub.has_circ,
                };
            }
            if sub.score >= max_rem_score {
                return best;
            }
        }
    }

    // 2. Splice-edge jump backward (only if `node_id` starts at an acceptor boundary)
    if nd.left_edge().is_acceptor() {
        let (q_lsb, q_lsb_len) = encode_flank_lsb_from_end(rem_slice);
        let mut tried_anno: SmallVec<[u16; 8]> = SmallVec::new();

        // Priority 1: Annotated incoming junctions (dst_node == node_id; sorted by src_node)
        for j in anno_jncs {
            if !cfg.allow_circ && j.src_node >= node_id {
                break;
            }
            if j.dst_node != node_id {
                continue;
            }
            let src = j.src_node;
            tried_anno.push(src);
            if rem_left < cfg.min_anno_overhang {
                continue;
            }
            if !flank_matches_donor(
                &nodes[src as usize],
                rem_slice,
                q_lsb,
                q_lsb_len,
                true,
                rem_left,
            ) {
                continue;
            }
            let sub = extend_backward(
                is_pos_strand,
                nodes,
                gene_seq,
                anno_jncs,
                src,
                nodes[src as usize].len,
                rem_left,
                q,
                q_has_n,
                cfg,
                work,
                depth + 1,
            );
            // Enforce minimum aligned (non-soft-clipped) splice overhang on the donor side
            if rem_left.saturating_sub(sub.soft_clip) < cfg.min_anno_overhang {
                continue;
            }
            if seg_score + sub.score > best.score {
                let mut merged = base_segs.clone();
                merged.extend(sub.segs);
                best = ExtBranch {
                    score: seg_score + sub.score,
                    segs: merged,
                    soft_clip: sub.soft_clip,
                    has_circ: sub.has_circ,
                };
            }
            if sub.score >= max_rem_score {
                return best;
            }
        }

        // Priority 2: Novel / combinatorial donor nodes (1-SNP tolerant!)
        if rem_left >= cfg.min_novel_overhang
            && best.score < seg_score + max_rem_score + cfg.novel_canonical_penalty
        {
            let end_u = if cfg.allow_circ {
                nodes.len()
            } else {
                node_id as usize
            };
            for (u_idx, u_nd) in nodes[..end_u].iter().enumerate() {
                let u = u_idx as u16;
                if !u_nd.right_edge().is_donor() {
                    continue;
                }
                let is_circ = u >= node_id;
                let req_ov = if is_circ {
                    cfg.min_circ_overhang
                } else {
                    cfg.min_novel_overhang
                };
                if rem_left < req_ov {
                    continue;
                }
                if tried_anno.contains(&u) {
                    continue;
                }
                if u + 1 == node_id && nodes_contiguous_rec(u_nd, nd, is_pos_strand) {
                    continue;
                }
                if !flank_matches_donor(u_nd, rem_slice, q_lsb, q_lsb_len, false, rem_left) {
                    continue;
                }
                let is_canon = is_canonical_pair(u_nd.don_dinuc(), nd.acc_dinuc());
                let jnc_pen = if is_canon {
                    cfg.novel_canonical_penalty
                } else {
                    cfg.novel_noncanonical_penalty
                };
                let sub = extend_backward(
                    is_pos_strand,
                    nodes,
                    gene_seq,
                    anno_jncs,
                    u,
                    u_nd.len,
                    rem_left,
                    q,
                    q_has_n,
                    cfg,
                    work,
                    depth + 1,
                );
                if rem_left.saturating_sub(sub.soft_clip) < req_ov {
                    continue;
                }
                let total_sc = seg_score + sub.score + jnc_pen;
                if total_sc > best.score {
                    let mut merged = base_segs.clone();
                    merged.extend(sub.segs);
                    best = ExtBranch {
                        score: total_sc,
                        segs: merged,
                        soft_clip: sub.soft_clip,
                        has_circ: sub.has_circ || is_circ,
                    };
                }
            }
        }
    }

    best
}

#[inline]
fn is_canonical_pair(don_dinuc: u8, acc_dinuc: u8) -> bool {
    matches!((don_dinuc, acc_dinuc), (1, 1) | (2, 1) | (3, 2))
}

#[inline]
fn flank_matches_acceptor(
    nd: &NodeRecord,
    rem_slice: &[u8],
    q_msb: u32,
    q_msb_len: u8,
    is_anno: bool,
    rem_len: u32,
) -> bool {
    let cmp_req = (rem_len.min(16) as u8).min(q_msb_len);
    if cmp_req == 0 {
        return rem_slice
            .first()
            .copied()
            .is_some_and(|b| ASCII_NORM[b as usize] == b'N');
    }
    let Some((compared, mm)) = nd.acceptor_flank_mismatches(q_msb, cmp_req) else {
        return true;
    };
    let max_mm = if is_anno {
        if compared >= 7 { 1 } else { 0 }
    } else if compared >= 8 {
        1
    } else {
        0
    };
    mm <= max_mm
}

#[inline]
fn flank_matches_donor(
    nd: &NodeRecord,
    rem_slice: &[u8],
    q_lsb: u32,
    q_lsb_len: u8,
    is_anno: bool,
    rem_len: u32,
) -> bool {
    let cmp_req = (rem_len.min(16) as u8).min(q_lsb_len);
    if cmp_req == 0 {
        return rem_slice
            .last()
            .copied()
            .is_some_and(|b| ASCII_NORM[b as usize] == b'N');
    }
    let Some((compared, mm)) = nd.donor_flank_mismatches(q_lsb, cmp_req) else {
        return true;
    };
    let max_mm = if is_anno {
        if compared >= 7 { 1 } else { 0 }
    } else if compared >= 8 {
        1
    } else {
        0
    };
    mm <= max_mm
}

/// Score a single read against candidate decoy contigs using the EXACT same scoring matrix
/// as CSG alignment (Safeguard #1, zero clones).
pub fn score_decoy_candidates(
    idx: &MmapIndex,
    decoys: &[DecoyCandidate],
    fwd_q: &[u8],
    rc_q: &[u8],
    q_has_n: bool,
    cfg: &AlignConfig,
    work: &mut AlignWorkBuf,
) -> i32 {
    let mut best = i32::MIN;
    for dc in decoys {
        let q = if dc.read_is_fwd_on_decoy { fwd_q } else { rc_q };
        let sc = score_single_decoy(idx, *dc, q, q_has_n, true, cfg, work);
        if sc > best {
            best = sc;
        }
    }
    best
}

pub fn score_single_decoy(
    idx: &MmapIndex,
    dc: DecoyCandidate,
    q: &[u8],
    q_has_n: bool,
    allow_gapped: bool,
    cfg: &AlignConfig,
    work: &mut AlignWorkBuf,
) -> i32 {
    let drec = &idx.decoys()[dc.decoy_id as usize];
    let dlen = drec.seq_len as usize;
    let rpos = dc.oriented_read_pos as usize;
    let doff = dc.decoy_offset as usize;
    let qlen = q.len();

    let pad = 16usize;
    let win_start = doff.saturating_sub(rpos + pad);
    let win_end = (doff + (qlen - rpos) + pad).min(dlen);
    if win_end <= win_start {
        return i32::MIN;
    }

    idx.unpack_decoy_slice(
        dc.decoy_id,
        win_start,
        win_end - win_start,
        &mut work.decoy_buf,
    );
    let anchor_in_win = doff - win_start;

    // Disjoint borrows on `work.decoy_buf`, `work.rev_q_buf`, `work.rev_r_buf`, and `work.dp_trace` — zero clones!
    // Decoy slices are 2-bit unpacked (guaranteed A/C/G/T, no 'N'), so passing `q_has_n` safely enables
    // the SIMD memcmp fast path, and `need_counts = false` skips DP traceback completely!
    let fwd_sc = align_node_segment_fwd(
        &q[rpos..],
        &work.decoy_buf[anchor_in_win..],
        q_has_n,
        false,
        allow_gapped,
        cfg,
        &mut work.dp_trace,
    )
    .0
    .score;

    let rev_sc = if rpos > 0 && anchor_in_win > 0 {
        work.rev_q_buf.clear();
        work.rev_q_buf.extend(q[..rpos].iter().rev().copied());
        work.rev_r_buf.clear();
        work.rev_r_buf
            .extend(work.decoy_buf[..anchor_in_win].iter().rev().copied());
        align_node_segment_fwd(
            &work.rev_q_buf,
            &work.rev_r_buf,
            q_has_n,
            false,
            allow_gapped,
            cfg,
            &mut work.dp_trace,
        )
        .0
        .score
    } else {
        0
    };

    fwd_sc + rev_sc
}
