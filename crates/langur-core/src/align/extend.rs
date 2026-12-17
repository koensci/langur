//! Hybrid ungapped + zero-allocation stack-banded Gotoh affine-gap X-drop spliced extension,
//! SNP-tolerant splice-edge jumping (including SNPs 1–3 bp before exon boundaries),
//! strict-inequality selective decoy validation, and zero-clone reusable scratch buffers.

use crate::align::adapter::{
    has_plausible_3p_adapter_or_polyg, verify_raw_3p_adapter_or_polyg_in_read,
    MAX_RESCUE_5P_CLIP_BP, MIN_RESCUE_ALIGNED_BP, MIN_RESCUE_CLIP_BP, MIN_RESCUE_IDENTITY_PCT,
};
use crate::align::seed::{
    collect_decoy_seeds, collect_seeds_normalized, DecoyCandidate, GeneAnchor, SeedScratch,
    STRICT_CSG_CUTOFF,
};
use crate::align::{AlignConfig, AlignedNodeSeg, ReadAlignment, SingleAlignOutcome, StrandMode};
use crate::index::format::{unpack_csg_multi_slot, SLOT_HAS_DECOY_BIT};
use crate::index::{MmapIndex, NodeRecord, PackedSeedHit, SeedHitKind};
use crate::seq::{
    append_normalized, append_revcomp_normalized, encode_flank_lsb_from_end, encode_flank_msb,
    unpack_2bit_into, ReadMinimizer, ASCII_NORM, ASCII_RC_NORM,
};
use rustc_hash::FxHashMap;
use smallvec::SmallVec;

/// Reusable scratch buffers for extension, banded Gotoh DP traceback, and decoy unpacking
/// (split from `SeedScratch` and normalized read buffers so zero `.clone()` or per-read
/// heap allocations happen on the hot path).
#[derive(Default)]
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
                dp_trace: Vec::with_capacity(576 + 160 * 33),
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
        scratch.seed.clear();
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
        let min_req = if best_score == i32::MIN {
            min_score
        } else {
            min_score.max(best_score.saturating_sub(score_tol))
        };
        if let Some(aln) = extend_gene_candidate_min_score(
            idx,
            cand.gene_id(),
            read_is_sense,
            scratch.seed.candidate_anchors(cand),
            q,
            q_has_n,
            min_req,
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

    // Deferred raw-3' soft-clip adapter / poly-G rescue: runs ONLY when the read would otherwise
    // be Unmapped (zero overhead on reads that already pass `--score-min`).
    if alignments.is_empty()
        && cfg.adapter_rescue
        && cfg.min_score_abs == 0
        && cfg.match_score > 0
        && has_standard_score_bounds(cfg)
    {
        let min_rescue_score = (MIN_RESCUE_ALIGNED_BP as i32) * cfg.match_score;
        if min_score > min_rescue_score
            && has_plausible_3p_adapter_or_polyg(
                &scratch.fwd_norm,
                cfg.adapter_profile.detected_r1.as_ref(),
            )
        {
            const MAX_RESCUE_CANDS: usize = 8;
            for cand in scratch.seed.gene_candidates.iter().take(MAX_RESCUE_CANDS) {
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
                let min_req = if best_score == i32::MIN {
                    min_rescue_score
                } else {
                    min_rescue_score.max(best_score.saturating_sub(score_tol))
                };
                if let Some(mut aln) = extend_gene_candidate_min_score(
                    idx,
                    cand.gene_id(),
                    read_is_sense,
                    scratch.seed.candidate_anchors(cand),
                    q,
                    q_has_n,
                    min_req,
                    cfg,
                    &mut scratch.work,
                ) {
                    let aligned_bp: u32 = aln.segs.iter().map(|s| s.read_len).sum();
                    let matches: u32 = aln.segs.iter().map(|s| s.matches).sum();
                    let (raw_5p_clip, raw_3p_clip) = if aln.read_is_sense {
                        (aln.soft_left, aln.soft_right)
                    } else {
                        (aln.soft_right, aln.soft_left)
                    };
                    if aligned_bp >= MIN_RESCUE_ALIGNED_BP
                        && matches.saturating_mul(100)
                            >= aligned_bp.saturating_mul(MIN_RESCUE_IDENTITY_PCT)
                        && raw_5p_clip <= MAX_RESCUE_5P_CLIP_BP
                        && raw_3p_clip >= MIN_RESCUE_CLIP_BP
                        && (raw_3p_clip as usize) < read_len
                        && verify_raw_3p_adapter_or_polyg_in_read(
                            &scratch.fwd_norm,
                            raw_3p_clip,
                            cfg.adapter_profile.detected_r1.as_ref(),
                        )
                        .is_some()
                    {
                        let eff_len = read_len - (raw_3p_clip as usize);
                        let eff_min = min_valid_score(eff_len, cfg).max(min_rescue_score);
                        if aln.score >= eff_min {
                            aln.adapter_rescued = true;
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
            }
        }
    }

    if alignments.is_empty() || (cfg.min_score_abs > 0 && best_score < cfg.min_score_abs) {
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
            let best_decoy = score_decoy_candidates_min_score(
                idx,
                &scratch.seed.decoy_candidates,
                &scratch.fwd_norm,
                &scratch.rc_norm,
                q_has_n,
                best_score.saturating_add(1),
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
    let frac_min =
        ((read_len as f32) * (cfg.match_score as f32) * cfg.min_score_frac).floor() as i32;
    if cfg.min_score_abs > 0 {
        frac_min.max(cfg.min_score_abs.saturating_sub(score_tolerance(read_len, cfg)))
    } else {
        frac_min
    }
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

/// Returns `true` iff any alignment of `L` query bases scores `<= L * match_score`
/// and any alignment containing `>= 1` gap scores `<= L * match_score + gap_open`.
#[inline]
pub(crate) fn has_standard_score_bounds(cfg: &AlignConfig) -> bool {
    cfg.match_score >= 0
        && cfg.mismatch_penalty <= cfg.match_score
        && cfg.ambig_score <= cfg.match_score
        && cfg.gap_open <= 0
        && cfg.gap_extend <= 0
        && cfg.novel_canonical_penalty <= 0
        && cfg.novel_noncanonical_penalty <= 0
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
    extend_gene_candidate_min_score(
        idx,
        gene_id,
        read_is_sense,
        anchors,
        q,
        q_has_n,
        i32::MIN,
        cfg,
        work,
    )
}

/// Extend all seed anchors belonging to one `(gene_id, read_is_sense)` candidate and return
/// the highest-scoring alignment achieving at least `min_req`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn extend_gene_candidate_min_score<I>(
    idx: &MmapIndex,
    gene_id: u32,
    read_is_sense: bool,
    anchors: I,
    q: &[u8],
    q_has_n: bool,
    min_req: i32,
    cfg: &AlignConfig,
    work: &mut AlignWorkBuf,
) -> Option<ReadAlignment>
where
    I: IntoIterator<Item = GeneAnchor>,
{
    let std_bounds = has_standard_score_bounds(cfg);
    let max_possible = (q.len() as i32) * cfg.match_score;
    if std_bounds && min_req > max_possible {
        return None;
    }

    let nodes = idx.gene_nodes(gene_id);
    if nodes.is_empty() {
        return None;
    }
    let gene_seq = idx.gene_seq(gene_id);
    let anno_jncs = idx.gene_anno_junctions(gene_id);
    let anno_jncs_by_dst = idx.gene_anno_junctions_by_dst(gene_id);
    let is_pos_strand = idx.genes()[gene_id as usize].is_pos_strand();

    let gapped_drop = cfg.gap_open.max(-37);
    let mut cur_min_req = if std_bounds { min_req.max(0) } else { -1 };

    let mut iter = anchors.into_iter();
    let first_anchor = iter.next()?;
    let second_anchor = iter.next();

    // Fast path for single unique anchor:
    // - If `second_anchor.is_none()`, avoid allocating/initializing `anc_list`, `seen_diags`, or `seen_jncs`.
    // - Otherwise, pre-deduplicate anchors by exact `(node_id, diag)` and `(src_node, dst_node, jnc_pos)`
    //   so collinear single-exon multi-anchor reads collapse directly to the single-anchor fast path!
    let mut anc_list: SmallVec<[GeneAnchor; 16]> = SmallVec::new();
    let mut seen_diags: SmallVec<[(u16, i32); 16]> = SmallVec::new();
    let mut seen_jncs: SmallVec<[(u16, u16, u32); 8]> = SmallVec::new();

    let single_anchor = if let Some(a2) = second_anchor {
        for anc in [first_anchor, a2].into_iter().chain(iter) {
            match anc {
                GeneAnchor::CsgNode {
                    node_id,
                    node_offset,
                    oriented_read_pos,
                } => {
                    let diag = (node_offset as i32) - (oriented_read_pos as i32);
                    if !seen_diags.contains(&(node_id, diag)) {
                        seen_diags.push((node_id, diag));
                        anc_list.push(anc);
                    }
                }
                GeneAnchor::AnnoJunction {
                    local_jnc_idx,
                    oriented_jnc_pos,
                } => {
                    let jnc = anno_jncs.get(local_jnc_idx as usize)?;
                    let jkey = (jnc.src_node, jnc.dst_node, oriented_jnc_pos);
                    if !seen_jncs.contains(&jkey) {
                        seen_jncs.push(jkey);
                        anc_list.push(anc);
                    }
                }
            }
        }
        if anc_list.len() == 1 {
            Some(anc_list[0])
        } else {
            None
        }
    } else {
        Some(first_anchor)
    };

    if let Some(only_anchor) = single_anchor {
        let disable_gap = std_bounds && cur_min_req > max_possible + gapped_drop && cfg.enable_gapped;
        let mut no_gap_cfg;
        let eff_cfg: &AlignConfig = if disable_gap {
            no_gap_cfg = cfg.clone();
            no_gap_cfg.enable_gapped = false;
            &no_gap_cfg
        } else {
            cfg
        };
        let mut aln_opt = match only_anchor {
            GeneAnchor::CsgNode {
                node_id,
                node_offset,
                oriented_read_pos,
            } => extend_from_node_anchor_inner(
                gene_id,
                read_is_sense,
                is_pos_strand,
                nodes,
                gene_seq,
                anno_jncs,
                anno_jncs_by_dst,
                node_id,
                node_offset,
                oriented_read_pos,
                q,
                q_has_n,
                true,
                cur_min_req,
                eff_cfg,
                work,
            ),
            GeneAnchor::AnnoJunction {
                local_jnc_idx,
                oriented_jnc_pos,
            } => {
                let jnc = anno_jncs.get(local_jnc_idx as usize)?;
                extend_from_jnc_anchor(
                    gene_id,
                    read_is_sense,
                    is_pos_strand,
                    nodes,
                    gene_seq,
                    anno_jncs,
                    anno_jncs_by_dst,
                    jnc.src_node,
                    jnc.dst_node,
                    oriented_jnc_pos,
                    q,
                    q_has_n,
                    cur_min_req,
                    eff_cfg,
                    work,
                )
            }
        };
        if let Some(ref mut aln) = aln_opt {
            credit_short_anno_overhang(aln, q, nodes, gene_seq, anno_jncs, anno_jncs_by_dst, cfg);
        }
        return aln_opt.filter(|aln| aln.score >= min_req);
    }

    seen_diags.clear();
    seen_jncs.clear();
    let mut best: Option<ReadAlignment> = None;
    let mut local_cfg = cfg.clone();

    for (ai, &anchor) in anc_list.iter().enumerate() {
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
                let has_more_unseen = anc_list[ai + 1..].iter().any(|&rem| match rem {
                    GeneAnchor::CsgNode {
                        node_id: rn,
                        node_offset: ro,
                        oriented_read_pos: rp,
                    } => !seen_diags.contains(&(rn, (ro as i32) - (rp as i32))),
                    GeneAnchor::AnnoJunction {
                        local_jnc_idx,
                        oriented_jnc_pos,
                    } => anno_jncs.get(local_jnc_idx as usize).is_some_and(|j| {
                        !seen_jncs.contains(&(j.src_node, j.dst_node, oriented_jnc_pos))
                    }),
                });
                let can_prune = if !has_more_unseen {
                    true
                } else {
                    let nd_len = nodes[node_id as usize].len;
                    let rem_fwd = (q.len() as u32) - oriented_read_pos;
                    let fwd_confined =
                        nd_len.saturating_sub(node_offset) > rem_fwd + (BANDED_HALF_BAND as u32);
                    let rev_confined =
                        node_offset > oriented_read_pos + (BANDED_HALF_BAND as u32);
                    fwd_confined && rev_confined
                };
                let eff_min_req = if can_prune { cur_min_req } else { -1 };
                let prev_gapped = local_cfg.enable_gapped;
                if can_prune && std_bounds && cur_min_req > max_possible + gapped_drop {
                    local_cfg.enable_gapped = false;
                }
                let res = extend_from_node_anchor_inner(
                    gene_id,
                    read_is_sense,
                    is_pos_strand,
                    nodes,
                    gene_seq,
                    anno_jncs,
                    anno_jncs_by_dst,
                    node_id,
                    node_offset,
                    oriented_read_pos,
                    q,
                    q_has_n,
                    true,
                    eff_min_req,
                    &local_cfg,
                    work,
                );
                local_cfg.enable_gapped = prev_gapped;
                res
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
                let has_more_unseen = anc_list[ai + 1..].iter().any(|&rem| match rem {
                    GeneAnchor::CsgNode {
                        node_id: rn,
                        node_offset: ro,
                        oriented_read_pos: rp,
                    } => !seen_diags.contains(&(rn, (ro as i32) - (rp as i32))),
                    GeneAnchor::AnnoJunction {
                        local_jnc_idx: rj,
                        oriented_jnc_pos: rp,
                    } => anno_jncs.get(rj as usize).is_some_and(|j2| {
                        !seen_jncs.contains(&(j2.src_node, j2.dst_node, rp))
                    }),
                });
                let eff_min_req = if !has_more_unseen { cur_min_req } else { -1 };
                let prev_gapped = local_cfg.enable_gapped;
                if !has_more_unseen && std_bounds && cur_min_req > max_possible + gapped_drop {
                    local_cfg.enable_gapped = false;
                }
                let res = extend_from_jnc_anchor(
                    gene_id,
                    read_is_sense,
                    is_pos_strand,
                    nodes,
                    gene_seq,
                    anno_jncs,
                    anno_jncs_by_dst,
                    jnc.src_node,
                    jnc.dst_node,
                    oriented_jnc_pos,
                    q,
                    q_has_n,
                    eff_min_req,
                    &local_cfg,
                    work,
                );
                local_cfg.enable_gapped = prev_gapped;
                res
            }
        };

        if let Some(mut aln) = aln_opt {
            credit_short_anno_overhang(
                &mut aln,
                q,
                nodes,
                gene_seq,
                anno_jncs,
                anno_jncs_by_dst,
                cfg,
            );
            // Register every ungapped segment diagonal and traversed splice junction from `aln`
            // so downstream anchors on the exact same spliced alignment path are skipped in O(1)
            // (eliminating 4-12x redundant re-extensions on 150 bp spliced reads with >= 1 SNP!).
            // IMPORTANT: Do NOT populate `seen_diags` from a constrained `AnnoJunction` anchor —
            // `extend_from_jnc_anchor` forces `(src_node -> dst_node)` and never explores alternative
            // splice paths (such as a microexon whose flank shares a k-mer with the skipping junction).
            let allow_diag_cache = matches!(anchor, GeneAnchor::CsgNode { .. });
            let mut rpos = aln.soft_left;
            for (si, seg) in aln.segs.iter().enumerate() {
                if allow_diag_cache && seg.indels == 0 && seg.read_len > 0 {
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
            if aln.score >= min_req && best.as_ref().is_none_or(|b| aln.score > b.score) {
                if std_bounds && aln.score >= max_possible + cfg.gap_open {
                    // Exact guard: any alignment with >= 1 gap scores <= max_possible + gap_open,
                    // so gapped DP cannot strictly beat `aln.score` on remaining anchors.
                    local_cfg.enable_gapped = false;
                }
                if std_bounds {
                    cur_min_req = cur_min_req.max(aln.score.saturating_add(1));
                }
                best = Some(aln);
            } else if std_bounds
                && best.as_ref().is_none_or(|b| aln.score > b.score)
                && aln.score >= max_possible + cfg.gap_open
            {
                local_cfg.enable_gapped = false;
            }
            if std_bounds && is_perfect {
                break;
            }
        }
    }

    best
}

#[derive(Copy, Clone)]
struct RescueBounds {
    cur_min_req: i32,
    normal_min: i32,
    max_5p_clip: u32,
    allow_normal_credit: bool,
    base_rescue_floor: i32,
    credit_1: i32,
    credit_2: i32,
    credit_5p_max: i32,
    credit_3p_max: i32,
}

/// Internal 5'-side-first rescue extension for paired-end deferred adapter/dovetail rescue.
/// Enforces exact `max_5p_clip` early abort and the algebraic 5' lower bound
/// `min_valid_score(r_len - 6) - (r_len - 6 - len_5p) * match_score` (accounting for
/// `credit_short_anno_overhang`) before extending the 3' side, with an exact fallback on
/// multi-anchor candidates when a rescue-pruned anchor could have outscored the best-scoring anchor.
#[allow(clippy::too_many_arguments)]
pub(crate) fn extend_gene_candidate_rescue<I>(
    idx: &MmapIndex,
    gene_id: u32,
    read_is_sense: bool,
    anchors: I,
    q: &[u8],
    q_has_n: bool,
    min_req: i32,
    normal_min: i32,
    max_5p_clip: u32,
    allow_normal_via_credit: bool,
    cfg: &AlignConfig,
    work: &mut AlignWorkBuf,
) -> Option<ReadAlignment>
where
    I: IntoIterator<Item = GeneAnchor>,
{
    let std_bounds = has_standard_score_bounds(cfg);
    if !std_bounds
        || cfg.match_score <= 0
        || cfg.min_score_abs > 0
        || cfg.min_score_frac > 1.0
        || q.len() <= (MIN_RESCUE_CLIP_BP as usize)
    {
        return extend_gene_candidate_min_score(
            idx,
            gene_id,
            read_is_sense,
            anchors,
            q,
            q_has_n,
            min_req,
            cfg,
            work,
        );
    }

    let max_possible = (q.len() as i32) * cfg.match_score;
    if min_req > max_possible {
        return None;
    }

    let nodes = idx.gene_nodes(gene_id);
    if nodes.is_empty() {
        return None;
    }
    let gene_seq = idx.gene_seq(gene_id);
    let anno_jncs = idx.gene_anno_junctions(gene_id);
    let anno_jncs_by_dst = idx.gene_anno_junctions_by_dst(gene_id);
    let is_pos_strand = idx.genes()[gene_id as usize].is_pos_strand();

    let credit_1 = if cfg.min_anno_overhang > 1 {
        ((cfg.min_anno_overhang - 1) as i32) * cfg.match_score
    } else {
        0
    };
    let credit_2 = 2 * credit_1;
    let credit_5p_max = if cfg.min_anno_overhang > 1 {
        ((cfg.min_anno_overhang - 1).min(max_5p_clip) as i32) * cfg.match_score
    } else {
        0
    };
    let credit_3p_max = if cfg.min_anno_overhang > MIN_RESCUE_CLIP_BP {
        credit_1
    } else {
        0
    };
    let base_rescue_floor = min_valid_score(q.len() - (MIN_RESCUE_CLIP_BP as usize), cfg);
    let mut rb = RescueBounds {
        cur_min_req: min_req.max(0),
        normal_min,
        max_5p_clip,
        allow_normal_credit: allow_normal_via_credit,
        base_rescue_floor,
        credit_1,
        credit_2,
        credit_5p_max,
        credit_3p_max,
    };

    let gapped_drop = cfg.gap_open.max(-37);

    let mut iter = anchors.into_iter();
    let first_anchor = iter.next()?;
    let second_anchor = iter.next();

    let mut anc_list: SmallVec<[GeneAnchor; 16]> = SmallVec::new();
    let mut seen_diags: SmallVec<[(u16, i32); 16]> = SmallVec::new();
    let mut seen_jncs: SmallVec<[(u16, u16, u32); 8]> = SmallVec::new();

    let single_anchor = if let Some(a2) = second_anchor {
        for anc in [first_anchor, a2].into_iter().chain(iter) {
            match anc {
                GeneAnchor::CsgNode {
                    node_id,
                    node_offset,
                    oriented_read_pos,
                } => {
                    let diag = (node_offset as i32) - (oriented_read_pos as i32);
                    if !seen_diags.contains(&(node_id, diag)) {
                        seen_diags.push((node_id, diag));
                        anc_list.push(anc);
                    }
                }
                GeneAnchor::AnnoJunction {
                    local_jnc_idx,
                    oriented_jnc_pos,
                } => {
                    let jnc = anno_jncs.get(local_jnc_idx as usize)?;
                    let jkey = (jnc.src_node, jnc.dst_node, oriented_jnc_pos);
                    if !seen_jncs.contains(&jkey) {
                        seen_jncs.push(jkey);
                        anc_list.push(anc);
                    }
                }
            }
        }
        if anc_list.len() == 1 {
            Some(anc_list[0])
        } else {
            None
        }
    } else {
        Some(first_anchor)
    };

    if let Some(only_anchor) = single_anchor {
        let disable_gap = rb.cur_min_req > max_possible + gapped_drop && cfg.enable_gapped;
        let mut no_gap_cfg;
        let eff_cfg: &AlignConfig = if disable_gap {
            no_gap_cfg = cfg.clone();
            no_gap_cfg.enable_gapped = false;
            &no_gap_cfg
        } else {
            cfg
        };
        let mut aln_opt = match only_anchor {
            GeneAnchor::CsgNode {
                node_id,
                node_offset,
                oriented_read_pos,
            } => extend_from_node_anchor_rescue(
                gene_id,
                read_is_sense,
                is_pos_strand,
                nodes,
                gene_seq,
                anno_jncs,
                anno_jncs_by_dst,
                node_id,
                node_offset,
                oriented_read_pos,
                q,
                q_has_n,
                rb,
                eff_cfg,
                work,
            ),
            GeneAnchor::AnnoJunction {
                local_jnc_idx,
                oriented_jnc_pos,
            } => {
                let jnc = anno_jncs.get(local_jnc_idx as usize)?;
                extend_from_jnc_anchor_rescue(
                    gene_id,
                    read_is_sense,
                    is_pos_strand,
                    nodes,
                    gene_seq,
                    anno_jncs,
                    anno_jncs_by_dst,
                    jnc.src_node,
                    jnc.dst_node,
                    oriented_jnc_pos,
                    q,
                    q_has_n,
                    rb,
                    eff_cfg,
                    work,
                )
            }
        };
        if let Some(ref mut aln) = aln_opt {
            credit_short_anno_overhang(aln, q, nodes, gene_seq, anno_jncs, anno_jncs_by_dst, cfg);
        }
        return aln_opt.filter(|aln| aln.score >= min_req);
    }

    seen_diags.clear();
    seen_jncs.clear();
    let mut best: Option<ReadAlignment> = None;
    let mut any_pruned = false;
    let mut local_cfg = cfg.clone();

    for &anchor in &anc_list {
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
                let prev_gapped = local_cfg.enable_gapped;
                if rb.cur_min_req > max_possible + gapped_drop {
                    local_cfg.enable_gapped = false;
                }
                let res = extend_from_node_anchor_rescue(
                    gene_id,
                    read_is_sense,
                    is_pos_strand,
                    nodes,
                    gene_seq,
                    anno_jncs,
                    anno_jncs_by_dst,
                    node_id,
                    node_offset,
                    oriented_read_pos,
                    q,
                    q_has_n,
                    rb,
                    &local_cfg,
                    work,
                );
                local_cfg.enable_gapped = prev_gapped;
                res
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
                let prev_gapped = local_cfg.enable_gapped;
                if rb.cur_min_req > max_possible + gapped_drop {
                    local_cfg.enable_gapped = false;
                }
                let res = extend_from_jnc_anchor_rescue(
                    gene_id,
                    read_is_sense,
                    is_pos_strand,
                    nodes,
                    gene_seq,
                    anno_jncs,
                    anno_jncs_by_dst,
                    jnc.src_node,
                    jnc.dst_node,
                    oriented_jnc_pos,
                    q,
                    q_has_n,
                    rb,
                    &local_cfg,
                    work,
                );
                local_cfg.enable_gapped = prev_gapped;
                res
            }
        };

        if let Some(mut aln) = aln_opt {
            credit_short_anno_overhang(
                &mut aln,
                q,
                nodes,
                gene_seq,
                anno_jncs,
                anno_jncs_by_dst,
                cfg,
            );
            let allow_diag_cache = matches!(anchor, GeneAnchor::CsgNode { .. });
            let mut rpos = aln.soft_left;
            for (si, seg) in aln.segs.iter().enumerate() {
                if allow_diag_cache && seg.indels == 0 && seg.read_len > 0 {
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
            if aln.score >= min_req && best.as_ref().is_none_or(|b| aln.score > b.score) {
                if aln.score >= max_possible + cfg.gap_open {
                    local_cfg.enable_gapped = false;
                }
                rb.cur_min_req = rb.cur_min_req.max(aln.score.saturating_add(1));
                best = Some(aln);
            } else if best.as_ref().is_none_or(|b| aln.score > b.score)
                && aln.score >= max_possible + cfg.gap_open
            {
                local_cfg.enable_gapped = false;
            }
            if is_perfect {
                break;
            }
        } else {
            any_pruned = true;
        }
    }

    if best.as_ref().is_some_and(|b| b.score < max_possible) && any_pruned {
        return extend_gene_candidate_min_score(
            idx,
            gene_id,
            read_is_sense,
            anc_list.iter().copied(),
            q,
            q_has_n,
            min_req,
            cfg,
            work,
        );
    }

    best
}

/// Credit exact-matching `1..(min_anno_overhang)` bp terminal soft-clips that lie flush against an
/// annotated splice donor/acceptor and match an adjacent annotated exon across an annotated junction.
///
/// `min_anno_overhang` (default 4 bp) prevents noisy 1–3 bp overhangs from entering Stage 2
/// splice-junction `edge_counts`, but without this score credit single-exon processed pseudogenes
/// (which have no introns) strictly outscore their multi-exon parent genes by +2..+6 pts on every
/// 1–3 bp overhang read. Active only in quantification mode (`cfg.min_score_abs == 0`); never
/// modifies `discover` Pass 1, `segs`, `soft_left`, `soft_right`, or Stage 2 junction counts.
#[inline]
fn credit_short_anno_overhang(
    aln: &mut ReadAlignment,
    q: &[u8],
    nodes: &[NodeRecord],
    gene_seq: &[u8],
    anno_jncs: &[crate::index::AnnoJunctionRecord],
    anno_jncs_by_dst: &[crate::index::AnnoJunctionRecord],
    cfg: &AlignConfig,
) {
    if cfg.min_score_abs > 0 || cfg.min_anno_overhang <= 1 || aln.segs.is_empty() {
        return;
    }
    let sl = aln.soft_left;
    let sr = aln.soft_right;
    if (sl == 0 || sl >= cfg.min_anno_overhang) && (sr == 0 || sr >= cfg.min_anno_overhang) {
        return;
    }
    if sl > 0 && sl < cfg.min_anno_overhang && (sl as usize) <= q.len() {
        let first = &aln.segs[0];
        if first.node_offset == 0 {
            let fnd = &nodes[first.node_id as usize];
            if fnd.left_edge().is_acceptor() {
                let clip = &q[..sl as usize];
                let j_start = anno_jncs_by_dst.partition_point(|j| j.dst_node < first.node_id);
                for j in &anno_jncs_by_dst[j_start..] {
                    if j.dst_node != first.node_id {
                        break;
                    }
                    if j.src_node >= first.node_id {
                        continue;
                    }
                    let snd = &nodes[j.src_node as usize];
                    if snd.len >= sl {
                        let s_end = (snd.gene_seq_offset + snd.len) as usize;
                        let s_start = s_end - (sl as usize);
                        if &gene_seq[s_start..s_end] == clip {
                            aln.score += (sl as i32) * cfg.match_score;
                            break;
                        }
                    }
                }
            }
        }
    }
    if sr > 0 && sr < cfg.min_anno_overhang && (sr as usize) <= q.len() {
        let last = &aln.segs[aln.segs.len() - 1];
        let lnd = &nodes[last.node_id as usize];
        if last.node_offset + last.ref_len == lnd.len && lnd.right_edge().is_donor() {
            let clip = &q[q.len() - (sr as usize)..];
            let j_start = anno_jncs.partition_point(|j| j.src_node < last.node_id);
            for j in &anno_jncs[j_start..] {
                if j.src_node != last.node_id {
                    break;
                }
                if j.dst_node <= last.node_id {
                    continue;
                }
                let dnd = &nodes[j.dst_node as usize];
                if dnd.len >= sr {
                    let d_start = dnd.gene_seq_offset as usize;
                    let d_end = d_start + (sr as usize);
                    if &gene_seq[d_start..d_end] == clip {
                        aln.score += (sr as i32) * cfg.match_score;
                        break;
                    }
                }
            }
        }
    }
}

#[inline]
fn nodes_contiguous_rec(prev: &NodeRecord, next: &NodeRecord, is_pos_strand: bool) -> bool {
    if is_pos_strand {
        prev.genomic_coord + prev.len == next.genomic_coord
    } else {
        next.genomic_coord + next.len == prev.genomic_coord
    }
}

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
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

#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn extend_from_node_anchor(
    gene_id: u32,
    read_is_sense: bool,
    is_pos_strand: bool,
    nodes: &[NodeRecord],
    gene_seq: &[u8],
    anno_jncs: &[crate::index::AnnoJunctionRecord],
    anno_jncs_by_dst: &[crate::index::AnnoJunctionRecord],
    anchor_node: u16,
    anchor_node_off: u32,
    anchor_rpos: u32,
    q: &[u8],
    q_has_n: bool,
    min_req: i32,
    cfg: &AlignConfig,
    work: &mut AlignWorkBuf,
) -> Option<ReadAlignment> {
    extend_from_node_anchor_inner(
        gene_id,
        read_is_sense,
        is_pos_strand,
        nodes,
        gene_seq,
        anno_jncs,
        anno_jncs_by_dst,
        anchor_node,
        anchor_node_off,
        anchor_rpos,
        q,
        q_has_n,
        false,
        min_req,
        cfg,
        work,
    )
}

#[allow(clippy::too_many_arguments)]
fn extend_from_node_anchor_inner(
    gene_id: u32,
    read_is_sense: bool,
    is_pos_strand: bool,
    nodes: &[NodeRecord],
    gene_seq: &[u8],
    anno_jncs: &[crate::index::AnnoJunctionRecord],
    anno_jncs_by_dst: &[crate::index::AnnoJunctionRecord],
    anchor_node: u16,
    anchor_node_off: u32,
    anchor_rpos: u32,
    q: &[u8],
    q_has_n: bool,
    trust_node_ambig: bool,
    min_req: i32,
    cfg: &AlignConfig,
    work: &mut AlignWorkBuf,
) -> Option<ReadAlignment> {
    let q_len = q.len() as u32;
    // Single-exon contiguous exact-match fast path: when the full read fits inside `anchor_node`
    // and `!q_has_n`, one SIMD memcmp avoids splitting into `extend_forward` + `extend_backward`,
    // two 144-byte `ExtBranch` moves, and segment merging.
    if q_len > 0 && !q_has_n && anchor_node_off >= anchor_rpos {
        let start_off = anchor_node_off - anchor_rpos;
        let nd = &nodes[anchor_node as usize];
        if start_off + q_len <= nd.len {
            let s0 = (nd.gene_seq_offset as usize) + (start_off as usize);
            let max_total = (q_len as i32) * cfg.match_score;
            if q == &gene_seq[s0..s0 + (q_len as usize)] {
                if min_req >= 0 && max_total < min_req {
                    return None;
                }
                let mut segs: SmallVec<[AlignedNodeSeg; 4]> = SmallVec::new();
                segs.push(AlignedNodeSeg {
                    node_id: anchor_node,
                    node_offset: start_off,
                    ref_len: q_len,
                    read_len: q_len,
                    matches: q_len,
                    mismatches: 0,
                    indels: 0,
                });
                return Some(ReadAlignment {
                    gene_id,
                    read_is_sense,
                    soft_left: 0,
                    soft_right: 0,
                    score: max_total,
                    segs,
                    has_circ: false,
                    adapter_rescued: false,
                });
            }
            if min_req >= max_total
                && cfg.match_score > 0
                && cfg.mismatch_penalty < cfg.match_score
                && cfg.ambig_score < cfg.match_score
                && cfg.gap_open < 0
                && cfg.gap_extend <= 0
                && cfg.novel_canonical_penalty <= 0
                && cfg.novel_noncanonical_penalty <= 0
            {
                return None;
            }
        }
    }

    let rem_fwd = q_len - anchor_rpos;
    let max_fwd = (rem_fwd as i32) * cfg.match_score;
    let max_rev = (anchor_rpos as i32) * cfg.match_score;

    let (fwd, rev) = if min_req > 0 && anchor_rpos > 0 && max_fwd < min_req {
        let min_rev = min_req.saturating_sub(max_fwd).max(0);
        let rev = extend_backward_inner(
            is_pos_strand,
            nodes,
            gene_seq,
            anno_jncs_by_dst,
            anchor_node,
            anchor_node_off,
            anchor_rpos,
            q,
            q_has_n,
            trust_node_ambig,
            min_rev,
            cfg,
            work,
            0,
        );
        if rev.score + max_fwd < min_req {
            return None;
        }
        let min_fwd = min_req.saturating_sub(rev.score).max(0);
        let fwd = extend_forward_inner(
            is_pos_strand,
            nodes,
            gene_seq,
            anno_jncs,
            anchor_node,
            anchor_node_off,
            anchor_rpos,
            q,
            q_has_n,
            trust_node_ambig,
            min_fwd,
            cfg,
            work,
            0,
        );
        (fwd, rev)
    } else {
        let min_fwd = if min_req >= 0 {
            min_req.saturating_sub(max_rev).max(0)
        } else {
            -1
        };

        let fwd = extend_forward_inner(
            is_pos_strand,
            nodes,
            gene_seq,
            anno_jncs,
            anchor_node,
            anchor_node_off,
            anchor_rpos,
            q,
            q_has_n,
            trust_node_ambig,
            min_fwd,
            cfg,
            work,
            0,
        );

        if min_req >= 0 && fwd.score + max_rev < min_req {
            return None;
        }

        let rev = if anchor_rpos > 0 {
            let min_rev = if min_req >= 0 {
                min_req.saturating_sub(fwd.score).max(0)
            } else {
                -1
            };
            extend_backward_inner(
                is_pos_strand,
                nodes,
                gene_seq,
                anno_jncs_by_dst,
                anchor_node,
                anchor_node_off,
                anchor_rpos,
                q,
                q_has_n,
                trust_node_ambig,
                min_rev,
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
        (fwd, rev)
    };

    let total_score = rev.score + fwd.score;
    if min_req >= 0 && total_score < min_req {
        return None;
    }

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

    if segs.is_empty() || !check_stitched_splice_overhangs(is_pos_strand, nodes, anno_jncs, &segs, cfg) {
        return None;
    }

    Some(ReadAlignment {
        gene_id,
        read_is_sense,
        soft_left: rev.soft_clip,
        soft_right: fwd.soft_clip,
        score: total_score,
        segs,
        has_circ: rev.has_circ || fwd.has_circ,
        adapter_rescued: false,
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
    anno_jncs_by_dst: &[crate::index::AnnoJunctionRecord],
    src_node: u16,
    dst_node: u16,
    jnc_rpos: u32,
    q: &[u8],
    q_has_n: bool,
    min_req: i32,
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

    let max_fwd = (rem_right as i32) * cfg.match_score;
    let min_rev = if min_req >= 0 {
        min_req.saturating_sub(max_fwd).max(0)
    } else {
        -1
    };

    let src_len = nodes[src_node as usize].len;
    let rev = extend_backward_inner(
        is_pos_strand,
        nodes,
        gene_seq,
        anno_jncs_by_dst,
        src_node,
        src_len,
        jnc_rpos,
        q,
        q_has_n,
        true,
        min_rev,
        cfg,
        work,
        0,
    );
    if rev.segs.is_empty() {
        return None;
    }
    let left_used: u32 = rev.segs.iter().map(|s| s.read_len).sum();
    if left_used < min_ov || (min_req >= 0 && rev.score + max_fwd < min_req) {
        return None;
    }

    let min_fwd = if min_req >= 0 {
        min_req.saturating_sub(rev.score).max(0)
    } else {
        -1
    };
    let fwd = extend_forward_inner(
        is_pos_strand,
        nodes,
        gene_seq,
        anno_jncs,
        dst_node,
        0,
        jnc_rpos,
        q,
        q_has_n,
        true,
        min_fwd,
        cfg,
        work,
        0,
    );

    if fwd.segs.is_empty() {
        return None;
    }
    // Enforce minimum overhang on BOTH sides of the anchored junction
    let right_used: u32 = fwd.segs.iter().map(|s| s.read_len).sum();
    let total_score = rev.score + fwd.score;
    if right_used < min_ov || (min_req >= 0 && total_score < min_req) {
        return None;
    }

    let mut segs: SmallVec<[AlignedNodeSeg; 4]> = SmallVec::new();
    for s in rev.segs.into_iter().rev() {
        segs.push(s);
    }
    for s in fwd.segs {
        segs.push(s);
    }

    if !check_stitched_splice_overhangs(is_pos_strand, nodes, anno_jncs, &segs, cfg) {
        return None;
    }

    Some(ReadAlignment {
        gene_id,
        read_is_sense,
        soft_left: rev.soft_clip,
        soft_right: fwd.soft_clip,
        score: total_score,
        segs,
        has_circ: rev.has_circ || fwd.has_circ || dst_node <= src_node,
        adapter_rescued: false,
    })
}

#[allow(clippy::too_many_arguments)]
fn extend_from_node_anchor_rescue(
    gene_id: u32,
    read_is_sense: bool,
    is_pos_strand: bool,
    nodes: &[NodeRecord],
    gene_seq: &[u8],
    anno_jncs: &[crate::index::AnnoJunctionRecord],
    anno_jncs_by_dst: &[crate::index::AnnoJunctionRecord],
    anchor_node: u16,
    anchor_node_off: u32,
    anchor_rpos: u32,
    q: &[u8],
    q_has_n: bool,
    rb: RescueBounds,
    cfg: &AlignConfig,
    work: &mut AlignWorkBuf,
) -> Option<ReadAlignment> {
    let q_len = q.len() as u32;
    let match_sc = cfg.match_score;

    // Single-exon contiguous exact-match fast path (identical to `extend_from_node_anchor`).
    if q_len > 0 && !q_has_n && anchor_node_off >= anchor_rpos {
        let start_off = anchor_node_off - anchor_rpos;
        let nd = &nodes[anchor_node as usize];
        if start_off + q_len <= nd.len {
            let s0 = (nd.gene_seq_offset as usize) + (start_off as usize);
            let max_total = (q_len as i32) * match_sc;
            if q == &gene_seq[s0..s0 + (q_len as usize)] {
                if rb.cur_min_req >= 0 && max_total < rb.cur_min_req {
                    return None;
                }
                let mut segs: SmallVec<[AlignedNodeSeg; 4]> = SmallVec::new();
                segs.push(AlignedNodeSeg {
                    node_id: anchor_node,
                    node_offset: start_off,
                    ref_len: q_len,
                    read_len: q_len,
                    matches: q_len,
                    mismatches: 0,
                    indels: 0,
                });
                return Some(ReadAlignment {
                    gene_id,
                    read_is_sense,
                    soft_left: 0,
                    soft_right: 0,
                    score: max_total,
                    segs,
                    has_circ: false,
                    adapter_rescued: false,
                });
            }
            if rb.cur_min_req >= max_total
                && cfg.mismatch_penalty < match_sc
                && cfg.ambig_score < match_sc
                && cfg.gap_open < 0
                && cfg.gap_extend <= 0
                && cfg.novel_canonical_penalty <= 0
                && cfg.novel_noncanonical_penalty <= 0
            {
                return None;
            }
        }
    }

    let (len_5p, len_3p) = if read_is_sense {
        (anchor_rpos, q_len - anchor_rpos)
    } else {
        (q_len - anchor_rpos, anchor_rpos)
    };
    let can_rescue_len = len_3p >= MIN_RESCUE_CLIP_BP;
    if !can_rescue_len && !rb.allow_normal_credit {
        return None;
    }

    let max_3p = (len_3p as i32) * match_sc;
    let max_3p_rescue = if can_rescue_len {
        ((len_3p - MIN_RESCUE_CLIP_BP) as i32) * match_sc
    } else {
        0
    };
    let min_5p_rescue = if can_rescue_len {
        let pre = rb.cur_min_req - max_3p_rescue;
        let post = rb.base_rescue_floor - max_3p_rescue - rb.credit_5p_max - rb.credit_3p_max;
        pre.max(post)
    } else {
        i32::MAX
    };
    let min_5p_normal = if rb.allow_normal_credit {
        (rb.cur_min_req - max_3p).max(rb.normal_min - rb.credit_2 - max_3p)
    } else {
        i32::MAX
    };
    let min_5p = min_5p_rescue.min(min_5p_normal).max(0);
    if (len_5p as i32) * match_sc < min_5p {
        return None;
    }

    // Extend raw-5' side first.
    let branch_5p = if len_5p == 0 {
        ExtBranch {
            score: 0,
            segs: SmallVec::new(),
            soft_clip: 0,
            has_circ: false,
        }
    } else if read_is_sense {
        extend_backward_inner(
            is_pos_strand,
            nodes,
            gene_seq,
            anno_jncs_by_dst,
            anchor_node,
            anchor_node_off,
            anchor_rpos,
            q,
            q_has_n,
            true,
            min_5p,
            cfg,
            work,
            0,
        )
    } else {
        extend_forward_inner(
            is_pos_strand,
            nodes,
            gene_seq,
            anno_jncs,
            anchor_node,
            anchor_node_off,
            anchor_rpos,
            q,
            q_has_n,
            true,
            min_5p,
            cfg,
            work,
            0,
        )
    };

    let c5 = if branch_5p.soft_clip > 0 && branch_5p.soft_clip < cfg.min_anno_overhang {
        (branch_5p.soft_clip as i32) * match_sc
    } else {
        0
    };
    let mut rescue_ok = can_rescue_len
        && branch_5p.soft_clip <= rb.max_5p_clip
        && branch_5p.score + max_3p_rescue >= rb.cur_min_req
        && branch_5p.score + c5 + max_3p_rescue + rb.credit_3p_max >= rb.base_rescue_floor;
    if rescue_ok {
        let read_5p = len_5p.saturating_sub(branch_5p.soft_clip);
        let max_read_3p = len_3p - MIN_RESCUE_CLIP_BP;
        if read_5p + max_read_3p < MIN_RESCUE_ALIGNED_BP {
            rescue_ok = false;
        } else {
            let m5: u32 = branch_5p.segs.iter().map(|s| s.matches).sum();
            if (m5 + max_read_3p).saturating_mul(100)
                < (read_5p + max_read_3p).saturating_mul(MIN_RESCUE_IDENTITY_PCT)
            {
                rescue_ok = false;
            }
        }
    }
    let normal_ok = rb.allow_normal_credit
        && branch_5p.score + max_3p >= rb.cur_min_req
        && branch_5p.score + c5 + rb.credit_1 + max_3p >= rb.normal_min;
    if !rescue_ok && !normal_ok {
        return None;
    }

    let min_3p_rescue = if rescue_ok {
        rb.cur_min_req.saturating_sub(branch_5p.score)
    } else {
        i32::MAX
    };
    let min_3p_normal = if normal_ok {
        rb.cur_min_req
            .saturating_sub(branch_5p.score)
            .max(rb.normal_min.saturating_sub(branch_5p.score + c5 + rb.credit_1))
    } else {
        i32::MAX
    };
    let min_3p = min_3p_rescue.min(min_3p_normal).max(0);
    if max_3p < min_3p {
        return None;
    }

    let branch_3p = if len_3p == 0 {
        ExtBranch {
            score: 0,
            segs: SmallVec::new(),
            soft_clip: 0,
            has_circ: false,
        }
    } else if read_is_sense {
        extend_forward_inner(
            is_pos_strand,
            nodes,
            gene_seq,
            anno_jncs,
            anchor_node,
            anchor_node_off,
            anchor_rpos,
            q,
            q_has_n,
            true,
            min_3p,
            cfg,
            work,
            0,
        )
    } else {
        extend_backward_inner(
            is_pos_strand,
            nodes,
            gene_seq,
            anno_jncs_by_dst,
            anchor_node,
            anchor_node_off,
            anchor_rpos,
            q,
            q_has_n,
            true,
            min_3p,
            cfg,
            work,
            0,
        )
    };

    let (fwd, rev) = if read_is_sense {
        (branch_3p, branch_5p)
    } else {
        (branch_5p, branch_3p)
    };

    let total_score = rev.score + fwd.score;
    if total_score < rb.cur_min_req {
        return None;
    }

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

    if segs.is_empty()
        || !check_stitched_splice_overhangs(is_pos_strand, nodes, anno_jncs, &segs, cfg)
    {
        return None;
    }

    Some(ReadAlignment {
        gene_id,
        read_is_sense,
        soft_left: rev.soft_clip,
        soft_right: fwd.soft_clip,
        score: total_score,
        segs,
        has_circ: rev.has_circ || fwd.has_circ,
        adapter_rescued: false,
    })
}

#[allow(clippy::too_many_arguments)]
fn extend_from_jnc_anchor_rescue(
    gene_id: u32,
    read_is_sense: bool,
    is_pos_strand: bool,
    nodes: &[NodeRecord],
    gene_seq: &[u8],
    anno_jncs: &[crate::index::AnnoJunctionRecord],
    anno_jncs_by_dst: &[crate::index::AnnoJunctionRecord],
    src_node: u16,
    dst_node: u16,
    jnc_rpos: u32,
    q: &[u8],
    q_has_n: bool,
    rb: RescueBounds,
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

    let match_sc = cfg.match_score;
    let (len_5p, len_3p) = if read_is_sense {
        (jnc_rpos, rem_right)
    } else {
        (rem_right, jnc_rpos)
    };
    let can_rescue_len = len_3p >= MIN_RESCUE_CLIP_BP;
    if !can_rescue_len && !rb.allow_normal_credit {
        return None;
    }

    let max_3p = (len_3p as i32) * match_sc;
    let max_3p_rescue = if can_rescue_len {
        ((len_3p - MIN_RESCUE_CLIP_BP) as i32) * match_sc
    } else {
        0
    };
    let min_5p_rescue = if can_rescue_len {
        let pre = rb.cur_min_req - max_3p_rescue;
        let post = rb.base_rescue_floor - max_3p_rescue - rb.credit_5p_max - rb.credit_3p_max;
        pre.max(post)
    } else {
        i32::MAX
    };
    let min_5p_normal = if rb.allow_normal_credit {
        (rb.cur_min_req - max_3p).max(rb.normal_min - rb.credit_2 - max_3p)
    } else {
        i32::MAX
    };
    let min_5p = min_5p_rescue.min(min_5p_normal).max(0);
    if (len_5p as i32) * match_sc < min_5p {
        return None;
    }

    let src_len = nodes[src_node as usize].len;
    let branch_5p = if read_is_sense {
        extend_backward_inner(
            is_pos_strand,
            nodes,
            gene_seq,
            anno_jncs_by_dst,
            src_node,
            src_len,
            jnc_rpos,
            q,
            q_has_n,
            true,
            min_5p,
            cfg,
            work,
            0,
        )
    } else {
        extend_forward_inner(
            is_pos_strand,
            nodes,
            gene_seq,
            anno_jncs,
            dst_node,
            0,
            jnc_rpos,
            q,
            q_has_n,
            true,
            min_5p,
            cfg,
            work,
            0,
        )
    };
    if branch_5p.segs.is_empty() {
        return None;
    }
    let used_5p: u32 = branch_5p.segs.iter().map(|s| s.read_len).sum();
    if used_5p < min_ov {
        return None;
    }

    let c5 = if branch_5p.soft_clip > 0 && branch_5p.soft_clip < cfg.min_anno_overhang {
        (branch_5p.soft_clip as i32) * match_sc
    } else {
        0
    };
    let mut rescue_ok = can_rescue_len
        && branch_5p.soft_clip <= rb.max_5p_clip
        && branch_5p.score + max_3p_rescue >= rb.cur_min_req
        && branch_5p.score + c5 + max_3p_rescue + rb.credit_3p_max >= rb.base_rescue_floor;
    if rescue_ok {
        let max_read_3p = len_3p - MIN_RESCUE_CLIP_BP;
        if used_5p + max_read_3p < MIN_RESCUE_ALIGNED_BP {
            rescue_ok = false;
        } else {
            let m5: u32 = branch_5p.segs.iter().map(|s| s.matches).sum();
            if (m5 + max_read_3p).saturating_mul(100)
                < (used_5p + max_read_3p).saturating_mul(MIN_RESCUE_IDENTITY_PCT)
            {
                rescue_ok = false;
            }
        }
    }
    let normal_ok = rb.allow_normal_credit
        && branch_5p.score + max_3p >= rb.cur_min_req
        && branch_5p.score + c5 + rb.credit_1 + max_3p >= rb.normal_min;
    if !rescue_ok && !normal_ok {
        return None;
    }

    let min_3p_rescue = if rescue_ok {
        rb.cur_min_req.saturating_sub(branch_5p.score)
    } else {
        i32::MAX
    };
    let min_3p_normal = if normal_ok {
        rb.cur_min_req
            .saturating_sub(branch_5p.score)
            .max(rb.normal_min.saturating_sub(branch_5p.score + c5 + rb.credit_1))
    } else {
        i32::MAX
    };
    let min_3p = min_3p_rescue.min(min_3p_normal).max(0);
    if max_3p < min_3p {
        return None;
    }

    let branch_3p = if read_is_sense {
        extend_forward_inner(
            is_pos_strand,
            nodes,
            gene_seq,
            anno_jncs,
            dst_node,
            0,
            jnc_rpos,
            q,
            q_has_n,
            true,
            min_3p,
            cfg,
            work,
            0,
        )
    } else {
        extend_backward_inner(
            is_pos_strand,
            nodes,
            gene_seq,
            anno_jncs_by_dst,
            src_node,
            src_len,
            jnc_rpos,
            q,
            q_has_n,
            true,
            min_3p,
            cfg,
            work,
            0,
        )
    };
    if branch_3p.segs.is_empty() {
        return None;
    }
    let used_3p: u32 = branch_3p.segs.iter().map(|s| s.read_len).sum();
    if used_3p < min_ov {
        return None;
    }

    let (fwd, rev) = if read_is_sense {
        (branch_3p, branch_5p)
    } else {
        (branch_5p, branch_3p)
    };
    let total_score = rev.score + fwd.score;
    if total_score < rb.cur_min_req {
        return None;
    }

    let mut segs: SmallVec<[AlignedNodeSeg; 4]> = SmallVec::new();
    for s in rev.segs.into_iter().rev() {
        segs.push(s);
    }
    for s in fwd.segs {
        segs.push(s);
    }

    if !check_stitched_splice_overhangs(is_pos_strand, nodes, anno_jncs, &segs, cfg) {
        return None;
    }

    Some(ReadAlignment {
        gene_id,
        read_is_sense,
        soft_left: rev.soft_clip,
        soft_right: fwd.soft_clip,
        score: total_score,
        segs,
        has_circ: rev.has_circ || fwd.has_circ || dst_node <= src_node,
        adapter_rescued: false,
    })
}

/// Verify minimum aligned overhang on BOTH sides of every spliced (non-contiguous) junction in a
/// stitched alignment, preventing anchor-side soft-clips or secondary novel/circular splices from
/// bypassing `min_anno_overhang`, `min_novel_overhang`, or `min_circ_overhang`.
#[inline]
fn check_stitched_splice_overhangs(
    is_pos_strand: bool,
    nodes: &[NodeRecord],
    anno_jncs: &[crate::index::AnnoJunctionRecord],
    segs: &[AlignedNodeSeg],
    cfg: &AlignConfig,
) -> bool {
    if segs.len() < 2 {
        return true;
    }
    let total_aligned: u32 = segs.iter().map(|s| s.read_len).sum();
    let mut left_aligned: u32 = 0;
    for w in segs.windows(2) {
        left_aligned += w[0].read_len;
        let u = w[0].node_id;
        let v = w[1].node_id;
        let is_contiguous = v == u.saturating_add(1)
            && nodes_contiguous_rec(&nodes[u as usize], &nodes[v as usize], is_pos_strand);
        if is_contiguous {
            continue;
        }
        let req_ov = if v <= u {
            cfg.min_circ_overhang
        } else if anno_jncs
            .binary_search_by_key(&(u, v), |j| (j.src_node, j.dst_node))
            .is_ok()
        {
            cfg.min_anno_overhang
        } else {
            cfg.min_novel_overhang
        };
        let right_aligned = total_aligned.saturating_sub(left_aligned);
        if left_aligned < req_ov || right_aligned < req_ov {
            return false;
        }
    }
    true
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

#[inline]
fn has_3_distinct_clean_12(a: &[u8], b: &[u8]) -> bool {
    let mut seen = 0u8;
    for i in 0..12 {
        let bb = b[i];
        if a[i] == bb {
            seen |= 1u8 << ((bb >> 1) & 3);
        }
    }
    seen.count_ones() >= 3
}

#[cold]
#[inline(never)]
fn verify_shifts_3_distinct_clean_20(
    counts: &[u8; 16],
    req: u8,
    q_anc: &[u8; 12],
    r_anc: &[u8; 12],
    q_win: &[u8; 19],
    r_win: &[u8; 19],
) -> bool {
    for s in 0..8 {
        if counts[s] >= req && has_3_distinct_clean_12(&q_win[s..s + 12], r_anc) {
            return true;
        }
    }
    for s in 0..8 {
        if counts[8 + s] >= req && has_3_distinct_clean_12(q_anc, &r_win[s..s + 12]) {
            return true;
        }
    }
    false
}

/// SIMD-friendly clean-DNA (`A/C/G/T`, no `'N'`) shift screening for `qn >= 20 && rn >= 20`.
/// Compares anchor 12-mers (`q_anc`, `r_anc`) against all 16 shifted 12-mers inside the 19-byte
/// shift windows (`q_win`, `r_win`) using shift-parallel `[u8; 16]` vector accumulation, avoiding
/// 3-bit packing and reverse byte loads.
#[inline]
fn check_shifts_clean_20(
    q_anc: &[u8; 12],
    r_anc: &[u8; 12],
    q_win: &[u8; 19],
    r_win: &[u8; 19],
) -> bool {
    let mut m0 = 0u32;
    for i in 0..12 {
        m0 += (q_anc[i] == r_anc[i]) as u32;
    }
    if m0 >= 9 {
        return false;
    }
    let req = 9u8.max((m0 + 4) as u8);
    let mut counts = [0u8; 16];
    for j in 0..12 {
        let rb = r_anc[j];
        let qb = q_anc[j];
        let qw = &q_win[j..j + 8];
        let rw = &r_win[j..j + 8];
        for s in 0..8 {
            counts[s] += (qw[s] == rb) as u8;
            counts[8 + s] += (rw[s] == qb) as u8;
        }
    }
    let mut max_c = 0u8;
    for &c in &counts {
        max_c = max_c.max(c);
    }
    if max_c < req {
        return false;
    }
    verify_shifts_3_distinct_clean_20(&counts, req, q_anc, r_anc, q_win, r_win)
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

#[inline(never)]
fn has_small_shift_support_3bit(q_slice: &[u8], r_slice: &[u8]) -> bool {
    let qn = q_slice.len();
    let rn = r_slice.len();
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

#[inline(never)]
fn has_small_shift_support_rev_3bit(q_slice: &[u8], r_slice: &[u8]) -> bool {
    let qn = q_slice.len();
    let rn = r_slice.len();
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

/// Fast O(1) small-indel pre-screen around a mismatch/divergence offset:
/// returns `true` iff a 1–8 bp insertion or deletion shift yields a high-complexity
/// match improvement (`>= 9/12` or `>= 7/len`, strictly beating unshifted matches by `>= 4`,
/// with `>= 3` distinct nucleotides matched so homopolymer/poly-A/dinucleotide slices never
/// trigger spurious gapped DP calls).
#[inline]
fn has_small_shift_support(q_slice: &[u8], r_slice: &[u8], clean: bool) -> bool {
    let qn = q_slice.len();
    let rn = r_slice.len();
    if qn < 8 || rn < 8 || qn.max(rn) < 9 {
        return false;
    }
    if clean && qn >= 20 && rn >= 20 {
        let q_anc: &[u8; 12] = q_slice[0..12].try_into().unwrap();
        let r_anc: &[u8; 12] = r_slice[0..12].try_into().unwrap();
        let q_win: &[u8; 19] = q_slice[1..20].try_into().unwrap();
        let r_win: &[u8; 19] = r_slice[1..20].try_into().unwrap();
        return check_shifts_clean_20(q_anc, r_anc, q_win, r_win);
    }
    has_small_shift_support_3bit(q_slice, r_slice)
}

/// Backward counterpart of `has_small_shift_support`: when both slices are clean (`A/C/G/T`)
/// and have `>= 20` bases, exploits order-invariance to compare forward slices directly
/// without byte reversal; falls back to big-endian 3-bit packing otherwise.
#[inline]
fn has_small_shift_support_rev(q_slice: &[u8], r_slice: &[u8], clean: bool) -> bool {
    let qn = q_slice.len();
    let rn = r_slice.len();
    if qn < 8 || rn < 8 || qn.max(rn) < 9 {
        return false;
    }
    if clean && qn >= 20 && rn >= 20 {
        let q_anc: &[u8; 12] = q_slice[qn - 12..qn].try_into().unwrap();
        let r_anc: &[u8; 12] = r_slice[rn - 12..rn].try_into().unwrap();
        let q_win: &[u8; 19] = q_slice[qn - 20..qn - 1].try_into().unwrap();
        let r_win: &[u8; 19] = r_slice[rn - 20..rn - 1].try_into().unwrap();
        return check_shifts_clean_20(q_anc, r_anc, q_win, r_win);
    }
    has_small_shift_support_rev_3bit(q_slice, r_slice)
}

struct UngappedScanOut {
    score: i32,
    best_score: i32,
    best_len: usize,
    matches: u32,
    mismatches: u32,
    best_m: u32,
    best_mm: u32,
    max_consec_mm: u32,
    first_mm_pos: Option<usize>,
    first_non_match: Option<usize>,
    stopped_early: bool,
}

#[cold]
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn scan_ungapped_fallback_fwd(
    q_slice: &[u8],
    r_slice: &[u8],
    max_n: usize,
    ungapped_loss_prune: bool,
    min_branch: i32,
    cfg: &AlignConfig,
) -> UngappedScanOut {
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
            if ungapped_loss_prune
                && score + ((q_slice.len() - 1 - i) as i32) * cfg.match_score < min_branch
            {
                stopped_early = true;
                break;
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
            if score < best_score - 36
                || (ungapped_loss_prune
                    && score + ((q_slice.len() - 1 - i) as i32) * cfg.match_score < min_branch)
            {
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

    UngappedScanOut {
        score,
        best_score,
        best_len,
        matches,
        mismatches,
        best_m,
        best_mm,
        max_consec_mm,
        first_mm_pos,
        first_non_match,
        stopped_early,
    }
}

#[cold]
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn scan_ungapped_fallback_rev(
    q_seg: &[u8],
    r_seg: &[u8],
    max_n: usize,
    r_end: usize,
    ungapped_loss_prune: bool,
    min_branch: i32,
    cfg: &AlignConfig,
) -> UngappedScanOut {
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
            if ungapped_loss_prune && sc + ((r_end - 1 - d) as i32) * cfg.match_score < min_branch {
                stopped_early = true;
                break;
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
            if sc < best_sc - 36
                || (ungapped_loss_prune
                    && sc + ((r_end - 1 - d) as i32) * cfg.match_score < min_branch)
            {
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

    UngappedScanOut {
        score: sc,
        best_score: best_sc,
        best_len: best_l,
        matches: m_cnt,
        mismatches: mm_cnt,
        best_m,
        best_mm,
        max_consec_mm,
        first_mm_pos: first_mm_dist,
        first_non_match: first_non_match_dist,
        stopped_early,
    }
}

/// Score a single segment inside one CSG node (forward direction) using fast ungapped scan
/// with automatic zero-allocation banded Gotoh gapped fallback on genuine small-indel clusters.
///
/// Returns `(peak_prefix, optional_to_boundary)`:
/// When `r_slice.len() <= q_slice.len()` and a SNP 1–3 bp before the exon boundary caused
/// `peak_prefix.ref_used < r_slice.len()` (with boundary score within 12 of peak), `optional_to_boundary`
/// provides the full-to-boundary segment so the caller can evaluate crossing the splice junction!
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn align_node_segment_fwd(
    q_slice: &[u8],
    r_slice: &[u8],
    q_has_n: bool,
    need_counts: bool,
    allow_gapped: bool,
    min_branch: i32,
    cfg: &AlignConfig,
    dp_trace: &mut Vec<u8>,
) -> (SegResult, Option<SegResult>) {
    align_node_segment_fwd_inner(
        q_slice,
        r_slice,
        q_has_n,
        true,
        need_counts,
        allow_gapped,
        min_branch,
        cfg,
        dp_trace,
    )
}

#[allow(clippy::too_many_arguments)]
fn align_node_segment_fwd_inner(
    q_slice: &[u8],
    r_slice: &[u8],
    q_has_n: bool,
    r_may_have_n: bool,
    need_counts: bool,
    allow_gapped: bool,
    min_branch: i32,
    cfg: &AlignConfig,
    dp_trace: &mut Vec<u8>,
) -> (SegResult, Option<SegResult>) {
    let max_n = q_slice.len().min(r_slice.len());
    let match_sc = cfg.match_score;
    let mm_pen = cfg.mismatch_penalty;

    // Single-pass 8-byte SWAR scan when `!q_has_n`: returns immediately on exact match, or jumps
    // straight to the first mismatch without discarding the scanned prefix.
    let mut first_mm_fast: Option<usize> = None;
    if !q_has_n && max_n > 0 {
        let fm = first_mismatch_fwd(&q_slice[..max_n], &r_slice[..max_n]);
        if fm == max_n {
            let m = max_n as u32;
            return (
                SegResult {
                    score: (max_n as i32) * match_sc,
                    ref_used: m,
                    read_used: m,
                    matches: m,
                    mismatches: 0,
                    indels: 0,
                },
                None,
            );
        }
        first_mm_fast = Some(fm);
    }
    let gapped_drop = cfg.gap_open.max(-37);
    let max_q_score = (q_slice.len() as i32) * match_sc;
    let gapped_possible = cfg.enable_gapped
        && allow_gapped
        && q_slice.len() >= 10
        && r_slice.len() >= 10
        && (min_branch <= 0 || max_q_score + gapped_drop >= min_branch);
    let ungapped_loss_prune = !gapped_possible && min_branch > 0;

    let out = if let Some(fm) = first_mm_fast.filter(|_| !r_may_have_n && match_sc >= 0 && mm_pen < 0)
    {
        let mut score = (fm as i32) * match_sc;
        let mut best_score = score;
        let mut xdrop_floor = score - 36;
        let mut best_len = fm;
        let mut best_mm: u32 = 0;

        score += mm_pen;
        let mut mismatches: u32 = 1;
        let mut consec_mm: u32 = 1;
        let mut max_consec_mm: u32 = 1;
        let mut stopped_early = false;

        let mm_drop = match_sc - mm_pen;
        let max_loss = if ungapped_loss_prune {
            max_q_score - min_branch
        } else {
            i32::MAX
        };
        let mut loss = mm_drop;

        if score < xdrop_floor || (ungapped_loss_prune && loss > max_loss) {
            stopped_early = true;
        } else if ungapped_loss_prune {
            let start = fm + 1;
            for (off, (&qb, &rb)) in q_slice[start..max_n]
                .iter()
                .zip(&r_slice[start..max_n])
                .enumerate()
            {
                let eq = qb == rb;
                score += if eq { match_sc } else { mm_pen };
                mismatches += (!eq) as u32;
                loss += if eq { 0 } else { mm_drop };
                consec_mm = if eq { 0 } else { consec_mm + 1 };
                max_consec_mm = max_consec_mm.max(consec_mm);
                if score >= best_score {
                    best_score = score;
                    xdrop_floor = score - 36;
                    best_len = start + off + 1;
                    best_mm = mismatches;
                }
                if score < xdrop_floor || loss > max_loss {
                    stopped_early = true;
                    break;
                }
            }
        } else {
            const HI_BITS: u64 = 0x8080_8080_8080_8080;
            const MASK_7F: u64 = 0x7F7F_7F7F_7F7F_7F7F;

            let mut pos = fm + 1;
            let q_chunks = q_slice[pos..max_n].chunks_exact(8);
            let q_rem = q_chunks.remainder();
            let r_chunks = r_slice[pos..max_n].chunks_exact(8);
            let r_rem = r_chunks.remainder();
            let eight_match = 8 * match_sc;

            'chunks: for (qc, rc) in q_chunks.zip(r_chunks) {
                let qw = u64::from_le_bytes(qc.try_into().unwrap());
                let rw = u64::from_le_bytes(rc.try_into().unwrap());
                let diff = qw ^ rw;
                if diff == 0 {
                    score += eight_match;
                    consec_mm = 0;
                    pos += 8;
                    if score >= best_score {
                        best_score = score;
                        xdrop_floor = score - 36;
                        best_len = pos;
                        best_mm = mismatches;
                    }
                    continue;
                }
                let nonzero = (((diff & MASK_7F) + MASK_7F) | diff) & HI_BITS;
                let k_mm = nonzero.count_ones() as i32;
                let k_m = 8 - k_mm;
                let lead_m = (nonzero.trailing_zeros() >> 3) as i32;
                let lead_peak = if lead_m > 0 {
                    score + lead_m * match_sc
                } else {
                    i32::MIN
                };
                let max_bound = lead_peak.max(score + mm_pen + k_m * match_sc);
                if max_bound < best_score {
                    let score_end = score + eight_match - k_mm * mm_drop;
                    if score_end < xdrop_floor {
                        stopped_early = true;
                        break 'chunks;
                    }
                    if score + k_mm * mm_pen >= xdrop_floor && mismatches + (k_mm as u32) >= 3 {
                        score = score_end;
                        mismatches += k_mm as u32;
                        pos += 8;
                        continue;
                    }
                }
                let mut d = diff;
                for k in 0..8 {
                    let eq = (d & 0xFF) == 0;
                    d >>= 8;
                    score += if eq { match_sc } else { mm_pen };
                    mismatches += (!eq) as u32;
                    consec_mm = if eq { 0 } else { consec_mm + 1 };
                    max_consec_mm = max_consec_mm.max(consec_mm);
                    if score >= best_score {
                        best_score = score;
                        xdrop_floor = score - 36;
                        best_len = pos + k + 1;
                        best_mm = mismatches;
                    }
                    if score < xdrop_floor {
                        stopped_early = true;
                        break 'chunks;
                    }
                }
                pos += 8;
            }
            if !stopped_early {
                for (k, (&qb, &rb)) in q_rem.iter().zip(r_rem.iter()).enumerate() {
                    let eq = qb == rb;
                    score += if eq { match_sc } else { mm_pen };
                    mismatches += (!eq) as u32;
                    consec_mm = if eq { 0 } else { consec_mm + 1 };
                    max_consec_mm = max_consec_mm.max(consec_mm);
                    if score >= best_score {
                        best_score = score;
                        xdrop_floor = score - 36;
                        best_len = pos + k + 1;
                        best_mm = mismatches;
                    }
                    if score < xdrop_floor {
                        stopped_early = true;
                        break;
                    }
                }
            }
        }
        UngappedScanOut {
            score,
            best_score,
            best_len,
            matches: if stopped_early {
                0
            } else {
                (max_n as u32) - mismatches
            },
            mismatches,
            best_m: (best_len as u32) - best_mm,
            best_mm,
            max_consec_mm,
            first_mm_pos: Some(fm),
            first_non_match: Some(fm),
            stopped_early,
        }
    } else {
        scan_ungapped_fallback_fwd(q_slice, r_slice, max_n, ungapped_loss_prune, min_branch, cfg)
    };
    let UngappedScanOut {
        score,
        best_score,
        best_len,
        matches,
        mismatches,
        best_m,
        best_mm,
        max_consec_mm,
        first_mm_pos,
        first_non_match,
        stopped_early,
    } = out;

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
    let needs_gapped = gapped_possible
        && ((!reached_end && to_boundary.is_none()) || max_consec_mm >= 2 || mismatches >= 3);

    if needs_gapped {
        let div = if !reached_end {
            best_len
        } else {
            first_mm_pos.unwrap_or(0)
        };
        if has_small_shift_support(&q_slice[div..], &r_slice[div..], !q_has_n && !r_may_have_n) {
            // Skip exact-matching prefix (minus 4 bp margin) so Gotoh DP only runs around the indel!
            let prefix = first_non_match.unwrap_or(max_n).min(div).saturating_sub(4);
            let pref_score = (prefix as i32) * cfg.match_score;
            let q_sub = &q_slice[prefix..];
            let r_sub = &r_slice[prefix..];
            let ungapped_peak = peak.score - pref_score;
            let (min_beat, min_branch_rem) = if min_branch > 0 {
                let min_needed = min_branch - pref_score;
                if r_sub.len() > q_sub.len() + BANDED_HALF_BAND {
                    (ungapped_peak.max(min_needed - 1), 0)
                } else {
                    let ungapped_max_branch = if (peak.ref_used as usize) == r_slice.len() {
                        peak.score
                            + ((q_slice.len() - peak.read_used as usize) as i32) * cfg.match_score
                    } else if let Some(tb) = to_boundary {
                        tb.score
                            + ((q_slice.len() - tb.read_used as usize) as i32) * cfg.match_score
                    } else {
                        peak.score
                    };
                    if ungapped_max_branch < min_branch && min_needed > 0 {
                        (ungapped_peak, min_needed)
                    } else {
                        (ungapped_peak, 0)
                    }
                }
            } else {
                (ungapped_peak, 0)
            };
            let g_opt = if need_counts {
                banded_gapped_prefix_impl::<true, false>(
                    q_sub,
                    r_sub,
                    q_has_n,
                    r_may_have_n,
                    cfg,
                    min_beat,
                    min_branch_rem,
                    dp_trace,
                )
            } else {
                banded_gapped_prefix_impl::<false, false>(
                    q_sub,
                    r_sub,
                    q_has_n,
                    r_may_have_n,
                    cfg,
                    min_beat,
                    min_branch_rem,
                    dp_trace,
                )
            };
            if let Some(mut g) = g_opt {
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

const BANDED_HALF_BAND: usize = 12;
const BANDED_BW: usize = 2 * BANDED_HALF_BAND + 1; // 25
const BANDED_NEG_INF_I32: i32 = -1_000_000_000;
const BANDED_NEG_INF_I16: i16 = -24_000;
const BANDED_X_DROP: i32 = 24;

/// Returns `true` iff every Suzuki-Kasahara difference-encoded DP quantity (`u`, `v`, `e`, `f`,
/// `z`, gap-extend deltas, and per-row relative scores `H(i, j) - H(i, j_0(i))` across the
/// 25-cell band) is provably bounded within `[-127, +127]` with strict separation from the
/// `-128` dead-cell sentinel (`-64` threshold), and `gap_extend >= gap_open`.
fn banded_fits_i8_diff(qlen: usize, rlen: usize, cfg: &AlignConfig) -> bool {
    if cfg.match_score < 0
        || cfg.mismatch_penalty > 0
        || cfg.ambig_score > 0
        || cfg.gap_open > 0
        || cfg.gap_extend > 0
        || cfg.gap_extend < cfg.gap_open
    {
        return false;
    }
    let m = cfg.match_score;
    let s_neg = (-cfg.mismatch_penalty).max(-cfg.ambig_score);
    let o = -cfg.gap_open;
    let e = -cfg.gap_extend;
    qlen <= 240
        && rlen <= 240
        && s_neg <= 63
        && o <= 63
        && 2 * o <= 126
        && o - e + s_neg.max(o) <= 126
        && 24 * m + o + 23 * e <= 127
}

/// Returns `true` iff every DP score and affine prefix-max intermediate is provably bounded
/// within `[-10_000, +10_000]` (leaving >6,000 headroom above `i16::MIN` below `BANDED_NEG_INF_I16`)
/// and `gap_extend >= gap_open` so the horizontal `E` recurrence decouples from `H`.
fn banded_fits_i16(qlen: usize, rlen: usize, cfg: &AlignConfig) -> bool {
    if cfg.match_score < 0
        || cfg.mismatch_penalty > 0
        || cfg.ambig_score > 0
        || cfg.gap_open > 0
        || cfg.gap_extend > 0
        || cfg.gap_extend < cfg.gap_open
    {
        return false;
    }
    let max_mag = cfg
        .match_score
        .max(-cfg.mismatch_penalty)
        .max(-cfg.ambig_score)
        .max(-cfg.gap_open)
        .max(-cfg.gap_extend);
    max_mag <= 250
        && qlen <= 240
        && rlen <= 240
        && ((qlen + rlen + 32) as i64) * (max_mag as i64) <= 10_000
}

fn banded_gapped_traceback<const REV: bool>(
    q_slice: &[u8],
    r_active: &[u8],
    dp_trace: &[u8],
    best_score: i32,
    best_i: usize,
    best_j: usize,
) -> SegResult {
    let qlen = q_slice.len();
    let rlen = r_active.len();
    let mut matches: u32 = 0;
    let mut mismatches: u32 = 0;
    let mut indels: u32 = 0;
    let mut ci = best_i;
    let mut cj = best_j;
    let mut state = 0u8; // 0 = H, 1 = E, 2 = F

    while ci > 0 || cj > 0 {
        let off = (cj + BANDED_HALF_BAND) - ci;
        let tb = dp_trace[ci * BANDED_BW + off];
        if state == 0 {
            let h_src = tb & 3;
            if h_src == 0 {
                let qb = if REV {
                    q_slice[qlen - ci]
                } else {
                    q_slice[ci - 1]
                };
                let rb = if REV {
                    r_active[rlen - cj]
                } else {
                    r_active[cj - 1]
                };
                if qb == b'N' || rb == b'N' {
                    // Ambiguous 'N' bases are neither matches nor mismatches (matching ungapped scans)
                } else if qb == rb {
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

    SegResult {
        score: best_score,
        ref_used: best_j as u32,
        read_used: best_i as u32,
        matches,
        mismatches,
        indels,
    }
}

/// General `i32` in-place fallback for arbitrary scoring configs (e.g. `gap_extend < gap_open`
/// or large scores/lengths exceeding `banded_fits_i16`).
fn banded_gapped_prefix_i32<const NEED_COUNTS: bool, const REV: bool>(
    q_slice: &[u8],
    r_slice: &[u8],
    cfg: &AlignConfig,
    min_beat: i32,
    min_branch_rem: i32,
    dp_trace: &mut Vec<u8>,
) -> Option<SegResult> {
    let qlen = q_slice.len();
    let r_full_len = r_slice.len();
    let rlen = r_full_len.min(qlen + BANDED_HALF_BAND);
    if qlen == 0 || rlen == 0 {
        return None;
    }
    let r_active = if REV {
        &r_slice[r_full_len - rlen..]
    } else {
        &r_slice[..rlen]
    };

    let match_sc = cfg.match_score;
    let mm_pen = cfg.mismatch_penalty;
    let ambig_sc = cfg.ambig_score;
    let gap_open = cfg.gap_open;
    let gap_ext = cfg.gap_extend;
    let std_bounds = has_standard_score_bounds(cfg);

    if NEED_COUNTS {
        let needed = (qlen + 1) * BANDED_BW;
        if dp_trace.len() < needed {
            dp_trace.resize(needed, 0);
        }
    }

    let mut h = [BANDED_NEG_INF_I32; BANDED_BW + 1];
    let mut f = [BANDED_NEG_INF_I32; BANDED_BW + 1];

    h[BANDED_HALF_BAND] = 0;
    if NEED_COUNTS {
        dp_trace[BANDED_HALF_BAND] = 0;
    }
    let j0_hi = rlen.min(BANDED_HALF_BAND);
    for j in 1..=j0_hi {
        let sc = gap_open + ((j - 1) as i32) * gap_ext;
        let off = BANDED_HALF_BAND + j;
        h[off] = sc;
        if NEED_COUNTS {
            dp_trace[off] = 1 | if j > 1 { 4 } else { 0 };
        }
    }

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;
    let mut tb_row = [0u8; BANDED_BW];

    for i in 1..=qlen {
        let qb = if REV {
            q_slice[qlen - i]
        } else {
            q_slice[i - 1]
        };
        let j_lo = i.saturating_sub(BANDED_HALF_BAND);
        let j_hi = (i + BANDED_HALF_BAND).min(rlen);
        if j_lo > j_hi {
            break;
        }
        let off_lo = (j_lo + BANDED_HALF_BAND) - i;
        let off_hi = (j_hi + BANDED_HALF_BAND) - i;
        let row_off = i * BANDED_BW;

        let mut row_max = BANDED_NEG_INF_I32;
        let (start_off, start_j, mut prev_h_row, mut prev_e_row, first_has_left) = if j_lo == 0 {
            let f0 = gap_open + ((i - 1) as i32) * gap_ext;
            h[off_lo] = f0;
            f[off_lo] = f0;
            row_max = f0;
            if NEED_COUNTS {
                dp_trace[row_off + off_lo] = 2 | if i > 1 { 8 } else { 0 };
            }
            (off_lo + 1, 1usize, f0, BANDED_NEG_INF_I32, true)
        } else {
            (off_lo, j_lo, BANDED_NEG_INF_I32, BANDED_NEG_INF_I32, false)
        };

        if start_off <= off_hi {
            let len = off_hi + 1 - start_off;
            if qb == b'N' {
                for off in start_off..=off_hi {
                    let diag = h[off] + ambig_sc;
                    let open_f = h[off + 1] + gap_open;
                    let ext_f = f[off + 1] + gap_ext;
                    let f_is_ext = ext_f >= open_f;
                    let f_sc = ext_f.max(open_f);
                    f[off] = f_sc;
                    let df_is_f = f_sc > diag;
                    h[off] = diag.max(f_sc);
                    if NEED_COUNTS {
                        tb_row[off] = (if df_is_f { 2u8 } else { 0u8 })
                            | (if f_is_ext { 8u8 } else { 0u8 });
                    }
                }
            } else {
                for k in 0..len {
                    let off = start_off + k;
                    let rb = if REV {
                        r_active[rlen - (start_j + k)]
                    } else {
                        r_active[start_j - 1 + k]
                    };
                    let mut sub = if rb == qb { match_sc } else { mm_pen };
                    if rb == b'N' {
                        sub = ambig_sc;
                    }
                    let diag = h[off] + sub;
                    let open_f = h[off + 1] + gap_open;
                    let ext_f = f[off + 1] + gap_ext;
                    let f_is_ext = ext_f >= open_f;
                    let f_sc = ext_f.max(open_f);
                    f[off] = f_sc;
                    let df_is_f = f_sc > diag;
                    h[off] = diag.max(f_sc);
                    if NEED_COUNTS {
                        tb_row[off] = (if df_is_f { 2u8 } else { 0u8 })
                            | (if f_is_ext { 8u8 } else { 0u8 });
                    }
                }
            }
            if off_hi == BANDED_BW - 1 {
                f[BANDED_BW - 1] = BANDED_NEG_INF_I32;
                if NEED_COUNTS {
                    tb_row[BANDED_BW - 1] &= !8u8;
                }
            }

            let mut pos_max = BANDED_NEG_INF_I32;
            let e_start = if !first_has_left {
                let df0 = h[start_off];
                prev_h_row = df0;
                prev_e_row = BANDED_NEG_INF_I32;
                pos_max = df0;
                if NEED_COUNTS {
                    dp_trace[row_off + start_off] = tb_row[start_off];
                }
                start_off + 1
            } else {
                start_off
            };

            if NEED_COUNTS {
                let trace_row = &mut dp_trace[row_off..row_off + BANDED_BW];
                for off in e_start..=off_hi {
                    let open_e = prev_h_row + gap_open;
                    let ext_e = prev_e_row + gap_ext;
                    let e_is_ext = ext_e >= open_e;
                    let e_sc = ext_e.max(open_e);
                    let df_sc = h[off];
                    let tb0 = tb_row[off];
                    let e_wins = (e_sc > df_sc) | ((e_sc == df_sc) & ((tb0 & 2) != 0));
                    let h_sc = df_sc.max(e_sc);
                    h[off] = h_sc;
                    trace_row[off] = (if e_wins { 1u8 } else { tb0 & 2 })
                        | (if e_is_ext { 4u8 } else { 0u8 })
                        | (tb0 & 8);
                    prev_h_row = h_sc;
                    prev_e_row = e_sc;
                    pos_max = pos_max.max(h_sc);
                }
            } else {
                for hv in h.iter_mut().take(off_hi + 1).skip(e_start) {
                    let open_e = prev_h_row + gap_open;
                    let ext_e = prev_e_row + gap_ext;
                    let e_sc = ext_e.max(open_e);
                    let h_sc = (*hv).max(e_sc);
                    *hv = h_sc;
                    prev_h_row = h_sc;
                    prev_e_row = e_sc;
                    pos_max = pos_max.max(h_sc);
                }
            }

            row_max = row_max.max(pos_max);
            if pos_max > best_score {
                best_score = pos_max;
                best_i = i;
                for (off, &hv) in h.iter().enumerate().take(off_hi + 1).skip(start_off) {
                    if hv == pos_max {
                        best_j = off + i - BANDED_HALF_BAND;
                        break;
                    }
                }
            }
        }

        let rem_max = ((qlen - i) as i32) * match_sc;
        if row_max < best_score - BANDED_X_DROP
            || (std_bounds && best_score <= min_beat && row_max + rem_max <= min_beat)
        {
            break;
        }
        if std_bounds && min_branch_rem > 0 && row_max + rem_max < min_branch_rem {
            let best_pot = if best_j == r_full_len {
                best_score + ((qlen - best_i) as i32) * match_sc
            } else {
                best_score
            };
            if best_pot < min_branch_rem {
                return None;
            }
        }
    }

    if best_score <= min_beat || best_i == 0 || best_j == 0 {
        return None;
    }
    if std_bounds && min_branch_rem > 0 {
        let best_pot = if best_j == r_full_len {
            best_score + ((qlen - best_i) as i32) * match_sc
        } else {
            best_score
        };
        if best_pot < min_branch_rem {
            return None;
        }
    }
    if !NEED_COUNTS {
        return Some(SegResult {
            score: best_score,
            ref_used: best_j as u32,
            read_used: best_i as u32,
            matches: 0,
            mismatches: 0,
            indels: 0,
        });
    }
    Some(banded_gapped_traceback::<REV>(
        q_slice, r_active, dp_trace, best_score, best_i, best_j,
    ))
}

/// Zero-allocation stack-banded Gotoh affine-gap X-drop prefix aligner (`HALF_BAND = 12`,
/// band width `25`, X-drop `24`). Uses the exact `open + (len - 1) * extend` affine gap penalty.
/// Runs traceback ONLY when `NEED_COUNTS` is true AND `best_score > min_beat`.
#[cfg(test)]
fn banded_gapped_prefix<const NEED_COUNTS: bool>(
    q_slice: &[u8],
    r_slice: &[u8],
    cfg: &AlignConfig,
    min_beat: i32,
    min_branch_rem: i32,
    dp_trace: &mut Vec<u8>,
) -> Option<SegResult> {
    banded_gapped_prefix_impl::<NEED_COUNTS, false>(
        q_slice,
        r_slice,
        true,
        true,
        cfg,
        min_beat,
        min_branch_rem,
        dp_trace,
    )
}

#[allow(clippy::too_many_arguments)]
fn banded_gapped_prefix_impl<const NEED_COUNTS: bool, const REV: bool>(
    q_slice: &[u8],
    r_slice: &[u8],
    q_may_have_n: bool,
    r_may_have_n: bool,
    cfg: &AlignConfig,
    min_beat: i32,
    min_branch_rem: i32,
    dp_trace: &mut Vec<u8>,
) -> Option<SegResult> {
    let qlen = q_slice.len();
    let r_full_len = r_slice.len();
    let rlen = r_full_len.min(qlen + BANDED_HALF_BAND);
    if qlen == 0 || rlen == 0 {
        return None;
    }
    let fits_i8 = banded_fits_i8_diff(qlen, rlen, cfg);
    if !fits_i8 && !banded_fits_i16(qlen, rlen, cfg) {
        return banded_gapped_prefix_i32::<NEED_COUNTS, REV>(
            q_slice,
            r_slice,
            cfg,
            min_beat,
            min_branch_rem,
            dp_trace,
        );
    }

    let r_active = if REV {
        &r_slice[r_full_len - rlen..]
    } else {
        &r_slice[..rlen]
    };

    let has_n = (q_may_have_n && q_slice.contains(&b'N'))
        || (r_may_have_n && r_active.contains(&b'N'));
    if fits_i8 {
        if !has_n {
            banded_gapped_prefix_i8_diff::<NEED_COUNTS, false, REV>(
                q_slice,
                r_active,
                r_full_len,
                cfg,
                min_beat,
                min_branch_rem,
                dp_trace,
            )
        } else {
            banded_gapped_prefix_i8_diff::<NEED_COUNTS, true, REV>(
                q_slice,
                r_active,
                r_full_len,
                cfg,
                min_beat,
                min_branch_rem,
                dp_trace,
            )
        }
    } else if !has_n {
        banded_gapped_prefix_i16::<NEED_COUNTS, false, REV>(
            q_slice,
            r_active,
            r_full_len,
            cfg,
            min_beat,
            min_branch_rem,
            dp_trace,
        )
    } else {
        banded_gapped_prefix_i16::<NEED_COUNTS, true, REV>(
            q_slice,
            r_active,
            r_full_len,
            cfg,
            min_beat,
            min_branch_rem,
            dp_trace,
        )
    }
}

#[inline]
fn copy_reversed(dst: &mut [u8], src: &[u8]) {
    let n = src.len();
    debug_assert_eq!(dst.len(), n);
    let mut i = 0usize;
    while i + 16 <= n {
        let chunk: [u8; 16] = src[n - i - 16..n - i].try_into().unwrap();
        let rev = u128::from_ne_bytes(chunk).swap_bytes().to_ne_bytes();
        dst[i..i + 16].copy_from_slice(&rev);
        i += 16;
    }
    while i + 8 <= n {
        let chunk: [u8; 8] = src[n - i - 8..n - i].try_into().unwrap();
        let rev = u64::from_ne_bytes(chunk).swap_bytes().to_ne_bytes();
        dst[i..i + 8].copy_from_slice(&rev);
        i += 8;
    }
    while i < n {
        dst[i] = src[n - 1 - i];
        i += 1;
    }
}

#[inline]
fn rotate_left_1_i8x16(a: [i8; 16]) -> [i8; 16] {
    let mut out = [0i8; 16];
    out[..15].copy_from_slice(&a[1..16]);
    out[15] = a[0];
    out
}

#[inline]
fn rotate_right_1_i8x16(a: [i8; 16]) -> [i8; 16] {
    let mut out = [0i8; 16];
    out[0] = a[15];
    out[1..16].copy_from_slice(&a[..15]);
    out
}

#[inline]
fn rotate_left_1_u8x16(a: [u8; 16]) -> [u8; 16] {
    let mut out = [0u8; 16];
    out[..15].copy_from_slice(&a[1..16]);
    out[15] = a[0];
    out
}

/// Single-pass Suzuki-Kasahara 16-lane `i8` difference-encoded anti-diagonal (`t = i + j`)
/// banded Gotoh DP. All 12 odd / 13 even active lanes fit in one 128-bit `[i8; 16]` vector per
/// state (`u`, `v`, `e`, `f`, `rh`, `rm`, `ro_off`), eliminating `u8 -> i16` widening,
/// `i16 -> u8` traceback narrowing, and register spills while preserving exact `row_max` /
/// smallest-`j` tie-breaking, X-drop, `min_beat`/`min_branch_rem`, and traceback parity with
/// `banded_gapped_prefix_i32`.
#[allow(clippy::too_many_arguments)]
fn banded_gapped_prefix_i8_diff<const NEED_COUNTS: bool, const HAS_N: bool, const REV: bool>(
    q_slice: &[u8],
    r_active: &[u8],
    r_full_len: usize,
    cfg: &AlignConfig,
    min_beat: i32,
    min_branch_rem: i32,
    dp_trace: &mut Vec<u8>,
) -> Option<SegResult> {
    const SCRATCH_BYTES: usize = 576;
    const NEG_I8: i8 = i8::MIN; // -128
    const ZERO_I8: [i8; 16] = [0i8; 16];
    const ZERO_U8: [u8; 16] = [0u8; 16];
    const NEG_VEC: [i8; 16] = [NEG_I8; 16];
    const OFF_ODD: [u8; 16] = [23, 21, 19, 17, 15, 13, 11, 9, 7, 5, 3, 1, 0, 0, 0, 0];
    const OFF_EVEN: [u8; 16] = [24, 22, 20, 18, 16, 14, 12, 10, 8, 6, 4, 2, 0, 0, 0, 0];
    const ODD_ALIVE_MASK: [i8; 16] = [-1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, 0, 0, 0, 0];
    const EVEN_ALIVE_MASK: [i8; 16] = [
        -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, 0, 0, 0,
    ];
    // Lane 12 on even anti-diagonals is `off = 0` (`j = j_0(i)`), where `v` is undefined and
    // `rh[12]` must remain `0` (anchored to `h_base_ring[i & 15]`).
    const EVEN_V_MASK: [i8; 16] = [-1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, 0, 0, 0, 0];

    let qlen = q_slice.len();
    let rlen = r_active.len();
    let match_sc = cfg.match_score as i8;
    let mm_pen = cfg.mismatch_penalty as i8;
    let ambig_sc = cfg.ambig_score as i8;
    let gap_open = cfg.gap_open as i8;
    let gap_ext = cfg.gap_extend as i8;
    let d_oe = gap_open - gap_ext; // <= 0; max(e_diff, d_oe) + gap_ext == max(e_diff + gap_ext, gap_open)

    let max_i = qlen.min(rlen + BANDED_HALF_BAND);
    let max_m_dp = max_i + 5;
    let needed = if NEED_COUNTS {
        SCRATCH_BYTES + (2 * max_m_dp + 3) * 16
    } else {
        SCRATCH_BYTES
    };
    if dp_trace.len() < needed {
        dp_trace.resize(needed, 0);
    }

    let (qr_scratch, trace_buf) = dp_trace.split_at_mut(SCRATCH_BYTES);
    let (q_buf, r_buf) = qr_scratch.split_at_mut(288);

    // Prepare padded contiguous `(q_buf, r_buf)` windows with 4 distinct negative sentinels so
    // cell liveness (`q != 0xFC && r != 0xFD`) is determined purely from `(q, r)` off the DP
    // critical path (zero dependency on `z`):
    // - `q_buf`: `0xFC` for `i < 0` and `i > qlen` (dead), `0xFF` for `i == 0` (top row),
    //   bases for `1 <= i <= qlen`.
    // - `r_buf`: `0xFD` for `j > rlen` (`0..28`) and `j < 0` (dead), `0xFE` for `j == 0`
    //   (left column), bases for `1 <= j <= rlen`.
    q_buf[..5].fill(0xFC);
    q_buf[5] = 0xFF;
    if !REV {
        q_buf[6..6 + qlen].copy_from_slice(q_slice);
    } else {
        copy_reversed(&mut q_buf[6..6 + qlen], q_slice);
    }
    q_buf[6 + qlen..6 + qlen + 20].fill(0xFC);

    r_buf[..28].fill(0xFD);
    if !REV {
        copy_reversed(&mut r_buf[28..28 + rlen], r_active);
    } else {
        r_buf[28..28 + rlen].copy_from_slice(r_active);
    }
    r_buf[28 + rlen] = 0xFE;
    r_buf[28 + rlen + 1..28 + rlen + 20].fill(0xFD);

    if NEED_COUNTS {
        trace_buf[6] = 0;
    }

    // Ring buffer holding `H(i, j_0(i))` for each active row `i` in the 13-lane sliding window.
    // Rows `i = 1..=12` start at `j_0(i) = 0` with `H(i, 0) = gap_open + (i - 1) * gap_ext`.
    let mut h_base_ring = [0i32; 16];
    let mut hb = cfg.gap_open;
    for slot in &mut h_base_ring[1..=12] {
        *slot = hb;
        hb += cfg.gap_extend;
    }
    let mut h_diag = h_base_ring[12]; // H(12, 0), advanced along diagonal `j = i - 12` for `m >= 6`.

    let mut u = ZERO_I8;
    let mut v = ZERO_I8;
    let mut e = NEG_VEC;
    let mut f = NEG_VEC;
    e[6] = gap_open;
    f[6] = gap_open;

    let mut rh = ZERO_I8;
    let mut rm = NEG_VEC;
    let mut ro_off = ZERO_U8;

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    let mut dummy_slot = [0u8; 32];
    let mut trace_pairs = if NEED_COUNTS {
        trace_buf[16..16 + (max_m_dp + 1) * 32].chunks_exact_mut(32)
    } else {
        [].chunks_exact_mut(32)
    };
    let mut q_windows = q_buf[..max_m_dp + 16].windows(16);
    let r_start = rlen + 21 - max_m_dp;
    let mut r_windows = r_buf[r_start..rlen + 38].windows(17).rev();

    for m in 0..=max_m_dp {
        let q: &[u8; 16] = q_windows.next().unwrap().try_into().unwrap();
        let r17: &[u8; 17] = r_windows.next().unwrap().try_into().unwrap();
        let ro_b: &[u8; 16] = r17[1..17].try_into().unwrap();
        let re_b: &[u8; 16] = r17[0..16].try_into().unwrap();
        let tb_slot: &mut [u8; 32] = if NEED_COUNTS {
            trace_pairs.next().unwrap().try_into().unwrap()
        } else {
            &mut dummy_slot
        };

        let mut q_neg = [0i8; 16];
        let mut q_live = [0i8; 16];
        for k in 0..16 {
            let qb = q[k];
            q_neg[k] = (qb as i8) >> 7;
            q_live[k] = -((qb != 0xFC) as i8);
        }

        // Step A: Odd anti-diagonal `t = 2m + 1` (12 active lanes: `0..12`).
        // Pure 1-byte lane rotates compile to single `ext.16b` / `palignr` instructions; inactive
        // lanes `12..16` are unconditionally reset by `ODD_ALIVE_MASK`.
        let u_left = rotate_left_1_i8x16(u);
        let e_left = rotate_left_1_i8x16(e);
        let rh_in = rotate_left_1_i8x16(rh);
        let rm_in = rotate_left_1_i8x16(rm);
        let ro_in = rotate_left_1_u8x16(ro_off);
        let mut tbo = [0u8; 16];
        for k in 0..16 {
            let qb = q[k];
            let rb = ro_b[k];
            let r_neg = (rb as i8) >> 7;
            let r_live = -((rb != 0xFD) as i8);
            let alive = q_live[k] & r_live & ODD_ALIVE_MASK[k];
            let alive_u = !q_neg[k] & r_live & ODD_ALIVE_MASK[k];
            let alive_v = q_live[k] & !r_neg & ODD_ALIVE_MASK[k];
            let oob = (q_neg[k] | r_neg) != 0;
            let mut s = if qb == rb { match_sc } else { mm_pen };
            if HAS_N && (qb == b'N' || rb == b'N') {
                s = ambig_sc;
            }
            let d = if oob { NEG_I8 } else { s };
            let f_val = f[k].wrapping_add(v[k]);
            let e_val = e_left[k].wrapping_add(u_left[k]);
            let df = d.max(f_val);
            let z = df.max(e_val);
            let e_diff = e_val.saturating_sub(z);
            let f_diff = f_val.saturating_sub(z);
            let new_e = e_diff.max(d_oe).wrapping_add(gap_ext);
            let new_f = f_diff.max(d_oe).wrapping_add(gap_ext);
            let new_u = z.wrapping_sub(v[k]);
            let new_v = z.wrapping_sub(u_left[k]);
            if NEED_COUNTS {
                let mf = -((f_val > d) as i8);
                let ew = -((e_val > df.wrapping_add(mf)) as i8);
                let h_src = if ew != 0 { 1i8 } else { mf & 2 };
                let b4 = (-((e_diff >= d_oe) as i8)) & 4;
                let b8 = (-((f_diff >= d_oe) as i8)) & 8;
                tbo[k] = (h_src | b4 | b8) as u8;
            }
            u[k] = new_u & alive_u;
            let vk = new_v & alive_v;
            v[k] = vk;
            e[k] = (new_e & alive) | (NEG_I8 & !alive);
            f[k] = (new_f & alive) | (NEG_I8 & !alive);
            let rhk = rh_in[k].wrapping_add(vk) & ODD_ALIVE_MASK[k];
            rh[k] = rhk;
            let gt = (-((rhk > rm_in[k]) as i8)) & alive;
            let rmk = (rhk & gt) | (rm_in[k] & !gt);
            rm[k] = (rmk & ODD_ALIVE_MASK[k]) | (NEG_I8 & !ODD_ALIVE_MASK[k]);
            let gt_u = gt as u8;
            ro_off[k] = (OFF_ODD[k] & gt_u) | (ro_in[k] & !gt_u);
        }
        if NEED_COUNTS {
            tb_slot[..16].copy_from_slice(&tbo);
        }

        // Step B: Even anti-diagonal `t = 2m + 2` (13 active lanes: `0..13`).
        // Since Step A reset `v[15] = 0` and `f[15] = NEG_I8`, pure right-rotates shift exact
        // boundary fills into lane 0 with single `ext.16b` / `palignr` instructions.
        let v_up = rotate_right_1_i8x16(v);
        let f_up = rotate_right_1_i8x16(f);
        let mut tbe = [0u8; 16];
        let mut z_even = [0i8; 16];
        for k in 0..16 {
            let qb = q[k];
            let rb = re_b[k];
            let r_neg = (rb as i8) >> 7;
            let r_live = -((rb != 0xFD) as i8);
            let alive = q_live[k] & r_live & EVEN_ALIVE_MASK[k];
            let alive_u = !q_neg[k] & r_live & EVEN_ALIVE_MASK[k];
            let alive_v = q_live[k] & !r_neg & EVEN_V_MASK[k];
            let oob = (q_neg[k] | r_neg) != 0;
            let mut s = if qb == rb { match_sc } else { mm_pen };
            if HAS_N && (qb == b'N' || rb == b'N') {
                s = ambig_sc;
            }
            let d = if oob { NEG_I8 } else { s };
            let f_val = f_up[k].wrapping_add(v_up[k]);
            let e_val = e[k].wrapping_add(u[k]);
            let df = d.max(f_val);
            let z = df.max(e_val);
            z_even[k] = z;
            let e_diff = e_val.saturating_sub(z);
            let f_diff = f_val.saturating_sub(z);
            let new_e = e_diff.max(d_oe).wrapping_add(gap_ext);
            let new_f = f_diff.max(d_oe).wrapping_add(gap_ext);
            let new_u = z.wrapping_sub(v_up[k]);
            let new_v = z.wrapping_sub(u[k]);
            if NEED_COUNTS {
                let mf = -((f_val > d) as i8);
                let ew = -((e_val > df.wrapping_add(mf)) as i8);
                let h_src = if ew != 0 { 1i8 } else { mf & 2 };
                let b4 = (-((e_diff >= d_oe) as i8)) & 4;
                let b8 = (-((f_diff >= d_oe) as i8)) & 8;
                tbe[k] = (h_src | b4 | b8) as u8;
            }
            u[k] = new_u & alive_u;
            let vk = new_v & alive_v;
            v[k] = vk;
            e[k] = (new_e & alive) | (NEG_I8 & !alive);
            f[k] = (new_f & alive) | (NEG_I8 & !alive);
            let rhk = rh[k].wrapping_add(vk);
            rh[k] = rhk;
            let gt = (-((rhk > rm[k]) as i8)) & alive;
            rm[k] = (rhk & gt) | (rm[k] & !gt);
            let gt_u = gt as u8;
            ro_off[k] = (OFF_EVEN[k] & gt_u) | (ro_off[k] & !gt_u);
        }
        if NEED_COUNTS {
            tb_slot[16..32].copy_from_slice(&tbe);
        }

        // Advance left-band anchor `H(m + 7, m - 5)` and retire completed row `i = m - 5`.
        if m >= 6 {
            h_diag += z_even[12] as i32;
            h_base_ring[(m + 7) & 15] = h_diag;

            let i = m - 5;
            let row_max = h_base_ring[i & 15] + (rm[0] as i32);
            if row_max > best_score {
                best_score = row_max;
                best_i = i;
                best_j = i + (ro_off[0] as usize) - BANDED_HALF_BAND;
            }
            let rem_max = ((qlen - i) as i32) * cfg.match_score;
            if row_max < best_score - BANDED_X_DROP
                || (best_score <= min_beat && row_max + rem_max <= min_beat)
            {
                break;
            }
            if min_branch_rem > 0 && row_max + rem_max < min_branch_rem {
                let best_pot = if best_j == r_full_len {
                    best_score + ((qlen - best_i) as i32) * cfg.match_score
                } else {
                    best_score
                };
                if best_pot < min_branch_rem {
                    return None;
                }
            }
        }
    }

    if best_score <= min_beat || best_i == 0 || best_j == 0 {
        return None;
    }
    if min_branch_rem > 0 {
        let best_pot = if best_j == r_full_len {
            best_score + ((qlen - best_i) as i32) * cfg.match_score
        } else {
            best_score
        };
        if best_pot < min_branch_rem {
            return None;
        }
    }
    if !NEED_COUNTS {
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
        if state == 0 {
            let t = ci + cj;
            let k = ((ci + BANDED_HALF_BAND) - cj) >> 1;
            let h_src = trace_buf[t * 16 + k] & 3;
            if h_src == 0 {
                let qb = if REV {
                    q_slice[qlen - ci]
                } else {
                    q_slice[ci - 1]
                };
                let rb = if REV {
                    r_active[rlen - cj]
                } else {
                    r_active[cj - 1]
                };
                if HAS_N && (qb == b'N' || rb == b'N') {
                    // Ambiguous 'N' bases are neither matches nor mismatches (matching ungapped scans)
                } else if qb == rb {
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
            let t = ci + cj;
            let k = ((ci + BANDED_HALF_BAND) - cj) >> 1;
            if (trace_buf[t * 16 + k] & 4) == 0 {
                state = 0;
            }
        } else {
            indels += 1;
            ci -= 1;
            let t = ci + cj;
            let k = ((ci + BANDED_HALF_BAND) - cj) >> 1;
            if (trace_buf[t * 16 + k] & 8) == 0 {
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

#[inline]
fn shift_left_1_i16x8(a: [i16; 8], b: [i16; 8]) -> [i16; 8] {
    let mut out = [0i16; 8];
    out[..7].copy_from_slice(&a[1..8]);
    out[7] = b[0];
    out
}

#[inline]
fn shift_right_1_i16x8(a: [i16; 8], b: [i16; 8]) -> [i16; 8] {
    let mut out = [0i16; 8];
    out[0] = a[7];
    out[1..8].copy_from_slice(&b[..7]);
    out
}

/// Single-pass anti-diagonal (`t = i + j`) banded Gotoh DP over 2×8 `i16` SIMD vectors
/// (12 odd / 13 even active lanes, zero horizontal `E` dependency and zero Kogge-Stone prefix-max
/// shuffles). Reuses the leading 576 bytes of `dp_trace` as padded `(q_buf, r_buf)` scratch so
/// there is zero per-call stack zero-initialization; for backward extension (`REV = true`),
/// `r_active` is copied directly in forward order (its reverse-logical orientation) without
/// byte-reversal. Retires completed rows in exact sequential order `i = 1..=max_i` with strict `>`
/// preserving smallest-`j` tie-breaking, exact row-by-row X-drop, and `min_beat`/`min_branch_rem`.
#[allow(clippy::too_many_arguments)]
fn banded_gapped_prefix_i16<const NEED_COUNTS: bool, const HAS_N: bool, const REV: bool>(
    q_slice: &[u8],
    r_active: &[u8],
    r_full_len: usize,
    cfg: &AlignConfig,
    min_beat: i32,
    min_branch_rem: i32,
    dp_trace: &mut Vec<u8>,
) -> Option<SegResult> {
    const SCRATCH_BYTES: usize = 576;
    const NEG_VEC: [i16; 8] = [BANDED_NEG_INF_I16; 8];
    // Diagonal offset `j - i + BANDED_HALF_BAND` is constant in `m` for every lane `k`:
    // odd `j - i + 12 = 23 - 2k`, even `j - i + 12 = 24 - 2k`.
    const OFF_ODD_0: [i16; 8] = [23, 21, 19, 17, 15, 13, 11, 9];
    const OFF_ODD_1: [i16; 8] = [7, 5, 3, 1, 0, 0, 0, 0];
    const OFF_EVEN_0: [i16; 8] = [24, 22, 20, 18, 16, 14, 12, 10];
    const OFF_EVEN_1: [i16; 8] = [8, 6, 4, 2, 0, 0, 0, 0];
    const ODD_HI_MASK: [i16; 8] = [-1, -1, -1, -1, 0, 0, 0, 0];

    let qlen = q_slice.len();
    let rlen = r_active.len();
    let rlen_i16 = rlen as i16;
    let match_sc = cfg.match_score as i16;
    let mm_pen = cfg.mismatch_penalty as i16;
    let ambig_sc = cfg.ambig_score as i16;
    let gap_open = cfg.gap_open as i16;
    let gap_ext = cfg.gap_extend as i16;

    let max_i = qlen.min(rlen + BANDED_HALF_BAND);
    let max_m_dp = (rlen + 5).min(max_i + 5);
    let needed = if NEED_COUNTS {
        SCRATCH_BYTES + (2 * max_m_dp + 3) * 16
    } else {
        SCRATCH_BYTES
    };
    if dp_trace.len() < needed {
        dp_trace.resize(needed, 0);
    }

    let (qr_scratch, trace_buf) = dp_trace.split_at_mut(SCRATCH_BYTES);
    let (q_buf, r_buf) = qr_scratch.split_at_mut(288);

    // Prepare padded contiguous `(q_buf, r_buf)` windows (sentinels 0xFF != 0xFE != b'N').
    q_buf[..6].fill(0xFF);
    if !REV {
        q_buf[6..6 + qlen].copy_from_slice(q_slice);
    } else {
        copy_reversed(&mut q_buf[6..6 + qlen], q_slice);
    }
    q_buf[6 + qlen..6 + qlen + 20].fill(0xFF);

    r_buf[..16].fill(0xFE);
    if !REV {
        copy_reversed(&mut r_buf[16..16 + rlen], r_active);
    } else {
        // For backward extension, `r_active` in forward memory order is already the reverse of
        // logical backward reference `r_log`, which is the exact order anti-diagonal DP reads.
        r_buf[16..16 + rlen].copy_from_slice(r_active);
    }
    r_buf[16 + rlen..16 + rlen + 20].fill(0xFE);

    if NEED_COUNTS {
        trace_buf[6] = 0;
    }

    let (mut he0, mut he1) = (NEG_VEC, NEG_VEC);
    let (mut fe0, mut fe1) = (NEG_VEC, NEG_VEC);
    let (mut ee0, mut ee1) = (NEG_VEC, NEG_VEC);
    he0[6] = 0;
    let (mut ho0, mut ho1) = (NEG_VEC, NEG_VEC);
    let (mut fo0, mut fo1) = (NEG_VEC, NEG_VEC);
    let (mut eo0, mut eo1) = (NEG_VEC, NEG_VEC);
    let (mut rm0, mut rm1) = (NEG_VEC, NEG_VEC);
    let (mut ro0, mut ro1) = ([0i16; 8], [0i16; 8]);

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    let main_end = if rlen >= 7 {
        (rlen - 7).min(max_m_dp) + 1
    } else {
        0
    };
    let mut stopped_early = false;
    let mut dummy_slot = [0u8; 32];
    let mut trace_pairs = if NEED_COUNTS {
        trace_buf[16..16 + (max_m_dp + 1) * 32].chunks_exact_mut(32)
    } else {
        [].chunks_exact_mut(32)
    };

    // Loop 1: `m + 7 <= rlen` — all active lanes strictly satisfy `j <= rlen`.
    for m in 0..main_end {
        let q0: &[u8; 8] = q_buf[m..m + 8].try_into().unwrap();
        let q1: &[u8; 8] = q_buf[m + 8..m + 16].try_into().unwrap();
        let r_off = rlen + 9 - m;
        let ro_0_s: &[u8; 8] = r_buf[r_off + 1..r_off + 9].try_into().unwrap();
        let ro_1_s: &[u8; 8] = r_buf[r_off + 9..r_off + 17].try_into().unwrap();
        let re_0_s: &[u8; 8] = r_buf[r_off..r_off + 8].try_into().unwrap();
        let re_1_s: &[u8; 8] = r_buf[r_off + 8..r_off + 16].try_into().unwrap();
        let tb_slot: &mut [u8; 32] = if NEED_COUNTS {
            trace_pairs.next().unwrap().try_into().unwrap()
        } else {
            &mut dummy_slot
        };

        // Step A: Odd anti-diagonal `t = 2m + 1` (12 active lanes: `0..8` and `8..12`).
        let her0 = shift_left_1_i16x8(he0, he1);
        let her1 = shift_left_1_i16x8(he1, NEG_VEC);
        let eer0 = shift_left_1_i16x8(ee0, ee1);
        let eer1 = shift_left_1_i16x8(ee1, NEG_VEC);

        let mut sub0 = [0i16; 8];
        let mut sub1 = [0i16; 8];
        if !HAS_N {
            for k in 0..8 {
                sub0[k] = if q0[k] == ro_0_s[k] { match_sc } else { mm_pen };
            }
            for k in 0..8 {
                sub1[k] = if q1[k] == ro_1_s[k] { match_sc } else { mm_pen };
            }
        } else {
            for k in 0..8 {
                let qb = q0[k];
                let rb = ro_0_s[k];
                let mut s = if qb == rb { match_sc } else { mm_pen };
                if qb == b'N' || rb == b'N' {
                    s = ambig_sc;
                }
                sub0[k] = s;
            }
            for k in 0..8 {
                let qb = q1[k];
                let rb = ro_1_s[k];
                let mut s = if qb == rb { match_sc } else { mm_pen };
                if qb == b'N' || rb == b'N' {
                    s = ambig_sc;
                }
                sub1[k] = s;
            }
        }

        let mut tbo = [0u8; 16];
        for k in 0..8 {
            let of = he0[k].saturating_add(gap_open);
            let ef = fe0[k].saturating_add(gap_ext);
            let f = ef.max(of);
            let oe = her0[k].saturating_add(gap_open);
            let ee = eer0[k].saturating_add(gap_ext);
            let e = ee.max(oe);
            let d = ho0[k].saturating_add(sub0[k]);
            let df = d.max(f);
            let h = df.max(e);
            fo0[k] = f;
            eo0[k] = e;
            ho0[k] = h;
            let cur = rm0[k];
            let gt = -((h > cur) as i16);
            rm0[k] = cur.max(h);
            ro0[k] = (ro0[k] & !gt) | (OFF_ODD_0[k] & gt);
            if NEED_COUNTS {
                let mf = if f > d { -1i16 } else { 0 };
                let ew = e > df.wrapping_add(mf);
                tbo[k] = (if ew { 1u8 } else { (mf as u8) & 2 })
                    | (if ee >= oe { 4u8 } else { 0u8 })
                    | (if ef >= of { 8u8 } else { 0u8 });
            }
        }
        for k in 0..8 {
            let of = he1[k].saturating_add(gap_open);
            let ef = fe1[k].saturating_add(gap_ext);
            let f = ef.max(of);
            let oe = her1[k].saturating_add(gap_open);
            let ee = eer1[k].saturating_add(gap_ext);
            let e = ee.max(oe);
            let d = ho1[k].saturating_add(sub1[k]);
            let df = d.max(f);
            let h = df.max(e);
            fo1[k] = f;
            eo1[k] = e;
            ho1[k] = h;
            if NEED_COUNTS {
                let mf = if f > d { -1i16 } else { 0 };
                let ew = e > df.wrapping_add(mf);
                tbo[8 + k] = (if ew { 1u8 } else { (mf as u8) & 2 })
                    | (if ee >= oe { 4u8 } else { 0u8 })
                    | (if ef >= of { 8u8 } else { 0u8 });
            }
        }
        if NEED_COUNTS {
            tb_slot[..16].copy_from_slice(&tbo);
        }
        for k in 0..8 {
            let m_mask = ODD_HI_MASK[k];
            fo1[k] = (fo1[k] & m_mask) | (BANDED_NEG_INF_I16 & !m_mask);
            eo1[k] = (eo1[k] & m_mask) | (BANDED_NEG_INF_I16 & !m_mask);
            ho1[k] = (ho1[k] & m_mask) | (BANDED_NEG_INF_I16 & !m_mask);
            let cur = rm1[k];
            let h = ho1[k];
            let gt = -((h > cur) as i16);
            rm1[k] = cur.max(h);
            ro1[k] = (ro1[k] & !gt) | (OFF_ODD_1[k] & gt);
        }

        // Step B: Even anti-diagonal `t = 2m + 2` (13 active lanes: `0..8` and `8..13`).
        let hol0 = shift_right_1_i16x8(NEG_VEC, ho0);
        let hol1 = shift_right_1_i16x8(ho0, ho1);
        let fol0 = shift_right_1_i16x8(NEG_VEC, fo0);
        let fol1 = shift_right_1_i16x8(fo0, fo1);

        if !HAS_N {
            for k in 0..8 {
                sub0[k] = if q0[k] == re_0_s[k] { match_sc } else { mm_pen };
            }
            for k in 0..8 {
                sub1[k] = if q1[k] == re_1_s[k] { match_sc } else { mm_pen };
            }
        } else {
            for k in 0..8 {
                let qb = q0[k];
                let rb = re_0_s[k];
                let mut s = if qb == rb { match_sc } else { mm_pen };
                if qb == b'N' || rb == b'N' {
                    s = ambig_sc;
                }
                sub0[k] = s;
            }
            for k in 0..8 {
                let qb = q1[k];
                let rb = re_1_s[k];
                let mut s = if qb == rb { match_sc } else { mm_pen };
                if qb == b'N' || rb == b'N' {
                    s = ambig_sc;
                }
                sub1[k] = s;
            }
        }

        let mut tbe = [0u8; 16];
        for k in 0..8 {
            let of = hol0[k].saturating_add(gap_open);
            let ef = fol0[k].saturating_add(gap_ext);
            let f = ef.max(of);
            let oe = ho0[k].saturating_add(gap_open);
            let ee = eo0[k].saturating_add(gap_ext);
            let e = ee.max(oe);
            let d = he0[k].saturating_add(sub0[k]);
            let df = d.max(f);
            let h = df.max(e);
            fe0[k] = f;
            ee0[k] = e;
            he0[k] = h;
            let cur = rm0[k];
            let gt = -((h > cur) as i16);
            rm0[k] = cur.max(h);
            ro0[k] = (ro0[k] & !gt) | (OFF_EVEN_0[k] & gt);
            if NEED_COUNTS {
                let mf = if f > d { -1i16 } else { 0 };
                let ew = e > df.wrapping_add(mf);
                tbe[k] = (if ew { 1u8 } else { (mf as u8) & 2 })
                    | (if ee >= oe { 4u8 } else { 0u8 })
                    | (if ef >= of { 8u8 } else { 0u8 });
            }
        }
        for k in 0..8 {
            let of = hol1[k].saturating_add(gap_open);
            let ef = fol1[k].saturating_add(gap_ext);
            let f = ef.max(of);
            let oe = ho1[k].saturating_add(gap_open);
            let ee = eo1[k].saturating_add(gap_ext);
            let e = ee.max(oe);
            let d = he1[k].saturating_add(sub1[k]);
            let df = d.max(f);
            let h = df.max(e);
            fe1[k] = f;
            ee1[k] = e;
            he1[k] = h;
            let cur = rm1[k];
            let gt = -((h > cur) as i16);
            rm1[k] = cur.max(h);
            ro1[k] = (ro1[k] & !gt) | (OFF_EVEN_1[k] & gt);
            if NEED_COUNTS {
                let mf = if f > d { -1i16 } else { 0 };
                let ew = e > df.wrapping_add(mf);
                tbe[8 + k] = (if ew { 1u8 } else { (mf as u8) & 2 })
                    | (if ee >= oe { 4u8 } else { 0u8 })
                    | (if ef >= of { 8u8 } else { 0u8 });
            }
        }
        if NEED_COUNTS {
            tb_slot[16..32].copy_from_slice(&tbe);
        }

        // Retire completed row `i = m - 5` at `rm0[0]`.
        if m >= 6 {
            let i = m - 5;
            let row_max = rm0[0] as i32;
            if row_max > best_score {
                best_score = row_max;
                best_i = i;
                best_j = i + (ro0[0] as usize) - BANDED_HALF_BAND;
            }
            let rem_max = ((qlen - i) as i32) * cfg.match_score;
            if row_max < best_score - BANDED_X_DROP
                || (best_score <= min_beat && row_max + rem_max <= min_beat)
            {
                stopped_early = true;
                break;
            }
            if min_branch_rem > 0 && row_max + rem_max < min_branch_rem {
                let best_pot = if best_j == r_full_len {
                    best_score + ((qlen - best_i) as i32) * cfg.match_score
                } else {
                    best_score
                };
                if best_pot < min_branch_rem {
                    return None;
                }
            }
        }

        rm0 = shift_left_1_i16x8(rm0, rm1);
        rm1 = [
            rm1[1],
            rm1[2],
            rm1[3],
            rm1[4],
            BANDED_NEG_INF_I16,
            BANDED_NEG_INF_I16,
            BANDED_NEG_INF_I16,
            BANDED_NEG_INF_I16,
        ];
        ro0 = shift_left_1_i16x8(ro0, ro1);
        ro1 = [ro1[1], ro1[2], ro1[3], ro1[4], 0, 0, 0, 0];
    }

    // Loop 2 (short tail where `m + 7 > rlen`, at most 12 iterations; skipped on early X-drop).
    if !stopped_early && main_end <= max_m_dp {
        const J_ODD_0: [i16; 8] = [6, 5, 4, 3, 2, 1, 0, -1];
        const J_ODD_1: [i16; 8] = [-2, -3, -4, -5, -6, -7, -8, -9];
        const J_EVEN_0: [i16; 8] = [7, 6, 5, 4, 3, 2, 1, 0];
        const J_EVEN_1: [i16; 8] = [-1, -2, -3, -4, -5, -6, -7, -8];
        let odd_hi_cap = [
            rlen_i16,
            rlen_i16,
            rlen_i16,
            rlen_i16,
            i16::MIN,
            i16::MIN,
            i16::MIN,
            i16::MIN,
        ];

        for m in main_end..=max_m_dp {
            let m_i16 = m as i16;
            let q0: &[u8; 8] = q_buf[m..m + 8].try_into().unwrap();
            let q1: &[u8; 8] = q_buf[m + 8..m + 16].try_into().unwrap();
            let r_off = rlen + 9 - m;
            let ro_0_s: &[u8; 8] = r_buf[r_off + 1..r_off + 9].try_into().unwrap();
            let ro_1_s: &[u8; 8] = r_buf[r_off + 9..r_off + 17].try_into().unwrap();
            let re_0_s: &[u8; 8] = r_buf[r_off..r_off + 8].try_into().unwrap();
            let re_1_s: &[u8; 8] = r_buf[r_off + 8..r_off + 16].try_into().unwrap();
            let tb_slot: &mut [u8; 32] = if NEED_COUNTS {
                trace_pairs.next().unwrap().try_into().unwrap()
            } else {
                &mut dummy_slot
            };

            let her0 = shift_left_1_i16x8(he0, he1);
            let her1 = shift_left_1_i16x8(he1, NEG_VEC);
            let eer0 = shift_left_1_i16x8(ee0, ee1);
            let eer1 = shift_left_1_i16x8(ee1, NEG_VEC);

            let mut tbo = [0u8; 16];
            for k in 0..8 {
                let ok = -((m_i16.wrapping_add(J_ODD_0[k]) <= rlen_i16) as i16);
                let of = he0[k].saturating_add(gap_open);
                let ef = fe0[k].saturating_add(gap_ext);
                let f = ef.max(of);
                let oe = her0[k].saturating_add(gap_open);
                let ee = eer0[k].saturating_add(gap_ext);
                let e = ee.max(oe);
                let qb = q0[k];
                let rb = ro_0_s[k];
                let mut sub = if qb == rb { match_sc } else { mm_pen };
                if HAS_N && (qb == b'N' || rb == b'N') {
                    sub = ambig_sc;
                }
                let d = ho0[k].saturating_add(sub);
                let df = d.max(f);
                let h = df.max(e);
                fo0[k] = (f & ok) | (BANDED_NEG_INF_I16 & !ok);
                eo0[k] = (e & ok) | (BANDED_NEG_INF_I16 & !ok);
                ho0[k] = (h & ok) | (BANDED_NEG_INF_I16 & !ok);
                let cur = rm0[k];
                let hv = ho0[k];
                let gt = -((hv > cur) as i16);
                rm0[k] = cur.max(hv);
                ro0[k] = (ro0[k] & !gt) | (OFF_ODD_0[k] & gt);
                if NEED_COUNTS {
                    let mf = if f > d { -1i16 } else { 0 };
                    let ew = e > df.wrapping_add(mf);
                    tbo[k] = (if ew { 1u8 } else { (mf as u8) & 2 })
                        | (if ee >= oe { 4u8 } else { 0u8 })
                        | (if ef >= of { 8u8 } else { 0u8 });
                }
            }
            for k in 0..8 {
                let ok = -((m_i16.wrapping_add(J_ODD_1[k]) <= odd_hi_cap[k]) as i16);
                let of = he1[k].saturating_add(gap_open);
                let ef = fe1[k].saturating_add(gap_ext);
                let f = ef.max(of);
                let oe = her1[k].saturating_add(gap_open);
                let ee = eer1[k].saturating_add(gap_ext);
                let e = ee.max(oe);
                let qb = q1[k];
                let rb = ro_1_s[k];
                let mut sub = if qb == rb { match_sc } else { mm_pen };
                if HAS_N && (qb == b'N' || rb == b'N') {
                    sub = ambig_sc;
                }
                let d = ho1[k].saturating_add(sub);
                let df = d.max(f);
                let h = df.max(e);
                fo1[k] = (f & ok) | (BANDED_NEG_INF_I16 & !ok);
                eo1[k] = (e & ok) | (BANDED_NEG_INF_I16 & !ok);
                ho1[k] = (h & ok) | (BANDED_NEG_INF_I16 & !ok);
                let cur = rm1[k];
                let hv = ho1[k];
                let gt = -((hv > cur) as i16);
                rm1[k] = cur.max(hv);
                ro1[k] = (ro1[k] & !gt) | (OFF_ODD_1[k] & gt);
                if NEED_COUNTS {
                    let mf = if f > d { -1i16 } else { 0 };
                    let ew = e > df.wrapping_add(mf);
                    tbo[8 + k] = (if ew { 1u8 } else { (mf as u8) & 2 })
                        | (if ee >= oe { 4u8 } else { 0u8 })
                        | (if ef >= of { 8u8 } else { 0u8 });
                }
            }
            if NEED_COUNTS {
                tb_slot[..16].copy_from_slice(&tbo);
            }

            let hol0 = shift_right_1_i16x8(NEG_VEC, ho0);
            let hol1 = shift_right_1_i16x8(ho0, ho1);
            let fol0 = shift_right_1_i16x8(NEG_VEC, fo0);
            let fol1 = shift_right_1_i16x8(fo0, fo1);

            let mut tbe = [0u8; 16];
            for k in 0..8 {
                let ok = -((m_i16.wrapping_add(J_EVEN_0[k]) <= rlen_i16) as i16);
                let of = hol0[k].saturating_add(gap_open);
                let ef = fol0[k].saturating_add(gap_ext);
                let f = ef.max(of);
                let oe = ho0[k].saturating_add(gap_open);
                let ee = eo0[k].saturating_add(gap_ext);
                let e = ee.max(oe);
                let qb = q0[k];
                let rb = re_0_s[k];
                let mut sub = if qb == rb { match_sc } else { mm_pen };
                if HAS_N && (qb == b'N' || rb == b'N') {
                    sub = ambig_sc;
                }
                let d = he0[k].saturating_add(sub);
                let df = d.max(f);
                let h = df.max(e);
                fe0[k] = (f & ok) | (BANDED_NEG_INF_I16 & !ok);
                ee0[k] = (e & ok) | (BANDED_NEG_INF_I16 & !ok);
                he0[k] = (h & ok) | (BANDED_NEG_INF_I16 & !ok);
                let cur = rm0[k];
                let hv = he0[k];
                let gt = -((hv > cur) as i16);
                rm0[k] = cur.max(hv);
                ro0[k] = (ro0[k] & !gt) | (OFF_EVEN_0[k] & gt);
                if NEED_COUNTS {
                    let mf = if f > d { -1i16 } else { 0 };
                    let ew = e > df.wrapping_add(mf);
                    tbe[k] = (if ew { 1u8 } else { (mf as u8) & 2 })
                        | (if ee >= oe { 4u8 } else { 0u8 })
                        | (if ef >= of { 8u8 } else { 0u8 });
                }
            }
            for k in 0..8 {
                let ok = -((m_i16.wrapping_add(J_EVEN_1[k]) <= rlen_i16) as i16);
                let of = hol1[k].saturating_add(gap_open);
                let ef = fol1[k].saturating_add(gap_ext);
                let f = ef.max(of);
                let oe = ho1[k].saturating_add(gap_open);
                let ee = eo1[k].saturating_add(gap_ext);
                let e = ee.max(oe);
                let qb = q1[k];
                let rb = re_1_s[k];
                let mut sub = if qb == rb { match_sc } else { mm_pen };
                if HAS_N && (qb == b'N' || rb == b'N') {
                    sub = ambig_sc;
                }
                let d = he1[k].saturating_add(sub);
                let df = d.max(f);
                let h = df.max(e);
                fe1[k] = (f & ok) | (BANDED_NEG_INF_I16 & !ok);
                ee1[k] = (e & ok) | (BANDED_NEG_INF_I16 & !ok);
                he1[k] = (h & ok) | (BANDED_NEG_INF_I16 & !ok);
                let cur = rm1[k];
                let hv = he1[k];
                let gt = -((hv > cur) as i16);
                rm1[k] = cur.max(hv);
                ro1[k] = (ro1[k] & !gt) | (OFF_EVEN_1[k] & gt);
                if NEED_COUNTS {
                    let mf = if f > d { -1i16 } else { 0 };
                    let ew = e > df.wrapping_add(mf);
                    tbe[8 + k] = (if ew { 1u8 } else { (mf as u8) & 2 })
                        | (if ee >= oe { 4u8 } else { 0u8 })
                        | (if ef >= of { 8u8 } else { 0u8 });
                }
            }
            if NEED_COUNTS {
                tb_slot[16..32].copy_from_slice(&tbe);
            }

            if m >= 6 {
                let i = m - 5;
                let row_max = rm0[0] as i32;
                if row_max > best_score {
                    best_score = row_max;
                    best_i = i;
                    best_j = i + (ro0[0] as usize) - BANDED_HALF_BAND;
                }
                let rem_max = ((qlen - i) as i32) * cfg.match_score;
                if row_max < best_score - BANDED_X_DROP
                    || (best_score <= min_beat && row_max + rem_max <= min_beat)
                {
                    stopped_early = true;
                    break;
                }
                if min_branch_rem > 0 && row_max + rem_max < min_branch_rem {
                    let best_pot = if best_j == r_full_len {
                        best_score + ((qlen - best_i) as i32) * cfg.match_score
                    } else {
                        best_score
                    };
                    if best_pot < min_branch_rem {
                        return None;
                    }
                }
            }

            rm0 = shift_left_1_i16x8(rm0, rm1);
            rm1 = [
                rm1[1],
                rm1[2],
                rm1[3],
                rm1[4],
                BANDED_NEG_INF_I16,
                BANDED_NEG_INF_I16,
                BANDED_NEG_INF_I16,
                BANDED_NEG_INF_I16,
            ];
            ro0 = shift_left_1_i16x8(ro0, ro1);
            ro1 = [ro1[1], ro1[2], ro1[3], ro1[4], 0, 0, 0, 0];
        }
    }

    // Drain any remaining completed rows `rlen + 1 ..= max_i` when `qlen > rlen`.
    let last_i = max_m_dp - 5;
    if !stopped_early && last_i < max_i {
        let rm_all = [
            rm0[0], rm0[1], rm0[2], rm0[3], rm0[4], rm0[5], rm0[6], rm0[7], rm1[0], rm1[1], rm1[2],
            rm1[3], rm1[4], rm1[5], rm1[6], rm1[7],
        ];
        let ro_all = [
            ro0[0], ro0[1], ro0[2], ro0[3], ro0[4], ro0[5], ro0[6], ro0[7], ro1[0], ro1[1], ro1[2],
            ro1[3], ro1[4], ro1[5], ro1[6], ro1[7],
        ];
        for idx in 0..(max_i - last_i) {
            let i = last_i + 1 + idx;
            let row_max = rm_all[idx] as i32;
            if row_max > best_score {
                best_score = row_max;
                best_i = i;
                best_j = i + (ro_all[idx] as usize) - BANDED_HALF_BAND;
            }
            let rem_max = ((qlen - i) as i32) * cfg.match_score;
            if row_max < best_score - BANDED_X_DROP
                || (best_score <= min_beat && row_max + rem_max <= min_beat)
            {
                break;
            }
            if min_branch_rem > 0 && row_max + rem_max < min_branch_rem {
                let best_pot = if best_j == r_full_len {
                    best_score + ((qlen - best_i) as i32) * cfg.match_score
                } else {
                    best_score
                };
                if best_pot < min_branch_rem {
                    return None;
                }
            }
        }
    }

    if best_score <= min_beat || best_i == 0 || best_j == 0 {
        return None;
    }
    if min_branch_rem > 0 {
        let best_pot = if best_j == r_full_len {
            best_score + ((qlen - best_i) as i32) * cfg.match_score
        } else {
            best_score
        };
        if best_pot < min_branch_rem {
            return None;
        }
    }
    if !NEED_COUNTS {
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
        let t = ci + cj;
        let k = ((ci + BANDED_HALF_BAND) - cj) >> 1;
        let tb = trace_buf[t * 16 + k];
        if state == 0 {
            let h_src = tb & 3;
            if h_src == 0 {
                let qb = if REV {
                    q_slice[qlen - ci]
                } else {
                    q_slice[ci - 1]
                };
                let rb = if REV {
                    r_active[rlen - cj]
                } else {
                    r_active[cj - 1]
                };
                if HAS_N && (qb == b'N' || rb == b'N') {
                    // Ambiguous 'N' bases are neither matches nor mismatches (matching ungapped scans)
                } else if qb == rb {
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
fn extend_forward_inner(
    is_pos_strand: bool,
    nodes: &[NodeRecord],
    gene_seq: &[u8],
    anno_jncs: &[crate::index::AnnoJunctionRecord],
    node_id: u16,
    node_off: u32,
    rpos: u32,
    q: &[u8],
    q_has_n: bool,
    trust_node_ambig: bool,
    min_branch: i32,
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
    if min_branch > 0 && (rem_q as i32) * cfg.match_score < min_branch {
        return ExtBranch {
            score: 0,
            segs: SmallVec::new(),
            soft_clip: rem_q as u32,
            has_circ: false,
        };
    }

    let nd = &nodes[node_id as usize];
    let avail_ref = (nd.len.saturating_sub(node_off)) as usize;
    let q_slice = &q[rpos as usize..];

    let (peak, to_boundary) = if avail_ref > 0 {
        let s0 = (nd.gene_seq_offset + node_off) as usize;
        let r_slice = &gene_seq[s0..s0 + avail_ref];
        let r_may_have_n = !trust_node_ambig || nd.has_ambig();
        align_node_segment_fwd_inner(
            q_slice,
            r_slice,
            q_has_n,
            r_may_have_n,
            true,
            true,
            min_branch,
            cfg,
            &mut work.dp_trace,
        )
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

    let seg_score = bseg.score;
    let max_rem_score = (rem_after as i32) * cfg.match_score;
    if min_branch >= 0 && seg_score + max_rem_score < min_branch.max(best.score.saturating_add(1)) {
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
    let rem_slice = &q[next_rpos as usize..];

    // 1. Contiguous soft-edge continuation into `node_id + 1` (e.g. AA/AD/RI)
    let next_idx = (node_id as usize) + 1;
    if next_idx < nodes.len() && nodes_contiguous_rec(nd, &nodes[next_idx], is_pos_strand) {
        let sub_min = if min_branch >= 0 {
            min_branch
                .max(best.score.saturating_add(1))
                .saturating_sub(seg_score)
                .max(0)
        } else {
            -1
        };
        let sub = extend_forward_inner(
            is_pos_strand,
            nodes,
            gene_seq,
            anno_jncs,
            next_idx as u16,
            0,
            next_rpos,
            q,
            q_has_n,
            trust_node_ambig,
            sub_min,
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
        if min_branch >= 0
            && seg_score + max_rem_score < min_branch.max(best.score.saturating_add(1))
        {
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
                cfg.min_anno_overhang,
            ) {
                continue;
            }
            let sub_min = if min_branch >= 0 {
                min_branch
                    .max(best.score.saturating_add(1))
                    .saturating_sub(seg_score)
                    .max(0)
            } else {
                -1
            };
            let sub = extend_forward_inner(
                is_pos_strand,
                nodes,
                gene_seq,
                anno_jncs,
                dst,
                0,
                next_rpos,
                q,
                q_has_n,
                trust_node_ambig,
                sub_min,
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
        let novel_floor = if min_branch >= 0 {
            min_branch.max(best.score.saturating_add(1))
        } else {
            best.score.saturating_add(1)
        };
        if rem_after >= cfg.min_novel_overhang
            && seg_score + max_rem_score + cfg.novel_canonical_penalty >= novel_floor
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
                if !flank_matches_acceptor(v_nd, rem_slice, q_msb, q_msb_len, false, rem_after, req_ov) {
                    continue;
                }
                let is_canon = is_canonical_pair(nd.don_dinuc(), v_nd.acc_dinuc());
                let jnc_pen = if is_canon {
                    cfg.novel_canonical_penalty
                } else {
                    cfg.novel_noncanonical_penalty
                };
                let sub_min = if min_branch >= 0 {
                    let need_total = min_branch.max(best.score.saturating_add(1));
                    if seg_score + max_rem_score + jnc_pen < need_total {
                        continue;
                    }
                    need_total.saturating_sub(seg_score + jnc_pen).max(0)
                } else {
                    -1
                };
                let sub = extend_forward_inner(
                    is_pos_strand,
                    nodes,
                    gene_seq,
                    anno_jncs,
                    v,
                    0,
                    next_rpos,
                    q,
                    q_has_n,
                    trust_node_ambig,
                    sub_min,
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
#[cfg(test)]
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
    min_branch: i32,
    cfg: &AlignConfig,
    work: &mut AlignWorkBuf,
    depth: usize,
) -> ExtBranch {
    extend_backward_inner(
        is_pos_strand,
        nodes,
        gene_seq,
        anno_jncs,
        node_id,
        node_end_off,
        rpos_end,
        q,
        q_has_n,
        false,
        min_branch,
        cfg,
        work,
        depth,
    )
}

#[allow(clippy::too_many_arguments)]
fn extend_backward_inner(
    is_pos_strand: bool,
    nodes: &[NodeRecord],
    gene_seq: &[u8],
    anno_jncs: &[crate::index::AnnoJunctionRecord],
    node_id: u16,
    node_end_off: u32,
    rpos_end: u32,
    q: &[u8],
    q_has_n: bool,
    trust_node_ambig: bool,
    min_branch: i32,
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
    if min_branch > 0 && (rpos_end as i32) * cfg.match_score < min_branch {
        return ExtBranch {
            score: 0,
            segs: SmallVec::new(),
            soft_clip: rpos_end,
            has_circ: false,
        };
    }

    let nd = &nodes[node_id as usize];
    let avail_ref = node_end_off as usize;
    let r_end = rpos_end as usize;

    let (peak, to_boundary) = if avail_ref > 0 {
        let s0 = nd.gene_seq_offset as usize;
        let max_n = r_end.min(avail_ref);
        let q_seg = &q[r_end - max_n..r_end];
        let r_seg = &gene_seq[s0 + avail_ref - max_n..s0 + avail_ref];
        let match_sc = cfg.match_score;
        let mm_pen = cfg.mismatch_penalty;
        let r_may_have_n = !trust_node_ambig || nd.has_ambig();

        let mut first_mm_fast: Option<usize> = None;
        let exact_match = if !q_has_n && max_n > 0 {
            let fm = first_mismatch_rev(q_seg, r_seg);
            if fm == max_n {
                true
            } else {
                first_mm_fast = Some(fm);
                false
            }
        } else {
            false
        };

        if exact_match {
            let m = max_n as u32;
            (
                SegResult {
                    score: (max_n as i32) * match_sc,
                    ref_used: m,
                    read_used: m,
                    matches: m,
                    mismatches: 0,
                    indels: 0,
                },
                None,
            )
        } else {
            let gapped_drop = cfg.gap_open.max(-37);
            let max_q_score = (r_end as i32) * match_sc;
            let gapped_possible = cfg.enable_gapped
                && r_end >= 10
                && avail_ref >= 10
                && (min_branch <= 0 || max_q_score + gapped_drop >= min_branch);
            let ungapped_loss_prune = !gapped_possible && min_branch > 0;

            let out = if let Some(fm) =
                first_mm_fast.filter(|_| !r_may_have_n && match_sc >= 0 && mm_pen < 0)
            {
                let mut sc = (fm as i32) * match_sc;
                let mut best_sc = sc;
                let mut xdrop_floor = sc - 36;
                let mut best_l = fm;
                let mut best_mm: u32 = 0;

                sc += mm_pen;
                let mut mm_cnt: u32 = 1;
                let mut consec_mm: u32 = 1;
                let mut max_consec_mm: u32 = 1;
                let mut stopped_early = false;

                let mm_drop = match_sc - mm_pen;
                let max_loss = if ungapped_loss_prune {
                    max_q_score - min_branch
                } else {
                    i32::MAX
                };
                let mut loss = mm_drop;

                if sc < xdrop_floor || (ungapped_loss_prune && loss > max_loss) {
                    stopped_early = true;
                } else if ungapped_loss_prune {
                    let rem_n = max_n - 1 - fm;
                    let d_base = fm + 2;
                    for (off, (&qb, &rb)) in q_seg[..rem_n]
                        .iter()
                        .rev()
                        .zip(r_seg[..rem_n].iter().rev())
                        .enumerate()
                    {
                        let eq = qb == rb;
                        sc += if eq { match_sc } else { mm_pen };
                        mm_cnt += (!eq) as u32;
                        loss += if eq { 0 } else { mm_drop };
                        consec_mm = if eq { 0 } else { consec_mm + 1 };
                        max_consec_mm = max_consec_mm.max(consec_mm);
                        if sc >= best_sc {
                            best_sc = sc;
                            xdrop_floor = sc - 36;
                            best_l = d_base + off;
                            best_mm = mm_cnt;
                        }
                        if sc < xdrop_floor || loss > max_loss {
                            stopped_early = true;
                            break;
                        }
                    }
                } else {
                    const HI_BITS: u64 = 0x8080_8080_8080_8080;
                    const MASK_7F: u64 = 0x7F7F_7F7F_7F7F_7F7F;

                    let rem_n = max_n - 1 - fm;
                    let mut cur_d = fm + 1;
                    let q_chunks = q_seg[..rem_n].rchunks_exact(8);
                    let q_rem = q_chunks.remainder();
                    let r_chunks = r_seg[..rem_n].rchunks_exact(8);
                    let r_rem = r_chunks.remainder();
                    let eight_match = 8 * match_sc;

                    'rchunks: for (qc, rc) in q_chunks.zip(r_chunks) {
                        let qw = u64::from_le_bytes(qc.try_into().unwrap());
                        let rw = u64::from_le_bytes(rc.try_into().unwrap());
                        let diff = qw ^ rw;
                        if diff == 0 {
                            sc += eight_match;
                            consec_mm = 0;
                            cur_d += 8;
                            if sc >= best_sc {
                                best_sc = sc;
                                xdrop_floor = sc - 36;
                                best_l = cur_d;
                                best_mm = mm_cnt;
                            }
                            continue;
                        }
                        let nonzero = (((diff & MASK_7F) + MASK_7F) | diff) & HI_BITS;
                        let k_mm = nonzero.count_ones() as i32;
                        let k_m = 8 - k_mm;
                        let lead_m = (nonzero.leading_zeros() >> 3) as i32;
                        let lead_peak = if lead_m > 0 {
                            sc + lead_m * match_sc
                        } else {
                            i32::MIN
                        };
                        let max_bound = lead_peak.max(sc + mm_pen + k_m * match_sc);
                        if max_bound < best_sc {
                            let sc_end = sc + eight_match - k_mm * mm_drop;
                            if sc_end < xdrop_floor {
                                stopped_early = true;
                                break 'rchunks;
                            }
                            if sc + k_mm * mm_pen >= xdrop_floor && mm_cnt + (k_mm as u32) >= 3 {
                                sc = sc_end;
                                mm_cnt += k_mm as u32;
                                cur_d += 8;
                                continue;
                            }
                        }
                        let mut d = diff;
                        for k in 0..8 {
                            let eq = (d >> 56) == 0;
                            d <<= 8;
                            sc += if eq { match_sc } else { mm_pen };
                            mm_cnt += (!eq) as u32;
                            consec_mm = if eq { 0 } else { consec_mm + 1 };
                            max_consec_mm = max_consec_mm.max(consec_mm);
                            if sc >= best_sc {
                                best_sc = sc;
                                xdrop_floor = sc - 36;
                                best_l = cur_d + k + 1;
                                best_mm = mm_cnt;
                            }
                            if sc < xdrop_floor {
                                stopped_early = true;
                                break 'rchunks;
                            }
                        }
                        cur_d += 8;
                    }
                    if !stopped_early {
                        for (k, (&qb, &rb)) in
                            q_rem.iter().rev().zip(r_rem.iter().rev()).enumerate()
                        {
                            let eq = qb == rb;
                            sc += if eq { match_sc } else { mm_pen };
                            mm_cnt += (!eq) as u32;
                            consec_mm = if eq { 0 } else { consec_mm + 1 };
                            max_consec_mm = max_consec_mm.max(consec_mm);
                            if sc >= best_sc {
                                best_sc = sc;
                                xdrop_floor = sc - 36;
                                best_l = cur_d + k + 1;
                                best_mm = mm_cnt;
                            }
                            if sc < xdrop_floor {
                                stopped_early = true;
                                break;
                            }
                        }
                    }
                }
                UngappedScanOut {
                    score: sc,
                    best_score: best_sc,
                    best_len: best_l,
                    matches: if stopped_early {
                        0
                    } else {
                        (max_n as u32) - mm_cnt
                    },
                    mismatches: mm_cnt,
                    best_m: (best_l as u32) - best_mm,
                    best_mm,
                    max_consec_mm,
                    first_mm_pos: Some(fm),
                    first_non_match: Some(fm),
                    stopped_early,
                }
            } else {
                scan_ungapped_fallback_rev(
                    q_seg,
                    r_seg,
                    max_n,
                    r_end,
                    ungapped_loss_prune,
                    min_branch,
                    cfg,
                )
            };
            let UngappedScanOut {
                score: sc,
                best_score: best_sc,
                best_len: best_l,
                matches: m_cnt,
                mismatches: mm_cnt,
                best_m,
                best_mm,
                max_consec_mm,
                first_mm_pos: first_mm_dist,
                first_non_match: first_non_match_dist,
                stopped_early,
            } = out;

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
            let needs_gapped = gapped_possible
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
                        !q_has_n && !r_may_have_n,
                    )
                {
                    let pref_score = (prefix as i32) * cfg.match_score;
                    let ungapped_peak = pk.score - pref_score;
                    let (min_beat, min_branch_rem) = if min_branch > 0 {
                        let min_needed = min_branch - pref_score;
                        if r_rem > q_rem + BANDED_HALF_BAND {
                            (ungapped_peak.max(min_needed - 1), 0)
                        } else {
                            let ungapped_max_branch = if (pk.ref_used as usize) == avail_ref {
                                pk.score
                                    + ((r_end - pk.read_used as usize) as i32) * cfg.match_score
                            } else if let Some(t) = tb {
                                t.score + ((r_end - t.read_used as usize) as i32) * cfg.match_score
                            } else {
                                pk.score
                            };
                            if ungapped_max_branch < min_branch && min_needed > 0 {
                                (ungapped_peak, min_needed)
                            } else {
                                (ungapped_peak, 0)
                            }
                        }
                    } else {
                        (ungapped_peak, 0)
                    };
                    if let Some(mut g) = banded_gapped_prefix_impl::<true, true>(
                        &q[..q_rem],
                        &gene_seq[s0..s0 + r_rem],
                        q_has_n,
                        r_may_have_n,
                        cfg,
                        min_beat,
                        min_branch_rem,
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

    let seg_score = bseg.score;
    let max_rem_score = (rem_left as i32) * cfg.match_score;
    if min_branch >= 0 && seg_score + max_rem_score < min_branch.max(best.score.saturating_add(1)) {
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
    let rem_slice = &q[..rem_left as usize];

    // 1. Contiguous soft-edge continuation backward into `node_id - 1`
    if node_id > 0 {
        let prev_id = node_id - 1;
        if nodes_contiguous_rec(&nodes[prev_id as usize], nd, is_pos_strand) {
            let sub_min = if min_branch >= 0 {
                min_branch
                    .max(best.score.saturating_add(1))
                    .saturating_sub(seg_score)
                    .max(0)
            } else {
                -1
            };
            let sub = extend_backward_inner(
                is_pos_strand,
                nodes,
                gene_seq,
                anno_jncs,
                prev_id,
                nodes[prev_id as usize].len,
                rem_left,
                q,
                q_has_n,
                trust_node_ambig,
                sub_min,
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
            if min_branch >= 0
                && seg_score + max_rem_score < min_branch.max(best.score.saturating_add(1))
            {
                return best;
            }
        }
    }

    // 2. Splice-edge jump backward (only if `node_id` starts at an acceptor boundary)
    if nd.left_edge().is_acceptor() {
        let (q_lsb, q_lsb_len) = encode_flank_lsb_from_end(rem_slice);
        let mut tried_anno: SmallVec<[u16; 8]> = SmallVec::new();

        // Priority 1: Annotated incoming junctions (`dst_node == node_id`, sorted by `(dst_node, src_node)`)
        let j_start = anno_jncs.partition_point(|j| j.dst_node < node_id);
        for j in &anno_jncs[j_start..] {
            if j.dst_node != node_id {
                break;
            }
            if !cfg.allow_circ && j.src_node >= node_id {
                break;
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
                cfg.min_anno_overhang,
            ) {
                continue;
            }
            let sub_min = if min_branch >= 0 {
                min_branch
                    .max(best.score.saturating_add(1))
                    .saturating_sub(seg_score)
                    .max(0)
            } else {
                -1
            };
            let sub = extend_backward_inner(
                is_pos_strand,
                nodes,
                gene_seq,
                anno_jncs,
                src,
                nodes[src as usize].len,
                rem_left,
                q,
                q_has_n,
                trust_node_ambig,
                sub_min,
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
        let novel_floor = if min_branch >= 0 {
            min_branch.max(best.score.saturating_add(1))
        } else {
            best.score.saturating_add(1)
        };
        if rem_left >= cfg.min_novel_overhang
            && seg_score + max_rem_score + cfg.novel_canonical_penalty >= novel_floor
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
                if !flank_matches_donor(u_nd, rem_slice, q_lsb, q_lsb_len, false, rem_left, req_ov) {
                    continue;
                }
                let is_canon = is_canonical_pair(u_nd.don_dinuc(), nd.acc_dinuc());
                let jnc_pen = if is_canon {
                    cfg.novel_canonical_penalty
                } else {
                    cfg.novel_noncanonical_penalty
                };
                let sub_min = if min_branch >= 0 {
                    let need_total = min_branch.max(best.score.saturating_add(1));
                    if seg_score + max_rem_score + jnc_pen < need_total {
                        continue;
                    }
                    need_total.saturating_sub(seg_score + jnc_pen).max(0)
                } else {
                    -1
                };
                let sub = extend_backward_inner(
                    is_pos_strand,
                    nodes,
                    gene_seq,
                    anno_jncs,
                    u,
                    u_nd.len,
                    rem_left,
                    q,
                    q_has_n,
                    trust_node_ambig,
                    sub_min,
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
#[allow(clippy::too_many_arguments)]
fn flank_matches_acceptor(
    nd: &NodeRecord,
    rem_slice: &[u8],
    q_msb: u32,
    q_msb_len: u8,
    is_anno: bool,
    rem_len: u32,
    min_post_ov: u32,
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
    // Allow 1 mismatch when passing *through* an ultra-short spliceable microexon (3..=7 bp)
    // provided enough read remains past the microexon to clear `min_post_ov` in the downstream exon.
    // Gating on `(3..=7).contains(&nd.len) && (compared as u32) == nd.len` prevents long exons
    // whose flank was truncated at offset 3..=7 by a reference 'N' from loosening their flank gate.
    let microexon_passthrough = nd.right_edge().is_donor()
        && (3..=7).contains(&nd.len)
        && (compared as u32) == nd.len
        && rem_len >= nd.len.saturating_add(min_post_ov);
    let max_mm = if is_anno {
        if compared >= 7 || microexon_passthrough { 1 } else { 0 }
    } else if compared >= 8 || microexon_passthrough {
        1
    } else {
        0
    };
    mm <= max_mm
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn flank_matches_donor(
    nd: &NodeRecord,
    rem_slice: &[u8],
    q_lsb: u32,
    q_lsb_len: u8,
    is_anno: bool,
    rem_len: u32,
    min_post_ov: u32,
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
    // Mirror of `flank_matches_acceptor`: allow 1 mismatch when passing *through* an ultra-short
    // spliceable microexon (3..=7 bp) with >= `min_post_ov` bases remaining upstream.
    let microexon_passthrough = nd.left_edge().is_acceptor()
        && (3..=7).contains(&nd.len)
        && (compared as u32) == nd.len
        && rem_len >= nd.len.saturating_add(min_post_ov);
    let max_mm = if is_anno {
        if compared >= 7 || microexon_passthrough { 1 } else { 0 }
    } else if compared >= 8 || microexon_passthrough {
        1
    } else {
        0
    };
    mm <= max_mm
}

/// Return the smallest forward index `i` where `a[i] != b[i]`, or `a.len()` if equal.
#[inline]
fn first_mismatch_fwd(a: &[u8], b: &[u8]) -> usize {
    debug_assert_eq!(a.len(), b.len());
    let ac = a.chunks_exact(8);
    let ar = ac.remainder();
    let bc = b.chunks_exact(8);
    let br = bc.remainder();
    let base = a.len() - ar.len();
    for (i, (x, y)) in ac.zip(bc).enumerate() {
        let diff = u64::from_le_bytes(x.try_into().unwrap())
            ^ u64::from_le_bytes(y.try_into().unwrap());
        if diff != 0 {
            return i * 8 + (diff.trailing_zeros() >> 3) as usize;
        }
    }
    for (j, (&x, &y)) in ar.iter().zip(br.iter()).enumerate() {
        if x != y {
            return base + j;
        }
    }
    a.len()
}

/// Return the smallest reverse distance `d` from the end where `a[n - 1 - d] != b[n - 1 - d]`,
/// or `a.len()` if equal.
#[inline]
fn first_mismatch_rev(a: &[u8], b: &[u8]) -> usize {
    debug_assert_eq!(a.len(), b.len());
    let ac = a.rchunks_exact(8);
    let ar = ac.remainder();
    let bc = b.rchunks_exact(8);
    let br = bc.remainder();
    let base = a.len() - ar.len();
    for (i, (x, y)) in ac.zip(bc).enumerate() {
        let diff = u64::from_le_bytes(x.try_into().unwrap())
            ^ u64::from_le_bytes(y.try_into().unwrap());
        if diff != 0 {
            return i * 8 + (diff.leading_zeros() >> 3) as usize;
        }
    }
    for (j, (&x, &y)) in ar.iter().rev().zip(br.iter().rev()).enumerate() {
        if x != y {
            return base + j;
        }
    }
    a.len()
}

/// Forward decoy segment scorer (`r_slice` comes from 2-bit unpack so it never contains `'N'`,
/// `need_counts = false`). Returns the exact peak score whenever `>= min_branch`, or a score
/// provably `< min_branch` when pruned.
#[allow(clippy::too_many_arguments)]
fn score_decoy_seg_fwd(
    q_slice: &[u8],
    r_slice: &[u8],
    q_has_n: bool,
    allow_gapped: bool,
    min_branch: i32,
    cfg: &AlignConfig,
    dp_trace: &mut Vec<u8>,
) -> i32 {
    let qlen = q_slice.len();
    let rlen = r_slice.len();
    let max_n = qlen.min(rlen);
    if max_n == 0 {
        return 0;
    }
    let match_sc = cfg.match_score;
    let mm_pen = cfg.mismatch_penalty;

    let mut first_mm_fast: Option<usize> = None;
    if !q_has_n {
        let fm = first_mismatch_fwd(&q_slice[..max_n], &r_slice[..max_n]);
        if fm == max_n {
            return (max_n as i32) * match_sc;
        }
        first_mm_fast = Some(fm);
    }

    let gapped_drop = cfg.gap_open.max(-37);
    let max_q_score = (qlen as i32) * match_sc;
    let gapped_possible = cfg.enable_gapped
        && allow_gapped
        && qlen >= 10
        && rlen >= 10
        && (min_branch <= 0 || max_q_score + gapped_drop >= min_branch);
    let ungapped_loss_prune = !gapped_possible && min_branch > 0;

    let mut score: i32;
    let mut best_score: i32;
    let mut best_len: usize;
    let mut mismatches: u32;
    let mut max_consec_mm: u32;
    let mut first_mm_pos: Option<usize>;
    let mut first_non_match: Option<usize>;
    let mut stopped_early = false;

    if let Some(first_mm) = first_mm_fast.filter(|_| match_sc >= 0 && mm_pen < 0) {
        score = (first_mm as i32) * match_sc;
        best_score = score;
        best_len = first_mm;
        score += mm_pen;
        mismatches = 1;
        let mut consec_mm: u32 = 1;
        max_consec_mm = 1;
        first_mm_pos = Some(first_mm);
        first_non_match = Some(first_mm);
        let mut rem_max = ((qlen - 1 - first_mm) as i32) * match_sc;
        if score < best_score - 36 || (ungapped_loss_prune && score + rem_max < min_branch) {
            stopped_early = true;
            if !gapped_possible {
                return best_score;
            }
        } else if !gapped_possible {
            // Branchless ungapped-only scan (no mismatch/consec tracking needed).
            if ungapped_loss_prune {
                for (&qb, &rb) in q_slice[first_mm + 1..max_n]
                    .iter()
                    .zip(&r_slice[first_mm + 1..max_n])
                {
                    let eq = qb == rb;
                    rem_max -= match_sc;
                    score += if eq { match_sc } else { mm_pen };
                    best_score = best_score.max(score);
                    if score < best_score - 36 || score + rem_max < min_branch {
                        break;
                    }
                }
            } else {
                for (&qb, &rb) in q_slice[first_mm + 1..max_n]
                    .iter()
                    .zip(&r_slice[first_mm + 1..max_n])
                {
                    let eq = qb == rb;
                    score += if eq { match_sc } else { mm_pen };
                    best_score = best_score.max(score);
                    if score < best_score - 36 {
                        break;
                    }
                }
            }
            return best_score;
        } else {
            // Branchless scan when gapped fallback may trigger (`match_sc >= 0 && mm_pen < 0`
            // guarantees matches never break X-drop and mismatches never set a new `best_score`).
            for i in (first_mm + 1)..max_n {
                let eq = q_slice[i] == r_slice[i];
                score += if eq { match_sc } else { mm_pen };
                mismatches += (!eq) as u32;
                consec_mm = if eq { 0 } else { consec_mm + 1 };
                max_consec_mm = max_consec_mm.max(consec_mm);
                if score >= best_score {
                    best_score = score;
                    best_len = i + 1;
                }
                if score < best_score - 36 {
                    stopped_early = true;
                    break;
                }
            }
        }
    } else {
        score = 0;
        best_score = 0;
        best_len = 0;
        mismatches = 0;
        let mut consec_mm: u32 = 0;
        max_consec_mm = 0;
        first_mm_pos = None;
        first_non_match = None;
        for i in 0..max_n {
            let qb = q_slice[i];
            let rb = r_slice[i];
            if qb == b'N' {
                score += cfg.ambig_score;
                consec_mm = 0;
                if first_non_match.is_none() {
                    first_non_match = Some(i);
                }
                if ungapped_loss_prune
                    && score + ((qlen - 1 - i) as i32) * match_sc < min_branch
                {
                    stopped_early = true;
                    break;
                }
            } else if qb == rb {
                score += match_sc;
                consec_mm = 0;
            } else {
                score += mm_pen;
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
                if score < best_score - 36
                    || (ungapped_loss_prune
                        && score + ((qlen - 1 - i) as i32) * match_sc < min_branch)
                {
                    stopped_early = true;
                    break;
                }
            }
            if score >= best_score {
                best_score = score;
                best_len = i + 1;
            }
        }
    }

    if !gapped_possible {
        return best_score;
    }

    let has_to_boundary = !stopped_early
        && rlen <= qlen
        && best_len < max_n
        && (max_n - best_len) <= 3
        && score >= best_score - 12;
    let reached_end = best_len == max_n;
    let needs_gapped =
        (!reached_end && !has_to_boundary) || max_consec_mm >= 2 || mismatches >= 3;

    if needs_gapped {
        let div = if !reached_end {
            best_len
        } else {
            first_mm_pos.unwrap_or(0)
        };
        if has_small_shift_support(&q_slice[div..], &r_slice[div..], !q_has_n) {
            let prefix = first_non_match.unwrap_or(max_n).min(div).saturating_sub(4);
            let pref_score = (prefix as i32) * match_sc;
            let q_sub = &q_slice[prefix..];
            let r_sub = &r_slice[prefix..];
            let ungapped_peak = best_score - pref_score;
            let min_beat = if min_branch > 0 {
                ungapped_peak.max(min_branch.saturating_sub(pref_score).saturating_sub(1))
            } else {
                ungapped_peak
            };
            if let Some(g) = banded_gapped_prefix_impl::<false, false>(
                q_sub,
                r_sub,
                q_has_n,
                false,
                cfg,
                min_beat,
                0,
                dp_trace,
            ) {
                let g_total = g.score + pref_score;
                if g_total > best_score {
                    best_score = g_total;
                }
            }
        }
    }

    best_score
}

/// Zero-copy backward decoy segment scorer (`r_slice` comes from 2-bit unpack so it never contains
/// `'N'`). Uses direct reverse anti-diagonal slicing without copying into scratch buffers.
#[allow(clippy::too_many_arguments)]
fn score_decoy_seg_rev(
    q_slice: &[u8],
    r_slice: &[u8],
    q_has_n: bool,
    allow_gapped: bool,
    min_branch: i32,
    cfg: &AlignConfig,
    dp_trace: &mut Vec<u8>,
) -> i32 {
    let qlen = q_slice.len();
    let rlen = r_slice.len();
    let max_n = qlen.min(rlen);
    if max_n == 0 {
        return 0;
    }
    let match_sc = cfg.match_score;
    let mm_pen = cfg.mismatch_penalty;
    let q_seg = &q_slice[qlen - max_n..qlen];
    let r_seg = &r_slice[rlen - max_n..rlen];

    let mut first_mm_fast: Option<usize> = None;
    if !q_has_n {
        let fm = first_mismatch_rev(q_seg, r_seg);
        if fm == max_n {
            return (max_n as i32) * match_sc;
        }
        first_mm_fast = Some(fm);
    }

    let gapped_drop = cfg.gap_open.max(-37);
    let max_q_score = (qlen as i32) * match_sc;
    let gapped_possible = cfg.enable_gapped
        && allow_gapped
        && qlen >= 10
        && rlen >= 10
        && (min_branch <= 0 || max_q_score + gapped_drop >= min_branch);
    let ungapped_loss_prune = !gapped_possible && min_branch > 0;

    let mut score: i32;
    let mut best_score: i32;
    let mut best_len: usize;
    let mut mismatches: u32;
    let mut max_consec_mm: u32;
    let mut first_mm_dist: Option<usize>;
    let mut first_non_match_dist: Option<usize>;
    let mut stopped_early = false;

    if let Some(first_mm) = first_mm_fast.filter(|_| match_sc >= 0 && mm_pen < 0) {
        score = (first_mm as i32) * match_sc;
        best_score = score;
        best_len = first_mm;
        score += mm_pen;
        mismatches = 1;
        let mut consec_mm: u32 = 1;
        max_consec_mm = 1;
        first_mm_dist = Some(first_mm);
        first_non_match_dist = Some(first_mm);
        let mut rem_max = ((qlen - 1 - first_mm) as i32) * match_sc;
        if score < best_score - 36 || (ungapped_loss_prune && score + rem_max < min_branch) {
            stopped_early = true;
            if !gapped_possible {
                return best_score;
            }
        } else if !gapped_possible {
            let rem_n = max_n - 1 - first_mm;
            if ungapped_loss_prune {
                for (&qb, &rb) in q_seg[..rem_n].iter().rev().zip(r_seg[..rem_n].iter().rev()) {
                    let eq = qb == rb;
                    rem_max -= match_sc;
                    score += if eq { match_sc } else { mm_pen };
                    best_score = best_score.max(score);
                    if score < best_score - 36 || score + rem_max < min_branch {
                        break;
                    }
                }
            } else {
                for (&qb, &rb) in q_seg[..rem_n].iter().rev().zip(r_seg[..rem_n].iter().rev()) {
                    let eq = qb == rb;
                    score += if eq { match_sc } else { mm_pen };
                    best_score = best_score.max(score);
                    if score < best_score - 36 {
                        break;
                    }
                }
            }
            return best_score;
        } else {
            for d in (first_mm + 1)..max_n {
                let idx_b = max_n - 1 - d;
                let eq = q_seg[idx_b] == r_seg[idx_b];
                score += if eq { match_sc } else { mm_pen };
                mismatches += (!eq) as u32;
                consec_mm = if eq { 0 } else { consec_mm + 1 };
                max_consec_mm = max_consec_mm.max(consec_mm);
                if score >= best_score {
                    best_score = score;
                    best_len = d + 1;
                }
                if score < best_score - 36 {
                    stopped_early = true;
                    break;
                }
            }
        }
    } else {
        score = 0;
        best_score = 0;
        best_len = 0;
        mismatches = 0;
        let mut consec_mm: u32 = 0;
        max_consec_mm = 0;
        first_mm_dist = None;
        first_non_match_dist = None;
        for d in 0..max_n {
            let idx_b = max_n - 1 - d;
            let qb = q_seg[idx_b];
            let rb = r_seg[idx_b];
            if qb == b'N' {
                score += cfg.ambig_score;
                consec_mm = 0;
                if first_non_match_dist.is_none() {
                    first_non_match_dist = Some(d);
                }
                if ungapped_loss_prune
                    && score + ((qlen - 1 - d) as i32) * match_sc < min_branch
                {
                    stopped_early = true;
                    break;
                }
            } else if qb == rb {
                score += match_sc;
                consec_mm = 0;
            } else {
                score += mm_pen;
                mismatches += 1;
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
                if score < best_score - 36
                    || (ungapped_loss_prune
                        && score + ((qlen - 1 - d) as i32) * match_sc < min_branch)
                {
                    stopped_early = true;
                    break;
                }
            }
            if score >= best_score {
                best_score = score;
                best_len = d + 1;
            }
        }
    }

    if !gapped_possible {
        return best_score;
    }

    let has_to_boundary = !stopped_early
        && rlen <= qlen
        && best_len < max_n
        && (max_n - best_len) <= 3
        && score >= best_score - 12;
    let reached_end = best_len == max_n;
    let needs_gapped =
        (!reached_end && !has_to_boundary) || max_consec_mm >= 2 || mismatches >= 3;

    if needs_gapped {
        let div = if !reached_end {
            best_len
        } else {
            first_mm_dist.unwrap_or(0)
        };
        if has_small_shift_support_rev(&q_slice[..qlen - div], &r_slice[..rlen - div], !q_has_n) {
            let prefix = first_non_match_dist.unwrap_or(max_n).min(div).saturating_sub(4);
            let pref_score = (prefix as i32) * match_sc;
            let q_rem = qlen - prefix;
            let r_rem = rlen - prefix;
            let ungapped_peak = best_score - pref_score;
            let min_beat = if min_branch > 0 {
                ungapped_peak.max(min_branch.saturating_sub(pref_score).saturating_sub(1))
            } else {
                ungapped_peak
            };
            if let Some(g) = banded_gapped_prefix_impl::<false, true>(
                &q_slice[..q_rem],
                &r_slice[..r_rem],
                q_has_n,
                false,
                cfg,
                min_beat,
                0,
                dp_trace,
            ) {
                let g_total = g.score + pref_score;
                if g_total > best_score {
                    best_score = g_total;
                }
            }
        }
    }

    best_score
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
        let min_req = if best == i32::MIN {
            i32::MIN
        } else {
            best.saturating_add(1)
        };
        let sc = score_single_decoy_min_score(idx, *dc, q, q_has_n, true, min_req, cfg, work);
        if sc > best {
            best = sc;
        }
    }
    best
}

/// Score decoy candidates against a strict target threshold `min_req`, returning immediately once
/// any candidate reaches `>= min_req` (exact for strict `best_decoy > best_score` filtering).
#[allow(clippy::too_many_arguments)]
pub fn score_decoy_candidates_min_score(
    idx: &MmapIndex,
    decoys: &[DecoyCandidate],
    fwd_q: &[u8],
    rc_q: &[u8],
    q_has_n: bool,
    min_req: i32,
    cfg: &AlignConfig,
    work: &mut AlignWorkBuf,
) -> i32 {
    let mut best = i32::MIN;
    for dc in decoys {
        let q = if dc.read_is_fwd_on_decoy { fwd_q } else { rc_q };
        let sc = score_single_decoy_min_score(idx, *dc, q, q_has_n, true, min_req, cfg, work);
        if sc > best {
            best = sc;
            if best >= min_req {
                return best;
            }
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
    score_single_decoy_min_score(idx, dc, q, q_has_n, allow_gapped, i32::MIN, cfg, work)
}

/// Score one decoy candidate with exact strict lower bound `min_req`.
///
/// Whenever the true score `S >= min_req`, returns the exact same score as [`score_single_decoy`].
/// Whenever `S < min_req`, may prune early and return a value strictly `< min_req`.
#[allow(clippy::too_many_arguments)]
pub fn score_single_decoy_min_score(
    idx: &MmapIndex,
    dc: DecoyCandidate,
    q: &[u8],
    q_has_n: bool,
    allow_gapped: bool,
    min_req: i32,
    cfg: &AlignConfig,
    work: &mut AlignWorkBuf,
) -> i32 {
    let drec = &idx.decoys()[dc.decoy_id as usize];
    let dlen = drec.seq_len as usize;
    let rpos = dc.oriented_read_pos as usize;
    let doff = dc.decoy_offset as usize;
    let qlen = q.len();

    if dlen == 0 || doff > dlen || rpos > qlen {
        return i32::MIN;
    }

    let fwd_q_len = qlen - rpos;
    let rev_q_len = rpos;
    let fwd_avail = dlen - doff;
    let rev_avail = doff;

    let std_bounds = has_standard_score_bounds(cfg);
    let use_prune = std_bounds && min_req > 0;
    let max_fwd = (fwd_q_len.min(fwd_avail) as i32) * cfg.match_score;
    let max_rev = (rev_q_len.min(rev_avail) as i32) * cfg.match_score;
    let max_total = max_fwd + max_rev;

    if use_prune && max_total < min_req {
        return i32::MIN / 4;
    }

    let gapped_drop = cfg.gap_open.max(-37);
    let eff_gapped =
        cfg.enable_gapped && allow_gapped && (!use_prune || max_total + gapped_drop >= min_req);
    let decoy_base = (drec.seq_byte_offset as usize) * 4;
    let decoy_2bit = idx.decoy_seq_2bit();

    // Score forward half first with exact `min_fwd = min_req - max_rev`.
    let min_fwd = if use_prune { min_req - max_rev } else { -1 };
    let fwd_gapped = eff_gapped && (!use_prune || max_fwd + gapped_drop >= min_fwd);
    let fwd_sc = if fwd_q_len > 0 && fwd_avail > 0 {
        let fwd_pad = if fwd_gapped { 16usize } else { 0usize };
        let fwd_r_len = (fwd_q_len + fwd_pad).min(fwd_avail);
        if work.decoy_buf.len() < fwd_r_len {
            work.decoy_buf.resize(fwd_r_len, 0);
        }
        unpack_2bit_into(decoy_2bit, decoy_base + doff, &mut work.decoy_buf[..fwd_r_len]);
        score_decoy_seg_fwd(
            &q[rpos..],
            &work.decoy_buf[..fwd_r_len],
            q_has_n,
            fwd_gapped,
            min_fwd,
            cfg,
            &mut work.dp_trace,
        )
    } else {
        0
    };

    if use_prune && fwd_sc + max_rev < min_req {
        return i32::MIN / 4;
    }

    // Score backward half zero-copy (only unpacking and scanning if forward half left enough headroom).
    let rev_sc = if rev_q_len > 0 && rev_avail > 0 {
        let min_rev = if use_prune { min_req - fwd_sc } else { -1 };
        let rev_gapped = eff_gapped && (!use_prune || max_rev + gapped_drop >= min_rev);
        let rev_pad = if rev_gapped { 16usize } else { 0usize };
        let rev_start = doff.saturating_sub(rev_q_len + rev_pad);
        let rev_r_len = doff - rev_start;
        if work.decoy_buf.len() < rev_r_len {
            work.decoy_buf.resize(rev_r_len, 0);
        }
        unpack_2bit_into(
            decoy_2bit,
            decoy_base + rev_start,
            &mut work.decoy_buf[..rev_r_len],
        );
        score_decoy_seg_rev(
            &q[..rpos],
            &work.decoy_buf[..rev_r_len],
            q_has_n,
            rev_gapped,
            min_rev,
            cfg,
            &mut work.dp_trace,
        )
    } else {
        0
    };

    fwd_sc + rev_sc
}

/// Outcome of verifying one minimizer lookup slot for the discover `NO_CLIP` early-out.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub(crate) enum NoClipProbeResult {
    /// Proved `align_single_read` will achieve `score >= no_clip_thresh` on this read.
    Proven,
    /// Inline singleton `CsgNode` hit where the full read fits inside one CSG node and failed
    /// `no_clip_thresh` (and gaps cannot reach `no_clip_thresh`); a second window cannot help.
    DefiniteFail,
    /// Did not prove `NO_CLIP` at this window; caller may try another window or fall back.
    TryNextWindow,
}

/// SWAR 8-byte ungapped score check for clean uppercase `A/C/G/T` query `q` against `r`.
/// Returns `true` iff the full-length ungapped alignment scores `>= min_req` without exceeding
/// the ungapped X-drop threshold (`36`), guaranteeing `extend_from_node_anchor` scores `>= min_req`.
#[inline]
fn ungapped_score_meets(q: &[u8], r: &[u8], cfg: &AlignConfig, min_req: i32) -> bool {
    debug_assert_eq!(q.len(), r.len());
    let max_possible = (q.len() as i32) * cfg.match_score;
    let max_loss = max_possible - min_req;
    if !(0..=36).contains(&max_loss) {
        return false;
    }
    let mm_drop = cfg.match_score - cfg.mismatch_penalty;
    let amb_drop = cfg.match_score - cfg.ambig_score;
    let mut loss = 0i32;
    let qc = q.chunks_exact(8);
    let qr = qc.remainder();
    let rc = r.chunks_exact(8);
    let rr = rc.remainder();
    for (x, y) in qc.zip(rc) {
        let mut diff = u64::from_le_bytes(x.try_into().unwrap())
            ^ u64::from_le_bytes(y.try_into().unwrap());
        while diff != 0 {
            let lane = (diff.trailing_zeros() >> 3) as usize;
            loss += if y[lane] == b'N' { amb_drop } else { mm_drop };
            if loss > max_loss {
                return false;
            }
            diff &= !(0xFFu64 << (lane * 8));
        }
    }
    for (&qb, &rb) in qr.iter().zip(rr.iter()) {
        if qb != rb {
            loss += if rb == b'N' { amb_drop } else { mm_drop };
            if loss > max_loss {
                return false;
            }
        }
    }
    true
}

#[allow(clippy::too_many_arguments)]
fn exact_spliced_fwd(
    is_pos_strand: bool,
    nodes: &[NodeRecord],
    gene_seq: &[u8],
    anno_jncs: &[crate::index::AnnoJunctionRecord],
    node_id: u16,
    node_off: u32,
    rpos: u32,
    q: &[u8],
    min_anno_overhang: u32,
    allow_1bp_clip: bool,
    depth: usize,
) -> Option<u32> {
    let q_len = q.len();
    let rpos_u = rpos as usize;
    let rem_q = q_len - rpos_u;
    if rem_q == 0 {
        return Some(0);
    }
    let nd = &nodes[node_id as usize];
    let avail_ref = (nd.len.saturating_sub(node_off)) as usize;
    let s0 = (nd.gene_seq_offset + node_off) as usize;

    if rem_q <= avail_ref {
        if q[rpos_u..] == gene_seq[s0..s0 + rem_q] {
            return Some(0);
        }
        if allow_1bp_clip
            && rem_q >= 2
            && q[rpos_u..q_len - 1] == gene_seq[s0..s0 + rem_q - 1]
        {
            return Some(1);
        }
        return None;
    }

    if avail_ref > 0 && q[rpos_u..rpos_u + avail_ref] != gene_seq[s0..s0 + avail_ref] {
        return None;
    }

    let next_rpos = rpos + avail_ref as u32;
    let rem_after = (q_len as u32) - next_rpos;
    if depth >= MAX_SPLICE_DEPTH {
        return None;
    }

    let next_idx = (node_id as usize) + 1;
    if next_idx < nodes.len() && nodes_contiguous_rec(nd, &nodes[next_idx], is_pos_strand) {
        if let Some(clip) = exact_spliced_fwd(
            is_pos_strand,
            nodes,
            gene_seq,
            anno_jncs,
            next_idx as u16,
            0,
            next_rpos,
            q,
            min_anno_overhang,
            allow_1bp_clip,
            depth,
        ) {
            return Some(clip);
        }
    }

    if nd.right_edge().is_donor() && rem_after >= min_anno_overhang {
        let first_qb = q[next_rpos as usize];
        let j_start = anno_jncs.partition_point(|j| j.src_node < node_id);
        for j in &anno_jncs[j_start..] {
            if j.src_node != node_id {
                break;
            }
            let dst = j.dst_node;
            if dst <= node_id {
                continue;
            }
            let dnd = &nodes[dst as usize];
            if dnd.len == 0 || gene_seq[dnd.gene_seq_offset as usize] != first_qb {
                continue;
            }
            if let Some(clip) = exact_spliced_fwd(
                is_pos_strand,
                nodes,
                gene_seq,
                anno_jncs,
                dst,
                0,
                next_rpos,
                q,
                min_anno_overhang,
                allow_1bp_clip,
                depth + 1,
            ) {
                let rem_slice = &q[next_rpos as usize..];
                let (q_msb, q_msb_len) = encode_flank_msb(rem_slice);
                if rem_after.saturating_sub(clip) >= min_anno_overhang
                    && (clip == 0 || rem_after >= 7)
                    && flank_matches_acceptor(dnd, rem_slice, q_msb, q_msb_len, true, rem_after, min_anno_overhang)
                {
                    return Some(clip);
                }
            }
        }
    }

    None
}

#[allow(clippy::too_many_arguments)]
fn exact_spliced_rev(
    is_pos_strand: bool,
    nodes: &[NodeRecord],
    gene_seq: &[u8],
    anno_jncs_by_dst: &[crate::index::AnnoJunctionRecord],
    node_id: u16,
    node_off: u32,
    rpos: u32,
    q: &[u8],
    min_anno_overhang: u32,
    allow_1bp_clip: bool,
    depth: usize,
) -> Option<u32> {
    let rem_q = rpos as usize;
    if rem_q == 0 {
        return Some(0);
    }
    let nd = &nodes[node_id as usize];
    let avail_ref = node_off as usize;
    let s_end = (nd.gene_seq_offset + node_off) as usize;

    if rem_q <= avail_ref {
        let s0 = s_end - rem_q;
        if q[..rem_q] == gene_seq[s0..s_end] {
            return Some(0);
        }
        if allow_1bp_clip && rem_q >= 2 && q[1..rem_q] == gene_seq[s0 + 1..s_end] {
            return Some(1);
        }
        return None;
    }

    if avail_ref > 0 && q[rem_q - avail_ref..rem_q] != gene_seq[s_end - avail_ref..s_end] {
        return None;
    }

    let next_rpos = rpos - avail_ref as u32;
    let rem_before = next_rpos;
    if depth >= MAX_SPLICE_DEPTH {
        return None;
    }

    if node_id > 0 {
        let prev_idx = (node_id as usize) - 1;
        if nodes_contiguous_rec(&nodes[prev_idx], nd, is_pos_strand) {
            if let Some(clip) = exact_spliced_rev(
                is_pos_strand,
                nodes,
                gene_seq,
                anno_jncs_by_dst,
                prev_idx as u16,
                nodes[prev_idx].len,
                next_rpos,
                q,
                min_anno_overhang,
                allow_1bp_clip,
                depth,
            ) {
                return Some(clip);
            }
        }
    }

    if nd.left_edge().is_acceptor() && rem_before >= min_anno_overhang {
        let last_qb = q[(next_rpos - 1) as usize];
        let j_start = anno_jncs_by_dst.partition_point(|j| j.dst_node < node_id);
        for j in &anno_jncs_by_dst[j_start..] {
            if j.dst_node != node_id {
                break;
            }
            let src = j.src_node;
            if src >= node_id {
                break;
            }
            let snd = &nodes[src as usize];
            if snd.len == 0
                || gene_seq[(snd.gene_seq_offset + snd.len - 1) as usize] != last_qb
            {
                continue;
            }
            if let Some(clip) = exact_spliced_rev(
                is_pos_strand,
                nodes,
                gene_seq,
                anno_jncs_by_dst,
                src,
                snd.len,
                next_rpos,
                q,
                min_anno_overhang,
                allow_1bp_clip,
                depth + 1,
            ) {
                let rem_slice = &q[..next_rpos as usize];
                let (q_lsb, q_lsb_len) = encode_flank_lsb_from_end(rem_slice);
                if rem_before.saturating_sub(clip) >= min_anno_overhang
                    && (clip == 0 || rem_before >= 7)
                    && flank_matches_donor(snd, rem_slice, q_lsb, q_lsb_len, true, rem_before, min_anno_overhang)
                {
                    return Some(clip);
                }
            }
        }
    }

    None
}

/// Verify whether a single minimizer table `slot` (from a clean window of `raw_clean`) proves
/// `align_single_read` will score `>= no_clip_thresh` on `raw_clean`.
///
/// Only accepts inline singletons or multi-hit postings with `csg_cnt <= STRICT_CSG_CUTOFF` (16),
/// guaranteeing the minimizer survives `screen_batch_slots`. Note that this single-window probe
/// is exact modulo `max_gene_candidates` / `MAX_ANCHORS_PER_CAND` saturation in `align_single_read`
/// (if a repetitive read saturates candidate slots, proving a near-full-length annotated match
/// still correctly suppresses emitting spurious clips).
#[allow(clippy::too_many_arguments)]
pub(crate) fn verify_no_clip_slot(
    idx: &MmapIndex,
    raw_clean: &[u8],
    m: ReadMinimizer,
    slot: u64,
    k32: u32,
    allow_sense: bool,
    allow_anti: bool,
    no_clip_thresh: i32,
    cfg: &AlignConfig,
    rc_buf: &mut Vec<u8>,
    work: &mut AlignWorkBuf,
) -> NoClipProbeResult {
    let single_arr: [PackedSeedHit; 1];
    let is_inline = (slot >> 63) == 0;
    let hits: &[PackedSeedHit] = if is_inline {
        single_arr = [PackedSeedHit(slot & !SLOT_HAS_DECOY_BIT)];
        &single_arr
    } else {
        let (off, csg_cnt, _, _) = unpack_csg_multi_slot(slot);
        if csg_cnt == 0 || csg_cnt > STRICT_CSG_CUTOFF {
            return NoClipProbeResult::TryNextWindow;
        }
        &idx.minimizer_table().postings[off..off + csg_cnt]
    };

    let q_len_u = raw_clean.len();
    let q_len = q_len_u as u32;
    let max_possible = (q_len as i32) * cfg.match_score;
    let mm_drop = (cfg.match_score - cfg.mismatch_penalty).max(1);
    let allow_1bp_clip = max_possible - cfg.match_score >= no_clip_thresh;
    let max_end_clips = if allow_1bp_clip { 1u32 } else { 0u32 };
    let allow_mismatches = no_clip_thresh <= max_possible - mm_drop;

    let mut rc_ready = false;
    let mut spliced_ext_tries = 0usize;
    let mut had_strand_hit = false;
    let mut all_fit_single_node = true;

    for &hit in hits {
        match hit.kind() {
            SeedHitKind::CsgNode => {
                let (gene_id, node_id, node_offset, hit_rc) = hit.unpack_csg_node();
                let read_is_sense = m.is_rc == hit_rc;
                if (read_is_sense && !allow_sense) || (!read_is_sense && !allow_anti) {
                    continue;
                }
                had_strand_hit = true;
                let q: &[u8] = if read_is_sense {
                    raw_clean
                } else {
                    if !rc_ready {
                        rc_buf.resize(q_len_u, 0);
                        for (dst, &b) in rc_buf.iter_mut().zip(raw_clean.iter().rev()) {
                            *dst = ASCII_RC_NORM[b as usize];
                        }
                        rc_ready = true;
                    }
                    rc_buf
                };
                let oriented_read_pos = if read_is_sense {
                    m.pos
                } else {
                    q_len - (m.pos + k32)
                };

                let nodes = idx.gene_nodes(gene_id);
                let Some(nd) = nodes.get(node_id as usize) else {
                    all_fit_single_node = false;
                    continue;
                };
                let gene_seq = idx.gene_seq(gene_id);

                // 1. Single-node exact / 1-bp terminal clip / ungapped mismatch fast path
                if node_offset >= oriented_read_pos {
                    let start_off = node_offset - oriented_read_pos;
                    if start_off + q_len <= nd.len {
                        let s0 = (nd.gene_seq_offset + start_off) as usize;
                        let r_slice = &gene_seq[s0..s0 + q_len_u];
                        if q == r_slice {
                            return NoClipProbeResult::Proven;
                        }
                        if allow_1bp_clip
                            && q_len_u >= 2
                            && ((oriented_read_pos >= 1 && q[1..] == r_slice[1..])
                                || q[..q_len_u - 1] == r_slice[..q_len_u - 1])
                        {
                            return NoClipProbeResult::Proven;
                        }
                        if allow_mismatches && ungapped_score_meets(q, r_slice, cfg, no_clip_thresh)
                        {
                            return NoClipProbeResult::Proven;
                        }
                        if is_inline && no_clip_thresh > max_possible + cfg.gap_open {
                            return NoClipProbeResult::DefiniteFail;
                        }
                        continue;
                    }
                }
                all_fit_single_node = false;

                // 2. Contiguous multi-node exon fast path (single memcmp across AA/AD/RI nodes)
                let is_pos = idx.genes()[gene_id as usize].is_pos_strand();
                let mut left_need = oriented_read_pos.saturating_sub(node_offset);
                let mut lo = node_id as usize;
                while left_need > 0
                    && lo > 0
                    && nodes_contiguous_rec(&nodes[lo - 1], &nodes[lo], is_pos)
                    && nodes[lo - 1].gene_seq_offset + nodes[lo - 1].len == nodes[lo].gene_seq_offset
                {
                    lo -= 1;
                    left_need = left_need.saturating_sub(nodes[lo].len);
                }
                let mut right_need =
                    (q_len - oriented_read_pos).saturating_sub(nd.len.saturating_sub(node_offset));
                let mut hi = node_id as usize;
                while right_need > 0
                    && hi + 1 < nodes.len()
                    && nodes_contiguous_rec(&nodes[hi], &nodes[hi + 1], is_pos)
                    && nodes[hi].gene_seq_offset + nodes[hi].len == nodes[hi + 1].gene_seq_offset
                {
                    hi += 1;
                    right_need = right_need.saturating_sub(nodes[hi].len);
                }
                if left_need == 0 && right_need == 0 {
                    let anchor_gene_off = (nd.gene_seq_offset + node_offset) as usize;
                    let s0 = anchor_gene_off - (oriented_read_pos as usize);
                    let r_slice = &gene_seq[s0..s0 + q_len_u];
                    if q == r_slice {
                        return NoClipProbeResult::Proven;
                    }
                    if allow_1bp_clip
                        && q_len_u >= 2
                        && ((oriented_read_pos >= 1 && q[1..] == r_slice[1..])
                            || q[..q_len_u - 1] == r_slice[..q_len_u - 1])
                    {
                        return NoClipProbeResult::Proven;
                    }
                }

                // 3. Zero-allocation exact / 1-bp-end-clip annotated-spliced verification
                let anno_jncs = idx.gene_anno_junctions(gene_id);
                let anno_jncs_by_dst = idx.gene_anno_junctions_by_dst(gene_id);
                let spliced_ok = if oriented_read_pos <= q_len - oriented_read_pos {
                    exact_spliced_rev(
                        is_pos,
                        nodes,
                        gene_seq,
                        anno_jncs_by_dst,
                        node_id,
                        node_offset,
                        oriented_read_pos,
                        q,
                        cfg.min_anno_overhang,
                        allow_1bp_clip,
                        0,
                    )
                    .and_then(|c_rev| {
                        exact_spliced_fwd(
                            is_pos,
                            nodes,
                            gene_seq,
                            anno_jncs,
                            node_id,
                            node_offset,
                            oriented_read_pos,
                            q,
                            cfg.min_anno_overhang,
                            allow_1bp_clip && c_rev == 0,
                            0,
                        )
                        .map(|c_fwd| c_rev + c_fwd <= max_end_clips)
                    })
                    .unwrap_or(false)
                } else {
                    exact_spliced_fwd(
                        is_pos,
                        nodes,
                        gene_seq,
                        anno_jncs,
                        node_id,
                        node_offset,
                        oriented_read_pos,
                        q,
                        cfg.min_anno_overhang,
                        allow_1bp_clip,
                        0,
                    )
                    .and_then(|c_fwd| {
                        exact_spliced_rev(
                            is_pos,
                            nodes,
                            gene_seq,
                            anno_jncs_by_dst,
                            node_id,
                            node_offset,
                            oriented_read_pos,
                            q,
                            cfg.min_anno_overhang,
                            allow_1bp_clip && c_fwd == 0,
                            0,
                        )
                        .map(|c_rev| c_rev + c_fwd <= max_end_clips)
                    })
                    .unwrap_or(false)
                };
                if spliced_ok {
                    return NoClipProbeResult::Proven;
                }

                // 4. Exact spliced mismatch fallback (preserves `cfg.enable_gapped` for parity with
                //    `align_single_read`, since gapped DP can alter `to_boundary` crossing decisions)
                if allow_mismatches && spliced_ext_tries < 2 {
                    spliced_ext_tries += 1;
                    if let Some(aln) = extend_from_node_anchor_inner(
                        gene_id,
                        read_is_sense,
                        is_pos,
                        nodes,
                        gene_seq,
                        anno_jncs,
                        anno_jncs_by_dst,
                        node_id,
                        node_offset,
                        oriented_read_pos,
                        q,
                        false,
                        true,
                        no_clip_thresh,
                        cfg,
                        work,
                    ) {
                        if aln.score >= no_clip_thresh {
                            return NoClipProbeResult::Proven;
                        }
                    }
                }
            }
            SeedHitKind::AnnoJunction => {
                let (gene_id, local_jnc_idx, left_overhang, hit_rc) = hit.unpack_anno_junction();
                let read_is_sense = m.is_rc == hit_rc;
                if (read_is_sense && !allow_sense) || (!read_is_sense && !allow_anti) {
                    continue;
                }
                all_fit_single_node = false;
                let oriented_pos = if read_is_sense {
                    m.pos
                } else {
                    q_len - (m.pos + k32)
                };
                let oriented_jnc_pos = oriented_pos + (left_overhang as u32);
                let rem_right = q_len.saturating_sub(oriented_jnc_pos);
                if oriented_jnc_pos < cfg.min_anno_overhang || rem_right < cfg.min_anno_overhang {
                    continue;
                }
                let anno_jncs = idx.gene_anno_junctions(gene_id);
                let Some(jnc) = anno_jncs.get(local_jnc_idx as usize) else {
                    continue;
                };
                if jnc.dst_node <= jnc.src_node {
                    continue;
                }
                let q: &[u8] = if read_is_sense {
                    raw_clean
                } else {
                    if !rc_ready {
                        rc_buf.resize(q_len_u, 0);
                        for (dst, &b) in rc_buf.iter_mut().zip(raw_clean.iter().rev()) {
                            *dst = ASCII_RC_NORM[b as usize];
                        }
                        rc_ready = true;
                    }
                    rc_buf
                };
                let nodes = idx.gene_nodes(gene_id);
                let gene_seq = idx.gene_seq(gene_id);
                let is_pos = idx.genes()[gene_id as usize].is_pos_strand();
                let anno_jncs_by_dst = idx.gene_anno_junctions_by_dst(gene_id);
                let src_len = nodes[jnc.src_node as usize].len;

                let spliced_ok = exact_spliced_rev(
                    is_pos,
                    nodes,
                    gene_seq,
                    anno_jncs_by_dst,
                    jnc.src_node,
                    src_len,
                    oriented_jnc_pos,
                    q,
                    cfg.min_anno_overhang,
                    allow_1bp_clip,
                    0,
                )
                .and_then(|c_rev| {
                    if oriented_jnc_pos.saturating_sub(c_rev) < cfg.min_anno_overhang {
                        return None;
                    }
                    exact_spliced_fwd(
                        is_pos,
                        nodes,
                        gene_seq,
                        anno_jncs,
                        jnc.dst_node,
                        0,
                        oriented_jnc_pos,
                        q,
                        cfg.min_anno_overhang,
                        allow_1bp_clip && c_rev == 0,
                        0,
                    )
                    .map(|c_fwd| {
                        c_rev + c_fwd <= max_end_clips
                            && rem_right.saturating_sub(c_fwd) >= cfg.min_anno_overhang
                    })
                })
                .unwrap_or(false);
                if spliced_ok {
                    return NoClipProbeResult::Proven;
                }

                if allow_mismatches && spliced_ext_tries < 2 {
                    spliced_ext_tries += 1;
                    if let Some(aln) = extend_from_jnc_anchor(
                        gene_id,
                        read_is_sense,
                        is_pos,
                        nodes,
                        gene_seq,
                        anno_jncs,
                        anno_jncs_by_dst,
                        jnc.src_node,
                        jnc.dst_node,
                        oriented_jnc_pos,
                        q,
                        false,
                        no_clip_thresh,
                        cfg,
                        work,
                    ) {
                        if aln.score >= no_clip_thresh {
                            return NoClipProbeResult::Proven;
                        }
                    }
                }
            }
            SeedHitKind::Decoy => {}
        }
    }

    if had_strand_hit && all_fit_single_node && no_clip_thresh > max_possible + cfg.gap_open {
        return NoClipProbeResult::DefiniteFail;
    }

    NoClipProbeResult::TryNextWindow
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::EdgeType;
    use crate::index::AnnoJunctionRecord;

    fn make_node(
        gene_seq_offset: u32,
        genomic_coord: u32,
        len: u32,
        left_edge: EdgeType,
        right_edge: EdgeType,
    ) -> NodeRecord {
        NodeRecord {
            gene_seq_offset,
            genomic_coord,
            len,
            acceptor_flank_2bit: 0,
            donor_flank_2bit: 0,
            edges_packed: (left_edge as u8) | ((right_edge as u8) << 4),
            splice_meta: 0,
            acceptor_flank_len: 0,
            donor_flank_len: 0,
        }
    }

    #[test]
    fn test_swar_fwd_and_rev_ref_n_xdrop_parity() {
        // Adversarial counterexample: 10 matches + 1 mismatch + 39 reference 'N's + 100 matches.
        // Score drops to 10*2 - 4 - 39 = -23 (< best_score - 36 = -16) across the ref 'N' run,
        // then recovers on matches to 177. Matches MUST NOT trigger X-drop after ref 'N' runs.
        let cfg = AlignConfig::default();
        let q = vec![b'A'; 150];
        let mut r_fwd = vec![b'A'; 150];
        r_fwd[10] = b'C';
        for b in &mut r_fwd[11..50] {
            *b = b'N';
        }

        let mut dp1 = Vec::new();
        let mut dp2 = Vec::new();
        let (peak_fast, tb_fast) =
            align_node_segment_fwd(&q, &r_fwd, false, true, false, 0, &cfg, &mut dp1);
        // Setting `q_has_n = true` on a clean query forces `scan_ungapped_fallback_fwd`.
        let (peak_fb, tb_fb) =
            align_node_segment_fwd(&q, &r_fwd, true, true, false, 0, &cfg, &mut dp2);
        assert_eq!(peak_fast, peak_fb);
        assert_eq!(tb_fast, tb_fb);
        assert_eq!(peak_fast.score, 177);
        assert_eq!(peak_fast.read_used, 150);

        // Also test with ungapped_loss_prune = true (min_branch = 100, max_loss = 200).
        let (peak_fast_p, tb_fast_p) =
            align_node_segment_fwd(&q, &r_fwd, false, true, false, 100, &cfg, &mut dp1);
        let (peak_fb_p, tb_fb_p) =
            align_node_segment_fwd(&q, &r_fwd, true, true, false, 100, &cfg, &mut dp2);
        assert_eq!(peak_fast_p, peak_fb_p);
        assert_eq!(tb_fast_p, tb_fb_p);
        assert_eq!(peak_fast_p.score, 177);

        // Mirror the exact same counterexample for `extend_backward`.
        let mut r_rev = r_fwd.clone();
        r_rev.reverse();
        let nodes = [make_node(0, 1000, r_rev.len() as u32, EdgeType::SL, EdgeType::RS)];
        let mut work1 = AlignWorkBuf::default();
        let mut work2 = AlignWorkBuf::default();
        let br_fast = extend_backward(
            true,
            &nodes,
            &r_rev,
            &[],
            0,
            r_rev.len() as u32,
            q.len() as u32,
            &q,
            false,
            0,
            &cfg,
            &mut work1,
            0,
        );
        let br_fb = extend_backward(
            true,
            &nodes,
            &r_rev,
            &[],
            0,
            r_rev.len() as u32,
            q.len() as u32,
            &q,
            true,
            0,
            &cfg,
            &mut work2,
            0,
        );
        assert_eq!(br_fast.score, br_fb.score);
        assert_eq!(br_fast.soft_clip, br_fb.soft_clip);
        assert_eq!(br_fast.segs, br_fb.segs);
        assert_eq!(br_fast.score, 177);

        // Backward with ungapped_loss_prune = true (disable gapped, tight-ish min_branch = 100).
        let mut cfg_ng = cfg.clone();
        cfg_ng.enable_gapped = false;
        let br_fast_p = extend_backward(
            true,
            &nodes,
            &r_rev,
            &[],
            0,
            r_rev.len() as u32,
            q.len() as u32,
            &q,
            false,
            100,
            &cfg_ng,
            &mut work1,
            0,
        );
        let br_fb_p = extend_backward(
            true,
            &nodes,
            &r_rev,
            &[],
            0,
            r_rev.len() as u32,
            q.len() as u32,
            &q,
            true,
            100,
            &cfg_ng,
            &mut work2,
            0,
        );
        assert_eq!(br_fast_p.score, br_fb_p.score);
        assert_eq!(br_fast_p.soft_clip, br_fb_p.soft_clip);
        assert_eq!(br_fast_p.segs, br_fb_p.segs);
    }

    #[test]
    fn test_swar_vs_fallback_randomized_exhaustive() {
        const ACGT: [u8; 4] = *b"ACGT";
        let mut rng: u64 = 0x5EED_CAFE_1234_5678;
        let mut next_u64 = || {
            rng ^= rng << 13;
            rng ^= rng >> 7;
            rng ^= rng << 17;
            rng
        };

        let configs = [
            AlignConfig::default(),
            AlignConfig {
                match_score: 3,
                mismatch_penalty: -5,
                ambig_score: -2,
                ..Default::default()
            },
            AlignConfig {
                match_score: 1,
                mismatch_penalty: -3,
                ambig_score: -1,
                enable_gapped: false,
                ..Default::default()
            },
            AlignConfig {
                match_score: 0,
                mismatch_penalty: -4,
                ambig_score: -1,
                enable_gapped: false,
                ..Default::default()
            },
        ];

        let mut dp1 = Vec::new();
        let mut dp2 = Vec::new();
        let mut work1 = AlignWorkBuf::default();
        let mut work2 = AlignWorkBuf::default();

        for case in 0..400usize {
            let cfg = &configs[case % configs.len()];
            let q_len = 1 + (next_u64() as usize % 96);
            let r_len = 1 + (next_u64() as usize % 96);
            let mut q = vec![0u8; q_len];
            let mut r = vec![0u8; r_len];
            for qb in &mut q {
                *qb = ACGT[(next_u64() as usize) & 3];
            }
            let mm_pct = next_u64() % 40;
            let n_pct = next_u64() % 30;
            for i in 0..r_len {
                let roll = next_u64() % 100;
                if i < q_len && roll >= mm_pct + n_pct {
                    r[i] = q[i];
                } else if roll < n_pct {
                    r[i] = b'N';
                } else {
                    r[i] = ACGT[(next_u64() as usize) & 3];
                }
            }
            // Occasionally inject a long ref-'N' run to stress X-drop boundary recovery.
            if case % 5 == 0 && r_len > 25 {
                let n_start = (next_u64() as usize) % (r_len - 20);
                let n_len = (1 + (next_u64() as usize) % 45).min(r_len - n_start);
                for b in &mut r[n_start..n_start + n_len] {
                    *b = b'N';
                }
            }

            let min_branch = match case % 4 {
                0 => 0,
                1 => (q_len as i32) * cfg.match_score - 12,
                2 => (q_len as i32) * cfg.match_score - 48,
                _ => ((q_len as i32) * cfg.match_score) / 2,
            };
            let allow_gapped = (case & 1) == 0;

            let (p_fast, tb_fast) = align_node_segment_fwd(
                &q,
                &r,
                false,
                true,
                allow_gapped,
                min_branch,
                cfg,
                &mut dp1,
            );
            let (p_fb, tb_fb) = align_node_segment_fwd(
                &q,
                &r,
                true,
                true,
                allow_gapped,
                min_branch,
                cfg,
                &mut dp2,
            );
            assert_eq!(p_fast, p_fb, "fwd peak mismatch on case {case}");
            assert_eq!(tb_fast, tb_fb, "fwd to_boundary mismatch on case {case}");

            let nodes = [make_node(0, 1000, r.len() as u32, EdgeType::SL, EdgeType::RS)];
            let b_fast = extend_backward(
                true,
                &nodes,
                &r,
                &[],
                0,
                r.len() as u32,
                q.len() as u32,
                &q,
                false,
                min_branch,
                cfg,
                &mut work1,
                0,
            );
            let b_fb = extend_backward(
                true,
                &nodes,
                &r,
                &[],
                0,
                r.len() as u32,
                q.len() as u32,
                &q,
                true,
                min_branch,
                cfg,
                &mut work2,
                0,
            );
            assert_eq!(b_fast.score, b_fb.score, "rev score mismatch on case {case}");
            assert_eq!(
                b_fast.soft_clip, b_fb.soft_clip,
                "rev soft_clip mismatch on case {case}"
            );
            assert_eq!(b_fast.segs, b_fb.segs, "rev segs mismatch on case {case}");
        }
    }

    #[test]
    fn test_exact_spliced_1bp_clip_requires_7bp_overhang() {
        // Two spliced exons: Node 0 (20 bp, donor LR) -> Node 1 (20 bp, acceptor LR).
        let seq0 = b"ACGTACGTACGTACGTACGT";
        let seq1 = b"TGACTGACTGACTGACTGAC";
        let mut gene_seq = Vec::new();
        gene_seq.extend_from_slice(seq0);
        gene_seq.extend_from_slice(seq1);
        let nodes = [
            make_node(0, 1000, 20, EdgeType::SL, EdgeType::LR),
            make_node(20, 2000, 20, EdgeType::LR, EdgeType::RS),
        ];
        let jncs = [AnnoJunctionRecord {
            src_node: 0,
            dst_node: 1,
            flags: 0,
            tx_support: 1,
        }];

        // 5-bp overhang into Node 1 ending with a 1-bp terminal mismatch:
        // even with min_anno_overhang=4, flank_matches_acceptor rejects 1 mm when compared < 7.
        let mut q_short = Vec::new();
        q_short.extend_from_slice(seq0);
        q_short.extend_from_slice(b"TGACA"); // 4 matches + 1 terminal mismatch (rem_after = 5 < 7)
        assert_eq!(
            exact_spliced_fwd(true, &nodes, &gene_seq, &jncs, 0, 0, 0, &q_short, 4, true, 0),
            None
        );

        // 7-bp overhang with 1-bp terminal mismatch satisfies compared >= 7 => Some(1).
        let mut q_ok = Vec::new();
        q_ok.extend_from_slice(seq0);
        q_ok.extend_from_slice(b"TGACTGC"); // 6 matches + 1 terminal mismatch (rem_after = 7)
        assert_eq!(
            exact_spliced_fwd(true, &nodes, &gene_seq, &jncs, 0, 0, 0, &q_ok, 4, true, 0),
            Some(1)
        );

        // Mirror for exact_spliced_rev: 5-bp left overhang into Node 0 (ends in TACGT) with 1-bp leading mismatch.
        let mut q_rev_short = Vec::new();
        q_rev_short.extend_from_slice(b"CACGT"); // 1 leading mismatch + 4 matches (rem_before = 5 < 7)
        q_rev_short.extend_from_slice(seq1);
        assert_eq!(
            exact_spliced_rev(
                true,
                &nodes,
                &gene_seq,
                &jncs,
                1,
                20,
                q_rev_short.len() as u32,
                &q_rev_short,
                4,
                true,
                0,
            ),
            None
        );

        let mut q_rev_ok = Vec::new();
        q_rev_ok.extend_from_slice(b"AGTACGT"); // 1 leading mismatch + 6 matches (rem_before = 7)
        q_rev_ok.extend_from_slice(seq1);
        assert_eq!(
            exact_spliced_rev(
                true,
                &nodes,
                &gene_seq,
                &jncs,
                1,
                20,
                q_rev_ok.len() as u32,
                &q_rev_ok,
                4,
                true,
                0,
            ),
            Some(1)
        );
    }

    #[test]
    fn test_exact_spliced_short_contiguous_node_flank_parity() {
        // Forward: Node 0 (20 bp) -> Node 1 (6 bp, LR/LL, contiguous with Node 2) -> Node 3 (12 bp).
        // Node 1's 16-bp acceptor_flank_2bit extends into Node 2 ("ACGTAC" + "TTTTTTTTTT"),
        // whereas the read splices Node 1 -> Node 3 ("ACGTAC" + "GGGGGGGGGGGG").
        // Both extend_forward and exact_spliced_fwd must reject the 0 -> 1 jump via flank_matches_acceptor.
        let s0 = b"CCCCCCCCCCCCCCCCCCCC"; // 20
        let s1 = b"ACGTAC"; // 6
        let s2 = b"TTTTTTTTTTTTTTTTTTTT"; // 20 (contiguous with s1)
        let s3 = b"GGGGGGGGGGGG"; // 12
        let mut gene_seq = Vec::new();
        gene_seq.extend_from_slice(s0);
        gene_seq.extend_from_slice(s1);
        gene_seq.extend_from_slice(s2);
        gene_seq.extend_from_slice(s3);

        let (acc1_2bit, acc1_len) = encode_flank_msb(b"ACGTACTTTTTTTTTT");
        let (acc3_2bit, acc3_len) = encode_flank_msb(s3);
        let mut n1 = make_node(20, 2000, 6, EdgeType::LR, EdgeType::LL);
        n1.acceptor_flank_2bit = acc1_2bit;
        n1.acceptor_flank_len = acc1_len;
        let mut n3 = make_node(46, 3000, 12, EdgeType::LR, EdgeType::RS);
        n3.acceptor_flank_2bit = acc3_2bit;
        n3.acceptor_flank_len = acc3_len;
        let nodes = [
            make_node(0, 1000, 20, EdgeType::SL, EdgeType::LR),
            n1,
            make_node(26, 2006, 20, EdgeType::LL, EdgeType::LR),
            n3,
        ];
        let jncs = [
            AnnoJunctionRecord {
                src_node: 0,
                dst_node: 1,
                flags: 0,
                tx_support: 1,
            },
            AnnoJunctionRecord {
                src_node: 1,
                dst_node: 3,
                flags: 0,
                tx_support: 1,
            },
        ];

        let mut q_fwd = Vec::new();
        q_fwd.extend_from_slice(s0);
        q_fwd.extend_from_slice(s1);
        q_fwd.extend_from_slice(s3);
        assert_eq!(
            exact_spliced_fwd(true, &nodes, &gene_seq, &jncs, 0, 0, 0, &q_fwd, 8, false, 0),
            None,
            "exact_spliced_fwd must match extend_forward's flank_matches_acceptor rejection on <16 bp LL node"
        );

        // Reverse mirror: Node 0 (12 bp) -> Node 2 (6 bp, RR/LR, contiguous with Node 1) -> Node 3 (20 bp).
        // Node 2's 16-bp donor_flank_2bit extends backward into Node 1 ("TTTTTTTTTT" + "ACGTAC"),
        // whereas the read splices Node 0 ("GGGGGGGGGGGG") -> Node 2 ("ACGTAC") -> Node 3.
        let r0 = b"GGGGGGGGGGGG"; // 12
        let r1 = b"TTTTTTTTTTTTTTTTTTTT"; // 20
        let r2 = b"ACGTAC"; // 6 (contiguous after r1)
        let r3 = b"CCCCCCCCCCCCCCCCCCCC"; // 20
        let mut gene_seq_rev = Vec::new();
        gene_seq_rev.extend_from_slice(r0);
        gene_seq_rev.extend_from_slice(r1);
        gene_seq_rev.extend_from_slice(r2);
        gene_seq_rev.extend_from_slice(r3);

        let (don2_2bit, don2_len) = encode_flank_lsb_from_end(b"TTTTTTTTTTACGTAC");
        let (don0_2bit, don0_len) = encode_flank_lsb_from_end(r0);
        let mut rn0 = make_node(0, 1000, 12, EdgeType::SL, EdgeType::LR);
        rn0.donor_flank_2bit = don0_2bit;
        rn0.donor_flank_len = don0_len;
        let mut rn2 = make_node(32, 2020, 6, EdgeType::RR, EdgeType::LR);
        rn2.donor_flank_2bit = don2_2bit;
        rn2.donor_flank_len = don2_len;
        let nodes_rev = [
            rn0,
            make_node(12, 2000, 20, EdgeType::LR, EdgeType::RR),
            rn2,
            make_node(38, 3000, 20, EdgeType::LR, EdgeType::RS),
        ];
        // Sorted by (dst_node, src_node)
        let jncs_by_dst = [
            AnnoJunctionRecord {
                src_node: 0,
                dst_node: 2,
                flags: 0,
                tx_support: 1,
            },
            AnnoJunctionRecord {
                src_node: 2,
                dst_node: 3,
                flags: 0,
                tx_support: 1,
            },
        ];

        let mut q_rev = Vec::new();
        q_rev.extend_from_slice(r0);
        q_rev.extend_from_slice(r2);
        q_rev.extend_from_slice(r3);
        assert_eq!(
            exact_spliced_rev(
                true,
                &nodes_rev,
                &gene_seq_rev,
                &jncs_by_dst,
                3,
                20,
                q_rev.len() as u32,
                &q_rev,
                8,
                false,
                0,
            ),
            None,
            "exact_spliced_rev must match extend_backward's flank_matches_donor rejection on <16 bp RR node"
        );
    }

    #[test]
    fn test_milestone0_anchor_side_overhang_and_gapped_ambig_n_counts() {
        // 1. Anchor-side minimum splice overhang:
        //    Node 0 (len 40) --anno jnc--> Node 1 (len 40).
        //    Read matches only 3 bp of Node 0 (at anchor) + 37 bp of Node 1!
        //    With min_anno_overhang = 8, extend_from_node_anchor must reject the 3 bp anchor-side overhang!
        let n0_seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTTTTT"; // 40
        let n1_seq = b"GGGGCCCCAAAATTTTGGGGCCCCAAAATTTTGGGGCCCC"; // 40
        let mut gene_seq = Vec::new();
        gene_seq.extend_from_slice(n0_seq);
        gene_seq.extend_from_slice(n1_seq);

        let (acc1_2bit, acc1_len) = encode_flank_msb(n1_seq);
        let (don0_2bit, don0_len) = encode_flank_lsb_from_end(n0_seq);
        let mut n0 = make_node(0, 100, 40, EdgeType::SL, EdgeType::LR);
        n0.donor_flank_2bit = don0_2bit;
        n0.donor_flank_len = don0_len;
        let mut n1 = make_node(40, 500, 40, EdgeType::LR, EdgeType::RS);
        n1.acceptor_flank_2bit = acc1_2bit;
        n1.acceptor_flank_len = acc1_len;
        let nodes = [n0, n1];
        let jncs = [AnnoJunctionRecord {
            src_node: 0,
            dst_node: 1,
            flags: 0,
            tx_support: 1,
        }];

        // Query has 3 bp of n0 ("TTT") at start + 37 bp of n1
        let mut q = Vec::new();
        q.extend_from_slice(&n0_seq[37..40]);
        q.extend_from_slice(&n1_seq[..37]);

        let cfg = AlignConfig {
            min_anno_overhang: 8,
            ..Default::default()
        };
        let mut work = AlignWorkBuf::default();
        // Anchored at node 0 offset 38 (rpos=1): backward aligns 1 bp, forward aligns 2 bp on node 0 (= 3 bp total < 8)
        let aln_short = extend_from_node_anchor(
            0, true, true, &nodes, &gene_seq, &jncs, &jncs, 0, 38, 1, &q, false, -1, &cfg, &mut work,
        );
        assert!(
            aln_short.is_none(),
            "anchor-side 3 bp overhang must be rejected when min_anno_overhang=8, got {aln_short:?}"
        );

        // Whereas a read with 10 bp on n0 + 30 bp on n1 must succeed cleanly!
        let mut q_ok = Vec::new();
        q_ok.extend_from_slice(&n0_seq[30..40]);
        q_ok.extend_from_slice(&n1_seq[..30]);
        let aln_ok = extend_from_node_anchor(
            0, true, true, &nodes, &gene_seq, &jncs, &jncs, 0, 32, 2, &q_ok, false, -1, &cfg, &mut work,
        )
        .expect("10 bp anchor-side overhang must succeed");
        assert_eq!(aln_ok.segs.len(), 2);

        // 2. banded_gapped_traceback must NOT count 'N' bases as mismatches (matching ungapped scan)
        let r_ref = b"ACGTACGTACGTGGGGCCCCAAAATTTTGGGGCCCCAAAATTTT"; // 44 bp
        // Insert 1 bp 'A' at pos 12 + replace pos 20 with 'N' in query -> 1 indel, 0 mismatches!
        let mut q_gap = Vec::new();
        q_gap.extend_from_slice(&r_ref[..12]);
        q_gap.push(b'A');
        q_gap.extend_from_slice(&r_ref[12..]);
        q_gap[21] = b'N';
        let mut dp_trace = Vec::new();
        let seg = banded_gapped_prefix::<true>(&q_gap, r_ref, &cfg, 0, 0, &mut dp_trace)
            .expect("gapped alignment with 1-bp ins and 1 'N' must succeed");
        assert_eq!(seg.indels, 1);
        assert_eq!(seg.mismatches, 0, "'N' base must not be counted as mismatch in gapped traceback");
        assert_eq!(seg.matches, (r_ref.len() as u32) - 1);
    }

    #[test]
    fn test_milestone3_microexon_passthrough_1mm_specificity_and_exact_spliced_parity() {
        // 6 bp spliceable microexon (LL..RR) with 1 mismatch inside ME:
        //  1) Passthrough with rem_len = 20 (>= 6 + 8): ACCEPTED for both anno & novel (fwd & rev).
        //  2) Terminating inside ME (rem_len = 6 < 6 + 4): REJECTED (preserves 0-mm short-overhang gate!).
        //  3) Short terminal exon (LL..RS, NOT a donor) with rem_len = 20: REJECTED!
        //  4) 2 bp node (below 3 bp microexon minimum): REJECTED!
        let me_seq = b"ACGTAC";
        let (acc_2bit, acc_len) = encode_flank_msb(me_seq);
        let (don_2bit, don_len) = encode_flank_lsb_from_end(me_seq);

        let mut me_node = make_node(0, 1000, 6, EdgeType::LR, EdgeType::LR);
        me_node.acceptor_flank_2bit = acc_2bit;
        me_node.acceptor_flank_len = acc_len;
        me_node.donor_flank_2bit = don_2bit;
        me_node.donor_flank_len = don_len;

        let mut term_node = make_node(0, 1000, 6, EdgeType::LR, EdgeType::RS);
        term_node.acceptor_flank_2bit = acc_2bit;
        term_node.acceptor_flank_len = acc_len;

        let mut tiny2_node = make_node(0, 1000, 2, EdgeType::LR, EdgeType::LR);
        let (t2_a, t2_al) = encode_flank_msb(b"AC");
        tiny2_node.acceptor_flank_2bit = t2_a;
        tiny2_node.acceptor_flank_len = t2_al;

        // Forward query: 1 mm in ME ("ACTTAC") + 14 bp downstream E2
        let q_pass_fwd = b"ACTTACGGGGGGGGGGGGGG";
        let (q_msb, q_msb_len) = encode_flank_msb(q_pass_fwd);
        assert!(flank_matches_acceptor(&me_node, q_pass_fwd, q_msb, q_msb_len, true, 20, 4));
        assert!(flank_matches_acceptor(&me_node, q_pass_fwd, q_msb, q_msb_len, false, 20, 8));
        // Custom min_post_ov = 10 (e.g. discover): rem_len = 15 (< 6 + 10) must reject, 16 must pass!
        assert!(!flank_matches_acceptor(&me_node, q_pass_fwd, q_msb, q_msb_len, false, 15, 10));
        assert!(flank_matches_acceptor(&me_node, q_pass_fwd, q_msb, q_msb_len, false, 16, 10));
        // Terminating inside ME (rem_len = 6): MUST reject 1 mm
        let q_end_fwd = b"ACTTAC";
        let (qe_msb, qe_len) = encode_flank_msb(q_end_fwd);
        assert!(!flank_matches_acceptor(&me_node, q_end_fwd, qe_msb, qe_len, true, 6, 4));
        assert!(!flank_matches_acceptor(&me_node, q_end_fwd, qe_msb, qe_len, false, 6, 8));
        // Short terminal exon (not donor): MUST reject 1 mm even with rem_len = 20
        assert!(!flank_matches_acceptor(&term_node, q_pass_fwd, q_msb, q_msb_len, true, 20, 4));
        // 2 bp node: MUST reject 1 mm
        let q_t2 = b"ATGGGGGGGGGGGGGGGGGG";
        let (qt2_msb, qt2_len) = encode_flank_msb(q_t2);
        assert!(!flank_matches_acceptor(&tiny2_node, q_t2, qt2_msb, qt2_len, true, 20, 4));
        // Audit Finding 1: 100 bp exon whose flank was truncated to 4 bp by an 'N' at offset 4 MUST reject 1 mm!
        let mut long_n_node = make_node(0, 1000, 100, EdgeType::LR, EdgeType::LR);
        let (ln_a, ln_al) = encode_flank_msb(b"ACGTNGGGGGGGGGGG");
        assert_eq!(ln_al, 4);
        long_n_node.acceptor_flank_2bit = ln_a;
        long_n_node.acceptor_flank_len = ln_al;
        assert!(!flank_matches_acceptor(&long_n_node, q_pass_fwd, q_msb, q_msb_len, true, 20, 4));
        assert!(!flank_matches_acceptor(&long_n_node, q_pass_fwd, q_msb, q_msb_len, false, 20, 8));

        // Reverse mirror: 14 bp upstream E1 + 1 mm in ME ("ACTTAC")
        let q_pass_rev = b"GGGGGGGGGGGGGGACTTAC";
        let (q_lsb, q_lsb_len) = encode_flank_lsb_from_end(q_pass_rev);
        assert!(flank_matches_donor(&me_node, q_pass_rev, q_lsb, q_lsb_len, true, 20, 4));
        assert!(flank_matches_donor(&me_node, q_pass_rev, q_lsb, q_lsb_len, false, 20, 8));
        assert!(!flank_matches_donor(&me_node, q_pass_rev, q_lsb, q_lsb_len, false, 15, 10));
        let q_end_rev = b"ACTTAC";
        let (qer_lsb, qer_len) = encode_flank_lsb_from_end(q_end_rev);
        assert!(!flank_matches_donor(&me_node, q_end_rev, qer_lsb, qer_len, true, 6, 4));
        assert!(!flank_matches_donor(&me_node, q_end_rev, qer_lsb, qer_len, false, 6, 8));

        // Regression: an AnnoJunction anchor for the skipping junction (0->2) that runs BEFORE a
        // CsgNode anchor on node 2 must NEVER poison `seen_diags` and hide the true microexon
        // path (0->1->2) when ME's 3' end shares bases with E1's 3' end!
        let tmp = tempfile::tempdir().unwrap();
        let mut chr = vec![b'T'; 1600];
        let e1_seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGAGCAC"; // 52 bp, ends in GCAC
        let me_s = b"ATGCAC"; // 6 bp, also ends in GCAC!
        let e3_seq = b"ACCTTGGAACTTCAAGTCGATGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCT"; // 52 bp
        chr[100..100 + e1_seq.len()].copy_from_slice(e1_seq);
        chr[100 + e1_seq.len()..100 + e1_seq.len() + 2].copy_from_slice(b"GT");
        chr[498..500].copy_from_slice(b"AG");
        chr[500..500 + me_s.len()].copy_from_slice(me_s);
        chr[500 + me_s.len()..500 + me_s.len() + 2].copy_from_slice(b"GT");
        chr[898..900].copy_from_slice(b"AG");
        chr[900..900 + e3_seq.len()].copy_from_slice(e3_seq);

        let gtf = format!(
            "chr1\tT\texon\t101\t{}\t.\t+\t.\tgene_id \"G_POISON\"; transcript_id \"T_EXC\";\n\
             chr1\tT\texon\t901\t{}\t.\t+\t.\tgene_id \"G_POISON\"; transcript_id \"T_EXC\";\n",
            100 + e1_seq.len(),
            900 + e3_seq.len()
        );
        let mut refset = crate::annotation::load_gtf_reader(
            std::io::BufReader::new(std::io::Cursor::new(&gtf)),
            &crate::annotation::GtfOptions::default(),
        )
        .unwrap();
        let sj_p = tmp.path().join("p.SJ.out.tab");
        std::fs::write(
            &sj_p,
            format!(
                "chr1\t{}\t500\t1\t1\t0\t50\t0\t30\nchr1\t{}\t900\t1\t1\t0\t50\t0\t30\n",
                100 + e1_seq.len() + 1,
                500 + me_s.len() + 1
            ),
        )
        .unwrap();
        crate::annotation::supplement_refset_from_sj(
            &mut refset,
            &[sj_p],
            &crate::annotation::SjSupplementOptions::default(),
        )
        .unwrap();
        let lidx = tmp.path().join("p.lidx");
        let bcfg = crate::index::IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 4,
            decoy_mode: crate::index::DecoyMode::None,
            ..Default::default()
        };
        crate::index::build_index_from_memory(&[("chr1", &chr)], &refset, &lidx, &bcfg).unwrap();
        let idx = crate::index::MmapIndex::open(&lidx).unwrap();

        // Read: last 10 bp of E1 + 6 bp ME ("ATGCAC") + 52 bp E3 = 68 bp.
        // Anchor 0 is AnnoJunction(0->2) at pos 16 ("GCAC" + E3), Anchor 1 is CsgNode(2) at pos 20.
        let mut read = Vec::new();
        read.extend_from_slice(&e1_seq[e1_seq.len() - 10..]);
        read.extend_from_slice(me_s);
        read.extend_from_slice(e3_seq);
        let anchors = [
            GeneAnchor::AnnoJunction {
                local_jnc_idx: 0,
                oriented_jnc_pos: 16,
            },
            GeneAnchor::CsgNode {
                node_id: 2,
                node_offset: 4,
                oriented_read_pos: 20,
            },
        ];
        let mut work = AlignWorkBuf::default();
        let cfg = AlignConfig::default();
        let aln = extend_gene_candidate_min_score(
            &idx, 0, true, anchors, &read, false, 0, &cfg, &mut work,
        )
        .expect("microexon alignment must succeed");
        let path: Vec<u16> = aln.segs.iter().map(|s| s.node_id).collect();
        assert_eq!(
            path,
            vec![0, 1, 2],
            "AnnoJunction(0->2) must not poison seen_diags and suppress microexon path [0,1,2], got {path:?}"
        );
    }

    #[test]
    fn test_credit_short_anno_overhang_scores_exact_boundary_only_in_quant_mode() {
        let e1 = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let e2 = b"GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTA";
        let mut gene_seq = Vec::new();
        gene_seq.extend_from_slice(e1);
        gene_seq.extend_from_slice(e2);
        let nodes = vec![
            make_node(0, 100, e1.len() as u32, EdgeType::SL, EdgeType::LR),
            make_node(
                e1.len() as u32,
                500,
                e2.len() as u32,
                EdgeType::LR,
                EdgeType::RS,
            ),
        ];
        let anno = vec![crate::index::AnnoJunctionRecord {
            src_node: 0,
            dst_node: 1,
            flags: 0,
            tx_support: 1,
        }];
        let mut q = e1[10..].to_vec();
        q.extend_from_slice(&e2[..3]); // 3-bp exact annotated exon-2 overhang (< min_anno_overhang=4)
        let mk_base = || ReadAlignment {
            gene_id: 0,
            read_is_sense: true,
            soft_left: 0,
            soft_right: 3,
            score: ((e1.len() - 10) as i32) * 2,
            segs: smallvec::smallvec![AlignedNodeSeg {
                node_id: 0,
                node_offset: 10,
                ref_len: (e1.len() - 10) as u32,
                read_len: (e1.len() - 10) as u32,
                matches: (e1.len() - 10) as u32,
                mismatches: 0,
                indels: 0,
            }],
            has_circ: false,
            adapter_rescued: false,
        };

        // Quant mode (`min_score_abs == 0`): exact 3-bp overhang gets +6 credit, segs & soft_right unchanged.
        let cfg_quant = AlignConfig::default();
        let mut aln = mk_base();
        let base_score = aln.score;
        credit_short_anno_overhang(&mut aln, &q, &nodes, &gene_seq, &anno, &anno, &cfg_quant);
        assert_eq!(aln.score, base_score + 6);
        assert_eq!(aln.soft_right, 3);
        assert_eq!(aln.segs.len(), 1);

        // Non-matching 3-bp tail gets 0 credit.
        let mut q_bad = e1[10..].to_vec();
        q_bad.extend_from_slice(b"TTT");
        let mut aln_bad = mk_base();
        credit_short_anno_overhang(&mut aln_bad, &q_bad, &nodes, &gene_seq, &anno, &anno, &cfg_quant);
        assert_eq!(aln_bad.score, base_score);

        // Discover mode (`min_score_abs > 0`): must never apply credit.
        let cfg_disc = AlignConfig {
            min_score_abs: 80,
            ..AlignConfig::default()
        };
        let mut aln_disc = mk_base();
        credit_short_anno_overhang(&mut aln_disc, &q, &nodes, &gene_seq, &anno, &anno, &cfg_disc);
        assert_eq!(aln_disc.score, base_score);
    }
}
