//! Paired-end concordant alignment across Unstranded, FR (`--stranded`), and
//! RF (`--stranded-reverse` / TruSeq dUTP) protocols, with O(log deg) exact
//! transcriptomic fragment-length calculation via `tx_node_prefix_len[]`,
//! zero per-pair scratch clones, and strict-inequality paired decoy validation.

use crate::align::adapter::{
    has_exact_3p_adapter_or_polyg, is_exact_paired_dovetail,
    verify_raw_3p_adapter_or_polyg_in_read, MAX_RESCUE_5P_CLIP_BP, MIN_RESCUE_ALIGNED_BP,
    MIN_RESCUE_CLIP_BP, MIN_RESCUE_IDENTITY_PCT,
};
use crate::align::extend::{
    extend_gene_candidate_min_score, extend_gene_candidate_rescue, has_standard_score_bounds,
    min_valid_score, score_single_decoy_min_score, score_tolerance, AlignScratch,
};
use crate::align::seed::{
    collect_decoy_seeds, collect_decoy_seeds_pair, collect_paired_seeds_from_mins,
    lookup_minimizer_batch_n, GeneAnchor,
};
use crate::align::{
    AlignConfig, PairedAlignOutcome, PairedAlignment, ReadAlignment, StrandMode,
};
use crate::index::format::SLOT_HAS_DECOY_BIT;
use crate::index::{MmapIndex, PackedSeedHit, SeedHitKind};
use crate::seq::{
    append_normalized, append_revcomp_normalized, is_clean_upper_acgt, ReadMinimizer,
};
use smallvec::SmallVec;

/// Pigeonhole-exact fast path for uniquely-mapped paired-end reads (`read_len >= 80`):
/// Probes only well-spaced non-overlapping minimizers (instead of all 40-60 minimizers on 2x150 bp).
/// If enough non-overlapping `Inline` (genome-unique, 0-decoy) minimizers agree on a single
/// concordant `(gene_id, strand)` so that by the pigeonhole principle no other CSG gene can
/// survive `pair_tol` and no decoy can strictly exceed the achieved pair score (`0` or `1` mismatch),
/// returns `Some(PairedAlignOutcome::Mapped(..))` immediately—saving ~75-85% of random `.lidx`
/// hash-table lookups with mathematically guaranteed bit-for-bit equivalence.
#[allow(clippy::too_many_arguments)]
fn try_fast_inline_pair(
    idx: &MmapIndex,
    r1_raw: &[u8],
    r2_raw: &[u8],
    r1_clean: bool,
    r2_clean: bool,
    r1_has_n: bool,
    r2_has_n: bool,
    r1_allow_sense: bool,
    r1_allow_anti: bool,
    r2_allow_sense: bool,
    r2_allow_anti: bool,
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> Option<PairedAlignOutcome> {
    let h = idx.header();
    let k = h.minimizer_k as usize;
    let w = h.minimizer_w as usize;
    let r1_len = if r1_clean { r1_raw.len() } else { scratch.fwd_norm.len() };
    let r2_len = if r2_clean { r2_raw.len() } else { scratch.r2_fwd_norm.len() };
    if r1_len < 80 || r2_len < 80 {
        return None;
    }

    let hash_bits = idx.hash_bits();
    let r1_seq = if r1_clean { r1_raw } else { &scratch.fwd_norm };
    let r2_seq = if r2_clean { r2_raw } else { &scratch.r2_fwd_norm };
    scratch.seed.decoy_mins_fresh = false;
    scratch.seed_r2.decoy_mins_fresh = false;
    scratch
        .seed
        .extract_minimizers(r1_seq, k, w, hash_bits, r1_has_n);
    scratch
        .seed_r2
        .extract_minimizers(r2_seq, k, w, hash_bits, r2_has_n);

    let m1 = &scratch.seed.mins;
    let m2 = &scratch.seed_r2.mins;
    if m1.len() < 4 || m2.len() < 4 {
        return None;
    }

    // Score drop of 1 base mismatch = match_score - mismatch_penalty (default 6).
    let mm_drop = (cfg.match_score - cfg.mismatch_penalty).max(1);
    if !has_standard_score_bounds(cfg) || (-cfg.gap_open) < mm_drop || cfg.min_score_abs > 0 {
        return None;
    }
    let max_possible_pair = ((r1_len + r2_len) as i32) * cfg.match_score;
    let pair_tol = score_tolerance(r1_len + r2_len, cfg);
    // Number of pairwise non-overlapping Inline minimizers needed to prove no other gene can
    // stay within `pair_tol` of a 0-mismatch hit (and +1 more for a 1-mismatch hit).
    let need_exact = (pair_tol / mm_drop) as usize + 1;
    let need_1mm = ((pair_tol + mm_drop) / mm_drop) as usize + 1;

    // Helper to unpack an Inline hit into `(gene_id, read_is_sense, GeneAnchor)`
    let decode_inline = |hit: crate::index::PackedSeedHit,
                         m: ReadMinimizer,
                         read_len: u32,
                         allow_s: bool,
                         allow_a: bool|
     -> Option<(u32, bool, GeneAnchor)> {
        match hit.kind() {
            SeedHitKind::CsgNode => {
                let (gene_id, node_id, node_offset, hit_rc) = hit.unpack_csg_node();
                let read_is_sense = m.is_rc == hit_rc;
                if (read_is_sense && !allow_s) || (!read_is_sense && !allow_a) {
                    return None;
                }
                let oriented_read_pos = if read_is_sense {
                    m.pos
                } else {
                    read_len - (m.pos + k as u32)
                };
                Some((
                    gene_id,
                    read_is_sense,
                    GeneAnchor::CsgNode {
                        node_id,
                        node_offset,
                        oriented_read_pos,
                    },
                ))
            }
            SeedHitKind::AnnoJunction => {
                let (gene_id, local_jnc_idx, left_overhang, hit_rc) = hit.unpack_anno_junction();
                let read_is_sense = m.is_rc == hit_rc;
                if (read_is_sense && !allow_s) || (!read_is_sense && !allow_a) {
                    return None;
                }
                let oriented_pos = if read_is_sense {
                    m.pos
                } else {
                    read_len - (m.pos + k as u32)
                };
                let oriented_jnc_pos = oriented_pos + (left_overhang as u32);
                if oriented_jnc_pos == 0 || oriented_jnc_pos >= read_len {
                    return None;
                }
                Some((
                    gene_id,
                    read_is_sense,
                    GeneAnchor::AnnoJunction {
                        local_jnc_idx,
                        oriented_jnc_pos,
                    },
                ))
            }
            SeedHitKind::Decoy => None,
        }
    };

    // Helper to extract a unique (csg.len() == 1, non-truncated) CSG hit from the hoisted table
    // via a single inline slot read (zero `min_postings` access), returning `(hit, has_zero_decoys)`.
    let min_table = idx.minimizer_table();
    let lookup_unique_csg = |hash: u64| -> Option<(PackedSeedHit, bool)> {
        let slot = min_table.lookup_raw_slot(hash)?;
        if (slot >> 63) == 0 {
            Some((
                PackedSeedHit(slot & !SLOT_HAS_DECOY_BIT),
                (slot & SLOT_HAS_DECOY_BIT) == 0,
            ))
        } else {
            None
        }
    };

    // Probe strictly interior (`pos >= w && pos + k + w <= r_len`) non-overlapping minimizers
    // spaced >= k + 2*(w - 1) bp apart so boundary k-mer shadowing cannot mask a multi-mapping
    // paralog and adjacent anchors have strictly disjoint minimizer windows.
    let min_spacing = (k + 2 * w.saturating_sub(1)) as u32;
    let target_per_mate = need_1mm.div_ceil(2).max(2);
    let mut target_gene: Option<(u32, bool)> = None;
    let mut r1_anchors: SmallVec<[GeneAnchor; 8]> = SmallVec::new();
    let mut r1_nonov = 0usize;
    let mut r1_zero_decoy = 0usize;
    let mut r2_anchors: SmallVec<[GeneAnchor; 8]> = SmallVec::new();
    let mut r2_nonov = 0usize;
    let mut r2_zero_decoy = 0usize;
    let r1_max_pos = r1_len.saturating_sub(k + w);
    let r2_max_pos = r2_len.saturating_sub(k + w);

    let gene_id: u32;
    let r1_sense: bool;
    let expected_r2_sense: bool;

    if target_per_mate <= 7 {
        let build_plan = |mins: &[ReadMinimizer],
                          r_max_pos: usize,
                          chain_idx: &mut [usize; 8],
                          probe_mins: &mut [ReadMinimizer; 8]|
         -> Option<(usize, usize, usize, usize)> {
            let mut i0 = 0usize;
            while i0 < mins.len() && (mins[i0].pos as usize) < w {
                i0 += 1;
            }
            if i0 >= mins.len() || (mins[i0].pos as usize) > r_max_pos {
                return None;
            }
            let mut n_chain = 1usize;
            chain_idx[0] = i0;
            probe_mins[0] = mins[i0];
            let mut next_end = mins[i0].pos + min_spacing;
            let mut idx = i0 + 1;
            while n_chain < target_per_mate && idx < mins.len() {
                let m = mins[idx];
                if (m.pos as usize) > r_max_pos {
                    break;
                }
                if m.pos >= next_end {
                    chain_idx[n_chain] = idx;
                    probe_mins[n_chain] = m;
                    n_chain += 1;
                    next_end = m.pos + min_spacing;
                }
                idx += 1;
            }
            let mut n_probe = n_chain;
            let backup_slot = if i0 + 1 < mins.len() && (mins[i0 + 1].pos as usize) <= r_max_pos {
                if n_chain >= 2 && chain_idx[1] == i0 + 1 {
                    1usize
                } else {
                    probe_mins[n_probe] = mins[i0 + 1];
                    let s = n_probe;
                    n_probe += 1;
                    s
                }
            } else {
                usize::MAX
            };
            Some((i0, n_chain, n_probe, backup_slot))
        };

        let dummy = ReadMinimizer {
            hash: 0,
            pos: 0,
            is_rc: false,
        };
        let mut c1_idx = [0usize; 8];
        let mut p1 = [dummy; 8];
        let (i0_1, nc1, np1, bslot1) = build_plan(m1, r1_max_pos, &mut c1_idx, &mut p1)?;
        let mut c2_idx = [0usize; 8];
        let mut p2 = [dummy; 8];
        let (i0_2, nc2, np2, bslot2) = build_plan(m2, r2_max_pos, &mut c2_idx, &mut p2)?;

        let mut raw_slots = [0u64; 16];
        let mut hit_orig = [0u8; 16];
        let (n_hits1, n_hits_total) = lookup_minimizer_batch_n::<16>(
            &min_table,
            &p1[..np1],
            &p2[..np2],
            &mut raw_slots,
            &mut hit_orig,
        );

        let replay = |mins: &[ReadMinimizer],
                      r_len: usize,
                      r_max_pos: usize,
                      allow_s: bool,
                      allow_a: bool,
                      i0: usize,
                      n_chain: usize,
                      chain_idx: &[usize; 8],
                      backup_slot: usize,
                      slots_slice: &[u64],
                      orig_slice: &[u8],
                      target_g: &mut Option<(u32, bool)>,
                      anchors: &mut SmallVec<[GeneAnchor; 8]>,
                      nonov: &mut usize,
                      zero_decoy: &mut usize|
         -> bool {
            let mut unique_hit: [Option<(PackedSeedHit, bool)>; 8] = [None; 8];
            for (&slot, &orig) in slots_slice.iter().zip(orig_slice.iter()) {
                if (slot >> 63) == 0 {
                    unique_hit[orig as usize] = Some((
                        PackedSeedHit(slot & !SLOT_HAS_DECOY_BIT),
                        (slot & SLOT_HAS_DECOY_BIT) == 0,
                    ));
                }
            }
            if unique_hit[0].is_none()
                && backup_slot != usize::MAX
                && unique_hit[backup_slot].is_none()
            {
                return false;
            }
            let mut last_end = 0u32;
            let mut resume_from = usize::MAX;
            for ci in 0..n_chain {
                let m_idx = chain_idx[ci];
                let m = mins[m_idx];
                let Some((hit, zd)) = unique_hit[ci] else {
                    resume_from = m_idx + 1;
                    break;
                };
                let Some((gid, sense, anc)) =
                    decode_inline(hit, m, r_len as u32, allow_s, allow_a)
                else {
                    return false;
                };
                if let Some((tg, ts)) = *target_g {
                    if gid != tg || sense != ts {
                        return false;
                    }
                } else {
                    *target_g = Some((gid, sense));
                }
                anchors.push(anc);
                *nonov += 1;
                if zd {
                    *zero_decoy += 1;
                }
                last_end = m.pos + min_spacing;
            }
            if resume_from == usize::MAX {
                return true;
            }
            let mut misses = 1usize;
            for (mi, &m) in mins.iter().enumerate().skip(resume_from) {
                let mpos = m.pos as usize;
                if mpos > r_max_pos {
                    break;
                }
                if *nonov > 0 && m.pos < last_end {
                    continue;
                }
                let hit_opt = if mi == i0 + 1 && backup_slot != usize::MAX {
                    unique_hit[backup_slot]
                } else {
                    lookup_unique_csg(m.hash)
                };
                let Some((hit, zd)) = hit_opt else {
                    misses += 1;
                    if misses >= 2 {
                        return false;
                    }
                    continue;
                };
                let Some((gid, sense, anc)) =
                    decode_inline(hit, m, r_len as u32, allow_s, allow_a)
                else {
                    return false;
                };
                if let Some((tg, ts)) = *target_g {
                    if gid != tg || sense != ts {
                        return false;
                    }
                } else {
                    *target_g = Some((gid, sense));
                }
                anchors.push(anc);
                *nonov += 1;
                if zd {
                    *zero_decoy += 1;
                }
                last_end = m.pos + min_spacing;
                if *nonov >= target_per_mate {
                    break;
                }
            }
            true
        };

        if !replay(
            m1,
            r1_len,
            r1_max_pos,
            r1_allow_sense,
            r1_allow_anti,
            i0_1,
            nc1,
            &c1_idx,
            bslot1,
            &raw_slots[..n_hits1],
            &hit_orig[..n_hits1],
            &mut target_gene,
            &mut r1_anchors,
            &mut r1_nonov,
            &mut r1_zero_decoy,
        ) {
            return None;
        }
        let (gid0, s0) = target_gene?;
        gene_id = gid0;
        r1_sense = s0;
        expected_r2_sense = if cfg.pair_is_rc { !r1_sense } else { r1_sense };
        let mut r2_target = Some((gene_id, expected_r2_sense));
        if !replay(
            m2,
            r2_len,
            r2_max_pos,
            r2_allow_sense,
            r2_allow_anti,
            i0_2,
            nc2,
            &c2_idx,
            bslot2,
            &raw_slots[n_hits1..n_hits_total],
            &hit_orig[n_hits1..n_hits_total],
            &mut r2_target,
            &mut r2_anchors,
            &mut r2_nonov,
            &mut r2_zero_decoy,
        ) {
            return None;
        }
    } else {
        let mut last_end = 0u32;
        let mut r1_misses = 0usize;
        for &m in m1 {
            let mpos = m.pos as usize;
            if mpos < w || mpos > r1_max_pos {
                continue;
            }
            if r1_nonov > 0 && m.pos < last_end {
                continue;
            }
            let Some((hit, zero_decoy)) = lookup_unique_csg(m.hash) else {
                r1_misses += 1;
                if r1_misses >= 2 {
                    return None;
                }
                continue;
            };
            let (gid, sense, anc) =
                decode_inline(hit, m, r1_len as u32, r1_allow_sense, r1_allow_anti)?;
            if let Some((tg, ts)) = target_gene {
                if gid != tg || sense != ts {
                    return None;
                }
            } else {
                target_gene = Some((gid, sense));
            }
            r1_anchors.push(anc);
            r1_nonov += 1;
            if zero_decoy {
                r1_zero_decoy += 1;
            }
            last_end = m.pos + min_spacing;
            if r1_nonov >= target_per_mate {
                break;
            }
        }
        let (gid0, s0) = target_gene?;
        gene_id = gid0;
        r1_sense = s0;
        expected_r2_sense = if cfg.pair_is_rc { !r1_sense } else { r1_sense };

        let mut last_end2 = 0u32;
        let mut r2_misses = 0usize;
        for &m in m2 {
            let mpos = m.pos as usize;
            if mpos < w || mpos > r2_max_pos {
                continue;
            }
            if r2_nonov > 0 && m.pos < last_end2 {
                continue;
            }
            let Some((hit, zero_decoy)) = lookup_unique_csg(m.hash) else {
                r2_misses += 1;
                if r2_misses >= 2 {
                    return None;
                }
                continue;
            };
            let (gid, sense, anc) =
                decode_inline(hit, m, r2_len as u32, r2_allow_sense, r2_allow_anti)?;
            if gid != gene_id || sense != expected_r2_sense {
                return None;
            }
            r2_anchors.push(anc);
            r2_nonov += 1;
            if zero_decoy {
                r2_zero_decoy += 1;
            }
            last_end2 = m.pos + min_spacing;
            if r2_nonov >= target_per_mate {
                break;
            }
        }
    }
    let total_nonov = r1_nonov + r2_nonov;
    if r1_nonov == 0 || r2_nonov == 0 || total_nonov < need_exact {
        return None;
    }

    let can_certify_1mm = total_nonov >= need_1mm && r1_zero_decoy >= 1 && r2_zero_decoy >= 1;
    let q1: &[u8] = if r1_sense {
        if r1_clean { r1_raw } else { &scratch.fwd_norm }
    } else {
        scratch.rc_norm.clear();
        append_revcomp_normalized(r1_raw, &mut scratch.rc_norm);
        &scratch.rc_norm
    };
    let max_r1 = (r1_len as i32) * cfg.match_score;
    let min_r1 = min_valid_score(r1_len, cfg);
    let min_req_r1 = if can_certify_1mm {
        min_r1.max(max_r1 - mm_drop)
    } else {
        min_r1.max(max_r1)
    };
    let aln1 = extend_gene_candidate_min_score(
        idx,
        gene_id,
        r1_sense,
        r1_anchors.iter().copied(),
        q1,
        r1_has_n,
        min_req_r1,
        cfg,
        &mut scratch.work,
    )?;
    if aln1.score < min_req_r1 {
        return None;
    }

    let q2: &[u8] = if expected_r2_sense {
        if r2_clean { r2_raw } else { &scratch.r2_fwd_norm }
    } else {
        scratch.r2_rc_norm.clear();
        append_revcomp_normalized(r2_raw, &mut scratch.r2_rc_norm);
        &scratch.r2_rc_norm
    };
    let min_r2 = min_valid_score(r2_len, cfg);
    let pair_floor = if can_certify_1mm {
        max_possible_pair - mm_drop
    } else {
        max_possible_pair
    };
    let min_req_r2 = min_r2.max(pair_floor.saturating_sub(aln1.score));
    let aln2 = extend_gene_candidate_min_score(
        idx,
        gene_id,
        expected_r2_sense,
        r2_anchors.iter().copied(),
        q2,
        r2_has_n,
        min_req_r2,
        cfg,
        &mut scratch.work,
    )?;
    if aln2.score < min_r2 {
        return None;
    }
    let pair_score = aln1.score + aln2.score;

    // Certify exact pigeonhole optimality (zero missed paralogs AND zero missed decoys):
    // All `r1_nonov` / `r2_nonov` anchors are strictly interior unique-CSG minimizers.
    // - At 0 mismatches (`pair_score >= max_possible_pair`), no decoy can strictly exceed
    //   `max_possible_pair`, so interior unique-CSG minimizers suffice even if they have decoys.
    // - At 1 mismatch (`pair_score >= max_possible_pair - mm_drop`), also require interior
    //   0-decoy minimizers on both mates so no decoy can achieve a strictly higher score.
    let certified = if pair_score >= max_possible_pair {
        total_nonov >= need_exact
    } else if pair_score >= max_possible_pair - mm_drop {
        total_nonov >= need_1mm && r1_zero_decoy >= 1 && r2_zero_decoy >= 1
    } else {
        false
    };
    if !certified {
        return None;
    }

    let (mate_5p, mate_3p, r1_is_5p) = if cfg.pair_is_rc {
        if r1_sense {
            (aln1, aln2, true)
        } else {
            (aln2, aln1, false)
        }
    } else if (aln1.first_node(), aln1.start_offset_in_first_node())
        <= (aln2.first_node(), aln2.start_offset_in_first_node())
    {
        (aln1, aln2, true)
    } else {
        (aln2, aln1, false)
    };
    let (frag_len, compat_txs, compat_flens) =
        compute_pair_fragment_length_with_flens(idx, gene_id, &mate_5p, &mate_3p, cfg.max_frag_len)?;

    let mut pairs: SmallVec<[PairedAlignment; 2]> = SmallVec::new();
    pairs.push(PairedAlignment {
        gene_id,
        mate_5p,
        mate_3p,
        r1_is_5p,
        score: pair_score,
        frag_len: Some(frag_len),
        compat_txs,
        compat_flens,
    });
    Some(PairedAlignOutcome::Mapped(pairs))
}

/// Align a paired-end read pair `(r1_raw, r2_raw)` concordantly to the `.lidx` index
/// with zero per-pair scratch clones or hash-map allocations.
pub fn align_paired_reads(
    idx: &MmapIndex,
    r1_raw: &[u8],
    r2_raw: &[u8],
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> PairedAlignOutcome {
    let k = idx.header().minimizer_k as usize;
    const MIN_RESCUE_MATE_LEN: usize = 12;
    if (r1_raw.len() < k && r2_raw.len() < k)
        || r1_raw.len() < MIN_RESCUE_MATE_LEN
        || r2_raw.len() < MIN_RESCUE_MATE_LEN
    {
        scratch.seed.clear();
        scratch.seed_r2.clear();
        return PairedAlignOutcome::Unmapped;
    }

    let (r1_clean, r1_has_n) = if is_clean_upper_acgt(r1_raw) {
        (true, false)
    } else {
        scratch.fwd_norm.clear();
        (false, append_normalized(r1_raw, &mut scratch.fwd_norm))
    };
    let (r2_clean, r2_has_n) = if is_clean_upper_acgt(r2_raw) {
        (true, false)
    } else {
        scratch.r2_fwd_norm.clear();
        (false, append_normalized(r2_raw, &mut scratch.r2_fwd_norm))
    };
    let r1_len = if r1_clean { r1_raw.len() } else { scratch.fwd_norm.len() };
    let r2_len = if r2_clean { r2_raw.len() } else { scratch.r2_fwd_norm.len() };

    let (r1_allow_sense, r1_allow_anti, r2_allow_sense, r2_allow_anti) = match cfg.strand_mode {
        StrandMode::ForwardFR => {
            if cfg.pair_is_rc {
                (true, false, false, true)
            } else {
                (true, false, true, false)
            }
        }
        StrandMode::ReverseRF => {
            if cfg.pair_is_rc {
                (false, true, true, false)
            } else {
                (false, true, false, true)
            }
        }
        StrandMode::Unstranded | StrandMode::Auto => (true, true, true, true),
    };

    let probed = r1_len >= 80 && r2_len >= 80;
    let n_matched = if probed {
        if let Some(fast) = try_fast_inline_pair(
            idx,
            r1_raw,
            r2_raw,
            r1_clean,
            r2_clean,
            r1_has_n,
            r2_has_n,
            r1_allow_sense,
            r1_allow_anti,
            r2_allow_sense,
            r2_allow_anti,
            cfg,
            scratch,
        ) {
            return fast;
        }
        collect_paired_seeds_from_mins(
            idx,
            r1_len as u32,
            r1_allow_sense,
            r1_allow_anti,
            r2_len as u32,
            r2_allow_sense,
            r2_allow_anti,
            cfg.pair_is_rc,
            cfg.max_gene_candidates,
            &mut scratch.seed,
            &mut scratch.seed_r2,
        )
    } else {
        let w = idx.header().minimizer_w as usize;
        let hash_bits = idx.hash_bits();
        if r1_len >= k {
            let r1_seq = if r1_clean { r1_raw } else { &scratch.fwd_norm };
            scratch
                .seed
                .extract_minimizers(r1_seq, k, w, hash_bits, r1_has_n);
        } else {
            scratch.seed.mins.clear();
        }
        if r2_len >= k {
            let r2_seq = if r2_clean { r2_raw } else { &scratch.r2_fwd_norm };
            scratch
                .seed_r2
                .extract_minimizers(r2_seq, k, w, hash_bits, r2_has_n);
        } else {
            scratch.seed_r2.mins.clear();
        }
        collect_paired_seeds_from_mins(
            idx,
            r1_len as u32,
            r1_allow_sense,
            r1_allow_anti,
            r2_len as u32,
            r2_allow_sense,
            r2_allow_anti,
            cfg.pair_is_rc,
            cfg.max_gene_candidates,
            &mut scratch.seed,
            &mut scratch.seed_r2,
        )
    };
    if scratch.seed.gene_candidates.is_empty() && scratch.seed_r2.gene_candidates.is_empty() {
        return PairedAlignOutcome::Unmapped;
    }

    let std_bounds = has_standard_score_bounds(cfg);
    let max_r1 = (r1_len as i32) * cfg.match_score;
    let max_r2 = (r2_len as i32) * cfg.match_score;
    let max_possible_pair = ((r1_len + r2_len) as i32) * cfg.match_score;
    let min_r1 = min_valid_score(r1_len, cfg);
    let min_r2 = min_valid_score(r2_len, cfg);
    let pair_tol = score_tolerance(r1_len + r2_len, cfg);

    const MAX_RESCUE_PAIRS: usize = 16;
    const CAND_UNKNOWN: u8 = 0;
    const CAND_R1_FAILED: u8 = 1;
    const CAND_R2_FAILED: u8 = 2;
    const CAND_R1_PASSED: u8 = 3;
    const CAND_R2_PASSED: u8 = 4;
    const CAND_BOTH_PASSED: u8 = 5;

    let mut pairs: SmallVec<[PairedAlignment; 2]> = SmallVec::new();
    let mut best_pair_score = i32::MIN;
    let mut best_c1_hits = 0u32;
    let mut r1_rc_ready = false;
    let mut r2_rc_ready = false;
    let cache_for_rescue = cfg.adapter_rescue && cfg.match_score > 0 && std_bounds;
    let mut normal_status = [CAND_UNKNOWN; MAX_RESCUE_PAIRS];
    let mut saved_normal_alns: Vec<(u8, ReadAlignment)> = Vec::new();

    for i in 0..n_matched {
        let c1 = &scratch.seed.gene_candidates[i];
        let c1_hits = c1.hit_count();
        // Once a multi-hit (>= 4 minimizers on R1) candidate achieved the maximum possible pair score,
        // single-minimizer noise R1 candidates (hit_count == 1) cannot be exact-match paralogs.
        if best_pair_score >= max_possible_pair && best_c1_hits >= 4 && c1_hits <= 1 {
            break;
        }
        let c2 = &scratch.seed_r2.gene_candidates[i];
        let c2_hits = c2.hit_count();
        // If we already have a near-exact pair (<= 2 mismatches across 200 bp) supported by >= 5 R1
        // minimizers, skip trailing noise candidates where BOTH mates have only 1 minimizer hit.
        if best_pair_score >= max_possible_pair - 12
            && best_c1_hits >= 5
            && c1_hits <= 1
            && c2_hits <= 1
        {
            continue;
        }

        // Disable expensive gapped DP on low-support trailing candidates once we already found
        // a high-confidence concordant pair (<= 2 mismatches across both mates with >= 5 R1 hits).
        let disable_gap = cfg.enable_gapped
            && best_pair_score >= max_possible_pair - 12
            && best_c1_hits >= 5
            && c1_hits <= 2;
        let mut no_gap_cfg;
        let cand_cfg: &AlignConfig = if disable_gap {
            no_gap_cfg = cfg.clone();
            no_gap_cfg.enable_gapped = false;
            &no_gap_cfg
        } else {
            cfg
        };

        let c1_gene_id = c1.gene_id();
        let c1_is_sense = c1.read_is_sense();
        let c2_is_sense = c2.read_is_sense();
        let record_cache = cache_for_rescue && best_pair_score == i32::MIN && i < MAX_RESCUE_PAIRS;

        // When R2 has strictly fewer seed hits than R1 under standard score bounds, extend R2 first
        // so false-positive paralogs with a single noise hit on R2 fail before paying for R1 extension.
        let (aln1, aln2) = if std_bounds && c2_hits < c1_hits {
            let q2: &[u8] = if c2_is_sense {
                if r2_clean { r2_raw } else { &scratch.r2_fwd_norm }
            } else {
                if !r2_rc_ready {
                    scratch.r2_rc_norm.clear();
                    append_revcomp_normalized(r2_raw, &mut scratch.r2_rc_norm);
                    r2_rc_ready = true;
                }
                &scratch.r2_rc_norm
            };
            let min_req_r2 = if best_pair_score == i32::MIN {
                min_r2
            } else {
                min_r2.max(
                    best_pair_score
                        .saturating_sub(pair_tol)
                        .saturating_sub(max_r1),
                )
            };
            let Some(aln2) = extend_gene_candidate_min_score(
                idx,
                c2.gene_id(),
                c2_is_sense,
                scratch.seed_r2.candidate_anchors(c2),
                q2,
                r2_has_n,
                min_req_r2,
                cand_cfg,
                &mut scratch.work,
            ) else {
                if record_cache {
                    normal_status[i] = CAND_R2_FAILED;
                }
                continue;
            };
            if aln2.score < min_r2 {
                if record_cache {
                    normal_status[i] = CAND_R2_FAILED;
                }
                continue;
            }
            if best_pair_score != i32::MIN && aln2.score + max_r1 < best_pair_score - pair_tol {
                continue;
            }

            let q1: &[u8] = if c1_is_sense {
                if r1_clean { r1_raw } else { &scratch.fwd_norm }
            } else {
                if !r1_rc_ready {
                    scratch.rc_norm.clear();
                    append_revcomp_normalized(r1_raw, &mut scratch.rc_norm);
                    r1_rc_ready = true;
                }
                &scratch.rc_norm
            };
            let min_req_r1 = if best_pair_score == i32::MIN {
                min_r1
            } else {
                min_r1.max(
                    best_pair_score
                        .saturating_sub(pair_tol)
                        .saturating_sub(aln2.score),
                )
            };
            let Some(aln1) = extend_gene_candidate_min_score(
                idx,
                c1_gene_id,
                c1_is_sense,
                scratch.seed.candidate_anchors(c1),
                q1,
                r1_has_n,
                min_req_r1,
                cand_cfg,
                &mut scratch.work,
            ) else {
                if record_cache {
                    normal_status[i] = CAND_R2_PASSED;
                    saved_normal_alns.push((i as u8, aln2));
                }
                continue;
            };
            if aln1.score < min_r1 {
                if record_cache {
                    normal_status[i] = CAND_R2_PASSED;
                    saved_normal_alns.push((i as u8, aln2));
                }
                continue;
            }
            (aln1, aln2)
        } else {
            let q1: &[u8] = if c1_is_sense {
                if r1_clean { r1_raw } else { &scratch.fwd_norm }
            } else {
                if !r1_rc_ready {
                    scratch.rc_norm.clear();
                    append_revcomp_normalized(r1_raw, &mut scratch.rc_norm);
                    r1_rc_ready = true;
                }
                &scratch.rc_norm
            };
            let min_req_r1 = if best_pair_score == i32::MIN {
                min_r1
            } else {
                min_r1.max(
                    best_pair_score
                        .saturating_sub(pair_tol)
                        .saturating_sub(max_r2),
                )
            };
            let Some(aln1) = extend_gene_candidate_min_score(
                idx,
                c1_gene_id,
                c1_is_sense,
                scratch.seed.candidate_anchors(c1),
                q1,
                r1_has_n,
                min_req_r1,
                cand_cfg,
                &mut scratch.work,
            ) else {
                if record_cache {
                    normal_status[i] = CAND_R1_FAILED;
                }
                continue;
            };
            if aln1.score < min_r1 {
                if record_cache {
                    normal_status[i] = CAND_R1_FAILED;
                }
                continue;
            }
            // Exact mathematical upper-bound pruning: if even a perfect R2 alignment cannot reach
            // `best_pair_score - pair_tol`, skip extending R2 completely (zero output change).
            if best_pair_score != i32::MIN && aln1.score + max_r2 < best_pair_score - pair_tol {
                continue;
            }

            let q2: &[u8] = if c2_is_sense {
                if r2_clean { r2_raw } else { &scratch.r2_fwd_norm }
            } else {
                if !r2_rc_ready {
                    scratch.r2_rc_norm.clear();
                    append_revcomp_normalized(r2_raw, &mut scratch.r2_rc_norm);
                    r2_rc_ready = true;
                }
                &scratch.r2_rc_norm
            };
            let min_req_r2 = if best_pair_score == i32::MIN {
                min_r2
            } else {
                min_r2.max(
                    best_pair_score
                        .saturating_sub(pair_tol)
                        .saturating_sub(aln1.score),
                )
            };
            let Some(aln2) = extend_gene_candidate_min_score(
                idx,
                c2.gene_id(),
                c2_is_sense,
                scratch.seed_r2.candidate_anchors(c2),
                q2,
                r2_has_n,
                min_req_r2,
                cand_cfg,
                &mut scratch.work,
            ) else {
                if record_cache {
                    normal_status[i] = CAND_R1_PASSED;
                    saved_normal_alns.push((i as u8, aln1));
                }
                continue;
            };
            if aln2.score < min_r2 {
                if record_cache {
                    normal_status[i] = CAND_R1_PASSED;
                    saved_normal_alns.push((i as u8, aln1));
                }
                continue;
            }
            (aln1, aln2)
        };

        let (mate_5p, mate_3p, r1_is_5p) = if cfg.pair_is_rc {
            if c1_is_sense {
                (aln1, aln2, true)
            } else {
                (aln2, aln1, false)
            }
        } else if (aln1.first_node(), aln1.start_offset_in_first_node())
            <= (aln2.first_node(), aln2.start_offset_in_first_node())
        {
            (aln1, aln2, true)
        } else {
            (aln2, aln1, false)
        };

        let Some((frag_len, compat_txs, compat_flens)) = compute_pair_fragment_length_with_flens(
            idx,
            c1_gene_id,
            &mate_5p,
            &mate_3p,
            cfg.max_frag_len,
        ) else {
            if record_cache {
                normal_status[i] = CAND_BOTH_PASSED;
            }
            continue;
        };

        let pair_score = mate_5p.score + mate_3p.score;
        if pair_score > best_pair_score
            || (pair_score == best_pair_score && c1_hits > best_c1_hits)
        {
            best_c1_hits = c1_hits;
        }
        let pa = PairedAlignment {
            gene_id: c1_gene_id,
            mate_5p,
            mate_3p,
            r1_is_5p,
            score: pair_score,
            frag_len: Some(frag_len),
            compat_txs,
            compat_flens,
        };
        push_scored_pair(
            &mut pairs,
            &mut best_pair_score,
            pa,
            pair_tol,
            cfg.max_multi_hits,
        );
    }

    // Paired-End Mate Rescue: when normal dual-seeded pairing finds no concordant pair,
    // if one mate anchors strongly to a gene while its partner failed k-mer minimizer seeding
    // (trimmed < k, SNP-dense, or short microexon mate), run a fast local k=9 CSG window search
    // restricted to the anchored gene (`<= max_frag_len` window) and extend via `extend_gene_candidate`.
    let mut used_rescue = false;
    if pairs.is_empty()
        && (scratch.seed.gene_candidates.len() > n_matched
            || scratch.seed_r2.gene_candidates.len() > n_matched)
    {
        let rescued = try_rescue_unseeded_mate(
            idx,
            r1_raw,
            r2_raw,
            r1_clean,
            r2_clean,
            r1_has_n,
            r2_has_n,
            n_matched,
            &mut r1_rc_ready,
            &mut r2_rc_ready,
            cfg,
            scratch,
        );
        if !rescued.is_empty() {
            used_rescue = true;
        }
        for pa in rescued {
            push_scored_pair(
                &mut pairs,
                &mut best_pair_score,
                pa,
                pair_tol,
                cfg.max_multi_hits,
            );
        }
    }

    // Deferred Paired-End Raw-3' Soft-Clip Rescue (adapter / poly-G / exact paired dovetail):
    // Runs ONLY when normal dual-seeded pairing AND unseeded-mate rescue both left `pairs.is_empty()`
    // (zero overhead on clean/already-passing pairs). Selective decoy validation still runs below.
    if pairs.is_empty() && cfg.adapter_rescue && cfg.match_score > 0 && std_bounds && n_matched > 0 {
        let min_rescue_score = (MIN_RESCUE_ALIGNED_BP as i32) * cfg.match_score;
        if min_r1 > min_rescue_score || min_r2 > min_rescue_score {
            let r1_seq = if r1_clean { r1_raw } else { &scratch.fwd_norm };
            let r2_seq = if r2_clean { r2_raw } else { &scratch.r2_fwd_norm };
            let r1_has_adap = has_exact_3p_adapter_or_polyg(
                r1_seq,
                cfg.adapter_profile.detected_r1.as_ref(),
            );
            let r2_has_adap = has_exact_3p_adapter_or_polyg(
                r2_seq,
                cfg.adapter_profile.detected_r2.as_ref(),
            );

            if cfg.pair_is_rc || r1_has_adap || r2_has_adap {
                let dovetail_only = !r1_has_adap && !r2_has_adap;
                let credit_2 = if cfg.min_score_abs == 0 && cfg.min_anno_overhang > 1 {
                    2 * ((cfg.min_anno_overhang - 1) as i32) * cfg.match_score
                } else {
                    0
                };

                let check_mate_core =
                    |aln: &ReadAlignment, r_len: usize, normal_min: i32| -> Option<(bool, u32)> {
                        if aln.score >= normal_min {
                            return Some((false, 0));
                        }
                        let aligned_bp: u32 = aln.segs.iter().map(|s| s.read_len).sum();
                        let matches: u32 = aln.segs.iter().map(|s| s.matches).sum();
                        let (raw_5p_clip, raw_3p_clip) = if aln.read_is_sense {
                            (aln.soft_left, aln.soft_right)
                        } else {
                            (aln.soft_right, aln.soft_left)
                        };
                        if aligned_bp < MIN_RESCUE_ALIGNED_BP
                            || matches.saturating_mul(100)
                                < aligned_bp.saturating_mul(MIN_RESCUE_IDENTITY_PCT)
                            || raw_5p_clip > MAX_RESCUE_5P_CLIP_BP
                            || raw_3p_clip < MIN_RESCUE_CLIP_BP
                            || (raw_3p_clip as usize) >= r_len
                        {
                            return None;
                        }
                        let eff_len = r_len - (raw_3p_clip as usize);
                        let eff_min = min_valid_score(eff_len, cfg).max(min_rescue_score);
                        if aln.score < eff_min {
                            return None;
                        }
                        Some((true, raw_3p_clip))
                    };

                for i in 0..n_matched.min(MAX_RESCUE_PAIRS) {
                    let status = normal_status[i];
                    if status == CAND_BOTH_PASSED {
                        continue;
                    }

                    let c1 = scratch.seed.gene_candidates[i];
                    let c2 = scratch.seed_r2.gene_candidates[i];
                    let c1_gene_id = c1.gene_id();
                    let c1_is_sense = c1.read_is_sense();
                    let c2_is_sense = c2.read_is_sense();

                    let mut r1_adap_verified = false;
                    let mut r2_adap_verified = false;

                    let (mut aln1, r1_needed, r1_clip3, mut aln2, r2_needed, r2_clip3) =
                        if status == CAND_R1_PASSED {
                            let Some(pos) =
                                saved_normal_alns.iter().position(|(idx_u8, _)| *idx_u8 == i as u8)
                            else {
                                continue;
                            };
                            let aln1 = saved_normal_alns.swap_remove(pos).1;
                            let min_req_r1 = if best_pair_score == i32::MIN {
                                min_rescue_score
                            } else {
                                min_rescue_score.max(
                                    best_pair_score
                                        .saturating_sub(pair_tol)
                                        .saturating_sub(max_r2),
                                )
                            };
                            if aln1.score < min_req_r1 {
                                continue;
                            }
                            if best_pair_score != i32::MIN
                                && aln1.score + max_r2 < best_pair_score - pair_tol
                            {
                                continue;
                            }
                            let (r1_clip5, r1_clip3_raw) = if aln1.read_is_sense {
                                (aln1.soft_left, aln1.soft_right)
                            } else {
                                (aln1.soft_right, aln1.soft_left)
                            };
                            let r1_dov_ok =
                                cfg.pair_is_rc && r1_clip5 <= 2 && r1_clip3_raw >= MIN_RESCUE_CLIP_BP;
                            if !r2_has_adap
                                && (!r1_dov_ok
                                    || !has_dovetail_anchor_overlap(
                                        idx,
                                        c1_gene_id,
                                        scratch.seed_r2.candidate_anchors(&c2),
                                        &aln1.segs,
                                    ))
                            {
                                continue;
                            }
                            let q2: &[u8] = if c2_is_sense {
                                if r2_clean { r2_raw } else { &scratch.r2_fwd_norm }
                            } else {
                                if !r2_rc_ready {
                                    scratch.r2_rc_norm.clear();
                                    append_revcomp_normalized(r2_raw, &mut scratch.r2_rc_norm);
                                    r2_rc_ready = true;
                                }
                                &scratch.r2_rc_norm
                            };
                            let min_req_r2 = if best_pair_score == i32::MIN {
                                min_rescue_score
                            } else {
                                min_rescue_score.max(
                                    best_pair_score
                                        .saturating_sub(pair_tol)
                                        .saturating_sub(aln1.score),
                                )
                            };
                            let r2_max_5p = if !r2_has_adap { 2 } else { MAX_RESCUE_5P_CLIP_BP };
                            let Some(aln2) = extend_gene_candidate_rescue(
                                idx,
                                c2.gene_id(),
                                c2_is_sense,
                                scratch.seed_r2.candidate_anchors(&c2),
                                q2,
                                r2_has_n,
                                min_req_r2,
                                min_r2,
                                r2_max_5p,
                                false,
                                cfg,
                                &mut scratch.work,
                            ) else {
                                continue;
                            };
                            let Some((r2_needed, r2_clip3)) =
                                check_mate_core(&aln2, r2_len, min_r2)
                            else {
                                continue;
                            };
                            if !r2_needed {
                                continue;
                            }
                            (aln1, false, 0, aln2, true, r2_clip3)
                        } else if status == CAND_R2_PASSED {
                            let Some(pos) =
                                saved_normal_alns.iter().position(|(idx_u8, _)| *idx_u8 == i as u8)
                            else {
                                continue;
                            };
                            let aln2 = saved_normal_alns.swap_remove(pos).1;
                            if aln2.score < min_rescue_score {
                                continue;
                            }
                            if best_pair_score != i32::MIN
                                && max_r1 + aln2.score < best_pair_score - pair_tol
                            {
                                continue;
                            }
                            let (r2_clip5, r2_clip3_raw) = if aln2.read_is_sense {
                                (aln2.soft_left, aln2.soft_right)
                            } else {
                                (aln2.soft_right, aln2.soft_left)
                            };
                            let r2_dov_ok =
                                cfg.pair_is_rc && r2_clip5 <= 2 && r2_clip3_raw >= MIN_RESCUE_CLIP_BP;
                            if !r1_has_adap
                                && (!r2_dov_ok
                                    || !has_dovetail_anchor_overlap(
                                        idx,
                                        c1_gene_id,
                                        scratch.seed.candidate_anchors(&c1),
                                        &aln2.segs,
                                    ))
                            {
                                continue;
                            }
                            let q1: &[u8] = if c1_is_sense {
                                if r1_clean { r1_raw } else { &scratch.fwd_norm }
                            } else {
                                if !r1_rc_ready {
                                    scratch.rc_norm.clear();
                                    append_revcomp_normalized(r1_raw, &mut scratch.rc_norm);
                                    r1_rc_ready = true;
                                }
                                &scratch.rc_norm
                            };
                            let min_req_r1 = if best_pair_score == i32::MIN {
                                min_rescue_score
                            } else {
                                min_rescue_score.max(
                                    best_pair_score
                                        .saturating_sub(pair_tol)
                                        .saturating_sub(aln2.score),
                                )
                            };
                            let r1_max_5p = if !r1_has_adap { 2 } else { MAX_RESCUE_5P_CLIP_BP };
                            let Some(aln1) = extend_gene_candidate_rescue(
                                idx,
                                c1_gene_id,
                                c1_is_sense,
                                scratch.seed.candidate_anchors(&c1),
                                q1,
                                r1_has_n,
                                min_req_r1,
                                min_r1,
                                r1_max_5p,
                                false,
                                cfg,
                                &mut scratch.work,
                            ) else {
                                continue;
                            };
                            let Some((r1_needed, r1_clip3)) =
                                check_mate_core(&aln1, r1_len, min_r1)
                            else {
                                continue;
                            };
                            if !r1_needed {
                                continue;
                            }
                            (aln1, true, r1_clip3, aln2, false, 0)
                        } else if dovetail_only {
                            // Neither mate has a known/custom adapter or poly-G tail: pair can ONLY
                            // succeed via `is_exact_paired_dovetail` (`raw_5p_clip <= 2`,
                            // `raw_3p_clip >= 6`, and identical `segs` nodes for both mates).
                            if c2.hit_count() < c1.hit_count() {
                                let q2: &[u8] = if c2_is_sense {
                                    if r2_clean { r2_raw } else { &scratch.r2_fwd_norm }
                                } else {
                                    if !r2_rc_ready {
                                        scratch.r2_rc_norm.clear();
                                        append_revcomp_normalized(r2_raw, &mut scratch.r2_rc_norm);
                                        r2_rc_ready = true;
                                    }
                                    &scratch.r2_rc_norm
                                };
                                let min_req_r2 = if best_pair_score == i32::MIN {
                                    min_rescue_score
                                } else {
                                    min_rescue_score.max(
                                        best_pair_score
                                            .saturating_sub(pair_tol)
                                            .saturating_sub(max_r1),
                                    )
                                };
                                let Some(aln2) = extend_gene_candidate_rescue(
                                    idx,
                                    c2.gene_id(),
                                    c2_is_sense,
                                    scratch.seed_r2.candidate_anchors(&c2),
                                    q2,
                                    r2_has_n,
                                    min_req_r2,
                                    min_r2,
                                    2,
                                    false,
                                    cfg,
                                    &mut scratch.work,
                                ) else {
                                    continue;
                                };
                                let (r2_c5, r2_c3) = if aln2.read_is_sense {
                                    (aln2.soft_left, aln2.soft_right)
                                } else {
                                    (aln2.soft_right, aln2.soft_left)
                                };
                                if r2_c5 > 2 || r2_c3 < MIN_RESCUE_CLIP_BP {
                                    continue;
                                }
                                let Some((r2_needed, r2_clip3)) =
                                    check_mate_core(&aln2, r2_len, min_r2)
                                else {
                                    continue;
                                };
                                if best_pair_score != i32::MIN
                                    && aln2.score + max_r1 < best_pair_score - pair_tol
                                {
                                    continue;
                                }
                                if !has_dovetail_anchor_overlap(
                                    idx,
                                    c1_gene_id,
                                    scratch.seed.candidate_anchors(&c1),
                                    &aln2.segs,
                                ) {
                                    continue;
                                }
                                let q1: &[u8] = if c1_is_sense {
                                    if r1_clean { r1_raw } else { &scratch.fwd_norm }
                                } else {
                                    if !r1_rc_ready {
                                        scratch.rc_norm.clear();
                                        append_revcomp_normalized(r1_raw, &mut scratch.rc_norm);
                                        r1_rc_ready = true;
                                    }
                                    &scratch.rc_norm
                                };
                                let min_req_r1 = if best_pair_score == i32::MIN {
                                    min_rescue_score
                                } else {
                                    min_rescue_score.max(
                                        best_pair_score
                                            .saturating_sub(pair_tol)
                                            .saturating_sub(aln2.score),
                                    )
                                };
                                let Some(aln1) = extend_gene_candidate_rescue(
                                    idx,
                                    c1_gene_id,
                                    c1_is_sense,
                                    scratch.seed.candidate_anchors(&c1),
                                    q1,
                                    r1_has_n,
                                    min_req_r1,
                                    min_r1,
                                    2,
                                    false,
                                    cfg,
                                    &mut scratch.work,
                                ) else {
                                    continue;
                                };
                                let Some((r1_needed, r1_clip3)) =
                                    check_mate_core(&aln1, r1_len, min_r1)
                                else {
                                    continue;
                                };
                                if !r1_needed && !r2_needed {
                                    continue;
                                }
                                (aln1, r1_needed, r1_clip3, aln2, r2_needed, r2_clip3)
                            } else {
                                let q1: &[u8] = if c1_is_sense {
                                    if r1_clean { r1_raw } else { &scratch.fwd_norm }
                                } else {
                                    if !r1_rc_ready {
                                        scratch.rc_norm.clear();
                                        append_revcomp_normalized(r1_raw, &mut scratch.rc_norm);
                                        r1_rc_ready = true;
                                    }
                                    &scratch.rc_norm
                                };
                                let min_req_r1 = if best_pair_score == i32::MIN {
                                    min_rescue_score
                                } else {
                                    min_rescue_score.max(
                                        best_pair_score
                                            .saturating_sub(pair_tol)
                                            .saturating_sub(max_r2),
                                    )
                                };
                                let Some(aln1) = extend_gene_candidate_rescue(
                                    idx,
                                    c1_gene_id,
                                    c1_is_sense,
                                    scratch.seed.candidate_anchors(&c1),
                                    q1,
                                    r1_has_n,
                                    min_req_r1,
                                    min_r1,
                                    2,
                                    false,
                                    cfg,
                                    &mut scratch.work,
                                ) else {
                                    continue;
                                };
                                let (r1_c5, r1_c3) = if aln1.read_is_sense {
                                    (aln1.soft_left, aln1.soft_right)
                                } else {
                                    (aln1.soft_right, aln1.soft_left)
                                };
                                if r1_c5 > 2 || r1_c3 < MIN_RESCUE_CLIP_BP {
                                    continue;
                                }
                                let Some((r1_needed, r1_clip3)) =
                                    check_mate_core(&aln1, r1_len, min_r1)
                                else {
                                    continue;
                                };
                                if best_pair_score != i32::MIN
                                    && aln1.score + max_r2 < best_pair_score - pair_tol
                                {
                                    continue;
                                }
                                if !has_dovetail_anchor_overlap(
                                    idx,
                                    c1_gene_id,
                                    scratch.seed_r2.candidate_anchors(&c2),
                                    &aln1.segs,
                                ) {
                                    continue;
                                }
                                let q2: &[u8] = if c2_is_sense {
                                    if r2_clean { r2_raw } else { &scratch.r2_fwd_norm }
                                } else {
                                    if !r2_rc_ready {
                                        scratch.r2_rc_norm.clear();
                                        append_revcomp_normalized(r2_raw, &mut scratch.r2_rc_norm);
                                        r2_rc_ready = true;
                                    }
                                    &scratch.r2_rc_norm
                                };
                                let min_req_r2 = if best_pair_score == i32::MIN {
                                    min_rescue_score
                                } else {
                                    min_rescue_score.max(
                                        best_pair_score
                                            .saturating_sub(pair_tol)
                                            .saturating_sub(aln1.score),
                                    )
                                };
                                let Some(aln2) = extend_gene_candidate_rescue(
                                    idx,
                                    c2.gene_id(),
                                    c2_is_sense,
                                    scratch.seed_r2.candidate_anchors(&c2),
                                    q2,
                                    r2_has_n,
                                    min_req_r2,
                                    min_r2,
                                    2,
                                    false,
                                    cfg,
                                    &mut scratch.work,
                                ) else {
                                    continue;
                                };
                                let Some((r2_needed, r2_clip3)) =
                                    check_mate_core(&aln2, r2_len, min_r2)
                                else {
                                    continue;
                                };
                                if !r1_needed && !r2_needed {
                                    continue;
                                }
                                (aln1, r1_needed, r1_clip3, aln2, r2_needed, r2_clip3)
                            }
                        } else if status == CAND_R2_FAILED {
                            // At least one mate has a plausible adapter/poly-G, and R2 already
                            // failed normal extension (and had fewer hits than R1): test R2 first.
                            let q2: &[u8] = if c2_is_sense {
                                if r2_clean { r2_raw } else { &scratch.r2_fwd_norm }
                            } else {
                                if !r2_rc_ready {
                                    scratch.r2_rc_norm.clear();
                                    append_revcomp_normalized(r2_raw, &mut scratch.r2_rc_norm);
                                    r2_rc_ready = true;
                                }
                                &scratch.r2_rc_norm
                            };
                            let min_req_r2 = if best_pair_score == i32::MIN {
                                min_rescue_score
                            } else {
                                min_rescue_score.max(
                                    best_pair_score
                                        .saturating_sub(pair_tol)
                                        .saturating_sub(max_r1),
                                )
                            };
                            let aln2_opt = if !cfg.pair_is_rc && !r2_has_adap {
                                if credit_2 == 0 {
                                    None
                                } else {
                                    extend_gene_candidate_min_score(
                                        idx,
                                        c2.gene_id(),
                                        c2_is_sense,
                                        scratch.seed_r2.candidate_anchors(&c2),
                                        q2,
                                        r2_has_n,
                                        min_req_r2.max(min_r2.saturating_sub(credit_2)),
                                        cfg,
                                        &mut scratch.work,
                                    )
                                }
                            } else {
                                let r2_max_5p =
                                    if !r2_has_adap { 2 } else { MAX_RESCUE_5P_CLIP_BP };
                                extend_gene_candidate_rescue(
                                    idx,
                                    c2.gene_id(),
                                    c2_is_sense,
                                    scratch.seed_r2.candidate_anchors(&c2),
                                    q2,
                                    r2_has_n,
                                    min_req_r2,
                                    min_r2,
                                    r2_max_5p,
                                    true,
                                    cfg,
                                    &mut scratch.work,
                                )
                            };
                            let Some(aln2) = aln2_opt else {
                                continue;
                            };
                            let Some((r2_needed, r2_clip3)) =
                                check_mate_core(&aln2, r2_len, min_r2)
                            else {
                                continue;
                            };
                            if best_pair_score != i32::MIN
                                && aln2.score + max_r1 < best_pair_score - pair_tol
                            {
                                continue;
                            }
                            let (r2_c5, r2_c3) = if aln2.read_is_sense {
                                (aln2.soft_left, aln2.soft_right)
                            } else {
                                (aln2.soft_right, aln2.soft_left)
                            };
                            let r2_dov_possible = cfg.pair_is_rc
                                && r2_c5 <= 2
                                && r2_c3 >= MIN_RESCUE_CLIP_BP
                                && has_dovetail_anchor_overlap(
                                    idx,
                                    c1_gene_id,
                                    scratch.seed.candidate_anchors(&c1),
                                    &aln2.segs,
                                );
                            if r2_needed && !r2_dov_possible {
                                if !r2_has_adap {
                                    continue;
                                }
                                let r2_seq_v = if r2_clean { r2_raw } else { &scratch.r2_fwd_norm };
                                if verify_raw_3p_adapter_or_polyg_in_read(
                                    r2_seq_v,
                                    r2_clip3,
                                    cfg.adapter_profile.detected_r2.as_ref(),
                                )
                                .is_none()
                                {
                                    continue;
                                }
                                r2_adap_verified = true;
                            }
                            if !r2_needed && !r1_has_adap && !r2_dov_possible {
                                continue;
                            }
                            let q1: &[u8] = if c1_is_sense {
                                if r1_clean { r1_raw } else { &scratch.fwd_norm }
                            } else {
                                if !r1_rc_ready {
                                    scratch.rc_norm.clear();
                                    append_revcomp_normalized(r1_raw, &mut scratch.rc_norm);
                                    r1_rc_ready = true;
                                }
                                &scratch.rc_norm
                            };
                            let min_req_r1 = if best_pair_score == i32::MIN {
                                min_rescue_score
                            } else {
                                min_rescue_score.max(
                                    best_pair_score
                                        .saturating_sub(pair_tol)
                                        .saturating_sub(aln2.score),
                                )
                            };
                            let aln1_opt = if !r2_needed {
                                let r1_max_5p =
                                    if !r1_has_adap { 2 } else { MAX_RESCUE_5P_CLIP_BP };
                                extend_gene_candidate_rescue(
                                    idx,
                                    c1_gene_id,
                                    c1_is_sense,
                                    scratch.seed.candidate_anchors(&c1),
                                    q1,
                                    r1_has_n,
                                    min_req_r1,
                                    min_r1,
                                    r1_max_5p,
                                    false,
                                    cfg,
                                    &mut scratch.work,
                                )
                            } else if !r2_has_adap {
                                extend_gene_candidate_rescue(
                                    idx,
                                    c1_gene_id,
                                    c1_is_sense,
                                    scratch.seed.candidate_anchors(&c1),
                                    q1,
                                    r1_has_n,
                                    min_req_r1,
                                    min_r1,
                                    2,
                                    false,
                                    cfg,
                                    &mut scratch.work,
                                )
                            } else if !r1_has_adap && !r2_dov_possible {
                                extend_gene_candidate_min_score(
                                    idx,
                                    c1_gene_id,
                                    c1_is_sense,
                                    scratch.seed.candidate_anchors(&c1),
                                    q1,
                                    r1_has_n,
                                    min_req_r1.max(min_r1.saturating_sub(credit_2)),
                                    cfg,
                                    &mut scratch.work,
                                )
                            } else {
                                let r1_max_5p =
                                    if !r1_has_adap { 2 } else { MAX_RESCUE_5P_CLIP_BP };
                                extend_gene_candidate_rescue(
                                    idx,
                                    c1_gene_id,
                                    c1_is_sense,
                                    scratch.seed.candidate_anchors(&c1),
                                    q1,
                                    r1_has_n,
                                    min_req_r1,
                                    min_r1,
                                    r1_max_5p,
                                    true,
                                    cfg,
                                    &mut scratch.work,
                                )
                            };
                            let Some(aln1) = aln1_opt else {
                                continue;
                            };
                            let Some((r1_needed, r1_clip3)) =
                                check_mate_core(&aln1, r1_len, min_r1)
                            else {
                                continue;
                            };
                            if !r1_needed && !r2_needed {
                                continue;
                            }
                            (aln1, r1_needed, r1_clip3, aln2, r2_needed, r2_clip3)
                        } else {
                            // `CAND_R1_FAILED` or `CAND_UNKNOWN` with at least one plausible adapter.
                            let q1: &[u8] = if c1_is_sense {
                                if r1_clean { r1_raw } else { &scratch.fwd_norm }
                            } else {
                                if !r1_rc_ready {
                                    scratch.rc_norm.clear();
                                    append_revcomp_normalized(r1_raw, &mut scratch.rc_norm);
                                    r1_rc_ready = true;
                                }
                                &scratch.rc_norm
                            };
                            let min_req_r1 = if best_pair_score == i32::MIN {
                                min_rescue_score
                            } else {
                                min_rescue_score.max(
                                    best_pair_score
                                        .saturating_sub(pair_tol)
                                        .saturating_sub(max_r2),
                                )
                            };
                            let aln1_opt = if !cfg.pair_is_rc && !r1_has_adap {
                                if status == CAND_R1_FAILED && credit_2 == 0 {
                                    None
                                } else {
                                    extend_gene_candidate_min_score(
                                        idx,
                                        c1_gene_id,
                                        c1_is_sense,
                                        scratch.seed.candidate_anchors(&c1),
                                        q1,
                                        r1_has_n,
                                        min_req_r1.max(min_r1.saturating_sub(credit_2)),
                                        cfg,
                                        &mut scratch.work,
                                    )
                                }
                            } else {
                                let r1_max_5p =
                                    if !r1_has_adap { 2 } else { MAX_RESCUE_5P_CLIP_BP };
                                let allow_norm = status != CAND_R1_FAILED || credit_2 > 0;
                                extend_gene_candidate_rescue(
                                    idx,
                                    c1_gene_id,
                                    c1_is_sense,
                                    scratch.seed.candidate_anchors(&c1),
                                    q1,
                                    r1_has_n,
                                    min_req_r1,
                                    min_r1,
                                    r1_max_5p,
                                    allow_norm,
                                    cfg,
                                    &mut scratch.work,
                                )
                            };
                            let Some(aln1) = aln1_opt else {
                                continue;
                            };
                            let Some((r1_needed, r1_clip3)) =
                                check_mate_core(&aln1, r1_len, min_r1)
                            else {
                                continue;
                            };
                            if best_pair_score != i32::MIN
                                && aln1.score + max_r2 < best_pair_score - pair_tol
                            {
                                continue;
                            }
                            let (r1_c5, r1_c3) = if aln1.read_is_sense {
                                (aln1.soft_left, aln1.soft_right)
                            } else {
                                (aln1.soft_right, aln1.soft_left)
                            };
                            let r1_dov_possible = cfg.pair_is_rc
                                && r1_c5 <= 2
                                && r1_c3 >= MIN_RESCUE_CLIP_BP
                                && has_dovetail_anchor_overlap(
                                    idx,
                                    c1_gene_id,
                                    scratch.seed_r2.candidate_anchors(&c2),
                                    &aln1.segs,
                                );
                            if r1_needed && !r1_dov_possible {
                                if !r1_has_adap {
                                    continue;
                                }
                                let r1_seq_v = if r1_clean { r1_raw } else { &scratch.fwd_norm };
                                if verify_raw_3p_adapter_or_polyg_in_read(
                                    r1_seq_v,
                                    r1_clip3,
                                    cfg.adapter_profile.detected_r1.as_ref(),
                                )
                                .is_none()
                                {
                                    continue;
                                }
                                r1_adap_verified = true;
                            }
                            if !r1_needed && !r2_has_adap && !r1_dov_possible {
                                continue;
                            }
                            let q2: &[u8] = if c2_is_sense {
                                if r2_clean { r2_raw } else { &scratch.r2_fwd_norm }
                            } else {
                                if !r2_rc_ready {
                                    scratch.r2_rc_norm.clear();
                                    append_revcomp_normalized(r2_raw, &mut scratch.r2_rc_norm);
                                    r2_rc_ready = true;
                                }
                                &scratch.r2_rc_norm
                            };
                            let min_req_r2 = if best_pair_score == i32::MIN {
                                min_rescue_score
                            } else {
                                min_rescue_score.max(
                                    best_pair_score
                                        .saturating_sub(pair_tol)
                                        .saturating_sub(aln1.score),
                                )
                            };
                            let aln2_opt = if !r1_needed {
                                let r2_max_5p =
                                    if !r2_has_adap { 2 } else { MAX_RESCUE_5P_CLIP_BP };
                                extend_gene_candidate_rescue(
                                    idx,
                                    c2.gene_id(),
                                    c2_is_sense,
                                    scratch.seed_r2.candidate_anchors(&c2),
                                    q2,
                                    r2_has_n,
                                    min_req_r2,
                                    min_r2,
                                    r2_max_5p,
                                    false,
                                    cfg,
                                    &mut scratch.work,
                                )
                            } else if !r1_has_adap {
                                extend_gene_candidate_rescue(
                                    idx,
                                    c2.gene_id(),
                                    c2_is_sense,
                                    scratch.seed_r2.candidate_anchors(&c2),
                                    q2,
                                    r2_has_n,
                                    min_req_r2,
                                    min_r2,
                                    2,
                                    false,
                                    cfg,
                                    &mut scratch.work,
                                )
                            } else if !r2_has_adap && !r1_dov_possible {
                                extend_gene_candidate_min_score(
                                    idx,
                                    c2.gene_id(),
                                    c2_is_sense,
                                    scratch.seed_r2.candidate_anchors(&c2),
                                    q2,
                                    r2_has_n,
                                    min_req_r2.max(min_r2.saturating_sub(credit_2)),
                                    cfg,
                                    &mut scratch.work,
                                )
                            } else {
                                let r2_max_5p =
                                    if !r2_has_adap { 2 } else { MAX_RESCUE_5P_CLIP_BP };
                                extend_gene_candidate_rescue(
                                    idx,
                                    c2.gene_id(),
                                    c2_is_sense,
                                    scratch.seed_r2.candidate_anchors(&c2),
                                    q2,
                                    r2_has_n,
                                    min_req_r2,
                                    min_r2,
                                    r2_max_5p,
                                    true,
                                    cfg,
                                    &mut scratch.work,
                                )
                            };
                            let Some(aln2) = aln2_opt else {
                                continue;
                            };
                            let Some((r2_needed, r2_clip3)) =
                                check_mate_core(&aln2, r2_len, min_r2)
                            else {
                                continue;
                            };
                            if !r1_needed && !r2_needed {
                                continue;
                            }
                            (aln1, r1_needed, r1_clip3, aln2, r2_needed, r2_clip3)
                        };

                    // Orient pair before checking exact paired dovetail coordinates & FLD concordance.
                    let r1_is_5p = if cfg.pair_is_rc {
                        c1_is_sense
                    } else {
                        (aln1.first_node(), aln1.start_offset_in_first_node())
                            <= (aln2.first_node(), aln2.start_offset_in_first_node())
                    };
                    let (m5_ref, m3_ref) = if r1_is_5p {
                        (&aln1, &aln2)
                    } else {
                        (&aln2, &aln1)
                    };
                    let dovetail_ok = cfg.pair_is_rc && is_exact_paired_dovetail(m5_ref, m3_ref);
                    if r1_needed && !dovetail_ok && !r1_adap_verified {
                        if !r1_has_adap {
                            continue;
                        }
                        let r1_seq_v = if r1_clean { r1_raw } else { &scratch.fwd_norm };
                        if verify_raw_3p_adapter_or_polyg_in_read(
                            r1_seq_v,
                            r1_clip3,
                            cfg.adapter_profile.detected_r1.as_ref(),
                        )
                        .is_none()
                        {
                            continue;
                        }
                    }
                    if r2_needed && !dovetail_ok && !r2_adap_verified {
                        if !r2_has_adap {
                            continue;
                        }
                        let r2_seq_v = if r2_clean { r2_raw } else { &scratch.r2_fwd_norm };
                        if verify_raw_3p_adapter_or_polyg_in_read(
                            r2_seq_v,
                            r2_clip3,
                            cfg.adapter_profile.detected_r2.as_ref(),
                        )
                        .is_none()
                        {
                            continue;
                        }
                    }
                    let Some((frag_len, compat_txs, compat_flens)) =
                        compute_pair_fragment_length_with_flens(
                            idx,
                            c1_gene_id,
                            m5_ref,
                            m3_ref,
                            cfg.max_frag_len,
                        )
                    else {
                        continue;
                    };

                    aln1.adapter_rescued = r1_needed;
                    aln2.adapter_rescued = r2_needed;
                    let (mate_5p, mate_3p) = if r1_is_5p { (aln1, aln2) } else { (aln2, aln1) };
                    let pair_score = mate_5p.score + mate_3p.score;
                    let pa = PairedAlignment {
                        gene_id: c1_gene_id,
                        mate_5p,
                        mate_3p,
                        r1_is_5p,
                        score: pair_score,
                        frag_len: Some(frag_len),
                        compat_txs,
                        compat_flens,
                    };
                    used_rescue = true;
                    push_scored_pair(
                        &mut pairs,
                        &mut best_pair_score,
                        pa,
                        pair_tol,
                        cfg.max_multi_hits,
                    );
                }
            }
        }
    }

    if pairs.is_empty() {
        return PairedAlignOutcome::Unmapped;
    }

    // Paired selective decoy validation (strict `best_decoy_pair_score > best_pair_score`).
    // Mathematically impossible for any decoy pair to exceed `max_possible_pair`, so defer decoy
    // seed collection completely until `best_pair_score < max_possible_pair`.
    if best_pair_score < max_possible_pair
        && cfg.max_decoy_candidates > 0
        && ((scratch.seed.has_any_decoy_posting && scratch.seed_r2.has_any_decoy_posting)
            || (used_rescue
                && (scratch.seed.has_any_decoy_posting || scratch.seed_r2.has_any_decoy_posting)))
    {
        let mut r1_decoys_collected = false;
        let mut r2_decoys_collected = false;
        let decoy_gapped = max_possible_pair + cfg.gap_open > best_pair_score;
        let min_r1_req = best_pair_score.saturating_add(1).saturating_sub(max_r2);

        if scratch.seed.has_any_decoy_posting && scratch.seed_r2.has_any_decoy_posting {
            collect_decoy_seeds_pair(
                idx,
                r1_len as u32,
                r2_len as u32,
                cfg.max_decoy_candidates,
                &mut scratch.seed,
                &mut scratch.seed_r2,
            );
            r1_decoys_collected = true;
            r2_decoys_collected = true;
            if !scratch.seed.decoy_candidates.is_empty()
                && !scratch.seed_r2.decoy_candidates.is_empty()
            {
                let max_read_len = r1_len.max(r2_len) as u32;
                for d1 in &scratch.seed.decoy_candidates {
                    let want_d2_fwd = if cfg.pair_is_rc {
                        !d1.read_is_fwd_on_decoy
                    } else {
                        d1.read_is_fwd_on_decoy
                    };
                    let mut sc1_cached: Option<i32> = None;
                    for d2 in &scratch.seed_r2.decoy_candidates {
                        if d2.decoy_id != d1.decoy_id || d2.read_is_fwd_on_decoy != want_d2_fwd {
                            continue;
                        }
                        if cfg.pair_is_rc {
                            // Require inward FR/RF decoy orientation (forward mate upstream of reverse mate)
                            let (fwd_off, rev_off) = if d1.read_is_fwd_on_decoy {
                                (d1.decoy_offset, d2.decoy_offset)
                            } else {
                                (d2.decoy_offset, d1.decoy_offset)
                            };
                            if rev_off.saturating_add(max_read_len) < fwd_off
                                || rev_off.saturating_sub(fwd_off) > cfg.max_frag_len
                            {
                                continue;
                            }
                        } else {
                            let dist = d1.decoy_offset.abs_diff(d2.decoy_offset);
                            if dist > cfg.max_frag_len {
                                continue;
                            }
                        }
                        let sc1 = if let Some(cached) = sc1_cached {
                            cached
                        } else {
                            let q1: &[u8] = if d1.read_is_fwd_on_decoy {
                                if r1_clean { r1_raw } else { &scratch.fwd_norm }
                            } else {
                                if !r1_rc_ready {
                                    scratch.rc_norm.clear();
                                    append_revcomp_normalized(r1_raw, &mut scratch.rc_norm);
                                    r1_rc_ready = true;
                                }
                                &scratch.rc_norm
                            };
                            let s1 = score_single_decoy_min_score(
                                idx,
                                *d1,
                                q1,
                                r1_has_n,
                                decoy_gapped,
                                min_r1_req,
                                cfg,
                                &mut scratch.work,
                            );
                            if s1.saturating_add(max_r2) <= best_pair_score {
                                break;
                            }
                            sc1_cached = Some(s1);
                            s1
                        };
                        let q2: &[u8] = if d2.read_is_fwd_on_decoy {
                            if r2_clean { r2_raw } else { &scratch.r2_fwd_norm }
                        } else {
                            if !r2_rc_ready {
                                scratch.r2_rc_norm.clear();
                                append_revcomp_normalized(r2_raw, &mut scratch.r2_rc_norm);
                                r2_rc_ready = true;
                            }
                            &scratch.r2_rc_norm
                        };
                        let min_r2_req = best_pair_score.saturating_add(1).saturating_sub(sc1);
                        let sc2 = score_single_decoy_min_score(
                            idx,
                            *d2,
                            q2,
                            r2_has_n,
                            decoy_gapped,
                            min_r2_req,
                            cfg,
                            &mut scratch.work,
                        );
                        if sc1.saturating_add(sc2) > best_pair_score {
                            return PairedAlignOutcome::DecoyFiltered;
                        }
                    }
                }
            }
        }

        // For rescued pairs, ALSO screen any single-mate decoy hit with a local window scan of its
        // rescued partner (even if the other mate coincidentally hit an unrelated decoy contig!).
        if used_rescue {
            if scratch.seed.has_any_decoy_posting {
                if !r1_decoys_collected {
                    collect_decoy_seeds(
                        idx,
                        r1_len as u32,
                        cfg.max_decoy_candidates,
                        &mut scratch.seed,
                    );
                }
                for &dc in &scratch.seed.decoy_candidates {
                    let q1: &[u8] = if dc.read_is_fwd_on_decoy {
                        if r1_clean { r1_raw } else { &scratch.fwd_norm }
                    } else {
                        if !r1_rc_ready {
                            scratch.rc_norm.clear();
                            append_revcomp_normalized(r1_raw, &mut scratch.rc_norm);
                            r1_rc_ready = true;
                        }
                        &scratch.rc_norm
                    };
                    let sc1 = score_single_decoy_min_score(
                        idx,
                        dc,
                        q1,
                        r1_has_n,
                        decoy_gapped,
                        min_r1_req,
                        cfg,
                        &mut scratch.work,
                    );
                    if sc1.saturating_add(max_r2) <= best_pair_score {
                        continue;
                    }
                    let want_r2_fwd = if cfg.pair_is_rc {
                        !dc.read_is_fwd_on_decoy
                    } else {
                        dc.read_is_fwd_on_decoy
                    };
                    let q2: &[u8] = if want_r2_fwd {
                        if r2_clean { r2_raw } else { &scratch.r2_fwd_norm }
                    } else {
                        if !r2_rc_ready {
                            scratch.r2_rc_norm.clear();
                            append_revcomp_normalized(r2_raw, &mut scratch.r2_rc_norm);
                            r2_rc_ready = true;
                        }
                        &scratch.r2_rc_norm
                    };
                    let sc2 = score_partner_on_decoy_window(
                        idx,
                        dc,
                        r1_len,
                        q2,
                        cfg,
                        &mut scratch.work,
                    );
                    if sc1.saturating_add(sc2) > best_pair_score {
                        return PairedAlignOutcome::DecoyFiltered;
                    }
                }
            }
            if scratch.seed_r2.has_any_decoy_posting {
                if !r2_decoys_collected {
                    collect_decoy_seeds(
                        idx,
                        r2_len as u32,
                        cfg.max_decoy_candidates,
                        &mut scratch.seed_r2,
                    );
                }
                let min_r2_req = best_pair_score.saturating_add(1).saturating_sub(max_r1);
                for &dc in &scratch.seed_r2.decoy_candidates {
                    let q2: &[u8] = if dc.read_is_fwd_on_decoy {
                        if r2_clean { r2_raw } else { &scratch.r2_fwd_norm }
                    } else {
                        if !r2_rc_ready {
                            scratch.r2_rc_norm.clear();
                            append_revcomp_normalized(r2_raw, &mut scratch.r2_rc_norm);
                            r2_rc_ready = true;
                        }
                        &scratch.r2_rc_norm
                    };
                    let sc2 = score_single_decoy_min_score(
                        idx,
                        dc,
                        q2,
                        r2_has_n,
                        decoy_gapped,
                        min_r2_req,
                        cfg,
                        &mut scratch.work,
                    );
                    if sc2.saturating_add(max_r1) <= best_pair_score {
                        continue;
                    }
                    let want_r1_fwd = if cfg.pair_is_rc {
                        !dc.read_is_fwd_on_decoy
                    } else {
                        dc.read_is_fwd_on_decoy
                    };
                    let q1: &[u8] = if want_r1_fwd {
                        if r1_clean { r1_raw } else { &scratch.fwd_norm }
                    } else {
                        if !r1_rc_ready {
                            scratch.rc_norm.clear();
                            append_revcomp_normalized(r1_raw, &mut scratch.rc_norm);
                            r1_rc_ready = true;
                        }
                        &scratch.rc_norm
                    };
                    let sc1 = score_partner_on_decoy_window(
                        idx,
                        dc,
                        r2_len,
                        q1,
                        cfg,
                        &mut scratch.work,
                    );
                    if sc1.saturating_add(sc2) > best_pair_score {
                        return PairedAlignOutcome::DecoyFiltered;
                    }
                }
            }
        }
    }

    PairedAlignOutcome::Mapped(pairs)
}

#[inline]
fn has_dovetail_anchor_overlap<I>(
    idx: &MmapIndex,
    gene_id: u32,
    anchors: I,
    partner_segs: &[super::AlignedNodeSeg],
) -> bool
where
    I: IntoIterator<Item = GeneAnchor>,
{
    let mut anno_jncs: Option<&[crate::index::AnnoJunctionRecord]> = None;
    for anc in anchors {
        match anc {
            GeneAnchor::CsgNode {
                node_id,
                node_offset,
                ..
            } => {
                for seg in partner_segs {
                    if seg.node_id == node_id
                        && node_offset >= seg.node_offset.saturating_sub(8)
                        && node_offset <= seg.node_offset + seg.ref_len + 8
                    {
                        return true;
                    }
                }
            }
            GeneAnchor::AnnoJunction { local_jnc_idx, .. } => {
                let jncs = *anno_jncs.get_or_insert_with(|| idx.gene_anno_junctions(gene_id));
                if let Some(j) = jncs.get(local_jnc_idx as usize) {
                    if partner_segs
                        .windows(2)
                        .any(|w| w[0].node_id == j.src_node && w[1].node_id == j.dst_node)
                    {
                        return true;
                    }
                }
            }
        }
    }
    false
}

#[inline]
fn push_scored_pair(
    pairs: &mut SmallVec<[PairedAlignment; 2]>,
    best_score: &mut i32,
    pa: PairedAlignment,
    score_tol: i32,
    max_multi: usize,
) {
    for existing in pairs.iter_mut() {
        if existing.gene_id == pa.gene_id
            && existing.r1_is_5p == pa.r1_is_5p
            && existing.mate_5p.segs.len() == pa.mate_5p.segs.len()
            && existing.mate_3p.segs.len() == pa.mate_3p.segs.len()
            && existing
                .mate_5p
                .segs
                .iter()
                .zip(pa.mate_5p.segs.iter())
                .all(|(a, b)| a.node_id == b.node_id)
            && existing
                .mate_3p
                .segs
                .iter()
                .zip(pa.mate_3p.segs.iter())
                .all(|(a, b)| a.node_id == b.node_id)
        {
            if pa.score > existing.score {
                *existing = pa;
                if existing.score > *best_score {
                    *best_score = existing.score;
                    let cutoff = *best_score - score_tol;
                    pairs.retain(|x| x.score >= cutoff);
                }
            }
            return;
        }
    }

    if pa.score > *best_score {
        *best_score = pa.score;
        let cutoff = *best_score - score_tol;
        pairs.retain(|x| x.score >= cutoff);
        if pairs.len() < max_multi {
            pairs.push(pa);
        } else if let Some((min_idx, _)) = pairs.iter().enumerate().min_by_key(|(_, x)| x.score) {
            pairs[min_idx] = pa;
        }
    } else if pa.score >= *best_score - score_tol {
        if pairs.len() < max_multi {
            pairs.push(pa);
        } else if let Some((min_idx, min_pa)) = pairs
            .iter()
            .enumerate()
            .min_by_key(|(_, x)| x.score)
        {
            if pa.score > min_pa.score {
                pairs[min_idx] = pa;
            }
        }
    }
}

/// Check whether a single mate alignment path is strictly compatible with a sorted `tx_nodes` slice.
#[inline]
pub fn is_mate_compatible_with_tx(aln: &ReadAlignment, tx_nodes: &[u16]) -> bool {
    if aln.segs.is_empty() {
        return false;
    }
    let Ok(mut prev_pos) = tx_nodes.binary_search(&aln.segs[0].node_id) else {
        return false;
    };
    for seg in &aln.segs[1..] {
        let next_pos = prev_pos + 1;
        if next_pos >= tx_nodes.len() || tx_nodes[next_pos] != seg.node_id {
            return false;
        }
        prev_pos = next_pos;
    }
    true
}

/// Return `(first_idx, last_idx)` in `tx_nodes` iff `segs` is strictly compatible with `tx_nodes`
/// (single binary search per mate per transcript).
#[inline]
fn segs_tx_node_range(segs: &[super::AlignedNodeSeg], tx_nodes: &[u16]) -> Option<(usize, usize)> {
    let n = segs.len();
    let tn = tx_nodes.len();
    if tn < n {
        return None;
    }
    let first_nid = segs[0].node_id;
    let last_nid = segs[n - 1].node_id;
    if first_nid < tx_nodes[0] || last_nid > tx_nodes[tn - 1] {
        return None;
    }
    let first_pos = tx_nodes.binary_search(&first_nid).ok()?;
    if n == 1 {
        return Some((first_pos, first_pos));
    }
    let end_pos = first_pos + n - 1;
    if end_pos >= tn {
        return None;
    }
    for i in 1..n {
        if tx_nodes[first_pos + i] != segs[i].node_id {
            return None;
        }
    }
    Some((first_pos, end_pos))
}

/// Check whether a non-empty strictly ascending `path` of node IDs appears contiguously in `tx_nodes`.
#[inline]
fn u16_path_in_tx(path: &[u16], tx_nodes: &[u16]) -> bool {
    let n = path.len();
    let tn = tx_nodes.len();
    if tn < n {
        return false;
    }
    let first_nid = path[0];
    let last_nid = path[n - 1];
    if first_nid < tx_nodes[0] || last_nid > tx_nodes[tn - 1] {
        return false;
    }
    let Ok(first_pos) = tx_nodes.binary_search(&first_nid) else {
        return false;
    };
    if n == 1 {
        return true;
    }
    if first_pos + n > tn {
        return false;
    }
    for i in 1..n {
        if tx_nodes[first_pos + i] != path[i] {
            return false;
        }
    }
    true
}

/// Filter `mask` (for `num_tx <= 64`) to transcripts in which a strictly ascending `path` is contiguous.
/// Returns `None` if an internal gap exceeds `8 * mask.count_ones()` so the caller falls back to `tx_nodes`.
#[inline]
fn filter_mask_contiguous_u16(mut mask: u64, path: &[u16], node_masks: &[u64]) -> Option<u64> {
    for w in path.windows(2) {
        let a = w[0] as usize;
        let b = w[1] as usize;
        let gap = b - a - 1;
        if gap == 0 {
            continue;
        }
        if gap > (mask.count_ones() as usize) * 8 {
            return None;
        }
        for &nm in &node_masks[(a + 1)..b] {
            mask &= !nm;
            if mask == 0 {
                return Some(0);
            }
        }
    }
    Some(mask)
}

/// Filter `mask` (for `num_tx <= 64`) to transcripts in which strictly ascending `segs` are contiguous.
#[inline]
fn filter_mask_contiguous_segs(
    mut mask: u64,
    segs: &[super::AlignedNodeSeg],
    node_masks: &[u64],
) -> Option<u64> {
    for w in segs.windows(2) {
        let a = w[0].node_id as usize;
        let b = w[1].node_id as usize;
        let gap = b - a - 1;
        if gap == 0 {
            continue;
        }
        if gap > (mask.count_ones() as usize) * 8 {
            return None;
        }
        for &nm in &node_masks[(a + 1)..b] {
            mask &= !nm;
            if mask == 0 {
                return Some(0);
            }
        }
    }
    Some(mask)
}

/// Evaluate fragment-length orientation/range check for a single pair of transcript coordinates.
#[inline]
fn eval_pair_flen(
    pos_5p: u32,
    pos_5p_end: u32,
    pos_3p_start: u32,
    pos_3p_end: u32,
    max_dovetail_left: u32,
    max_dovetail_right: u32,
    max_frag_len: u32,
) -> Option<u32> {
    if pos_3p_end <= pos_5p {
        return None;
    }
    let left_over = pos_5p.saturating_sub(pos_3p_start);
    let right_over = pos_5p_end.saturating_sub(pos_3p_end);
    // Accept standard inward pairs (`left_over == 0 && right_over == 0`), strictly
    // contained shorter/trimmed `mate_3p` (`left_over == 0`), and genuine read-through
    // dovetails (`left_over > 0`) bounded symmetrically by soft-clip tolerances.
    let flen = if left_over == 0 {
        pos_3p_end.max(pos_5p_end) - pos_5p
    } else if left_over <= max_dovetail_left && right_over <= max_dovetail_right {
        pos_3p_end - pos_5p
    } else {
        return None;
    };
    if flen <= max_frag_len {
        Some(flen)
    } else {
        None
    }
}

/// Record one compatible transcript `(tid, flen)` with lazy `compat_flens` allocation.
#[inline]
#[allow(clippy::too_many_arguments)]
fn push_compat_tx_flen(
    tid: u32,
    flen: u32,
    compat_txs: &mut SmallVec<[u32; 4]>,
    compat_flens: &mut SmallVec<[u16; 4]>,
    first_fl: &mut u32,
    sum: &mut u64,
    cnt: &mut u64,
) {
    compat_txs.push(tid);
    if *cnt == 0 {
        *first_fl = flen;
    } else if !compat_flens.is_empty() {
        compat_flens.push(flen.min(u16::MAX as u32) as u16);
    } else if flen != *first_fl {
        compat_flens.reserve(*cnt as usize + 1);
        compat_flens.resize(*cnt as usize, (*first_fl).min(u16::MAX as u32) as u16);
        compat_flens.push(flen.min(u16::MAX as u32) as u16);
    }
    *sum += flen as u64;
    *cnt += 1;
}

/// Check a single transcript for disjoint mates (`n3_first > n5_last`) using O(1) adjacent-node shortcuts.
#[inline]
#[allow(clippy::too_many_arguments)]
fn check_disjoint_tx(
    tid: usize,
    t: &crate::index::TranscriptRecord,
    all_tx_nodes: &[u16],
    all_tx_prefix: &[u32],
    m5_segs: &[super::AlignedNodeSeg],
    m3_segs: &[super::AlignedNodeSeg],
    n3_first: u16,
    start_off_5p: u32,
    end_off_5p_last: u32,
    start_off_3p: u32,
    end_off_3p: u32,
    max_dovetail_left: u32,
    max_dovetail_right: u32,
    max_frag_len: u32,
    compat_txs: &mut SmallVec<[u32; 4]>,
    compat_flens: &mut SmallVec<[u16; 4]>,
    first_fl: &mut u32,
    sum: &mut u64,
    cnt: &mut u64,
) {
    let ts = t.tx_node_offset as usize;
    let tn = t.num_nodes as usize;
    let tnodes = &all_tx_nodes[ts..ts + tn];
    let Some((idx_5p_s, idx_5p_e)) = segs_tx_node_range(m5_segs, tnodes) else {
        return;
    };
    let p1 = idx_5p_e + 1;
    if p1 >= tn {
        return;
    }
    let v1 = tnodes[p1];
    let idx_3p_s = if v1 == n3_first {
        p1
    } else if v1 > n3_first {
        return;
    } else {
        let p2 = p1 + 1;
        if p2 >= tn {
            return;
        }
        let v2 = tnodes[p2];
        if v2 == n3_first {
            p2
        } else if v2 > n3_first {
            return;
        } else if let Ok(off) = tnodes[p2 + 1..].binary_search(&n3_first) {
            p2 + 1 + off
        } else {
            return;
        }
    };
    let m3_len = m3_segs.len();
    let idx_3p_e = idx_3p_s + m3_len - 1;
    if idx_3p_e >= tn {
        return;
    }
    for i in 1..m3_len {
        if tnodes[idx_3p_s + i] != m3_segs[i].node_id {
            return;
        }
    }
    let prefix = &all_tx_prefix[ts..ts + tn];
    let pos_5p = prefix[idx_5p_s] + start_off_5p;
    let pos_5p_end = prefix[idx_5p_e] + end_off_5p_last;
    let pos_3p_start = prefix[idx_3p_s] + start_off_3p;
    let pos_3p_end = prefix[idx_3p_e] + end_off_3p;
    if let Some(flen) = eval_pair_flen(
        pos_5p,
        pos_5p_end,
        pos_3p_start,
        pos_3p_end,
        max_dovetail_left,
        max_dovetail_right,
        max_frag_len,
    ) {
        push_compat_tx_flen(
            tid as u32,
            flen,
            compat_txs,
            compat_flens,
            first_fl,
            sum,
            cnt,
        );
    }
}

/// Fused fragment-length calculation AND compatible-transcript discovery in a single pass
/// over `gene_id`'s transcripts (eliminates the second per-gene transcript scan in `QuantShard`).
pub fn compute_pair_fragment_length(
    idx: &MmapIndex,
    gene_id: u32,
    mate_5p: &ReadAlignment,
    mate_3p: &ReadAlignment,
    max_frag_len: u32,
) -> Option<(u32, SmallVec<[u32; 4]>)> {
    compute_pair_fragment_length_with_flens(idx, gene_id, mate_5p, mate_3p, max_frag_len)
        .map(|(fl, txs, _)| (fl, txs))
}

/// Same as [`compute_pair_fragment_length`], also returning per-transcript implied fragment lengths
/// (`compat_flens`, parallel to `compat_txs`) when transcripts disagree (`min_fl != max_fl`).
#[allow(clippy::type_complexity)]
pub(crate) fn compute_pair_fragment_length_with_flens(
    idx: &MmapIndex,
    gene_id: u32,
    mate_5p: &ReadAlignment,
    mate_3p: &ReadAlignment,
    max_frag_len: u32,
) -> Option<(u32, SmallVec<[u32; 4]>, SmallVec<[u16; 4]>)> {
    let g = &idx.genes()[gene_id as usize];
    let tx_off = g.tx_offset as usize;
    let num_tx = g.num_tx as usize;
    let node_off = g.node_offset as usize;
    let num_nodes = g.num_nodes as usize;

    let mut compat_txs: SmallVec<[u32; 4]> = SmallVec::new();
    let mut compat_flens: SmallVec<[u16; 4]> = SmallVec::new();
    let mut first_fl = 0u32;
    let mut sum: u64 = 0;
    let mut cnt: u64 = 0;
    let start_off_5p = mate_5p.start_offset_in_first_node();
    let end_off_5p_last = mate_5p.end_offset_in_last_node();
    let start_off_3p = mate_3p.start_offset_in_first_node();
    let end_off_3p = mate_3p.end_offset_in_last_node();
    let max_dovetail_left = mate_3p.soft_left.max(mate_5p.soft_right).max(10) + 5;
    let max_dovetail_right = mate_5p.soft_right.max(mate_3p.soft_left).max(10) + 5;

    let m5_segs = mate_5p.segs.as_slice();
    let m3_segs = mate_3p.segs.as_slice();

    if num_tx > 0 && !m5_segs.is_empty() && !m3_segs.is_empty() {
        let same_single_node = m5_segs.len() == 1
            && m3_segs.len() == 1
            && m5_segs[0].node_id == m3_segs[0].node_id;

        if same_single_node {
            // Both mates reside in the same single CSG node: `prefix[idx]` cancels out,
            // so fragment length is identical across all transcripts containing `target`.
            if let Some(flen) = eval_pair_flen(
                start_off_5p,
                end_off_5p_last,
                start_off_3p,
                end_off_3p,
                max_dovetail_left,
                max_dovetail_right,
                max_frag_len,
            ) {
                let target = m5_segs[0].node_id;
                if num_tx <= 64 {
                    let mask = idx.node_tx_mask()[node_off + (target as usize)];
                    if mask != 0 {
                        compat_txs.reserve(mask.count_ones() as usize);
                        let mut m = mask;
                        while m != 0 {
                            let rel = m.trailing_zeros() as usize;
                            m &= m - 1;
                            compat_txs.push((tx_off + rel) as u32);
                        }
                        return Some((flen, compat_txs, SmallVec::new()));
                    }
                } else {
                    let transcripts = &idx.transcripts()[tx_off..tx_off + num_tx];
                    let all_tx_nodes = idx.tx_nodes();
                    for (rel, t) in transcripts.iter().enumerate() {
                        let ts = t.tx_node_offset as usize;
                        let tn = t.num_nodes as usize;
                        if tn == 0 {
                            continue;
                        }
                        let tnodes = &all_tx_nodes[ts..ts + tn];
                        if target >= tnodes[0]
                            && target <= tnodes[tn - 1]
                            && tnodes.binary_search(&target).is_ok()
                        {
                            compat_txs.push((tx_off + rel) as u32);
                        }
                    }
                    if !compat_txs.is_empty() {
                        return Some((flen, compat_txs, SmallVec::new()));
                    }
                }
            }
        } else {
            let n5_first = m5_segs[0].node_id;
            let n5_last = m5_segs[m5_segs.len() - 1].node_id;
            let n3_first = m3_segs[0].node_id;
            let n3_last = m3_segs[m3_segs.len() - 1].node_id;

            // Strictly ascending transcript node arrays can only match strictly ascending mate paths
            // with `idx_3p_e >= idx_5p_s` (`n3_last >= n5_first`).
            let paths_valid = n3_last >= n5_first
                && m5_segs.windows(2).all(|w| w[1].node_id > w[0].node_id)
                && m3_segs.windows(2).all(|w| w[1].node_id > w[0].node_id);

            if paths_valid {
                let node_masks: &[u64] = if num_tx <= 64 {
                    &idx.node_tx_mask()[node_off..node_off + num_nodes]
                } else {
                    &[]
                };
                let mut mask = if num_tx <= 64 {
                    let mut m = u64::MAX;
                    for seg in m5_segs {
                        m &= node_masks[seg.node_id as usize];
                    }
                    for seg in m3_segs {
                        m &= node_masks[seg.node_id as usize];
                    }
                    m
                } else {
                    1
                };

                if mask != 0 {
                    if n3_first <= n5_last {
                        // Overlapping mates in node-ID range: any compatible transcript must contain
                        // their merged contiguous union path `union_path`, so relative coordinates and
                        // `flen` are identical across all compatible transcripts (zero `prefix` reads!).
                        let nodes = &idx.nodes()[node_off..node_off + num_nodes];
                        let mut union_path: SmallVec<[u16; 8]> = SmallVec::new();
                        let coords = if n3_first >= n5_first {
                            m5_segs
                                .iter()
                                .position(|s| s.node_id == n3_first)
                                .and_then(|k| {
                                    let ov = (m5_segs.len() - k).min(m3_segs.len());
                                    for j in 0..ov {
                                        if m5_segs[k + j].node_id != m3_segs[j].node_id {
                                            return None;
                                        }
                                    }
                                    let mut m5_to_k = 0u32;
                                    for seg in &m5_segs[..k] {
                                        m5_to_k += nodes[seg.node_id as usize].len;
                                        union_path.push(seg.node_id);
                                    }
                                    let mut m5_before_last = m5_to_k;
                                    for seg in &m5_segs[k..m5_segs.len() - 1] {
                                        m5_before_last += nodes[seg.node_id as usize].len;
                                    }
                                    let mut m3_before_last = 0u32;
                                    for seg in &m3_segs[..m3_segs.len() - 1] {
                                        m3_before_last += nodes[seg.node_id as usize].len;
                                    }
                                    if k + m3_segs.len() >= m5_segs.len() {
                                        for seg in m3_segs {
                                            union_path.push(seg.node_id);
                                        }
                                    } else {
                                        for seg in &m5_segs[k..] {
                                            union_path.push(seg.node_id);
                                        }
                                    }
                                    Some((
                                        start_off_5p,
                                        m5_before_last + end_off_5p_last,
                                        m5_to_k + start_off_3p,
                                        m5_to_k + m3_before_last + end_off_3p,
                                    ))
                                })
                        } else {
                            // Cross-node dovetail (`n3_first < n5_first <= n3_last`).
                            m3_segs
                                .iter()
                                .position(|s| s.node_id == n5_first)
                                .and_then(|k| {
                                    let ov = (m3_segs.len() - k).min(m5_segs.len());
                                    for j in 0..ov {
                                        if m3_segs[k + j].node_id != m5_segs[j].node_id {
                                            return None;
                                        }
                                    }
                                    let mut m3_to_k = 0u32;
                                    for seg in &m3_segs[..k] {
                                        m3_to_k += nodes[seg.node_id as usize].len;
                                        union_path.push(seg.node_id);
                                    }
                                    let mut m3_before_last = m3_to_k;
                                    for seg in &m3_segs[k..m3_segs.len() - 1] {
                                        m3_before_last += nodes[seg.node_id as usize].len;
                                    }
                                    let mut m5_before_last = 0u32;
                                    for seg in &m5_segs[..m5_segs.len() - 1] {
                                        m5_before_last += nodes[seg.node_id as usize].len;
                                    }
                                    if k + m5_segs.len() >= m3_segs.len() {
                                        for seg in m5_segs {
                                            union_path.push(seg.node_id);
                                        }
                                    } else {
                                        for seg in &m3_segs[k..] {
                                            union_path.push(seg.node_id);
                                        }
                                    }
                                    Some((
                                        m3_to_k + start_off_5p,
                                        m3_to_k + m5_before_last + end_off_5p_last,
                                        start_off_3p,
                                        m3_before_last + end_off_3p,
                                    ))
                                })
                        };

                        if let Some((pos_5p, pos_5p_end, pos_3p_start, pos_3p_end)) = coords {
                            if let Some(flen) = eval_pair_flen(
                                pos_5p,
                                pos_5p_end,
                                pos_3p_start,
                                pos_3p_end,
                                max_dovetail_left,
                                max_dovetail_right,
                                max_frag_len,
                            ) {
                                if num_tx <= 64 {
                                    if let Some(exact_mask) = filter_mask_contiguous_u16(
                                        mask,
                                        &union_path,
                                        node_masks,
                                    ) {
                                        if exact_mask != 0 {
                                            compat_txs.reserve(exact_mask.count_ones() as usize);
                                            let mut m = exact_mask;
                                            while m != 0 {
                                                let rel = m.trailing_zeros() as usize;
                                                m &= m - 1;
                                                compat_txs.push((tx_off + rel) as u32);
                                            }
                                            return Some((flen, compat_txs, SmallVec::new()));
                                        }
                                    } else {
                                        let transcripts = idx.transcripts();
                                        let all_tx_nodes = idx.tx_nodes();
                                        while mask != 0 {
                                            let rel = mask.trailing_zeros() as usize;
                                            mask &= mask - 1;
                                            let tid = tx_off + rel;
                                            let t = &transcripts[tid];
                                            let ts = t.tx_node_offset as usize;
                                            let tn = t.num_nodes as usize;
                                            if u16_path_in_tx(
                                                &union_path,
                                                &all_tx_nodes[ts..ts + tn],
                                            ) {
                                                compat_txs.push(tid as u32);
                                            }
                                        }
                                        if !compat_txs.is_empty() {
                                            return Some((flen, compat_txs, SmallVec::new()));
                                        }
                                    }
                                } else {
                                    let transcripts = &idx.transcripts()[tx_off..tx_off + num_tx];
                                    let all_tx_nodes = idx.tx_nodes();
                                    for (rel, t) in transcripts.iter().enumerate() {
                                        let ts = t.tx_node_offset as usize;
                                        let tn = t.num_nodes as usize;
                                        if u16_path_in_tx(&union_path, &all_tx_nodes[ts..ts + tn]) {
                                            compat_txs.push((tx_off + rel) as u32);
                                        }
                                    }
                                    if !compat_txs.is_empty() {
                                        return Some((flen, compat_txs, SmallVec::new()));
                                    }
                                }
                            }
                        }
                    } else if num_tx <= 64 {
                        // Disjoint mates (`n3_first > n5_last`) on `num_tx <= 64` gene:
                        // resolve contiguity and intervening node lengths directly from `node_masks`
                        // whenever gaps are bounded, falling back to hoisted `tx_nodes` otherwise.
                        let mut resolved_by_mask = false;
                        if let Some(m1) = filter_mask_contiguous_segs(mask, m5_segs, node_masks) {
                            if let Some(exact_mask) =
                                filter_mask_contiguous_segs(m1, m3_segs, node_masks)
                            {
                                mask = exact_mask;
                                if mask == 0 {
                                    resolved_by_mask = true;
                                } else {
                                    let gap_start = (n5_last as usize) + 1;
                                    let gap_end = n3_first as usize;
                                    let gap_nodes = gap_end - gap_start;
                                    if gap_nodes <= (mask.count_ones() as usize) * 8 {
                                        let nodes = &idx.nodes()[node_off..node_off + num_nodes];
                                        let mut common_gap = 0u32;
                                        let mut diff_nodes = [(0u64, 0u32); 8];
                                        let mut n_diff = 0usize;
                                        let mut too_many = false;
                                        for m_nid in gap_start..gap_end {
                                            let hit = node_masks[m_nid] & mask;
                                            if hit == mask {
                                                common_gap += nodes[m_nid].len;
                                            } else if hit != 0 {
                                                if n_diff < diff_nodes.len() {
                                                    diff_nodes[n_diff] = (hit, nodes[m_nid].len);
                                                    n_diff += 1;
                                                } else {
                                                    too_many = true;
                                                    break;
                                                }
                                            }
                                        }
                                        if !too_many {
                                            resolved_by_mask = true;
                                            let mut m5_before_last = 0u32;
                                            for seg in &m5_segs[..m5_segs.len() - 1] {
                                                m5_before_last += nodes[seg.node_id as usize].len;
                                            }
                                            let m5_full = m5_before_last + nodes[n5_last as usize].len;
                                            let mut m3_before_last = 0u32;
                                            for seg in &m3_segs[..m3_segs.len() - 1] {
                                                m3_before_last += nodes[seg.node_id as usize].len;
                                            }
                                            let pos_5p = start_off_5p;
                                            let pos_5p_end = m5_before_last + end_off_5p_last;
                                            let base_3p_start = m5_full + common_gap + start_off_3p;
                                            let base_3p_end =
                                                m5_full + common_gap + m3_before_last + end_off_3p;
                                            if n_diff == 0 {
                                                if let Some(flen) = eval_pair_flen(
                                                    pos_5p,
                                                    pos_5p_end,
                                                    base_3p_start,
                                                    base_3p_end,
                                                    max_dovetail_left,
                                                    max_dovetail_right,
                                                    max_frag_len,
                                                ) {
                                                    compat_txs.reserve(mask.count_ones() as usize);
                                                    let mut m = mask;
                                                    while m != 0 {
                                                        let rel = m.trailing_zeros() as usize;
                                                        m &= m - 1;
                                                        compat_txs.push((tx_off + rel) as u32);
                                                    }
                                                    return Some((flen, compat_txs, SmallVec::new()));
                                                }
                                            } else {
                                                let mut m = mask;
                                                while m != 0 {
                                                    let rel = m.trailing_zeros() as usize;
                                                    m &= m - 1;
                                                    let bit = 1u64 << rel;
                                                    let mut extra = 0u32;
                                                    for &(dm, dlen) in &diff_nodes[..n_diff] {
                                                        if (dm & bit) != 0 {
                                                            extra += dlen;
                                                        }
                                                    }
                                                    if let Some(flen) = eval_pair_flen(
                                                        pos_5p,
                                                        pos_5p_end,
                                                        base_3p_start + extra,
                                                        base_3p_end + extra,
                                                        max_dovetail_left,
                                                        max_dovetail_right,
                                                        max_frag_len,
                                                    ) {
                                                        push_compat_tx_flen(
                                                            (tx_off + rel) as u32,
                                                            flen,
                                                            &mut compat_txs,
                                                            &mut compat_flens,
                                                            &mut first_fl,
                                                            &mut sum,
                                                            &mut cnt,
                                                        );
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                        if !resolved_by_mask && mask != 0 {
                            let transcripts = idx.transcripts();
                            let all_tx_nodes = idx.tx_nodes();
                            let all_tx_prefix = idx.tx_node_prefix_len();
                            while mask != 0 {
                                let rel = mask.trailing_zeros() as usize;
                                mask &= mask - 1;
                                let tid = tx_off + rel;
                                check_disjoint_tx(
                                    tid,
                                    &transcripts[tid],
                                    all_tx_nodes,
                                    all_tx_prefix,
                                    m5_segs,
                                    m3_segs,
                                    n3_first,
                                    start_off_5p,
                                    end_off_5p_last,
                                    start_off_3p,
                                    end_off_3p,
                                    max_dovetail_left,
                                    max_dovetail_right,
                                    max_frag_len,
                                    &mut compat_txs,
                                    &mut compat_flens,
                                    &mut first_fl,
                                    &mut sum,
                                    &mut cnt,
                                );
                            }
                        }
                    } else {
                        // Disjoint mates (`n3_first > n5_last`) on `num_tx > 64` gene.
                        let transcripts = &idx.transcripts()[tx_off..tx_off + num_tx];
                        let all_tx_nodes = idx.tx_nodes();
                        let all_tx_prefix = idx.tx_node_prefix_len();
                        for (rel, t) in transcripts.iter().enumerate() {
                            check_disjoint_tx(
                                tx_off + rel,
                                t,
                                all_tx_nodes,
                                all_tx_prefix,
                                m5_segs,
                                m3_segs,
                                n3_first,
                                start_off_5p,
                                end_off_5p_last,
                                start_off_3p,
                                end_off_3p,
                                max_dovetail_left,
                                max_dovetail_right,
                                max_frag_len,
                                &mut compat_txs,
                                &mut compat_flens,
                                &mut first_fl,
                                &mut sum,
                                &mut cnt,
                            );
                        }
                    }
                }
            }
        }
    }
    if let Some(avg) = sum.checked_div(cnt) {
        return Some((avg as u32, compat_txs, compat_flens));
    }

    let len_5p: u32 = mate_5p.segs.iter().map(|s| s.ref_len).sum();
    let len_3p: u32 = mate_3p.segs.iter().map(|s| s.ref_len).sum();

    // Paired-end circular back-splice (`--circ`): either mate crosses a back-splice (`dst <= src`),
    // so linear CSG node order wraps around the circularized exon(s). Verify the partner mate
    // falls within the circularized exon span `[bs_lo..=bs_hi]` so unrelated distant alignments
    // are not falsely paired as circRNAs.
    if mate_5p.has_circ || mate_3p.has_circ {
        let find_bs = |aln: &ReadAlignment| -> Option<(u16, u16)> {
            aln.segs
                .windows(2)
                .find(|w| w[1].node_id <= w[0].node_id)
                .map(|w| (w[1].node_id, w[0].node_id))
        };
        let (bs_lo, bs_hi, partner) = if let Some((lo, hi)) = find_bs(mate_5p) {
            (lo, hi, mate_3p)
        } else if let Some((lo, hi)) = find_bs(mate_3p) {
            (lo, hi, mate_5p)
        } else {
            return None;
        };
        if !partner
            .segs
            .iter()
            .all(|s| s.node_id >= bs_lo && s.node_id <= bs_hi)
        {
            return None;
        }
        let flen = len_5p.saturating_add(len_3p).clamp(1, max_frag_len);
        return Some((flen, compat_txs, SmallVec::new()));
    }

    let nodes = idx.gene_nodes(gene_id);
    let n5_first = mate_5p.first_node() as usize;
    let n5_last = mate_5p.last_node() as usize;
    let n3_first = mate_3p.first_node() as usize;
    let n3_last = mate_3p.last_node() as usize;
    if n3_last < n5_first || n3_first < n5_first {
        return None;
    }
    let novel_dovetail_left = if n3_first == n5_first {
        start_off_5p.saturating_sub(start_off_3p)
    } else {
        0
    };
    if novel_dovetail_left > max_dovetail_left {
        return None;
    }

    // Compute exact transcriptomic span across aligned/bridged segments without inflating
    // by skipped exons inside novel splice junctions or intervening skipped/RI nodes!
    let span_i64: i64 = if n3_first >= n5_last && novel_dovetail_left == 0 {
        let end_off_5p = mate_5p.end_offset_in_last_node();
        let inner_gap: i64 = if n3_first == n5_last {
            (start_off_3p as i64) - (end_off_5p as i64)
        } else {
            // Prefer minimum annotated transcript distance between `n5_last` and `n3_first`
            // so unexpressed intervening RI / skipped cassette exons do not inflate the insert gap.
            let mut best_tx_gap: Option<i64> = None;
            let n5_u16 = n5_last as u16;
            let n3_u16 = n3_first as u16;
            let transcripts = &idx.transcripts()[tx_off..tx_off + num_tx];
            let all_tx_nodes = idx.tx_nodes();
            let all_tx_prefix = idx.tx_node_prefix_len();
            for t in transcripts {
                let ts = t.tx_node_offset as usize;
                let tn = t.num_nodes as usize;
                let tnodes = &all_tx_nodes[ts..ts + tn];
                if let Ok(i5) = tnodes.binary_search(&n5_u16) {
                    if let Ok(off) = tnodes[i5..].binary_search(&n3_u16) {
                        let i3 = i5 + off;
                        let prefix = &all_tx_prefix[ts..ts + tn];
                        let p5_end = (prefix[i5] + end_off_5p) as i64;
                        let p3_start = (prefix[i3] + start_off_3p) as i64;
                        let g_gap = p3_start - p5_end;
                        if g_gap >= 0 {
                            best_tx_gap = Some(match best_tx_gap {
                                Some(cur) => cur.min(g_gap),
                                None => g_gap,
                            });
                        }
                    }
                }
            }
            best_tx_gap.unwrap_or_else(|| {
                let end_5p_abs = nodes[n5_last].gene_seq_offset + end_off_5p;
                let start_3p_abs = nodes[n3_first].gene_seq_offset + start_off_3p;
                (start_3p_abs as i64) - (end_5p_abs as i64)
            })
        };
        ((len_5p as i64) + (len_3p as i64) + inner_gap).max(len_5p as i64)
    } else {
        // Overlapping mates across a novel junction: verify splice-path consistency!
        // `n3_first` MUST appear in `mate_5p.segs` AND every overlapping node between `mate_5p`
        // and `mate_3p` MUST match identically (rejecting contradictory splice paths like [0,2] vs [1]).
        let pos5 = mate_5p
            .segs
            .iter()
            .position(|s| (s.node_id as usize) == n3_first)?;
        let ov_nodes = (mate_5p.segs.len() - pos5).min(mate_3p.segs.len());
        for k in 0..ov_nodes {
            if mate_5p.segs[pos5 + k].node_id != mate_3p.segs[k].node_id {
                return None;
            }
        }
        let mut lead = 0u32;
        for seg in &mate_5p.segs[..pos5] {
            lead += seg.ref_len;
        }
        let ov_seg5 = &mate_5p.segs[pos5];
        if start_off_3p < ov_seg5.node_offset {
            let dov = ov_seg5.node_offset - start_off_3p;
            if pos5 != 0 || dov > max_dovetail_left {
                return None;
            }
            let pos_3p_end = (len_3p as i64) - (dov as i64);
            if pos_3p_end <= 0 {
                return None;
            }
            let right_over = (len_5p as i64 - pos_3p_end).max(0) as u32;
            if right_over > max_dovetail_right {
                return None;
            }
            pos_3p_end
        } else {
            lead += (start_off_3p - ov_seg5.node_offset).min(ov_seg5.ref_len);
            (len_5p as i64).max((lead as i64) + (len_3p as i64))
        }
    };

    if span_i64 > 0 && (span_i64 as u64) <= (max_frag_len as u64) {
        Some((span_i64 as u32, compat_txs, SmallVec::new()))
    } else {
        None
    }
}

/// Fast local `k=9` seed search for an unseeded/trimmed/SNP-dense partner mate restricted to
/// the anchored gene's bounded CSG window (`<= max_frag_len + 1024 bp`), then full spliced/gapped
/// extension via `extend_gene_candidate` + fragment-length concordance validation.
const K_RESCUE: usize = 9;
const K_RESCUE_MASK: u32 = (1u32 << (2 * K_RESCUE)) - 1;

/// Extract up to 8 evenly spaced, deduplicated, complexity-filtered 9-mer probes from `q`.
fn extract_rescue_probes(q: &[u8]) -> SmallVec<[(u32, u32); 8]> {
    let mut probes: SmallVec<[(u32, u32); 8]> = SmallVec::new();
    let qlen = q.len();
    if qlen < K_RESCUE {
        return probes;
    }
    let max_pos = qlen - K_RESCUE;
    let n_probes = 8usize.min(max_pos + 1);
    let step = if n_probes <= 1 {
        1
    } else {
        (max_pos / (n_probes - 1)).max(1)
    };
    let mut p = 0usize;
    while p <= max_pos && probes.len() < 8 {
        let mut code = 0u32;
        let mut cnt = [0u8; 4];
        let mut ok = true;
        for &b in &q[p..p + K_RESCUE] {
            let v = match b {
                b'A' => 0u32,
                b'C' => 1u32,
                b'G' => 2u32,
                b'T' => 3u32,
                _ => {
                    ok = false;
                    break;
                }
            };
            cnt[v as usize] += 1;
            code = (code << 2) | v;
        }
        if ok {
            let distinct = cnt.iter().filter(|&&c| c > 0).count();
            let max_c = *cnt.iter().max().unwrap_or(&0);
            // Filter homopolymer / dinucleotide low-complexity probes and deduplicate
            if distinct >= 3 && max_c <= 6 && !probes.iter().any(|&(c, _)| c == code) {
                probes.push((code, p as u32));
            }
        }
        p += step;
    }
    // Fallback for genuinely low-complexity non-homopolymer short reads: keep >=2 distinct bases
    if probes.is_empty() {
        let mut p2 = 0usize;
        while p2 <= max_pos && probes.len() < 4 {
            let mut code = 0u32;
            let mut cnt = [0u8; 4];
            let mut ok = true;
            for &b in &q[p2..p2 + K_RESCUE] {
                let v = match b {
                    b'A' => 0u32,
                    b'C' => 1u32,
                    b'G' => 2u32,
                    b'T' => 3u32,
                    _ => {
                        ok = false;
                        break;
                    }
                };
                cnt[v as usize] += 1;
                code = (code << 2) | v;
            }
            if ok && cnt.iter().filter(|&&c| c > 0).count() >= 2 && !probes.iter().any(|&(c, _)| c == code) {
                probes.push((code, p2 as u32));
            }
            p2 += step;
        }
    }
    probes
}

/// Locally score an unseeded/rescued partner mate within exact inward `max_frag_len` bounds
/// anchored on the aligned span `[anc_start..anc_end]` of the decoy hit.
fn score_partner_on_decoy_window(
    idx: &MmapIndex,
    anchor_dc: crate::align::seed::DecoyCandidate,
    anchor_len: usize,
    partner_q: &[u8],
    cfg: &AlignConfig,
    work: &mut crate::align::extend::AlignWorkBuf,
) -> i32 {
    let qlen = partner_q.len();
    if qlen < K_RESCUE {
        return i32::MIN / 4;
    }
    let probes = extract_rescue_probes(partner_q);
    if probes.is_empty() {
        return i32::MIN / 4;
    }
    let drec = &idx.decoys()[anchor_dc.decoy_id as usize];
    let dlen = drec.seq_len as usize;
    let anc_start = (anchor_dc.decoy_offset as usize)
        .saturating_sub(anchor_dc.oriented_read_pos as usize);
    let anc_end = anc_start.saturating_add(anchor_len).min(dlen);
    let max_f = cfg.max_frag_len as usize;
    let (win_s, win_e) = if cfg.pair_is_rc {
        if anchor_dc.read_is_fwd_on_decoy {
            // Forward anchor is 5' mate: reverse partner lies in [anc_start .. anc_start + max_frag_len]
            (anc_start, anc_start.saturating_add(max_f.max(anchor_len)).min(dlen))
        } else {
            // Reverse anchor is 3' mate: forward partner lies in [anc_end - max_frag_len .. anc_end]
            (anc_end.saturating_sub(max_f.max(anchor_len)), anc_end)
        }
    } else {
        (
            anc_start.saturating_sub(max_f),
            anc_end.saturating_add(max_f).min(dlen),
        )
    };
    if win_e.saturating_sub(win_s) < qlen {
        return i32::MIN / 4;
    }
    idx.unpack_decoy_slice(anchor_dc.decoy_id, win_s, win_e - win_s, &mut work.decoy_buf);
    let dseq = &work.decoy_buf;

    let mut rolling = 0u32;
    let mut valid_run = 0usize;
    let mut best_sc = i32::MIN / 4;
    let mut probe_hits = [0u8; 8];
    let mut checked: SmallVec<[usize; 16]> = SmallVec::new();
    for (rel, &b) in dseq.iter().enumerate() {
        let v = match b {
            b'A' => 0u32,
            b'C' => 1u32,
            b'G' => 2u32,
            b'T' => 3u32,
            _ => {
                valid_run = 0;
                continue;
            }
        };
        rolling = ((rolling << 2) | v) & K_RESCUE_MASK;
        valid_run += 1;
        if valid_run < K_RESCUE {
            continue;
        }
        let dpos = rel + 1 - K_RESCUE;
        for (pi, &(pcode, qpos)) in probes.iter().enumerate() {
            if rolling == pcode && probe_hits[pi] < 4 {
                probe_hits[pi] += 1;
                let qp = qpos as usize;
                if dpos >= qp && dpos - qp + qlen <= dseq.len() {
                    let start = dpos - qp;
                    if !checked.contains(&start) {
                        checked.push(start);
                        // Ungapped local alignment score (matching AlignConfig scores)
                        let mut sc = 0i32;
                        let mut best_local = 0i32;
                        for (qb, rb) in partner_q.iter().zip(&dseq[start..start + qlen]) {
                            sc += if *qb == b'N' {
                                cfg.ambig_score
                            } else if qb == rb {
                                cfg.match_score
                            } else {
                                cfg.mismatch_penalty
                            };
                            if sc > best_local {
                                best_local = sc;
                            }
                            if sc < 0 {
                                sc = 0;
                            }
                        }
                        if best_local > best_sc {
                            best_sc = best_local;
                        }
                    }
                }
            }
        }
    }
    best_sc
}

/// Local bounded `k=9` mate rescue inside a uniquely anchored gene's CSG window (`<= max_frag_len`).
/// Scans outward from the anchor with deduplicated, complexity-filtered probes and per-probe caps
/// so nearby mates are never starved by distant exons or repeats, and handles `--circ` anchors.
#[allow(clippy::too_many_arguments)]
fn rescue_partner_in_gene(
    idx: &MmapIndex,
    gene_id: u32,
    anchor_aln: &ReadAlignment,
    partner_q: &[u8],
    partner_has_n: bool,
    partner_is_sense: bool,
    cfg: &AlignConfig,
    work: &mut crate::align::extend::AlignWorkBuf,
) -> Option<ReadAlignment> {
    let qlen = partner_q.len();
    if qlen < K_RESCUE {
        return None;
    }
    let nodes = idx.gene_nodes(gene_id);
    if nodes.is_empty() {
        return None;
    }
    let gene_seq = idx.gene_seq(gene_id);
    if gene_seq.len() < K_RESCUE {
        return None;
    }

    let anc_first = anchor_aln.first_node() as usize;
    let anc_last = anchor_aln.last_node() as usize;
    let raw_start = (nodes[anc_first].gene_seq_offset + anchor_aln.start_offset_in_first_node()) as usize;
    let raw_end = (nodes[anc_last].gene_seq_offset + anchor_aln.end_offset_in_last_node()) as usize;
    let anc_lo = raw_start.min(raw_end);
    let anc_hi = raw_start.max(raw_end);
    let slack = (cfg.max_frag_len as usize).saturating_add(1024);

    // Determine search window and outward scan direction (scan_reverse = true scans from win_e down to win_s)
    let (win_s, win_e, scan_reverse) = if anchor_aln.has_circ {
        // Circular anchor: search the full circular bounding interval [bs_lo..=bs_hi]
        let mut bs_lo = anc_first.min(anc_last);
        let mut bs_hi = anc_first.max(anc_last);
        for seg in &anchor_aln.segs {
            let n = seg.node_id as usize;
            bs_lo = bs_lo.min(n);
            bs_hi = bs_hi.max(n);
        }
        let s = nodes[bs_lo].gene_seq_offset as usize;
        let e = (nodes[bs_hi].gene_seq_offset + nodes[bs_hi].len) as usize;
        (s, e.min(gene_seq.len()), false)
    } else if cfg.pair_is_rc {
        if anchor_aln.read_is_sense {
            // Anchor is 5' mate -> partner starts at or after anc_lo; scan left-to-right outward
            (anc_lo, anc_hi.saturating_add(slack).min(gene_seq.len()), false)
        } else {
            // Anchor is 3' mate -> partner ends at or before anc_hi; scan right-to-left outward
            (anc_lo.saturating_sub(slack), anc_hi.min(gene_seq.len()), true)
        }
    } else {
        (
            anc_lo.saturating_sub(slack),
            anc_hi.saturating_add(slack).min(gene_seq.len()),
            false,
        )
    };
    if win_e.saturating_sub(win_s) < K_RESCUE {
        return None;
    }

    let probes = extract_rescue_probes(partner_q);
    if probes.is_empty() {
        return None;
    }
    let mut probe_mask: u64 = 0;
    for &(pcode, _) in &probes {
        probe_mask |= 1u64 << (pcode & 63);
    }

    let mut anchors: SmallVec<[GeneAnchor; 8]> = SmallVec::new();
    let mut probe_hits = [0u8; 8];
    const MAX_HITS_PER_PROBE: u8 = 4;
    const MAX_TOTAL_ANCHORS: usize = 32;

    let push_anchor = |gpos: u32, qpos: u32, anchors: &mut SmallVec<[GeneAnchor; 8]>| {
        let nid = nodes.partition_point(|n| n.gene_seq_offset + n.len <= gpos);
        if nid < nodes.len() {
            let noff = gpos.saturating_sub(nodes[nid].gene_seq_offset);
            if noff < nodes[nid].len {
                let a = GeneAnchor::CsgNode {
                    node_id: nid as u16,
                    node_offset: noff,
                    oriented_read_pos: qpos,
                };
                if !anchors.iter().any(|x| match (*x, a) {
                    (
                        GeneAnchor::CsgNode { node_id: n1, node_offset: o1, oriented_read_pos: r1 },
                        GeneAnchor::CsgNode { node_id: n2, node_offset: o2, oriented_read_pos: r2 },
                    ) => n1 == n2 && o1 == o2 && r1 == r2,
                    _ => false,
                }) {
                    anchors.push(a);
                }
            }
        }
    };

    if !scan_reverse {
        let mut rolling = 0u32;
        let mut valid_run = 0usize;
        for (rel, &b) in gene_seq[win_s..win_e].iter().enumerate() {
            let v = match b {
                b'A' => 0u32,
                b'C' => 1u32,
                b'G' => 2u32,
                b'T' => 3u32,
                _ => {
                    valid_run = 0;
                    continue;
                }
            };
            rolling = ((rolling << 2) | v) & K_RESCUE_MASK;
            valid_run += 1;
            if valid_run < K_RESCUE {
                continue;
            }
            if (probe_mask & (1u64 << (rolling & 63))) != 0 {
                for (pi, &(pcode, qpos)) in probes.iter().enumerate() {
                    if rolling == pcode && probe_hits[pi] < MAX_HITS_PER_PROBE {
                        probe_hits[pi] += 1;
                        let gpos = (win_s + rel + 1 - K_RESCUE) as u32;
                        push_anchor(gpos, qpos, &mut anchors);
                        if anchors.len() >= MAX_TOTAL_ANCHORS {
                            break;
                        }
                    }
                }
                if anchors.len() >= MAX_TOTAL_ANCHORS {
                    break;
                }
            }
        }
    } else {
        // Outward right-to-left rolling 2-bit scan starting from `win_e - 1` down to `win_s`
        // so a 5' mate ~200 bp upstream of a 3' anchor is visited FIRST!
        let top_shift = 2 * (K_RESCUE - 1);
        let mut rolling = 0u32;
        let mut valid_run = 0usize;
        for pos in (win_s..win_e).rev() {
            let v = match gene_seq[pos] {
                b'A' => 0u32,
                b'C' => 1u32,
                b'G' => 2u32,
                b'T' => 3u32,
                _ => {
                    valid_run = 0;
                    continue;
                }
            };
            rolling = (rolling >> 2) | (v << top_shift);
            valid_run += 1;
            if valid_run < K_RESCUE {
                continue;
            }
            if (probe_mask & (1u64 << (rolling & 63))) != 0 {
                for (pi, &(pcode, qpos)) in probes.iter().enumerate() {
                    if rolling == pcode && probe_hits[pi] < MAX_HITS_PER_PROBE {
                        probe_hits[pi] += 1;
                        push_anchor(pos as u32, qpos, &mut anchors);
                        if anchors.len() >= MAX_TOTAL_ANCHORS {
                            break;
                        }
                    }
                }
                if anchors.len() >= MAX_TOTAL_ANCHORS {
                    break;
                }
            }
        }
    }
    if anchors.is_empty() {
        return None;
    }

    let min_sc = min_valid_score(qlen, cfg);
    let aln = extend_gene_candidate_min_score(
        idx,
        gene_id,
        partner_is_sense,
        anchors.iter().copied(),
        partner_q,
        partner_has_n,
        min_sc,
        cfg,
        work,
    )?;
    if aln.score >= min_sc {
        Some(aln)
    } else {
        None
    }
}

#[allow(clippy::too_many_arguments)]
fn try_rescue_unseeded_mate(
    idx: &MmapIndex,
    r1_raw: &[u8],
    r2_raw: &[u8],
    r1_clean: bool,
    r2_clean: bool,
    r1_has_n: bool,
    r2_has_n: bool,
    n_matched: usize,
    r1_rc_ready: &mut bool,
    r2_rc_ready: &mut bool,
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> SmallVec<[PairedAlignment; 2]> {
    let mut out: SmallVec<[PairedAlignment; 2]> = SmallVec::new();
    let r1_len = if r1_clean { r1_raw.len() } else { scratch.fwd_norm.len() };
    let r2_len = if r2_clean { r2_raw.len() } else { scratch.r2_fwd_norm.len() };
    let max_r1 = (r1_len as i32) * cfg.match_score;
    let max_r2 = (r2_len as i32) * cfg.match_score;
    let min_r1 = min_valid_score(r1_len, cfg);
    let min_r2 = min_valid_score(r2_len, cfg);
    let mm_drop = (cfg.match_score - cfg.mismatch_penalty).max(1);

    // Direction A: pre-filtered rescue-eligible R1 candidates sit at `[n_matched..]`.
    let n_c1 = scratch.seed.gene_candidates.len();
    for idx1 in n_matched..n_c1 {
        let c1 = scratch.seed.gene_candidates[idx1];
        let c1_gene_id = c1.gene_id();
        let c1_is_sense = c1.read_is_sense();
        let exp_r2_sense = if cfg.pair_is_rc {
            !c1_is_sense
        } else {
            c1_is_sense
        };
        let q1: &[u8] = if c1_is_sense {
            if r1_clean { r1_raw } else { &scratch.fwd_norm }
        } else {
            if !*r1_rc_ready {
                scratch.rc_norm.clear();
                append_revcomp_normalized(r1_raw, &mut scratch.rc_norm);
                *r1_rc_ready = true;
            }
            &scratch.rc_norm
        };
        let min_req_r1 = min_r1.max(max_r1 - 2 * mm_drop);
        let Some(aln1) = extend_gene_candidate_min_score(
            idx,
            c1_gene_id,
            c1_is_sense,
            scratch.seed.candidate_anchors(&c1),
            q1,
            r1_has_n,
            min_req_r1,
            cfg,
            &mut scratch.work,
        ) else {
            continue;
        };
        if aln1.score < min_req_r1 {
            continue;
        }
        let q2: &[u8] = if exp_r2_sense {
            if r2_clean { r2_raw } else { &scratch.r2_fwd_norm }
        } else {
            if !*r2_rc_ready {
                scratch.r2_rc_norm.clear();
                append_revcomp_normalized(r2_raw, &mut scratch.r2_rc_norm);
                *r2_rc_ready = true;
            }
            &scratch.r2_rc_norm
        };
        let Some(aln2) = rescue_partner_in_gene(
            idx,
            c1_gene_id,
            &aln1,
            q2,
            r2_has_n,
            exp_r2_sense,
            cfg,
            &mut scratch.work,
        ) else {
            continue;
        };
        let (mate_5p, mate_3p, r1_is_5p) = if cfg.pair_is_rc {
            if c1_is_sense {
                (aln1, aln2, true)
            } else {
                (aln2, aln1, false)
            }
        } else if (aln1.first_node(), aln1.start_offset_in_first_node())
            <= (aln2.first_node(), aln2.start_offset_in_first_node())
        {
            (aln1, aln2, true)
        } else {
            (aln2, aln1, false)
        };
        if let Some((frag_len, compat_txs, compat_flens)) =
            compute_pair_fragment_length_with_flens(
                idx,
                c1_gene_id,
                &mate_5p,
                &mate_3p,
                cfg.max_frag_len,
            )
        {
            let score = mate_5p.score + mate_3p.score;
            out.push(PairedAlignment {
                gene_id: c1_gene_id,
                mate_5p,
                mate_3p,
                r1_is_5p,
                score,
                frag_len: Some(frag_len),
                compat_txs,
                compat_flens,
            });
        }
    }

    // Direction B: pre-filtered rescue-eligible R2 candidates sit at `[n_matched..]`.
    let n_c2 = scratch.seed_r2.gene_candidates.len();
    for idx2 in n_matched..n_c2 {
        let c2 = scratch.seed_r2.gene_candidates[idx2];
        let c2_gene_id = c2.gene_id();
        let c2_is_sense = c2.read_is_sense();
        let exp_r1_sense = if cfg.pair_is_rc {
            !c2_is_sense
        } else {
            c2_is_sense
        };
        let q2: &[u8] = if c2_is_sense {
            if r2_clean { r2_raw } else { &scratch.r2_fwd_norm }
        } else {
            if !*r2_rc_ready {
                scratch.r2_rc_norm.clear();
                append_revcomp_normalized(r2_raw, &mut scratch.r2_rc_norm);
                *r2_rc_ready = true;
            }
            &scratch.r2_rc_norm
        };
        let min_req_r2 = min_r2.max(max_r2 - 2 * mm_drop);
        let Some(aln2) = extend_gene_candidate_min_score(
            idx,
            c2_gene_id,
            c2_is_sense,
            scratch.seed_r2.candidate_anchors(&c2),
            q2,
            r2_has_n,
            min_req_r2,
            cfg,
            &mut scratch.work,
        ) else {
            continue;
        };
        if aln2.score < min_req_r2 {
            continue;
        }
        let q1: &[u8] = if exp_r1_sense {
            if r1_clean { r1_raw } else { &scratch.fwd_norm }
        } else {
            if !*r1_rc_ready {
                scratch.rc_norm.clear();
                append_revcomp_normalized(r1_raw, &mut scratch.rc_norm);
                *r1_rc_ready = true;
            }
            &scratch.rc_norm
        };
        let Some(aln1) = rescue_partner_in_gene(
            idx,
            c2_gene_id,
            &aln2,
            q1,
            r1_has_n,
            exp_r1_sense,
            cfg,
            &mut scratch.work,
        ) else {
            continue;
        };
        let (mate_5p, mate_3p, r1_is_5p) = if cfg.pair_is_rc {
            if exp_r1_sense {
                (aln1, aln2, true)
            } else {
                (aln2, aln1, false)
            }
        } else if (aln1.first_node(), aln1.start_offset_in_first_node())
            <= (aln2.first_node(), aln2.start_offset_in_first_node())
        {
            (aln1, aln2, true)
        } else {
            (aln2, aln1, false)
        };
        if let Some((frag_len, compat_txs, compat_flens)) =
            compute_pair_fragment_length_with_flens(
                idx,
                c2_gene_id,
                &mate_5p,
                &mate_3p,
                cfg.max_frag_len,
            )
        {
            let score = mate_5p.score + mate_3p.score;
            out.push(PairedAlignment {
                gene_id: c2_gene_id,
                mate_5p,
                mate_3p,
                r1_is_5p,
                score,
                frag_len: Some(frag_len),
                compat_txs,
                compat_flens,
            });
        }
    }

    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::AlignedNodeSeg;
    use crate::index::{build_index_from_files, DecoyMode, IndexBuildConfig};
    use smallvec::smallvec;

    fn mk_aln(segs: SmallVec<[AlignedNodeSeg; 4]>, has_circ: bool) -> ReadAlignment {
        ReadAlignment {
            gene_id: 0,
            read_is_sense: true,
            soft_left: 0,
            soft_right: 0,
            score: 200,
            segs,
            has_circ,
            adapter_rescued: false,
        }
    }

    fn seg(node_id: u16, node_offset: u32, ref_len: u32) -> AlignedNodeSeg {
        AlignedNodeSeg {
            node_id,
            node_offset,
            ref_len,
            read_len: ref_len,
            matches: ref_len,
            mismatches: 0,
            indels: 0,
        }
    }

    #[test]
    fn test_novel_overlap_rejects_contradictory_splice_paths_and_circ_checks_span() {
        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("g.fa");
        let gtf = dir.path().join("g.gtf");
        let idx_p = dir.path().join("g.lidx");

        // 4 exons: [101,200], [301,400], [501,600], [701,800]; single annotated transcript includes all 4
        let seq = "ACGT".repeat(300);
        std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
        std::fs::write(
            &gtf,
            "chr1\tt\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t301\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t501\t600\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
             chr1\tt\texon\t701\t800\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
        )
        .unwrap();
        let cfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa, &gtf, &idx_p, &cfg).unwrap();
        let idx = MmapIndex::open(&idx_p).unwrap();

        // 1. Contradictory novel skip: mate_5p=[0,2] skips node 1, while mate_3p=[1] aligns inside node 1 -> MUST reject!
        let m5_skip = mk_aln(smallvec![seg(0, 50, 50), seg(2, 0, 50)], false);
        let m3_in_skipped = mk_aln(smallvec![seg(1, 10, 80)], false);
        assert!(
            compute_pair_fragment_length(&idx, 0, &m5_skip, &m3_in_skipped, 2000).is_none(),
            "contradictory [0,2] vs [1] novel pair must be rejected"
        );

        // 2. Contradictory overlapping paths: mate_5p=[0,2] vs mate_3p=[0,1,2] -> MUST reject!
        let m3_diff_path = mk_aln(smallvec![seg(0, 70, 30), seg(1, 0, 50), seg(2, 0, 20)], false);
        assert!(
            compute_pair_fragment_length(&idx, 0, &m5_skip, &m3_diff_path, 2000).is_none(),
            "contradictory [0,2] vs [0,1,2] novel pair must be rejected"
        );

        // 3. Consistent overlapping novel skip: mate_5p=[0:50..100, 2:0..50], mate_3p=[0:70..100, 2:0..70] -> exact flen=120!
        let m3_consistent = mk_aln(smallvec![seg(0, 70, 30), seg(2, 0, 70)], false);
        let (flen, compat) =
            compute_pair_fragment_length(&idx, 0, &m5_skip, &m3_consistent, 2000).unwrap();
        assert_eq!(flen, 120);
        assert!(compat.is_empty());

        // 4. CircRNA partner validation: back-splice 2->1 only allows partner inside [1..=2], NOT node 3!
        let m5_bs = mk_aln(smallvec![seg(2, 60, 40), seg(1, 0, 60)], true);
        let m3_out = mk_aln(smallvec![seg(3, 10, 80)], false);
        assert!(
            compute_pair_fragment_length(&idx, 0, &m5_bs, &m3_out, 2000).is_none(),
            "circRNA partner outside [1..=2] must be rejected"
        );
        let m3_in = mk_aln(smallvec![seg(1, 20, 80)], false);
        assert!(
            compute_pair_fragment_length(&idx, 0, &m5_bs, &m3_in, 2000).is_some(),
            "circRNA partner inside [1..=2] must be accepted"
        );

        // 5. Read-through dovetail pair (85 bp fragment with 15 bp adapter soft-clip and 2 bp
        // upstream adapter match) must be accepted with exact flen=85, while an unclipped
        // outward-facing inverted pair must remain rejected!
        let mut m5_dov = mk_aln(smallvec![seg(0, 10, 85)], false);
        m5_dov.soft_right = 15;
        let mut m3_dov = mk_aln(smallvec![seg(0, 8, 87)], false);
        m3_dov.soft_left = 13;
        let (dov_fl, dov_compat) =
            compute_pair_fragment_length(&idx, 0, &m5_dov, &m3_dov, 2000).unwrap();
        assert_eq!(dov_fl, 85);
        assert_eq!(dov_compat.as_slice(), &[0]);

        let m5_inv = mk_aln(smallvec![seg(1, 40, 60), seg(2, 0, 40)], false);
        let m3_inv = mk_aln(smallvec![seg(1, 0, 100)], false);
        assert!(
            compute_pair_fragment_length(&idx, 0, &m5_inv, &m3_inv, 2000).is_none(),
            "unclipped outward-facing inverted pair must be rejected"
        );

        // 6. Strictly contained quality-trimmed shorter `mate_3p` (`left_over == 0`, `right_over = 30 > 15`)
        // must be accepted on both annotated and novel paths with exact `flen = len(mate_5p)`,
        // while an unclipped left-overhanging pair with excessive `right_over` must be rejected on both!
        let m5_ann_long = mk_aln(smallvec![seg(0, 10, 90), seg(1, 0, 10)], false); // [10, 110)
        let m3_ann_trim = mk_aln(smallvec![seg(0, 20, 60)], false); // [20, 80), contained inside mate_5p
        let (trim_fl, trim_compat) =
            compute_pair_fragment_length(&idx, 0, &m5_ann_long, &m3_ann_trim, 2000).unwrap();
        assert_eq!(trim_fl, 100);
        assert_eq!(trim_compat.as_slice(), &[0]);

        let m3_ann_asym_dov = mk_aln(smallvec![seg(0, 8, 52)], false); // [8, 60): left_over=2, right_over=50
        assert!(
            compute_pair_fragment_length(&idx, 0, &m5_ann_long, &m3_ann_asym_dov, 2000).is_none(),
            "annotated left-overhanging pair with excessive right_over must be rejected"
        );

        let m5_nov_long = mk_aln(smallvec![seg(0, 10, 90), seg(2, 0, 50)], false); // len 140 across novel skip 0->2
        let m3_nov_trim = mk_aln(smallvec![seg(0, 20, 60)], false); // contained in node 0
        let (nov_trim_fl, nov_trim_compat) =
            compute_pair_fragment_length(&idx, 0, &m5_nov_long, &m3_nov_trim, 2000).unwrap();
        assert_eq!(nov_trim_fl, 140);
        assert!(nov_trim_compat.is_empty());

        let m3_nov_asym_dov = mk_aln(smallvec![seg(0, 8, 72)], false); // dov=2, pos_3p_end=70, right_over=70 > 15
        assert!(
            compute_pair_fragment_length(&idx, 0, &m5_nov_long, &m3_nov_asym_dov, 2000).is_none(),
            "novel left-overhanging pair with excessive right_over must be rejected symmetrically"
        );

        let mut m5_nov_dov = mk_aln(smallvec![seg(0, 10, 90), seg(2, 0, 40)], false); // len 130
        m5_nov_dov.soft_right = 15;
        let mut m3_nov_dov = mk_aln(smallvec![seg(0, 8, 92), seg(2, 0, 38)], false); // len 130, dov=2, pos_3p_end=128
        m3_nov_dov.soft_left = 13;
        let (nov_dov_fl, _) =
            compute_pair_fragment_length(&idx, 0, &m5_nov_dov, &m3_nov_dov, 2000).unwrap();
        assert_eq!(nov_dov_fl, 128);
    }

    #[test]
    fn test_paired_mate_rescue_recovers_short_trimmed_and_snp_dense_mates() {
        use crate::seq::revcomp;

        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("rescue.fa");
        let gtf = dir.path().join("rescue.gtf");
        let idx_p = dir.path().join("rescue.lidx");

        // Deterministic pseudo-random 2000 bp chromosome with a 2-exon gene
        let mut seq = String::with_capacity(2000);
        let bases = ['A', 'C', 'G', 'T'];
        let mut x = 0xCAFE_BABE_1234_5678u64;
        for _ in 0..2000 {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            seq.push(bases[((x >> 32) & 3) as usize]);
        }
        std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
        std::fs::write(
            &gtf,
            "chr1\tt\texon\t101\t400\t.\t+\t.\tgene_id \"GR\"; transcript_id \"TR\";\n\
             chr1\tt\texon\t801\t1200\t.\t+\t.\tgene_id \"GR\"; transcript_id \"TR\";\n",
        )
        .unwrap();
        let cfg = IndexBuildConfig {
            minimizer_k: 17,
            minimizer_w: 8,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        };
        build_index_from_files(&fa, &gtf, &idx_p, &cfg).unwrap();
        let idx = MmapIndex::open(&idx_p).unwrap();

        let acfg = AlignConfig {
            strand_mode: StrandMode::ForwardFR,
            ..Default::default()
        };
        let mut scratch = AlignScratch::new(&acfg);

        // 1. Short adapter-trimmed R2 (14 bp < k=17): R1 anchors uniquely -> R2 must be rescued!
        let r1 = &seq.as_bytes()[120..220]; // 100 bp inside exon 1
        let r2_short = revcomp(&seq.as_bytes()[850..864]); // 14 bp (< k=17) inside exon 2
        match align_paired_reads(&idx, r1, &r2_short, &acfg, &mut scratch) {
            PairedAlignOutcome::Mapped(pairs) => {
                assert_eq!(pairs.len(), 1);
                assert_eq!(pairs[0].gene_id, 0);
                assert_eq!(pairs[0].mate_3p.first_node(), 1);
            }
            other => panic!("expected short trimmed R2 to be rescued, got {other:?}"),
        }

        // 2. SNP-dense R1 (45 bp with SNP every 12 bp so ZERO 17-mers match!): R2 anchors -> R1 rescued!
        let mut r1_snp = seq.as_bytes()[150..195].to_vec();
        for pos in [10usize, 22, 34] {
            r1_snp[pos] = if r1_snp[pos] == b'A' { b'T' } else { b'A' };
        }
        let r2_clean = revcomp(&seq.as_bytes()[820..920]); // 100 bp clean anchor in exon 2
        match align_paired_reads(&idx, &r1_snp, &r2_clean, &acfg, &mut scratch) {
            PairedAlignOutcome::Mapped(pairs) => {
                assert_eq!(pairs.len(), 1);
                assert_eq!(pairs[0].gene_id, 0);
                assert_eq!(pairs[0].mate_5p.first_node(), 0);
            }
            other => panic!("expected SNP-dense R1 to be rescued from R2, got {other:?}"),
        }
    }
}
