//! Selective genomic decoy extraction (`salmon --validateMappings` style) with
//! `± (k - 1)` CSG boundary masking so exon-boundary overhangs and annotated
//! retained-intron (`RI`) nodes are never captured as decoys, ambiguous (`N`)
//! run splitting so `decoy_seq_2bit` never encodes ambiguous bases, L3-friendly
//! Bloom+bucket CSG filtering, and `rayon` parallelism across unmasked genomic
//! gaps (subdividing giant centromeric/intergenic gaps into 1 Mb overlapped tiles).

use crate::graph::BuiltSpliceGraph;
use crate::index::format::{DecoyRecord, NodeRecord, PackedSeedHit};
use crate::index::minimizer::{DecoyPostingCompactor, PostingVec, SelectiveCsgFilter};
use crate::seq::{
    extract_minimizers, for_each_minimizer, for_each_minimizer_clean, is_ambiguous,
    is_bijective_hash, pack_2bit_append, Minimizer, ReadMinimizer,
};
use rayon::prelude::*;

/// Subdivide unmasked gaps larger than 1 Mb into overlapped parallel tiles so giant
/// centromeres / gene deserts never stall a single core or allocate giant `min_buf`s.
const GAP_TILE_BP: usize = 1_048_576;

/// Configuration for selective genomic decoy extraction.
#[derive(Clone, Debug)]
pub struct DecoyExtractConfig {
    /// Padding around each CSG-colliding decoy hit cluster when forming decoy contigs (default 120 bp).
    pub decoy_window_pad: usize,
    /// Minimum decoy contig length in bp (defaults to `k`).
    pub min_decoy_len: usize,
    /// Minimum number of distinct CSG-colliding minimizers required within `cluster_span_bp`
    /// to emit a selective genomic decoy window (default `4`).
    pub min_cluster_hits: usize,
    /// Maximum genomic span (bp) between distinct CSG-colliding minimizers to form a decoy
    /// cluster (default `80` bp).
    pub cluster_span_bp: u32,
}

impl Default for DecoyExtractConfig {
    fn default() -> Self {
        Self {
            decoy_window_pad: 120,
            min_decoy_len: 17,
            min_cluster_hits: 4,
            cluster_span_bp: 80,
        }
    }
}

/// Build sorted, merged, 1-based inclusive masked intervals covering all CSG nodes on a chromosome,
/// each padded by `± (k - 1)` bp (clamped to `[1, chrom_len]`).
pub fn build_masked_csg_intervals(
    chrom_graphs: &[&BuiltSpliceGraph],
    chrom_len: u32,
    k: usize,
) -> Vec<(u32, u32)> {
    if chrom_len == 0 {
        return Vec::new();
    }
    let pad = (k.saturating_sub(1)) as u32;
    let total_nodes: usize = chrom_graphs.iter().map(|sg| sg.nodes.len()).sum();
    let mut intervals: Vec<(u32, u32)> = Vec::with_capacity(total_nodes);
    for sg in chrom_graphs {
        for nd in &sg.nodes {
            if nd.len == 0 {
                continue;
            }
            let s = nd.genomic_coord.saturating_sub(pad).max(1);
            let e = nd
                .genomic_coord
                .saturating_add(nd.len - 1)
                .saturating_add(pad)
                .min(chrom_len);
            if s <= e {
                intervals.push((s, e));
            }
        }
    }
    merge_intervals(intervals)
}

/// Build sorted, merged, 1-based inclusive masked intervals directly from flattened `NodeRecord`s
/// for a chromosome, each padded by `± (k - 1)` bp (clamped to `[1, chrom_len]`).
pub(crate) fn build_masked_csg_intervals_from_nodes(
    nodes: &[NodeRecord],
    chrom_len: u32,
    k: usize,
) -> Vec<(u32, u32)> {
    if chrom_len == 0 {
        return Vec::new();
    }
    let pad = (k.saturating_sub(1)) as u32;
    let mut intervals: Vec<(u32, u32)> = Vec::with_capacity(nodes.len());
    for nd in nodes {
        if nd.len == 0 {
            continue;
        }
        let s = nd.genomic_coord.saturating_sub(pad).max(1);
        let e = nd
            .genomic_coord
            .saturating_add(nd.len - 1)
            .saturating_add(pad)
            .min(chrom_len);
        if s <= e {
            intervals.push((s, e));
        }
    }
    merge_intervals(intervals)
}

fn merge_intervals(mut intervals: Vec<(u32, u32)>) -> Vec<(u32, u32)> {
    if intervals.is_empty() {
        return intervals;
    }
    intervals.sort_unstable();
    let mut merged: Vec<(u32, u32)> = Vec::with_capacity(intervals.len());
    let mut cur = intervals[0];
    for &(s, e) in &intervals[1..] {
        if s <= cur.1.saturating_add(1) {
            if e > cur.1 {
                cur.1 = e;
            }
        } else {
            merged.push(cur);
            cur = (s, e);
        }
    }
    merged.push(cur);
    merged
}

/// Compute the complement of sorted merged 1-based inclusive `masked` intervals within `[1, chrom_len]`.
pub fn unmasked_gaps(masked: &[(u32, u32)], chrom_len: u32) -> Vec<(u32, u32)> {
    if chrom_len == 0 {
        return Vec::new();
    }
    let mut gaps = Vec::with_capacity(masked.len() + 1);
    let mut cursor: u32 = 1;
    for &(ms, me) in masked {
        if cursor < ms {
            gaps.push((cursor, ms - 1));
        }
        if me >= chrom_len {
            return gaps;
        }
        cursor = me + 1;
    }
    if cursor <= chrom_len {
        gaps.push((cursor, chrom_len));
    }
    gaps
}

/// Split a slice at ambiguous (`N`/IUPAC) runs, yielding contiguous unambiguous sub-ranges
/// `[start..end)` of length `>= min_len`.
fn split_unambiguous_runs(seq: &[u8], min_len: usize) -> Vec<(usize, usize)> {
    let mut runs = Vec::new();
    let mut i = 0usize;
    let n = seq.len();
    while i < n {
        while i < n && is_ambiguous(seq[i]) {
            i += 1;
        }
        let start = i;
        while i < n && !is_ambiguous(seq[i]) {
            i += 1;
        }
        if i - start >= min_len {
            runs.push((start, i));
        }
    }
    runs
}

/// Decoy hits collected for a single unambiguous contig.
enum PendingHits {
    Bijective(Vec<ReadMinimizer>),
    Colliding(Vec<Minimizer>),
}

/// Per-gap decoy candidate discovered in parallel before deterministic assembly.
struct PendingDecoy {
    genomic_start: u32,
    genomic_end: u32,
    /// Minimizers on this clean (ambiguous-free) contig that collide with `csg_filter`.
    hits: PendingHits,
}

/// Collect CSG-colliding `(abs_1based_pos, hash)` across `[gap_start..=gap_end]` (1-based),
/// subdividing gaps `> GAP_TILE_BP` into overlapped tiles in parallel with exact boundary invariance.
fn collect_gap_raw_hits(
    gap_slice: &[u8],
    gap_start: u32,
    csg_filter: &SelectiveCsgFilter,
    k: usize,
    w: usize,
    hash_bits: u32,
) -> Vec<(u32, u64)> {
    let gap_len = gap_slice.len();
    if gap_len <= GAP_TILE_BP {
        let mut raw_hits = Vec::new();
        for_each_minimizer(gap_slice, k, w, hash_bits, |m| {
            if csg_filter.contains(m.hash) {
                raw_hits.push((gap_start + m.pos, m.hash));
            }
        });
        return raw_hits;
    }

    // Exact overlapped tiling: pad by `k + w` on both sides so every `w`-window covering any
    // kept position `[keep_lo..keep_hi)` lies 100% strictly inside the tile slice.
    let pad = k + w;
    let n_tiles = gap_len.div_ceil(GAP_TILE_BP);
    let per_tile: Vec<Vec<(u32, u64)>> = (0..n_tiles)
        .into_par_iter()
        .map(|t| {
            let keep_lo = t * GAP_TILE_BP;
            let keep_hi = (keep_lo + GAP_TILE_BP).min(gap_len);
            let slice_lo = keep_lo.saturating_sub(pad);
            let slice_hi = (keep_hi + pad).min(gap_len);
            let rel_lo = (keep_lo - slice_lo) as u32;
            let rel_hi = (keep_hi - slice_lo) as u32;
            let mut hits = Vec::new();
            for_each_minimizer(&gap_slice[slice_lo..slice_hi], k, w, hash_bits, |m| {
                if m.pos >= rel_lo && m.pos < rel_hi && csg_filter.contains(m.hash) {
                    let gap_off = (slice_lo as u32) + m.pos;
                    hits.push((gap_start + gap_off, m.hash));
                }
            });
            hits
        })
        .collect();

    let total: usize = per_tile.iter().map(Vec::len).sum();
    let mut raw_hits = Vec::with_capacity(total);
    for mut v in per_tile {
        raw_hits.append(&mut v);
    }
    raw_hits
}

/// Extract selective genomic decoys for a single chromosome outside its `± (k - 1)` padded
/// CSG node intervals, retaining only windows containing clustered CSG-colliding minimizers.
#[allow(clippy::too_many_arguments)]
pub fn extract_chrom_decoys(
    chrom_seq: &[u8],
    chrom_graphs: &[&BuiltSpliceGraph],
    csg_filter: &SelectiveCsgFilter,
    k: usize,
    w: usize,
    hash_bits: u32,
    cfg: &DecoyExtractConfig,
    decoys_out: &mut Vec<DecoyRecord>,
    decoy_seq_2bit: &mut Vec<u8>,
    decoy_postings: &mut PostingVec,
) {
    let chrom_len = chrom_seq.len() as u32;
    let masked = build_masked_csg_intervals(chrom_graphs, chrom_len, k);
    extract_chrom_decoys_with_masked(
        chrom_seq,
        &masked,
        csg_filter,
        k,
        w,
        hash_bits,
        cfg,
        decoys_out,
        decoy_seq_2bit,
        decoy_postings,
        None,
    );
}

/// Extract selective genomic decoys for a single chromosome outside precomputed sorted, merged
/// 1-based inclusive `masked` CSG node intervals.
#[allow(clippy::too_many_arguments)]
pub(crate) fn extract_chrom_decoys_with_masked(
    chrom_seq: &[u8],
    masked: &[(u32, u32)],
    csg_filter: &SelectiveCsgFilter,
    k: usize,
    w: usize,
    hash_bits: u32,
    cfg: &DecoyExtractConfig,
    decoys_out: &mut Vec<DecoyRecord>,
    decoy_seq_2bit: &mut Vec<u8>,
    decoy_postings: &mut PostingVec,
    mut compactor: Option<&mut DecoyPostingCompactor>,
) {
    let chrom_len = chrom_seq.len() as u32;
    let gaps = unmasked_gaps(masked, chrom_len);
    let min_len = cfg.min_decoy_len.max(k);
    let req = cfg.min_cluster_hits.max(1);
    let span = cfg.cluster_span_bp;
    let bijective = is_bijective_hash(k, hash_bits);

    let per_gap_pending: Vec<Vec<PendingDecoy>> = gaps
        .par_iter()
        .map_init(Vec::new, |min_buf, &(gap_start, gap_end)| {
            let gap_len = (gap_end - gap_start + 1) as usize;
            if gap_len < min_len {
                return Vec::new();
            }
            let g0 = (gap_start - 1) as usize;
            let g1 = gap_end as usize;
            let gap_slice = &chrom_seq[g0..g1];

            let raw_hits = collect_gap_raw_hits(gap_slice, gap_start, csg_filter, k, w, hash_bits);
            if raw_hits.len() < req {
                return Vec::new();
            }

            // Require at least `min_cluster_hits` DISTINCT CSG-colliding minimizers within `cluster_span_bp`.
            let mut hit_windows: Vec<(u32, u32)> = Vec::new();
            if req == 1 {
                for &(abs_start, _) in &raw_hits {
                    let abs_end = abs_start + (k as u32) - 1;
                    let ws = abs_start
                        .saturating_sub(cfg.decoy_window_pad as u32)
                        .max(gap_start);
                    let we = abs_end
                        .saturating_add(cfg.decoy_window_pad as u32)
                        .min(gap_end);
                    hit_windows.push((ws, we));
                }
            } else {
                let mut left = 0usize;
                for right in 0..raw_hits.len() {
                    let (r_pos, r_hash) = raw_hits[right];
                    while left < right && r_pos - raw_hits[left].0 > span {
                        left += 1;
                    }
                    let mut distinct = 1usize;
                    if right > left {
                        for i in left..right {
                            let hi = raw_hits[i].1;
                            if hi != r_hash && !raw_hits[left..i].iter().any(|&(_, h)| h == hi) {
                                distinct += 1;
                                if distinct >= req {
                                    break;
                                }
                            }
                        }
                    }
                    if distinct >= req {
                        let abs_start = raw_hits[left].0;
                        let abs_end = r_pos + (k as u32) - 1;
                        let ws = abs_start
                            .saturating_sub(cfg.decoy_window_pad as u32)
                            .max(gap_start);
                        let we = abs_end
                            .saturating_add(cfg.decoy_window_pad as u32)
                            .min(gap_end);
                        hit_windows.push((ws, we));
                    }
                }
            }
            if hit_windows.is_empty() {
                return Vec::new();
            }

            let merged_windows = merge_intervals(hit_windows);
            let mut local_decoys = Vec::new();

            for (ws, we) in merged_windows {
                let w0 = (ws - 1) as usize;
                let w1 = we as usize;
                let win_slice = &chrom_seq[w0..w1];

                // Split window at ambiguous ('N'/IUPAC) runs so 2-bit decoy never encodes 'N'
                for (rs, re) in split_unambiguous_runs(win_slice, min_len) {
                    let clean_slice = &win_slice[rs..re];
                    let hits = if bijective {
                        let mut hits = Vec::new();
                        for_each_minimizer_clean(clean_slice, k, w, hash_bits, |m| {
                            if csg_filter.contains(m.hash) {
                                hits.push(m);
                            }
                        });
                        if hits.len() < req {
                            continue;
                        }
                        if req >= 2 {
                            let h0 = hits[0].hash;
                            if !hits[1..].iter().any(|m| m.hash != h0) {
                                continue;
                            }
                        }
                        PendingHits::Bijective(hits)
                    } else {
                        extract_minimizers(clean_slice, k, w, hash_bits, min_buf);
                        let hits: Vec<Minimizer> = min_buf
                            .iter()
                            .copied()
                            .filter(|m| csg_filter.contains(m.hash))
                            .collect();
                        if hits.len() < req {
                            continue;
                        }
                        if req >= 2 {
                            let h0 = hits[0].hash;
                            if !hits[1..].iter().any(|m| m.hash != h0) {
                                continue;
                            }
                        }
                        PendingHits::Colliding(hits)
                    };
                    let abs_s = ws + (rs as u32);
                    let abs_e = ws + (re as u32) - 1;
                    local_decoys.push(PendingDecoy {
                        genomic_start: abs_s,
                        genomic_end: abs_e,
                        hits,
                    });
                }
            }

            local_decoys
        })
        .collect();

    // Deterministic sequential assembly in chromosome coordinate order
    for group in per_gap_pending {
        for pd in group {
            let decoy_id = decoys_out.len() as u32;
            if decoy_id >= PackedSeedHit::MAX_DECOY_ID {
                return;
            }
            let Ok(seq_byte_offset) = u32::try_from(decoy_seq_2bit.len()) else {
                return;
            };
            let s0 = (pd.genomic_start - 1) as usize;
            let e0 = pd.genomic_end as usize;
            let clean_slice = &chrom_seq[s0..e0];
            pack_2bit_append(clean_slice, decoy_seq_2bit);

            decoys_out.push(DecoyRecord {
                seq_byte_offset,
                seq_len: clean_slice.len() as u32,
            });
            match pd.hits {
                PendingHits::Bijective(hits) => {
                    decoy_postings.push_bijective_decoy_hits(
                        decoy_id,
                        &hits,
                        compactor.as_deref_mut(),
                    );
                }
                PendingHits::Colliding(hits) => {
                    decoy_postings.push_colliding_decoy_hits(decoy_id, &hits);
                }
            }
        }
    }
}

/// Extract decoys from an explicit external decoy FASTA sequence (retaining only CSG-colliding hits),
/// splitting cleanly at `N`/ambiguous runs so `decoy_seq_2bit` never encodes ambiguous bases.
#[allow(clippy::too_many_arguments)]
pub fn extract_external_decoy_seq(
    seq: &[u8],
    csg_filter: &SelectiveCsgFilter,
    k: usize,
    w: usize,
    hash_bits: u32,
    decoys_out: &mut Vec<DecoyRecord>,
    decoy_seq_2bit: &mut Vec<u8>,
    decoy_postings: &mut PostingVec,
) {
    extract_external_decoy_seq_with_compactor(
        seq,
        csg_filter,
        k,
        w,
        hash_bits,
        decoys_out,
        decoy_seq_2bit,
        decoy_postings,
        None,
    );
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn extract_external_decoy_seq_with_compactor(
    seq: &[u8],
    csg_filter: &SelectiveCsgFilter,
    k: usize,
    w: usize,
    hash_bits: u32,
    decoys_out: &mut Vec<DecoyRecord>,
    decoy_seq_2bit: &mut Vec<u8>,
    decoy_postings: &mut PostingVec,
    mut compactor: Option<&mut DecoyPostingCompactor>,
) {
    if seq.len() < k {
        return;
    }
    let bijective = is_bijective_hash(k, hash_bits);
    let mut min_buf: Vec<Minimizer> = Vec::new();
    for (rs, re) in split_unambiguous_runs(seq, k) {
        let clean_slice = &seq[rs..re];
        let matched = if bijective {
            let mut hits = Vec::new();
            for_each_minimizer_clean(clean_slice, k, w, hash_bits, |m| {
                if csg_filter.contains(m.hash) {
                    hits.push(m);
                }
            });
            if hits.is_empty() {
                continue;
            }
            PendingHits::Bijective(hits)
        } else {
            extract_minimizers(clean_slice, k, w, hash_bits, &mut min_buf);
            let hits: Vec<Minimizer> = min_buf
                .iter()
                .copied()
                .filter(|m| csg_filter.contains(m.hash))
                .collect();
            if hits.is_empty() {
                continue;
            }
            PendingHits::Colliding(hits)
        };
        let decoy_id = decoys_out.len() as u32;
        if decoy_id >= PackedSeedHit::MAX_DECOY_ID {
            return;
        }
        let Ok(seq_len) = u32::try_from(clean_slice.len()) else {
            return;
        };
        let Ok(seq_byte_offset) = u32::try_from(decoy_seq_2bit.len()) else {
            return;
        };
        pack_2bit_append(clean_slice, decoy_seq_2bit);
        decoys_out.push(DecoyRecord {
            seq_byte_offset,
            seq_len,
        });
        match matched {
            PendingHits::Bijective(hits) => {
                decoy_postings.push_bijective_decoy_hits(
                    decoy_id,
                    &hits,
                    compactor.as_deref_mut(),
                );
            }
            PendingHits::Colliding(hits) => {
                decoy_postings.push_colliding_decoy_hits(decoy_id, &hits);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_unmasked_gaps_and_padding() {
        let masked = vec![(10, 25), (30, 40)];
        assert_eq!(unmasked_gaps(&masked, 50), vec![(1, 9), (26, 29), (41, 50)]);
        assert_eq!(unmasked_gaps(&[(1, 50)], 50), Vec::<(u32, u32)>::new());
    }

    #[test]
    fn test_split_unambiguous_runs() {
        let seq = b"ACGTACGTNNNNNNTTGCATGCNACGT";
        assert_eq!(split_unambiguous_runs(seq, 5), vec![(0, 8), (14, 22)]);
    }
}
