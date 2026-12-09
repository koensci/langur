//! Parallel minimizer extraction across CSG nodes and annotated splice-junction
//! bridges, L3-friendly Bloom+bucket selective CSG filter for decoy extraction,
//! and parallel zero-alloc 2-level bucket-packed table construction (`u16` or `u32` `key_lo`).

use crate::graph::BuiltSpliceGraph;
use crate::index::format::{
    find_key_in_bucket_u16, pack_csg_inline_slot, pack_csg_multi_slot, pack_decoy_multi_slot,
    write_u32_to_u16, write_u64_to_u16, PackedSeedHit,
};
use crate::seq::{extract_minimizers, is_bijective_hash, Minimizer};
use rayon::prelude::*;

/// Compact 16-byte raw posting used for all bijective `k <= 27` builds (`33%` smaller than 24-byte).
#[derive(Copy, Clone, Debug)]
pub struct BijectivePosting {
    pub hash: u64,
    pub hit: PackedSeedHit,
}

/// Full 24-byte raw posting used when `k > 27` (`!is_bijective_hash`) to detect hash collisions.
#[derive(Copy, Clone, Debug)]
pub struct CollidingPosting {
    pub hash: u64,
    pub canon_kmer: u64,
    pub hit: PackedSeedHit,
}

/// Polymorphic container storing compact 16-byte postings whenever hashing is strictly bijective
/// (`k <= 27`) and 24-byte postings only when collision detection is required (`k > 27`).
pub enum PostingVec {
    Bijective(Vec<BijectivePosting>),
    Colliding(Vec<CollidingPosting>),
}

impl PostingVec {
    pub fn empty(bijective: bool) -> Self {
        if bijective {
            Self::Bijective(Vec::new())
        } else {
            Self::Colliding(Vec::new())
        }
    }

    pub fn len(&self) -> usize {
        match self {
            Self::Bijective(v) => v.len(),
            Self::Colliding(v) => v.len(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn sort_parallel(&mut self) {
        match self {
            Self::Bijective(v) => v.par_sort_unstable_by_key(|p| (p.hash, p.hit.0)),
            Self::Colliding(v) => v.par_sort_unstable_by_key(|p| (p.hash, p.hit.0)),
        }
    }

    #[inline]
    pub fn push(&mut self, hash: u64, canon_kmer: u64, hit: PackedSeedHit) {
        match self {
            Self::Bijective(v) => v.push(BijectivePosting { hash, hit }),
            Self::Colliding(v) => v.push(CollidingPosting {
                hash,
                canon_kmer,
                hit,
            }),
        }
    }

    #[inline]
    fn hash_at(&self, i: usize) -> u64 {
        match self {
            Self::Bijective(v) => v[i].hash,
            Self::Colliding(v) => v[i].hash,
        }
    }

    #[inline]
    fn hit_at(&self, i: usize) -> PackedSeedHit {
        match self {
            Self::Bijective(v) => v[i].hit,
            Self::Colliding(v) => v[i].hit,
        }
    }

    #[inline]
    fn canon_at(&self, i: usize) -> u64 {
        match self {
            Self::Bijective(_) => 0,
            Self::Colliding(v) => v[i].canon_kmer,
        }
    }

    fn partition_point_bucket(&self, target_bucket: usize, key_lo_bits: u32) -> usize {
        let tb = target_bucket as u64;
        match self {
            Self::Bijective(v) => v.partition_point(|p| (p.hash >> key_lo_bits) < tb),
            Self::Colliding(v) => v.partition_point(|p| (p.hash >> key_lo_bits) < tb),
        }
    }
}

/// Compact L3-friendly Bloom-prefiltered sorted bucket filter of selective CSG minimizers
/// (replaces the ~1.3 GB `FxHashMap` + `FxHashSet` with ~90 MiB built directly from sorted CSG postings).
pub struct SelectiveCsgFilter {
    bloom: Vec<u64>,
    bloom_bit_mask: usize,
    bucket_offsets: Vec<u32>,
    keys_u16: Vec<u16>,
    keys_u32: Vec<u32>,
    key_lo_u16: bool,
}

impl SelectiveCsgFilter {
    /// Build directly from already-sorted `csg_postings`, retaining only hashes occurring
    /// at most `max_occ` times in the transcriptome.
    pub fn build_from_sorted(
        csg_postings: &PostingVec,
        bucket_bits: u16,
        key_lo_u16: bool,
        max_occ: usize,
    ) -> Self {
        let key_lo_bits: u32 = if key_lo_u16 { 16 } else { 32 };
        let num_buckets = 1usize << (bucket_bits as usize);
        let cap = max_occ.min(u32::MAX as usize);
        let n_parts = (num_buckets / 4096).clamp(1, 128);
        let buckets_per_part = num_buckets.div_ceil(n_parts);

        struct FilterPart {
            counts: Vec<u32>,
            k16: Vec<u16>,
            k32: Vec<u32>,
            hashes: Vec<u64>,
        }
        let part_results: Vec<FilterPart> = (0..n_parts)
            .into_par_iter()
            .map(|p| {
                let b_start = p * buckets_per_part;
                let b_end = (b_start + buckets_per_part).min(num_buckets);
                if b_start >= b_end {
                    return FilterPart {
                        counts: Vec::new(),
                        k16: Vec::new(),
                        k32: Vec::new(),
                        hashes: Vec::new(),
                    };
                }
                let c_lo = csg_postings.partition_point_bucket(b_start, key_lo_bits);
                let c_hi = if b_end == num_buckets {
                    csg_postings.len()
                } else {
                    csg_postings.partition_point_bucket(b_end, key_lo_bits)
                };
                let mut counts = vec![0u32; b_end - b_start];
                let est = (c_hi - c_lo) / 2;
                let mut k16 = if key_lo_u16 {
                    Vec::with_capacity(est)
                } else {
                    Vec::new()
                };
                let mut k32 = if key_lo_u16 {
                    Vec::new()
                } else {
                    Vec::with_capacity(est)
                };
                let mut hashes = Vec::with_capacity(est);

                let mut ci = c_lo;
                while ci < c_hi {
                    let h = csg_postings.hash_at(ci);
                    let start = ci;
                    ci += 1;
                    while ci < c_hi && csg_postings.hash_at(ci) == h {
                        ci += 1;
                    }
                    if ci - start <= cap {
                        let b = (h >> key_lo_bits) as usize;
                        counts[b - b_start] += 1;
                        if key_lo_u16 {
                            k16.push(h as u16);
                        } else {
                            k32.push(h as u32);
                        }
                        hashes.push(h);
                    }
                }
                FilterPart {
                    counts,
                    k16,
                    k32,
                    hashes,
                }
            })
            .collect();

        let total_keys: usize = part_results.iter().map(|r| r.hashes.len()).sum();
        let mut bucket_offsets = vec![0u32; num_buckets + 1];
        let mut cur_b = 0usize;
        for part in &part_results {
            for &c in &part.counts {
                bucket_offsets[cur_b + 1] = c;
                cur_b += 1;
            }
        }
        for i in 1..bucket_offsets.len() {
            bucket_offsets[i] += bucket_offsets[i - 1];
        }

        // Size Bloom bitset to ~16 bits/key clamped to [8 KiB .. 32 MiB] (power-of-two bits).
        let target_bits = (total_keys.saturating_mul(16))
            .next_power_of_two()
            .clamp(1 << 16, 1 << 28); // 8 KiB .. 32 MiB
        let bloom_bit_mask = target_bits - 1;
        let mut bloom = vec![0u64; target_bits / 64];

        let mut keys_u16 = if key_lo_u16 {
            Vec::with_capacity(total_keys)
        } else {
            Vec::new()
        };
        let mut keys_u32 = if key_lo_u16 {
            Vec::new()
        } else {
            Vec::with_capacity(total_keys)
        };
        for part in part_results {
            if key_lo_u16 {
                keys_u16.extend_from_slice(&part.k16);
            } else {
                keys_u32.extend_from_slice(&part.k32);
            }
            for h in part.hashes {
                let (b1, b2) = bloom_bits(h, bloom_bit_mask);
                bloom[b1 >> 6] |= 1u64 << (b1 & 63);
                bloom[b2 >> 6] |= 1u64 << (b2 & 63);
            }
        }

        Self {
            bloom,
            bloom_bit_mask,
            bucket_offsets,
            keys_u16,
            keys_u32,
            key_lo_u16,
        }
    }

    #[inline]
    pub fn contains(&self, hash: u64) -> bool {
        let (b1, b2) = bloom_bits(hash, self.bloom_bit_mask);
        if ((self.bloom[b1 >> 6] >> (b1 & 63)) & 1) == 0
            || ((self.bloom[b2 >> 6] >> (b2 & 63)) & 1) == 0
        {
            return false;
        }
        if self.key_lo_u16 {
            let bucket = (hash >> 16) as usize;
            if bucket + 1 >= self.bucket_offsets.len() {
                return false;
            }
            let lo = self.bucket_offsets[bucket] as usize;
            let hi = self.bucket_offsets[bucket + 1] as usize;
            find_key_in_bucket_u16(&self.keys_u16[lo..hi], hash as u16).is_some()
        } else {
            let bucket = (hash >> 32) as usize;
            if bucket + 1 >= self.bucket_offsets.len() {
                return false;
            }
            let lo = self.bucket_offsets[bucket] as usize;
            let hi = self.bucket_offsets[bucket + 1] as usize;
            self.keys_u32[lo..hi].binary_search(&(hash as u32)).is_ok()
        }
    }
}

#[inline]
const fn bloom_bits(h: u64, mask: usize) -> (usize, usize) {
    let h1 = (h ^ (h >> 17)).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    let h2 = (h ^ (h >> 23)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    (((h1 >> 32) as usize) & mask, ((h2 >> 32) as usize) & mask)
}

/// Extract CSG node minimizers and (optionally) annotated junction-bridge minimizers
/// across all splice graphs in parallel.
pub fn extract_csg_postings(
    graphs: &[BuiltSpliceGraph],
    k: usize,
    w: usize,
    hash_bits: u32,
    include_jnc_seeds: bool,
) -> PostingVec {
    let bijective = is_bijective_hash(k, hash_bits);
    if bijective {
        let per_gene: Vec<Vec<BijectivePosting>> = graphs
            .par_iter()
            .enumerate()
            .map(|(gene_idx, sg)| {
                let mut out = Vec::new();
                extract_one_gene_postings(gene_idx as u32, sg, k, w, hash_bits, include_jnc_seeds, |h, _, hit| {
                    out.push(BijectivePosting { hash: h, hit });
                });
                out
            })
            .collect();
        let total: usize = per_gene.iter().map(Vec::len).sum();
        let mut flat = Vec::with_capacity(total);
        for mut v in per_gene {
            flat.append(&mut v);
        }
        PostingVec::Bijective(flat)
    } else {
        let per_gene: Vec<Vec<CollidingPosting>> = graphs
            .par_iter()
            .enumerate()
            .map(|(gene_idx, sg)| {
                let mut out = Vec::new();
                extract_one_gene_postings(gene_idx as u32, sg, k, w, hash_bits, include_jnc_seeds, |h, ck, hit| {
                    out.push(CollidingPosting {
                        hash: h,
                        canon_kmer: ck,
                        hit,
                    });
                });
                out
            })
            .collect();
        let total: usize = per_gene.iter().map(Vec::len).sum();
        let mut flat = Vec::with_capacity(total);
        for mut v in per_gene {
            flat.append(&mut v);
        }
        PostingVec::Colliding(flat)
    }
}

fn extract_one_gene_postings<F>(
    gene_id: u32,
    sg: &BuiltSpliceGraph,
    k: usize,
    w: usize,
    hash_bits: u32,
    include_jnc_seeds: bool,
    mut emit: F,
) where
    F: FnMut(u64, u64, PackedSeedHit),
{
    let mut min_buf: Vec<Minimizer> = Vec::new();
    let mut bridge_buf: Vec<u8> = Vec::new();

    // 1. Extract minimizers across contiguous exonic runs so short AA/AD nodes don't miss boundary seeds.
    let mut run_start = 0usize;
    while run_start < sg.nodes.len() {
        let mut run_end = run_start;
        while run_end + 1 < sg.nodes.len()
            && crate::graph::builder::are_nodes_contiguous(
                &sg.nodes[run_end],
                &sg.nodes[run_end + 1],
                sg.strand,
            )
        {
            run_end += 1;
        }

        let seq_start = sg.nodes[run_start].gene_seq_offset as usize;
        let last_nd = &sg.nodes[run_end];
        let seq_end = (last_nd.gene_seq_offset + last_nd.len) as usize;
        let run_seq = &sg.seq[seq_start..seq_end];

        extract_minimizers(run_seq, k, w, hash_bits, &mut min_buf);
        let mut cur_node = run_start;
        for m in &min_buf {
            let gene_off = (seq_start as u32) + m.pos;
            while cur_node < run_end
                && gene_off >= sg.nodes[cur_node].gene_seq_offset + sg.nodes[cur_node].len
            {
                cur_node += 1;
            }
            let node_off = gene_off - sg.nodes[cur_node].gene_seq_offset;
            emit(
                m.hash,
                m.canon_kmer,
                PackedSeedHit::csg_node(gene_id, cur_node as u16, node_off, m.is_rc),
            );
        }

        run_start = run_end + 1;
    }

    // 2. Optionally extract annotated junction-bridge minimizers: (k-1)+(k-1).
    if include_jnc_seeds && k > 1 {
        let flank = k - 1;
        for (jnc_idx, jnc) in sg.anno_junctions.iter().enumerate() {
            let src = jnc.src_node as usize;
            let dst = jnc.dst_node as usize;

            let src_end = (sg.nodes[src].gene_seq_offset + sg.nodes[src].len) as usize;
            let mut left_start = sg.nodes[src].gene_seq_offset as usize;
            let mut cur = src;
            while src_end - left_start < flank
                && cur > 0
                && crate::graph::builder::are_nodes_contiguous(
                    &sg.nodes[cur - 1],
                    &sg.nodes[cur],
                    sg.strand,
                )
            {
                cur -= 1;
                left_start = sg.nodes[cur].gene_seq_offset as usize;
            }
            let left_slice = &sg.seq[left_start.max(src_end.saturating_sub(flank))..src_end];

            let dst_start = sg.nodes[dst].gene_seq_offset as usize;
            let mut right_end = dst_start + (sg.nodes[dst].len as usize);
            let mut cur = dst;
            while right_end - dst_start < flank
                && cur + 1 < sg.nodes.len()
                && crate::graph::builder::are_nodes_contiguous(
                    &sg.nodes[cur],
                    &sg.nodes[cur + 1],
                    sg.strand,
                )
            {
                cur += 1;
                right_end += sg.nodes[cur].len as usize;
            }
            let right_slice = &sg.seq[dst_start..right_end.min(dst_start + flank)];

            if left_slice.len() + right_slice.len() < k {
                continue;
            }
            bridge_buf.clear();
            bridge_buf.extend_from_slice(left_slice);
            bridge_buf.extend_from_slice(right_slice);

            extract_minimizers(&bridge_buf, k, w, hash_bits, &mut min_buf);
            let left_len = left_slice.len() as u32;
            for m in &min_buf {
                if m.pos < left_len && m.pos + (k as u32) > left_len {
                    let left_overhang = (left_len - m.pos) as u8;
                    emit(
                        m.hash,
                        m.canon_kmer,
                        PackedSeedHit::anno_junction(
                            gene_id,
                            jnc_idx as u32,
                            left_overhang,
                            m.is_rc,
                        ),
                    );
                }
            }
        }
    }
}

/// Built `.lidx v2` 2-level bucket-packed CSG minimizer table + decoupled lazy decoy minimizer table.
pub struct BuiltMinimizerTable {
    pub bucket_bits: u16,
    pub key_lo_u16: bool,
    pub num_min_keys: u64,
    pub bucket_offsets: Vec<u32>,
    pub min_buckets: Vec<u16>,
    pub postings: Vec<PackedSeedHit>,
    pub decoy_bucket_offsets: Vec<u32>,
    pub decoy_min_buckets: Vec<u16>,
    pub decoy_postings: Vec<PackedSeedHit>,
    pub num_hash_collisions: u64,
    pub hash_may_collide: bool,
}

/// Build the `.lidx v2` CSG bucket-packed minimizer table AND decoupled lazy decoy minimizer
/// table in parallel from already-sorted `csg_postings` and unsorted `decoy_postings`.
pub fn build_minimizer_table_from_sorted_csg(
    csg_postings: &PostingVec,
    mut decoy_postings: PostingVec,
    k: usize,
    bucket_bits: u16,
    key_lo_u16: bool,
    max_csg_occ: usize,
    max_decoy_occ: usize,
) -> BuiltMinimizerTable {
    let key_lo_bits: u32 = if key_lo_u16 { 16 } else { 32 };
    let hash_bits = (bucket_bits as u32) + key_lo_bits;
    let bijective = is_bijective_hash(k, hash_bits);
    let num_buckets = 1usize << (bucket_bits as usize);

    // CSG postings were already sorted before decoy Pass 2; sort decoy postings now.
    decoy_postings.sort_parallel();
    let has_any_decoy_input = !decoy_postings.is_empty();

    let n_parts = (num_buckets / 4096).clamp(1, 256);
    let buckets_per_part = num_buckets.div_ceil(n_parts);
    let words_per_entry = if key_lo_u16 { 5usize } else { 6usize };

    struct PartOut {
        bucket_counts: Vec<u32>,
        min_buckets: Vec<u16>,
        postings: Vec<PackedSeedHit>,
        num_keys: usize,
        decoy_bucket_counts: Vec<u32>,
        decoy_min_buckets: Vec<u16>,
        decoy_postings: Vec<PackedSeedHit>,
        num_decoy_keys: usize,
        collisions: u64,
    }

    let mut parts: Vec<PartOut> = (0..n_parts)
        .into_par_iter()
        .map(|p| {
            let b_start = p * buckets_per_part;
            let b_end = (b_start + buckets_per_part).min(num_buckets);
            if b_start >= b_end {
                return PartOut {
                    bucket_counts: Vec::new(),
                    min_buckets: Vec::new(),
                    postings: Vec::new(),
                    num_keys: 0,
                    decoy_bucket_counts: Vec::new(),
                    decoy_min_buckets: Vec::new(),
                    decoy_postings: Vec::new(),
                    num_decoy_keys: 0,
                    collisions: 0,
                };
            }
            let c_lo = csg_postings.partition_point_bucket(b_start, key_lo_bits);
            let c_hi = if b_end == num_buckets {
                csg_postings.len()
            } else {
                csg_postings.partition_point_bucket(b_end, key_lo_bits)
            };
            let d_lo = decoy_postings.partition_point_bucket(b_start, key_lo_bits);
            let d_hi = if b_end == num_buckets {
                decoy_postings.len()
            } else {
                decoy_postings.partition_point_bucket(b_end, key_lo_bits)
            };

            let mut bucket_counts = vec![0u32; b_end - b_start];
            let est_keys = (c_hi - c_lo).min(1024.max((c_hi - c_lo) * 3 / 4));
            let mut min_buckets: Vec<u16> = Vec::with_capacity(est_keys * words_per_entry);
            let mut postings: Vec<PackedSeedHit> = Vec::with_capacity((c_hi - c_lo) / 4);

            let mut decoy_bucket_counts = if has_any_decoy_input {
                vec![0u32; b_end - b_start]
            } else {
                Vec::new()
            };
            let est_dec_keys = (d_hi - d_lo) / 3;
            let mut decoy_min_buckets: Vec<u16> = if has_any_decoy_input {
                Vec::with_capacity(est_dec_keys * words_per_entry)
            } else {
                Vec::new()
            };
            let mut dec_postings: Vec<PackedSeedHit> = if has_any_decoy_input {
                Vec::with_capacity((d_hi - d_lo) / 2)
            } else {
                Vec::new()
            };

            // Reusable scratch vectors (ZERO per-key heap allocations!).
            let mut c_uniq: Vec<PackedSeedHit> = Vec::with_capacity(max_csg_occ.min(256));
            let mut d_uniq: Vec<PackedSeedHit> = Vec::with_capacity(max_decoy_occ.min(64));
            let mut b_keys_u16: Vec<u16> = Vec::with_capacity(32);
            let mut b_keys_u32: Vec<u32> = Vec::with_capacity(32);
            let mut b_slots: Vec<u64> = Vec::with_capacity(32);
            let mut d_keys_u16: Vec<u16> = Vec::with_capacity(16);
            let mut d_keys_u32: Vec<u32> = Vec::with_capacity(16);
            let mut d_slots: Vec<u64> = Vec::with_capacity(16);

            let mut num_keys = 0usize;
            let mut num_decoy_keys = 0usize;
            let mut collisions = 0u64;
            let mut ci = c_lo;
            let mut di = d_lo;

            while ci < c_hi {
                let bucket = (csg_postings.hash_at(ci) >> key_lo_bits) as usize;
                b_keys_u16.clear();
                b_keys_u32.clear();
                b_slots.clear();
                d_keys_u16.clear();
                d_keys_u32.clear();
                d_slots.clear();

                // Process all CSG keys belonging to `bucket` in sorted order
                while ci < c_hi && ((csg_postings.hash_at(ci) >> key_lo_bits) as usize) == bucket {
                    let cur_hash = csg_postings.hash_at(ci);
                    let c_start = ci;
                    let first_canon = csg_postings.canon_at(ci);
                    let mut saw_collision = false;

                    while ci < c_hi && csg_postings.hash_at(ci) == cur_hash {
                        if !bijective && csg_postings.canon_at(ci) != first_canon {
                            saw_collision = true;
                        }
                        ci += 1;
                    }

                    while di < d_hi && decoy_postings.hash_at(di) < cur_hash {
                        di += 1;
                    }
                    let d_start = di;
                    while di < d_hi && decoy_postings.hash_at(di) == cur_hash {
                        if !bijective && decoy_postings.canon_at(di) != first_canon {
                            saw_collision = true;
                        }
                        di += 1;
                    }
                    if saw_collision {
                        collisions += 1;
                    }

                    c_uniq.clear();
                    let mut c_trunc = false;
                    let mut last_hit = u64::MAX;
                    for i in c_start..ci {
                        let hit = csg_postings.hit_at(i);
                        if hit.0 != last_hit {
                            last_hit = hit.0;
                            if c_uniq.len() < max_csg_occ {
                                c_uniq.push(hit);
                            } else {
                                c_trunc = true;
                                break;
                            }
                        }
                    }

                    d_uniq.clear();
                    let mut d_trunc = false;
                    last_hit = u64::MAX;
                    for i in d_start..di {
                        let hit = decoy_postings.hit_at(i);
                        if hit.0 != last_hit {
                            last_hit = hit.0;
                            if d_uniq.len() < max_decoy_occ {
                                d_uniq.push(hit);
                            } else {
                                d_trunc = true;
                                break;
                            }
                        }
                    }

                    let has_decoy = !d_uniq.is_empty() || (d_trunc && max_decoy_occ > 0);
                    if key_lo_u16 {
                        b_keys_u16.push(cur_hash as u16);
                    } else {
                        b_keys_u32.push(cur_hash as u32);
                    }

                    // Inline ALL singleton CSG keys (~91.1% on GRCh38!), storing `has_decoy` in bit 62.
                    if c_uniq.len() == 1 && !c_trunc {
                        b_slots.push(pack_csg_inline_slot(c_uniq[0], has_decoy));
                    } else {
                        let off_rel = postings.len() as u64;
                        let c_cnt = c_uniq.len().min(u16::MAX as usize) as u16;
                        postings.extend_from_slice(&c_uniq[..c_cnt as usize]);
                        b_slots.push(pack_csg_multi_slot(off_rel, c_cnt, c_trunc, has_decoy));
                    }

                    if has_decoy {
                        if key_lo_u16 {
                            d_keys_u16.push(cur_hash as u16);
                        } else {
                            d_keys_u32.push(cur_hash as u32);
                        }
                        if d_uniq.len() == 1 && !d_trunc {
                            debug_assert!((d_uniq[0].0 >> 63) == 0);
                            d_slots.push(d_uniq[0].0);
                        } else {
                            let d_off_rel = dec_postings.len() as u64;
                            let d_cnt = d_uniq.len().min(u8::MAX as usize) as u8;
                            dec_postings.extend_from_slice(&d_uniq[..d_cnt as usize]);
                            d_slots.push(pack_decoy_multi_slot(d_off_rel, d_cnt, d_trunc));
                        }
                    }
                }

                let n = b_slots.len();
                bucket_counts[bucket - b_start] = n as u32;
                num_keys += n;
                if key_lo_u16 {
                    min_buckets.extend_from_slice(&b_keys_u16);
                } else {
                    for &k32 in &b_keys_u32 {
                        write_u32_to_u16(&mut min_buckets, k32);
                    }
                }
                for &slot in &b_slots {
                    write_u64_to_u16(&mut min_buckets, slot);
                }

                let dn = d_slots.len();
                if dn > 0 {
                    decoy_bucket_counts[bucket - b_start] = dn as u32;
                    num_decoy_keys += dn;
                    if key_lo_u16 {
                        decoy_min_buckets.extend_from_slice(&d_keys_u16);
                    } else {
                        for &k32 in &d_keys_u32 {
                            write_u32_to_u16(&mut decoy_min_buckets, k32);
                        }
                    }
                    for &slot in &d_slots {
                        write_u64_to_u16(&mut decoy_min_buckets, slot);
                    }
                }
            }

            PartOut {
                bucket_counts,
                min_buckets,
                postings,
                num_keys,
                decoy_bucket_counts,
                decoy_min_buckets,
                decoy_postings: dec_postings,
                num_decoy_keys,
                collisions,
            }
        })
        .collect();

    // Free raw decoy postings immediately before assembling final flat buffers.
    drop(decoy_postings);

    let mut posting_bases = Vec::with_capacity(parts.len());
    let mut decoy_posting_bases = Vec::with_capacity(parts.len());
    let mut total_postings = 0usize;
    let mut total_keys = 0usize;
    let mut total_decoy_postings = 0usize;
    let mut total_decoy_keys = 0usize;
    let mut num_hash_collisions = 0u64;
    for p in &parts {
        posting_bases.push(total_postings as u64);
        decoy_posting_bases.push(total_decoy_postings as u64);
        total_postings += p.postings.len();
        total_keys += p.num_keys;
        total_decoy_postings += p.decoy_postings.len();
        total_decoy_keys += p.num_decoy_keys;
        num_hash_collisions += p.collisions;
    }

    let key_words = if key_lo_u16 { 1usize } else { 2usize };
    let patch_buckets = |counts: &[u32], buf: &mut [u16], base_off: u64| {
        if base_off == 0 || buf.is_empty() {
            return;
        }
        let mut pos = 0usize;
        for &cnt in counts {
            let n = cnt as usize;
            if n == 0 {
                continue;
            }
            let slot_start = pos + n * key_words;
            for rel in 0..n {
                let s = slot_start + rel * 4;
                let slot = (buf[s] as u64)
                    | ((buf[s + 1] as u64) << 16)
                    | ((buf[s + 2] as u64) << 32)
                    | ((buf[s + 3] as u64) << 48);
                if (slot >> 63) != 0 {
                    let patched = slot + base_off;
                    buf[s] = patched as u16;
                    buf[s + 1] = (patched >> 16) as u16;
                    buf[s + 2] = (patched >> 32) as u16;
                    buf[s + 3] = (patched >> 48) as u16;
                }
            }
            pos += n * words_per_entry;
        }
    };

    assert!(
        total_keys <= u32::MAX as usize && total_decoy_keys <= u32::MAX as usize,
        "minimizer key count exceeds u32 bucket-offset capacity"
    );
    assert!(
        total_postings < (1usize << 36),
        "CSG posting count {total_postings} exceeds 36-bit slot offset capacity"
    );
    assert!(
        total_decoy_postings < (1usize << 36),
        "decoy posting count {total_decoy_postings} exceeds 36-bit slot offset capacity"
    );

    parts
        .par_iter_mut()
        .zip(posting_bases.par_iter().zip(decoy_posting_bases.par_iter()))
        .for_each(|(part, (&c_base, &d_base))| {
            patch_buckets(&part.bucket_counts, &mut part.min_buckets, c_base);
            patch_buckets(&part.decoy_bucket_counts, &mut part.decoy_min_buckets, d_base);
        });

    let mut bucket_offsets = vec![0u32; num_buckets + 1];
    let mut cur_b = 0usize;
    for p in &parts {
        for &c in &p.bucket_counts {
            bucket_offsets[cur_b + 1] = c;
            cur_b += 1;
        }
    }
    for i in 1..bucket_offsets.len() {
        bucket_offsets[i] += bucket_offsets[i - 1];
    }

    let mut decoy_bucket_offsets = if total_decoy_keys > 0 {
        let mut dbo = vec![0u32; num_buckets + 1];
        let mut cur_db = 0usize;
        for p in &parts {
            for &c in &p.decoy_bucket_counts {
                dbo[cur_db + 1] = c;
                cur_db += 1;
            }
        }
        for i in 1..dbo.len() {
            dbo[i] += dbo[i - 1];
        }
        dbo
    } else {
        Vec::new()
    };
    if total_decoy_keys == 0 {
        decoy_bucket_offsets.clear();
    }

    let mut min_buckets = Vec::with_capacity(total_keys * words_per_entry);
    let mut postings = Vec::with_capacity(total_postings);
    let mut decoy_min_buckets = Vec::with_capacity(total_decoy_keys * words_per_entry);
    let mut dec_postings = Vec::with_capacity(total_decoy_postings);
    for p in parts {
        min_buckets.extend_from_slice(&p.min_buckets);
        postings.extend_from_slice(&p.postings);
        if total_decoy_keys > 0 {
            decoy_min_buckets.extend_from_slice(&p.decoy_min_buckets);
            dec_postings.extend_from_slice(&p.decoy_postings);
        }
    }

    BuiltMinimizerTable {
        bucket_bits,
        key_lo_u16,
        num_min_keys: total_keys as u64,
        bucket_offsets,
        min_buckets,
        postings,
        decoy_bucket_offsets,
        decoy_min_buckets,
        decoy_postings: dec_postings,
        num_hash_collisions,
        hash_may_collide: !bijective,
    }
}

/// Choose optimal `(bucket_bits, key_lo_u16)` guaranteeing mathematical bijectivity
/// for all `k <= 27` (`u16` `key_lo` for all `k <= 19`, `u32` `key_lo` for `k >= 21`).
pub fn choose_bucket_bits(
    k: usize,
    estimated_unique_keys: usize,
    override_bits: Option<u16>,
) -> (u16, bool) {
    if let Some(b) = override_bits {
        let bb = b.clamp(10, 24);
        let u16_ok = (2 * k) <= (bb as usize) + 16;
        return (bb, u16_ok);
    }
    let density_bits: u16 = if estimated_unique_keys < 4096 {
        10
    } else {
        // Target ~4 keys per bucket -> log2(keys / 4)
        (estimated_unique_keys.ilog2().saturating_sub(2)).clamp(10, 22) as u16
    };
    if k <= 19 {
        let min_for_bijection = (2 * k).saturating_sub(16) as u16;
        let bb = density_bits.max(min_for_bijection).min(22);
        (bb, true)
    } else {
        let min_for_bijection: u16 = if k <= 27 {
            (2 * k).saturating_sub(32) as u16
        } else {
            22
        };
        let bb = density_bits.max(min_for_bijection).min(22);
        (bb, false)
    }
}
