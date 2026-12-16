//! DNA sequence encoding, reverse complement, 2-bit packing, bijective
//! zero-collision hashing (`k <= 27`), and O(n) monotonic-deque minimizer extraction.

use std::collections::VecDeque;

/// Lookup table mapping ASCII byte -> 2-bit DNA value (`A=0, C=1, G=2, T/U=3`, else `0xFF`).
pub const ASCII_TO_2BIT: [u8; 256] = {
    let mut lut = [0xFFu8; 256];
    lut[b'A' as usize] = 0;
    lut[b'a' as usize] = 0;
    lut[b'C' as usize] = 1;
    lut[b'c' as usize] = 1;
    lut[b'G' as usize] = 2;
    lut[b'g' as usize] = 2;
    lut[b'T' as usize] = 3;
    lut[b't' as usize] = 3;
    lut[b'U' as usize] = 3;
    lut[b'u' as usize] = 3;
    lut
};

/// Lookup table mapping 2-bit value (0..=3) -> uppercase ASCII base.
pub const TWOBIT_TO_ASCII: [u8; 4] = *b"ACGT";

/// Lookup table mapping ASCII byte -> uppercase normalized ASCII (`A/C/G/T`, or `N` for ambiguous/other).
pub const ASCII_NORM: [u8; 256] = {
    let mut lut = [b'N'; 256];
    lut[b'A' as usize] = b'A';
    lut[b'a' as usize] = b'A';
    lut[b'C' as usize] = b'C';
    lut[b'c' as usize] = b'C';
    lut[b'G' as usize] = b'G';
    lut[b'g' as usize] = b'G';
    lut[b'T' as usize] = b'T';
    lut[b't' as usize] = b'T';
    lut[b'U' as usize] = b'T';
    lut[b'u' as usize] = b'T';
    lut
};

/// Lookup table mapping ASCII byte -> uppercase complement (IUPAC-aware, `N` fallback).
pub const ASCII_COMPLEMENT: [u8; 256] = {
    let mut lut = [b'N'; 256];
    lut[b'A' as usize] = b'T';
    lut[b'a' as usize] = b'T';
    lut[b'C' as usize] = b'G';
    lut[b'c' as usize] = b'G';
    lut[b'G' as usize] = b'C';
    lut[b'g' as usize] = b'C';
    lut[b'T' as usize] = b'A';
    lut[b't' as usize] = b'A';
    lut[b'U' as usize] = b'A';
    lut[b'u' as usize] = b'A';
    lut[b'R' as usize] = b'Y';
    lut[b'r' as usize] = b'Y';
    lut[b'Y' as usize] = b'R';
    lut[b'y' as usize] = b'R';
    lut[b'S' as usize] = b'S';
    lut[b's' as usize] = b'S';
    lut[b'W' as usize] = b'W';
    lut[b'w' as usize] = b'W';
    lut[b'K' as usize] = b'M';
    lut[b'k' as usize] = b'M';
    lut[b'M' as usize] = b'K';
    lut[b'm' as usize] = b'K';
    lut[b'B' as usize] = b'V';
    lut[b'b' as usize] = b'V';
    lut[b'V' as usize] = b'B';
    lut[b'v' as usize] = b'B';
    lut[b'D' as usize] = b'H';
    lut[b'd' as usize] = b'H';
    lut[b'H' as usize] = b'D';
    lut[b'h' as usize] = b'D';
    lut
};

/// Single-table lookup mapping ASCII byte -> uppercase normalized reverse complement (`A/C/G/T`, else `N`).
pub const ASCII_RC_NORM: [u8; 256] = {
    let mut lut = [b'N'; 256];
    let mut i = 0usize;
    while i < 256 {
        lut[i] = ASCII_NORM[ASCII_COMPLEMENT[i] as usize];
        i += 1;
    }
    lut
};

/// Returns `true` iff every byte in `seq` is strictly uppercase `A`, `C`, `G`, or `T`
/// (allowing callers to borrow `seq` directly without copying into a normalization buffer).
#[inline]
pub fn is_clean_upper_acgt(seq: &[u8]) -> bool {
    let (chunks, rem) = seq.as_chunks::<16>();
    if chunks.is_empty() {
        let mut ok = true;
        for &b in rem {
            ok &= (b == b'A') | (b == b'C') | (b == b'G') | (b == b'T');
        }
        return ok;
    }
    let mut acc = [1u8; 16];
    for ch in chunks {
        for i in 0..16 {
            let b = ch[i];
            acc[i] &= ((b == b'A') | (b == b'C') | (b == b'G') | (b == b'T')) as u8;
        }
    }
    if !rem.is_empty() {
        let tail: &[u8; 16] = seq[seq.len() - 16..].try_into().unwrap();
        for i in 0..16 {
            let b = tail[i];
            acc[i] &= ((b == b'A') | (b == b'C') | (b == b'G') | (b == b'T')) as u8;
        }
    }
    let mut min_ok = 1u8;
    for b in acc {
        min_ok = min_ok.min(b);
    }
    min_ok != 0
}

#[inline]
pub fn base_to_2bit(b: u8) -> u8 {
    ASCII_TO_2BIT[b as usize]
}

#[inline]
pub fn is_ambiguous(b: u8) -> bool {
    ASCII_TO_2BIT[b as usize] == 0xFF
}

/// Append uppercase-normalized sequence (`A/C/G/T/N`) to `dst`. Returns `true` if any ambiguous base was seen.
pub fn append_normalized(seq: &[u8], dst: &mut Vec<u8>) -> bool {
    let mut has_ambig = false;
    dst.reserve(seq.len());
    for &b in seq {
        let nb = ASCII_NORM[b as usize];
        if nb == b'N' {
            has_ambig = true;
        }
        dst.push(nb);
    }
    has_ambig
}

#[inline]
fn complement_clean_upper_acgt(b: u8) -> u8 {
    b ^ if (b & 2) == 0 { 0x15 } else { 0x04 }
}

#[inline]
fn revcomp_clean_chunk16(src: &[u8; 16], dst: &mut [u8; 16]) {
    let mut tmp = *src;
    tmp.reverse();
    for i in 0..16 {
        dst[i] = complement_clean_upper_acgt(tmp[i]);
    }
}

fn revcomp_clean_upper_acgt_into(seq: &[u8], out: &mut [u8]) {
    debug_assert_eq!(seq.len(), out.len());
    debug_assert!(is_clean_upper_acgt(seq));
    let len = seq.len();
    let (src_chunks, src_tail) = seq.as_chunks::<16>();
    if src_chunks.is_empty() {
        for (&b, d) in src_tail.iter().rev().zip(out.iter_mut()) {
            *d = complement_clean_upper_acgt(b);
        }
        return;
    }
    let rem = src_tail.len();
    if rem != 0 {
        let last16: &[u8; 16] = seq[len - 16..].try_into().unwrap();
        let first16: &mut [u8; 16] = (&mut out[..16]).try_into().unwrap();
        revcomp_clean_chunk16(last16, first16);
    }
    let (dst_chunks, _) = out[rem..].as_chunks_mut::<16>();
    for (sc, dc) in src_chunks.iter().rev().zip(dst_chunks.iter_mut()) {
        revcomp_clean_chunk16(sc, dc);
    }
}

fn revcomp_normalized_into(seq: &[u8], out: &mut [u8]) -> bool {
    let mut has_ambig = 0u8;
    for (&b, d) in seq.iter().rev().zip(out.iter_mut()) {
        let cb = ASCII_RC_NORM[b as usize];
        has_ambig |= (cb == b'N') as u8;
        *d = cb;
    }
    has_ambig != 0
}

/// Overwrite `dst` with the uppercase-normalized reverse complement of `seq`.
/// When `is_clean` is `true`, uses the branchless 16-byte clean `A/C/G/T` path.
pub(crate) fn write_revcomp_maybe_clean(seq: &[u8], is_clean: bool, dst: &mut Vec<u8>) {
    let len = seq.len();
    if dst.len() < len {
        dst.resize(len, 0);
    } else {
        dst.truncate(len);
    }
    let out = &mut dst[..len];
    if is_clean {
        revcomp_clean_upper_acgt_into(seq, out);
    } else {
        revcomp_normalized_into(seq, out);
    }
}

/// Append uppercase reverse-complemented (`A/C/G/T/N`) sequence to `dst`. Returns `true` if any ambiguous base was seen.
pub fn append_revcomp_normalized(seq: &[u8], dst: &mut Vec<u8>) -> bool {
    let start = dst.len();
    dst.resize(start + seq.len(), 0);
    let out = &mut dst[start..];
    if seq.len() >= 16 && is_clean_upper_acgt(seq) {
        revcomp_clean_upper_acgt_into(seq, out);
        return false;
    }
    revcomp_normalized_into(seq, out)
}

/// Return uppercase reverse complement of `seq`.
pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    append_revcomp_normalized(seq, &mut out);
    out
}

/// Pack uppercase/mixed ASCII DNA into 2-bit bytes (4 bases per byte, LSB-first within each byte).
/// Ambiguous bases (`0xFF`) are safely mapped to `0` (`A`), never `3` (`T`).
/// Always pads the final byte to a byte boundary.
#[inline]
fn ascii_to_2bit_safe(b: u8) -> u8 {
    let v = ASCII_TO_2BIT[b as usize];
    if v == 0xFF { 0 } else { v }
}

pub fn pack_2bit_append(seq: &[u8], dst: &mut Vec<u8>) -> usize {
    let start_len = dst.len();
    let n_bytes = seq.len().div_ceil(4);
    dst.reserve(n_bytes);
    let (chunks, rem) = seq.as_chunks::<4>();
    for ch in chunks {
        let b0 = ascii_to_2bit_safe(ch[0]);
        let b1 = ascii_to_2bit_safe(ch[1]);
        let b2 = ascii_to_2bit_safe(ch[2]);
        let b3 = ascii_to_2bit_safe(ch[3]);
        dst.push(b0 | (b1 << 2) | (b2 << 4) | (b3 << 6));
    }
    if !rem.is_empty() {
        let mut byte = 0u8;
        for (i, &b) in rem.iter().enumerate() {
            byte |= ascii_to_2bit_safe(b) << (2 * i);
        }
        dst.push(byte);
    }
    dst.len() - start_len
}

/// Precomputed 1 KB lookup table mapping each 2-bit packed byte (4 LSB-first bases) to 4 ASCII bytes.
const BYTE_TO_4ASCII: [[u8; 4]; 256] = {
    let mut lut = [[0u8; 4]; 256];
    let mut b = 0usize;
    while b < 256 {
        lut[b] = [
            TWOBIT_TO_ASCII[b & 3],
            TWOBIT_TO_ASCII[(b >> 2) & 3],
            TWOBIT_TO_ASCII[(b >> 4) & 3],
            TWOBIT_TO_ASCII[(b >> 6) & 3],
        ];
        b += 1;
    }
    lut
};

/// Unpack `out.len()` bases starting at `base_start` from a 2-bit packed buffer directly into `out`.
#[inline]
pub fn unpack_2bit_into(packed: &[u8], base_start: usize, out: &mut [u8]) {
    let len = out.len();
    if len == 0 {
        return;
    }
    let head_phase = base_start & 3;
    let mut byte_idx = base_start >> 2;
    let mut out_pos = 0usize;
    if head_phase != 0 {
        let head_n = (4 - head_phase).min(len);
        let quad = BYTE_TO_4ASCII[packed[byte_idx] as usize];
        out[..head_n].copy_from_slice(&quad[head_phase..head_phase + head_n]);
        byte_idx += 1;
        out_pos = head_n;
    }
    let rem_bases = len - out_pos;
    let full_bytes = rem_bases >> 2;
    if full_bytes > 0 {
        let src = &packed[byte_idx..byte_idx + full_bytes];
        let dst = &mut out[out_pos..out_pos + (full_bytes << 2)];
        let (src_chunks, src_tail) = src.as_chunks::<8>();
        let (dst_chunks, dst_tail) = dst.as_chunks_mut::<32>();
        for (sc, dc) in src_chunks.iter().zip(dst_chunks.iter_mut()) {
            dc[0..4].copy_from_slice(&BYTE_TO_4ASCII[sc[0] as usize]);
            dc[4..8].copy_from_slice(&BYTE_TO_4ASCII[sc[1] as usize]);
            dc[8..12].copy_from_slice(&BYTE_TO_4ASCII[sc[2] as usize]);
            dc[12..16].copy_from_slice(&BYTE_TO_4ASCII[sc[3] as usize]);
            dc[16..20].copy_from_slice(&BYTE_TO_4ASCII[sc[4] as usize]);
            dc[20..24].copy_from_slice(&BYTE_TO_4ASCII[sc[5] as usize]);
            dc[24..28].copy_from_slice(&BYTE_TO_4ASCII[sc[6] as usize]);
            dc[28..32].copy_from_slice(&BYTE_TO_4ASCII[sc[7] as usize]);
        }
        let (dst_quads, _) = dst_tail.as_chunks_mut::<4>();
        for (&b, dq) in src_tail.iter().zip(dst_quads.iter_mut()) {
            *dq = BYTE_TO_4ASCII[b as usize];
        }
        byte_idx += full_bytes;
        out_pos += full_bytes << 2;
    }
    let tail_n = rem_bases & 3;
    if tail_n != 0 {
        let quad = BYTE_TO_4ASCII[packed[byte_idx] as usize];
        out[out_pos..out_pos + tail_n].copy_from_slice(&quad[..tail_n]);
    }
}

/// Unpack `len` bases from a byte-aligned 2-bit packed buffer into ASCII `A/C/G/T`.
pub fn unpack_2bit(packed: &[u8], base_start: usize, len: usize, dst: &mut Vec<u8>) {
    if dst.len() < len {
        dst.resize(len, 0);
    } else {
        dst.truncate(len);
    }
    unpack_2bit_into(packed, base_start, &mut dst[..len]);
}

/// Returns `true` iff `2 * k <= hash_bits`, in which case `hash_kmer` is a strict mathematical
/// bijection on `[0, 2^(2k))` with zero possible collisions.
#[inline]
pub const fn is_bijective_hash(k: usize, hash_bits: u32) -> bool {
    (2 * k) <= (hash_bits as usize)
}

/// Invertible bijective mixer on `bits`-bit integers (`bits` in `16..=64`).
/// Every step is a bijection mod `2^bits` (xorshift right and multiplication by an odd constant).
#[inline]
pub fn mix_bits(mut x: u64, bits: u32) -> u64 {
    debug_assert!((16..=64).contains(&bits));
    let mask = if bits == 64 {
        u64::MAX
    } else {
        (1u64 << bits) - 1
    };
    let s1 = bits / 2;
    let s2 = (bits / 2).saturating_sub(4).max(1);
    x &= mask;
    x ^= x >> s1;
    x = x.wrapping_mul(0x3C79_AC49_2BA7_B653) & mask;
    x ^= x >> s2;
    x = x.wrapping_mul(0x1C69_B3F7_4AC4_AE35) & mask;
    x ^= x >> s1;
    x
}

/// Full 64-bit bijective SplitMix64 finalizer (used to mix all `2k` bits when `2k > hash_bits`).
#[inline]
pub fn mix64(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^= x >> 31;
    x
}

/// Hash a canonical 2-bit k-mer into `hash_bits` bits (`bucket_bits + 32`, default `22 + 32 = 54`).
///
/// - When `2 * k <= hash_bits` (all `k <= 27` at default 54 bits), uses `mix_bits` directly,
///   which is a strict mathematical bijection with **zero collisions**.
/// - When `2 * k > hash_bits` (`k > 27`), mixes all 64 bits via `mix64` and truncates to `hash_bits`.
#[inline]
pub fn hash_kmer(canon_kmer: u64, k: usize, hash_bits: u32) -> u64 {
    if is_bijective_hash(k, hash_bits) {
        mix_bits(canon_kmer, hash_bits)
    } else {
        let mask = if hash_bits == 64 {
            u64::MAX
        } else {
            (1u64 << hash_bits) - 1
        };
        mix64(canon_kmer) & mask
    }
}

/// A single canonical minimizer extracted from a sequence.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub struct Minimizer {
    /// `hash_bits`-bit hash (`bucket = hash >> 32`, `key_lo = hash as u32`).
    pub hash: u64,
    /// Raw canonical 2-bit k-mer (for collision detection when `k > 27`).
    pub canon_kmer: u64,
    /// 0-based start offset of the k-mer within the input sequence.
    pub pos: u32,
    /// `true` iff the canonical k-mer came from the reverse complement strand.
    pub is_rc: bool,
}

/// Compact canonical minimizer for the read-alignment path (16 bytes; omits `canon_kmer`).
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub struct ReadMinimizer {
    /// `hash_bits`-bit hash (`bucket = hash >> 32`, `key_lo = hash as u32`).
    pub hash: u64,
    /// 0-based start offset of the k-mer within the input sequence.
    pub pos: u32,
    /// `true` iff the canonical k-mer came from the reverse complement strand.
    pub is_rc: bool,
}

#[derive(Copy, Clone)]
struct DequeElem {
    pos: u32,
    hash: u64,
    canon: u64,
    is_rc: bool,
}

#[derive(Copy, Clone)]
struct ReadDequeElem {
    hash: u64,
    pos: u32,
    is_rc: bool,
}

/// Extract canonical odd-`k` minimizers in `O(seq.len())` time using a monotonic deque.
///
/// - Ambiguous bases reset the rolling k-mer and window cleanly (never emit k-mers with `N`).
/// - Ties in hash value select the rightmost k-mer in the window (`minimap2` convention).
/// - Short valid runs of length `k <= run < k + w - 1` emit their single window minimum at run end,
///   guaranteeing that every valid exon of length `>= k` receives at least one minimizer.
pub fn extract_minimizers(
    seq: &[u8],
    k: usize,
    w: usize,
    hash_bits: u32,
    out: &mut Vec<Minimizer>,
) {
    debug_assert!((1..=31).contains(&k) && k % 2 == 1, "k must be odd in 1..=31");
    debug_assert!(w >= 1);
    out.clear();
    if seq.len() < k {
        return;
    }

    if w < 32 {
        extract_minimizers_stack(seq, k, w, hash_bits, out);
    } else {
        extract_minimizers_heap(seq, k, w, hash_bits, out);
    }
}

/// Zero-allocation stack ring-buffer monotonic deque for `w < 32` (eliminates 80M+ heap allocs/sample).
fn extract_minimizers_stack(
    seq: &[u8],
    k: usize,
    w: usize,
    hash_bits: u32,
    out: &mut Vec<Minimizer>,
) {
    let kmer_mask: u64 = if k == 32 {
        u64::MAX
    } else {
        (1u64 << (2 * k)) - 1
    };
    let rc_shift = 2 * (k - 1);

    let mut fwd: u64 = 0;
    let mut rc: u64 = 0;
    let mut valid_bases: usize = 0;
    let mut valid_kmers_in_run: usize = 0;
    let mut emitted_in_run = false;
    let mut last_emitted_pos: u32 = u32::MAX;

    const CAP: usize = 32;
    const MASK: usize = CAP - 1;
    let mut ring = [DequeElem {
        pos: 0,
        hash: 0,
        canon: 0,
        is_rc: false,
    }; CAP];
    let mut head: usize = 0;
    let mut tail: usize = 0;

    for (i, &base) in seq.iter().enumerate() {
        let code = ASCII_TO_2BIT[base as usize];
        if code == 0xFF {
            if !emitted_in_run && valid_kmers_in_run > 0 && head != tail {
                let front = ring[head & MASK];
                out.push(Minimizer {
                    hash: front.hash,
                    canon_kmer: front.canon,
                    pos: front.pos,
                    is_rc: front.is_rc,
                });
            }
            fwd = 0;
            rc = 0;
            valid_bases = 0;
            valid_kmers_in_run = 0;
            emitted_in_run = false;
            last_emitted_pos = u32::MAX;
            head = 0;
            tail = 0;
            continue;
        }

        fwd = ((fwd << 2) | (code as u64)) & kmer_mask;
        rc = (rc >> 2) | (((3 - code) as u64) << rc_shift);
        valid_bases += 1;

        if valid_bases >= k {
            let pos = (i + 1 - k) as u32;
            let is_rc = rc < fwd;
            let canon = if is_rc { rc } else { fwd };
            let hash = hash_kmer(canon, k, hash_bits);
            valid_kmers_in_run += 1;

            while tail != head && ring[(tail - 1) & MASK].hash >= hash {
                tail -= 1;
            }
            ring[tail & MASK] = DequeElem {
                pos,
                hash,
                canon,
                is_rc,
            };
            tail += 1;

            let min_pos = pos.saturating_sub((w - 1) as u32);
            while head != tail && ring[head & MASK].pos < min_pos {
                head += 1;
            }

            if valid_kmers_in_run >= w && head != tail {
                let front = ring[head & MASK];
                if front.pos != last_emitted_pos {
                    out.push(Minimizer {
                        hash: front.hash,
                        canon_kmer: front.canon,
                        pos: front.pos,
                        is_rc: front.is_rc,
                    });
                    last_emitted_pos = front.pos;
                    emitted_in_run = true;
                }
            }
        }
    }

    if !emitted_in_run && valid_kmers_in_run > 0 && head != tail {
        let front = ring[head & MASK];
        out.push(Minimizer {
            hash: front.hash,
            canon_kmer: front.canon,
            pos: front.pos,
            is_rc: front.is_rc,
        });
    }
}

fn extract_minimizers_heap(
    seq: &[u8],
    k: usize,
    w: usize,
    hash_bits: u32,
    out: &mut Vec<Minimizer>,
) {

    let kmer_mask: u64 = if k == 32 {
        u64::MAX
    } else {
        (1u64 << (2 * k)) - 1
    };
    let rc_shift = 2 * (k - 1);

    let mut fwd: u64 = 0;
    let mut rc: u64 = 0;
    let mut valid_bases: usize = 0;
    let mut valid_kmers_in_run: usize = 0;
    let mut emitted_in_run = false;
    let mut last_emitted_pos: u32 = u32::MAX;
    let mut deque: VecDeque<DequeElem> = VecDeque::with_capacity(w + 1);

    for (i, &base) in seq.iter().enumerate() {
        let code = ASCII_TO_2BIT[base as usize];
        if code == 0xFF {
            // Flush short valid run before resetting
            if !emitted_in_run && valid_kmers_in_run > 0 {
                if let Some(front) = deque.front() {
                    out.push(Minimizer {
                        hash: front.hash,
                        canon_kmer: front.canon,
                        pos: front.pos,
                        is_rc: front.is_rc,
                    });
                }
            }
            fwd = 0;
            rc = 0;
            valid_bases = 0;
            valid_kmers_in_run = 0;
            emitted_in_run = false;
            last_emitted_pos = u32::MAX;
            deque.clear();
            continue;
        }

        fwd = ((fwd << 2) | (code as u64)) & kmer_mask;
        rc = (rc >> 2) | (((3 - code) as u64) << rc_shift);
        valid_bases += 1;

        if valid_bases >= k {
            let pos = (i + 1 - k) as u32;
            let is_rc = rc < fwd;
            let canon = if is_rc { rc } else { fwd };
            let hash = hash_kmer(canon, k, hash_bits);
            valid_kmers_in_run += 1;

            // Pop elements from back that have hash >= current (ties pick rightmost)
            while let Some(back) = deque.back() {
                if back.hash >= hash {
                    deque.pop_back();
                } else {
                    break;
                }
            }
            deque.push_back(DequeElem {
                pos,
                hash,
                canon,
                is_rc,
            });

            // Evict elements outside current window [pos - w + 1, pos]
            let min_pos = pos.saturating_sub((w - 1) as u32);
            while let Some(front) = deque.front() {
                if front.pos < min_pos {
                    deque.pop_front();
                } else {
                    break;
                }
            }

            if valid_kmers_in_run >= w {
                if let Some(front) = deque.front() {
                    if front.pos != last_emitted_pos {
                        out.push(Minimizer {
                            hash: front.hash,
                            canon_kmer: front.canon,
                            pos: front.pos,
                            is_rc: front.is_rc,
                        });
                        last_emitted_pos = front.pos;
                        emitted_in_run = true;
                    }
                }
            }
        }
    }

    // Flush short valid run at end of sequence
    if !emitted_in_run && valid_kmers_in_run > 0 {
        if let Some(front) = deque.front() {
            out.push(Minimizer {
                hash: front.hash,
                canon_kmer: front.canon,
                pos: front.pos,
                is_rc: front.is_rc,
            });
        }
    }
}

/// Extract compact canonical odd-`k` minimizers (`ReadMinimizer`, 16 B) from an arbitrary ASCII
/// sequence (handling `'N'`/ambiguous bases identically to [`extract_minimizers`]).
///
/// Reuses `scratch` across calls to avoid per-read stack zeroing or heap allocations.
pub fn extract_read_minimizers(
    seq: &[u8],
    k: usize,
    w: usize,
    hash_bits: u32,
    scratch: &mut Vec<u64>,
    out: &mut Vec<ReadMinimizer>,
) {
    debug_assert!((1..=31).contains(&k) && k % 2 == 1, "k must be odd in 1..=31");
    debug_assert!(w >= 1);
    out.clear();
    if seq.len() < k {
        return;
    }

    let mut run_start = 0usize;
    while run_start < seq.len() {
        while run_start < seq.len() && ASCII_TO_2BIT[seq[run_start] as usize] == 0xFF {
            run_start += 1;
        }
        if run_start >= seq.len() {
            break;
        }
        let mut run_end = run_start + 1;
        while run_end < seq.len() && ASCII_TO_2BIT[seq[run_end] as usize] != 0xFF {
            run_end += 1;
        }
        if run_end - run_start >= k {
            extract_clean_run_append(
                &seq[run_start..run_end],
                run_start as u32,
                k,
                w,
                hash_bits,
                scratch,
                out,
            );
        }
        run_start = run_end + 1;
    }
}

/// Extract compact canonical odd-`k` minimizers from a sequence guaranteed free of ambiguous bases
/// (every byte in `{A,C,G,T,U,a,c,g,t,u}`), skipping per-base `'N'` checks.
pub fn extract_read_minimizers_clean(
    seq: &[u8],
    k: usize,
    w: usize,
    hash_bits: u32,
    scratch: &mut Vec<u64>,
    out: &mut Vec<ReadMinimizer>,
) {
    debug_assert!((1..=31).contains(&k) && k % 2 == 1, "k must be odd in 1..=31");
    debug_assert!(w >= 1);
    debug_assert!(seq.iter().all(|&b| ASCII_TO_2BIT[b as usize] != 0xFF));
    out.clear();
    if seq.len() < k {
        return;
    }
    extract_clean_run_append(seq, 0, k, w, hash_bits, scratch, out);
}

/// Single-pass strict uppercase `{A,C,G,T}` validation + `w == 8` minimizer extraction.
///
/// - Returns `None` if `(k, w, hash_bits)` is not eligible for the `w == 8` SWAR path
///   (caller should use `is_clean_upper_acgt` + `extract_read_minimizers*`).
/// - Returns `Some(true)` iff every byte in `seq` is strictly uppercase `A/C/G/T` and `out`
///   holds the exact minimizers of `seq`.
/// - Returns `Some(false)` if any non-uppercase-ACGT byte was seen (leaving `out` empty so
///   the caller falls back to `append_normalized` + `extract_read_minimizers`).
pub(crate) fn try_extract_clean_upper_minimizers_w8(
    seq: &[u8],
    k: usize,
    w: usize,
    hash_bits: u32,
    scratch: &mut Vec<u64>,
    out: &mut Vec<ReadMinimizer>,
) -> Option<bool> {
    if !(w == 8 && k <= 24 && is_bijective_hash(k, hash_bits) && hash_bits <= 54) {
        return None;
    }
    debug_assert!((1..=31).contains(&k) && k % 2 == 1, "k must be odd in 1..=31");
    out.clear();
    if seq.len() < k {
        return Some(is_clean_upper_acgt(seq));
    }
    let clean = match (hash_bits, k) {
        (38, 17) => extract_clean_run_w8::<38, 17, true>(seq, 0, k, hash_bits, scratch, out),
        (54, 17) => extract_clean_run_w8::<54, 17, true>(seq, 0, k, hash_bits, scratch, out),
        (38, 19) => extract_clean_run_w8::<38, 19, true>(seq, 0, k, hash_bits, scratch, out),
        (54, 19) => extract_clean_run_w8::<54, 19, true>(seq, 0, k, hash_bits, scratch, out),
        (38, _) => extract_clean_run_w8::<38, 0, true>(seq, 0, k, hash_bits, scratch, out),
        (54, _) => extract_clean_run_w8::<54, 0, true>(seq, 0, k, hash_bits, scratch, out),
        _ => extract_clean_run_w8::<0, 0, true>(seq, 0, k, hash_bits, scratch, out),
    };
    if !clean {
        out.clear();
    }
    Some(clean)
}

/// Extract the single canonical minimizer of the clean DNA window
/// `seq[win_start..win_start + w + k - 1]`, matching the exact window minimum
/// (minimum hash, rightmost tie-break) emitted by [`extract_read_minimizers_clean`].
#[inline]
pub(crate) fn extract_window_minimizer_clean(
    seq: &[u8],
    win_start: usize,
    k: usize,
    w: usize,
    hash_bits: u32,
) -> ReadMinimizer {
    debug_assert!((1..=31).contains(&k) && k % 2 == 1, "k must be odd in 1..=31");
    debug_assert!(w >= 1);
    let win = &seq[win_start..win_start + w + k - 1];
    if w == 8 && k <= 24 && is_bijective_hash(k, hash_bits) && hash_bits <= 54 {
        let keys = match (hash_bits, k) {
            (38, 17) => extract_window_keys_w8::<38, 17>(win, k, hash_bits),
            (54, 17) => extract_window_keys_w8::<54, 17>(win, k, hash_bits),
            (38, 19) => extract_window_keys_w8::<38, 19>(win, k, hash_bits),
            (54, 19) => extract_window_keys_w8::<54, 19>(win, k, hash_bits),
            (38, _) => extract_window_keys_w8::<38, 0>(win, k, hash_bits),
            (54, _) => extract_window_keys_w8::<54, 0>(win, k, hash_bits),
            _ => extract_window_keys_w8::<0, 0>(win, k, hash_bits),
        };
        let min_key = (keys[0].min(keys[1]))
            .min(keys[2].min(keys[3]))
            .min((keys[4].min(keys[5])).min(keys[6].min(keys[7])));
        return unpack_read_min_key(min_key, win_start as u32);
    }

    let kmer_mask: u64 = if k == 32 {
        u64::MAX
    } else {
        (1u64 << (2 * k)) - 1
    };
    let rc_shift = 2 * (k - 1);
    let mut fwd = 0u64;
    let mut rc = 0u64;
    for &b in &win[..k - 1] {
        let c = ASCII_TO_2BIT[b as usize] as u64;
        fwd = (fwd << 2) | c;
        rc = (rc >> 2) | ((3 ^ c) << rc_shift);
    }
    let mut best_hash = u64::MAX;
    let mut best_pos = win_start as u32;
    let mut best_rc = false;
    for (i, &b) in win[k - 1..].iter().enumerate() {
        let c = ASCII_TO_2BIT[b as usize] as u64;
        fwd = ((fwd << 2) | c) & kmer_mask;
        rc = (rc >> 2) | ((3 ^ c) << rc_shift);
        let is_rc = rc < fwd;
        let canon = if is_rc { rc } else { fwd };
        let h = hash_kmer(canon, k, hash_bits);
        if h <= best_hash {
            best_hash = h;
            best_pos = (win_start + i) as u32;
            best_rc = is_rc;
        }
    }
    ReadMinimizer {
        hash: best_hash,
        pos: best_pos,
        is_rc: best_rc,
    }
}

macro_rules! hash_8_wide_keys {
    (
        $fwd:expr,
        $rc:expr,
        $ch:expr,
        $idx0:expr,
        $kmer_mask:expr,
        $rc_shift2:expr,
        $hash_bits_const:expr,
        $hash_mask:expr,
        $s1:expr,
        $s2:expr,
        $check_upper:expr
    ) => {{
        let (p8, r8, bad_w) = if $check_upper {
            decode_8_swar_checked($ch)
        } else {
            let (p, r) = decode_8_swar($ch);
            (p, r, 0u64)
        };
        let fw = ($fwd << 16) | p8;
        let rw = $rc | (r8 << $rc_shift2);
        let next_fwd = fw & $kmer_mask;
        let next_rc = (rw >> 16) & $kmer_mask;

        let mut h_arr = [0u64; 8];
        let mut rc_arr = [false; 8];
        for j in 0..8 {
            let f = (fw >> (14 - 2 * j)) & $kmer_mask;
            let r = (rw >> (2 + 2 * j)) & $kmer_mask;
            rc_arr[j] = r < f;
            h_arr[j] = if rc_arr[j] { r } else { f };
        }
        if $hash_bits_const == 38 {
            const MASK38: u64 = (1u64 << 38) - 1;
            for j in 0..8 {
                h_arr[j] ^= h_arr[j] >> 19;
            }
            for j in 0..8 {
                h_arr[j] = h_arr[j].wrapping_mul(0x3C79_AC49_2BA7_B653) & MASK38;
            }
            for j in 0..8 {
                h_arr[j] ^= h_arr[j] >> 15;
            }
            for j in 0..8 {
                h_arr[j] = h_arr[j].wrapping_mul(0x1C69_B3F7_4AC4_AE35) & MASK38;
            }
            for j in 0..8 {
                h_arr[j] ^= h_arr[j] >> 19;
            }
        } else if $hash_bits_const == 54 {
            const MASK54: u64 = (1u64 << 54) - 1;
            for j in 0..8 {
                h_arr[j] ^= h_arr[j] >> 27;
            }
            for j in 0..8 {
                h_arr[j] = h_arr[j].wrapping_mul(0x3C79_AC49_2BA7_B653) & MASK54;
            }
            for j in 0..8 {
                h_arr[j] ^= h_arr[j] >> 23;
            }
            for j in 0..8 {
                h_arr[j] = h_arr[j].wrapping_mul(0x1C69_B3F7_4AC4_AE35) & MASK54;
            }
            for j in 0..8 {
                h_arr[j] ^= h_arr[j] >> 27;
            }
        } else {
            for j in 0..8 {
                h_arr[j] ^= h_arr[j] >> $s1;
            }
            for j in 0..8 {
                h_arr[j] = h_arr[j].wrapping_mul(0x3C79_AC49_2BA7_B653) & $hash_mask;
            }
            for j in 0..8 {
                h_arr[j] ^= h_arr[j] >> $s2;
            }
            for j in 0..8 {
                h_arr[j] = h_arr[j].wrapping_mul(0x1C69_B3F7_4AC4_AE35) & $hash_mask;
            }
            for j in 0..8 {
                h_arr[j] ^= h_arr[j] >> $s1;
            }
        }

        (
            next_fwd,
            next_rc,
            [
                pack_read_min_key(h_arr[0], $idx0, rc_arr[0]),
                pack_read_min_key(h_arr[1], $idx0 + 1, rc_arr[1]),
                pack_read_min_key(h_arr[2], $idx0 + 2, rc_arr[2]),
                pack_read_min_key(h_arr[3], $idx0 + 3, rc_arr[3]),
                pack_read_min_key(h_arr[4], $idx0 + 4, rc_arr[4]),
                pack_read_min_key(h_arr[5], $idx0 + 5, rc_arr[5]),
                pack_read_min_key(h_arr[6], $idx0 + 6, rc_arr[6]),
                pack_read_min_key(h_arr[7], $idx0 + 7, rc_arr[7]),
            ],
            bad_w,
        )
    }};
}

#[inline]
fn extract_window_keys_w8<const HASH_BITS: u32, const K: usize>(
    win: &[u8],
    k_rt: usize,
    hash_bits_rt: u32,
) -> [u64; 8] {
    let k = if K != 0 { K } else { k_rt };
    let hash_bits = if HASH_BITS != 0 {
        HASH_BITS
    } else {
        hash_bits_rt
    };
    let kmer_mask = (1u64 << (2 * k)) - 1;
    let rc_shift2 = (2 * k) as u32;
    let hash_mask = (1u64 << hash_bits) - 1;
    let s1_h = hash_bits / 2;
    let s2_h = (hash_bits / 2).saturating_sub(4).max(1);
    let (fwd, rc, _) = warmup_clean_swar::<K, false>(win, k);
    let ch: &[u8; 8] = win[k - 1..k + 7].try_into().unwrap();
    let (_, _, keys, _) = hash_8_wide_keys!(
        fwd, rc, ch, 0, kmer_mask, rc_shift2, HASH_BITS, hash_mask, s1_h, s2_h, false
    );
    keys
}

#[inline]
fn mix_bits_38(mut x: u64) -> u64 {
    const MASK: u64 = (1u64 << 38) - 1;
    x ^= x >> 19;
    x = x.wrapping_mul(0x3C79_AC49_2BA7_B653) & MASK;
    x ^= x >> 15;
    x = x.wrapping_mul(0x1C69_B3F7_4AC4_AE35) & MASK;
    x ^= x >> 19;
    x
}

#[inline]
fn mix_bits_54(mut x: u64) -> u64 {
    const MASK: u64 = (1u64 << 54) - 1;
    x ^= x >> 27;
    x = x.wrapping_mul(0x3C79_AC49_2BA7_B653) & MASK;
    x ^= x >> 23;
    x = x.wrapping_mul(0x1C69_B3F7_4AC4_AE35) & MASK;
    x ^= x >> 27;
    x
}

#[inline]
fn mix_bits_hoisted(mut x: u64, mask: u64, s1: u32, s2: u32) -> u64 {
    x ^= x >> s1;
    x = x.wrapping_mul(0x3C79_AC49_2BA7_B653) & mask;
    x ^= x >> s2;
    x = x.wrapping_mul(0x1C69_B3F7_4AC4_AE35) & mask;
    x ^= x >> s1;
    x
}

/// Pack `(hash <= 54 bits, local_idx in 0..512, is_rc)` into one `u64` whose natural unsigned
/// ordering matches `(hash ASC, local_idx DESC)` so `u64::min` implements exact rightmost tie-breaking.
#[inline]
fn pack_read_min_key(hash: u64, local_idx: usize, is_rc: bool) -> u64 {
    (hash << 10) | (((511 - local_idx) as u64) << 1) | (is_rc as u64)
}

#[inline]
fn unpack_read_min_key(key: u64, base_pos: u32) -> ReadMinimizer {
    ReadMinimizer {
        hash: key >> 10,
        pos: base_pos + (511 - ((key >> 1) & 511)) as u32,
        is_rc: (key & 1) != 0,
    }
}

#[inline]
fn compress_2bit_per_byte(x: u64) -> u64 {
    let x1 = (x | (x >> 6)) & 0x000F_000F_000F_000F;
    let x2 = (x1 | (x1 >> 12)) & 0x0000_00FF_0000_00FF;
    (x2 | (x2 >> 24)) & 0xFFFF
}

/// Decode 8 clean ASCII DNA/RNA bytes (`A/C/G/T/U`, upper or lower case) in parallel via SWAR into:
/// - `p8`: MSB-first packed 16-bit forward bases `(c0<<14) | ... | c7`
/// - `r8`: LSB-first packed 16-bit complement bases `(3^c0) | ... | ((3^c7)<<14)`
#[inline]
fn decode_8_swar(chunk: &[u8; 8]) -> (u64, u64) {
    let w = u64::from_le_bytes(*chunk);
    let t = ((w >> 1) ^ (w >> 2)) & 0x0303_0303_0303_0303;
    let p8 = compress_2bit_per_byte(t.swap_bytes());
    let r8 = compress_2bit_per_byte(t ^ 0x0303_0303_0303_0303);
    (p8, r8)
}

/// Decode 8 bytes via SWAR AND return a non-zero `bad` mask iff any byte is not strictly
/// uppercase `A`, `C`, `G`, or `T`.
#[inline]
fn decode_8_swar_checked(chunk: &[u8; 8]) -> (u64, u64, u64) {
    let w = u64::from_le_bytes(*chunk);
    let t = ((w >> 1) ^ (w >> 2)) & 0x0303_0303_0303_0303;
    let t_lo2 = (t << 1) & 0x0202_0202_0202_0202;
    let t_hi = t & 0x0202_0202_0202_0202;
    let both2 = t_hi & t_lo2;
    let d = (t_hi ^ t_lo2) | (t_hi << 1) | (both2 >> 1) | (both2 << 3);
    let bad = (w ^ 0x4141_4141_4141_4141) ^ d;
    let p8 = compress_2bit_per_byte(t.swap_bytes());
    let r8 = compress_2bit_per_byte(t ^ 0x0303_0303_0303_0303);
    (p8, r8, bad)
}

#[inline]
fn warmup_clean_swar<const K: usize, const CHECK_UPPER: bool>(
    seq: &[u8],
    k_rt: usize,
) -> (u64, u64, u64) {
    if K == 17 {
        let (p0, r0, b0) = if CHECK_UPPER {
            decode_8_swar_checked(seq[0..8].try_into().unwrap())
        } else {
            let (p, r) = decode_8_swar(seq[0..8].try_into().unwrap());
            (p, r, 0)
        };
        let (p1, r1, b1) = if CHECK_UPPER {
            decode_8_swar_checked(seq[8..16].try_into().unwrap())
        } else {
            let (p, r) = decode_8_swar(seq[8..16].try_into().unwrap());
            (p, r, 0)
        };
        return ((p0 << 16) | p1, (r0 << 2) | (r1 << 18), b0 | b1);
    }
    if K == 19 {
        let (p0, r0, b0) = if CHECK_UPPER {
            decode_8_swar_checked(seq[0..8].try_into().unwrap())
        } else {
            let (p, r) = decode_8_swar(seq[0..8].try_into().unwrap());
            (p, r, 0)
        };
        let (p1, r1, b1) = if CHECK_UPPER {
            decode_8_swar_checked(seq[8..16].try_into().unwrap())
        } else {
            let (p, r) = decode_8_swar(seq[8..16].try_into().unwrap());
            (p, r, 0)
        };
        let (p2, r2, b2) = if CHECK_UPPER {
            decode_8_swar_checked(seq[10..18].try_into().unwrap())
        } else {
            let (p, r) = decode_8_swar(seq[10..18].try_into().unwrap());
            (p, r, 0)
        };
        return (
            (p0 << 20) | (p1 << 4) | (p2 & 0xF),
            (r0 << 2) | (r1 << 18) | ((r2 >> 12) << 34),
            b0 | b1 | b2,
        );
    }
    let k = if K != 0 { K } else { k_rt };
    let kmer_mask = (1u64 << (2 * k)) - 1;
    let rc_shift = 2 * (k - 1);
    let rc_shift2 = (2 * k) as u32;
    let mut fwd = 0u64;
    let mut rc = 0u64;
    let mut bad = 0u64;
    let (chunks, rem) = seq[..k - 1].as_chunks::<8>();
    for ch in chunks {
        let (p8, r8, b) = if CHECK_UPPER {
            decode_8_swar_checked(ch)
        } else {
            let (p, r) = decode_8_swar(ch);
            (p, r, 0)
        };
        bad |= b;
        fwd = (fwd << 16) | p8;
        rc = ((rc | (r8 << rc_shift2)) >> 16) & kmer_mask;
    }
    for &b in rem {
        let c = if CHECK_UPPER {
            bad |= u64::from(!((b == b'A') | (b == b'C') | (b == b'G') | (b == b'T')));
            (((b >> 1) ^ (b >> 2)) & 3) as u64
        } else {
            ASCII_TO_2BIT[b as usize] as u64
        };
        fwd = (fwd << 2) | c;
        rc = (rc >> 2) | ((3 ^ c) << rc_shift);
    }
    (fwd, rc, bad)
}

fn extract_clean_run_w8<const HASH_BITS: u32, const K: usize, const CHECK_UPPER: bool>(
    run: &[u8],
    base_pos: u32,
    k_rt: usize,
    hash_bits_rt: u32,
    scratch: &mut Vec<u64>,
    out: &mut Vec<ReadMinimizer>,
) -> bool {
    let k = if K != 0 { K } else { k_rt };
    let n_kmers = run.len() - k + 1;
    // Chunk by 512 k-mers (with w-1 = 7 k-mer overlap) so local_idx fits in 9 bits of the packed u64 key.
    const MAX_CHUNK_KMERS: usize = 512;
    const CHUNK_STRIDE: usize = MAX_CHUNK_KMERS - 7;
    let mut last_emitted_pos = u32::MAX;
    if n_kmers <= MAX_CHUNK_KMERS {
        return extract_clean_chunk_w8::<HASH_BITS, K, CHECK_UPPER, true>(
            run,
            base_pos,
            k,
            hash_bits_rt,
            &mut last_emitted_pos,
            scratch,
            out,
        );
    }
    let mut kmer_start = 0usize;
    loop {
        let chunk_kmers = (n_kmers - kmer_start).min(MAX_CHUNK_KMERS);
        let chunk_seq = &run[kmer_start..kmer_start + chunk_kmers + k - 1];
        let chunk_base = base_pos + kmer_start as u32;
        if !extract_clean_chunk_w8::<HASH_BITS, K, CHECK_UPPER, false>(
            chunk_seq,
            chunk_base,
            k,
            hash_bits_rt,
            &mut last_emitted_pos,
            scratch,
            out,
        ) {
            return false;
        }
        if kmer_start + chunk_kmers >= n_kmers {
            break;
        }
        kmer_start += CHUNK_STRIDE;
    }
    true
}

fn extract_clean_run_append(
    run: &[u8],
    base_pos: u32,
    k: usize,
    w: usize,
    hash_bits: u32,
    scratch: &mut Vec<u64>,
    out: &mut Vec<ReadMinimizer>,
) {
    debug_assert!(run.len() >= k);
    if w == 8 && k <= 24 && is_bijective_hash(k, hash_bits) && hash_bits <= 54 {
        match (hash_bits, k) {
            (38, 17) => {
                extract_clean_run_w8::<38, 17, false>(run, base_pos, k, hash_bits, scratch, out);
            }
            (54, 17) => {
                extract_clean_run_w8::<54, 17, false>(run, base_pos, k, hash_bits, scratch, out);
            }
            (38, 19) => {
                extract_clean_run_w8::<38, 19, false>(run, base_pos, k, hash_bits, scratch, out);
            }
            (54, 19) => {
                extract_clean_run_w8::<54, 19, false>(run, base_pos, k, hash_bits, scratch, out);
            }
            (38, _) => {
                extract_clean_run_w8::<38, 0, false>(run, base_pos, k, hash_bits, scratch, out);
            }
            (54, _) => {
                extract_clean_run_w8::<54, 0, false>(run, base_pos, k, hash_bits, scratch, out);
            }
            _ => {
                extract_clean_run_w8::<0, 0, false>(run, base_pos, k, hash_bits, scratch, out);
            }
        }
        return;
    }

    extract_clean_run_general(run, base_pos, k, w, hash_bits, out);
}

/// Branchless streaming van Herk / Gil-Werman block-8 minimizer extractor over a clean chunk
/// of `1..=512` k-mers (`w == 8`, `k <= 24`, bijective `hash_bits <= 54`).
/// When `CHECK_UPPER` is `true`, validates strict uppercase `{A,C,G,T}` in the same pass and
/// returns `false` without appending to `out` if any non-uppercase-ACGT byte is seen.
fn extract_clean_chunk_w8<
    const HASH_BITS: u32,
    const K: usize,
    const CHECK_UPPER: bool,
    const SINGLE_CHUNK: bool,
>(
    seq: &[u8],
    base_pos: u32,
    k_rt: usize,
    hash_bits_rt: u32,
    last_emitted_pos: &mut u32,
    scratch: &mut Vec<u64>,
    out: &mut Vec<ReadMinimizer>,
) -> bool {
    let k = if K != 0 { K } else { k_rt };
    let hash_bits = if HASH_BITS != 0 {
        HASH_BITS
    } else {
        hash_bits_rt
    };
    let n_kmers = seq.len() - k + 1;
    let kmer_mask = (1u64 << (2 * k)) - 1;
    let rc_shift = 2 * (k - 1);
    let rc_shift2 = (2 * k) as u32;
    let hash_mask = if HASH_BITS == 38 {
        (1u64 << 38) - 1
    } else if HASH_BITS == 54 {
        (1u64 << 54) - 1
    } else if hash_bits == 64 {
        u64::MAX
    } else {
        (1u64 << hash_bits) - 1
    };
    let s1_h = if HASH_BITS == 38 {
        19
    } else if HASH_BITS == 54 {
        27
    } else {
        hash_bits / 2
    };
    let s2_h = if HASH_BITS == 38 {
        15
    } else if HASH_BITS == 54 {
        23
    } else {
        (hash_bits / 2).saturating_sub(4).max(1)
    };

    let (mut fwd, mut rc, mut bad) = warmup_clean_swar::<K, CHECK_UPPER>(seq, k);
    let rest = &seq[k - 1..];

    if n_kmers < 8 {
        let mut min_key = u64::MAX;
        for (idx, &b) in rest.iter().enumerate() {
            let c = if CHECK_UPPER {
                bad |= u64::from(!((b == b'A') | (b == b'C') | (b == b'G') | (b == b'T')));
                (((b >> 1) ^ (b >> 2)) & 3) as u64
            } else {
                ASCII_TO_2BIT[b as usize] as u64
            };
            fwd = ((fwd << 2) | c) & kmer_mask;
            rc = (rc >> 2) | ((3 ^ c) << rc_shift);
            let is_rc = rc < fwd;
            let canon = if is_rc { rc } else { fwd };
            let h = if HASH_BITS == 38 {
                mix_bits_38(canon)
            } else if HASH_BITS == 54 {
                mix_bits_54(canon)
            } else {
                mix_bits_hoisted(canon, hash_mask, s1_h, s2_h)
            };
            min_key = min_key.min(pack_read_min_key(h, idx, is_rc));
        }
        if CHECK_UPPER && bad != 0 {
            return false;
        }
        let m = unpack_read_min_key(min_key, base_pos);
        if SINGLE_CHUNK || m.pos != *last_emitted_pos {
            out.push(m);
            if !SINGLE_CHUNK {
                *last_emitted_pos = m.pos;
            }
        }
        return true;
    }

    // `n_kmers <= 512` => `n_win = n_kmers - 7 <= 505 < 512`, so `out_len & 511 == out_len`
    // and `buf[n]` for `n in (out_len & 511)..=(out_len & 511) + 7` is statically within `520`.
    if scratch.len() < 520 {
        scratch.resize(520, 0);
    }
    let buf: &mut [u64; 520] = (&mut scratch[..520]).try_into().unwrap();

    let (chunks, rem) = rest.as_chunks::<8>();
    let (nf, nr, k0, b0) = hash_8_wide_keys!(
        fwd, rc, &chunks[0], 0, kmer_mask, rc_shift2, HASH_BITS, hash_mask, s1_h, s2_h, CHECK_UPPER
    );
    fwd = nf;
    rc = nr;
    bad |= b0;
    let mut s7 = k0[7];
    let mut s6 = k0[6].min(s7);
    let mut s5 = k0[5].min(s6);
    let mut s4 = k0[4].min(s5);
    let mut s3 = k0[3].min(s4);
    let mut s2 = k0[2].min(s3);
    let mut s1 = k0[1].min(s2);
    let s0 = k0[0].min(s1);
    buf[0] = s0;
    let mut out_len = 1usize;
    let mut prev = s0;

    let mut idx = 8usize;
    for ch in &chunks[1..] {
        let (nf, nr, kv, bc) = hash_8_wide_keys!(
            fwd, rc, ch, idx, kmer_mask, rc_shift2, HASH_BITS, hash_mask, s1_h, s2_h, CHECK_UPPER
        );
        fwd = nf;
        rc = nr;
        bad |= bc;

        let mut n = out_len & 511;
        let p0 = kv[0];
        let w0 = s1.min(p0);
        buf[n] = w0;
        n += usize::from(w0 != prev);
        let p1 = p0.min(kv[1]);
        let w1 = s2.min(p1);
        buf[n] = w1;
        n += usize::from(w1 != w0);
        let p2 = p1.min(kv[2]);
        let w2 = s3.min(p2);
        buf[n] = w2;
        n += usize::from(w2 != w1);
        let p3 = p2.min(kv[3]);
        let w3 = s4.min(p3);
        buf[n] = w3;
        n += usize::from(w3 != w2);
        let p4 = p3.min(kv[4]);
        let w4 = s5.min(p4);
        buf[n] = w4;
        n += usize::from(w4 != w3);
        let p5 = p4.min(kv[5]);
        let w5 = s6.min(p5);
        buf[n] = w5;
        n += usize::from(w5 != w4);
        let p6 = p5.min(kv[6]);
        let w6 = s7.min(p6);
        buf[n] = w6;
        n += usize::from(w6 != w5);
        let w7 = p6.min(kv[7]);
        buf[n] = w7;
        n += usize::from(w7 != w6);
        out_len = n;
        prev = w7;

        s7 = kv[7];
        s6 = kv[6].min(s7);
        s5 = kv[5].min(s6);
        s4 = kv[4].min(s5);
        s3 = kv[3].min(s4);
        s2 = kv[2].min(s3);
        s1 = kv[1].min(s2);
        idx += 8;
    }

    if !rem.is_empty() {
        let rlen = rem.len();
        let last8: &[u8; 8] = rest[rest.len() - 8..].try_into().unwrap();
        let (p8, r8, bc) = if CHECK_UPPER {
            decode_8_swar_checked(last8)
        } else {
            let (p, r) = decode_8_swar(last8);
            (p, r, 0)
        };
        bad |= bc;
        let shift = 2 * rlen;
        let p_tail = p8 & ((1u64 << shift) - 1);
        let r_tail = r8 >> (16 - shift);
        let fw = (fwd << shift) | p_tail;
        let rw = rc | (r_tail << rc_shift2);
        let suff = [s1, s2, s3, s4, s5, s6, s7];
        let mut p = u64::MAX;
        let mut n = out_len & 511;
        for (j, &sv) in suff.iter().enumerate().take(rlen) {
            let f = (fw >> (shift - 2 - 2 * j)) & kmer_mask;
            let r = (rw >> (2 + 2 * j)) & kmer_mask;
            let is_rc = r < f;
            let canon = if is_rc { r } else { f };
            let h = if HASH_BITS == 38 {
                mix_bits_38(canon)
            } else if HASH_BITS == 54 {
                mix_bits_54(canon)
            } else {
                mix_bits_hoisted(canon, hash_mask, s1_h, s2_h)
            };
            p = p.min(pack_read_min_key(h, idx + j, is_rc));
            let wv = sv.min(p);
            buf[n] = wv;
            n += usize::from(wv != prev);
            prev = wv;
        }
        out_len = n;
    }

    if CHECK_UPPER && bad != 0 {
        return false;
    }

    if SINGLE_CHUNK {
        out.extend(
            buf[..out_len]
                .iter()
                .map(|&key| unpack_read_min_key(key, base_pos)),
        );
    } else {
        let first_pos = unpack_read_min_key(buf[0], base_pos).pos;
        let start_idx = usize::from(first_pos == *last_emitted_pos);
        if start_idx < out_len {
            out.extend(
                buf[start_idx..out_len]
                    .iter()
                    .map(|&key| unpack_read_min_key(key, base_pos)),
            );
            *last_emitted_pos = unpack_read_min_key(buf[out_len - 1], base_pos).pos;
        }
    }
    true
}

/// General compact monotonic-deque extractor over a clean run for arbitrary `(k, w, hash_bits)`.
fn extract_clean_run_general(
    run: &[u8],
    base_pos: u32,
    k: usize,
    w: usize,
    hash_bits: u32,
    out: &mut Vec<ReadMinimizer>,
) {
    let kmer_mask: u64 = if k == 32 {
        u64::MAX
    } else {
        (1u64 << (2 * k)) - 1
    };
    let rc_shift = 2 * (k - 1);
    let bijective = is_bijective_hash(k, hash_bits);
    let hash_mask = if hash_bits == 64 {
        u64::MAX
    } else {
        (1u64 << hash_bits) - 1
    };
    let s1 = hash_bits / 2;
    let s2 = (hash_bits / 2).saturating_sub(4).max(1);

    let mut fwd: u64 = 0;
    let mut rc: u64 = 0;
    for &b in &run[..k - 1] {
        let c = ASCII_TO_2BIT[b as usize] as u64;
        fwd = (fwd << 2) | c;
        rc = (rc >> 2) | ((3 ^ c) << rc_shift);
    }

    let mut emitted = false;
    let mut last_emitted_j: u32 = u32::MAX;

    if w < 32 {
        const CAP: usize = 32;
        const MASK: usize = CAP - 1;
        let mut ring = [ReadDequeElem {
            hash: 0,
            pos: 0,
            is_rc: false,
        }; CAP];
        let mut head: usize = 0;
        let mut tail: usize = 0;

        for (j, &base) in run[k - 1..].iter().enumerate() {
            let c = ASCII_TO_2BIT[base as usize] as u64;
            fwd = ((fwd << 2) | c) & kmer_mask;
            rc = (rc >> 2) | ((3 ^ c) << rc_shift);
            let is_rc = rc < fwd;
            let canon = if is_rc { rc } else { fwd };
            let hash = if bijective {
                mix_bits_hoisted(canon, hash_mask, s1, s2)
            } else {
                mix64(canon) & hash_mask
            };
            let local_j = j as u32;

            while tail != head && ring[(tail - 1) & MASK].hash >= hash {
                tail -= 1;
            }
            ring[tail & MASK] = ReadDequeElem {
                hash,
                pos: local_j,
                is_rc,
            };
            tail += 1;

            let min_j = local_j.saturating_sub((w - 1) as u32);
            while head != tail && ring[head & MASK].pos < min_j {
                head += 1;
            }

            if j + 1 >= w && head != tail {
                let front = ring[head & MASK];
                if front.pos != last_emitted_j {
                    out.push(ReadMinimizer {
                        hash: front.hash,
                        pos: base_pos + front.pos,
                        is_rc: front.is_rc,
                    });
                    last_emitted_j = front.pos;
                    emitted = true;
                }
            }
        }

        if !emitted && head != tail {
            let front = ring[head & MASK];
            out.push(ReadMinimizer {
                hash: front.hash,
                pos: base_pos + front.pos,
                is_rc: front.is_rc,
            });
        }
    } else {
        let mut deque: VecDeque<ReadDequeElem> = VecDeque::with_capacity(w + 1);
        for (j, &base) in run[k - 1..].iter().enumerate() {
            let c = ASCII_TO_2BIT[base as usize] as u64;
            fwd = ((fwd << 2) | c) & kmer_mask;
            rc = (rc >> 2) | ((3 ^ c) << rc_shift);
            let is_rc = rc < fwd;
            let canon = if is_rc { rc } else { fwd };
            let hash = if bijective {
                mix_bits_hoisted(canon, hash_mask, s1, s2)
            } else {
                mix64(canon) & hash_mask
            };
            let local_j = j as u32;

            while let Some(back) = deque.back() {
                if back.hash >= hash {
                    deque.pop_back();
                } else {
                    break;
                }
            }
            deque.push_back(ReadDequeElem {
                hash,
                pos: local_j,
                is_rc,
            });

            let min_j = local_j.saturating_sub((w - 1) as u32);
            while let Some(front) = deque.front() {
                if front.pos < min_j {
                    deque.pop_front();
                } else {
                    break;
                }
            }

            if j + 1 >= w {
                if let Some(front) = deque.front() {
                    if front.pos != last_emitted_j {
                        out.push(ReadMinimizer {
                            hash: front.hash,
                            pos: base_pos + front.pos,
                            is_rc: front.is_rc,
                        });
                        last_emitted_j = front.pos;
                        emitted = true;
                    }
                }
            }
        }

        if !emitted {
            if let Some(front) = deque.front() {
                out.push(ReadMinimizer {
                    hash: front.hash,
                    pos: base_pos + front.pos,
                    is_rc: front.is_rc,
                });
            }
        }
    }
}

fn is_8_acgt(w: u64, t: u64) -> bool {
    let u = w & 0xDFDF_DFDF_DFDF_DFDF;
    let t0 = t & 0x0101_0101_0101_0101;
    let t1 = (t >> 1) & 0x0101_0101_0101_0101;
    let both = t0 & t1;
    let expected = (0x4141_4141_4141_4141 ^ both)
        | (both << 4)
        | (t1 << 2)
        | ((t0 ^ t1) << 1);
    u == expected
}

/// Stream compact canonical odd-`k` minimizers (`ReadMinimizer`, 16 B) from an arbitrary ASCII
/// sequence without allocating an intermediate `Vec<Minimizer>` buffer.
///
/// Bit-identical to [`extract_minimizers`] for `(hash, pos, is_rc)` across all `(k, w, hash_bits)`,
/// using a single-pass 8-wide SWAR + branchless van Herk block-8 kernel when
/// `w == 8 && k <= 24 && is_bijective_hash(k, hash_bits) && hash_bits <= 54`.
pub fn for_each_minimizer<F>(seq: &[u8], k: usize, w: usize, hash_bits: u32, emit: F)
where
    F: FnMut(ReadMinimizer),
{
    for_each_minimizer_impl::<true, _>(seq, k, w, hash_bits, emit);
}

/// Stream compact canonical odd-`k` minimizers from a sequence guaranteed free of ambiguous bases
/// (every byte in `{A,C,G,T,U,a,c,g,t,u}`), skipping per-base ambiguity checks.
pub fn for_each_minimizer_clean<F>(seq: &[u8], k: usize, w: usize, hash_bits: u32, emit: F)
where
    F: FnMut(ReadMinimizer),
{
    debug_assert!(seq.iter().all(|&b| ASCII_TO_2BIT[b as usize] != 0xFF));
    for_each_minimizer_impl::<false, _>(seq, k, w, hash_bits, emit);
}

fn for_each_minimizer_impl<const CHECK_AMBIG: bool, F>(
    seq: &[u8],
    k: usize,
    w: usize,
    hash_bits: u32,
    emit: F,
) where
    F: FnMut(ReadMinimizer),
{
    debug_assert!((1..=31).contains(&k) && k % 2 == 1, "k must be odd in 1..=31");
    debug_assert!(w >= 1);
    if seq.len() < k {
        return;
    }
    if w == 8 && k <= 24 && is_bijective_hash(k, hash_bits) && hash_bits <= 54 {
        match hash_bits {
            38 => for_each_minimizer_w8::<CHECK_AMBIG, 38, _>(seq, k, hash_bits, emit),
            54 => for_each_minimizer_w8::<CHECK_AMBIG, 54, _>(seq, k, hash_bits, emit),
            _ => for_each_minimizer_w8::<CHECK_AMBIG, 0, _>(seq, k, hash_bits, emit),
        }
    } else if w < 32 {
        for_each_minimizer_general_stack::<CHECK_AMBIG, _>(seq, k, w, hash_bits, emit);
    } else {
        for_each_minimizer_general_heap::<CHECK_AMBIG, _>(seq, k, w, hash_bits, emit);
    }
}

/// Single-pass streaming 8-wide SWAR + branchless van Herk block-8 minimizer extractor
/// (`w == 8`, `k <= 24`, bijective `hash_bits <= 54`), rebasing local indices every 504 k-mers
/// so clean runs of arbitrary length execute in one pass with zero heap allocations.
fn for_each_minimizer_w8<const CHECK_AMBIG: bool, const HASH_BITS: u32, F>(
    seq: &[u8],
    k: usize,
    hash_bits: u32,
    mut emit: F,
) where
    F: FnMut(ReadMinimizer),
{
    let kmer_mask = (1u64 << (2 * k)) - 1;
    let rc_shift = 2 * (k - 1);
    let rc_shift2 = (2 * k) as u32;
    let hash_mask = if HASH_BITS == 38 {
        (1u64 << 38) - 1
    } else if HASH_BITS == 54 {
        (1u64 << 54) - 1
    } else if hash_bits == 64 {
        u64::MAX
    } else {
        (1u64 << hash_bits) - 1
    };
    let s1_h = if HASH_BITS == 38 {
        19
    } else if HASH_BITS == 54 {
        27
    } else {
        hash_bits / 2
    };
    let s2_h = if HASH_BITS == 38 {
        15
    } else if HASH_BITS == 54 {
        23
    } else {
        (hash_bits / 2).saturating_sub(4).max(1)
    };

    macro_rules! mix_lane {
        ($x:expr) => {{
            let v: u64 = $x;
            if HASH_BITS == 38 {
                mix_bits_38(v)
            } else if HASH_BITS == 54 {
                mix_bits_54(v)
            } else {
                mix_bits_hoisted(v, hash_mask, s1_h, s2_h)
            }
        }};
    }

    macro_rules! hash_8_from_t {
        ($fwd:expr, $rc:expr, $t:expr, $idx0:expr) => {{
            let p8 = compress_2bit_per_byte($t.swap_bytes());
            let r8 = compress_2bit_per_byte($t ^ 0x0303_0303_0303_0303);
            let fw = ($fwd << 16) | p8;
            let rw = $rc | (r8 << rc_shift2);
            $fwd = fw & kmer_mask;
            $rc = (rw >> 16) & kmer_mask;

            let f0 = (fw >> 14) & kmer_mask;
            let r0 = (rw >> 2) & kmer_mask;
            let f1 = (fw >> 12) & kmer_mask;
            let r1 = (rw >> 4) & kmer_mask;
            let f2 = (fw >> 10) & kmer_mask;
            let r2 = (rw >> 6) & kmer_mask;
            let f3 = (fw >> 8) & kmer_mask;
            let r3 = (rw >> 8) & kmer_mask;
            let f4 = (fw >> 6) & kmer_mask;
            let r4 = (rw >> 10) & kmer_mask;
            let f5 = (fw >> 4) & kmer_mask;
            let r5 = (rw >> 12) & kmer_mask;
            let f6 = (fw >> 2) & kmer_mask;
            let r6 = (rw >> 14) & kmer_mask;
            let f7 = fw & kmer_mask;
            let r7 = $rc;

            let rc0 = r0 < f0;
            let h0 = mix_lane!(if rc0 { r0 } else { f0 });
            let rc1 = r1 < f1;
            let h1 = mix_lane!(if rc1 { r1 } else { f1 });
            let rc2 = r2 < f2;
            let h2 = mix_lane!(if rc2 { r2 } else { f2 });
            let rc3 = r3 < f3;
            let h3 = mix_lane!(if rc3 { r3 } else { f3 });
            let rc4 = r4 < f4;
            let h4 = mix_lane!(if rc4 { r4 } else { f4 });
            let rc5 = r5 < f5;
            let h5 = mix_lane!(if rc5 { r5 } else { f5 });
            let rc6 = r6 < f6;
            let h6 = mix_lane!(if rc6 { r6 } else { f6 });
            let rc7 = r7 < f7;
            let h7 = mix_lane!(if rc7 { r7 } else { f7 });

            [
                pack_read_min_key(h0, $idx0, rc0),
                pack_read_min_key(h1, $idx0 + 1, rc1),
                pack_read_min_key(h2, $idx0 + 2, rc2),
                pack_read_min_key(h3, $idx0 + 3, rc3),
                pack_read_min_key(h4, $idx0 + 4, rc4),
                pack_read_min_key(h5, $idx0 + 5, rc5),
                pack_read_min_key(h6, $idx0 + 6, rc6),
                pack_read_min_key(h7, $idx0 + 7, rc7),
            ]
        }};
    }

    let len = seq.len();
    let mut pos = 0usize;

    while pos < len {
        if CHECK_AMBIG {
            while pos + 8 <= len
                && u64::from_le_bytes(seq[pos..pos + 8].try_into().unwrap())
                    == 0x4E4E_4E4E_4E4E_4E4E
            {
                pos += 8;
            }
            while pos < len && ASCII_TO_2BIT[seq[pos] as usize] == 0xFF {
                pos += 1;
            }
        }
        if len - pos < k {
            break;
        }

        // Warm up the first k - 1 bases of this run.
        let mut fwd = 0u64;
        let mut rc = 0u64;
        let mut warm_off = 0usize;
        let mut warm_bad = None;
        let (w_chunks, w_rem) = seq[pos..pos + k - 1].as_chunks::<8>();
        for ch in w_chunks {
            let word = u64::from_le_bytes(*ch);
            let t = ((word >> 1) ^ (word >> 2)) & 0x0303_0303_0303_0303;
            if CHECK_AMBIG && !is_8_acgt(word, t) {
                if let Some(bad_j) = ch.iter().position(|&b| ASCII_TO_2BIT[b as usize] == 0xFF) {
                    warm_bad = Some(warm_off + bad_j);
                    break;
                }
            }
            let p8 = compress_2bit_per_byte(t.swap_bytes());
            let r8 = compress_2bit_per_byte(t ^ 0x0303_0303_0303_0303);
            fwd = (fwd << 16) | p8;
            rc = ((rc | (r8 << rc_shift2)) >> 16) & kmer_mask;
            warm_off += 8;
        }
        if let Some(bad) = warm_bad {
            pos += bad + 1;
            continue;
        }
        for (j, &b) in w_rem.iter().enumerate() {
            let c = ASCII_TO_2BIT[b as usize];
            if CHECK_AMBIG && c == 0xFF {
                warm_bad = Some(warm_off + j);
                break;
            }
            let c = c as u64;
            fwd = (fwd << 2) | c;
            rc = (rc >> 2) | ((3 ^ c) << rc_shift);
        }
        if let Some(bad) = warm_bad {
            pos += bad + 1;
            continue;
        }

        let mut p = pos + k - 1;
        let mut base_pos = pos as u32;

        // First 8 k-mers (or short run with 1..=7 k-mers).
        let first_t = if p + 8 <= len {
            let ch: &[u8; 8] = seq[p..p + 8].try_into().unwrap();
            let word = u64::from_le_bytes(*ch);
            let t = ((word >> 1) ^ (word >> 2)) & 0x0303_0303_0303_0303;
            if !CHECK_AMBIG
                || is_8_acgt(word, t)
                || ch.iter().all(|&b| ASCII_TO_2BIT[b as usize] != 0xFF)
            {
                Some(t)
            } else {
                None
            }
        } else {
            None
        };

        let Some(t0) = first_t else {
            // Short run (< 8 k-mers) ending at either an ambiguous byte or slice end.
            let mut min_key = u64::MAX;
            let mut n_valid = 0usize;
            let mut hit_ambig = false;
            let tail_end = (p + 8).min(len);
            for (idx, &b) in seq[p..tail_end].iter().enumerate() {
                let c = ASCII_TO_2BIT[b as usize];
                if CHECK_AMBIG && c == 0xFF {
                    hit_ambig = true;
                    break;
                }
                let c = c as u64;
                fwd = ((fwd << 2) | c) & kmer_mask;
                rc = (rc >> 2) | ((3 ^ c) << rc_shift);
                let is_rc = rc < fwd;
                let canon = if is_rc { rc } else { fwd };
                let h = mix_lane!(canon);
                min_key = min_key.min(pack_read_min_key(h, idx, is_rc));
                n_valid += 1;
            }
            if n_valid > 0 {
                emit(unpack_read_min_key(min_key, base_pos));
            }
            if hit_ambig {
                pos = p + n_valid + 1;
                continue;
            }
            break;
        };

        let k0 = hash_8_from_t!(fwd, rc, t0, 0);
        let mut s7 = k0[7];
        let mut s6 = k0[6].min(s7);
        let mut s5 = k0[5].min(s6);
        let mut s4 = k0[4].min(s5);
        let mut s3 = k0[3].min(s4);
        let mut s2 = k0[2].min(s3);
        let mut s1 = k0[1].min(s2);
        let s0 = k0[0].min(s1);
        emit(unpack_read_min_key(s0, base_pos));
        let mut prev = s0;
        let mut idx = 8usize;
        p += 8;

        let mut hit_ambig = false;
        let mut rem_len = 0usize;

        while p + 8 <= len {
            let ch: &[u8; 8] = seq[p..p + 8].try_into().unwrap();
            let word = u64::from_le_bytes(*ch);
            let t = ((word >> 1) ^ (word >> 2)) & 0x0303_0303_0303_0303;
            if CHECK_AMBIG && !is_8_acgt(word, t) {
                if let Some(bad_j) = ch.iter().position(|&b| ASCII_TO_2BIT[b as usize] == 0xFF) {
                    hit_ambig = true;
                    rem_len = bad_j;
                    break;
                }
            }

            let kv = hash_8_from_t!(fwd, rc, t, idx);
            let p0 = kv[0];
            let w0 = s1.min(p0);
            let p1 = p0.min(kv[1]);
            let w1 = s2.min(p1);
            let p2 = p1.min(kv[2]);
            let w2 = s3.min(p2);
            let p3 = p2.min(kv[3]);
            let w3 = s4.min(p3);
            let p4 = p3.min(kv[4]);
            let w4 = s5.min(p4);
            let p5 = p4.min(kv[5]);
            let w5 = s6.min(p5);
            let p6 = p5.min(kv[6]);
            let w6 = s7.min(p6);
            let w7 = p6.min(kv[7]);

            let mut tmp = [0u64; 8];
            let mut n = 0usize;
            tmp[n] = w0;
            n += usize::from(w0 != prev);
            tmp[n] = w1;
            n += usize::from(w1 != w0);
            tmp[n] = w2;
            n += usize::from(w2 != w1);
            tmp[n] = w3;
            n += usize::from(w3 != w2);
            tmp[n] = w4;
            n += usize::from(w4 != w3);
            tmp[n] = w5;
            n += usize::from(w5 != w4);
            tmp[n] = w6;
            n += usize::from(w6 != w5);
            tmp[n] = w7;
            n += usize::from(w7 != w6);
            prev = w7;

            for &key in &tmp[..n] {
                emit(unpack_read_min_key(key, base_pos));
            }

            s7 = kv[7];
            s6 = kv[6].min(s7);
            s5 = kv[5].min(s6);
            s4 = kv[4].min(s5);
            s3 = kv[3].min(s4);
            s2 = kv[2].min(s3);
            s1 = kv[1].min(s2);
            idx += 8;
            p += 8;

            if idx == 512 {
                const REBASE: u64 = 504u64 << 1;
                base_pos += 504;
                prev += REBASE;
                s1 += REBASE;
                s2 += REBASE;
                s3 += REBASE;
                s4 += REBASE;
                s5 += REBASE;
                s6 += REBASE;
                s7 += REBASE;
                idx = 8;
            }
        }

        if !hit_ambig {
            let tail = &seq[p..];
            if CHECK_AMBIG {
                if let Some(bad_j) = tail.iter().position(|&b| ASCII_TO_2BIT[b as usize] == 0xFF) {
                    hit_ambig = true;
                    rem_len = bad_j;
                } else {
                    rem_len = tail.len();
                }
            } else {
                rem_len = tail.len();
            }
        }

        if rem_len > 0 {
            let suff = [s1, s2, s3, s4, s5, s6, s7];
            let mut pref = u64::MAX;
            for (j, &b) in seq[p..p + rem_len].iter().enumerate() {
                let c = ASCII_TO_2BIT[b as usize] as u64;
                fwd = ((fwd << 2) | c) & kmer_mask;
                rc = (rc >> 2) | ((3 ^ c) << rc_shift);
                let is_rc = rc < fwd;
                let canon = if is_rc { rc } else { fwd };
                let h = mix_lane!(canon);
                pref = pref.min(pack_read_min_key(h, idx + j, is_rc));
                let wv = suff[j].min(pref);
                if wv != prev {
                    emit(unpack_read_min_key(wv, base_pos));
                    prev = wv;
                }
            }
        }

        if hit_ambig {
            pos = p + rem_len + 1;
        } else {
            break;
        }
    }
}

fn for_each_minimizer_general_stack<const CHECK_AMBIG: bool, F>(
    seq: &[u8],
    k: usize,
    w: usize,
    hash_bits: u32,
    mut emit: F,
) where
    F: FnMut(ReadMinimizer),
{
    let kmer_mask: u64 = if k == 32 {
        u64::MAX
    } else {
        (1u64 << (2 * k)) - 1
    };
    let rc_shift = 2 * (k - 1);
    let bijective = is_bijective_hash(k, hash_bits);
    let hash_mask = if hash_bits == 64 {
        u64::MAX
    } else {
        (1u64 << hash_bits) - 1
    };
    let s1 = hash_bits / 2;
    let s2 = (hash_bits / 2).saturating_sub(4).max(1);

    let mut fwd: u64 = 0;
    let mut rc: u64 = 0;
    let mut valid_bases: usize = 0;
    let mut valid_kmers_in_run: usize = 0;
    let mut emitted_in_run = false;
    let mut last_emitted_pos: u32 = u32::MAX;

    const CAP: usize = 32;
    const MASK: usize = CAP - 1;
    let mut ring = [ReadDequeElem {
        hash: 0,
        pos: 0,
        is_rc: false,
    }; CAP];
    let mut head: usize = 0;
    let mut tail: usize = 0;

    for (i, &base) in seq.iter().enumerate() {
        let code = ASCII_TO_2BIT[base as usize];
        if CHECK_AMBIG && code == 0xFF {
            if !emitted_in_run && valid_kmers_in_run > 0 && head != tail {
                let front = ring[head & MASK];
                emit(ReadMinimizer {
                    hash: front.hash,
                    pos: front.pos,
                    is_rc: front.is_rc,
                });
            }
            fwd = 0;
            rc = 0;
            valid_bases = 0;
            valid_kmers_in_run = 0;
            emitted_in_run = false;
            last_emitted_pos = u32::MAX;
            head = 0;
            tail = 0;
            continue;
        }

        fwd = ((fwd << 2) | (code as u64)) & kmer_mask;
        rc = (rc >> 2) | (((3 - code) as u64) << rc_shift);
        valid_bases += 1;

        if valid_bases >= k {
            let pos = (i + 1 - k) as u32;
            let is_rc = rc < fwd;
            let canon = if is_rc { rc } else { fwd };
            let hash = if bijective {
                mix_bits_hoisted(canon, hash_mask, s1, s2)
            } else {
                mix64(canon) & hash_mask
            };
            valid_kmers_in_run += 1;

            while tail != head && ring[(tail - 1) & MASK].hash >= hash {
                tail -= 1;
            }
            ring[tail & MASK] = ReadDequeElem {
                hash,
                pos,
                is_rc,
            };
            tail += 1;

            let min_pos = pos.saturating_sub((w - 1) as u32);
            while head != tail && ring[head & MASK].pos < min_pos {
                head += 1;
            }

            if valid_kmers_in_run >= w && head != tail {
                let front = ring[head & MASK];
                if front.pos != last_emitted_pos {
                    emit(ReadMinimizer {
                        hash: front.hash,
                        pos: front.pos,
                        is_rc: front.is_rc,
                    });
                    last_emitted_pos = front.pos;
                    emitted_in_run = true;
                }
            }
        }
    }

    if !emitted_in_run && valid_kmers_in_run > 0 && head != tail {
        let front = ring[head & MASK];
        emit(ReadMinimizer {
            hash: front.hash,
            pos: front.pos,
            is_rc: front.is_rc,
        });
    }
}

fn for_each_minimizer_general_heap<const CHECK_AMBIG: bool, F>(
    seq: &[u8],
    k: usize,
    w: usize,
    hash_bits: u32,
    mut emit: F,
) where
    F: FnMut(ReadMinimizer),
{
    let kmer_mask: u64 = if k == 32 {
        u64::MAX
    } else {
        (1u64 << (2 * k)) - 1
    };
    let rc_shift = 2 * (k - 1);
    let bijective = is_bijective_hash(k, hash_bits);
    let hash_mask = if hash_bits == 64 {
        u64::MAX
    } else {
        (1u64 << hash_bits) - 1
    };
    let s1 = hash_bits / 2;
    let s2 = (hash_bits / 2).saturating_sub(4).max(1);

    let mut fwd: u64 = 0;
    let mut rc: u64 = 0;
    let mut valid_bases: usize = 0;
    let mut valid_kmers_in_run: usize = 0;
    let mut emitted_in_run = false;
    let mut last_emitted_pos: u32 = u32::MAX;
    let mut deque: VecDeque<ReadDequeElem> = VecDeque::with_capacity(w + 1);

    for (i, &base) in seq.iter().enumerate() {
        let code = ASCII_TO_2BIT[base as usize];
        if CHECK_AMBIG && code == 0xFF {
            if !emitted_in_run && valid_kmers_in_run > 0 {
                if let Some(front) = deque.front() {
                    emit(ReadMinimizer {
                        hash: front.hash,
                        pos: front.pos,
                        is_rc: front.is_rc,
                    });
                }
            }
            fwd = 0;
            rc = 0;
            valid_bases = 0;
            valid_kmers_in_run = 0;
            emitted_in_run = false;
            last_emitted_pos = u32::MAX;
            deque.clear();
            continue;
        }

        fwd = ((fwd << 2) | (code as u64)) & kmer_mask;
        rc = (rc >> 2) | (((3 - code) as u64) << rc_shift);
        valid_bases += 1;

        if valid_bases >= k {
            let pos = (i + 1 - k) as u32;
            let is_rc = rc < fwd;
            let canon = if is_rc { rc } else { fwd };
            let hash = if bijective {
                mix_bits_hoisted(canon, hash_mask, s1, s2)
            } else {
                mix64(canon) & hash_mask
            };
            valid_kmers_in_run += 1;

            while let Some(back) = deque.back() {
                if back.hash >= hash {
                    deque.pop_back();
                } else {
                    break;
                }
            }
            deque.push_back(ReadDequeElem {
                hash,
                pos,
                is_rc,
            });

            let min_pos = pos.saturating_sub((w - 1) as u32);
            while let Some(front) = deque.front() {
                if front.pos < min_pos {
                    deque.pop_front();
                } else {
                    break;
                }
            }

            if valid_kmers_in_run >= w {
                if let Some(front) = deque.front() {
                    if front.pos != last_emitted_pos {
                        emit(ReadMinimizer {
                            hash: front.hash,
                            pos: front.pos,
                            is_rc: front.is_rc,
                        });
                        last_emitted_pos = front.pos;
                        emitted_in_run = true;
                    }
                }
            }
        }
    }

    if !emitted_in_run && valid_kmers_in_run > 0 {
        if let Some(front) = deque.front() {
            emit(ReadMinimizer {
                hash: front.hash,
                pos: front.pos,
                is_rc: front.is_rc,
            });
        }
    }
}

/// Encode up to 16 bases MSB-aligned in a `u32` (for `acceptor_flank_2bit`).
/// Stops at the first ambiguous base (`N`/IUPAC) and returns `(packed_u32, valid_len)`.
pub fn encode_flank_msb(seq: &[u8]) -> (u32, u8) {
    let limit = seq.len().min(16);
    let mut acc: u32 = 0;
    let mut len: u8 = 0;
    for &b in &seq[..limit] {
        let code = ASCII_TO_2BIT[b as usize];
        if code == 0xFF {
            break;
        }
        let shift = 30 - 2 * (len as u32);
        acc |= (code as u32) << shift;
        len += 1;
    }
    (acc, len)
}

/// Encode up to 16 bases ending at the 3' end of `seq`, LSB-aligned in a `u32` (for `donor_flank_2bit`).
/// Walks backward from the end and stops at the first ambiguous base; returns `(packed_u32, valid_len)`.
pub fn encode_flank_lsb_from_end(seq: &[u8]) -> (u32, u8) {
    let limit = seq.len().min(16);
    let mut acc: u32 = 0;
    let mut len: u8 = 0;
    for &b in seq.iter().rev().take(limit) {
        let code = ASCII_TO_2BIT[b as usize];
        if code == 0xFF {
            break;
        }
        acc |= (code as u32) << (2 * (len as u32));
        len += 1;
    }
    (acc, len)
}

/// Count 2-bit base mismatches between the first `cmp_len` (`1..=16`) bases of two MSB-aligned `u32` flanks.
#[inline]
pub fn mismatch_count_msb(a: u32, b: u32, cmp_len: u8) -> u32 {
    debug_assert!((1..=16).contains(&cmp_len));
    let shift = 32 - 2 * (cmp_len as u32);
    let diff = (a ^ b) >> shift;
    ((diff | (diff >> 1)) & 0x5555_5555).count_ones()
}

/// Count 2-bit base mismatches between the last `cmp_len` (`1..=16`) bases of two LSB-aligned `u32` flanks.
#[inline]
pub fn mismatch_count_lsb(a: u32, b: u32, cmp_len: u8) -> u32 {
    debug_assert!((1..=16).contains(&cmp_len));
    let mask = if cmp_len == 16 {
        u32::MAX
    } else {
        (1u32 << (2 * (cmp_len as u32))) - 1
    };
    let diff = (a ^ b) & mask;
    ((diff | (diff >> 1)) & 0x5555_5555).count_ones()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_revcomp_and_2bit_roundtrip() {
        let s = b"ACGTacgtNNTGC";
        assert_eq!(revcomp(s), b"GCANNACGTACGT");

        let clean = b"ACGTTGCAA";
        let mut packed = Vec::new();
        let nbytes = pack_2bit_append(clean, &mut packed);
        assert_eq!(nbytes, 3);
        let mut unpacked = Vec::new();
        unpack_2bit(&packed, 0, clean.len(), &mut unpacked);
        assert_eq!(unpacked, clean);

        // Verify ambiguous 'N' maps safely to 0 ('A'), NOT 3 ('T')
        let mut packed_n = Vec::new();
        pack_2bit_append(b"NNNN", &mut packed_n);
        assert_eq!(packed_n, vec![0x00]);
        unpack_2bit(&packed_n, 0, 4, &mut unpacked);
        assert_eq!(unpacked, b"AAAA");
    }

    #[test]
    fn test_flank_mismatch_masks_padding() {
        // 3 bp exon "CCT" vs "CCG" (1 mismatch) and vs "CCT" (0 mismatches),
        // even though zero-padded bits would otherwise decode as "AAAA..."
        let (a, la) = encode_flank_msb(b"CCT");
        let (b, lb) = encode_flank_msb(b"CCTTTTT");
        assert_eq!(la, 3);
        assert_eq!(lb, 7);
        assert_eq!(mismatch_count_msb(a, b, la), 0);

        let (c, _) = encode_flank_msb(b"CCGAAAA");
        assert_eq!(mismatch_count_msb(a, c, la), 1);

        let (d, ld) = encode_flank_lsb_from_end(b"TTC");
        let (e, _) = encode_flank_lsb_from_end(b"GGGGTTC");
        assert_eq!(ld, 3);
        assert_eq!(mismatch_count_lsb(d, e, ld), 0);
        let (f, _) = encode_flank_lsb_from_end(b"GGGGTTA");
        assert_eq!(mismatch_count_lsb(d, f, ld), 1);
    }

    #[test]
    fn test_minimizer_rc_invariance_and_short_runs() {
        let seq = b"GCGGATTACATTTTTTTTTTGCATTAGAAGGGGGGGGGG";
        let rc_seq = revcomp(seq);
        let mut m1 = Vec::new();
        let mut m2 = Vec::new();
        extract_minimizers(seq, 7, 5, 54, &mut m1);
        extract_minimizers(&rc_seq, 7, 5, 54, &mut m2);
        assert!(!m1.is_empty());
        assert_eq!(m1.len(), m2.len());
        // Canonical k-mer hashes must match in reverse order
        let mut h1: Vec<u64> = m1.iter().map(|m| m.hash).collect();
        let mut h2: Vec<u64> = m2.iter().map(|m| m.hash).collect();
        h1.sort_unstable();
        h2.sort_unstable();
        assert_eq!(h1, h2);

        // Short sequence k <= len < k + w - 1 still emits 1 minimizer
        let short = b"GCGGATTACA"; // len 10, k=7, w=8 -> 4 kmers < w
        let mut ms = Vec::new();
        extract_minimizers(short, 7, 8, 54, &mut ms);
        assert_eq!(ms.len(), 1);
    }
}
