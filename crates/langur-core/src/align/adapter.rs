//! Automatic Wave-0 3'-adapter / 2-color poly-G detection and deferred raw-3' soft-clip
//! verification for short-read spliced alignment and `langur discover`.
//!
//! Architecture (zero overhead on clean/already-passing reads):
//! 1. **Wave-0 lightweight probing** inspects the first `<= 50,000` reads/pairs before Wave-0
//!    alignment starts:
//!    - Computes library-level `Adapter_Pct` and `PolyG_Pct` for Sample QC.
//!    - For paired-end reads, detects exact read-through dovetail overlaps between R1 and
//!      `revcomp(R2)` to learn custom library-specific 12-mer 3'-adapter consensuses
//!      (`detected_r1`, `detected_r2`) automatically — zero alignment required.
//! 2. **Deferred rescue** runs ONLY when a read/pair would otherwise be `Unmapped` after normal
//!    `--score-min` alignment, verifying that the unaligned raw-3' soft-clipped tail matches:
//!    - A built-in universal 3' adapter (Illumina TruSeq, Nextera, Small RNA, BGI/MGI DNBSEQ),
//!    - The Wave-0 auto-detected custom library 12-mer adapter,
//!    - A 2-color NovaSeq/NextSeq poly-G tail (`>= 10 bp`, `>= 85%` `G`), or
//!    - For paired-end inward RC pairs, an exact paired dovetail span match (both mates align to
//!      the exact same `[start, end]` CSG span within `<= 2 bp`), which proves read-through into
//!      even an arbitrary unknown adapter!

use crate::align::ReadAlignment;
use crate::io::fastq::FastqChunk;
use rayon::prelude::*;
use rustc_hash::FxHashMap;

/// Minimum aligned biological core length (bp) required for deferred adapter/poly-G rescue.
pub const MIN_RESCUE_ALIGNED_BP: u32 = 30;
/// Minimum raw-3' soft-clip length (bp) eligible for deferred adapter/poly-G verification.
pub const MIN_RESCUE_CLIP_BP: u32 = 6;
/// Maximum raw-5' soft-clip length (bp) tolerated during deferred rescue.
pub const MAX_RESCUE_5P_CLIP_BP: u32 = 5;
/// Minimum base-level match identity (%) over the aligned biological core during rescue.
pub const MIN_RESCUE_IDENTITY_PCT: u32 = 90;
/// Minimum tail length (bp) to classify a 3' soft-clip as a 2-color NovaSeq/NextSeq poly-G tail.
pub const MIN_POLYG_LEN: usize = 10;
/// Minimum `'G'` base percentage required across a 3' poly-G tail.
pub const MIN_POLYG_PCT: usize = 85;
/// Maximum number of reads/pairs inspected deterministically during Wave-0 adapter/poly-G probing.
pub const MAX_WAVE0_ADAPTER_PROBE: usize = 50_000;
/// Minimum occurrences of a consensus 12-mer required to lock a custom Wave-0 adapter.
const MIN_CUSTOM_ADAPTER_COUNT: u64 = 10;

/// Built-in universal 3' sequencing adapter prefixes (5'->3' sequencer read orientation).
pub const KNOWN_3P_ADAPTERS: &[&[u8]] = &[
    b"AGATCGGAAGAGC",  // Illumina TruSeq / Universal
    b"CTGTCTCTTATAC",  // Illumina Nextera / Tn5 transposase
    b"TGGAATTCTCGGG",  // Illumina Small RNA
    b"AAGTCGGAGGCCA",  // BGI / MGI DNBSEQ R1
    b"AAGTCGGATCGTAG", // BGI / MGI DNBSEQ R2
];

/// Verified mechanism explaining an unaligned raw-3' soft-clipped tail.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum TailKind {
    /// Matched a built-in universal or Wave-0 auto-detected library 3' adapter prefix.
    Adapter,
    /// Matched a 2-color NovaSeq/NextSeq poly-G tail (`>= 10 bp`, `>= 85%` `G`).
    PolyG,
}

/// Deterministic Wave-0 sample adapter / poly-G profile locked before Wave-0 alignment begins.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct AdapterProfile {
    /// Optional auto-detected custom 12-mer 3' adapter consensus for R1 (or single-end reads).
    pub detected_r1: Option<[u8; 12]>,
    /// Optional auto-detected custom 12-mer 3' adapter consensus for R2.
    pub detected_r2: Option<[u8; 12]>,
    /// Number of reads (SE) or read pairs (PE) inspected during Wave-0 probing.
    pub probe_reads: u64,
    /// Number of probed reads/pairs exhibiting a known or auto-detected 3' adapter.
    pub probe_adapter_reads: u64,
    /// Number of probed reads/pairs exhibiting a 3' poly-G tail (`>= 10 bp`, `>= 85%` `G`).
    pub probe_polyg_reads: u64,
}

impl AdapterProfile {
    /// Percentage of Wave-0 probed reads/pairs with a detected 3' adapter (`0..=100`).
    #[inline]
    pub fn adapter_pct(&self) -> Option<f64> {
        if self.probe_reads > 0 {
            Some((self.probe_adapter_reads as f64 / self.probe_reads as f64) * 100.0)
        } else {
            None
        }
    }

    /// Percentage of Wave-0 probed reads/pairs with a 3' poly-G tail (`0..=100`).
    #[inline]
    pub fn polyg_pct(&self) -> Option<f64> {
        if self.probe_reads > 0 {
            Some((self.probe_polyg_reads as f64 / self.probe_reads as f64) * 100.0)
        } else {
            None
        }
    }

    /// True if Wave-0 detected notable (`>= 0.5%`) adapter or poly-G presence or a custom adapter.
    #[inline]
    pub fn has_notable_signal(&self) -> bool {
        self.detected_r1.is_some()
            || self.detected_r2.is_some()
            || self.adapter_pct().is_some_and(|p| p >= 0.5)
            || self.polyg_pct().is_some_and(|p| p >= 0.5)
    }

    /// Format a 12-mer ASCII sequence for logging.
    #[inline]
    pub fn format_12mer(seq: &[u8; 12]) -> String {
        String::from_utf8_lossy(seq).into_owned()
    }
}

#[inline]
fn norm_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'A',
        b'C' | b'c' => b'C',
        b'G' | b'g' => b'G',
        b'T' | b't' | b'U' | b'u' => b'T',
        _ => b'N',
    }
}

#[inline]
fn comp_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'T' | b't' | b'U' | b'u' => b'A',
        _ => b'N',
    }
}

#[inline]
fn base_2bit(b: u8) -> Option<u32> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' | b'U' | b'u' => Some(3),
        _ => None,
    }
}

/// Pack a 12-bp ASCII DNA slice into a 24-bit integer (`A=0, C=1, G=2, T=3`).
/// Returns `None` if any base is ambiguous (`N`) or if the 12-mer is low-complexity / homopolymer
/// (`>= 9/12` of a single base or `< 3` distinct bases), preventing poly-A/poly-G false promotion.
#[inline]
pub fn pack_non_homopolymer_12mer(seq: &[u8]) -> Option<u32> {
    if seq.len() < 12 {
        return None;
    }
    let mut acc = 0u32;
    let mut cnt = [0u8; 4];
    for &b in &seq[..12] {
        let code = base_2bit(b)?;
        cnt[code as usize] += 1;
        acc = (acc << 2) | code;
    }
    let max_c = cnt[0].max(cnt[1]).max(cnt[2]).max(cnt[3]);
    let distinct = (cnt[0] > 0) as u8
        + (cnt[1] > 0) as u8
        + (cnt[2] > 0) as u8
        + (cnt[3] > 0) as u8;
    if max_c >= 9 || distinct < 3 {
        return None;
    }
    Some(acc)
}

/// Unpack a 24-bit packed 12-mer back into uppercase ASCII bases.
#[inline]
pub fn unpack_12mer(code: u32) -> [u8; 12] {
    const LUT: [u8; 4] = *b"ACGT";
    let mut out = [b'A'; 12];
    for (i, slot) in out.iter_mut().enumerate() {
        let shift = 22 - 2 * i;
        *slot = LUT[((code >> shift) & 3) as usize];
    }
    out
}

/// Deterministically select the top custom 12-mer consensus from an occurrence map, requiring
/// `count >= MIN_CUSTOM_ADAPTER_COUNT` and `count >= 0.5%` of `probe_reads`.
/// Ties are broken deterministically by smallest 24-bit code (lexicographic `A < C < G < T`).
pub fn select_consensus_12mer(counts: &FxHashMap<u32, u64>, probe_reads: u64) -> Option<[u8; 12]> {
    if probe_reads == 0 {
        return None;
    }
    let mut best_code = u32::MAX;
    let mut best_cnt = 0u64;
    for (&code, &cnt) in counts {
        if cnt > best_cnt || (cnt == best_cnt && code < best_code) {
            best_cnt = cnt;
            best_code = code;
        }
    }
    if best_cnt >= MIN_CUSTOM_ADAPTER_COUNT && best_cnt.saturating_mul(200) >= probe_reads {
        Some(unpack_12mer(best_code))
    } else {
        None
    }
}

/// Check whether a raw-3' soft-clipped tail is a 2-color NovaSeq/NextSeq poly-G tail:
/// - `len >= 10 bp`,
/// - `>= 6` `'G'` bases in its first 8 bases (anchored right at the clip boundary), and
/// - `>= 85%` `'G'` across the full tail.
#[inline]
pub fn is_polyg_tail(raw_3p_tail: &[u8]) -> bool {
    let n = raw_3p_tail.len();
    if n < MIN_POLYG_LEN {
        return false;
    }
    let mut head_g = 0usize;
    for &b in &raw_3p_tail[..8] {
        if matches!(b, b'G' | b'g') {
            head_g += 1;
        }
    }
    if head_g < 6 {
        return false;
    }
    let mut tot_g = head_g;
    for &b in &raw_3p_tail[8..] {
        if matches!(b, b'G' | b'g') {
            tot_g += 1;
        }
    }
    tot_g * 100 >= n * MIN_POLYG_PCT
}

#[inline]
fn prefix_match_within_budget(tail_sub: &[u8], adap_sub: &[u8], allow_short_end: bool) -> bool {
    let cmp_len = tail_sub.len().min(adap_sub.len());
    let max_mm = if cmp_len >= 12 {
        2usize
    } else if cmp_len >= 9 {
        1usize
    } else if cmp_len >= 6 && allow_short_end && tail_sub.len() == cmp_len {
        0usize
    } else {
        return false;
    };
    let mut mm = 0usize;
    for i in 0..cmp_len {
        if norm_base(tail_sub[i]) != adap_sub[i] {
            mm += 1;
            if mm > max_mm {
                return false;
            }
        }
    }
    true
}

/// Test whether `raw_3p_tail` begins with `adapter` (allowing `0..=2 bp` slip in either direction:
/// 1–2 adapter bases accidentally matching the downstream exon OR 1–2 non-templated/dA bases
/// preceding the adapter). Automatically covers adapter-followed-by-poly-G tails.
#[inline]
fn matches_adapter_prefix(raw_3p_tail: &[u8], adapter: &[u8]) -> bool {
    if raw_3p_tail.len() < MIN_RESCUE_CLIP_BP as usize {
        return false;
    }
    // shift == 0
    if prefix_match_within_budget(raw_3p_tail, adapter, true) {
        return true;
    }
    // 1–2 bp slip into tail (e.g. dA-tailing / single-base overhang before adapter)
    for t_shift in 1..=2 {
        if raw_3p_tail.len() > t_shift
            && prefix_match_within_budget(&raw_3p_tail[t_shift..], adapter, t_shift == 1)
        {
            return true;
        }
    }
    // 1–2 bp slip into adapter (first 1–2 adapter bases accidentally matched reference exon)
    for a_shift in 1..=2 {
        if adapter.len() > a_shift
            && prefix_match_within_budget(raw_3p_tail, &adapter[a_shift..], a_shift == 1)
        {
            return true;
        }
    }
    false
}

/// Verify whether an unaligned raw-3' soft-clipped tail (`raw_seq[read_len - raw_3p_clip ..]`)
/// matches a known universal 3' adapter, an auto-detected custom 12-mer adapter, or a 2-color
/// poly-G tail.
#[inline]
pub fn verify_raw_3p_adapter_or_polyg(
    raw_3p_tail: &[u8],
    detected_custom: Option<&[u8; 12]>,
) -> Option<TailKind> {
    if raw_3p_tail.len() < MIN_RESCUE_CLIP_BP as usize {
        return None;
    }
    if let Some(custom) = detected_custom {
        if matches_adapter_prefix(raw_3p_tail, custom) {
            return Some(TailKind::Adapter);
        }
    }
    for &adap in KNOWN_3P_ADAPTERS {
        if matches_adapter_prefix(raw_3p_tail, adap) {
            return Some(TailKind::Adapter);
        }
    }
    if is_polyg_tail(raw_3p_tail) {
        return Some(TailKind::PolyG);
    }
    None
}

/// Minimum core length (bp) preserved when backtracking in `langur discover` (matches `--min-anchor` floor).
const DISCOVER_MIN_CORE_BP: usize = 12;

fn verify_raw_3p_in_read_with_min_core(
    raw_seq: &[u8],
    raw_3p_clip: u32,
    min_core_bp: usize,
    detected_custom: Option<&[u8; 12]>,
) -> Option<TailKind> {
    let n = raw_seq.len();
    let clip = raw_3p_clip as usize;
    if clip < MIN_RESCUE_CLIP_BP as usize || clip >= n {
        return None;
    }
    let clip_pos = n - clip;
    if let Some(kind) = verify_raw_3p_adapter_or_polyg(&raw_seq[clip_pos..], detected_custom) {
        return Some(kind);
    }
    // Backtrack up to 8 bp before `clip_pos` (preserving >= `min_core_bp` biological core)
    // and require a strict full-length adapter prefix match (>= 10 bp <= 1 mm, or >= 12 bp <= 2 mm)
    // or a full poly-G tail.
    let max_back = 8usize.min(clip_pos.saturating_sub(min_core_bp));
    for back in 1..=max_back {
        let sub = &raw_seq[clip_pos - back..];
        if let Some(custom) = detected_custom {
            if prefix_match_within_budget(sub, custom, false) {
                return Some(TailKind::Adapter);
            }
        }
        for &adap in KNOWN_3P_ADAPTERS {
            if prefix_match_within_budget(sub, adap, false) {
                return Some(TailKind::Adapter);
            }
        }
        if is_polyg_tail(sub) {
            return Some(TailKind::PolyG);
        }
    }
    None
}

/// Same as [`verify_raw_3p_adapter_or_polyg`], but takes the full raw read `raw_seq` and
/// `raw_3p_clip` so it can also backtrack `1..=8 bp` into the aligned exon end when X-drop
/// greedily extended a few bases into the 3' adapter (e.g. accidental net-positive `+2`/`-4`
/// match between the first 3–7 bp of the adapter and the downstream exon).
#[inline]
pub fn verify_raw_3p_adapter_or_polyg_in_read(
    raw_seq: &[u8],
    raw_3p_clip: u32,
    detected_custom: Option<&[u8; 12]>,
) -> Option<TailKind> {
    verify_raw_3p_in_read_with_min_core(
        raw_seq,
        raw_3p_clip,
        MIN_RESCUE_ALIGNED_BP as usize,
        detected_custom,
    )
}

/// Check whether a reverse-complemented tail slice `rc_tail` represents a poly-G tail in original
/// read orientation (i.e. `>= 10 bp`, `>= 6/8` `'C'` at its proximal end `rc_tail[len - 8..len]`,
/// and `>= 85%` `'C'` across the full slice).
#[inline]
fn is_rc_polyg_tail(rc_tail: &[u8]) -> bool {
    let n = rc_tail.len();
    if n < MIN_POLYG_LEN {
        return false;
    }
    let mut head_c = 0usize;
    for &b in &rc_tail[n - 8..n] {
        if matches!(b, b'C' | b'c') {
            head_c += 1;
        }
    }
    if head_c < 6 {
        return false;
    }
    let mut tot_c = head_c;
    for &b in &rc_tail[..n - 8] {
        if matches!(b, b'C' | b'c') {
            tot_c += 1;
        }
    }
    tot_c * 100 >= n * MIN_POLYG_PCT
}

/// Verify whether the raw-3' soft-clipped end of a transcript-oriented read `q_orient` matches a
/// known/detected 3' adapter or poly-G tail (zero heap allocation; symmetric across sense and
/// antisense strands; used by `langur discover`).
///
/// - When `read_is_sense == true`, the raw-3' clip is the RIGHT end (`soft_right`) of `q_orient`.
/// - When `read_is_sense == false`, the raw-3' clip is the LEFT end (`soft_left`) of `q_orient`
///   (reverse-complemented, so poly-G appears as poly-C at the left end of `q_orient`, and the
///   adapter prefix appears reverse-complemented immediately preceding the aligned exon).
pub fn verify_oriented_3p_adapter_or_polyg(
    q_orient: &[u8],
    read_is_sense: bool,
    soft_left: u32,
    soft_right: u32,
    detected_custom: Option<&[u8; 12]>,
) -> Option<TailKind> {
    if read_is_sense {
        verify_raw_3p_in_read_with_min_core(
            q_orient,
            soft_right,
            DISCOVER_MIN_CORE_BP,
            detected_custom,
        )
    } else {
        let sl = soft_left as usize;
        if sl < MIN_RESCUE_CLIP_BP as usize || sl >= q_orient.len() {
            return None;
        }
        // Symmetric backtrack budget: preserve >= DISCOVER_MIN_CORE_BP aligned bases on both strands.
        let aligned_rem = q_orient.len() - sl;
        let avail_back = 8usize.min(aligned_rem.saturating_sub(DISCOVER_MIN_CORE_BP));
        let rc_end = sl + avail_back;
        let m = rc_end.min(28);
        let mut buf = [0u8; 28];
        for i in 0..m {
            buf[i] = comp_base(q_orient[rc_end - 1 - i]);
        }
        // `buf[avail_back..m]` corresponds to `raw_3p_tail[0..]`, and `buf[avail_back - b..m]`
        // corresponds to backtracking `b` bp into the aligned core.
        let raw_prefix = &buf[avail_back..m];
        if let Some(custom) = detected_custom {
            if matches_adapter_prefix(raw_prefix, custom) {
                return Some(TailKind::Adapter);
            }
        }
        for &adap in KNOWN_3P_ADAPTERS {
            if matches_adapter_prefix(raw_prefix, adap) {
                return Some(TailKind::Adapter);
            }
        }
        if is_rc_polyg_tail(&q_orient[..sl]) {
            return Some(TailKind::PolyG);
        }
        for back in 1..=avail_back {
            let sub = &buf[avail_back - back..m];
            if let Some(custom) = detected_custom {
                if prefix_match_within_budget(sub, custom, false) {
                    return Some(TailKind::Adapter);
                }
            }
            for &adap in KNOWN_3P_ADAPTERS {
                if prefix_match_within_budget(sub, adap, false) {
                    return Some(TailKind::Adapter);
                }
            }
            if is_rc_polyg_tail(&q_orient[..sl + back]) {
                return Some(TailKind::PolyG);
            }
        }
        None
    }
}

/// Fast suffix scan checking whether `raw_seq` contains ANY raw-3' suffix starting at
/// `pos >= min_start` of length `>= MIN_POLYG_LEN` that satisfies `is_polyg_tail` (or `>= 85%` `G`
/// when `require_anchored_head == false`). Handles NovaSeq poly-G tails that end with 2–4
/// low-quality non-G miscalls on the final cycles.
#[inline]
fn has_3p_polyg_suffix(raw_seq: &[u8], min_start: usize, require_anchored_head: bool) -> bool {
    let n = raw_seq.len();
    if n < MIN_POLYG_LEN || min_start + MIN_POLYG_LEN > n {
        return false;
    }
    let mut g_cnt = 0usize;
    for pos in (min_start..n).rev() {
        if matches!(raw_seq[pos], b'G' | b'g') {
            g_cnt += 1;
        }
        let suffix_len = n - pos;
        if suffix_len >= MIN_POLYG_LEN
            && g_cnt * 100 >= suffix_len * MIN_POLYG_PCT
            && (!require_anchored_head || is_polyg_tail(&raw_seq[pos..]))
        {
            return true;
        }
    }
    false
}

/// Fast zero-allocation pre-filter for single-end deferred rescue: returns `true` iff `raw_seq`
/// has a plausible 3' poly-G suffix (including NovaSeq poly-G tails with trailing non-G miscalls)
/// OR contains a match to any known/detected 3' adapter starting at position `>= 26`
/// (mathematically zero false negatives relative to `verify_raw_3p_adapter_or_polyg_in_read`).
#[inline]
pub fn has_plausible_3p_adapter_or_polyg(
    raw_seq: &[u8],
    detected_custom: Option<&[u8; 12]>,
) -> bool {
    let n = raw_seq.len();
    if n < (MIN_RESCUE_ALIGNED_BP + MIN_RESCUE_CLIP_BP) as usize {
        return false;
    }
    let start = 26usize.min(n);
    // 1. Exact 3' poly-G suffix check (handles trailing low-quality miscalls at the very 3' end).
    if has_3p_polyg_suffix(raw_seq, start, false) {
        return true;
    }
    // 2. Scan positions >= 26 (allows 30 bp biological core minus 2 bp slip + 2 bp adapter shift)
    //    using a fast 4-mer pigeonhole trigger (<= 2 mismatches in 12 bp guarantees >= 1 exact
    //    4-mer among offsets 0..4, 4..8, 8..12; short 6..8 bp end clips match exact 4-mer 0..4).
    let tail_region = &raw_seq[start..];
    if let Some(custom) = detected_custom {
        if region_contains_adapter(tail_region, custom) {
            return true;
        }
    }
    for &adap in KNOWN_3P_ADAPTERS {
        if region_contains_adapter(tail_region, adap) {
            return true;
        }
    }
    false
}

/// Fast pigeonhole scan of `region` for `adapter` (checking full `matches_adapter_prefix` only
/// when one of the adapter's disjoint 4-mers matches, guaranteeing 100% recall with ~50 ns cost).
#[inline]
fn region_contains_adapter(region: &[u8], adapter: &[u8]) -> bool {
    if region.len() < MIN_RESCUE_CLIP_BP as usize || adapter.len() < 12 {
        return false;
    }
    let a0 = &adapter[0..4];
    let a1 = &adapter[4..8];
    let a2 = &adapter[8..12];
    let a_end1 = &adapter[1..5]; // covers 1-bp adapter slip on short 6..8 bp end clips
    let len = region.len();
    for pos in 0..=len.saturating_sub(4) {
        let b0 = norm_base(region[pos]);
        let b1 = norm_base(region[pos + 1]);
        let b2 = norm_base(region[pos + 2]);
        let b3 = norm_base(region[pos + 3]);
        if b0 == a0[0] && b1 == a0[1] && b2 == a0[2] && b3 == a0[3] {
            if matches_adapter_prefix(&region[pos..], adapter) {
                return true;
            }
        } else if pos >= 4 && b0 == a1[0] && b1 == a1[1] && b2 == a1[2] && b3 == a1[3] {
            if matches_adapter_prefix(&region[pos - 4..], adapter) {
                return true;
            }
        } else if pos >= 8 && b0 == a2[0] && b1 == a2[1] && b2 == a2[2] && b3 == a2[3] {
            if matches_adapter_prefix(&region[pos - 8..], adapter) {
                return true;
            }
        } else if pos + 6 <= len
            && pos + 10 >= len
            && b0 == a_end1[0]
            && b1 == a_end1[1]
            && b2 == a_end1[2]
            && b3 == a_end1[3]
            && matches_adapter_prefix(&region[pos..], adapter)
        {
            return true;
        }
    }
    false
}

/// Fast 2-bit encoding via `(b >> 1) & 3`: `A/a=0, C/c=1, T/t/U/u=2, G/g=3` (N maps to 3,
/// which only decreases or preserves Hamming distance, guaranteeing zero false negatives).
#[inline]
const fn base_2bit_fast(b: u8) -> u32 {
    ((b >> 1) & 3) as u32
}

/// Pack 12 DNA bytes into a 24-bit integer (MSB-first, 2 bits per base via `base_2bit_fast`).
const fn pack12_fast(seq: &[u8], off: usize) -> u32 {
    let mut acc = 0u32;
    let mut i = 0usize;
    while i < 12 {
        acc = (acc << 2) | base_2bit_fast(seq[off + i]);
        i += 1;
    }
    acc
}

/// Pack 10 DNA bytes into a 20-bit integer (MSB-first, left-aligned in 24 bits).
const fn pack10_fast_aligned24(seq: &[u8], off: usize) -> u32 {
    let mut acc = 0u32;
    let mut i = 0usize;
    while i < 10 {
        acc = (acc << 2) | base_2bit_fast(seq[off + i]);
        i += 1;
    }
    acc << 4
}

/// Pack 11 DNA bytes into a 22-bit integer (MSB-first, left-aligned in 24 bits).
const fn pack11_fast_aligned24(seq: &[u8], off: usize) -> u32 {
    let mut acc = 0u32;
    let mut i = 0usize;
    while i < 11 {
        acc = (acc << 2) | base_2bit_fast(seq[off + i]);
        i += 1;
    }
    acc << 2
}

const KNOWN_12_SH0: [u32; 5] = [
    pack12_fast(KNOWN_3P_ADAPTERS[0], 0),
    pack12_fast(KNOWN_3P_ADAPTERS[1], 0),
    pack12_fast(KNOWN_3P_ADAPTERS[2], 0),
    pack12_fast(KNOWN_3P_ADAPTERS[3], 0),
    pack12_fast(KNOWN_3P_ADAPTERS[4], 0),
];
const KNOWN_12_SH1: [u32; 5] = [
    pack12_fast(KNOWN_3P_ADAPTERS[0], 1),
    pack12_fast(KNOWN_3P_ADAPTERS[1], 1),
    pack12_fast(KNOWN_3P_ADAPTERS[2], 1),
    pack12_fast(KNOWN_3P_ADAPTERS[3], 1),
    pack12_fast(KNOWN_3P_ADAPTERS[4], 1),
];
const KNOWN_12_SH2: [u32; 5] = [
    pack11_fast_aligned24(KNOWN_3P_ADAPTERS[0], 2),
    pack11_fast_aligned24(KNOWN_3P_ADAPTERS[1], 2),
    pack11_fast_aligned24(KNOWN_3P_ADAPTERS[2], 2),
    pack11_fast_aligned24(KNOWN_3P_ADAPTERS[3], 2),
    pack12_fast(KNOWN_3P_ADAPTERS[4], 2),
];
const KNOWN_4_SH2_12: u32 = pack12_fast(KNOWN_3P_ADAPTERS[4], 2);

/// Exact 2-bit Hamming distance over up to 12 bases (`0x0055_5555` mask).
#[inline]
fn hamming12(a: u32, b: u32) -> u32 {
    let d = a ^ b;
    ((d | (d >> 1)) & 0x0055_5555).count_ones()
}

/// Fast 8-byte SWAR poly-G suffix check (`require_anchored_head == false`): returns `true` iff
/// ANY suffix `raw_seq[pos..]` with `pos >= min_start` and `len >= MIN_POLYG_LEN` has `>= 85%` `G`.
#[inline]
fn has_3p_polyg_suffix_fast(raw_seq: &[u8], min_start: usize) -> bool {
    let n = raw_seq.len();
    if n < MIN_POLYG_LEN || min_start + MIN_POLYG_LEN > n {
        return false;
    }
    const G_UP: u64 = 0x4747_4747_4747_4747;
    const G_LO: u64 = 0x6767_6767_6767_6767;
    const LO: u64 = 0x0101_0101_0101_0101;
    const HI: u64 = 0x8080_8080_8080_8080;

    let mut g_cnt = 0usize;
    let mut pos = n;
    while pos >= min_start + 8 {
        let next_pos = pos - 8;
        let w = u64::from_le_bytes(raw_seq[next_pos..pos].try_into().unwrap());
        let x1 = w ^ G_UP;
        let m1 = x1.wrapping_sub(LO) & !x1 & HI;
        let x2 = w ^ G_LO;
        let m2 = x2.wrapping_sub(LO) & !x2 & HI;
        let bg = (m1 | m2).count_ones() as usize;
        let min_slen = (n - pos + 1).max(MIN_POLYG_LEN);
        if (g_cnt + bg) * 100 >= min_slen * MIN_POLYG_PCT {
            let mut cur_g = g_cnt;
            for p in (next_pos..pos).rev() {
                if matches!(raw_seq[p], b'G' | b'g') {
                    cur_g += 1;
                }
                let slen = n - p;
                if slen >= MIN_POLYG_LEN && cur_g * 100 >= slen * MIN_POLYG_PCT {
                    return true;
                }
            }
        }
        g_cnt += bg;
        pos = next_pos;
    }
    while pos > min_start {
        pos -= 1;
        if matches!(raw_seq[pos], b'G' | b'g') {
            g_cnt += 1;
        }
        let slen = n - pos;
        if slen >= MIN_POLYG_LEN && g_cnt * 100 >= slen * MIN_POLYG_PCT {
            return true;
        }
    }
    false
}

/// Fast mismatch check for `tail_sub` (normalized uppercase `A/C/G/T/N`) vs uppercase `adap_sub`.
#[inline]
fn prefix_match_fast_upper(tail_sub: &[u8], adap_sub: &[u8], allow_short_end: bool) -> bool {
    let cmp_len = tail_sub.len().min(adap_sub.len());
    let max_mm = if cmp_len >= 12 {
        2usize
    } else if cmp_len >= 9 {
        1usize
    } else if cmp_len >= 6 && allow_short_end && tail_sub.len() == cmp_len {
        0usize
    } else {
        return false;
    };
    if cmp_len >= 8 {
        const MASK_7F: u64 = 0x7F7F_7F7F_7F7F_7F7F;
        const HI_BITS: u64 = 0x8080_8080_8080_8080;
        let tw = u64::from_le_bytes(tail_sub[0..8].try_into().unwrap());
        let aw = u64::from_le_bytes(adap_sub[0..8].try_into().unwrap());
        let diff = tw ^ aw;
        let mm8 = ((((diff & MASK_7F) + MASK_7F) | diff) & HI_BITS).count_ones() as usize;
        if mm8 > max_mm {
            return false;
        }
        let mut mm = mm8;
        for i in 8..cmp_len {
            if tail_sub[i] != adap_sub[i] {
                mm += 1;
                if mm > max_mm {
                    return false;
                }
            }
        }
        return true;
    }
    for i in 0..cmp_len {
        if tail_sub[i] != adap_sub[i] {
            return false;
        }
    }
    true
}

#[cold]
#[inline(never)]
fn verify_window_known(
    raw_seq: &[u8],
    w: usize,
    start: usize,
    rolling: u32,
    custom_known_idx: Option<usize>,
) -> bool {
    for ai in 0..5 {
        if hamming12(rolling, KNOWN_12_SH0[ai]) <= 3 {
            let adap = KNOWN_3P_ADAPTERS[ai];
            let is_ck = custom_known_idx == Some(ai);
            if w >= start
                && (prefix_match_fast_upper(&raw_seq[w..], adap, true)
                    || (is_ck && prefix_match_fast_upper(&raw_seq[w..], &adap[..12], true)))
            {
                return true;
            }
            if w + 1 >= start
                && (prefix_match_fast_upper(&raw_seq[w + 1..], &adap[1..], true)
                    || (is_ck && prefix_match_fast_upper(&raw_seq[w + 1..], &adap[1..12], true)))
            {
                return true;
            }
            if w + 2 >= start
                && (prefix_match_fast_upper(&raw_seq[w + 2..], &adap[2..], false)
                    || (is_ck && prefix_match_fast_upper(&raw_seq[w + 2..], &adap[2..12], false)))
            {
                return true;
            }
        }
    }
    w >= start
        && hamming12(rolling, KNOWN_4_SH2_12) <= 2
        && prefix_match_fast_upper(&raw_seq[w..], &KNOWN_3P_ADAPTERS[4][2..], false)
}

#[cold]
#[inline(never)]
fn verify_tail_pos(sub: &[u8], detected_custom: Option<&[u8; 12]>) -> bool {
    for &adap in KNOWN_3P_ADAPTERS {
        if prefix_match_fast_upper(sub, adap, true)
            || prefix_match_fast_upper(sub, &adap[1..], true)
            || prefix_match_fast_upper(sub, &adap[2..], false)
        {
            return true;
        }
    }
    if let Some(custom) = detected_custom {
        if prefix_match_fast_upper(sub, custom, true)
            || prefix_match_fast_upper(sub, &custom[1..], true)
            || prefix_match_fast_upper(sub, &custom[2..], false)
        {
            return true;
        }
    }
    false
}

/// Single-pass branchless 24-bit rolling Hamming pre-filter for `verify_raw_3p_adapter_or_polyg_in_read`:
/// mathematically zero false negatives across all `a_shift in 0..=2`, `t_shift in 0..=2`,
/// `back in 0..=8`, short `6..=11 bp` ends, `'N'` bases, custom 12-mers, and 3' poly-G.
/// Requires `raw_seq` to be normalized uppercase `A/C/G/T/N` (guaranteed in `align_paired_reads`).
#[inline]
pub(crate) fn has_exact_3p_adapter_or_polyg(
    raw_seq: &[u8],
    detected_custom: Option<&[u8; 12]>,
) -> bool {
    let n = raw_seq.len();
    let start = MIN_RESCUE_ALIGNED_BP as usize;
    if n < start + (MIN_RESCUE_CLIP_BP as usize) {
        return false;
    }
    if has_3p_polyg_suffix_fast(raw_seq, start) {
        return true;
    }

    // Very short reads (`36..=39 bp`): only `<= 4` candidate positions, check directly.
    let scan_start = start - 2; // 28
    if n < scan_start + 12 {
        for p in start..=(n - (MIN_RESCUE_CLIP_BP as usize)) {
            if verify_tail_pos(&raw_seq[p..], detected_custom) {
                return true;
            }
        }
        return false;
    }

    let custom_known_idx: Option<usize> = detected_custom.and_then(|c| {
        KNOWN_3P_ADAPTERS
            .iter()
            .position(|k| k.len() >= 12 && &k[..12] == c.as_slice())
    });
    let extra_custom: Option<(&[u8; 12], u32)> = match (detected_custom, custom_known_idx) {
        (Some(c), None) => {
            if !c.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')) {
                return true;
            }
            Some((c, pack12_fast(c, 0)))
        }
        _ => None,
    };

    let mut rolling = 0u32;
    for &b in &raw_seq[scan_start..scan_start + 11] {
        rolling = (rolling << 2) | base_2bit_fast(b);
    }

    let k0 = KNOWN_12_SH0[0];
    let k1 = KNOWN_12_SH0[1];
    let k2 = KNOWN_12_SH0[2];
    let k3 = KNOWN_12_SH0[3];
    let k4 = KNOWN_12_SH0[4];
    let k4_2 = KNOWN_4_SH2_12;

    if let Some((custom, kc)) = extra_custom {
        for (off, &b) in raw_seq[scan_start + 11..].iter().enumerate() {
            rolling = ((rolling << 2) | base_2bit_fast(b)) & 0x00FF_FFFF;
            let hit = (hamming12(rolling, k0) <= 3)
                | (hamming12(rolling, k1) <= 3)
                | (hamming12(rolling, k2) <= 3)
                | (hamming12(rolling, k3) <= 3)
                | (hamming12(rolling, k4) <= 3)
                | (hamming12(rolling, k4_2) <= 2)
                | (hamming12(rolling, kc) <= 3);
            if hit {
                let w = scan_start + off;
                if verify_window_known(raw_seq, w, start, rolling, None) {
                    return true;
                }
                if hamming12(rolling, kc) <= 3
                    && ((w >= start && prefix_match_fast_upper(&raw_seq[w..], custom, true))
                        || (w + 1 >= start
                            && prefix_match_fast_upper(&raw_seq[w + 1..], &custom[1..], true))
                        || (w + 2 >= start
                            && prefix_match_fast_upper(&raw_seq[w + 2..], &custom[2..], false)))
                {
                    return true;
                }
            }
        }
    } else {
        for (off, &b) in raw_seq[scan_start + 11..].iter().enumerate() {
            rolling = ((rolling << 2) | base_2bit_fast(b)) & 0x00FF_FFFF;
            let hit = (hamming12(rolling, k0) <= 3)
                | (hamming12(rolling, k1) <= 3)
                | (hamming12(rolling, k2) <= 3)
                | (hamming12(rolling, k3) <= 3)
                | (hamming12(rolling, k4) <= 3)
                | (hamming12(rolling, k4_2) <= 2);
            if hit {
                let w = scan_start + off;
                if verify_window_known(raw_seq, w, start, rolling, custom_known_idx) {
                    return true;
                }
            }
        }
    }

    // Check short 6..=8 bp tails (exact 0-mm match, `a_shift in 0..=1`) and 9..=11 bp tails
    // (`<= 1 mm`, `a_shift in 0..=2`) using `rolling` (already holds `raw_seq[n - 12 .. n]`).
    let custom_tails = extra_custom.map(|(_, c0)| {
        let c = detected_custom.unwrap();
        (c0, pack11_fast_aligned24(c, 1), pack10_fast_aligned24(c, 2))
    });
    for rem in 6..=8usize {
        let p = n - rem;
        if p < start {
            continue;
        }
        let sh = 2 * (12 - rem);
        let tail_bits = (rolling << sh) & 0x00FF_FFFF;
        let mask = (0x00FF_FFFFu32 << sh) & 0x00FF_FFFF;
        let mut hit = false;
        for ai in 0..5 {
            if tail_bits == (KNOWN_12_SH0[ai] & mask) || tail_bits == (KNOWN_12_SH1[ai] & mask) {
                hit = true;
                break;
            }
        }
        if !hit {
            if let Some((c0, c1, _)) = custom_tails {
                if tail_bits == (c0 & mask) || tail_bits == (c1 & mask) {
                    hit = true;
                }
            }
        }
        if hit && verify_tail_pos(&raw_seq[p..], detected_custom) {
            return true;
        }
    }
    for rem in 9..=11usize {
        let p = n - rem;
        if p < start {
            continue;
        }
        let sh = 2 * (12 - rem);
        let tail_bits = (rolling << sh) & 0x00FF_FFFF;
        let mask = (0x00FF_FFFFu32 << sh) & 0x00FF_FFFF;
        let mut hit = false;
        for ai in 0..5 {
            if (hamming12(tail_bits, KNOWN_12_SH0[ai] & mask) <= 1)
                | (hamming12(tail_bits, KNOWN_12_SH1[ai] & mask) <= 1)
                | (hamming12(tail_bits, KNOWN_12_SH2[ai] & mask) <= 1)
            {
                hit = true;
                break;
            }
        }
        if !hit {
            if let Some((c0, c1, c2)) = custom_tails {
                let mask10 = mask & 0x00FF_FFF0;
                if (hamming12(tail_bits, c0 & mask) <= 1)
                    | (hamming12(tail_bits, c1 & mask) <= 1)
                    | (hamming12(tail_bits & mask10, c2 & mask10) <= 1)
                {
                    hit = true;
                }
            }
        }
        if hit && verify_tail_pos(&raw_seq[p..], detected_custom) {
            return true;
        }
    }

    false
}

/// Check whether an inward reverse-complement paired-end alignment (`mate_5p` sense, `mate_3p`
/// antisense) is an exact read-through dovetail pair where both mates align to the same `[start, end]`
/// CSG span (within `<= 2 bp`), have clean raw 5' ends (`<= 2 bp` clip), and both overhang into
/// unaligned raw-3' tails (`>= 6 bp`). Proves read-through even for arbitrary unknown custom adapters!
#[inline]
pub fn is_exact_paired_dovetail(mate_5p: &ReadAlignment, mate_3p: &ReadAlignment) -> bool {
    if mate_5p.segs.is_empty() || mate_3p.segs.is_empty() {
        return false;
    }
    if !mate_5p.read_is_sense || mate_3p.read_is_sense {
        return false;
    }
    if mate_5p.soft_left > 2 || mate_3p.soft_right > 2 {
        return false;
    }
    if mate_5p.soft_right < MIN_RESCUE_CLIP_BP || mate_3p.soft_left < MIN_RESCUE_CLIP_BP {
        return false;
    }
    if mate_5p.segs.len() != mate_3p.segs.len()
        || !mate_5p
            .segs
            .iter()
            .zip(mate_3p.segs.iter())
            .all(|(a, b)| a.node_id == b.node_id)
    {
        return false;
    }
    // In inward RC orientation, accidental greedy X-drop extension into the raw-3' adapter can
    // push `mate_3p.start` leftward (`start_5p - start_3p in -2..=8`) and `mate_5p.end` rightward
    // (`end_5p - end_3p in -2..=8`), while biological starts/ends never undershoot by > 2 bp.
    let left_over =
        (mate_5p.start_offset_in_first_node() as i64) - (mate_3p.start_offset_in_first_node() as i64);
    let right_over =
        (mate_5p.end_offset_in_last_node() as i64) - (mate_3p.end_offset_in_last_node() as i64);
    (-2..=8).contains(&left_over) && (-2..=8).contains(&right_over)
}

/// Check whether a raw read exhibits a 3' poly-G tail (`>= 10 bp`, `>= 85%` `G`, anchored by
/// `>= 6/8` `'G'` at its start) for Wave-0 QC reporting, tolerating trailing low-quality miscalls
/// at the very 3' end of long NovaSeq/NextSeq poly-G runs.
#[inline]
fn read_has_3p_polyg(raw_seq: &[u8]) -> bool {
    let n = raw_seq.len();
    if n < MIN_POLYG_LEN {
        return false;
    }
    // For reads >= 36 bp, require poly-G to start past a plausible biological prefix (>= 20 bp)
    // unless the whole read is short; for shorter reads allow checking from 0.
    let min_start = if n >= (MIN_RESCUE_ALIGNED_BP + MIN_RESCUE_CLIP_BP) as usize {
        20
    } else {
        0
    };
    has_3p_polyg_suffix(raw_seq, min_start, true)
}

/// Check whether a raw read exhibits a known or detected 3' adapter (at position `>= 26` with
/// `>= 10 bp` match <= 1 mm or `>= 12 bp` match <= 2 mm) for Wave-0 QC reporting.
#[inline]
fn read_has_3p_adapter(raw_seq: &[u8], detected_custom: Option<&[u8; 12]>) -> bool {
    let n = raw_seq.len();
    if n < (MIN_RESCUE_ALIGNED_BP + MIN_RESCUE_CLIP_BP) as usize {
        return false;
    }
    let start = 26usize.min(n);
    let region = &raw_seq[start..];
    if let Some(custom) = detected_custom {
        if region_contains_adapter_strict(region, custom) {
            return true;
        }
    }
    for &adap in KNOWN_3P_ADAPTERS {
        if region_contains_adapter_strict(region, adap) {
            return true;
        }
    }
    false
}

/// Exact pigeonhole scan for Wave-0 QC reporting (`>= 10 bp` with `<= 1` mm, or `>= 12 bp` with
/// `<= 2` mm): uses three disjoint 4-mers (`0..4`, `4..8`, `8..12`) so `<= 2` mismatches in 12 bp
/// can never be missed even when split across halves, while rejecting random 6-mer noise.
#[inline]
fn region_contains_adapter_strict(region: &[u8], adapter: &[u8]) -> bool {
    if region.len() < 10 || adapter.len() < 12 {
        return false;
    }
    let a0 = &adapter[0..4];
    let a1 = &adapter[4..8];
    let a2 = &adapter[8..12];
    let len = region.len();
    let check_at = |start_pos: usize| -> bool {
        if start_pos + 10 > len {
            return false;
        }
        let cmp_len = (len - start_pos).min(adapter.len());
        let max_mm = if cmp_len >= 12 { 2 } else { 1 };
        let mut mm = 0usize;
        for i in 0..cmp_len {
            if norm_base(region[start_pos + i]) != adapter[i] {
                mm += 1;
                if mm > max_mm {
                    return false;
                }
            }
        }
        true
    };
    for pos in 0..=len.saturating_sub(4) {
        let b0 = norm_base(region[pos]);
        let b1 = norm_base(region[pos + 1]);
        let b2 = norm_base(region[pos + 2]);
        let b3 = norm_base(region[pos + 3]);
        if b0 == a0[0] && b1 == a0[1] && b2 == a0[2] && b3 == a0[3] && check_at(pos) {
            return true;
        }
        if pos >= 4 && b0 == a1[0] && b1 == a1[1] && b2 == a1[2] && b3 == a1[3] && check_at(pos - 4)
        {
            return true;
        }
        if pos >= 8 && b0 == a2[0] && b1 == a2[1] && b2 == a2[2] && b3 == a2[3] && check_at(pos - 8)
        {
            return true;
        }
    }
    false
}

/// Pack `revcomp(seq[0..16])` into a 32-bit 2-bit integer (returns `None` if any `N`).
#[inline]
fn pack_rc_16mer(seq16: &[u8]) -> Option<u32> {
    if seq16.len() < 16 {
        return None;
    }
    let mut acc = 0u32;
    for i in (0..16).rev() {
        let code = base_2bit(seq16[i])?;
        let rc = code ^ 3; // A(0)<->T(3), C(1)<->G(2)
        acc = (acc << 2) | rc;
    }
    Some(acc)
}

/// Fast zero-allocation read-through dovetail detector for paired-end `(r1, r2)`:
/// If `r1` and `r2` read through a short fragment of length `24 <= F <= min(r1.len(), r2.len()) - 12`,
/// returns `Some((r1_adapter_12mer_code, r2_adapter_12mer_code))` harvested immediately past `F`.
fn detect_pe_dovetail_adapter_12mers(r1: &[u8], r2: &[u8]) -> Option<(Option<u32>, Option<u32>)> {
    let min_len = r1.len().min(r2.len());
    if min_len < 36 {
        return None;
    }
    // Primary anchor: `revcomp(r2[0..16])` (3' end of the biological fragment in `r1`).
    // Fallback when `r2[0..16]` contains an `N` (e.g. cycle-1 `N`): use `revcomp(r2[8..24])`.
    let (r2_seed_off, target) = if let Some(t) = pack_rc_16mer(&r2[..16]) {
        (0usize, t)
    } else if min_len >= 40 {
        (8usize, pack_rc_16mer(&r2[8..24])?)
    } else {
        return None;
    };
    let max_f = min_len - 12; // guarantees >= 12 bp adapter overhang on both R1 and R2
    let scan_end = max_f.saturating_sub(r2_seed_off);
    let mut rolling = 0u32;
    let mut valid_run = 0usize;
    for (idx, &b) in r1[..scan_end].iter().enumerate() {
        if let Some(code) = base_2bit(b) {
            rolling = (rolling << 2) | code;
            valid_run += 1;
            if valid_run >= 16 && rolling == target {
                let f = idx + 1 + r2_seed_off;
                if f >= 24 && f <= max_f {
                    let max_mm = f / 10;
                    let mut mm = 0usize;
                    let mut ok = true;
                    // Verify `r1[0..f]` vs `revcomp(r2[0..f])` (skipping the already-matched 16 bp).
                    let matched_start = f - 16 - r2_seed_off;
                    let matched_end = f - r2_seed_off;
                    for j in 0..f {
                        if j >= matched_start && j < matched_end {
                            continue;
                        }
                        if norm_base(r1[j]) != comp_base(r2[f - 1 - j]) {
                            mm += 1;
                            if mm > max_mm {
                                ok = false;
                                break;
                            }
                        }
                    }
                    if ok {
                        let c1 = pack_non_homopolymer_12mer(&r1[f..f + 12]);
                        let c2 = pack_non_homopolymer_12mer(&r2[f..f + 12]);
                        if c1.is_some() || c2.is_some() {
                            return Some((c1, c2));
                        }
                    }
                }
            }
        } else {
            valid_run = 0;
        }
    }
    None
}

/// Deterministic Wave-0 adapter & poly-G probe for paired-end FASTQ chunks.
/// Inspects up to `max_probe_reads` pairs in deterministic wave order (parallelized across chunks
/// with order-invariant count reduction, giving bit-identical results across `-t 1` vs `-t N`).
pub fn probe_wave0_adapters_pe(
    wave: &[(FastqChunk, FastqChunk)],
    pair_is_rc: bool,
    max_probe_reads: usize,
) -> AdapterProfile {
    let mut budgets: Vec<usize> = Vec::with_capacity(wave.len());
    let mut rem = max_probe_reads;
    for (c1, _) in wave {
        let take = c1.len().min(rem);
        budgets.push(take);
        rem -= take;
    }

    // Pass 1: harvest custom R1/R2 adapter 12-mers from read-through PE dovetails (when pair_is_rc)
    //         and count poly-G tails.
    struct ChunkProbe {
        n_reads: u64,
        n_polyg: u64,
        r1_kmers: FxHashMap<u32, u64>,
        r2_kmers: FxHashMap<u32, u64>,
    }

    let partials: Vec<ChunkProbe> = wave
        .par_iter()
        .zip(budgets.par_iter())
        .map(|((c1, c2), &take)| {
            let mut n_polyg = 0u64;
            let mut r1_kmers: FxHashMap<u32, u64> = FxHashMap::default();
            let mut r2_kmers: FxHashMap<u32, u64> = FxHashMap::default();
            for i in 0..take {
                let s1 = c1.seq(i);
                let s2 = c2.seq(i);
                if read_has_3p_polyg(s1) || read_has_3p_polyg(s2) {
                    n_polyg += 1;
                }
                if pair_is_rc {
                    if let Some((k1, k2)) = detect_pe_dovetail_adapter_12mers(s1, s2) {
                        if let Some(code1) = k1 {
                            *r1_kmers.entry(code1).or_insert(0) += 1;
                        }
                        if let Some(code2) = k2 {
                            *r2_kmers.entry(code2).or_insert(0) += 1;
                        }
                    }
                }
            }
            ChunkProbe {
                n_reads: take as u64,
                n_polyg,
                r1_kmers,
                r2_kmers,
            }
        })
        .collect();

    let mut probe_reads = 0u64;
    let mut probe_polyg_reads = 0u64;
    let mut r1_kmers: FxHashMap<u32, u64> = FxHashMap::default();
    let mut r2_kmers: FxHashMap<u32, u64> = FxHashMap::default();
    for p in partials {
        probe_reads += p.n_reads;
        probe_polyg_reads += p.n_polyg;
        for (k, v) in p.r1_kmers {
            *r1_kmers.entry(k).or_insert(0) += v;
        }
        for (k, v) in p.r2_kmers {
            *r2_kmers.entry(k).or_insert(0) += v;
        }
    }

    let detected_r1 = select_consensus_12mer(&r1_kmers, probe_reads);
    let detected_r2 = select_consensus_12mer(&r2_kmers, probe_reads);

    // Pass 2: count reads carrying any known OR newly detected R1/R2 3' adapter.
    let adap_counts: Vec<u64> = wave
        .par_iter()
        .zip(budgets.par_iter())
        .map(|((c1, c2), &take)| {
            let mut n_adap = 0u64;
            for i in 0..take {
                if read_has_3p_adapter(c1.seq(i), detected_r1.as_ref())
                    || read_has_3p_adapter(c2.seq(i), detected_r2.as_ref())
                {
                    n_adap += 1;
                }
            }
            n_adap
        })
        .collect();
    let probe_adapter_reads: u64 = adap_counts.into_iter().sum();

    AdapterProfile {
        detected_r1,
        detected_r2,
        probe_reads,
        probe_adapter_reads,
        probe_polyg_reads,
    }
}

/// Deterministic Wave-0 adapter & poly-G probe for single-end FASTQ chunks.
/// Optionally accepts a custom 12-mer already learned from soft-clipped alignments.
pub fn probe_wave0_adapters_se(
    wave: &[FastqChunk],
    detected_r1: Option<[u8; 12]>,
    max_probe_reads: usize,
) -> AdapterProfile {
    let mut budgets: Vec<usize> = Vec::with_capacity(wave.len());
    let mut rem = max_probe_reads;
    for c in wave {
        let take = c.len().min(rem);
        budgets.push(take);
        rem -= take;
    }

    let counts: Vec<(u64, u64, u64)> = wave
        .par_iter()
        .zip(budgets.par_iter())
        .map(|(c, &take)| {
            let mut n_adap = 0u64;
            let mut n_polyg = 0u64;
            for i in 0..take {
                let s = c.seq(i);
                if read_has_3p_adapter(s, detected_r1.as_ref()) {
                    n_adap += 1;
                }
                if read_has_3p_polyg(s) {
                    n_polyg += 1;
                }
            }
            (take as u64, n_adap, n_polyg)
        })
        .collect();

    let (mut probe_reads, mut probe_adapter_reads, mut probe_polyg_reads) = (0, 0, 0);
    for (r, a, g) in counts {
        probe_reads += r;
        probe_adapter_reads += a;
        probe_polyg_reads += g;
    }

    AdapterProfile {
        detected_r1,
        detected_r2: None,
        probe_reads,
        probe_adapter_reads,
        probe_polyg_reads,
    }
}

/// Slice-based equivalent of [`probe_wave0_adapters_pe`] for callers holding buffered in-memory
/// read pairs (e.g. single-pass `sracha` stdin pipes without reopening inputs).
pub fn probe_wave0_adapters_pe_slices(
    pairs: &[(&[u8], &[u8])],
    pair_is_rc: bool,
    max_probe_reads: usize,
) -> AdapterProfile {
    let slice = &pairs[..pairs.len().min(max_probe_reads)];
    struct ChunkProbe {
        n_reads: u64,
        n_polyg: u64,
        r1_kmers: FxHashMap<u32, u64>,
        r2_kmers: FxHashMap<u32, u64>,
    }
    let partials: Vec<ChunkProbe> = slice
        .par_chunks(1024)
        .map(|chunk| {
            let mut n_polyg = 0u64;
            let mut r1_kmers: FxHashMap<u32, u64> = FxHashMap::default();
            let mut r2_kmers: FxHashMap<u32, u64> = FxHashMap::default();
            for &(s1, s2) in chunk {
                if read_has_3p_polyg(s1) || read_has_3p_polyg(s2) {
                    n_polyg += 1;
                }
                if pair_is_rc {
                    if let Some((k1, k2)) = detect_pe_dovetail_adapter_12mers(s1, s2) {
                        if let Some(code1) = k1 {
                            *r1_kmers.entry(code1).or_insert(0) += 1;
                        }
                        if let Some(code2) = k2 {
                            *r2_kmers.entry(code2).or_insert(0) += 1;
                        }
                    }
                }
            }
            ChunkProbe {
                n_reads: chunk.len() as u64,
                n_polyg,
                r1_kmers,
                r2_kmers,
            }
        })
        .collect();

    let mut probe_reads = 0u64;
    let mut probe_polyg_reads = 0u64;
    let mut r1_kmers: FxHashMap<u32, u64> = FxHashMap::default();
    let mut r2_kmers: FxHashMap<u32, u64> = FxHashMap::default();
    for p in partials {
        probe_reads += p.n_reads;
        probe_polyg_reads += p.n_polyg;
        for (k, v) in p.r1_kmers {
            *r1_kmers.entry(k).or_insert(0) += v;
        }
        for (k, v) in p.r2_kmers {
            *r2_kmers.entry(k).or_insert(0) += v;
        }
    }

    let detected_r1 = select_consensus_12mer(&r1_kmers, probe_reads);
    let detected_r2 = select_consensus_12mer(&r2_kmers, probe_reads);

    let probe_adapter_reads: u64 = slice
        .par_chunks(1024)
        .map(|chunk| {
            let mut n_adap = 0u64;
            for &(s1, s2) in chunk {
                if read_has_3p_adapter(s1, detected_r1.as_ref())
                    || read_has_3p_adapter(s2, detected_r2.as_ref())
                {
                    n_adap += 1;
                }
            }
            n_adap
        })
        .sum();

    AdapterProfile {
        detected_r1,
        detected_r2,
        probe_reads,
        probe_adapter_reads,
        probe_polyg_reads,
    }
}

/// Slice-based equivalent of [`probe_wave0_adapters_se`] for callers holding buffered in-memory
/// single-end read slices.
pub fn probe_wave0_adapters_se_slices(
    seqs: &[&[u8]],
    detected_r1: Option<[u8; 12]>,
    max_probe_reads: usize,
) -> AdapterProfile {
    let slice = &seqs[..seqs.len().min(max_probe_reads)];
    let counts: Vec<(u64, u64, u64)> = slice
        .par_chunks(1024)
        .map(|chunk| {
            let mut n_adap = 0u64;
            let mut n_polyg = 0u64;
            for &s in chunk {
                if read_has_3p_adapter(s, detected_r1.as_ref()) {
                    n_adap += 1;
                }
                if read_has_3p_polyg(s) {
                    n_polyg += 1;
                }
            }
            (chunk.len() as u64, n_adap, n_polyg)
        })
        .collect();

    let (mut probe_reads, mut probe_adapter_reads, mut probe_polyg_reads) = (0, 0, 0);
    for (r, a, g) in counts {
        probe_reads += r;
        probe_adapter_reads += a;
        probe_polyg_reads += g;
    }

    AdapterProfile {
        detected_r1,
        detected_r2: None,
        probe_reads,
        probe_adapter_reads,
        probe_polyg_reads,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::AlignedNodeSeg;
    use smallvec::smallvec;

    fn rc(s: &[u8]) -> Vec<u8> {
        s.iter().rev().map(|&b| comp_base(b)).collect()
    }

    #[test]
    fn test_known_adapters_exact_slip_and_mismatches() {
        // Exact TruSeq, Nextera, Small RNA, BGI R1/R2
        assert_eq!(
            verify_raw_3p_adapter_or_polyg(b"AGATCGGAAGAGCACACGTCTGAACTCCAG", None),
            Some(TailKind::Adapter)
        );
        assert_eq!(
            verify_raw_3p_adapter_or_polyg(b"CTGTCTCTTATACACATCTCCGAGCCCACG", None),
            Some(TailKind::Adapter)
        );
        assert_eq!(
            verify_raw_3p_adapter_or_polyg(b"TGGAATTCTCGGGTGCCAAGG", None),
            Some(TailKind::Adapter)
        );
        assert_eq!(
            verify_raw_3p_adapter_or_polyg(b"AAGTCGGAGGCCAAGCGGTCTTAGGAAGAC", None),
            Some(TailKind::Adapter)
        );
        assert_eq!(
            verify_raw_3p_adapter_or_polyg(b"AAGTCGGATCGTAGCCATGTCGTTCTGTGA", None),
            Some(TailKind::Adapter)
        );

        // 1–2 bp slip into tail (e.g. dA-tailing 'A' before TruSeq)
        assert_eq!(
            verify_raw_3p_adapter_or_polyg(b"AAGATCGGAAGAGCACACGTCT", None),
            Some(TailKind::Adapter)
        );
        // 1–2 bp slip into adapter (first 2 bases "AG" accidentally matched exon)
        assert_eq!(
            verify_raw_3p_adapter_or_polyg(b"ATCGGAAGAGCACACGTCT", None),
            Some(TailKind::Adapter)
        );

        // 2 mismatches across 13 bp TruSeq
        assert_eq!(
            verify_raw_3p_adapter_or_polyg(b"AGATCGTTAGAGCACACGTCT", None),
            Some(TailKind::Adapter)
        );
        // 3 mismatches across 13 bp -> rejected
        assert_eq!(
            verify_raw_3p_adapter_or_polyg(b"AGATCGTTAGTTCACACGTCT", None),
            None
        );

        // Short 6 bp end-of-read exact adapter match
        assert_eq!(
            verify_raw_3p_adapter_or_polyg(b"AGATCG", None),
            Some(TailKind::Adapter)
        );
        // Short 5 bp -> below MIN_RESCUE_CLIP_BP
        assert_eq!(verify_raw_3p_adapter_or_polyg(b"AGATC", None), None);

        // Adapter followed by NovaSeq poly-G tail
        assert_eq!(
            verify_raw_3p_adapter_or_polyg(
                b"AGATCGGAAGAGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG",
                None
            ),
            Some(TailKind::Adapter)
        );
    }

    #[test]
    fn test_polyg_tail_and_negative_controls() {
        // Pure 10 bp poly-G
        assert_eq!(
            verify_raw_3p_adapter_or_polyg(b"GGGGGGGGGG", None),
            Some(TailKind::PolyG)
        );
        // 20 bp with 18/20 G (90%) and 7/8 G at head
        assert_eq!(
            verify_raw_3p_adapter_or_polyg(b"GGGAGGGGGGGGGGGGGAGG", None),
            Some(TailKind::PolyG)
        );
        // Only 9 bp G -> too short
        assert_eq!(verify_raw_3p_adapter_or_polyg(b"GGGGGGGGG", None), None);
        // Real G-rich coding sequence (~60% G) -> NOT poly-G!
        assert_eq!(
            verify_raw_3p_adapter_or_polyg(b"GGAGGCGGTGGCGCCGGCGGAGGC", None),
            None
        );
        // Poly-A tail -> NOT adapter or poly-G!
        assert_eq!(
            verify_raw_3p_adapter_or_polyg(b"AAAAAAAAAAAAAAAAAAAAAAAA", None),
            None
        );
        // Biological sequence followed by poly-G 10 bp later -> head_g < 6 -> rejected
        assert_eq!(
            verify_raw_3p_adapter_or_polyg(b"ACGTACGTACGGGGGGGGGGGGGGGGGGGG", None),
            None
        );
    }

    #[test]
    fn test_oriented_adapter_and_polyg_verification_both_strands() {
        let exon = b"ACGTACGTACGTACGTACGTACGTACGTACGT";
        let adap = b"AGATCGGAAGAGCACACGTCT";
        let mut raw_adap = exon.to_vec();
        raw_adap.extend_from_slice(adap);
        let rc_adap = rc(&raw_adap);

        // Sense: right clip is raw 3'
        assert_eq!(
            verify_oriented_3p_adapter_or_polyg(&raw_adap, true, 0, adap.len() as u32, None),
            Some(TailKind::Adapter)
        );
        // Antisense: left clip is raw 3'
        assert_eq!(
            verify_oriented_3p_adapter_or_polyg(&rc_adap, false, adap.len() as u32, 0, None),
            Some(TailKind::Adapter)
        );

        let polyg = b"GGGGGGGGGGGGGGGG";
        let mut raw_pg = exon.to_vec();
        raw_pg.extend_from_slice(polyg);
        let rc_pg = rc(&raw_pg);
        assert_eq!(
            verify_oriented_3p_adapter_or_polyg(&raw_pg, true, 0, polyg.len() as u32, None),
            Some(TailKind::PolyG)
        );
        assert_eq!(
            verify_oriented_3p_adapter_or_polyg(&rc_pg, false, polyg.len() as u32, 0, None),
            Some(TailKind::PolyG)
        );
    }

    #[test]
    fn test_wave0_pe_dovetail_custom_adapter_consensus_and_homopolymer_guard() {
        let custom_r1 = b"GCTACGTAGTCGAACTGACTGA";
        let custom_r2 = b"TGCATGCATTAGCCGTTACGTA";
        let mut c1 = FastqChunk::with_capacity(128, false);
        let mut c2 = FastqChunk::with_capacity(128, false);
        let push_seq = |chunk: &mut FastqChunk, seq: &[u8]| {
            chunk.seqs.extend_from_slice(seq);
            chunk.seq_offsets.push(chunk.seqs.len() as u32);
        };

        // 20 short-insert (50 bp) dovetail pairs carrying custom unknown R1/R2 adapters
        for i in 0..20usize {
            let mut frag = Vec::with_capacity(50);
            let mut x = (i as u64).wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            for _ in 0..50 {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1);
                frag.push(b"ACGT"[((x >> 32) & 3) as usize]);
            }
            let mut r1 = frag.clone();
            r1.extend_from_slice(custom_r1);
            let mut r2 = rc(&frag);
            r2.extend_from_slice(custom_r2);
            push_seq(&mut c1, &r1);
            push_seq(&mut c2, &r2);
        }
        // Plus 80 clean non-dovetail pairs
        for i in 20..100usize {
            let mut r1 = Vec::with_capacity(72);
            let mut r2 = Vec::with_capacity(72);
            let mut x = (i as u64).wrapping_mul(2862933555777941757).wrapping_add(3037000493);
            for _ in 0..72 {
                x = x.wrapping_mul(2862933555777941757).wrapping_add(1);
                r1.push(b"ACGT"[((x >> 32) & 3) as usize]);
                x = x.wrapping_mul(2862933555777941757).wrapping_add(1);
                r2.push(b"ACGT"[((x >> 32) & 3) as usize]);
            }
            push_seq(&mut c1, &r1);
            push_seq(&mut c2, &r2);
        }

        let prof = probe_wave0_adapters_pe(&[(c1, c2)], true, MAX_WAVE0_ADAPTER_PROBE);
        assert_eq!(prof.probe_reads, 100);
        assert_eq!(prof.detected_r1, Some(*b"GCTACGTAGTCG"));
        assert_eq!(prof.detected_r2, Some(*b"TGCATGCATTAG"));
        assert_eq!(prof.probe_adapter_reads, 20);
        assert_eq!(prof.probe_polyg_reads, 0);

        // Guard: homopolymers must never be promoted to detected_r1/r2
        assert_eq!(pack_non_homopolymer_12mer(b"AAAAAAAAAAAA"), None);
        assert_eq!(pack_non_homopolymer_12mer(b"GGGGGGGGGGAG"), None);
    }

    #[test]
    fn test_exact_paired_dovetail_span_proof() {
        let m5 = ReadAlignment {
            gene_id: 0,
            read_is_sense: true,
            soft_left: 0,
            soft_right: 80,
            score: 140,
            segs: smallvec![AlignedNodeSeg {
                node_id: 1,
                node_offset: 20,
                ref_len: 70,
                read_len: 70,
                matches: 70,
                mismatches: 0,
                indels: 0,
            }],
            has_circ: false,
            adapter_rescued: false,
        };
        let mut m3 = ReadAlignment {
            gene_id: 0,
            read_is_sense: false,
            soft_left: 79,
            soft_right: 1,
            score: 140,
            segs: smallvec![AlignedNodeSeg {
                node_id: 1,
                node_offset: 19, // 1 bp accidental adapter match on exon
                ref_len: 71,
                read_len: 71,
                matches: 71,
                mismatches: 0,
                indels: 0,
            }],
            has_circ: false,
            adapter_rescued: false,
        };
        assert!(is_exact_paired_dovetail(&m5, &m3));
        // Shifting mate_3p start leftward by 5 bp (greedy X-drop adapter extension) stays valid
        m3.segs[0].node_offset = 15;
        m3.segs[0].ref_len = 75;
        assert!(is_exact_paired_dovetail(&m5, &m3));
        // Shifting mate_3p start leftward by 10 bp (> 8 bp overshoot) breaks dovetail proof
        m3.segs[0].node_offset = 10;
        m3.segs[0].ref_len = 80;
        assert!(!is_exact_paired_dovetail(&m5, &m3));
        // Wrong-direction undershoot (mate_3p starts 4 bp to the right of mate_5p) breaks dovetail proof
        m3.segs[0].node_offset = 24;
        m3.segs[0].ref_len = 66;
        assert!(!is_exact_paired_dovetail(&m5, &m3));

        // Greedy 5 bp X-drop extension into TruSeq adapter is caught by `verify_raw_3p_adapter_or_polyg_in_read`
        let mut greedy = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGT".to_vec(); // 36 bp core
        greedy.extend_from_slice(b"AGATCGGAAGAGCACACGTCTGAACTCCAG"); // 30 bp TruSeq
        // Simulate X-drop greedily consuming first 5 bp of TruSeq -> remaining clip = 25 bp
        assert_eq!(
            verify_raw_3p_adapter_or_polyg_in_read(&greedy, 25, None),
            Some(TailKind::Adapter)
        );
    }

    #[test]
    fn test_audit_regressions_polyg_trailing_miscalls_symmetry_dovetail_path_and_split_2mm() {
        // H1: NovaSeq poly-G tail with 3 trailing non-G low-quality miscalls ("TCA") at very 3' end
        let mut pg_miscall = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT".to_vec(); // 40 bp exon
        pg_miscall.extend_from_slice(&[b'G'; 47]);
        pg_miscall.extend_from_slice(b"TCA"); // last 10 bp only has 7 G's!
        assert!(
            has_plausible_3p_adapter_or_polyg(&pg_miscall, None),
            "H1: SE pre-filter must NOT miss poly-G tails with 3 trailing non-G miscalls"
        );
        assert!(
            read_has_3p_polyg(&pg_miscall),
            "H1: Wave-0 QC PolyG_Pct must detect poly-G tails with trailing non-G miscalls"
        );
        assert_eq!(
            verify_raw_3p_adapter_or_polyg_in_read(&pg_miscall, 50, None),
            Some(TailKind::PolyG)
        );

        // H2: Sense vs antisense symmetry in `verify_oriented_3p_adapter_or_polyg` for 20-bp discover
        //     anchor + 4-bp greedy extension into TruSeq adapter or poly-G tail
        let mut disc_adap = b"ACGTACGTACGTACGTACGT".to_vec(); // 20 bp anchor (< 30!)
        disc_adap.extend_from_slice(b"AGATCGGAAGAGCACACGTCTGAAC"); // 25 bp TruSeq
        let disc_adap_rc = rc(&disc_adap);
        // Greedy 4-bp extension -> remaining clip = 21 bp, aligned = 24 bp
        assert_eq!(
            verify_oriented_3p_adapter_or_polyg(&disc_adap, true, 0, 21, None),
            Some(TailKind::Adapter),
            "H2: sense 20-bp discover anchor must backtrack 4 bp into TruSeq"
        );
        assert_eq!(
            verify_oriented_3p_adapter_or_polyg(&disc_adap_rc, false, 21, 0, None),
            Some(TailKind::Adapter),
            "H2: antisense 20-bp discover anchor must backtrack 4 bp into TruSeq"
        );
        let mut disc_pg = b"ACGTACGTACGTACGTACGT".to_vec(); // 20 bp anchor
        disc_pg.extend_from_slice(b"GGGGGGGGGG"); // 10 bp poly-G
        let disc_pg_rc = rc(&disc_pg);
        // Greedy 3-bp extension -> remaining clip = 7 bp (< 10), full poly-G = 10 bp after 3 bp backtrack
        assert_eq!(
            verify_oriented_3p_adapter_or_polyg(&disc_pg, true, 0, 7, None),
            Some(TailKind::PolyG),
            "H2: sense 20-bp anchor must backtrack into poly-G"
        );
        assert_eq!(
            verify_oriented_3p_adapter_or_polyg(&disc_pg_rc, false, 7, 0, None),
            Some(TailKind::PolyG),
            "H2: antisense 20-bp anchor must symmetrically backtrack into poly-G"
        );

        // H4: `is_exact_paired_dovetail` must reject mates with identical first/last nodes but
        //     contradictory internal splice paths (e.g. [0, 2] vs [0, 1, 2])
        let seg_of = |nid: u16, off: u32, len: u32| AlignedNodeSeg {
            node_id: nid,
            node_offset: off,
            ref_len: len,
            read_len: len,
            matches: len,
            mismatches: 0,
            indels: 0,
        };
        let m5_skip = ReadAlignment {
            gene_id: 0,
            read_is_sense: true,
            soft_left: 0,
            soft_right: 60,
            score: 120,
            segs: smallvec![seg_of(0, 20, 30), seg_of(2, 0, 30)],
            has_circ: false,
            adapter_rescued: false,
        };
        let m3_inc = ReadAlignment {
            gene_id: 0,
            read_is_sense: false,
            soft_left: 60,
            soft_right: 0,
            score: 140,
            segs: smallvec![seg_of(0, 20, 30), seg_of(1, 0, 10), seg_of(2, 0, 30)],
            has_circ: false,
            adapter_rescued: false,
        };
        assert!(
            !is_exact_paired_dovetail(&m5_skip, &m3_inc),
            "H4: contradictory internal exon paths [0,2] vs [0,1,2] must NOT pass exact dovetail proof"
        );

        // M4: 2 mismatches split across [0..5] and [5..10] of TruSeq (pos 2 & pos 6 mutated -> 4-mer 8..12 exact!)
        // TruSeq:  A G A T C G G A A G A G C
        // Mutated: A G C T C G T A A G A G C (pos 2 A->C, pos 6 G->T)
        let mut split_2mm = b"ACGTACGTACGTACGTACGTACGTACGTACGT".to_vec(); // 32 bp
        split_2mm.extend_from_slice(b"AGCTCGTAAGAGCACACGTCTGAAC");
        assert!(
            read_has_3p_adapter(&split_2mm, None),
            "M4: Wave-0 Adapter_Pct must detect 2-mm 12-mer split across halves via 4-mer pigeonhole"
        );

        // M5: PE dovetail consensus still succeeds even when R2 cycle-1 base is 'N'
        let frag = b"GCTAGCTAGCTGATCGATCGATCGATCGATCGATCGATCGATCGATCGAT"; // 50 bp
        let mut r1 = frag.to_vec();
        r1.extend_from_slice(b"CATGCTAGCTAGAAAA");
        let mut r2 = rc(frag);
        r2[0] = b'N'; // cycle-1 N in R2
        r2.extend_from_slice(b"TGCATGCATTAGCCCC");
        let det = detect_pe_dovetail_adapter_12mers(&r1, &r2);
        assert_eq!(
            det,
            Some((
                pack_non_homopolymer_12mer(b"CATGCTAGCTAG"),
                pack_non_homopolymer_12mer(b"TGCATGCATTAG"),
            )),
            "M5: PE dovetail detector should recover via r2[8..24] fallback when r2[0..16] has N"
        );
    }
}
