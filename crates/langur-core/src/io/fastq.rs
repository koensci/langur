//! Streaming FASTQ reader backed by in-process `flate2` (`zlib-ng`) + `needletail`,
//! delivering recycled flat-buffer read batches via SIMD `memchr` in-slice 4-line block
//! scanning for deterministic `rayon` waves.

use crate::error::{LangurError, Result};
use flate2::bufread::MultiGzDecoder;
use memchr::memchr;
use needletail::{parse_fastx_reader, FastxReader};
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::Path;

/// Single-layer 2 MB streaming buffer size (eliminates redundant inner BufReader copies
/// and amortizes `fill_buf`/`consume` over ~4,000 FASTQ records per refill).
const STREAM_BUF_BYTES: usize = 2 * 1024 * 1024;

/// Compact owned FASTQ record inside a batch.
#[derive(Clone, Debug)]
pub struct FastqRec {
    pub id: Vec<u8>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
}

/// Flat-buffer chunk of FASTQ reads eliminating per-read `Vec<u8>` heap allocations
/// (2 heap allocations per chunk instead of `N` allocations; `ids`/`quals` stay empty unless `--sam`).
#[derive(Clone, Debug)]
pub struct FastqChunk {
    pub seqs: Vec<u8>,
    pub seq_offsets: Vec<u32>,
    pub ids: Vec<u8>,
    pub id_offsets: Vec<u32>,
    pub quals: Vec<u8>,
    pub qual_offsets: Vec<u32>,
}

impl FastqChunk {
    pub fn with_capacity(max_records: usize, keep_id_qual: bool) -> Self {
        let mut seq_offsets = Vec::with_capacity(max_records + 1);
        seq_offsets.push(0);
        let (ids, id_offsets, quals, qual_offsets) = if keep_id_qual {
            let mut io = Vec::with_capacity(max_records + 1);
            io.push(0);
            let mut qo = Vec::with_capacity(max_records + 1);
            qo.push(0);
            (
                Vec::with_capacity(max_records * 32),
                io,
                Vec::with_capacity(max_records * 104),
                qo,
            )
        } else {
            (Vec::new(), Vec::new(), Vec::new(), Vec::new())
        };
        Self {
            seqs: Vec::with_capacity(max_records * 160),
            seq_offsets,
            ids,
            id_offsets,
            quals,
            qual_offsets,
        }
    }

    /// Reset lengths to empty while preserving all heap capacities for zero-page-fault reuse.
    #[inline]
    pub fn clear_for_reuse(&mut self, keep_id_qual: bool) {
        self.seqs.clear();
        self.seq_offsets.clear();
        self.seq_offsets.push(0);
        self.ids.clear();
        self.id_offsets.clear();
        self.quals.clear();
        self.qual_offsets.clear();
        if keep_id_qual {
            self.id_offsets.push(0);
            self.qual_offsets.push(0);
        }
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.seq_offsets.len().saturating_sub(1)
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[inline]
    pub fn seq(&self, idx: usize) -> &[u8] {
        let s = self.seq_offsets[idx] as usize;
        let e = self.seq_offsets[idx + 1] as usize;
        &self.seqs[s..e]
    }

    #[inline]
    pub fn id(&self, idx: usize) -> &[u8] {
        if self.id_offsets.len() <= idx + 1 {
            return &[];
        }
        let s = self.id_offsets[idx] as usize;
        let e = self.id_offsets[idx + 1] as usize;
        &self.ids[s..e]
    }

    #[inline]
    pub fn qual(&self, idx: usize) -> &[u8] {
        if self.qual_offsets.len() <= idx + 1 {
            return &[];
        }
        let s = self.qual_offsets[idx] as usize;
        let e = self.qual_offsets[idx + 1] as usize;
        &self.quals[s..e]
    }
}

fn open_raw_stream(path: &Path, force_gz: bool) -> Result<BufReader<Box<dyn Read + Send>>> {
    if path == Path::new("-") {
        let mut stdin = io::stdin();
        let mut magic = [0u8; 2];
        let mut n = 0usize;
        while n < magic.len() {
            match stdin.read(&mut magic[n..]) {
                Ok(0) => break,
                Ok(r) => n += r,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e.into()),
            }
        }
        let is_gz = force_gz || (n == 2 && magic == [0x1F, 0x8B]);
        let chained = io::Cursor::new(magic[..n].to_vec()).chain(stdin);
        return if is_gz {
            let dec = MultiGzDecoder::new(BufReader::with_capacity(512 * 1024, chained));
            Ok(BufReader::with_capacity(STREAM_BUF_BYTES, Box::new(dec)))
        } else {
            Ok(BufReader::with_capacity(STREAM_BUF_BYTES, Box::new(chained)))
        };
    }

    let mut f = File::open(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut magic = [0u8; 2];
    let mut n = 0usize;
    while n < magic.len() {
        match f.read(&mut magic[n..]) {
            Ok(0) => break,
            Ok(r) => n += r,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e.into()),
        }
    }
    let seekable = f.seek(SeekFrom::Start(0)).is_ok();

    let is_gz = force_gz || (n == 2 && magic == [0x1F, 0x8B]);

    if is_gz {
        if seekable {
            // Direct in-process `flate2::bufread::MultiGzDecoder` (`zlib-ng`) over a 512 KB
            // `BufReader` avoids double-buffering and Unix pipe/subprocess overhead.
            let dec = MultiGzDecoder::new(BufReader::with_capacity(512 * 1024, f));
            return Ok(BufReader::with_capacity(STREAM_BUF_BYTES, Box::new(dec)));
        }

        // Non-seekable stream (FIFO / process substitution `<(...)`): replay peeked magic bytes
        let chained = io::Cursor::new(magic[..n].to_vec()).chain(f);
        let dec = MultiGzDecoder::new(BufReader::with_capacity(512 * 1024, chained));
        Ok(BufReader::with_capacity(STREAM_BUF_BYTES, Box::new(dec)))
    } else if seekable {
        Ok(BufReader::with_capacity(STREAM_BUF_BYTES, Box::new(f)))
    } else {
        let chained = io::Cursor::new(magic[..n].to_vec()).chain(f);
        Ok(BufReader::with_capacity(STREAM_BUF_BYTES, Box::new(chained)))
    }
}

#[inline]
fn strip_cr(slice: &[u8]) -> &[u8] {
    if slice.last() == Some(&b'\r') {
        &slice[..slice.len() - 1]
    } else {
        slice
    }
}

/// Zero-copy 4-line FASTQ block scanner directly over a 2 MB `BufReader` using SIMD `memchr`
/// to parse ~4,000 records per buffer refill without per-read `BufReader` calls.
struct FastFastqReader {
    buf: BufReader<Box<dyn Read + Send>>,
}

impl FastFastqReader {
    /// Consume one line, returning `(trimmed_len, first_byte)` without copying bytes anywhere.
    #[inline]
    fn skip_line(&mut self) -> Result<Option<(usize, u8)>> {
        let mut total = 0usize;
        let mut first = 0u8;
        let mut saw_any = false;
        let mut last_was_cr = false;
        loop {
            let avail = self.buf.fill_buf()?;
            if avail.is_empty() {
                if !saw_any {
                    return Ok(None);
                }
                if last_was_cr {
                    total = total.saturating_sub(1);
                }
                return Ok(Some((total, first)));
            }
            if !saw_any {
                first = avail[0];
                saw_any = true;
            }
            if let Some(pos) = memchr(b'\n', avail) {
                let mut line_len = pos;
                if line_len > 0 && avail[line_len - 1] == b'\r' {
                    line_len -= 1;
                } else if line_len == 0 && last_was_cr {
                    total = total.saturating_sub(1);
                }
                total += line_len;
                self.buf.consume(pos + 1);
                return Ok(Some((total, first)));
            }
            let len = avail.len();
            last_was_cr = avail[len - 1] == b'\r';
            total += len;
            self.buf.consume(len);
        }
    }

    /// Append one line (stripped of `\r\n`) directly into `dst`, returning `Some(len_appended)` or `None` on EOF.
    #[inline]
    fn append_line(&mut self, dst: &mut Vec<u8>) -> Result<Option<usize>> {
        let start_len = dst.len();
        let mut saw_any = false;
        loop {
            let avail = self.buf.fill_buf()?;
            if avail.is_empty() {
                if !saw_any {
                    return Ok(None);
                }
                if dst.len() > start_len && dst[dst.len() - 1] == b'\r' {
                    dst.pop();
                }
                return Ok(Some(dst.len() - start_len));
            }
            saw_any = true;
            if let Some(pos) = memchr(b'\n', avail) {
                let slice = &avail[..pos];
                dst.extend_from_slice(slice);
                if dst.len() > start_len && dst[dst.len() - 1] == b'\r' {
                    dst.pop();
                }
                self.buf.consume(pos + 1);
                return Ok(Some(dst.len() - start_len));
            }
            dst.extend_from_slice(avail);
            let len = avail.len();
            self.buf.consume(len);
        }
    }

    /// Cross-buffer fallback for a single FASTQ record straddling a 2 MB `BufReader` boundary or EOF.
    /// Returns `Ok(true)` if a record was appended, `Ok(false)` on clean EOF.
    fn read_one_record_slow(&mut self, chunk: &mut FastqChunk, keep_id_qual: bool) -> Result<bool> {
        // Line 1: @header (skip any trailing/inter-record blank lines cleanly)
        if keep_id_qual {
            let id_start = chunk.ids.len();
            let id_len = loop {
                let Some(l) = self.append_line(&mut chunk.ids)? else {
                    return Ok(false);
                };
                if l > 0 {
                    break l;
                }
            };
            if id_len == 0 || chunk.ids[id_start] != b'@' {
                return Err(LangurError::Fasta(
                    "FASTQ parse error: expected '@' header line".into(),
                ));
            }
            // Remove leading '@' and keep up to first whitespace (matching needletail `rec.id()`)
            chunk.ids.remove(id_start);
            if let Some(ws) = chunk.ids[id_start..]
                .iter()
                .position(|&b| b == b' ' || b == b'\t')
            {
                chunk.ids.truncate(id_start + ws);
            }
            chunk.id_offsets.push(chunk.ids.len() as u32);
        } else {
            let (hdr_len, first) = loop {
                let Some((l, b0)) = self.skip_line()? else {
                    return Ok(false);
                };
                if l > 0 {
                    break (l, b0);
                }
            };
            if hdr_len == 0 || first != b'@' {
                return Err(LangurError::Fasta(
                    "FASTQ parse error: expected '@' header line".into(),
                ));
            }
        }

        // Line 2: sequence
        let Some(seq_len) = self.append_line(&mut chunk.seqs)? else {
            return Err(LangurError::Fasta(
                "FASTQ parse error: truncated record before sequence line".into(),
            ));
        };
        chunk.seq_offsets.push(chunk.seqs.len() as u32);

        // Line 3: '+' separator
        let Some((plus_len, plus_first)) = self.skip_line()? else {
            return Err(LangurError::Fasta(
                "FASTQ parse error: truncated record before '+' line".into(),
            ));
        };
        if plus_len == 0 || plus_first != b'+' {
            return Err(LangurError::Fasta(
                "FASTQ parse error: expected '+' separator line".into(),
            ));
        }

        // Line 4: quality
        let qual_len = if keep_id_qual {
            let Some(ql) = self.append_line(&mut chunk.quals)? else {
                return Err(LangurError::Fasta(
                    "FASTQ parse error: truncated record before quality line".into(),
                ));
            };
            chunk.qual_offsets.push(chunk.quals.len() as u32);
            ql
        } else {
            let Some((ql, _)) = self.skip_line()? else {
                return Err(LangurError::Fasta(
                    "FASTQ parse error: truncated record before quality line".into(),
                ));
            };
            ql
        };
        if qual_len != seq_len {
            return Err(LangurError::Fasta(format!(
                "FASTQ parse error: sequence length ({seq_len}) != quality length ({qual_len})"
            )));
        }
        Ok(true)
    }

    fn fill_chunk(
        &mut self,
        chunk: &mut FastqChunk,
        max_records: usize,
        keep_id_qual: bool,
    ) -> Result<()> {
        chunk.clear_for_reuse(keep_id_qual);
        while chunk.len() < max_records {
            let avail = self.buf.fill_buf()?;
            if avail.is_empty() {
                break;
            }
            let mut pos = 0usize;
            let len = avail.len();

            // Hot SIMD in-slice 4-line loop: processes all complete records in `avail` with ONE `consume(pos)`!
            while chunk.len() < max_records && pos < len {
                while pos < len && (avail[pos] == b'\n' || avail[pos] == b'\r') {
                    pos += 1;
                }
                if pos >= len {
                    break;
                }
                let Some(nl1_rel) = memchr(b'\n', &avail[pos..]) else {
                    break;
                };
                let nl1 = pos + nl1_rel;
                let s2_start = nl1 + 1;
                if s2_start >= len {
                    break;
                }
                let Some(nl2_rel) = memchr(b'\n', &avail[s2_start..]) else {
                    break;
                };
                let nl2 = s2_start + nl2_rel;
                let s3_start = nl2 + 1;
                if s3_start >= len {
                    break;
                }
                let Some(nl3_rel) = memchr(b'\n', &avail[s3_start..]) else {
                    break;
                };
                let nl3 = s3_start + nl3_rel;
                let s4_start = nl3 + 1;
                if s4_start >= len {
                    break;
                }
                let Some(nl4_rel) = memchr(b'\n', &avail[s4_start..]) else {
                    break;
                };
                let nl4 = s4_start + nl4_rel;

                // Validate header '@' and separator '+'
                let hdr = strip_cr(&avail[pos..nl1]);
                if hdr.is_empty() || hdr[0] != b'@' {
                    self.buf.consume(pos);
                    return Err(LangurError::Fasta(
                        "FASTQ parse error: expected '@' header line".into(),
                    ));
                }
                let plus = strip_cr(&avail[s3_start..nl3]);
                if plus.is_empty() || plus[0] != b'+' {
                    self.buf.consume(pos);
                    return Err(LangurError::Fasta(
                        "FASTQ parse error: expected '+' separator line".into(),
                    ));
                }

                let seq = strip_cr(&avail[s2_start..nl2]);
                let qual = strip_cr(&avail[s4_start..nl4]);
                if qual.len() != seq.len() {
                    let (slen, qlen) = (seq.len(), qual.len());
                    self.buf.consume(pos);
                    return Err(LangurError::Fasta(format!(
                        "FASTQ parse error: sequence length ({slen}) != quality length ({qlen})"
                    )));
                }

                chunk.seqs.extend_from_slice(seq);
                chunk.seq_offsets.push(chunk.seqs.len() as u32);
                if keep_id_qual {
                    let id_raw = &hdr[1..];
                    let id_end = id_raw
                        .iter()
                        .position(|&b| b == b' ' || b == b'\t')
                        .unwrap_or(id_raw.len());
                    chunk.ids.extend_from_slice(&id_raw[..id_end]);
                    chunk.id_offsets.push(chunk.ids.len() as u32);
                    chunk.quals.extend_from_slice(qual);
                    chunk.qual_offsets.push(chunk.quals.len() as u32);
                }

                pos = nl4 + 1;
            }

            if pos > 0 {
                self.buf.consume(pos);
                continue;
            }

            // Record straddles buffer boundary (or final record lacks trailing newline): use slow path once.
            if !self.read_one_record_slow(chunk, keep_id_qual)? {
                break;
            }
        }
        Ok(())
    }

    fn fill_interleaved_chunks(
        &mut self,
        c1: &mut FastqChunk,
        c2: &mut FastqChunk,
        max_pairs: usize,
        keep_id_qual: bool,
    ) -> Result<()> {
        c1.clear_for_reuse(keep_id_qual);
        c2.clear_for_reuse(keep_id_qual);
        while c2.len() < max_pairs {
            let avail = self.buf.fill_buf()?;
            if avail.is_empty() {
                break;
            }
            let mut pos = 0usize;
            let len = avail.len();

            while c2.len() < max_pairs && pos < len {
                while pos < len && (avail[pos] == b'\n' || avail[pos] == b'\r') {
                    pos += 1;
                }
                if pos >= len {
                    break;
                }
                let Some(nl1_rel) = memchr(b'\n', &avail[pos..]) else {
                    break;
                };
                let nl1 = pos + nl1_rel;
                let s2_start = nl1 + 1;
                if s2_start >= len {
                    break;
                }
                let Some(nl2_rel) = memchr(b'\n', &avail[s2_start..]) else {
                    break;
                };
                let nl2 = s2_start + nl2_rel;
                let s3_start = nl2 + 1;
                if s3_start >= len {
                    break;
                }
                let Some(nl3_rel) = memchr(b'\n', &avail[s3_start..]) else {
                    break;
                };
                let nl3 = s3_start + nl3_rel;
                let s4_start = nl3 + 1;
                if s4_start >= len {
                    break;
                }
                let Some(nl4_rel) = memchr(b'\n', &avail[s4_start..]) else {
                    break;
                };
                let nl4 = s4_start + nl4_rel;

                let hdr = strip_cr(&avail[pos..nl1]);
                if hdr.is_empty() || hdr[0] != b'@' {
                    self.buf.consume(pos);
                    return Err(LangurError::Fasta(
                        "FASTQ parse error: expected '@' header line".into(),
                    ));
                }
                let plus = strip_cr(&avail[s3_start..nl3]);
                if plus.is_empty() || plus[0] != b'+' {
                    self.buf.consume(pos);
                    return Err(LangurError::Fasta(
                        "FASTQ parse error: expected '+' separator line".into(),
                    ));
                }

                let seq = strip_cr(&avail[s2_start..nl2]);
                let qual = strip_cr(&avail[s4_start..nl4]);
                if qual.len() != seq.len() {
                    let (slen, qlen) = (seq.len(), qual.len());
                    self.buf.consume(pos);
                    return Err(LangurError::Fasta(format!(
                        "FASTQ parse error: sequence length ({slen}) != quality length ({qlen})"
                    )));
                }

                let target = if c1.len() == c2.len() { &mut *c1 } else { &mut *c2 };
                target.seqs.extend_from_slice(seq);
                target.seq_offsets.push(target.seqs.len() as u32);
                if keep_id_qual {
                    let id_raw = &hdr[1..];
                    let id_end = id_raw
                        .iter()
                        .position(|&b| b == b' ' || b == b'\t')
                        .unwrap_or(id_raw.len());
                    target.ids.extend_from_slice(&id_raw[..id_end]);
                    target.id_offsets.push(target.ids.len() as u32);
                    target.quals.extend_from_slice(qual);
                    target.qual_offsets.push(target.quals.len() as u32);
                }

                pos = nl4 + 1;
            }

            if pos > 0 {
                self.buf.consume(pos);
                continue;
            }

            let target = if c1.len() == c2.len() { &mut *c1 } else { &mut *c2 };
            if !self.read_one_record_slow(target, keep_id_qual)? {
                break;
            }
        }
        if c1.len() != c2.len() {
            return Err(LangurError::Fasta(
                "interleaved paired FASTQ has an odd number of reads (unpaired trailing R1)".into(),
            ));
        }
        Ok(())
    }

    fn next_chunk(&mut self, max_records: usize, keep_id_qual: bool) -> Result<FastqChunk> {
        let mut chunk = FastqChunk::with_capacity(max_records, keep_id_qual);
        self.fill_chunk(&mut chunk, max_records, keep_id_qual)?;
        Ok(chunk)
    }
}

enum BatchReaderInner {
    FastFastq(FastFastqReader),
    Needletail(Box<dyn FastxReader>),
}

/// Single-end streaming batch FASTQ/FASTA reader.
pub struct FastqBatchReader {
    inner: BatchReaderInner,
    keep_id_qual: bool,
}

impl FastqBatchReader {
    pub fn open(path: &Path, force_gz: bool, keep_id_qual: bool) -> Result<Self> {
        let mut stream = open_raw_stream(path, force_gz)?;
        let first_byte = {
            let peek = stream.fill_buf()?;
            peek.first().copied()
        };
        let inner = if first_byte == Some(b'@') || first_byte.is_none() {
            BatchReaderInner::FastFastq(FastFastqReader { buf: stream })
        } else {
            let reader = parse_fastx_reader(stream).map_err(|e| {
                LangurError::Fasta(format!("FASTQ open error {}: {e}", path.display()))
            })?;
            BatchReaderInner::Needletail(reader)
        };
        Ok(Self {
            inner,
            keep_id_qual,
        })
    }

    /// Fill an existing `FastqChunk` in-place (reusing heap buffers without allocations/page faults).
    pub fn fill_chunk(&mut self, chunk: &mut FastqChunk, max_records: usize) -> Result<()> {
        match &mut self.inner {
            BatchReaderInner::FastFastq(r) => r.fill_chunk(chunk, max_records, self.keep_id_qual),
            BatchReaderInner::Needletail(reader) => {
                chunk.clear_for_reuse(self.keep_id_qual);
                while chunk.len() < max_records {
                    let Some(rec_res) = reader.next() else {
                        break;
                    };
                    let rec = rec_res
                        .map_err(|e| LangurError::Fasta(format!("FASTQ parse error: {e}")))?;
                    chunk.seqs.extend_from_slice(&rec.seq());
                    chunk.seq_offsets.push(chunk.seqs.len() as u32);
                    if self.keep_id_qual {
                        chunk.ids.extend_from_slice(rec.id());
                        chunk.id_offsets.push(chunk.ids.len() as u32);
                        if let Some(q) = rec.qual() {
                            chunk.quals.extend_from_slice(q);
                        }
                        chunk.qual_offsets.push(chunk.quals.len() as u32);
                    }
                }
                Ok(())
            }
        }
    }

    /// Fill paired `FastqChunk`s `(c1, c2)` in-place from an interleaved FASTQ/FASTA stream
    /// (R1/R2 alternating). Returns an error if EOF occurs after an unpaired R1 record.
    pub fn fill_paired_interleaved_chunks(
        &mut self,
        c1: &mut FastqChunk,
        c2: &mut FastqChunk,
        max_pairs: usize,
    ) -> Result<()> {
        match &mut self.inner {
            BatchReaderInner::FastFastq(r) => {
                r.fill_interleaved_chunks(c1, c2, max_pairs, self.keep_id_qual)
            }
            BatchReaderInner::Needletail(reader) => {
                c1.clear_for_reuse(self.keep_id_qual);
                c2.clear_for_reuse(self.keep_id_qual);
                while c2.len() < max_pairs {
                    let Some(rec1_res) = reader.next() else {
                        break;
                    };
                    let rec1 = rec1_res
                        .map_err(|e| LangurError::Fasta(format!("FASTQ/FASTA parse error: {e}")))?;
                    c1.seqs.extend_from_slice(&rec1.seq());
                    c1.seq_offsets.push(c1.seqs.len() as u32);
                    if self.keep_id_qual {
                        c1.ids.extend_from_slice(rec1.id());
                        c1.id_offsets.push(c1.ids.len() as u32);
                        if let Some(q) = rec1.qual() {
                            c1.quals.extend_from_slice(q);
                        }
                        c1.qual_offsets.push(c1.quals.len() as u32);
                    }

                    let Some(rec2_res) = reader.next() else {
                        return Err(LangurError::Fasta(
                            "interleaved paired FASTA/FASTQ has an odd number of reads (unpaired trailing R1)"
                                .into(),
                        ));
                    };
                    let rec2 = rec2_res
                        .map_err(|e| LangurError::Fasta(format!("FASTQ/FASTA parse error: {e}")))?;
                    c2.seqs.extend_from_slice(&rec2.seq());
                    c2.seq_offsets.push(c2.seqs.len() as u32);
                    if self.keep_id_qual {
                        c2.ids.extend_from_slice(rec2.id());
                        c2.id_offsets.push(c2.ids.len() as u32);
                        if let Some(q) = rec2.qual() {
                            c2.quals.extend_from_slice(q);
                        }
                        c2.qual_offsets.push(c2.quals.len() as u32);
                    }
                }
                Ok(())
            }
        }
    }

    pub fn next_chunk(&mut self, max_records: usize) -> Result<FastqChunk> {
        match &mut self.inner {
            BatchReaderInner::FastFastq(r) => r.next_chunk(max_records, self.keep_id_qual),
            BatchReaderInner::Needletail(_) => {
                let mut chunk = FastqChunk::with_capacity(max_records, self.keep_id_qual);
                self.fill_chunk(&mut chunk, max_records)?;
                Ok(chunk)
            }
        }
    }

    pub fn next_batch(&mut self, max_records: usize) -> Result<Vec<FastqRec>> {
        let chunk = self.next_chunk(max_records)?;
        let mut batch = Vec::with_capacity(chunk.len());
        for i in 0..chunk.len() {
            batch.push(FastqRec {
                id: chunk.id(i).to_vec(),
                seq: chunk.seq(i).to_vec(),
                qual: chunk.qual(i).to_vec(),
            });
        }
        Ok(batch)
    }
}

/// Synchronized paired-end streaming batch FASTQ reader (R1 + R2).
pub struct PairedFastqBatchReader {
    r1: FastqBatchReader,
    r2: FastqBatchReader,
}

impl PairedFastqBatchReader {
    pub fn open(r1_path: &Path, r2_path: &Path, force_gz: bool, keep_id_qual: bool) -> Result<Self> {
        Ok(Self {
            r1: FastqBatchReader::open(r1_path, force_gz, keep_id_qual)?,
            r2: FastqBatchReader::open(r2_path, force_gz, keep_id_qual)?,
        })
    }

    pub fn next_batch(&mut self, max_pairs: usize) -> Result<Vec<(FastqRec, FastqRec)>> {
        let c1 = self.r1.next_chunk(max_pairs)?;
        let c2 = self.r2.next_chunk(max_pairs)?;
        if c1.len() != c2.len() {
            return Err(LangurError::Fasta(
                "paired FASTQ files have different numbers of reads".into(),
            ));
        }
        let mut batch = Vec::with_capacity(c1.len());
        for i in 0..c1.len() {
            batch.push((
                FastqRec {
                    id: c1.id(i).to_vec(),
                    seq: c1.seq(i).to_vec(),
                    qual: c1.qual(i).to_vec(),
                },
                FastqRec {
                    id: c2.id(i).to_vec(),
                    seq: c2.seq(i).to_vec(),
                    qual: c2.qual(i).to_vec(),
                },
            ));
        }
        Ok(batch)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::io::Write;

    #[test]
    fn dash_prefixed_fastq_gz_is_safe_from_arg_injection() {
        let tmp = std::env::temp_dir().join(format!("langur_dash_fq_{}", std::process::id()));
        std::fs::create_dir_all(&tmp).expect("mkdir");
        let dash_path = tmp.join("-evil-flag-sample.fastq.gz");
        {
            let f = File::create(&dash_path).expect("create dash fastq.gz");
            let mut enc = GzEncoder::new(f, Compression::fast());
            enc.write_all(b"@r1\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n")
                .expect("write fastq");
            enc.finish().expect("finish gz");
        }
        let mut reader = FastqBatchReader::open(&dash_path, true, true).expect("open dash fastq");
        let batch = reader.next_batch(16).expect("read batch");
        assert_eq!(batch.len(), 1);
        assert_eq!(batch[0].seq, b"ACGTACGTACGTACGT");
        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn fast_block_parser_handles_crlf_missing_trailing_newline_and_recycling() {
        let tmp = std::env::temp_dir().join(format!("langur_fq_edge_{}", std::process::id()));
        std::fs::create_dir_all(&tmp).expect("mkdir");
        let fq_path = tmp.join("edge.fastq");
        // Mix LF, CRLF, whitespace comments in header, and NO trailing newline on last record
        let body = b"@r1 comment here\nACGTACGT\n+\nIIIIIIII\n\
                     @r2\tmore\r\nTGCATGCA\r\n+\r\nJJJJJJJJ\r\n\
                     @r3\nGGGGCCCC\n+\nKKKKKKKK";
        std::fs::write(&fq_path, body).expect("write fastq");

        let mut reader = FastqBatchReader::open(&fq_path, false, true).expect("open");
        let mut chunk = FastqChunk::with_capacity(2, true);

        reader.fill_chunk(&mut chunk, 2).expect("chunk 1");
        assert_eq!(chunk.len(), 2);
        assert_eq!(chunk.id(0), b"r1");
        assert_eq!(chunk.seq(0), b"ACGTACGT");
        assert_eq!(chunk.qual(0), b"IIIIIIII");
        assert_eq!(chunk.id(1), b"r2");
        assert_eq!(chunk.seq(1), b"TGCATGCA");
        assert_eq!(chunk.qual(1), b"JJJJJJJJ");

        reader.fill_chunk(&mut chunk, 2).expect("chunk 2 recycled");
        assert_eq!(chunk.len(), 1);
        assert_eq!(chunk.id(0), b"r3");
        assert_eq!(chunk.seq(0), b"GGGGCCCC");
        assert_eq!(chunk.qual(0), b"KKKKKKKK");

        reader.fill_chunk(&mut chunk, 2).expect("eof");
        assert!(chunk.is_empty());

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn fast_block_parser_crosses_2mb_buffer_boundary_with_at_and_plus_qualities() {
        let dir = tempfile::tempdir().expect("tempdir");
        let fq_path = dir.path().join("large_boundary.fastq");
        // Write > 2.5 MB of FASTQ records whose quality strings start with '@' and '+'
        let n_recs = 14_000usize;
        let seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let qual_at = "@IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII";
        let qual_plus = "+JJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJ";
        assert_eq!(seq.len(), qual_at.len());
        assert_eq!(seq.len(), qual_plus.len());

        let mut body = String::with_capacity(n_recs * 180);
        for i in 0..n_recs {
            let q = if i.is_multiple_of(2) { qual_at } else { qual_plus };
            body.push_str(&format!("@read_{i} extra\n{seq}\n+\n{q}\n"));
        }
        assert!(body.len() > STREAM_BUF_BYTES + 200_000);
        std::fs::write(&fq_path, body.as_bytes()).expect("write large fastq");

        for keep_id_qual in [false, true] {
            let mut reader = FastqBatchReader::open(&fq_path, false, keep_id_qual).expect("open");
            let mut chunk = FastqChunk::with_capacity(1024, keep_id_qual);
            let mut seen = 0usize;
            loop {
                reader.fill_chunk(&mut chunk, 1024).expect("fill_chunk");
                if chunk.is_empty() {
                    break;
                }
                for j in 0..chunk.len() {
                    assert_eq!(chunk.seq(j), seq.as_bytes());
                    if keep_id_qual {
                        let expected_id = format!("read_{seen}");
                        assert_eq!(chunk.id(j), expected_id.as_bytes());
                        let expected_q = if seen.is_multiple_of(2) { qual_at } else { qual_plus };
                        assert_eq!(chunk.qual(j), expected_q.as_bytes());
                    }
                    seen += 1;
                }
            }
            assert_eq!(seen, n_recs, "keep_id_qual={keep_id_qual}");
        }
    }

    #[test]
    fn fast_block_parser_handles_trailing_blank_lines_and_fifo() {
        let dir = tempfile::tempdir().expect("tempdir");
        let fq_path = dir.path().join("trailing_blanks.fastq");
        std::fs::write(
            &fq_path,
            b"@r1\nACGTACGT\n+\nIIIIIIII\n\n\r\n",
        )
        .expect("write fastq");
        let mut reader = FastqBatchReader::open(&fq_path, false, true).expect("open");
        let batch = reader.next_batch(16).expect("read");
        assert_eq!(batch.len(), 1);
        assert_eq!(batch[0].seq, b"ACGTACGT");

        #[cfg(unix)]
        {
            let fifo_path = dir.path().join("pipe.fastq");
            let status = std::process::Command::new("mkfifo").arg(&fifo_path).status();
            if status.map(|s| s.success()).unwrap_or(false) {
                let fifo_w = fifo_path.clone();
                let writer = std::thread::spawn(move || {
                    std::fs::write(&fifo_w, b"@p1\nTTTTAAAA\n+\nJJJJJJJJ\n").expect("write fifo");
                });
                let mut freader = FastqBatchReader::open(&fifo_path, false, true).expect("open fifo");
                let fbatch = freader.next_batch(16).expect("read fifo");
                writer.join().expect("join writer");
                assert_eq!(fbatch.len(), 1);
                assert_eq!(fbatch[0].id, b"p1");
                assert_eq!(fbatch[0].seq, b"TTTTAAAA");
            }
        }
    }

    #[test]
    fn interleaved_fastq_and_fasta_split_pairs_and_reject_odd_count() {
        let dir = tempfile::tempdir().expect("tempdir");

        // 1. Interleaved FASTQ across multiple chunks (chunk_size = 2 pairs, total = 3 pairs)
        let fq_path = dir.path().join("interleaved.fastq");
        std::fs::write(
            &fq_path,
            b"@p1/1\nAAAAAAAA\n+\nIIIIIIII\n@p1/2\nTTTTTTTT\n+\nJJJJJJJJ\n\
              @p2/1\nCCCCCCCC\n+\nIIIIIIII\n@p2/2\nGGGGGGGG\n+\nJJJJJJJJ\n\
              @p3/1\nACGTACGT\n+\nIIIIIIII\n@p3/2\nTGCATGCA\n+\nJJJJJJJJ\n",
        )
        .expect("write interleaved fastq");

        let mut reader = FastqBatchReader::open(&fq_path, false, true).expect("open fq");
        let mut c1 = FastqChunk::with_capacity(2, true);
        let mut c2 = FastqChunk::with_capacity(2, true);
        reader.fill_paired_interleaved_chunks(&mut c1, &mut c2, 2).expect("chunk 1");
        assert_eq!(c1.len(), 2);
        assert_eq!(c2.len(), 2);
        assert_eq!(c1.seq(0), b"AAAAAAAA");
        assert_eq!(c2.seq(0), b"TTTTTTTT");
        assert_eq!(c1.seq(1), b"CCCCCCCC");
        assert_eq!(c2.seq(1), b"GGGGGGGG");
        assert_eq!(c1.id(0), b"p1/1");
        assert_eq!(c2.id(1), b"p2/2");

        reader.fill_paired_interleaved_chunks(&mut c1, &mut c2, 2).expect("chunk 2");
        assert_eq!(c1.len(), 1);
        assert_eq!(c2.len(), 1);
        assert_eq!(c1.seq(0), b"ACGTACGT");
        assert_eq!(c2.seq(0), b"TGCATGCA");

        reader.fill_paired_interleaved_chunks(&mut c1, &mut c2, 2).expect("eof");
        assert!(c1.is_empty() && c2.is_empty());

        // 2. Interleaved uncompressed FASTA (matches `sracha fastq --fasta --no-gzip --split interleaved`)
        let fa_path = dir.path().join("interleaved.fasta");
        std::fs::write(
            &fa_path,
            b">p1/1\nAAAAACCCCC\n>p1/2\nTTTTTGGGGG\n>p2/1\nGATTACA\n>p2/2\nTGTAATC\n",
        )
        .expect("write interleaved fasta");

        let mut fa_reader = FastqBatchReader::open(&fa_path, false, false).expect("open fa");
        let mut f1 = FastqChunk::with_capacity(4, false);
        let mut f2 = FastqChunk::with_capacity(4, false);
        fa_reader.fill_paired_interleaved_chunks(&mut f1, &mut f2, 4).expect("fa chunk");
        assert_eq!(f1.len(), 2);
        assert_eq!(f2.len(), 2);
        assert_eq!(f1.seq(0), b"AAAAACCCCC");
        assert_eq!(f2.seq(0), b"TTTTTGGGGG");
        assert_eq!(f1.seq(1), b"GATTACA");
        assert_eq!(f2.seq(1), b"TGTAATC");

        // 3. Odd record count rejected cleanly for both FASTQ and FASTA
        let odd_fq = dir.path().join("odd.fastq");
        std::fs::write(&odd_fq, b"@r1\nACGT\n+\nIIII\n@r2\nTGCA\n+\nIIII\n@r3\nAAAA\n+\nIIII\n")
            .expect("write odd fq");
        let mut odd_r = FastqBatchReader::open(&odd_fq, false, false).expect("open odd fq");
        assert!(odd_r.fill_paired_interleaved_chunks(&mut f1, &mut f2, 4).is_err());

        let odd_fa = dir.path().join("odd.fasta");
        std::fs::write(&odd_fa, b">r1\nACGT\n>r2\nTGCA\n>r3\nAAAA\n").expect("write odd fa");
        let mut odd_far = FastqBatchReader::open(&odd_fa, false, false).expect("open odd fa");
        assert!(odd_far.fill_paired_interleaved_chunks(&mut f1, &mut f2, 4).is_err());
    }
}
