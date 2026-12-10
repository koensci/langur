//! Compact, single-buffer streaming FASTA reader (plain, `.fa.gz`, multi-member bgzip, and FIFOs)
//! that strips `\r`/`\n` directly into one reusable `Vec<u8>` buffer dropped at pass end.
//!
//! Avoids double-buffering wrapped chromosomes (e.g., ~502 MB for GRCh38 chr1 in `needletail`)
//! and strips optional UTF-8 BOMs on both plain and gzipped inputs without seeking.

use crate::error::{LangurError, Result};
use flate2::read::MultiGzDecoder;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

const FASTA_READ_BUF_CAP: usize = 256 * 1024;

struct PrefixRead<R: Read> {
    prefix: [u8; 3],
    pos: usize,
    len: usize,
    inner: R,
}

impl<R: Read> PrefixRead<R> {
    fn new(prefix: [u8; 3], len: usize, inner: R) -> Self {
        Self {
            prefix,
            pos: 0,
            len,
            inner,
        }
    }
}

impl<R: Read> Read for PrefixRead<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.pos < self.len {
            let avail = self.len - self.pos;
            let n = avail.min(buf.len());
            buf[..n].copy_from_slice(&self.prefix[self.pos..self.pos + n]);
            self.pos += n;
            return Ok(n);
        }
        loop {
            match self.inner.read(buf) {
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                other => return other,
            }
        }
    }
}

fn read_up_to<const N: usize, R: Read>(r: &mut R) -> io::Result<([u8; N], usize)> {
    let mut buf = [0u8; N];
    let mut n = 0usize;
    while n < N {
        match r.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        }
    }
    Ok((buf, n))
}

type GzipFastaReader = BufReader<PrefixRead<MultiGzDecoder<BufReader<PrefixRead<File>>>>>;

enum FastaSource {
    Plain(BufReader<PrefixRead<File>>),
    Gzip(Box<GzipFastaReader>),
}

impl FastaSource {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        match self {
            FastaSource::Plain(r) => r.fill_buf(),
            FastaSource::Gzip(r) => r.fill_buf(),
        }
    }

    fn consume(&mut self, amt: usize) {
        match self {
            FastaSource::Plain(r) => r.consume(amt),
            FastaSource::Gzip(r) => r.consume(amt),
        }
    }
}

/// Borrowed FASTA record backed by `StreamingFastaReader`'s reusable buffers.
pub struct FastaRecord<'a> {
    pub id: &'a [u8],
    pub seq: &'a [u8],
}

/// Compact single-buffer streaming FASTA reader (plain, `.fa.gz` / multi-member bgzip, and FIFOs)
/// that strips `\r`/`\n` directly into one reusable `Vec<u8>` buffer dropped at pass end.
pub struct StreamingFastaReader {
    source: FastaSource,
    header: Vec<u8>,
    seq: Vec<u8>,
    eof: bool,
}

fn append_without_cr(dst: &mut Vec<u8>, mut chunk: &[u8]) {
    while let Some(cr) = memchr::memchr(b'\r', chunk) {
        dst.extend_from_slice(&chunk[..cr]);
        chunk = &chunk[cr + 1..];
    }
    dst.extend_from_slice(chunk);
}

impl StreamingFastaReader {
    /// Open a plain or gzip/bgzip/multi-member-gzip FASTA file (FIFO-safe, strips optional UTF-8 BOM).
    pub fn open(path: &Path) -> Result<Self> {
        let mut f = File::open(path).map_err(|source| LangurError::IoPath {
            path: path.to_path_buf(),
            source,
        })?;
        let (head, n) = read_up_to::<3, _>(&mut f).map_err(|source| LangurError::IoPath {
            path: path.to_path_buf(),
            source,
        })?;
        if n == 0 {
            return Err(LangurError::Fasta(format!(
                "failed to open FASTA {}: empty file",
                path.display()
            )));
        }

        let mut source = if n >= 2 && head[0] == 0x1F && head[1] == 0x8B {
            let raw_prefix = PrefixRead::new(head, n, f);
            let mut dec = MultiGzDecoder::new(BufReader::with_capacity(FASTA_READ_BUF_CAP, raw_prefix));
            let (dhead, dn) = read_up_to::<3, _>(&mut dec).map_err(|e| {
                LangurError::Fasta(format!("failed to open FASTA {}: {e}", path.display()))
            })?;
            let dec_prefix = if dn == 3 && dhead == [0xEF, 0xBB, 0xBF] {
                PrefixRead::new([0u8; 3], 0, dec)
            } else {
                PrefixRead::new(dhead, dn, dec)
            };
            FastaSource::Gzip(Box::new(BufReader::with_capacity(
                FASTA_READ_BUF_CAP,
                dec_prefix,
            )))
        } else {
            let prefix_file = if n == 3 && head == [0xEF, 0xBB, 0xBF] {
                PrefixRead::new([0u8; 3], 0, f)
            } else {
                PrefixRead::new(head, n, f)
            };
            FastaSource::Plain(BufReader::with_capacity(FASTA_READ_BUF_CAP, prefix_file))
        };

        let first = source.fill_buf().map_err(|e| {
            LangurError::Fasta(format!("failed to open FASTA {}: {e}", path.display()))
        })?;
        if first.is_empty() {
            return Err(LangurError::Fasta(format!(
                "failed to open FASTA {}: empty file",
                path.display()
            )));
        }
        if first[0] != b'>' {
            return Err(LangurError::Fasta(format!(
                "failed to open FASTA {}: expected '>' at start of FASTA, found byte 0x{:02x}",
                path.display(),
                first[0]
            )));
        }

        Ok(Self {
            source,
            header: Vec::with_capacity(256),
            seq: Vec::new(),
            eof: false,
        })
    }

    /// Read the next FASTA record into the reader's reusable header and sequence buffers.
    pub fn next_record(&mut self) -> io::Result<Option<FastaRecord<'_>>> {
        if self.eof {
            return Ok(None);
        }

        self.header.clear();
        self.seq.clear();

        {
            let buf = self.source.fill_buf()?;
            if buf.is_empty() {
                self.eof = true;
                return Ok(None);
            }
            if buf[0] != b'>' {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "expected '>' at start of FASTA record, found byte 0x{:02x}",
                        buf[0]
                    ),
                ));
            }
            self.source.consume(1);
        }

        loop {
            let buf = self.source.fill_buf()?;
            if buf.is_empty() {
                self.eof = true;
                break;
            }
            if let Some(nl) = memchr::memchr(b'\n', buf) {
                self.header.extend_from_slice(&buf[..nl]);
                self.source.consume(nl + 1);
                break;
            }
            self.header.extend_from_slice(buf);
            let n = buf.len();
            self.source.consume(n);
        }
        if self.header.last() == Some(&b'\r') {
            self.header.pop();
        }

        if !self.eof {
            let mut at_line_start = true;
            'seq: loop {
                let buf = self.source.fill_buf()?;
                if buf.is_empty() {
                    self.eof = true;
                    break;
                }
                let has_cr = memchr::memchr(b'\r', buf).is_some();
                let mut pos = 0usize;
                let len = buf.len();

                if !has_cr {
                    while pos < len {
                        if at_line_start && buf[pos] == b'>' {
                            self.source.consume(pos);
                            break 'seq;
                        }
                        if let Some(rel_nl) = memchr::memchr(b'\n', &buf[pos..]) {
                            self.seq.extend_from_slice(&buf[pos..pos + rel_nl]);
                            pos += rel_nl + 1;
                            at_line_start = true;
                        } else {
                            self.seq.extend_from_slice(&buf[pos..]);
                            pos = len;
                            at_line_start = false;
                        }
                    }
                } else {
                    while pos < len {
                        if at_line_start && buf[pos] == b'>' {
                            self.source.consume(pos);
                            break 'seq;
                        }
                        if let Some(rel_nl) = memchr::memchr(b'\n', &buf[pos..]) {
                            let mut line_end = pos + rel_nl;
                            if line_end > pos && buf[line_end - 1] == b'\r' {
                                line_end -= 1;
                            }
                            append_without_cr(&mut self.seq, &buf[pos..line_end]);
                            pos += rel_nl + 1;
                            at_line_start = true;
                        } else {
                            append_without_cr(&mut self.seq, &buf[pos..]);
                            pos = len;
                            at_line_start = false;
                        }
                    }
                }
                self.source.consume(len);
            }
        }

        Ok(Some(FastaRecord {
            id: &self.header,
            seq: &self.seq,
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::io::Write;

    #[test]
    fn test_streaming_fasta_plain_bom_crlf_and_multimember_gz() {
        let dir = tempfile::tempdir().unwrap();

        // 1. Plain FASTA with UTF-8 BOM, CRLF, empty contig, and missing trailing newline
        let plain_path = dir.path().join("bom_crlf.fa");
        let mut raw = Vec::new();
        raw.extend_from_slice(&[0xEF, 0xBB, 0xBF]);
        raw.extend_from_slice(b">chr1 desc here\r\nACGT\r\nTTAA\r\n>empty\r\n>chr2\nGGCC");
        std::fs::write(&plain_path, &raw).unwrap();

        let mut r = StreamingFastaReader::open(&plain_path).unwrap();
        let mut recs = Vec::new();
        while let Some(rec) = r.next_record().unwrap() {
            recs.push((rec.id.to_vec(), rec.seq.to_vec()));
        }
        assert_eq!(recs.len(), 3);
        assert_eq!(recs[0], (b"chr1 desc here".to_vec(), b"ACGTTTAA".to_vec()));
        assert_eq!(recs[1], (b"empty".to_vec(), Vec::new()));
        assert_eq!(recs[2], (b"chr2".to_vec(), b"GGCC".to_vec()));

        // 2. Multi-member gzip FASTA with UTF-8 BOM in member 1
        let gz_path = dir.path().join("multi_bom.fa.gz");
        let mut gz_bytes = Vec::new();
        {
            let mut enc = GzEncoder::new(&mut gz_bytes, Compression::fast());
            enc.write_all(&[0xEF, 0xBB, 0xBF]).unwrap();
            enc.write_all(b">c1\nAAAA\n").unwrap();
            enc.finish().unwrap();
        }
        {
            let mut enc = GzEncoder::new(&mut gz_bytes, Compression::fast());
            enc.write_all(b">c2\nCCCC\n").unwrap();
            enc.finish().unwrap();
        }
        std::fs::write(&gz_path, &gz_bytes).unwrap();

        let mut gr = StreamingFastaReader::open(&gz_path).unwrap();
        let mut grecs = Vec::new();
        while let Some(rec) = gr.next_record().unwrap() {
            grecs.push((rec.id.to_vec(), rec.seq.to_vec()));
        }
        assert_eq!(grecs.len(), 2);
        assert_eq!(grecs[0], (b"c1".to_vec(), b"AAAA".to_vec()));
        assert_eq!(grecs[1], (b"c2".to_vec(), b"CCCC".to_vec()));

        // 3. Empty file and non-'>' file reject cleanly
        let empty_path = dir.path().join("empty.fa");
        std::fs::write(&empty_path, b"").unwrap();
        assert!(StreamingFastaReader::open(&empty_path).is_err());

        let bad_path = dir.path().join("bad.fa");
        std::fs::write(&bad_path, b"ACGT\n").unwrap();
        assert!(StreamingFastaReader::open(&bad_path).is_err());
    }
}
