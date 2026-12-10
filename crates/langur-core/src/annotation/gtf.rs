//! GTF2.2 parser preserving Whippet2 CSG gene/transcript semantics while
//! gracefully supporting unsorted/interleaved transcript exon lines and gzipped GTFs.

use crate::error::{LangurError, Result};
use flate2::read::MultiGzDecoder;
use rustc_hash::{FxHashMap, FxHasher};
use std::fs::File;
use std::hash::{Hash, Hasher};
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

#[derive(Clone, Debug, Default)]
pub struct GtfOptions {
    /// If true, only transcripts carrying `tag "basic"` define `txst`/`txen`/`reftx`,
    /// while non-basic transcripts still contribute splice sites (`don`, `acc`).
    pub basic_or_ss_only: bool,
    /// If true (and `!basic_or_ss_only`), skip exons whose `transcript_support_level`
    /// is neither missing (`_`/`NA`) nor `1`/`2`.
    pub suppress_low_tsl: bool,
}

/// Annotated reference transcript within a gene.
#[derive(Clone, Debug)]
pub struct RefTx {
    pub tx_id: String,
    pub tx_start: u32,
    pub tx_end: u32,
    pub is_basic: bool,
    pub tsl: u8, // 0 = NA/unknown, 1..=5
    /// Sorted 1-based exon end coordinates (genomic donor coordinates, incl. last exon end).
    pub don: Vec<u32>,
    /// Sorted 1-based exon start coordinates (genomic acceptor coordinates, incl. first exon start).
    pub acc: Vec<u32>,
    /// Total spliced exonic length in bp.
    pub length: u32,
}

/// Aggregated reference gene ready for CSG construction (matching Whippet2's `RefGene`).
#[derive(Clone, Debug)]
pub struct RefGene {
    pub gene_id: String,
    pub gene_name: String,
    pub chrom: String,
    /// `true` for `+`, `false` for `-`.
    pub strand: bool,
    /// Sorted unique internal donor coordinates (1-based genomic exon ends, within gene range).
    pub don: Vec<u32>,
    /// Sorted unique internal acceptor coordinates (1-based genomic exon starts, within gene range).
    pub acc: Vec<u32>,
    /// Sorted unique transcript start coordinates (excluding any coordinate in `acc`).
    pub txst: Vec<u32>,
    /// Sorted unique transcript end coordinates (excluding any coordinate in `don`).
    pub txen: Vec<u32>,
    /// Sorted unique exon intervals `(start, end)` (1-based inclusive).
    pub exons: Vec<(u32, u32)>,
    /// Sorted unique novel donor coordinates added from BAM supplementation.
    pub novel_don: Vec<u32>,
    /// Sorted unique novel acceptor coordinates added from BAM supplementation.
    pub novel_acc: Vec<u32>,
    /// Mean transcript length across annotated `reftx`.
    pub mean_tx_len: f32,
    /// Annotated transcripts belonging to this gene.
    pub reftx: Vec<RefTx>,
}

impl RefGene {
    /// 1-based inclusive genomic span `(min_txst, max_txen)` computed from the retained
    /// primary transcripts so stripping `txst[0]`/`txen.last()` during BAM/SJ supplementation
    /// never shrinks or expands the gene's genomic envelope.
    #[inline]
    pub fn genomic_span(&self) -> (u32, u32) {
        if !self.reftx.is_empty() {
            let mut min_s = u32::MAX;
            let mut max_e = 0u32;
            for tx in &self.reftx {
                if tx.tx_start < min_s {
                    min_s = tx.tx_start;
                }
                if tx.tx_end > max_e {
                    max_e = tx.tx_end;
                }
            }
            return (min_s, max_e);
        }
        let min_s = self
            .txst
            .first()
            .copied()
            .or_else(|| self.exons.first().map(|e| e.0))
            .unwrap_or(0);
        let max_e = self
            .txen
            .last()
            .copied()
            .or_else(|| self.exons.iter().map(|e| e.1).max())
            .unwrap_or(0);
        (min_s, max_e)
    }
}

/// Collection of genes loaded from GTF, preserving deterministic order.
#[derive(Clone, Debug, Default)]
pub struct RefSet {
    pub genes: Vec<RefGene>,
    pub gene_index: FxHashMap<String, usize>,
}

impl RefSet {
    pub fn get(&self, gene_id: &str) -> Option<&RefGene> {
        self.gene_index.get(gene_id).map(|&i| &self.genes[i])
    }

    pub fn get_mut(&mut self, gene_id: &str) -> Option<&mut RefGene> {
        self.gene_index.get(gene_id).copied().map(|i| &mut self.genes[i])
    }

    pub fn len(&self) -> usize {
        self.genes.len()
    }

    pub fn is_empty(&self) -> bool {
        self.genes.is_empty()
    }
}

const EMPTY_SLOT: u32 = u32::MAX;

fn hash_bytes(bytes: &[u8]) -> u64 {
    let mut h = FxHasher::default();
    bytes.hash(&mut h);
    h.finish()
}

fn hash_tx_key(chrom_id: u32, tx_id: &[u8]) -> u64 {
    let mut h = FxHasher::default();
    chrom_id.hash(&mut h);
    tx_id.hash(&mut h);
    h.finish()
}

fn utf8_to_string(bytes: &[u8]) -> Result<String> {
    match std::str::from_utf8(bytes) {
        Ok(s) => Ok(s.to_owned()),
        Err(e) => Err(io::Error::new(io::ErrorKind::InvalidData, e).into()),
    }
}

/// Zero-duplication UTF-8 string interner backed by a flat `Vec<String>` and an
/// open-addressed `u32` bucket table plus a 1-entry MRU cache.
struct StringInterner {
    strings: Vec<String>,
    buckets: Vec<u32>,
    last: Option<u32>,
}

impl StringInterner {
    fn new() -> Self {
        Self {
            strings: Vec::new(),
            buckets: Vec::new(),
            last: None,
        }
    }

    fn with_underscore_zero() -> Self {
        let mut s = Self::new();
        let _ = s.intern(b"_");
        s
    }

    fn intern(&mut self, bytes: &[u8]) -> Result<u32> {
        if let Some(id) = self.last {
            if self.strings[id as usize].as_bytes() == bytes {
                return Ok(id);
            }
        }
        let hash = hash_bytes(bytes);
        if !self.buckets.is_empty() {
            let mask = self.buckets.len() - 1;
            let mut slot = (hash as usize) & mask;
            loop {
                let entry = self.buckets[slot];
                if entry == EMPTY_SLOT {
                    break;
                }
                if self.strings[entry as usize].as_bytes() == bytes {
                    self.last = Some(entry);
                    return Ok(entry);
                }
                slot = (slot + 1) & mask;
            }
        }
        if self.strings.len() >= EMPTY_SLOT as usize {
            return Err(LangurError::GtfParse {
                line: 0,
                message: "interned string count exceeds u32::MAX".into(),
            });
        }
        let owned = utf8_to_string(bytes)?;
        let id = self.strings.len() as u32;
        self.strings.push(owned);
        if self.strings.len() * 10 >= self.buckets.len() * 7 {
            let new_cap = (self.buckets.len() * 2).max(16);
            self.buckets = vec![EMPTY_SLOT; new_cap];
            let mask = new_cap - 1;
            for (i, s) in self.strings.iter().enumerate() {
                let h = hash_bytes(s.as_bytes());
                let mut slot = (h as usize) & mask;
                while self.buckets[slot] != EMPTY_SLOT {
                    slot = (slot + 1) & mask;
                }
                self.buckets[slot] = i as u32;
            }
        } else {
            let mask = self.buckets.len() - 1;
            let mut slot = (hash as usize) & mask;
            while self.buckets[slot] != EMPTY_SLOT {
                slot = (slot + 1) & mask;
            }
            self.buckets[slot] = id;
        }
        self.last = Some(id);
        Ok(id)
    }

    fn into_strings(self) -> Vec<String> {
        self.strings
    }
}

struct TxAccum {
    tx_id: String,
    chrom_id: u32,
    gene_id: u32,
    gene_name_id: u32,
    strand: bool,
    is_basic: bool,
    tsl: u8,
    /// Contiguous exon slice in `flat_exons`: `flat_exons[exon_offset..exon_offset + exon_len]`.
    exon_offset: u32,
    exon_len: u32,
    /// Non-empty only when this transcript's exons are interleaved with another transcript's.
    extra_exons: Vec<(u32, u32)>,
}

/// Open-addressed index table mapping `(chrom_id, tx_id)` -> index into `txs: Vec<TxAccum>`
/// with zero key-string duplication and zero lookup allocations.
struct TxIndexTable {
    buckets: Vec<u32>,
}

impl TxIndexTable {
    fn new() -> Self {
        Self {
            buckets: Vec::new(),
        }
    }

    fn get(&self, txs: &[TxAccum], chrom_id: u32, tx_id: &[u8]) -> Option<u32> {
        if self.buckets.is_empty() {
            return None;
        }
        let hash = hash_tx_key(chrom_id, tx_id);
        let mask = self.buckets.len() - 1;
        let mut slot = (hash as usize) & mask;
        loop {
            let entry = self.buckets[slot];
            if entry == EMPTY_SLOT {
                return None;
            }
            let tx = &txs[entry as usize];
            if tx.chrom_id == chrom_id && tx.tx_id.as_bytes() == tx_id {
                return Some(entry);
            }
            slot = (slot + 1) & mask;
        }
    }

    fn insert(&mut self, txs: &[TxAccum], new_idx: u32) {
        if txs.len() * 10 >= self.buckets.len() * 7 {
            let new_cap = (self.buckets.len() * 2).max(64);
            self.buckets = vec![EMPTY_SLOT; new_cap];
            let mask = new_cap - 1;
            for (i, tx) in txs.iter().enumerate() {
                let h = hash_tx_key(tx.chrom_id, tx.tx_id.as_bytes());
                let mut slot = (h as usize) & mask;
                while self.buckets[slot] != EMPTY_SLOT {
                    slot = (slot + 1) & mask;
                }
                self.buckets[slot] = i as u32;
            }
        } else {
            let tx = &txs[new_idx as usize];
            let h = hash_tx_key(tx.chrom_id, tx.tx_id.as_bytes());
            let mask = self.buckets.len() - 1;
            let mut slot = (h as usize) & mask;
            while self.buckets[slot] != EMPTY_SLOT {
                slot = (slot + 1) & mask;
            }
            self.buckets[slot] = new_idx;
        }
    }
}

struct GtfParseState {
    chroms: StringInterner,
    genes: StringInterner,
    gene_names: StringInterner,
    txs: Vec<TxAccum>,
    tx_index: TxIndexTable,
    flat_exons: Vec<(u32, u32)>,
    last_tx: Option<u32>,
}

impl GtfParseState {
    fn new() -> Self {
        Self {
            chroms: StringInterner::new(),
            genes: StringInterner::new(),
            gene_names: StringInterner::with_underscore_zero(),
            txs: Vec::new(),
            tx_index: TxIndexTable::new(),
            flat_exons: Vec::new(),
            last_tx: None,
        }
    }

    fn process_line(&mut self, mut line: &[u8], line_no: usize, opts: &GtfOptions) -> Result<()> {
        if line_no == 1 {
            if let Some(stripped) = line.strip_prefix(&[0xEF, 0xBB, 0xBF]) {
                line = stripped;
            }
        }
        while let Some(&b) = line.last() {
            if b == b'\r' || b == b'\n' {
                line = &line[..line.len() - 1];
            } else {
                break;
            }
        }
        if line.is_empty() || line[0] == b'#' {
            return Ok(());
        }

        // Column 0: chrom, Column 1: source, Column 2: feature.
        let Some(t1) = memchr::memchr(b'\t', line) else {
            return Err(LangurError::GtfParse {
                line: line_no,
                message: "missing feature column".into(),
            });
        };
        let chrom_bytes = &line[..t1];
        let rest = &line[t1 + 1..];
        let Some(t2) = memchr::memchr(b'\t', rest) else {
            return Err(LangurError::GtfParse {
                line: line_no,
                message: "missing feature column".into(),
            });
        };
        let rest = &rest[t2 + 1..];
        let t3 = memchr::memchr(b'\t', rest);
        let feature = match t3 {
            Some(pos) => &rest[..pos],
            None => rest,
        };
        if feature != b"exon" {
            return Ok(());
        }
        let Some(t3) = t3 else {
            return Err(LangurError::GtfParse {
                line: line_no,
                message: "missing start column".into(),
            });
        };

        // Column 3: start
        let rest = &rest[t3 + 1..];
        let Some(t4) = memchr::memchr(b'\t', rest) else {
            return Err(LangurError::GtfParse {
                line: line_no,
                message: "missing end column".into(),
            });
        };
        let start_bytes = &rest[..t4];

        // Column 4: end
        let rest = &rest[t4 + 1..];
        let Some(t5) = memchr::memchr(b'\t', rest) else {
            return Err(LangurError::GtfParse {
                line: line_no,
                message: "missing strand column".into(),
            });
        };
        let end_bytes = &rest[..t5];

        // Column 5: score
        let rest = &rest[t5 + 1..];
        let Some(t6) = memchr::memchr(b'\t', rest) else {
            return Err(LangurError::GtfParse {
                line: line_no,
                message: "missing strand column".into(),
            });
        };

        // Column 6: strand
        let rest = &rest[t6 + 1..];
        let Some(t7) = memchr::memchr(b'\t', rest) else {
            return Err(LangurError::GtfParse {
                line: line_no,
                message: "missing attributes column".into(),
            });
        };
        let strand_bytes = &rest[..t7];

        // Column 7: frame
        let rest = &rest[t7 + 1..];
        let Some(t8) = memchr::memchr(b'\t', rest) else {
            return Err(LangurError::GtfParse {
                line: line_no,
                message: "missing attributes column".into(),
            });
        };

        // Column 8: attributes (stop at any extra 10th-column tab to match split('\t'))
        let rest = &rest[t8 + 1..];
        let attrs_bytes = match memchr::memchr(b'\t', rest) {
            Some(t9) => &rest[..t9],
            None => rest,
        };

        let start = parse_u32_ascii(start_bytes).ok_or_else(|| LangurError::GtfParse {
            line: line_no,
            message: format!(
                "invalid start coordinate '{}'",
                String::from_utf8_lossy(start_bytes)
            ),
        })?;
        let end = parse_u32_ascii(end_bytes).ok_or_else(|| LangurError::GtfParse {
            line: line_no,
            message: format!(
                "invalid end coordinate '{}'",
                String::from_utf8_lossy(end_bytes)
            ),
        })?;
        if start == 0 {
            return Err(LangurError::GtfParse {
                line: line_no,
                message: "exon start coordinate must be >= 1 (1-based GTF)".into(),
            });
        }
        if end < start {
            return Err(LangurError::GtfParse {
                line: line_no,
                message: format!("exon end ({end}) < start ({start})"),
            });
        }
        let strand = match strand_bytes.first() {
            Some(b'+') => true,
            Some(b'-') => false,
            _ => true,
        };

        let attrs = parse_gtf_attributes(attrs_bytes);
        let gene_id_bytes = match attrs.gene_id {
            Some(id) if !id.is_empty() => id,
            _ => {
                return Err(LangurError::GtfParse {
                    line: line_no,
                    message: "missing gene_id attribute".into(),
                })
            }
        };
        let tx_id_bytes = match attrs.transcript_id {
            Some(id) if !id.is_empty() => id,
            _ => {
                return Err(LangurError::GtfParse {
                    line: line_no,
                    message: "missing transcript_id attribute".into(),
                })
            }
        };

        // Low-TSL filtering (matching Whippet2 load_gtf behavior)
        if !opts.basic_or_ss_only && opts.suppress_low_tsl {
            if let Some(tsl_raw) = attrs.tsl {
                let tok = first_ws_token(tsl_raw);
                if tok != b"_" && tok != b"1" && tok != b"2" && tok != b"NA" {
                    return Ok(());
                }
            }
        }

        let chrom_id = self.chroms.intern(chrom_bytes)?;
        let gene_id = self.genes.intern(gene_id_bytes)?;

        // Fast 1-entry cache for consecutive exons of the same transcript.
        let cached_tx = self.last_tx.filter(|&idx| {
            let tx = &self.txs[idx as usize];
            tx.chrom_id == chrom_id && tx.tx_id.as_bytes() == tx_id_bytes
        });

        let found_tx = if cached_tx.is_some() {
            cached_tx
        } else {
            self.tx_index.get(&self.txs, chrom_id, tx_id_bytes)
        };

        if let Some(tx_idx) = found_tx {
            self.last_tx = Some(tx_idx);
            let tx = &mut self.txs[tx_idx as usize];
            if attrs.is_basic {
                tx.is_basic = true;
            }
            if tx.gene_name_id == 0 {
                if let Some(gn) = attrs.gene_name {
                    tx.gene_name_id = self.gene_names.intern(gn)?;
                }
            }
            let flat_len = self.flat_exons.len();
            if tx.exon_offset as usize + tx.exon_len as usize == flat_len
                && flat_len < u32::MAX as usize
                && tx.exon_len < u32::MAX
            {
                self.flat_exons.push((start, end));
                tx.exon_len += 1;
            } else {
                tx.extra_exons.push((start, end));
            }
        } else {
            if self.txs.len() >= EMPTY_SLOT as usize {
                return Err(LangurError::GtfParse {
                    line: line_no,
                    message: "transcript count exceeds u32::MAX".into(),
                });
            }
            let tsl_num = parse_tsl_u8(attrs.tsl);
            let gene_name_id = match attrs.gene_name {
                Some(gn) => self.gene_names.intern(gn)?,
                None => 0,
            };
            let tx_id = utf8_to_string(tx_id_bytes)?;
            let (exon_offset, exon_len, extra_exons) = if self.flat_exons.len() < u32::MAX as usize
            {
                let off = self.flat_exons.len() as u32;
                self.flat_exons.push((start, end));
                (off, 1u32, Vec::new())
            } else {
                (0u32, 0u32, vec![(start, end)])
            };
            let new_idx = self.txs.len() as u32;
            self.txs.push(TxAccum {
                tx_id,
                chrom_id,
                gene_id,
                gene_name_id,
                strand,
                is_basic: attrs.is_basic,
                tsl: tsl_num,
                exon_offset,
                exon_len,
                extra_exons,
            });
            self.tx_index.insert(&self.txs, new_idx);
            self.last_tx = Some(new_idx);
        }
        Ok(())
    }
}

/// Remove any element of sorted `target` that appears in sorted `excluded_sorted`.
fn retain_not_in_sorted(target: &mut Vec<u32>, excluded_sorted: &[u32]) {
    if excluded_sorted.is_empty() || target.is_empty() {
        return;
    }
    let mut ex_idx = 0usize;
    let ex_len = excluded_sorted.len();
    target.retain(|&x| {
        while ex_idx < ex_len && excluded_sorted[ex_idx] < x {
            ex_idx += 1;
        }
        !(ex_idx < ex_len && excluded_sorted[ex_idx] == x)
    });
}

/// Load a GTF2.2 file (plain `.gtf` or gzip-compressed `.gtf.gz`).
pub fn load_gtf_file(path: &Path, opts: &GtfOptions) -> Result<RefSet> {
    let mut file = File::open(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut magic = [0u8; 2];
    let n = file.read(&mut magic)?;
    drop(file);

    let file = File::open(path).map_err(|source| LangurError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    if n == 2 && magic == [0x1F, 0x8B] {
        let dec = MultiGzDecoder::new(file);
        load_gtf_reader(BufReader::with_capacity(256 * 1024, dec), opts)
    } else {
        load_gtf_reader(BufReader::with_capacity(256 * 1024, file), opts)
    }
}

/// Parse GTF2.2 exon records from any buffered reader.
pub fn load_gtf_reader<R: BufRead>(mut reader: R, opts: &GtfOptions) -> Result<RefSet> {
    let mut state = GtfParseState::new();
    let mut carry: Vec<u8> = Vec::with_capacity(1024);
    let mut line_no: usize = 0;

    loop {
        let avail = match reader.fill_buf() {
            Ok(buf) => buf,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e.into()),
        };
        if avail.is_empty() {
            if !carry.is_empty() {
                line_no += 1;
                state.process_line(&carry, line_no, opts)?;
                carry.clear();
            }
            break;
        }

        let mut pos = 0usize;
        if !carry.is_empty() {
            if let Some(nl) = memchr::memchr(b'\n', avail) {
                carry.extend_from_slice(&avail[..nl]);
                pos = nl + 1;
                line_no += 1;
                state.process_line(&carry, line_no, opts)?;
                carry.clear();
            } else {
                carry.extend_from_slice(avail);
                let n = avail.len();
                reader.consume(n);
                continue;
            }
        }

        while let Some(rel_nl) = memchr::memchr(b'\n', &avail[pos..]) {
            let end = pos + rel_nl;
            line_no += 1;
            state.process_line(&avail[pos..end], line_no, opts)?;
            pos = end + 1;
        }

        if pos < avail.len() {
            carry.extend_from_slice(&avail[pos..]);
        }
        let n = avail.len();
        reader.consume(n);
    }
    drop(carry);

    // Drop all lookup hash tables immediately before building `RefSet`.
    let GtfParseState {
        chroms,
        genes,
        gene_names,
        mut txs,
        tx_index,
        flat_exons,
        ..
    } = state;
    drop(tx_index);
    let chrom_names = chroms.into_strings();
    let gene_ids = genes.into_strings();
    let gene_name_table = gene_names.into_strings();

    // Group transcript indices by interned `gene_id` via CSR, preserving exact `tx_order`
    // within every gene while allowing one-gene-at-a-time aggregation with reused scratch.
    let num_genes = gene_ids.len();
    let mut gene_tx_offsets: Vec<u32> = vec![0; num_genes + 1];
    for tx in &txs {
        gene_tx_offsets[tx.gene_id as usize + 1] += 1;
    }
    for i in 0..num_genes {
        gene_tx_offsets[i + 1] += gene_tx_offsets[i];
    }
    let mut gene_tx_indices: Vec<u32> = vec![0; txs.len()];
    let mut cursors: Vec<u32> = gene_tx_offsets[..num_genes].to_vec();
    for (tx_idx, tx) in txs.iter().enumerate() {
        let g = tx.gene_id as usize;
        let dst = cursors[g] as usize;
        gene_tx_indices[dst] = tx_idx as u32;
        cursors[g] += 1;
    }
    drop(cursors);

    // Aggregate transcripts into genes one gene at a time (isolating ss_only splice sites
    // per chromosome until primary chrom locks), reusing scratch buffers across genes so
    // every `RefGene` holds exact-sized vectors with zero dead capacity.
    struct PendingSs {
        chrom_id: u32,
        exon_offset: usize,
        exon_len: usize,
        extra_exons: Vec<(u32, u32)>,
        don: Vec<u32>,
        acc: Vec<u32>,
    }

    let mut refset = RefSet {
        genes: Vec::with_capacity(num_genes),
        gene_index: FxHashMap::with_capacity_and_hasher(num_genes, Default::default()),
    };

    let mut scratch_don: Vec<u32> = Vec::new();
    let mut scratch_acc: Vec<u32> = Vec::new();
    let mut scratch_txst: Vec<u32> = Vec::new();
    let mut scratch_txen: Vec<u32> = Vec::new();
    let mut scratch_exons: Vec<(u32, u32)> = Vec::new();
    let mut scratch_pending_ss: Vec<PendingSs> = Vec::new();

    for (gid, gene_id_str) in gene_ids.into_iter().enumerate() {
        let tx_start = gene_tx_offsets[gid] as usize;
        let tx_end = gene_tx_offsets[gid + 1] as usize;
        let tx_slice = &gene_tx_indices[tx_start..tx_end];
        if tx_slice.is_empty() {
            continue;
        }

        scratch_don.clear();
        scratch_acc.clear();
        scratch_txst.clear();
        scratch_txen.clear();
        scratch_exons.clear();
        scratch_pending_ss.clear();

        let mut g_chrom_id = 0u32;
        let mut g_gene_name_id = 0u32;
        let mut g_strand = true;
        let mut g_initialized = false;
        let mut g_has_primary_tx = false;
        let mut g_tx_len_sum = 0u64;
        let mut reftx: Vec<RefTx> = if opts.basic_or_ss_only {
            Vec::new()
        } else {
            Vec::with_capacity(tx_slice.len())
        };

        for &tx_idx in tx_slice {
            let tx = &mut txs[tx_idx as usize];
            let exon_offset = tx.exon_offset as usize;
            let exon_len = tx.exon_len as usize;
            let base_exons = &flat_exons[exon_offset..exon_offset + exon_len];
            let extra_exons = std::mem::take(&mut tx.extra_exons);
            let n_exons = base_exons.len() + extra_exons.len();
            if n_exons == 0 {
                continue;
            }

            let mut tranacc: Vec<u32> = Vec::with_capacity(n_exons);
            let mut trandon: Vec<u32> = Vec::with_capacity(n_exons);
            let mut tx_len_u64: u64 = 0;
            for &(s, e) in base_exons {
                tranacc.push(s);
                trandon.push(e);
                tx_len_u64 += (e as u64) - (s as u64) + 1;
            }
            for &(s, e) in &extra_exons {
                tranacc.push(s);
                trandon.push(e);
                tx_len_u64 += (e as u64) - (s as u64) + 1;
            }
            tranacc.sort_unstable();
            trandon.sort_unstable();

            let tx_s = tranacc[0];
            let tx_e = *trandon.last().unwrap();
            let tx_len: u32 = tx_len_u64.min(u32::MAX as u64) as u32;

            let don_internal = &trandon[..trandon.len().saturating_sub(1)];
            let acc_internal = if tranacc.len() > 1 {
                &tranacc[1..]
            } else {
                &[]
            };
            let ss_only = opts.basic_or_ss_only && !tx.is_basic;

            if !g_initialized {
                g_gene_name_id = tx.gene_name_id;
                g_chrom_id = tx.chrom_id;
                g_strand = tx.strand;
                g_initialized = true;
            }

            // A gene can only reside on one chromosome (matching Whippet2)
            if g_has_primary_tx && tx.chrom_id != g_chrom_id {
                continue;
            }
            if g_gene_name_id == 0 && tx.gene_name_id != 0 {
                g_gene_name_id = tx.gene_name_id;
            }

            if ss_only && !g_has_primary_tx {
                scratch_pending_ss.push(PendingSs {
                    chrom_id: tx.chrom_id,
                    exon_offset,
                    exon_len,
                    extra_exons,
                    don: don_internal.to_vec(),
                    acc: acc_internal.to_vec(),
                });
                continue;
            }

            // Exons are tracked for all transcripts of the gene on its locked chromosome
            scratch_exons.extend_from_slice(base_exons);
            if !extra_exons.is_empty() {
                scratch_exons.extend_from_slice(&extra_exons);
            }
            scratch_don.extend_from_slice(don_internal);
            scratch_acc.extend_from_slice(acc_internal);

            if !ss_only {
                if !g_has_primary_tx {
                    g_chrom_id = tx.chrom_id;
                    g_strand = tx.strand;
                    if tx.gene_name_id != 0 {
                        g_gene_name_id = tx.gene_name_id;
                    }
                    g_has_primary_tx = true;
                    for p in scratch_pending_ss.drain(..) {
                        if p.chrom_id == g_chrom_id {
                            let p_base = &flat_exons[p.exon_offset..p.exon_offset + p.exon_len];
                            scratch_exons.extend_from_slice(p_base);
                            if !p.extra_exons.is_empty() {
                                scratch_exons.extend_from_slice(&p.extra_exons);
                            }
                            scratch_don.extend_from_slice(&p.don);
                            scratch_acc.extend_from_slice(&p.acc);
                        }
                    }
                }
                scratch_txst.push(tx_s);
                scratch_txen.push(tx_e);
                g_tx_len_sum += tx_len as u64;
                reftx.push(RefTx {
                    tx_id: std::mem::take(&mut tx.tx_id),
                    tx_start: tx_s,
                    tx_end: tx_e,
                    is_basic: tx.is_basic,
                    tsl: tx.tsl,
                    don: trandon,
                    acc: tranacc,
                    length: tx_len,
                });
            }
        }

        if !g_has_primary_tx || scratch_txst.is_empty() || scratch_txen.is_empty() {
            continue;
        }

        scratch_don.sort_unstable();
        scratch_don.dedup();
        scratch_acc.sort_unstable();
        scratch_acc.dedup();
        scratch_txst.sort_unstable();
        scratch_txst.dedup();
        scratch_txen.sort_unstable();
        scratch_txen.dedup();
        scratch_exons.sort_unstable();
        scratch_exons.dedup();

        let min_s = scratch_txst[0];
        let max_e = *scratch_txen.last().unwrap();

        // Remove any txst matching an acceptor, or txen matching a donor (Whippet2 refset.jl L274-275)
        retain_not_in_sorted(&mut scratch_txst, &scratch_acc);
        retain_not_in_sorted(&mut scratch_txen, &scratch_don);

        // Filter splice sites and exons to gene range [min_s, max_e]
        scratch_don.retain(|&x| x >= min_s && x <= max_e);
        scratch_acc.retain(|&x| x >= min_s && x <= max_e);
        scratch_exons.retain(|&(s, e)| e >= min_s && s <= max_e);

        let mean_tx_len = if reftx.is_empty() {
            0.0
        } else {
            (g_tx_len_sum as f64 / reftx.len() as f64) as f32
        };

        let idx = refset.genes.len();
        refset.gene_index.insert(gene_id_str.clone(), idx);
        refset.genes.push(RefGene {
            gene_id: gene_id_str,
            gene_name: gene_name_table[g_gene_name_id as usize].clone(),
            chrom: chrom_names[g_chrom_id as usize].clone(),
            strand: g_strand,
            don: scratch_don.clone(),
            acc: scratch_acc.clone(),
            txst: scratch_txst.clone(),
            txen: scratch_txen.clone(),
            exons: scratch_exons.clone(),
            novel_don: Vec::new(),
            novel_acc: Vec::new(),
            mean_tx_len,
            reftx,
        });
    }

    Ok(refset)
}

fn is_ascii_ws(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | b'\r' | 0x0B | 0x0C)
}

fn parse_u32_ascii(mut bytes: &[u8]) -> Option<u32> {
    if let Some(rest) = bytes.strip_prefix(b"+") {
        bytes = rest;
    }
    if bytes.is_empty() {
        return None;
    }
    let mut val: u32 = 0;
    for &b in bytes {
        let d = b.wrapping_sub(b'0');
        if d > 9 {
            return None;
        }
        val = val.checked_mul(10)?.checked_add(d as u32)?;
    }
    Some(val)
}

fn trim_quotes(mut b: &[u8]) -> &[u8] {
    while let Some(&first) = b.first() {
        if first == b'"' {
            b = &b[1..];
        } else {
            break;
        }
    }
    while let Some(&last) = b.last() {
        if last == b'"' {
            b = &b[..b.len() - 1];
        } else {
            break;
        }
    }
    b
}

fn trim_ws_bytes(mut b: &[u8]) -> &[u8] {
    while let Some(&first) = b.first() {
        if is_ascii_ws(first) {
            b = &b[1..];
        } else {
            break;
        }
    }
    while let Some(&last) = b.last() {
        if is_ascii_ws(last) {
            b = &b[..b.len() - 1];
        } else {
            break;
        }
    }
    if b.first().is_some_and(|&x| x >= 0x80) || b.last().is_some_and(|&x| x >= 0x80) {
        if let Ok(s) = std::str::from_utf8(b) {
            return s.trim().as_bytes();
        }
    }
    b
}

fn trim_end_ascii_ws(mut b: &[u8]) -> &[u8] {
    while let Some(&last) = b.last() {
        if is_ascii_ws(last) {
            b = &b[..b.len() - 1];
        } else {
            break;
        }
    }
    b
}

fn tag_has_basic(val: &[u8]) -> bool {
    if val == b"basic" {
        return true;
    }
    let mut rest = val;
    loop {
        let (tok, next) = match memchr::memchr(b',', rest) {
            Some(pos) => (&rest[..pos], Some(&rest[pos + 1..])),
            None => (rest, None),
        };
        if trim_ws_bytes(tok) == b"basic" {
            return true;
        }
        match next {
            Some(n) => rest = n,
            None => return false,
        }
    }
}

fn first_ws_token(bytes: &[u8]) -> &[u8] {
    let mut start = 0usize;
    while start < bytes.len() && is_ascii_ws(bytes[start]) {
        start += 1;
    }
    if start < bytes.len() && bytes[start] >= 0x80 {
        if let Ok(s) = std::str::from_utf8(&bytes[start..]) {
            return s.split_whitespace().next().unwrap_or("").as_bytes();
        }
    }
    let mut end = start;
    while end < bytes.len() {
        let b = bytes[end];
        if is_ascii_ws(b) {
            break;
        }
        if b >= 0x80 {
            if let Ok(s) = std::str::from_utf8(&bytes[start..]) {
                return s.split_whitespace().next().unwrap_or("").as_bytes();
            }
            break;
        }
        end += 1;
    }
    &bytes[start..end]
}

struct ParsedAttrs<'a> {
    gene_id: Option<&'a [u8]>,
    transcript_id: Option<&'a [u8]>,
    gene_name: Option<&'a [u8]>,
    tsl: Option<&'a [u8]>,
    is_basic: bool,
}

fn parse_gtf_attr_field_unicode<'a>(field: &'a [u8], out: &mut ParsedAttrs<'a>) {
    let Ok(s) = std::str::from_utf8(field) else {
        return;
    };
    let field = s.trim();
    if field.is_empty() {
        return;
    }
    let (key, val) = if let Some((k, v)) = field.split_once(char::is_whitespace) {
        (k.trim(), v.trim().trim_matches('"'))
    } else if let Some((k, v)) = field.split_once('=') {
        (k.trim(), v.trim().trim_matches('"'))
    } else {
        return;
    };
    let val_b = val.as_bytes();
    match key {
        "gene_id" => out.gene_id = Some(val_b),
        "transcript_id" => out.transcript_id = Some(val_b),
        "gene_name" => out.gene_name = Some(val_b),
        "transcript_support_level" => out.tsl = Some(val_b),
        "tag" if tag_has_basic(val_b) => out.is_basic = true,
        _ => {}
    }
}

fn parse_gtf_attributes(attrs: &[u8]) -> ParsedAttrs<'_> {
    let mut out = ParsedAttrs {
        gene_id: None,
        transcript_id: None,
        gene_name: None,
        tsl: None,
        is_basic: false,
    };

    let mut p = 0usize;
    let len = attrs.len();
    while p < len {
        while p < len && is_ascii_ws(attrs[p]) {
            p += 1;
        }
        if p >= len {
            break;
        }
        let semi = match memchr::memchr(b';', &attrs[p..]) {
            Some(off) => p + off,
            None => len,
        };
        let field = &attrs[p..semi];
        p = semi + 1;
        if field.is_empty() {
            continue;
        }
        let first = field[0];
        if first >= 0x80 {
            parse_gtf_attr_field_unicode(field, &mut out);
            continue;
        }

        // Only 5 keys are consumed: gene_id, gene_name, transcript_id, tag, transcript_support_level.
        let (key_kind, key_len): (u8, usize) = match first {
            b'g' => {
                if field.starts_with(b"gene_id") {
                    (0, 7)
                } else if field.starts_with(b"gene_name") {
                    (1, 9)
                } else {
                    continue;
                }
            }
            b't' => {
                if field.starts_with(b"transcript_id") {
                    (2, 13)
                } else if field.starts_with(b"tag") {
                    if out.is_basic {
                        continue;
                    }
                    (3, 3)
                } else if field.starts_with(b"transcript_support_level") {
                    (4, 24)
                } else {
                    continue;
                }
            }
            _ => continue,
        };

        let Some(&sep) = field.get(key_len) else {
            continue;
        };
        let val = if is_ascii_ws(sep) {
            trim_quotes(trim_ws_bytes(&field[key_len + 1..]))
        } else if sep == b'=' {
            let rest = &field[key_len + 1..];
            if rest.iter().any(|&b| b >= 0x80) {
                parse_gtf_attr_field_unicode(field, &mut out);
                continue;
            }
            let rest_trimmed = trim_end_ascii_ws(rest);
            if rest_trimmed.iter().any(|&b| is_ascii_ws(b)) {
                continue;
            }
            trim_quotes(rest_trimmed)
        } else if sep >= 0x80 {
            parse_gtf_attr_field_unicode(field, &mut out);
            continue;
        } else {
            continue;
        };

        match key_kind {
            0 => out.gene_id = Some(val),
            1 => out.gene_name = Some(val),
            2 => out.transcript_id = Some(val),
            3 => {
                if tag_has_basic(val) {
                    out.is_basic = true;
                }
            }
            4 => out.tsl = Some(val),
            _ => {}
        }
    }
    out
}

fn parse_tsl_u8(raw: Option<&[u8]>) -> u8 {
    let Some(s) = raw else {
        return 0;
    };
    match first_ws_token(s) {
        b"1" => 1,
        b"2" => 2,
        b"3" => 3,
        b"4" => 4,
        b"5" => 5,
        _ => 0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gtf_bom_par_y_comma_tags_and_basic_ss_chrom_isolation() {
        // Line 1 starts with UTF-8 BOM (\u{FEFF}); G_PAR has same transcript_id "T_PAR" on chrX and chrY;
        // G_TAG uses comma-separated `tag "MANE_Select,basic"`;
        // G_ISO has a non-basic transcript on chrY appearing BEFORE a basic transcript on chrX, plus an
        // out-of-span exon from a non-basic chrX transcript.
        let body = "\u{FEFF}chrX\tT\texon\t101\t200\t.\t+\t.\tgene_id \"G_PAR_X\"; transcript_id \"T_PAR\"; tag \"basic\";\n\
chrX\tT\texon\t401\t500\t.\t+\t.\tgene_id \"G_PAR_X\"; transcript_id \"T_PAR\"; tag \"basic\";\n\
chrY\tT\texon\t1101\t1200\t.\t+\t.\tgene_id \"G_PAR_Y\"; transcript_id \"T_PAR\"; tag \"basic\";\n\
chrY\tT\texon\t1401\t1500\t.\t+\t.\tgene_id \"G_PAR_Y\"; transcript_id \"T_PAR\"; tag \"basic\";\n\
chr1\tT\texon\t101\t200\t.\t+\t.\tgene_id \"G_TAG\"; transcript_id \"T_COMMA\"; tag \"MANE_Select,basic\";\n\
chrY\tT\texon\t9001\t9100\t.\t+\t.\tgene_id \"G_ISO\"; gene_name \"WRONG_Y\"; transcript_id \"T_ISO_Y\";\n\
chrY\tT\texon\t9301\t9400\t.\t+\t.\tgene_id \"G_ISO\"; gene_name \"WRONG_Y\"; transcript_id \"T_ISO_Y\";\n\
chrX\tT\texon\t10\t50\t.\t+\t.\tgene_id \"G_ISO\"; transcript_id \"T_ISO_X_NONBASIC\";\n\
chrX\tT\texon\t251\t300\t.\t+\t.\tgene_id \"G_ISO\"; transcript_id \"T_ISO_X_NONBASIC\";\n\
chrX\tT\texon\t101\t200\t.\t+\t.\tgene_id \"G_ISO\"; gene_name \"REAL_X\"; transcript_id \"T_ISO_X_BASIC\"; tag \"basic\";\n\
chrX\tT\texon\t401\t500\t.\t+\t.\tgene_id \"G_ISO\"; gene_name \"REAL_X\"; transcript_id \"T_ISO_X_BASIC\"; tag \"basic\";\n";

        let opts = GtfOptions {
            basic_or_ss_only: true,
            suppress_low_tsl: false,
        };
        let rs = load_gtf_reader(std::io::Cursor::new(body.as_bytes()), &opts).unwrap();

        let gx = &rs.genes[rs.gene_index["G_PAR_X"]];
        let gy = &rs.genes[rs.gene_index["G_PAR_Y"]];
        assert_eq!(gx.chrom, "chrX", "UTF-8 BOM must be stripped from first chrom");
        assert_eq!(gx.exons, vec![(101, 200), (401, 500)]);
        assert_eq!(gy.chrom, "chrY");
        assert_eq!(gy.exons, vec![(1101, 1200), (1401, 1500)]);

        let gtag = &rs.genes[rs.gene_index["G_TAG"]];
        assert_eq!(gtag.reftx.len(), 1);
        assert!(gtag.reftx[0].is_basic, "comma-separated tag \"MANE_Select,basic\" must set is_basic");

        let giso = &rs.genes[rs.gene_index["G_ISO"]];
        assert_eq!(giso.chrom, "chrX");
        assert_eq!(giso.gene_name, "REAL_X");
        // chrY splice sites (9100, 9301) and out-of-span chrX exon (10, 50) must be excluded,
        // while in-span non-basic chrX acceptor (251) and exon (251, 300) are preserved!
        assert!(!giso.don.contains(&9100) && !giso.acc.contains(&9301));
        assert!(!giso.exons.contains(&(10, 50)));
        assert!(giso.acc.contains(&251));
        assert!(giso.exons.contains(&(251, 300)));
    }
}
