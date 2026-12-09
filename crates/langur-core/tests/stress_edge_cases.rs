//! Comprehensive adversarial & property-based stress tests across all four
//! Langur subsystems: `index`, `.lidx` binary reader (`MmapIndex::open`),
//! `quant`, and `delta`.

use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use langur_core::align::{AlignConfig, StrandMode};
use langur_core::annotation::bam::BamSupplementOptions;
use langur_core::delta::{
    build_design_from_table, build_two_group_design, fit_glm_cohort, process_psi_files_glm,
    DesignSpec, GlmEventData, GlmOptions, GlmResult, Matrix,
};
use langur_core::error::LangurError;
use langur_core::events::EventConfig;
use langur_core::index::format::SECTION_ALIGN;
use langur_core::index::{
    build_index_from_files, write_exons_tsv_gz, write_paths_tsv_gz, DecoyMode, IndexBuildConfig,
    IndexHeader, MmapIndex, SectionEntry, LIDX_VERSION,
};
use langur_core::io::{quantify_batch_manifest, quantify_sample, QuantConfig};
use langur_core::quant::VbemConfig;
use langur_core::seq::revcomp;
use proptest::prelude::*;
use std::fs::{self, File};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use tempfile::TempDir;

// ---------------------------------------------------------------------------
// Shared deterministic helpers
// ---------------------------------------------------------------------------

fn proptest_cfg(default_cases: u32) -> ProptestConfig {
    let cases = std::env::var("PROPTEST_CASES")
        .ok()
        .and_then(|v| v.parse::<u32>().ok())
        .filter(|&n| n > 0)
        .unwrap_or(default_cases);
    ProptestConfig::with_cases(cases)
}

fn pseudo_dna(seed: u64, len: usize) -> Vec<u8> {
    let bases = *b"ACGT";
    let mut x = seed ^ 0x9E37_79B9_7F4A_7C15;
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        out.push(bases[((x >> 32) & 3) as usize]);
    }
    out
}

fn write_text(path: &Path, text: &str) {
    fs::write(path, text.as_bytes()).expect("write text file");
}

fn write_gz(path: &Path, bytes: &[u8]) {
    let f = File::create(path).expect("create gz");
    let mut enc = GzEncoder::new(f, Compression::fast());
    enc.write_all(bytes).expect("write gz");
    enc.finish().expect("finish gz");
}

fn read_gz_string(path: &Path) -> String {
    let f = File::open(path).expect("open gz");
    let mut dec = MultiGzDecoder::new(f);
    let mut s = String::new();
    dec.read_to_string(&mut s).expect("decompress gz");
    s
}

/// Build a small valid synthetic genome + 2-isoform cassette-exon gene + index for reuse in tests.
fn build_reference_index(dir: &Path) -> (PathBuf, Vec<u8>, Vec<u8>, Vec<u8>) {
    // chr1: 3000 bp with canonical GT-AG introns around a 3-exon gene:
    // Exon 1: 201..400 (200 bp), Exon 2 (CE): 801..900 (100 bp), Exon 3: 1301..1550 (250 bp)
    let mut seq = pseudo_dna(101, 3000);
    // Donor after exon 1 (0-based 400..402), acceptor before exon 2 (798..800)
    seq[400] = b'G';
    seq[401] = b'T';
    seq[798] = b'A';
    seq[799] = b'G';
    // Donor after exon 2 (900..902), acceptor before exon 3 (1298..1300)
    seq[900] = b'G';
    seq[901] = b'T';
    seq[1298] = b'A';
    seq[1299] = b'G';

    let fa_path = dir.join("ref.fa");
    let gtf_path = dir.join("ref.gtf");
    let idx_path = dir.join("ref.lidx");

    let fa_str = format!(">chr1\n{}\n", std::str::from_utf8(&seq).unwrap());
    write_text(&fa_path, &fa_str);

    let gtf_str = "\
chr1\ttest\texon\t201\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\"; tag \"basic\";\n\
chr1\ttest\texon\t801\t900\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\"; tag \"basic\";\n\
chr1\ttest\texon\t1301\t1550\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\"; tag \"basic\";\n\
chr1\ttest\texon\t201\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\"; gene_name \"GENE1\"; tag \"basic\";\n\
chr1\ttest\texon\t1301\t1550\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\"; gene_name \"GENE1\"; tag \"basic\";\n";
    write_text(&gtf_path, gtf_str);

    let cfg = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        decoy_mode: DecoyMode::SelectiveGenome,
        ..Default::default()
    };
    build_index_from_files(&fa_path, &gtf_path, &idx_path, &cfg).expect("build ref index");

    let mut tx_inc = Vec::new();
    tx_inc.extend_from_slice(&seq[200..400]);
    tx_inc.extend_from_slice(&seq[800..900]);
    tx_inc.extend_from_slice(&seq[1300..1550]);

    let mut tx_exc = Vec::new();
    tx_exc.extend_from_slice(&seq[200..400]);
    tx_exc.extend_from_slice(&seq[1300..1550]);

    (idx_path, seq, tx_inc, tx_exc)
}

fn assert_no_nan_or_inf_in_text(label: &str, text: &str) {
    for (lineno, line) in text.lines().enumerate() {
        for field in line.split('\t') {
            let low = field.to_ascii_lowercase();
            assert!(
                low != "nan" && low != "-nan" && low != "inf" && low != "-inf" && low != "infinity" && low != "-infinity",
                "{label}: found forbidden non-finite token '{field}' on line {}: {line}",
                lineno + 1
            );
        }
    }
}

fn assert_valid_delta_results(label: &str, results: &[GlmResult], fdr: &[f64], is_1df: bool) {
    assert_eq!(results.len(), fdr.len(), "{label}: results/fdr length mismatch");
    for (i, (r, &q)) in results.iter().zip(fdr.iter()).enumerate() {
        if !r.tested {
            continue;
        }
        assert!(
            r.dispersion.is_finite() && r.dispersion > 0.0 && r.dispersion < 1.0,
            "{label} event {i}: invalid dispersion {}",
            r.dispersion
        );
        assert!(
            r.lrt.is_finite() && r.lrt >= 0.0,
            "{label} event {i}: invalid LRT {}",
            r.lrt
        );
        assert!(
            r.pvalue.is_finite() && (0.0..=1.0).contains(&r.pvalue),
            "{label} event {i}: invalid pvalue {}",
            r.pvalue
        );
        assert!(
            q.is_finite() && (0.0..=1.0).contains(&q),
            "{label} event {i}: invalid FDR {q}"
        );
        if is_1df && r.df == 1 {
            assert!(
                r.delta_psi.is_finite(),
                "{label} event {i}: non-finite DeltaPsi {}",
                r.delta_psi
            );
            assert!(
                r.log_odds.is_finite(),
                "{label} event {i}: non-finite LogOddsRatio {}",
                r.log_odds
            );
            assert!(
                r.se.is_finite() && r.se >= 0.0,
                "{label} event {i}: invalid SE {}",
                r.se
            );
            // Exact sign agreement between DeltaPsi and LogOddsRatio:
            // Whenever either is strictly non-zero beyond floating-point dust, they cannot oppose!
            assert!(
                r.delta_psi * r.log_odds >= -1e-15,
                "{label} event {i}: sign mismatch DeltaPsi={} vs LogOddsRatio={}",
                r.delta_psi,
                r.log_odds
            );
            if r.delta_psi.abs() > 1e-12 {
                assert_eq!(
                    r.delta_psi.signum(),
                    r.log_odds.signum(),
                    "{label} event {i}: strict sign mismatch DeltaPsi={} vs LogOddsRatio={}",
                    r.delta_psi,
                    r.log_odds
                );
            }
        }
    }
}

// ===========================================================================
// 1. `index` — HOSTILE GTF & FASTA STRESS TESTS
// ===========================================================================

#[test]
fn test_index_hostile_gtf_and_fasta_edge_cases() {
    let tmp = TempDir::new().unwrap();
    let cfg = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        decoy_mode: DecoyMode::SelectiveGenome,
        ..Default::default()
    };

    // 1a. Empty FASTA & empty GTF -> clean LangurError (no panic)
    let empty_fa = tmp.path().join("empty.fa");
    let empty_gtf = tmp.path().join("empty.gtf");
    write_text(&empty_fa, "");
    write_text(&empty_gtf, "");
    assert!(build_index_from_files(&empty_fa, &empty_gtf, &tmp.path().join("e1.lidx"), &cfg).is_err());

    // Valid FASTA + empty GTF -> Err(NoMatchingGenes)
    let valid_fa = tmp.path().join("valid.fa");
    let chr1_seq = pseudo_dna(7, 2500);
    write_text(
        &valid_fa,
        &format!(">chr1\n{}\n", std::str::from_utf8(&chr1_seq).unwrap()),
    );
    let res = build_index_from_files(&valid_fa, &empty_gtf, &tmp.path().join("e2.lidx"), &cfg);
    assert!(matches!(res, Err(LangurError::NoMatchingGenes)));

    // 1b. Missing gene_id or transcript_id -> clean GtfParse error
    let no_gid = tmp.path().join("no_gid.gtf");
    write_text(&no_gid, "chr1\tsrc\texon\t10\t50\t.\t+\t.\ttranscript_id \"T1\";\n");
    assert!(matches!(
        build_index_from_files(&valid_fa, &no_gid, &tmp.path().join("ng.lidx"), &cfg),
        Err(LangurError::GtfParse { .. })
    ));

    let no_tid = tmp.path().join("no_tid.gtf");
    write_text(&no_tid, "chr1\tsrc\texon\t10\t50\t.\t+\t.\tgene_id \"G1\";\n");
    assert!(matches!(
        build_index_from_files(&valid_fa, &no_tid, &tmp.path().join("nt.lidx"), &cfg),
        Err(LangurError::GtfParse { .. })
    ));

    // 1c. Inverted interval (start > end) & 0-based start == 0 -> clean GtfParse error
    let inv_gtf = tmp.path().join("inv.gtf");
    write_text(
        &inv_gtf,
        "chr1\tsrc\texon\t200\t100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
    );
    assert!(matches!(
        build_index_from_files(&valid_fa, &inv_gtf, &tmp.path().join("inv.lidx"), &cfg),
        Err(LangurError::GtfParse { .. })
    ));

    let zero_gtf = tmp.path().join("zero.gtf");
    write_text(
        &zero_gtf,
        "chr1\tsrc\texon\t0\t50\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
    );
    assert!(matches!(
        build_index_from_files(&valid_fa, &zero_gtf, &tmp.path().join("zero.lidx"), &cfg),
        Err(LangurError::GtfParse { .. })
    ));

    // 1c-2. Exon end > chromosome length: partial overhang, fully past EOF, and u32::MAX boundary
    for (tag, start, end) in [
        ("overhang", 2450u32, 2600u32),
        ("past_eof", 3000u32, 3100u32),
        ("u32_max_span", u32::MAX - 5, u32::MAX),
        ("u32_max_point", u32::MAX, u32::MAX),
    ] {
        let oob_gtf = tmp.path().join(format!("oob_{tag}.gtf"));
        write_text(
            &oob_gtf,
            &format!(
                "chr1\tsrc\texon\t{start}\t{end}\t.\t+\t.\tgene_id \"G_OOB\"; transcript_id \"T_OOB\";\n"
            ),
        );
        let err = build_index_from_files(
            &valid_fa,
            &oob_gtf,
            &tmp.path().join(format!("oob_{tag}.lidx")),
            &cfg,
        )
        .expect_err(&format!("{tag}: end > chrom_len must fail cleanly"));
        match err {
            LangurError::Fasta(ref msg) => {
                assert!(
                    msg.contains("G_OOB") && msg.contains("chr1") && msg.contains("2500"),
                    "{tag}: expected diagnostic mentioning gene, chrom, and chrom_len, got: {msg}"
                );
            }
            other => panic!("{tag}: expected Err(LangurError::Fasta(_)), got {other:?}"),
        }
    }

    // 1d. Comprehensive hostile-but-valid GTF + FASTA:
    //   - CRLF endings, missing trailing newline, comments & blank lines
    //   - Unsorted/interleaved exons across genes & transcripts
    //   - Single-exon gene (and a 1-bp single-exon gene!)
    //   - Overlapping opposite-strand genes (+ and - sharing exact coords)
    //   - Microexons of lengths 1, 2, 3, 5, 9 bp
    //   - Chromosomes only in GTF (chrGTFOnly) and only in FASTA (chrFAOnly)
    //   - Contig shorter than k (chrTiny = 7 bp < k=13)
    //   - All-N contig (chrAllN = 400 bp of 'N')
    //   - IUPAC ambiguity bases (R,Y,S,W,K,M,B,D,H,V + lowercase)
    let mut iupac_chr = pseudo_dna(99, 1000);
    let iupac = b"RYSWKMBDHVryswkmbdhv";
    for (i, &b) in iupac.iter().enumerate() {
        iupac_chr[50 + i] = b;
        iupac_chr[300 + i] = b;
    }

    let hostile_fa = tmp.path().join("hostile.fa");
    // Deliberately CRLF and NO trailing newline on the last contig!
    let fa_body = format!(
        ">chr1 desc\r\n{}\r\n>chrFAOnly\r\n{}\r\n>chrTiny\r\nACGTACG\r\n>chrAllN\r\n{}\r\n>chrIUPAC\r\n{}",
        std::str::from_utf8(&chr1_seq).unwrap(),
        std::str::from_utf8(&pseudo_dna(55, 300)).unwrap(),
        "N".repeat(400),
        std::str::from_utf8(&iupac_chr).unwrap(),
    );
    write_text(&hostile_fa, &fa_body);

    // Deliberately CRLF, blank lines, comments, interleaved/unsorted exons, NO trailing newline!
    let gtf_body = [
        "# header comment",
        "",
        // Interleaved opposite-strand genes G_POS (+) and G_NEG (-) on chr1
        "chr1\tsrc\texon\t1201\t1350\t.\t+\t.\tgene_id \"G_POS\"; transcript_id \"TP1\";",
        "chr1\tsrc\texon\t1201\t1350\t.\t-\t.\tgene_id \"G_NEG\"; transcript_id \"TN1\";",
        "chr1\tsrc\texon\t101\t250\t.\t+\t.\tgene_id \"G_POS\"; transcript_id \"TP1\";",
        "chr1\tsrc\texon\t101\t250\t.\t-\t.\tgene_id \"G_NEG\"; transcript_id \"TN1\";",
        // Microexons of length 1, 2, 3, 5, 9 bp inside G_MICRO
        "chr1\tsrc\texon\t1501\t1650\t.\t+\t.\tgene_id \"G_MICRO\"; transcript_id \"TM1\";",
        "chr1\tsrc\texon\t1700\t1700\t.\t+\t.\tgene_id \"G_MICRO\"; transcript_id \"TM1\";", // 1 bp
        "chr1\tsrc\texon\t1750\t1751\t.\t+\t.\tgene_id \"G_MICRO\"; transcript_id \"TM1\";", // 2 bp
        "chr1\tsrc\texon\t1800\t1802\t.\t+\t.\tgene_id \"G_MICRO\"; transcript_id \"TM1\";", // 3 bp
        "chr1\tsrc\texon\t1850\t1854\t.\t+\t.\tgene_id \"G_MICRO\"; transcript_id \"TM1\";", // 5 bp
        "chr1\tsrc\texon\t1900\t1908\t.\t+\t.\tgene_id \"G_MICRO\"; transcript_id \"TM1\";", // 9 bp
        "chr1\tsrc\texon\t2001\t2200\t.\t+\t.\tgene_id \"G_MICRO\"; transcript_id \"TM1\";",
        // Skipping isoform for microexons
        "chr1\tsrc\texon\t1501\t1650\t.\t+\t.\tgene_id \"G_MICRO\"; transcript_id \"TM2\";",
        "chr1\tsrc\texon\t2001\t2200\t.\t+\t.\tgene_id \"G_MICRO\"; transcript_id \"TM2\";",
        // Single-exon gene & 1-bp single-exon gene
        "chr1\tsrc\texon\t500\t650\t.\t+\t.\tgene_id \"G_SINGLE\"; transcript_id \"TS1\";",
        "chr1\tsrc\texon\t700\t700\t.\t-\t.\tgene_id \"G_1BP\"; transcript_id \"T1BP\";",
        // Gene on contig shorter than k
        "chrTiny\tsrc\texon\t1\t7\t.\t+\t.\tgene_id \"G_TINY\"; transcript_id \"TT1\";",
        // Gene on all-N contig
        "chrAllN\tsrc\texon\t20\t120\t.\t+\t.\tgene_id \"G_ALLN\"; transcript_id \"TALLN\";",
        "chrAllN\tsrc\texon\t200\t320\t.\t+\t.\tgene_id \"G_ALLN\"; transcript_id \"TALLN\";",
        // Gene on IUPAC contig
        "chrIUPAC\tsrc\texon\t40\t140\t.\t+\t.\tgene_id \"G_IUPAC\"; transcript_id \"TI1\";",
        "chrIUPAC\tsrc\texon\t280\t380\t.\t+\t.\tgene_id \"G_IUPAC\"; transcript_id \"TI1\";",
        // Gene on chromosome missing from FASTA (no trailing newline!)
        "chrGTFOnly\tsrc\texon\t10\t200\t.\t+\t.\tgene_id \"G_MISSING_CHR\"; transcript_id \"TMISS\";",
    ]
    .join("\r\n");
    let hostile_gtf = tmp.path().join("hostile.gtf");
    write_text(&hostile_gtf, &gtf_body);

    let out_idx = tmp.path().join("hostile.lidx");
    let stats = build_index_from_files(&hostile_fa, &hostile_gtf, &out_idx, &cfg)
        .expect("hostile-but-valid GTF+FASTA must build cleanly");
    assert_eq!(stats.num_genes, 8, "expected 8 genes on FASTA-present chroms");

    let idx = MmapIndex::open(&out_idx).expect("hostile index must open cleanly");
    assert_eq!(idx.genes().len(), 8);

    // Also ensure auxiliary TSV writers never panic on 1-bp / all-N / IUPAC genes
    write_exons_tsv_gz(&tmp.path().join("hostile.exons.tsv.gz"), &idx).expect("exons tsv");
    write_paths_tsv_gz(&tmp.path().join("hostile.paths.tsv.gz"), &idx).expect("paths tsv");

    // 1e. Only all-N contig (zero minimizers overall!) must still build & open cleanly
    let only_n_fa = tmp.path().join("only_n.fa");
    let only_n_gtf = tmp.path().join("only_n.gtf");
    write_text(&only_n_fa, &format!(">chrN\n{}\n", "N".repeat(200)));
    write_text(
        &only_n_gtf,
        "chrN\tsrc\texon\t10\t80\t.\t+\t.\tgene_id \"GN\"; transcript_id \"TN\";\n\
         chrN\tsrc\texon\t120\t190\t.\t+\t.\tgene_id \"GN\"; transcript_id \"TN\";\n",
    );
    let only_n_idx = tmp.path().join("only_n.lidx");
    build_index_from_files(&only_n_fa, &only_n_gtf, &only_n_idx, &cfg)
        .expect("all-N index with 0 minimizers must build cleanly");
    let n_idx = MmapIndex::open(&only_n_idx).expect("all-N index must open cleanly");
    assert_eq!(n_idx.header().num_min_keys, 0);
}

proptest! {
    #![proptest_config(proptest_cfg(32))]
    #[test]
    fn prop_index_hostile_gtf_fasta_never_panics(
        chrom_len in 1usize..400,
        seq_bytes in prop::collection::vec(prop::sample::select(vec![
            b'A', b'C', b'G', b'T', b'N', b'a', b'c', b'g', b't', b'n',
            b'R', b'Y', b'S', b'W', b'K', b'M', b'B', b'D', b'H', b'V'
        ]), 1..400),
        exons in prop::collection::vec((0u32..450, 0u32..450, any::<bool>(), 0u8..3), 0..12),
    ) {
        let tmp = TempDir::new().unwrap();
        let fa_path = tmp.path().join("fuzz.fa");
        let gtf_path = tmp.path().join("fuzz.gtf");
        let idx_path = tmp.path().join("fuzz.lidx");

        let len = chrom_len.min(seq_bytes.len()).max(1);
        let fa_text = format!(">chr1\n{}\n", std::str::from_utf8(&seq_bytes[..len]).unwrap());
        fs::write(&fa_path, fa_text).unwrap();

        let mut gtf = String::new();
        for (i, &(s, e, strand, tx_num)) in exons.iter().enumerate() {
            let st = if strand { '+' } else { '-' };
            let gid = format!("G{}", i % 2);
            let tid = format!("T{}_{}", i % 2, tx_num);
            gtf.push_str(&format!(
                "chr1\tfuzz\texon\t{s}\t{e}\t.\t{st}\t.\tgene_id \"{gid}\"; transcript_id \"{tid}\";\n"
            ));
        }
        fs::write(&gtf_path, gtf).unwrap();

        let cfg = IndexBuildConfig {
            minimizer_k: 9,
            minimizer_w: 3,
            decoy_mode: DecoyMode::SelectiveGenome,
            ..Default::default()
        };
        if let Ok(_stats) = build_index_from_files(&fa_path, &gtf_path, &idx_path, &cfg) {
            let opened = MmapIndex::open(&idx_path);
            prop_assert!(opened.is_ok(), "built index failed to open: {:?}", opened.err());
        }
    }
}

// ===========================================================================
// 2. `.lidx` BINARY READER (`MmapIndex::open`) CORRUPTION & FUZZ TESTS
// ===========================================================================

fn recompute_header_crc(raw: &mut [u8]) {
    let hdr_len = std::mem::size_of::<IndexHeader>();
    let mut hdr: IndexHeader = *bytemuck::from_bytes(&raw[..hdr_len]);
    let table_bytes = (hdr.section_count as usize) * std::mem::size_of::<SectionEntry>();
    hdr.header_crc32 = 0;
    let mut hasher = crc32fast::Hasher::new();
    hasher.update(bytemuck::bytes_of(&hdr));
    hasher.update(&raw[hdr_len..hdr_len + table_bytes]);
    hdr.header_crc32 = hasher.finalize();
    raw[..hdr_len].copy_from_slice(bytemuck::bytes_of(&hdr));
}

fn assert_invalid_index(label: &str, path: &Path) {
    let res = MmapIndex::open(path);
    assert!(
        matches!(res, Err(LangurError::InvalidIndex(_))),
        "{label}: expected Err(LangurError::InvalidIndex(_)), got {:?}",
        res.err()
    );
}

#[test]
fn test_lidx_targeted_corruption_always_returns_invalid_index() {
    let tmp = TempDir::new().unwrap();
    let (valid_idx_path, _, _, _) = build_reference_index(tmp.path());
    let valid_bytes = fs::read(&valid_idx_path).unwrap();
    let hdr_len = std::mem::size_of::<IndexHeader>();
    let entry_len = std::mem::size_of::<SectionEntry>();

    // 2a. 0-byte file
    let p_zero = tmp.path().join("zero.lidx");
    fs::write(&p_zero, []).unwrap();
    assert_invalid_index("0-byte file", &p_zero);

    // 2b. Truncated header (1 byte, 16 bytes, hdr_len - 1)
    for &cut in &[1usize, 16, hdr_len - 1] {
        let p = tmp.path().join(format!("trunc_{cut}.lidx"));
        fs::write(&p, &valid_bytes[..cut]).unwrap();
        assert_invalid_index(&format!("truncated header ({cut}B)"), &p);
    }

    // 2c. Wrong magic bytes
    {
        let mut bad = valid_bytes.clone();
        bad[0..8].copy_from_slice(b"BADMAGIC");
        recompute_header_crc(&mut bad);
        let p = tmp.path().join("bad_magic.lidx");
        fs::write(&p, &bad).unwrap();
        assert_invalid_index("wrong magic", &p);
    }

    // 2d. Unsupported format version
    for bad_ver in [0u32, LIDX_VERSION + 1, 999] {
        let mut bad = valid_bytes.clone();
        let mut hdr: IndexHeader = *bytemuck::from_bytes(&bad[..hdr_len]);
        hdr.format_version = bad_ver;
        bad[..hdr_len].copy_from_slice(bytemuck::bytes_of(&hdr));
        recompute_header_crc(&mut bad);
        let p = tmp.path().join(format!("bad_ver_{bad_ver}.lidx"));
        fs::write(&p, &bad).unwrap();
        assert_invalid_index(&format!("unsupported version {bad_ver}"), &p);
    }

    // 2e. Out-of-bounds & overflowing section offsets / lengths (with valid header CRC!)
    {
        let mut bad = valid_bytes.clone();
        let mut e0: SectionEntry = *bytemuck::from_bytes(&bad[hdr_len..hdr_len + entry_len]);
        e0.byte_offset = u64::MAX - (SECTION_ALIGN - 1);
        e0.byte_len = 128;
        bad[hdr_len..hdr_len + entry_len].copy_from_slice(bytemuck::bytes_of(&e0));
        recompute_header_crc(&mut bad);
        let p = tmp.path().join("overflow_sec.lidx");
        fs::write(&p, &bad).unwrap();
        assert_invalid_index("overflowing section offset+len", &p);
    }
    {
        let mut bad = valid_bytes.clone();
        let mut e0: SectionEntry = *bytemuck::from_bytes(&bad[hdr_len..hdr_len + entry_len]);
        e0.byte_len = (valid_bytes.len() as u64) + 64;
        bad[hdr_len..hdr_len + entry_len].copy_from_slice(bytemuck::bytes_of(&e0));
        recompute_header_crc(&mut bad);
        let p = tmp.path().join("oob_sec.lidx");
        fs::write(&p, &bad).unwrap();
        assert_invalid_index("OOB section length", &p);
    }

    // 2f. Unaligned section offset (with valid header CRC!)
    {
        let mut bad = valid_bytes.clone();
        let mut e0: SectionEntry = *bytemuck::from_bytes(&bad[hdr_len..hdr_len + entry_len]);
        e0.byte_offset += 1;
        bad[hdr_len..hdr_len + entry_len].copy_from_slice(bytemuck::bytes_of(&e0));
        recompute_header_crc(&mut bad);
        let p = tmp.path().join("unaligned_sec.lidx");
        fs::write(&p, &bad).unwrap();
        assert_invalid_index("unaligned section offset", &p);
    }

    // 2g. Header-overlapping section offset (byte_offset == 0, aligned!)
    {
        let mut bad = valid_bytes.clone();
        let mut e0: SectionEntry = *bytemuck::from_bytes(&bad[hdr_len..hdr_len + entry_len]);
        e0.byte_offset = 0;
        bad[hdr_len..hdr_len + entry_len].copy_from_slice(bytemuck::bytes_of(&e0));
        recompute_header_crc(&mut bad);
        let p = tmp.path().join("overlap_hdr.lidx");
        fs::write(&p, &bad).unwrap();
        assert_invalid_index("header-overlapping section offset", &p);
    }

    // 2h. Flipped payload byte (CRC32 failure on payload!)
    {
        let mut bad = valid_bytes.clone();
        // Flip a byte well inside the payload (past header + all section entries)
        let payload_start = ((hdr_len + langur_core::index::SectionTag::COUNT * entry_len) + 63) & !63;
        let flip_pos = payload_start + 3;
        assert!(flip_pos < bad.len());
        bad[flip_pos] ^= 0x01;
        let p = tmp.path().join("flipped_payload.lidx");
        fs::write(&p, &bad).unwrap();
        assert_invalid_index("flipped payload byte (CRC32)", &p);
    }

    // 2i. Trailing garbage (1 byte, 64 bytes)
    for extra in [1usize, 64] {
        let mut bad = valid_bytes.clone();
        bad.extend(std::iter::repeat_n(0xAAu8, extra));
        let p = tmp.path().join(format!("trailing_{extra}.lidx"));
        fs::write(&p, &bad).unwrap();
        assert_invalid_index(&format!("trailing garbage (+{extra}B)"), &p);
    }
}

proptest! {
    #![proptest_config(proptest_cfg(64))]
    #[test]
    fn prop_lidx_random_byte_corruptions_never_panic(
        op in 0u8..4,
        pos_frac in 0usize..10000,
        xor_mask in 1u8..=255u8,
        extra_len in 1usize..128,
    ) {
        let tmp = TempDir::new().unwrap();
        let (valid_path, _, _, _) = build_reference_index(tmp.path());
        let mut bytes = fs::read(&valid_path).unwrap();
        let n = bytes.len();

        match op {
            0 => {
                // Single-byte bit flip anywhere in header, table, or payload
                let idx = pos_frac % n;
                bytes[idx] ^= xor_mask;
            }
            1 => {
                // Truncation to any prefix strictly smaller than valid length
                let cut = pos_frac % n;
                bytes.truncate(cut);
            }
            2 => {
                // Append trailing garbage
                bytes.extend(std::iter::repeat_n(xor_mask, extra_len));
            }
            _ => {
                // Random garbage file
                let cut = (pos_frac % 512).min(n);
                bytes = (0..cut).map(|i| (i as u8).wrapping_mul(31) ^ xor_mask).collect();
            }
        }

        let bad_path = tmp.path().join("fuzzed.lidx");
        fs::write(&bad_path, &bytes).unwrap();
        let res = MmapIndex::open(&bad_path);
        prop_assert!(
            matches!(res, Err(LangurError::InvalidIndex(_))),
            "expected Err(InvalidIndex) for op={op}, got {:?}",
            res.err()
        );
    }
}

// ===========================================================================
// 3. `quant` — HOSTILE FASTQS, FLAG COMBINATIONS, & DETERMINISM
// ===========================================================================

fn make_fastq_record(id: &str, seq: &[u8], plus_extra: &str, crlf: bool) -> Vec<u8> {
    let eol = if crlf { "\r\n" } else { "\n" };
    let qual = vec![b'I'; seq.len()];
    let mut out = Vec::new();
    out.extend_from_slice(format!("@{id}{eol}").as_bytes());
    out.extend_from_slice(seq);
    out.extend_from_slice(eol.as_bytes());
    out.extend_from_slice(format!("+{plus_extra}{eol}").as_bytes());
    out.extend_from_slice(&qual);
    out.extend_from_slice(eol.as_bytes());
    out
}

fn check_all_quant_outputs_finite(prefix: &Path) {
    for ext in ["psi.gz", "gene.tpm.gz", "isoform.tpm.gz", "jnc.gz", "map.gz"] {
        let p = PathBuf::from(format!("{}.{ext}", prefix.display()));
        assert!(p.exists(), "missing quant output {}", p.display());
        let txt = read_gz_string(&p);
        assert_no_nan_or_inf_in_text(ext, &txt);
    }
}

#[test]
fn test_quant_hostile_fastqs_and_errors() {
    let tmp = TempDir::new().unwrap();
    let (idx_path, _chrom, tx_inc, tx_exc) = build_reference_index(tmp.path());
    let idx = MmapIndex::open(&idx_path).unwrap();

    // 3a. 0-read empty FASTQ (plain & valid empty .gz; SE & PE)
    let empty_fq = tmp.path().join("empty.fq");
    fs::write(&empty_fq, []).unwrap();
    let empty_gz = tmp.path().join("empty.fq.gz");
    write_gz(&empty_gz, &[]);

    for (tag, r1, r2) in [
        ("empty_se_plain", &empty_fq, None),
        ("empty_se_gz", &empty_gz, None),
        ("empty_pe_plain", &empty_fq, Some(empty_fq.clone())),
        ("empty_pe_gz", &empty_gz, Some(empty_gz.clone())),
    ] {
        let out_p = tmp.path().join(tag);
        let cfg = QuantConfig {
            r1: r1.clone(),
            r2,
            out_prefix: out_p.clone(),
            bias_correct: true,
            ..Default::default()
        };
        let s = quantify_sample(&idx, &cfg)
            .unwrap_or_else(|e| panic!("{tag}: 0-read FASTQ should succeed, got error: {e}"));
        assert_eq!(s.total_reads, 0);
        assert_eq!(s.mapped_reads, 0);
        check_all_quant_outputs_finite(&out_p);
    }

    // 3b. Mismatched R1/R2 mate counts -> clean Err
    let r1_2 = tmp.path().join("r1_2.fq");
    let r2_1 = tmp.path().join("r2_1.fq");
    let mut b2 = make_fastq_record("rd1", &tx_inc[0..80], "", false);
    b2.extend_from_slice(&make_fastq_record("rd2", &tx_inc[10..90], "", false));
    fs::write(&r1_2, &b2).unwrap();
    fs::write(&r2_1, make_fastq_record("rd1", &revcomp(&tx_inc[120..200]), "", false)).unwrap();

    let cfg_mm1 = QuantConfig {
        r1: r1_2.clone(),
        r2: Some(r2_1.clone()),
        out_prefix: tmp.path().join("mm1"),
        ..Default::default()
    };
    assert!(quantify_sample(&idx, &cfg_mm1).is_err(), "R1 > R2 count must fail cleanly");

    let cfg_mm2 = QuantConfig {
        r1: r2_1.clone(),
        r2: Some(r1_2.clone()),
        out_prefix: tmp.path().join("mm2"),
        ..Default::default()
    };
    assert!(quantify_sample(&idx, &cfg_mm2).is_err(), "R1 < R2 count must fail cleanly");

    // 3c. Corrupt / truncated `.fastq.gz` -> clean Err (never panic!)
    let valid_gz = tmp.path().join("valid.fq.gz");
    let mut many_reads = Vec::new();
    for i in 0..50 {
        many_reads.extend_from_slice(&make_fastq_record(
            &format!("r{i}"),
            &tx_inc[..100],
            "extra_plus_header",
            false,
        ));
    }
    write_gz(&valid_gz, &many_reads);
    let gz_bytes = fs::read(&valid_gz).unwrap();

    // Truncate gzip mid-stream
    let trunc_gz = tmp.path().join("trunc.fq.gz");
    fs::write(&trunc_gz, &gz_bytes[..gz_bytes.len() / 2]).unwrap();
    let cfg_tgz = QuantConfig {
        r1: trunc_gz.clone(),
        out_prefix: tmp.path().join("tgz_out"),
        ..Default::default()
    };
    assert!(
        quantify_sample(&idx, &cfg_tgz).is_err(),
        "truncated .fastq.gz must return an error"
    );

    // Random garbage with gzip magic header
    let corrupt_gz = tmp.path().join("corrupt.fq.gz");
    fs::write(&corrupt_gz, [0x1F, 0x8B, 0x08, 0x00, 0xDE, 0xAD, 0xBE, 0xEF, 0xFF]).unwrap();
    let cfg_cgz = QuantConfig {
        r1: corrupt_gz.clone(),
        out_prefix: tmp.path().join("cgz_out"),
        ..Default::default()
    };
    assert!(
        quantify_sample(&idx, &cfg_cgz).is_err(),
        "corrupt .fastq.gz must return an error"
    );

    // 3d. Hostile read contents: 1 bp, 5 bp, 16 bp, 300 bp, 1000 bp, all-N, lowercase + IUPAC,
    //     custom `+header`, CRLF endings, AND missing trailing newline on final quality line!
    let mut hostile_fq_bytes = Vec::new();
    hostile_fq_bytes.extend_from_slice(&make_fastq_record("len1", b"A", "custom_plus_1", true));
    hostile_fq_bytes.extend_from_slice(&make_fastq_record("len5", b"ACGTA", "custom_plus_5", true));
    hostile_fq_bytes.extend_from_slice(&make_fastq_record("len16", &tx_inc[0..16], "plus16", true));
    hostile_fq_bytes.extend_from_slice(&make_fastq_record("allN", &[b'N'; 100], "plusN", true));
    // Lowercase + IUPAC mixed with valid sequence
    let mut mix: Vec<u8> = tx_inc[0..100].iter().map(|b| b.to_ascii_lowercase()).collect();
    for (k, &b) in b"ryswkmbdhvRYSWKMBDHV".iter().enumerate() {
        mix[k] = b;
    }
    hostile_fq_bytes.extend_from_slice(&make_fastq_record("iupac_lc", &mix, "plus_iupac", true));
    // Long reads (300 bp & 1000 bp)
    hostile_fq_bytes.extend_from_slice(&make_fastq_record("len300", &tx_inc[0..300], "p300", true));
    let mut long1000 = tx_inc.clone();
    long1000.extend_from_slice(&pseudo_dna(33, 1000 - tx_inc.len()));
    hostile_fq_bytes.extend_from_slice(&make_fastq_record("len1000", &long1000, "p1000", true));
    // Normal junction-spanning reads (inclusion & exclusion)
    for j in 0..10 {
        hostile_fq_bytes.extend_from_slice(&make_fastq_record(
            &format!("inc_{j}"),
            &tx_inc[150 + j..250 + j],
            "plus_inc",
            true,
        ));
        hostile_fq_bytes.extend_from_slice(&make_fastq_record(
            &format!("exc_{j}"),
            &tx_exc[150 + j..250 + j],
            "plus_exc",
            true,
        ));
    }
    // Strip final `\r\n` to test missing trailing newline!
    while hostile_fq_bytes.ends_with(b"\n") || hostile_fq_bytes.ends_with(b"\r") {
        hostile_fq_bytes.pop();
    }

    let hostile_fq = tmp.path().join("hostile.fq");
    fs::write(&hostile_fq, &hostile_fq_bytes).unwrap();

    // Test every requested flag combination on SE hostile FASTQ:
    //   - SE + --biascorrect
    //   - --circ
    //   - --sam (verified via emit_sam: true; writes SAM header+records to stdout without panic)
    //   - --use-em
    //   - --gibbs-samples 0
    //   - --no-stack-filter
    //   - --stranded / --stranded-reverse / --pair-same-strand
    let flag_combos: Vec<(&str, QuantConfig)> = vec![
        (
            "se_bias_circ_em_nogibbs_nostack",
            QuantConfig {
                r1: hostile_fq.clone(),
                out_prefix: tmp.path().join("c1"),
                bias_correct: true,
                align: AlignConfig {
                    allow_circ: true,
                    strand_mode: StrandMode::ForwardFR,
                    ..Default::default()
                },
                vbem: VbemConfig {
                    use_em: true,
                    ..Default::default()
                },
                events: EventConfig {
                    allow_circ: true,
                    gibbs_samples: 0,
                    stack_filter: false,
                    ..Default::default()
                },
                ..Default::default()
            },
        ),
        (
            "se_rev_strand_sam",
            QuantConfig {
                r1: hostile_fq.clone(),
                out_prefix: tmp.path().join("c2"),
                emit_sam: true,
                align: AlignConfig {
                    strand_mode: StrandMode::ReverseRF,
                    pair_is_rc: false,
                    ..Default::default()
                },
                ..Default::default()
            },
        ),
        (
            "se_unstranded_sam_mapped",
            QuantConfig {
                r1: hostile_fq.clone(),
                out_prefix: tmp.path().join("c3"),
                emit_sam: true,
                align: AlignConfig {
                    strand_mode: StrandMode::Unstranded,
                    allow_circ: true,
                    ..Default::default()
                },
                events: EventConfig {
                    allow_circ: true,
                    ..Default::default()
                },
                ..Default::default()
            },
        ),
    ];

    for (name, cfg) in flag_combos {
        let out_p = cfg.out_prefix.clone();
        let s = quantify_sample(&idx, &cfg)
            .unwrap_or_else(|e| panic!("flag combo {name} failed: {e}"));
        assert_eq!(s.total_reads, 27);
        check_all_quant_outputs_finite(&out_p);
    }

    // 3e. Only ultra-short (< k) + all-N reads with --biascorrect must succeed cleanly with 0 mapped and zero NaN
    let tiny_only_fq = tmp.path().join("tiny_only.fq");
    let mut tiny_bytes = make_fastq_record("s1", b"A", "", false);
    tiny_bytes.extend_from_slice(&make_fastq_record("s5", b"ACGTA", "", false));
    tiny_bytes.extend_from_slice(&make_fastq_record("sn", &[b'N'; 50], "", false));
    fs::write(&tiny_only_fq, &tiny_bytes).unwrap();
    let tiny_out = tmp.path().join("tiny_out");
    let s_tiny = quantify_sample(
        &idx,
        &QuantConfig {
            r1: tiny_only_fq,
            out_prefix: tiny_out.clone(),
            bias_correct: true,
            ..Default::default()
        },
    )
    .expect("ultra-short + all-N + --biascorrect must succeed");
    assert_eq!(s_tiny.total_reads, 3);
    assert_eq!(s_tiny.mapped_reads, 0);
    check_all_quant_outputs_finite(&tiny_out);

    // 3f. Malformed FASTQ (truncated record & seq/qual length mismatch) & PE truncated gzip -> clean Err
    let bad_len_fq = tmp.path().join("bad_len.fq");
    write_text(&bad_len_fq, "@r1\nACGTACGT\n+\nIIII\n");
    assert!(
        quantify_sample(
            &idx,
            &QuantConfig {
                r1: bad_len_fq,
                out_prefix: tmp.path().join("bad_len_out"),
                ..Default::default()
            }
        )
        .is_err(),
        "seq/qual length mismatch must fail cleanly"
    );

    let trunc_rec_fq = tmp.path().join("trunc_rec.fq");
    write_text(&trunc_rec_fq, "@r1\nACGTACGT\n+\n");
    assert!(
        quantify_sample(
            &idx,
            &QuantConfig {
                r1: trunc_rec_fq,
                out_prefix: tmp.path().join("trunc_rec_out"),
                ..Default::default()
            }
        )
        .is_err(),
        "truncated FASTQ record must fail cleanly"
    );

    assert!(
        quantify_sample(
            &idx,
            &QuantConfig {
                r1: valid_gz,
                r2: Some(trunc_gz),
                out_prefix: tmp.path().join("pe_tgz_out"),
                ..Default::default()
            }
        )
        .is_err(),
        "PE with truncated R2 .fastq.gz must fail cleanly"
    );
}

#[test]
fn test_quant_bit_for_bit_determinism_threads_and_batch() {
    let tmp = TempDir::new().unwrap();
    let (idx_path, _chrom, tx_inc, tx_exc) = build_reference_index(tmp.path());
    let idx = MmapIndex::open(&idx_path).unwrap();

    // Build a paired-end dataset with 120 pairs (small chunks so multiple parallel chunks & waves run!)
    let mut r1_bytes = Vec::new();
    let mut r2_bytes = Vec::new();
    for i in 0..80 {
        let off = (i * 3) % (tx_inc.len() - 220);
        r1_bytes.extend_from_slice(&make_fastq_record(
            &format!("inc_{i}"),
            &tx_inc[off..off + 100],
            "",
            false,
        ));
        r2_bytes.extend_from_slice(&make_fastq_record(
            &format!("inc_{i}"),
            &revcomp(&tx_inc[off + 120..off + 220]),
            "",
            false,
        ));
    }
    for i in 0..40 {
        let off = (i * 3) % (tx_exc.len() - 220);
        r1_bytes.extend_from_slice(&make_fastq_record(
            &format!("exc_{i}"),
            &tx_exc[off..off + 100],
            "",
            false,
        ));
        r2_bytes.extend_from_slice(&make_fastq_record(
            &format!("exc_{i}"),
            &revcomp(&tx_exc[off + 120..off + 220]),
            "",
            false,
        ));
    }
    let r1_gz = tmp.path().join("det_R1.fq.gz");
    let r2_gz = tmp.path().join("det_R2.fq.gz");
    write_gz(&r1_gz, &r1_bytes);
    write_gz(&r2_gz, &r2_bytes);

    let make_cfg = |out: PathBuf| QuantConfig {
        r1: r1_gz.clone(),
        r2: Some(r2_gz.clone()),
        out_prefix: out,
        bias_correct: true,
        chunk_size: 16,
        chunks_per_wave: 4,
        ..Default::default()
    };

    let mut outputs_by_threads: Vec<(usize, Vec<(String, String)>)> = Vec::new();
    for &nt in &[1usize, 4, 16] {
        let out_p = tmp.path().join(format!("det_t{nt}"));
        let cfg = make_cfg(out_p.clone());
        let pool = rayon::ThreadPoolBuilder::new().num_threads(nt).build().unwrap();
        pool.install(|| quantify_sample(&idx, &cfg)).expect("quant failed");
        check_all_quant_outputs_finite(&out_p);

        let files: Vec<(String, String)> = ["psi.gz", "gene.tpm.gz", "isoform.tpm.gz", "jnc.gz"]
            .iter()
            .map(|ext| {
                let p = PathBuf::from(format!("{}.{ext}", out_p.display()));
                ((*ext).to_owned(), read_gz_string(&p))
            })
            .collect();
        outputs_by_threads.push((nt, files));
    }

    // Verify bit-for-bit identical decompressed outputs across -t 1, -t 4, -t 16
    let baseline = &outputs_by_threads[0].1;
    for (nt, files) in &outputs_by_threads[1..] {
        for ((ext, base_txt), (_, cur_txt)) in baseline.iter().zip(files.iter()) {
            assert_eq!(
                base_txt, cur_txt,
                "output .{ext} differed between -t 1 and -t {nt}"
            );
        }
    }

    // Verify --batch vs standalone bit-for-bit identity
    let batch_out = tmp.path().join("det_batch");
    let manifest = tmp.path().join("manifest.csv");
    write_text(
        &manifest,
        &format!(
            "sample,r1,r2,out_prefix\nS1,{},{},{}\n",
            r1_gz.display(),
            r2_gz.display(),
            batch_out.display()
        ),
    );
    let base_cfg = make_cfg(tmp.path().join("unused"));
    let res = quantify_batch_manifest(&idx, &manifest, &base_cfg).expect("batch quant");
    assert_eq!(res.len(), 1);

    for (ext, base_txt) in baseline {
        let bp = PathBuf::from(format!("{}.{ext}", batch_out.display()));
        let batch_txt = read_gz_string(&bp);
        assert_eq!(
            base_txt, &batch_txt,
            "output .{ext} differed between standalone and --batch"
        );
    }

    // Also verify `--pair-same-strand` runs cleanly on PE
    let ss_out = tmp.path().join("pe_same_strand");
    let mut ss_cfg = make_cfg(ss_out.clone());
    ss_cfg.align.pair_is_rc = false;
    ss_cfg.align.strand_mode = StrandMode::ReverseRF;
    quantify_sample(&idx, &ss_cfg).expect("PE same-strand quant");
    check_all_quant_outputs_finite(&ss_out);
}

// ===========================================================================
// 4. `delta` — NUMERICAL, DESIGN-MATRIX, & COHORT-IO STRESS TESTS
// ===========================================================================

#[allow(clippy::too_many_arguments)]
fn mk_event(
    gene: &str,
    node: usize,
    etype: &str,
    valid_idx: Vec<usize>,
    psi: Vec<f64>,
    eff_reads: Vec<f64>,
    samp_a: usize,
    samp_b: usize,
) -> GlmEventData {
    GlmEventData {
        gene: gene.to_owned(),
        node: node.to_string(),
        coord: format!("chr1:{}-{}", node * 100, node * 100 + 50),
        strand: "+".into(),
        etype: etype.to_owned(),
        complexity: 1,
        entropy: 0.5,
        valid_idx,
        psi,
        eff_reads,
        samp_a,
        samp_b,
        mean_reads_a: 50.0,
        mean_reads_b: 50.0,
    }
}

fn two_group_spec(na: usize, nb: usize) -> DesignSpec {
    let ns = na + nb;
    let mut x = Matrix::zeros(ns, 2);
    let mut mask_a = vec![false; ns];
    let mut mask_b = vec![false; ns];
    for i in 0..ns {
        x.set(i, 0, 1.0);
        if i < na {
            x.set(i, 1, 1.0);
            mask_a[i] = true;
        } else {
            mask_b[i] = true;
        }
    }
    DesignSpec {
        files: (0..ns).map(|i| PathBuf::from(format!("s{i}.psi.gz"))).collect(),
        sample_names: (0..ns).map(|i| format!("s{i}")).collect(),
        x,
        col_names: vec!["(Intercept)".into(), "A_vs_B".into()],
        col_factors: Vec::new(),
        test_cols: vec![1],
        is_two_group: true,
        group_a_mask: mask_a,
        group_b_mask: mask_b,
        group_a_label: "A".into(),
        group_b_label: "B".into(),
        test_label: "A_vs_B".into(),
        is_continuous_test: false,
    }
}

#[test]
fn test_delta_numerical_edge_cases_and_eb_fallback() {
    // 3 vs 3 with < 20 polymorphic events per stratum (tests EB fallback path!)
    let design = two_group_spec(3, 3);
    let all6 = vec![0, 1, 2, 3, 4, 5];

    let events = vec![
        // Constitutive all-0 and all-1
        mk_event("G0", 1, "CE", all6.clone(), vec![0.0; 6], vec![50.0; 6], 3, 3),
        mk_event("G1", 2, "CE", all6.clone(), vec![1.0; 6], vec![50.0; 6], 3, 3),
        // Complete separation [0,0,0] vs [1,1,1] and reverse [1,1,1] vs [0,0,0]
        mk_event("G2", 3, "CE", all6.clone(), vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], vec![40.0; 6], 3, 3),
        mk_event("G3", 4, "CE", all6.clone(), vec![1.0, 1.0, 1.0, 0.0, 0.0, 0.0], vec![40.0; 6], 3, 3),
        // Extreme depths: 1 read vs 10^6 reads
        mk_event("G4", 5, "CE", all6.clone(), vec![0.2, 0.25, 0.3, 0.7, 0.75, 0.8], vec![1.0, 1.0, 1.0, 1.0, 1.0, 1.0], 3, 3),
        mk_event("G5", 6, "CE", all6.clone(), vec![0.2, 0.25, 0.3, 0.7, 0.75, 0.8], vec![1e6; 6], 3, 3),
        mk_event("G6", 7, "CE", all6.clone(), vec![0.1, 0.2, 0.3, 0.8, 0.9, 0.85], vec![1.0, 1e6, 5.0, 1e6, 1.0, 10.0], 3, 3),
        // Complete separation at 10^6 depth!
        mk_event("G7", 8, "CE", all6.clone(), vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], vec![1e6; 6], 3, 3),
        // Partial NA missingness (only 1 valid sample in A, 2 in B)
        mk_event("G8", 9, "CE", vec![0, 3, 5], vec![0.15, 0.85, 0.80], vec![30.0, 45.0, 50.0], 1, 2),
        // UTR events (< 20 so UTR stratum triggers EB fallback!)
        mk_event("G9", 10, "TS", all6.clone(), vec![0.3, 0.35, 0.4, 0.6, 0.65, 0.7], vec![80.0; 6], 3, 3),
        mk_event("G10", 11, "TE", all6.clone(), vec![0.8, 0.82, 0.78, 0.2, 0.22, 0.18], vec![80.0; 6], 3, 3),
    ];

    let (results, fdr, _prior) = fit_glm_cohort(&events, &design, &GlmOptions::default());
    assert_valid_delta_results("3v3_edge_cases", &results, &fdr, true);

    // Check separation directions strictly
    assert!(results[2].delta_psi < -0.9 && results[2].log_odds < 0.0);
    assert!(results[3].delta_psi > 0.9 && results[3].log_odds > 0.0);
    assert!(results[7].delta_psi < -0.9 && results[7].log_odds < 0.0);
    // Constitutive all-0 and all-1 must have LRT ~ 0 and Pvalue ~ 1
    assert!(results[0].pvalue > 0.99 && results[1].pvalue > 0.99);

    // 1-vs-1 unreplicated design (-s 1)
    let design_1v1 = two_group_spec(1, 1);
    let ev_1v1 = vec![
        mk_event("U1", 1, "CE", vec![0, 1], vec![0.1, 0.9], vec![50.0, 50.0], 1, 1),
        mk_event("U2", 2, "CE", vec![0, 1], vec![0.0, 0.0], vec![50.0, 50.0], 1, 1),
        mk_event("U3", 3, "CE", vec![0, 1], vec![0.0, 1.0], vec![1e6, 1e6], 1, 1),
        mk_event("U4", 4, "CE", vec![0, 1], vec![0.5, 0.5], vec![1.0, 1.0], 1, 1),
    ];
    let (res_1v1, fdr_1v1, _) = fit_glm_cohort(&ev_1v1, &design_1v1, &GlmOptions::default());
    assert_valid_delta_results("1v1_unreplicated", &res_1v1, &fdr_1v1, true);
}

#[test]
fn test_delta_collinear_constant_and_outlier_covariates() {
    let tmp = TempDir::new().unwrap();

    // Create 6 valid .psi.gz files with 5 events (including malformed Inf_Var values!)
    let hdr = "Gene\tNode\tCoord\tStrand\tType\tPsi\tCI_Width\tCI_Lo,Hi\tTotal_Reads\tComplexity\tEntropy\tInc_Paths\tExc_Paths\tEdges\tInf_Var\n";
    let psi_vals = [
        [0.10, 0.15, 0.20, 0.80, 0.85, 0.90], // strong signal
        [0.50, 0.52, 0.48, 0.51, 0.49, 0.50], // null
        [0.00, 0.00, 0.00, 1.00, 1.00, 1.00], // complete separation
        [0.00, 0.00, 0.00, 0.00, 0.00, 0.00], // constitutive 0
        [0.20, 0.30, 0.40, 0.60, 0.70, 0.80], // continuous trend
    ];
    // Malformed Inf_Var values across the 6 samples: 0, NaN, >1, negative, Inf, normal
    let malformed_iv = ["0", "NaN", "5.0", "-0.2", "Inf", "0.002"];

    let mut psi_paths = Vec::new();
    for s in 0..6 {
        let p = tmp.path().join(format!("s{s}.psi.gz"));
        let mut body = String::from(hdr);
        for (e, row) in psi_vals.iter().enumerate() {
            let psi = row[s];
            let iv = malformed_iv[s];
            body.push_str(&format!(
                "G{e}\t{}\tchr1:{}-{}\t+\tCE\t{psi:.4}\t0.1000\t0.0500,0.1500\t50.0\tK1\t0.500\t1-2:0.5\t1-3:0.5\t1-2:25.0\t{iv}\n",
                e + 1,
                (e + 1) * 100,
                (e + 1) * 100 + 50
            ));
        }
        write_gz(&p, body.as_bytes());
        psi_paths.push(p);
    }

    // 4a. Perfectly collinear covariates (batch == condition!) -> must drop collinear nuisance cleanly, no panic, no NaN
    let col_csv = tmp.path().join("collinear.csv");
    let mut csv = String::from("sample,file,cond,dup_cond,const_num,outlier_num,huge_offset_num\n");
    let outlier = [0.0, 1.0, 2.0, 3.0, 4.0, 1e9];
    let huge_off = [1e9, 1e9 + 1.0, 1e9 + 2.0, 1e9 + 3.0, 1e9 + 4.0, 1e9 + 5.0];
    for s in 0..6 {
        let cond = if s < 3 { "ctrl" } else { "trt" };
        csv.push_str(&format!(
            "S{s},{},{cond},{cond},42.0,{},{}\n",
            psi_paths[s].display(),
            outlier[s],
            huge_off[s]
        ));
    }
    write_text(&col_csv, &csv);

    // Case A: perfectly collinear categorical nuisance + tested factor (`~ dup_cond + cond`)
    let d_col = build_design_from_table(&col_csv, "~ dup_cond + cond", "cond", tmp.path(), "file")
        .expect("build collinear design");
    let out_col = tmp.path().join("col.diff.gz");
    let (_, res_col, fdr_col, _) =
        process_psi_files_glm(&out_col, &d_col, &GlmOptions::default()).expect("glm collinear");
    // Perfectly collinear with nuisance => unidentifiable => cleanly untested (tested=false, zero panics!)
    assert!(res_col.iter().all(|r| !r.tested));
    assert_valid_delta_results("collinear_unidentifiable", &res_col, &fdr_col, true);
    assert_no_nan_or_inf_in_text("col.diff.gz", &read_gz_string(&out_col));

    // Case B: constant continuous nuisance + tested condition (`~ const_num + cond`)
    let d_const_nuis =
        build_design_from_table(&col_csv, "~ const_num + cond", "cond", tmp.path(), "file")
            .expect("build const nuisance design");
    let out_cn = tmp.path().join("const_nuis.diff.gz");
    let (_, res_cn, fdr_cn, _) =
        process_psi_files_glm(&out_cn, &d_const_nuis, &GlmOptions::default())
            .expect("glm const nuisance");
    assert!(res_cn.iter().all(|r| r.tested), "cond must remain identifiable when nuisance is constant");
    assert_valid_delta_results("const_nuis", &res_cn, &fdr_cn, true);
    assert_no_nan_or_inf_in_text("const_nuis.diff.gz", &read_gz_string(&out_cn));

    // Case C: constant continuous tested variable (`~ const_num`)
    let d_const_test =
        build_design_from_table(&col_csv, "~ const_num", "const_num", tmp.path(), "file")
            .expect("build const tested design");
    let out_ct = tmp.path().join("const_test.diff.gz");
    let (_, res_ct, fdr_ct, _) =
        process_psi_files_glm(&out_ct, &d_const_test, &GlmOptions::default())
            .expect("glm const test");
    assert!(res_ct.iter().all(|r| !r.tested));
    assert_valid_delta_results("const_test", &res_ct, &fdr_ct, true);

    // Case D: extreme-outlier continuous covariate (`[0, 1, 2, 3, 4, 1e9]`)
    let d_out =
        build_design_from_table(&col_csv, "~ outlier_num", "outlier_num", tmp.path(), "file")
            .expect("build outlier continuous design");
    let out_outlier = tmp.path().join("outlier.diff.gz");
    let (_, res_out, fdr_out, _) =
        process_psi_files_glm(&out_outlier, &d_out, &GlmOptions::default())
            .expect("glm outlier continuous");
    assert!(res_out.iter().any(|r| r.tested), "outlier continuous covariate must be testable");
    assert_valid_delta_results("outlier_continuous", &res_out, &fdr_out, true);
    assert_no_nan_or_inf_in_text("outlier.diff.gz", &read_gz_string(&out_outlier));

    // Case E: huge-offset continuous covariate (`[1e9, 1e9+1, ..., 1e9+5]`)
    let d_huge = build_design_from_table(
        &col_csv,
        "~ huge_offset_num",
        "huge_offset_num",
        tmp.path(),
        "file",
    )
    .expect("build huge-offset continuous design");
    let out_huge = tmp.path().join("huge_offset.diff.gz");
    let (_, res_huge, fdr_huge, _) =
        process_psi_files_glm(&out_huge, &d_huge, &GlmOptions::default())
            .expect("glm huge-offset continuous");
    assert!(
        res_huge.iter().any(|r| r.tested),
        "huge-offset continuous covariate [1e9..1e9+5] must remain identifiable and finite!"
    );
    assert_valid_delta_results("huge_offset_continuous", &res_huge, &fdr_huge, true);
    assert_no_nan_or_inf_in_text("huge_offset.diff.gz", &read_gz_string(&out_huge));
}

#[test]
fn test_delta_mismatched_events_and_truncated_psi_files() {
    let tmp = TempDir::new().unwrap();
    let hdr = "Gene\tNode\tCoord\tStrand\tType\tPsi\tCI_Width\tCI_Lo,Hi\tTotal_Reads\tComplexity\tEntropy\tInc_Paths\tExc_Paths\tEdges\tInf_Var\n";
    let row1 = "G1\t1\tchr1:100-200\t+\tCE\t0.5000\t0.1000\t0.45,0.55\t50.0\tK1\t0.500\t1-2:0.5\t1-3:0.5\t1-2:25.0\t0.002\n";
    let row2 = "G2\t2\tchr1:300-400\t+\tCE\t0.8000\t0.1000\t0.75,0.85\t50.0\tK1\t0.500\t1-2:0.8\t1-3:0.2\t1-2:40.0\t0.002\n";
    let row_diff = "G99\t9\tchr1:900-950\t+\tCE\t0.8000\t0.1000\t0.75,0.85\t50.0\tK1\t0.500\t1-2:0.8\t1-3:0.2\t1-2:40.0\t0.002\n";

    let p_a = tmp.path().join("a.psi.gz");
    let p_mismatch = tmp.path().join("mismatch.psi.gz");
    let p_trunc_rows = tmp.path().join("trunc_rows.psi.gz");
    let p_trunc_gz = tmp.path().join("trunc_gz.psi.gz");

    write_gz(&p_a, format!("{hdr}{row1}{row2}").as_bytes());
    write_gz(&p_mismatch, format!("{hdr}{row1}{row_diff}").as_bytes());
    write_gz(&p_trunc_rows, format!("{hdr}{row1}").as_bytes());

    let raw_gz = fs::read(&p_a).unwrap();
    fs::write(&p_trunc_gz, &raw_gz[..raw_gz.len() / 2]).unwrap();

    // Mismatched event sets -> clean Err
    let d_mm = build_two_group_design(vec![p_a.clone()], vec![p_mismatch], "A", "B").unwrap();
    assert!(
        process_psi_files_glm(&tmp.path().join("mm.diff.gz"), &d_mm, &GlmOptions::default()).is_err(),
        "mismatched events across .psi.gz must return error"
    );

    // Truncated rows -> clean Err
    let d_tr = build_two_group_design(vec![p_a.clone()], vec![p_trunc_rows], "A", "B").unwrap();
    assert!(
        process_psi_files_glm(&tmp.path().join("tr.diff.gz"), &d_tr, &GlmOptions::default()).is_err(),
        "truncated .psi.gz (missing rows) must return error"
    );

    // Truncated gzip stream -> clean Err
    let d_tg = build_two_group_design(vec![p_a], vec![p_trunc_gz], "A", "B").unwrap();
    assert!(
        process_psi_files_glm(&tmp.path().join("tg.diff.gz"), &d_tg, &GlmOptions::default()).is_err(),
        "corrupt/truncated gzip .psi.gz must return error"
    );
}

proptest! {
    #![proptest_config(proptest_cfg(32))]
    #[test]
    fn prop_delta_glm_never_produces_nan_or_sign_mismatch(
        psis in prop::collection::vec(0.0f64..=1.0f64, 6),
        log_depths in prop::collection::vec(0.0f64..=6.0f64, 6),
        na_mask in prop::collection::vec(any::<bool>(), 6),
    ) {
        let design = two_group_spec(3, 3);
        let mut valid_idx = Vec::new();
        let mut vpsi = Vec::new();
        let mut veff = Vec::new();
        let mut na = 0usize;
        let mut nb = 0usize;
        for s in 0..6 {
            if na_mask[s] {
                continue;
            }
            valid_idx.push(s);
            vpsi.push(psis[s]);
            veff.push(10.0f64.powf(log_depths[s]).max(1.0));
            if s < 3 { na += 1; } else { nb += 1; }
        }
        if na == 0 || nb == 0 {
            return Ok(());
        }
        let ev = mk_event("GP", 1, "CE", valid_idx, vpsi, veff, na, nb);
        let (results, fdr, _) = fit_glm_cohort(&[ev], &design, &GlmOptions::default());
        assert_valid_delta_results("prop_delta", &results, &fdr, true);
    }
}

// ===========================================================================
// 5. REPLICATE-SCALING POWER / FDR SWEEP (N = 2, 3, 5, 10 per group)
// ===========================================================================

struct PowerSweepRng(u64);

impl PowerSweepRng {
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }

    fn uniform(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64 / ((1u64 << 53) as f64)).clamp(1e-12, 1.0 - 1e-12)
    }

    fn normal(&mut self) -> f64 {
        let u1 = self.uniform();
        let u2 = self.uniform();
        (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
    }

    fn gamma(&mut self, alpha: f64) -> f64 {
        if alpha < 1.0 {
            let u = self.uniform();
            return self.gamma(alpha + 1.0) * u.powf(1.0 / alpha);
        }
        let d = alpha - 1.0 / 3.0;
        let c = 1.0 / (9.0 * d).sqrt();
        loop {
            let x = self.normal();
            let v = 1.0 + c * x;
            if v <= 0.0 {
                continue;
            }
            let v3 = v * v * v;
            let u = self.uniform();
            if u < 1.0 - 0.0331 * x * x * x * x {
                return d * v3;
            }
            if u.ln() < 0.5 * x * x + d * (1.0 - v3 + v3.ln()) {
                return d * v3;
            }
        }
    }

    fn beta(&mut self, a: f64, b: f64) -> f64 {
        let x = self.gamma(a);
        let y = self.gamma(b);
        (x / (x + y)).clamp(0.0, 1.0)
    }

    fn binomial(&mut self, n: u32, p: f64) -> u32 {
        let mut k = 0u32;
        for _ in 0..n {
            if self.uniform() < p {
                k += 1;
            }
        }
        k
    }

    fn beta_binomial_psi(&mut self, n: u32, mu: f64, m_prec: f64) -> f64 {
        let p = self.beta((mu * m_prec).max(1e-4), ((1.0 - mu) * m_prec).max(1e-4));
        (self.binomial(n, p) as f64) / (n as f64)
    }
}

#[test]
fn test_delta_replicate_scaling_power_and_fdr_n2_3_5_10() {
    // Realistic spliced Beta-Binomial cohort:
    //   - True spliced overdispersion phi = 0.03 (M = (1 - 0.03) / 0.03 = 32.333)
    //   - Depth per sample drawn uniformly from [50, 150] reads (mean = 100 reads)
    //   - 2,000 events per replicate count N in {2, 3, 5, 10}:
    //       * 1,700 true nulls (mu ~ Uniform[0.15, 0.85])
    //       * 100 true DS at |DeltaPsi| = 0.10
    //       * 100 true DS at |DeltaPsi| = 0.20
    //       * 100 true DS at |DeltaPsi| = 0.40
    let phi_true = 0.03f64;
    let m_true = (1.0 - phi_true) / phi_true;
    let n_null = 1700usize;
    let n_per_eff = 100usize;
    let effects = [0.10f64, 0.20, 0.40];
    let n_grid = [2usize, 3, 5, 10];

    let mut prev_tprs = [0.0f64; 3];

    eprintln!("\n=== Langur delta Replicate-Scaling Power / FDR Sweep (phi=0.03, mean_depth=100, 1700 null + 3x100 DS) ===");
    eprintln!("N/grp | EB_phi | Null_FPR(p<0.05) | Emp_FDR(q<=0.05) | TPR(|dPsi|=0.10) | TPR(|dPsi|=0.20) | TPR(|dPsi|=0.40)");

    for &n_rep in &n_grid {
        let mut rng = PowerSweepRng(0x2026_1128_0000_0000 ^ (n_rep as u64 * 0x9E37_79B9));
        let design = two_group_spec(n_rep, n_rep);
        let n_tot = 2 * n_rep;
        let total_ev = n_null + effects.len() * n_per_eff;
        let mut events = Vec::with_capacity(total_ev);

        // 0..n_null: true nulls
        for i in 0..n_null {
            let mu = 0.15 + 0.70 * rng.uniform();
            let mut psi = Vec::with_capacity(n_tot);
            let mut eff = Vec::with_capacity(n_tot);
            for _ in 0..n_tot {
                let d = 50 + (rng.next_u64() % 101) as u32;
                psi.push(rng.beta_binomial_psi(d, mu, m_true));
                eff.push(d as f64);
            }
            events.push(mk_event(
                &format!("NULL_{i}"),
                i + 1,
                "CE",
                (0..n_tot).collect(),
                psi,
                eff,
                n_rep,
                n_rep,
            ));
        }

        // True DS events for |DeltaPsi| in {0.10, 0.20, 0.40}
        for (ei, &dpsi) in effects.iter().enumerate() {
            for j in 0..n_per_eff {
                let lo = 0.15 + (0.70 - dpsi) * rng.uniform();
                let hi = (lo + dpsi).min(0.95);
                let (mu_a, mu_b) = if j % 2 == 0 { (hi, lo) } else { (lo, hi) };
                let mut psi = Vec::with_capacity(n_tot);
                let mut eff = Vec::with_capacity(n_tot);
                for s in 0..n_tot {
                    let d = 50 + (rng.next_u64() % 101) as u32;
                    let mu = if s < n_rep { mu_a } else { mu_b };
                    psi.push(rng.beta_binomial_psi(d, mu, m_true));
                    eff.push(d as f64);
                }
                events.push(mk_event(
                    &format!("DS_{ei}_{j}"),
                    n_null + ei * n_per_eff + j + 1,
                    "CE",
                    (0..n_tot).collect(),
                    psi,
                    eff,
                    n_rep,
                    n_rep,
                ));
            }
        }

        let (results, fdr, prior) = fit_glm_cohort(&events, &design, &GlmOptions::default());
        assert_valid_delta_results(&format!("power_sweep_N{n_rep}"), &results, &fdr, true);

        let eb_phi = 1.0 / (1.0 + prior.prior_mu.exp());
        let null_p05 = (0..n_null)
            .filter(|&i| results[i].tested && results[i].pvalue < 0.05)
            .count();
        let null_fpr = (null_p05 as f64) / (n_null as f64);

        let fp_fdr = (0..n_null)
            .filter(|&i| results[i].tested && fdr[i] <= 0.05)
            .count();

        let mut tprs = [0.0f64; 3];
        let mut total_tp = 0usize;
        for (ei, tpr_slot) in tprs.iter_mut().enumerate() {
            let start = n_null + ei * n_per_eff;
            let tp = (start..start + n_per_eff)
                .filter(|&i| results[i].tested && fdr[i] <= 0.05)
                .count();
            total_tp += tp;
            *tpr_slot = (tp as f64) / (n_per_eff as f64);
        }
        let emp_fdr = if total_tp + fp_fdr > 0 {
            (fp_fdr as f64) / ((total_tp + fp_fdr) as f64)
        } else {
            0.0
        };

        eprintln!(
            "{n_rep:>5} | {eb_phi:>6.4} | {null_fpr:>16.4} | {emp_fdr:>16.4} | {:>16.4} | {:>16.4} | {:>16.4}",
            tprs[0], tprs[1], tprs[2]
        );

        // Invariants: EB prior recovers ~0.03, empirical FDR well-controlled, monotonic power across effect sizes & N
        assert!(
            eb_phi > 0.015 && eb_phi < 0.06,
            "N={n_rep}: EB prior phi={eb_phi:.4} drifted from true 0.03"
        );
        assert!(
            emp_fdr <= 0.08,
            "N={n_rep}: empirical FDR={emp_fdr:.4} exceeded 0.08 (fp={fp_fdr}, tp={total_tp})"
        );
        assert!(
            tprs[2] >= tprs[1] && tprs[1] >= tprs[0],
            "N={n_rep}: power not monotonic across effect sizes: {tprs:?}"
        );
        for ei in 0..3 {
            assert!(
                tprs[ei] + 0.02 >= prev_tprs[ei],
                "N={n_rep}: TPR[{ei}]={:.3} dropped below previous {:.3}",
                tprs[ei],
                prev_tprs[ei]
            );
        }
        prev_tprs = tprs;
    }

    // At N=10, large & moderate effects must achieve high power
    assert!(prev_tprs[2] >= 0.98, "N=10 TPR(|dPsi|=0.40) = {:.3} < 0.98", prev_tprs[2]);
    assert!(prev_tprs[1] >= 0.85, "N=10 TPR(|dPsi|=0.20) = {:.3} < 0.85", prev_tprs[1]);
}

#[test]
fn test_milestone4_synthetic_calibration_suite() {
    use langur_core::delta::eb_posterior::compute_eb_posteriors;
    use langur_core::delta::gene_summary::compute_gene_summaries;
    use langur_core::delta::glm::is_polymorphic_event;

    // 4 synthetic regimes across N in {2, 3, 5, 10}:
    //  A) Homogeneous phi=0.03, depth 50..150, 1700 null + 3x100 DS
    //  B) Heterogeneous phi_g ~ LogNormal(med=0.03, sd_log=0.8), depth 15..250, 1700 null + 3x100 DS
    //  C) Low-dispersion shallow phi=0.005, depth 15..40, 2000 pure nulls (median zero-collapse & left-truncation check!)
    //  D) Pure-null APA-like cohort (stratify_eb=false, heterogeneous phi_g ~ LogNormal(0.02, 0.7), depth 10..80, 1500 pure nulls)
    struct Regime {
        name: &'static str,
        med_phi: f64,
        sd_log_phi: f64,
        d_lo: u32,
        d_hi: u32,
        n_null: usize,
        n_per_eff: usize,
        etype: &'static str,
        stratify: bool,
    }
    let regimes = [
        Regime { name: "A_HOMO_003", med_phi: 0.03, sd_log_phi: 0.0, d_lo: 50, d_hi: 150, n_null: 1700, n_per_eff: 100, etype: "CE", stratify: true },
        Regime { name: "B_HET_003",  med_phi: 0.03, sd_log_phi: 0.8, d_lo: 15, d_hi: 250, n_null: 1700, n_per_eff: 100, etype: "CE", stratify: true },
        Regime { name: "C_SHAL_005", med_phi: 0.005, sd_log_phi: 0.0, d_lo: 15, d_hi: 40, n_null: 2000, n_per_eff: 0, etype: "CE", stratify: true },
        Regime { name: "D_APA_NULL", med_phi: 0.02, sd_log_phi: 0.7, d_lo: 10, d_hi: 80, n_null: 1500, n_per_eff: 0, etype: "APA", stratify: false },
    ];
    let effects = [0.10f64, 0.20, 0.40];

    for reg in &regimes {
        for &n_rep in &[2usize, 3, 5, 10] {
            let mut rng = PowerSweepRng(0xCAFE_BABE_0000_0000 ^ (n_rep as u64 * 0x9E37_79B9) ^ (reg.d_lo as u64 * 131));
            let design = two_group_spec(n_rep, n_rep);
            let n_tot = 2 * n_rep;
            let mut events = Vec::with_capacity(reg.n_null + effects.len() * reg.n_per_eff);

            let draw_phi = |r: &mut PowerSweepRng| -> f64 {
                if reg.sd_log_phi == 0.0 {
                    reg.med_phi
                } else {
                    (reg.med_phi.ln() + reg.sd_log_phi * r.normal()).exp().clamp(1e-4, 0.5)
                }
            };

            for i in 0..reg.n_null {
                let mu = 0.15 + 0.70 * rng.uniform();
                let phi = draw_phi(&mut rng);
                let m_prec = (1.0 - phi) / phi;
                let mut psi = Vec::with_capacity(n_tot);
                let mut eff = Vec::with_capacity(n_tot);
                for _ in 0..n_tot {
                    let d = reg.d_lo + (rng.next_u64() % (reg.d_hi - reg.d_lo + 1) as u64) as u32;
                    psi.push(rng.beta_binomial_psi(d, mu, m_prec));
                    eff.push(d as f64);
                }
                events.push(mk_event(&format!("N_{i}"), i + 1, reg.etype, (0..n_tot).collect(), psi, eff, n_rep, n_rep));
            }
            for (ei, &dpsi) in effects.iter().enumerate() {
                for j in 0..reg.n_per_eff {
                    let lo = 0.15 + (0.70 - dpsi) * rng.uniform();
                    let hi = (lo + dpsi).min(0.95);
                    let (mu_a, mu_b) = if j % 2 == 0 { (hi, lo) } else { (lo, hi) };
                    let phi = draw_phi(&mut rng);
                    let m_prec = (1.0 - phi) / phi;
                    let mut psi = Vec::with_capacity(n_tot);
                    let mut eff = Vec::with_capacity(n_tot);
                    for s in 0..n_tot {
                        let d = reg.d_lo + (rng.next_u64() % (reg.d_hi - reg.d_lo + 1) as u64) as u32;
                        let mu = if s < n_rep { mu_a } else { mu_b };
                        psi.push(rng.beta_binomial_psi(d, mu, m_prec));
                        eff.push(d as f64);
                    }
                    events.push(mk_event(&format!("D_{ei}_{j}"), reg.n_null + ei * reg.n_per_eff + j + 1, reg.etype, (0..n_tot).collect(), psi, eff, n_rep, n_rep));
                }
            }

            let opts = GlmOptions { stratify_eb: reg.stratify, ..Default::default() };
            let (results, fdr, prior) = fit_glm_cohort(&events, &design, &opts);
            assert_valid_delta_results(&format!("{}_N{n_rep}", reg.name), &results, &fdr, true);

            let is_poly: Vec<bool> = events.iter().map(is_polymorphic_event).collect();
            let (posts, eb_prior, _) = compute_eb_posteriors(&events, &results, &is_poly, true, reg.stratify, 0.10);

            let eb_phi = 1.0 / (1.0 + prior.prior_mu.exp());
            let n_poly_null = (0..reg.n_null).filter(|&i| results[i].tested && is_poly[i]).count().max(1);
            let fpr05 = (0..reg.n_null).filter(|&i| results[i].tested && is_poly[i] && results[i].pvalue < 0.05).count() as f64 / n_poly_null as f64;
            let fpr01 = (0..reg.n_null).filter(|&i| results[i].tested && is_poly[i] && results[i].pvalue < 0.01).count() as f64 / n_poly_null as f64;
            let fp_bh = (0..reg.n_null).filter(|&i| results[i].tested && fdr[i] <= 0.05).count();
            let tot_tp = (reg.n_null..events.len()).filter(|&i| results[i].tested && fdr[i] <= 0.05).count();
            let emp_fdr = if tot_tp + fp_bh > 0 { fp_bh as f64 / (tot_tp + fp_bh) as f64 } else { 0.0 };
            let lfsr_fp = (0..reg.n_null).filter(|&i| posts[i].lfsr.is_finite() && posts[i].lfsr <= 0.05).count();
            let lfsr_tp = (reg.n_null..events.len()).filter(|&i| posts[i].lfsr.is_finite() && posts[i].lfsr <= 0.05).count();
            let lfsr_fdr = if lfsr_tp + lfsr_fp > 0 { lfsr_fp as f64 / (lfsr_tp + lfsr_fp) as f64 } else { 0.0 };

            // Global calibration invariants across ALL 4 regimes & N in {2, 3, 5, 10}:
            assert!(
                fpr05 <= 0.065 && fpr01 <= 0.018,
                "{} N={n_rep}: anti-conservative null FPR(0.05)={fpr05:.4}, FPR(0.01)={fpr01:.4} (d0={:.2}, eb_phi={eb_phi:.4})",
                reg.name, prior.df_prior
            );
            assert!(
                emp_fdr <= 0.06 && lfsr_fdr <= 0.05,
                "{} N={n_rep}: FDR inflated (BH emp_fdr={emp_fdr:.4}, LFSR fdr={lfsr_fdr:.4})",
                reg.name
            );

            if reg.n_per_eff == 0 {
                // Pure-null cohorts (shallow splicing & heterogeneous APA): zero BH FPs and pi0 >= 0.95
                assert_eq!(fp_bh, 0, "{} N={n_rep}: unexpected BH false positives on pure null", reg.name);
                assert!(
                    eb_prior.pi0() >= 0.95,
                    "{} N={n_rep}: pure null pi0={:.3} < 0.95",
                    reg.name, eb_prior.pi0()
                );
                if reg.name == "C_SHAL_005" && n_rep >= 3 {
                    // Unclamped Pass-1 trend must recover ~0.005 (not old left-truncated ~0.016!)
                    assert!(
                        (0.002..=0.008).contains(&eb_phi),
                        "C_SHAL_005 N={n_rep}: EB_phi={eb_phi:.4} drifted from true 0.005"
                    );
                }
            } else if reg.name == "B_HET_003" {
                // Heterogeneous 2v2 must NOT slam d0 to >10 (fixing the old 15.5% FDR blowup!)
                if n_rep == 2 {
                    assert!(
                        prior.df_prior <= 7.0,
                        "B_HET_003 N=2: d0={:.2} over-estimated (>7.0) on heterogeneous cohort",
                        prior.df_prior
                    );
                }
            }
        }
    }

    // Per-event-type stratified BH power & gene_summary Top_Node consistency check:
    // 1,200 pure-null RI events + 200 CE events (150 null + 50 moderate DS at |dPsi|=0.25, N=3v3).
    // Stratified BH must recover strictly more CE discoveries than pooled BH with 0 RI false positives,
    // and every gene summary must satisfy (top_fdr <= 0.05) == (num_sig_events > 0)!
    let mut rng = PowerSweepRng(0xFACE_FEED_1234_5678);
    let design = two_group_spec(3, 3);
    let m_true = (1.0 - 0.03) / 0.03;
    let mut mixed_events = Vec::new();
    for i in 0..1200usize {
        let mu = 0.20 + 0.60 * rng.uniform();
        let psi: Vec<f64> = (0..6).map(|_| rng.beta_binomial_psi(80, mu, m_true)).collect();
        mixed_events.push(mk_event(&format!("G_{}", i % 200), i + 1, "RI", (0..6).collect(), psi, vec![80.0; 6], 3, 3));
    }
    for i in 0..150usize {
        let mu = 0.20 + 0.60 * rng.uniform();
        let psi: Vec<f64> = (0..6).map(|_| rng.beta_binomial_psi(80, mu, m_true)).collect();
        mixed_events.push(mk_event(&format!("G_{i}"), 2000 + i, "CE", (0..6).collect(), psi, vec![80.0; 6], 3, 3));
    }
    for i in 0..50usize {
        let lo = 0.25 + 0.30 * rng.uniform();
        let hi = lo + 0.25;
        let psi: Vec<f64> = (0..6).map(|s| rng.beta_binomial_psi(80, if s < 3 { hi } else { lo }, m_true)).collect();
        mixed_events.push(mk_event(&format!("G_{}", 150 + i), 3000 + i, "CE", (0..6).collect(), psi, vec![80.0; 6], 3, 3));
    }

    let (res_strat, fdr_strat, _) = fit_glm_cohort(&mixed_events, &design, &GlmOptions { stratify_eb: true, ..Default::default() });
    let (_, fdr_pool, _) = fit_glm_cohort(&mixed_events, &design, &GlmOptions { stratify_eb: false, ..Default::default() });
    let ce_tp_strat = (1350..1400).filter(|&i| fdr_strat[i] <= 0.05).count();
    let ce_tp_pool = (1350..1400).filter(|&i| fdr_pool[i] <= 0.05).count();
    let ri_fp_strat = (0..1200).filter(|&i| fdr_strat[i] <= 0.05).count();
    assert!(
        ce_tp_strat > ce_tp_pool,
        "per-event-type BH should recover more CE hits ({ce_tp_strat}) than pooled BH ({ce_tp_pool}) under null RI dilution"
    );
    assert!(ri_fp_strat <= 2, "RI false positives under stratified BH = {ri_fp_strat} > 2");

    let is_poly: Vec<bool> = mixed_events.iter().map(is_polymorphic_event).collect();
    let gsum = compute_gene_summaries(&mixed_events, &res_strat, &fdr_strat, &is_poly, true, None);
    for g in &gsum {
        assert_eq!(
            g.num_sig_events > 0,
            g.top_fdr.is_finite() && g.top_fdr <= 0.05,
            "gene {} Top_FDR ({}) contradicted Num_Sig_Events ({})",
            g.gene, g.top_fdr, g.num_sig_events
        );
    }
}

// ===========================================================================
// 6. CONCATENATED MULTI-MEMBER .GZ AND BGZIP STREAMS (index, quant, delta)
// ===========================================================================

fn write_multimember_gz(path: &Path, members: &[&[u8]]) {
    let mut out = File::create(path).expect("create multi-member gz");
    for member in members {
        let mut enc = GzEncoder::new(Vec::new(), Compression::fast());
        enc.write_all(member).expect("write gz member");
        let gz = enc.finish().expect("finish gz member");
        out.write_all(&gz).expect("append gz member");
    }
    out.flush().expect("flush multi-member gz");
}

/// Write a spec-compliant multi-block BGZF (`bgzip`) file (RFC 1952 `FEXTRA` `BC` subfield + empty EOF block).
fn write_bgzip_blocks(path: &Path, blocks: &[&[u8]]) {
    use flate2::write::DeflateEncoder;
    let mut out = File::create(path).expect("create bgzip");
    let write_block = |w: &mut File, raw: &[u8]| {
        let mut def = DeflateEncoder::new(Vec::new(), Compression::fast());
        def.write_all(raw).expect("deflate bgzf");
        let cdata = def.finish().expect("finish deflate");
        let crc = crc32fast::hash(raw);
        let bsize = (18 + cdata.len() + 8 - 1) as u16;
        // 18-byte BGZF header: ID1=31, ID2=139, CM=8, FLG=4 (FEXTRA), MTIME=0, XFL=0, OS=255, XLEN=6, SI1='B', SI2='C', SLEN=2, BSIZE
        let mut hdr = [0u8; 18];
        hdr[0] = 0x1F;
        hdr[1] = 0x8B;
        hdr[2] = 0x08;
        hdr[3] = 0x04;
        hdr[9] = 0xFF;
        hdr[10] = 6;
        hdr[12] = b'B';
        hdr[13] = b'C';
        hdr[14] = 2;
        hdr[16..18].copy_from_slice(&bsize.to_le_bytes());
        w.write_all(&hdr).unwrap();
        w.write_all(&cdata).unwrap();
        w.write_all(&crc.to_le_bytes()).unwrap();
        w.write_all(&(raw.len() as u32).to_le_bytes()).unwrap();
    };
    for blk in blocks {
        write_block(&mut out, blk);
    }
    // Standard 28-byte empty BGZF EOF block
    write_block(&mut out, &[]);
    out.flush().unwrap();
}

#[test]
fn test_concatenated_multimember_gz_and_bgzip_streams() {
    let tmp = TempDir::new().unwrap();
    let mut chr1 = pseudo_dna(1001, 1500);
    chr1[400..402].copy_from_slice(b"GT");
    chr1[798..800].copy_from_slice(b"AG");
    let mut chr2 = pseudo_dna(2002, 1500);
    chr2[400..402].copy_from_slice(b"GT");
    chr2[798..800].copy_from_slice(b"AG");

    // 6a. Multi-member .fa.gz (chr1 in member 1, chr2 in member 2) + multi-member .gtf.gz
    let fa_gz = tmp.path().join("multi.fa.gz");
    let fa_m1 = format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap());
    let fa_m2 = format!(">chr2\n{}\n", std::str::from_utf8(&chr2).unwrap());
    write_multimember_gz(&fa_gz, &[fa_m1.as_bytes(), fa_m2.as_bytes()]);

    let gtf_gz = tmp.path().join("multi.gtf.gz");
    let gtf_m1 = "\
chr1\ttest\texon\t201\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\texon\t801\t1050\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n";
    let gtf_m2 = "\
chr2\ttest\texon\t201\t400\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\";\n\
chr2\ttest\texon\t801\t1050\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\";\n";
    write_multimember_gz(&gtf_gz, &[gtf_m1.as_bytes(), gtf_m2.as_bytes()]);

    let idx_path = tmp.path().join("multi.lidx");
    let cfg = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        decoy_mode: DecoyMode::SelectiveGenome,
        ..Default::default()
    };
    let stats = build_index_from_files(&fa_gz, &gtf_gz, &idx_path, &cfg)
        .expect("multi-member .fa.gz + .gtf.gz must build cleanly");
    assert_eq!(
        stats.num_chroms, 2,
        "multi-member .fa.gz truncated after member 1!"
    );
    assert_eq!(
        stats.num_genes, 2,
        "multi-member .gtf.gz truncated after member 1!"
    );
    let idx = MmapIndex::open(&idx_path).expect("open multi-member index");

    // 6b. 3-member concatenated .fastq.gz (Illumina lane concat / bgzip style)
    let mut tx1 = Vec::new();
    tx1.extend_from_slice(&chr1[200..400]);
    tx1.extend_from_slice(&chr1[800..1050]);
    let mut tx2 = Vec::new();
    tx2.extend_from_slice(&chr2[200..400]);
    tx2.extend_from_slice(&chr2[800..1050]);

    let mut fq_m1 = Vec::new();
    let mut fq_m2 = Vec::new();
    let mut fq_m3 = Vec::new();
    for i in 0..5 {
        fq_m1.extend_from_slice(&make_fastq_record(&format!("g1_a_{i}"), &tx1[50 + i..150 + i], "", false));
        fq_m2.extend_from_slice(&make_fastq_record(&format!("g2_b_{i}"), &tx2[50 + i..150 + i], "", false));
        fq_m3.extend_from_slice(&make_fastq_record(&format!("g1_c_{i}"), &tx1[150 + i..250 + i], "", false));
    }
    let fq_gz = tmp.path().join("concat_lanes.fq.gz");
    write_multimember_gz(&fq_gz, &[&fq_m1, &fq_m2, &fq_m3]);

    let out_q = tmp.path().join("multi_q");
    let q_sum = quantify_sample(
        &idx,
        &QuantConfig {
            r1: fq_gz,
            out_prefix: out_q.clone(),
            ..Default::default()
        },
    )
    .expect("3-member .fastq.gz quant must succeed");
    assert_eq!(
        q_sum.total_reads, 15,
        "3-member .fastq.gz must read all 15 reads across all 3 members"
    );
    assert_eq!(
        q_sum.mapped_reads, 15,
        "all 15 reads from members 1..3 should map across G1 and G2"
    );
    let gtpm = read_gz_string(&PathBuf::from(format!("{}.gene.tpm.gz", out_q.display())));
    assert!(gtpm.contains("G1\t") && gtpm.contains("G2\t"));
    // Both G1 (10 reads) and G2 (5 reads) must have positive counts (proving member 2 & 3 weren't dropped)
    for line in gtpm.lines().skip(1) {
        let cols: Vec<&str> = line.split('\t').collect();
        let cnt: f64 = cols[2].parse().unwrap();
        assert!(cnt > 0.0, "gene {} had zero counts from multi-member FASTQ", cols[0]);
    }

    // 6c. Multi-member .psi.gz input to `delta`
    let hdr = "Gene\tNode\tCoord\tStrand\tType\tPsi\tCI_Width\tCI_Lo,Hi\tTotal_Reads\tComplexity\tEntropy\tInc_Paths\tExc_Paths\tEdges\tInf_Var\n";
    let mut files_a = Vec::new();
    let mut files_b = Vec::new();
    for s in 0..4 {
        let is_a = s < 2;
        let p = tmp.path().join(format!("mm_{s}.psi.gz"));
        let p1 = if is_a { 0.85 } else { 0.15 };
        let p2 = if is_a { 0.20 } else { 0.80 };
        let m1 = format!(
            "{hdr}G1\t1\tchr1:100-200\t+\tCE\t{p1:.4}\t0.10\t0.1,0.9\t60.0\tK1\t0.5\t1-2:{p1:.4}\t1-3:{:.4}\t1-2:30.0\t0.002\n",
            1.0 - p1
        );
        let m2 = format!(
            "G2\t1\tchr2:100-200\t+\tCE\t{p2:.4}\t0.10\t0.1,0.9\t60.0\tK1\t0.5\t1-2:{p2:.4}\t1-3:{:.4}\t1-2:30.0\t0.002\n",
            1.0 - p2
        );
        write_multimember_gz(&p, &[m1.as_bytes(), m2.as_bytes()]);
        if is_a {
            files_a.push(p);
        } else {
            files_b.push(p);
        }
    }
    let design = build_two_group_design(files_a, files_b, "A", "B").unwrap();
    let out_diff = tmp.path().join("mm.diff.gz");
    let (evs, res, fdr, _) =
        process_psi_files_glm(&out_diff, &design, &GlmOptions::default()).expect("delta multi-member psi.gz");
    assert_eq!(
        evs.len(),
        2,
        "multi-member .psi.gz must retain events from ALL members (got {})",
        evs.len()
    );
    assert_valid_delta_results("multimember_psi", &res, &fdr, true);

    // 6d. True multi-block BGZF (`bgzip`) streams across .fa.gz, .gtf.gz, .fastq.gz, and .psi.gz!
    let bgz_fa = tmp.path().join("bgz.fa.gz");
    let bgz_gtf = tmp.path().join("bgz.gtf.gz");
    let bgz_fq = tmp.path().join("bgz.fq.gz");
    write_bgzip_blocks(&bgz_fa, &[fa_m1.as_bytes(), fa_m2.as_bytes()]);
    write_bgzip_blocks(&bgz_gtf, &[gtf_m1.as_bytes(), gtf_m2.as_bytes()]);
    write_bgzip_blocks(&bgz_fq, &[&fq_m1, &fq_m2, &fq_m3]);

    let bgz_idx_path = tmp.path().join("bgz.lidx");
    let bgz_st = build_index_from_files(&bgz_fa, &bgz_gtf, &bgz_idx_path, &cfg)
        .expect("bgzip .fa.gz + .gtf.gz must build cleanly");
    assert_eq!(bgz_st.num_chroms, 2);
    assert_eq!(bgz_st.num_genes, 2);
    let bgz_idx = MmapIndex::open(&bgz_idx_path).unwrap();
    let bgz_q = quantify_sample(
        &bgz_idx,
        &QuantConfig {
            r1: bgz_fq,
            out_prefix: tmp.path().join("bgz_q"),
            ..Default::default()
        },
    )
    .expect("bgzip .fastq.gz quant must succeed");
    assert_eq!(bgz_q.total_reads, 15);
    assert_eq!(bgz_q.mapped_reads, 15);
}

// ===========================================================================
// 7. UTF-8 BOM & MESSY REAL-WORLD --design TABLES
// ===========================================================================

#[test]
fn test_utf8_bom_and_messy_design_tables() {
    let tmp = TempDir::new().unwrap();
    let hdr = "Gene\tNode\tCoord\tStrand\tType\tPsi\tCI_Width\tCI_Lo,Hi\tTotal_Reads\tComplexity\tEntropy\tInc_Paths\tExc_Paths\tEdges\tInf_Var\n";

    // 6 samples spanning 3 condition levels (ctrl, low, high) and 2 batches ("Batch, 1", "Batch, 2")
    let psis = [0.15, 0.18, 0.45, 0.50, 0.85, 0.88];
    let mut psi_files = Vec::new();
    for (s, &pv) in psis.iter().enumerate() {
        let p = tmp.path().join(format!("s{s}.psi.gz"));
        let body = format!(
            "{hdr}G1\t2\tchr1:200-300\t+\tCE\t{pv:.4}\t0.10\t0.1,0.9\t80.0\tK1\t0.5\t1-2:{pv:.4}\t1-3:{:.4}\t1-2:40.0\t0.002\n",
            1.0 - pv
        );
        write_gz(&p, body.as_bytes());
        psi_files.push(p);
    }

    // 7a. Excel-exported UTF-8 BOM CSV with CRLF, extra whitespace, quoted commas, trailing blanks, 3-level factor + custom contrast
    let csv_path = tmp.path().join("excel_bom.csv");
    let csv = format!(
        "\u{FEFF}file , sample , batch , condition \r\n\
         \"{}\" , S0 , \"Batch, 1\" , ctrl \r\n\
         \"{}\" , S1 , \"Batch, 2\" , ctrl \r\n\
         \"{}\" , S2 , \"Batch, 1\" , low \r\n\
         \"{}\" , S3 , \"Batch, 2\" , low \r\n\
         \"{}\" , S4 , \"Batch, 1\" , high \r\n\
         \"{}\" , S5 , \"Batch, 2\" , high \r\n\
         \r\n\
         \r\n",
        psi_files[0].display(),
        psi_files[1].display(),
        psi_files[2].display(),
        psi_files[3].display(),
        psi_files[4].display(),
        psi_files[5].display(),
    );
    write_text(&csv_path, &csv);

    let d_csv = build_design_from_table(
        &csv_path,
        "~ batch + condition",
        "condition:high_vs_low",
        tmp.path(),
        "file",
    )
    .expect("UTF-8 BOM Excel CSV with quoted commas and custom contrast must parse");
    assert_eq!(d_csv.files.len(), 6);
    assert!(d_csv.is_two_group);
    let out_csv = tmp.path().join("bom_csv.diff.gz");
    let (_, res_csv, fdr_csv, _) =
        process_psi_files_glm(&out_csv, &d_csv, &GlmOptions::default()).expect("delta BOM CSV");
    assert_valid_delta_results("bom_csv", &res_csv, &fdr_csv, true);
    assert!(res_csv[0].tested && res_csv[0].delta_psi > 0.25 && res_csv[0].log_odds > 0.0);

    // 7b. UTF-8 BOM TSV with leading # comment + CRLF + 3-level omnibus test (`condition`)
    let tsv_path = tmp.path().join("excel_bom.tsv");
    let tsv = format!(
        "\u{FEFF}# metadata exported from R\r\n\
         sample\tfile\tbatch\tcondition\r\n\
         S0\t{}\tB1\tctrl\r\n\
         S1\t{}\tB2\tctrl\r\n\
         S2\t{}\tB1\tlow\r\n\
         S3\t{}\tB2\tlow\r\n\
         S4\t{}\tB1\thigh\r\n\
         S5\t{}\tB2\thigh\r\n",
        psi_files[0].display(),
        psi_files[1].display(),
        psi_files[2].display(),
        psi_files[3].display(),
        psi_files[4].display(),
        psi_files[5].display(),
    );
    write_text(&tsv_path, &tsv);
    let d_tsv = build_design_from_table(&tsv_path, "~ batch + condition", "condition", tmp.path(), "file")
        .expect("UTF-8 BOM TSV must parse");
    assert_eq!(d_tsv.test_cols.len(), 2, "3-level factor omnibus test has 2 df");
    let out_tsv = tmp.path().join("bom_tsv.diff.gz");
    let (_, res_tsv, fdr_tsv, _) =
        process_psi_files_glm(&out_tsv, &d_tsv, &GlmOptions::default()).expect("delta BOM TSV");
    assert_valid_delta_results("bom_tsv_omnibus", &res_tsv, &fdr_tsv, false);
    assert!(res_tsv[0].tested && res_tsv[0].df == 2);

    // 7c. Empty cell in interaction design (`~ batch * condition` where (B2, trt) has 0 samples!)
    let int_csv = tmp.path().join("empty_cell.csv");
    let int_body = format!(
        "sample,file,batch,condition\n\
         S0,{},B1,ctrl\n\
         S1,{},B1,ctrl\n\
         S2,{},B2,ctrl\n\
         S3,{},B2,ctrl\n\
         S4,{},B1,trt\n\
         S5,{},B1,trt\n",
        psi_files[0].display(),
        psi_files[1].display(),
        psi_files[2].display(),
        psi_files[3].display(),
        psi_files[4].display(),
        psi_files[5].display(),
    );
    write_text(&int_csv, &int_body);
    let d_int =
        build_design_from_table(&int_csv, "~ batch * condition", "batch:condition", tmp.path(), "file")
            .expect("empty-cell interaction design must build cleanly");
    let out_int = tmp.path().join("empty_cell.diff.gz");
    let (_, res_int, fdr_int, _) =
        process_psi_files_glm(&out_int, &d_int, &GlmOptions::default()).expect("delta empty-cell interaction");
    assert!(!res_int[0].tested, "empty interaction cell must be cleanly unidentifiable");
    assert_valid_delta_results("empty_cell_int", &res_int, &fdr_int, true);

    // 7d. Invalid formula variable, invalid test term, and nonexistent contrast levels -> clean Err
    let err_var =
        build_design_from_table(&csv_path, "~ nonexistent_col", "", tmp.path(), "file").unwrap_err();
    assert!(err_var.to_string().contains("nonexistent_col"));

    let err_test =
        build_design_from_table(&csv_path, "~ batch + condition", "bogus_term", tmp.path(), "file")
            .unwrap_err();
    assert!(err_test.to_string().contains("bogus_term"));

    let err_lv = build_design_from_table(
        &csv_path,
        "~ batch + condition",
        "condition:missing_lv_vs_ctrl",
        tmp.path(),
        "file",
    )
    .unwrap_err();
    assert!(err_lv.to_string().contains("missing_lv"));

    let err_ref = build_design_from_table(
        &csv_path,
        "~ batch + condition",
        "condition:high_vs_missing_ref",
        tmp.path(),
        "file",
    )
    .unwrap_err();
    assert!(err_ref.to_string().contains("missing_ref"));
}

// ===========================================================================
// 8. HOSTILE / EDGE-CASE `index --bam` INPUTS
// ===========================================================================

fn build_indexed_bam(
    bam_path: &Path,
    write_bai: bool,
    refs: &[(&str, usize)],
    records: &[noodles::sam::alignment::RecordBuf],
) {
    use noodles::bam;
    use noodles::sam::alignment::io::Write as SamWrite;
    use noodles::sam::header::record::value::map::header::{sort_order::COORDINATE, tag::SORT_ORDER};
    use noodles::sam::header::record::value::{map, map::ReferenceSequence, Map};
    use std::num::NonZeroUsize;

    let mut hdr_builder = noodles::sam::Header::builder().set_header(
        Map::<map::Header>::builder()
            .insert(SORT_ORDER, COORDINATE)
            .build()
            .unwrap(),
    );
    for &(name, len) in refs {
        hdr_builder = hdr_builder.add_reference_sequence(
            name,
            Map::<ReferenceSequence>::new(NonZeroUsize::new(len).unwrap()),
        );
    }
    let header = hdr_builder.build();

    {
        let file = File::create(bam_path).expect("create bam");
        let mut writer = bam::io::Writer::new(file);
        writer.write_header(&header).expect("write bam header");
        for rec in records {
            writer
                .write_alignment_record(&header, rec)
                .expect("write bam record");
        }
        writer.try_finish().expect("finish bam");
    }

    if write_bai {
        let bai_path = PathBuf::from(format!("{}.bai", bam_path.display()));
        let index = bam::fs::index(bam_path).expect("index bam");
        bam::bai::fs::write(&bai_path, &index).expect("write bai");
    }
}

#[allow(clippy::too_many_arguments)]
fn make_bam_rec(
    name: &str,
    ref_id: Option<usize>,
    pos_1based: Option<usize>,
    flags: u16,
    cigar_ops: &[(noodles::sam::alignment::record::cigar::op::Kind, usize)],
    xs_strand: Option<char>,
) -> noodles::sam::alignment::RecordBuf {
    use noodles::core::Position;
    use noodles::sam::alignment::record::cigar::op::Kind;
    use noodles::sam::alignment::record::data::field::Tag;
    use noodles::sam::alignment::record::Flags;
    use noodles::sam::alignment::record_buf::{
        data::field::Value, Cigar, Data, QualityScores, RecordBuf, Sequence,
    };
    use noodles::sam::alignment::record::cigar::Op;

    let mut read_len = 0usize;
    let ops: Vec<Op> = cigar_ops
        .iter()
        .map(|&(k, l)| {
            if matches!(k, Kind::Match | Kind::Insertion | Kind::SoftClip | Kind::SequenceMatch | Kind::SequenceMismatch) {
                read_len += l;
            }
            Op::new(k, l)
        })
        .collect();
    if read_len == 0 {
        read_len = 50;
    }

    let mut builder = RecordBuf::builder()
        .set_name(name.as_bytes())
        .set_flags(Flags::from_bits_retain(flags))
        .set_cigar(Cigar::from(ops))
        .set_sequence(Sequence::from(vec![b'A'; read_len]))
        .set_quality_scores(QualityScores::from(vec![30u8; read_len]));

    if let Some(rid) = ref_id {
        builder = builder.set_reference_sequence_id(rid);
    }
    if let Some(p) = pos_1based {
        builder = builder.set_alignment_start(Position::try_from(p).unwrap());
    }
    if let Some(xs) = xs_strand {
        let mut data = Data::default();
        data.insert(Tag::new(b'X', b'S'), Value::Character(xs as u8));
        builder = builder.set_data(data);
    }
    builder.build()
}

#[test]
fn test_hostile_and_edge_case_index_bam() {
    use noodles::sam::alignment::record::cigar::op::Kind;

    let tmp = TempDir::new().unwrap();
    let mut seq = pseudo_dna(777, 3000);
    // Annotated exons for G_POS (+) and G_NEG (-):
    //   Exon 1: 201..400, Exon 2: 1201..1500
    seq[400..402].copy_from_slice(b"GT");
    seq[1198..1200].copy_from_slice(b"AG");

    let fa_path = tmp.path().join("bam_ref.fa");
    write_text(&fa_path, &format!(">chr1\n{}\n", std::str::from_utf8(&seq).unwrap()));

    let gtf_path = tmp.path().join("bam_ref.gtf");
    write_text(
        &gtf_path,
        "\
chr1\ttest\texon\t201\t400\t.\t+\t.\tgene_id \"G_POS\"; transcript_id \"TP1\";\n\
chr1\ttest\texon\t1201\t1500\t.\t+\t.\tgene_id \"G_POS\"; transcript_id \"TP1\";\n\
chr1\ttest\texon\t201\t400\t.\t-\t.\tgene_id \"G_NEG\"; transcript_id \"TN1\";\n\
chr1\ttest\texon\t1201\t1500\t.\t-\t.\tgene_id \"G_NEG\"; transcript_id \"TN1\";\n",
    );

    let refs = [("chr1", 3000usize), ("ERCC-00002", 1000usize), ("chrUn_gl000220", 1200usize)];

    // 8a. Missing .bai index -> clean Err(LangurError::Bam(..))
    let bam_nobai = tmp.path().join("nobai.bam");
    build_indexed_bam(&bam_nobai, false, &refs, &[]);
    let cfg_nobai = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        bam_path: Some(bam_nobai),
        ..Default::default()
    };
    assert!(
        matches!(
            build_index_from_files(&fa_path, &gtf_path, &tmp.path().join("nb.lidx"), &cfg_nobai),
            Err(LangurError::Bam(_))
        ),
        "missing .bai must return Err(LangurError::Bam)"
    );

    // 8b. Empty header-only BAM (0 records) + extra contigs absent from FASTA/GTF -> succeeds with 0 novel SS
    let bam_empty = tmp.path().join("empty.bam");
    build_indexed_bam(&bam_empty, true, &refs, &[]);
    let cfg_empty = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        bam_path: Some(bam_empty),
        ..Default::default()
    };
    let st_empty = build_index_from_files(&fa_path, &gtf_path, &tmp.path().join("em.lidx"), &cfg_empty)
        .expect("empty header-only BAM must succeed");
    assert_eq!(st_empty.bam_novel_ss, 0);

    // 8c. Filtered flags (unmapped 0x4, secondary 0x100, QC-fail 0x200, duplicate 0x400, supplementary 0x800)
    //     + records on unannotated contigs (ERCC-00002, chrUn_gl000220): NONE may inject novel splice sites!
    let bad_records = vec![
        // All at pos 351 with 50M 500N 50M (donor=400 [known!], acc=901 [novel])
        make_bam_rec("unmapped", Some(0), Some(351), 0x4, &[(Kind::Match, 50), (Kind::Skip, 500), (Kind::Match, 50)], Some('+')),
        make_bam_rec("secondary", Some(0), Some(351), 0x100, &[(Kind::Match, 50), (Kind::Skip, 500), (Kind::Match, 50)], Some('+')),
        make_bam_rec("qcfail", Some(0), Some(351), 0x200, &[(Kind::Match, 50), (Kind::Skip, 500), (Kind::Match, 50)], Some('+')),
        make_bam_rec("dup", Some(0), Some(351), 0x400, &[(Kind::Match, 50), (Kind::Skip, 500), (Kind::Match, 50)], Some('+')),
        make_bam_rec("supp", Some(0), Some(351), 0x800, &[(Kind::Match, 50), (Kind::Skip, 500), (Kind::Match, 50)], Some('+')),
        // Valid primary spliced records on extra contigs absent from FASTA/GTF
        make_bam_rec("ercc", Some(1), Some(100), 0x0, &[(Kind::Match, 50), (Kind::Skip, 200), (Kind::Match, 50)], Some('+')),
        make_bam_rec("unplaced", Some(2), Some(100), 0x0, &[(Kind::Match, 50), (Kind::Skip, 200), (Kind::Match, 50)], Some('+')),
    ];
    let bam_badflags = tmp.path().join("badflags.bam");
    build_indexed_bam(&bam_badflags, true, &refs, &bad_records);
    let cfg_badflags = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        bam_path: Some(bam_badflags),
        bam_opts: BamSupplementOptions {
            min_reads: 1,
            allow_both_novel: true,
            unstranded_fallback: false,
        },
        ..Default::default()
    };
    let st_bf = build_index_from_files(&fa_path, &gtf_path, &tmp.path().join("bf.lidx"), &cfg_badflags)
        .expect("BAM with filtered flags + extra contigs must build cleanly");
    assert_eq!(
        st_bf.bam_novel_ss, 0,
        "unmapped/secondary/QC-fail/duplicate/supplementary reads must NOT inject splice sites!"
    );

    // 8d. Complex CIGARs (50M2D100N3I47M, 5S45M200N50M5S, 5H45M200N50M5H, multi-intron)
    //     + `--bam-both-novel` over overlapping opposite-strand genes G_POS (+) and G_NEG (-)!
    //   - Record 1 (`+`, XS:+): start=349, 50M2D (refpos -> 401 -> donor=400 [known]), 100N (acc=501 [novel]), 3I47M
    //   - Record 2 (`+`, XS:+): start=356, 5S45M (refpos -> 401 -> donor=400), 200N (acc=601 [novel]), 50M5S
    //   - Record 3 (`+`, XS:+): start=356, 5H45M (refpos -> 401 -> donor=400), 250N (acc=651 [novel]), 50M5H
    //   - Record 4 (`+`, XS:+, both-novel multi-intron): start=521, 30M (don=550), 100N (acc=651), 40M (don=690), 150N (acc=841), 30M
    //   - Record 5 (`-`, XS:-, both-novel): start=721, 30M (don=750), 200N (acc=951), 30M
    let complex_records = vec![
        make_bam_rec(
            "cigar_del_ins",
            Some(0),
            Some(349),
            0x0,
            &[(Kind::Match, 50), (Kind::Deletion, 2), (Kind::Skip, 100), (Kind::Insertion, 3), (Kind::Match, 47)],
            Some('+'),
        ),
        make_bam_rec(
            "cigar_softclip",
            Some(0),
            Some(356),
            0x0,
            &[(Kind::SoftClip, 5), (Kind::Match, 45), (Kind::Skip, 200), (Kind::Match, 50), (Kind::SoftClip, 5)],
            Some('+'),
        ),
        make_bam_rec(
            "cigar_hardclip",
            Some(0),
            Some(356),
            0x0,
            &[(Kind::HardClip, 5), (Kind::Match, 45), (Kind::Skip, 250), (Kind::Match, 50), (Kind::HardClip, 5)],
            Some('+'),
        ),
        make_bam_rec(
            "multi_intron_pos",
            Some(0),
            Some(521),
            0x0,
            &[(Kind::Match, 30), (Kind::Skip, 100), (Kind::Match, 40), (Kind::Skip, 150), (Kind::Match, 30)],
            Some('+'),
        ),
        make_bam_rec(
            "both_novel_neg",
            Some(0),
            Some(721),
            0x10,
            &[(Kind::Match, 30), (Kind::Skip, 200), (Kind::Match, 30)],
            Some('-'),
        ),
    ];
    let bam_complex = tmp.path().join("complex.bam");
    build_indexed_bam(&bam_complex, true, &refs, &complex_records);

    let cfg_cx = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        bam_path: Some(bam_complex),
        bam_opts: BamSupplementOptions {
            min_reads: 1,
            allow_both_novel: true,
            unstranded_fallback: false,
        },
        ..Default::default()
    };
    let cx_idx_path = tmp.path().join("cx.lidx");
    let st_cx = build_index_from_files(&fa_path, &gtf_path, &cx_idx_path, &cfg_cx)
        .expect("complex CIGAR + both-novel opposite-strand BAM must build cleanly");
    // Expected novel splice sites:
    //   G_POS (+): novel accs {501, 601, 651, 841} (4), novel dons {550, 690} (2) => 6
    //   G_NEG (-): novel don {750} (1), novel acc {951} (1) => 2
    //   Total = 8 novel splice sites, strictly partitioned by XS strand!
    assert_eq!(st_cx.bam_novel_ss, 8, "expected 8 strand-specific novel splice sites");
    let cx_idx = MmapIndex::open(&cx_idx_path).expect("open BAM-supplemented index");
    assert_eq!(cx_idx.genes().len(), 2);

    // 8e. Milestone 0 regression:
    //   (i) Cross-role anchor rejection: with `allow_both_novel: false`, a novel donor at 1201
    //       (which is an annotated ACCEPTOR, not donor!) -> novel acceptor 1401 MUST be rejected!
    //   (ii) Paired-end no-XS read (`0x1 | 0x10`, reverse-strand mate on `+` gene with `XS` absent)
    //       spanning known donor 400 -> novel acceptor 701 MUST be accepted even when `unstranded_fallback: false`!
    let m0_records = vec![
        // Cross-role: start=1172, 30M -> refpos=1202 -> donor=1201 (annotated ACCEPTOR!), 199N -> acc=1401 (novel)
        make_bam_rec(
            "cross_role_anchor",
            Some(0),
            Some(1172),
            0x0,
            &[(Kind::Match, 30), (Kind::Skip, 199), (Kind::Match, 30)],
            Some('+'),
        ),
        // Paired-end reverse mate (`0x1 | 0x10`) with NO `XS` tag, known donor 400 -> novel acceptor 701
        make_bam_rec(
            "pe_no_xs_rev_mate",
            Some(0),
            Some(371),
            0x1 | 0x10,
            &[(Kind::Match, 30), (Kind::Skip, 300), (Kind::Match, 30)],
            None,
        ),
    ];
    let bam_m0 = tmp.path().join("m0_bam.bam");
    build_indexed_bam(&bam_m0, true, &refs, &m0_records);
    let cfg_m0 = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        bam_path: Some(bam_m0),
        bam_opts: BamSupplementOptions {
            min_reads: 1,
            allow_both_novel: false,
            unstranded_fallback: false,
        },
        ..Default::default()
    };
    let st_m0 = build_index_from_files(&fa_path, &gtf_path, &tmp.path().join("m0.lidx"), &cfg_m0)
        .expect("Milestone 0 BAM regression build must succeed");
    // Only `pe_no_xs_rev_mate` adds novel acceptor 701 to BOTH G_POS and G_NEG (since XS is absent
    // and both share known donor 400) => 2 novel SS; `cross_role_anchor` adds 0!
    assert_eq!(
        st_m0.bam_novel_ss, 2,
        "cross-role anchor must be rejected and PE no-XS mate must be accepted (expected 2, got {})",
        st_m0.bam_novel_ss
    );
}

// ===========================================================================
// 9. EXTREME GENE TOPOLOGIES (TTN-SCALE MEGA-GENE & ABUTTING EXONS)
// ===========================================================================

#[test]
fn test_extreme_gene_topologies_ttn_and_abutting_exons() {
    let tmp = TempDir::new().unwrap();

    // 9a. Synthetic TTN-like mega-gene: 310 exons, 512 combinatorial isoforms (2^9 cassettes)
    //     Each exon = 40 bp, intron = 20 bp (step = 60 bp => 18,720 bp chrTTN)
    let n_exons = 310usize;
    let step = 60usize;
    let ex_len = 40usize;
    let chr_len = (n_exons + 2) * step;
    let mut ttn_seq = pseudo_dna(9001, chr_len);
    for e in 0..n_exons {
        let end0 = e * step + 100 + ex_len; // 0-based index right after exon
        ttn_seq[end0] = b'G';
        ttn_seq[end0 + 1] = b'T';
        let acc0 = e * step + 100 - 2;
        ttn_seq[acc0] = b'A';
        ttn_seq[acc0 + 1] = b'G';
    }

    let ttn_fa = tmp.path().join("ttn.fa");
    write_text(
        &ttn_fa,
        &format!(">chrTTN\n{}\n", std::str::from_utf8(&ttn_seq).unwrap()),
    );

    // 9 cassette exons spread across the 310-exon gene -> 2^9 = 512 distinct annotated isoforms!
    let cassettes = [10usize, 40, 80, 120, 160, 200, 240, 270, 295];
    let mut ttn_gtf = String::with_capacity(4 * 1024 * 1024);
    for mask in 0usize..512usize {
        for e in 0..n_exons {
            if let Some(bit) = cassettes.iter().position(|&c| c == e) {
                if ((mask >> bit) & 1) == 0 {
                    continue;
                }
            }
            let s = e * step + 101;
            let en = s + ex_len - 1;
            use std::fmt::Write as _;
            let _ = writeln!(
                ttn_gtf,
                "chrTTN\ttest\texon\t{s}\t{en}\t.\t+\t.\tgene_id \"TTN_SYN\"; transcript_id \"TTN_TX_{mask}\";"
            );
        }
    }
    let ttn_gtf_path = tmp.path().join("ttn.gtf");
    write_text(&ttn_gtf_path, &ttn_gtf);

    let ttn_idx_path = tmp.path().join("ttn.lidx");
    let cfg = IndexBuildConfig {
        minimizer_k: 15,
        minimizer_w: 6,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    let t0 = std::time::Instant::now();
    let st = build_index_from_files(&ttn_fa, &ttn_gtf_path, &ttn_idx_path, &cfg)
        .expect("TTN-scale mega-gene index must build cleanly");
    assert_eq!(st.num_genes, 1);
    assert_eq!(st.num_nodes, n_exons);
    assert_eq!(st.num_transcripts, 512);

    let ttn_idx = MmapIndex::open(&ttn_idx_path).expect("open TTN index");

    // Generate reads covering cassette inclusion, cassette skipping, AND a huge 115-exon skip!
    let mut ttn_fq = Vec::new();
    for (ci, &c) in cassettes.iter().enumerate() {
        let prev_s = (c - 1) * step + 100;
        let cur_s = c * step + 100;
        let nxt_s = (c + 1) * step + 100;
        let mut inc_r = Vec::new();
        inc_r.extend_from_slice(&ttn_seq[prev_s + 10..prev_s + ex_len]);
        inc_r.extend_from_slice(&ttn_seq[cur_s..cur_s + ex_len]);
        let mut exc_r = Vec::new();
        exc_r.extend_from_slice(&ttn_seq[prev_s + 5..prev_s + ex_len]);
        exc_r.extend_from_slice(&ttn_seq[nxt_s..nxt_s + 35]);
        for rep in 0..4 {
            ttn_fq.extend_from_slice(&make_fastq_record(&format!("inc_{ci}_{rep}"), &inc_r, "", false));
            ttn_fq.extend_from_slice(&make_fastq_record(&format!("exc_{ci}_{rep}"), &exc_r, "", false));
        }
    }
    // Add consecutive backbone junctions across exons 5..=120 + a mega-skip read from exon 5 -> exon 120
    for e in 5..120 {
        let s1 = e * step + 100;
        let s2 = (e + 1) * step + 100;
        let mut r = Vec::new();
        r.extend_from_slice(&ttn_seq[s1 + 5..s1 + ex_len]);
        r.extend_from_slice(&ttn_seq[s2..s2 + 35]);
        ttn_fq.extend_from_slice(&make_fastq_record(&format!("bb_{e}"), &r, "", false));
    }
    {
        let s1 = 5 * step + 100;
        let s2 = 120 * step + 100;
        let mut mega_skip = Vec::new();
        mega_skip.extend_from_slice(&ttn_seq[s1 + 5..s1 + ex_len]);
        mega_skip.extend_from_slice(&ttn_seq[s2..s2 + 35]);
        ttn_fq.extend_from_slice(&make_fastq_record("mega_skip_5_120", &mega_skip, "", false));
    }
    let ttn_fq_path = tmp.path().join("ttn.fq");
    fs::write(&ttn_fq_path, &ttn_fq).unwrap();

    let ttn_out = tmp.path().join("ttn_q");
    let q = quantify_sample(
        &ttn_idx,
        &QuantConfig {
            r1: ttn_fq_path,
            out_prefix: ttn_out.clone(),
            ..Default::default()
        },
    )
    .expect("TTN-scale quant must complete cleanly without stack overflow or blowup");
    assert!(q.mapped_reads > 100);
    // Guard against exponential path-enumeration blowup while allowing unoptimized debug CI runners.
    let max_secs = if cfg!(debug_assertions) { 120.0 } else { 15.0 };
    assert!(
        t0.elapsed().as_secs_f64() < max_secs,
        "TTN-scale index+quant took unexpectedly long: {:.2}s (limit {:.1}s)",
        t0.elapsed().as_secs_f64(),
        max_secs
    );
    check_all_quant_outputs_finite(&ttn_out);

    // 9b. Abutting exons (0-bp intron: 100..=200 & 201..=300, both standalone AND with spanning 100..=300)
    //     + tiny 1-bp intron (400..=500 & 502..=600 + spanning 400..=600) + 2-bp intron + 1-2 bp exons!
    let abut_seq = pseudo_dna(9002, 1500);
    let abut_fa = tmp.path().join("abut.fa");
    write_text(&abut_fa, &format!(">chrA\n{}\n", std::str::from_utf8(&abut_seq).unwrap()));
    let abut_gtf = tmp.path().join("abut.gtf");
    write_text(
        &abut_gtf,
        "\
chrA\ttest\texon\t100\t200\t.\t+\t.\tgene_id \"G_ABUT_ONLY\"; transcript_id \"TA1\";\n\
chrA\ttest\texon\t201\t300\t.\t+\t.\tgene_id \"G_ABUT_ONLY\"; transcript_id \"TA1\";\n\
chrA\ttest\texon\t100\t200\t.\t-\t.\tgene_id \"G_ABUT_SPAN\"; transcript_id \"TS1\";\n\
chrA\ttest\texon\t201\t300\t.\t-\t.\tgene_id \"G_ABUT_SPAN\"; transcript_id \"TS1\";\n\
chrA\ttest\texon\t100\t300\t.\t-\t.\tgene_id \"G_ABUT_SPAN\"; transcript_id \"TS2\";\n\
chrA\ttest\texon\t400\t500\t.\t+\t.\tgene_id \"G_TINY_INT\"; transcript_id \"TI1\";\n\
chrA\ttest\texon\t502\t600\t.\t+\t.\tgene_id \"G_TINY_INT\"; transcript_id \"TI1\";\n\
chrA\ttest\texon\t400\t600\t.\t+\t.\tgene_id \"G_TINY_INT\"; transcript_id \"TI2\";\n\
chrA\ttest\texon\t700\t800\t.\t+\t.\tgene_id \"G_TINY_2BP\"; transcript_id \"T2_1\";\n\
chrA\ttest\texon\t803\t804\t.\t+\t.\tgene_id \"G_TINY_2BP\"; transcript_id \"T2_1\";\n\
chrA\ttest\texon\t806\t950\t.\t+\t.\tgene_id \"G_TINY_2BP\"; transcript_id \"T2_1\";\n",
    );
    let abut_idx_path = tmp.path().join("abut.lidx");
    build_index_from_files(&abut_fa, &abut_gtf, &abut_idx_path, &cfg)
        .expect("abutting exons & tiny 1-2bp introns/exons must index cleanly");
    let abut_idx = MmapIndex::open(&abut_idx_path).expect("open abutting index");
    assert!(
        abut_idx.nodes().iter().all(|n| n.len > 0),
        "abutting exons must never produce 0-length ghost CSG nodes!"
    );

    let abut_fq = tmp.path().join("abut.fq");
    let mut afq = Vec::new();
    for i in 0..8 {
        afq.extend_from_slice(&make_fastq_record(&format!("a_{i}"), &abut_seq[150 + i..250 + i], "", false));
        afq.extend_from_slice(&make_fastq_record(&format!("t_{i}"), &abut_seq[450 + i..550 + i], "", false));
    }
    fs::write(&abut_fq, &afq).unwrap();
    let abut_out = tmp.path().join("abut_q");
    quantify_sample(
        &abut_idx,
        &QuantConfig {
            r1: abut_fq,
            out_prefix: abut_out.clone(),
            ..Default::default()
        },
    )
    .expect("abutting exons quant must succeed");
    check_all_quant_outputs_finite(&abut_out);
}

// ===========================================================================
// 10. `quant --batch` MANIFEST EDGE CASES
// ===========================================================================

#[test]
fn test_quant_batch_manifest_edge_cases() {
    let tmp = TempDir::new().unwrap();
    let (idx_path, _chrom, tx_inc, _tx_exc) = build_reference_index(tmp.path());
    let idx = MmapIndex::open(&idx_path).unwrap();

    let r1 = tmp.path().join("b_R1.fq.gz");
    let r2 = tmp.path().join("b_R2.fq.gz");
    let mut b1 = Vec::new();
    let mut b2 = Vec::new();
    for i in 0..10 {
        b1.extend_from_slice(&make_fastq_record(&format!("p_{i}"), &tx_inc[20 + i..120 + i], "", false));
        b2.extend_from_slice(&make_fastq_record(&format!("p_{i}"), &revcomp(&tx_inc[140 + i..240 + i]), "", false));
    }
    write_gz(&r1, &b1);
    write_gz(&r2, &b2);

    // 10a. Mixed 3-col SE, 4-col '-'/'NA' SE, and 4-col PE + UTF-8 BOM + CRLF + comment before header + nested nonexistent output dirs!
    let nested_dir = tmp.path().join("new_dir_a").join("sub_dir");
    assert!(!nested_dir.exists());
    let manifest_ok = tmp.path().join("mixed_bom.csv");
    write_text(
        &manifest_ok,
        &format!(
            "\u{FEFF}# batch manifest exported from Excel\r\n\
             sample,r1,r2,out_prefix\r\n\
             \"SE 3col\",{},{}\r\n\
             SE_dash,{},-,{}\r\n\
             SE_NA,{},NA,{}\r\n\
             PE_4col,{},{},{}\r\n",
            r1.display(),
            nested_dir.join("s1_out").display(),
            r1.display(),
            nested_dir.join("s2_out").display(),
            r1.display(),
            tmp.path().join("new_dir_b").join("s3_out").display(),
            r1.display(),
            r2.display(),
            tmp.path().join("new_dir_b").join("s4_out").display(),
        ),
    );
    let res = quantify_batch_manifest(&idx, &manifest_ok, &QuantConfig::default())
        .expect("mixed SE/PE BOM manifest with nonexistent parent dirs must succeed");
    assert_eq!(res.len(), 4);
    for out in [
        nested_dir.join("s1_out"),
        nested_dir.join("s2_out"),
        tmp.path().join("new_dir_b").join("s3_out"),
        tmp.path().join("new_dir_b").join("s4_out"),
    ] {
        check_all_quant_outputs_finite(&out);
    }

    // 10b. Duplicate `out_prefix` across rows -> MUST fail upfront before writing any outputs!
    let dup_out = tmp.path().join("dup_collision_out");
    let manifest_dup = tmp.path().join("dup.csv");
    write_text(
        &manifest_dup,
        &format!(
            "sample,r1,out_prefix\n\
             S1,{},{}\n\
             S2,{},{}\n",
            r1.display(),
            dup_out.display(),
            r1.display(),
            dup_out.display(),
        ),
    );
    let err_dup = quantify_batch_manifest(&idx, &manifest_dup, &QuantConfig::default()).unwrap_err();
    assert!(
        err_dup.to_string().to_ascii_lowercase().contains("duplicate"),
        "expected duplicate out_prefix error, got: {err_dup}"
    );
    assert!(
        !PathBuf::from(format!("{}.psi.gz", dup_out.display())).exists(),
        "duplicate out_prefix must be rejected upfront before quantifying S1"
    );

    // 10c. Missing FASTQ mid-batch -> clean error naming offending sample & row
    let manifest_miss = tmp.path().join("miss.csv");
    write_text(
        &manifest_miss,
        &format!(
            "sample,r1,out_prefix\n\
             S_OK,{},{}\n\
             S_MISSING,{},{}\n",
            r1.display(),
            tmp.path().join("m_ok").display(),
            tmp.path().join("does_not_exist.fq.gz").display(),
            tmp.path().join("m_bad").display(),
        ),
    );
    let err_miss = quantify_batch_manifest(&idx, &manifest_miss, &QuantConfig::default()).unwrap_err();
    let msg_miss = err_miss.to_string();
    assert!(
        msg_miss.contains("S_MISSING"),
        "missing FASTQ error must name offending sample S_MISSING, got: {msg_miss}"
    );

    // 10d. Corrupted .fastq.gz mid-batch -> clean error naming offending sample (no silent partial success)
    let corrupt_fq = tmp.path().join("mid_corrupt.fq.gz");
    fs::write(&corrupt_fq, [0x1F, 0x8B, 0x08, 0x00, 0xDE, 0xAD, 0xBE, 0xEF]).unwrap();
    let manifest_corrupt = tmp.path().join("corrupt.csv");
    write_text(
        &manifest_corrupt,
        &format!(
            "sample,r1,out_prefix\n\
             S_GOOD,{},{}\n\
             S_CORRUPT,{},{}\n",
            r1.display(),
            tmp.path().join("c_good").display(),
            corrupt_fq.display(),
            tmp.path().join("c_bad").display(),
        ),
    );
    let err_corrupt =
        quantify_batch_manifest(&idx, &manifest_corrupt, &QuantConfig::default()).unwrap_err();
    let msg_corrupt = err_corrupt.to_string();
    assert!(
        msg_corrupt.contains("S_CORRUPT"),
        "corrupted FASTQ mid-batch error must name offending sample S_CORRUPT, got: {msg_corrupt}"
    );
}

// ===========================================================================
// 11. INDEPENDENT FILTERING + CLASS-STRATIFIED BH & EXPANDED PROPERTY TESTS
// ===========================================================================

#[test]
fn test_delta_independent_filtering_and_stratified_bh() {
    let design = two_group_spec(3, 3);
    let all6 = vec![0, 1, 2, 3, 4, 5];

    // Base cohort: 30 polymorphic Spliced events (including 3 strong hits)
    let mut base_events = Vec::new();
    for i in 0..30usize {
        let psi = if i < 3 {
            vec![0.10, 0.12, 0.14, 0.86, 0.88, 0.90]
        } else {
            let p = 0.25 + 0.018 * (i as f64);
            vec![p, (p + 0.02).min(0.95), (p - 0.02).max(0.05), p, (p - 0.01).max(0.05), (p + 0.01).min(0.95)]
        };
        base_events.push(mk_event(&format!("SP{i}"), i + 1, "CE", all6.clone(), psi, vec![100.0; 6], 3, 3));
    }

    let (_res_base, fdr_base, _) = fit_glm_cohort(&base_events, &design, &GlmOptions::default());

    // Expanded cohort: add 500 constitutive Spliced events + 500 polymorphic TS/TE events
    let mut expanded = base_events.clone();
    for i in 0..500usize {
        let val = if i % 2 == 0 { 0.0 } else { 1.0 };
        expanded.push(mk_event(&format!("CONST{i}"), i + 100, "CE", all6.clone(), vec![val; 6], vec![100.0; 6], 3, 3));
    }
    for i in 0..500usize {
        let p = 0.20 + 0.001 * (i as f64);
        expanded.push(mk_event(
            &format!("UTR{i}"),
            i + 700,
            if i % 2 == 0 { "TS" } else { "TE" },
            all6.clone(),
            vec![p, p + 0.05, p - 0.05, p + 0.03, p - 0.03, p],
            vec![80.0; 6],
            3,
            3,
        ));
    }

    let (res_exp, fdr_exp, _) = fit_glm_cohort(&expanded, &design, &GlmOptions::default());
    assert_valid_delta_results("indep_filter_stratified", &res_exp, &fdr_exp, true);

    // 1. Canonical spliced FDRs must be bit-for-bit identical despite +500 constitutive and +500 TS/TE rows!
    for i in 0..30usize {
        assert!(
            (fdr_base[i] - fdr_exp[i]).abs() < 1e-12,
            "spliced event {i} FDR shifted under constitutive+UTR bloat: base={} vs exp={}",
            fdr_base[i],
            fdr_exp[i]
        );
    }
    // 2. All 500 constitutive nodes must receive FDR == 1.0
    for (i, &val) in fdr_exp.iter().enumerate().take(530usize).skip(30) {
        assert!(
            (val - 1.0).abs() < 1e-12,
            "constitutive node {i} must have FDR=1.0, got {val}"
        );
    }
    // 3. Strong spliced hits remain significant
    for (i, &val) in fdr_exp.iter().enumerate().take(3usize) {
        assert!(val < 0.01, "strong spliced hit {i} expected FDR < 0.01, got {val}");
    }
}

proptest! {
    #![proptest_config(proptest_cfg(32))]
    #[test]
    fn prop_delta_multievent_multicovariate_eb_never_fails(
        seed in any::<u64>(),
        n_samples in 8usize..=12,
        n_spliced in 22usize..=30,
        n_utr in 0usize..=24,
        collinear_cov in any::<bool>(),
        stratify_eb in any::<bool>(),
    ) {
        let mut rng = PowerSweepRng(seed ^ 0xA5A5_1234_5678_9ABC);
        // Build multi-covariate design: Intercept + batch (0/1) + continuous/collinear cov + condition (test col)
        let n_cols = 4usize;
        let mut x = Matrix::zeros(n_samples, n_cols);
        let mut mask_a = vec![false; n_samples];
        let mut mask_b = vec![false; n_samples];
        for s in 0..n_samples {
            let cond = if s < n_samples / 2 { 0.0 } else { 1.0 };
            let batch = if (s % 2) == 0 { 0.0 } else { 1.0 };
            let cov = if collinear_cov {
                // Deliberately collinear with intercept + batch (tests per-event pivoted QR)
                2.0 * batch + 1.0
            } else {
                (rng.uniform() - 0.5) * 100.0
            };
            x.set(s, 0, 1.0);
            x.set(s, 1, batch);
            x.set(s, 2, cov);
            x.set(s, 3, cond);
            if s < n_samples / 2 {
                mask_a[s] = true;
            } else {
                mask_b[s] = true;
            }
        }
        let design = DesignSpec {
            files: (0..n_samples).map(|i| PathBuf::from(format!("s{i}.psi.gz"))).collect(),
            sample_names: (0..n_samples).map(|i| format!("s{i}")).collect(),
            x,
            col_names: vec!["(Intercept)".into(), "batch".into(), "cov".into(), "cond_B_vs_A".into()],
            col_factors: Vec::new(),
            test_cols: vec![3],
            is_two_group: false,
            group_a_mask: mask_a,
            group_b_mask: mask_b,
            group_a_label: "A".into(),
            group_b_label: "B".into(),
            test_label: "cond_B_vs_A".into(),
            is_continuous_test: false,
        };

        let mut events = Vec::with_capacity(n_spliced + n_utr + 4);
        let total_ev = n_spliced + n_utr + 4;
        for ei in 0..total_ev {
            let etype = if ei < n_spliced {
                "CE"
            } else if ei < n_spliced + n_utr {
                if ei % 2 == 0 { "TS" } else { "TE" }
            } else {
                "RI"
            };
            let mut valid_idx = Vec::new();
            let mut vpsi = Vec::new();
            let mut veff = Vec::new();
            let mut na = 0usize;
            let mut nb = 0usize;
            let mode = ei % 5;
            for s in 0..n_samples {
                // Inject random ~15% sample missingness while keeping >= 2 valid per group
                if rng.uniform() < 0.15 && valid_idx.len() > 4 {
                    continue;
                }
                let p = match mode {
                    0 => 0.0, // constitutive 0
                    1 => 1.0, // constitutive 1
                    2 => if s < n_samples / 2 { 0.0 } else { 1.0 }, // complete separation
                    3 => (0.1 + 0.8 * rng.uniform()).clamp(0.0, 1.0), // high dispersion
                    _ => {
                        let base = if s < n_samples / 2 { 0.35 } else { 0.55 };
                        (base + 0.12 * rng.normal()).clamp(0.0, 1.0)
                    }
                };
                let depth = 10.0f64.powf(0.5 + 3.5 * rng.uniform());
                valid_idx.push(s);
                vpsi.push(p);
                veff.push(depth);
                if s < n_samples / 2 { na += 1; } else { nb += 1; }
            }
            if na == 0 || nb == 0 {
                continue;
            }
            events.push(mk_event(&format!("ME{ei}"), ei + 1, etype, valid_idx, vpsi, veff, na, nb));
        }

        let opts = GlmOptions {
            stratify_eb,
            ..Default::default()
        };
        let (results, fdr, _prior) = fit_glm_cohort(&events, &design, &opts);
        assert_valid_delta_results("prop_multievent_eb", &results, &fdr, false);
    }
}

proptest! {
    #![proptest_config(proptest_cfg(32))]
    #[test]
    fn prop_quant_randomized_hostile_reads_never_panic_or_nan(
        seed in any::<u64>(),
        n_reads in 0usize..=40,
        paired in any::<bool>(),
        bias_correct in any::<bool>(),
        use_em in any::<bool>(),
        strand_idx in 0u8..3,
    ) {
        let tmp = TempDir::new().unwrap();
        let (idx_path, _chrom, tx_inc, tx_exc) = build_reference_index(tmp.path());
        let idx = MmapIndex::open(&idx_path).unwrap();
        let mut rng = PowerSweepRng(seed ^ 0x55AA_33CC_7711_99EE);
        let alphabet = b"ACGTNacgtnRYSWKMBDHV";

        let mut fq1 = Vec::new();
        let mut fq2 = Vec::new();
        for ri in 0..n_reads {
            let kind = ri % 4;
            let mut seq1 = match kind {
                0 => {
                    // Valid transcript slice with random 0-2 SNPs/indels
                    let src = if ri % 2 == 0 { &tx_inc } else { &tx_exc };
                    let rlen = (15 + ((rng.next_u64() as usize) % 120)).min(src.len());
                    let start = (rng.next_u64() as usize) % (src.len() - rlen + 1);
                    let mut s = src[start..start + rlen].to_vec();
                    if !s.is_empty() && rng.uniform() < 0.5 {
                        let pos = (rng.next_u64() as usize) % s.len();
                        s[pos] = alphabet[(rng.next_u64() as usize) % alphabet.len()];
                    }
                    s
                }
                1 => {
                    // Ultra-short or ultra-long random hostile read (1..250 bp)
                    let rlen = 1 + ((rng.next_u64() as usize) % 250);
                    (0..rlen)
                        .map(|_| alphabet[(rng.next_u64() as usize) % alphabet.len()])
                        .collect()
                }
                2 => {
                    // Homopolymer / all-N read
                    let rlen = 5 + ((rng.next_u64() as usize) % 80);
                    let ch = if ri % 8 == 0 { b'N' } else { b'A' };
                    vec![ch; rlen]
                }
                _ => {
                    // Junction-spanning slice from tx_inc with 1-bp deletion
                    let start = 160usize.min(tx_inc.len().saturating_sub(60));
                    let end = (start + 90).min(tx_inc.len());
                    let mut s = tx_inc[start..end].to_vec();
                    if s.len() > 25 {
                        s.remove(20);
                    }
                    s
                }
            };
            if seq1.is_empty() {
                seq1.push(b'A');
            }
            fq1.extend_from_slice(&make_fastq_record(&format!("r_{ri}"), &seq1, "", false));
            if paired {
                let mut seq2 = revcomp(&seq1);
                if seq2.len() > 10 && rng.uniform() < 0.3 {
                    seq2.truncate(seq2.len() / 2);
                }
                fq2.extend_from_slice(&make_fastq_record(&format!("r_{ri}"), &seq2, "", false));
            }
        }

        let r1_path = tmp.path().join("prop_R1.fq");
        fs::write(&r1_path, &fq1).unwrap();
        let r2_path = if paired {
            let p = tmp.path().join("prop_R2.fq");
            fs::write(&p, &fq2).unwrap();
            Some(p)
        } else {
            None
        };
        let out = tmp.path().join("prop_out");
        let strand_mode = match strand_idx {
            0 => StrandMode::Unstranded,
            1 => StrandMode::ForwardFR,
            _ => StrandMode::ReverseRF,
        };
        let mut cfg = QuantConfig {
            r1: r1_path,
            r2: r2_path,
            out_prefix: out.clone(),
            bias_correct,
            ..Default::default()
        };
        cfg.align.strand_mode = strand_mode;
        cfg.vbem.use_em = use_em;
        quantify_sample(&idx, &cfg).expect("randomized hostile quant must not fail");
        check_all_quant_outputs_finite(&out);
    }
}

#[test]
fn test_delta_multicovariate_near_boundary_newton_and_smyth_eb() {
    // Regression test for two subtle large-N multivariable Beta-Binomial GLM bugs:
    // (1) Warm-starting the nested null model from a quasi-separated full model beta[..p0]
    //     can trap fit_null in the clamped mu dead zone, inflating LRT 10-15x.
    // (2) Omitting the non-canonical observed-Hessian term `-(1 - 2*mu)*score` slows
    //     convergence on low-dispersion near-boundary events (e.g. phi ~ 5e-4, Psi ~ 0.992),
    //     causing premature termination and phantom LRT > 50 when true LRT < 1.
    let ns = 84usize;
    let p_cols = 10usize; // intercept + 5 centers + 3 pops + 1 tested null_grp
    let mut x = Matrix::zeros(ns, p_cols);
    let mut mask_a = vec![false; ns];
    let mut mask_b = vec![false; ns];
    for s in 0..ns {
        x.set(s, 0, 1.0);
        let center = s % 6;
        if center > 0 {
            x.set(s, center, 1.0);
        }
        let pop = (s / 6) % 4;
        if pop > 0 {
            x.set(s, 5 + pop, 1.0);
        }
        // Orthogonal to center (s % 6) and pop ((s / 6) % 4)
        if ((s % 2) ^ ((s / 6) % 2)) == 0 {
            x.set(s, 9, 1.0);
            mask_a[s] = true;
        } else {
            mask_b[s] = true;
        }
    }
    let design = DesignSpec {
        files: (0..ns).map(|i| PathBuf::from(format!("d{i}.psi.gz"))).collect(),
        sample_names: (0..ns).map(|i| format!("d{i}")).collect(),
        x,
        col_names: vec![
            "(Intercept)".into(),
            "c1".into(),
            "c2".into(),
            "c3".into(),
            "c4".into(),
            "c5".into(),
            "p1".into(),
            "p2".into(),
            "p3".into(),
            "grp:A".into(),
        ],
        col_factors: Vec::new(),
        test_cols: vec![9],
        is_two_group: true,
        group_a_mask: mask_a,
        group_b_mask: mask_b,
        group_a_label: "A".into(),
        group_b_label: "B".into(),
        test_label: "grp:A_vs_B".into(),
        is_continuous_test: false,
    };

    let all_idx: Vec<usize> = (0..ns).collect();
    let reads = vec![30.0; ns];

    // Event 0: near-boundary balanced null (3 non-1.0 in A, 3 non-1.0 in B) at very small fixed phi=5e-4
    let mut psi_bal = vec![1.0; ns];
    for &idx in &[0usize, 14, 28, 1, 15, 29] {
        psi_bal[idx] = 0.90;
    }
    // Event 1: quasi-separated rare-variant null (1 non-1.0 in A, 6 non-1.0 in B) at phi=0.05
    let mut psi_sep = vec![1.0; ns];
    psi_sep[0] = 0.87;
    for &idx in &[1usize, 3, 7, 11, 19, 25] {
        psi_sep[idx] = 0.88;
    }

    let events = vec![
        mk_event("NEAR_BND_BAL", 1, "CE", all_idx.clone(), psi_bal, reads.clone(), 42, 42),
        mk_event("QUASI_SEP", 2, "CE", all_idx, psi_sep, reads, 42, 42),
    ];

    let opts_hi_prec = GlmOptions {
        fixed_phi: Some(5e-4),
        ..Default::default()
    };
    let (res_hi, fdr_hi, _) = fit_glm_cohort(&events, &design, &opts_hi_prec);
    assert_valid_delta_results("near_bnd_high_prec", &res_hi, &fdr_hi, true);
    // Balanced near-boundary null must converge cleanly with tiny LRT (< 2.0, never phantom LRT > 50)
    assert!(
        res_hi[0].lrt < 2.0 && res_hi[0].pvalue > 0.15,
        "near-boundary balanced null inflated: lrt={}, p={}",
        res_hi[0].lrt,
        res_hi[0].pvalue
    );

    let opts_mod = GlmOptions {
        fixed_phi: Some(0.05),
        ..Default::default()
    };
    let (res_mod, fdr_mod, _) = fit_glm_cohort(&events, &design, &opts_mod);
    assert_valid_delta_results("quasi_sep_mod_phi", &res_mod, &fdr_mod, true);
    // Quasi-separated rare-variant null must never suffer 10x warm-start LRT explosion (< 20, not > 100)
    assert!(
        res_mod[1].lrt < 20.0,
        "quasi-separated nested GLM LRT exploded: lrt={}",
        res_mod[1].lrt
    );
}
