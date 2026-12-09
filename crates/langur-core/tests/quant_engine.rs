//! Phase 2 comprehensive test suite for `langur quant`:
//! - Paired-end FR (`--stranded`), RF (`--stranded-reverse` / TruSeq dUTP), and Unstranded protocols
//! - Decoy vs. intronless processed pseudogene scoring parity (strict `best_decoy > best_csg`)
//! - 1-SNP-tolerant novel splice jumps & banded Gotoh gapped indel extension
//! - Connected-component Transcript VBEM + SQUAREM (parent gene absorbs ambiguous reads from silent pseudogene)
//! - MAJIQ-style PCR-stack soft-capping (novel/RI only, never annotated constitutive)
//! - End-to-end 2-pass GC bias feedback, 15-column `.psi.gz` (`Inf_Var`), `.jnc.gz` (`Distinct_Pos`/`Max_Stack`),
//!   `--circ` (`BS`), `--batch` manifest, and 100% thread-count determinism.

use flate2::read::MultiGzDecoder;
use std::io::{BufReader, Cursor, Read};
use tempfile::tempdir;
use langur_core::align::{
    align_paired_reads, align_single_read, AlignConfig, AlignScratch, PairedAlignOutcome,
    SingleAlignOutcome, StrandMode,
};
use langur_core::annotation::{load_gtf_reader, GtfOptions};
use langur_core::events::{psi::apply_pcr_stack_cap, EventConfig};
use langur_core::index::{build_index_from_memory, DecoyMode, IndexBuildConfig, MmapIndex};
use langur_core::io::{quantify_batch_manifest, quantify_sample, QuantConfig};
use langur_core::quant::{solve_cc_vbem, VbemConfig};
use langur_core::seq::revcomp;

fn pseudo_dna(seed: u64, len: usize) -> Vec<u8> {
    let mut s = seed;
    let bases = *b"ACGT";
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        s ^= s >> 12;
        s ^= s << 25;
        s ^= s >> 27;
        let idx = ((s.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 62) & 3) as usize;
        out.push(bases[idx]);
    }
    out
}

fn read_gz_string(path: &std::path::Path) -> String {
    let mut out = String::new();
    MultiGzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_string(&mut out)
        .unwrap();
    out
}

#[test]
fn test_paired_end_strand_protocols_fr_rf_and_unstranded() {
    // Build a chromosome with one `+` gene (G_POS: 3 exons of 100 bp) and one `-` gene (G_NEG: 3 exons of 100 bp)
    let mut chr = pseudo_dna(101, 4000);
    // Insert canonical GT..AG splice sites around introns
    // G_POS: E1 101..200, E2 401..500, E3 701..800
    chr[200..202].copy_from_slice(b"GT");
    chr[398..400].copy_from_slice(b"AG");
    chr[500..502].copy_from_slice(b"GT");
    chr[698..700].copy_from_slice(b"AG");

    // G_NEG (- strand): genomic 1501..1600, 1801..1900, 2101..2200
    let gtf = "\
chr1\tT\texon\t101\t200\t.\t+\t.\tgene_id \"G_POS\"; transcript_id \"TP1\";
chr1\tT\texon\t401\t500\t.\t+\t.\tgene_id \"G_POS\"; transcript_id \"TP1\";
chr1\tT\texon\t701\t800\t.\t+\t.\tgene_id \"G_POS\"; transcript_id \"TP1\";
chr1\tT\texon\t1501\t1600\t.\t-\t.\tgene_id \"G_NEG\"; transcript_id \"TN1\";
chr1\tT\texon\t1801\t1900\t.\t-\t.\tgene_id \"G_NEG\"; transcript_id \"TN1\";
chr1\tT\texon\t2101\t2200\t.\t-\t.\tgene_id \"G_NEG\"; transcript_id \"TN1\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("strand.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 11,
        minimizer_w: 4,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    // Test BOTH `+` gene (gid=0) and `-` gene (gid=1)
    for gid in [0u32, 1u32] {
        let tx_seq = idx.gene_seq(gid); // 300 bp spliced transcript in 5'->3' sense order!
        assert_eq!(tx_seq.len(), 300);

        // Fragment [20..240) -> exact transcriptomic fragment length = 220 bp!
        // 5' sense read (R1 in FR, R2 in RF): tx_seq[20..80] (60 bp)
        // 3' antisense read (R2 in FR, R1 in RF): revcomp(tx_seq[180..240]) (60 bp)
        let mate_sense = &tx_seq[20..80];
        let mate_anti = revcomp(&tx_seq[180..240]);

        // 1. ForwardFR (--stranded): accepts (sense, anti), rejects (anti, sense)
        let cfg_fr = AlignConfig {
            strand_mode: StrandMode::ForwardFR,
            ..Default::default()
        };
        let mut sc = AlignScratch::new(&cfg_fr);
        match align_paired_reads(&idx, mate_sense, &mate_anti, &cfg_fr, &mut sc) {
            PairedAlignOutcome::Mapped(ps) => {
                assert_eq!(ps.len(), 1);
                assert_eq!(ps[0].gene_id, gid);
                assert!(ps[0].r1_is_5p);
                assert_eq!(ps[0].frag_len, Some(220));
            }
            other => panic!("FR should map FR pair on gene {gid}, got {other:?}"),
        }
        assert!(
            matches!(
                align_paired_reads(&idx, &mate_anti, mate_sense, &cfg_fr, &mut sc),
                PairedAlignOutcome::Unmapped
            ),
            "FR must reject RF-oriented pair on gene {gid}"
        );

        // 2. ReverseRF (--stranded-reverse / TruSeq dUTP): accepts (anti, sense), rejects (sense, anti)
        let cfg_rf = AlignConfig {
            strand_mode: StrandMode::ReverseRF,
            ..Default::default()
        };
        let mut sc_rf = AlignScratch::new(&cfg_rf);
        match align_paired_reads(&idx, &mate_anti, mate_sense, &cfg_rf, &mut sc_rf) {
            PairedAlignOutcome::Mapped(ps) => {
                assert_eq!(ps.len(), 1);
                assert_eq!(ps[0].gene_id, gid);
                assert!(!ps[0].r1_is_5p);
                assert_eq!(ps[0].frag_len, Some(220));
            }
            other => panic!("RF should map RF pair on gene {gid}, got {other:?}"),
        }
        assert!(
            matches!(
                align_paired_reads(&idx, mate_sense, &mate_anti, &cfg_rf, &mut sc_rf),
                PairedAlignOutcome::Unmapped
            ),
            "RF must reject FR-oriented pair on gene {gid}"
        );

        // 3. Unstranded: accepts BOTH FR and RF with exact frag_len == 220!
        let cfg_un = AlignConfig {
            strand_mode: StrandMode::Unstranded,
            ..Default::default()
        };
        let mut sc_un = AlignScratch::new(&cfg_un);
        for (r1, r2, exp_r1_5p) in [
            (mate_sense, mate_anti.as_slice(), true),
            (mate_anti.as_slice(), mate_sense, false),
        ] {
            match align_paired_reads(&idx, r1, r2, &cfg_un, &mut sc_un) {
                PairedAlignOutcome::Mapped(ps) => {
                    assert_eq!(ps.len(), 1);
                    assert_eq!(ps[0].gene_id, gid);
                    assert_eq!(ps[0].r1_is_5p, exp_r1_5p);
                    assert_eq!(ps[0].frag_len, Some(220));
                }
                other => panic!("Unstranded failed on gene {gid}: {other:?}"),
            }
        }
    }
}

#[test]
fn test_decoy_vs_processed_pseudogene_strict_inequality_parity() {
    // Safeguard #1:
    // - Parent gene G_PARENT has E1 (60 bp) + intron + E2 (60 bp).
    // - Intergenic locus 1 has an INTRONLESS processed pseudogene with IDENTICAL E1 + E2 sequence (120 bp).
    // - Intergenic locus 2 has a diverged pseudogene with 2 pseudogene-specific SNPs in E1 + E2.
    let mut chr = pseudo_dna(202, 2500);
    let e1 = pseudo_dna(303, 60);
    let e2 = pseudo_dna(404, 60);
    chr[100..160].copy_from_slice(&e1);
    chr[160..162].copy_from_slice(b"GT");
    chr[358..360].copy_from_slice(b"AG");
    chr[360..420].copy_from_slice(&e2);

    // Exact intronless processed pseudogene at 1-based 1001..1120
    let mut spliced_mrna = Vec::new();
    spliced_mrna.extend_from_slice(&e1);
    spliced_mrna.extend_from_slice(&e2);
    chr[1000..1120].copy_from_slice(&spliced_mrna);

    // Diverged pseudogene with 2 SNPs at 1-based 1801..1920
    let mut diverged_pseudo = spliced_mrna.clone();
    diverged_pseudo[40] = if diverged_pseudo[40] == b'A' { b'G' } else { b'A' };
    diverged_pseudo[80] = if diverged_pseudo[80] == b'C' { b'T' } else { b'C' };
    chr[1800..1920].copy_from_slice(&diverged_pseudo);

    let gtf = "\
chr1\tT\texon\t101\t160\t.\t+\t.\tgene_id \"G_PARENT\"; transcript_id \"TP\";
chr1\tT\texon\t361\t420\t.\t+\t.\tgene_id \"G_PARENT\"; transcript_id \"TP\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("pseudo_decoy.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 11,
        minimizer_w: 4,
        decoy_mode: DecoyMode::SelectiveGenome,
        decoy_window_pad: 30,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();
    assert!(idx.decoys().len() >= 2);

    let acfg = AlignConfig::default();
    let mut sc = AlignScratch::new(&acfg);

    // 1. Real spliced mRNA read spanning E1-E2 (exact tie with intronless pseudogene decoy):
    //    MUST NOT be discarded! Must map cleanly to G_PARENT across nodes [0, 1].
    let mrna_read = &spliced_mrna[20..100]; // 80 bp (40 bp E1 + 40 bp E2)
    match align_single_read(&idx, mrna_read, &acfg, &mut sc) {
        SingleAlignOutcome::Mapped(alns) => {
            assert_eq!(alns.len(), 1);
            assert_eq!(alns[0].gene_id, 0);
            assert_eq!(alns[0].node_path().as_slice(), &[0, 1]);
            assert_eq!(alns[0].score, 80 * acfg.match_score);
        }
        other => panic!("spliced mRNA read must survive tie against intronless pseudogene decoy, got {other:?}"),
    }

    // 2. Read truly originating from the diverged pseudogene (contains both pseudogene SNPs):
    //    `best_decoy_score (160) > best_csg_score (148)` -> MUST be discarded as DecoyFiltered!
    let pseudo_read = &diverged_pseudo[20..100];
    match align_single_read(&idx, pseudo_read, &acfg, &mut sc) {
        SingleAlignOutcome::DecoyFiltered => {}
        other => panic!("diverged pseudogene read must be DecoyFiltered, got {other:?}"),
    }
}

#[test]
fn test_snp_tolerant_novel_splice_jump_and_banded_gapped_indel() {
    // 3 exons: E1 (101..180), E2 (301..380), E3 (501..580).
    // Only isoform E1-E2-E3 is annotated -> E1-E3 skipping is a NOVEL combinatorial junction!
    let mut chr = pseudo_dna(505, 1000);
    chr[180..182].copy_from_slice(b"GT");
    chr[298..300].copy_from_slice(b"AG");
    chr[380..382].copy_from_slice(b"GT");
    chr[498..500].copy_from_slice(b"AG");

    let gtf = "\
chr1\tT\texon\t101\t180\t.\t+\t.\tgene_id \"G_SKIP\"; transcript_id \"T_FULL\";
chr1\tT\texon\t301\t380\t.\t+\t.\tgene_id \"G_SKIP\"; transcript_id \"T_FULL\";
chr1\tT\texon\t501\t580\t.\t+\t.\tgene_id \"G_SKIP\"; transcript_id \"T_FULL\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("snp_indel.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 11,
        minimizer_w: 4,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    let acfg = AlignConfig::default();
    let mut sc = AlignScratch::new(&acfg);

    // 1. Novel E1->E3 read with 1 SNP sitting just 3 bp past the acceptor splice site (12 bp overhang)!
    let mut novel_snp_read = Vec::new();
    novel_snp_read.extend_from_slice(&chr[120..180]); // 60 bp of E1
    novel_snp_read.extend_from_slice(&chr[500..512]); // 12 bp of E3
    novel_snp_read[63] = if novel_snp_read[63] == b'A' { b'C' } else { b'A' }; // 1 SNP inside 12 bp splice overhang!

    match align_single_read(&idx, &novel_snp_read, &acfg, &mut sc) {
        SingleAlignOutcome::Mapped(alns) => {
            assert_eq!(alns.len(), 1);
            assert_eq!(
                alns[0].node_path().as_slice(),
                &[0, 2],
                "1-SNP-tolerant novel splice jump must discover E1->E3 skipping"
            );
        }
        other => panic!("SNP-containing novel junction read failed to align: {other:?}"),
    }

    // 2. Exonic read with a 2-bp insertion inside E1 -> triggers banded Gotoh gapped extension!
    let mut indel_read = Vec::new();
    indel_read.extend_from_slice(&chr[100..140]);
    indel_read.extend_from_slice(b"GT"); // 2 bp insertion
    indel_read.extend_from_slice(&chr[140..178]); // total 80 bp
    match align_single_read(&idx, &indel_read, &acfg, &mut sc) {
        SingleAlignOutcome::Mapped(alns) => {
            assert_eq!(alns.len(), 1);
            assert_eq!(alns[0].node_path().as_slice(), &[0]);
            // Gapped alignment recovers the full 78 matching bases minus 2-bp gap penalty (-7) = ~149,
            // way above ungapped truncation score (40 * 2 = 80)!
            assert!(
                alns[0].score > 130,
                "expected banded Gotoh gapped score > 130, got {}",
                alns[0].score
            );
            assert!(alns[0].segs[0].indels >= 2);
        }
        other => panic!("indel read failed to align via banded Gotoh aligner: {other:?}"),
    }
}

#[test]
fn test_cc_vbem_parent_gene_absorbs_ambiguous_reads_from_silent_pseudogene() {
    // Gene 0 (PARENT): 2 exons + unique UTR3 -> tx 0 (len 600)
    // Gene 1 (PSEUDO): identical shared exons -> tx 1 (len 600)
    let chr = pseudo_dna(707, 2500);
    let gtf = "\
chr1\tT\texon\t101\t700\t.\t+\t.\tgene_id \"PARENT\"; transcript_id \"T_PARENT\";
chr1\tT\texon\t1101\t1700\t.\t+\t.\tgene_id \"PSEUDO\"; transcript_id \"T_PSEUDO\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("vbem.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 11,
        minimizer_w: 4,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    // 50 unique reads on T_PARENT (tx 0) + 50 completely ambiguous reads shared between [0, 1]
    let ecs = vec![
        (smallvec::smallvec![0u32], 50.0),
        (smallvec::smallvec![0u32, 1u32], 50.0),
    ];
    let eff_lens = vec![500.0, 500.0];
    let res = solve_cc_vbem(&idx, &ecs, eff_lens, &VbemConfig::default(), None);

    assert_eq!(res.num_components, 1);
    assert!(
        res.tx_counts[0] > 99.5,
        "VBEM must route >99.5% of ambiguous reads to expressed PARENT (got {:.3})",
        res.tx_counts[0]
    );
    assert!(
        res.tx_counts[1] < 0.5,
        "silent PSEUDO should get <0.5 reads (got {:.3})",
        res.tx_counts[1]
    );
}

#[test]
fn test_pcr_stack_soft_cap_rules() {
    let cfg = EventConfig {
        stack_filter: true,
        stack_min_count: 10.0,
        stack_cap_reads: 2.0,
        min_overhang: 8,
        mean_read_len: 100.0,
        ..Default::default()
    };
    // 1. Novel junction with 25 reads all at 1 position -> capped to 2.0
    assert_eq!(apply_pcr_stack_cap(25.0, 1, false, false, &cfg), 2.0);
    // 2. RI-touching junction with 25 reads at 1 position -> capped to 2.0
    assert_eq!(apply_pcr_stack_cap(25.0, 1, true, true, &cfg), 2.0);
    // 3. Annotated constitutive (non-RI) junction at 1 position -> NEVER capped!
    assert_eq!(apply_pcr_stack_cap(25.0, 1, true, false, &cfg), 25.0);
    // 4. Novel junction with diverse positions (distinct_pos == 5) -> NEVER capped!
    assert_eq!(apply_pcr_stack_cap(25.0, 5, false, false, &cfg), 25.0);
    // 5. Ultra-short read geometry where multiple start positions aren't possible -> NEVER capped!
    let mut short_cfg = cfg.clone();
    short_cfg.mean_read_len = 18.0; // < 2*8 + 4 = 20
    assert_eq!(apply_pcr_stack_cap(25.0, 1, false, false, &short_cfg), 25.0);
    // 6. --no-stack-filter escape hatch disables capping
    let mut off_cfg = cfg.clone();
    off_cfg.stack_filter = false;
    assert_eq!(apply_pcr_stack_cap(25.0, 1, false, false, &off_cfg), 25.0);
}

#[test]
fn test_end_to_end_quant_psi_circ_bias_batch_and_thread_determinism() {
    // Gene with Cassette Exon (E1 -> E2 -> E3 vs E1 -> E3)
    // E1: 101..200 (100 bp), E2: 401..500 (100 bp, CE), E3: 701..800 (100 bp)
    let mut chr = pseudo_dna(909, 1200);
    chr[200..202].copy_from_slice(b"GT");
    chr[398..400].copy_from_slice(b"AG");
    chr[500..502].copy_from_slice(b"GT");
    chr[698..700].copy_from_slice(b"AG");

    let gtf = "\
chr1\tT\texon\t101\t200\t.\t+\t.\tgene_id \"G_CE\"; transcript_id \"T_INC\";
chr1\tT\texon\t401\t500\t.\t+\t.\tgene_id \"G_CE\"; transcript_id \"T_INC\";
chr1\tT\texon\t701\t800\t.\t+\t.\tgene_id \"G_CE\"; transcript_id \"T_INC\";
chr1\tT\texon\t101\t200\t.\t+\t.\tgene_id \"G_CE\"; transcript_id \"T_EXC\";
chr1\tT\texon\t701\t800\t.\t+\t.\tgene_id \"G_CE\"; transcript_id \"T_EXC\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("ce.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 11,
        minimizer_w: 4,
        decoy_mode: DecoyMode::SelectiveGenome,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    let e1 = &chr[100..200];
    let e2 = &chr[400..500];
    let e3 = &chr[700..800];
    let mut t_inc = Vec::new();
    t_inc.extend_from_slice(e1);
    t_inc.extend_from_slice(e2);
    t_inc.extend_from_slice(e3);
    let mut t_exc = Vec::new();
    t_exc.extend_from_slice(e1);
    t_exc.extend_from_slice(e3);

    // Synthesize 60 reads:
    // - 20 reads across E1-E2 junction (diverse positions)
    // - 20 reads across E2-E3 junction (diverse positions)
    // - 20 reads across E1-E3 skipping junction (diverse positions)
    //   -> True PSI of E2 = (40/2) / (40/2 + 20) = 20 / 40 = 0.50!
    // - Plus 5 circular back-splicing reads across E2->E2 (back-splice from end of E2 to start of E2)!
    let mut fq = String::new();
    let mut rid = 0usize;
    for i in 0..20 {
        let off = 60 + (i % 15);
        let r = std::str::from_utf8(&t_inc[off..off + 70]).unwrap();
        fq.push_str(&format!("@r{rid}\n{r}\n+\n{}\n", "I".repeat(r.len())));
        rid += 1;
    }
    for i in 0..20 {
        let off = 160 + (i % 15);
        let r = std::str::from_utf8(&t_inc[off..off + 70]).unwrap();
        fq.push_str(&format!("@r{rid}\n{r}\n+\n{}\n", "I".repeat(r.len())));
        rid += 1;
    }
    for i in 0..20 {
        let off = 60 + (i % 15);
        let r = std::str::from_utf8(&t_exc[off..off + 70]).unwrap();
        fq.push_str(&format!("@r{rid}\n{r}\n+\n{}\n", "I".repeat(r.len())));
        rid += 1;
    }
    let mut bs_seq = Vec::new();
    bs_seq.extend_from_slice(&e2[60..100]); // 40 bp end of E2
    bs_seq.extend_from_slice(&e2[0..30]); // 30 bp start of E2
    let bs_str = std::str::from_utf8(&bs_seq).unwrap();
    for _ in 0..5 {
        fq.push_str(&format!("@r{rid}\n{bs_str}\n+\n{}\n", "I".repeat(bs_str.len())));
        rid += 1;
    }

    let fq_path = dir.path().join("sample.fq");
    std::fs::write(&fq_path, &fq).unwrap();

    // Run 1: single-threaded (via small chunk_size=7 so multi-chunk wave logic is exercised!)
    let out1 = dir.path().join("run1");
    let mut qcfg = QuantConfig {
        r1: fq_path.clone(),
        r2: None,
        out_prefix: out1.clone(),
        bias_correct: true,
        chunk_size: 7,
        chunks_per_wave: 4,
        ..Default::default()
    };
    qcfg.align.allow_circ = true;
    qcfg.events.allow_circ = true;

    let pool1 = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
    let sum1 = pool1.install(|| quantify_sample(&idx, &qcfg)).unwrap();
    assert_eq!(sum1.total_reads, 65);
    assert_eq!(sum1.mapped_reads, 65);
    assert!(sum1.vbem_pass2_iters > 0 || sum1.num_vbem_components >= 1);

    // Run 2: 4 threads with the exact same input -> outputs MUST be 100% identical!
    let out4 = dir.path().join("run4");
    let mut qcfg4 = qcfg.clone();
    qcfg4.out_prefix = out4.clone();
    let pool4 = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
    let _sum4 = pool4.install(|| quantify_sample(&idx, &qcfg4)).unwrap();

    for ext in ["psi.gz", "gene.tpm.gz", "isoform.tpm.gz", "jnc.gz"] {
        let s1 = read_gz_string(&dir.path().join(format!("run1.{ext}")));
        let s4 = read_gz_string(&dir.path().join(format!("run4.{ext}")));
        assert_eq!(s1, s4, "1-thread vs 4-thread mismatch in .{ext}!");
    }

    // Verify 15-column `.psi.gz` header + CE PSI ≈ 0.50 + BS row emitted!
    let psi_txt = read_gz_string(&dir.path().join("run1.psi.gz"));
    let mut lines = psi_txt.lines();
    let hdr = lines.next().unwrap();
    assert_eq!(hdr.split('\t').count(), 15);
    assert!(hdr.ends_with("\tInf_Var"));

    let mut saw_ce = false;
    let mut saw_bs = false;
    for l in lines {
        let cols: Vec<&str> = l.split('\t').collect();
        assert_eq!(cols.len(), 15);
        if cols[4] == "CE" {
            let psi: f64 = cols[5].parse().unwrap();
            let iv: f64 = cols[14].parse().unwrap();
            assert!((psi - 0.5).abs() < 0.15, "expected CE PSI near 0.5, got {psi}");
            assert!(iv > 0.0 && iv < 0.1, "expected valid Inf_Var, got {iv}");
            saw_ce = true;
        }
        if cols[4] == "BS" {
            saw_bs = true;
        }
    }
    assert!(saw_ce, "expected CE event in .psi.gz");
    assert!(saw_bs, "expected BS circular event in .psi.gz with --circ");

    // Verify `.isoform.tpm.gz` emits tximport-compatible Length & EffectiveLength columns
    let iso_txt = read_gz_string(&dir.path().join("run1.isoform.tpm.gz"));
    let mut iso_lines = iso_txt.lines();
    assert_eq!(
        iso_lines.next().unwrap(),
        "Isoform\tTpM\tRead_Counts\tLength\tEffectiveLength"
    );
    let mut saw_iso = false;
    for l in iso_lines {
        let cols: Vec<&str> = l.split('\t').collect();
        assert_eq!(cols.len(), 5, "expected 5 columns in isoform.tpm.gz: {l}");
        let raw_len: u32 = cols[3].parse().unwrap();
        let eff_len: f64 = cols[4].parse().unwrap();
        assert!(raw_len > 0 && eff_len.is_finite() && eff_len > 0.0 && eff_len <= raw_len as f64);
        saw_iso = true;
    }
    assert!(saw_iso, "expected transcript rows in .isoform.tpm.gz");

    // Verify `.jnc.gz` contains Distinct_Pos & Max_Stack columns
    let jnc_txt = read_gz_string(&dir.path().join("run1.jnc.gz"));
    let j_hdr = jnc_txt.lines().next().unwrap();
    assert!(j_hdr.ends_with("\tDistinct_Pos\tMax_Stack"));

    // Verify `--batch` manifest runner
    let manifest_path = dir.path().join("manifest.csv");
    let b_out = dir.path().join("batch_s1");
    std::fs::write(
        &manifest_path,
        format!(
            "sample,r1,r2,out_prefix\ns1,{},,{}\n",
            fq_path.display(),
            b_out.display()
        ),
    )
    .unwrap();
    let batch_res = quantify_batch_manifest(&idx, &manifest_path, &qcfg).unwrap();
    assert_eq!(batch_res.len(), 1);
    assert_eq!(batch_res[0].0, "s1");
    assert_eq!(batch_res[0].1.mapped_reads, 65);
}

#[test]
fn test_regression_gc_bias_no_double_counting() {
    // Review Item 1: Verify Stage 1 Pass 2 applies GC bias ONCE (via `gc_eff_lens`, NOT squared
    // by also applying `joint_adjusted` to Pass 2 ECs).
    // Setup:
    // - G_ANCHOR (600 bp): 300 bp low-GC (~25% GC) + 300 bp high-GC (~75% GC) on ONE transcript,
    //   with 3x more reads from its high-GC half than its low-GC half -> identifies true GC bias!
    // - G_LOW (300 bp, ~25% GC) with 100 reads and G_HIGH (300 bp, ~75% GC) with 200 reads
    //   (2:1 observed ratio caused by ~2x GC capture bias -> true ratio ~1:1).
    let make_gc_seq = |seed: u64, len: usize, high_gc: bool| -> Vec<u8> {
        let raw = pseudo_dna(seed, len);
        raw.into_iter()
            .enumerate()
            .map(|(i, b)| {
                if i % 4 != 0 {
                    if high_gc && (b == b'A' || b == b'T') {
                        if i % 2 == 0 { b'G' } else { b'C' }
                    } else if !high_gc && (b == b'G' || b == b'C') {
                        if i % 2 == 0 { b'A' } else { b'T' }
                    } else {
                        b
                    }
                } else {
                    b
                }
            })
            .collect()
    };

    let low_gc = make_gc_seq(1111, 300, false);
    let high_gc = make_gc_seq(2222, 300, true);
    let anc_low = make_gc_seq(3333, 300, false);
    let anc_high = make_gc_seq(4444, 300, true);

    let mut chr = vec![b'A'; 3000];
    chr[100..400].copy_from_slice(&low_gc);
    chr[700..1000].copy_from_slice(&high_gc);
    chr[1400..1700].copy_from_slice(&anc_low);
    chr[1700..2000].copy_from_slice(&anc_high);

    let gtf = "\
chr1\tT\texon\t101\t400\t.\t+\t.\tgene_id \"G_LOW\"; transcript_id \"T_LOW\";
chr1\tT\texon\t701\t1000\t.\t+\t.\tgene_id \"G_HIGH\"; transcript_id \"T_HIGH\";
chr1\tT\texon\t1401\t2000\t.\t+\t.\tgene_id \"G_ANCHOR\"; transcript_id \"T_ANCHOR\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("gc.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 11,
        minimizer_w: 4,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    let mut fq = String::new();
    let mut rid = 0usize;
    // G_LOW: 100 reads across uniform offsets
    for i in 0..100 {
        let off = (i * 2) % 200;
        let r = std::str::from_utf8(&low_gc[off..off + 70]).unwrap();
        fq.push_str(&format!("@r{rid}\n{r}\n+\n{}\n", "I".repeat(70)));
        rid += 1;
    }
    // G_HIGH: 200 reads across uniform offsets (2:1 observed ratio)
    for i in 0..200 {
        let off = i % 200;
        let r = std::str::from_utf8(&high_gc[off..off + 70]).unwrap();
        fq.push_str(&format!("@r{rid}\n{r}\n+\n{}\n", "I".repeat(70)));
        rid += 1;
    }
    // G_ANCHOR: 100 reads from low-GC half + 400 reads from high-GC half (strong GC bias signal!)
    for i in 0..100 {
        let off = (i * 2) % 200;
        let r = std::str::from_utf8(&anc_low[off..off + 70]).unwrap();
        fq.push_str(&format!("@r{rid}\n{r}\n+\n{}\n", "I".repeat(70)));
        rid += 1;
    }
    for i in 0..400 {
        let off = i % 200;
        let r = std::str::from_utf8(&anc_high[off..off + 70]).unwrap();
        fq.push_str(&format!("@r{rid}\n{r}\n+\n{}\n", "I".repeat(70)));
        rid += 1;
    }

    let fq_path = dir.path().join("gc.fq");
    std::fs::write(&fq_path, &fq).unwrap();

    let mut q_cfg = QuantConfig {
        r1: fq_path,
        out_prefix: dir.path().join("raw"),
        bias_correct: false,
        ..Default::default()
    };
    quantify_sample(&idx, &q_cfg).unwrap();

    q_cfg.bias_correct = true;
    q_cfg.out_prefix = dir.path().join("corr");
    quantify_sample(&idx, &q_cfg).unwrap();

    let parse_tpms = |p: std::path::PathBuf| -> (f64, f64) {
        let txt = read_gz_string(&p);
        let mut t_low = 0.0;
        let mut t_high = 0.0;
        for l in txt.lines().skip(1) {
            let c: Vec<&str> = l.split('\t').collect();
            if c[0] == "T_LOW" {
                t_low = c[1].parse().unwrap();
            } else if c[0] == "T_HIGH" {
                t_high = c[1].parse().unwrap();
            }
        }
        (t_low, t_high)
    };

    let (raw_l, raw_h) = parse_tpms(dir.path().join("raw.isoform.tpm.gz"));
    let (cor_l, cor_h) = parse_tpms(dir.path().join("corr.isoform.tpm.gz"));

    let raw_ratio = raw_h / raw_l;
    let corr_ratio = cor_h / cor_l;
    assert!((raw_ratio - 2.0).abs() < 0.05);
    // GC correction must reduce the biased 2.0 ratio toward 1.0 WITHOUT squaring/over-inverting!
    assert!(
        corr_ratio < raw_ratio && corr_ratio > 0.75,
        "GC bias correction should reduce ratio from ~2.0 toward ~1.0 without double-counting (raw={raw_ratio:.3}, corr={corr_ratio:.3})"
    );
}

#[test]
fn test_regression_microexon_15bp_psi_is_unbiased() {
    // Review Item 2: 15 bp internal cassette microexon (E1=150 bp, E2=15 bp, E3=150 bp).
    // Simulate 100 bp reads with 50% inclusion and 50% skipping across uniform start positions.
    // Verified: PSI must stay within |psi - 0.50| < 0.05 (not inflated to > 0.90!).
    let mut chr = pseudo_dna(3333, 1500);
    chr[250..252].copy_from_slice(b"GT");
    chr[498..500].copy_from_slice(b"AG");
    chr[515..517].copy_from_slice(b"GT");
    chr[798..800].copy_from_slice(b"AG");

    let gtf = "\
chr1\tT\texon\t101\t250\t.\t+\t.\tgene_id \"G_MICRO\"; transcript_id \"T_INC\";
chr1\tT\texon\t501\t515\t.\t+\t.\tgene_id \"G_MICRO\"; transcript_id \"T_INC\";
chr1\tT\texon\t801\t950\t.\t+\t.\tgene_id \"G_MICRO\"; transcript_id \"T_INC\";
chr1\tT\texon\t101\t250\t.\t+\t.\tgene_id \"G_MICRO\"; transcript_id \"T_EXC\";
chr1\tT\texon\t801\t950\t.\t+\t.\tgene_id \"G_MICRO\"; transcript_id \"T_EXC\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("micro15.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 11,
        minimizer_w: 4,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    let e1 = &chr[100..250]; // 150 bp
    let e2 = &chr[500..515]; // 15 bp microexon
    let e3 = &chr[800..950]; // 150 bp
    let mut t_inc = Vec::new();
    t_inc.extend_from_slice(e1);
    t_inc.extend_from_slice(e2);
    t_inc.extend_from_slice(e3);
    let mut t_exc = Vec::new();
    t_exc.extend_from_slice(e1);
    t_exc.extend_from_slice(e3);

    // Sample 100 bp reads uniformly covering the junction region of T_INC (100 reads) and T_EXC (100 reads).
    // Note: Every read starting at off in 65..145 on T_INC spans E1->E2->E3 (contributing 1 count to E1-E2 AND 1 to E2-E3),
    // and every read starting at off in 65..145 on T_EXC spans E1->E3 (contributing 1 count to E1-E3).
    // So E1-E2 = 80, E2-E3 = 80, E1-E3 = 80 -> true PSI = (160 / 2) / (160 / 2 + 80) = 0.5000!
    let mut fq = String::new();
    let mut rid = 0usize;
    for off in 65..145 {
        let ri = std::str::from_utf8(&t_inc[off..off + 100]).unwrap();
        fq.push_str(&format!("@i{rid}\n{ri}\n+\n{}\n", "I".repeat(100)));
        rid += 1;
        let re = std::str::from_utf8(&t_exc[off..off + 100]).unwrap();
        fq.push_str(&format!("@e{rid}\n{re}\n+\n{}\n", "I".repeat(100)));
        rid += 1;
    }

    let fq_path = dir.path().join("micro15.fq");
    std::fs::write(&fq_path, &fq).unwrap();
    let out = dir.path().join("micro_out");
    let qcfg = QuantConfig {
        r1: fq_path,
        out_prefix: out,
        bias_correct: false,
        ..Default::default()
    };
    quantify_sample(&idx, &qcfg).unwrap();

    let psi_txt = read_gz_string(&dir.path().join("micro_out.psi.gz"));
    let ce_line = psi_txt
        .lines()
        .skip(1)
        .find(|l| l.split('\t').nth(4) == Some("CE"))
        .expect("expected CE row for 15 bp microexon");
    let psi: f64 = ce_line.split('\t').nth(5).unwrap().parse().unwrap();
    assert!(
        (psi - 0.50).abs() < 0.05,
        "15 bp microexon PSI must be ~0.50 (got {psi:.4}, line={ce_line})"
    );
}

#[test]
fn test_regression_snp_1bp_before_donor_splice_boundary() {
    // Review Item 3: A SNP sitting 1 bp before the donor splice site (last base of E1) must NOT
    // stall extension before the boundary and soft-clip E2!
    let mut chr = pseudo_dna(4444, 1000);
    chr[180..182].copy_from_slice(b"GT");
    chr[398..400].copy_from_slice(b"AG");
    let gtf = "\
chr1\tT\texon\t101\t180\t.\t+\t.\tgene_id \"G_SNP\"; transcript_id \"T1\";
chr1\tT\texon\t401\t480\t.\t+\t.\tgene_id \"G_SNP\"; transcript_id \"T1\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("snp_boundary.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 11,
        minimizer_w: 4,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    // Read: last 45 bp of E1 + first 35 bp of E2 (80 bp total), with a SNP at index 44 (1 bp before donor!)
    let mut read_don_snp = Vec::new();
    read_don_snp.extend_from_slice(&chr[135..180]);
    read_don_snp.extend_from_slice(&chr[400..435]);
    read_don_snp[44] = if read_don_snp[44] == b'A' { b'G' } else { b'A' };

    let acfg = AlignConfig::default();
    let mut sc = AlignScratch::new(&acfg);
    match align_single_read(&idx, &read_don_snp, &acfg, &mut sc) {
        SingleAlignOutcome::Mapped(alns) => {
            assert_eq!(alns.len(), 1);
            assert_eq!(
                alns[0].node_path().as_slice(),
                &[0, 1],
                "read with SNP 1 bp before donor splice site must cross junction into E2"
            );
            assert_eq!(alns[0].soft_right, 0);
        }
        other => panic!("read with SNP 1 bp before donor failed to map: {other:?}"),
    }

    // Symmetrically: read seeded inside E2 extending backward with a SNP 1 bp after acceptor (index 45)
    let mut read_acc_snp = Vec::new();
    read_acc_snp.extend_from_slice(&chr[145..180]); // 35 bp E1
    read_acc_snp.extend_from_slice(&chr[400..445]); // 45 bp E2
    read_acc_snp[35] = if read_acc_snp[35] == b'C' { b'T' } else { b'C' };
    match align_single_read(&idx, &read_acc_snp, &acfg, &mut sc) {
        SingleAlignOutcome::Mapped(alns) => {
            assert_eq!(alns.len(), 1);
            assert_eq!(
                alns[0].node_path().as_slice(),
                &[0, 1],
                "read with SNP 1 bp after acceptor must cross junction cleanly"
            );
            assert_eq!(alns[0].soft_left, 0);
        }
        other => panic!("read with SNP 1 bp after acceptor failed to map: {other:?}"),
    }
}

#[test]
fn test_regression_pure_inclusion_exclusion_path_psi_and_ts_no_duplicate_nodes() {
    // Review Item 4:
    // Gene has tandem TS (2 alt tx starts at 101 & 151) + CE (401..500) + E3 (701..800).
    let chr = pseudo_dna(5555, 1200);
    let gtf = "\
chr1\tT\texon\t101\t200\t.\t+\t.\tgene_id \"G_EV\"; transcript_id \"T1\";
chr1\tT\texon\t401\t500\t.\t+\t.\tgene_id \"G_EV\"; transcript_id \"T1\";
chr1\tT\texon\t701\t800\t.\t+\t.\tgene_id \"G_EV\"; transcript_id \"T1\";
chr1\tT\texon\t151\t200\t.\t+\t.\tgene_id \"G_EV\"; transcript_id \"T2\";
chr1\tT\texon\t701\t800\t.\t+\t.\tgene_id \"G_EV\"; transcript_id \"T2\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("ev_reg.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 11,
        minimizer_w: 4,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    // Pure inclusion on CE (node 2, 0-based): edges 1->2 and 2->3 only (no skipping edge 1->3)
    // Plus node counts on TS (node 0 & node 1)
    let mut final_nodes = rustc_hash::FxHashMap::default();
    final_nodes.insert((0u32, 0u16), 20.0);
    final_nodes.insert((0u32, 1u16), 30.0);

    let mut edges_inc = rustc_hash::FxHashMap::default();
    edges_inc.insert((0u32, 1u16, 2u16), (20.0, 10, 2));
    edges_inc.insert((0u32, 2u16, 3u16), (20.0, 10, 2));

    let evts_inc = langur_core::events::quantify_all_events(
        &idx,
        &final_nodes,
        &edges_inc,
        &EventConfig::default(),
    );

    // Verify ZERO duplicate node indices emitted (TS anchor node must not be duplicated!)
    let node_ids: Vec<u32> = evts_inc.iter().map(|e| e.node_1based).collect();
    let mut uniq_ids = node_ids.clone();
    uniq_ids.sort_unstable();
    uniq_ids.dedup();
    assert_eq!(
        node_ids.len(),
        uniq_ids.len(),
        "duplicate node rows emitted: {node_ids:?}"
    );

    // Verify pure-inclusion CE has PSI == 1.0 AND inc_paths path psi == 1.0 (never 0.0!)
    let ce_inc = evts_inc.iter().find(|e| e.event_type == "CE").unwrap();
    assert_eq!(ce_inc.psi, Some(1.0));
    let sum_inc_psi: f64 = ce_inc.inc_paths.iter().map(|(_, p)| *p).sum();
    assert!(
        (sum_inc_psi - 1.0).abs() < 1e-6,
        "pure-inclusion inc_paths must sum to 1.0, got {sum_inc_psi}"
    );

    // Pure exclusion on CE: only skipping edge 1->3
    let mut edges_exc = rustc_hash::FxHashMap::default();
    edges_exc.insert((0u32, 1u16, 3u16), (20.0, 10, 2));
    let evts_exc = langur_core::events::quantify_all_events(
        &idx,
        &final_nodes,
        &edges_exc,
        &EventConfig::default(),
    );
    let ce_exc = evts_exc.iter().find(|e| e.event_type == "CE").unwrap();
    assert_eq!(ce_exc.psi, Some(0.0));
    let sum_exc_psi: f64 = ce_exc.exc_paths.iter().map(|(_, p)| *p).sum();
    assert!(
        (sum_exc_psi - 1.0).abs() < 1e-6,
        "pure-exclusion exc_paths must sum to 1.0, got {sum_exc_psi}"
    );
}

#[test]
fn test_regression_sam_orientation_revcomp_and_indel_cigar() {
    // Review Item 5: Verify SAM FLAG 0x10 = `pos_strand != read_is_sense`, revcomp'd SEQ + reversed
    // QUAL when genomic_minus, and exact CIGAR query/ref consumption when indels + introns occur.
    let mut chr = pseudo_dna(6666, 1000);
    chr[180..182].copy_from_slice(b"GT");
    chr[298..300].copy_from_slice(b"AG");
    let gtf = "\
chr1\tT\texon\t101\t180\t.\t+\t.\tgene_id \"G_POS\"; transcript_id \"TP\";
chr1\tT\texon\t301\t380\t.\t+\t.\tgene_id \"G_POS\"; transcript_id \"TP\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("sam.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 11,
        minimizer_w: 4,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    // Antisense (RF) read aligning to `+` strand gene -> genomic_minus == true (FLAG 0x10 set, SEQ revcomp'd!)
    let mut spliced_sense = Vec::new();
    spliced_sense.extend_from_slice(&chr[140..180]); // 40 bp E1
    spliced_sense.extend_from_slice(&chr[300..340]); // 40 bp E2
    let anti_read = revcomp(&spliced_sense);
    let qual: Vec<u8> = (0..80).map(|i| b'!' + ((i % 40) as u8)).collect();
    let rev_qual: Vec<u8> = qual.iter().rev().copied().collect();

    let acfg = AlignConfig::default();
    let mut sc = AlignScratch::new(&acfg);
    let SingleAlignOutcome::Mapped(alns) = align_single_read(&idx, &anti_read, &acfg, &mut sc) else {
        panic!("expected mapped antisense read");
    };
    assert!(!alns[0].read_is_sense);

    let sam = langur_core::io::writers::format_sam_line(
        &idx,
        b"read_anti",
        &anti_read,
        &qual,
        &alns[0],
        false,
        true,
        false,
    );
    let cols: Vec<&str> = sam.trim_end().split('\t').collect();
    let flag: u16 = cols[1].parse().unwrap();
    assert_ne!(flag & 0x10, 0, "antisense read on + gene must set FLAG 0x10");
    assert_eq!(cols[3], "141");
    assert_eq!(cols[5], "40M120N40M");
    assert_eq!(cols[9].as_bytes(), spliced_sense.as_slice());
    assert_eq!(cols[10].as_bytes(), rev_qual.as_slice());

    // Indel read (2 bp insertion in E1): verify CIGAR includes `2I` and query consumption == read_len
    let mut indel_read = Vec::new();
    indel_read.extend_from_slice(&chr[100..140]);
    indel_read.extend_from_slice(b"GT");
    indel_read.extend_from_slice(&chr[140..178]);
    let SingleAlignOutcome::Mapped(alns_i) = align_single_read(&idx, &indel_read, &acfg, &mut sc) else {
        panic!("expected mapped indel read");
    };
    let sam_i = langur_core::io::writers::format_sam_line(
        &idx,
        b"read_ins",
        &indel_read,
        &qual,
        &alns_i[0],
        false,
        true,
        false,
    );
    let cols_i: Vec<&str> = sam_i.trim_end().split('\t').collect();
    assert!(
        cols_i[5].contains('I'),
        "expected insertion op 'I' in CIGAR, got {}",
        cols_i[5]
    );
}

#[test]
fn test_regression_shared_upstream_ts_edge_and_26bp_ce_psi() {
    // Reproduces the ENSG00000168385 human-scale bug:
    // - Exon 1 has tandem TSS starts creating a tiny 3 bp contiguous TS sub-node (`node 1` = 298..300)
    //   immediately contiguous with upstream `node 0` (101..297) and downstream donor `node 2` (301..360).
    // - Exon 2 is a 26 bp CE cassette exon (`node 3` = 701..726).
    // - Exon 3 has tandem TES stops creating a tiny 3 bp contiguous TE sub-node (`node 4` = 1101..1103)
    //   contiguous with `node 5` (1104..1300).
    // With ~98% true inclusion (100 inclusion reads crossing 26 bp CE vs 2 skipping reads),
    // `edge_effective_length` must walk contiguous exonic runs instead of collapsing the 3 bp TS/TE
    // sub-nodes to eff_len ~ 0.01 (which previously amplified 2 skipping reads into PSI ~ 0.07!).
    let chr = pseudo_dna(0x1683_8500_DEAD_BEEF, 3000);
    let gtf = "\
chr1\tSIM\texon\t101\t360\t.\t+\t.\tgene_id \"G168385\"; transcript_id \"T_INC1\";
chr1\tSIM\texon\t701\t726\t.\t+\t.\tgene_id \"G168385\"; transcript_id \"T_INC1\";
chr1\tSIM\texon\t1101\t1300\t.\t+\t.\tgene_id \"G168385\"; transcript_id \"T_INC1\";
chr1\tSIM\texon\t298\t360\t.\t+\t.\tgene_id \"G168385\"; transcript_id \"T_INC2\";
chr1\tSIM\texon\t701\t726\t.\t+\t.\tgene_id \"G168385\"; transcript_id \"T_INC2\";
chr1\tSIM\texon\t1101\t1103\t.\t+\t.\tgene_id \"G168385\"; transcript_id \"T_INC2\";
chr1\tSIM\texon\t301\t360\t.\t+\t.\tgene_id \"G168385\"; transcript_id \"T_EXC\";
chr1\tSIM\texon\t1101\t1300\t.\t+\t.\tgene_id \"G168385\"; transcript_id \"T_EXC\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("g168385.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    // Build T_INC1 (E1 + E2(26bp) + E3) and T_EXC (E1 + E3) sequences
    let mut t_inc = Vec::new();
    t_inc.extend_from_slice(&chr[100..360]);
    t_inc.extend_from_slice(&chr[700..726]);
    t_inc.extend_from_slice(&chr[1100..1300]);

    let mut t_exc = Vec::new();
    t_exc.extend_from_slice(&chr[100..360]);
    t_exc.extend_from_slice(&chr[1100..1300]);

    // 120 inclusion reads (100 bp) spanning E1->E2(26bp)->E3 and E1 TS boundary, plus 2 skipping reads!
    use std::io::Write as _;
    let fq = dir.path().join("reads.fq");
    let mut f = std::fs::File::create(&fq).unwrap();
    let qual = "I".repeat(100);
    let mut rid = 0usize;
    for off in (150..270).step_by(1) {
        let seq = std::str::from_utf8(&t_inc[off..off + 100]).unwrap();
        writeln!(f, "@inc_{rid}\n{seq}\n+\n{qual}").unwrap();
        rid += 1;
    }
    for &off in &[200usize, 215] {
        let seq = std::str::from_utf8(&t_exc[off..off + 100]).unwrap();
        writeln!(f, "@exc_{rid}\n{seq}\n+\n{qual}").unwrap();
        rid += 1;
    }
    drop(f);

    let out_prefix = dir.path().join("out");
    let qcfg = QuantConfig {
        r1: fq,
        out_prefix: out_prefix.clone(),
        ..Default::default()
    };
    quantify_sample(&idx, &qcfg).unwrap();

    let psi_txt = read_gz_string(&dir.path().join("out.psi.gz"));
    let mut ce_psi = None;
    for line in psi_txt.lines().skip(1) {
        let cols: Vec<&str> = line.split('\t').collect();
        if cols[4] == "CE" && cols[2] == "chr1:701-726" {
            ce_psi = Some(cols[5].parse::<f64>().unwrap());
        }
    }
    let psi = ce_psi.expect("expected 26 bp CE event row");
    assert!(
        psi > 0.92,
        "26 bp CE flanked by tiny contiguous TS/TE nodes should have PSI > 0.92, got {psi:.4}"
    );
}

#[test]
fn test_sample_qc_decay_ri_sex_and_cohort_qc_tsv_determinism() {
    // Build a multi-gene synthetic chromosome with:
    //  1) LONG_PLUS (+ strand, 1600 bp exon) for 3'/5' coverage decay
    //  2) LONG_MINUS (- strand, 1600 bp exon) for reverse-strand 3'/5' coverage decay
    //  3) RI_GENE (+ strand, exons [4101..4300], [4501..4700] + retained intron isoform [4101..4700])
    //  4) XIST (+ strand, 400 bp) female marker
    //  5) UTY (+ strand, 400 bp) & Eif2s3y (- strand, 400 bp) male markers
    let mut chr = pseudo_dna(778899, 8000);
    // Canonical GT-AG intron for RI_GENE: [4301..4500] (0-based 4300..4500)
    chr[4300..4302].copy_from_slice(b"GT");
    chr[4498..4500].copy_from_slice(b"AG");

    let gtf = "\
chr1\tT\texon\t101\t1700\t.\t+\t.\tgene_id \"G_PLUS\"; gene_name \"LONG_PLUS\"; transcript_id \"T_P1\";
chr1\tT\texon\t2001\t3600\t.\t-\t.\tgene_id \"G_MINUS\"; gene_name \"LONG_MINUS\"; transcript_id \"T_M1\";
chr1\tT\texon\t4101\t4300\t.\t+\t.\tgene_id \"G_RI\"; gene_name \"RI_GENE\"; transcript_id \"T_RI_SPL\";
chr1\tT\texon\t4501\t4700\t.\t+\t.\tgene_id \"G_RI\"; gene_name \"RI_GENE\"; transcript_id \"T_RI_SPL\";
chr1\tT\texon\t4101\t4700\t.\t+\t.\tgene_id \"G_RI\"; gene_name \"RI_GENE\"; transcript_id \"T_RI_RET\";
chr1\tT\texon\t5101\t5500\t.\t+\t.\tgene_id \"G_XIST\"; gene_name \"XIST\"; transcript_id \"T_XIST\";
chr1\tT\texon\t6101\t6500\t.\t+\t.\tgene_id \"G_UTY\"; gene_name \"UTY\"; transcript_id \"T_UTY\";
chr1\tT\texon\t7101\t7500\t.\t-\t.\tgene_id \"G_EIF\"; gene_name \"Eif2s3y\"; transcript_id \"T_EIF\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("qc.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    let rc = |s: &[u8]| -> Vec<u8> {
        s.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                _ => b'N',
            })
            .collect()
    };

    let q80 = "I".repeat(80);
    let push_read = |buf: &mut String, id: &str, seq: &[u8]| {
        let s = std::str::from_utf8(seq).unwrap();
        buf.push_str(&format!("@{id}\n{s}\n+\n{q80}\n"));
    };

    // Sample 1 ("female_uniform_lowRI"): uniform coverage on LONG_PLUS & LONG_MINUS,
    // low RI (mostly spliced), strong XIST expression -> Decay ~ 1.0, Median_RI_Psi < 0.25, Inferred_Sex = F
    let mut fq_f = String::new();
    for i in 0..20usize {
        // Uniform reads in 5' quartile and 3' quartile of LONG_PLUS ([100..1700], sense = genomic +)
        let off5 = 100 + i * 10;
        let off3 = 1350 + i * 10;
        push_read(&mut fq_f, &format!("pu5_{i}"), &chr[off5..off5 + 80]);
        push_read(&mut fq_f, &format!("pu3_{i}"), &chr[off3..off3 + 80]);
        // Uniform reads in 5' and 3' quartiles of LONG_MINUS ([2000..3600], sense = genomic -)
        // For - strand: 5' end is high genomic coord [3200..3600], 3' end is low genomic coord [2000..2400]
        let m_off5 = 3250 + i * 10;
        let m_off3 = 2050 + i * 10;
        push_read(&mut fq_f, &format!("mu5_{i}"), &rc(&chr[m_off5..m_off5 + 80]));
        push_read(&mut fq_f, &format!("mu3_{i}"), &rc(&chr[m_off3..m_off3 + 80]));
        // Mostly spliced reads on RI_GENE (E1 [4100..4300] -> E2 [4500..4700])
        let mut spl = Vec::with_capacity(80);
        let left = 25 + (i % 15) * 2;
        spl.extend_from_slice(&chr[4300 - left..4300]);
        spl.extend_from_slice(&chr[4500..4500 + (80 - left)]);
        push_read(&mut fq_f, &format!("ris_{i}"), &spl);
        // Strong XIST
        let xoff = 5100 + (i % 10) * 25;
        push_read(&mut fq_f, &format!("xist_{i}"), &chr[xoff..xoff + 80]);
    }
    let fq_f_path = dir.path().join("female.fq");
    std::fs::write(&fq_f_path, &fq_f).unwrap();

    // Sample 2 ("male_degraded_highRI"): strong 3' bias on BOTH + and - strand long genes,
    // high intron retention on RI_GENE, strong UTY + Eif2s3y -> Decay > 3.0, Median_RI_Psi > 0.65, Inferred_Sex = M
    let mut fq_m = String::new();
    for i in 0..4usize {
        let off5 = 120 + i * 20;
        push_read(&mut fq_m, &format!("pd5_{i}"), &chr[off5..off5 + 80]);
        let m_off5 = 3300 + i * 20;
        push_read(&mut fq_m, &format!("md5_{i}"), &rc(&chr[m_off5..m_off5 + 80]));
    }
    for i in 0..40usize {
        // 3' quartile of LONG_PLUS is high genomic coord [1300..1700]
        let off3 = 1320 + (i % 20) * 12;
        push_read(&mut fq_m, &format!("pd3_{i}"), &chr[off3..off3 + 80]);
        // 3' quartile of LONG_MINUS is LOW genomic coord [2000..2400]!
        let m_off3 = 2020 + (i % 20) * 12;
        push_read(&mut fq_m, &format!("md3_{i}"), &rc(&chr[m_off3..m_off3 + 80]));
    }
    for i in 0..24usize {
        // Retained-intron junction reads spanning 4300 and 4500 continuously across intron [4300..4500]
        let ri_off1 = 4260 + (i % 12) * 3;
        let ri_off2 = 4460 + (i % 12) * 3;
        push_read(&mut fq_m, &format!("rir1_{i}"), &chr[ri_off1..ri_off1 + 80]);
        push_read(&mut fq_m, &format!("rir2_{i}"), &chr[ri_off2..ri_off2 + 80]);
        // Strong male markers (UTY + mouse Eif2s3y)
        let uoff = 6100 + (i % 10) * 25;
        let eoff = 7100 + (i % 10) * 25;
        push_read(&mut fq_m, &format!("uty_{i}"), &chr[uoff..uoff + 80]);
        push_read(&mut fq_m, &format!("eif_{i}"), &rc(&chr[eoff..eoff + 80]));
    }
    // 2 spliced reads on RI_GENE so both paths exist
    for i in 0..2usize {
        let mut spl = Vec::with_capacity(80);
        spl.extend_from_slice(&chr[4260 + i..4300]);
        spl.extend_from_slice(&chr[4500..4540 + i]);
        push_read(&mut fq_m, &format!("ris_m_{i}"), &spl);
    }
    let fq_m_path = dir.path().join("male.fq");
    std::fs::write(&fq_m_path, &fq_m).unwrap();

    // Run --batch manifest with extra metadata columns (condition, donor_batch) at -t 1 and -t 4
    let run_batch = |threads: usize, tag: &str| -> (String, String, String) {
        let manifest = dir.path().join(format!("manifest_{tag}.csv"));
        let out_f = dir.path().join(format!("out_{tag}_f"));
        let out_m = dir.path().join(format!("out_{tag}_m"));
        let qc_out = dir.path().join(format!("qc_{tag}.tsv"));
        std::fs::write(
            &manifest,
            format!(
                "sample,r1,out_prefix,condition,donor_batch\n\
                 S_F,{},{},ctrl,B1\n\
                 S_M,{},{},trt,B2\n",
                fq_f_path.display(),
                out_f.display(),
                fq_m_path.display(),
                out_m.display(),
            ),
        )
        .unwrap();
        let base_cfg = QuantConfig {
            chunk_size: 16,
            ..Default::default()
        };
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        let (res, emitted_qc) = pool.install(|| {
            langur_core::io::quantify_batch_manifest_with_qc(
                &idx,
                &manifest,
                &base_cfg,
                Some(&qc_out),
            )
            .unwrap()
        });
        assert_eq!(emitted_qc, qc_out);
        assert_eq!(res.len(), 2);

        let qf = &res[0].1.qc;
        let qm = &res[1].1.qc;
        let df = qf.decay_3p_5p.expect("uniform sample must have Decay_3p_5p");
        let dm = qm.decay_3p_5p.expect("degraded sample must have Decay_3p_5p");
        assert!(
            (df - 1.0).abs() < 0.25,
            "uniform coverage should have Decay_3p_5p ~ 1.0, got {df:.4}"
        );
        assert!(
            dm > 4.0,
            "3'-biased coverage on + and - strands should have Decay_3p_5p > 4.0, got {dm:.4}"
        );
        let rif = qf.median_ri_psi.expect("S_F must have Median_RI_Psi");
        let rim = qm.median_ri_psi.expect("S_M must have Median_RI_Psi");
        assert!(rif < 0.20, "low-RI sample should have Median_RI_Psi < 0.20, got {rif:.4}");
        assert!(rim > 0.70, "high-RI sample should have Median_RI_Psi > 0.70, got {rim:.4}");
        assert_eq!(qf.inferred_sex, "F");
        assert_eq!(qm.inferred_sex, "M");

        let map_f = read_gz_string(&dir.path().join(format!("out_{tag}_f.map.gz")));
        let map_m = read_gz_string(&dir.path().join(format!("out_{tag}_m.map.gz")));
        let qc_txt = std::fs::read_to_string(&qc_out).unwrap();
        (qc_txt, map_f, map_m)
    };

    let (qc_t1, map_f1, map_m1) = run_batch(1, "t1");
    let (qc_t4, _map_f4, _map_m4) = run_batch(4, "t4");

    // Verify .map.gz preserves canonical lines and appends the Sample QC section
    assert!(map_f1.contains("# -------- Sample QC ---------"));
    assert!(map_f1.contains("Decay_3p_5p\t"));
    assert!(map_f1.contains("Median_RI_Psi\t"));
    assert!(map_f1.contains("Inferred_Sex\tF\n"));
    assert!(map_m1.contains("Inferred_Sex\tM\n"));

    // Verify cohort_qc.tsv schema & extra metadata passthrough
    let lines: Vec<&str> = qc_t1.lines().collect();
    assert_eq!(lines.len(), 3);
    assert_eq!(
        lines[0],
        "Sample\tTotal_Reads\tMapped_Pct\tDecoy_Filtered_Pct\tResolved_Strand\tStrand_Sense_Pct\tFLD_Mean\tFLD_SD\tDecay_3p_5p\tMedian_RI_Psi\tInferred_Sex\tAdapter_Pct\tPolyG_Pct\tAdapter_Rescued_Pct\tJunction_Start_Entropy\tUnique_Start_Ratio\tBinary_CE_Frac\tAPA_Viable\tOut_Prefix\tcondition\tdonor_batch"
    );
    assert!(lines[1].ends_with("\tctrl\tB1"), "missing metadata on row 1: {}", lines[1]);
    assert!(lines[2].ends_with("\ttrt\tB2"), "missing metadata on row 2: {}", lines[2]);

    // Verify bit-for-bit determinism across -t 1 vs -t 4 (normalizing only the out_prefix tag string)
    assert_eq!(
        qc_t1.replace("out_t1_", "out_XX_"),
        qc_t4.replace("out_t4_", "out_XX_"),
        "cohort_qc.tsv must be bit-for-bit identical between -t 1 and -t 4"
    );
}

#[test]
fn test_clinical_ffpe_complexity_pcr_jackpot_and_exome_capture_apa_viable() {
    use langur_core::index::{build_index_from_files, DecoyMode, IndexBuildConfig};
    use langur_core::io::{quantify_batch_manifest_with_qc, QuantConfig};
    use langur_core::quant::ApaConfig;

    let dir = tempdir().unwrap();

    // Deterministic 5 kb chromosome without poly-A tracts (so APA priming mask keeps both PAS)
    let mut seq = vec![b'C'; 5000];
    let bases = *b"ACGT";
    let mut x = 0x9876_5432_10FE_DCBA_u64;
    for (i, b) in seq.iter_mut().enumerate() {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        let mut ch = bases[((x >> 32) & 3) as usize];
        if i % 3 == 0 && ch == b'A' {
            ch = b'G';
        }
        *b = ch;
    }
    let seq_str = String::from_utf8(seq).unwrap();

    // Two genes:
    //   G_CE: 3-exon cassette gene (E1: 101..300, CE: 501..650, E3: 901..1100)
    //   G_LONG_APA: 2000 bp gene with 2 PAS (E1: 1501..2500, terminal 3'-UTR: 2801..3300 vs 2801..3800)
    let fa = dir.path().join("clin.fa");
    let gtf = dir.path().join("clin.gtf");
    let lidx = dir.path().join("clin.lidx");
    std::fs::write(&fa, format!(">chr1\n{seq_str}\n")).unwrap();
    std::fs::write(
        &gtf,
        "chr1\tT\texon\t101\t300\t.\t+\t.\tgene_id \"G_CE\"; transcript_id \"TC1\";\n\
         chr1\tT\texon\t501\t650\t.\t+\t.\tgene_id \"G_CE\"; transcript_id \"TC1\";\n\
         chr1\tT\texon\t901\t1100\t.\t+\t.\tgene_id \"G_CE\"; transcript_id \"TC1\";\n\
         chr1\tT\texon\t101\t300\t.\t+\t.\tgene_id \"G_CE\"; transcript_id \"TC2\";\n\
         chr1\tT\texon\t901\t1100\t.\t+\t.\tgene_id \"G_CE\"; transcript_id \"TC2\";\n\
         chr1\tT\texon\t1501\t2500\t.\t+\t.\tgene_id \"G_LONG_APA\"; transcript_id \"TA1\";\n\
         chr1\tT\texon\t2801\t3300\t.\t+\t.\tgene_id \"G_LONG_APA\"; transcript_id \"TA1\";\n\
         chr1\tT\texon\t1501\t2500\t.\t+\t.\tgene_id \"G_LONG_APA\"; transcript_id \"TA2\";\n\
         chr1\tT\texon\t2801\t3800\t.\t+\t.\tgene_id \"G_LONG_APA\"; transcript_id \"TA2\";\n",
    )
    .unwrap();
    let bcfg = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_files(&fa, &gtf, &lidx, &bcfg).unwrap();
    let idx = MmapIndex::open(&lidx).unwrap();

    let q100 = "I".repeat(100);
    // Sample 1 (HEALTHY): 30 distinct junction overhangs across inc (E1->CE, CE->E3) and exc (E1->E3)
    //   -> PSI ~ 0.50 (non-binary), high Junction_Start_Entropy & Unique_Start_Ratio;
    //   plus uniform 5' and 3'-UTR reads across G_LONG_APA -> Decay ~ 1.0, APA_Viable = true!
    let mut fq_healthy = String::new();
    for i in 0..30usize {
        let ov = 15 + i * 2; // 15, 17, ..., 73 (30 distinct positions!)
        let rv = 100 - ov;
        let inc1 = format!("{}{}", &seq_str[300 - ov..300], &seq_str[500..500 + rv]);
        let inc2 = format!("{}{}", &seq_str[650 - ov..650], &seq_str[900..900 + rv]);
        let exc = format!("{}{}", &seq_str[300 - ov..300], &seq_str[900..900 + rv]);
        fq_healthy.push_str(&format!("@h_i1_{i}\n{inc1}\n+\n{q100}\n"));
        fq_healthy.push_str(&format!("@h_i2_{i}\n{inc2}\n+\n{q100}\n"));
        fq_healthy.push_str(&format!("@h_ex_{i}\n{exc}\n+\n{q100}\n"));
    }
    for i in 0..40usize {
        let s5 = 1520 + i * 10;
        let s3 = 2850 + i * 20;
        fq_healthy.push_str(&format!("@h_5p_{i}\n{}\n+\n{q100}\n", &seq_str[s5..s5 + 100]));
        fq_healthy.push_str(&format!("@h_3p_{i}\n{}\n+\n{q100}\n", &seq_str[s3..s3 + 100]));
    }

    // Sample 2 (FFPE_EXOME): 40 IDENTICAL PCR-jackpotted copies at a single overhang on E1->CE & CE->E3
    //   (strictly binary PSI = 1.0, Junction_Start_Entropy == 0.0, Unique_Start_Ratio < 0.10),
    //   plus 5'-only CDS reads on G_LONG_APA (0 reads in 3'-UTR -> Decay < 0.10, APA_Viable = false!)
    let mut fq_ffpe = String::new();
    let jp_inc1 = format!("{}{}", &seq_str[250..300], &seq_str[500..550]);
    let jp_inc2 = format!("{}{}", &seq_str[600..650], &seq_str[900..950]);
    for i in 0..40usize {
        fq_ffpe.push_str(&format!("@f_i1_{i}\n{jp_inc1}\n+\n{q100}\n"));
        fq_ffpe.push_str(&format!("@f_i2_{i}\n{jp_inc2}\n+\n{q100}\n"));
        let s5 = 1520 + i * 10;
        fq_ffpe.push_str(&format!("@f_5p_{i}\n{}\n+\n{q100}\n", &seq_str[s5..s5 + 100]));
    }

    let p_h = dir.path().join("healthy.fq");
    let p_f = dir.path().join("ffpe.fq");
    std::fs::write(&p_h, fq_healthy).unwrap();
    std::fs::write(&p_f, fq_ffpe).unwrap();

    let run_clin = |threads: usize, tag: &str| {
        let man = dir.path().join(format!("clin_{tag}.tsv"));
        let out_h = dir.path().join(format!("out_{tag}_healthy"));
        let out_f = dir.path().join(format!("out_{tag}_ffpe"));
        let qc_out = dir.path().join(format!("qc_{tag}.tsv"));
        std::fs::write(
            &man,
            format!(
                "sample\tr1\tout_prefix\nHEALTHY\t{}\t{}\nFFPE_EXOME\t{}\t{}\n",
                p_h.display(),
                out_h.display(),
                p_f.display(),
                out_f.display()
            ),
        )
        .unwrap();
        let cfg = QuantConfig {
            chunk_size: 16,
            apa: ApaConfig {
                enabled: true,
                ..Default::default()
            },
            ..Default::default()
        };
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        let (res, _) = pool.install(|| {
            quantify_batch_manifest_with_qc(&idx, &man, &cfg, Some(&qc_out)).unwrap()
        });
        let qc_txt = std::fs::read_to_string(&qc_out).unwrap();
        let mut map_f = String::new();
        flate2::read::MultiGzDecoder::new(
            std::fs::File::open(format!("{}.map.gz", out_f.display())).unwrap(),
        )
        .read_to_string(&mut map_f)
        .unwrap();
        (res, qc_txt, map_f)
    };

    let (res1, qc1, map_f1) = run_clin(1, "t1");
    let (_res4, qc4, _map_f4) = run_clin(4, "t4");

    // Verify HEALTHY sample
    let qh = &res1[0].1.qc;
    assert!(
        qh.junction_start_entropy.unwrap() > 0.90,
        "healthy library must have high Junction_Start_Entropy, got {:?}",
        qh.junction_start_entropy
    );
    assert!(
        qh.unique_start_ratio.unwrap() > 0.85,
        "healthy library must have high Unique_Start_Ratio, got {:?}",
        qh.unique_start_ratio
    );
    assert_eq!(qh.binary_ce_frac.unwrap(), 0.0, "50% CE must have Binary_CE_Frac = 0.0");
    assert_eq!(qh.apa_viable, "true", "healthy APA library must have APA_Viable = true");

    // Verify FFPE_EXOME sample
    let qf = &res1[1].1.qc;
    assert_eq!(
        qf.junction_start_entropy.unwrap(),
        0.0,
        "PCR-jackpotted FFPE must have Junction_Start_Entropy = 0.0"
    );
    assert!(
        qf.unique_start_ratio.unwrap() < 0.05,
        "PCR-jackpotted FFPE must have collapsed Unique_Start_Ratio, got {:?}",
        qf.unique_start_ratio
    );
    assert_eq!(qf.binary_ce_frac.unwrap(), 1.0, "binary CE must have Binary_CE_Frac = 1.0");
    assert_eq!(qf.apa_viable, "false", "5'-only exome-capture FFPE must have APA_Viable = false");

    // Verify `.map.gz` emits all 4 new QC rows
    assert!(map_f1.contains("Junction_Start_Entropy\t0.0000\n"), "missing in map.gz:\n{map_f1}");
    assert!(map_f1.contains("Unique_Start_Ratio\t"), "missing in map.gz:\n{map_f1}");
    assert!(map_f1.contains("Binary_CE_Frac\t1.0000\n"), "missing in map.gz:\n{map_f1}");
    assert!(map_f1.contains("APA_Viable\tfalse\n"), "missing in map.gz:\n{map_f1}");

    // Verify bit-for-bit thread determinism (-t 1 vs -t 4)
    assert_eq!(
        qc1.replace("out_t1_", "out_XX_"),
        qc4.replace("out_t4_", "out_XX_"),
        "clinical QC cohort_qc.tsv must be bit-for-bit deterministic across threads"
    );
}

#[test]
fn test_adapter_rescue_se_pe_truseq_polyg_dovetail_grich_and_determinism() {
    use langur_core::align::{align_single_read, AlignScratch, SingleAlignOutcome};
    use langur_core::index::{build_index_from_files, DecoyMode};

    let make_random_dna = |len: usize, mut st: u64| -> Vec<u8> {
        const BASES: [u8; 4] = *b"ACGT";
        (0..len)
            .map(|_| {
                st ^= st << 13;
                st ^= st >> 7;
                st ^= st << 17;
                BASES[(st as usize) & 3]
            })
            .collect()
    };

    let dir = tempdir().unwrap();

    // Build a 3-exon cassette-exon gene (CE: E1=300bp, E2=100bp, E3=300bp) where E1 contains
    // a genuine genomic 14-bp G-rich tract (`GGGGGGGGGGGGGG`) at offset 120..134, plus an
    // external decoy contig containing E1[0..70] + 100 bp decoy-specific sequence.
    let mut chr1 = make_random_dna(3000, 0x000A_11CE_5EED);
    // Embed a real 14-bp G-rich tract inside E1 (genomic 1-based 221..234 -> 0-based 220..234)
    chr1[220..234].fill(b'G');

    let e1 = &chr1[100..400]; // 300 bp
    let e2 = &chr1[900..1000]; // 100 bp
    let e3 = &chr1[1500..1800]; // 300 bp

    // Build spliced isoform sequences
    let mut tx_inc = Vec::new();
    tx_inc.extend_from_slice(e1);
    tx_inc.extend_from_slice(e2);
    tx_inc.extend_from_slice(e3);
    let mut tx_exc = Vec::new();
    tx_exc.extend_from_slice(e1);
    tx_exc.extend_from_slice(e3);

    // Build a decoy contig sharing E1[0..65] followed by 120 bp decoy-only sequence
    let decoy_tail = make_random_dna(120, 0xDEC0_7777);
    let mut decoy_seq = Vec::new();
    decoy_seq.extend_from_slice(&e1[0..65]);
    decoy_seq.extend_from_slice(&decoy_tail);

    let fa_path = dir.path().join("genome.fa");
    std::fs::write(
        &fa_path,
        format!(
            ">chr1\n{}\n>chrDecoy\n{}\n",
            String::from_utf8_lossy(&chr1),
            String::from_utf8_lossy(&decoy_seq)
        ),
    )
    .unwrap();

    let gtf_path = dir.path().join("anno.gtf");
    std::fs::write(
        &gtf_path,
        "\
chr1\ttest\texon\t101\t400\t.\t+\t.\tgene_id \"G_CE\"; transcript_id \"T_INC\";
chr1\ttest\texon\t901\t1000\t.\t+\t.\tgene_id \"G_CE\"; transcript_id \"T_INC\";
chr1\ttest\texon\t1501\t1800\t.\t+\t.\tgene_id \"G_CE\"; transcript_id \"T_INC\";
chr1\ttest\texon\t101\t400\t.\t+\t.\tgene_id \"G_CE\"; transcript_id \"T_EXC\";
chr1\ttest\texon\t1501\t1800\t.\t+\t.\tgene_id \"G_CE\"; transcript_id \"T_EXC\";
",
    )
    .unwrap();

    let decoy_fa = dir.path().join("decoys.fa");
    std::fs::write(
        &decoy_fa,
        format!(">pseudo1\n{}\n", String::from_utf8_lossy(&decoy_seq)),
    )
    .unwrap();

    let idx_path = dir.path().join("graph.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        decoy_mode: DecoyMode::ExternalFasta(decoy_fa),
        ..Default::default()
    };
    build_index_from_files(&fa_path, &gtf_path, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    let revcomp = |s: &[u8]| -> Vec<u8> {
        s.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                _ => b'N',
            })
            .collect()
    };

    // 1. Single-End 150 bp: 65 bp cDNA + 85 bp TruSeq 3' adapter (50% inc E1-E2, 50% exc E1-E3)
    //    Normally 65/150 = 43.3% < 65% (--score-min 0.65) -> Unmapped without rescue!
    let truseq_85 =
        b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTGAAAAAAAAAAAAAAAAAAAAA";
    assert_eq!(truseq_85.len(), 85);
    let fq_truseq = dir.path().join("se_truseq.fq");
    let mut se_truseq_buf = String::new();
    for i in 0..40usize {
        let mut r = Vec::with_capacity(150);
        if i % 2 == 0 {
            // 65 bp spanning E1->E2 junction (tx_inc[265..330])
            r.extend_from_slice(&tx_inc[265..330]);
        } else {
            // 65 bp spanning E1->E3 junction (tx_exc[265..330])
            r.extend_from_slice(&tx_exc[265..330]);
        }
        r.extend_from_slice(truseq_85);
        se_truseq_buf.push_str(&format!(
            "@truseq_{i}\n{}\n+\n{}\n",
            String::from_utf8_lossy(&r),
            "I".repeat(r.len())
        ));
    }
    std::fs::write(&fq_truseq, &se_truseq_buf).unwrap();

    // Opt-out (`adapter_rescue: false`): 0 mapped!
    let mut cfg_off = QuantConfig {
        r1: fq_truseq.clone(),
        out_prefix: dir.path().join("se_truseq_off"),
        ..Default::default()
    };
    cfg_off.align.strand_mode = StrandMode::ForwardFR;
    cfg_off.align.adapter_rescue = false;
    let sum_off = quantify_sample(&idx, &cfg_off).unwrap();
    assert_eq!(sum_off.mapped_reads, 0, "65bp+85bp TruSeq must fail --score-min 0.65 when opt-out");
    assert_eq!(sum_off.qc.adapter_pct, None);
    assert_eq!(sum_off.qc.adapter_rescued_reads, 0);

    // Default (`adapter_rescue: true`): all 40 reads rescued with accurate PSI ~ 0.50!
    let mut cfg_on = QuantConfig {
        r1: fq_truseq.clone(),
        out_prefix: dir.path().join("se_truseq_on"),
        ..Default::default()
    };
    cfg_on.align.strand_mode = StrandMode::ForwardFR;
    assert!(cfg_on.align.adapter_rescue, "adapter_rescue must be enabled by default");
    let sum_on = quantify_sample(&idx, &cfg_on).unwrap();
    assert_eq!(sum_on.mapped_reads, 40, "all 40 TruSeq short-insert reads should be rescued");
    assert_eq!(sum_on.qc.adapter_rescued_reads, 40);
    assert!(
        sum_on.qc.adapter_pct.unwrap_or(0.0) > 99.0,
        "Wave-0 Adapter_Pct should be ~100%, got {:?}",
        sum_on.qc.adapter_pct
    );
    let psi_txt = read_gz_string(&dir.path().join("se_truseq_on.psi.gz"));
    let ce_line = psi_txt
        .lines()
        .find(|l| l.contains("\tCE\t"))
        .expect("expected CE event in rescued psi.gz");
    let ce_psi: f64 = ce_line.split('\t').nth(5).unwrap().parse().unwrap();
    assert!(
        (ce_psi - 0.5).abs() < 0.15,
        "rescued TruSeq CE PSI should be ~0.50, got {ce_psi:.4} ({ce_line})"
    );
    let map_on = read_gz_string(&dir.path().join("se_truseq_on.map.gz"));
    assert!(map_on.contains("Adapter_Pct\t100.00%\n"));
    assert!(map_on.contains("Adapter_Rescued_Reads\t40\n"));

    // 2. Single-End 150 bp: 65 bp cDNA + 85 bp NovaSeq 2-color poly-G tail
    let polyg_85 = vec![b'G'; 85];
    let fq_polyg = dir.path().join("se_polyg.fq");
    let mut se_polyg_buf = String::new();
    for i in 0..20usize {
        let mut r = tx_inc[265..330].to_vec();
        r.extend_from_slice(&polyg_85);
        se_polyg_buf.push_str(&format!(
            "@polyg_{i}\n{}\n+\n{}\n",
            String::from_utf8_lossy(&r),
            "I".repeat(r.len())
        ));
    }
    std::fs::write(&fq_polyg, &se_polyg_buf).unwrap();

    let mut cfg_pg_off = QuantConfig {
        r1: fq_polyg.clone(),
        out_prefix: dir.path().join("se_polyg_off"),
        ..Default::default()
    };
    cfg_pg_off.align.strand_mode = StrandMode::ForwardFR;
    cfg_pg_off.align.adapter_rescue = false;
    assert_eq!(quantify_sample(&idx, &cfg_pg_off).unwrap().mapped_reads, 0);

    let mut cfg_pg_on = QuantConfig {
        r1: fq_polyg.clone(),
        out_prefix: dir.path().join("se_polyg_on"),
        ..Default::default()
    };
    cfg_pg_on.align.strand_mode = StrandMode::ForwardFR;
    let sum_pg = quantify_sample(&idx, &cfg_pg_on).unwrap();
    assert_eq!(sum_pg.mapped_reads, 20, "all 20 poly-G reads should be rescued");
    assert_eq!(sum_pg.qc.adapter_rescued_reads, 20);
    assert!(sum_pg.qc.polyg_pct.unwrap_or(0.0) > 99.0);

    // 3. Real genomic G-rich exon (contains `GGGGGGGGGGGGGG` inside E1) + clean reads:
    //    Zero false trimming, 0 rescued reads, bit-for-bit identical .psi.gz and .gene.tpm.gz!
    let fq_clean = dir.path().join("se_clean.fq");
    let mut se_clean_buf = String::new();
    for i in 0..30usize {
        let r = match i % 3 {
            0 => &e1[80..180],     // spans the real 14-bp GGGGGGGGGGGGGG tract inside E1!
            1 => &tx_inc[250..350], // clean E1->E2
            _ => &tx_exc[250..350], // clean E1->E3
        };
        se_clean_buf.push_str(&format!(
            "@clean_{i}\n{}\n+\n{}\n",
            String::from_utf8_lossy(r),
            "I".repeat(r.len())
        ));
    }
    std::fs::write(&fq_clean, &se_clean_buf).unwrap();

    let mut cfg_c_on = QuantConfig {
        r1: fq_clean.clone(),
        out_prefix: dir.path().join("se_clean_on"),
        ..Default::default()
    };
    cfg_c_on.align.strand_mode = StrandMode::ForwardFR;
    let mut cfg_c_off = cfg_c_on.clone();
    cfg_c_off.out_prefix = dir.path().join("se_clean_off");
    cfg_c_off.align.adapter_rescue = false;
    let sum_c_on = quantify_sample(&idx, &cfg_c_on).unwrap();
    let sum_c_off = quantify_sample(&idx, &cfg_c_off).unwrap();
    assert_eq!(sum_c_on.mapped_reads, 30);
    assert_eq!(sum_c_off.mapped_reads, 30);
    assert_eq!(
        sum_c_on.qc.adapter_rescued_reads, 0,
        "clean reads + real G-rich exon must never trigger adapter rescue"
    );
    assert_eq!(
        read_gz_string(&dir.path().join("se_clean_on.psi.gz")),
        read_gz_string(&dir.path().join("se_clean_off.psi.gz")),
        "clean reads must yield bit-for-bit identical .psi.gz with or without adapter rescue"
    );
    assert_eq!(
        read_gz_string(&dir.path().join("se_clean_on.gene.tpm.gz")),
        read_gz_string(&dir.path().join("se_clean_off.gene.tpm.gz")),
        "clean reads must yield bit-for-bit identical .gene.tpm.gz with or without adapter rescue"
    );

    // 4. Decoy safety: 150 bp read from decoy (65 bp shared with E1 + 55 bp decoy-specific + 30 bp TruSeq)
    //    Even with adapter_rescue=true, decoy validation must filter it out (never falsely rescued!).
    let mut decoy_read = Vec::with_capacity(150);
    decoy_read.extend_from_slice(&decoy_seq[0..120]);
    decoy_read.extend_from_slice(&truseq_85[0..30]);
    let mut acfg_decoy = AlignConfig {
        strand_mode: StrandMode::ForwardFR,
        adapter_rescue: true,
        ..Default::default()
    };
    let mut scratch = AlignScratch::new(&acfg_decoy);
    let dec_out = align_single_read(&idx, &decoy_read, &acfg_decoy, &mut scratch);
    assert!(
        !matches!(dec_out, SingleAlignOutcome::Mapped(_)),
        "decoy-derived read must never be falsely rescued by adapter rescue, got {dec_out:?}"
    );
    // Double-check with a read matching 65 bp shared E1 + 85 bp TruSeq -> rescued to G_CE (decoy ties at 130, strict `>` keeps CSG)
    let mut real_e1_truseq = e1[0..65].to_vec();
    real_e1_truseq.extend_from_slice(truseq_85);
    acfg_decoy.adapter_rescue = true;
    assert!(
        matches!(
            align_single_read(&idx, &real_e1_truseq, &acfg_decoy, &mut scratch),
            SingleAlignOutcome::Mapped(_)
        ),
        "real gene read with TruSeq tying decoy score should still map to CSG"
    );

    // 5. Paired-End 2x150 bp:
    //    (a) 40 short-insert (65 bp) pairs with completely UNKNOWN random custom R1/R2 adapters
    //        (rescued via Wave-0 PE dovetail consensus + exact paired dovetail proof, FLD_Mean == 65.0!)
    //    (b) 10 one-sided poly-G pairs (R1 clean 150 bp, R2 = 65 bp cDNA + 85 bp poly-G)
    //    Also verify bit-for-bit determinism across -t 1 vs -t 4!
    let custom_r1_85 = make_random_dna(85, 0xC057_1111);
    let custom_r2_85 = make_random_dna(85, 0xC057_2222);
    let pe_r1 = dir.path().join("pe_r1.fq");
    let pe_r2 = dir.path().join("pe_r2.fq");
    let mut s_r1 = String::new();
    let mut s_r2 = String::new();
    for i in 0..40usize {
        let frag = if i % 2 == 0 {
            &tx_inc[265..330] // 65 bp across E1->E2
        } else {
            &tx_exc[265..330] // 65 bp across E1->E3
        };
        let mut r1 = frag.to_vec();
        r1.extend_from_slice(&custom_r1_85);
        let mut r2 = revcomp(frag);
        r2.extend_from_slice(&custom_r2_85);
        s_r1.push_str(&format!(
            "@dov_{i}/1\n{}\n+\n{}\n",
            String::from_utf8_lossy(&r1),
            "I".repeat(r1.len())
        ));
        s_r2.push_str(&format!(
            "@dov_{i}/2\n{}\n+\n{}\n",
            String::from_utf8_lossy(&r2),
            "I".repeat(r2.len())
        ));
    }
    for i in 0..10usize {
        // One-sided poly-G on R2 (fragment 180 bp in tx_inc[50..230])
        let r1 = &tx_inc[50..200]; // 150 bp clean
        let mut r2 = revcomp(&tx_inc[165..230]); // 65 bp cDNA
        r2.extend_from_slice(&polyg_85); // 85 bp NovaSeq poly-G
        s_r1.push_str(&format!(
            "@onepg_{i}/1\n{}\n+\n{}\n",
            String::from_utf8_lossy(r1),
            "I".repeat(r1.len())
        ));
        s_r2.push_str(&format!(
            "@onepg_{i}/2\n{}\n+\n{}\n",
            String::from_utf8_lossy(&r2),
            "I".repeat(r2.len())
        ));
    }
    std::fs::write(&pe_r1, &s_r1).unwrap();
    std::fs::write(&pe_r2, &s_r2).unwrap();

    // Opt-out: 0 mapped!
    let mut pe_off = QuantConfig {
        r1: pe_r1.clone(),
        r2: Some(pe_r2.clone()),
        out_prefix: dir.path().join("pe_off"),
        ..Default::default()
    };
    pe_off.align.strand_mode = StrandMode::Auto;
    pe_off.align.adapter_rescue = false;
    assert_eq!(quantify_sample(&idx, &pe_off).unwrap().mapped_reads, 0);

    // Default (`-t 1` vs `-t 4`): all 50 pairs rescued, Auto detects FR, FLD_Mean accurate, bit-identical!
    let run_pe = |threads: usize, tag: &str| {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        let mut cfg = QuantConfig {
            r1: pe_r1.clone(),
            r2: Some(pe_r2.clone()),
            out_prefix: dir.path().join(format!("pe_{tag}")),
            chunk_size: 8,
            ..Default::default()
        };
        cfg.align.strand_mode = StrandMode::Auto;
        let sum = pool.install(|| quantify_sample(&idx, &cfg).unwrap());
        let psi = read_gz_string(&dir.path().join(format!("pe_{tag}.psi.gz")));
        let map = read_gz_string(&dir.path().join(format!("pe_{tag}.map.gz")));
        (sum, psi, map)
    };
    let (sum_pe1, psi_pe1, map_pe1) = run_pe(1, "t1");
    let (sum_pe4, psi_pe4, map_pe4) = run_pe(4, "t4");
    assert_eq!(sum_pe1.mapped_reads, sum_pe4.mapped_reads);
    assert_eq!(sum_pe1.qc.adapter_rescued_reads, sum_pe4.qc.adapter_rescued_reads);
    assert_eq!(sum_pe1.mapped_reads, 50, "all 40 custom-dovetail + 10 one-sided poly-G pairs must be rescued");
    assert_eq!(sum_pe1.qc.adapter_rescued_reads, 50);
    assert_eq!(sum_pe1.resolved_strand_mode, StrandMode::ForwardFR);
    // 40 pairs at FLD=65 + 10 pairs at FLD=180 -> exact mean = (40*65 + 10*180)/50 = 88.0!
    let fld_mean = sum_pe1.qc.fld_mean.expect("PE rescued pairs must populate FLD_Mean");
    assert!(
        (fld_mean - 88.0).abs() < 1.5,
        "expected FLD_Mean ~ 88.0 (65 bp dovetails + 180 bp one-sided poly-G), got {fld_mean:.2}"
    );
    assert!(
        sum_pe1.qc.adapter_pct.unwrap_or(0.0) >= 79.0,
        "Wave-0 PE custom adapter detection should report >= 79% Adapter_Pct, got {:?}",
        sum_pe1.qc.adapter_pct
    );
    assert!(
        sum_pe1.qc.polyg_pct.unwrap_or(0.0) >= 19.0,
        "Wave-0 PE poly-G detection should report >= 19% PolyG_Pct, got {:?}",
        sum_pe1.qc.polyg_pct
    );
    assert_eq!(psi_pe1, psi_pe4, "rescued PE .psi.gz must be bit-identical between -t 1 and -t 4");
    assert_eq!(map_pe1, map_pe4, "rescued PE .map.gz must be bit-identical between -t 1 and -t 4");
}

#[test]
fn test_milestone3_microexon_psi_calibration_3_to_21bp_anno_novel_se_pe_bias_1mm_minus_strand() {
    use langur_core::annotation::{supplement_refset_from_sj, SjSupplementOptions};

    let dir = tempdir().unwrap();
    let rlen = 101usize;
    let lengths = [3usize, 6, 9, 12, 15, 21];

    // 24 synthetic microexon genes: 6 lengths x {annotated, --sj novel} x {'+', '-' strand}.
    // Each gene: E1 (250 bp), intron (300 bp), ME (L bp), intron (300 bp), E3 (250 bp).
    let stride = 2000usize;
    let total_len = (lengths.len() * 4 + 2) * stride;
    let mut chr = pseudo_dna(90210, total_len);
    let mut gtf = String::new();
    let mut sj_lines = String::new();

    struct GeneCase {
        name: String,
        l: usize,
        is_novel: bool,
        is_pos: bool,
        t_inc: Vec<u8>, // 5'->3' transcript sequence
        t_exc: Vec<u8>,
    }
    let mut cases = Vec::new();

    for (idx_i, &l) in lengths.iter().enumerate() {
        for &is_novel in &[false, true] {
            for &is_pos in &[true, false] {
                let slot = idx_i * 4 + usize::from(is_novel) * 2 + usize::from(!is_pos);
                let base = (slot + 1) * stride; // 0-based
                let e1_s = base + 100;
                let e1_e = e1_s + 250; // 0-based half-open
                let me_s = e1_e + 300;
                let me_e = me_s + l;
                let e3_s = me_e + 300;
                let e3_e = e3_s + 250;

                if is_pos {
                    chr[e1_e..e1_e + 2].copy_from_slice(b"GT");
                    chr[me_s - 2..me_s].copy_from_slice(b"AG");
                    chr[me_e..me_e + 2].copy_from_slice(b"GT");
                    chr[e3_s - 2..e3_s].copy_from_slice(b"AG");
                } else {
                    // Minus-strand canonical GT-AG appears on forward genome as CT..AC
                    chr[e1_e..e1_e + 2].copy_from_slice(b"CT");
                    chr[me_s - 2..me_s].copy_from_slice(b"AC");
                    chr[me_e..me_e + 2].copy_from_slice(b"CT");
                    chr[e3_s - 2..e3_s].copy_from_slice(b"AC");
                }

                let strand_ch = if is_pos { '+' } else { '-' };
                let strand_tag = if is_pos { "P" } else { "M" };
                let gname = if is_novel {
                    format!("G_NOV_{l}_{strand_tag}")
                } else {
                    format!("G_ANNO_{l}_{strand_tag}")
                };

                gtf.push_str(&format!(
                    "chr1\tT\texon\t{}\t{}\t.\t{strand_ch}\t.\tgene_id \"{gname}\"; transcript_id \"{gname}_EXC\";\n\
                     chr1\tT\texon\t{}\t{}\t.\t{strand_ch}\t.\tgene_id \"{gname}\"; transcript_id \"{gname}_EXC\";\n",
                    e1_s + 1, e1_e, e3_s + 1, e3_e
                ));
                if !is_novel {
                    gtf.push_str(&format!(
                        "chr1\tT\texon\t{}\t{}\t.\t{strand_ch}\t.\tgene_id \"{gname}\"; transcript_id \"{gname}_INC\";\n\
                         chr1\tT\texon\t{}\t{}\t.\t{strand_ch}\t.\tgene_id \"{gname}\"; transcript_id \"{gname}_INC\";\n\
                         chr1\tT\texon\t{}\t{}\t.\t{strand_ch}\t.\tgene_id \"{gname}\"; transcript_id \"{gname}_INC\";\n",
                        e1_s + 1, e1_e, me_s + 1, me_e, e3_s + 1, e3_e
                    ));
                } else {
                    let sj_strand = if is_pos { 1 } else { 2 };
                    sj_lines.push_str(&format!(
                        "chr1\t{}\t{}\t{sj_strand}\t1\t0\t50\t0\t30\n\
                         chr1\t{}\t{}\t{sj_strand}\t1\t0\t50\t0\t30\n",
                        e1_e + 1, me_s, me_e + 1, e3_s
                    ));
                }

                let (t_inc, t_exc) = if is_pos {
                    let mut ti = Vec::new();
                    ti.extend_from_slice(&chr[e1_s..e1_e]);
                    ti.extend_from_slice(&chr[me_s..me_e]);
                    ti.extend_from_slice(&chr[e3_s..e3_e]);
                    let mut te = Vec::new();
                    te.extend_from_slice(&chr[e1_s..e1_e]);
                    te.extend_from_slice(&chr[e3_s..e3_e]);
                    (ti, te)
                } else {
                    let mut ti = Vec::new();
                    ti.extend_from_slice(&revcomp(&chr[e3_s..e3_e]));
                    ti.extend_from_slice(&revcomp(&chr[me_s..me_e]));
                    ti.extend_from_slice(&revcomp(&chr[e1_s..e1_e]));
                    let mut te = Vec::new();
                    te.extend_from_slice(&revcomp(&chr[e3_s..e3_e]));
                    te.extend_from_slice(&revcomp(&chr[e1_s..e1_e]));
                    (ti, te)
                };

                cases.push(GeneCase {
                    name: gname,
                    l,
                    is_novel,
                    is_pos,
                    t_inc,
                    t_exc,
                });
            }
        }
    }

    let mut refset =
        load_gtf_reader(BufReader::new(Cursor::new(&gtf)), &GtfOptions::default()).unwrap();
    let sj_path = dir.path().join("micro.SJ.out.tab");
    std::fs::write(&sj_path, &sj_lines).unwrap();
    supplement_refset_from_sj(&mut refset, &[sj_path], &SjSupplementOptions::default()).unwrap();

    let idx_path = dir.path().join("micro_cal.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    for &mode in &[
        "SE_CLEAN_50",
        "SE_CLEAN_80",
        "SE_1MM_IN_ME_50",
        "PE_CLEAN_50",
        "SE_BIAS_50",
    ] {
        let mut fq1 = String::new();
        let mut fq2 = String::new();
        let mut rid = 0usize;
        let is_pe = mode == "PE_CLEAN_50";
        let bias = mode == "SE_BIAS_50";
        let (inc_mult, exc_mult) = if mode == "SE_CLEAN_80" {
            (4usize, 1usize)
        } else {
            (1, 1)
        };

        for c in &cases {
            if is_pe {
                let frag = 220usize;
                for off in 0..=(c.t_inc.len() - frag) {
                    let r1 = &c.t_inc[off..off + rlen];
                    let r2 = revcomp(&c.t_inc[off + frag - rlen..off + frag]);
                    fq1.push_str(&format!(
                        "@i{rid}/1\n{}\n+\n{}\n",
                        std::str::from_utf8(r1).unwrap(),
                        "I".repeat(rlen)
                    ));
                    fq2.push_str(&format!(
                        "@i{rid}/2\n{}\n+\n{}\n",
                        std::str::from_utf8(&r2).unwrap(),
                        "I".repeat(rlen)
                    ));
                    rid += 1;
                }
                for off in 0..=(c.t_exc.len() - frag) {
                    let r1 = &c.t_exc[off..off + rlen];
                    let r2 = revcomp(&c.t_exc[off + frag - rlen..off + frag]);
                    fq1.push_str(&format!(
                        "@e{rid}/1\n{}\n+\n{}\n",
                        std::str::from_utf8(r1).unwrap(),
                        "I".repeat(rlen)
                    ));
                    fq2.push_str(&format!(
                        "@e{rid}/2\n{}\n+\n{}\n",
                        std::str::from_utf8(&r2).unwrap(),
                        "I".repeat(rlen)
                    ));
                    rid += 1;
                }
            } else {
                for off in 0..=(c.t_inc.len() - rlen) {
                    let mut read = c.t_inc[off..off + rlen].to_vec();
                    if mode == "SE_1MM_IN_ME_50" {
                        let me_mid = 250 + c.l / 2;
                        if off <= me_mid && me_mid < off + rlen {
                            let p = me_mid - off;
                            read[p] = if read[p] == b'A' { b'C' } else { b'A' };
                        }
                    }
                    let rs = std::str::from_utf8(&read).unwrap();
                    for _ in 0..inc_mult {
                        fq1.push_str(&format!("@i{rid}\n{rs}\n+\n{}\n", "I".repeat(rlen)));
                        rid += 1;
                    }
                }
                for off in 0..=(c.t_exc.len() - rlen) {
                    let mut read = c.t_exc[off..off + rlen].to_vec();
                    if mode == "SE_1MM_IN_ME_50" {
                        let jpos = 250 + 1;
                        if off <= jpos && jpos < off + rlen {
                            let p = jpos - off;
                            read[p] = if read[p] == b'A' { b'C' } else { b'A' };
                        }
                    }
                    let rs = std::str::from_utf8(&read).unwrap();
                    for _ in 0..exc_mult {
                        fq1.push_str(&format!("@e{rid}\n{rs}\n+\n{}\n", "I".repeat(rlen)));
                        rid += 1;
                    }
                }
            }
        }

        let p1 = dir.path().join(format!("{mode}_R1.fq"));
        std::fs::write(&p1, &fq1).unwrap();
        let p2 = if is_pe {
            let p = dir.path().join(format!("{mode}_R2.fq"));
            std::fs::write(&p, &fq2).unwrap();
            Some(p)
        } else {
            None
        };

        let run_once = |threads: usize, suffix: &str| {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            let out = dir.path().join(format!("{mode}_{suffix}"));
            let mut qcfg = QuantConfig {
                r1: p1.clone(),
                r2: p2.clone(),
                out_prefix: out,
                bias_correct: bias,
                chunk_size: 256,
                ..Default::default()
            };
            qcfg.align.strand_mode = StrandMode::ForwardFR;
            pool.install(|| quantify_sample(&idx, &qcfg).unwrap());
            read_gz_string(&dir.path().join(format!("{mode}_{suffix}.psi.gz")))
        };

        let psi_txt = run_once(1, "t1");
        if mode == "SE_1MM_IN_ME_50" || mode == "PE_CLEAN_50" {
            let psi_t4 = run_once(4, "t4");
            assert_eq!(
                psi_txt, psi_t4,
                "{mode}: .psi.gz must be bit-identical between -t 1 and -t 4"
            );
        }

        let true_psi = if mode == "SE_CLEAN_80" { 0.80 } else { 0.50 };
        let tol = match mode {
            "SE_CLEAN_50" | "SE_CLEAN_80" | "PE_CLEAN_50" => 1e-3,
            "SE_BIAS_50" => 0.035,
            "SE_1MM_IN_ME_50" => 0.025,
            _ => unreachable!(),
        };

        let mut seen = 0usize;
        let mut bias_sum = 0.0f64;
        let mut short_bias_sum = 0.0f64;
        let mut short_cnt = 0usize;
        for c in &cases {
            let line = psi_txt
                .lines()
                .skip(1)
                .find(|l| {
                    let cols: Vec<&str> = l.split('\t').collect();
                    cols.first() == Some(&c.name.as_str()) && cols.get(4) == Some(&"CE")
                })
                .unwrap_or_else(|| panic!("{mode}: missing CE row for {}", c.name));
            let cols: Vec<&str> = line.split('\t').collect();
            let psi: f64 = cols[5].parse().unwrap();
            let tot: f64 = cols[8].parse().unwrap();
            let iv: f64 = cols[14].parse().unwrap();
            let edges = cols[13];
            assert!(
                (psi - true_psi).abs() < tol,
                "{mode} {} (L={}, novel={}, pos={}): expected Psi={true_psi:.4} ± {tol}, got {psi:.4} (tot={tot}, edges={edges})",
                c.name, c.l, c.is_novel, c.is_pos
            );
            bias_sum += psi - true_psi;
            if c.l <= 6 {
                short_bias_sum += psi - true_psi;
                short_cnt += 1;
            }

            // Verify exact physical Total_Reads (zero double-counting) and unscaled column-14 Edges
            if mode == "SE_CLEAN_50" {
                let m = if c.is_novel { 8usize } else { 4usize };
                let exp_edge = if c.l < m {
                    rlen - c.l - 2 * m + 1
                } else {
                    rlen - 2 * m + 1
                };
                let exp_double = rlen - c.l - 2 * m + 1;
                let exp_phys = (2 * exp_edge - exp_double + 94) as f64;
                assert!(
                    (tot - exp_phys).abs() < 1e-6,
                    "{mode} {}: expected exact physical Total_Reads={exp_phys}, got {tot} (edges={edges})",
                    c.name
                );
                assert!(
                    edges.contains(&format!("1-2:{exp_edge}.0"))
                        && edges.contains(&format!("2-3:{exp_edge}.0"))
                        && edges.contains("1-3:94.0"),
                    "{mode} {}: column-14 Edges must remain unscaled raw counts (expected {exp_edge}, got {edges})",
                    c.name
                );
                // Inf_Var must reflect Kish/physical variance (strictly >= Beta(psi, tot) and never halved)
                let min_expected_iv = 0.25 / (exp_phys + 4.0);
                assert!(
                    iv >= min_expected_iv,
                    "{mode} {}: Inf_Var={iv:.6} too small (< {min_expected_iv:.6}) for physical depth {exp_phys}",
                    c.name
                );
            }
            seen += 1;
        }
        assert_eq!(seen, cases.len());
        if mode == "SE_BIAS_50" {
            let mean_bias = bias_sum / (seen as f64);
            let short_mean_bias = short_bias_sum / (short_cnt as f64);
            assert!(
                mean_bias.abs() < 0.008 && short_mean_bias.abs() < 0.012,
                "SE_BIAS_50 systematic bias detected: mean_bias={mean_bias:+.4}, short_3_6bp_mean_bias={short_mean_bias:+.4}"
            );
        }
    }
}

#[test]
fn test_milestone3_microexon_short_flank_complex_kn2_gibbs_and_inf_var_coverage() {
    use langur_core::annotation::{supplement_refset_from_sj, SjSupplementOptions};
    use langur_core::events::quantify_all_events_with_double_jnc;
    use rustc_hash::FxHashMap;

    let dir = tempdir().unwrap();
    let rlen = 101usize;

    // --- Part A: Short terminal flanking exon (E1 = 50 bp + ME = 6 bp novel --sj + E3 = 200 bp) ---
    let mut chr = pseudo_dna(51515, 6000);
    // Gene 1: short terminal E1 (50 bp), ME (6 bp novel), E3 (200 bp)
    let (e1_s, e1_e) = (100usize, 150usize);
    let (me_s, me_e) = (450usize, 456usize);
    let (e3_s, e3_e) = (756usize, 956usize);
    chr[e1_e..e1_e + 2].copy_from_slice(b"GT");
    chr[me_s - 2..me_s].copy_from_slice(b"AG");
    chr[me_e..me_e + 2].copy_from_slice(b"GT");
    chr[e3_s - 2..e3_s].copy_from_slice(b"AG");

    // Gene 2: complex K_n >= 2 microexon with downstream AA (4 isoforms at 25% each -> Psi_ME = 0.50)
    // E1 (200 bp) -> [ME (6 bp)] -> [E2a (15 bp AA)] -> E2b (200 bp)
    let (c_e1_s, c_e1_e) = (2100usize, 2300usize);
    let (c_me_s, c_me_e) = (2600usize, 2606usize);
    let (c_aa_s, c_e2_e) = (2906usize, 3121usize); // 15 bp AA [2906..2921) + 200 bp E2b [2921..3121)
    let c_e2_s = 2921usize;
    chr[c_e1_e..c_e1_e + 2].copy_from_slice(b"GT");
    chr[c_me_s - 2..c_me_s].copy_from_slice(b"AG");
    chr[c_me_e..c_me_e + 2].copy_from_slice(b"GT");
    chr[c_aa_s - 2..c_aa_s].copy_from_slice(b"AG");
    chr[c_e2_s - 2..c_e2_s].copy_from_slice(b"AG");

    let gtf = format!(
        "chr1\tT\texon\t{}\t{}\t.\t+\t.\tgene_id \"G_SHORT\"; transcript_id \"S_EXC\";\n\
         chr1\tT\texon\t{}\t{}\t.\t+\t.\tgene_id \"G_SHORT\"; transcript_id \"S_EXC\";\n\
         chr1\tT\texon\t{}\t{}\t.\t+\t.\tgene_id \"G_CPLX\"; transcript_id \"C_I1\";\n\
         chr1\tT\texon\t{}\t{}\t.\t+\t.\tgene_id \"G_CPLX\"; transcript_id \"C_I1\";\n\
         chr1\tT\texon\t{}\t{}\t.\t+\t.\tgene_id \"G_CPLX\"; transcript_id \"C_I1\";\n\
         chr1\tT\texon\t{}\t{}\t.\t+\t.\tgene_id \"G_CPLX\"; transcript_id \"C_I2\";\n\
         chr1\tT\texon\t{}\t{}\t.\t+\t.\tgene_id \"G_CPLX\"; transcript_id \"C_I2\";\n\
         chr1\tT\texon\t{}\t{}\t.\t+\t.\tgene_id \"G_CPLX\"; transcript_id \"C_I2\";\n\
         chr1\tT\texon\t{}\t{}\t.\t+\t.\tgene_id \"G_CPLX\"; transcript_id \"C_E1\";\n\
         chr1\tT\texon\t{}\t{}\t.\t+\t.\tgene_id \"G_CPLX\"; transcript_id \"C_E1\";\n\
         chr1\tT\texon\t{}\t{}\t.\t+\t.\tgene_id \"G_CPLX\"; transcript_id \"C_E2\";\n\
         chr1\tT\texon\t{}\t{}\t.\t+\t.\tgene_id \"G_CPLX\"; transcript_id \"C_E2\";\n",
        e1_s + 1, e1_e, e3_s + 1, e3_e,
        c_e1_s + 1, c_e1_e, c_me_s + 1, c_me_e, c_aa_s + 1, c_e2_e,
        c_e1_s + 1, c_e1_e, c_me_s + 1, c_me_e, c_e2_s + 1, c_e2_e,
        c_e1_s + 1, c_e1_e, c_aa_s + 1, c_e2_e,
        c_e1_s + 1, c_e1_e, c_e2_s + 1, c_e2_e,
    );
    let mut refset =
        load_gtf_reader(BufReader::new(Cursor::new(&gtf)), &GtfOptions::default()).unwrap();
    let sj_path = dir.path().join("short.SJ.out.tab");
    std::fs::write(
        &sj_path,
        format!(
            "chr1\t{}\t{}\t1\t1\t0\t50\t0\t30\n\
             chr1\t{}\t{}\t1\t1\t0\t50\t0\t30\n",
            e1_e + 1, me_s, me_e + 1, e3_s
        ),
    )
    .unwrap();
    supplement_refset_from_sj(&mut refset, &[sj_path], &SjSupplementOptions::default()).unwrap();

    let idx_path = dir.path().join("short_cplx.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    let mut fq = String::new();
    let mut rid = 0usize;
    let mut emit_tx = |seq: &[u8]| {
        for off in 0..=(seq.len() - rlen) {
            let s = std::str::from_utf8(&seq[off..off + rlen]).unwrap();
            fq.push_str(&format!("@r{rid}\n{s}\n+\n{}\n", "I".repeat(rlen)));
            rid += 1;
        }
    };

    // G_SHORT transcripts (50% inc, 50% exc)
    let mut s_inc = Vec::new();
    s_inc.extend_from_slice(&chr[e1_s..e1_e]);
    s_inc.extend_from_slice(&chr[me_s..me_e]);
    s_inc.extend_from_slice(&chr[e3_s..e3_e]);
    let mut s_exc = Vec::new();
    s_exc.extend_from_slice(&chr[e1_s..e1_e]);
    s_exc.extend_from_slice(&chr[e3_s..e3_e]);
    emit_tx(&s_inc);
    emit_tx(&s_exc);

    // G_CPLX 4 transcripts (25% each -> Psi_ME = 0.50)
    let mut c_i1 = Vec::new();
    c_i1.extend_from_slice(&chr[c_e1_s..c_e1_e]);
    c_i1.extend_from_slice(&chr[c_me_s..c_me_e]);
    c_i1.extend_from_slice(&chr[c_aa_s..c_e2_e]);
    let mut c_i2 = Vec::new();
    c_i2.extend_from_slice(&chr[c_e1_s..c_e1_e]);
    c_i2.extend_from_slice(&chr[c_me_s..c_me_e]);
    c_i2.extend_from_slice(&chr[c_e2_s..c_e2_e]);
    let mut c_e1 = Vec::new();
    c_e1.extend_from_slice(&chr[c_e1_s..c_e1_e]);
    c_e1.extend_from_slice(&chr[c_aa_s..c_e2_e]);
    let mut c_e2 = Vec::new();
    c_e2.extend_from_slice(&chr[c_e1_s..c_e1_e]);
    c_e2.extend_from_slice(&chr[c_e2_s..c_e2_e]);
    for tx in [&c_i1, &c_i2, &c_e1, &c_e2] {
        emit_tx(tx);
    }

    let fq_path = dir.path().join("short_cplx.fq");
    std::fs::write(&fq_path, &fq).unwrap();
    let out = dir.path().join("short_cplx_out");
    let mut qcfg = QuantConfig {
        r1: fq_path,
        out_prefix: out,
        bias_correct: false,
        ..Default::default()
    };
    qcfg.align.strand_mode = StrandMode::ForwardFR;
    quantify_sample(&idx, &qcfg).unwrap();

    let psi_txt = read_gz_string(&dir.path().join("short_cplx_out.psi.gz"));
    // Verify G_SHORT: exact Psi = 0.5000 (43 inc reads + 47 exc reads = 90 physical reads)
    let short_line = psi_txt
        .lines()
        .skip(1)
        .find(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            c.first() == Some(&"G_SHORT") && c.get(4) == Some(&"CE")
        })
        .expect("missing G_SHORT CE");
    let sc: Vec<&str> = short_line.split('\t').collect();
    let s_psi: f64 = sc[5].parse().unwrap();
    let s_tot: f64 = sc[8].parse().unwrap();
    assert!(
        (s_psi - 0.50).abs() < 1e-3,
        "short-flank 6 bp novel microexon must be unbiased (got psi={s_psi:.4}, line={short_line})"
    );
    assert!(
        (s_tot - 90.0).abs() < 1e-6,
        "short-flank 6 bp novel microexon physical Total_Reads must be 43+47=90 (got {s_tot}, line={short_line})"
    );

    // Verify G_CPLX: K_n >= 2 Gibbs path is unbiased and physical Total_Reads is deduplicated
    let cplx_line = psi_txt
        .lines()
        .skip(1)
        .find(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            c.first() == Some(&"G_CPLX") && c.get(4) == Some(&"CE")
        })
        .expect("missing G_CPLX CE");
    let cc: Vec<&str> = cplx_line.split('\t').collect();
    let c_psi: f64 = cc[5].parse().unwrap();
    let c_tot: f64 = cc[8].parse().unwrap();
    let c_kn: &str = cc[9];
    let c_iv: f64 = cc[14].parse().unwrap();
    assert!(
        c_kn == "K2" || c_kn == "K3",
        "expected complex K2/K3 microexon, got {c_kn} (line={cplx_line})"
    );
    assert!(
        (c_psi - 0.50).abs() < 0.01,
        "complex K_n>=2 microexon must be unbiased (got psi={c_psi:.4}, line={cplx_line})"
    );
    // 2x94=188 inc edge hits on each side with 2x88=176 double-junction reads -> 200 physical inc + 188 exc = 388 physical reads
    assert!(
        (c_tot - 388.0).abs() < 2.0,
        "complex K_n>=2 microexon physical Total_Reads must be ~388 (not ~564), got {c_tot} (line={cplx_line})"
    );
    // Gibbs Inf_Var must stay in the physical variance regime (not halved by double-counting!)
    assert!(
        c_iv >= 0.00055,
        "complex K_n>=2 Gibbs Inf_Var={c_iv:.6} appears artificially deflated (line={cplx_line})"
    );

    // --- Part B: Monte Carlo 90% CI coverage & Inf_Var calibration on a 6 bp novel microexon ---
    // Simulate 400 independent Poisson draws of (D ~ Poisson(N * psi * 80/94), Y ~ Poisson(N * (1-psi)))
    // with 100% double-junction overlap on G_SHORT's 6 bp novel microexon geometry (long flanks via EventConfig).
    let mut rng_s = 0xDEAD_BEEF_CAFE_1234u64;
    let mut next_u01 = || -> f64 {
        rng_s ^= rng_s >> 12;
        rng_s ^= rng_s << 25;
        rng_s ^= rng_s >> 27;
        let v = rng_s.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11;
        ((v as f64) + 0.5) / ((1u64 << 53) as f64)
    };
    let mut sample_poisson = |lambda: f64| -> f64 {
        // Exact Knuth algorithm (lambda <= 60; split into chunks of <= 15 for stability)
        let mut rem = lambda;
        let mut total = 0u64;
        while rem > 0.0 {
            let chunk = rem.min(15.0);
            let l = (-chunk).exp();
            let mut k = 0u64;
            let mut p = 1.0;
            loop {
                k += 1;
                p *= next_u01();
                if p <= l {
                    break;
                }
            }
            total += k - 1;
            rem -= chunk;
        }
        total as f64
    };

    // Build a clean 3-exon novel 6 bp microexon index for fast Stage-2 Monte Carlo evaluation
    let mut mc_chr = pseudo_dna(77777, 2000);
    mc_chr[350..352].copy_from_slice(b"GT");
    mc_chr[648..650].copy_from_slice(b"AG");
    mc_chr[656..658].copy_from_slice(b"GT");
    mc_chr[954..956].copy_from_slice(b"AG");
    let mc_gtf = "\
chr1\tT\texon\t101\t350\t.\t+\t.\tgene_id \"G_MC\"; transcript_id \"MC_EXC\";
chr1\tT\texon\t957\t1206\t.\t+\t.\tgene_id \"G_MC\"; transcript_id \"MC_EXC\";
";
    let mut mc_ref =
        load_gtf_reader(BufReader::new(Cursor::new(mc_gtf)), &GtfOptions::default()).unwrap();
    let mc_sj = dir.path().join("mc.SJ.out.tab");
    std::fs::write(
        &mc_sj,
        "chr1\t351\t650\t1\t1\t0\t50\t0\t30\nchr1\t657\t956\t1\t1\t0\t50\t0\t30\n",
    )
    .unwrap();
    supplement_refset_from_sj(&mut mc_ref, &[mc_sj], &SjSupplementOptions::default()).unwrap();
    let mc_idx_path = dir.path().join("mc.lidx");
    build_index_from_memory(&[("chr1", &mc_chr)], &mc_ref, &mc_idx_path, &icfg).unwrap();
    let mc_idx = MmapIndex::open(&mc_idx_path).unwrap();

    let ev_cfg = EventConfig {
        mean_read_len: 101.0,
        min_anno_overhang: 4,
        min_overhang: 8,
        ..Default::default()
    };

    for &true_psi in &[0.50f64, 0.80f64] {
        let n_reps = 400usize;
        let rate_scale = 60.0f64; // ~60 physical reads per replicate
        let mut psis = Vec::with_capacity(n_reps);
        let mut ivs = Vec::with_capacity(n_reps);
        let mut covered = 0usize;

        for _ in 0..n_reps {
            let d = sample_poisson(rate_scale * true_psi * (80.0 / 94.0));
            let y = sample_poisson(rate_scale * (1.0 - true_psi));
            if d + y < 1.0 {
                continue;
            }
            let final_nodes: FxHashMap<(u32, u16), f64> = FxHashMap::default();
            let mut final_edges: FxHashMap<(u32, u16, u16), (f64, u32, u32)> = FxHashMap::default();
            let mut final_dj: FxHashMap<(u32, u16), f64> = FxHashMap::default();
            if d > 0.0 {
                final_edges.insert((0, 0, 1), (d, 20, 2));
                final_edges.insert((0, 1, 2), (d, 20, 2));
                final_dj.insert((0, 1), d);
            }
            if y > 0.0 {
                final_edges.insert((0, 0, 2), (y, 20, 2));
            }
            let evts = quantify_all_events_with_double_jnc(
                &mc_idx,
                &final_nodes,
                &final_edges,
                &final_dj,
                &ev_cfg,
            );
            let ce = evts.iter().find(|e| e.event_type == "CE").unwrap();
            let p = ce.psi.unwrap();
            let lo = ce.ci_lo.unwrap();
            let hi = ce.ci_hi.unwrap();
            let iv = ce.inf_var.unwrap();
            psis.push(p);
            ivs.push(iv);
            if lo <= true_psi && true_psi <= hi {
                covered += 1;
            }
        }

        let mean_psi = psis.iter().sum::<f64>() / (psis.len() as f64);
        let emp_var = psis
            .iter()
            .map(|&p| (p - mean_psi) * (p - mean_psi))
            .sum::<f64>()
            / ((psis.len() - 1) as f64);
        let mean_iv = ivs.iter().sum::<f64>() / (ivs.len() as f64);
        let cov = (covered as f64) / (psis.len() as f64);
        let var_ratio = mean_iv / emp_var;

        assert!(
            (mean_psi - true_psi).abs() < 0.015,
            "MC true_psi={true_psi}: mean_psi={mean_psi:.4} biased"
        );
        assert!(
            (0.85..=0.95).contains(&cov),
            "MC true_psi={true_psi}: 90% CI coverage={cov:.3} out of [0.85, 0.95] (mean_iv={mean_iv:.6}, emp_var={emp_var:.6})"
        );
        assert!(
            (0.80..=1.25).contains(&var_ratio),
            "MC true_psi={true_psi}: mean_iv/emp_var={var_ratio:.3} out of [0.80, 1.25] (mean_iv={mean_iv:.6}, emp_var={emp_var:.6})"
        );
    }
}
