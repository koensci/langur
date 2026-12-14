//! Integration tests for single-pass `langur-core` library hooks (Parts A, B, and C):
//! - Part A: Wave-0 strand/adapter probing, shared-reference `record_paired_outcome_into_shard`,
//!   `SampleCounts::lock_primer_weights` wave locking, and `finish_quant_from_counts` byte-identity
//!   against standalone `quantify_sample_with_apa` (including `--biascorrect` and `--pas` APA).
//! - Part B: `SinglePassDiscoverCollector`, `SinglePassDiscoverWorker`,
//!   `observe_paired_outcome_for_discover`, and `resolve_single_pass_discover` recovering the same
//!   novel cryptic-exon splice junctions and de novo poly(A) cleavage sites as standalone
//!   `discover_novel_features`.
//! - Part C: `SeedScratch::decoy_mins_fresh` (`false` after `try_fast_inline_pair` short-circuit,
//!   including after a prior read set it to `true`, and `true` after `collect_paired_seeds_from_mins`
//!   and `collect_seeds_from_mins`).

use flate2::read::MultiGzDecoder;
use langur_core::align::{
    align_paired_reads, align_single_read, AlignConfig, AlignScratch, PairedAlignOutcome,
    SingleAlignOutcome, StrandMode,
};
use langur_core::annotation::{load_gtf_reader, GtfOptions};
use langur_core::discover::{
    build_discover_paired_align_cfgs, build_discover_single_align_cfg, discover_novel_features,
    observe_paired_outcome_for_discover, observe_single_outcome_for_discover,
    resolve_single_pass_discover, DiscoverConfig, DiscoverSample, SinglePassDiscoverCollector,
};
use langur_core::index::{build_index_from_memory, DecoyMode, IndexBuildConfig, MmapIndex};
use langur_core::io::{
    finish_quant_from_counts, probe_strand_and_adapters_paired, quantify_sample_with_apa,
    record_paired_outcome_into_shard, QuantConfig,
};
use langur_core::quant::{build_apa_index, ApaConfig, QuantShard, SampleCounts};
use langur_core::seq::revcomp;
use std::io::{BufReader, Cursor, Read, Write};
use tempfile::tempdir;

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

fn read_gz_bytes(path: &std::path::Path) -> Vec<u8> {
    let mut out = Vec::new();
    MultiGzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_end(&mut out)
        .unwrap();
    out
}

#[test]
fn test_single_pass_quant_hooks_byte_identical_to_quantify_sample() {
    let mut chr = pseudo_dna(777, 8000);
    // Gene G1 (+): E1 201..400, E2 (CE) 801..920, E3 (long 3'UTR) 1401..2200
    // Canonical GT..AG intron borders
    chr[400..402].copy_from_slice(b"GT");
    chr[798..800].copy_from_slice(b"AG");
    chr[920..922].copy_from_slice(b"GT");
    chr[1398..1400].copy_from_slice(b"AG");

    let gtf = "\
chr1\tT\texon\t201\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_INC\";
chr1\tT\texon\t801\t920\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_INC\";
chr1\tT\texon\t1401\t2200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_INC\";
chr1\tT\texon\t201\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_EXC\";
chr1\tT\texon\t1401\t2200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_EXC\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("quant_hooks.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    // Build two PAS sites in G1's 3'UTR (proximal 1750, distal 2180)
    let pas_bed = dir.path().join("pas.bed");
    std::fs::write(
        &pas_bed,
        "chr1\t1740\t1760\tPAS1\t10\t+\nchr1\t2170\t2190\tPAS2\t10\t+\n",
    )
    .unwrap();
    let apa_cfg = ApaConfig {
        enabled: true,
        pas_bed: Some(pas_bed.clone()),
        ..Default::default()
    };
    let apa_idx = build_apa_index(&idx, &apa_cfg).unwrap();

    // Synthesize 200 FR paired-end reads across T_INC (1120 bp) and T_EXC (1000 bp)
    let inc_seq: Vec<u8> = [
        &chr[200..400],
        &chr[800..920],
        &chr[1400..2200],
    ]
    .concat();
    let exc_seq: Vec<u8> = [&chr[200..400], &chr[1400..2200]].concat();

    let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for i in 0..120usize {
        let frag_start = (i * 7) % (inc_seq.len() - 220);
        let r1 = inc_seq[frag_start..frag_start + 85].to_vec();
        let r2 = revcomp(&inc_seq[frag_start + 135..frag_start + 220]);
        pairs.push((r1, r2));
    }
    for i in 0..80usize {
        let frag_start = (i * 9) % (exc_seq.len() - 220);
        let r1 = exc_seq[frag_start..frag_start + 85].to_vec();
        let r2 = revcomp(&exc_seq[frag_start + 135..frag_start + 220]);
        pairs.push((r1, r2));
    }

    let r1_path = dir.path().join("r1.fa");
    let r2_path = dir.path().join("r2.fa");
    {
        let mut f1 = std::fs::File::create(&r1_path).unwrap();
        let mut f2 = std::fs::File::create(&r2_path).unwrap();
        for (i, (s1, s2)) in pairs.iter().enumerate() {
            writeln!(f1, ">read_{i}\n{}", std::str::from_utf8(s1).unwrap()).unwrap();
            writeln!(f2, ">read_{i}\n{}", std::str::from_utf8(s2).unwrap()).unwrap();
        }
    }

    // Use small chunk_size=25, chunks_per_wave=4 (100 pairs = Wave 0, 100 pairs = Wave 1)
    // with `--biascorrect` enabled so Wave-0 primer locking + Waves 1..N fast path are both exercised!
    let base_prefix = dir.path().join("standalone/sample");
    let mut cfg = QuantConfig {
        r1: r1_path,
        r2: Some(r2_path),
        out_prefix: base_prefix.clone(),
        index_label: "quant_hooks.lidx".to_owned(),
        bias_correct: true,
        apa: apa_cfg.clone(),
        chunk_size: 25,
        chunks_per_wave: 4,
        ..Default::default()
    };
    cfg.align.strand_mode = StrandMode::ForwardFR;
    cfg.align.adapter_rescue = true;
    let sum_standalone = quantify_sample_with_apa(&idx, &cfg, Some(&apa_idx)).unwrap();

    // Now drive the exact same reads via the Part A streaming hooks (including Wave-0 probe!)
    let hook_prefix = dir.path().join("hook/sample");
    let mut hook_cfg = cfg.clone();
    hook_cfg.out_prefix = hook_prefix.clone();

    let pair_slices: Vec<(&[u8], &[u8])> = pairs
        .iter()
        .map(|(a, b)| (a.as_slice(), b.as_slice()))
        .collect();
    // Verify `probe_strand_and_adapters_paired` detects FR under Auto as well
    let mut auto_probe_cfg = hook_cfg.clone();
    auto_probe_cfg.align.strand_mode = StrandMode::Auto;
    let (detected_strand, detected_prof) =
        probe_strand_and_adapters_paired(&idx, &pair_slices, &auto_probe_cfg, 50_000);
    assert_eq!(detected_strand, StrandMode::ForwardFR);
    hook_cfg.align.strand_mode = detected_strand;
    hook_cfg.align.adapter_profile = detected_prof;

    // Reproduce deterministic WaveTree left-aligned binary reduction over 4 chunks of 25 pairs/wave
    let mut sc = SampleCounts::with_index_capacity(&idx);
    let mut locked_primer = None;
    let mut scratch = AlignScratch::new(&hook_cfg.align);

    for wave in pair_slices.chunks(100) {
        let mut chunk_shards: Vec<QuantShard> = wave
            .chunks(25)
            .map(|chunk| {
                let mut sh = QuantShard::with_chunk_hint(
                    locked_primer.is_some() || !hook_cfg.bias_correct,
                    chunk.len(),
                );
                let pw_ref = locked_primer.as_deref().map(Vec::as_slice);
                for &(s1, s2) in chunk {
                    let outcome = align_paired_reads(&idx, s1, s2, &hook_cfg.align, &mut scratch);
                    record_paired_outcome_into_shard(
                        &idx,
                        &outcome,
                        s1,
                        s2,
                        &hook_cfg,
                        pw_ref,
                        Some(&apa_idx),
                        &mut sh,
                        None,
                    );
                }
                sh
            })
            .collect();
        // Left-aligned pairwise binary reduction matching WaveTree
        while chunk_shards.len() > 1 {
            let mut next = Vec::with_capacity(chunk_shards.len().div_ceil(2));
            let mut it = chunk_shards.into_iter();
            while let Some(mut left) = it.next() {
                if let Some(right) = it.next() {
                    left.merge_from(right);
                }
                next.push(left);
            }
            chunk_shards = next;
        }
        let wave_shard = chunk_shards.pop().unwrap();
        sc.merge_shard(wave_shard);
        if hook_cfg.bias_correct && locked_primer.is_none() {
            locked_primer = sc.lock_primer_weights();
        }
    }
    assert!(locked_primer.is_some(), "Wave 0 should lock primer weights");

    let sum_hook = finish_quant_from_counts(
        &idx,
        sc,
        locked_primer,
        Some(&apa_idx),
        &hook_cfg,
        true,
        0.01,
    )
    .unwrap();

    assert_eq!(sum_standalone.total_reads, sum_hook.total_reads);
    assert_eq!(sum_standalone.mapped_reads, sum_hook.mapped_reads);
    assert_eq!(sum_standalone.num_events, sum_hook.num_events);
    assert_eq!(sum_standalone.num_apa_genes, sum_hook.num_apa_genes);

    for suf in [
        ".psi.gz",
        ".apa.gz",
        ".gene.tpm.gz",
        ".isoform.tpm.gz",
        ".jnc.gz",
        ".map.gz",
    ] {
        let p_base = std::path::PathBuf::from(format!("{}{suf}", base_prefix.display()));
        let p_hook = std::path::PathBuf::from(format!("{}{suf}", hook_prefix.display()));
        assert_eq!(
            read_gz_bytes(&p_base),
            read_gz_bytes(&p_hook),
            "decompressed {suf} must match standalone quantify_sample_with_apa byte-for-byte"
        );
    }
}

#[test]
fn test_single_pass_discover_hooks_recover_cryptic_exon_and_pas() {
    // Gene G_DISC (+): E1 201..400, E2 1401..1700.
    // Unannotated intronic cryptic exon: 801..880 (canonical GT at 401..402, AG at 799..800,
    // GT at 881..882, AG at 1399..1400).
    // De novo poly(A) cleavage site at genomic 1620 (0-based 1619) with AATAAA hexamer 20 bp upstream.
    let mut chr = pseudo_dna(2025, 3000);
    // Avoid accidental poly-A runs near cleavage site by using clean background
    chr[400..402].copy_from_slice(b"GT");
    chr[798..800].copy_from_slice(b"AG");
    chr[880..882].copy_from_slice(b"GT");
    chr[1398..1400].copy_from_slice(b"AG");
    // Canonical AATAAA upstream of cleavage site 1620 (1-based 1595..1600 -> 0-based 1594..1600)
    chr[1594..1600].copy_from_slice(b"AATAAA");
    // Ensure non-A base right at genomic 1621..1635 so internal-priming filter passes cleanly
    chr[1620..1636].copy_from_slice(b"CGTGCGTGCGTGCGTG");

    let gtf = "\
chr1\tT\texon\t201\t400\t.\t+\t.\tgene_id \"G_DISC\"; transcript_id \"T1\";
chr1\tT\texon\t1401\t1700\t.\t+\t.\tgene_id \"G_DISC\"; transcript_id \"T1\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let fa_path = dir.path().join("genome.fa");
    {
        let mut f = std::fs::File::create(&fa_path).unwrap();
        writeln!(f, ">chr1").unwrap();
        for chunk in chr.chunks(60) {
            writeln!(f, "{}", std::str::from_utf8(chunk).unwrap()).unwrap();
        }
    }
    // Companion `.fai` (line_bases=60, line_width=61, offset=6 for ">chr1\n")
    std::fs::write(
        dir.path().join("genome.fa.fai"),
        format!("chr1\t{}\t6\t60\t61\n", chr.len()),
    )
    .unwrap();

    let idx_path = dir.path().join("disc.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    // Construct PE reads:
    // 1. 10 normal unclipped annotated E1->E2 reads (exercise fast 0-ns skip)
    // 2. 6 cryptic donor reads: 65 bp of E1 (336..400) + 35 bp of CE (801..835), mate in E2
    // 3. 6 cryptic acceptor reads: 35 bp of CE (846..880) + 65 bp of E2 (1401..1465), mate in E1
    // 4. 6 de novo poly(A)-clipped reads: 75 bp ending at genomic 1620 + 20 A's, mate in E2
    let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    let anno_tx: Vec<u8> = [&chr[200..400], &chr[1400..1700]].concat();
    for i in 0..10usize {
        let r1 = anno_tx[20 + i..120 + i].to_vec();
        let r2 = revcomp(&anno_tx[220 + i..320 + i]);
        pairs.push((r1, r2));
    }
    let mate_e2 = revcomp(&chr[1480..1580]);
    for i in 0..6usize {
        let mut r1 = Vec::new();
        r1.extend_from_slice(&chr[335 - i..400]); // 65+i bp E1 anchor
        r1.extend_from_slice(&chr[800..835 - i]); // 35-i bp cryptic clip (>= 29 bp)
        pairs.push((r1, mate_e2.clone()));
    }
    let mate_e1 = chr[220..320].to_vec();
    for i in 0..6usize {
        let mut r2_sense = Vec::new();
        r2_sense.extend_from_slice(&chr[845 + i..880]); // 35-i bp cryptic clip
        r2_sense.extend_from_slice(&chr[1400..1465 + i]); // 65+i bp E2 anchor
        pairs.push((mate_e1.clone(), revcomp(&r2_sense)));
    }
    for i in 0..6usize {
        let mut r1 = Vec::new();
        r1.extend_from_slice(&chr[1545 - i..1620]); // 75+i bp ending at 1620
        r1.extend_from_slice(&vec![b'A'; 20]); // 20 bp non-templated poly(A) tail
        pairs.push((r1, revcomp(&chr[1520..1615])));
    }

    let r1_path = dir.path().join("disc_r1.fa");
    let r2_path = dir.path().join("disc_r2.fa");
    {
        let mut f1 = std::fs::File::create(&r1_path).unwrap();
        let mut f2 = std::fs::File::create(&r2_path).unwrap();
        for (i, (s1, s2)) in pairs.iter().enumerate() {
            writeln!(f1, ">d_{i}\n{}", std::str::from_utf8(s1).unwrap()).unwrap();
            writeln!(f2, ">d_{i}\n{}", std::str::from_utf8(s2).unwrap()).unwrap();
        }
    }

    let dcfg = DiscoverConfig {
        strand_mode: StrandMode::ForwardFR,
        min_reads: 3,
        discover_pas: true,
        ..Default::default()
    };

    // Standalone `discover_novel_features`
    let (jncs_standalone, pas_standalone, _) = discover_novel_features(
        &idx,
        &fa_path,
        &[DiscoverSample {
            r1: r1_path,
            r2: Some(r2_path),
        }],
        &dcfg,
    )
    .unwrap();
    assert_eq!(jncs_standalone.len(), 2, "expected 2 cryptic junctions: {jncs_standalone:?}");
    assert_eq!(pas_standalone.len(), 1, "expected 1 de novo PAS site: {pas_standalone:?}");

    // Single-pass hooks driven directly from `align_paired_reads` outcomes
    let quant_align_cfg = AlignConfig {
        strand_mode: StrandMode::ForwardFR,
        ..Default::default()
    };
    let (d_cfg1, d_cfg2) = build_discover_paired_align_cfgs(StrandMode::ForwardFR, &dcfg);
    let collector = SinglePassDiscoverCollector::new(&idx, &dcfg).unwrap();
    let mut worker = collector.new_worker();
    let mut quant_scratch = AlignScratch::new(&quant_align_cfg);
    let mut disc_scratch = AlignScratch::new(&d_cfg1);

    for (s1, s2) in &pairs {
        let outcome = align_paired_reads(&idx, s1, s2, &quant_align_cfg, &mut quant_scratch);
        let p1_counts = Some((
            quant_scratch.seed.pass1_gene_count,
            quant_scratch.seed_r2.pass1_gene_count,
        ));
        observe_paired_outcome_for_discover(
            &idx,
            &outcome,
            s1,
            s2,
            &dcfg,
            &d_cfg1,
            &d_cfg2,
            p1_counts,
            &mut disc_scratch,
            &mut worker,
        );
    }
    worker.flush_into(&collector);

    let (jncs_hook, pas_hook, _) =
        resolve_single_pass_discover(&idx, collector, &fa_path, &dcfg).unwrap();

    let norm_jnc = |v: &[langur_core::discover::DiscoveredJunction]| {
        v.iter()
            .map(|j| (j.intron_start, j.intron_end, j.is_pos_strand, j.motif, j.reads))
            .collect::<Vec<_>>()
    };
    let norm_pas = |v: &[langur_core::discover::DiscoveredPasSite]| {
        v.iter()
            .map(|p| (p.peak, p.is_pos_strand, p.reads))
            .collect::<Vec<_>>()
    };
    assert_eq!(norm_jnc(&jncs_standalone), norm_jnc(&jncs_hook));
    assert_eq!(norm_pas(&pas_standalone), norm_pas(&pas_hook));
}

#[test]
fn test_seed_scratch_decoy_mins_fresh_fast_vs_full_path() {
    let chr = pseudo_dna(9090, 2000);
    // Single 1200 bp exon so exact 100 bp PE reads cleanly trigger `try_fast_inline_pair`
    let gtf = "chr1\tT\texon\t201\t1400\t.\t+\t.\tgene_id \"G_FAST\"; transcript_id \"TF1\";\n";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("fast_flag.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    let cfg = AlignConfig {
        strand_mode: StrandMode::ForwardFR,
        ..Default::default()
    };
    let mut scratch = AlignScratch::new(&cfg);

    // 1. Exact 100 bp PE pair -> hits `try_fast_inline_pair` -> `decoy_mins_fresh` MUST be `false`
    let r1_exact = &chr[300..400];
    let r2_exact = revcomp(&chr[500..600]);
    let out1 = align_paired_reads(&idx, r1_exact, &r2_exact, &cfg, &mut scratch);
    assert!(matches!(out1, PairedAlignOutcome::Mapped(ref p) if p.len() == 1));
    assert!(
        !scratch.seed.decoy_mins_fresh && !scratch.seed_r2.decoy_mins_fresh,
        "try_fast_inline_pair must leave decoy_mins_fresh=false"
    );

    // 2. Short 70 bp PE pair (< 80 bp fast-path threshold) -> runs `collect_paired_seeds_from_mins`
    //    -> `decoy_mins_fresh` MUST be `true` on both mates
    let r1_short = &chr[300..370];
    let r2_short = revcomp(&chr[500..570]);
    let out2 = align_paired_reads(&idx, r1_short, &r2_short, &cfg, &mut scratch);
    assert!(matches!(out2, PairedAlignOutcome::Mapped(_)));
    assert!(
        scratch.seed.decoy_mins_fresh && scratch.seed_r2.decoy_mins_fresh,
        "collect_paired_seeds_from_mins must set decoy_mins_fresh=true"
    );

    // 3. Unmapped 100 bp PE pair -> `try_fast_inline_pair` returns None -> `collect_paired_seeds_from_mins`
    //    scans all minimizers -> `decoy_mins_fresh` MUST be `true` on both mates
    let r1_unmap = pseudo_dna(55555, 100);
    let r2_unmap = pseudo_dna(66666, 100);
    let out3 = align_paired_reads(&idx, &r1_unmap, &r2_unmap, &cfg, &mut scratch);
    assert!(matches!(out3, PairedAlignOutcome::Unmapped));
    assert!(
        scratch.seed.decoy_mins_fresh && scratch.seed_r2.decoy_mins_fresh,
        "unmapped pair after collect_paired_seeds_from_mins must set decoy_mins_fresh=true"
    );

    // 4. Re-run exact 100 bp PE pair on the SAME `AlignScratch` -> `try_fast_inline_pair` must
    //    reset `decoy_mins_fresh` back to `false` (no stale `true` leak from read #3!)
    let out4 = align_paired_reads(&idx, r1_exact, &r2_exact, &cfg, &mut scratch);
    assert!(matches!(out4, PairedAlignOutcome::Mapped(ref p) if p.len() == 1));
    assert!(
        !scratch.seed.decoy_mins_fresh && !scratch.seed_r2.decoy_mins_fresh,
        "try_fast_inline_pair must reset stale decoy_mins_fresh=true back to false"
    );
}

#[test]
fn test_discover_pass1_zero_hit_fast_skip_pe_and_se() {
    // Gene G_SKIP (+): E1 201..400, E2 1401..1700, cryptic exon 801..880.
    let mut chr = pseudo_dna(31415, 3000);
    chr[400..402].copy_from_slice(b"GT");
    chr[798..800].copy_from_slice(b"AG");
    chr[880..882].copy_from_slice(b"GT");
    chr[1398..1400].copy_from_slice(b"AG");

    let gtf = "\
chr1\tT\texon\t201\t400\t.\t+\t.\tgene_id \"G_SKIP\"; transcript_id \"T1\";
chr1\tT\texon\t1401\t1700\t.\t+\t.\tgene_id \"G_SKIP\"; transcript_id \"T1\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let fa_path = dir.path().join("genome.fa");
    {
        let mut f = std::fs::File::create(&fa_path).unwrap();
        writeln!(f, ">chr1").unwrap();
        for chunk in chr.chunks(60) {
            writeln!(f, "{}", std::str::from_utf8(chunk).unwrap()).unwrap();
        }
    }
    std::fs::write(
        dir.path().join("genome.fa.fai"),
        format!("chr1\t{}\t6\t60\t61\n", chr.len()),
    )
    .unwrap();

    let idx_path = dir.path().join("skip.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    let dcfg = DiscoverConfig {
        strand_mode: StrandMode::ForwardFR,
        min_reads: 3,
        ..Default::default()
    };
    let quant_cfg = AlignConfig {
        strand_mode: StrandMode::ForwardFR,
        ..Default::default()
    };
    let (d_cfg1, d_cfg2) = build_discover_paired_align_cfgs(StrandMode::ForwardFR, &dcfg);
    let d_cfg_se = build_discover_single_align_cfg(StrandMode::ForwardFR, &dcfg);

    // 1. PE `(0, 0)` Unmapped fast-skip: neither mate hits CSG -> `disc_scratch` is untouched.
    let noise_r1 = pseudo_dna(111_111, 100);
    let noise_r2 = pseudo_dna(222_222, 100);
    let mut q_scratch = AlignScratch::new(&quant_cfg);
    let out_noise = align_paired_reads(&idx, &noise_r1, &noise_r2, &quant_cfg, &mut q_scratch);
    assert!(matches!(out_noise, PairedAlignOutcome::Unmapped));
    assert_eq!(q_scratch.seed.pass1_gene_count, 0);
    assert_eq!(q_scratch.seed_r2.pass1_gene_count, 0);

    let collector_probe = SinglePassDiscoverCollector::new(&idx, &dcfg).unwrap();
    let mut worker_probe = collector_probe.new_worker();
    let mut d_scratch = AlignScratch::new(&d_cfg1);
    d_scratch.fwd_norm.clear();
    observe_paired_outcome_for_discover(
        &idx,
        &out_noise,
        &noise_r1,
        &noise_r2,
        &dcfg,
        &d_cfg1,
        &d_cfg2,
        Some((0, 0)),
        &mut d_scratch,
        &mut worker_probe,
    );
    assert!(
        d_scratch.fwd_norm.is_empty(),
        "PE Unmapped with (0, 0) pass1_gene_counts must skip align_single_read"
    );

    // 2. PE `DecoyFiltered` must NEVER skip fallback even if (0, 0) were passed.
    let mut r1_cryptic = Vec::new();
    r1_cryptic.extend_from_slice(&chr[335..400]); // 65 bp E1 anchor
    r1_cryptic.extend_from_slice(&chr[800..835]); // 35 bp cryptic clip
    let intronic_r2 = revcomp(&chr[850..950]); // completely intronic -> 0 CSG hits
    d_scratch.fwd_norm.clear();
    observe_paired_outcome_for_discover(
        &idx,
        &PairedAlignOutcome::DecoyFiltered,
        &r1_cryptic,
        &intronic_r2,
        &dcfg,
        &d_cfg1,
        &d_cfg2,
        Some((0, 0)),
        &mut d_scratch,
        &mut worker_probe,
    );
    assert!(
        !d_scratch.fwd_norm.is_empty(),
        "PE DecoyFiltered must always run discovery fallback"
    );

    // 3. PE short-mate (<12 bp) guard: `align_paired_reads` returns early with (0, 0),
    //    so `observe_paired_outcome_for_discover` must NOT skip the long mate.
    let tiny_r2 = b"ACGTACGT";
    let out_short = align_paired_reads(&idx, &r1_cryptic, tiny_r2, &quant_cfg, &mut q_scratch);
    assert!(matches!(out_short, PairedAlignOutcome::Unmapped));
    assert_eq!(q_scratch.seed.pass1_gene_count, 0);
    d_scratch.fwd_norm.clear();
    observe_paired_outcome_for_discover(
        &idx,
        &out_short,
        &r1_cryptic,
        tiny_r2,
        &dcfg,
        &d_cfg1,
        &d_cfg2,
        Some((
            q_scratch.seed.pass1_gene_count,
            q_scratch.seed_r2.pass1_gene_count,
        )),
        &mut d_scratch,
        &mut worker_probe,
    );
    assert!(
        !d_scratch.fwd_norm.is_empty(),
        "short-mate (<12 bp) Unmapped pair must not skip fallback on the long mate"
    );

    // 4. PE one-sided `Unmapped` (>0, 0) parity: R1 spans E1->CE (pass1 > 0), R2 is intronic
    //    (pass1 == 0) -> paired outcome is Unmapped, skipping R2 recovers the exact same cryptic
    //    junction as `pass1_gene_counts = None`.
    let mut one_sided_pairs = Vec::new();
    for i in 0..5usize {
        let mut r1 = Vec::new();
        r1.extend_from_slice(&chr[335 - i..400]);
        r1.extend_from_slice(&chr[800..835 - i]);
        let r2 = revcomp(&chr[850 + i..950 + i]);
        one_sided_pairs.push((r1, r2));
    }
    let col_fast = SinglePassDiscoverCollector::new(&idx, &dcfg).unwrap();
    let col_full = SinglePassDiscoverCollector::new(&idx, &dcfg).unwrap();
    let mut w_fast = col_fast.new_worker();
    let mut w_full = col_full.new_worker();
    for (s1, s2) in &one_sided_pairs {
        let out = align_paired_reads(&idx, s1, s2, &quant_cfg, &mut q_scratch);
        assert!(matches!(out, PairedAlignOutcome::Unmapped));
        assert!(q_scratch.seed.pass1_gene_count > 0);
        assert_eq!(q_scratch.seed_r2.pass1_gene_count, 0);
        observe_paired_outcome_for_discover(
            &idx,
            &out,
            s1,
            s2,
            &dcfg,
            &d_cfg1,
            &d_cfg2,
            Some((
                q_scratch.seed.pass1_gene_count,
                q_scratch.seed_r2.pass1_gene_count,
            )),
            &mut d_scratch,
            &mut w_fast,
        );
        observe_paired_outcome_for_discover(
            &idx,
            &out,
            s1,
            s2,
            &dcfg,
            &d_cfg1,
            &d_cfg2,
            None,
            &mut d_scratch,
            &mut w_full,
        );
    }
    w_fast.flush_into(&col_fast);
    w_full.flush_into(&col_full);
    let (j_fast, _, _) = resolve_single_pass_discover(&idx, col_fast, &fa_path, &dcfg).unwrap();
    let (j_full, _, _) = resolve_single_pass_discover(&idx, col_full, &fa_path, &dcfg).unwrap();
    assert_eq!(j_fast.len(), 1);
    assert_eq!(j_fast.len(), j_full.len());
    assert_eq!(
        (j_fast[0].intron_start, j_fast[0].intron_end, j_fast[0].reads),
        (j_full[0].intron_start, j_full[0].intron_end, j_full[0].reads)
    );

    // 5. SE `Some(0)` Unmapped fast-skip + `DecoyFiltered` non-skip.
    let out_se = align_single_read(&idx, &noise_r1, &quant_cfg, &mut q_scratch);
    assert!(matches!(out_se, SingleAlignOutcome::Unmapped));
    assert_eq!(q_scratch.seed.pass1_gene_count, 0);
    d_scratch.fwd_norm.clear();
    observe_single_outcome_for_discover(
        &idx,
        &out_se,
        &noise_r1,
        &dcfg,
        &d_cfg_se,
        Some(0),
        &mut d_scratch,
        &mut worker_probe,
    );
    assert!(
        d_scratch.fwd_norm.is_empty(),
        "SE Unmapped with Some(0) pass1_gene_count must skip align_single_read"
    );
    observe_single_outcome_for_discover(
        &idx,
        &SingleAlignOutcome::DecoyFiltered,
        &r1_cryptic,
        &dcfg,
        &d_cfg_se,
        Some(0),
        &mut d_scratch,
        &mut worker_probe,
    );
    assert!(
        !d_scratch.fwd_norm.is_empty(),
        "SE DecoyFiltered must always run discovery fallback"
    );
}

#[test]
fn test_quant_configurable_gzip_level_decompressed_parity() {
    let mut chr = pseudo_dna(4242, 4000);
    chr[400..402].copy_from_slice(b"GT");
    chr[798..800].copy_from_slice(b"AG");
    let gtf = "\
chr1\tT\texon\t201\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";
chr1\tT\texon\t801\t1400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("gz.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    let tx: Vec<u8> = [&chr[200..400], &chr[800..1400]].concat();
    let r1_path = dir.path().join("r1.fa");
    {
        let mut f = std::fs::File::create(&r1_path).unwrap();
        for i in 0..40usize {
            let s = &tx[i * 5..i * 5 + 80];
            writeln!(f, ">r_{i}\n{}", std::str::from_utf8(s).unwrap()).unwrap();
        }
    }

    let mut prefixes = Vec::new();
    for lvl in [0u32, 1, 6] {
        let out_prefix = dir.path().join(format!("lvl_{lvl}/sample"));
        let mut cfg = QuantConfig {
            r1: r1_path.clone(),
            out_prefix: out_prefix.clone(),
            index_label: "gz.lidx".to_owned(),
            gzip_level: lvl,
            ..Default::default()
        };
        cfg.align.strand_mode = StrandMode::ForwardFR;
        quantify_sample_with_apa(&idx, &cfg, None).unwrap();
        prefixes.push((lvl, out_prefix));
    }

    for suf in [
        ".psi.gz",
        ".gene.tpm.gz",
        ".isoform.tpm.gz",
        ".jnc.gz",
        ".map.gz",
    ] {
        let p0 = std::path::PathBuf::from(format!("{}{suf}", prefixes[0].1.display()));
        let p1 = std::path::PathBuf::from(format!("{}{suf}", prefixes[1].1.display()));
        let p6 = std::path::PathBuf::from(format!("{}{suf}", prefixes[2].1.display()));
        let d0 = read_gz_bytes(&p0);
        let d1 = read_gz_bytes(&p1);
        let d6 = read_gz_bytes(&p6);
        assert_eq!(d0, d1, "gzip_level 0 vs 1 decompressed mismatch for {suf}");
        assert_eq!(d1, d6, "gzip_level 1 vs 6 decompressed mismatch for {suf}");
        let sz0 = std::fs::metadata(&p0).unwrap().len();
        let sz1 = std::fs::metadata(&p1).unwrap().len();
        let sz6 = std::fs::metadata(&p6).unwrap().len();
        assert!(
            sz1 < sz0 && sz6 <= sz1,
            "expected gz sizes lvl6 ({sz6}) <= lvl1 ({sz1}) < lvl0 ({sz0}) for {suf}"
        );
    }
}
