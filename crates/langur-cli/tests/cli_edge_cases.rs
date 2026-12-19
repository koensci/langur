//! End-to-end CLI integration tests for `langur` edge cases:
//! corrupted `.lidx` inspection, BOM/mixed `--batch` manifests, and BOM `--design` / invalid CLI params.

use std::fs;
use std::process::Command;

fn langur_bin() -> &'static str {
    env!("CARGO_BIN_EXE_langur")
}

#[test]
fn test_cli_inspect_rejects_zero_and_corrupt_lidx() {
    let dir = std::env::temp_dir().join(format!("langur_cli_inspect_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let zero = dir.join("zero.lidx");
    fs::write(&zero, []).unwrap();
    let out = Command::new(langur_bin())
        .args(["inspect", "-x"])
        .arg(&zero)
        .output()
        .expect("run langur inspect");
    assert!(!out.status.success(), "inspect on 0-byte .lidx must exit non-zero");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("Invalid or corrupted .lidx"),
        "expected clean invalid index error, got: {stderr}"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_delta_rejects_out_of_range_delta_thresh() {
    let dir = std::env::temp_dir().join(format!("langur_cli_delta_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let p1 = dir.join("a1.psi");
    let p2 = dir.join("b1.psi");
    let body = "Gene\tNode\tCoord\tStrand\tType\tPsi\tCI_Width\tCI_Lo,Hi\tTotal_Reads\tComplexity\tEntropy\tInc_Paths\tExc_Paths\tEdges\tInf_Var\n\
                G1\t1\tchr1:100-200\t+\tCE\t0.50\t0.1\t0.4,0.6\t50.0\tK1\t0.5\t1-2:0.5\t1-3:0.5\t1-2:25.0\t0.002\n";
    fs::write(&p1, body).unwrap();
    fs::write(&p2, body).unwrap();

    for bad_dt in ["0.0", "1.0", "1.5", "-0.2"] {
        let out = Command::new(langur_bin())
            .args(["delta", "-a"])
            .arg(&p1)
            .args(["-b"])
            .arg(&p2)
            .arg("--eb-posterior")
            .arg(format!("--delta-thresh={bad_dt}"))
            .arg("-o")
            .arg(dir.join("out"))
            .output()
            .expect("run langur delta");
        assert!(
            !out.status.success(),
            "delta --delta-thresh {bad_dt} must exit non-zero"
        );
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            stderr.contains("delta-thresh"),
            "expected --delta-thresh diagnostic, got: {stderr}"
        );
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_end_to_end_index_quant_batch_and_delta_bom() {
    let dir = std::env::temp_dir().join(format!("langur_cli_e2e_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let mut seq = String::with_capacity(1200);
    let bases = ['A', 'C', 'G', 'T'];
    let mut x = 12345u64;
    for _ in 0..1200 {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        seq.push(bases[((x >> 32) & 3) as usize]);
    }
    let fa = dir.join("g.fa");
    let gtf = dir.join("g.gtf");
    let idx = dir.join("g.lidx");
    fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    fs::write(
        &gtf,
        "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t501\t600\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t801\t1000\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\";\n\
         chr1\tt\texon\t801\t1000\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\";\n",
    )
    .unwrap();

    // 1. langur index
    let st = Command::new(langur_bin())
        .args(["index", "--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["-x"])
        .arg(&idx)
        .args(["-k", "13", "-w", "5", "--no-decoys"])
        .output()
        .expect("run langur index");
    assert!(st.status.success(), "index failed: {}", String::from_utf8_lossy(&st.stderr));

    // 2. langur inspect
    let st_ins = Command::new(langur_bin())
        .args(["inspect", "-x"])
        .arg(&idx)
        .output()
        .expect("run langur inspect");
    assert!(st_ins.status.success(), "inspect failed: {}", String::from_utf8_lossy(&st_ins.stderr));

    // 3. langur quant --batch with UTF-8 BOM + nonexistent nested out dir
    let fq = dir.join("s.fq");
    let read_seq = format!("{}{}", &seq[250..300], &seq[500..550]);
    let qual = "I".repeat(read_seq.len());
    let mut fq_txt = String::new();
    for i in 0..10 {
        fq_txt.push_str(&format!("@r{i}\n{read_seq}\n+\n{qual}\n"));
    }
    fs::write(&fq, &fq_txt).unwrap();

    let out_a = dir.join("nested_out").join("a1");
    let out_b = dir.join("nested_out").join("b1");
    let manifest = dir.join("batch.csv");
    fs::write(
        &manifest,
        format!(
            "\u{FEFF}sample,r1,out_prefix\r\n\
             A1,{},{}\r\n\
             B1,{},{}\r\n",
            fq.display(),
            out_a.display(),
            fq.display(),
            out_b.display(),
        ),
    )
    .unwrap();

    let st_q = Command::new(langur_bin())
        .args(["quant", "-x"])
        .arg(&idx)
        .args(["--batch"])
        .arg(&manifest)
        .output()
        .expect("run langur quant --batch");
    assert!(st_q.status.success(), "quant --batch failed: {}", String::from_utf8_lossy(&st_q.stderr));

    // 4. langur delta --design with UTF-8 BOM + CRLF
    let design = dir.join("design.csv");
    fs::write(
        &design,
        format!(
            "\u{FEFF}file,sample,condition\r\n\
             {}.psi.gz,A1,trt\r\n\
             {}.psi.gz,B1,ctrl\r\n",
            out_a.display(),
            out_b.display(),
        ),
    )
    .unwrap();
    let st_d = Command::new(langur_bin())
        .args(["delta", "--design"])
        .arg(&design)
        .args(["--formula", "~ condition", "-s", "1", "-o"])
        .arg(dir.join("res"))
        .output()
        .expect("run langur delta");
    assert!(st_d.status.success(), "delta failed: {}", String::from_utf8_lossy(&st_d.stderr));
    assert!(dir.join("res.diff.gz").is_file());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_delta_eb_posterior_flags_and_validation() {
    let dir = std::env::temp_dir().join(format!("langur_cli_eb_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let hdr = "Gene\tNode\tCoord\tStrand\tType\tPsi\tCI_Width\tCI_Lo,Hi\tTotal_Reads\tComplexity\tEntropy\tInc_Paths\tExc_Paths\tEdges\tInf_Var\n";
    let make_psi = |name: &str, psi_hi: f64| {
        let mut s = String::from(hdr);
        for i in 0..20 {
            let p = if i < 4 { psi_hi } else { 0.50 + 0.01 * ((i % 3) as f64) };
            s.push_str(&format!(
                "G{i}\t1\tchr1:{}-{}\t+\tCE\t{p:.4}\t0.1\t0.4,0.6\t80.0\tK1\t0.5\t1-2:0.5\t1-3:0.5\t1-2:40.0\t0.002\n",
                i * 100 + 1,
                i * 100 + 50
            ));
        }
        let path = dir.join(name);
        fs::write(&path, s).unwrap();
        path
    };
    let a1 = make_psi("a1.psi", 0.85);
    let a2 = make_psi("a2.psi", 0.82);
    let b1 = make_psi("b1.psi", 0.15);
    let b2 = make_psi("b2.psi", 0.18);
    let a_arg = format!("{},{}", a1.display(), a2.display());
    let b_arg = format!("{},{}", b1.display(), b2.display());

    // 1. Out-of-range --delta-thresh in 2-group mode must fail cleanly
    for bad in ["0.0", "-0.1", "1.0", "1.5"] {
        let out = Command::new(langur_bin())
            .args(["delta", "-a", &a_arg, "-b", &b_arg, "--eb-posterior"])
            .arg(format!("--delta-thresh={bad}"))
            .arg("-o")
            .arg(dir.join("bad"))
            .output()
            .expect("run langur delta");
        assert!(!out.status.success(), "--delta-thresh={bad} must fail");
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(stderr.contains("delta-thresh"), "got stderr: {stderr}");
    }

    // 2. Valid --eb-posterior --gene-summary run succeeds, logs summaries, and writes both outputs
    let out_ok = Command::new(langur_bin())
        .args([
            "delta",
            "-a",
            &a_arg,
            "-b",
            &b_arg,
            "--eb-posterior",
            "--delta-thresh",
            "0.10",
            "--gene-summary",
            "-o",
        ])
        .arg(dir.join("ok_eb"))
        .output()
        .expect("run langur delta --eb-posterior --gene-summary");
    assert!(
        out_ok.status.success(),
        "delta --eb-posterior --gene-summary failed: {}",
        String::from_utf8_lossy(&out_ok.stderr)
    );
    let stderr = String::from_utf8_lossy(&out_ok.stderr);
    assert!(stderr.contains("EB effect posterior"), "missing EB summary: {stderr}");
    assert!(stderr.contains("Svalue<=0.05:"), "missing Svalue summary: {stderr}");
    assert!(stderr.contains("Gene summary:"), "missing Gene summary: {stderr}");
    assert!(dir.join("ok_eb.diff.gz").is_file());
    assert!(dir.join("ok_eb.gene.diff.gz").is_file());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_index_sj_cryptic_exon_augmentation_and_quant() {
    use flate2::read::MultiGzDecoder;
    use std::io::Read;

    let dir = std::env::temp_dir().join(format!("langur_cli_sj_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    // Deterministic 1500 bp chromosome; GTF has ONLY flanking exons [101, 300] and [701, 900].
    // Cryptic exon [451, 550] is UNANNOTATED in the GTF and introduced solely via `--sj`!
    let mut seq = String::with_capacity(1500);
    let bases = ['A', 'C', 'G', 'T'];
    let mut x = 987654321u64;
    for _ in 0..1500 {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        seq.push(bases[((x >> 32) & 3) as usize]);
    }
    let fa = dir.join("g.fa");
    let gtf = dir.join("g.gtf");
    fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    fs::write(
        &gtf,
        "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_CRYPTIC\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t701\t900\t.\t+\t.\tgene_id \"G_CRYPTIC\"; transcript_id \"T1\";\n",
    )
    .unwrap();

    // Split the two cryptic exon junctions across a STAR SJ.out.tab + a regtools BED12 file
    // Intron 1: 1-based [301, 450] (donor=300, accep=451); Intron 2: 1-based [551, 700] (donor=550, accep=701)
    let sj_star = dir.join("c1.SJ.out.tab");
    fs::write(&sj_star, "chr1\t301\t450\t1\t1\t0\t10\t0\t35\n").unwrap();
    let sj_bed12 = dir.join("c2.bed");
    fs::write(
        &sj_bed12,
        "chr1\t530\t725\tJ2\t10\t+\t530\t725\t255,0,0\t2\t20,25\t0,170\n",
    )
    .unwrap();

    // 1. Invalid --sj-format must fail cleanly
    let bad = Command::new(langur_bin())
        .args(["index", "--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["--sj-format", "bogus", "-x"])
        .arg(dir.join("bad.lidx"))
        .output()
        .expect("run langur index bad sj-format");
    assert!(!bad.status.success());
    assert!(String::from_utf8_lossy(&bad.stderr).contains("--sj-format"));

    // 2. Build augmented index combining STAR + regtools BED12 via comma-separated --sj
    let idx_sj = dir.join("aug.lidx");
    let sj_arg = format!("{},{}", sj_star.display(), sj_bed12.display());
    let st = Command::new(langur_bin())
        .args(["index", "--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["--sj", &sj_arg, "--sj-min-reads", "5", "-k", "13", "-w", "5", "--no-decoys", "-x"])
        .arg(&idx_sj)
        .output()
        .expect("run langur index --sj");
    assert!(st.status.success(), "index --sj failed: {}", String::from_utf8_lossy(&st.stderr));
    let idx_err = String::from_utf8_lossy(&st.stderr);
    assert!(
        idx_err.contains("2 novel splice sites added from 2 unique junctions"),
        "expected --sj summary, got: {idx_err}"
    );

    // 3. Quantify 50% cryptic-inclusion reads (exon1->cryptic + cryptic->exon2) vs 50% skipping reads (exon1->exon2)
    // Stagger start offsets across 20 distinct overhangs (realistic RNA-seq position diversity).
    let q100 = "I".repeat(100);
    let mut fq_txt = String::new();
    for i in 0..20 {
        let ov = 25 + i * 2; // left overhang 25..63 bp, right overhang 75..37 bp
        let rv = 100 - ov;
        let inc_l = format!("{}{}", &seq[300 - ov..300], &seq[450..450 + rv]); // 300 -> 451
        let inc_r = format!("{}{}", &seq[550 - ov..550], &seq[700..700 + rv]); // 550 -> 701
        let exc = format!("{}{}", &seq[300 - ov..300], &seq[700..700 + rv]);   // 300 -> 701
        fq_txt.push_str(&format!("@il{i}\n{inc_l}\n+\n{q100}\n"));
        fq_txt.push_str(&format!("@ir{i}\n{inc_r}\n+\n{q100}\n"));
        fq_txt.push_str(&format!("@ex{i}\n{exc}\n+\n{q100}\n"));
    }
    let fq = dir.join("reads.fq");
    fs::write(&fq, &fq_txt).unwrap();

    let out_pref = dir.join("q_cryptic");
    let st_q = Command::new(langur_bin())
        .args(["quant", "-x"])
        .arg(&idx_sj)
        .arg(&fq)
        .args(["-o"])
        .arg(&out_pref)
        .output()
        .expect("run langur quant on --sj index");
    assert!(st_q.status.success(), "quant failed: {}", String::from_utf8_lossy(&st_q.stderr));

    // Verify the unannotated cryptic exon chr1:451-550 is quantified as a CE with Psi ~ 0.50!
    let mut psi_txt = String::new();
    MultiGzDecoder::new(fs::File::open(dir.join("q_cryptic.psi.gz")).unwrap())
        .read_to_string(&mut psi_txt)
        .unwrap();
    let cryptic_row = psi_txt
        .lines()
        .find(|l| l.contains("chr1:451-550") && l.contains("\tCE\t"))
        .unwrap_or_else(|| panic!("missing cryptic exon chr1:451-550 in psi.gz:\n{psi_txt}"));
    let cols: Vec<&str> = cryptic_row.split('\t').collect();
    let psi: f64 = cols[5].parse().unwrap();
    assert!(
        (psi - 0.50).abs() < 0.15,
        "expected cryptic exon Psi ~ 0.50, got {psi} (row: {cryptic_row})"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_flag_validation_and_conflict_rejection() {
    // quant invalid parameters & conflicts
    for args in [
        vec!["quant", "-x", "dummy.lidx", "r1.fq", "--score-min", "1.5"],
        vec!["quant", "-x", "dummy.lidx", "r1.fq", "--max-frag-len", "0"],
        vec!["quant", "-x", "dummy.lidx", "r1.fq", "--pas-min-score=-0.5"],
        vec!["quant", "-x", "dummy.lidx", "r1.fq", "--no-apa", "--pas", "sites.bed"],
        vec!["quant", "-x", "dummy.lidx", "r1.fq", "--no-apa", "--apa"],
        vec!["quant", "-x", "dummy.lidx", "r1.fq", "--no-biascorrect", "--biascorrect"],
        vec!["quant", "-x", "dummy.lidx", "--batch", "m.csv", "r1.fq"],
        vec!["quant", "-x", "dummy.lidx", "--batch", "m.csv", "--sam"],
        vec!["quant", "-x", "dummy.lidx", "--qc-out", "qc.tsv", "r1.fq"],
        vec!["index", "--fasta", "g.fa", "--gtf", "g.gtf", "--no-decoys", "--decoys", "d.fa"],
        vec!["delta", "-a", "a", "-b", "b", "--dge", "--dge-only"],
        vec!["delta", "-a", "a", "-b", "b", "--all", "--dge-only"],
        vec!["delta", "-a", "a", "-b", "b", "--dge-only", "--gene-summary"],
        vec!["quant", "-x", "dummy.lidx", "--stranded", "badmode", "r1.fq"],
        vec!["discover", "-x", "dummy.lidx", "--fasta", "g.fa", "--min-clip", "49", "r1.fq"],
        vec!["delta", "-a", "a", "-b", "b", "--apa", "--apa-only"],
        vec!["delta", "-a", "a", "-b", "b", "--all", "--apa-only"],
        vec!["delta", "-a", "a", "-b", "b", "--dge-only", "--apa-only"],
        vec!["discover", "-x", "dummy.lidx", "--fasta", "g.fa", "--min-frac", "1.0", "r1.fq"],
        vec!["discover", "-x", "dummy.lidx", "--fasta", "g.fa", "--min-frac=-0.1", "r1.fq"],
        vec!["run", "--samples", "missing.csv", "--formula", "~ cond"],
        vec!["run", "--samples", "m.csv", "--formula", "~ cond", "--no-apa", "--pas", "p.bed"],
    ] {
        let out = Command::new(langur_bin())
            .args(&args)
            .output()
            .expect("run langur invalid flags");
        assert!(
            !out.status.success(),
            "expected failure for args {args:?}, succeeded unexpectedly"
        );
    }
}

#[test]
fn test_delta_dge_coupled_and_dge_only_cli() {
    use flate2::read::MultiGzDecoder;
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::io::{Read, Write};

    let dir = std::env::temp_dir().join(format!(
        "langur_cli_dge_{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    // Generate 3 vs 3 paired .psi.gz + .gene.tpm.gz files with 40 genes:
    // G000..G003 strongly downregulated in A vs B + spliced CE shift on G000
    for s in 0..6usize {
        let is_a = s < 3;
        let tag = if is_a { format!("kd_{s}") } else { format!("ctrl_{s}") };
        let psi_path = dir.join(format!("{tag}.psi.gz"));
        let tpm_path = dir.join(format!("{tag}.gene.tpm.gz"));

        let mut psi_enc = GzEncoder::new(fs::File::create(&psi_path).unwrap(), Compression::fast());
        psi_enc
            .write_all(b"Gene\tNode\tCoord\tStrand\tType\tPsi\tCI_Width\tCI_Lo,Hi\tTotal_Reads\tComplexity\tEntropy\tInc_Paths\tExc_Paths\tEdges\tInf_Var\n")
            .unwrap();
        let mut tpm_enc = GzEncoder::new(fs::File::create(&tpm_path).unwrap(), Compression::fast());
        tpm_enc.write_all(b"Gene\tTpM\tRead_Counts\n").unwrap();

        for g in 0..40usize {
            let gname = format!("G{g:03}");
            let psi = if g == 0 {
                if is_a { 0.85 } else { 0.10 }
            } else {
                0.50 + ((s as f64) - 2.5) * 0.01
            };
            writeln!(
                psi_enc,
                "{gname}\t2\tchr1:{}-{}\t+\tCE\t{psi:.4}\t0.05\t0.00,1.00\t100\t0\t0.5\t1\t1\t1-2:50,2-3:50\t0.0001",
                100 + g * 1000,
                200 + g * 1000
            )
            .unwrap();

            let mult = if g < 4 {
                if is_a { 0.25 } else { 1.0 }
            } else {
                1.0 + ((s as f64) - 2.5) * 0.02
            };
            let tpm = 50.0 * mult;
            let cnt = 400.0 * mult;
            writeln!(tpm_enc, "{gname}\t{tpm:.4}\t{cnt:.2}").unwrap();
        }
        psi_enc.finish().unwrap();
        tpm_enc.finish().unwrap();
    }

    // 1. Coupled splicing + DGE + EB posterior + gene-summary (also verify `-o *.dge.diff.gz` never clobbers DGE!)
    let out_coupled = dir.join("coupled.dge.diff.gz");
    let st = Command::new(langur_bin())
        .args([
            "delta",
            "-a",
            "kd_",
            "-b",
            "ctrl_",
            "-d",
        ])
        .arg(&dir)
        .args(["--dge", "--eb-posterior", "--gene-summary", "-o"])
        .arg(&out_coupled)
        .output()
        .expect("run langur delta --dge");
    assert!(
        st.status.success(),
        "delta --dge failed: {}",
        String::from_utf8_lossy(&st.stderr)
    );
    assert!(dir.join("coupled.diff.gz").is_file(), "missing coupled.diff.gz");

    let mut dge_txt = String::new();
    MultiGzDecoder::new(fs::File::open(dir.join("coupled.dge.diff.gz")).unwrap())
        .read_to_string(&mut dge_txt)
        .unwrap();
    let dge_hdr = dge_txt.lines().next().unwrap();
    assert!(dge_hdr.contains("Post_Log2FC\tPost_SD\tLFSR\tSvalue\tProb_LFC"));
    let g0_dge = dge_txt.lines().find(|l| l.starts_with("G000\t")).unwrap();
    let g0_cols: Vec<&str> = g0_dge.split('\t').collect();
    let lfc: f64 = g0_cols[5].parse().unwrap();
    let fdr: f64 = g0_cols[12].parse().unwrap();
    assert!(lfc < -1.5 && fdr < 0.01, "G000 DGE row unexpected: {g0_dge}");

    let mut gene_txt = String::new();
    MultiGzDecoder::new(fs::File::open(dir.join("coupled.gene.diff.gz")).unwrap())
        .read_to_string(&mut gene_txt)
        .unwrap();
    let gene_hdr = gene_txt.lines().next().unwrap();
    assert!(
        gene_hdr.ends_with("Gene_BaseMean\tGene_Log2FC\tGene_DGE_Pvalue\tGene_DGE_FDR"),
        "missing coupled DGE columns in .gene.diff.gz header: {gene_hdr}"
    );
    let g0_gene = gene_txt.lines().find(|l| l.starts_with("G000\t")).unwrap();
    let gg_cols: Vec<&str> = g0_gene.split('\t').collect();
    let coupled_lfc: f64 = gg_cols[gg_cols.len() - 3].parse().unwrap();
    assert!((coupled_lfc - lfc).abs() < 1e-4, "coupled LFC mismatch: {g0_gene}");

    // 2. --dge-only mode in a directory with ONLY .gene.tpm.gz files
    let dir_only = dir.join("tpm_only");
    fs::create_dir_all(&dir_only).unwrap();
    for s in 0..6usize {
        let tag = if s < 3 { format!("kd_{s}") } else { format!("ctrl_{s}") };
        fs::copy(
            dir.join(format!("{tag}.gene.tpm.gz")),
            dir_only.join(format!("{tag}.gene.tpm.gz")),
        )
        .unwrap();
    }
    let out_only = dir.join("only");
    let st2 = Command::new(langur_bin())
        .args(["delta", "-a", "kd_", "-b", "ctrl_", "-d"])
        .arg(&dir_only)
        .args(["--dge-only", "-o"])
        .arg(&out_only)
        .output()
        .expect("run langur delta --dge-only");
    assert!(
        st2.status.success(),
        "delta --dge-only failed: {}",
        String::from_utf8_lossy(&st2.stderr)
    );
    assert!(dir.join("only.dge.diff.gz").is_file());
    assert!(!dir.join("only.diff.gz").exists());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_zero_star_discover_to_index_sj_to_quant_pipeline() {
    use flate2::read::MultiGzDecoder;
    use std::io::Read;

    let dir = std::env::temp_dir().join(format!(
        "langur_cli_discover_{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    // Deterministic 2000 bp chromosome with unannotated cryptic exon [651..=750]
    let mut seq = Vec::with_capacity(2000);
    let mut s: u64 = 0x1357_9BDF_2468_ACE0;
    const BASES: [u8; 4] = *b"ACGT";
    for _ in 0..2000 {
        s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
        seq.push(BASES[((s >> 33) & 3) as usize]);
    }
    // Canonical GT...AG introns [301..=650] and [751..=1200]
    seq[300..302].copy_from_slice(b"GT");
    seq[648..650].copy_from_slice(b"AG");
    seq[750..752].copy_from_slice(b"GT");
    seq[1198..1200].copy_from_slice(b"AG");
    let seq_str = String::from_utf8(seq).unwrap();

    let fa = dir.join("g.fa");
    fs::write(&fa, format!(">chr1\n{seq_str}\n")).unwrap();
    let gtf = dir.join("g.gtf");
    fs::write(
        &gtf,
        "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_CRYPT\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t1201\t1400\t.\t+\t.\tgene_id \"G_CRYPT\"; transcript_id \"T1\";\n",
    )
    .unwrap();

    // 1. Base annotation-only index
    let base_idx = dir.join("base.lidx");
    let st1 = Command::new(langur_bin())
        .args(["index", "--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["-k", "13", "-w", "5", "--no-decoys", "-x"])
        .arg(&base_idx)
        .output()
        .expect("run langur index base");
    assert!(st1.status.success(), "base index failed: {}", String::from_utf8_lossy(&st1.stderr));

    // 2. Simulate 2 replicate FASTQs (tested via --batch manifest!) with 50% cryptic exon inclusion
    let q100 = "I".repeat(100);
    let mut fq1_txt = String::new();
    let mut fq2_txt = String::new();
    for i in 0..16 {
        let ov = 28 + i * 2;
        let rv = 100 - ov;
        let inc_l = format!("{}{}", &seq_str[300 - ov..300], &seq_str[650..650 + rv]);
        let inc_r = format!("{}{}", &seq_str[750 - ov..750], &seq_str[1200..1200 + rv]);
        let exc = format!("{}{}", &seq_str[300 - ov..300], &seq_str[1200..1200 + rv]);
        let dst = if i % 2 == 0 { &mut fq1_txt } else { &mut fq2_txt };
        dst.push_str(&format!("@il{i}\n{inc_l}\n+\n{q100}\n"));
        dst.push_str(&format!("@ir{i}\n{inc_r}\n+\n{q100}\n"));
        dst.push_str(&format!("@ex{i}\n{exc}\n+\n{q100}\n"));
    }
    let fq1 = dir.join("rep1.fq");
    let fq2 = dir.join("rep2.fq");
    fs::write(&fq1, &fq1_txt).unwrap();
    fs::write(&fq2, &fq2_txt).unwrap();
    let manifest = dir.join("samples.csv");
    fs::write(&manifest, "sample,r1\nrep1,rep1.fq\nrep2,rep2.fq\n").unwrap();

    // 3. Run `langur discover --batch` (zero STAR, zero BAM!)
    let sj_out = dir.join("discovered.sj.tsv");
    let st2 = Command::new(langur_bin())
        .args(["discover", "-x"])
        .arg(&base_idx)
        .args(["--fasta"])
        .arg(&fa)
        .args(["--batch"])
        .arg(&manifest)
        .args(["--min-reads", "4", "-o"])
        .arg(&sj_out)
        .output()
        .expect("run langur discover");
    assert!(st2.status.success(), "discover failed: {}", String::from_utf8_lossy(&st2.stderr));
    let sj_txt = fs::read_to_string(&sj_out).unwrap();
    assert!(sj_txt.contains("chr1\t301\t650\t+\t"), "missing intron1 in sj.tsv:\n{sj_txt}");
    assert!(sj_txt.contains("chr1\t751\t1200\t+\t"), "missing intron2 in sj.tsv:\n{sj_txt}");

    // 4. Feed discovered.sj.tsv straight into `langur index --sj` and quantify!
    let aug_idx = dir.join("aug.lidx");
    let st3 = Command::new(langur_bin())
        .args(["index", "--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["--sj"])
        .arg(&sj_out)
        .args(["-k", "13", "-w", "5", "--no-decoys", "-x"])
        .arg(&aug_idx)
        .output()
        .expect("run langur index --sj");
    assert!(st3.status.success(), "index --sj failed: {}", String::from_utf8_lossy(&st3.stderr));

    let q_out = dir.join("quant_rep1");
    let st4 = Command::new(langur_bin())
        .args(["quant", "-x"])
        .arg(&aug_idx)
        .arg(&fq1)
        .args(["-o"])
        .arg(&q_out)
        .output()
        .expect("run langur quant");
    assert!(st4.status.success(), "quant failed: {}", String::from_utf8_lossy(&st4.stderr));

    let mut psi_txt = String::new();
    MultiGzDecoder::new(fs::File::open(dir.join("quant_rep1.psi.gz")).unwrap())
        .read_to_string(&mut psi_txt)
        .unwrap();
    let row = psi_txt
        .lines()
        .find(|l| l.contains("chr1:651-750") && l.contains("\tCE\t"))
        .unwrap_or_else(|| panic!("cryptic exon missing in psi.gz:\n{psi_txt}"));
    let psi: f64 = row.split('\t').nth(5).unwrap().parse().unwrap();
    assert!((psi - 0.50).abs() < 0.15, "unexpected cryptic exon Psi={psi}: {row}");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_quant_batch_cohort_qc_to_delta_out_prefix() {
    let dir = std::env::temp_dir().join(format!("langur_cli_qc_delta_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let mut seq = String::with_capacity(1400);
    let bases = ['A', 'C', 'G', 'T'];
    let mut x = 24681357u64;
    for _ in 0..1400 {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        seq.push(bases[((x >> 32) & 3) as usize]);
    }
    let fa = dir.join("g.fa");
    let gtf = dir.join("g.gtf");
    let idx = dir.join("g.lidx");
    fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    fs::write(
        &gtf,
        "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; gene_name \"GENE_ONE\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t501\t600\t.\t+\t.\tgene_id \"G1\"; gene_name \"GENE_ONE\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t801\t1000\t.\t+\t.\tgene_id \"G1\"; gene_name \"GENE_ONE\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; gene_name \"GENE_ONE\"; transcript_id \"T2\";\n\
         chr1\tt\texon\t801\t1000\t.\t+\t.\tgene_id \"G1\"; gene_name \"GENE_ONE\"; transcript_id \"T2\";\n",
    )
    .unwrap();

    let st_i = Command::new(langur_bin())
        .args(["index", "--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["-x"])
        .arg(&idx)
        .args(["-k", "13", "-w", "5", "--no-decoys"])
        .output()
        .expect("run langur index");
    assert!(st_i.status.success(), "index failed: {}", String::from_utf8_lossy(&st_i.stderr));

    let q100 = "I".repeat(100);
    let r_inc = format!("{}{}", &seq[250..300], &seq[500..550]);
    let r_exc = format!("{}{}", &seq[250..300], &seq[800..850]);
    let mut fq_a_txt = String::new();
    let mut fq_b_txt = String::new();
    for i in 0..12 {
        fq_a_txt.push_str(&format!("@a{i}\n{r_inc}\n+\n{q100}\n"));
        fq_b_txt.push_str(&format!("@b{i}\n{r_exc}\n+\n{q100}\n"));
    }
    let fq_a = dir.join("a.fq");
    let fq_b = dir.join("b.fq");
    fs::write(&fq_a, &fq_a_txt).unwrap();
    fs::write(&fq_b, &fq_b_txt).unwrap();

    let manifest = dir.join("batch.csv");
    fs::write(
        &manifest,
        format!(
            "sample,r1,out_prefix,condition\n\
             A1,{},{},trt\n\
             A2,{},{},trt\n\
             B1,{},{},ctrl\n\
             B2,{},{},ctrl\n",
            fq_a.display(),
            dir.join("out/a1").display(),
            fq_a.display(),
            dir.join("out/a2").display(),
            fq_b.display(),
            dir.join("out/b1").display(),
            fq_b.display(),
            dir.join("out/b2").display(),
        ),
    )
    .unwrap();

    let qc_custom = dir.join("qc/custom_cohort_qc.tsv");
    let st_q = Command::new(langur_bin())
        .args(["quant", "-x"])
        .arg(&idx)
        .args(["--batch"])
        .arg(&manifest)
        .args(["--qc-out"])
        .arg(&qc_custom)
        .output()
        .expect("run langur quant --batch --qc-out");
    assert!(st_q.status.success(), "quant --batch failed: {}", String::from_utf8_lossy(&st_q.stderr));
    assert!(qc_custom.is_file(), "expected custom cohort_qc.tsv");

    // Feed cohort_qc.tsv directly into `langur delta --design ... --file-col Out_Prefix --dge`!
    let st_d = Command::new(langur_bin())
        .args(["delta", "--design"])
        .arg(&qc_custom)
        .args(["--file-col", "Out_Prefix", "--formula", "~ condition", "--dge", "-s", "1", "-o"])
        .arg(dir.join("delta_from_qc"))
        .output()
        .expect("run langur delta from cohort_qc.tsv");
    assert!(
        st_d.status.success(),
        "delta from cohort_qc.tsv failed: {}",
        String::from_utf8_lossy(&st_d.stderr)
    );
    assert!(dir.join("delta_from_qc.diff.gz").is_file());
    assert!(dir.join("delta_from_qc.dge.diff.gz").is_file());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_annotate_manifest_update_determinism_and_clobber_guard() {
    use flate2::read::MultiGzDecoder;
    use std::io::Read;

    let dir = std::env::temp_dir().join(format!("langur_cli_annot_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    // Stop-free coding repeat sequence (Ala-Ala-Ala)
    let mut seq = "GCCGCTGCA".repeat(400).into_bytes();
    seq[150..153].copy_from_slice(b"ATG"); // E1 CDS start at 151
    seq[465..468].copy_from_slice(b"TAA"); // Cryptic exon 451..510 stop -> NMD_on_Inclusion
    seq[1599..1602].copy_from_slice(b"TAA"); // Native stop in E3 (1501..1800) at offset 99 (E1=150, E2=300, E3+99 -> 549 = 0 mod 3)

    let fa = dir.join("ref.fa");
    fs::write(&fa, format!(">chr1\n{}\n", String::from_utf8(seq).unwrap())).unwrap();

    let gtf = dir.join("ref.gtf");
    fs::write(
        &gtf,
        "chr1\tT\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; tag \"MANE_Select\";\n\
         chr1\tT\tCDS\t151\t300\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1\"; tag \"MANE_Select\";\n\
         chr1\tT\texon\t801\t1100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; tag \"MANE_Select\";\n\
         chr1\tT\tCDS\t801\t1100\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1\"; tag \"MANE_Select\";\n\
         chr1\tT\texon\t1501\t1800\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; tag \"MANE_Select\";\n\
         chr1\tT\tCDS\t1501\t1599\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1\"; tag \"MANE_Select\";\n",
    )
    .unwrap();

    let diff_p = dir.join("cohort.diff");
    fs::write(
        &diff_p,
        "Gene\tNode\tCoord\tStrand\tType\tPsi_A\tPsi_B\tDeltaPsi\tPvalue\tFDR\n\
         G1\t2\tchr1:451-510\t+\tCE\t0.85\t0.01\t0.84\t1e-8\t1e-7\n\
         G1\t3\tchr1:801-1100\t+\tCE\t0.50\t0.50\t0.00\t0.9\t0.9\n",
    )
    .unwrap();

    let manifest_p = dir.join("cohort.manifest.json");
    fs::write(
        &manifest_p,
        r#"{
  "schema_version": 1,
  "langur_version": "1.4.0",
  "design": {
    "mode": "two_group",
    "formula": null,
    "test_label": "A_vs_B",
    "is_omnibus": false,
    "n_samples": 2,
    "samples": []
  },
  "files": {
    "diff": "cohort.diff",
    "gene": null,
    "dge": null,
    "annotated": null,
    "qc": null,
    "apa": null
  },
  "modalities": {
    "splicing": true,
    "eb_posterior": false,
    "gene_summary": false,
    "dge": false,
    "annotated": false,
    "qc": false,
    "apa": false
  },
  "summary": {
    "events_tested": 2,
    "events_fdr_05": 1,
    "genes_tested_dge": 0,
    "genes_dge_fdr_05": 0,
    "genes_splicing_fdr_05": 0,
    "events_nmd_inc": 0,
    "events_nmd_exc": 0
  }
}
"#,
    )
    .unwrap();

    // 1. In-place overwrite of input diff must fail cleanly
    let bad = Command::new(langur_bin())
        .args(["annotate", "-g"])
        .arg(&gtf)
        .args(["-f"])
        .arg(&fa)
        .args(["-i"])
        .arg(&diff_p)
        .args(["-o"])
        .arg(&diff_p)
        .output()
        .expect("run langur annotate in-place");
    assert!(!bad.status.success(), "in-place overwrite must fail");

    // 2. Run via `-i cohort.manifest.json` at `-t 1` and `-t 4` and verify bit-identical output + atomic manifest update
    let out1 = dir.join("cohort.annotated.diff.gz");
    let out4 = dir.join("cohort_t4.annotated.diff.gz");
    let st1 = Command::new(langur_bin())
        .args(["-t", "1", "annotate", "-g"])
        .arg(&gtf)
        .args(["-f"])
        .arg(&fa)
        .args(["-i"])
        .arg(&manifest_p)
        .args(["-o"])
        .arg(&out1)
        .output()
        .expect("run langur annotate -t 1");
    assert!(st1.status.success(), "annotate -t 1 failed: {}", String::from_utf8_lossy(&st1.stderr));

    let st4 = Command::new(langur_bin())
        .args(["-t", "4", "annotate", "-g"])
        .arg(&gtf)
        .args(["-f"])
        .arg(&fa)
        .args(["-i"])
        .arg(&diff_p)
        .args(["-o"])
        .arg(&out4)
        .output()
        .expect("run langur annotate -t 4");
    assert!(st4.status.success(), "annotate -t 4 failed: {}", String::from_utf8_lossy(&st4.stderr));

    let mut txt1 = String::new();
    MultiGzDecoder::new(fs::File::open(&out1).unwrap())
        .read_to_string(&mut txt1)
        .unwrap();
    let mut txt4 = String::new();
    MultiGzDecoder::new(fs::File::open(&out4).unwrap())
        .read_to_string(&mut txt4)
        .unwrap();
    assert_eq!(txt1, txt4, "annotate output must be bit-identical between -t 1 and -t 4");
    assert!(txt1.contains("NMD_on_Inclusion"), "missing NMD_on_Inclusion:\n{txt1}");
    assert!(txt1.contains("In-frame_CDS"), "missing In-frame_CDS:\n{txt1}");

    // Manifest should be atomically updated with annotated filename, modality flag, and NMD counts
    let mtxt = fs::read_to_string(&manifest_p).unwrap();
    assert!(mtxt.contains("\"annotated\": \"cohort_t4.annotated.diff.gz\""));
    assert!(mtxt.contains("\"annotated\": true"));
    assert!(mtxt.contains("\"events_nmd_inc\": 1"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_delta_all_index_gene_names_manifest_and_marimo_report() {
    use flate2::read::MultiGzDecoder;
    use std::io::Read;

    let dir = std::env::temp_dir().join(format!("langur_cli_report_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    // Stop-free coding sequence for G1 (symbol = STMN2_SYN)
    let mut seq = "GCCGCTGCA".repeat(300).into_bytes();
    seq[150..153].copy_from_slice(b"ATG");
    seq[515..518].copy_from_slice(b"TAA"); // poison CE in 501..560
    seq[899..902].copy_from_slice(b"TAA"); // native stop in E3 801..1000
    let seq_str = String::from_utf8(seq).unwrap();

    let fa = dir.join("g.fa");
    let gtf = dir.join("g.gtf");
    let idx = dir.join("g.lidx");
    fs::write(&fa, format!(">chr1\n{seq_str}\n")).unwrap();
    fs::write(
        &gtf,
        "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"ENSG_SYN1\"; gene_name \"STMN2_SYN\"; transcript_id \"T1\"; tag \"MANE_Select\";\n\
         chr1\tt\tCDS\t151\t300\t.\t+\t0\tgene_id \"ENSG_SYN1\"; gene_name \"STMN2_SYN\"; transcript_id \"T1\"; tag \"MANE_Select\";\n\
         chr1\tt\texon\t501\t560\t.\t+\t.\tgene_id \"ENSG_SYN1\"; gene_name \"STMN2_SYN\"; transcript_id \"T2\";\n\
         chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"ENSG_SYN1\"; gene_name \"STMN2_SYN\"; transcript_id \"T2\";\n\
         chr1\tt\texon\t801\t1000\t.\t+\t.\tgene_id \"ENSG_SYN1\"; gene_name \"STMN2_SYN\"; transcript_id \"T2\";\n\
         chr1\tt\texon\t801\t1000\t.\t+\t.\tgene_id \"ENSG_SYN1\"; gene_name \"STMN2_SYN\"; transcript_id \"T1\"; tag \"MANE_Select\";\n\
         chr1\tt\tCDS\t801\t899\t.\t+\t0\tgene_id \"ENSG_SYN1\"; gene_name \"STMN2_SYN\"; transcript_id \"T1\"; tag \"MANE_Select\";\n",
    )
    .unwrap();

    let st_i = Command::new(langur_bin())
        .args(["index", "--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["-x"])
        .arg(&idx)
        .args(["-k", "13", "-w", "5", "--no-decoys"])
        .output()
        .expect("run langur index");
    assert!(st_i.status.success(), "index failed: {}", String::from_utf8_lossy(&st_i.stderr));

    let q100 = "I".repeat(100);
    let r_inc = format!("{}{}", &seq_str[250..300], &seq_str[500..550]);
    let r_exc = format!("{}{}", &seq_str[250..300], &seq_str[800..850]);
    let mut fq_a_txt = String::new();
    let mut fq_b_txt = String::new();
    for i in 0..16 {
        fq_a_txt.push_str(&format!("@a{i}\n{r_inc}\n+\n{q100}\n"));
        fq_b_txt.push_str(&format!("@b{i}\n{r_exc}\n+\n{q100}\n"));
    }
    let fq_a = dir.join("kd.fq");
    let fq_b = dir.join("ctrl.fq");
    fs::write(&fq_a, &fq_a_txt).unwrap();
    fs::write(&fq_b, &fq_b_txt).unwrap();

    let batch_csv = dir.join("samples.csv");
    fs::write(
        &batch_csv,
        format!(
            "sample,r1,out_prefix,condition\n\
             KD1,{},{},kd\n\
             KD2,{},{},kd\n\
             C1,{},{},ctrl\n\
             C2,{},{},ctrl\n",
            fq_a.display(),
            dir.join("q/kd1").display(),
            fq_a.display(),
            dir.join("q/kd2").display(),
            fq_b.display(),
            dir.join("q/c1").display(),
            fq_b.display(),
            dir.join("q/c2").display(),
        ),
    )
    .unwrap();

    let st_q = Command::new(langur_bin())
        .args(["quant", "-x"])
        .arg(&idx)
        .args(["--no-apa", "--batch"])
        .arg(&batch_csv)
        .output()
        .expect("run langur quant --batch");
    assert!(st_q.status.success(), "quant --batch failed: {}", String::from_utf8_lossy(&st_q.stderr));
    let cohort_qc = dir.join("cohort_qc.tsv");
    assert!(cohort_qc.is_file());

    // Run `langur delta --all -x g.lidx` using cohort_qc.tsv directly as --design (tests auto-QC link + Gene_Name + suffix clobber protection)
    let out_dir = dir.join("results");
    let st_d = Command::new(langur_bin())
        .args(["delta", "--design"])
        .arg(&cohort_qc)
        .args(["--file-col", "Out_Prefix", "--formula", "~ condition", "--all", "-x"])
        .arg(&idx)
        .args(["-s", "1", "--dge-min-count", "0", "-o"])
        .arg(out_dir.join("study.gene.diff.gz"))
        .output()
        .expect("run langur delta --all -x");
    assert!(st_d.status.success(), "delta --all failed: {}", String::from_utf8_lossy(&st_d.stderr));

    let manifest_path = out_dir.join("study.manifest.json");
    assert!(out_dir.join("study.diff.gz").is_file());
    assert!(out_dir.join("study.gene.diff.gz").is_file());
    assert!(out_dir.join("study.dge.diff.gz").is_file());
    assert!(manifest_path.is_file());

    // Verify Gene_Name resolved to "STMN2_SYN" in both .gene.diff.gz and .dge.diff.gz
    let mut gene_txt = String::new();
    MultiGzDecoder::new(fs::File::open(out_dir.join("study.gene.diff.gz")).unwrap())
        .read_to_string(&mut gene_txt)
        .unwrap();
    assert!(gene_txt.contains("ENSG_SYN1\tSTMN2_SYN\t"), "missing Gene_Name in .gene.diff.gz:\n{gene_txt}");

    let mut dge_txt = String::new();
    MultiGzDecoder::new(fs::File::open(out_dir.join("study.dge.diff.gz")).unwrap())
        .read_to_string(&mut dge_txt)
        .unwrap();
    assert!(dge_txt.contains("ENSG_SYN1\tSTMN2_SYN\t"), "missing Gene_Name in .dge.diff.gz:\n{dge_txt}");

    // Verify manifest links relative paths and auto-detected cohort_qc.tsv
    let m_before = fs::read_to_string(&manifest_path).unwrap();
    assert!(m_before.contains("\"schema_version\": 1"));
    assert!(m_before.contains("\"diff\": \"study.diff.gz\""));
    assert!(m_before.contains("\"qc\": \"../cohort_qc.tsv\""));
    assert!(m_before.contains("\"apa\": null"));

    // Run `langur annotate -i study.manifest.json` -> atomically updates manifest
    let annot_out = out_dir.join("study.annotated.diff.gz");
    let st_a = Command::new(langur_bin())
        .args(["annotate", "-g"])
        .arg(&gtf)
        .args(["-f"])
        .arg(&fa)
        .args(["-i"])
        .arg(&manifest_path)
        .args(["-o"])
        .arg(&annot_out)
        .output()
        .expect("run langur annotate via manifest");
    assert!(st_a.status.success(), "annotate failed: {}", String::from_utf8_lossy(&st_a.stderr));
    let m_after = fs::read_to_string(&manifest_path).unwrap();
    assert!(m_after.contains("\"annotated\": \"study.annotated.diff.gz\""));
    assert!(m_after.contains("\"annotated\": true"));

    // Generate Marimo report twice (PEP 723 + determinism check) and once with --no-pep723
    let rep1 = out_dir.join("report1.py");
    let rep2 = out_dir.join("report2.py");
    let rep_no_pep = out_dir.join("report_nopep.py");
    for (dst, extra) in [(&rep1, vec![]), (&rep2, vec![]), (&rep_no_pep, vec!["--no-pep723"])] {
        let mut cmd = Command::new(langur_bin());
        cmd.arg("report")
            .arg(&manifest_path)
            .args(["-o"])
            .arg(dst)
            .args(["--title", "Synthetic \"TDP-43\" Study"])
            .args(&extra);
        let st_r = cmd.output().expect("run langur report");
        assert!(st_r.status.success(), "report failed: {}", String::from_utf8_lossy(&st_r.stderr));
    }

    let r1_txt = fs::read_to_string(&rep1).unwrap();
    let r2_txt = fs::read_to_string(&rep2).unwrap();
    let rnp_txt = fs::read_to_string(&rep_no_pep).unwrap();
    assert_eq!(r1_txt, r2_txt, "langur report output must be bit-for-bit deterministic");
    assert!(r1_txt.starts_with("# /// script\n"), "missing PEP 723 block");
    assert!(!rnp_txt.starts_with("# /// script\n"), "--no-pep723 must omit PEP 723 block");
    assert!(r1_txt.contains("DEFAULT_MANIFEST_REL = \"study.manifest.json\""));
    assert!(r1_txt.contains("Poison_Exon_NMD_Down"));
    assert!(r1_txt.contains("Library Complexity (FFPE / PCR Jackpotting)"));
    assert!(r1_txt.contains("pcr_jackpot"));
    assert!(r1_txt.contains("apa_unviable"));

    // Validate generated Python syntax via `python3 -m py_compile` if python3 is present
    if let Ok(st_py) = Command::new("python3")
        .args(["-m", "py_compile"])
        .arg(&rep1)
        .arg(&rep_no_pep)
        .output()
    {
        assert!(
            st_py.status.success(),
            "generated Marimo report failed py_compile: {}",
            String::from_utf8_lossy(&st_py.stderr)
        );
    }

    // Verify single-pass template substitution prevents token injection when `--title` contains `__LANGUR_MANIFEST__`
    let rep_inj = out_dir.join("report_inj.py");
    let st_inj = Command::new(langur_bin())
        .arg("report")
        .arg(&manifest_path)
        .args(["-o"])
        .arg(&rep_inj)
        .args(["--title", "Study __LANGUR_MANIFEST__ Test"])
        .output()
        .expect("run langur report with template token in title");
    assert!(st_inj.status.success());
    let inj_txt = fs::read_to_string(&rep_inj).unwrap();
    assert!(inj_txt.contains("REPORT_TITLE = \"Study __LANGUR_MANIFEST__ Test\""));
    if let Ok(st_py) = Command::new("python3")
        .args(["-m", "py_compile"])
        .arg(&rep_inj)
        .output()
    {
        assert!(st_py.status.success(), "injected-title report failed py_compile");
    }

    // Verify `langur delta --dge-only` resolves bare relative `Out_Prefix` from `cohort_qc.tsv`
    // cleanly even when `.psi.gz` is absent (mode-aware resolution)
    let qc_rel = dir.join("rel_cohort_qc.tsv");
    let mut qc_rel_lines = Vec::new();
    let mut out_prefix_col = 0usize;
    for (i, line) in fs::read_to_string(&cohort_qc).unwrap().lines().enumerate() {
        if i == 0 {
            out_prefix_col = line
                .split('\t')
                .position(|h| h == "Out_Prefix")
                .expect("cohort_qc.tsv missing Out_Prefix header");
            qc_rel_lines.push(line.to_owned());
        } else {
            let mut cols: Vec<String> = line.split('\t').map(str::to_owned).collect();
            let abs_p = std::path::Path::new(&cols[out_prefix_col]);
            let fname = abs_p.file_name().unwrap().to_string_lossy();
            cols[out_prefix_col] = format!("q/{fname}");
            qc_rel_lines.push(cols.join("\t"));
        }
    }
    fs::write(&qc_rel, qc_rel_lines.join("\n") + "\n").unwrap();
    // Delete `.psi.gz` files to prove `--dge-only` resolves `.gene.tpm.gz` directly
    for s in ["kd1", "kd2", "c1", "c2"] {
        let _ = fs::remove_file(dir.join(format!("q/{s}.psi.gz")));
    }
    let st_dge_rel = Command::new(langur_bin())
        .args(["delta", "--design"])
        .arg(&qc_rel)
        .args([
            "--file-col",
            "Out_Prefix",
            "--formula",
            "~ condition",
            "--dge-only",
            "--dge-min-count",
            "0",
            "-o",
        ])
        .arg(out_dir.join("dge_rel"))
        .output()
        .expect("run delta --dge-only with relative Out_Prefix");
    assert!(
        st_dge_rel.status.success(),
        "delta --dge-only with relative Out_Prefix failed: {}",
        String::from_utf8_lossy(&st_dge_rel.stderr)
    );
    assert!(out_dir.join("dge_rel.dge.diff.gz").is_file());

    // Verify `langur index --sj-min-frac` rejects invalid bounds upfront even without `--sj`
    for bad in ["1.5", "1.0", "-0.1", "NaN"] {
        let st_bad = Command::new(langur_bin())
            .args(["index", "--fasta"])
            .arg(&fa)
            .args(["--gtf"])
            .arg(&gtf)
            .arg(format!("--sj-min-frac={bad}"))
            .args(["-x"])
            .arg(dir.join("bad_idx"))
            .output()
            .expect("run langur index with invalid --sj-min-frac");
        assert!(
            !st_bad.status.success(),
            "expected index --sj-min-frac={bad} to fail upfront"
        );
        let stderr = String::from_utf8_lossy(&st_bad.stderr);
        assert!(
            stderr.contains("--sj-min-frac"),
            "expected --sj-min-frac validation error for {bad}, got: {stderr}"
        );
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_end_to_end_apa_quant_delta_manifest_and_report() {
    use flate2::read::MultiGzDecoder;
    use std::io::Read;

    let dir = std::env::temp_dir().join(format!("langur_cli_apa_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    // Deterministic 5000 bp chromosome without accidental AAAAAA runs
    let mut seq = vec![b'C'; 5000];
    let bases = *b"ACGT";
    let mut x = 0x1357_9BDF_2468_ACE0_u64;
    for (i, b) in seq.iter_mut().enumerate() {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        let mut ch = bases[((x >> 32) & 3) as usize];
        if i % 3 == 0 && ch == b'A' {
            ch = b'G';
        }
        *b = ch;
    }
    let seq_str = String::from_utf8(seq).unwrap();
    let fa = dir.join("g.fa");
    let gtf = dir.join("g.gtf");
    let idx = dir.join("g.lidx");
    fs::write(&fa, format!(">chr1\n{seq_str}\n")).unwrap();
    fs::write(
        &gtf,
        "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; gene_name \"APA_ONE\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t601\t1100\t.\t+\t.\tgene_id \"G1\"; gene_name \"APA_ONE\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; gene_name \"APA_ONE\"; transcript_id \"T2\";\n\
         chr1\tt\texon\t601\t2100\t.\t+\t.\tgene_id \"G1\"; gene_name \"APA_ONE\"; transcript_id \"T2\";\n",
    )
    .unwrap();

    let st_i = Command::new(langur_bin())
        .args(["index", "--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["-x"])
        .arg(&idx)
        .args(["-k", "13", "-w", "5", "--no-decoys"])
        .output()
        .expect("run langur index");
    assert!(st_i.status.success(), "index failed: {}", String::from_utf8_lossy(&st_i.stderr));

    // Group A (trt): distal 3'-UTR reads across 601..2100 -> high Psi_Distal (~1.0)
    // Group B (ctrl): proximal 3'-UTR reads across 601..1100 -> low Psi_Distal (~0.0)
    let q80 = "I".repeat(80);
    let mut fq_a = String::new();
    let mut fq_b = String::new();
    let mut rid = 0usize;
    for s in (600..=1980).step_by(15) {
        fq_a.push_str(&format!("@a{rid}\n{}\n+\n{q80}\n", &seq_str[s..s + 80]));
        rid += 1;
    }
    for s in (600..=1010).step_by(4) {
        fq_b.push_str(&format!("@b{rid}\n{}\n+\n{q80}\n", &seq_str[s..s + 80]));
        rid += 1;
    }
    let pa = dir.join("a.fq");
    let pb = dir.join("b.fq");
    fs::write(&pa, fq_a).unwrap();
    fs::write(&pb, fq_b).unwrap();

    let batch = dir.join("batch.csv");
    fs::write(
        &batch,
        format!(
            "sample,r1,out_prefix,condition\n\
             A1,{},{},trt\n\
             A2,{},{},trt\n\
             B1,{},{},ctrl\n\
             B2,{},{},ctrl\n",
            pa.display(),
            dir.join("q/a1").display(),
            pa.display(),
            dir.join("q/a2").display(),
            pb.display(),
            dir.join("q/b1").display(),
            pb.display(),
            dir.join("q/b2").display(),
        ),
    )
    .unwrap();

    let st_q = Command::new(langur_bin())
        .args(["quant", "-x"])
        .arg(&idx)
        .args(["--batch"])
        .arg(&batch)
        .arg("--apa")
        .output()
        .expect("run langur quant --batch --apa");
    assert!(st_q.status.success(), "quant --apa failed: {}", String::from_utf8_lossy(&st_q.stderr));
    assert!(dir.join("q/a1.apa.gz").is_file());
    assert!(dir.join("q/b2.apa.gz").is_file());

    let cohort_qc = dir.join("cohort_qc.tsv");
    assert!(cohort_qc.is_file());

    // 1. `langur delta --all` auto-detects sibling `.apa.gz` files!
    let out_all = dir.join("res/all_run");
    let st_all = Command::new(langur_bin())
        .args(["delta", "--design"])
        .arg(&cohort_qc)
        .args(["--file-col", "Out_Prefix", "--formula", "~ condition", "--all", "-s", "1", "-o"])
        .arg(&out_all)
        .output()
        .expect("run langur delta --all with APA");
    assert!(st_all.status.success(), "delta --all failed: {}", String::from_utf8_lossy(&st_all.stderr));
    let apa_diff = dir.join("res/all_run.apa.diff.gz");
    let manifest_p = dir.join("res/all_run.manifest.json");
    assert!(apa_diff.is_file(), "expected all_run.apa.diff.gz");
    assert!(manifest_p.is_file(), "expected all_run.manifest.json");

    let mut apa_txt = String::new();
    MultiGzDecoder::new(fs::File::open(&apa_diff).unwrap())
        .read_to_string(&mut apa_txt)
        .unwrap();
    assert!(apa_txt.contains("APA_ONE\tchr1:601-2100\t+\t2\t1100\t2100\t1000"), "unexpected apa.diff.gz:\n{apa_txt}");
    assert!(apa_txt.contains("Post_DeltaPsi_Distal"), "missing EB column in apa.diff.gz");

    let man_txt = fs::read_to_string(&manifest_p).unwrap();
    assert!(man_txt.contains("\"apa\": true"), "manifest missing modalities.apa=true:\n{man_txt}");
    assert!(man_txt.contains("all_run.apa.diff.gz"), "manifest missing files.apa:\n{man_txt}");

    // 2. `langur delta --apa-only` works directly from cohort_qc.tsv
    let out_only = dir.join("res/apa_only");
    let st_only = Command::new(langur_bin())
        .args(["delta", "--design"])
        .arg(&cohort_qc)
        .args(["--file-col", "Out_Prefix", "--formula", "~ condition", "--apa-only", "-s", "1", "-o"])
        .arg(&out_only)
        .output()
        .expect("run langur delta --apa-only");
    assert!(st_only.status.success(), "delta --apa-only failed: {}", String::from_utf8_lossy(&st_only.stderr));
    assert!(dir.join("res/apa_only.apa.diff.gz").is_file());
    assert!(!dir.join("res/apa_only.diff.gz").is_file());

    // 3. `langur report` generates a valid Marimo notebook with APA explorer
    let rep = dir.join("res/report_apa.py");
    let st_rep = Command::new(langur_bin())
        .arg("report")
        .arg(&manifest_p)
        .args(["-o"])
        .arg(&rep)
        .output()
        .expect("run langur report");
    assert!(st_rep.status.success(), "report failed: {}", String::from_utf8_lossy(&st_rep.stderr));
    let rep_txt = fs::read_to_string(&rep).unwrap();
    assert!(rep_txt.contains("Alternative Polyadenylation"));
    assert!(rep_txt.contains("langur_filtered_apa.csv"));
    if let Ok(st_py) = Command::new("python3")
        .args(["-m", "py_compile"])
        .arg(&rep)
        .output()
    {
        assert!(
            st_py.status.success(),
            "generated APA Marimo report failed py_compile: {}",
            String::from_utf8_lossy(&st_py.stderr)
        );
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_discover_min_samples_and_pas_out_quant_roundtrip() {
    use flate2::read::MultiGzDecoder;
    use std::io::Read;

    let dir = std::env::temp_dir().join(format!("langur_cli_disc_pas_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    // Deterministic 4 kb genome with a single-transcript gene (1 exon + long 3' UTR)
    let mut seq = vec![b'C'; 4000];
    let bases = *b"ACGT";
    let mut x = 0x5555_9999_1234_ABCD_u64;
    for b in &mut seq {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        *b = bases[((x >> 32) & 3) as usize];
    }
    // Cryptic exon at 401..460 (intron 301..400 -> GT..AG)
    seq[300..302].copy_from_slice(b"GT");
    seq[398..400].copy_from_slice(b"AG");
    // Unannotated proximal PAS inside 3' UTR (601..2600) at 1-based 1300
    seq[1260..1295].copy_from_slice(b"CGTCGTCGTCGTCGTCGTCGTCGTCGTCGTCGTCG");
    seq[1275..1281].copy_from_slice(b"AATAAA");
    seq[1300..1320].copy_from_slice(b"CGTCGTCGTCGTCGTCGTCG");
    let seq_s = String::from_utf8(seq).unwrap();

    let fa = dir.join("g.fa");
    let gtf = dir.join("g.gtf");
    let idx = dir.join("g.lidx");
    fs::write(&fa, format!(">chr1\n{seq_s}\n")).unwrap();
    fs::write(
        &gtf,
        "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; gene_name \"DISC_APA\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t601\t2600\t.\t+\t.\tgene_id \"G1\"; gene_name \"DISC_APA\"; transcript_id \"T1\";\n",
    )
    .unwrap();

    let st_idx = Command::new(langur_bin())
        .args(["index", "--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["-x"])
        .arg(&idx)
        .args(["-k", "13", "-w", "5", "--no-decoys"])
        .output()
        .expect("run langur index");
    assert!(st_idx.status.success(), "index failed: {}", String::from_utf8_lossy(&st_idx.stderr));

    let q100 = "I".repeat(100);
    let polya = "A".repeat(20);
    let r_sj = format!("{}{}", &seq_s[240..300], &seq_s[400..440]);
    let r_pas = format!("{}{}", &seq_s[1220..1300], polya);
    let r_body = &seq_s[700..800];
    let mut fq1 = String::new();
    let mut fq2 = String::new();
    for i in 0..4 {
        fq1.push_str(&format!("@sj1_{i}\n{r_sj}\n+\n{q100}\n"));
        fq1.push_str(&format!("@pa1_{i}\n{r_pas}\n+\n{q100}\n"));
        fq2.push_str(&format!("@pa2_{i}\n{r_pas}\n+\n{q100}\n"));
    }
    for i in 0..20 {
        fq1.push_str(&format!("@bd1_{i}\n{r_body}\n+\n{q100}\n"));
        fq2.push_str(&format!("@bd2_{i}\n{r_body}\n+\n{q100}\n"));
    }
    let s1 = dir.join("s1.fq");
    let s2 = dir.join("s2.fq");
    fs::write(&s1, &fq1).unwrap();
    fs::write(&s2, &fq2).unwrap();
    let manifest = dir.join("batch.tsv");
    fs::write(&manifest, format!("{}\n{}\n", s1.display(), s2.display())).unwrap();

    // Run `langur discover --batch --min-samples 2 --pas-out`
    // - Cryptic SJ is only in s1 -> filtered out by --min-samples 2
    // - De novo PAS at 1300 is in BOTH s1 and s2 -> emitted to discovered.pas.bed!
    let sj_out = dir.join("disc.sj.tsv");
    let pas_out = dir.join("disc.pas.bed");
    let st_d = Command::new(langur_bin())
        .args(["discover", "-x"])
        .arg(&idx)
        .args(["--fasta"])
        .arg(&fa)
        .args(["--batch"])
        .arg(&manifest)
        .args(["--stranded", "fr", "--min-reads", "3", "--min-samples", "2", "-o"])
        .arg(&sj_out)
        .args(["--pas-out"])
        .arg(&pas_out)
        .output()
        .expect("run langur discover --min-samples --pas-out");
    assert!(st_d.status.success(), "discover failed: {}", String::from_utf8_lossy(&st_d.stderr));
    let sj_txt = fs::read_to_string(&sj_out).unwrap();
    assert_eq!(sj_txt.lines().count(), 1, "1-sample SJ should be filtered by --min-samples 2:\n{sj_txt}");
    let pas_txt = fs::read_to_string(&pas_out).unwrap();
    assert!(pas_txt.contains("chr1:1300:+") && pas_txt.contains("\t2\tAATAAA"), "unexpected pas.bed:\n{pas_txt}");

    // Feed discovered.pas.bed directly into `langur quant --pas`!
    let q_out = dir.join("q1");
    let st_q = Command::new(langur_bin())
        .args(["quant", "-x"])
        .arg(&idx)
        .args(["--stranded", "fr", "--pas"])
        .arg(&pas_out)
        .args(["-o"])
        .arg(&q_out)
        .arg(&s1)
        .output()
        .expect("run langur quant --pas discovered.pas.bed");
    assert!(st_q.status.success(), "quant --pas failed: {}", String::from_utf8_lossy(&st_q.stderr));
    let mut apa_txt = String::new();
    MultiGzDecoder::new(fs::File::open(dir.join("q1.apa.gz")).unwrap())
        .read_to_string(&mut apa_txt)
        .unwrap();
    assert!(
        apa_txt.contains("DISC_APA\tchr1:601-2600\t+\t2\t1300\t2600\t1300"),
        "quant --pas did not ingest discovered proximal PAS 1300:\n{apa_txt}"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_layer1_auto_wiring_no_out_prefix_defaults_and_compat_aliases() {
    use flate2::read::MultiGzDecoder;
    use std::io::Read;

    let dir = std::env::temp_dir().join(format!("langur_cli_layer1_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let mut seq = String::with_capacity(2000);
    let bases = ['A', 'C', 'G', 'T'];
    let mut x = 0x55AA_1234_9876_CAFEu64;
    for _ in 0..2000 {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        seq.push(bases[((x >> 32) & 3) as usize]);
    }
    let fa = dir.join("g.fa");
    let gtf = dir.join("g.gtf");
    let idx = dir.join("g.lidx");
    fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    fs::write(
        &gtf,
        "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; gene_name \"DEMO1\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t501\t600\t.\t+\t.\tgene_id \"G1\"; gene_name \"DEMO1\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t801\t1400\t.\t+\t.\tgene_id \"G1\"; gene_name \"DEMO1\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; gene_name \"DEMO1\"; transcript_id \"T2\";\n\
         chr1\tt\texon\t801\t1100\t.\t+\t.\tgene_id \"G1\"; gene_name \"DEMO1\"; transcript_id \"T2\";\n",
    )
    .unwrap();

    let st_i = Command::new(langur_bin())
        .args(["index", "--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["-x"])
        .arg(&idx)
        .args(["-k", "13", "-w", "5", "--no-decoys"])
        .output()
        .expect("run langur index");
    assert!(st_i.status.success(), "index failed: {}", String::from_utf8_lossy(&st_i.stderr));

    let q100 = "I".repeat(100);
    let r_inc = format!("{}{}", &seq[250..300], &seq[500..550]);
    let r_exc = format!("{}{}", &seq[250..300], &seq[800..850]);
    let mut fq_a_txt = String::new();
    let mut fq_b_txt = String::new();
    for i in 0..20 {
        fq_a_txt.push_str(&format!("@a{i}\n{r_inc}\n+\n{q100}\n"));
        fq_b_txt.push_str(&format!("@b{i}\n{r_exc}\n+\n{q100}\n"));
    }
    let fq_a = dir.join("a.fq");
    let fq_b = dir.join("b.fq");
    fs::write(&fq_a, &fq_a_txt).unwrap();
    fs::write(&fq_b, &fq_b_txt).unwrap();

    // 1. Minimal 3-column manifest WITHOUT out_prefix (`sample,r1,condition`) + `-o <quant_dir>`
    let samples_csv = dir.join("samples.csv");
    fs::write(
        &samples_csv,
        "sample,r1,condition\n\
         KD1,a.fq,kd\n\
         KD2,a.fq,kd\n\
         C1,b.fq,ctrl\n\
         C2,b.fq,ctrl\n",
    )
    .unwrap();
    let quant_dir = dir.join("qout");
    let st_q = Command::new(langur_bin())
        .args(["quant", "-x"])
        .arg(&idx)
        .args(["--batch"])
        .arg(&samples_csv)
        .args(["-o"])
        .arg(&quant_dir)
        .output()
        .expect("run langur quant --batch without out_prefix");
    assert!(st_q.status.success(), "quant --batch failed: {}", String::from_utf8_lossy(&st_q.stderr));

    // Verify smart defaults: .psi.gz AND .apa.gz emitted by default, and cohort_qc.tsv placed in quant_dir!
    for s in ["KD1", "KD2", "C1", "C2"] {
        assert!(quant_dir.join(format!("{s}.psi.gz")).is_file(), "missing {s}.psi.gz");
        assert!(quant_dir.join(format!("{s}.apa.gz")).is_file(), "APA should be ON by default for {s}");
    }
    let qc_path = quant_dir.join("cohort_qc.tsv");
    assert!(qc_path.is_file(), "cohort_qc.tsv should be placed in -o dir");

    // 2. `langur delta --design cohort_qc.tsv --formula '~ condition' --all` WITHOUT `--file-col` or `--qc`!
    let delta_out = dir.join("delta_auto/res");
    let st_d = Command::new(langur_bin())
        .args(["delta", "--design"])
        .arg(&qc_path)
        .args(["--formula", "~ condition", "--all", "-x"])
        .arg(&idx)
        .args(["-s", "1", "--dge-min-count", "0", "-o"])
        .arg(&delta_out)
        .output()
        .expect("run langur delta auto-wired");
    assert!(st_d.status.success(), "delta auto-wired failed: {}", String::from_utf8_lossy(&st_d.stderr));
    let manifest_txt = fs::read_to_string(dir.join("delta_auto/res.manifest.json")).unwrap();
    assert!(manifest_txt.contains("\"qc\": \"../qout/cohort_qc.tsv\""), "QC not auto-linked:\n{manifest_txt}");
    assert!(manifest_txt.contains("\"apa\": \"res.apa.diff.gz\""), "APA not auto-enabled by --all:\n{manifest_txt}");

    let mut gene_txt = String::new();
    MultiGzDecoder::new(fs::File::open(dir.join("delta_auto/res.gene.diff.gz")).unwrap())
        .read_to_string(&mut gene_txt)
        .unwrap();
    assert!(
        gene_txt.contains("G1\tDEMO1\t"),
        "missing G1/DEMO1 in auto-wired gene.diff.gz:\n{gene_txt}\nquant stderr:\n{}\ndelta stderr:\n{}",
        String::from_utf8_lossy(&st_q.stderr),
        String::from_utf8_lossy(&st_d.stderr)
    );

    // 3. Hidden compatibility aliases (`--biascorrect`, `--apa`, `--stranded-reverse`) still accepted
    let compat_out = dir.join("compat_s1");
    let st_c = Command::new(langur_bin())
        .args(["quant", "-x"])
        .arg(&idx)
        .args(["--biascorrect", "--apa", "--stranded-reverse", "-o"])
        .arg(&compat_out)
        .arg(&fq_a)
        .output()
        .expect("run langur quant with hidden compat aliases");
    assert!(st_c.status.success(), "compat aliases failed: {}", String::from_utf8_lossy(&st_c.stderr));
    assert!(dir.join("compat_s1.apa.gz").is_file());

    // 4. Opt-out `--no-apa --no-biascorrect` suppresses .apa.gz
    let optout = dir.join("optout_s1");
    let st_o = Command::new(langur_bin())
        .args(["quant", "-x"])
        .arg(&idx)
        .args(["--no-apa", "--no-biascorrect", "-o"])
        .arg(&optout)
        .arg(&fq_a)
        .output()
        .expect("run langur quant --no-apa --no-biascorrect");
    assert!(st_o.status.success(), "opt-out failed: {}", String::from_utf8_lossy(&st_o.stderr));
    assert!(!dir.join("optout_s1.apa.gz").exists(), "--no-apa must not emit .apa.gz");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_langur_run_end_to_end_with_discover() {
    use flate2::read::MultiGzDecoder;
    use std::io::Read;

    let dir = std::env::temp_dir().join(format!("langur_cli_run_e2e_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    // Synthetic 2000 bp genome with canonical GT..AG splice motifs around a cryptic exon chr1:451-550
    let mut seq = Vec::with_capacity(2000);
    let bases = *b"ACGT";
    let mut x = 0xCAFE_BABE_9988_7766u64;
    for _ in 0..2000 {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        seq.push(bases[((x >> 32) & 3) as usize]);
    }
    // Exon1 101..300, Cryptic 451..550, Exon2 801..1200
    seq[300..302].copy_from_slice(b"GT");
    seq[448..450].copy_from_slice(b"AG");
    seq[550..552].copy_from_slice(b"GT");
    seq[798..800].copy_from_slice(b"AG");
    // CDS start/stop in Exon1..Exon2 so `annotate` classifies coding consequence
    seq[150..153].copy_from_slice(b"ATG");
    seq[1050..1053].copy_from_slice(b"TAA");
    let seq_str = String::from_utf8(seq).unwrap();

    let fa = dir.join("g.fa");
    let gtf = dir.join("g.gtf");
    fs::write(&fa, format!(">chr1\n{seq_str}\n")).unwrap();
    fs::write(
        &gtf,
        "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"ENSG_CRYPT\"; gene_name \"UNC13A_SYN\"; transcript_id \"T1\";\n\
         chr1\tt\tCDS\t151\t300\t.\t+\t0\tgene_id \"ENSG_CRYPT\"; gene_name \"UNC13A_SYN\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t801\t1200\t.\t+\t.\tgene_id \"ENSG_CRYPT\"; gene_name \"UNC13A_SYN\"; transcript_id \"T1\";\n\
         chr1\tt\tCDS\t801\t1053\t.\t+\t0\tgene_id \"ENSG_CRYPT\"; gene_name \"UNC13A_SYN\"; transcript_id \"T1\";\n",
    )
    .unwrap();

    // Build reads: KD has cryptic exon 451..550 inclusion + annotated junction; Ctrl has annotated junction only
    let q100 = "I".repeat(100);
    let r_anno = format!("{}{}", &seq_str[250..300], &seq_str[800..850]);
    let r_cryp1 = format!("{}{}", &seq_str[250..300], &seq_str[450..500]);
    let r_cryp2 = format!("{}{}", &seq_str[500..550], &seq_str[800..850]);
    let mut kd_txt = String::new();
    let mut ctrl_txt = String::new();
    for i in 0..12 {
        kd_txt.push_str(&format!("@ka{i}\n{r_anno}\n+\n{q100}\n"));
        kd_txt.push_str(&format!("@kc1_{i}\n{r_cryp1}\n+\n{q100}\n"));
        kd_txt.push_str(&format!("@kc2_{i}\n{r_cryp2}\n+\n{q100}\n"));
        ctrl_txt.push_str(&format!("@ca{i}\n{r_anno}\n+\n{q100}\n"));
        ctrl_txt.push_str(&format!("@cb{i}\n{r_anno}\n+\n{q100}\n"));
    }
    let kd1 = dir.join("kd1.fq");
    let kd2 = dir.join("kd2.fq");
    let ctrl1 = dir.join("ctrl1.fq");
    let ctrl2 = dir.join("ctrl2.fq");
    fs::write(&kd1, &kd_txt).unwrap();
    fs::write(&kd2, &kd_txt).unwrap();
    fs::write(&ctrl1, &ctrl_txt).unwrap();
    fs::write(&ctrl2, &ctrl_txt).unwrap();

    // Simple 3-column sample sheet without out_prefix
    let samples_csv = dir.join("samples.csv");
    fs::write(
        &samples_csv,
        "sample,r1,condition\n\
         KD1,kd1.fq,kd\n\
         KD2,kd2.fq,kd\n\
         CTRL1,ctrl1.fq,ctrl\n\
         CTRL2,ctrl2.fq,ctrl\n",
    )
    .unwrap();

    let run_dir = dir.join("pipeline_out");
    let st = Command::new(langur_bin())
        .args(["run", "--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["--no-decoys", "--samples"])
        .arg(&samples_csv)
        .args([
            "--formula",
            "~ condition",
            "--discover",
            "--discover-min-reads",
            "3",
            "--discover-min-samples",
            "2",
            "--stranded",
            "fr",
            "-o",
        ])
        .arg(&run_dir)
        .output()
        .expect("run langur run end-to-end");
    assert!(
        st.status.success(),
        "langur run failed:\n{}",
        String::from_utf8_lossy(&st.stderr)
    );

    // Verify all 6 stages produced their artifacts
    assert!(run_dir.join("index/langur.lidx").is_file());
    assert!(run_dir.join("discover/discovered.sj.tsv").is_file());
    assert!(run_dir.join("discover/discovered.pas.bed").is_file());
    assert!(run_dir.join("index/langur_aug.lidx").is_file(), "augmented index should be built");
    assert!(run_dir.join("quant/cohort_qc.tsv").is_file());
    assert!(run_dir.join("delta/langur.diff.gz").is_file());
    assert!(run_dir.join("delta/langur.gene.diff.gz").is_file());
    assert!(run_dir.join("delta/langur.dge.diff.gz").is_file());
    assert!(run_dir.join("delta/langur.apa.diff.gz").is_file());
    assert!(run_dir.join("delta/langur.annotated.diff.gz").is_file());
    assert!(run_dir.join("delta/langur.manifest.json").is_file());
    assert!(run_dir.join("langur_report.py").is_file());

    // Confirm the discovered cryptic exon chr1:451-550 made it all the way into delta/langur.diff.gz!
    let mut diff_txt = String::new();
    MultiGzDecoder::new(fs::File::open(run_dir.join("delta/langur.diff.gz")).unwrap())
        .read_to_string(&mut diff_txt)
        .unwrap();
    assert!(
        diff_txt.contains("chr1:451-550") && diff_txt.contains("\tCE\t"),
        "cryptic exon chr1:451-550 missing from langur run delta output:\n{diff_txt}"
    );

    let manifest_txt = fs::read_to_string(run_dir.join("delta/langur.manifest.json")).unwrap();
    assert!(
        manifest_txt.contains("\"annotated\": \"langur.annotated.diff.gz\""),
        "manifest should include annotated diff:\n{manifest_txt}"
    );
    let report_txt = fs::read_to_string(run_dir.join("langur_report.py")).unwrap();
    assert!(report_txt.contains("delta/langur.manifest.json"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_no_adapter_rescue_opt_out_quant_discover_run() {
    use flate2::read::MultiGzDecoder;
    use std::io::Read;

    let dir = std::env::temp_dir().join(format!(
        "langur_cli_adapter_rescue_opt_out_{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let seq: String = {
        const BASES: [u8; 4] = *b"ACGT";
        let mut st: u64 = 0xAD4B_7331_CAFE_BABE;
        (0..2000)
            .map(|_| {
                st ^= st << 13;
                st ^= st >> 7;
                st ^= st << 17;
                BASES[(st as usize) & 3] as char
            })
            .collect()
    };
    let fa = dir.join("g.fa");
    let gtf = dir.join("g.gtf");
    fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    fs::write(
        &gtf,
        "\
chr1\ttest\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";
chr1\ttest\texon\t601\t800\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";
",
    )
    .unwrap();

    let idx_prefix = dir.join("g");
    let st_idx = Command::new(langur_bin())
        .args(["index", "--fasta"])
        .arg(&fa)
        .arg("--gtf")
        .arg(&gtf)
        .arg("-x")
        .arg(&idx_prefix)
        .args(["-k", "13", "-w", "5", "--no-decoys"])
        .output()
        .expect("run langur index");
    assert!(
        st_idx.status.success(),
        "index failed:\n{}",
        String::from_utf8_lossy(&st_idx.stderr)
    );
    let idx = dir.join("g.lidx");

    // 150 bp reads: 65 bp E1 + 85 bp TruSeq 3' adapter
    let truseq_85 =
        "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTGAAAAAAAAAAAAAAAAAAAAA";
    let fq = dir.join("truseq.fq");
    let mut fq_txt = String::new();
    let e1_core = &seq[120..185];
    for i in 0..20 {
        fq_txt.push_str(&format!(
            "@r{i}\n{e1_core}{truseq_85}\n+\n{}\n",
            "I".repeat(150)
        ));
    }
    fs::write(&fq, fq_txt).unwrap();

    // Default `langur quant` (adapter rescue ON): rescues all 20 reads!
    let out_on = dir.join("q_on");
    let st_on = Command::new(langur_bin())
        .args(["quant", "-x"])
        .arg(&idx)
        .arg(&fq)
        .args(["--stranded", "fr", "-o"])
        .arg(&out_on)
        .output()
        .expect("run langur quant default");
    assert!(
        st_on.status.success(),
        "quant default failed:\n{}",
        String::from_utf8_lossy(&st_on.stderr)
    );
    let mut map_on = String::new();
    MultiGzDecoder::new(fs::File::open(dir.join("q_on.map.gz")).unwrap())
        .read_to_string(&mut map_on)
        .unwrap();
    assert!(
        map_on.contains("Mapped_Reads\t20\n"),
        "default quant should rescue all 20 TruSeq reads:\n{map_on}"
    );
    assert!(map_on.contains("Adapter_Rescued_Reads\t20\n"));
    assert!(map_on.contains("Adapter_Pct\t100.00%\n"));

    // Opt-out `langur quant --no-adapter-rescue`: drops all 20 reads!
    let out_off = dir.join("q_off");
    let st_off = Command::new(langur_bin())
        .args(["quant", "-x"])
        .arg(&idx)
        .arg(&fq)
        .args(["--stranded", "fr", "--no-adapter-rescue", "-o"])
        .arg(&out_off)
        .output()
        .expect("run langur quant --no-adapter-rescue");
    assert!(
        st_off.status.success(),
        "quant --no-adapter-rescue failed:\n{}",
        String::from_utf8_lossy(&st_off.stderr)
    );
    let mut map_off = String::new();
    MultiGzDecoder::new(fs::File::open(dir.join("q_off.map.gz")).unwrap())
        .read_to_string(&mut map_off)
        .unwrap();
    assert!(
        map_off.contains("Mapped_Reads\t0\n"),
        "--no-adapter-rescue should disable rescue:\n{map_off}"
    );
    assert!(map_off.contains("Adapter_Pct\tNA\n"));
    assert!(map_off.contains("Adapter_Rescued_Reads\t0\n"));

    // Verify `--no-adapter-rescue` is wired on `discover` and `run` as well
    for sub in ["quant", "discover", "run"] {
        let help = Command::new(langur_bin())
            .args([sub, "--help"])
            .output()
            .expect("run --help");
        assert!(help.status.success());
        let txt = String::from_utf8_lossy(&help.stdout);
        assert!(
            txt.contains("--no-adapter-rescue"),
            "langur {sub} --help missing --no-adapter-rescue:\n{txt}"
        );
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_milestone0_no_apa_stale_files_lidx_auto_append_and_discover_min_frac() {
    let dir = std::env::temp_dir().join(format!("langur_cli_m0_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let mut seq = String::with_capacity(2000);
    let bases = ['A', 'C', 'G', 'T'];
    let mut x = 0xCAFE_BABE_1234_5678_u64;
    for _ in 0..2000 {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        seq.push(bases[((x >> 32) & 3) as usize]);
    }
    let fa = dir.join("g.fa");
    let gtf = dir.join("g.gtf");
    fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    fs::write(
        &gtf,
        "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; gene_name \"M0_GENE\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t501\t600\t.\t+\t.\tgene_id \"G1\"; gene_name \"M0_GENE\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t801\t1200\t.\t+\t.\tgene_id \"G1\"; gene_name \"M0_GENE\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G1\"; gene_name \"M0_GENE\"; transcript_id \"T2\";\n\
         chr1\tt\texon\t801\t1600\t.\t+\t.\tgene_id \"G1\"; gene_name \"M0_GENE\"; transcript_id \"T2\";\n",
    )
    .unwrap();

    // 1. Build index with bare prefix (creates g.lidx), then test `langur inspect -x <prefix>` auto-append
    let idx_prefix = dir.join("g");
    let st_i = Command::new(langur_bin())
        .args(["index", "--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["-x"])
        .arg(&idx_prefix)
        .args(["-k", "13", "-w", "5", "--no-decoys"])
        .output()
        .expect("run langur index");
    assert!(st_i.status.success(), "index failed: {}", String::from_utf8_lossy(&st_i.stderr));

    let st_insp = Command::new(langur_bin())
        .args(["inspect", "-x"])
        .arg(&idx_prefix)
        .output()
        .expect("run langur inspect with bare prefix");
    assert!(
        st_insp.status.success(),
        "inspect -x <prefix> failed: {}",
        String::from_utf8_lossy(&st_insp.stderr)
    );

    // 2. Prepare 2v2 FASTQs + manifest and pre-seed STALE `.apa.gz` files in `out_dir/quant/`
    let q100 = "I".repeat(100);
    let r_inc = format!("{}{}", &seq[250..300], &seq[500..550]);
    let r_exc = format!("{}{}", &seq[250..300], &seq[800..850]);
    let mut fq_a_txt = String::new();
    let mut fq_b_txt = String::new();
    for i in 0..12 {
        fq_a_txt.push_str(&format!("@a{i}\n{r_inc}\n+\n{q100}\n"));
        fq_b_txt.push_str(&format!("@b{i}\n{r_exc}\n+\n{q100}\n"));
    }
    let fq_a = dir.join("a.fq");
    let fq_b = dir.join("b.fq");
    fs::write(&fq_a, fq_a_txt).unwrap();
    fs::write(&fq_b, fq_b_txt).unwrap();

    let manifest = dir.join("samples.tsv");
    fs::write(
        &manifest,
        format!(
            "sample\tr1\tcondition\n\
             A1\t{}\ttrt\n\
             A2\t{}\ttrt\n\
             B1\t{}\tctrl\n\
             B2\t{}\tctrl\n",
            fq_a.display(),
            fq_a.display(),
            fq_b.display(),
            fq_b.display()
        ),
    )
    .unwrap();

    let run_out = dir.join("run_out");
    fs::create_dir_all(run_out.join("quant")).unwrap();
    // Plant stale `.apa.gz` files from an earlier run in `run_out/quant/`
    let stale_hdr = "Gene\tGene_Name\tCoord\tStrand\tNum_PAS\tProximal_PAS\tDistal_PAS\tUTR_Span_bp\tPsi_Distal\tPAU_Proximal\tPAU_Distal\tTotal_Reads\tSeg_Reads\tInf_Var\tPAS_Coords\tPAS_PAUs\tAPA_Type\n\
                     G1\tM0_GENE\tchr1:801-1600\t+\t2\t1200\t1600\t400\t0.5\t0.5\t0.5\t100.0\t50.0,50.0\t0.001\t1200,1600\t0.5,0.5\tTUTR\n";
    for s in ["A1", "A2", "B1", "B2"] {
        use flate2::write::GzEncoder;
        use flate2::Compression;
        use std::io::Write;
        let mut enc = GzEncoder::new(
            fs::File::create(run_out.join(format!("quant/{s}.apa.gz"))).unwrap(),
            Compression::fast(),
        );
        enc.write_all(stale_hdr.as_bytes()).unwrap();
        enc.finish().unwrap();
    }

    // 3. `langur run --no-apa` (without `--discover`) must NOT ingest stale `.apa.gz` files!
    let st_run = Command::new(langur_bin())
        .args(["run", "-x"])
        .arg(&idx_prefix)
        .args(["--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["--samples"])
        .arg(&manifest)
        .args(["--formula", "~ condition", "--no-apa", "--no-report", "-o"])
        .arg(&run_out)
        .output()
        .expect("run langur run --no-apa");
    assert!(
        st_run.status.success(),
        "langur run --no-apa failed:\n{}",
        String::from_utf8_lossy(&st_run.stderr)
    );
    assert!(
        !run_out.join("delta/langur.apa.diff.gz").exists(),
        "--no-apa must NOT emit langur.apa.diff.gz from stale .apa.gz files"
    );
    let man_txt = fs::read_to_string(run_out.join("delta/langur.manifest.json")).unwrap();
    assert!(man_txt.contains("\"apa\": false"), "expected modalities.apa=false:\n{man_txt}");
    assert!(man_txt.contains("\"apa\": null"), "expected files.apa=null:\n{man_txt}");

    // 4. `langur delta -x <prefix>` auto-appends `.lidx` cleanly
    let st_d = Command::new(langur_bin())
        .args(["delta", "--design"])
        .arg(run_out.join("quant/cohort_qc.tsv"))
        .args(["--file-col", "Out_Prefix", "--formula", "~ condition", "--gene-summary", "-x"])
        .arg(&idx_prefix)
        .args(["-s", "1", "-o"])
        .arg(dir.join("d_prefix"))
        .output()
        .expect("run langur delta -x <prefix>");
    assert!(
        st_d.status.success(),
        "delta -x <prefix> failed:\n{}",
        String::from_utf8_lossy(&st_d.stderr)
    );

    // 5. `langur run --discover-min-frac` rejects invalid values upfront
    for bad in ["1.0", "-0.1"] {
        let st_bad = Command::new(langur_bin())
            .args(["run", "--fasta"])
            .arg(&fa)
            .args(["--gtf"])
            .arg(&gtf)
            .args(["--samples"])
            .arg(&manifest)
            .args(["--formula", "~ condition"])
            .arg(format!("--discover-min-frac={bad}"))
            .args(["-o"])
            .arg(dir.join("bad_run"))
            .output()
            .expect("run langur run with invalid --discover-min-frac");
        assert!(!st_bad.status.success(), "expected --discover-min-frac={bad} to fail");
        let stderr = String::from_utf8_lossy(&st_bad.stderr);
        assert!(
            stderr.contains("--discover-min-frac"),
            "expected --discover-min-frac error for {bad}, got:\n{stderr}"
        );
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_pas_merge_gtf_and_run_discover_hybrid_apa() {
    use flate2::read::MultiGzDecoder;
    use std::io::Read;

    let dir = std::env::temp_dir().join(format!("langur_cli_m7_merge_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    // Priming-free synthetic chromosome (C/G/T + explicit AATAAA at 1276)
    let mut seq = vec![b'C'; 7000];
    let bases = *b"CGT";
    let mut x = 0x3141_5926_5358_9793u64;
    for b in &mut seq {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        *b = bases[((x >> 32) % 3) as usize];
    }
    // G_DISC: single-PAS GTF (601..2600) with unannotated proximal poly(A) cleavage at 1300
    seq[1275..1281].copy_from_slice(b"AATAAA");
    let seq_s = String::from_utf8(seq).unwrap();

    let fa = dir.join("g.fa");
    let gtf = dir.join("g.gtf");
    let idx = dir.join("g.lidx");
    fs::write(&fa, format!(">chr1\n{seq_s}\n")).unwrap();
    fs::write(
        &gtf,
        "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_DISC\"; gene_name \"DISC_GENE\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t601\t2600\t.\t+\t.\tgene_id \"G_DISC\"; gene_name \"DISC_GENE\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t3101\t3300\t.\t+\t.\tgene_id \"G_GTF\"; gene_name \"GTF_GENE\"; transcript_id \"T2a\";\n\
         chr1\tt\texon\t3601\t4400\t.\t+\t.\tgene_id \"G_GTF\"; gene_name \"GTF_GENE\"; transcript_id \"T2a\";\n\
         chr1\tt\texon\t3101\t3300\t.\t+\t.\tgene_id \"G_GTF\"; gene_name \"GTF_GENE\"; transcript_id \"T2b\";\n\
         chr1\tt\texon\t3601\t5600\t.\t+\t.\tgene_id \"G_GTF\"; gene_name \"GTF_GENE\"; transcript_id \"T2b\";\n",
    )
    .unwrap();

    let st_idx = Command::new(langur_bin())
        .args(["index", "--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["-x"])
        .arg(&idx)
        .args(["-k", "13", "-w", "5", "--no-decoys"])
        .output()
        .expect("run langur index");
    assert!(st_idx.status.success(), "index failed: {}", String::from_utf8_lossy(&st_idx.stderr));

    // 1. CLI guard: --pas-merge-gtf without --pas must fail clap validation
    let q100 = "I".repeat(100);
    let polya = "A".repeat(20);
    let r_pas = format!("{}{}", &seq_s[1220..1300], polya);
    let r_disc_body = &seq_s[700..800];
    let r_gtf_body = &seq_s[3800..3900];
    let mut fq = String::new();
    for i in 0..6 {
        fq.push_str(&format!("@pa_{i}\n{r_pas}\n+\n{q100}\n"));
    }
    for i in 0..20 {
        fq.push_str(&format!("@d_{i}\n{r_disc_body}\n+\n{q100}\n"));
        fq.push_str(&format!("@g_{i}\n{r_gtf_body}\n+\n{q100}\n"));
    }
    let s1 = dir.join("s1.fq");
    let s2 = dir.join("s2.fq");
    let s3 = dir.join("s3.fq");
    let s4 = dir.join("s4.fq");
    for p in [&s1, &s2, &s3, &s4] {
        fs::write(p, &fq).unwrap();
    }

    let st_bad = Command::new(langur_bin())
        .args(["quant", "-x"])
        .arg(&idx)
        .args(["--pas-merge-gtf", "-o"])
        .arg(dir.join("bad"))
        .arg(&s1)
        .output()
        .expect("quant --pas-merge-gtf without --pas");
    assert!(!st_bad.status.success(), "expected --pas-merge-gtf without --pas to fail");

    // 2. Direct `langur quant --pas sparse.bed` (BED-only) vs `--pas sparse.bed --pas-merge-gtf` (hybrid)
    let sparse_bed = dir.join("sparse.bed");
    fs::write(&sparse_bed, "chr1\t1299\t1300\tdisc_p1\t6\t+\n").unwrap();

    let st_bad_noapa = Command::new(langur_bin())
        .args(["quant", "-x"])
        .arg(&idx)
        .args(["--pas"])
        .arg(&sparse_bed)
        .args(["--pas-merge-gtf", "--no-apa", "-o"])
        .arg(dir.join("bad_noapa"))
        .arg(&s1)
        .output()
        .expect("quant --pas --pas-merge-gtf --no-apa");
    assert!(!st_bad_noapa.status.success(), "expected --pas-merge-gtf --no-apa conflict to fail");

    let read_gz = |p: std::path::PathBuf| -> String {
        let mut s = String::new();
        MultiGzDecoder::new(fs::File::open(p).unwrap())
            .read_to_string(&mut s)
            .unwrap();
        s
    };

    let st_q_bed = Command::new(langur_bin())
        .args(["quant", "-x"])
        .arg(&idx)
        .args(["--stranded", "fr", "--pas"])
        .arg(&sparse_bed)
        .args(["-o"])
        .arg(dir.join("q_bed"))
        .arg(&s1)
        .output()
        .expect("quant --pas");
    assert!(st_q_bed.status.success(), "{}", String::from_utf8_lossy(&st_q_bed.stderr));
    let apa_bed = read_gz(dir.join("q_bed.apa.gz"));
    assert!(apa_bed.contains("G_DISC\t"), "BED-only should include G_DISC:\n{apa_bed}");
    assert!(!apa_bed.contains("G_GTF\t"), "BED-only should omit 0-BED G_GTF:\n{apa_bed}");

    let st_q_hyb = Command::new(langur_bin())
        .args(["quant", "-x"])
        .arg(&idx)
        .args(["--stranded", "fr", "--pas"])
        .arg(&sparse_bed)
        .args(["--pas-merge-gtf", "-o"])
        .arg(dir.join("q_hyb"))
        .arg(&s1)
        .output()
        .expect("quant --pas --pas-merge-gtf");
    assert!(st_q_hyb.status.success(), "{}", String::from_utf8_lossy(&st_q_hyb.stderr));
    let apa_hyb = read_gz(dir.join("q_hyb.apa.gz"));
    assert!(apa_hyb.contains("G_DISC\t"), "hybrid should include G_DISC:\n{apa_hyb}");
    assert!(apa_hyb.contains("G_GTF\t"), "hybrid should recover 0-BED G_GTF:\n{apa_hyb}");

    // 3. End-to-end `langur run --discover`:
    //    - default (no --pas-merge-gtf): keeps strict BED-only mode on discovered.pas.bed;
    //    - opt-in `--pas-merge-gtf`: enables gene-selective GTF fallback for 0-BED genes;
    //    - `--pas-merge-gtf` without `--pas` or `--discover`: rejected cleanly;
    //    - `--discover --pas external.bed`: keeps BED-only mode.
    let manifest = dir.join("samples.csv");
    fs::write(
        &manifest,
        format!(
            "sample,r1,condition\n\
             S1,{},ctrl\n\
             S2,{},ctrl\n\
             S3,{},kd\n\
             S4,{},kd\n",
            s1.display(),
            s2.display(),
            s3.display(),
            s4.display()
        ),
    )
    .unwrap();

    // Guard: `langur run --pas-merge-gtf` without --pas or --discover must fail
    let st_bad_run = Command::new(langur_bin())
        .args(["run", "--index"])
        .arg(&idx)
        .args(["--samples"])
        .arg(&manifest)
        .args(["--formula", "~ condition", "--pas-merge-gtf", "-o"])
        .arg(dir.join("run_bad_merge"))
        .output()
        .expect("langur run --pas-merge-gtf without --pas or --discover");
    assert!(
        !st_bad_run.status.success(),
        "expected `langur run --pas-merge-gtf` without --pas/--discover to fail"
    );

    let run_default = dir.join("run_discover_default");
    let st_r1 = Command::new(langur_bin())
        .args(["run", "--index"])
        .arg(&idx)
        .args(["--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["--samples"])
        .arg(&manifest)
        .args(["--formula", "~ condition", "--stranded", "fr", "--discover", "--discover-min-reads", "3", "--discover-min-samples", "2", "--no-decoys", "-o"])
        .arg(&run_default)
        .output()
        .expect("langur run --discover (default opt-out merge)");
    assert!(st_r1.status.success(), "run --discover failed:\n{}", String::from_utf8_lossy(&st_r1.stderr));
    let run_apa_default = read_gz(run_default.join("quant/S1.apa.gz"));
    assert!(run_apa_default.contains("G_DISC\t"), "run --discover must keep discovered G_DISC:\n{run_apa_default}");
    assert!(!run_apa_default.contains("G_GTF\t"), "run --discover without --pas-merge-gtf must keep BED-only:\n{run_apa_default}");

    let run_hyb = dir.join("run_discover_merge_optin");
    let st_r1_optin = Command::new(langur_bin())
        .args(["run", "--index"])
        .arg(&idx)
        .args(["--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["--samples"])
        .arg(&manifest)
        .args(["--formula", "~ condition", "--stranded", "fr", "--discover", "--discover-min-reads", "3", "--discover-min-samples", "2", "--pas-merge-gtf", "--no-decoys", "-o"])
        .arg(&run_hyb)
        .output()
        .expect("langur run --discover --pas-merge-gtf (opt-in)");
    assert!(st_r1_optin.status.success(), "run --discover --pas-merge-gtf failed:\n{}", String::from_utf8_lossy(&st_r1_optin.stderr));
    let run_apa_hyb = read_gz(run_hyb.join("quant/S1.apa.gz"));
    assert!(run_apa_hyb.contains("G_DISC\t"), "opt-in --pas-merge-gtf must keep discovered G_DISC:\n{run_apa_hyb}");
    assert!(run_apa_hyb.contains("G_GTF\t"), "opt-in --pas-merge-gtf must recover 0-BED GTF G_GTF:\n{run_apa_hyb}");

    let run_ext = dir.join("run_discover_ext_pas");
    let st_r2 = Command::new(langur_bin())
        .args(["run", "--index"])
        .arg(&idx)
        .args(["--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["--samples"])
        .arg(&manifest)
        .args(["--formula", "~ condition", "--stranded", "fr", "--discover", "--pas"])
        .arg(&sparse_bed)
        .args(["--no-decoys", "-o"])
        .arg(&run_ext)
        .output()
        .expect("langur run --discover --pas external.bed");
    assert!(st_r2.status.success(), "run --discover --pas failed:\n{}", String::from_utf8_lossy(&st_r2.stderr));
    let run_apa_ext = read_gz(run_ext.join("quant/S1.apa.gz"));
    assert!(run_apa_ext.contains("G_DISC\t"), "external --pas should include G_DISC:\n{run_apa_ext}");
    assert!(!run_apa_ext.contains("G_GTF\t"), "external --pas must keep merge_gtf_pas=false:\n{run_apa_ext}");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_index_sj_pas_spliced_ipa_and_validation() {
    use flate2::read::MultiGzDecoder;
    use std::io::Read;

    let dir = std::env::temp_dir().join(format!("langur_cli_m6_ipa_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let mut seq = vec![b'C'; 7000];
    let bases = *b"ACGT";
    let mut x = 0x5555_AAAA_1234_5678u64;
    for b in &mut seq {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        *b = bases[((x >> 32) & 3) as usize];
    }
    let fa = dir.join("g.fa");
    let gtf = dir.join("g.gtf");
    let sj = dir.join("s.SJ.out.tab");
    let pas = dir.join("p.bed");
    fs::write(&fa, format!(">chr1\n{}\n", std::str::from_utf8(&seq).unwrap())).unwrap();
    fs::write(
        &gtf,
        "chr1\tt\texon\t101\t300\t.\t+\t.\tgene_id \"G_STMN\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t5001\t5300\t.\t+\t.\tgene_id \"G_STMN\"; transcript_id \"T1\";\n",
    )
    .unwrap();
    fs::write(&sj, "chr1\t301\t1500\t1\t1\t0\t15\t0\t35\n").unwrap();
    fs::write(&pas, "chr1\t1799\t1800\tipa_pas\t12.0\t+\n").unwrap();

    // 1. Valid `langur index --sj ... --pas ...` produces bounded AL exon 1501..1800 in .exons.tsv.gz
    let idx_ok = dir.join("ok");
    let st_ok = Command::new(langur_bin())
        .args(["index", "--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["--sj"])
        .arg(&sj)
        .args(["--pas"])
        .arg(&pas)
        .args(["--pas-min-score", "1.0", "-k", "13", "-w", "5", "--no-decoys", "-x"])
        .arg(&idx_ok)
        .output()
        .expect("run langur index --sj --pas");
    assert!(st_ok.status.success(), "index --sj --pas failed:\n{}", String::from_utf8_lossy(&st_ok.stderr));
    let mut ex_txt = String::new();
    MultiGzDecoder::new(fs::File::open(dir.join("ok.exons.tsv.gz")).unwrap())
        .read_to_string(&mut ex_txt)
        .unwrap();
    assert!(
        ex_txt.contains("G_STMN\tchr1:1501-1800:+\t2\tN"),
        "expected bounded chr1:1501-1800:+ exon in .exons.tsv.gz:\n{ex_txt}"
    );

    // 2. `--pas` without `--sj` succeeds with explicit stderr warning
    let idx_warn = dir.join("warn");
    let st_warn = Command::new(langur_bin())
        .args(["index", "--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["--pas"])
        .arg(&pas)
        .args(["-k", "13", "-w", "5", "--no-decoys", "-x"])
        .arg(&idx_warn)
        .output()
        .expect("run langur index --pas without --sj");
    assert!(st_warn.status.success());
    assert!(
        String::from_utf8_lossy(&st_warn.stderr).contains("WARNING — --pas"),
        "expected --pas without --sj warning:\n{}",
        String::from_utf8_lossy(&st_warn.stderr)
    );

    // 3. Missing `--pas` path and negative / NaN `--pas-min-score` rejected cleanly
    let st_miss = Command::new(langur_bin())
        .args(["index", "--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["--sj"])
        .arg(&sj)
        .args(["--pas"])
        .arg(dir.join("does_not_exist.bed"))
        .args(["-x"])
        .arg(dir.join("m"))
        .output()
        .expect("index missing --pas");
    assert!(!st_miss.status.success());

    for bad in ["-1.0", "NaN"] {
        let st_bad = Command::new(langur_bin())
            .args(["index", "--fasta"])
            .arg(&fa)
            .args(["--gtf"])
            .arg(&gtf)
            .args(["--sj"])
            .arg(&sj)
            .args(["--pas"])
            .arg(&pas)
            .arg(format!("--pas-min-score={bad}"))
            .args(["-x"])
            .arg(dir.join("b"))
            .output()
            .expect("index bad --pas-min-score");
        assert!(!st_bad.status.success(), "expected --pas-min-score={bad} to fail");
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_annotate_dge_and_report_python_syntax() {
    use flate2::read::MultiGzDecoder;
    use std::io::Read;

    let dir = std::env::temp_dir().join(format!("langur_cli_m5_dge_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let mut seq = "GCCGCTGCA".repeat(200).into_bytes();
    seq[100..103].copy_from_slice(b"ATG");
    seq[209..212].copy_from_slice(b"TAA");
    seq[550..553].copy_from_slice(b"TAA");
    let fa = dir.join("g.fa");
    let gtf = dir.join("g.gtf");
    let diff = dir.join("d.diff");
    let dge = dir.join("d.dge.diff");
    let out_ann = dir.join("d.annot.diff.gz");
    fs::write(&fa, format!(">chr1\n{}\n", std::str::from_utf8(&seq).unwrap())).unwrap();
    fs::write(
        &gtf,
        "chr1\tT\texon\t101\t160\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
         chr1\tT\texon\t401\t600\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
         chr1\tT\tCDS\t101\t160\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1\";\n\
         chr1\tT\tCDS\t401\t550\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1\";\n\
         chr1\tT\tstop_codon\t551\t553\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1\";\n",
    )
    .unwrap();
    fs::write(
        &diff,
        "Gene\tNode\tCoord\tStrand\tType\tPsi_A\tPsi_B\tDeltaPsi\tPvalue\tFDR\n\
         G1\t1\tchr1:201-275\t+\tCE\t0.05\t0.30\t0.25\t1e-6\t1e-5\n",
    )
    .unwrap();
    fs::write(
        &dge,
        "Gene\tGene_Name\tBaseMean\tMean_TPM_A\tMean_TPM_B\tLog2FC\tPvalue\tFDR\n\
         G1\tG1\t100\t10\t8\t-0.30\t0.001\t0.01\n",
    )
    .unwrap();

    let st = Command::new(langur_bin())
        .args(["annotate", "-g"])
        .arg(&gtf)
        .args(["-f"])
        .arg(&fa)
        .args(["-i"])
        .arg(&diff)
        .args(["--dge"])
        .arg(&dge)
        .args(["-o"])
        .arg(&out_ann)
        .output()
        .expect("run langur annotate --dge");
    assert!(st.status.success(), "annotate --dge failed:\n{}", String::from_utf8_lossy(&st.stderr));

    let mut txt = String::new();
    MultiGzDecoder::new(fs::File::open(&out_ann).unwrap())
        .read_to_string(&mut txt)
        .unwrap();
    assert!(
        txt.contains("\tConsequence\tNMD_Escape\tDGE_Log2FC\tDGE_Pvalue\tDGE_FDR\tMechanism_Tag"),
        "missing expected Milestone 5 header columns:\n{txt}"
    );
    assert!(
        txt.contains("\tNMD_on_Inclusion\tStart_Proximal\t-0.30000\t1.0000e-3\t1.0000e-2\tPoison_Exon_NMD_Down"),
        "missing expected Milestone 5 row output:\n{txt}"
    );

    // Emit a minimal report and verify Python syntax via `python3 -m py_compile` if python3 is available
    let manifest_p = dir.join("m.manifest.json");
    fs::write(
        &manifest_p,
        "{\"schema_version\":1,\"langur_version\":\"1.6.0\",\"design\":{\"mode\":\"glm\",\"formula\":\"~ condition\",\"test_label\":\"condition:B_vs_A\",\"is_omnibus\":false,\"n_samples\":4,\"samples\":[]},\"modalities\":{\"splicing\":true,\"eb_posterior\":false,\"gene_summary\":false,\"dge\":false,\"annotated\":true,\"qc\":false,\"apa\":false},\"files\":{\"diff\":\"d.diff\",\"annotated\":\"d.annot.diff.gz\"},\"summary\":{\"events_tested\":1,\"events_fdr_05\":1,\"genes_tested_dge\":0,\"genes_dge_fdr_05\":0,\"genes_splicing_fdr_05\":0,\"events_nmd_inc\":1,\"events_nmd_exc\":0,\"apa_tested\":0,\"apa_fdr_05\":0}}\n",
    )
    .unwrap();
    let rep_p = dir.join("rep.py");
    let st_rep = Command::new(langur_bin())
        .args(["report"])
        .arg(&manifest_p)
        .args(["-o"])
        .arg(&rep_p)
        .output()
        .expect("run langur report");
    assert!(st_rep.status.success(), "report failed:\n{}", String::from_utf8_lossy(&st_rep.stderr));
    let rep_txt = fs::read_to_string(&rep_p).unwrap();
    assert!(rep_txt.contains("elif etype == \"IPA\":"));
    assert!(rep_txt.contains("\"IPA_Truncated_Down\""));
    assert!(rep_txt.contains("\"NMD_Discordant\""));
    if let Ok(py_st) = Command::new("python3").args(["-m", "py_compile"]).arg(&rep_p).output() {
        assert!(
            py_st.status.success(),
            "generated report.py failed python3 py_compile:\n{}",
            String::from_utf8_lossy(&py_st.stderr)
        );
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_quant_interleaved_file_and_stdin_bit_identity() {
    use flate2::read::MultiGzDecoder;
    use std::io::{Read, Write};
    use std::process::Stdio;

    let dir = std::env::temp_dir().join(format!("langur_cli_interleaved_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let mut seq = String::with_capacity(2400);
    let bases = ['A', 'C', 'G', 'T'];
    let mut x = 0x1357_9BDF_2468_ACE0_u64;
    for _ in 0..2400 {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        seq.push(bases[((x >> 32) & 3) as usize]);
    }
    let rc = |s: &str| -> String {
        s.bytes()
            .rev()
            .map(|b| match b {
                b'A' => 'T',
                b'T' => 'A',
                b'C' => 'G',
                b'G' => 'C',
                _ => 'N',
            })
            .collect()
    };

    let fa = dir.join("g.fa");
    let gtf = dir.join("g.gtf");
    let idx = dir.join("g.lidx");
    fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    fs::write(
        &gtf,
        "chr1\tt\texon\t101\t350\t.\t+\t.\tgene_id \"G1\"; gene_name \"INTL1\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t501\t650\t.\t+\t.\tgene_id \"G1\"; gene_name \"INTL1\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t801\t1600\t.\t+\t.\tgene_id \"G1\"; gene_name \"INTL1\"; transcript_id \"T1\";\n\
         chr1\tt\texon\t101\t350\t.\t+\t.\tgene_id \"G1\"; gene_name \"INTL1\"; transcript_id \"T2\";\n\
         chr1\tt\texon\t801\t1200\t.\t+\t.\tgene_id \"G1\"; gene_name \"INTL1\"; transcript_id \"T2\";\n",
    )
    .unwrap();

    let st_i = Command::new(langur_bin())
        .args(["index", "--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["-x"])
        .arg(&idx)
        .args(["-k", "13", "-w", "5", "--no-decoys"])
        .output()
        .expect("run langur index");
    assert!(st_i.status.success(), "index failed: {}", String::from_utf8_lossy(&st_i.stderr));

    let q80 = "I".repeat(80);
    let r1_inc = format!("{}{}", &seq[290..350], &seq[500..520]);
    let r2_inc = rc(&format!("{}{}", &seq[610..650], &seq[800..840]));
    let r1_exc = format!("{}{}", &seq[290..350], &seq[800..820]);
    let r2_exc = rc(&seq[920..1000]);

    let mut fq1 = String::new();
    let mut fq2 = String::new();
    let mut fq_inter = String::new();
    let mut fa_inter = String::new();
    for i in 0..24 {
        fq1.push_str(&format!("@inc{i}/1\n{r1_inc}\n+\n{q80}\n"));
        fq2.push_str(&format!("@inc{i}/2\n{r2_inc}\n+\n{q80}\n"));
        fq_inter.push_str(&format!("@inc{i}/1\n{r1_inc}\n+\n{q80}\n@inc{i}/2\n{r2_inc}\n+\n{q80}\n"));
        fa_inter.push_str(&format!(">inc{i}/1\n{r1_inc}\n>inc{i}/2\n{r2_inc}\n"));
    }
    for i in 0..16 {
        fq1.push_str(&format!("@exc{i}/1\n{r1_exc}\n+\n{q80}\n"));
        fq2.push_str(&format!("@exc{i}/2\n{r2_exc}\n+\n{q80}\n"));
        fq_inter.push_str(&format!("@exc{i}/1\n{r1_exc}\n+\n{q80}\n@exc{i}/2\n{r2_exc}\n+\n{q80}\n"));
        fa_inter.push_str(&format!(">exc{i}/1\n{r1_exc}\n>exc{i}/2\n{r2_exc}\n"));
    }
    let p_r1 = dir.join("r1.fq");
    let p_r2 = dir.join("r2.fq");
    let p_ifq = dir.join("inter.fq");
    fs::write(&p_r1, &fq1).unwrap();
    fs::write(&p_r2, &fq2).unwrap();
    fs::write(&p_ifq, &fq_inter).unwrap();

    let read_gz = |p: std::path::PathBuf| -> String {
        let mut s = String::new();
        MultiGzDecoder::new(fs::File::open(p).unwrap())
            .read_to_string(&mut s)
            .unwrap();
        s
    };

    // 1. Baseline separate R1 + R2 (--stranded auto)
    let out_sep = dir.join("sep");
    let st_sep = Command::new(langur_bin())
        .args(["quant", "-t", "2", "-x"])
        .arg(&idx)
        .args(["-o"])
        .arg(&out_sep)
        .arg(&p_r1)
        .arg(&p_r2)
        .output()
        .expect("run quant separate");
    assert!(st_sep.status.success(), "sep failed: {}", String::from_utf8_lossy(&st_sep.stderr));

    // 2. Interleaved FASTQ file
    let out_ifq = dir.join("ifq");
    let st_ifq = Command::new(langur_bin())
        .args(["quant", "-t", "2", "-x"])
        .arg(&idx)
        .args(["--interleaved", "-o"])
        .arg(&out_ifq)
        .arg(&p_ifq)
        .output()
        .expect("run quant interleaved file");
    assert!(st_ifq.status.success(), "ifq failed: {}", String::from_utf8_lossy(&st_ifq.stderr));

    // 3. Piped uncompressed interleaved FASTA via stdin (`--interleaved -`)
    let out_stdin = dir.join("stdin_fa");
    let mut child = Command::new(langur_bin())
        .args(["quant", "-t", "2", "-x"])
        .arg(&idx)
        .args(["--interleaved", "-o"])
        .arg(&out_stdin)
        .arg("-")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn quant stdin");
    child.stdin.take().unwrap().write_all(fa_inter.as_bytes()).unwrap();
    let st_stdin = child.wait_with_output().expect("wait quant stdin");
    assert!(st_stdin.status.success(), "stdin failed: {}", String::from_utf8_lossy(&st_stdin.stderr));

    for ext in [".psi.gz", ".apa.gz", ".gene.tpm.gz", ".isoform.tpm.gz", ".jnc.gz", ".map.gz"] {
        let base = read_gz(dir.join(format!("sep{ext}")));
        let got_ifq = read_gz(dir.join(format!("ifq{ext}")));
        let got_stdin = read_gz(dir.join(format!("stdin_fa{ext}")));
        assert_eq!(base, got_ifq, "interleaved FASTQ mismatch on {ext}");
        assert_eq!(base, got_stdin, "interleaved FASTA stdin mismatch on {ext}");
    }

    // 4. Reject `--interleaved` paired with a second `<R2>` argument
    let st_bad = Command::new(langur_bin())
        .args(["quant", "-x"])
        .arg(&idx)
        .args(["--interleaved", "-o"])
        .arg(dir.join("bad"))
        .arg(&p_r1)
        .arg(&p_r2)
        .output()
        .expect("run bad interleaved + r2");
    assert!(!st_bad.status.success(), "expected --interleaved + R2 to fail");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_quant_db_forensic_qc_determinism_and_cohort_qc() {
    use flate2::read::MultiGzDecoder;
    use genomics_anno::ann::{
        write_gann, CellLineRecord, FpSnpRecord, GannBuffers, GannChromRecord,
        MicrobialTaxonRecord,
    };
    use genomics_core::container::StringPoolBuilder;
    use genomics_core::io::bgzf::BGZF_EOF_BLOCK;
    use genomics_core::seq::{base_to_2bit, for_each_sampled_canonical_kmer, mix64};
    use genomics_core::types::{pack_microbial_entry, MicrobialCategory};
    use genomics_qc::cohort::CANONICAL_QC_COLUMNS;
    use std::io::Read;

    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();

    let pseudo_dna = |mut seed: u64, len: usize| -> Vec<u8> {
        let bases = *b"ACGT";
        (0..len)
            .map(|_| {
                seed = mix64(seed);
                bases[(seed & 3) as usize]
            })
            .collect()
    };

    // Build a 6,000 bp chromosome with a single long expressed gene (exon 101..5800) on + strand.
    let seq = pseudo_dna(0xA1B2_C3D4_E5F6_0123, 6000);
    let fa = dir.join("ref.fa");
    let gtf = dir.join("ref.gtf");
    let idx = dir.join("ref.lidx");
    fs::write(&fa, format!(">chr1\n{}\n", std::str::from_utf8(&seq).unwrap())).unwrap();
    fs::write(
        &gtf,
        "chr1\tt\texon\t101\t5800\t.\t+\t.\tgene_id \"G1\"; gene_name \"XIST\"; transcript_id \"T1\";\n",
    )
    .unwrap();

    let st_idx = Command::new(langur_bin())
        .args(["index", "--fasta"])
        .arg(&fa)
        .args(["--gtf"])
        .arg(&gtf)
        .args(["-x"])
        .arg(&idx)
        .args(["-k", "13", "-w", "5", "--no-decoys"])
        .output()
        .expect("run langur index");
    assert!(
        st_idx.status.success(),
        "index failed: {}",
        String::from_utf8_lossy(&st_idx.stderr)
    );

    // Define 25 well-spaced FP SNPs inside exon 101..5800 (1-based pos = 300, 480, ..., 4620).
    let n_snps = 25usize;
    let mut snp_pos: Vec<u32> = Vec::with_capacity(n_snps);
    let mut snp_ref: Vec<u8> = Vec::with_capacity(n_snps);
    let mut snp_alt: Vec<u8> = Vec::with_capacity(n_snps);
    let mut fp_snps: Vec<FpSnpRecord> = Vec::with_capacity(n_snps);
    for i in 0..n_snps {
        let pos = 300 + (i as u32) * 180;
        let rb = seq[(pos - 1) as usize];
        let ab = match rb {
            b'A' => b'G',
            b'C' => b'T',
            b'G' => b'A',
            _ => b'C',
        };
        snp_pos.push(pos);
        snp_ref.push(rb);
        snp_alt.push(ab);
        fp_snps.push(FpSnpRecord::new(
            0,
            pos,
            0.40,
            base_to_2bit(rb),
            base_to_2bit(ab),
            0,
        ));
    }

    // Two distinct reference cell lines:
    //   LINE_A: alternating HomRef (0), Het (1), HomAlt (2)
    //   LINE_B: opposite homozygotes (2, 1, 0)
    let gt_a: Vec<u8> = (0..n_snps).map(|i| (i % 3) as u8).collect();
    let gt_b: Vec<u8> = (0..n_snps)
        .map(|i| match i % 3 {
            0 => 2,
            1 => 1,
            _ => 0,
        })
        .collect();
    let stride = n_snps.div_ceil(4);
    let pack_gts = |gts: &[u8]| -> Vec<u8> {
        let mut out = vec![0u8; stride];
        for (i, &g) in gts.iter().enumerate() {
            out[i >> 2] |= (g & 0x03) << ((i & 3) * 2);
        }
        out
    };
    let mut all_gts = pack_gts(&gt_a);
    all_gts.extend_from_slice(&pack_gts(&gt_b));

    // Synthetic Mycoplasma genome + 25-mer panel
    let myco_genome = pseudo_dna(0xFACE_FEED_1122_3344, 6000);
    let mut mic_kmers: Vec<u64> = Vec::new();
    for_each_sampled_canonical_kmer(&myco_genome, 25, 0, |km| {
        mic_kmers.push(pack_microbial_entry(km, 0));
    });
    mic_kmers.sort_unstable();
    mic_kmers.dedup();

    let mut pool = StringPoolBuilder::new();
    let c1 = pool.push("chr1");
    let c1_bare = pool.push("1");
    let id_a = pool.push("ACH-000101");
    let name_a = pool.push("LINE_A");
    let pat_a = pool.push("PT-A");
    let lin_a = pool.push("Lung");
    let id_b = pool.push("ACH-000202");
    let name_b = pool.push("LINE_B");
    let pat_b = pool.push("PT-B");
    let lin_b = pool.push("Skin");
    let empty = pool.push("");
    let tax_name = pool.push("Mycoplasma_test");
    let tax_acc = pool.push("NC_MYCO_TEST");

    let gann_path = dir.join("test.gann");
    write_gann(
        &gann_path,
        &GannBuffers {
            flags: 0,
            string_pool: pool.into_bytes(),
            chroms: vec![GannChromRecord {
                name: c1,
                canonical_name: c1_bare,
                gnomad_offset: 0,
                gnomad_count: 0,
                redi_offset: 0,
                redi_count: 0,
                hotspot_offset: 0,
                hotspot_count: 0,
                pon_offset: 0,
                pon_count: 0,
                fp_offset: 0,
                fp_count: n_snps as u32,
                mask_offset: 0,
                mask_count: 0,
                flank_offset: 0,
                flank_count: 0,
            }],
            fp_snps,
            cell_lines: vec![
                CellLineRecord::new_gann(id_a, name_a, pat_a, lin_a, empty, 0, 0),
                CellLineRecord::new_gann(id_b, name_b, pat_b, lin_b, empty, stride as u32, 0),
            ],
            cell_line_genotypes: all_gts,
            gt_stride_bytes: stride as u32,
            microbial_k: 25,
            microbial_stride_shift: 0,
            microbial_taxa: vec![MicrobialTaxonRecord {
                name: tax_name,
                accession: tax_acc,
                category: MicrobialCategory::Mycoplasma as u32,
                indexed_kmers: mic_kmers.len() as u32,
            }],
            microbial_kmers: mic_kmers,
            ..Default::default()
        },
    )
    .unwrap();

    // Helper to synthesize a FASTQ with 20x depth over all 25 SNP sites matching `gts` + optional Mycoplasma reads.
    let make_fq = |gts: &[u8], include_myco: bool| -> String {
        let q100 = "I".repeat(100);
        let mut out = String::new();
        let mut rid = 0usize;
        for (i, &g) in gts.iter().enumerate() {
            let pos = snp_pos[i] as usize; // 1-based
            let start0 = pos - 50; // 0-based; SNP sits at offset 49
            for rep in 0..20usize {
                let mut r = seq[start0..start0 + 100].to_vec();
                let base = match g {
                    0 => snp_ref[i],
                    1 => {
                        if rep % 2 == 0 {
                            snp_ref[i]
                        } else {
                            snp_alt[i]
                        }
                    }
                    _ => snp_alt[i],
                };
                r[49] = base;
                out.push_str(&format!(
                    "@r{rid}\n{}\n+\n{q100}\n",
                    std::str::from_utf8(&r).unwrap()
                ));
                rid += 1;
            }
        }
        if include_myco {
            for k in 0..40usize {
                let off = k * 100;
                let mr = &myco_genome[off..off + 100];
                out.push_str(&format!(
                    "@myco{k}\n{}\n+\n{q100}\n",
                    std::str::from_utf8(mr).unwrap()
                ));
            }
        }
        out
    };

    let fq_a = dir.join("line_a.fq");
    let fq_b = dir.join("line_b.fq");
    fs::write(&fq_a, make_fq(&gt_a, true)).unwrap();
    fs::write(&fq_b, make_fq(&gt_b, false)).unwrap();

    // 1. Run `langur quant` with `--no-qc`, with DEFAULT built-in QC (`-t 1` and `-t 4`),
    //    and with `-d test.gann` (`-t 1` and `-t 4`), all using identical sample basename `sample`.
    let out_noqc = dir.join("noqc/sample");
    let out_builtin_t1 = dir.join("builtin_t1/sample");
    let out_builtin_t4 = dir.join("builtin_t4/sample");
    let out_db_t1 = dir.join("t1/sample");
    let out_db_t4 = dir.join("t4/sample");

    // 1a. `--no-qc` skips forensic QC and emits zero forensic files
    let st_noqc = Command::new(langur_bin())
        .args(["-t", "1", "quant", "--no-apa", "--no-qc", "-x"])
        .arg(&idx)
        .args(["-o"])
        .arg(&out_noqc)
        .arg(&fq_a)
        .output()
        .expect("run quant --no-qc");
    assert!(
        st_noqc.status.success(),
        "quant --no-qc failed: {}",
        String::from_utf8_lossy(&st_noqc.stderr)
    );
    for ext in [".fp_sites.tsv.gz", ".fingerprint.tsv", ".microbial.tsv", ".qc.tsv"] {
        assert!(
            !dir.join(format!("noqc/sample{ext}")).exists(),
            "--no-qc must not emit {ext}"
        );
    }

    // 1b. Default `langur quant` (no `-d`, no `--no-qc`) automatically runs built-in QC
    for (t, out_p) in [("1", &out_builtin_t1), ("4", &out_builtin_t4)] {
        let st = Command::new(langur_bin())
            .args(["-t", t, "quant", "--no-apa", "-x"])
            .arg(&idx)
            .args(["-o"])
            .arg(out_p)
            .arg(&fq_a)
            .output()
            .expect("run default quant with built-in QC");
        assert!(
            st.status.success(),
            "default quant -t {t} failed: {}",
            String::from_utf8_lossy(&st.stderr)
        );
    }
    for ext in [".fp_sites.tsv.gz", ".fingerprint.tsv", ".microbial.tsv", ".qc.tsv"] {
        let b1 = fs::read(dir.join(format!("builtin_t1/sample{ext}"))).unwrap();
        let b4 = fs::read(dir.join(format!("builtin_t4/sample{ext}"))).unwrap();
        assert_eq!(b1, b4, "built-in QC output {ext} differed between -t 1 and -t 4");
    }
    let builtin_fp_gz = fs::read(dir.join("builtin_t1/sample.fp_sites.tsv.gz")).unwrap();
    assert!(
        builtin_fp_gz.ends_with(&BGZF_EOF_BLOCK),
        "built-in .fp_sites.tsv.gz missing 28-byte SAMv1 BGZF EOF block"
    );
    let builtin_qc = fs::read_to_string(dir.join("builtin_t1/sample.qc.tsv")).unwrap();
    let bqc_lines: Vec<&str> = builtin_qc.lines().collect();
    assert_eq!(bqc_lines.len(), 2, "built-in .qc.tsv must be 2-line horizontal:\n{builtin_qc}");
    let bqc_hdrs: Vec<&str> = bqc_lines[0].split('\t').collect();
    assert_eq!(&bqc_hdrs[..10], &CANONICAL_QC_COLUMNS);
    let builtin_fp_txt = fs::read_to_string(dir.join("builtin_t1/sample.fingerprint.tsv")).unwrap();
    assert!(
        builtin_fp_txt.contains("#Sites_Covered\t0/2000"),
        "expected built-in 2,000-SNP panel metadata in .fingerprint.tsv:\n{builtin_fp_txt}"
    );

    // 1c. Reject conflicting `--no-qc` + `-d`
    let st_conflict = Command::new(langur_bin())
        .args(["quant", "--no-qc", "-d"])
        .arg(&gann_path)
        .args(["-x"])
        .arg(&idx)
        .arg(&fq_a)
        .output()
        .expect("run quant --no-qc -d");
    assert!(!st_conflict.status.success(), "--no-qc and -d must conflict");

    // 1d. External `-d test.gann` full override at `-t 1` and `-t 4`
    for (t, out_p) in [("1", &out_db_t1), ("4", &out_db_t4)] {
        let st = Command::new(langur_bin())
            .args(["-t", t, "quant", "--no-apa", "-x"])
            .arg(&idx)
            .args(["-d"])
            .arg(&gann_path)
            .args(["-o"])
            .arg(out_p)
            .arg(&fq_a)
            .output()
            .expect("run quant with -d");
        assert!(
            st.status.success(),
            "quant -d -t {t} failed: {}",
            String::from_utf8_lossy(&st.stderr)
        );
    }

    // Core quantification outputs must be 100% byte-for-byte identical across `--no-qc`, built-in QC, and `-d`!
    for ext in [".psi.gz", ".gene.tpm.gz", ".isoform.tpm.gz", ".jnc.gz", ".map.gz"] {
        let b_noqc = fs::read(dir.join(format!("noqc/sample{ext}"))).unwrap();
        let b_bi1 = fs::read(dir.join(format!("builtin_t1/sample{ext}"))).unwrap();
        let b_bi4 = fs::read(dir.join(format!("builtin_t4/sample{ext}"))).unwrap();
        let b_t1 = fs::read(dir.join(format!("t1/sample{ext}"))).unwrap();
        let b_t4 = fs::read(dir.join(format!("t4/sample{ext}"))).unwrap();
        assert_eq!(b_noqc, b_bi1, "quant output {ext} drifted under built-in QC");
        assert_eq!(b_bi1, b_bi4, "quant output {ext} drifted between built-in -t 1 and -t 4");
        assert_eq!(b_noqc, b_t1, "quant output {ext} drifted when -d was enabled");
        assert_eq!(b_t1, b_t4, "quant output {ext} drifted between -d -t 1 and -t 4");
    }

    // All forensic outputs must be 100% byte-for-byte identical between -t 1 and -t 4!
    for ext in [".fp_sites.tsv.gz", ".fingerprint.tsv", ".microbial.tsv", ".qc.tsv"] {
        let b_t1 = fs::read(dir.join(format!("t1/sample{ext}"))).unwrap();
        let b_t4 = fs::read(dir.join(format!("t4/sample{ext}"))).unwrap();
        assert_eq!(
            b_t1, b_t4,
            "forensic output {ext} differed between -t 1 and -t 4"
        );
    }

    // Verify SAMv1 BGZF EOF block + bare chrom normalization on .fp_sites.tsv.gz
    let fp_gz_bytes = fs::read(dir.join("t1/sample.fp_sites.tsv.gz")).unwrap();
    assert!(
        fp_gz_bytes.ends_with(&BGZF_EOF_BLOCK),
        ".fp_sites.tsv.gz missing 28-byte SAMv1 BGZF EOF block"
    );
    let mut fp_txt = String::new();
    MultiGzDecoder::new(&fp_gz_bytes[..])
        .read_to_string(&mut fp_txt)
        .unwrap();
    let fp_lines: Vec<&str> = fp_txt.lines().collect();
    assert_eq!(fp_lines[0], "Chrom\tPos\tGT\tVAF\tDP");
    assert_eq!(fp_lines.len(), n_snps + 1, "expected all {n_snps} FP sites:\n{fp_txt}");
    assert!(
        fp_lines[1].starts_with("1\t300\t0\t"),
        "expected bare chrom '1' and GT=0 at pos 300, got: {}",
        fp_lines[1]
    );

    // Verify 2-line canonical .qc.tsv header & values
    let qc_t1 = fs::read_to_string(dir.join("t1/sample.qc.tsv")).unwrap();
    let qc_lines: Vec<&str> = qc_t1.lines().collect();
    assert_eq!(qc_lines.len(), 2, "expected 2-line horizontal .qc.tsv:\n{qc_t1}");
    let qc_hdrs: Vec<&str> = qc_lines[0].split('\t').collect();
    let qc_vals: Vec<&str> = qc_lines[1].split('\t').collect();
    assert_eq!(qc_hdrs.len(), qc_vals.len());
    assert_eq!(&qc_hdrs[..10], &CANONICAL_QC_COLUMNS);
    assert_eq!(qc_vals[0], "sample");
    assert_eq!(qc_vals[3], "NA"); // Duplicate_Pct
    assert_eq!(qc_vals[4], "XX_Female"); // XIST gene expressed
    assert_eq!(qc_vals[7], "Confirmed_Match");
    assert_eq!(qc_vals[8], "LINE_A");

    // Verify .microbial.tsv detected Mycoplasma_test
    let mic_txt = fs::read_to_string(dir.join("t1/sample.microbial.tsv")).unwrap();
    assert!(
        mic_txt.contains("Mycoplasma_test"),
        "expected Mycoplasma_test in .microbial.tsv:\n{mic_txt}"
    );

    // 2. Run `langur quant --batch -d test.gann` on 3 samples (S1_A, S2_A replicate, S3_B)
    let samples_dir = dir.join("cohort_samples");
    let batch_csv = dir.join("batch_forensic.csv");
    fs::write(
        &batch_csv,
        format!(
            "sample,r1,out_prefix\n\
             S1_A,{},{}\n\
             S2_A,{},{}\n\
             S3_B,{},{}\n",
            fq_a.display(),
            samples_dir.join("S1_A").display(),
            fq_a.display(),
            samples_dir.join("S2_A").display(),
            fq_b.display(),
            samples_dir.join("S3_B").display(),
        ),
    )
    .unwrap();

    let st_batch = Command::new(langur_bin())
        .args(["-t", "2", "quant", "--no-apa", "-x"])
        .arg(&idx)
        .args(["-d"])
        .arg(&gann_path)
        .args(["--batch"])
        .arg(&batch_csv)
        .output()
        .expect("run quant --batch -d");
    assert!(
        st_batch.status.success(),
        "quant --batch -d failed: {}",
        String::from_utf8_lossy(&st_batch.stderr)
    );
    let batch_qc = fs::read_to_string(dir.join("cohort_qc.tsv")).unwrap();
    assert!(
        batch_qc.contains("\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\t"),
        "batch cohort_qc.tsv missing forensic columns:\n{batch_qc}"
    );
    assert!(batch_qc.contains("Confirmed_Match\tLINE_A"));
    assert!(batch_qc.contains("Confirmed_Match\tLINE_B"));

    // 3. Feed the sample directory directly into `langur cohort-qc`!
    let cqc_out = dir.join("cross_assay/study");
    let st_cqc = Command::new(langur_bin())
        .args(["cohort-qc", "--kinship-min-dp", "5", "--min-shared-sites", "15", "-o"])
        .arg(&cqc_out)
        .args(["-i"])
        .arg(&samples_dir)
        .output()
        .expect("run langur cohort-qc");
    assert!(
        st_cqc.status.success(),
        "langur cohort-qc failed: {}",
        String::from_utf8_lossy(&st_cqc.stderr)
    );

    let cqc_tbl = fs::read_to_string(dir.join("cross_assay/study.cohort_qc.tsv")).unwrap();
    let kin_tbl = fs::read_to_string(dir.join("cross_assay/study.cohort_kinship.tsv")).unwrap();
    let swap_tbl = fs::read_to_string(dir.join("cross_assay/study.cohort_swaps.tsv")).unwrap();

    assert!(
        cqc_tbl.lines().count() == 4 && cqc_tbl.contains("\tRNA-seq\t25"),
        "unexpected study.cohort_qc.tsv:\n{cqc_tbl}"
    );
    assert!(
        kin_tbl.contains("S1_A\tS2_A\t25\t0\t25\t1.0000\t") && kin_tbl.contains("\tSame_Donor_or_CellLine"),
        "expected S1_A vs S2_A Same_Donor_or_CellLine in study.cohort_kinship.tsv:\n{kin_tbl}"
    );
    assert!(
        kin_tbl.contains("S1_A\tS3_B\t25\t") && kin_tbl.contains("\tDistinct"),
        "expected S1_A vs S3_B Distinct in study.cohort_kinship.tsv:\n{kin_tbl}"
    );
    assert!(
        swap_tbl.contains("S1_A\tS2_A\t"),
        "expected S1_A vs S2_A flagged in study.cohort_swaps.tsv:\n{swap_tbl}"
    );
}

#[test]
fn test_cli_qc_alignment_free_smoke_and_determinism() {
    use genomics_core::io::bgzf::BGZF_EOF_BLOCK;
    use genomics_qc::cohort::CANONICAL_QC_COLUMNS;

    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();

    // Synthesize a small PE FASTQ pair
    let r1 = dir.join("reads_R1.fastq");
    let r2 = dir.join("reads_R2.fastq");
    let mut fq1 = String::new();
    let mut fq2 = String::new();
    let seq1 = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
    let seq2 = "TGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCA";
    let qual = "I".repeat(seq1.len());
    for i in 0..40 {
        fq1.push_str(&format!("@r{i}/1\n{seq1}\n+\n{qual}\n"));
        fq2.push_str(&format!("@r{i}/2\n{seq2}\n+\n{qual}\n"));
    }
    fs::write(&r1, &fq1).unwrap();
    fs::write(&r2, &fq2).unwrap();

    // Run `langur qc` at -t 1 and -t 4 and verify all 4 outputs + strict bit-identity
    let out_t1 = dir.join("t1/sample_qc");
    let out_t4 = dir.join("t4/sample_qc");
    for (t, out_p) in [("1", &out_t1), ("4", &out_t4)] {
        let st = Command::new(langur_bin())
            .args([
                "qc",
                "-1",
                r1.to_str().unwrap(),
                "-2",
                r2.to_str().unwrap(),
                "-o",
                out_p.to_str().unwrap(),
                "--sample-name",
                "SMOKE_PE",
                "--max-reads",
                "1000",
                "--assay",
                "rna",
                "--min-bq",
                "20",
                "-t",
                t,
            ])
            .output()
            .expect("run langur qc");
        assert!(
            st.status.success(),
            "langur qc -t {t} failed: {}",
            String::from_utf8_lossy(&st.stderr)
        );
    }

    for ext in [".qc.tsv", ".fp_sites.tsv.gz", ".fingerprint.tsv", ".microbial.tsv"] {
        let b1 = fs::read(dir.join(format!("t1/sample_qc{ext}"))).unwrap();
        let b4 = fs::read(dir.join(format!("t4/sample_qc{ext}"))).unwrap();
        assert!(!b1.is_empty(), "langur qc output {ext} must be non-empty");
        assert_eq!(b1, b4, "langur qc output {ext} differed between -t 1 and -t 4");
    }

    // Verify SAMv1 BGZF EOF marker on .fp_sites.tsv.gz
    let fp_gz = fs::read(dir.join("t1/sample_qc.fp_sites.tsv.gz")).unwrap();
    assert!(
        fp_gz.ends_with(&BGZF_EOF_BLOCK),
        "langur qc .fp_sites.tsv.gz missing 28-byte SAMv1 BGZF EOF block"
    );

    // Verify 2-line horizontal .qc.tsv starting with canonical columns and sample name
    let qc_txt = fs::read_to_string(dir.join("t1/sample_qc.qc.tsv")).unwrap();
    let lines: Vec<&str> = qc_txt.lines().collect();
    assert_eq!(lines.len(), 2, "expected 2-line horizontal .qc.tsv:\n{qc_txt}");
    let hdrs: Vec<&str> = lines[0].split('\t').collect();
    let vals: Vec<&str> = lines[1].split('\t').collect();
    assert_eq!(&hdrs[..10], &CANONICAL_QC_COLUMNS);
    assert_eq!(vals[0], "SMOKE_PE");

    // Verify `-2` and `--interleaved` conflict cleanly
    let st_conflict = Command::new(langur_bin())
        .args([
            "qc",
            "-1",
            r1.to_str().unwrap(),
            "-2",
            r2.to_str().unwrap(),
            "--interleaved",
            "-o",
            dir.join("bad/out").to_str().unwrap(),
        ])
        .output()
        .expect("run langur qc conflict");
    assert!(!st_conflict.status.success(), "-2 and --interleaved must conflict");
}
