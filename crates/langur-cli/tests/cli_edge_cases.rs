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
fn test_cli_delta_rejects_out_of_range_fixed_dispersion() {
    let dir = std::env::temp_dir().join(format!("langur_cli_delta_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let p1 = dir.join("a1.psi");
    let p2 = dir.join("b1.psi");
    let body = "Gene\tNode\tCoord\tStrand\tType\tPsi\tCI_Width\tCI_Lo,Hi\tTotal_Reads\tComplexity\tEntropy\tInc_Paths\tExc_Paths\tEdges\tInf_Var\n\
                G1\t1\tchr1:100-200\t+\tCE\t0.50\t0.1\t0.4,0.6\t50.0\tK1\t0.5\t1-2:0.5\t1-3:0.5\t1-2:25.0\t0.002\n";
    fs::write(&p1, body).unwrap();
    fs::write(&p2, body).unwrap();

    for bad_phi in ["0.0", "1.0", "1.5", "-0.2"] {
        let out = Command::new(langur_bin())
            .args(["delta", "-a"])
            .arg(&p1)
            .args(["-b"])
            .arg(&p2)
            .arg(format!("--fixed-dispersion={bad_phi}"))
            .arg("-o")
            .arg(dir.join("out"))
            .output()
            .expect("run langur delta");
        assert!(
            !out.status.success(),
            "delta --fixed-dispersion {bad_phi} must exit non-zero"
        );
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            stderr.contains("fixed-dispersion"),
            "expected --fixed-dispersion diagnostic, got: {stderr}"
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
