//! End-to-end CLI binary integration test exercising all 7 unified `spurfowl` subcommands:
//! `index`, `inspect-index`, `build-db` (`.gann v1`), `inspect-db`, `profile` (paired `-1/-2`,
//! `--emit-profile`, `.fp_sites.tsv.gz`, unified `.qc.tsv`, and `--interleaved -` stdin piping),
//! `compare` (both raw FASTQs and `.sprof` checkpoints), and `cohort-qc` (both cross-assay
//! `.fp_sites.tsv.gz`/`.qc.tsv` merge and WES batch + CNV PoN + `-t 1` vs `-t 8` bitwise determinism).

use flate2::read::MultiGzDecoder;
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::process::{Command, Stdio};
use tempfile::tempdir;
use spurfowl_core::seq::revcomp;
use spurfowl_core::sim::{
    apply_deletion, apply_mnv, apply_snv, emit_uniform_pe_reads, Rng64,
};

fn spurfowl_bin() -> &'static str {
    env!("CARGO_BIN_EXE_spurfowl")
}

fn read_gz_to_string(path: &std::path::Path) -> String {
    let f = File::open(path).unwrap_or_else(|e| panic!("open {}: {e}", path.display()));
    let mut gz = MultiGzDecoder::new(f);
    let mut s = String::new();
    gz.read_to_string(&mut s).unwrap();
    s
}

#[test]
fn test_cli_all_subcommands_stdin_sprof_and_determinism() {
    let dir = tempdir().unwrap();

    // 1. Create synthetic reference FASTA, capture BED, GTF, and annotation inputs
    let mut chr1 = Rng64::new(42_001).random_dna(10_000);
    // Inject a 10-codon coding gene at 1501..1530 (ATG ... TAA) on + strand
    chr1[1500..1530].copy_from_slice(b"ATGGCTGAACAGGTAAAGCCGTTTGGTTAA");
    let chr2 = Rng64::new(42_002).random_dna(8_000);

    let fa_path = dir.path().join("ref.fa");
    {
        let mut w = BufWriter::new(File::create(&fa_path).unwrap());
        writeln!(w, ">chr1\n{}", std::str::from_utf8(&chr1).unwrap()).unwrap();
        writeln!(w, ">chr2\n{}", std::str::from_utf8(&chr2).unwrap()).unwrap();
        w.flush().unwrap();
    }
    let bed_path = dir.path().join("targets.bed");
    {
        let mut w = BufWriter::new(File::create(&bed_path).unwrap());
        writeln!(w, "chr1\t1400\t1900\tGENE1").unwrap();
        writeln!(w, "chr1\t4000\t4600\tGENE2").unwrap();
        writeln!(w, "chr2\t1500\t2100\tGENE3").unwrap();
        w.flush().unwrap();
    }
    let gtf_path = dir.path().join("genes.gtf");
    {
        let mut w = BufWriter::new(File::create(&gtf_path).unwrap());
        writeln!(w, "chr1\tTEST\texon\t1501\t1530\t.\t+\t.\tgene_id \"G1\"; gene_name \"GENE1\"; transcript_id \"ENST1\"; tag \"MANE_Select\";").unwrap();
        writeln!(w, "chr1\tTEST\tCDS\t1501\t1527\t.\t+\t0\tgene_id \"G1\"; gene_name \"GENE1\"; transcript_id \"ENST1\";").unwrap();
        writeln!(w, "chr1\tTEST\tstop_codon\t1528\t1530\t.\t+\t0\tgene_id \"G1\"; gene_name \"GENE1\"; transcript_id \"ENST1\";").unwrap();
        w.flush().unwrap();
    }

    // 2. `spurfowl index` (also tests automatic parent dir creation!)
    let sidx_path = dir.path().join("idx_dir/panel.sidx");
    let st = Command::new(spurfowl_bin())
        .args([
            "index",
            "--fasta",
            fa_path.to_str().unwrap(),
            "--bed",
            bed_path.to_str().unwrap(),
            "-k",
            "17",
            "-o",
            sidx_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        st.status.success(),
        "spurfowl index failed: {}",
        String::from_utf8_lossy(&st.stderr)
    );
    assert!(sidx_path.exists());

    // 2b. `spurfowl inspect-index --verify-crc`
    let st_iidx = Command::new(spurfowl_bin())
        .args([
            "inspect-index",
            "-x",
            sidx_path.to_str().unwrap(),
            "--verify-crc",
        ])
        .output()
        .unwrap();
    assert!(
        st_iidx.status.success(),
        "spurfowl inspect-index failed: {}",
        String::from_utf8_lossy(&st_iidx.stderr)
    );
    let iidx_stdout = String::from_utf8_lossy(&st_iidx.stdout);
    assert!(iidx_stdout.contains("Spurfowl .sidx v3"), "unexpected inspect-index output: {iidx_stdout}");
    assert!(iidx_stdout.contains("CRC32 verified"), "expected CRC32 verified: {iidx_stdout}");

    // 3. `spurfowl build-db` (canonical `.gann v1`) + `spurfowl inspect-db --verify-crc`
    let gnomad_path = dir.path().join("gnomad.tsv");
    {
        let mut w = BufWriter::new(File::create(&gnomad_path).unwrap());
        writeln!(w, "chrom\tpos\tref\talt\taf_popmax").unwrap();
        for off in (0..240u32).step_by(12) {
            let p = 1520 + off;
            let rb = chr1[(p - 1) as usize] as char;
            let ab = if rb == 'A' { 'G' } else { 'A' };
            writeln!(w, "chr1\t{p}\t{rb}\t{ab}\t0.40").unwrap();
        }
        w.flush().unwrap();
    }
    let gann_path = dir.path().join("db_dir/panel.gann");
    let st = Command::new(spurfowl_bin())
        .args([
            "build-db",
            "-x",
            sidx_path.to_str().unwrap(),
            "--gnomad",
            gnomad_path.to_str().unwrap(),
            "-o",
            gann_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        st.status.success(),
        "spurfowl build-db failed: {}",
        String::from_utf8_lossy(&st.stderr)
    );

    let st = Command::new(spurfowl_bin())
        .args([
            "inspect-db",
            "-d",
            gann_path.to_str().unwrap(),
            "-x",
            sidx_path.to_str().unwrap(),
            "--verify-crc",
        ])
        .output()
        .unwrap();
    assert!(st.status.success(), "inspect-db failed: {}", String::from_utf8_lossy(&st.stderr));
    let inspect_stdout = String::from_utf8_lossy(&st.stdout);
    assert!(inspect_stdout.contains("genomics-rs .gann v1"), "expected .gann v1 format label: {inspect_stdout}");
    assert!(inspect_stdout.contains("CRC32 OK"));
    assert!(inspect_stdout.contains("mismatches=0"));

    // 4. Synthesize Normal & Tumor paired FASTQs:
    //    - Germline het SNV at chr1:1650 (0-based 1649, in BOTH normal and tumor)
    //    - Somatic missense MNV at chr1:1513..1514 (0-based 1512, GT->AA inside GENE1 CDS!)
    //    - Somatic 6-bp deletion at chr1:4250 (0-based 4249)
    let germ_alt = if chr1[1649] == b'A' { b'G' } else { b'A' };
    let norm_chr1 = apply_snv(&chr1, 1649, germ_alt);

    let tum_chr1_mnv = apply_mnv(&norm_chr1, 1512, b"AA");
    let tum_chr1 = apply_deletion(&tum_chr1_mnv, 4249, 6);

    let n_r1 = dir.path().join("norm_r1.fq");
    let n_r2 = dir.path().join("norm_r2.fq");
    let t_r1 = dir.path().join("tum_r1.fq");
    let t_r2 = dir.path().join("tum_r2.fq");
    {
        let mut nw1 = BufWriter::new(File::create(&n_r1).unwrap());
        let mut nw2 = BufWriter::new(File::create(&n_r2).unwrap());
        emit_uniform_pe_reads(&mut nw1, &mut nw2, "NR1", &chr1, 1380, 1800, 25, 100, 170, None);
        emit_uniform_pe_reads(&mut nw1, &mut nw2, "NA1", &norm_chr1, 1385, 1805, 25, 100, 170, None);
        emit_uniform_pe_reads(&mut nw1, &mut nw2, "NR2", &chr1, 4050, 4450, 40, 100, 170, None);
        emit_uniform_pe_reads(&mut nw1, &mut nw2, "NC2", &chr2, 1550, 1950, 40, 100, 170, None);
        nw1.flush().unwrap();
        nw2.flush().unwrap();

        let mut tw1 = BufWriter::new(File::create(&t_r1).unwrap());
        let mut tw2 = BufWriter::new(File::create(&t_r2).unwrap());
        emit_uniform_pe_reads(&mut tw1, &mut tw2, "TR1", &chr1, 1380, 1800, 25, 100, 170, None);
        emit_uniform_pe_reads(&mut tw1, &mut tw2, "TA1", &tum_chr1, 1385, 1805, 25, 100, 170, None);
        emit_uniform_pe_reads(&mut tw1, &mut tw2, "TR2", &chr1, 4050, 4450, 25, 100, 170, None);
        emit_uniform_pe_reads(&mut tw1, &mut tw2, "TA2", &tum_chr1, 4055, 4455, 25, 100, 170, None);
        emit_uniform_pe_reads(&mut tw1, &mut tw2, "TC2", &chr2, 1550, 1950, 40, 100, 170, None);
        tw1.flush().unwrap();
        tw2.flush().unwrap();
    }

    // 5. `spurfowl profile` at -t 1 AND -t 8 with `--emit-profile` -> verify ALL outputs & bitwise parity!
    let t_out_t1 = dir.path().join("prof_t1/TUM");
    let t_out_t8 = dir.path().join("prof_t8/TUM");
    let tum_sprof = dir.path().join("checkpoints/tum.sprof");
    let norm_sprof = dir.path().join("checkpoints/norm.sprof");

    let st1 = Command::new(spurfowl_bin())
        .args([
            "-t", "1", "profile",
            "-x", sidx_path.to_str().unwrap(),
            "-d", gann_path.to_str().unwrap(),
            "--gtf", gtf_path.to_str().unwrap(),
            "--mode", "germline",
            "-1", t_r1.to_str().unwrap(),
            "-2", t_r2.to_str().unwrap(),
            "--emit-profile", tum_sprof.to_str().unwrap(),
            "-o", t_out_t1.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(st1.status.success(), "profile -t 1 failed: {}", String::from_utf8_lossy(&st1.stderr));

    let st8 = Command::new(spurfowl_bin())
        .args([
            "-t", "8", "profile",
            "-x", sidx_path.to_str().unwrap(),
            "-d", gann_path.to_str().unwrap(),
            "--gtf", gtf_path.to_str().unwrap(),
            "--mode", "germline",
            "-1", t_r1.to_str().unwrap(),
            "-2", t_r2.to_str().unwrap(),
            "-o", t_out_t8.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(st8.status.success(), "profile -t 8 failed: {}", String::from_utf8_lossy(&st8.stderr));

    // Check every expected output file exists (including `.fp_sites.tsv.gz`) and `-t 1 == -t 8` bitwise!
    for suf in [
        ".variants.vcf.gz",
        ".variants.tsv.gz",
        ".fp_sites.tsv.gz",
        ".cnv.tsv.gz",
        ".cnv.segments.tsv",
        ".cnv.focal.tsv",
        ".msi.tsv",
        ".tmb.tsv",
        ".qc.tsv",
    ] {
        let p1 = dir.path().join(format!("prof_t1/TUM{suf}"));
        let p8 = dir.path().join(format!("prof_t8/TUM{suf}"));
        assert!(p1.exists(), "missing output {suf}");
        if suf.ends_with(".gz") {
            assert_eq!(read_gz_to_string(&p1), read_gz_to_string(&p8), "determinism mismatch on {suf}");
        } else {
            assert_eq!(std::fs::read_to_string(&p1).unwrap(), std::fs::read_to_string(&p8).unwrap(), "determinism mismatch on {suf}");
        }
    }
    // Verify unified `.qc.tsv` starts with exact 10 canonical columns
    let tum_qc = std::fs::read_to_string(dir.path().join("prof_t1/TUM.qc.tsv")).unwrap();
    assert!(
        tum_qc.starts_with("Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\t"),
        "Unified .qc.tsv must start with the 10 canonical leading columns:\n{tum_qc}"
    );
    // Verify `.fp_sites.tsv.gz` has bare chrom schema & SAMv1 BGZF 28-byte EOF block
    let fp_raw = std::fs::read(dir.path().join("prof_t1/TUM.fp_sites.tsv.gz")).unwrap();
    const BGZF_EOF: [u8; 28] = [
        0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02,
        0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    ];
    assert!(fp_raw.ends_with(&BGZF_EOF), ".fp_sites.tsv.gz must end with SAMv1 BGZF EOF");
    let fp_txt = read_gz_to_string(&dir.path().join("prof_t1/TUM.fp_sites.tsv.gz"));
    assert!(fp_txt.starts_with("Chrom\tPos\tGT\tVAF\tDP\n"));
    assert!(fp_txt.contains("\n1\t1520\t"), "Expected bare chrom `1` in .fp_sites.tsv.gz:\n{fp_txt}");

    // Emit normal checkpoint with --keep-singletons!
    let st_n = Command::new(spurfowl_bin())
        .args([
            "-t", "4", "profile",
            "-x", sidx_path.to_str().unwrap(),
            "-d", gann_path.to_str().unwrap(),
            "--keep-singletons",
            "-1", n_r1.to_str().unwrap(),
            "-2", n_r2.to_str().unwrap(),
            "--emit-profile", norm_sprof.to_str().unwrap(),
            "-o", dir.path().join("prof_norm/NORM").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(st_n.status.success(), "normal profile failed: {}", String::from_utf8_lossy(&st_n.stderr));

    // 6. Test `--interleaved -` stdin piping (0 temp FASTQ on disk!)
    let mut interleaved_buf = Vec::new();
    for i in 0..30usize {
        let pos = 1420 + i * 8;
        let s1 = &chr1[pos..pos + 100];
        let s2 = revcomp(&chr1[pos + 70..pos + 170]);
        let q = "I".repeat(100);
        writeln!(interleaved_buf, "@INT_{i}/1\n{}\n+\n{q}", std::str::from_utf8(s1).unwrap()).unwrap();
        writeln!(interleaved_buf, "@INT_{i}/2\n{}\n+\n{q}", std::str::from_utf8(&s2).unwrap()).unwrap();
    }
    let stdin_out = dir.path().join("stdin_run/PIPE");
    let mut child = Command::new(spurfowl_bin())
        .args([
            "-t", "2", "profile",
            "-x", sidx_path.to_str().unwrap(),
            "-1", "-",
            "--interleaved",
            "-o", stdin_out.to_str().unwrap(),
        ])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.as_mut().unwrap().write_all(&interleaved_buf).unwrap();
    let out_pipe = child.wait_with_output().unwrap();
    assert!(
        out_pipe.status.success(),
        "--interleaved - stdin failed: {}",
        String::from_utf8_lossy(&out_pipe.stderr)
    );
    let pipe_qc = std::fs::read_to_string(dir.path().join("stdin_run/PIPE.qc.tsv")).unwrap();
    assert!(pipe_qc.contains("\t30\t100.00\t"), "Expected 30 mapped stdin fragments in QC: {pipe_qc}");

    // 7. `spurfowl compare` from raw FASTQs vs `spurfowl compare` from `.sprof` checkpoints -> exact parity!
    let som_fq = dir.path().join("som_fq/PAIR");
    let som_tp = dir.path().join("som_tp/PAIR");
    let st_sfq = Command::new(spurfowl_bin())
        .args([
            "-t", "4", "compare",
            "-x", sidx_path.to_str().unwrap(),
            "-d", gann_path.to_str().unwrap(),
            "--gtf", gtf_path.to_str().unwrap(),
            "--tumor-r1", t_r1.to_str().unwrap(),
            "--tumor-r2", t_r2.to_str().unwrap(),
            "--normal-r1", n_r1.to_str().unwrap(),
            "--normal-r2", n_r2.to_str().unwrap(),
            "-o", som_fq.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(st_sfq.status.success(), "compare FASTQ failed: {}", String::from_utf8_lossy(&st_sfq.stderr));

    let st_stp = Command::new(spurfowl_bin())
        .args([
            "-t", "4", "compare",
            "-x", sidx_path.to_str().unwrap(),
            "-d", gann_path.to_str().unwrap(),
            "--gtf", gtf_path.to_str().unwrap(),
            "--tumor-profile", tum_sprof.to_str().unwrap(),
            "--normal-profile", norm_sprof.to_str().unwrap(),
            "-o", som_tp.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(st_stp.status.success(), "compare .sprof failed: {}", String::from_utf8_lossy(&st_stp.stderr));

    let vcf_fq = read_gz_to_string(&dir.path().join("som_fq/PAIR.somatic.vcf.gz"));
    let vcf_tp = read_gz_to_string(&dir.path().join("som_tp/PAIR.somatic.vcf.gz"));
    assert_eq!(vcf_fq, vcf_tp, "FASTQ somatic VCF and .sprof compare VCF must be identical!");
    assert!(
        vcf_fq.lines().any(|l| l.starts_with("chr1\t1513\t") && l.contains("SCLASS=Somatic") && l.contains("GENE=GENE1") && l.contains("HGVSP=p.V5K")),
        "Expected somatic MNV at chr1:1513 annotated as GENE1 p.V5K:\n{vcf_fq}"
    );
    assert!(
        vcf_fq.lines().any(|l| l.starts_with("chr1\t42") && l.contains("SCLASS=Somatic")),
        "Expected somatic 6-bp deletion near chr1:4250:\n{vcf_fq}"
    );
    assert!(
        vcf_fq.lines().any(|l| l.starts_with("chr1\t1650\t") && l.contains("SCLASS=Germline")),
        "Expected germline SNV at chr1:1650 vetoed as Germline:\n{vcf_fq}"
    );
    assert!(dir.path().join("som_tp/PAIR.somatic.tmb.tsv").exists());
    assert!(dir.path().join("som_tp/PAIR.somatic.cnv.tsv.gz").exists());

    // 8a. `spurfowl cohort-qc` cross-assay scatter/gather mode (zero -x/-d!) merging TUM + NORM `.fp_sites.tsv.gz` & `.qc.tsv`!
    let coh_merge_out = dir.path().join("cohort_merge/run");
    let st_cm = Command::new(spurfowl_bin())
        .args([
            "-t", "4", "cohort-qc",
            "-i",
            t_out_t1.to_str().unwrap(),
            dir.path().join("prof_norm/NORM").to_str().unwrap(),
            "--min-shared-sites", "10",
            "-o", coh_merge_out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(st_cm.status.success(), "cohort-qc cross-assay merge failed: {}", String::from_utf8_lossy(&st_cm.stderr));
    let cm_qc = std::fs::read_to_string(dir.path().join("cohort_merge/run.cohort_qc.tsv")).unwrap();
    assert!(cm_qc.contains("TUM\t") && cm_qc.contains("NORM\t"), "missing samples in cohort_qc.tsv:\n{cm_qc}");
    let cm_kin = std::fs::read_to_string(dir.path().join("cohort_merge/run.cohort_kinship.tsv")).unwrap();
    assert!(cm_kin.contains("Same_Donor_or_CellLine"), "TUM & NORM must match cross-assay kinship:\n{cm_kin}");
    let cm_swaps = std::fs::read_to_string(dir.path().join("cohort_merge/run.cohort_swaps.tsv")).unwrap();
    assert!(cm_swaps.contains("Same_Donor_or_CellLine"), "Expected matched pair in cohort_swaps.tsv:\n{cm_swaps}");

    // 8b. `spurfowl cohort-qc` WES batch + CNV PoN mode with capitalized `Sample` header, sample named `sample1`, and mixed FASTQ + .sprof!
    let manifest_path = dir.path().join("cohort.tsv");
    {
        let mut w = BufWriter::new(File::create(&manifest_path).unwrap());
        writeln!(w, "Sample\tR1\tR2").unwrap();
        writeln!(w, "sample1\t{}\t{}", t_r1.display(), t_r2.display()).unwrap();
        writeln!(w, "sample2_sprof\t{}\t.", norm_sprof.display()).unwrap();
        w.flush().unwrap();
    }
    let coh_prefix = dir.path().join("cohort_out/wes");
    let st_coh = Command::new(spurfowl_bin())
        .args([
            "-t", "4", "cohort-qc",
            "-x", sidx_path.to_str().unwrap(),
            "-d", gann_path.to_str().unwrap(),
            "-s", manifest_path.to_str().unwrap(),
            "-o", coh_prefix.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(st_coh.status.success(), "cohort-qc batch failed: {}", String::from_utf8_lossy(&st_coh.stderr));
    let coh_sum = std::fs::read_to_string(dir.path().join("cohort_out/wes.cohort_qc.tsv")).unwrap();
    assert!(coh_sum.contains("sample1\t"), "sample1 must NOT be skipped by manifest parser!");
    assert!(coh_sum.contains("sample2_sprof\t"));
    let kin = std::fs::read_to_string(dir.path().join("cohort_out/wes.cohort_kinship.tsv")).unwrap();
    assert!(kin.contains("Same_Donor_or_CellLine"), "Tumor & Normal in cohort must match kinship: {kin}");
    assert!(dir.path().join("cohort_out/wes.cohort_swaps.tsv").exists());
    assert!(dir.path().join("cohort_out/wes.cohort_cnv_pon.tsv").exists());

    // 9. True multi-chunk (-t 1 vs -t 4, --chunk-size 16) full byte-for-byte VCF & QC determinism!
    let det1 = dir.path().join("det_t1/S");
    let det4 = dir.path().join("det_t4/S");
    for (th, outp) in [("1", &det1), ("4", &det4)] {
        let st = Command::new(spurfowl_bin())
            .args([
                "-t", th, "profile",
                "-x", sidx_path.to_str().unwrap(),
                "-d", gann_path.to_str().unwrap(),
                "--mode", "germline",
                "--chunk-size", "16",
                "-1", t_r1.to_str().unwrap(),
                "-2", t_r2.to_str().unwrap(),
                "-o", outp.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(st.status.success(), "multi-chunk -t {th} failed: {}", String::from_utf8_lossy(&st.stderr));
    }
    assert_eq!(
        read_gz_to_string(&dir.path().join("det_t1/S.variants.vcf.gz")),
        read_gz_to_string(&dir.path().join("det_t4/S.variants.vcf.gz")),
        "Multi-chunk -t 1 and -t 4 VCFs must be byte-for-byte identical!"
    );
    let det_qc = std::fs::read_to_string(dir.path().join("det_t1/S.qc.tsv")).unwrap();
    assert!(
        det_qc.contains("\tNA\tNA\t") && det_qc.contains("Arena_Dropped_Reads"),
        "Germline QC must report NA TMB and Arena_Dropped_Reads:\n{det_qc}"
    );
    let som_fq_qc = std::fs::read_to_string(dir.path().join("som_fq/PAIR.somatic.qc.tsv")).unwrap();
    let som_tp_qc = std::fs::read_to_string(dir.path().join("som_tp/PAIR.somatic.qc.tsv")).unwrap();
    assert!(som_fq_qc.contains("\ttrue\t"), "FASTQ compare QC must mark Normal_Probe_Verified=true:\n{som_fq_qc}");
    assert!(som_tp_qc.contains("\tfalse\t"), "Checkpoint compare QC must mark Normal_Probe_Verified=false:\n{som_tp_qc}");

    // 10. CLI argument validation & error exit codes
    let st_bad_mode = Command::new(spurfowl_bin())
        .args(["profile", "-x", sidx_path.to_str().unwrap(), "--mode", "paired", "-1", t_r1.to_str().unwrap(), "-o", dir.path().join("bad/X").to_str().unwrap()])
        .output()
        .unwrap();
    assert!(!st_bad_mode.status.success(), "--mode paired must be rejected in `profile`");

    let st_bad_t = Command::new(spurfowl_bin())
        .args(["-t", "0", "inspect-db", "-d", gann_path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(!st_bad_t.status.success(), "-t 0 must be rejected");

    let st_bad_vaf = Command::new(spurfowl_bin())
        .args(["profile", "-x", sidx_path.to_str().unwrap(), "--min-vaf", "1.5", "-1", t_r1.to_str().unwrap(), "-o", dir.path().join("bad/Y").to_str().unwrap()])
        .output()
        .unwrap();
    assert!(!st_bad_vaf.status.success(), "--min-vaf 1.5 must be rejected");

    // 11. `.gann` REF mismatch guard: build a corrupted gnomAD DB with wrong REF bases -> must fail inspect-db & profile without --force-db, succeed with --force-db!
    let bad_gnomad = dir.path().join("bad_gnomad.tsv");
    {
        let mut w = BufWriter::new(File::create(&bad_gnomad).unwrap());
        writeln!(w, "chrom\tpos\tref\talt\taf_popmax").unwrap();
        for pos in (1501..1580).step_by(3) {
            // Deliberately supply wrong REF base relative to chr1
            let actual = chr1[(pos - 1) as usize] as char;
            let wrong = if actual == 'A' { 'C' } else { 'A' };
            let alt = if wrong == 'G' { 'T' } else { 'G' };
            writeln!(w, "chr1\t{pos}\t{wrong}\t{alt}\t0.30").unwrap();
        }
        w.flush().unwrap();
    }
    let bad_gann = dir.path().join("bad_ref.gann");
    let st_bdb = Command::new(spurfowl_bin())
        .args(["build-db", "-x", sidx_path.to_str().unwrap(), "--gnomad", bad_gnomad.to_str().unwrap(), "-o", bad_gann.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(st_bdb.status.success());
    let st_ins = Command::new(spurfowl_bin())
        .args(["inspect-db", "-d", bad_gann.to_str().unwrap(), "-x", sidx_path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(!st_ins.status.success(), "inspect-db must fail on mismatched .gann REF bases");
    let st_force = Command::new(spurfowl_bin())
        .args([
            "profile",
            "-x", sidx_path.to_str().unwrap(),
            "-d", bad_gann.to_str().unwrap(),
            "--force-db",
            "-1", t_r1.to_str().unwrap(),
            "-2", t_r2.to_str().unwrap(),
            "-o", dir.path().join("force_ok/F").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(st_force.status.success(), "--force-db must override REF mismatch check: {}", String::from_utf8_lossy(&st_force.stderr));

    // 12. Default built-in forensic QC (no `-d`): verifies built-in DepMap + Mycoplasma/viral/vector
    //     QC runs automatically with `-t 1 == -t 4` determinism, `--no-qc` opts out cleanly, and
    //     `.variants.vcf.gz` is 100% bit-identical between default built-in QC and `--no-qc`!
    let bqc1 = dir.path().join("builtin_qc_t1/S");
    let bqc4 = dir.path().join("builtin_qc_t4/S");
    let noqc = dir.path().join("no_qc/S");
    for (th, outp, extra) in [
        ("1", &bqc1, None),
        ("4", &bqc4, None),
        ("4", &noqc, Some("--no-qc")),
    ] {
        let mut args = vec![
            "-t", th, "profile",
            "-x", sidx_path.to_str().unwrap(),
            "--mode", "germline",
            "-1", t_r1.to_str().unwrap(),
            "-2", t_r2.to_str().unwrap(),
            "-o", outp.to_str().unwrap(),
        ];
        if let Some(flag) = extra {
            args.push(flag);
        }
        let st = Command::new(spurfowl_bin()).args(&args).output().unwrap();
        assert!(st.status.success(), "builtin/no-qc run failed: {}", String::from_utf8_lossy(&st.stderr));
    }
    // Default built-in QC emits `.fingerprint.tsv`, `.microbial.tsv`, and `.fp_sites.tsv.gz` deterministically
    assert!(dir.path().join("builtin_qc_t1/S.fingerprint.tsv").exists());
    assert!(dir.path().join("builtin_qc_t1/S.microbial.tsv").exists());
    assert!(dir.path().join("builtin_qc_t1/S.fp_sites.tsv.gz").exists());
    assert_eq!(
        std::fs::read_to_string(dir.path().join("builtin_qc_t1/S.qc.tsv")).unwrap(),
        std::fs::read_to_string(dir.path().join("builtin_qc_t4/S.qc.tsv")).unwrap(),
        "Built-in QC .qc.tsv must be identical across -t 1 vs -t 4"
    );
    assert_eq!(
        std::fs::read_to_string(dir.path().join("builtin_qc_t1/S.microbial.tsv")).unwrap(),
        std::fs::read_to_string(dir.path().join("builtin_qc_t4/S.microbial.tsv")).unwrap(),
        "Built-in QC .microbial.tsv must be identical across -t 1 vs -t 4"
    );
    assert_eq!(
        read_gz_to_string(&dir.path().join("builtin_qc_t1/S.variants.vcf.gz")),
        read_gz_to_string(&dir.path().join("no_qc/S.variants.vcf.gz")),
        "Default built-in QC must keep .variants.vcf.gz 100% bit-identical to --no-qc"
    );
    // `--no-qc` skips `.fingerprint.tsv` & `.microbial.tsv` and marks Skipped in `.qc.tsv`
    assert!(!dir.path().join("no_qc/S.fingerprint.tsv").exists());
    assert!(!dir.path().join("no_qc/S.microbial.tsv").exists());
    let noqc_tsv = std::fs::read_to_string(dir.path().join("no_qc/S.qc.tsv")).unwrap();
    assert!(
        noqc_tsv.contains("\tSkipped\tSkipped\t.\tSkipped\t"),
        "Expected Skipped QC fields with --no-qc:\n{noqc_tsv}"
    );
}

#[test]
fn test_cli_qc_subcommand_outputs_and_determinism() {
    let dir = tempdir().unwrap();

    // Synthesize a small paired-end FASTQ pair
    let seq1 = Rng64::new(99_001).random_dna(150);
    let seq2 = Rng64::new(99_002).random_dna(150);
    let r1 = dir.path().join("sample_R1.fq");
    let r2 = dir.path().join("sample_R2.fq");
    {
        let mut w1 = BufWriter::new(File::create(&r1).unwrap());
        let mut w2 = BufWriter::new(File::create(&r2).unwrap());
        let s1 = std::str::from_utf8(&seq1).unwrap();
        let s2 = std::str::from_utf8(&seq2).unwrap();
        let q = "I".repeat(150);
        for i in 0..64usize {
            writeln!(w1, "@READ_{i}/1\n{s1}\n+\n{q}").unwrap();
            writeln!(w2, "@READ_{i}/2\n{s2}\n+\n{q}").unwrap();
        }
        w1.flush().unwrap();
        w2.flush().unwrap();
    }

    let out_t1 = dir.path().join("qc_t1/SAMP");
    let out_t4 = dir.path().join("qc_t4/SAMP");
    for (th, outp) in [("1", &out_t1), ("4", &out_t4)] {
        let st = Command::new(spurfowl_bin())
            .args([
                "-t",
                th,
                "qc",
                "-1",
                r1.to_str().unwrap(),
                "-2",
                r2.to_str().unwrap(),
                "--max-reads",
                "1000",
                "--assay",
                "dna",
                "--min-bq",
                "20",
                "--sample-name",
                "TEST_QC",
                "-o",
                outp.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(
            st.status.success(),
            "spurfowl qc -t {th} failed: {}",
            String::from_utf8_lossy(&st.stderr)
        );
    }

    const BGZF_EOF: [u8; 28] = [
        0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02,
        0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    ];

    for suf in [".qc.tsv", ".fp_sites.tsv.gz", ".fingerprint.tsv", ".microbial.tsv"] {
        let p1 = dir.path().join(format!("qc_t1/SAMP{suf}"));
        let p4 = dir.path().join(format!("qc_t4/SAMP{suf}"));
        assert!(p1.exists(), "missing spurfowl qc output {suf}");
        if suf.ends_with(".gz") {
            let raw = std::fs::read(&p1).unwrap();
            assert!(raw.ends_with(&BGZF_EOF), "{suf} must end with SAMv1 BGZF EOF");
            assert_eq!(
                read_gz_to_string(&p1),
                read_gz_to_string(&p4),
                "spurfowl qc determinism mismatch on {suf}"
            );
        } else {
            assert_eq!(
                std::fs::read_to_string(&p1).unwrap(),
                std::fs::read_to_string(&p4).unwrap(),
                "spurfowl qc determinism mismatch on {suf}"
            );
        }
    }

    let qc_tsv = std::fs::read_to_string(dir.path().join("qc_t1/SAMP.qc.tsv")).unwrap();
    assert!(
        qc_tsv.starts_with(
            "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status"
        ),
        "Unexpected .qc.tsv header:\n{qc_tsv}"
    );
    assert!(qc_tsv.contains("\nTEST_QC\t64\t"), "Expected sample name and 64 pairs:\n{qc_tsv}");

    let fp_txt = read_gz_to_string(&dir.path().join("qc_t1/SAMP.fp_sites.tsv.gz"));
    assert!(fp_txt.starts_with("Chrom\tPos\tGT\tVAF\tDP\n"), "Unexpected .fp_sites.tsv.gz:\n{fp_txt}");

    // Also verify invalid --assay is rejected
    let st_bad = Command::new(spurfowl_bin())
        .args([
            "qc",
            "-1",
            r1.to_str().unwrap(),
            "--assay",
            "invalid",
            "-o",
            dir.path().join("qc_bad/S").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!st_bad.status.success(), "invalid --assay must fail");
}

#[test]
fn test_cli_build_db_gtf_subtracts_spliced_junction_kmers() {
    use spurfowl_core::microbial::for_each_sampled_canonical_kmer;
    use spurfowl_core::sann::{unpack_microbial_kmer, MmapAnn};
    use std::collections::HashSet;

    let dir = tempdir().unwrap();

    // 1. Human reference with 2 exons separated by a 200 bp intron
    let human_chr1 = Rng64::new(77_101).random_dna(500);
    let exon1 = &human_chr1[50..100]; // 1-based 51..=100 (50 bp)
    let exon2 = &human_chr1[300..350]; // 1-based 301..=350 (50 bp)
    let mut spliced_tx = Vec::with_capacity(100);
    spliced_tx.extend_from_slice(exon1);
    spliced_tx.extend_from_slice(exon2);

    // Distinct mouse-only contig that does not match human genome or transcript
    let mouse_unique = Rng64::new(77_202).random_dna(80);

    let human_fa = dir.path().join("human.fa");
    {
        let mut w = BufWriter::new(File::create(&human_fa).unwrap());
        writeln!(w, ">chr1\n{}", std::str::from_utf8(&human_chr1).unwrap()).unwrap();
        w.flush().unwrap();
    }
    let human_gtf = dir.path().join("human.gtf");
    {
        let mut w = BufWriter::new(File::create(&human_gtf).unwrap());
        writeln!(w, "chr1\tTEST\texon\t51\t100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";").unwrap();
        writeln!(w, "chr1\tTEST\texon\t301\t350\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";").unwrap();
        w.flush().unwrap();
    }
    let mouse_fa = dir.path().join("mouse.fa");
    {
        let mut w = BufWriter::new(File::create(&mouse_fa).unwrap());
        writeln!(w, ">spliced_homolog\n{}", std::str::from_utf8(&spliced_tx).unwrap()).unwrap();
        writeln!(w, ">mouse_unique\n{}", std::str::from_utf8(&mouse_unique).unwrap()).unwrap();
        w.flush().unwrap();
    }
    let manifest = dir.path().join("microbial.tsv");
    {
        let mut w = BufWriter::new(File::create(&manifest).unwrap());
        writeln!(w, "Name\tCategory\tAccession\tFasta_Path").unwrap();
        writeln!(w, "Mus_musculus\tCrossSpecies\tGRCm39\t{}", mouse_fa.display()).unwrap();
        w.flush().unwrap();
    }

    // 2. Run `spurfowl build-db` WITHOUT --gtf and WITH --gtf (stride-shift 0 => keep all 25-mers)
    let db_no_gtf = dir.path().join("no_gtf.gann");
    let st_no = Command::new(spurfowl_bin())
        .args([
            "-t", "2", "build-db",
            "--fasta", human_fa.to_str().unwrap(),
            "--microbial-manifest", manifest.to_str().unwrap(),
            "--microbial-stride-shift", "0",
            "-o", db_no_gtf.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(st_no.status.success(), "build-db without --gtf failed: {}", String::from_utf8_lossy(&st_no.stderr));

    let db_with_gtf = dir.path().join("with_gtf.gann");
    let st_gtf = Command::new(spurfowl_bin())
        .args([
            "-t", "2", "build-db",
            "--fasta", human_fa.to_str().unwrap(),
            "--gtf", human_gtf.to_str().unwrap(),
            "--microbial-manifest", manifest.to_str().unwrap(),
            "--microbial-stride-shift", "0",
            "-o", db_with_gtf.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(st_gtf.status.success(), "build-db with --gtf failed: {}", String::from_utf8_lossy(&st_gtf.stderr));

    let ann_no = MmapAnn::open(&db_no_gtf).unwrap();
    let ann_gtf = MmapAnn::open(&db_with_gtf).unwrap();

    let kmers_no: HashSet<u64> = ann_no
        .microbial_kmers()
        .iter()
        .map(|&e| unpack_microbial_kmer(e))
        .collect();
    let kmers_gtf: HashSet<u64> = ann_gtf
        .microbial_kmers()
        .iter()
        .map(|&e| unpack_microbial_kmer(e))
        .collect();

    // Collect the exact 24 exon-exon junction-spanning 25-mers (indices 26..74 of spliced_tx)
    let mut junction_kmers = Vec::new();
    for_each_sampled_canonical_kmer(&spliced_tx[26..74], 25, 0, |k| junction_kmers.push(k));
    assert_eq!(junction_kmers.len(), 24);

    let junc_in_no = junction_kmers.iter().filter(|k| kmers_no.contains(k)).count();
    let junc_in_gtf = junction_kmers.iter().filter(|k| kmers_gtf.contains(k)).count();
    assert!(
        junc_in_no > 0,
        "without --gtf, spliced exon-exon junction k-mers should remain in mouse DB (got 0)"
    );
    assert_eq!(
        junc_in_gtf, 0,
        "with --gtf, ALL spliced human exon-exon junction k-mers must be subtracted (remaining={junc_in_gtf})"
    );
    assert!(
        !kmers_gtf.is_empty(),
        "with --gtf, unique mouse-only k-mers must still be retained"
    );
    assert!(kmers_no.len() > kmers_gtf.len());
}

#[test]
fn test_cli_build_msi_pon_gann_section_profile_and_determinism() {
    let dir = tempdir().unwrap();

    // Build a 6-target index with 25-bp A-homopolymers (BAT-25-like)
    let mut chr1 = Rng64::new(99001).random_dna(6000);
    let mut bed = String::new();
    let mut hp_starts = Vec::new();
    for m in 0..6usize {
        let s = 300 + m * 700;
        let hp = s + 150;
        chr1[hp - 1] = b'C';
        chr1[hp..hp + 25].fill(b'A');
        chr1[hp + 25] = b'G';
        hp_starts.push(hp);
        bed.push_str(&format!("chr1\t{}\t{}\tBAT25_{m}\n", s - 1, s + 399));
    }
    let fa_p = dir.path().join("ref.fa");
    let bed_p = dir.path().join("targets.bed");
    std::fs::write(&fa_p, format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap())).unwrap();
    std::fs::write(&bed_p, &bed).unwrap();

    let sidx_p = dir.path().join("msi.sidx");
    let st_idx = Command::new(spurfowl_bin())
        .args([
            "-t", "2", "index",
            "--fasta", fa_p.to_str().unwrap(),
            "--bed", bed_p.to_str().unwrap(),
            "--no-decoys",
            "-o", sidx_p.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(st_idx.status.success(), "index failed: {}", String::from_utf8_lossy(&st_idx.stderr));

    // Helper to synthesize clean normal reads or 25%-purity BAT-25 -5bp contracted tumor reads
    let write_reads = |r1p: &std::path::Path, r2p: &std::path::Path, frac_del5: f64| {
        let mut w1 = BufWriter::new(File::create(r1p).unwrap());
        let mut w2 = BufWriter::new(File::create(r2p).unwrap());
        let q = "I".repeat(120);
        let mut rid = 0u64;
        for &hp in &hp_starts {
            let mut del5_seq = Vec::new();
            del5_seq.extend_from_slice(&chr1[..hp]);
            del5_seq.extend_from_slice(&chr1[hp + 5..]);
            for k in 0..40usize {
                let is_del = (k as f64 / 40.0) < frac_del5;
                let src = if is_del { &del5_seq } else { &chr1 };
                let p = hp - 60 + (k % 20) * 2;
                let s1 = &src[p..p + 120];
                let s2 = revcomp(&src[p + 10..p + 130]);
                writeln!(w1, "@r{rid}/1\n{}\n+\n{q}", std::str::from_utf8(s1).unwrap()).unwrap();
                writeln!(w2, "@r{rid}/2\n{}\n+\n{q}", std::str::from_utf8(&s2).unwrap()).unwrap();
                rid += 1;
            }
        }
    };

    // Emit 6 normal .sprof checkpoints
    let n_r1 = dir.path().join("norm_1.fq");
    let n_r2 = dir.path().join("norm_2.fq");
    write_reads(&n_r1, &n_r2, 0.0);
    let mut sprof_args: Vec<String> = Vec::new();
    for ni in 0..6usize {
        let sp = dir.path().join(format!("norm_{ni}.sprof"));
        let st = Command::new(spurfowl_bin())
            .args([
                "-t", "2", "profile",
                "-x", sidx_p.to_str().unwrap(),
                "-1", n_r1.to_str().unwrap(),
                "-2", n_r2.to_str().unwrap(),
                "--no-dedup", "--no-adapter-trim", "--no-qc",
                "--emit-profile", sp.to_str().unwrap(),
                "-o", dir.path().join(format!("n_out_{ni}/N")).to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(st.status.success(), "normal profile failed: {}", String::from_utf8_lossy(&st.stderr));
        sprof_args.push(sp.to_str().unwrap().to_owned());
    }

    // 1. Run `spurfowl build-msi-pon` -> .msipon.tsv.gz
    let pon_prefix = dir.path().join("panel_pon");
    let mut cmd = Command::new(spurfowl_bin());
    cmd.args([
        "build-msi-pon",
        "-x", sidx_p.to_str().unwrap(),
        "--min-dp", "20",
        "--min-normals", "5",
        "-o", pon_prefix.to_str().unwrap(),
        "--inputs",
    ]);
    cmd.args(&sprof_args);
    let st_pon = cmd.output().unwrap();
    assert!(st_pon.status.success(), "build-msi-pon failed: {}", String::from_utf8_lossy(&st_pon.stderr));
    let pon_gz = dir.path().join("panel_pon.msipon.tsv.gz");
    assert!(pon_gz.exists(), "expected panel_pon.msipon.tsv.gz");

    // 2. Embed into .gann via `build-db --msi-pon` and verify via `inspect-db --verify-crc`
    let gann_p = dir.path().join("panel.gann");
    let st_db = Command::new(spurfowl_bin())
        .args([
            "build-db",
            "-x", sidx_p.to_str().unwrap(),
            "--msi-pon", pon_gz.to_str().unwrap(),
            "-o", gann_p.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(st_db.status.success(), "build-db --msi-pon failed: {}", String::from_utf8_lossy(&st_db.stderr));
    let st_insp = Command::new(spurfowl_bin())
        .args(["inspect-db", "-d", gann_p.to_str().unwrap(), "--verify-crc"])
        .output()
        .unwrap();
    assert!(st_insp.status.success(), "inspect-db failed: {}", String::from_utf8_lossy(&st_insp.stderr));
    let insp_stdout = String::from_utf8_lossy(&st_insp.stdout);
    assert!(insp_stdout.contains("MSI PoN Loci:    6"), "Expected MSI PoN Loci: 6 in inspect-db:\n{insp_stdout}");

    // 3. Profile a 25%-purity BAT-25 -5bp contracted tumor with standalone `--msi-pon` across -t 1, 4, 8
    let t_r1 = dir.path().join("tum25_1.fq");
    let t_r2 = dir.path().join("tum25_2.fq");
    write_reads(&t_r1, &t_r2, 0.25);
    for t in [1usize, 4, 8] {
        let st_t = Command::new(spurfowl_bin())
            .args([
                "-t", &t.to_string(), "profile",
                "-x", sidx_p.to_str().unwrap(),
                "--msi-pon", pon_gz.to_str().unwrap(),
                "--mode", "somatic",
                "--no-dedup", "--no-adapter-trim", "--no-qc",
                "-1", t_r1.to_str().unwrap(),
                "-2", t_r2.to_str().unwrap(),
                "-o", dir.path().join(format!("tum_t{t}/T")).to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(st_t.status.success(), "profile --msi-pon -t {t} failed: {}", String::from_utf8_lossy(&st_t.stderr));
    }
    let msi_t1 = std::fs::read_to_string(dir.path().join("tum_t1/T.msi.tsv")).unwrap();
    let msi_t4 = std::fs::read_to_string(dir.path().join("tum_t4/T.msi.tsv")).unwrap();
    let msi_t8 = std::fs::read_to_string(dir.path().join("tum_t8/T.msi.tsv")).unwrap();
    assert_eq!(
        msi_t1.matches("\ttrue\n").count(),
        6,
        "PoN-guided 25%-purity BAT-25 tumor must mark all 6 loci unstable:\n{msi_t1}"
    );
    assert_eq!(msi_t1, msi_t4, "-t 1 vs -t 4 mismatch on .msi.tsv");
    assert_eq!(msi_t1, msi_t8, "-t 1 vs -t 8 mismatch on .msi.tsv");
    let qc_t1 = std::fs::read_to_string(dir.path().join("tum_t1/T.qc.tsv")).unwrap();
    let qc_t4 = std::fs::read_to_string(dir.path().join("tum_t4/T.qc.tsv")).unwrap();
    let qc_t8 = std::fs::read_to_string(dir.path().join("tum_t8/T.qc.tsv")).unwrap();
    assert!(qc_t1.contains("\tMSI_High\t"), "Expected MSI_High in .qc.tsv:\n{qc_t1}");
    assert_eq!(qc_t1, qc_t4, "-t 1 vs -t 4 mismatch on .qc.tsv");
    assert_eq!(qc_t1, qc_t8, "-t 1 vs -t 8 mismatch on .qc.tsv");

    // 4. Also confirm embedded `.gann` SECTION_MSI_PON works without standalone `--msi-pon`
    let st_g = Command::new(spurfowl_bin())
        .args([
            "-t", "4", "profile",
            "-x", sidx_p.to_str().unwrap(),
            "-d", gann_p.to_str().unwrap(),
            "--mode", "somatic",
            "--no-dedup", "--no-adapter-trim",
            "-1", t_r1.to_str().unwrap(),
            "-2", t_r2.to_str().unwrap(),
            "-o", dir.path().join("tum_gann/T").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(st_g.status.success(), "profile -d with embedded MSI PoN failed: {}", String::from_utf8_lossy(&st_g.stderr));
    let msi_gann = std::fs::read_to_string(dir.path().join("tum_gann/T.msi.tsv")).unwrap();
    assert_eq!(
        msi_gann.matches("\ttrue\n").count(),
        6,
        "Embedded .gann SECTION_MSI_PON must mark all 6 loci unstable:\n{msi_gann}"
    );
    let qc_gann = std::fs::read_to_string(dir.path().join("tum_gann/T.qc.tsv")).unwrap();
    assert!(qc_gann.contains("\tMSI_High\t"), "Embedded .gann SECTION_MSI_PON must call MSI_High:\n{qc_gann}");

    // 5. P2-SF-P2-2: Verify `build-msi-pon` resolves manifest-relative paths against
    //    `manifest.parent()` and deduplicates canonicalized `.sprof` inputs without inflating
    //    `N_Normals` or collapsing empirical SD.
    let sub_dir = dir.path().join("rel_manifest_dir");
    std::fs::create_dir_all(&sub_dir).unwrap();
    let rel_manifest = sub_dir.join("normals_rel.tsv");
    {
        let mut mf = std::fs::File::create(&rel_manifest).unwrap();
        writeln!(mf, "sample\tpath").unwrap();
        for n in 0..6usize {
            // Relative path from `rel_manifest_dir/` back up to `dir.path()`
            writeln!(mf, "N{n}\t../norm_{n}.sprof").unwrap();
        }
        // Intentionally duplicate norm_0 and norm_1 inside manifest!
        writeln!(mf, "N0_dup\t../norm_0.sprof").unwrap();
        writeln!(mf, "N1_dup\t../norm_1.sprof").unwrap();
    }
    let pon_dedup_gz = dir.path().join("dedup.msipon.tsv.gz");
    let st_dedup = Command::new(spurfowl_bin())
        .args([
            "build-msi-pon",
            "-x", sidx_p.to_str().unwrap(),
            // Also pass norm_0 and norm_2 via --inputs to test cross-source deduplication!
            "--inputs",
            sprof_args[0].as_str(),
            sprof_args[2].as_str(),
            "--manifest", rel_manifest.to_str().unwrap(),
            "--min-dp", "15",
            "--min-normals", "5",
            "-o", pon_dedup_gz.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        st_dedup.status.success(),
        "build-msi-pon relative manifest + dedup failed: {}",
        String::from_utf8_lossy(&st_dedup.stderr)
    );
    let dedup_stderr = String::from_utf8_lossy(&st_dedup.stderr);
    assert!(
        dedup_stderr.contains("skipped 4 duplicate .sprof input(s); using 6 unique normal(s)"),
        "Expected duplicate-input warning in stderr:\n{dedup_stderr}"
    );
    let dedup_entries = spurfowl_core::sann::read_msi_pon_tsv(&pon_dedup_gz).unwrap();
    assert_eq!(dedup_entries.len(), 6);
    assert!(
        dedup_entries.iter().all(|e| e.n_normals == 6),
        "N_Normals must equal 6 unique normals (never inflated to 10): {:?}",
        dedup_entries
    );
}
