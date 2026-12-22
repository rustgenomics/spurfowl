//! Comprehensive end-to-end synthetic WES test suite verifying every core `spurfowl` pillar:
//! 1. `.sidx` padded-target + whole-genome competitive decoy (*PMS2* vs *PMS2CL* pseudogene protection)
//! 2. Single-pass streaming PCR duplicate collapsing & UMI preservation
//! 3. DNA-specific statistical models: zero A>G penalty, FFPE C>T `F1R2` bias, 8-oxoG G>T `F2R1` bias
//! 4. Active-region local haplotype assembly + Pair-HMM: 2-bp MNV, 15-bp deletion, 36-bp ITD
//! 5. Zero-FASTA GTF2.2 ORF / `c.` & `p.` HGVS / canonical ±1-2 bp splice-site / 50-nt EJC NMD
//! 6. Paired Tumor-Normal somatic calling, focal Amp/HomDel CNV, MSI-High, TMB, Sex QC, & Microbial screen

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use tempfile::tempdir;
use spurfowl_core::biomarkers::{compute_capture_qc, compute_msi, compute_tmb, infer_dna_sex};
use spurfowl_core::cnv::{call_cnv_and_purity, CnvPonBaseline};
use spurfowl_core::compare::{run_paired_somatic, PairedSomaticConfig, SomaticClass};
use spurfowl_core::index::{build_index_from_memory, IndexBuildConfig, MmapIndex, TargetIntervalInput};
use spurfowl_core::microbial::summarize_microbial;
use spurfowl_core::orf::{CodingConsequence, OrfAnnotator};
use spurfowl_core::pileup::{run_single_pass_profile, ProfileConfig};
use spurfowl_core::seq::revcomp;
use spurfowl_core::sann::{bind_sann_to_sidx, build_sann_from_files, BuildDbConfig, MmapAnn};
use spurfowl_core::variants::{call_variants, CallingMode, VariantCallConfig};

/// Deterministic LCG pseudo-random DNA generator (non-repetitive, high-complexity sequence).
fn gen_dna(seed: u64, len: usize) -> Vec<u8> {
    const BASES: [u8; 4] = *b"ACGT";
    let mut s = seed ^ 0x9E37_79B9_7F4A_7C15;
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        out.push(BASES[((s >> 33) & 3) as usize]);
    }
    out
}

fn write_pe_reads(
    r1_w: &mut BufWriter<File>,
    r2_w: &mut BufWriter<File>,
    name: &str,
    frag: &[u8],
    read_len: usize,
    is_f1r2: bool,
    q_char: u8,
) {
    assert!(frag.len() >= read_len);
    let left = &frag[..read_len];
    let right_rc = revcomp(&frag[frag.len() - read_len..]);
    let qual = vec![q_char; read_len];
    let (s1, s2) = if is_f1r2 {
        (left, right_rc.as_slice())
    } else {
        (right_rc.as_slice(), left)
    };
    writeln!(r1_w, "@{name}").unwrap();
    r1_w.write_all(s1).unwrap();
    writeln!(r1_w, "\n+").unwrap();
    r1_w.write_all(&qual).unwrap();
    writeln!(r1_w).unwrap();

    writeln!(r2_w, "@{name}").unwrap();
    r2_w.write_all(s2).unwrap();
    writeln!(r2_w, "\n+").unwrap();
    r2_w.write_all(&qual).unwrap();
    writeln!(r2_w).unwrap();
}

/// Emit paired-end reads spanning a target region of `chrom_seq` with varied start positions
/// (so each molecule has unique 5' coordinates and survives PCR deduplication).
#[allow(clippy::too_many_arguments)]
fn emit_uniform_pe_coverage(
    r1_w: &mut BufWriter<File>,
    r2_w: &mut BufWriter<File>,
    prefix: &str,
    chrom_seq: &[u8],
    region_start0: usize,
    region_end0: usize,
    depth_pairs: usize,
    read_len: usize,
    frag_len: usize,
    force_f1r2: Option<bool>,
) {
    let span = region_end0.saturating_sub(region_start0).max(1);
    for i in 0..depth_pairs {
        let offset = (i * 7) % span.max(1);
        let s = (region_start0 + offset).min(chrom_seq.len().saturating_sub(frag_len));
        let frag = &chrom_seq[s..s + frag_len];
        let f1r2 = force_f1r2.unwrap_or(i % 2 == 0);
        write_pe_reads(
            r1_w,
            r2_w,
            &format!("{prefix}_{i}"),
            frag,
            read_len,
            f1r2,
            b'I', // Phred 40
        );
    }
}

#[test]
fn test_spurfowl_end_to_end_wes_suite() {
    let dir = tempdir().unwrap();

    // --- 1. Build synthetic human-like genome with targets, pseudogene decoy, MSI tracts, and chrX/chrY ---
    let mut chr1 = gen_dna(101, 25_000);
    let mut chr7 = gen_dna(707, 15_000);
    let chr17 = gen_dna(1717, 10_000);
    let chrx = gen_dna(2323, 8_000);
    let chry = gen_dna(2424, 8_000);

    // Plant realistic non-repetitive coding exons on chr1 for gene `TEST1` (exon1: 1001..=1300, exon2: 2001..=2300)
    // Start codon ATG at 1001..1003, deterministic non-stop high-complexity codons throughout exon1 & exon2
    const SENSE_CODONS: [&[u8; 3]; 16] = [
        b"GCT", b"GAC", b"GAA", b"TTC", b"GGT", b"CAC", b"ATC", b"AAG",
        b"CTG", b"AAC", b"CCG", b"CAG", b"CGT", b"AGC", b"ACC", b"GTG",
    ];
    let mut clean_cds = Vec::new();
    clean_cds.extend_from_slice(b"ATG");
    let mut cseed = 424242u64;
    for _ in 0..99 {
        cseed = cseed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        clean_cds.extend_from_slice(SENSE_CODONS[((cseed >> 33) & 15) as usize]);
    }
    chr1[1000..1300].copy_from_slice(&clean_cds);
    // Canonical donor splice site GT at 1301..1302 (+1/+2 downstream of exon1)
    chr1[1300] = b'G';
    chr1[1301] = b'T';
    // Plant high-complexity coding codons in exon2
    for pos in (2000..2300).step_by(3) {
        cseed = cseed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        chr1[pos..pos + 3].copy_from_slice(SENSE_CODONS[((cseed >> 33) & 15) as usize]);
    }
    // Set specific reference bases at test positions inside exon1 (1-based):
    // 1) pos 1061 (0-based 1060): A (will mutate A>G -> verify ZERO RNA-editing penalty!)
    chr1[1060] = b'A';
    // 2) pos 1091 (0-based 1090): C (FFPE F1R2-only C>T artifact -> must be filtered!)
    chr1[1090] = b'C';
    // 3) pos 1121 (0-based 1120): G (8-oxoG F2R1-only G>T artifact -> must be filtered!)
    chr1[1120] = b'G';
    // 4) pos 1151..1152 (0-based 1150..1152): GT (BRAF V600K style 2-bp MNV GT>AA!)
    chr1[1150] = b'G';
    chr1[1151] = b'T';
    // 5) pos 1181 (0-based 1180): C (CAG -> TAG nonsense PTC >50nt upstream of exon1-exon2 EJC -> NMD!)
    chr1[1180..1183].copy_from_slice(b"CAG");
    // 6) pos 1241 (0-based 1240): G (shared germline het SNP G>A -> Germline in paired somatic!)
    chr1[1240] = b'G';

    // Plant PMS2 target on chr7 (1001..=1600) AND its 98%-identical off-target pseudogene PMS2CL at 10001..=10600!
    let pms2_seq = chr7[1000..1600].to_vec();
    let mut pms2cl_seq = pms2_seq.clone();
    // 4 paralog-specific substitutions in PMS2CL
    for &off in &[120usize, 240, 360, 480] {
        pms2cl_seq[off] = match pms2cl_seq[off] {
            b'A' => b'G',
            b'G' => b'A',
            b'C' => b'T',
            _ => b'C',
        };
    }
    chr7[10000..10600].copy_from_slice(&pms2cl_seq);

    // Plant 6 informative 14-bp homopolymer MSI tracts on chr1 (targets spaced 1000 bp apart)
    let mut msi_target_starts = Vec::new();
    for m in 0..6 {
        let base_s = 6000 + m * 1000;
        msi_target_starts.push(base_s);
        for k in 0..14 {
            chr1[base_s + 150 + k] = b'A';
        }
    }

    // Plant target intervals (capture BED):
    // - TEST1 exon1 (chr1:1001-1300), exon2 (chr1:2001-2300)
    // - EGFR-like exon for 15-bp deletion (chr1:3501-3900)
    // - FLT3-like exon for 36-bp ITD (chr1:4701-5100)
    // - 6 MSI targets (chr1:6001..11300)
    // - CDKN2A (chr1:13001-13600, will be homozygously deleted in tumor!)
    // - PMS2 (chr7:1001-1600; note PMS2CL at 10001-10600 is OUTSIDE capture BED!)
    // - ERBB2 (chr17:1001-1600, will be focally amplified 6x in tumor!)
    // - chrX non-PAR & chrY targets for Sex QC
    let targets = vec![
        TargetIntervalInput { chrom: "chr1".into(), start_1based: 1001, end_1based: 1300, gene_name: "TEST1".into() },
        TargetIntervalInput { chrom: "chr1".into(), start_1based: 2001, end_1based: 2300, gene_name: "TEST1".into() },
        TargetIntervalInput { chrom: "chr1".into(), start_1based: 3501, end_1based: 3900, gene_name: "EGFR".into() },
        TargetIntervalInput { chrom: "chr1".into(), start_1based: 4701, end_1based: 5100, gene_name: "FLT3".into() },
        TargetIntervalInput { chrom: "chr1".into(), start_1based: 6001, end_1based: 6300, gene_name: "MSI1".into() },
        TargetIntervalInput { chrom: "chr1".into(), start_1based: 7001, end_1based: 7300, gene_name: "MSI2".into() },
        TargetIntervalInput { chrom: "chr1".into(), start_1based: 8001, end_1based: 8300, gene_name: "MSI3".into() },
        TargetIntervalInput { chrom: "chr1".into(), start_1based: 9001, end_1based: 9300, gene_name: "MSI4".into() },
        TargetIntervalInput { chrom: "chr1".into(), start_1based: 10001, end_1based: 10300, gene_name: "MSI5".into() },
        TargetIntervalInput { chrom: "chr1".into(), start_1based: 11001, end_1based: 11300, gene_name: "MSI6".into() },
        TargetIntervalInput { chrom: "chr1".into(), start_1based: 13001, end_1based: 13600, gene_name: "CDKN2A".into() },
        TargetIntervalInput { chrom: "chr1".into(), start_1based: 15001, end_1based: 15600, gene_name: "CTRL1".into() },
        TargetIntervalInput { chrom: "chr1".into(), start_1based: 17001, end_1based: 17600, gene_name: "CTRL2".into() },
        TargetIntervalInput { chrom: "chr7".into(), start_1based: 1001, end_1based: 1600, gene_name: "PMS2".into() },
        TargetIntervalInput { chrom: "chr17".into(), start_1based: 1001, end_1based: 1600, gene_name: "ERBB2".into() },
        TargetIntervalInput { chrom: "chr17".into(), start_1based: 4001, end_1based: 4600, gene_name: "CTRL17".into() },
        TargetIntervalInput { chrom: "chrX".into(), start_1based: 1001, end_1based: 1600, gene_name: "DMD".into() },
        TargetIntervalInput { chrom: "chrY".into(), start_1based: 1001, end_1based: 1600, gene_name: "SRY".into() },
    ];

    let chrom_seqs = vec![
        ("chr1".to_owned(), chr1.clone()),
        ("chr7".to_owned(), chr7.clone()),
        ("chr17".to_owned(), chr17.clone()),
        ("chrX".to_owned(), chrx.clone()),
        ("chrY".to_owned(), chry.clone()),
    ];

    let sidx_path = dir.path().join("test.sidx");
    let build_cfg = IndexBuildConfig {
        minimizer_k: 17,
        minimizer_w: 8,
        target_pad_bp: 200,
        enable_decoys: true,
        decoy_min_hits: 2,
        ..IndexBuildConfig::default()
    };
    let stats = build_index_from_memory(&chrom_seqs, &targets, &sidx_path, &build_cfg).unwrap();
    assert!(stats.num_decoys >= 1, "PMS2CL competitive decoy must be automatically extracted");
    assert!(stats.num_msi_loci >= 6, "All 6 planted MSI homopolymers must be indexed");

    let idx = MmapIndex::open(&sidx_path).unwrap();
    assert_eq!(idx.header().num_targets as usize, targets.len());

    // --- 2. Write synthetic GTF2.2 for zero-FASTA ORF / HGVS / splice / NMD annotation ---
    let gtf_path = dir.path().join("test.gtf");
    {
        let mut g = File::create(&gtf_path).unwrap();
        writeln!(g, "chr1\tTEST\texon\t1001\t1300\t.\t+\t.\tgene_id \"G1\"; gene_name \"TEST1\"; transcript_id \"ENST0001\"; tag \"MANE_Select\";").unwrap();
        writeln!(g, "chr1\tTEST\tCDS\t1001\t1300\t.\t+\t0\tgene_id \"G1\"; gene_name \"TEST1\"; transcript_id \"ENST0001\"; tag \"MANE_Select\";").unwrap();
        writeln!(g, "chr1\tTEST\texon\t2001\t2300\t.\t+\t.\tgene_id \"G1\"; gene_name \"TEST1\"; transcript_id \"ENST0001\"; tag \"MANE_Select\";").unwrap();
        writeln!(g, "chr1\tTEST\tCDS\t2001\t2300\t.\t+\t0\tgene_id \"G1\"; gene_name \"TEST1\"; transcript_id \"ENST0001\"; tag \"MANE_Select\";").unwrap();
    }
    let orf = OrfAnnotator::from_gtf(&gtf_path, &idx).unwrap();
    assert_eq!(orf.num_coding_txs, 1);

    // --- 3. Build `.sann` DB with microbial (Mycoplasma) track ---
    let myco_fa = dir.path().join("myco.fa");
    let myco_genome = gen_dna(99999, 6_000);
    {
        let mut f = File::create(&myco_fa).unwrap();
        writeln!(f, ">Mycoplasma_hyorhinis").unwrap();
        f.write_all(&myco_genome).unwrap();
        writeln!(f).unwrap();
    }
    let manifest_path = dir.path().join("microbial.tsv");
    {
        let mut f = File::create(&manifest_path).unwrap();
        writeln!(f, "Name\tCategory\tAccession\tFasta_Path").unwrap();
        writeln!(f, "Mycoplasma_hyorhinis\tMycoplasma\tNC_014448\t{}", myco_fa.display()).unwrap();
    }
    let human_fa = dir.path().join("human.fa");
    {
        let mut f = BufWriter::new(File::create(&human_fa).unwrap());
        for (cname, cseq) in &chrom_seqs {
            writeln!(f, ">{cname}").unwrap();
            f.write_all(cseq).unwrap();
            writeln!(f).unwrap();
        }
        f.flush().unwrap();
    }
    let sann_path = dir.path().join("test.sann");
    let db_cfg = BuildDbConfig {
        sidx_path: Some(sidx_path.clone()),
        fasta_path: Some(human_fa),
        microbial_manifest_path: Some(manifest_path),
        microbial_stride_shift: 1, // 50% k-mer density for small synthetic genome
        ..BuildDbConfig::default()
    };
    let db_stats = build_sann_from_files(&sann_path, &db_cfg).unwrap();
    assert_eq!(db_stats.num_microbial_taxa, 1);
    assert!(db_stats.num_microbial_kmers > 100);
    let ann = MmapAnn::open(&sann_path).unwrap();
    let binding = bind_sann_to_sidx(&ann, &idx);
    assert_eq!(binding.ref_mismatches, 0);

    // --- 4. Generate Paired Tumor & Normal FASTQs ---
    let tumor_r1 = dir.path().join("tumor_R1.fq");
    let tumor_r2 = dir.path().join("tumor_R2.fq");
    let normal_r1 = dir.path().join("normal_R1.fq");
    let normal_r2 = dir.path().join("normal_R2.fq");

    let mut tr1 = BufWriter::new(File::create(&tumor_r1).unwrap());
    let mut tr2 = BufWriter::new(File::create(&tumor_r2).unwrap());
    let mut nr1 = BufWriter::new(File::create(&normal_r1).unwrap());
    let mut nr2 = BufWriter::new(File::create(&normal_r2).unwrap());

    let read_len = 100usize;
    let frag_len = 170usize;

    // 4a. Baseline diploid coverage on Normal (all targets including CDKN2A, ERBB2, PMS2, MSI, chrY)
    for (ti, t) in targets.iter().enumerate() {
        let cseq = match t.chrom.as_str() {
            "chr1" => &chr1,
            "chr7" => &chr7,
            "chr17" => &chr17,
            "chrX" => &chrx,
            _ => &chry,
        };
        let s0 = (t.start_1based as usize).saturating_sub(50);
        let e0 = (t.end_1based as usize).saturating_sub(120).max(s0 + 10);
        emit_uniform_pe_coverage(&mut nr1, &mut nr2, &format!("N_T{ti}"), cseq, s0, e0, 60, read_len, frag_len, None);
    }
    // Shared germline het SNP on chr1:1241 (G>A) in Normal (~50% VAF)
    let mut chr1_germ = chr1.clone();
    chr1_germ[1240] = b'A';
    emit_uniform_pe_coverage(&mut nr1, &mut nr2, "N_GERM", &chr1_germ, 1130, 1230, 40, read_len, frag_len, None);

    // 4b. Tumor baseline coverage (CNV: CDKN2A HomDel = 0 reads; ERBB2 Amp = 6x reads!)
    for (ti, t) in targets.iter().enumerate() {
        if t.gene_name == "CDKN2A" {
            continue; // Homozygous deletion!
        }
        let cseq = match t.chrom.as_str() {
            "chr1" => &chr1,
            "chr7" => &chr7,
            "chr17" => &chr17,
            "chrX" => &chrx,
            _ => &chry,
        };
        let s0 = (t.start_1based as usize).saturating_sub(50);
        let e0 = (t.end_1based as usize).saturating_sub(120).max(s0 + 10);
        let n_pairs = if t.gene_name == "ERBB2" { 360 } else { 60 };
        emit_uniform_pe_coverage(&mut tr1, &mut tr2, &format!("T_T{ti}"), cseq, s0, e0, n_pairs, read_len, frag_len, None);
    }

    // Inject 25 exact PCR duplicates of one fragment (must be collapsed!)
    let dup_frag = &chr1[1020..1020 + frag_len];
    for d in 0..25 {
        write_pe_reads(&mut tr1, &mut tr2, &format!("T_DUP_{d}"), dup_frag, read_len, true, b'I');
    }

    // Inject off-target PMS2CL pseudogene reads into Tumor (must map to decoy & NOT call false SNPs in PMS2!)
    emit_uniform_pe_coverage(&mut tr1, &mut tr2, "T_PMS2CL", &chr7, 10020, 10420, 80, read_len, frag_len, None);

    // Inject true somatic variants + germline SNP into Tumor:
    // (1) True A>G SNV at chr1:1061 (balanced F1R2/F2R1 -> PASS, ZERO RNA-editing penalty!)
    let mut chr1_ag = chr1.clone();
    chr1_ag[1060] = b'G';
    emit_uniform_pe_coverage(&mut tr1, &mut tr2, "T_AG", &chr1_ag, 970, 1050, 36, read_len, frag_len, None);

    // (2) FFPE C>T artifact at chr1:1091 (100% F1R2 -> MUST be flagged ORIENTATION_BIAS_FFPE!)
    let mut chr1_ffpe = chr1.clone();
    chr1_ffpe[1090] = b'T';
    emit_uniform_pe_coverage(&mut tr1, &mut tr2, "T_FFPE", &chr1_ffpe, 1000, 1080, 24, read_len, frag_len, Some(true));

    // (3) 8-oxoG G>T artifact at chr1:1121 (100% F2R1 -> MUST be flagged ORIENTATION_BIAS_OXOG!)
    let mut chr1_oxog = chr1.clone();
    chr1_oxog[1120] = b'T';
    emit_uniform_pe_coverage(&mut tr1, &mut tr2, "T_OXOG", &chr1_oxog, 1030, 1110, 24, read_len, frag_len, Some(false));

    // (4) BRAF V600K-like 2-bp MNV GT>AA at chr1:1151-1152 (active-region assembly!)
    let mut chr1_mnv = chr1.clone();
    chr1_mnv[1150] = b'A';
    chr1_mnv[1151] = b'A';
    emit_uniform_pe_coverage(&mut tr1, &mut tr2, "T_MNV", &chr1_mnv, 1060, 1140, 36, read_len, frag_len, None);

    // (5) Nonsense PTC CAG>TAG at chr1:1181 (NMD-sensitive >50nt before EJC! Centered so both strands cover 1180)
    let mut chr1_ptc = chr1.clone();
    chr1_ptc[1180] = b'T';
    emit_uniform_pe_coverage(&mut tr1, &mut tr2, "T_PTC", &chr1_ptc, 1050, 1140, 36, read_len, frag_len, None);

    // (6) Shared germline SNP G>A at chr1:1241 in Tumor (must be classified Germline in paired somatic!)
    emit_uniform_pe_coverage(&mut tr1, &mut tr2, "T_GERM", &chr1_germ, 1110, 1200, 36, read_len, frag_len, None);

    // (7) Canonical donor splice-site mutation +1G>A at chr1:1301 (inside ±200 bp padded target!)
    let mut chr1_spl = chr1.clone();
    chr1_spl[1300] = b'A';
    emit_uniform_pe_coverage(&mut tr1, &mut tr2, "T_SPL", &chr1_spl, 1210, 1290, 36, read_len, frag_len, None);

    // (8) 15-bp EGFR ex19del-style deletion at chr1:3651..3665
    let mut chr1_del15 = Vec::new();
    chr1_del15.extend_from_slice(&chr1[..3650]);
    chr1_del15.extend_from_slice(&chr1[3665..]);
    emit_uniform_pe_coverage(&mut tr1, &mut tr2, "T_DEL15", &chr1_del15, 3570, 3630, 36, read_len, frag_len, None);

    // (9) 36-bp FLT3-ITD-style tandem duplication at chr1:4880
    let mut chr1_itd = Vec::new();
    chr1_itd.extend_from_slice(&chr1[..4880]);
    chr1_itd.extend_from_slice(&chr1[4844..4880]); // 36 bp tandem dup
    chr1_itd.extend_from_slice(&chr1[4880..]);
    emit_uniform_pe_coverage(&mut tr1, &mut tr2, "T_ITD36", &chr1_itd, 4790, 4870, 36, read_len, frag_len, None);

    // (10) MSI-High somatic slippage contractions (-2 bp AND -4 bp A-homopolymer deletions,
    //      creating >=3 repeat-length alleles per locus like real MMR-deficient tumors!)
    for &base_s in &msi_target_starts[..4] {
        let mut chr1_msi2 = Vec::new();
        chr1_msi2.extend_from_slice(&chr1[..base_s + 150]);
        chr1_msi2.extend_from_slice(&chr1[base_s + 152..]); // -2 bp contraction
        emit_uniform_pe_coverage(&mut tr1, &mut tr2, &format!("T_MSI2_{base_s}"), &chr1_msi2, base_s + 60, base_s + 120, 22, read_len, frag_len, None);
        let mut chr1_msi4 = Vec::new();
        chr1_msi4.extend_from_slice(&chr1[..base_s + 150]);
        chr1_msi4.extend_from_slice(&chr1[base_s + 154..]); // -4 bp contraction
        emit_uniform_pe_coverage(&mut tr1, &mut tr2, &format!("T_MSI4_{base_s}"), &chr1_msi4, base_s + 60, base_s + 120, 22, read_len, frag_len, None);
    }

    // (11) Mycoplasma contamination reads (unmapped to human -> caught by microbial screen!)
    emit_uniform_pe_coverage(&mut tr1, &mut tr2, "T_MYCO", &myco_genome, 100, 4500, 80, read_len, frag_len, None);

    tr1.flush().unwrap();
    tr2.flush().unwrap();
    nr1.flush().unwrap();
    nr2.flush().unwrap();
    drop((tr1, tr2, nr1, nr2));

    // --- 5. Run single-pass profiling on Tumor and Normal ---
    let t_prof = run_single_pass_profile(
        &idx,
        Some(&ann),
        Some(&binding),
        &ProfileConfig {
            r1: tumor_r1.clone(),
            r2: Some(tumor_r2.clone()),
            ..ProfileConfig::default()
        },
    )
    .unwrap();

    let n_prof = run_single_pass_profile(
        &idx,
        Some(&ann),
        Some(&binding),
        &ProfileConfig {
            r1: normal_r1.clone(),
            r2: Some(normal_r2.clone()),
            ..ProfileConfig::default()
        },
    )
    .unwrap();

    // Verify PCR duplicate collapsing caught our 24 duplicate copies!
    assert!(t_prof.qc.duplicate_fragments >= 24, "Expected >=24 PCR duplicates collapsed, got {}", t_prof.qc.duplicate_fragments);
    // Verify off-target PMS2CL reads were intercepted by the competitive decoy index!
    assert!(t_prof.qc.off_target_decoy_fragments >= 50, "Expected PMS2CL reads intercepted as decoys, got {}", t_prof.qc.off_target_decoy_fragments);

    // --- 6. Verify Single-Sample Tumor-Only Variants & DNA Artifact Models ---
    let tumor_vars = call_variants(
        &idx,
        &t_prof,
        Some(&ann),
        Some(&binding),
        Some(&orf),
        &VariantCallConfig {
            mode: CallingMode::TumorOnly,
            ..VariantCallConfig::default()
        },
    );

    // Check ZERO false-positive calls in PMS2 from PMS2CL pseudogene reads!
    let pms2_fps: Vec<_> = tumor_vars.iter().filter(|v| v.chrom == "chr7" && v.is_pass()).collect();
    assert!(pms2_fps.is_empty(), "PMS2CL decoy leaked false positives into PMS2: {pms2_fps:?}");

    // Check A>G SNV at chr1:1061 is PASS (no RNA-editing penalty!)
    let ag = tumor_vars.iter().find(|v| v.chrom == "chr1" && v.pos == 1061).expect("missing A>G SNV");
    assert!(ag.is_pass(), "A>G DNA variant must NOT be penalized: {:?}", ag.filters);

    // Check FFPE C>T artifact at chr1:1091 is flagged ORIENTATION_BIAS_FFPE!
    let ffpe = tumor_vars.iter().find(|v| v.chrom == "chr1" && v.pos == 1091).expect("missing FFPE site");
    assert!(ffpe.filters.contains(&"ORIENTATION_BIAS_FFPE"), "Expected ORIENTATION_BIAS_FFPE, got {:?}", ffpe.filters);

    // Check 8-oxoG G>T artifact at chr1:1121 is flagged ORIENTATION_BIAS_OXOG!
    let oxog = tumor_vars.iter().find(|v| v.chrom == "chr1" && v.pos == 1121).expect("missing oxoG site");
    assert!(oxog.filters.contains(&"ORIENTATION_BIAS_OXOG"), "Expected ORIENTATION_BIAS_OXOG, got {:?}", oxog.filters);

    // Check 2-bp MNV GT>AA at chr1:1151 is assembled as a single MNV!
    let mnv = tumor_vars.iter().find(|v| v.chrom == "chr1" && v.pos == 1151 && v.var_type == "MNV").expect("missing assembled MNV GT>AA");
    assert_eq!(mnv.ref_allele, "GT");
    assert_eq!(mnv.alt_allele, "AA");
    assert!(mnv.is_pass());

    // Check Nonsense PTC at chr1:1181 is annotated Nonsense_PTC + NMD_Sensitive=true!
    let ptc = tumor_vars.iter().find(|v| v.chrom == "chr1" && v.pos == 1181).expect("missing PTC");
    assert_eq!(ptc.orf.consequence, CodingConsequence::NonsensePtc);
    assert!(ptc.orf.is_nmd_sensitive);

    // Check canonical splice-site +1G>A at chr1:1301 (in ±200 bp target padding!) is called & annotated!
    let spl = tumor_vars.iter().find(|v| v.chrom == "chr1" && v.pos == 1301).expect("missing +1G>A splice variant");
    assert!(spl.is_pass());
    assert_eq!(spl.orf.consequence, CodingConsequence::SpliceSiteCanonical);

    // Check 15-bp deletion at chr1:3650 is assembled!
    let del15 = tumor_vars
        .iter()
        .find(|v| v.chrom == "chr1" && v.var_type == "DEL" && v.ref_allele.len() - v.alt_allele.len() == 15)
        .expect("missing assembled 15-bp deletion");
    assert!(del15.is_pass());

    // Check 36-bp ITD at chr1:4344..4380 is rescued!
    let itd36 = tumor_vars
        .iter()
        .find(|v| v.chrom == "chr1" && (v.var_type == "ITD" || v.var_type == "INS") && v.alt_allele.len().saturating_sub(v.ref_allele.len()) == 36)
        .expect("missing rescued 36-bp ITD");
    assert!(itd36.is_pass());

    // --- 7. Verify Paired Tumor-Normal Somatic Calling, Focal CNV, MSI-High, TMB, Sex QC, Microbial ---
    let paired = run_paired_somatic(
        &idx,
        "TUMOR",
        &t_prof,
        "NORMAL",
        &n_prof,
        Some(&ann),
        Some(&binding),
        Some(&orf),
        &PairedSomaticConfig::default(),
    );

    // Shared germline SNP chr1:1241 must be classified Germline (NOT Somatic!)
    let germ = paired.variants.iter().find(|v| v.base.pos == 1241).unwrap_or_else(|| {
        let positions: Vec<_> = paired.variants.iter().map(|v| (v.base.chrom.as_str(), v.base.pos, v.base.alt_cnt, v.base.dp, v.somatic_class)).collect();
        panic!("missing germline SNP 1241; paired variants = {positions:?}; t_dp={}", t_prof.depth_at(&idx, 0, 1241));
    });
    assert_eq!(germ.somatic_class, SomaticClass::Germline);

    // True somatic A>G at chr1:1061 must be classified Somatic!
    let som_ag = paired.variants.iter().find(|v| v.base.pos == 1061).expect("missing somatic A>G");
    assert_eq!(som_ag.somatic_class, SomaticClass::Somatic);

    // Focal CNV: ERBB2 Focal_Amp & CDKN2A Focal_HomDel!
    assert!(
        paired.cnv.focal_events.iter().any(|e| e.gene == "ERBB2" && e.event_type == "Focal_Amp"),
        "Expected ERBB2 Focal_Amp, got {:?}",
        paired.cnv.focal_events
    );
    assert!(
        paired.cnv.focal_events.iter().any(|e| e.gene == "CDKN2A" && e.event_type == "Focal_HomDel"),
        "Expected CDKN2A Focal_HomDel, got {:?}",
        paired.cnv.focal_events
    );

    // Verify paired MSI-High (4 of 6 loci unstable -> 66.7% >= 10%!)
    assert_eq!(paired.msi.status, "MSI_High", "Expected MSI_High, got {:?}", paired.msi);
    assert!(paired.msi.unstable_loci >= 4);

    // Verify TMB callable bases & non-zero somatic rate
    assert!(paired.tmb.callable_core_bp > 1_000);
    assert!(paired.tmb.pass_somatic_total >= 4);

    // Verify DNA Sex QC (chrY covered -> XY_Male!)
    let sex = infer_dna_sex(&idx, &t_prof, &tumor_vars);
    assert_eq!(sex.inferred_sex, "XY_Male");

    // Verify Capture QC metrics are well-formed
    let cap_qc = compute_capture_qc(&idx, &t_prof, &tumor_vars);
    assert!(cap_qc.mean_target_depth > 15.0);
    assert!(cap_qc.on_target_pct > 50.0);

    // Verify single-sample CNV + PoN API works cleanly
    let pon = CnvPonBaseline::from_matched_normal(&idx, &n_prof);
    let cnv_pon_rep = call_cnv_and_purity(&idx, &t_prof, Some(&pon));
    assert!(!cnv_pon_rep.segments.is_empty());

    // Verify TMB & MSI standalone helpers
    let standalone_tmb = compute_tmb(&idx, &t_prof, None, &tumor_vars, 10, 10);
    assert!(standalone_tmb.callable_core_bp > 1_000);
    let standalone_msi = compute_msi(&idx, &t_prof.msi_counts, None, 15);
    assert_eq!(standalone_msi.status, "MSI_High");

    // Verify Mycoplasma contamination detected cleanly from unmapped reads!
    let mrep = summarize_microbial(Some(&ann), &t_prof.microbial_accum, t_prof.qc.total_fragments);
    assert_eq!(mrep.mycoplasma_status, "Contaminated", "Expected Mycoplasma Contaminated, got {:?}", mrep);
    let _ = Path::new("");
}

#[test]
fn test_thread_determinism_1_vs_4() {
    let dir = tempdir().unwrap();
    let chr1 = gen_dna(314159, 6_000);
    let targets = vec![TargetIntervalInput {
        chrom: "chr1".into(),
        start_1based: 1001,
        end_1based: 2000,
        gene_name: "DET1".into(),
    }];
    let sidx = dir.path().join("det.sidx");
    build_index_from_memory(
        &[("chr1".to_owned(), chr1.clone())],
        &targets,
        &sidx,
        &IndexBuildConfig {
            minimizer_k: 17,
            ..IndexBuildConfig::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&sidx).unwrap();

    let r1p = dir.path().join("r1.fq");
    let r2p = dir.path().join("r2.fq");
    let mut w1 = BufWriter::new(File::create(&r1p).unwrap());
    let mut w2 = BufWriter::new(File::create(&r2p).unwrap());
    emit_uniform_pe_coverage(&mut w1, &mut w2, "REF", &chr1, 950, 1800, 120, 100, 170, None);
    let mut chr1_mut = chr1.clone();
    chr1_mut[1400] = if chr1_mut[1400] == b'A' { b'G' } else { b'A' };
    // Emit reads + intentional cross-chunk duplicates so ProfileConfig::default() wave sizes
    // (different across -t 1 vs -t 4 vs -t 8!) are rigorously tested for exact bitwise determinism!
    emit_uniform_pe_coverage(&mut w1, &mut w2, "REF", &chr1, 1280, 1380, 40, 100, 170, None);
    emit_uniform_pe_coverage(&mut w1, &mut w2, "ALT", &chr1_mut, 1280, 1380, 40, 100, 170, None);
    // Add duplicate fragments across chunk boundaries with slightly higher quality in later chunks
    emit_uniform_pe_coverage(&mut w1, &mut w2, "DUP", &chr1_mut, 1280, 1380, 20, 100, 170, None);
    w1.flush().unwrap();
    w2.flush().unwrap();
    drop((w1, w2));

    let run_with_threads = |n_threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(n_threads)
            .build()
            .unwrap();
        pool.install(|| {
            // Deliberately use `ProfileConfig::default().chunks_per_wave` (which varies with n_threads!)
            let p = run_single_pass_profile(
                &idx,
                None,
                None,
                &ProfileConfig {
                    r1: r1p.clone(),
                    r2: Some(r2p.clone()),
                    chunk_size: 16,
                    ..ProfileConfig::default()
                },
            )
            .unwrap();
            let v = call_variants(&idx, &p, None, None, None, &VariantCallConfig::default());
            (p.target_depth, p.qc.duplicate_fragments, v.len(), v.first().map(|x| (x.pos, x.alt_cnt, x.dp)))
        })
    };

    let r1_res = run_with_threads(1);
    let r4_res = run_with_threads(4);
    let r8_res = run_with_threads(8);
    assert_eq!(r1_res, r4_res, "Results must be bit-for-bit identical across -t 1 and -t 4");
    assert_eq!(r1_res, r8_res, "Results must be bit-for-bit identical across -t 1 and -t 8");
}

#[test]
fn test_merged_exons_core_bitmap_excludes_intronic_gap() {
    let dir = tempdir().unwrap();
    let chr1 = gen_dna(7777, 4_000);
    // Two genes separated by only 150 bp (< 2*200 bp pad) -> merge into ONE padded target!
    let targets = vec![
        TargetIntervalInput {
            chrom: "chr1".into(),
            start_1based: 1001,
            end_1based: 1200,
            gene_name: "GENE_A".into(),
        },
        TargetIntervalInput {
            chrom: "chr1".into(),
            start_1based: 1351,
            end_1based: 1550,
            gene_name: "GENE_B".into(),
        },
    ];
    let sidx = dir.path().join("merged.sidx");
    let stats = build_index_from_memory(
        &[("chr1".to_owned(), chr1)],
        &targets,
        &sidx,
        &IndexBuildConfig {
            minimizer_k: 17,
            target_pad_bp: 200,
            enable_decoys: false,
            ..IndexBuildConfig::default()
        },
    )
    .unwrap();
    assert_eq!(stats.num_targets, 1, "Nearby exons should merge into 1 padded target");
    assert_eq!(stats.num_core_intervals, 2, "Both gene core intervals must be preserved");
    assert_eq!(stats.total_core_bp, 400, "Exact core_bp must exclude the 150-bp intronic gap");

    let idx = MmapIndex::open(&sidx).unwrap();
    assert!(idx.is_core_pos(0, 1100));
    assert!(!idx.is_core_pos(0, 1275), "Intronic gap between merged exons must NOT be core!");
    assert!(idx.is_core_pos(0, 1450));
    assert!(!idx.is_core_pos(0, 900), "Upstream padding must NOT be core!");
    let genes: Vec<&str> = idx.core_intervals().iter().map(|c| idx.str_of(c.gene_name)).collect();
    assert_eq!(genes, vec!["GENE_A", "GENE_B"]);
}

#[test]
fn test_rf_outie_rejected_and_concordant_decoy_pairing() {
    use spurfowl_core::align::{align_paired_reads, AlignConfig, AlignScratch, PairedAlignOutcome};

    let dir = tempdir().unwrap();
    let chr1 = gen_dna(8888, 6_000);
    let targets = vec![TargetIntervalInput {
        chrom: "chr1".into(),
        start_1based: 1001,
        end_1based: 2000,
        gene_name: "G1".into(),
    }];
    let sidx = dir.path().join("rf.sidx");
    build_index_from_memory(
        &[("chr1".to_owned(), chr1.clone())],
        &targets,
        &sidx,
        &IndexBuildConfig {
            minimizer_k: 17,
            enable_decoys: false,
            ..IndexBuildConfig::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&sidx).unwrap();
    let mut scratch = AlignScratch::new();
    let cfg = AlignConfig::default();

    // Construct an RF outie pair: rev mate at 1100..1200, fwd mate at 1200..1300 (pointing outward!)
    let r1_fwd = &chr1[1200..1300];
    let r2_rev_rc = revcomp(&chr1[1100..1200]);
    let out = align_paired_reads(&idx, r1_fwd, &r2_rev_rc, &cfg, &mut scratch);
    assert!(
        !matches!(out, PairedAlignOutcome::Concordant { .. }),
        "RF outie pair must NOT be accepted as concordant FR!"
    );
}

#[test]
fn test_phase2_minus_strand_hgvsc_and_stop_lost() {
    let dir = tempdir().unwrap();
    // Minus-strand transcript: exon 1001..1015 (15 bp = 5 codons on minus strand)
    // Desired 5'->3' mRNA on minus strand: ATG GCT GAA CAG TAA (M A E Q *)
    // Reverse-complement on genomic + strand (1001..1015):
    //   RC("ATGGCTGAACAGTAA") = "TTACTGTTCAGCCAT"
    let mut chr1 = gen_dna(5150, 3_000);
    chr1[1000..1015].copy_from_slice(b"TTACTGTTCAGCCAT");
    let targets = vec![TargetIntervalInput {
        chrom: "chr1".into(),
        start_1based: 1001,
        end_1based: 1015,
        gene_name: "MINUSG".into(),
    }];
    let sidx = dir.path().join("minus.sidx");
    build_index_from_memory(
        &[("chr1".to_owned(), chr1)],
        &targets,
        &sidx,
        &IndexBuildConfig {
            minimizer_k: 17,
            enable_decoys: false,
            ..IndexBuildConfig::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&sidx).unwrap();

    // GENCODE-style GTF where CDS excludes stop_codon (stop_codon is a separate feature at 1001..1003!)
    let gtf_path = dir.path().join("minus.gtf");
    {
        let mut g = File::create(&gtf_path).unwrap();
        writeln!(g, "chr1\tTEST\texon\t1001\t1015\t.\t-\t.\tgene_id \"GM\"; gene_name \"MINUSG\"; transcript_id \"ENSTM1\";").unwrap();
        writeln!(g, "chr1\tTEST\tCDS\t1004\t1015\t.\t-\t0\tgene_id \"GM\"; gene_name \"MINUSG\"; transcript_id \"ENSTM1\";").unwrap();
        writeln!(g, "chr1\tTEST\tstop_codon\t1001\t1003\t.\t-\t0\tgene_id \"GM\"; gene_name \"MINUSG\"; transcript_id \"ENSTM1\";").unwrap();
    }
    let orf = OrfAnnotator::from_gtf(&gtf_path, &idx).unwrap();

    // 1. StopLost at genomic pos 1003 (genomic A -> C => mRNA U -> G => TAA -> GAA = *5E!)
    let stop_ann = orf.annotate(0, 1003, b"A", b"C");
    assert_eq!(stop_ann.consequence, CodingConsequence::StopLost, "GENCODE stop_codon must classify StopLost, got {stop_ann:?}");
    assert_eq!(stop_ann.hgvsp, "p.*5E");

    // 2. Minus-strand insertion: VCF anchor at genomic pos 1009 (genomic C -> CAAA => RC is TTTG with anchor G at end!)
    //    Genomic 1009 is mRNA c.7 (G in GAA). Inserted bases on minus strand are TTT immediately BEFORE c.7 => c.6_7insTTT!
    let ins_ann = orf.annotate(0, 1009, b"C", b"CAAA");
    assert_eq!(ins_ann.hgvsc, "c.6_7insTTT", "Minus-strand insertion c. HGVS mismatch: {ins_ann:?}");
    assert_eq!(ins_ann.consequence, CodingConsequence::InframeIns);
    assert_eq!(ins_ann.hgvsp, "p.A2_E3insF", "In-frame ins p. HGVS must use flanking residues: {ins_ann:?}");

    // 3. Minus-strand 3-bp deletion: VCF anchor at genomic 1006, deleting 1007..1009 (genomic GTTC -> G)
    let del_ann = orf.annotate(0, 1006, b"GTTC", b"G");
    assert_eq!(del_ann.hgvsc, "c.7_9del", "Minus-strand deletion c. HGVS mismatch: {del_ann:?}");
    assert_eq!(del_ann.consequence, CodingConsequence::InframeDel);
    assert_eq!(del_ann.hgvsp, "p.E3del");
}

#[test]
fn test_phase2_asymmetric_bait_strand_and_somatic_normal_indel_veto() {
    use spurfowl_core::pileup::BgTileCounts;
    use spurfowl_core::variants::{check_orientation_bias_with_bg, estimate_local_ref_strand, fisher_exact_two_sided};

    // On a 100% F1R2 bait shoulder (bg = 80 F1R2, 0 F2R1), a true C>T variant with 20 F1R2, 0 F2R1
    // matches the local REF background and MUST NOT be falsely flagged ORIENTATION_BIAS_FFPE!
    let bg_skewed = BgTileCounts { fwd: 80, rev: 0, f1r2: 80, f2r1: 0 };
    let (_, flt_skewed) = check_orientation_bias_with_bg(
        b'C', b'T', 20, 0, bg_skewed, CallingMode::TumorOnly, 0.25, 0.01,
    );
    assert!(flt_skewed.is_none(), "Should NOT flag FFPE when local REF tile is equally skewed");

    // Local REF strand baseline on 100% fwd bait shoulder protects both het AND hom variants from STRAND_BIAS!
    let (rf, rr) = estimate_local_ref_strand(bg_skewed, 60, 20, 0);
    assert_eq!((rf, rr), (60, 0));
    assert_eq!(fisher_exact_two_sided(20, 0, rf, rr), 1.0);
    // Homozygous 1/1 variant where alt_fwd == bg.fwd: falls back to total bg (80, 0), NOT 50/50!
    let (rf_hom, rr_hom) = estimate_local_ref_strand(bg_skewed, 5, 80, 0);
    assert_eq!((rf_hom, rr_hom), (5, 0));

    // On a balanced tile (bg = 50 F1R2, 50 F2R1), an FFPE C>T artifact (15 F1R2, 0 F2R1) MUST be flagged!
    let bg_bal = BgTileCounts { fwd: 50, rev: 50, f1r2: 50, f2r1: 50 };
    let (_, flt_ffpe) = check_orientation_bias_with_bg(
        b'C', b'T', 15, 0, bg_bal, CallingMode::TumorOnly, 0.15, 0.01,
    );
    assert_eq!(flt_ffpe, Some("ORIENTATION_BIAS_FFPE"));

    // Paired tumor-normal somatic indel veto: a germline 6-bp deletion present at low support in Normal
    // (even below normal assembly threshold!) MUST be vetoed via normal.indel_hints and NEVER called Somatic!
    let dir = tempdir().unwrap();
    let chr1 = gen_dna(9191, 4_000);
    let mut chr1_del = chr1.clone();
    chr1_del.drain(1500..1506); // 6-bp deletion at genomic pos ~1500
    let targets = vec![TargetIntervalInput {
        chrom: "chr1".into(),
        start_1based: 1200,
        end_1based: 1800,
        gene_name: "INDELG".into(),
    }];
    let sidx = dir.path().join("indel_veto.sidx");
    build_index_from_memory(
        &[("chr1".to_owned(), chr1.clone())],
        &targets,
        &sidx,
        &IndexBuildConfig {
            minimizer_k: 17,
            enable_decoys: false,
            ..IndexBuildConfig::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&sidx).unwrap();

    // Tumor: 50% VAF 6-bp del (25 REF + 25 DEL pairs)
    let t_r1 = dir.path().join("t_r1.fq");
    let t_r2 = dir.path().join("t_r2.fq");
    {
        let mut w1 = BufWriter::new(File::create(&t_r1).unwrap());
        let mut w2 = BufWriter::new(File::create(&t_r2).unwrap());
        emit_uniform_pe_coverage(&mut w1, &mut w2, "TR", &chr1, 1360, 1520, 25, 100, 170, None);
        emit_uniform_pe_coverage(&mut w1, &mut w2, "TD", &chr1_del, 1360, 1520, 25, 100, 170, None);
        w1.flush().unwrap();
        w2.flush().unwrap();
    }
    // Normal: 40 REF pairs + 2 DEL pairs (5% normal artifact/mosaic — below assembly min_alt=3, caught by indel_hints!)
    let n_r1 = dir.path().join("n_r1.fq");
    let n_r2 = dir.path().join("n_r2.fq");
    {
        let mut w1 = BufWriter::new(File::create(&n_r1).unwrap());
        let mut w2 = BufWriter::new(File::create(&n_r2).unwrap());
        emit_uniform_pe_coverage(&mut w1, &mut w2, "NR", &chr1, 1360, 1520, 40, 100, 170, None);
        emit_uniform_pe_coverage(&mut w1, &mut w2, "ND", &chr1_del, 1420, 1480, 2, 100, 170, None);
        w1.flush().unwrap();
        w2.flush().unwrap();
    }

    let t_prof = run_single_pass_profile(
        &idx,
        None,
        None,
        &ProfileConfig {
            r1: t_r1,
            r2: Some(t_r2),
            dedup: false,
            ..ProfileConfig::default()
        },
    )
    .unwrap();
    let n_prof = run_single_pass_profile(
        &idx,
        None,
        None,
        &ProfileConfig {
            r1: n_r1,
            r2: Some(n_r2),
            dedup: false,
            ..ProfileConfig::default()
        },
    )
    .unwrap();
    let rep = run_paired_somatic(
        &idx,
        "T",
        &t_prof,
        "N",
        &n_prof,
        None,
        None,
        None,
        &PairedSomaticConfig::default(),
    );
    let del_call = rep.variants.iter().find(|v| v.base.var_type == "DEL");
    assert!(del_call.is_some(), "Tumor 6-bp DEL must be detected");
    let del_call = del_call.unwrap();
    assert_ne!(
        del_call.somatic_class,
        SomaticClass::Somatic,
        "Deletion with matched-normal indel_hints support MUST be vetoed, got {del_call:?}"
    );
    assert!(del_call.normal_alt >= 2, "normal_alt should capture >=2 normal DEL reads, got {}", del_call.normal_alt);
}

#[test]
fn test_phase3_sprof_roundtrip_and_mismatch_rejection() {
    use spurfowl_core::sprof::{read_sprof, write_sprof};

    let dir = tempdir().unwrap();
    let chr1 = gen_dna(3030, 4_000);
    let mut chr1_mut = chr1.clone();
    chr1_mut[1400] = if chr1[1400] == b'A' { b'G' } else { b'A' };

    let targets = vec![TargetIntervalInput {
        chrom: "chr1".into(),
        start_1based: 1200,
        end_1based: 1700,
        gene_name: "TPG".into(),
    }];
    let sidx = dir.path().join("t1.sidx");
    build_index_from_memory(
        &[("chr1".to_owned(), chr1.clone())],
        &targets,
        &sidx,
        &IndexBuildConfig {
            minimizer_k: 17,
            enable_decoys: false,
            ..IndexBuildConfig::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&sidx).unwrap();

    // Build a second incompatible .sidx to verify header_crc32 mismatch rejection!
    let sidx2 = dir.path().join("t2.sidx");
    build_index_from_memory(
        &[("chr1".to_owned(), gen_dna(4040, 4_000))],
        &targets,
        &sidx2,
        &IndexBuildConfig {
            minimizer_k: 17,
            enable_decoys: false,
            ..IndexBuildConfig::default()
        },
    )
    .unwrap();
    let idx2 = MmapIndex::open(&sidx2).unwrap();

    let r1 = dir.path().join("s_r1.fq");
    let r2 = dir.path().join("s_r2.fq");
    {
        let mut w1 = BufWriter::new(File::create(&r1).unwrap());
        let mut w2 = BufWriter::new(File::create(&r2).unwrap());
        emit_uniform_pe_coverage(&mut w1, &mut w2, "R", &chr1, 1280, 1520, 20, 100, 170, None);
        emit_uniform_pe_coverage(&mut w1, &mut w2, "A", &chr1_mut, 1285, 1525, 20, 100, 170, None);
        w1.flush().unwrap();
        w2.flush().unwrap();
    }

    let prof = run_single_pass_profile(
        &idx,
        None,
        None,
        &ProfileConfig {
            r1,
            r2: Some(r2),
            ..ProfileConfig::default()
        },
    )
    .unwrap();

    let sprof_path = dir.path().join("sample.sprof");
    write_sprof(&sprof_path, &idx, &prof).unwrap();
    let reloaded = read_sprof(&sprof_path, &idx).unwrap();

    assert_eq!(prof.target_depth, reloaded.target_depth);
    assert_eq!(prof.target_read_counts, reloaded.target_read_counts);
    assert_eq!(prof.target_base_counts, reloaded.target_base_counts);
    assert_eq!(prof.alt_obs.len(), reloaded.alt_obs.len());
    assert_eq!(prof.bg_tiles.len(), reloaded.bg_tiles.len());
    assert_eq!(prof.qc.total_fragments, reloaded.qc.total_fragments);

    let v1 = call_variants(&idx, &prof, None, None, None, &VariantCallConfig::default());
    let v2 = call_variants(&idx, &reloaded, None, None, None, &VariantCallConfig::default());
    assert_eq!(v1.len(), v2.len());
    assert_eq!(v1[0].pos, v2[0].pos);
    assert_eq!(v1[0].alt_cnt, v2[0].alt_cnt);

    // Loading against a mismatched .sidx MUST error!
    assert!(read_sprof(&sprof_path, &idx2).is_err());
}

#[test]
fn test_phase3_purity_aware_cnv_40pct_and_ref_free_contam_and_2line_mixture_and_microbial_distinct() {
    use rustc_hash::FxHashMap;
    use spurfowl_core::biomarkers::{compute_msi, estimate_contamination};
    use spurfowl_core::cnv::{call_cnv_and_purity_full, CnvState};
    use spurfowl_core::fingerprint::{fingerprint_dna_sample, FingerprintStatus};
    use spurfowl_core::microbial::{MicrobialAccum, MicrobialScreenIndex};
    use spurfowl_core::pileup::{pack_genomic_key, MsiLocusCounts, ProfileResult, StreamQcStats, TrackedSiteCounts};
    use spurfowl_core::sann::{bind_sann_to_sidx, build_sann_from_files, BuildDbConfig, MmapAnn};

    let dir = tempdir().unwrap();
    // 3 autosomes with 8 targets each (24 targets total) for purity-aware 40% CNV/cnLOH + ContEst + 2-line FP
    let chr1 = gen_dna(101, 20_000);
    let chr2 = gen_dna(202, 20_000);
    let chr3 = gen_dna(303, 20_000);
    let mut targets = Vec::new();
    for (ci, cname) in ["chr1", "chr2", "chr3"].iter().enumerate() {
        for t in 0..8u32 {
            let s = 1000 + t * 2000;
            targets.push(TargetIntervalInput {
                chrom: (*cname).to_owned(),
                start_1based: s,
                end_1based: s + 499,
                gene_name: format!("G{ci}_{t}"),
            });
        }
    }
    let sidx = dir.path().join("p3.sidx");
    build_index_from_memory(
        &[
            ("chr1".to_owned(), chr1.clone()),
            ("chr2".to_owned(), chr2.clone()),
            ("chr3".to_owned(), chr3.clone()),
        ],
        &targets,
        &sidx,
        &IndexBuildConfig {
            minimizer_k: 17,
            enable_decoys: false,
            ..IndexBuildConfig::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&sidx).unwrap();
    let n_targets = idx.targets().len();

    // 1. Purity-aware 40%-purity CNV & cnLOH test:
    //    chr1: diploid (1,1) -> depth = 100 reads/target, BAF = 0.50
    //    chr2: 40%-purity HemDel (1,0) -> depth = 80 reads/target (log2R = log2(0.8) = -0.32), BAF = 0.625
    //    chr3: 40%-purity cnLOH (2,0)  -> depth = 100 reads/target (log2R = 0.0), BAF = 0.70
    let mut norm_tracked = FxHashMap::default();
    let mut tum_tracked = FxHashMap::default();
    for t in idx.targets() {
        for k in 0..2u32 {
            let pos = t.core_start + 100 + k * 100;
            let rb = idx.ref_base_at(t.chrom_id, pos).unwrap();
            let ab = if rb == b'A' { b'G' } else { b'A' };
            let gk = pack_genomic_key(t.chrom_id, pos);
            norm_tracked.insert(gk, (rb, ab, TrackedSiteCounts { ref_cnt: 50, alt_cnt: 50, other_cnt: 0 }));
            let (tr, ta) = match t.chrom_id {
                0 => (50, 50), // Neutral BAF 0.50
                1 => (38, 62), // 40%-purity HemDel BAF 0.62
                _ => (30, 70), // 40%-purity cnLOH BAF 0.70
            };
            tum_tracked.insert(gk, (rb, ab, TrackedSiteCounts { ref_cnt: tr, alt_cnt: ta, other_cnt: 0 }));
        }
    }
    let make_prof = |rc: Vec<u64>, tracked: FxHashMap<u64, (u8, u8, TrackedSiteCounts)>| ProfileResult {
        target_depth: vec![100u16; idx.header().total_padded_bp as usize],
        depth_overflow: FxHashMap::default(),
        alt_obs: FxHashMap::default(),
        bg_tiles: Vec::new(),
        bg_tile_offsets: vec![0; n_targets],
        target_read_counts: rc,
        target_base_counts: vec![100_000; n_targets],
        assembled_variants: Vec::new(),
        active_haplotypes: Vec::new(),
        indel_hints: FxHashMap::default(),
        tracked_sites: tracked,
        builtin_fp_counts: Vec::new(),
        msi_counts: vec![MsiLocusCounts::default(); idx.msi_loci().len()],
        microbial_accum: MicrobialAccum::default(),
        qc: StreamQcStats::default(),
    };
    let n_prof = make_prof(vec![100; n_targets], norm_tracked);
    let mut t_rc = vec![100u64; n_targets];
    for slot in t_rc.iter_mut().skip(8).take(8) {
        *slot = 80; // 40% HemDel on chr2
    }
    let t_prof = make_prof(t_rc, tum_tracked);
    let pon = spurfowl_core::cnv::CnvPonBaseline::from_matched_normal(&idx, &n_prof);
    let cnv = call_cnv_and_purity_full(&idx, &t_prof, Some(&n_prof), Some(&pon), None, None);
    assert!(
        (0.30..=0.55).contains(&cnv.estimated_purity),
        "Expected ~0.40 purity, got {:.2} (segs={:?})",
        cnv.estimated_purity,
        cnv.segments
    );
    let c2_state = cnv.segments.iter().find(|s| s.chrom == "chr2").unwrap().state;
    let c3_state = cnv.segments.iter().find(|s| s.chrom == "chr3").unwrap().state;
    assert_eq!(c2_state, CnvState::HemDel, "40%-purity chr2 HemDel must be called HemDel");
    assert_eq!(c3_state, CnvState::CnLoh, "40%-purity chr3 cnLOH must be called cnLOH");

    // 2. Reference-free 3-component contamination MLE + 2-line cell-line cross-contamination + distinct-kmer microbial test
    let gnomad_tsv = dir.path().join("gnomad.tsv");
    let fp_tsv = dir.path().join("fp.tsv");
    let cl_meta = dir.path().join("meta.tsv");
    let cl_gt = dir.path().join("gt.tsv");
    let micro_fa_a = dir.path().join("myco_a.fa");
    let micro_fa_b = dir.path().join("virus_b.fa");
    let micro_man = dir.path().join("micro.tsv");
    {
        let mut gw = File::create(&gnomad_tsv).unwrap();
        let mut fw = File::create(&fp_tsv).unwrap();
        let mut cw = File::create(&cl_gt).unwrap();
        writeln!(gw, "chrom\tpos\tref\talt\taf_popmax").unwrap();
        writeln!(fw, "chrom\tpos\tref\talt\tmaf").unwrap();
        writeln!(cw, "chrom\tpos\tref\talt\tACH-001\tACH-002\tACH-003").unwrap();
        let mut snp_idx = 0usize;
        for t in idx.targets() {
            for k in 0..3u32 {
                let pos = t.core_start + 50 + k * 80;
                let rb = idx.ref_base_at(t.chrom_id, pos).unwrap() as char;
                let ab = if rb == 'A' { 'G' } else { 'A' };
                let cn = idx.chrom_name(t.chrom_id);
                writeln!(gw, "{cn}\t{pos}\t{rb}\t{ab}\t0.40").unwrap();
                writeln!(fw, "{cn}\t{pos}\t{rb}\t{ab}\t0.40").unwrap();
                let ga = match snp_idx % 3 { 0 => 0, 1 => 2, _ => 1 };
                let gb = match snp_idx % 3 { 0 => 2, 1 => 0, _ => 0 };
                let gc = match snp_idx % 4 { 0 => 1, 1 => 1, 2 => 2, _ => 0 };
                writeln!(cw, "{cn}\t{pos}\t{rb}\t{ab}\t{ga}\t{gb}\t{gc}").unwrap();
                snp_idx += 1;
            }
        }
        let mut mw = File::create(&cl_meta).unwrap();
        writeln!(mw, "ModelID\tCellLineName\tPatientID\tOncotreeLineage").unwrap();
        writeln!(mw, "ACH-001\tLINE_A\tPT-1\tLung").unwrap();
        writeln!(mw, "ACH-002\tLINE_B\tPT-2\tBreast").unwrap();
        writeln!(mw, "ACH-003\tLINE_C\tPT-3\tColon").unwrap();

        let seq_a = gen_dna(55501, 2_000);
        let seq_b = gen_dna(55502, 2_000);
        let mut fa1 = File::create(&micro_fa_a).unwrap();
        writeln!(fa1, ">myco1\n{}", std::str::from_utf8(&seq_a).unwrap()).unwrap();
        let mut fa2 = File::create(&micro_fa_b).unwrap();
        writeln!(fa2, ">vir1\n{}", std::str::from_utf8(&seq_b).unwrap()).unwrap();
        let mut mm = File::create(&micro_man).unwrap();
        writeln!(mm, "Name\tCategory\tAccession\tFasta_Path").unwrap();
        writeln!(mm, "Mycoplasma_hyorhinis\tMycoplasma\tNC_014448\t{}", micro_fa_a.display()).unwrap();
        writeln!(mm, "EBV\tVirus\tNC_007605\t{}", micro_fa_b.display()).unwrap();
    }

    let human_fa_p3 = dir.path().join("human_p3.fa");
    {
        let mut f = BufWriter::new(File::create(&human_fa_p3).unwrap());
        for c in idx.chroms() {
            writeln!(f, ">{}", idx.str_of(c.name)).unwrap();
            writeln!(f, "ACGTACGTACGTACGTACGTACGTACGTACGT").unwrap();
        }
        f.flush().unwrap();
    }
    let sann_path = dir.path().join("p3.sann");
    build_sann_from_files(
        &sann_path,
        &BuildDbConfig {
            sidx_path: Some(sidx.clone()),
            fasta_path: Some(human_fa_p3),
            gnomad_path: Some(gnomad_tsv),
            fp_snps_path: Some(fp_tsv),
            cell_lines_meta_path: Some(cl_meta),
            cell_lines_gt_path: Some(cl_gt),
            microbial_manifest_path: Some(micro_man),
            microbial_stride_shift: 0, // dense k-mers for deterministic distinct-kmer test!
            ..BuildDbConfig::default()
        },
    )
    .unwrap();
    let ann = MmapAnn::open(&sann_path).unwrap();
    let binding = bind_sann_to_sidx(&ann, &idx);

    // 2a. Reference-free 3-component contamination MLE on 5% contamination across 72 homozygous REF SNPs (f=0.40):
    //     HWE breakdown of contaminant at f=0.40: 36% hom-ref (0 alt), 48% het (2.5% alt -> 3/100), 16% hom-alt (5% alt -> 5/100)!
    let mut contam_tracked = FxHashMap::default();
    for (si, s) in ann.gnomad_snps().iter().enumerate() {
        let tid = binding.ann_to_sidx[s.chrom_id as usize].unwrap();
        let gk = pack_genomic_key(tid, s.pos);
        let alt_c = match si % 25 {
            0..=8 => 0,  // 36% contaminant HomRef
            9..=20 => 3, // 48% contaminant Het (~2.5% minor)
            _ => 5,      // 16% contaminant HomAlt (~5% minor)
        };
        contam_tracked.insert(
            gk,
            (
                s.ref_base(),
                s.alt_base(),
                TrackedSiteCounts { ref_cnt: 100 - alt_c, alt_cnt: alt_c, other_cnt: 0 },
            ),
        );
    }
    let contam_prof = make_prof(vec![100; n_targets], contam_tracked);
    let crep = estimate_contamination(&contam_prof, Some(&ann), Some(&binding));
    assert!(
        (0.038..=0.068).contains(&crep.estimated_alpha),
        "Reference-free 3-component contamination MLE should recover ~5% contamination, got {:?}",
        crep
    );

    // 2b. 2-Line Cross-Contamination Mixture Deconvolution (80% LINE_A + 20% LINE_B):
    let mut mix_tracked = FxHashMap::default();
    for (si, fp) in ann.fp_snps().iter().enumerate() {
        let tid = binding.ann_to_sidx[fp.chrom_id as usize].unwrap();
        let gk = pack_genomic_key(tid, fp.pos);
        // LINE_A dosage: 0, 1.0, 0.5; LINE_B dosage: 1.0, 0, 0
        // 80% A + 20% B -> expected AF: 0.20, 0.80, 0.40!
        let alt_c = match si % 3 {
            0 => 20,
            1 => 80,
            _ => 40,
        };
        mix_tracked.insert(
            gk,
            (
                fp.ref_base(),
                fp.alt_base(),
                TrackedSiteCounts { ref_cnt: 100 - alt_c, alt_cnt: alt_c, other_cnt: 0 },
            ),
        );
    }
    let mix_prof = make_prof(vec![100; n_targets], mix_tracked);
    let fp_rep = fingerprint_dna_sample(&mix_prof, &ann, &binding, 10);
    assert_eq!(
        fp_rep.status,
        FingerprintStatus::CrossContaminated,
        "80/20 cell-line mixture must be flagged CrossContaminated, got {:?}",
        fp_rep
    );
    let mcall = fp_rep.mixture_call.expect("mixture_call must be Some");
    assert_eq!(mcall.primary_name, "LINE_A");
    assert_eq!(mcall.contaminant_name, "LINE_B");
    assert!(
        (0.15..=0.25).contains(&mcall.contaminant_fraction),
        "Expected ~0.20 contaminant fraction, got {}",
        mcall.contaminant_fraction
    );
    assert!(mcall.delta_bic >= 20.0);

    // 2b-ii. Novel primary patient tumor (uncorrelated with LINE_A/B/C) MUST be NovelOrUnlisted,
    //        NEVER falsely flagged CrossContaminated!
    let mut novel_tracked = FxHashMap::default();
    for (si, fp) in ann.fp_snps().iter().enumerate() {
        let tid = binding.ann_to_sidx[fp.chrom_id as usize].unwrap();
        let gk = pack_genomic_key(tid, fp.pos);
        // Uncorrelated pseudo-random diploid patient genotypes (0, 50, 100)
        let alt_c = match (si.wrapping_mul(7) + 3) % 5 {
            0 | 1 => 0,
            2 | 3 => 50,
            _ => 100,
        };
        novel_tracked.insert(
            gk,
            (
                fp.ref_base(),
                fp.alt_base(),
                TrackedSiteCounts { ref_cnt: 100 - alt_c, alt_cnt: alt_c, other_cnt: 0 },
            ),
        );
    }
    let novel_prof = make_prof(vec![100; n_targets], novel_tracked);
    let novel_fp = fingerprint_dna_sample(&novel_prof, &ann, &binding, 10);
    assert_eq!(
        novel_fp.status,
        FingerprintStatus::NovelOrUnlisted,
        "Primary patient sample must NOT be falsely flagged CrossContaminated, got {:?}",
        novel_fp
    );

    // 2a-ii. High 20% cross-sample contamination (tests truncation-conditioned 3-component MLE at >15%!)
    let mut contam20_tracked = FxHashMap::default();
    for (si, s) in ann.gnomad_snps().iter().enumerate() {
        let tid = binding.ann_to_sidx[s.chrom_id as usize].unwrap();
        let gk = pack_genomic_key(tid, s.pos);
        let alt_c = match si % 25 {
            0..=8 => 0,   // 36% contaminant HomRef
            9..=20 => 10, // 48% contaminant Het (~10% minor)
            _ => 20,      // 16% contaminant HomAlt (~20% minor)
        };
        contam20_tracked.insert(
            gk,
            (
                s.ref_base(),
                s.alt_base(),
                TrackedSiteCounts { ref_cnt: 100 - alt_c, alt_cnt: alt_c, other_cnt: 0 },
            ),
        );
    }
    let contam20_prof = make_prof(vec![100; n_targets], contam20_tracked);
    let crep20 = estimate_contamination(&contam20_prof, Some(&ann), Some(&binding));
    assert!(
        (0.15..=0.25).contains(&crep20.estimated_alpha),
        "Truncation-conditioned reference-free contamination MLE must recover ~20% contamination, got {:?}",
        crep20
    );

    // 2c. Distinct-kmer microbial screening:
    let mscreen = MicrobialScreenIndex::build(Some(&ann));
    let seq_a = gen_dna(55501, 2_000);
    let seq_b = gen_dna(55502, 2_000);
    // Single 25-mer duplicated on BOTH R1 and R2 -> only 1 distinct k-mer -> MUST NOT trigger hit!
    let mut acc1 = spurfowl_core::microbial::MicrobialAccum::new(ann.microbial_taxa().len());
    mscreen.screen_unmapped_fragment(&seq_a[100..125], Some(&seq_a[100..125]), &mut acc1);
    assert!(
        acc1.taxon_reads.iter().all(|&c| c == 0) && acc1.shared_reads.iter().all(|&c| c == 0),
        "Overlapping R1+R2 hitting only 1 single k-mer must NOT trigger microbial hit!"
    );
    // 1 k-mer from taxon A + 1 k-mer from taxon B -> neither taxon has >=2 distinct k-mers -> MUST NOT trigger species hit!
    let mut acc2 = spurfowl_core::microbial::MicrobialAccum::new(ann.microbial_taxa().len());
    mscreen.screen_unmapped_fragment(&seq_a[100..125], Some(&seq_b[100..125]), &mut acc2);
    assert!(
        acc2.taxon_reads.iter().all(|&c| c == 0),
        "1+1 split tie across two taxa must NOT trigger a species-level microbial hit!"
    );
    // >=2 distinct k-mers from taxon A -> MUST detect taxon 0!
    let mut acc3 = spurfowl_core::microbial::MicrobialAccum::new(ann.microbial_taxa().len());
    mscreen.screen_unmapped_fragment(&seq_a[100..140], None, &mut acc3);
    assert!(acc3.taxon_reads[0] == 1 && acc3.taxon_unique_kmers[0].len() >= 2);

    // 3. Paired TV-distance MSI on germline-polymorphic repeat:
    //    If index has >= 1 MSI locus, verify TV distance catches a shift from (ref + ref-2) to (ref + ref-5)!
    if !idx.msi_loci().is_empty() {
        let ref_bp = (idx.msi_loci()[0].repeat_bp as usize).min(64);
        let mut t_msi = vec![MsiLocusCounts::default(); idx.msi_loci().len()];
        let mut n_msi = vec![MsiLocusCounts::default(); idx.msi_loci().len()];
        n_msi[0].len_hist[ref_bp] = 25;
        n_msi[0].len_hist[ref_bp.saturating_sub(2)] = 25;
        n_msi[0].total_spanning = 50;
        t_msi[0].len_hist[ref_bp] = 25;
        t_msi[0].len_hist[ref_bp.saturating_sub(5)] = 25;
        t_msi[0].total_spanning = 50;
        let mrep = compute_msi(&idx, &t_msi, Some(&n_msi), 15);
        assert_eq!(mrep.unstable_loci, 1, "Paired TV distance must catch shift at germline-polymorphic repeat!");
    }
}

#[test]
fn test_wave0_adapter_dovetail_and_polyg_trimming_end_to_end() {
    use spurfowl_core::seq::revcomp;

    let dir = tempdir().unwrap();
    let chr1 = gen_dna(77077, 4_000);
    let mut chr1_snv = chr1.clone();
    // Plant a true heterozygous SNV at 0-based index 1450 (1-based pos 1451)
    chr1_snv[1450] = if chr1[1450] == b'C' { b'T' } else { b'C' };

    let targets = vec![TargetIntervalInput {
        chrom: "chr1".into(),
        start_1based: 1200,
        end_1based: 1800,
        gene_name: "ADP1".into(),
    }];
    let sidx = dir.path().join("adp.sidx");
    build_index_from_memory(
        &[("chr1".to_owned(), chr1.clone())],
        &targets,
        &sidx,
        &IndexBuildConfig {
            minimizer_k: 17,
            enable_decoys: false,
            ..IndexBuildConfig::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&sidx).unwrap();

    let r1_path = dir.path().join("short_r1.fq");
    let r2_path = dir.path().join("short_r2.fq");
    {
        let mut w1 = BufWriter::new(File::create(&r1_path).unwrap());
        let mut w2 = BufWriter::new(File::create(&r2_path).unwrap());
        let truseq_stub = b"AGATCGGA"; // 8-bp Illumina TruSeq read-through stub!
        let polyg_tail = b"GGGGGGGGGGGGGG"; // 14-bp NovaSeq 2-color poly-G tail!
        // Emit 80 paired fragments covering [1360..1580]:
        // - 50% REF, 50% SNV
        // - Half are short 142-bp inserts with 8-bp TruSeq dovetail stubs (read length 150)
        // - 10 fragments end with 14-bp poly-G tails
        for i in 0..80usize {
            let hap = if i % 2 == 0 { &chr1 } else { &chr1_snv };
            let start = 1360 + (i % 45);
            let f2r1 = (i / 2) % 2 == 1;
            let (s1, s2) = if i < 40 {
                // Short 142-bp biological insert + 8-bp TruSeq adapter stub on both R1 and R2!
                let frag = &hap[start..start + 142];
                let mut fwd = frag.to_vec();
                fwd.extend_from_slice(truseq_stub);
                let mut rev = revcomp(frag);
                rev.extend_from_slice(truseq_stub);
                if f2r1 { (rev, fwd) } else { (fwd, rev) }
            } else if i < 50 {
                // Normal 175-bp insert, with 14-bp 2-color poly-G dark-cycle tail appended to R1
                let frag = &hap[start..start + 175];
                let mut a = if f2r1 {
                    revcomp(&frag[frag.len() - 136..])
                } else {
                    frag[..136].to_vec()
                };
                a.extend_from_slice(polyg_tail);
                let b = if f2r1 {
                    frag[..150].to_vec()
                } else {
                    revcomp(&frag[frag.len() - 150..])
                };
                (a, b)
            } else {
                // Clean 175-bp paired fragments
                let frag = &hap[start..start + 175];
                let fwd = frag[..150].to_vec();
                let rev = revcomp(&frag[frag.len() - 150..]);
                if f2r1 { (rev, fwd) } else { (fwd, rev) }
            };
            let q1 = "I".repeat(s1.len());
            let q2 = "I".repeat(s2.len());
            writeln!(w1, "@read_{i}\n{}\n+\n{q1}", std::str::from_utf8(&s1).unwrap()).unwrap();
            writeln!(w2, "@read_{i}\n{}\n+\n{q2}", std::str::from_utf8(&s2).unwrap()).unwrap();
        }
        w1.flush().unwrap();
        w2.flush().unwrap();
    }

    // 1. Default (`adapter_trim: true`): trims all 40 dovetail stubs + 10 poly-G tails, zero FP indels!
    let prof_trim = run_single_pass_profile(
        &idx,
        None,
        None,
        &ProfileConfig {
            r1: r1_path.clone(),
            r2: Some(r2_path.clone()),
            dedup: false,
            adapter_trim: true,
            ..ProfileConfig::default()
        },
    )
    .unwrap();
    assert!(
        prof_trim.qc.adapter_trimmed_fragments >= 40,
        "Expected >=40 adapter/dovetail trimmed fragments, got {}",
        prof_trim.qc.adapter_trimmed_fragments
    );
    assert!(
        prof_trim.qc.polyg_trimmed_fragments >= 10,
        "Expected >=10 poly-G trimmed fragments, got {}",
        prof_trim.qc.polyg_trimmed_fragments
    );
    let calls = call_variants(&idx, &prof_trim, None, None, None, &VariantCallConfig::default());
    let pass_calls: Vec<_> = calls.iter().filter(|v| v.is_pass()).collect();
    assert_eq!(
        pass_calls.len(),
        1,
        "Should call ONLY the planted true SNV with 0 adapter-stub FPs, got {pass_calls:?}"
    );
    assert_eq!(pass_calls[0].pos, 1451);
    assert_eq!(pass_calls[0].var_type, "SNV");

    // 2. Opt-out (`adapter_trim: false`): zero fragments trimmed!
    let prof_notrim = run_single_pass_profile(
        &idx,
        None,
        None,
        &ProfileConfig {
            r1: r1_path,
            r2: Some(r2_path),
            dedup: false,
            adapter_trim: false,
            ..ProfileConfig::default()
        },
    )
    .unwrap();
    assert_eq!(prof_notrim.qc.adapter_trimmed_fragments, 0);
    assert_eq!(prof_notrim.qc.polyg_trimmed_fragments, 0);
}

#[test]
fn test_stage4_matched_normal_haplotype_rescoring_clustered_germline_vs_somatic_indel() {
    use spurfowl_core::sim::{apply_deletion, write_pe_fragment};

    let dir = tempfile::tempdir().unwrap();
    let seq = gen_dna(0x5746_4001, 8000);
    let targets = vec![
        TargetIntervalInput {
            chrom: "chr1".into(),
            start_1based: 1001,
            end_1based: 2000,
            gene_name: "GERM_CLUSTER".into(),
        },
        TargetIntervalInput {
            chrom: "chr1".into(),
            start_1based: 3001,
            end_1based: 4000,
            gene_name: "SOM_NEAR_SNPS".into(),
        },
    ];
    let sidx_path = dir.path().join("s4.sidx");
    build_index_from_memory(
        &[("chr1".into(), seq.clone())],
        &targets,
        &sidx_path,
        &IndexBuildConfig {
            minimizer_k: 17,
            enable_decoys: false,
            ..IndexBuildConfig::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&sidx_path).unwrap();

    // Target 0: Complex GERMLINE haplotype (3 flanking SNPs + 6-bp deletion) present in BOTH Tumor and Normal!
    let t0_ref = &seq[1000..2000];
    let mut t0_germ = t0_ref.to_vec();
    t0_germ[488] = if t0_germ[488] == b'A' { b'G' } else { b'A' };
    t0_germ[494] = if t0_germ[494] == b'C' { b'T' } else { b'C' };
    t0_germ[515] = if t0_germ[515] == b'G' { b'A' } else { b'G' };
    let t0_germ_del = apply_deletion(&t0_germ, 500, 6);

    // Target 1: 3 flanking GERMLINE SNPs present in BOTH Tumor and Normal, PLUS a TRUE SOMATIC 6-bp deletion ONLY in Tumor!
    let t1_ref = &seq[3000..4000];
    let mut t1_snps = t1_ref.to_vec();
    t1_snps[488] = if t1_snps[488] == b'A' { b'G' } else { b'A' };
    t1_snps[494] = if t1_snps[494] == b'C' { b'T' } else { b'C' };
    t1_snps[515] = if t1_snps[515] == b'G' { b'A' } else { b'G' };
    let t1_som_del = apply_deletion(&t1_snps, 500, 6);

    let tr1 = dir.path().join("t1.fq");
    let tr2 = dir.path().join("t2.fq");
    let nr1 = dir.path().join("n1.fq");
    let nr2 = dir.path().join("n2.fq");
    {
        let mut tw1 = BufWriter::new(File::create(&tr1).unwrap());
        let mut tw2 = BufWriter::new(File::create(&tr2).unwrap());
        let mut nw1 = BufWriter::new(File::create(&nr1).unwrap());
        let mut nw2 = BufWriter::new(File::create(&nr2).unwrap());

        for i in 0..40usize {
            let off = 370 + (i * 5) % 140;
            // Tumor: 50/50 germline complex indel on target 0; 50/50 somatic indel + flanking SNPs on target 1
            write_pe_fragment(&mut tw1, &mut tw2, &format!("T0R_{i}"), &t0_ref[off..off + 240], 150, i % 2 == 0, b'I');
            write_pe_fragment(&mut tw1, &mut tw2, &format!("T0A_{i}"), &t0_germ_del[off..off + 240], 150, i % 2 == 0, b'I');
            write_pe_fragment(&mut tw1, &mut tw2, &format!("T1R_{i}"), &t1_snps[off..off + 240], 150, i % 2 == 0, b'I');
            write_pe_fragment(&mut tw1, &mut tw2, &format!("T1A_{i}"), &t1_som_del[off..off + 240], 150, i % 2 == 0, b'I');

            // Normal: same germline complex indel on target 0 (even at lower VAF ~15%!), ONLY flanking SNPs on target 1
            write_pe_fragment(&mut nw1, &mut nw2, &format!("N0R_{i}"), &t0_ref[off..off + 240], 150, i % 2 == 0, b'I');
            if i < 8 {
                write_pe_fragment(&mut nw1, &mut nw2, &format!("N0A_{i}"), &t0_germ_del[off..off + 240], 150, i % 2 == 0, b'I');
            }
            write_pe_fragment(&mut nw1, &mut nw2, &format!("N1S_{i}"), &t1_snps[off..off + 240], 150, i % 2 == 0, b'I');
        }
    }

    let mut t_prof = run_single_pass_profile(
        &idx,
        None,
        None,
        &ProfileConfig {
            r1: tr1,
            r2: Some(tr2),
            dedup: false,
            collect_active_haplotypes: true,
            ..ProfileConfig::default()
        },
    )
    .unwrap();
    let probes = std::mem::take(&mut t_prof.active_haplotypes);
    assert!(!probes.is_empty(), "Tumor pass should export non-SNV haplotype probes");

    let n_prof = run_single_pass_profile(
        &idx,
        None,
        None,
        &ProfileConfig {
            r1: nr1,
            r2: Some(nr2),
            dedup: false,
            keep_singletons: true,
            forced_haplotypes: probes,
            ..ProfileConfig::default()
        },
    )
    .unwrap();

    let rep = run_paired_somatic(
        &idx,
        "TUM",
        &t_prof,
        "NORM",
        &n_prof,
        None,
        None,
        None,
        &PairedSomaticConfig::default(),
    );
    let somatic_indels: Vec<_> = rep
        .variants
        .iter()
        .filter(|v| v.somatic_class == SomaticClass::Somatic && v.base.var_type == "DEL")
        .collect();
    assert_eq!(
        somatic_indels.len(),
        1,
        "Expected ONLY the true somatic DEL on target 1 (flanked by 3 germline SNPs!), got {somatic_indels:?}; all={:#?}",
        rep.variants
    );
    assert!(
        (3490..=3510).contains(&somatic_indels[0].base.pos),
        "Somatic DEL should be near chr1:3500, got {}",
        somatic_indels[0].base.pos
    );
    let germ_del = rep
        .variants
        .iter()
        .find(|v| (1490..=1510).contains(&v.base.pos) && v.base.var_type == "DEL")
        .expect("Target 0 germline DEL should be evaluated");
    assert_ne!(
        germ_del.somatic_class,
        SomaticClass::Somatic,
        "Clustered germline DEL must NOT be called Somatic, got {germ_del:?}"
    );
    assert!(
        germ_del.normal_alt >= 4,
        "Matched-normal Pair-HMM probe should detect germline DEL reads in Normal, got normal_alt={}",
        germ_del.normal_alt
    );
}

#[test]
fn test_audit_regressions_n_mask_mane_short_mate_msi_sync_priors_tmb() {
    use spurfowl_core::align::{align_paired_reads, AlignConfig, AlignScratch, PairedAlignOutcome};
    use spurfowl_core::biomarkers::{write_tmb_tsv, TmbReport};
    use spurfowl_core::dedup::UmiMode;
    use spurfowl_core::io::{PairedFastqReader, PairedQualChunk};
    use spurfowl_core::orf::CodingConsequence;
    use spurfowl_core::seq::find_microsatellites_in_seq;
    use spurfowl_core::variants::compute_diploid_gt;

    let dir = tempfile::tempdir().unwrap();

    // 1. Reference N-base preservation in `.sidx` TargetAmbigRuns + zero false A>X calls
    let mut chr1 = gen_dna(77777, 8_000);
    // Insert a 12-bp N gap inside target 0 (1001..=1600) at 1-based 1250..=1261
    for b in &mut chr1[1249..1261] {
        *b = b'N';
    }
    // Build a clean coding exon for MANE_Select vs longer Ensembl_canonical test on chr1:3001..=3600
    // Exon A (extra 120-bp upstream CDS only in longer Ensembl_canonical isoform): 3001..=3120 (starts with ATG, no stops)
    // Shared coding exon: 3301..=3420 (starts with ATG, codon 5 = GTG (Val) at 3313..=3315 -> GAG (Glu) when T>A at 3314!)
    let mut no_stop_120 = b"ATG".to_vec();
    while no_stop_120.len() < 120 {
        no_stop_120.extend_from_slice(b"GCT");
    }
    chr1[3000..3120].copy_from_slice(&no_stop_120);
    let mut shared_exon = b"ATGGCTGCTGCTGTGGCTGCTAAAATGCTGCTG".to_vec(); // 33 bp (11 codons): codon 5=V(GTG at +12..+15), AAAA at +21..+25
    while shared_exon.len() < 117 {
        shared_exon.extend_from_slice(b"GCT");
    }
    shared_exon.extend_from_slice(b"TAA");
    chr1[3300..3420].copy_from_slice(&shared_exon);

    let targets = vec![
        TargetIntervalInput {
            chrom: "chr1".into(),
            start_1based: 1001,
            end_1based: 1600,
            gene_name: "NGAP".into(),
        },
        TargetIntervalInput {
            chrom: "chr1".into(),
            start_1based: 3001,
            end_1based: 3420,
            gene_name: "BRAF_SIM".into(),
        },
    ];
    let sidx_path = dir.path().join("reg.sidx");
    build_index_from_memory(
        &[("chr1".into(), chr1.clone())],
        &targets,
        &sidx_path,
        &IndexBuildConfig {
            minimizer_k: 17,
            enable_decoys: false,
            ..IndexBuildConfig::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&sidx_path).unwrap();

    // Verify N bases are preserved as 'N', NOT converted to 'A'
    for pos in 1250..=1261u32 {
        assert_eq!(
            idx.ref_base_at(0, pos),
            Some(b'N'),
            "Reference N at chr1:{pos} must remain 'N' in .sidx"
        );
    }
    let t0_seq = idx.target_sequence(0);
    let t0_start = idx.targets()[0].padded_start;
    assert_eq!(t0_seq[(1250 - t0_start) as usize], b'N');
    let mut slice_buf = Vec::new();
    idx.unpack_target_slice(0, 1248 - t0_start, 20, &mut slice_buf);
    assert_eq!(&slice_buf[2..14], b"NNNNNNNNNNNN");

    // 2. MANE_Select strictly beats longer Ensembl_canonical (even when tags are on `transcript` line!)
    let gtf_path = dir.path().join("mane.gtf");
    {
        let mut g = File::create(&gtf_path).unwrap();
        // Longer isoform (806-aa analogue): tagged Ensembl_canonical on transcript line
        writeln!(g, "chr1\tT\ttranscript\t3001\t3420\t.\t+\t.\tgene_id \"G\"; gene_name \"BRAF_SIM\"; transcript_id \"ENST_LONG\"; tag \"Ensembl_canonical\";").unwrap();
        writeln!(g, "chr1\tT\texon\t3001\t3120\t.\t+\t.\tgene_id \"G\"; gene_name \"BRAF_SIM\"; transcript_id \"ENST_LONG\";").unwrap();
        writeln!(g, "chr1\tT\tCDS\t3001\t3120\t.\t+\t0\tgene_id \"G\"; gene_name \"BRAF_SIM\"; transcript_id \"ENST_LONG\";").unwrap();
        writeln!(g, "chr1\tT\texon\t3301\t3420\t.\t+\t.\tgene_id \"G\"; gene_name \"BRAF_SIM\"; transcript_id \"ENST_LONG\";").unwrap();
        writeln!(g, "chr1\tT\tCDS\t3301\t3420\t.\t+\t0\tgene_id \"G\"; gene_name \"BRAF_SIM\"; transcript_id \"ENST_LONG\";").unwrap();
        // Clinical MANE_Select isoform (766-aa analogue): shorter CDS, tagged MANE_Select on transcript line
        writeln!(g, "chr1\tT\ttranscript\t3301\t3420\t.\t+\t.\tgene_id \"G\"; gene_name \"BRAF_SIM\"; transcript_id \"ENST_MANE\"; tag \"MANE_Select\";").unwrap();
        writeln!(g, "chr1\tT\texon\t3301\t3420\t.\t+\t.\tgene_id \"G\"; gene_name \"BRAF_SIM\"; transcript_id \"ENST_MANE\";").unwrap();
        writeln!(g, "chr1\tT\tCDS\t3301\t3420\t.\t+\t0\tgene_id \"G\"; gene_name \"BRAF_SIM\"; transcript_id \"ENST_MANE\";").unwrap();
    }
    let orf = OrfAnnotator::from_gtf(&gtf_path, &idx).unwrap();
    let ann_v = orf.annotate(0, 3314, b"T", b"A");
    assert_eq!(ann_v.transcript_id, "ENST_MANE", "MANE_Select must beat longer Ensembl_canonical!");
    assert_eq!(ann_v.hgvsp, "p.V5E", "Expected MANE_Select p.V5E (not p.V45E)");
    // HGVS 3'-rule dup on homopolymer AAAA insertion at 3321 (T -> TA inside TAAAA)
    let ann_dup = orf.annotate(0, 3321, b"T", b"TA");
    assert!(
        ann_dup.hgvsc.ends_with("dup"),
        "Homopolymer insertion should use HGVS 3'-shifted dup notation, got {}",
        ann_dup.hgvsc
    );
    // Transcript overrun deletion must NOT be labeled Missense
    let ann_overrun = orf.annotate(0, 3415, b"GCTGCTTAAXXXXXX", b"G");
    assert_ne!(ann_overrun.consequence, CodingConsequence::Missense);

    // 3. Short-mate rescue: R2 trimmed below k=17 must still rescue good R1 as SingleMapped!
    let mut scratch = AlignScratch::default();
    let r1_good = &chr1[3300..3400];
    let r2_short = b"GGGG";
    let outcome = align_paired_reads(&idx, r1_good, r2_short, &AlignConfig::default(), &mut scratch);
    assert!(
        matches!(outcome, PairedAlignOutcome::SingleMapped { r1: Some(_), r2: None }),
        "Expected SingleMapped rescue of R1 when R2 < k, got {outcome:?}"
    );

    // 4. MSI scanner skips >60 bp homopolymer cleanly (no truncated mid-run 60-bp hit!)
    let mut long_hp = b"CGTACGTACGTACGTACGTACGTACGTA".to_vec();
    long_hp.extend_from_slice(&[b'A'; 75]);
    long_hp.extend_from_slice(b"CGTACGTACGTACGTACGTACGTACGTA");
    let msi_hits = find_microsatellites_in_seq(&long_hp, 10);
    assert!(
        msi_hits.is_empty(),
        "75-bp homopolymer must be skipped entirely (no truncated mid-run locus), got {msi_hits:?}"
    );

    // 5. FASTQ R1/R2 read-name desync detection (Separate + Interleaved)
    let bad_r1 = dir.path().join("bad_r1.fq");
    let bad_r2 = dir.path().join("bad_r2.fq");
    std::fs::write(&bad_r1, "@readA/1\nACGTACGT\n+\nIIIIIIII\n").unwrap();
    std::fs::write(&bad_r2, "@readB/2\nACGTACGT\n+\nIIIIIIII\n").unwrap();
    let mut p_sep = PairedFastqReader::open_separate(&bad_r1, &bad_r2, UmiMode::None).unwrap();
    let mut chunk = PairedQualChunk::with_capacity(8, false);
    assert!(
        p_sep.fill_chunk(&mut chunk, 0, 8).is_err(),
        "Desynchronized Separate R1/R2 read names must error"
    );
    let bad_ilv = dir.path().join("bad_ilv.fq");
    std::fs::write(
        &bad_ilv,
        "@readA 1:N:0\nACGTACGT\n+\nIIIIIIII\n@readB 2:N:0\nACGTACGT\n+\nIIIIIIII\n",
    )
    .unwrap();
    let mut p_ilv = PairedFastqReader::open_interleaved(&bad_ilv, UmiMode::None).unwrap();
    assert!(
        p_ilv.fill_chunk(&mut chunk, 0, 8).is_err(),
        "Desynchronized Interleaved R1/R2 read names must error"
    );

    // 6. Rare gnomAD AF prior must never be lower than novel coalescent theta prior
    let (_, _, _, qual_novel) = compute_diploid_gt(20, 6, 30.0, 0.0);
    let (_, _, _, qual_rare_gnomad) = compute_diploid_gt(20, 6, 30.0, 1e-4);
    assert!(
        qual_rare_gnomad + 1e-6 >= qual_novel,
        "Rare gnomAD variant (QUAL={qual_rare_gnomad:.2}) must not be penalized below novel (QUAL={qual_novel:.2})"
    );

    // 7. Germline TMB emits NA
    let tmb_na = TmbReport {
        applicable: false,
        callable_core_bp: 1_000_000,
        callable_mb: 1.0,
        ..TmbReport::default()
    };
    let tmb_path = dir.path().join("germ.tmb.tsv");
    write_tmb_tsv(&tmb_path, &tmb_na).unwrap();
    let tmb_s = std::fs::read_to_string(&tmb_path).unwrap();
    assert!(tmb_s.contains("\tNA\tNA\tNA\tNA"), "Expected NA for germline TMB:\n{tmb_s}");
}

#[test]
fn test_accuracy_sprint_diploid_compound_het_overlap_collapse_and_low_vaf_somatic() {
    use spurfowl_core::compare::{run_paired_somatic, PairedSomaticConfig, SomaticClass};
    use spurfowl_core::seq::revcomp;

    let dir = tempdir().unwrap();

    // 1. Build synthetic 2-target chromosome:
    //    - Target 0 (1200..1800): dinucleotide CA STR `(CA)8` at 1-based 1501..=1516 for compound-het 1/2 (-2bp del + +2bp ins)
    //    - Target 1 (2400..3000): phased 6-bp del at 2650 + adjacent SNV 3 bp downstream, PLUS clean positions for overlap & low-VAF somatic tests
    let mut chr1 = gen_dna(42_424, 4_000);
    // Clean non-repetitive flanking around STR at 0-based 1500..1516
    chr1[1498..1500].copy_from_slice(b"GT");
    chr1[1500..1516].copy_from_slice(b"CACACACACACACACA");
    chr1[1516..1518].copy_from_slice(b"TG");

    let sidx = dir.path().join("acc_sprint.sidx");
    build_index_from_memory(
        &[("chr1".to_owned(), chr1.clone())],
        &[
            TargetIntervalInput {
                chrom: "chr1".into(),
                start_1based: 1200,
                end_1based: 1800,
                gene_name: "STRG".into(),
            },
            TargetIntervalInput {
                chrom: "chr1".into(),
                start_1based: 2400,
                end_1based: 3000,
                gene_name: "SOMG".into(),
            },
        ],
        &sidx,
        &IndexBuildConfig {
            minimizer_k: 17,
            enable_decoys: false,
            ..IndexBuildConfig::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&sidx).unwrap();

    // --- Part A: Diploid (h1, h2) compound-het `1/2` STR indel + phased SNV+indel ---
    let mut hap1 = chr1.clone();
    hap1.drain(1500..1502); // -2 bp (CA del)
    let mut hap2 = chr1.clone();
    hap2.splice(1500..1500, b"CA".iter().copied()); // +2 bp (CA ins)

    // Phased 6-bp deletion at 0-based 2650..2656 + SNV 3 bp downstream (orig 0-based 2659 => 1-based 2660)
    let mut hap_phased = chr1.clone();
    let snv_ref = hap_phased[2659];
    let snv_alt = if snv_ref == b'A' { b'G' } else { b'A' };
    hap_phased[2659] = snv_alt;
    hap_phased.drain(2650..2656);

    let g_r1 = dir.path().join("germ_r1.fq");
    let g_r2 = dir.path().join("germ_r2.fq");
    {
        let mut w1 = BufWriter::new(File::create(&g_r1).unwrap());
        let mut w2 = BufWriter::new(File::create(&g_r2).unwrap());
        // 50% hap1 (-2bp) + 50% hap2 (+2bp) -> 0% REF compound-het `1/2`!
        emit_uniform_pe_coverage(&mut w1, &mut w2, "H1", &hap1, 1370, 1530, 30, 110, 180, None);
        emit_uniform_pe_coverage(&mut w1, &mut w2, "H2", &hap2, 1375, 1535, 30, 110, 180, None);
        // 50% REF + 50% phased (6-bp del + adjacent SNV) on Target 1
        emit_uniform_pe_coverage(&mut w1, &mut w2, "PR", &chr1, 2520, 2680, 30, 110, 180, None);
        emit_uniform_pe_coverage(&mut w1, &mut w2, "PA", &hap_phased, 2525, 2685, 30, 110, 180, None);
        w1.flush().unwrap();
        w2.flush().unwrap();
    }

    let g_prof = run_single_pass_profile(
        &idx,
        None,
        None,
        &ProfileConfig {
            r1: g_r1,
            r2: Some(g_r2),
            dedup: false,
            adapter_trim: false,
            ..ProfileConfig::default()
        },
    )
    .unwrap();
    let g_calls = call_variants(
        &idx,
        &g_prof,
        None,
        None,
        None,
        &VariantCallConfig::for_mode(CallingMode::Germline),
    );
    let str_del = g_calls
        .iter()
        .find(|c| c.is_pass() && c.var_type == "DEL" && (1495..=1518).contains(&c.pos))
        .unwrap_or_else(|| panic!("Expected PASS compound-het STR DEL in {g_calls:?}"));
    let str_ins = g_calls
        .iter()
        .find(|c| c.is_pass() && c.var_type == "INS" && (1495..=1518).contains(&c.pos))
        .unwrap_or_else(|| panic!("Expected PASS compound-het STR INS in {g_calls:?}"));
    assert_eq!(str_del.genotype, "1/2", "STR DEL must be genotyped 1/2 compound-het");
    assert_eq!(str_ins.genotype, "1/2", "STR INS must be genotyped 1/2 compound-het");

    assert!(
        g_calls.iter().any(|c| c.is_pass() && c.var_type == "DEL" && (2645..=2656).contains(&c.pos)),
        "Expected PASS 6-bp deletion in phased haplotype: {g_calls:?}"
    );
    assert!(
        g_calls.iter().any(|c| c.is_pass() && c.var_type == "SNV" && c.pos == 2660 && c.alt_allele.as_bytes()[0] == snv_alt),
        "Expected PASS phased SNV adjacent to 6-bp del at chr1:2660: {g_calls:?}"
    );

    // --- Part B: Overlapping R1/R2 mate collapse (agreement counts once; high-Q disagreement discarded) ---
    let pos_agree_0 = 2600usize; // 1-based 2601
    let pos_disagree_0 = 2640usize; // 1-based 2641
    let alt_agree = if chr1[pos_agree_0] == b'C' { b'T' } else { b'C' };
    let alt_disagree = if chr1[pos_disagree_0] == b'G' { b'A' } else { b'G' };
    let ov_r1 = dir.path().join("ov_r1.fq");
    let ov_r2 = dir.path().join("ov_r2.fq");
    {
        let mut w1 = BufWriter::new(File::create(&ov_r1).unwrap());
        let mut w2 = BufWriter::new(File::create(&ov_r2).unwrap());
        // 20 fully overlapping 120-bp fragments spanning [2560..2680)
        for i in 0..20usize {
            let start = 2555 + (i % 5);
            let mut s1 = chr1[start..start + 120].to_vec();
            let mut s2_fwd = chr1[start..start + 120].to_vec();
            // Both mates carry ALT at pos_agree_0 (R1 Q=38, R2 Q=30)
            s1[pos_agree_0 - start] = alt_agree;
            s2_fwd[pos_agree_0 - start] = alt_agree;
            // Mates DISAGREE at pos_disagree_0 (R1 Q=38 ALT vs R2 Q=24 REF, both >= min_bq=20!)
            s1[pos_disagree_0 - start] = alt_disagree;
            let q1 = vec![b'G'; 120]; // Phred 38
            let mut q2_fwd = vec![b'?'; 120]; // Phred 30
            q2_fwd[pos_disagree_0 - start] = b'9'; // Phred 24 (>= 20)
            let s2 = revcomp(&s2_fwd);
            let q2: Vec<u8> = q2_fwd.into_iter().rev().collect();
            writeln!(
                w1,
                "@OV_{i}/1\n{}\n+\n{}",
                std::str::from_utf8(&s1).unwrap(),
                std::str::from_utf8(&q1).unwrap()
            )
            .unwrap();
            writeln!(
                w2,
                "@OV_{i}/2\n{}\n+\n{}",
                std::str::from_utf8(&s2).unwrap(),
                std::str::from_utf8(&q2).unwrap()
            )
            .unwrap();
        }
        w1.flush().unwrap();
        w2.flush().unwrap();
    }
    let ov_prof = run_single_pass_profile(
        &idx,
        None,
        None,
        &ProfileConfig {
            r1: ov_r1,
            r2: Some(ov_r2),
            dedup: false,
            adapter_trim: false,
            ..ProfileConfig::default()
        },
    )
    .unwrap();
    assert_eq!(
        ov_prof.depth_at(&idx, 0, (pos_agree_0 + 1) as u32),
        20,
        "Overlapping R1/R2 agreement must count ONCE per fragment (20, not 40)"
    );
    let ov_calls = call_variants(
        &idx,
        &ov_prof,
        None,
        None,
        None,
        &VariantCallConfig::for_mode(CallingMode::Germline),
    );
    let c_agree = ov_calls
        .iter()
        .find(|c| c.pos == (pos_agree_0 + 1) as u32 && c.is_pass())
        .expect("Expected PASS SNV at overlapping R1/R2 agreed site");
    assert_eq!(c_agree.alt_cnt, 20, "Agreed overlap ALT count must be 20, not 40");
    assert!(c_agree.mean_bq >= 37.0, "Agreed overlap must keep max(Q1, Q2)=38, got {}", c_agree.mean_bq);
    assert!(
        !ov_calls.iter().any(|c| c.pos == (pos_disagree_0 + 1) as u32),
        "High-Q R1/R2 disagreement (Q38 vs Q24) must be discarded with 0 false calls: {ov_calls:?}"
    );

    // --- Part C: Somatic 4% VAF SNV & 5.5% VAF indel recovery + 1-stray-read at 150x normal NOT falsely vetoed ---
    let low_snv_0 = 2580usize; // 1-based 2581
    let low_snv_alt = if chr1[low_snv_0] == b'A' { b'T' } else { b'A' };
    let mut tum_low_snv = chr1.clone();
    tum_low_snv[low_snv_0] = low_snv_alt;
    let mut tum_low_del = chr1.clone();
    tum_low_del.drain(2720..2726); // 6-bp somatic del at ~2720

    let som_t1 = dir.path().join("som_t1.fq");
    let som_t2 = dir.path().join("som_t2.fq");
    let som_n1 = dir.path().join("som_n1.fq");
    let som_n2 = dir.path().join("som_n2.fq");
    {
        let mut tw1 = BufWriter::new(File::create(&som_t1).unwrap());
        let mut tw2 = BufWriter::new(File::create(&som_t2).unwrap());
        // ~170x local tumor depth across [2580..2726]:
        // - 7 pairs (~4.0% VAF) carrying low-VAF somatic SNV at chr1:2581
        // - 9 pairs (~5.1% VAF) carrying somatic 6-bp del at chr1:2720
        emit_uniform_pe_coverage(&mut tw1, &mut tw2, "TREF", &chr1, 2460, 2660, 280, 110, 240, None);
        emit_uniform_pe_coverage(&mut tw1, &mut tw2, "TSNV", &tum_low_snv, 2500, 2560, 7, 110, 240, None);
        emit_uniform_pe_coverage(&mut tw1, &mut tw2, "TDEL", &tum_low_del, 2640, 2700, 9, 110, 240, None);
        tw1.flush().unwrap();
        tw2.flush().unwrap();

        let mut nw1 = BufWriter::new(File::create(&som_n1).unwrap());
        let mut nw2 = BufWriter::new(File::create(&som_n2).unwrap());
        // ~155x local matched normal depth with 1 stray del read (normal VAF ~0.65% <= 1.5%)
        emit_uniform_pe_coverage(&mut nw1, &mut nw2, "NREF", &chr1, 2460, 2660, 260, 110, 240, None);
        emit_uniform_pe_coverage(&mut nw1, &mut nw2, "NSTRAY", &tum_low_del, 2665, 2675, 1, 110, 240, None);
        nw1.flush().unwrap();
        nw2.flush().unwrap();
    }

    let t_prof = run_single_pass_profile(
        &idx,
        None,
        None,
        &ProfileConfig {
            r1: som_t1,
            r2: Some(som_t2),
            dedup: false,
            adapter_trim: false,
            ..ProfileConfig::default()
        },
    )
    .unwrap();
    let n_prof = run_single_pass_profile(
        &idx,
        None,
        None,
        &ProfileConfig {
            r1: som_n1,
            r2: Some(som_n2),
            dedup: false,
            adapter_trim: false,
            keep_singletons: true,
            ..ProfileConfig::default()
        },
    )
    .unwrap();

    let paired = run_paired_somatic(
        &idx,
        "TUM",
        &t_prof,
        "NORM",
        &n_prof,
        None,
        None,
        None,
        &PairedSomaticConfig::default(),
    );

    let som_snv = paired
        .variants
        .iter()
        .find(|v| v.base.pos == (low_snv_0 + 1) as u32 && v.base.var_type == "SNV")
        .unwrap_or_else(|| panic!("Expected low-VAF somatic SNV at chr1:2581: {:?}", paired.variants));
    assert_eq!(
        som_snv.somatic_class,
        SomaticClass::Somatic,
        "4% VAF somatic SNV must be called Somatic (vaf={:.4}, tlod={:.2}, filters={:?})",
        som_snv.base.vaf,
        som_snv.tlod,
        som_snv.base.filters
    );
    assert!(
        som_snv.base.vaf >= 0.03 && som_snv.base.vaf < 0.05,
        "Expected 3-5% low VAF, got {:.4}",
        som_snv.base.vaf
    );

    let som_del = paired
        .variants
        .iter()
        .find(|v| v.base.var_type == "DEL" && (2715..=2725).contains(&v.base.pos))
        .unwrap_or_else(|| panic!("Expected low-VAF somatic 6-bp DEL near chr1:2720: {:?}", paired.variants));
    assert_eq!(
        som_del.somatic_class,
        SomaticClass::Somatic,
        "Strong somatic DEL with 1 stray hint read in ~155x normal must be Somatic (n_alt={}, n_dp={}, vaf={:.4}, tlod={:.2}, filters={:?})",
        som_del.normal_alt,
        som_del.normal_dp,
        som_del.base.vaf,
        som_del.tlod,
        som_del.base.filters
    );
    assert!(
        som_del.normal_dp >= 80 && som_del.normal_alt == 1,
        "Expected deep normal (>=80x) with exactly 1 stray indel read, got {}/{}",
        som_del.normal_alt,
        som_del.normal_dp
    );
}

#[test]
fn test_tumor_only_gnomad_indel_filtered_and_excluded_from_tmb() {
    use spurfowl_core::biomarkers::compute_tmb;
    use spurfowl_core::sann::{bind_sann_to_sidx, build_gann_from_files, BuildDbConfig, MmapAnn};

    let dir = tempdir().unwrap();
    let chr1 = gen_dna(55_123, 4_000);

    // Plant TWO 6-bp deletions inside core target [1200..2200]:
    //  1) Germline 6-bp del at 0-based 1500..1506 (1-based anchor pos 1500, present in gnomAD VCF at AF=0.05)
    //  2) Novel somatic 6-bp del at 0-based 1850..1856 (NOT in gnomAD)
    let mut hap_germ_del = chr1.clone();
    hap_germ_del.drain(1500..1506);
    let mut hap_som_del = chr1.clone();
    hap_som_del.drain(1850..1856);

    let sidx = dir.path().join("gnomad_indel.sidx");
    build_index_from_memory(
        &[("chr1".to_owned(), chr1.clone())],
        &[TargetIntervalInput {
            chrom: "chr1".into(),
            start_1based: 1200,
            end_1based: 2200,
            gene_name: "GINDEL".into(),
        }],
        &sidx,
        &IndexBuildConfig {
            minimizer_k: 17,
            enable_decoys: false,
            ..IndexBuildConfig::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&sidx).unwrap();

    // Write gnomAD VCF with the exact germline 6-bp deletion (left-aligned anchor at 1-based 1500) + 1 SNP
    let germ_ref = std::str::from_utf8(&chr1[1499..1506]).unwrap(); // 7 bp (anchor + 6 deleted bases)
    let germ_alt = std::str::from_utf8(&chr1[1499..1500]).unwrap(); // 1 bp anchor
    let snp_ref = chr1[1299] as char;
    let snp_alt = if snp_ref == 'A' { 'G' } else { 'A' };
    let gnomad_vcf = dir.path().join("gnomad.vcf");
    {
        let mut w = BufWriter::new(File::create(&gnomad_vcf).unwrap());
        writeln!(w, "##fileformat=VCFv4.2").unwrap();
        writeln!(w, "##INFO=<ID=AF_popmax,Number=A,Type=Float,Description=\"Popmax AF\">").unwrap();
        writeln!(w, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO").unwrap();
        writeln!(w, "chr1\t1300\t.\t{snp_ref}\t{snp_alt}\t.\tPASS\tAF_popmax=0.25").unwrap();
        writeln!(w, "chr1\t1500\t.\t{germ_ref}\t{germ_alt}\t.\tPASS\tAF_popmax=0.05").unwrap();
        w.flush().unwrap();
    }

    let gann_path = dir.path().join("gnomad_indel.gann");
    let stats = build_gann_from_files(
        &gann_path,
        &BuildDbConfig {
            sidx_path: Some(sidx.clone()),
            gnomad_path: Some(gnomad_vcf),
            ..BuildDbConfig::default()
        },
    )
    .unwrap();
    assert_eq!(stats.num_gnomad_snps, 1);
    assert_eq!(stats.num_gnomad_indels, 1, "Expected 1 gnomAD indel indexed in .gann");

    let ann = MmapAnn::open(&gann_path).unwrap();
    assert_eq!(ann.summary().num_gnomad_indels, 1);
    let binding = bind_sann_to_sidx(&ann, &idx);

    let r1 = dir.path().join("tum_r1.fq");
    let r2 = dir.path().join("tum_r2.fq");
    {
        let mut w1 = BufWriter::new(File::create(&r1).unwrap());
        let mut w2 = BufWriter::new(File::create(&r2).unwrap());
        emit_uniform_pe_coverage(&mut w1, &mut w2, "R1", &chr1, 1360, 1520, 30, 110, 190, None);
        emit_uniform_pe_coverage(&mut w1, &mut w2, "G1", &hap_germ_del, 1365, 1525, 30, 110, 190, None);
        emit_uniform_pe_coverage(&mut w1, &mut w2, "R2", &chr1, 1710, 1870, 30, 110, 190, None);
        emit_uniform_pe_coverage(&mut w1, &mut w2, "S2", &hap_som_del, 1715, 1875, 30, 110, 190, None);
        w1.flush().unwrap();
        w2.flush().unwrap();
    }

    let prof = run_single_pass_profile(
        &idx,
        Some(&ann),
        Some(&binding),
        &ProfileConfig {
            r1,
            r2: Some(r2),
            dedup: false,
            adapter_trim: false,
            ..ProfileConfig::default()
        },
    )
    .unwrap();

    let calls = call_variants(
        &idx,
        &prof,
        Some(&ann),
        Some(&binding),
        None,
        &VariantCallConfig::for_mode(CallingMode::TumorOnly),
    );
    let germ_call = calls
        .iter()
        .find(|c| c.var_type == "DEL" && (1495..=1506).contains(&c.pos))
        .unwrap_or_else(|| panic!("Expected germline DEL call near chr1:1500: {calls:?}"));
    assert!(
        germ_call.filters.contains(&"GERMLINE_GNOMAD"),
        "Germline gnomAD indel must be tagged GERMLINE_GNOMAD (af={}, filters={:?})",
        germ_call.gnomad_af,
        germ_call.filters
    );
    assert!(germ_call.gnomad_af >= 0.04, "Expected gnomAD AF ~0.05, got {}", germ_call.gnomad_af);

    let som_call = calls
        .iter()
        .find(|c| c.var_type == "DEL" && (1845..=1856).contains(&c.pos))
        .unwrap_or_else(|| panic!("Expected novel somatic DEL call near chr1:1850: {calls:?}"));
    assert!(
        som_call.is_pass(),
        "Novel somatic DEL not in gnomAD must PASS, got filters={:?}",
        som_call.filters
    );
    assert_eq!(som_call.gnomad_af, 0.0);

    let tmb = compute_tmb(&idx, &prof, None, &calls, 20, 10);
    assert_eq!(
        tmb.pass_somatic_total, 1,
        "Only the novel somatic indel should count toward tumor-only TMB (germline gnomAD indel excluded), got {}",
        tmb.pass_somatic_total
    );
}

#[test]
fn test_target_sharded_parallel_merge_determinism_1_vs_4_vs_8() {
    use flate2::read::MultiGzDecoder;
    use spurfowl_core::dedup::UmiMode;
    use spurfowl_core::variants::write_variants_vcf_gz;
    use std::io::Read;

    let dir = tempfile::tempdir().unwrap();
    // 16 targets across 2 chromosomes -> exercises all 8 target shards in `ShardPartition`.
    let mut chr1 = gen_dna(2026_1220, 40_000);
    let chr2 = gen_dna(2026_1221, 40_000);
    // Plant a 14-bp mononucleotide MSI locus inside target 1 (chr1:3200..3214)
    chr1[3200..3214].fill(b'A');

    let mut targets = Vec::new();
    let mut c1_starts = Vec::new();
    for i in 0..8usize {
        // Place target 2 close enough to target 1 (400 bp gap, unmerged at pad=150) so a
        // 500-bp fragment spans target 1 (shard 0) -> target 2 (shard 1) as a cross-shard pair!
        let s = if i == 2 { 5_900 } else { 1_000 + i * 3_500 };
        c1_starts.push(s);
        targets.push(TargetIntervalInput {
            chrom: "chr1".into(),
            start_1based: s as u32 + 1,
            end_1based: (s + 1_000) as u32,
            gene_name: format!("G1_{i}"),
        });
    }
    for i in 0..8usize {
        let s = 1_000 + i * 3_500;
        targets.push(TargetIntervalInput {
            chrom: "chr2".into(),
            start_1based: s as u32 + 1,
            end_1based: (s + 1_000) as u32,
            gene_name: format!("G2_{i}"),
        });
    }
    let sidx = dir.path().join("sharded.sidx");
    build_index_from_memory(
        &[("chr1".into(), chr1.clone()), ("chr2".into(), chr2.clone())],
        &targets,
        &sidx,
        &IndexBuildConfig {
            minimizer_k: 17,
            target_pad_bp: 150,
            enable_decoys: false,
            ..IndexBuildConfig::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&sidx).unwrap();
    assert_eq!(idx.targets().len(), 16);

    let flip = |b: u8| match b {
        b'A' => b'G',
        b'G' => b'A',
        b'C' => b'T',
        _ => b'C',
    };
    // Plant an SNV on chr1 target 0 (pos 1500), a 3-bp deletion on chr1 target 3 (pos 11900),
    // and an SNV on chr2 target 12 (pos 15500).
    let mut hap_snv1 = chr1.clone();
    hap_snv1[1499] = flip(chr1[1499]);
    let mut hap_del = Vec::with_capacity(chr1.len() - 3);
    hap_del.extend_from_slice(&chr1[..11_899]);
    hap_del.extend_from_slice(&chr1[11_902..]);
    let mut hap_snv2 = chr2.clone();
    hap_snv2[15_499] = flip(chr2[15_499]);

    let r1_path = dir.path().join("sharded_r1.fq");
    let r2_path = dir.path().join("sharded_r2.fq");
    {
        let mut w1 = BufWriter::new(File::create(&r1_path).unwrap());
        let mut w2 = BufWriter::new(File::create(&r2_path).unwrap());
        // Emit reads spanning all 16 targets, including UMI duplicate families & overlapping mates
        for (i, &s1) in c1_starts.iter().enumerate() {
            let s2 = 1_000 + i * 3_500;
            emit_uniform_pe_coverage(&mut w1, &mut w2, &format!("C1R{i}"), &chr1, s1 + 250, s1 + 650, 20, 120, 185, None);
            emit_uniform_pe_coverage(&mut w1, &mut w2, &format!("C2R{i}"), &chr2, s2 + 250, s2 + 650, 20, 120, 185, None);
        }
        emit_uniform_pe_coverage(&mut w1, &mut w2, "SNV1", &hap_snv1, 1380, 1520, 20, 120, 185, None);
        emit_uniform_pe_coverage(&mut w1, &mut w2, "DEL3", &hap_del, 11_780, 11_920, 20, 120, 185, None);
        emit_uniform_pe_coverage(&mut w1, &mut w2, "SNV2", &hap_snv2, 15_380, 15_520, 20, 120, 185, None);

        // Emit explicit UMI duplicate family (same UMI suffix) + cross-shard concordant pairs
        // spanning target 1 (shard 0: 4351..5650) and target 2 (shard 1: 5751..7050),
        // plus SingleMapped pairs (R2 unmappable poly-N).
        let frag_umi = &hap_snv1[1410..1595];
        for dup_i in 0..4usize {
            let name = format!("UMI_{dup_i}:ACGTACGT");
            write_pe_reads(&mut w1, &mut w2, &name, frag_umi, 120, true, b'I');
        }
        let cross_frag = &chr1[5_460..5_960]; // 500 bp insert: R1 on target 1, R2 on target 2
        for cx in 0..4usize {
            let name = format!("XSHARD_{cx}:CCCCGGGG");
            write_pe_reads(&mut w1, &mut w2, &name, cross_frag, 120, true, b'I');
        }
        let r1_seq = &chr1[4600..4720];
        let r2_unmap = vec![b'N'; 120];
        let q120 = vec![b'I'; 120];
        for sm in 0..4usize {
            writeln!(w1, "@SM_{sm}:TTTTAAAA/1").unwrap();
            w1.write_all(r1_seq).unwrap();
            writeln!(w1, "\n+").unwrap();
            w1.write_all(&q120).unwrap();
            writeln!(w1).unwrap();
            writeln!(w2, "@SM_{sm}:TTTTAAAA/2").unwrap();
            w2.write_all(&r2_unmap).unwrap();
            writeln!(w2, "\n+").unwrap();
            w2.write_all(&q120).unwrap();
            writeln!(w2).unwrap();
        }
        w1.flush().unwrap();
        w2.flush().unwrap();
    }

    let run_with_threads = |n_threads: usize| -> (spurfowl_core::pileup::ProfileResult, String) {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(n_threads)
            .build()
            .unwrap();
        pool.install(|| {
            let prof = run_single_pass_profile(
                &idx,
                None,
                None,
                &ProfileConfig {
                    r1: r1_path.clone(),
                    r2: Some(r2_path.clone()),
                    umi_mode: UmiMode::ColonSuffix,
                    dedup: true,
                    adapter_trim: true,
                    max_arena_bytes: 1024 * 1024, // Tight 1 MiB total -> 128 KiB/shard
                    ..ProfileConfig::default()
                },
            )
            .unwrap();
            let calls = call_variants(
                &idx,
                &prof,
                None,
                None,
                None,
                &VariantCallConfig::for_mode(CallingMode::Germline),
            );
            let vcf_path = dir.path().join(format!("sharded_t{n_threads}.vcf.gz"));
            write_variants_vcf_gz(&vcf_path, &idx, "SHARD_TEST", &calls).unwrap();
            let mut vcf_txt = String::new();
            MultiGzDecoder::new(File::open(&vcf_path).unwrap())
                .read_to_string(&mut vcf_txt)
                .unwrap();
            (prof, vcf_txt)
        })
    };

    let (p1, vcf1) = run_with_threads(1);
    let (p4, vcf4) = run_with_threads(4);
    let (p8, vcf8) = run_with_threads(8);

    assert!(
        vcf1.lines().any(|l| !l.starts_with('#') && l.contains("\tPASS\t")),
        "Expected PASS calls in sharded determinism test"
    );
    for (label, p, vcf) in [("t4", &p4, &vcf4), ("t8", &p8, &vcf8)] {
        assert_eq!(vcf, &vcf1, "VCF mismatch between -t 1 and -{label}");
        assert_eq!(p.target_depth, p1.target_depth, "target_depth mismatch -{label}");
        assert_eq!(p.depth_overflow, p1.depth_overflow, "depth_overflow mismatch -{label}");
        assert_eq!(p.target_read_counts, p1.target_read_counts, "target_read_counts mismatch -{label}");
        assert_eq!(p.target_base_counts, p1.target_base_counts, "target_base_counts mismatch -{label}");
        assert_eq!(p.qc.total_fragments, p1.qc.total_fragments, "total_fragments mismatch -{label}");
        assert_eq!(p.qc.mapped_fragments, p1.qc.mapped_fragments, "mapped_fragments mismatch -{label}");
        assert_eq!(p.qc.duplicate_fragments, p1.qc.duplicate_fragments, "duplicate_fragments mismatch -{label}");
        assert_eq!(p.qc.umi_tagged_fragments, p1.qc.umi_tagged_fragments, "umi_tagged_fragments mismatch -{label}");
        assert_eq!(p.qc.on_core_target_reads, p1.qc.on_core_target_reads, "on_core_target_reads mismatch -{label}");
        assert_eq!(p.qc.on_padded_only_reads, p1.qc.on_padded_only_reads, "on_padded_only_reads mismatch -{label}");
        assert_eq!(p.qc.low_mapq_reads, p1.qc.low_mapq_reads, "low_mapq_reads mismatch -{label}");
        assert_eq!(p.qc.arena_evicted_tiles, p1.qc.arena_evicted_tiles, "arena_evicted_tiles mismatch -{label}");
        assert_eq!(p.qc.arena_dropped_reads, p1.qc.arena_dropped_reads, "arena_dropped_reads mismatch -{label}");
        assert_eq!(p.qc.insert_hist, p1.qc.insert_hist, "insert_hist mismatch -{label}");
        assert_eq!(p.alt_obs.len(), p1.alt_obs.len(), "alt_obs len mismatch -{label}");
        assert_eq!(p.assembled_variants.len(), p1.assembled_variants.len(), "assembled_variants len mismatch -{label}");
        assert_eq!(p.msi_counts.len(), p1.msi_counts.len(), "msi_counts len mismatch -{label}");
        for (a, b) in p.msi_counts.iter().zip(p1.msi_counts.iter()) {
            assert_eq!(a.total_spanning, b.total_spanning, "msi total_spanning mismatch -{label}");
            assert_eq!(a.len_hist, b.len_hist, "msi len_hist mismatch -{label}");
        }
    }
}

#[test]
fn test_wave2_audit_regressions_multiallelic_se_indel_het_gt_del_overhang_and_bat25() {
    use rustc_hash::FxHashMap;
    use spurfowl_core::active_region::AssembledVariant;
    use spurfowl_core::biomarkers::compute_msi;
    use spurfowl_core::microbial::MicrobialAccum;
    use spurfowl_core::pileup::{pack_alt_key, BgTileCounts, CompactAltObs, ProfileResult, StreamQcStats};
    use spurfowl_core::seq::base_to_2bit;

    let dir = tempfile::tempdir().unwrap();

    // --- 1. SF-P0-1 (Multiallelic somatic QUAL/PL/Fisher) & SF-P1-3 (SE large indel) & SF-P2-1 (compare min_normal_dp) ---
    let mut seq = gen_dna(123456, 4000);
    seq[1199] = b'A'; // pos=1200 (1-based)
    seq[1399] = b'C'; // pos=1400 (1-based)
    let targets = vec![TargetIntervalInput {
        chrom: "chr1".into(),
        start_1based: 1000,
        end_1based: 2500,
        gene_name: "TEST".into(),
    }];
    let sidx = dir.path().join("multi.sidx");
    build_index_from_memory(
        &[("chr1".into(), seq.clone())],
        &targets,
        &sidx,
        &IndexBuildConfig {
            minimizer_k: 17,
            target_pad_bp: 100,
            enable_decoys: false,
            ..IndexBuildConfig::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&sidx).unwrap();
    let empty_prof = |dp: u16| ProfileResult {
        target_depth: vec![dp; idx.header().total_padded_bp as usize],
        depth_overflow: FxHashMap::default(),
        alt_obs: FxHashMap::default(),
        bg_tiles: vec![BgTileCounts::default(); 16],
        bg_tile_offsets: vec![0],
        target_read_counts: vec![100],
        target_base_counts: vec![100 * idx.targets()[0].seq_len as u64],
        assembled_variants: Vec::new(),
        active_haplotypes: Vec::new(),
        indel_hints: FxHashMap::default(),
        tracked_sites: FxHashMap::default(),
        builtin_fp_counts: Vec::new(),
        msi_counts: Vec::new(),
        microbial_accum: MicrobialAccum::default(),
        qc: StreamQcStats::default(),
    };
    let mut tum = empty_prof(100);
    let mut nrm = empty_prof(100);
    // pos=1200: homozygous germline A>G (97/100 in T, 100/100 in N) + 3% 3rd-base A>T seq error in T
    tum.alt_obs.insert(
        pack_alt_key(0, 1200, base_to_2bit(b'G')),
        CompactAltObs {
            alt_fwd: 49, alt_rev: 48, alt_f1r2: 49, alt_f2r1: 48,
            bq_sum: 97 * 35, mapq_sum: 97 * 60, near_end_cnt: 0, clipped_cnt: 0,
        },
    );
    nrm.alt_obs.insert(
        pack_alt_key(0, 1200, base_to_2bit(b'G')),
        CompactAltObs {
            alt_fwd: 50, alt_rev: 50, alt_f1r2: 50, alt_f2r1: 50,
            bq_sum: 100 * 35, mapq_sum: 100 * 60, near_end_cnt: 0, clipped_cnt: 0,
        },
    );
    tum.alt_obs.insert(
        pack_alt_key(0, 1200, base_to_2bit(b'T')),
        CompactAltObs {
            alt_fwd: 2, alt_rev: 1, alt_f1r2: 2, alt_f2r1: 1,
            bq_sum: 3 * 25, mapq_sum: 3 * 60, near_end_cnt: 0, clipped_cnt: 0,
        },
    );
    // Control pos=1400: biallelic C>T 3% Q25 error
    tum.alt_obs.insert(
        pack_alt_key(0, 1400, base_to_2bit(b'T')),
        CompactAltObs {
            alt_fwd: 2, alt_rev: 1, alt_f1r2: 2, alt_f2r1: 1,
            bq_sum: 3 * 25, mapq_sum: 3 * 60, near_end_cnt: 0, clipped_cnt: 0,
        },
    );
    let mut cfg = PairedSomaticConfig::default();
    cfg.variant_cfg.min_vaf = 0.02;
    cfg.variant_cfg.min_alt = 3;
    let rep = run_paired_somatic(&idx, "T", &tum, "N", &nrm, None, None, None, &cfg);
    let multi_err = rep
        .variants
        .iter()
        .find(|v| v.base.pos == 1200 && v.base.alt_allele == "T")
        .expect("multiallelic 3rd-base error should be evaluated");
    let ctrl_err = rep
        .variants
        .iter()
        .find(|v| v.base.pos == 1400 && v.base.alt_allele == "T")
        .expect("biallelic control error should be evaluated");
    assert!(
        (multi_err.base.qual - ctrl_err.base.qual).abs() < 1e-6,
        "SF-P0-1: multiallelic QUAL ({:.2}) must match biallelic control ({:.2})",
        multi_err.base.qual,
        ctrl_err.base.qual
    );
    assert!(
        (multi_err.tlod - ctrl_err.tlod).abs() < 1e-6
            && (multi_err.fisher_p - ctrl_err.fisher_p).abs() < 1e-9,
        "SF-P0-1: multiallelic TLOD/FisherP must match biallelic control"
    );
    assert_ne!(
        multi_err.somatic_class,
        SomaticClass::Somatic,
        "SF-P0-1: 3% Q25 error on 1/1 germline site must NOT be Somatic PASS"
    );

    // SF-P1-3: Single-end 52-bp CALR-like deletion (concordant_pairs=0, f1r2=f2r1=0, balanced fwd/rev)
    let mut se_tum = empty_prof(100);
    se_tum.qc.concordant_pairs = 0; // single-end library
    let ref53 = seq[1099..1152].to_vec();
    let alt1 = vec![seq[1099]];
    se_tum.assembled_variants.push(AssembledVariant {
        target_id: 0,
        chrom_id: 0,
        pos: 1100,
        ref_allele: ref53,
        alt_allele: alt1,
        alt_count: 35,
        ref_count_local: 65,
        alt_fwd: 17,
        alt_rev: 18,
        alt_f1r2: 0,
        alt_f2r1: 0,
        bq_sum: 35 * 35,
        mapq_sum: 35 * 55,
        haplotype_lod: 80.0,
        is_itd: false,
        diploid_gt_code: 1,
        diploid_gq: 99,
        diploid_qual: 400.0,
    });
    // Also plant a 1-strand SE artifact at pos=1600 (alt_fwd=35, alt_rev=0) -> must be rejected!
    let ref53_art = seq[1599..1652].to_vec();
    let alt1_art = vec![seq[1599]];
    se_tum.assembled_variants.push(AssembledVariant {
        target_id: 0,
        chrom_id: 0,
        pos: 1600,
        ref_allele: ref53_art,
        alt_allele: alt1_art,
        alt_count: 35,
        ref_count_local: 65,
        alt_fwd: 35,
        alt_rev: 0,
        alt_f1r2: 0,
        alt_f2r1: 0,
        bq_sum: 35 * 35,
        mapq_sum: 35 * 55,
        haplotype_lod: 80.0,
        is_itd: false,
        diploid_gt_code: 1,
        diploid_gq: 99,
        diploid_qual: 400.0,
    });
    let se_rep = run_paired_somatic(
        &idx,
        "SE_T",
        &se_tum,
        "SE_N",
        &empty_prof(100),
        None,
        None,
        None,
        &PairedSomaticConfig::default(),
    );
    let se_calr = se_rep
        .variants
        .iter()
        .find(|v| v.base.pos == 1100)
        .expect("SE 52-bp DEL must be called");
    assert_eq!(
        se_calr.somatic_class,
        SomaticClass::Somatic,
        "SF-P1-3: balanced single-end 52-bp DEL must pass as Somatic, got {:?}",
        se_calr.base.filters
    );
    let se_art = se_rep
        .variants
        .iter()
        .find(|v| v.base.pos == 1600)
        .expect("SE 1-strand 52-bp DEL should be evaluated");
    assert_ne!(
        se_art.somatic_class,
        SomaticClass::Somatic,
        "SF-P1-3: 1-strand single-end 52-bp DEL must still be rejected"
    );

    // --- 2. SF-P1-4 (Germline het indels stay 0/1 even under hap-sorted REF-first arrival)
    //     & SF-P1-5 (Zero phantom overhang PASS SNVs inside 52-bp deletion span) ---
    let mut seq2 = gen_dna(555_111, 7000);
    // Avoid accidental homopolymers near planted sites
    let t2 = vec![TargetIntervalInput {
        chrom: "chr1".into(),
        start_1based: 500,
        end_1based: 6000,
        gene_name: "HETINDEL".into(),
    }];
    let sidx2 = dir.path().join("het_indel.sidx");
    build_index_from_memory(
        &[("chr1".into(), seq2.clone())],
        &t2,
        &sidx2,
        &IndexBuildConfig {
            minimizer_k: 17,
            target_pad_bp: 150,
            enable_decoys: false,
            ..IndexBuildConfig::default()
        },
    )
    .unwrap();
    let idx2 = MmapIndex::open(&sidx2).unwrap();
    // Build ALT haplotype with 3-bp DEL at 800, 10-bp DEL at 2300, 52-bp DEL at 3800, 5-bp INS at 5300
    let mut hap_alt = Vec::with_capacity(seq2.len());
    hap_alt.extend_from_slice(&seq2[..800]);
    hap_alt.extend_from_slice(&seq2[803..2300]);
    hap_alt.extend_from_slice(&seq2[2310..3800]);
    hap_alt.extend_from_slice(&seq2[3852..5300]);
    hap_alt.extend_from_slice(b"GCTAG");
    hap_alt.extend_from_slice(&seq2[5300..]);
    let mut r1_pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    let mut r2_pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    // Emit ALL REF pairs FIRST, then ALL ALT pairs (worst-case hap-sorted order that previously
    // triggered REF arrival before tile activation -> av.ref_count_local == 0 -> GT=1/1!)
    for &is_alt in &[false, true] {
        let hseq = if is_alt { &hap_alt } else { &seq2 };
        let mut p = 450usize;
        while p + 250 < hseq.len().min(6100) {
            let r1 = hseq[p..p + 150].to_vec();
            let r2 = revcomp(&hseq[p + 100..p + 250]);
            r1_pairs.push((r1, vec![b'I'; 150]));
            r2_pairs.push((r2, vec![b'I'; 150]));
            p += 9; // ~33x per haplotype -> ~66x diploid
        }
    }
    let hr1 = dir.path().join("het_r1.fq");
    let hr2 = dir.path().join("het_r2.fq");
    {
        let mut w1 = BufWriter::new(File::create(&hr1).unwrap());
        let mut w2 = BufWriter::new(File::create(&hr2).unwrap());
        for (i, ((s1, q1), (s2, q2))) in r1_pairs.iter().zip(r2_pairs.iter()).enumerate() {
            writeln!(w1, "@h{i}/1").unwrap();
            w1.write_all(s1).unwrap();
            writeln!(w1, "\n+").unwrap();
            w1.write_all(q1).unwrap();
            writeln!(w1).unwrap();
            writeln!(w2, "@h{i}/2").unwrap();
            w2.write_all(s2).unwrap();
            writeln!(w2, "\n+").unwrap();
            w2.write_all(q2).unwrap();
            writeln!(w2).unwrap();
        }
    }
    let hprof = run_single_pass_profile(
        &idx2,
        None,
        None,
        &ProfileConfig {
            r1: hr1,
            r2: Some(hr2),
            dedup: false,
            adapter_trim: false,
            ..ProfileConfig::default()
        },
    )
    .unwrap();
    let hcalls = call_variants(
        &idx2,
        &hprof,
        None,
        None,
        None,
        &VariantCallConfig::for_mode(CallingMode::Germline),
    );
    for &site in &[800u32, 2300, 3800, 5300] {
        let vc = hcalls
            .iter()
            .find(|v| (v.pos as i64 - site as i64).abs() <= 10 && v.var_type != "SNV" && v.filters.is_empty())
            .unwrap_or_else(|| panic!("Expected PASS het indel near {site}, calls={hcalls:#?}"));
        assert_eq!(
            vc.genotype, "0/1",
            "SF-P1-4: 50/50 het indel at {site} must stay 0/1 even under hap-sorted REF-first order, got {} (vaf={:.2})",
            vc.genotype, vc.vaf
        );
    }
    let phantom_snvs: Vec<_> = hcalls
        .iter()
        .filter(|v| v.var_type == "SNV" && v.filters.is_empty() && (3795..=3860).contains(&v.pos))
        .collect();
    assert!(
        phantom_snvs.is_empty(),
        "SF-P1-5: 52-bp deletion span must NOT emit phantom overhang PASS SNVs, got {phantom_snvs:#?}"
    );

    // --- 3. SF-P1-2 E2E: 25-bp BAT-25 clonal -5 bp contraction through full alignment + MSI ---
    seq2 = gen_dna(888_999, 4500);
    let mut msi_targs = Vec::new();
    for m in 0..6u32 {
        let s = 300 + m * 600;
        let hp_s = (s + 150) as usize;
        seq2[hp_s - 1] = b'C';
        for k in 0..25 {
            seq2[hp_s + k] = b'A';
        }
        seq2[hp_s + 25] = b'G';
        msi_targs.push(TargetIntervalInput {
            chrom: "chr1".into(),
            start_1based: s,
            end_1based: s + 350,
            gene_name: format!("BAT25_{m}"),
        });
    }
    let sidx3 = dir.path().join("bat25_e2e.sidx");
    build_index_from_memory(
        &[("chr1".into(), seq2.clone())],
        &msi_targs,
        &sidx3,
        &IndexBuildConfig {
            minimizer_k: 17,
            target_pad_bp: 50,
            enable_decoys: false,
            ..IndexBuildConfig::default()
        },
    )
    .unwrap();
    let idx3 = MmapIndex::open(&sidx3).unwrap();
    let br1 = dir.path().join("bat_r1.fq");
    let br2 = dir.path().join("bat_r2.fq");
    {
        let mut w1 = BufWriter::new(File::create(&br1).unwrap());
        let mut w2 = BufWriter::new(File::create(&br2).unwrap());
        let q150 = vec![b'I'; 150];
        let mut rid = 0u64;
        for m in 0..6u32 {
            let s = (300 + m * 600) as usize;
            let hp_s = s + 150;
            // Construct contracted locus sequence (25-bp A -> 20-bp A)
            let mut contracted = Vec::new();
            contracted.extend_from_slice(&seq2[hp_s - 120..hp_s]);
            contracted.extend_from_slice(&[b'A'; 20]);
            contracted.extend_from_slice(&seq2[hp_s + 25..hp_s + 180]);
            for k in 0..40usize {
                let off = (k % 20) + 5;
                let r1 = &contracted[off..off + 150];
                let r2 = revcomp(&contracted[off + 40..off + 190]);
                writeln!(w1, "@b{rid}/1").unwrap();
                w1.write_all(r1).unwrap();
                writeln!(w1, "\n+").unwrap();
                w1.write_all(&q150).unwrap();
                writeln!(w1).unwrap();
                writeln!(w2, "@b{rid}/2").unwrap();
                w2.write_all(&r2).unwrap();
                writeln!(w2, "\n+").unwrap();
                w2.write_all(&q150).unwrap();
                writeln!(w2).unwrap();
                rid += 1;
            }
        }
    }
    let bprof = run_single_pass_profile(
        &idx3,
        None,
        None,
        &ProfileConfig {
            r1: br1,
            r2: Some(br2),
            dedup: false,
            adapter_trim: false,
            ..ProfileConfig::default()
        },
    )
    .unwrap();
    let msi_rep = compute_msi(&idx3, &bprof.msi_counts, None, 15);
    assert_eq!(
        msi_rep.status, "MSI_High",
        "SF-P1-2 E2E: 25-bp BAT-25 clonal -5bp contraction must be MSI_High, got {msi_rep:?}"
    );
    assert_eq!(msi_rep.unstable_loci, 6);
}

#[test]
fn test_round3_audit_regressions_multiallelic_strand_hom_itds_and_cis_clip() {
    use rustc_hash::FxHashMap;
    use spurfowl_core::microbial::MicrobialAccum;
    use spurfowl_core::pileup::{pack_alt_key, BgTileCounts, CompactAltObs, ProfileResult, StreamQcStats};
    use spurfowl_core::seq::base_to_2bit;

    let dir = tempfile::tempdir().unwrap();

    // 1. R2-P1-1: Multiallelic 1-strand artifact on 1/1 germline site must get STRAND_BIAS
    let mut seq = gen_dna(12345, 3000);
    seq[1199] = b'A';
    seq[1399] = b'A';
    let sidx1 = dir.path().join("r3_p1_1.sidx");
    build_index_from_memory(
        &[("chr1".into(), seq.clone())],
        &[TargetIntervalInput {
            chrom: "chr1".into(),
            start_1based: 1000,
            end_1based: 2000,
            gene_name: "G1".into(),
        }],
        &sidx1,
        &IndexBuildConfig {
            minimizer_k: 17,
            target_pad_bp: 100,
            enable_decoys: false,
            ..IndexBuildConfig::default()
        },
    )
    .unwrap();
    let idx1 = MmapIndex::open(&sidx1).unwrap();
    let n_tiles = (idx1.targets()[0].seq_len as usize).div_ceil(50).max(1);
    let mk_p = || ProfileResult {
        target_depth: vec![100u16; idx1.header().total_padded_bp as usize],
        depth_overflow: FxHashMap::default(),
        alt_obs: FxHashMap::default(),
        bg_tiles: vec![
            BgTileCounts { fwd: 50, rev: 50, f1r2: 50, f2r1: 50 };
            n_tiles
        ],
        bg_tile_offsets: vec![0],
        target_read_counts: vec![100],
        target_base_counts: vec![100 * idx1.targets()[0].seq_len as u64],
        assembled_variants: Vec::new(),
        active_haplotypes: Vec::new(),
        indel_hints: FxHashMap::default(),
        tracked_sites: FxHashMap::default(),
        builtin_fp_counts: Vec::new(),
        msi_counts: Vec::new(),
        microbial_accum: MicrobialAccum::default(),
        qc: StreamQcStats { concordant_pairs: 1000, ..StreamQcStats::default() },
    };
    let mut tum = mk_p();
    let mut nrm = mk_p();
    tum.alt_obs.insert(
        pack_alt_key(0, 1200, base_to_2bit(b'G')),
        CompactAltObs {
            alt_fwd: 44, alt_rev: 50, alt_f1r2: 47, alt_f2r1: 47,
            bq_sum: 94 * 35, mapq_sum: 94 * 60, near_end_cnt: 0, clipped_cnt: 0,
        },
    );
    nrm.alt_obs.insert(
        pack_alt_key(0, 1200, base_to_2bit(b'G')),
        CompactAltObs {
            alt_fwd: 50, alt_rev: 50, alt_f1r2: 50, alt_f2r1: 50,
            bq_sum: 100 * 35, mapq_sum: 100 * 60, near_end_cnt: 0, clipped_cnt: 0,
        },
    );
    for &pos in &[1200u32, 1400] {
        tum.alt_obs.insert(
            pack_alt_key(0, pos, base_to_2bit(b'T')),
            CompactAltObs {
                alt_fwd: 6, alt_rev: 0, alt_f1r2: 3, alt_f2r1: 3,
                bq_sum: 6 * 30, mapq_sum: 6 * 60, near_end_cnt: 0, clipped_cnt: 0,
            },
        );
    }
    let rep = run_paired_somatic(&idx1, "T", &tum, "N", &nrm, None, None, None, &PairedSomaticConfig::default());
    let m1200 = rep.variants.iter().find(|v| v.base.pos == 1200 && v.base.alt_allele == "T").unwrap();
    let c1400 = rep.variants.iter().find(|v| v.base.pos == 1400 && v.base.alt_allele == "T").unwrap();
    assert!((m1200.base.strand_p - c1400.base.strand_p).abs() < 1e-9);
    assert!(m1200.base.filters.contains(&"STRAND_BIAS"));
    assert_ne!(m1200.somatic_class, SomaticClass::Somatic);

    // 2. R2-P1-4: 100% Homozygous 48-bp & 60-bp ITDs must genotype 1/1 with VAF == 1.000
    let seq2 = gen_dna(314159, 6000);
    let sidx2 = dir.path().join("r3_hom_itd.sidx");
    build_index_from_memory(
        &[("chr1".into(), seq2.clone())],
        &[TargetIntervalInput {
            chrom: "chr1".into(),
            start_1based: 1000,
            end_1based: 5000,
            gene_name: "ITDG".into(),
        }],
        &sidx2,
        &IndexBuildConfig {
            minimizer_k: 17,
            target_pad_bp: 100,
            enable_decoys: false,
            ..IndexBuildConfig::default()
        },
    )
    .unwrap();
    let idx2 = MmapIndex::open(&sidx2).unwrap();
    let mut hom_seq = Vec::new();
    hom_seq.extend_from_slice(&seq2[..2000]);
    hom_seq.extend_from_slice(&seq2[1952..2000]); // 48-bp ITD
    hom_seq.extend_from_slice(&seq2[2000..3500]);
    hom_seq.extend_from_slice(&seq2[3440..3500]); // 60-bp ITD
    hom_seq.extend_from_slice(&seq2[3500..]);
    let ir1 = dir.path().join("hom_itd_1.fq");
    let ir2 = dir.path().join("hom_itd_2.fq");
    {
        let mut w1 = BufWriter::new(File::create(&ir1).unwrap());
        let mut w2 = BufWriter::new(File::create(&ir2).unwrap());
        let q150 = vec![b'I'; 150];
        let mut rid = 0u64;
        let mut p = 1200usize;
        while p + 220 < hom_seq.len().min(5100) {
            writeln!(w1, "@hi{rid}/1").unwrap();
            w1.write_all(&hom_seq[p..p + 150]).unwrap();
            writeln!(w1, "\n+").unwrap();
            w1.write_all(&q150).unwrap();
            writeln!(w1).unwrap();
            writeln!(w2, "@hi{rid}/2").unwrap();
            w2.write_all(&revcomp(&hom_seq[p + 70..p + 220])).unwrap();
            writeln!(w2, "\n+").unwrap();
            w2.write_all(&q150).unwrap();
            writeln!(w2).unwrap();
            rid += 1;
            p += 5;
        }
    }
    let iprof = run_single_pass_profile(
        &idx2,
        None,
        None,
        &ProfileConfig {
            r1: ir1,
            r2: Some(ir2),
            dedup: false,
            adapter_trim: false,
            ..ProfileConfig::default()
        },
    )
    .unwrap();
    let icalls = call_variants(&idx2, &iprof, None, None, None, &VariantCallConfig::for_mode(CallingMode::Germline));
    for expected_len in [48usize, 60] {
        let itd = icalls
            .iter()
            .find(|c| c.var_type == "ITD" && c.ref_allele.len().abs_diff(c.alt_allele.len()) == expected_len)
            .unwrap_or_else(|| panic!("Expected {expected_len}-bp ITD call, got {icalls:#?}"));
        assert_eq!(itd.genotype, "1/1", "R2-P1-4: 100% HOM {expected_len}-bp ITD must be 1/1, got {itd:?}");
        assert!(itd.vaf >= 0.95, "R2-P1-4: 100% HOM {expected_len}-bp ITD VAF must be >=0.95, got {:.3}", itd.vaf);
    }

    // 2b. R3-P2-1: 100% homozygous 140-bp ITD on 250-bp reads (Pair-HMM band cap widened 120 -> 200)
    let mut hom140_seq = Vec::new();
    hom140_seq.extend_from_slice(&seq2[..3000]);
    hom140_seq.extend_from_slice(&seq2[2860..3000]); // 140-bp ITD
    hom140_seq.extend_from_slice(&seq2[3000..]);
    let ir140_1 = dir.path().join("hom_itd140_1.fq");
    let ir140_2 = dir.path().join("hom_itd140_2.fq");
    {
        let mut w1 = BufWriter::new(File::create(&ir140_1).unwrap());
        let mut w2 = BufWriter::new(File::create(&ir140_2).unwrap());
        let q250 = vec![b'I'; 250];
        let mut rid = 0u64;
        let mut p = 2100usize;
        while p + 330 < hom140_seq.len().min(4100) {
            writeln!(w1, "@hl{rid}/1").unwrap();
            w1.write_all(&hom140_seq[p..p + 250]).unwrap();
            writeln!(w1, "\n+").unwrap();
            w1.write_all(&q250).unwrap();
            writeln!(w1).unwrap();
            writeln!(w2, "@hl{rid}/2").unwrap();
            w2.write_all(&revcomp(&hom140_seq[p + 80..p + 330])).unwrap();
            writeln!(w2, "\n+").unwrap();
            w2.write_all(&q250).unwrap();
            writeln!(w2).unwrap();
            rid += 1;
            p += 8;
        }
    }
    let iprof140 = run_single_pass_profile(
        &idx2,
        None,
        None,
        &ProfileConfig {
            r1: ir140_1,
            r2: Some(ir140_2),
            dedup: false,
            adapter_trim: false,
            ..ProfileConfig::default()
        },
    )
    .unwrap();
    let icalls140 = call_variants(&idx2, &iprof140, None, None, None, &VariantCallConfig::for_mode(CallingMode::Germline));
    let itd140 = icalls140
        .iter()
        .find(|c| c.var_type == "ITD" && c.ref_allele.len().abs_diff(c.alt_allele.len()) == 140)
        .unwrap_or_else(|| panic!("Expected 140-bp ITD call, got {icalls140:#?}"));
    assert_eq!(itd140.genotype, "1/1", "R3-P2-1: 100% HOM 140-bp ITD must be 1/1, got {itd140:?}");
    assert!(itd140.vaf >= 0.95, "R3-P2-1: 100% HOM 140-bp ITD VAF must be >=0.95, got {:.3}", itd140.vaf);

    // 3. R2-P2-2: Cis SNV 5 bp from a passing 52-bp DEL must PASS (not CLIP_ARTIFACT)
    let seq3 = gen_dna(555_111, 6000);
    let sidx3 = dir.path().join("r3_cis.sidx");
    build_index_from_memory(
        &[("chr1".into(), seq3.clone())],
        &[TargetIntervalInput {
            chrom: "chr1".into(),
            start_1based: 500,
            end_1based: 5000,
            gene_name: "CISG".into(),
        }],
        &sidx3,
        &IndexBuildConfig {
            minimizer_k: 17,
            target_pad_bp: 150,
            enable_decoys: false,
            ..IndexBuildConfig::default()
        },
    )
    .unwrap();
    let idx3 = MmapIndex::open(&sidx3).unwrap();
    let mut hap1 = Vec::new();
    hap1.extend_from_slice(&seq3[..2500]);
    hap1[2494] = if seq3[2494] == b'A' { b'G' } else { b'A' }; // 1-based 2495, 5 bp left of 52-bp DEL
    hap1.extend_from_slice(&seq3[2552..]);
    let cr1 = dir.path().join("cis_1.fq");
    let cr2 = dir.path().join("cis_2.fq");
    {
        let mut w1 = BufWriter::new(File::create(&cr1).unwrap());
        let mut w2 = BufWriter::new(File::create(&cr2).unwrap());
        let q150 = vec![b'I'; 150];
        let mut rid = 0u64;
        for hseq in [&hap1, &seq3] {
            let mut p = 1800usize;
            while p + 220 < 3400 {
                writeln!(w1, "@c{rid}/1").unwrap();
                w1.write_all(&hseq[p..p + 150]).unwrap();
                writeln!(w1, "\n+").unwrap();
                w1.write_all(&q150).unwrap();
                writeln!(w1).unwrap();
                writeln!(w2, "@c{rid}/2").unwrap();
                w2.write_all(&revcomp(&hseq[p + 70..p + 220])).unwrap();
                writeln!(w2, "\n+").unwrap();
                w2.write_all(&q150).unwrap();
                writeln!(w2).unwrap();
                rid += 1;
                p += 8;
            }
        }
    }
    let cprof = run_single_pass_profile(
        &idx3,
        None,
        None,
        &ProfileConfig {
            r1: cr1,
            r2: Some(cr2),
            dedup: false,
            adapter_trim: false,
            ..ProfileConfig::default()
        },
    )
    .unwrap();
    let ccalls = call_variants(&idx3, &cprof, None, None, None, &VariantCallConfig::for_mode(CallingMode::Germline));
    let cis_snv = ccalls.iter().find(|c| c.pos == 2495 && c.var_type == "SNV").expect("Cis SNV at 2495 must be called");
    assert!(
        cis_snv.is_pass(),
        "R2-P2-2: Cis SNV 5 bp from passing 52-bp DEL must PASS, got filters={:?}",
        cis_snv.filters
    );
}
