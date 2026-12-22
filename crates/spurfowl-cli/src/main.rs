//! `spurfowl`: pure-Rust, single-pass, zero-BAM Whole Exome Sequencing (WES) & targeted DNA panel
//! genomic profiler.

#![forbid(unsafe_code)]

use clap::{Parser, Subcommand};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::Instant;
use spurfowl_core::active_region::synthesize_probes_from_assembled;
use spurfowl_core::biomarkers::{
    build_msi_pon_from_sprof_paths, compute_capture_qc, compute_msi_with_pon, compute_tmb,
    estimate_contamination, infer_dna_sex, write_msi_tsv, write_tmb_tsv, MsiPonTable, TmbReport,
};
use spurfowl_core::cnv::{
    call_cnv_and_purity_full, gc_and_length_normalized_log2_depth, write_cnv_focal_tsv,
    write_cnv_segments_tsv, write_cnv_targets_tsv_gz, CnvPonBaseline,
};
use spurfowl_core::compare::{
    run_paired_somatic, write_acquired_loh_tsv, write_paired_variants_tsv_gz,
    write_paired_variants_vcf_gz, PairedSomaticConfig, SomaticClass,
};
use spurfowl_core::dedup::UmiMode;
use spurfowl_core::fingerprint::{
    compare_genotype_vectors, extract_genotype_vector, fingerprint_dna_sample,
    fingerprint_dna_sample_builtin, run_cross_assay_cohort_qc, run_zero_index_fastq_qc,
    write_fingerprint_tsv, write_kinship_tsv, write_profile_fp_sites_tsv_gz, write_swaps_tsv,
    FastqQcConfig, FastqQcInput, QcAssayMode, SampleGenotypeVector,
};
use spurfowl_core::index::{build_index_from_files, IndexBuildConfig, MmapIndex};
use spurfowl_core::microbial::{
    summarize_microbial, summarize_microbial_builtin, write_microbial_tsv,
    DEFAULT_MICROBIAL_STRIDE_SHIFT,
};
use spurfowl_core::orf::OrfAnnotator;
use spurfowl_core::pileup::{pack_alt_key, pack_genomic_key, run_single_pass_profile, ProfileConfig};
use spurfowl_core::seq::base_to_2bit;
use spurfowl_core::sann::{
    bind_sann_to_sidx, build_gann_from_files, write_msi_pon_tsv_gz, BuildDbConfig, MmapAnn,
    SannBinding, GNOMAD_FLAG_COMMON_BAF,
};
use spurfowl_core::sprof::{read_sprof_with_meta, write_sprof_with_meta, SprofMeta};
use spurfowl_core::variants::{
    call_variants, write_variants_tsv_gz, write_variants_vcf_gz, CallingMode, VariantCallConfig,
};
use spurfowl_core::{Result, SpurfowlError};

#[derive(Parser)]
#[command(
    name = "spurfowl",
    version,
    about = "Pure-Rust, single-pass, zero-BAM Whole Exome Sequencing (WES) & targeted DNA panel genomic profiler"
)]
struct Cli {
    /// Number of worker threads (default: all available logical CPUs).
    #[arg(short = 't', long = "threads", global = true)]
    threads: Option<usize>,

    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// Build a zero-copy `.sidx` v3 padded-target + whole-genome competitive decoy index.
    Index {
        /// Reference genome FASTA (plain or `.fa.gz`).
        #[arg(long = "fasta")]
        fasta: PathBuf,
        /// Capture BED file (0-based half-open intervals, optional col4 gene symbol).
        #[arg(long = "bed")]
        bed: Option<PathBuf>,
        /// Optional GENCODE GTF2.2 (used to extract CDS/exon targets if `--bed` is omitted).
        #[arg(long = "gtf")]
        gtf: Option<PathBuf>,
        /// Output `.sidx` path.
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// Symmetric target padding in bp (default `200` bp to cover splice flanks & capture shoulders).
        #[arg(long = "pad", default_value_t = 200)]
        pad: u32,
        /// Minimizer k-mer size (odd, 5..=27, default `19`).
        #[arg(short = 'k', long = "k", default_value_t = 19)]
        k: usize,
        /// Minimizer window size (default `8` for 8-wide SWAR fast path).
        #[arg(short = 'w', long = "w", default_value_t = 8)]
        w: usize,
        /// Disable whole-genome competitive decoy extraction.
        #[arg(long = "no-decoys", default_value_t = false)]
        no_decoys: bool,
        /// Decoy cluster window padding in bp (default `250`).
        #[arg(long = "decoy-pad", default_value_t = 250)]
        decoy_pad: usize,
        /// Minimum distinct same-target minimizers per decoy cluster (default `5`).
        #[arg(long = "decoy-min-hits", default_value_t = 5)]
        decoy_min_hits: usize,
    },

    /// Inspect a `.sidx` v3 index (chroms, targets, decoys, minimizers, size) with optional CRC32 verification.
    InspectIndex {
        /// Path to `.sidx` v3 index.
        #[arg(short = 'x', long = "index")]
        index: PathBuf,
        /// Re-verify all section CRC32 checksums in parallel.
        #[arg(long = "verify-crc", default_value_t = false)]
        verify_crc: bool,
    },

    /// Compile open-license annotation, PoN, cell-line fingerprint, and microbial tracks into canonical `.gann` v1.
    BuildDb {
        /// Output `.gann` path.
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// Optional `.sidx` index to restrict gnomAD/REDIportal tracks to target intervals.
        #[arg(short = 'x', long = "index")]
        sidx: Option<PathBuf>,
        /// Optional human reference FASTA (plain or `.gz`) for human k-mer subtraction from microbial panel.
        #[arg(long = "fasta")]
        fasta: Option<PathBuf>,
        /// Optional human GTF2.2 annotation (plain or `.gtf.gz`) paired with `--fasta` to subtract spliced human exon-exon junction and 1-bp exonic k-mers from the microbial/cross-species panel.
        #[arg(long = "gtf")]
        gtf: Option<PathBuf>,
        /// Optional gnomAD VCF or TSV (`chrom pos ref alt af_popmax`).
        #[arg(long = "gnomad")]
        gnomad: Option<PathBuf>,
        /// Minimum gnomAD popmax AF to retain (default `1e-4`).
        #[arg(long = "min-gnomad-af", default_value_t = 1e-4)]
        min_gnomad_af: f32,
        /// Optional REDIportal RNA-editing table TSV (plain or `.gz`).
        #[arg(long = "rediportal")]
        rediportal: Option<PathBuf>,
        /// Optional ClinVar VCF (retains Pathogenic / Likely_pathogenic).
        #[arg(long = "clinvar")]
        clinvar: Option<PathBuf>,
        /// Optional CancerHotspots / COSMIC / CIViC TSV.
        #[arg(long = "hotspots")]
        hotspots: Option<PathBuf>,
        /// Optional Panel-of-Normals (PoN) VCF or TSV artifact blacklist.
        #[arg(long = "pon")]
        pon: Option<PathBuf>,
        /// Optional explicit fingerprint SNP TSV.
        #[arg(long = "fp-snps")]
        fp_snps: Option<PathBuf>,
        /// Optional DepMap/CCLE cell-line metadata CSV/TSV (`Model.csv`).
        #[arg(long = "cell-lines-meta")]
        cell_lines_meta: Option<PathBuf>,
        /// Optional Cellosaurus synonyms TSV.
        #[arg(long = "cellosaurus-synonyms")]
        cellosaurus_synonyms: Option<PathBuf>,
        /// Optional cell-line genotype matrix TSV/CSV/VCF.
        #[arg(long = "cell-lines-gt")]
        cell_lines_gt: Option<PathBuf>,
        /// Optional custom masked regions BED (0-based half-open).
        #[arg(long = "masked-regions")]
        masked_regions: Option<PathBuf>,
        /// Disable built-in GRCh38 MHC/HLA/Ig/TCR masks.
        #[arg(long = "no-builtin-masks", default_value_t = false)]
        no_builtin_masks: bool,
        /// Optional microbial/viral/mouse-PDX manifest TSV (`Name\tCategory\tAccession\tFasta_Path`).
        #[arg(long = "microbial-manifest")]
        microbial_manifest: Option<PathBuf>,
        /// Log2 hash-subsampling stride for microbial k-mers (default `3` => 1/8 density).
        #[arg(long = "microbial-stride-shift", default_value_t = DEFAULT_MICROBIAL_STRIDE_SHIFT)]
        microbial_stride_shift: u8,
        /// Optional per-locus normal MSI Panel-of-Normals TSV / `.msipon.tsv.gz` (embeds `SECTION_MSI_PON`).
        #[arg(long = "msi-pon")]
        msi_pon: Option<PathBuf>,
    },

    /// Inspect a `.gann` v1 (or legacy `.lann`/`.sann` v1) companion DB and optionally verify REF compatibility against `.sidx`.
    InspectDb {
        /// Path to `.gann`, `.lann`, or `.sann` companion DB.
        #[arg(short = 'd', long = "db")]
        db: PathBuf,
        /// Optional `.sidx` v3 index for REF-base compatibility check.
        #[arg(short = 'x', long = "index")]
        sidx: Option<PathBuf>,
        /// Verify all section CRC32 checksums in parallel.
        #[arg(long = "verify-crc", default_value_t = false)]
        verify_crc: bool,
    },

    /// Single-sample WES / targeted DNA panel profiling (germline or tumor-only somatic).
    Profile {
        /// Path to `.sidx` v3 index.
        #[arg(short = 'x', long = "index")]
        index: PathBuf,
        /// Optional `.gann` v1 (or legacy `.lann`/`.sann`) companion annotation/fingerprint/microbial DB.
        #[arg(short = 'd', long = "db")]
        db: Option<PathBuf>,
        /// Optional GTF2.2 for zero-FASTA ORF / `c.` & `p.` HGVS / splice-site / 50-nt EJC NMD annotation.
        #[arg(long = "gtf")]
        gtf: Option<PathBuf>,
        /// Optional Panel-of-Normals target depth matrix (`cohort_cnv_pon.tsv`) for PCA-denoised CNV.
        #[arg(long = "cnv-pon")]
        cnv_pon: Option<PathBuf>,
        /// Optional kit-matched normal MSI Panel-of-Normals (`.msipon.tsv` or `.msipon.tsv.gz`); overrides `.gann` `SECTION_MSI_PON` if both are present.
        #[arg(long = "msi-pon")]
        msi_pon: Option<PathBuf>,
        /// Calling mode: `germline` or `somatic` (tumor-only) [default: germline].
        #[arg(long = "mode", default_value = "germline")]
        mode: String,
        /// R1 (or SE, or interleaved PE) FASTQ(s) (plain, `.gz`, comma-separated lanes, or `-` stdin).
        #[arg(short = '1', long = "r1")]
        r1: PathBuf,
        /// Optional R2 paired-end FASTQ(s).
        #[arg(short = '2', long = "r2")]
        r2: Option<PathBuf>,
        /// Treat `-1` as interleaved paired-end FASTQ (`R1, R2, R1, R2, ...`).
        #[arg(long = "interleaved", conflicts_with = "r2")]
        interleaved: bool,
        /// Output prefix (writes `.variants.{tsv,vcf}.gz`, `.fp_sites.tsv.gz`, `.cnv.{segments,focal}.tsv`, `.msi.tsv`, `.qc.tsv`, etc.).
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// Optional sample name (defaults to `-o` basename).
        #[arg(long = "sample-name")]
        sample_name: Option<String>,
        /// Disable streaming PCR/optical duplicate collapsing.
        #[arg(long = "no-dedup", default_value_t = false)]
        no_dedup: bool,
        /// Disable automatic Wave-0 3'-adapter, 2-color poly-G, and PE dovetail trimming (enabled by default).
        #[arg(long = "no-adapter-trim", default_value_t = false)]
        no_adapter_trim: bool,
        /// UMI barcode extraction mode (`none`, `colon`, `underscore`, `tag`, `auto`).
        #[arg(long = "umi-mode", default_value = "none")]
        umi_mode: String,
        /// Optional `.sprof` v2 sample profile checkpoint output path (reusable in `compare` / `cohort-qc`).
        #[arg(long = "emit-profile")]
        emit_profile: Option<PathBuf>,
        /// Retain 1-read ALT observations in `.sprof` / pileup (recommended when checkpointing a normal for somatic reuse).
        #[arg(long = "keep-singletons", default_value_t = false)]
        keep_singletons: bool,
        /// Minimum Phred base quality (default `20`).
        #[arg(long = "min-bq", default_value_t = 20)]
        min_bq: u8,
        /// Minimum site mean MAPQ for variant filtering (default: `38` germline, `35` somatic).
        #[arg(long = "min-mapq")]
        min_mapq: Option<u8>,
        /// Minimum total depth for variant calling (default: `5` germline, `10` somatic).
        #[arg(long = "min-dp")]
        min_dp: Option<u32>,
        /// Minimum ALT read count (default: `2` germline, `3` somatic).
        #[arg(long = "min-alt")]
        min_alt: Option<u32>,
        /// Minimum VAF (default `0.03` somatic; germline floors at `0.15`).
        #[arg(long = "min-vaf", default_value_t = 0.03)]
        min_vaf: f64,
        /// Hard ceiling on active-region byte-arena RAM in MiB (default `1024`).
        #[arg(long = "max-arena-mb", default_value_t = 1024)]
        max_arena_mb: usize,
        /// Allow loading a companion DB even if REF-base spot-check mismatches exceed 1%.
        #[arg(long = "force-db", default_value_t = false)]
        force_db: bool,
        /// Disable built-in default DepMap cell-line + Mycoplasma/viral/vector QC when `-d` is omitted.
        #[arg(long = "no-qc", default_value_t = false)]
        no_qc: bool,
        #[arg(long = "chunk-size", hide = true)]
        chunk_size: Option<usize>,
    },

    /// Paired Tumor-Normal somatic WES / panel profiling (from raw FASTQs OR `.sprof` checkpoints).
    Compare {
        #[arg(short = 'x', long = "index")]
        index: PathBuf,
        #[arg(short = 'd', long = "db")]
        db: Option<PathBuf>,
        #[arg(long = "gtf")]
        gtf: Option<PathBuf>,
        #[arg(long = "tumor-name", default_value = "TUMOR")]
        tumor_name: String,
        #[arg(long = "tumor-r1")]
        tumor_r1: Option<PathBuf>,
        #[arg(long = "tumor-r2")]
        tumor_r2: Option<PathBuf>,
        #[arg(long = "tumor-interleaved", conflicts_with = "tumor_r2")]
        tumor_interleaved: bool,
        /// Pre-computed tumor `.sprof` v2 checkpoint (alternative to `--tumor-r1`).
        #[arg(long = "tumor-profile", conflicts_with_all = ["tumor_r1", "tumor_r2", "tumor_interleaved"])]
        tumor_profile: Option<PathBuf>,
        #[arg(long = "normal-name", default_value = "NORMAL")]
        normal_name: String,
        #[arg(long = "normal-r1")]
        normal_r1: Option<PathBuf>,
        #[arg(long = "normal-r2")]
        normal_r2: Option<PathBuf>,
        #[arg(long = "normal-interleaved", conflicts_with = "normal_r2")]
        normal_interleaved: bool,
        /// Pre-computed matched-normal `.sprof` v2 checkpoint (alternative to `--normal-r1`).
        #[arg(long = "normal-profile", conflicts_with_all = ["normal_r1", "normal_r2", "normal_interleaved"])]
        normal_profile: Option<PathBuf>,
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        #[arg(long = "no-dedup", default_value_t = false)]
        no_dedup: bool,
        /// Disable automatic Wave-0 3'-adapter, 2-color poly-G, and PE dovetail trimming (enabled by default).
        #[arg(long = "no-adapter-trim", default_value_t = false)]
        no_adapter_trim: bool,
        #[arg(long = "umi-mode", default_value = "none")]
        umi_mode: String,
        #[arg(long = "min-bq", default_value_t = 20)]
        min_bq: u8,
        #[arg(long = "min-mapq", default_value_t = 35)]
        min_mapq: u8,
        #[arg(long = "min-dp", default_value_t = 10)]
        min_dp: u32,
        #[arg(long = "min-alt", default_value_t = 3)]
        min_alt: u32,
        #[arg(long = "min-vaf", default_value_t = 0.03)]
        min_vaf: f64,
        /// Hard ceiling on active-region byte-arena RAM in MiB (default `1024`).
        #[arg(long = "max-arena-mb", default_value_t = 1024)]
        max_arena_mb: usize,
        /// Allow loading a companion DB even if REF-base spot-check mismatches exceed 1%.
        #[arg(long = "force-db", default_value_t = false)]
        force_db: bool,
        /// Disable built-in default DepMap/microbial QC when `-d` is omitted.
        #[arg(long = "no-qc", default_value_t = false)]
        no_qc: bool,
        #[arg(long = "chunk-size", hide = true)]
        chunk_size: Option<usize>,
    },

    /// Unified cross-assay cohort QC & pairwise sample-swap kinship across `loris`, `spurfowl`,
    /// and `drongo` `.fp_sites.tsv.gz` / `.qc.tsv` outputs (or on-the-fly WES batch + CNV PoN with `-x` + `-s`).
    CohortQc {
        /// Cross-assay inputs: directories, sample prefixes, `.fp_sites.tsv.gz`, `.qc.tsv`, or manifest files
        /// (supports mixing `loris`, `spurfowl`, and `drongo` outputs with zero `-x`/`-d` required).
        #[arg(short = 'i', long = "inputs", num_args = 1..)]
        inputs: Vec<PathBuf>,
        /// Optional positional cross-assay inputs (directories, prefixes, `.fp_sites.tsv.gz`, `.qc.tsv`, or manifests).
        #[arg(value_name = "INPUT")]
        positional_inputs: Vec<PathBuf>,
        /// Output prefix (writes `<out>.cohort_qc.tsv`, `<out>.cohort_kinship.tsv`, `<out>.cohort_swaps.tsv`,
        /// plus `<out>.cohort_cnv_pon.tsv` when running `-x` + `-s` WES batch mode).
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// Minimum site depth in `.fp_sites.tsv.gz` for pairwise kinship (default `5`).
        #[arg(long = "kinship-min-dp", default_value_t = 5)]
        kinship_min_dp: u32,
        /// Minimum shared sites required to classify a pairwise donor relationship (default `15`).
        #[arg(long = "min-shared-sites", default_value_t = 15)]
        min_shared_sites: usize,
        /// Optional `.sidx` v3 index (enables on-the-fly WES FASTQ/`.sprof` batch profiling + CNV PoN builder with `-s`).
        #[arg(short = 'x', long = "index")]
        index: Option<PathBuf>,
        /// Optional `.gann`/`.lann`/`.sann` companion DB (for `-x` + `-s` batch mode).
        #[arg(short = 'd', long = "db")]
        db: Option<PathBuf>,
        /// Optional GTF2.2 (for `-x` + `-s` batch mode).
        #[arg(long = "gtf")]
        gtf: Option<PathBuf>,
        /// Optional sample manifest TSV (`sample_name\tr1_path[\tr2_path]` in `-x` batch mode, or prefix manifest otherwise).
        #[arg(short = 's', long = "samples")]
        samples: Option<PathBuf>,
        #[arg(long = "mode", default_value = "germline")]
        mode: String,
        #[arg(long = "no-dedup", default_value_t = false)]
        no_dedup: bool,
        /// Disable automatic Wave-0 3'-adapter, 2-color poly-G, and PE dovetail trimming (enabled by default).
        #[arg(long = "no-adapter-trim", default_value_t = false)]
        no_adapter_trim: bool,
        /// Hard ceiling on active-region byte-arena RAM in MiB (default `1024`).
        #[arg(long = "max-arena-mb", default_value_t = 1024)]
        max_arena_mb: usize,
        /// Allow loading a companion DB even if REF-base spot-check mismatches exceed 1%.
        #[arg(long = "force-db", default_value_t = false)]
        force_db: bool,
    },

    /// Fast, alignment-free, zero-index forensic QC on raw FASTQ/FASTA streams (cell-line auth, contamination, Mycoplasma/viral/vector screen, sex QC, and cohort-qc .fp_sites.tsv.gz).
    Qc {
        /// Input R1 (or single-end / interleaved) FASTQ/FASTA file (`.gz`/BGZF or `-` for stdin).
        #[arg(short = '1', long = "r1", required = true)]
        r1: PathBuf,
        /// Optional input R2 FASTQ/FASTA file for paired-end libraries.
        #[arg(short = '2', long = "r2", conflicts_with = "interleaved")]
        r2: Option<PathBuf>,
        /// Treat `-1/--r1` as an interleaved paired-end stream.
        #[arg(long = "interleaved", default_value_t = false)]
        interleaved: bool,
        /// Optional `.gann`/`.lann`/`.sann` companion DB (built-in DepMap + Mycoplasma/viral/vector panels used automatically when omitted).
        #[arg(short = 'd', long = "db")]
        db: Option<PathBuf>,
        /// Output file prefix (writes `<out>.qc.tsv`, `<out>.fp_sites.tsv.gz`, `<out>.fingerprint.tsv`, `<out>.microbial.tsv`).
        #[arg(short = 'o', long = "out", required = true)]
        out: PathBuf,
        /// Sample name emitted in output tables (defaults to basename of `-o/--out`).
        #[arg(long = "sample-name")]
        sample_name: Option<String>,
        /// Maximum reads (SE) or read pairs (PE/interleaved) to scan (`0` = unlimited).
        #[arg(long = "max-reads", default_value_t = 5_000_000)]
        max_reads: usize,
        /// Assay classification mode (`auto`, `rna`, or `dna`).
        #[arg(long = "assay", default_value = "auto")]
        assay: String,
        /// Minimum Phred base quality at the SNP base position (ignored for FASTA).
        #[arg(long = "min-bq", default_value_t = 20)]
        min_bq: u8,
    },

    /// Build a per-locus empirical normal MSI Panel-of-Normals (`.msipon.tsv.gz`) from normal `.sprof` checkpoints.
    BuildMsiPon {
        /// Path to `.sidx` v3 index matching the normal `.sprof` checkpoints.
        #[arg(short = 'x', long = "index", required = true)]
        index: PathBuf,
        /// Normal `.sprof` checkpoint files (can be combined with `--manifest`).
        #[arg(long = "inputs", num_args = 1..)]
        inputs: Vec<PathBuf>,
        /// Optional text/TSV manifest listing normal `.sprof` paths (1 path per line or `sample\tpath`).
        #[arg(long = "manifest")]
        manifest: Option<PathBuf>,
        /// Minimum spanning reads at a locus for a normal sample to contribute (default `20`).
        #[arg(long = "min-dp", default_value_t = 20)]
        min_dp: u32,
        /// Minimum contributing normal samples required per locus (default `10`).
        #[arg(long = "min-normals", default_value_t = 10)]
        min_normals: usize,
        /// Output path or prefix (writes `<out>` if ending in `.tsv.gz`, otherwise `<out>.msipon.tsv.gz`).
        #[arg(short = 'o', long = "out", required = true)]
        out: PathBuf,
    },
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("spurfowl error: {e}");
            ExitCode::FAILURE
        }
    }
}

fn run() -> Result<()> {
    let cli = Cli::parse();
    if let Some(t) = cli.threads {
        if t == 0 {
            return Err(SpurfowlError::Config("--threads must be >= 1".into()));
        }
        rayon::ThreadPoolBuilder::new()
            .num_threads(t)
            .build_global()
            .map_err(|e| SpurfowlError::Config(format!("failed to configure thread pool: {e}")))?;
    }

    match cli.command {
        Commands::Index {
            fasta,
            bed,
            gtf,
            out,
            pad,
            k,
            w,
            no_decoys,
            decoy_pad,
            decoy_min_hits,
        } => {
            let t0 = Instant::now();
            let cfg = IndexBuildConfig {
                minimizer_k: k,
                minimizer_w: w,
                target_pad_bp: pad,
                enable_decoys: !no_decoys,
                decoy_pad_bp: decoy_pad,
                decoy_min_hits,
                ..IndexBuildConfig::default()
            };
            ensure_parent_dir(&out)?;
            let stats = build_index_from_files(&fasta, bed.as_deref(), gtf.as_deref(), &out, &cfg)?;
            eprintln!(
                "[spurfowl index] Built {} in {:.2}s | chroms={} targets={} core_bp={} padded_bp={} decoys={} ({} bp) msi_loci={}",
                out.display(),
                t0.elapsed().as_secs_f64(),
                stats.num_chroms,
                stats.num_targets,
                stats.total_core_bp,
                stats.total_padded_bp,
                stats.num_decoys,
                stats.total_decoy_bp,
                stats.num_msi_loci
            );
        }

        Commands::InspectIndex { index, verify_crc } => {
            let idx = MmapIndex::open(&index)?;
            if verify_crc {
                idx.verify_section_crcs()?;
            }
            let h = idx.header();
            let crc_note = if verify_crc {
                "CRC32 verified"
            } else {
                "CRC32 OK"
            };
            println!(
                "Spurfowl .sidx v{} ({:.2} MB, {}) | k={} w={} hash_bits={} pad={}bp | chroms={} targets={} core_bp={} padded_bp={} decoys={} decoy_bp={} target_keys={} target_postings={} decoy_keys={} decoy_postings={} msi_loci={}",
                h.format_version,
                (idx.file_size_bytes() as f64) / (1024.0 * 1024.0),
                crc_note,
                h.minimizer_k,
                h.minimizer_w,
                h.hash_bits,
                h.target_pad_bp,
                h.num_chroms,
                h.num_targets,
                h.total_core_bp,
                h.total_padded_bp,
                h.num_decoys,
                h.total_decoy_bp,
                h.num_target_keys,
                h.num_target_postings,
                h.num_decoy_keys,
                h.num_decoy_postings,
                h.num_msi_loci,
            );
        }

        Commands::BuildDb {
            out,
            sidx,
            fasta,
            gtf,
            gnomad,
            min_gnomad_af,
            rediportal,
            clinvar,
            hotspots,
            pon,
            fp_snps,
            cell_lines_meta,
            cellosaurus_synonyms,
            cell_lines_gt,
            masked_regions,
            no_builtin_masks,
            microbial_manifest,
            microbial_stride_shift,
            msi_pon,
        } => {
            let t0 = Instant::now();
            let cfg = BuildDbConfig {
                sidx_path: sidx,
                fasta_path: fasta,
                gtf_path: gtf,
                gnomad_path: gnomad,
                min_gnomad_af,
                rediportal_path: rediportal,
                clinvar_path: clinvar,
                hotspots_path: hotspots,
                pon_path: pon,
                fp_snps_path: fp_snps,
                cell_lines_meta_path: cell_lines_meta,
                cellosaurus_synonyms_path: cellosaurus_synonyms,
                cell_lines_gt_path: cell_lines_gt,
                masked_regions_path: masked_regions,
                include_builtin_masks: !no_builtin_masks,
                microbial_manifest_path: microbial_manifest,
                microbial_stride_shift,
                msi_pon_path: msi_pon,
                ..BuildDbConfig::default()
            };
            ensure_parent_dir(&out)?;
            let stats = build_gann_from_files(&out, &cfg)?;
            eprintln!(
                "[spurfowl build-db] Built {} (.gann v1) in {:.2}s | gnomad={} gnomad_indels={} redi={} hotspots={} pon={} fp_snps={} cell_lines={} masks={} msi_pon={} microbial_taxa={} kmers={}",
                out.display(),
                t0.elapsed().as_secs_f64(),
                stats.num_gnomad_snps,
                stats.num_gnomad_indels,
                stats.num_redi_sites,
                stats.num_hotspots,
                stats.num_pon_sites,
                stats.num_fp_snps,
                stats.num_cell_lines,
                stats.num_masked_regions,
                stats.num_msi_pon_loci,
                stats.num_microbial_taxa,
                stats.num_microbial_kmers
            );
        }

        Commands::InspectDb {
            db,
            sidx,
            verify_crc,
        } => {
            let ann = MmapAnn::open(&db)?;
            if verify_crc {
                ann.verify_section_crcs()?;
            }
            let h = ann.header();
            println!(
                "{} verified ({:.2} MB, CRC32 OK)",
                ann.format().as_str(),
                (ann.file_size_bytes() as f64) / (1024.0 * 1024.0),
            );
            println!("  Chroms:          {}", h.num_chroms);
            println!("  gnomAD SNPs:     {}", h.num_gnomad_snps);
            println!("  gnomAD Indels:   {}", ann.summary().num_gnomad_indels);
            println!("  REDIportal:      {}", ann.redi_sites().len());
            println!("  Hotspots:        {}", h.num_hotspots);
            println!("  PoN Sites:       {}", h.num_pon_sites);
            println!("  Fingerprint SNPs:{}", h.num_fp_snps);
            println!("  Cell Lines:      {}", h.num_cell_lines);
            println!("  Masked Regions:  {}", h.num_masked_regions);
            println!("  Splice Flanks:   {}", ann.splice_flanks().len());
            println!("  MSI PoN Loci:    {}", ann.summary().num_msi_pon_loci);
            println!(
                "  Microbial Taxa:  {} ({} k-mers, k={}, stride=1/{})",
                h.num_microbial_taxa,
                h.num_microbial_kmers,
                h.microbial_k,
                1u32 << h.microbial_stride_shift
            );
            if let Some(xp) = sidx {
                let idx = MmapIndex::open(&xp)?;
                let b = bind_sann_to_sidx(&ann, &idx);
                println!(
                    "  Bound to {}: REF checked={}, mismatches={}",
                    xp.display(),
                    b.ref_checked,
                    b.ref_mismatches
                );
                verify_db_binding(&db, &ann, &b, false)?;
            }
        }

        Commands::Profile {
            index,
            db,
            gtf,
            cnv_pon,
            msi_pon,
            mode,
            r1,
            r2,
            interleaved,
            out,
            sample_name,
            no_dedup,
            no_adapter_trim,
            umi_mode,
            emit_profile,
            keep_singletons,
            min_bq,
            min_mapq,
            min_dp,
            min_alt,
            min_vaf,
            max_arena_mb,
            force_db,
            no_qc,
            chunk_size,
        } => {
            let t0 = Instant::now();
            validate_vaf(min_vaf)?;
            let calling_mode = CallingMode::parse(&mode)
                .ok_or_else(|| SpurfowlError::Config(format!("invalid --mode: {mode}")))?;
            if calling_mode == CallingMode::PairedSomatic {
                return Err(SpurfowlError::Config(
                    "--mode paired is only valid for `spurfowl compare` (use `germline` or `somatic` in `profile`)".into(),
                ));
            }
            let umi = UmiMode::parse(&umi_mode)
                .ok_or_else(|| SpurfowlError::Config(format!("invalid --umi-mode: {umi_mode}")))?;
            if let Some(ref p) = gtf {
                File::open(p).map_err(|e| SpurfowlError::io_path(p, e))?;
            }
            if let Some(ref p) = cnv_pon {
                File::open(p).map_err(|e| SpurfowlError::io_path(p, e))?;
            }
            let idx = MmapIndex::open(&index)?;
            let ann = match db {
                Some(ref p) => Some(MmapAnn::open(p)?),
                None => None,
            };
            let binding = match (db.as_ref(), ann.as_ref()) {
                (Some(p), Some(a)) => {
                    let b = bind_sann_to_sidx(a, &idx);
                    verify_db_binding(p, a, &b, force_db)?;
                    Some(b)
                }
                _ => None,
            };
            let mut vcfg = VariantCallConfig::for_mode(calling_mode);
            if let Some(d) = min_dp {
                vcfg.min_dp = d;
            }
            if let Some(a) = min_alt {
                vcfg.min_alt = a;
            }
            if let Some(mq) = min_mapq {
                vcfg.min_mapq = mq as f64;
            }
            vcfg.min_bq = min_bq as f64;
            vcfg.min_vaf = min_vaf;
            let eff_min_dp = vcfg.min_dp;
            let eff_min_alt = vcfg.min_alt;
            let pileup_mapq = min_mapq.map(|m| m.min(10)).unwrap_or(10);
            let use_builtin_qc = ann.is_none() && !no_qc;
            let mut pcfg = ProfileConfig {
                r1,
                r2,
                interleaved,
                dedup: !no_dedup,
                adapter_trim: !no_adapter_trim,
                umi_mode: umi,
                min_bq,
                min_mapq: pileup_mapq,
                keep_singletons: keep_singletons || eff_min_alt <= 1,
                max_arena_bytes: max_arena_mb.max(1).saturating_mul(1024 * 1024),
                enable_builtin_qc: use_builtin_qc,
                ..ProfileConfig::default()
            };
            if let Some(cs) = chunk_size {
                pcfg.chunk_size = cs.max(1);
            }
            let profile = run_single_pass_profile(&idx, ann.as_ref(), binding.as_ref(), &pcfg)?;
            if let Some(ref tp_path) = emit_profile {
                ensure_parent_dir(tp_path)?;
                let meta = SprofMeta::from_context(pcfg.keep_singletons, ann.as_ref());
                write_sprof_with_meta(tp_path, &idx, &profile, meta)?;
            }

            // Strict phase-lifetime separation: load OrfAnnotator AFTER streaming/dedup/active-region drop!
            let orf = match gtf {
                Some(ref p) => Some(OrfAnnotator::from_gtf(p, &idx)?),
                None => None,
            };
            let pon = match cnv_pon {
                Some(ref p) => Some(CnvPonBaseline::from_tsv_for_index(p, &idx)?),
                None => None,
            };

            let variants = call_variants(&idx, &profile, ann.as_ref(), binding.as_ref(), orf.as_ref(), &vcfg);
            let cnv = call_cnv_and_purity_full(
                &idx,
                &profile,
                None,
                pon.as_ref(),
                ann.as_ref(),
                binding.as_ref(),
            );
            let has_gnomad_filter = ann.as_ref().is_some_and(|a| !a.gnomad_snps().is_empty());
            let tmb = if calling_mode == CallingMode::Germline {
                TmbReport::germline_not_applicable(&idx, &profile, eff_min_dp.max(10))
            } else if !has_gnomad_filter {
                eprintln!(
                    "[spurfowl profile] NOTE: tumor-only TMB omitted (NA) without -d .gann gnomAD germline filtering."
                );
                TmbReport::germline_not_applicable(&idx, &profile, eff_min_dp.max(10))
            } else {
                compute_tmb(&idx, &profile, None, &variants, eff_min_dp.max(10), 10)
            };
            let msi_pon_table = match &msi_pon {
                Some(p) => Some(MsiPonTable::from_tsv(p)?),
                None => None,
            };
            let msi = compute_msi_with_pon(
                &idx,
                &profile.msi_counts,
                None,
                msi_pon_table.as_ref(),
                ann.as_ref(),
                15,
            );
            let cap_qc = compute_capture_qc(&idx, &profile, &variants);
            let contam = estimate_contamination(&profile, ann.as_ref(), binding.as_ref());
            let sex = infer_dna_sex(&idx, &profile, &variants);

            let sname = sample_name.unwrap_or_else(|| {
                out.file_name()
                    .map(|s| s.to_string_lossy().into_owned())
                    .unwrap_or_else(|| "SAMPLE".to_owned())
            });

            if let Some(parent) = out.parent() {
                if !parent.as_os_str().is_empty() {
                    std::fs::create_dir_all(parent)?;
                }
            }

            write_variants_tsv_gz(&append_suffix(&out, ".variants.tsv.gz"), &variants)?;
            write_variants_vcf_gz(&append_suffix(&out, ".variants.vcf.gz"), &idx, &sname, &variants)?;
            write_profile_fp_sites_tsv_gz(
                &append_suffix(&out, ".fp_sites.tsv.gz"),
                &idx,
                &profile,
                ann.as_ref(),
                binding.as_ref(),
                5,
            )?;
            write_cnv_targets_tsv_gz(&append_suffix(&out, ".cnv.tsv.gz"), &idx, &cnv)?;
            write_cnv_segments_tsv(&append_suffix(&out, ".cnv.segments.tsv"), &cnv)?;
            write_cnv_focal_tsv(&append_suffix(&out, ".cnv.focal.tsv"), &cnv)?;
            write_msi_tsv(&append_suffix(&out, ".msi.tsv"), &msi)?;
            write_tmb_tsv(&append_suffix(&out, ".tmb.tsv"), &tmb)?;

            let mut contam_alpha = contam.estimated_alpha;
            let mut contam_status = contam.status;
            let mut fp_status = if no_qc && ann.is_none() {
                "Skipped"
            } else {
                "No_DB"
            };
            let mut fp_top = ".".to_owned();
            let mut mycoplasma_status = if no_qc && ann.is_none() {
                "Skipped"
            } else {
                "NA"
            };
            if let (Some(a), Some(b)) = (ann.as_ref(), binding.as_ref()) {
                if !a.cell_lines().is_empty() {
                    let fp = fingerprint_dna_sample(&profile, a, b, 10);
                    fp_status = fp.status.as_str();
                    if let Some(ref mix) = fp.mixture_call {
                        fp_top = format!(
                            "{}({:.0}%)+{}({:.0}%)",
                            mix.primary_name,
                            (1.0 - mix.contaminant_fraction) * 100.0,
                            mix.contaminant_name,
                            mix.contaminant_fraction * 100.0
                        );
                    } else if let Some(m) = fp.top_matches.first() {
                        fp_top = format!("{}({})", m.name, m.model_id);
                    }
                    write_fingerprint_tsv(&append_suffix(&out, ".fingerprint.tsv"), &sname, &fp)?;
                }
                if !a.microbial_taxa().is_empty() {
                    let mrep = summarize_microbial(
                        Some(a),
                        &profile.microbial_accum,
                        profile.qc.total_fragments,
                    );
                    mycoplasma_status = mrep.mycoplasma_status;
                    write_microbial_tsv(&append_suffix(&out, ".microbial.tsv"), &mrep)?;
                }
            } else if use_builtin_qc {
                let fp = fingerprint_dna_sample_builtin(&profile, 10);
                fp_status = fp.status.as_str();
                if let Some(ref mix) = fp.mixture_call {
                    fp_top = format!(
                        "{}({:.0}%)+{}({:.0}%)",
                        mix.primary_name,
                        (1.0 - mix.contaminant_fraction) * 100.0,
                        mix.contaminant_name,
                        mix.contaminant_fraction * 100.0
                    );
                } else if let Some(m) = fp.top_matches.first() {
                    fp_top = format!("{}({})", m.name, m.model_id);
                }
                if contam_status == "Insufficient" && fp.raw.ref_free_contam.hom_sites_tested >= 15 {
                    contam_alpha = fp.raw.ref_free_contam.estimated_alpha;
                    contam_status = fp.raw.ref_free_contam.status;
                }
                write_fingerprint_tsv(&append_suffix(&out, ".fingerprint.tsv"), &sname, &fp)?;

                let mrep = summarize_microbial_builtin(
                    &profile.microbial_accum,
                    profile.qc.total_fragments,
                );
                mycoplasma_status = mrep.mycoplasma_status;
                write_microbial_tsv(&append_suffix(&out, ".microbial.tsv"), &mrep)?;
            } else {
                contam_status = "Skipped";
            }

            // Write unified single-sample QC summary (exact 10 canonical leading columns + WES columns)
            let qc_path = append_suffix(&out, ".qc.tsv");
            let mut qf = BufWriter::new(File::create(&qc_path)?);
            writeln!(
                qf,
                "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\tMode\tOn_Target_Pct\tOff_Target_Decoy_Pct\tAdapter_Trimmed_Pct\tPolyG_Trimmed_Pct\tMean_Depth\tMedian_Depth\tPct_10x\tPct_20x\tPct_50x\tPct_100x\tFold80\tInsert_Mean\tInsert_Median\tAT_Dropout\tGC_Dropout\tTi_Tv\tPASS_Variants\tTMB_All_Per_Mb\tTMB_Nonsyn_Per_Mb\tCallable_Mb\tMSI_Score_Pct\tMSI_Status\tEst_Purity\tEst_Ploidy\tChrX_Ratio\tChrY_Ratio\tArena_Evicted_Tiles\tArena_Dropped_Reads"
            )?;
            let n_pass = variants.iter().filter(|v| v.is_pass()).count();
            let tmb_all_s = if tmb.applicable {
                format!("{:.2}", tmb.tmb_all_per_mb)
            } else {
                "NA".to_owned()
            };
            let tmb_ns_s = if tmb.applicable {
                format!("{:.2}", tmb.tmb_nonsyn_per_mb)
            } else {
                "NA".to_owned()
            };
            writeln!(
                qf,
                "{}\t{}\t{:.2}\t{:.2}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{:.1}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{:.1}\t{:.1}\t{:.2}\t{:.2}\t{:.3}\t{}\t{}\t{}\t{:.4}\t{:.2}\t{}\t{:.2}\t{:.2}\t{:.3}\t{:.3}\t{}\t{}",
                sname,
                cap_qc.total_fragments,
                cap_qc.mapped_pct,
                cap_qc.duplicate_pct,
                sex.inferred_sex,
                contam_alpha,
                contam_status,
                fp_status,
                fp_top,
                mycoplasma_status,
                calling_mode.as_str(),
                cap_qc.on_target_pct,
                cap_qc.off_target_decoy_pct,
                cap_qc.adapter_trimmed_pct,
                cap_qc.polyg_trimmed_pct,
                cap_qc.mean_target_depth,
                cap_qc.median_target_depth,
                cap_qc.pct_10x,
                cap_qc.pct_20x,
                cap_qc.pct_50x,
                cap_qc.pct_100x,
                cap_qc.fold80_base_penalty,
                cap_qc.insert_mean,
                cap_qc.insert_median,
                cap_qc.at_dropout,
                cap_qc.gc_dropout,
                cap_qc.ti_tv_ratio,
                n_pass,
                tmb_all_s,
                tmb_ns_s,
                tmb.callable_mb,
                msi.msi_score_pct,
                msi.status,
                cnv.estimated_purity,
                cnv.estimated_ploidy,
                sex.chrx_auto_ratio,
                sex.chry_auto_ratio,
                profile.qc.arena_evicted_tiles,
                profile.qc.arena_dropped_reads
            )?;
            qf.flush()?;

            eprintln!(
                "[spurfowl profile] {} finished in {:.2}s | fragments={} mapped={:.1}% dup={:.1}% mean_dp={:.1}x PASS_vars={} TMB={} MSI={} purity={:.2} ploidy={:.2} sex={}",
                sname,
                t0.elapsed().as_secs_f64(),
                cap_qc.total_fragments,
                cap_qc.mapped_pct,
                cap_qc.duplicate_pct,
                cap_qc.mean_target_depth,
                n_pass,
                if tmb.applicable { format!("{:.2}/Mb", tmb.tmb_nonsyn_per_mb) } else { "NA".to_owned() },
                msi.status,
                cnv.estimated_purity,
                cnv.estimated_ploidy,
                sex.inferred_sex
            );
        }

        Commands::Compare {
            index,
            db,
            gtf,
            tumor_name,
            tumor_r1,
            tumor_r2,
            tumor_interleaved,
            tumor_profile,
            normal_name,
            normal_r1,
            normal_r2,
            normal_interleaved,
            normal_profile,
            out,
            no_dedup,
            no_adapter_trim,
            umi_mode,
            min_bq,
            min_mapq,
            min_dp,
            min_alt,
            min_vaf,
            max_arena_mb,
            force_db,
            no_qc,
            chunk_size,
        } => {
            let t0 = Instant::now();
            validate_vaf(min_vaf)?;
            let umi = UmiMode::parse(&umi_mode)
                .ok_or_else(|| SpurfowlError::Config(format!("invalid --umi-mode: {umi_mode}")))?;
            if let Some(ref p) = gtf {
                File::open(p).map_err(|e| SpurfowlError::io_path(p, e))?;
            }
            let idx = MmapIndex::open(&index)?;
            let ann = match db {
                Some(ref p) => Some(MmapAnn::open(p)?),
                None => None,
            };
            let binding = match (db.as_ref(), ann.as_ref()) {
                (Some(p), Some(a)) => {
                    let b = bind_sann_to_sidx(a, &idx);
                    verify_db_binding(p, a, &b, force_db)?;
                    Some(b)
                }
                _ => None,
            };
            let max_arena_bytes = max_arena_mb.max(1).saturating_mul(1024 * 1024);

            let use_builtin_qc = ann.is_none() && !no_qc;
            let mut tumor_prof = if let Some(ref tp) = tumor_profile {
                let (p, meta) = read_sprof_with_meta(tp, &idx)?;
                check_sprof_sann_compat("tumor", tp, meta, ann.as_ref());
                p
            } else if let Some(tr1) = tumor_r1 {
                let mut t_cfg = ProfileConfig {
                    r1: tr1,
                    r2: tumor_r2,
                    interleaved: tumor_interleaved,
                    dedup: !no_dedup,
                    adapter_trim: !no_adapter_trim,
                    umi_mode: umi,
                    min_bq,
                    min_mapq: min_mapq.min(10),
                    keep_singletons: min_alt <= 1,
                    collect_active_haplotypes: true,
                    max_arena_bytes,
                    enable_builtin_qc: use_builtin_qc,
                    ..ProfileConfig::default()
                };
                if let Some(cs) = chunk_size {
                    t_cfg.chunk_size = cs.max(1);
                }
                run_single_pass_profile(&idx, ann.as_ref(), binding.as_ref(), &t_cfg)?
            } else {
                return Err(SpurfowlError::Config(
                    "specify either --tumor-r1 or --tumor-profile".into(),
                ));
            };

            // Prune low-count tumor noise before streaming Normal, retain exact 1-read normal ALT
            // counts at all surviving tumor SNV/MNV keys, and export tumor non-SNV haplotypes for
            // Mutect2-style matched-normal Pair-HMM verification (drops probes right after Normal!).
            tumor_prof.prune_alt_obs(min_alt);
            let mut retain_keys: rustc_hash::FxHashSet<u64> =
                tumor_prof.alt_obs.keys().copied().collect();
            for av in &tumor_prof.assembled_variants {
                if av.ref_allele.len() == 1 && av.alt_allele.len() == 1 {
                    let a2b = base_to_2bit(av.alt_allele[0]);
                    if a2b < 4 {
                        retain_keys.insert(pack_alt_key(av.chrom_id, av.pos, a2b));
                    }
                } else if av.ref_allele.len() == av.alt_allele.len() && av.ref_allele.len() > 1 {
                    for (off, (&rb, &ab)) in av.ref_allele.iter().zip(&av.alt_allele).enumerate() {
                        if rb != ab {
                            let a2b = base_to_2bit(ab);
                            if a2b < 4 {
                                retain_keys.insert(pack_alt_key(av.chrom_id, av.pos + off as u32, a2b));
                            }
                        }
                    }
                }
            }
            // Filter forced tumor haplotype probes to ONLY passing Tumor somatic non-SNV candidates
            // so Matched Normal verifies every somatic indel candidate without saturating its arena!
            let forced_haplotypes = if normal_r1.is_some() {
                let mut cand_vcfg = VariantCallConfig {
                    mode: CallingMode::PairedSomatic,
                    min_vaf,
                    min_alt,
                    min_bq: min_bq as f64,
                    min_mapq: min_mapq as f64,
                    ..VariantCallConfig::default()
                };
                cand_vcfg.min_alt = min_alt.max(3);
                let cand_calls = call_variants(&idx, &tumor_prof, ann.as_ref(), binding.as_ref(), None, &cand_vcfg);
                let mut all_cand_locs: Vec<(u32, u32)> = Vec::new();
                for c in &cand_calls {
                    if c.is_pass() && c.var_type != "SNV" {
                        if let Some(tid) = idx.find_target_at(c.chrom_id, c.pos) {
                            let t = &idx.targets()[tid as usize];
                            all_cand_locs.push((tid, c.pos.saturating_sub(t.padded_start)));
                        }
                    }
                }
                // On whole-exome runs (>2,500 passing tumor non-SNV candidates), restrict forced
                // matched-normal Pair-HMM verification probes to core exons + ±25 bp splice flanks
                // so thousands of deep-intronic germline indels never saturate the Normal arena.
                let restrict_core_probes = all_cand_locs.len() > 2_500;
                let mut cand_targets: rustc_hash::FxHashMap<u32, Vec<u32>> = rustc_hash::FxHashMap::default();
                for (tid, local) in all_cand_locs {
                    if !restrict_core_probes || idx.is_core_within_flank(tid, local, 25) {
                        cand_targets.entry(tid).or_default().push(local);
                    }
                }
                let mut raw_probes = if !tumor_prof.active_haplotypes.is_empty() {
                    std::mem::take(&mut tumor_prof.active_haplotypes)
                } else {
                    synthesize_probes_from_assembled(&idx, &tumor_prof.assembled_variants)
                };
                raw_probes.retain(|p| {
                    cand_targets.get(&p.target_id).is_some_and(|offs| {
                        offs.iter().any(|&o| o >= p.win_s && o < p.win_e)
                    })
                });
                raw_probes
            } else {
                tumor_prof.active_haplotypes.clear();
                Vec::new()
            };

            let normal_probe_verified = normal_r1.is_some();
            let normal_prof = if let Some(ref np) = normal_profile {
                let (p, meta) = read_sprof_with_meta(np, &idx)?;
                check_sprof_sann_compat("normal", np, meta, ann.as_ref());
                eprintln!(
                    "[spurfowl compare] NOTE: --normal-profile skips matched-normal Pair-HMM tumor-haplotype re-scoring (raw normal FASTQs required for full somatic indel probe verification)."
                );
                if !meta.kept_singletons() {
                    eprintln!(
                        "[spurfowl compare] WARNING: normal checkpoint {} was built without --keep-singletons; 1-read normal ALT artifacts cannot be vetted. Re-run `spurfowl profile --keep-singletons --emit-profile ...` for SNV parity.",
                        np.display()
                    );
                }
                p
            } else if let Some(nr1) = normal_r1 {
                let mut n_cfg = ProfileConfig {
                    r1: nr1,
                    r2: normal_r2,
                    interleaved: normal_interleaved,
                    dedup: !no_dedup,
                    adapter_trim: !no_adapter_trim,
                    umi_mode: umi,
                    min_bq,
                    min_mapq: min_mapq.min(10),
                    retain_singleton_keys: Some(retain_keys),
                    forced_haplotypes,
                    max_arena_bytes,
                    enable_builtin_qc: use_builtin_qc,
                    ..ProfileConfig::default()
                };
                if let Some(cs) = chunk_size {
                    n_cfg.chunk_size = cs.max(1);
                }
                run_single_pass_profile(&idx, ann.as_ref(), binding.as_ref(), &n_cfg)?
            } else {
                return Err(SpurfowlError::Config(
                    "specify either --normal-r1 or --normal-profile".into(),
                ));
            };

            // Strict phase-lifetime separation: load OrfAnnotator AFTER both streaming passes complete!
            let orf = match gtf {
                Some(ref p) => Some(OrfAnnotator::from_gtf(p, &idx)?),
                None => None,
            };

            let mut scfg = PairedSomaticConfig::default();
            scfg.variant_cfg.min_dp = min_dp;
            scfg.variant_cfg.min_alt = min_alt;
            scfg.variant_cfg.min_vaf = min_vaf;
            scfg.variant_cfg.min_bq = min_bq as f64;
            scfg.variant_cfg.min_mapq = min_mapq as f64;

            let rep = run_paired_somatic(
                &idx,
                &tumor_name,
                &tumor_prof,
                &normal_name,
                &normal_prof,
                ann.as_ref(),
                binding.as_ref(),
                orf.as_ref(),
                &scfg,
            );

            if let Some(parent) = out.parent() {
                if !parent.as_os_str().is_empty() {
                    std::fs::create_dir_all(parent)?;
                }
            }
            write_paired_variants_tsv_gz(&append_suffix(&out, ".somatic.variants.tsv.gz"), &rep.variants)?;
            write_paired_variants_vcf_gz(
                &append_suffix(&out, ".somatic.vcf.gz"),
                &idx,
                &tumor_name,
                &normal_name,
                &rep.variants,
            )?;
            write_cnv_targets_tsv_gz(&append_suffix(&out, ".somatic.cnv.tsv.gz"), &idx, &rep.cnv)?;
            write_cnv_segments_tsv(&append_suffix(&out, ".somatic.cnv.segments.tsv"), &rep.cnv)?;
            write_cnv_focal_tsv(&append_suffix(&out, ".somatic.cnv.focal.tsv"), &rep.cnv)?;
            write_acquired_loh_tsv(&append_suffix(&out, ".somatic.loh.tsv"), &rep.loh)?;
            write_msi_tsv(&append_suffix(&out, ".somatic.msi.tsv"), &rep.msi)?;
            write_tmb_tsv(&append_suffix(&out, ".somatic.tmb.tsv"), &rep.tmb)?;

            let n_som = rep
                .variants
                .iter()
                .filter(|v| v.somatic_class == SomaticClass::Somatic)
                .count();
            let mut qf = BufWriter::new(File::create(append_suffix(&out, ".somatic.qc.tsv"))?);
            writeln!(
                qf,
                "Tumor\tNormal\tSwap_QC\tKinship_Concordance\tTumor_Mean_DP\tNormal_Mean_DP\tSomatic_PASS\tTMB_All_Per_Mb\tTMB_Nonsyn_Per_Mb\tCallable_Mb\tMSI_Score_Pct\tMSI_Status\tEst_Purity\tEst_Ploidy\tTumor_Contam\tNormal_Contam\tTumor_Sex\tNormal_Sex\tNormal_Probe_Verified\tTumor_Arena_Evicted\tTumor_Arena_Dropped\tNormal_Arena_Evicted\tNormal_Arena_Dropped"
            )?;
            writeln!(
                qf,
                "{}\t{}\t{}\t{:.4}\t{:.2}\t{:.2}\t{}\t{:.2}\t{:.2}\t{:.4}\t{:.2}\t{}\t{:.2}\t{:.2}\t{:.4}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                rep.tumor_name,
                rep.normal_name,
                rep.kinship.relationship,
                rep.kinship.concordance,
                rep.tumor_qc.mean_target_depth,
                rep.normal_qc.mean_target_depth,
                n_som,
                rep.tmb.tmb_all_per_mb,
                rep.tmb.tmb_nonsyn_per_mb,
                rep.tmb.callable_mb,
                rep.msi.msi_score_pct,
                rep.msi.status,
                rep.cnv.estimated_purity,
                rep.cnv.estimated_ploidy,
                rep.tumor_contam.estimated_alpha,
                rep.normal_contam.estimated_alpha,
                rep.tumor_sex.inferred_sex,
                rep.normal_sex.inferred_sex,
                normal_probe_verified,
                tumor_prof.qc.arena_evicted_tiles,
                tumor_prof.qc.arena_dropped_reads,
                normal_prof.qc.arena_evicted_tiles,
                normal_prof.qc.arena_dropped_reads
            )?;
            qf.flush()?;

            eprintln!(
                "[spurfowl compare] {} vs {} in {:.2}s | swap_qc={} somatic_PASS={} TMB={:.2}/Mb MSI={} purity={:.2} ploidy={:.2}",
                tumor_name,
                normal_name,
                t0.elapsed().as_secs_f64(),
                rep.kinship.relationship,
                n_som,
                rep.tmb.tmb_nonsyn_per_mb,
                rep.msi.status,
                rep.cnv.estimated_purity,
                rep.cnv.estimated_ploidy
            );
        }

        Commands::CohortQc {
            inputs,
            positional_inputs,
            out,
            kinship_min_dp,
            min_shared_sites,
            index,
            db,
            gtf,
            samples,
            mode,
            no_dedup,
            no_adapter_trim,
            max_arena_mb,
            force_db,
        } => {
            let t0 = Instant::now();
            let mut merge_inputs: Vec<PathBuf> = inputs;
            merge_inputs.extend(positional_inputs);

            if !merge_inputs.is_empty() || (index.is_none() && samples.is_some()) {
                if let Some(sp) = samples {
                    merge_inputs.push(sp);
                }
                let stats = run_cross_assay_cohort_qc(
                    &merge_inputs,
                    &out,
                    kinship_min_dp,
                    min_shared_sites,
                )?;
                eprintln!(
                    "[spurfowl cohort-qc] Merged {} samples ({} with fp_sites, {} pairs, {} same-donor, {} flagged swaps) in {:.2}s -> {}.cohort_{{qc,kinship,swaps}}.tsv",
                    stats.num_samples,
                    stats.num_fp_samples,
                    stats.num_pairs_tested,
                    stats.num_same_donor_pairs,
                    stats.num_flagged_swaps,
                    t0.elapsed().as_secs_f64(),
                    out.display()
                );
                return Ok(());
            }

            let index = index.ok_or_else(|| {
                SpurfowlError::Config(
                    "cohort-qc requires either `-i <inputs...>` (cross-assay .fp_sites.tsv.gz / .qc.tsv merge) or `-x <index.sidx> -s <samples.tsv>` (WES batch mode)".into(),
                )
            })?;
            let samples = samples.ok_or_else(|| {
                SpurfowlError::Config(
                    "cohort-qc with `-x <index.sidx>` also requires `-s <samples.tsv>`".into(),
                )
            })?;

            ensure_parent_dir(&out)?;
            let calling_mode = CallingMode::parse(&mode)
                .ok_or_else(|| SpurfowlError::Config(format!("invalid --mode: {mode}")))?;
            if calling_mode == CallingMode::PairedSomatic {
                return Err(SpurfowlError::Config(
                    "--mode paired is only valid for `spurfowl compare` (use `germline` or `somatic` in `cohort-qc`)".into(),
                ));
            }
            let idx = MmapIndex::open(&index)?;
            let ann = match db {
                Some(ref p) => Some(MmapAnn::open(p)?),
                None => None,
            };
            let binding = match (db.as_ref(), ann.as_ref()) {
                (Some(p), Some(a)) => {
                    let b = bind_sann_to_sidx(a, &idx);
                    verify_db_binding(p, a, &b, force_db)?;
                    Some(b)
                }
                _ => None,
            };
            let max_arena_bytes = max_arena_mb.max(1).saturating_mul(1024 * 1024);
            // cohort-qc summary metrics (depth, PASS count, contam, sex, MSI, kinship, PoN) do not
            // require ORF annotation; skip eager OrfAnnotator loading to keep cohort RSS flat!
            let _ = gtf;
            let orf: Option<OrfAnnotator> = None;

            let manifest = parse_cohort_manifest(&samples)?;
            let mut summary_w = BufWriter::new(File::create(append_suffix(&out, ".cohort_qc.tsv"))?);
            writeln!(
                summary_w,
                "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\tOn_Target_Pct\tMean_Depth\tPct_20x\tPASS_Variants\tMSI_Status"
            )?;

            let mut gt_vecs: Vec<SampleGenotypeVector> = Vec::with_capacity(manifest.len());
            let mut pon_cols: Vec<(String, Vec<f64>)> = Vec::with_capacity(manifest.len());
            let mut site_keys_opt: Option<Vec<u64>> = if let (Some(a), Some(b)) = (ann.as_ref(), binding.as_ref()) {
                let mut ks: Vec<u64> = Vec::new();
                for s in a.gnomad_snps() {
                    if (s.alleles_flags & GNOMAD_FLAG_COMMON_BAF) != 0 {
                        if let Some(tid) = b.ann_to_sidx.get(s.chrom_id as usize).copied().flatten() {
                            if idx.depth_index_at(tid, s.pos).is_some() {
                                ks.push(pack_genomic_key(tid, s.pos));
                            }
                        }
                    }
                }
                for fp in a.fp_snps() {
                    if let Some(tid) = b.ann_to_sidx.get(fp.chrom_id as usize).copied().flatten() {
                        if idx.depth_index_at(tid, fp.pos).is_some() {
                            ks.push(pack_genomic_key(tid, fp.pos));
                        }
                    }
                }
                ks.sort_unstable();
                ks.dedup();
                if ks.is_empty() { None } else { Some(ks) }
            } else {
                None
            };

            for (sname, r1, r2) in manifest {
                let prof = if r2.is_none()
                    && r1.extension().and_then(|e| e.to_str()) == Some("sprof")
                {
                    let (p, meta) = read_sprof_with_meta(&r1, &idx)?;
                    check_sprof_sann_compat(&sname, &r1, meta, ann.as_ref());
                    p
                } else {
                    let pcfg = ProfileConfig {
                        r1,
                        r2,
                        dedup: !no_dedup,
                        adapter_trim: !no_adapter_trim,
                        max_arena_bytes,
                        ..ProfileConfig::default()
                    };
                    run_single_pass_profile(&idx, ann.as_ref(), binding.as_ref(), &pcfg)?
                };
                let vcfg = VariantCallConfig::for_mode(calling_mode);
                let vars = call_variants(&idx, &prof, ann.as_ref(), binding.as_ref(), orf.as_ref(), &vcfg);
                let qc = compute_capture_qc(&idx, &prof, &vars);
                let contam = estimate_contamination(&prof, ann.as_ref(), binding.as_ref());
                let sex = infer_dna_sex(&idx, &prof, &vars);
                let msi = compute_msi_with_pon(&idx, &prof.msi_counts, None, None, ann.as_ref(), 15);
                let n_pass = vars.iter().filter(|v| v.is_pass()).count();

                let mut fp_status = "No_DB";
                let mut fp_top = ".".to_owned();
                let mut mycoplasma_status = "NA";
                if let (Some(a), Some(b)) = (ann.as_ref(), binding.as_ref()) {
                    if !a.cell_lines().is_empty() {
                        let fp = fingerprint_dna_sample(&prof, a, b, 10);
                        fp_status = fp.status.as_str();
                        if let Some(m) = fp.top_matches.first() {
                            fp_top = format!("{}({})", m.name, m.model_id);
                        }
                    }
                    if !a.microbial_taxa().is_empty() {
                        let mrep = summarize_microbial(Some(a), &prof.microbial_accum, prof.qc.total_fragments);
                        mycoplasma_status = mrep.mycoplasma_status;
                    }
                }

                writeln!(
                    summary_w,
                    "{}\t{}\t{:.2}\t{:.2}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{:.2}\t{}\t{}",
                    sname,
                    qc.total_fragments,
                    qc.mapped_pct,
                    qc.duplicate_pct,
                    sex.inferred_sex,
                    contam.estimated_alpha,
                    contam.status,
                    fp_status,
                    fp_top,
                    mycoplasma_status,
                    qc.on_target_pct,
                    qc.mean_target_depth,
                    qc.pct_20x,
                    n_pass,
                    msi.status
                )?;

                if site_keys_opt.is_none() && !prof.tracked_sites.is_empty() {
                    let mut ks: Vec<u64> = prof.tracked_sites.keys().copied().collect();
                    ks.sort_unstable();
                    site_keys_opt = Some(ks);
                }
                let keys = site_keys_opt.as_deref().unwrap_or(&[]);
                gt_vecs.push(extract_genotype_vector(&sname, &prof, keys, kinship_min_dp.max(5)));
                pon_cols.push((sname.clone(), gc_and_length_normalized_log2_depth(&idx, &prof)));
                // Per-sample ProfileResult drops here -> flat RSS across 100+ sample cohorts!
            }
            summary_w.flush()?;

            // Pairwise sample-swap kinship matrix
            let mut kinship_rows = Vec::new();
            for i in 0..gt_vecs.len() {
                for j in (i + 1)..gt_vecs.len() {
                    kinship_rows.push(compare_genotype_vectors(&gt_vecs[i], &gt_vecs[j]));
                }
            }
            write_kinship_tsv(&append_suffix(&out, ".cohort_kinship.tsv"), &kinship_rows)?;
            write_swaps_tsv(&append_suffix(&out, ".cohort_swaps.tsv"), &kinship_rows)?;

            // Reusable Panel-of-Normals target depth matrix for PCA-denoised CNV (`--cnv-pon`)
            if !pon_cols.is_empty() {
                let mut pw = BufWriter::new(File::create(append_suffix(&out, ".cohort_cnv_pon.tsv"))?);
                write!(pw, "Target_ID\tChrom\tStart\tEnd")?;
                for (sname, _) in &pon_cols {
                    write!(pw, "\t{sname}")?;
                }
                writeln!(pw)?;
                for (tid, t) in idx.targets().iter().enumerate() {
                    write!(
                        pw,
                        "{}\t{}\t{}\t{}",
                        tid,
                        idx.chrom_name(t.chrom_id),
                        t.core_start,
                        t.core_end
                    )?;
                    for (_, col) in &pon_cols {
                        write!(pw, "\t{:.4}", col[tid])?;
                    }
                    writeln!(pw)?;
                }
                pw.flush()?;
            }

            eprintln!(
                "[spurfowl cohort-qc] Profiled {} samples in {:.2}s -> {}.cohort_{{qc,kinship,swaps,cnv_pon}}.tsv",
                gt_vecs.len(),
                t0.elapsed().as_secs_f64(),
                out.display()
            );
        }

        Commands::Qc {
            r1,
            r2,
            interleaved,
            db,
            out,
            sample_name,
            max_reads,
            assay,
            min_bq,
        } => {
            let t0 = Instant::now();
            let assay_mode = QcAssayMode::parse(&assay).ok_or_else(|| {
                SpurfowlError::Config(format!(
                    "invalid --assay {:?} (expected auto, rna, or dna)",
                    assay
                ))
            })?;
            let sname = sample_name.unwrap_or_else(|| {
                out.file_name()
                    .and_then(|s| s.to_str())
                    .filter(|s| !s.is_empty())
                    .unwrap_or("SAMPLE")
                    .to_owned()
            });
            let input = if interleaved {
                FastqQcInput::Interleaved(r1)
            } else if let Some(r2_path) = r2 {
                FastqQcInput::PairedEnd { r1, r2: r2_path }
            } else {
                FastqQcInput::SingleEnd(r1)
            };
            let threads = cli
                .threads
                .unwrap_or_else(rayon::current_num_threads)
                .max(1);
            let cfg = FastqQcConfig {
                sample_name: sname,
                max_reads,
                threads,
                min_bq,
                assay: assay_mode,
                ..FastqQcConfig::default()
            };
            let ann = match &db {
                Some(path) => Some(MmapAnn::open(path)?),
                None => None,
            };
            ensure_parent_dir(&out)?;
            let (report, paths) = run_zero_index_fastq_qc(&input, &cfg, ann.as_ref(), &out)?;
            let top_match = report
                .fingerprint
                .top_matches
                .first()
                .map(|m| format!("{} (LOD={:.1})", m.name, m.lod_score))
                .unwrap_or_else(|| "None".to_owned());
            eprintln!(
                "[spurfowl qc] sample={} assay={} scanned={} fp_snps={} (mean_dp={:.1}) fp={} top={} contam={:.4}({}) sex={} myco={} vec={} micro={} elapsed={:.2}s -> {}",
                report.sample_name,
                report.assay_inferred.as_str(),
                report.reads_scanned,
                report.fp_covered_snps,
                report.fp_mean_dp,
                report.fingerprint.status.as_str(),
                top_match,
                report.fingerprint.ref_free_contam.estimated_alpha,
                report.contam_status,
                report.sex.inferred_sex,
                report.microbial.mycoplasma_status,
                report.vector_top_hit,
                report.microbial_top_hit,
                t0.elapsed().as_secs_f64(),
                paths.qc_tsv.display(),
            );
        }

        Commands::BuildMsiPon {
            index,
            inputs,
            manifest,
            min_dp,
            min_normals,
            out,
        } => {
            let t0 = Instant::now();
            let mut raw_paths = inputs;
            if let Some(ref mpath) = manifest {
                let manifest_dir = mpath.parent().unwrap_or_else(|| Path::new("."));
                let f = File::open(mpath).map_err(|e| SpurfowlError::io_path(mpath, e))?;
                let reader = BufReader::new(f);
                for line in reader.lines() {
                    let line = line?;
                    let trimmed = line.trim();
                    if trimmed.is_empty() || trimmed.starts_with('#') {
                        continue;
                    }
                    let cols: Vec<&str> = trimmed.split('\t').collect();
                    let p_str = if cols.len() >= 2 { cols[1].trim() } else { cols[0].trim() };
                    if p_str.eq_ignore_ascii_case("path") || p_str.eq_ignore_ascii_case("sprof") {
                        continue;
                    }
                    raw_paths.push(resolve_manifest_path(manifest_dir, p_str));
                }
            }
            if raw_paths.is_empty() {
                return Err(SpurfowlError::Config(
                    "build-msi-pon requires at least one normal .sprof via --inputs or --manifest"
                        .into(),
                ));
            }
            let mut seen_canon: rustc_hash::FxHashSet<PathBuf> = rustc_hash::FxHashSet::default();
            let mut sprof_paths = Vec::with_capacity(raw_paths.len());
            let mut skipped_dups = 0usize;
            for p in raw_paths {
                let canon = std::fs::canonicalize(&p).unwrap_or_else(|_| p.clone());
                if seen_canon.insert(canon) {
                    sprof_paths.push(p);
                } else {
                    skipped_dups += 1;
                }
            }
            if skipped_dups > 0 {
                eprintln!(
                    "[spurfowl build-msi-pon] WARNING: skipped {skipped_dups} duplicate .sprof input(s); using {} unique normal(s)",
                    sprof_paths.len()
                );
            }
            let idx = MmapIndex::open(&index)?;
            let entries = build_msi_pon_from_sprof_paths(&idx, &sprof_paths, min_dp, min_normals)?;
            let out_path = if out
                .file_name()
                .and_then(|s| s.to_str())
                .is_some_and(|s| s.ends_with(".tsv.gz"))
            {
                out
            } else {
                append_suffix(&out, ".msipon.tsv.gz")
            };
            ensure_parent_dir(&out_path)?;
            write_msi_pon_tsv_gz(&out_path, &entries)?;
            let poly_masked = entries.iter().filter(|e| e.germline_poly_rate >= 0.05).count();
            eprintln!(
                "[spurfowl build-msi-pon] Built {} from {} normal .sprof(s) in {:.2}s | loci={} (min_dp={}, min_normals={}, germline_poly>=5%: {})",
                out_path.display(),
                sprof_paths.len(),
                t0.elapsed().as_secs_f64(),
                entries.len(),
                min_dp,
                min_normals,
                poly_masked,
            );
        }
    }

    Ok(())
}

fn validate_vaf(min_vaf: f64) -> Result<()> {
    if !min_vaf.is_finite() || !(0.0..=1.0).contains(&min_vaf) {
        return Err(SpurfowlError::Config(format!(
            "--min-vaf must be a finite number in [0.0, 1.0], got {min_vaf}"
        )));
    }
    Ok(())
}

fn verify_db_binding(
    db_path: &Path,
    ann: &MmapAnn,
    binding: &SannBinding,
    force_db: bool,
) -> Result<()> {
    let any_bound = binding.sidx_to_ann.iter().any(Option::is_some);
    if !ann.chrom_names().is_empty() && !any_bound {
        if force_db {
            eprintln!(
                "[spurfowl] WARNING: --force-db set; 0 chromosomes bound between {} ({}) and .sidx",
                db_path.display(),
                ann.format().as_str()
            );
            return Ok(());
        }
        return Err(SpurfowlError::Mismatch(format!(
            "{} database {} shares 0 chromosomes with .sidx (genome build mismatch?); pass --force-db to override",
            ann.format().as_str(),
            db_path.display()
        )));
    }
    let failed_ref_check = (binding.ref_checked >= 20
        && binding.ref_mismatches.saturating_mul(100) > binding.ref_checked)
        || (binding.ref_checked >= 5
            && binding.ref_mismatches.saturating_mul(10) > binding.ref_checked);
    if failed_ref_check {
        let pct = 100.0 * binding.ref_mismatches as f64 / binding.ref_checked as f64;
        if force_db {
            eprintln!(
                "[spurfowl] WARNING: --force-db set; {} ({}) has {}/{} ({:.2}%) REF mismatches against .sidx",
                db_path.display(),
                ann.format().as_str(),
                binding.ref_mismatches,
                binding.ref_checked,
                pct
            );
            return Ok(());
        }
        return Err(SpurfowlError::Mismatch(format!(
            "{} database {} failed REF compatibility check against .sidx ({}/{} = {:.2}% mismatches; GRCh37 vs GRCh38 mismatch?); pass --force-db to override",
            ann.format().as_str(),
            db_path.display(),
            binding.ref_mismatches,
            binding.ref_checked,
            pct
        )));
    }
    Ok(())
}

fn ensure_parent_dir(path: &Path) -> Result<()> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    Ok(())
}

fn check_sprof_sann_compat(label: &str, path: &Path, meta: SprofMeta, ann: Option<&MmapAnn>) {
    if let Some(a) = ann {
        if !meta.has_sann() {
            eprintln!(
                "[spurfowl] WARNING: {label} checkpoint {} was built without -d .sann; tracked_sites (kinship/CNV BAF/LOH/contamination) may be empty.",
                path.display()
            );
        } else if meta.sann_header_crc32 != a.header().header_crc32 {
            eprintln!(
                "[spurfowl] WARNING: {label} checkpoint {} was built with a different .sann DB (crc {:#010x} vs {:#010x}).",
                path.display(),
                meta.sann_header_crc32,
                a.header().header_crc32
            );
        }
    }
}

fn append_suffix(prefix: &Path, suffix: &str) -> PathBuf {
    let mut s = prefix.as_os_str().to_os_string();
    s.push(suffix);
    PathBuf::from(s)
}

fn resolve_manifest_path(manifest_dir: &Path, raw: &str) -> PathBuf {
    let p = PathBuf::from(raw);
    if p.is_absolute() {
        p
    } else {
        let joined = manifest_dir.join(&p);
        if joined.exists() {
            joined
        } else {
            p
        }
    }
}

fn parse_cohort_manifest(path: &Path) -> Result<Vec<(String, PathBuf, Option<PathBuf>)>> {
    let f = File::open(path).map_err(|e| SpurfowlError::io_path(path, e))?;
    let manifest_dir = path.parent().unwrap_or_else(|| Path::new("."));
    let r = BufReader::new(f);
    let mut out = Vec::new();
    let mut seen_names: rustc_hash::FxHashSet<String> = rustc_hash::FxHashSet::default();
    let mut seen_data_or_hdr = false;
    for line_res in r.lines() {
        let line = line_res?;
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if !seen_data_or_hdr {
            seen_data_or_hdr = true;
            let c0 = cols[0].trim();
            if c0.eq_ignore_ascii_case("sample")
                || c0.eq_ignore_ascii_case("sample_name")
                || c0.eq_ignore_ascii_case("sample_id")
            {
                continue;
            }
        }
        if cols.len() < 2 {
            return Err(SpurfowlError::Parse(format!("invalid cohort manifest line: {s}")));
        }
        let sname = cols[0].trim().to_owned();
        if !seen_names.insert(sname.clone()) {
            return Err(SpurfowlError::Parse(format!(
                "duplicate sample name '{sname}' in cohort manifest {}",
                path.display()
            )));
        }
        let r1 = resolve_manifest_path(manifest_dir, cols[1].trim());
        let r2 = cols
            .get(2)
            .copied()
            .map(str::trim)
            .filter(|v| !v.is_empty() && *v != "." && *v != "-")
            .map(|v| resolve_manifest_path(manifest_dir, v));
        out.push((sname, r1, r2));
    }
    if out.is_empty() {
        return Err(SpurfowlError::Parse("cohort manifest contains no samples".into()));
    }
    Ok(out)
}
