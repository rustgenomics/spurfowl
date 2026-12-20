//! DNA WES DepMap/CCLE cell-line authentication, 2-line cross-contamination mixture deconvolution,
//! and cohort pairwise sample-swap kinship backed by `genomics-qc::fingerprint`.

pub use genomics_qc::cohort::{
    discover_cohort_samples, parse_qc_tsv, resolve_canonical_qc_value, run_cohort_qc,
    CohortKinshipRow, CohortQcConfig, CohortQcStats, CohortSampleInput, CANONICAL_QC_COLUMNS,
};
pub use genomics_qc::fastq_qc::{
    scan_fastq_qc, write_fastq_qc_outputs, FastqQcConfig, FastqQcExternalPanels, FastqQcInput,
    FastqQcOutputPaths, FastqQcReport, QcAssayMode,
};
pub use genomics_qc::fingerprint::{
    authenticate_sample, builtin_depmap_panel, compute_cohort_pairwise_kinship,
    compute_cohort_pairwise_kinship_with_min_sites, estimate_ref_free_contam,
    read_fp_sites_tsv_gz, write_fp_sites_tsv_gz, write_fpdb, write_kinship_tsv as qc_write_kinship_tsv,
    AssayProfile, CellLineInfo, CellLineMatch, FingerprintConfig, FingerprintPanel,
    FingerprintStatus, FpSnpMeta, InMemoryFingerprintPanel, MixtureCall, MmapFpdb, OwnedCellLine,
    OwnedFpPanel, PairwiseKinshipRow, RefFreeContamReport,
    SampleFingerprintReport as QcFingerprintReport, SampleGenotypeVector, SiteCounts,
};

use crate::error::{Result, SpurfowlError};
use crate::index::MmapIndex;
use crate::io::BgzfWriter;
use crate::pileup::{pack_genomic_key, unpack_genomic_key, ProfileResult};
use crate::sann::{CellLineGenotype, MmapAnn, SannBinding};
use flate2::Compression;
use genomics_core::seq::canonical_chrom_bare;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

/// Thin [`FingerprintPanel`] adapter over [`MmapAnn`] (`.gann v1`, `.lann v1`, or `.sann v1`).
pub struct AnnFingerprintPanel<'a> {
    ann: &'a MmapAnn,
}

impl<'a> AnnFingerprintPanel<'a> {
    #[inline]
    pub const fn new(ann: &'a MmapAnn) -> Self {
        Self { ann }
    }
}

impl FingerprintPanel for AnnFingerprintPanel<'_> {
    #[inline]
    fn num_snps(&self) -> usize {
        self.ann.fp_snps().len()
    }

    #[inline]
    fn snp_maf(&self, snp_idx: usize) -> f32 {
        self.ann.fp_snps()[snp_idx].maf
    }

    #[inline]
    fn snp_is_chrx(&self, snp_idx: usize) -> bool {
        self.ann.fp_snps()[snp_idx].is_chrx()
    }

    #[inline]
    fn snp_chrom_pos(&self, snp_idx: usize) -> (&str, u32) {
        let fp = &self.ann.fp_snps()[snp_idx];
        let cname = self
            .ann
            .chrom_canonical_names()
            .get(fp.chrom_id as usize)
            .or_else(|| self.ann.chrom_names().get(fp.chrom_id as usize))
            .map(String::as_str)
            .unwrap_or(".");
        (cname, fp.pos)
    }

    #[inline]
    fn snp_ref_alt_bases(&self, snp_idx: usize) -> Option<(u8, u8)> {
        let fp = &self.ann.fp_snps()[snp_idx];
        Some((fp.ref_base(), fp.alt_base()))
    }

    #[inline]
    fn num_cell_lines(&self) -> usize {
        self.ann.cell_lines().len()
    }

    #[inline]
    fn cell_line_info(&self, cl_idx: usize) -> CellLineInfo<'_> {
        let cl = &self.ann.cell_lines()[cl_idx];
        CellLineInfo {
            model_id: self.ann.str_of(cl.model_id),
            name: self.ann.str_of(cl.name),
            patient_id: self.ann.str_of(cl.patient_id),
            lineage: self.ann.str_of(cl.lineage),
            synonyms: self.ann.str_of(cl.synonyms),
        }
    }

    #[inline]
    fn cell_line_genotype(&self, cl_idx: usize, snp_idx: usize) -> CellLineGenotype {
        self.ann.cell_line_gt(cl_idx, snp_idx)
    }
}

/// Detected 2-cell-line cross-contamination mixture `(1 - alpha) * primary + alpha * contaminant`.
#[derive(Clone, Debug)]
pub struct CellLineMixtureCall {
    pub primary_model_id: String,
    pub primary_name: String,
    pub contaminant_model_id: String,
    pub contaminant_name: String,
    pub contaminant_fraction: f64,
    pub mixture_lod: f64,
    pub delta_bic: f64,
    pub discordant_hom_sites: usize,
    pub sites_compared: usize,
}

/// Spurfowl sample cell-line authentication & mixture report (backed by `genomics-qc`).
#[derive(Clone, Debug)]
pub struct SampleFingerprintReport {
    pub status: FingerprintStatus,
    pub sites_covered: usize,
    pub total_fp_snps: usize,
    pub top_matches: Vec<CellLineMatch>,
    pub mixture_call: Option<CellLineMixtureCall>,
    pub raw: QcFingerprintReport,
}

/// Thin adapter over [`OwnedFpPanel`] guaranteeing bare canonical chrom names (`"1"`..`"22"`,
/// `"X"`, `"Y"`, `"MT"`) when emitting `.fp_sites.tsv.gz`.
struct BareChromOwnedFpPanel<'a>(&'a OwnedFpPanel);

impl FingerprintPanel for BareChromOwnedFpPanel<'_> {
    #[inline]
    fn num_snps(&self) -> usize {
        self.0.num_snps()
    }

    #[inline]
    fn snp_maf(&self, snp_idx: usize) -> f32 {
        self.0.snp_maf(snp_idx)
    }

    #[inline]
    fn snp_is_chrx(&self, snp_idx: usize) -> bool {
        self.0.snp_is_chrx(snp_idx)
    }

    #[inline]
    fn snp_chrom_pos(&self, snp_idx: usize) -> (&str, u32) {
        let s = &self.0.fp_snps()[snp_idx];
        let canon = self.0.chrom_canonical_name(s.chrom_id);
        if !canon.is_empty() {
            (canon, s.pos)
        } else {
            self.0.snp_chrom_pos(snp_idx)
        }
    }

    #[inline]
    fn snp_ref_alt_bases(&self, snp_idx: usize) -> Option<(u8, u8)> {
        self.0.snp_ref_alt_bases(snp_idx)
    }

    #[inline]
    fn num_cell_lines(&self) -> usize {
        self.0.num_cell_lines()
    }

    #[inline]
    fn cell_line_info(&self, cl_idx: usize) -> CellLineInfo<'_> {
        self.0.cell_line_info(cl_idx)
    }

    #[inline]
    fn cell_line_genotype(&self, cl_idx: usize, snp_idx: usize) -> CellLineGenotype {
        self.0.cell_line_genotype(cl_idx, snp_idx)
    }
}

fn wrap_qc_fingerprint_report(raw: QcFingerprintReport) -> SampleFingerprintReport {
    let mixture_call = raw.mixture.as_ref().map(|m| CellLineMixtureCall {
        primary_model_id: m.primary_model_id.clone(),
        primary_name: m.primary_name.clone(),
        contaminant_model_id: m.contaminant_model_id.clone(),
        contaminant_name: m.contaminant_name.clone(),
        contaminant_fraction: m.alpha,
        mixture_lod: m.mixture_lod,
        delta_bic: m.delta_bic,
        discordant_hom_sites: m.supporting_loci,
        sites_compared: m.informative_loci,
    });
    SampleFingerprintReport {
        status: raw.status,
        sites_covered: raw.sites_covered,
        total_fp_snps: raw.total_fp_snps,
        top_matches: raw.top_matches.clone(),
        mixture_call,
        raw,
    }
}

/// Authenticate a profiled DNA sample against `.gann` / `.lann` / `.sann` cell-line genotypes via `genomics-qc`.
pub fn fingerprint_dna_sample(
    profile: &ProfileResult,
    ann: &MmapAnn,
    binding: &SannBinding,
    min_dp: u32,
) -> SampleFingerprintReport {
    let fp_snps = ann.fp_snps();
    let mut counts = vec![SiteCounts::default(); fp_snps.len()];
    for (si, fp) in fp_snps.iter().enumerate() {
        let Some(tid) = binding.ann_to_sidx.get(fp.chrom_id as usize).copied().flatten() else {
            continue;
        };
        let gkey = pack_genomic_key(tid, fp.pos);
        if let Some(&(tr, ta, c)) = profile.tracked_sites.get(&gkey) {
            if tr == fp.ref_base() && ta == fp.alt_base() {
                counts[si] = SiteCounts::from_ref_alt(c.ref_cnt, c.alt_cnt);
            }
        }
    }

    let panel = AnnFingerprintPanel::new(ann);
    let mut cfg = FingerprintConfig::for_profile(AssayProfile::DnaWes);
    cfg.min_dp = min_dp;
    wrap_qc_fingerprint_report(authenticate_sample(&panel, &counts, &cfg, None))
}

/// Authenticate a profiled DNA sample against the embedded built-in GRCh38 DepMap/CCLE panel
/// (`4,000` FP SNPs × `1,067` cell lines: 1,042 DepMap + 15 workhorse + 10 Ewing sarcoma lines)
/// via `genomics_qc::fingerprint::builtin_depmap_panel()`.
pub fn fingerprint_dna_sample_builtin(
    profile: &ProfileResult,
    min_dp: u32,
) -> SampleFingerprintReport {
    let panel = builtin_depmap_panel();
    let mut cfg = FingerprintConfig::for_profile(AssayProfile::DnaWes);
    cfg.min_dp = min_dp;
    wrap_qc_fingerprint_report(authenticate_sample(
        panel,
        &profile.builtin_fp_counts,
        &cfg,
        None,
    ))
}

/// Extract a compact genotype vector over `site_keys` for pairwise kinship & sample-swap QC.
pub fn extract_genotype_vector(
    sample_name: &str,
    profile: &ProfileResult,
    site_keys: &[u64],
    min_dp: u32,
) -> SampleGenotypeVector {
    let mut calls = rustc_hash::FxHashMap::default();
    calls.reserve(site_keys.len());
    for &gkey in site_keys {
        if let Some(&(_, _, c)) = profile.tracked_sites.get(&gkey) {
            let dp = c.ref_cnt + c.alt_cnt;
            if dp >= min_dp {
                let af = c.alt_cnt as f64 / dp as f64;
                let gt = if af >= 0.85 {
                    CellLineGenotype::HomAlt
                } else if af >= 0.15 {
                    CellLineGenotype::Het
                } else {
                    CellLineGenotype::HomRef
                };
                calls.insert(gkey, (gt, af as f32, dp));
            }
        }
    }
    SampleGenotypeVector {
        sample_name: sample_name.to_owned(),
        assay_hint: "WES".to_owned(),
        calls,
    }
}

/// Compute pairwise sample-swap kinship between two samples via `genomics-qc`
/// (with `min_shared_sites = 10` so compact targeted DNA panels are classified cleanly).
pub fn compare_genotype_vectors(
    a: &SampleGenotypeVector,
    b: &SampleGenotypeVector,
) -> PairwiseKinshipRow {
    genomics_qc::fingerprint::compute_cohort_pairwise_kinship_with_min_sites(
        &[a.clone(), b.clone()],
        10,
    )
    .into_iter()
    .next()
    .unwrap_or_else(|| PairwiseKinshipRow {
        sample_a: a.sample_name.clone(),
        sample_b: b.sample_name.clone(),
        shared_sites: 0,
        concordant_sites: 0,
        concordance: 0.0,
        hom_both_count: 0,
        opp_hom_count: 0,
        opp_hom_rate: 0.0,
        relationship: "Insufficient_Overlap",
    })
}

pub fn write_fingerprint_tsv(
    path: &Path,
    sample_name: &str,
    report: &SampleFingerprintReport,
) -> Result<()> {
    genomics_qc::fingerprint::write_fingerprint_tsv(path, sample_name, &report.raw)?;
    Ok(())
}

pub fn write_kinship_tsv(path: &Path, rows: &[PairwiseKinshipRow]) -> Result<()> {
    qc_write_kinship_tsv(path, rows)?;
    Ok(())
}

/// Write flagged donor-identity / potential swap / cross-contamination pairs (`Same_Donor_or_CellLine`
/// or `Related_or_Contaminated`) in standardized kinship TSV format.
pub fn write_swaps_tsv(path: &Path, rows: &[PairwiseKinshipRow]) -> Result<usize> {
    let flagged: Vec<PairwiseKinshipRow> = rows
        .iter()
        .filter(|r| matches!(r.relationship, "Same_Donor_or_CellLine" | "Related_or_Contaminated"))
        .cloned()
        .collect();
    qc_write_kinship_tsv(path, &flagged)?;
    Ok(flagged.len())
}

/// Emit standardized SAMv1 BGZF `<out>.fp_sites.tsv.gz` (`Chrom\tPos\tGT\tVAF\tDP`) matching
/// Loris and Drongo's exact cross-assay schema and bare-chrom normalization (`1`, `2`, ..., `X`, `Y`, `MT`).
///
/// - When a companion DB (`.gann`/`.lann`/`.sann`) with fingerprint SNPs is loaded, delegates
///   directly to [`genomics_qc::fingerprint::write_fp_sites_tsv_gz`].
/// - Otherwise emits any tracked sites from `profile.tracked_sites` (sorted deterministically by
///   `(chrom_id, pos)`) or a clean header-only SAMv1 BGZF file if no DB is loaded.
pub fn write_profile_fp_sites_tsv_gz(
    path: &Path,
    idx: &MmapIndex,
    profile: &ProfileResult,
    ann: Option<&MmapAnn>,
    binding: Option<&SannBinding>,
    min_dp: u32,
) -> Result<usize> {
    if let (Some(a), Some(b)) = (ann, binding) {
        let fp_snps = a.fp_snps();
        if !fp_snps.is_empty() {
            let mut counts = vec![SiteCounts::default(); fp_snps.len()];
            for (si, fp) in fp_snps.iter().enumerate() {
                let Some(tid) = b.ann_to_sidx.get(fp.chrom_id as usize).copied().flatten() else {
                    continue;
                };
                let gkey = pack_genomic_key(tid, fp.pos);
                if let Some(&(tr, ta, c)) = profile.tracked_sites.get(&gkey) {
                    if tr == fp.ref_base() && ta == fp.alt_base() {
                        counts[si] = SiteCounts::from_ref_alt(c.ref_cnt, c.alt_cnt);
                    }
                }
            }
            let panel = AnnFingerprintPanel::new(a);
            return Ok(write_fp_sites_tsv_gz(path, &panel, &counts, min_dp)?);
        }
    } else if !profile.builtin_fp_counts.is_empty() {
        let panel = BareChromOwnedFpPanel(builtin_depmap_panel());
        return Ok(write_fp_sites_tsv_gz(
            path,
            &panel,
            &profile.builtin_fp_counts,
            min_dp,
        )?);
    }

    let f = File::create(path).map_err(|e| SpurfowlError::io_path(path, e))?;
    let mut w = BgzfWriter::new(BufWriter::new(f), Compression::fast());
    writeln!(w, "Chrom\tPos\tGT\tVAF\tDP")?;
    let mut written = 0usize;
    if !profile.tracked_sites.is_empty() {
        let mut items: Vec<(u32, u32, u32, u32)> = profile
            .tracked_sites
            .iter()
            .filter_map(|(&gkey, &(_, _, c))| {
                let dp = c.ref_cnt + c.alt_cnt;
                if dp >= min_dp {
                    let (cid, pos) = unpack_genomic_key(gkey);
                    Some((cid, pos, c.alt_cnt, dp))
                } else {
                    None
                }
            })
            .collect();
        items.sort_unstable_by_key(|&(cid, pos, _, _)| (cid, pos));
        for (cid, pos, alt_cnt, dp) in items {
            let vaf = (alt_cnt as f64) / (dp as f64);
            let gt_code: u8 = if vaf <= 0.10 {
                0
            } else if (0.20..=0.80).contains(&vaf) {
                1
            } else if vaf >= 0.85 {
                2
            } else {
                continue;
            };
            let cname = canonical_chrom_bare(idx.chrom_name(cid));
            writeln!(w, "{cname}\t{pos}\t{gt_code}\t{vaf:.4}\t{dp}")?;
            written += 1;
        }
    }
    w.finish()?;
    Ok(written)
}

/// Cross-assay cohort QC & pairwise sample-swap kinship merger delegated directly to
/// [`genomics_qc::cohort::run_cohort_qc`], ingesting `.fp_sites.tsv.gz` and `.qc.tsv` outputs
/// from ANY combination of `loris` (RNA-seq), `spurfowl` (WES/DNA panel), and `drongo`
/// (ATAC/CUT&RUN/CUT&Tag/ChIP/Hi-C).
///
/// Emits `<out_prefix>.cohort_qc.tsv`, `<out_prefix>.cohort_kinship.tsv`, and
/// `<out_prefix>.cohort_swaps.tsv`.
pub fn run_cross_assay_cohort_qc(
    inputs: &[PathBuf],
    out_prefix: &Path,
    kinship_min_dp: u32,
    min_shared_sites: usize,
) -> Result<CohortQcStats> {
    let cfg = CohortQcConfig {
        min_dp: kinship_min_dp,
        min_shared_sites,
        ..CohortQcConfig::default()
    };
    Ok(run_cohort_qc(inputs, out_prefix, &cfg)?)
}

/// Fast, alignment-free, zero-index forensic QC directly on raw FASTQ/FASTA streams backed by
/// [`genomics_qc::fastq_qc`], using an optional external `.gann`/`.lann`/`.sann` DB (or the
/// built-in DepMap + *Mycoplasma*/viral/17-vector panels when omitted).
///
/// Emits `<out_prefix>.qc.tsv`, `<out_prefix>.fp_sites.tsv.gz`, `<out_prefix>.fingerprint.tsv`,
/// and `<out_prefix>.microbial.tsv`.
pub fn run_zero_index_fastq_qc(
    input: &FastqQcInput,
    cfg: &FastqQcConfig,
    ann: Option<&MmapAnn>,
    out_prefix: &Path,
) -> Result<(FastqQcReport, FastqQcOutputPaths)> {
    use genomics_core::types::MicrobialCategory;
    use genomics_qc::microbial::{
        MicrobialPanelView, MicrobialScreenIndex as QcMicrobialScreenIndex, MicrobialTaxonInfo,
    };

    let fp_adapter = ann
        .filter(|a| a.has_cell_lines() && !a.fp_snps().is_empty())
        .map(AnnFingerprintPanel::new);

    let ext_micro = ann
        .filter(|a| a.has_microbial() && !a.microbial_kmers().is_empty())
        .map(|a| {
            let taxa: Vec<MicrobialTaxonInfo> = a
                .microbial_taxa()
                .iter()
                .map(|t| MicrobialTaxonInfo {
                    name: a.str_of(t.name).to_owned(),
                    accession: a.str_of(t.accession).to_owned(),
                    category: MicrobialCategory::from_u32(t.category),
                    indexed_kmers: t.indexed_kmers,
                })
                .collect();
            let view = MicrobialPanelView {
                k: a.microbial_k(),
                stride_shift: a.microbial_stride_shift(),
                taxa,
                kmers: a.microbial_kmers(),
            };
            QcMicrobialScreenIndex::new(Some(view), |_, _| None)
        });

    let fp_panel_ref: Option<&dyn FingerprintPanel> =
        fp_adapter.as_ref().map(|a| a as &dyn FingerprintPanel);

    let panels = FastqQcExternalPanels {
        fp_panel: fp_panel_ref,
        microbial_index: ext_micro.as_ref(),
    };

    let report = scan_fastq_qc(input, cfg, panels)?;
    let paths = write_fastq_qc_outputs(out_prefix, &report, fp_panel_ref)?;
    Ok((report, paths))
}

#[cfg(test)]
mod tests {
    use super::*;
    use genomics_core::stats::{log_binomial_pmf, log_sum_exp3};
    use std::fs::File;

    #[test]
    fn test_log_space_binom_no_underflow_at_dp_1000() {
        let lp_rr = log_binomial_pmf(2, 1000, 0.002);
        let lp_ra = log_binomial_pmf(2, 1000, 0.500);
        let lp_aa = log_binomial_pmf(2, 1000, 0.998);
        assert!(lp_rr.is_finite() && lp_ra.is_finite() && lp_aa.is_finite());
        let lse = log_sum_exp3(
            (0.985f64).ln() + lp_rr,
            (0.010f64).ln() + lp_ra,
            (0.005f64).ln() + lp_aa,
        );
        assert!(lse.is_finite() && lse > -20.0);
    }

    #[test]
    fn test_cell_line_8pct_mixture_not_bypassed_by_top_is_pure() {
        use crate::index::{
            build_index_from_memory, IndexBuildConfig, MmapIndex, TargetIntervalInput,
        };
        use crate::microbial::MicrobialAccum;
        use crate::pileup::{pack_genomic_key, StreamQcStats, TrackedSiteCounts};
        use crate::sann::{bind_sann_to_sidx, build_sann_from_files, BuildDbConfig, MmapAnn};
        use rustc_hash::FxHashMap;
        use std::io::Write;

        let dir = tempfile::tempdir().unwrap();
        let chr1 = vec![b'A'; 4000];
        let sidx_path = dir.path().join("fp.sidx");
        build_index_from_memory(
            &[("chr1".into(), chr1)],
            &[TargetIntervalInput {
                chrom: "chr1".into(),
                start_1based: 100,
                end_1based: 3800,
                gene_name: "FP1".into(),
            }],
            &sidx_path,
            &IndexBuildConfig {
                minimizer_k: 17,
                enable_decoys: false,
                ..IndexBuildConfig::default()
            },
        )
        .unwrap();
        let idx = MmapIndex::open(&sidx_path).unwrap();

        let fp_tsv = dir.path().join("fp.tsv");
        let cl_gt = dir.path().join("gt.tsv");
        let cl_meta = dir.path().join("meta.tsv");
        {
            let mut fw = File::create(&fp_tsv).unwrap();
            let mut cw = File::create(&cl_gt).unwrap();
            writeln!(fw, "chrom\tpos\tref\talt\tmaf").unwrap();
            writeln!(cw, "chrom\tpos\tref\talt\tACH-A\tACH-B").unwrap();
            for s in 0..30u32 {
                let pos = 200 + s * 100;
                writeln!(fw, "chr1\t{pos}\tA\tG\t0.40").unwrap();
                let (ga, gb) = if s < 10 {
                    (0, 2)
                } else if s < 20 {
                    (2, 0)
                } else {
                    (0, 0)
                };
                writeln!(cw, "chr1\t{pos}\tA\tG\t{ga}\t{gb}").unwrap();
            }
            let mut mw = File::create(&cl_meta).unwrap();
            writeln!(mw, "ModelID,CellLineName,PatientID,OncotreeLineage").unwrap();
            writeln!(mw, "ACH-A,LINE_A,PT_A,Lung").unwrap();
            writeln!(mw, "ACH-B,LINE_B,PT_B,Breast").unwrap();
        }
        let sann_path = dir.path().join("fp.sann");
        build_sann_from_files(
            &sann_path,
            &BuildDbConfig {
                fp_snps_path: Some(fp_tsv),
                cell_lines_gt_path: Some(cl_gt),
                cell_lines_meta_path: Some(cl_meta),
                ..BuildDbConfig::default()
            },
        )
        .unwrap();
        let ann = MmapAnn::open(&sann_path).unwrap();
        let binding = bind_sann_to_sidx(&ann, &idx);

        let mut tracked = FxHashMap::default();
        for s in 0..30u32 {
            let pos = 200 + s * 100;
            let (r, a) = if s < 10 {
                (92, 8)
            } else if s < 20 {
                (8, 92)
            } else {
                (100, 0)
            };
            tracked.insert(
                pack_genomic_key(0, pos),
                (
                    b'A',
                    b'G',
                    TrackedSiteCounts {
                        ref_cnt: r,
                        alt_cnt: a,
                        other_cnt: 0,
                    },
                ),
            );
        }
        let prof = ProfileResult {
            target_depth: vec![100u16; idx.header().total_padded_bp as usize],
            depth_overflow: FxHashMap::default(),
            alt_obs: FxHashMap::default(),
            bg_tiles: Vec::new(),
            bg_tile_offsets: vec![0; idx.targets().len()],
            target_read_counts: vec![100; idx.targets().len()],
            target_base_counts: vec![10_000; idx.targets().len()],
            assembled_variants: Vec::new(),
            active_haplotypes: Vec::new(),
            indel_hints: FxHashMap::default(),
            tracked_sites: tracked,
            builtin_fp_counts: Vec::new(),
            msi_counts: Vec::new(),
            microbial_accum: MicrobialAccum::default(),
            qc: StreamQcStats::default(),
        };
        let fp = fingerprint_dna_sample(&prof, &ann, &binding, 20);
        assert_eq!(
            fp.status,
            FingerprintStatus::CrossContaminated,
            "8% 2-line mixture must be caught, got {:?}",
            fp
        );
        let mix = fp.mixture_call.expect("Mixture call should be populated");
        assert!(
            (0.05..=0.12).contains(&mix.contaminant_fraction),
            "Expected contaminant_fraction ~0.08, got {:.3}",
            mix.contaminant_fraction
        );
    }

    #[test]
    fn test_gann_and_legacy_sann_lann_transparent_open() {
        use crate::sann::format::FLAG_HAS_SECTION_CRC32;
        use crate::sann::{
            build_gann_from_files, write_lann, write_sann, AnnChromRecord, AnnFormat,
            BuildDbConfig, GnomadSnpRecord, LannBuffers, MmapAnn, SannBuffers, StrRef,
        };
        use genomics_anno::ann::LannChromRecord;

        let dir = tempfile::tempdir().unwrap();
        let gnomad_tsv = dir.path().join("gnomad.tsv");
        {
            let mut w = BufWriter::new(File::create(&gnomad_tsv).unwrap());
            writeln!(w, "chrom\tpos\tref\talt\taf_popmax").unwrap();
            writeln!(w, "chr1\t1000\tA\tG\t0.25").unwrap();
            w.flush().unwrap();
        }

        // 1. Canonical .gann v1 built by Spurfowl's build_gann_from_files
        let gann_path = dir.path().join("test.gann");
        let stats = build_gann_from_files(
            &gann_path,
            &BuildDbConfig {
                gnomad_path: Some(gnomad_tsv),
                include_builtin_masks: false,
                ..BuildDbConfig::default()
            },
        )
        .unwrap();
        assert_eq!(stats.num_gnomad_snps, 1);
        let ann_g = MmapAnn::open(&gann_path).unwrap();
        assert_eq!(ann_g.format(), AnnFormat::GannV1);
        assert_eq!(ann_g.format().as_str(), "genomics-rs .gann v1");
        assert_eq!(ann_g.gnomad_snps().len(), 1);
        ann_g.verify_section_crcs().unwrap();

        // 2. Legacy .sann v1
        let sann_path = dir.path().join("legacy.sann");
        let sbuf = SannBuffers {
            flags: FLAG_HAS_SECTION_CRC32,
            string_pool: b"chr1".to_vec(),
            chroms: vec![AnnChromRecord {
                name: StrRef { offset: 0, len: 4 },
            }],
            gnomad_snps: vec![GnomadSnpRecord::new(0, 1000, 0.25, 0, 2, 0)],
            hotspots: Vec::new(),
            pon_sites: Vec::new(),
            fp_snps: Vec::new(),
            cell_lines: Vec::new(),
            cell_line_genotypes: Vec::new(),
            masked_regions: Vec::new(),
            microbial_k: 25,
            microbial_stride_shift: 3,
            microbial_taxa: Vec::new(),
            microbial_kmers: Vec::new(),
        };
        write_sann(&sann_path, &sbuf).unwrap();
        let ann_s = MmapAnn::open(&sann_path).unwrap();
        assert_eq!(ann_s.format(), AnnFormat::SannV1);
        assert_eq!(ann_s.format().as_str(), "Spurfowl .sann v1");
        assert_eq!(ann_s.gnomad_snps().len(), 1);
        ann_s.verify_section_crcs().unwrap();

        // 3. Legacy .lann v1
        let lann_path = dir.path().join("legacy.lann");
        let lbuf = LannBuffers {
            flags: FLAG_HAS_SECTION_CRC32,
            gt_stride_bytes: 0,
            string_pool: b"1".to_vec(),
            chroms: vec![LannChromRecord {
                name: StrRef { offset: 0, len: 1 },
                canonical_name: StrRef { offset: 0, len: 1 },
                gnomad_offset: 0,
                gnomad_count: 1,
                redi_offset: 0,
                redi_count: 0,
                hotspot_offset: 0,
                hotspot_count: 0,
                fp_offset: 0,
                fp_count: 0,
                mask_offset: 0,
                mask_count: 0,
                flank_offset: 0,
                flank_count: 0,
            }],
            gnomad_snps: vec![GnomadSnpRecord::new(0, 1000, 0.25, 0, 2, 0)],
            redi_sites: Vec::new(),
            hotspots: Vec::new(),
            fp_snps: Vec::new(),
            cell_lines: Vec::new(),
            cell_line_genotypes: Vec::new(),
            masked_regions: Vec::new(),
            splice_flanks: Vec::new(),
            microbial_k: 25,
            microbial_stride_shift: 3,
            microbial_taxa: Vec::new(),
            microbial_kmers: Vec::new(),
        };
        write_lann(&lann_path, &lbuf).unwrap();
        let ann_l = MmapAnn::open(&lann_path).unwrap();
        assert_eq!(ann_l.format(), AnnFormat::LannV1);
        assert_eq!(ann_l.format().as_str(), "Loris .lann v1");
        assert_eq!(ann_l.gnomad_snps().len(), 1);
        ann_l.verify_section_crcs().unwrap();
    }

    #[test]
    fn test_cross_assay_3way_cohort_qc_and_swaps() {
        let dir = tempfile::tempdir().unwrap();
        let samples_dir = dir.path().join("samples");
        std::fs::create_dir_all(&samples_dir).unwrap();

        let write_fp = |path: &Path, chrom: &str, flip_hom: bool| {
            let f = File::create(path).unwrap();
            let mut w = BgzfWriter::new(BufWriter::new(f), Compression::fast());
            writeln!(w, "Chrom\tPos\tGT\tVAF\tDP").unwrap();
            for i in 0..30u32 {
                let pos = 10_000 + i * 100;
                let gt = match (i % 3, flip_hom) {
                    (0, false) => 0,
                    (0, true) => 2,
                    (1, _) => 1,
                    (2, false) => 2,
                    (2, true) => 0,
                    _ => 0,
                };
                let vaf = match gt {
                    0 => 0.0,
                    1 => 0.5,
                    _ => 1.0,
                };
                writeln!(w, "{chrom}\t{pos}\t{gt}\t{vaf:.4}\t40").unwrap();
            }
            w.finish().unwrap();
        };

        // 1. Spurfowl WES sample (horizontal 2-line .qc.tsv + bare chrom `1`)
        write_fp(&samples_dir.join("D1_WES.fp_sites.tsv.gz"), "1", false);
        std::fs::write(
            samples_dir.join("D1_WES.qc.tsv"),
            "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\tOn_Target_Pct\nD1_WES\t10000\t95.00\t5.00\tXY_Male\t0.0010\tClean\tConfirmed\tHCT116(ACH-000971)\tClean\t72.00\n",
        )
        .unwrap();

        // 2. Loris RNA-seq sample from SAME donor (horizontal .qc.tsv + `chr1` chrom)
        write_fp(&samples_dir.join("D1_RNA.fp_sites.tsv.gz"), "chr1", false);
        std::fs::write(
            samples_dir.join("D1_RNA.qc.tsv"),
            "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\tStrandedness\nD1_RNA\t20000\t91.00\t12.00\tXY_Male\t0.0020\tClean\tConfirmed\tHCT116(ACH-000971)\tClean\tRF\n",
        )
        .unwrap();

        // 3. Drongo ATAC-seq sample from DIFFERENT donor (legacy vertical `Metric\tValue` .qc.tsv + `chr1`)
        write_fp(&samples_dir.join("D2_ATAC.fp_sites.tsv.gz"), "chr1", true);
        std::fs::write(
            samples_dir.join("D2_ATAC.qc.tsv"),
            "Metric\tValue\nSample\tD2_ATAC\nAssay\tATAC-seq\nTotal_Fragments\t15000\nMapped_Pct\t88.50\nDuplicate_Pct\t9.20\nInferred_Sex\tXX_Female\nContam_Alpha\t0.0005\nContam_Status\tClean\nFP_Status\tConfirmed\nFP_TopMatch\tK562(ACH-000551)\nMycoplasma_Status\tClean\n",
        )
        .unwrap();

        let out_prefix = dir.path().join("merged/cohort");
        let stats = run_cross_assay_cohort_qc(&[samples_dir], &out_prefix, 5, 15).unwrap();
        assert_eq!(stats.num_samples, 3);
        assert_eq!(stats.num_fp_samples, 3);
        assert_eq!(stats.num_pairs_tested, 3);
        assert_eq!(stats.num_same_donor_pairs, 1);
        assert_eq!(stats.num_flagged_swaps, 1);

        let qc_txt = std::fs::read_to_string(dir.path().join("merged/cohort.cohort_qc.tsv")).unwrap();
        assert!(qc_txt.starts_with(
            "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\tAssay\tFP_Sites_Loaded\n"
        ));
        assert!(qc_txt.contains("D1_WES\t10000\t95.00\t5.00\tXY_Male\t0.0010\tClean\tConfirmed\tHCT116(ACH-000971)\tClean\tWES\t30"));
        assert!(qc_txt.contains("D1_RNA\t20000\t91.00\t12.00\tXY_Male\t0.0020\tClean\tConfirmed\tHCT116(ACH-000971)\tClean\tRNA-seq\t30"));
        assert!(qc_txt.contains("D2_ATAC\t15000\t88.50\t9.20\tXX_Female\t0.0005\tClean\tConfirmed\tK562(ACH-000551)\tClean\tATAC-seq\t30"));

        let kin_txt =
            std::fs::read_to_string(dir.path().join("merged/cohort.cohort_kinship.tsv")).unwrap();
        assert!(kin_txt.starts_with("Sample_A\tSample_B\tShared_Sites\tDiscordant_Hom\tConcordant_Sites\tIBS_Rate\tKinship_Phi\tRelationship\n"));
        assert!(kin_txt.contains("D1_RNA\tD1_WES\t30\t0\t30\t1.0000\t0.5000\tSame_Donor_or_CellLine"));
        assert!(kin_txt.contains("Distinct"));

        let swaps_txt =
            std::fs::read_to_string(dir.path().join("merged/cohort.cohort_swaps.tsv")).unwrap();
        assert!(swaps_txt.contains("Flag_Reason"));
        assert!(swaps_txt.contains("D1_RNA\tD1_WES\t30\t0\t30\t1.0000\t0.5000\tSame_Donor_or_CellLine"));
        assert!(!swaps_txt.contains("Distinct"));
    }
}
