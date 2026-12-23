//! Paired Tumor-Normal somatic profiling (`spurfowl somatic` / `spurfowl compare`):
//! - Same-donor swap-QC verification between Tumor and Matched Normal
//! - Joint Tumor-Normal somatic SNV/indel/MNV/ITD calling (`TLOD`, `NLOD`, 2×2 Fisher exact test,
//!   matched-normal alt veto, and somatic/germline/LOH classification)
//! - Acquired LOH detection at matched-normal-confirmed heterozygous germline SNPs
//! - Control-normalized allele-specific CNV, focal HomDel/Amp, Purity & Ploidy
//! - Paired TMB (exact Tumor∩Normal callable target-BED denominator) & paired MSI

use crate::active_region::pack_normal_indel_hint_key;
use crate::biomarkers::{
    compute_capture_qc, compute_msi, compute_tmb, estimate_contamination,
    estimate_contamination_with_normal, infer_dna_sex, CaptureQcReport, ContaminationReport,
    DnaSexQcReport, MsiReport, TmbReport,
};
use crate::cnv::{call_cnv_and_purity_full, CnvPonBaseline, CnvReport, CnvSegment};
use crate::error::Result;
use crate::fingerprint::{
    compare_genotype_vectors, extract_genotype_vector, PairwiseKinshipRow, SampleGenotypeVector,
};
use crate::index::MmapIndex;
use crate::orf::OrfAnnotator;
use crate::pileup::{pack_alt_key, unpack_alt_key, unpack_genomic_key, ProfileResult};
use crate::seq::base_to_2bit;
use crate::sann::{MmapAnn, SannBinding};
use crate::variants::{
    call_variants, fisher_exact_two_sided, matched_repeat_tract_len, vcf_escape_info,
    write_vcf_filter_headers, CallingMode, VariantCall, VariantCallConfig,
};
use flate2::Compression;
use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// Configuration for paired Tumor-Normal somatic calling.
#[derive(Clone, Debug)]
pub struct PairedSomaticConfig {
    pub variant_cfg: VariantCallConfig,
    /// Minimum matched-normal depth to call a site somatic (default `10`).
    pub min_normal_dp: u32,
    /// Maximum ALT reads allowed in matched normal (default `1`).
    pub max_normal_alt: u32,
    /// Maximum ALT VAF allowed in matched normal (default `0.02`).
    pub max_normal_vaf: f64,
    /// Minimum Tumor log10-odds `TLOD` (default `6.3`).
    pub min_tlod: f64,
    /// Minimum Normal log10-odds `NLOD` favoring `0/0` over `0/1` (default `2.0`).
    pub min_nlod: f64,
    /// Maximum 2×2 Fisher p-value Tumor vs Normal (default `0.02`).
    pub max_fisher_p: f64,
}

impl Default for PairedSomaticConfig {
    fn default() -> Self {
        let vcfg = VariantCallConfig {
            mode: CallingMode::PairedSomatic,
            ..VariantCallConfig::default()
        };
        Self {
            variant_cfg: vcfg,
            min_normal_dp: 10,
            max_normal_alt: 1,
            max_normal_vaf: 0.02,
            min_tlod: 6.3,
            min_nlod: 2.0,
            max_fisher_p: 0.02,
        }
    }
}

#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum SomaticClass {
    Somatic,
    Germline,
    NormalArtifact,
    LowNormalDepth,
    Filtered,
}

impl SomaticClass {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Somatic => "Somatic",
            Self::Germline => "Germline",
            Self::NormalArtifact => "Normal_Artifact",
            Self::LowNormalDepth => "Low_Normal_Depth",
            Self::Filtered => "Filtered",
        }
    }
}

/// One paired Tumor-Normal variant call with joint statistical metrics.
#[derive(Clone, Debug)]
pub struct PairedVariantCall {
    pub base: VariantCall,
    pub somatic_class: SomaticClass,
    pub normal_dp: u32,
    pub normal_ref: u32,
    pub normal_alt: u32,
    pub normal_vaf: f64,
    pub tlod: f64,
    pub nlod: f64,
    pub fisher_p: f64,
}

/// Per-segment acquired LOH summary across matched-normal-confirmed heterozygous SNPs.
#[derive(Clone, Debug)]
pub struct AcquiredLohRow {
    pub chrom: String,
    pub start: u32,
    pub end: u32,
    pub normal_het_snps: usize,
    pub loh_shifted_snps: usize,
    pub loh_frac: f64,
    pub mean_tumor_folded_baf: f64,
    pub status: &'static str,
}

/// Complete paired Tumor-Normal somatic report.
pub struct PairedSomaticReport {
    pub tumor_name: String,
    pub normal_name: String,
    pub kinship: PairwiseKinshipRow,
    pub tumor_qc: CaptureQcReport,
    pub normal_qc: CaptureQcReport,
    pub tumor_contam: ContaminationReport,
    pub normal_contam: ContaminationReport,
    pub tumor_sex: DnaSexQcReport,
    pub normal_sex: DnaSexQcReport,
    pub variants: Vec<PairedVariantCall>,
    pub cnv: CnvReport,
    pub loh: Vec<AcquiredLohRow>,
    pub tmb: TmbReport,
    pub msi: MsiReport,
}

/// Run full paired Tumor-Normal somatic calling, CNV, LOH, TMB, MSI, and swap-QC.
#[allow(clippy::too_many_arguments)]
pub fn run_paired_somatic(
    idx: &MmapIndex,
    tumor_name: &str,
    tumor: &ProfileResult,
    normal_name: &str,
    normal: &ProfileResult,
    ann: Option<&MmapAnn>,
    binding: Option<&SannBinding>,
    orf: Option<&OrfAnnotator>,
    cfg: &PairedSomaticConfig,
) -> PairedSomaticReport {
    // 1. Same-donor identity / swap-QC (uses `.sann` fingerprint SNPs, with DB-free fallback
    //    to high-confidence shared coding SNVs from `normal.alt_obs ∪ tumor.alt_obs`!)
    let mut site_keys: Vec<u64> = tumor.tracked_sites.keys().copied().collect();
    site_keys.sort_unstable();
    let kinship = if !site_keys.is_empty() {
        let gt_t = extract_genotype_vector(tumor_name, tumor, &site_keys, 10);
        let gt_n = extract_genotype_vector(normal_name, normal, &site_keys, 10);
        compare_genotype_vectors(&gt_t, &gt_n)
    } else {
        compute_dbfree_kinship(idx, tumor_name, tumor, normal_name, normal)
    };

    // 2. Call tumor candidates (with DNA artifact filters)
    let mut vcfg = cfg.variant_cfg.clone();
    vcfg.mode = CallingMode::PairedSomatic;
    let tumor_calls = call_variants(idx, tumor, ann, binding, orf, &vcfg);

    // Index matched-normal assembled variants for fast indel/MNV/ITD lookup
    let mut normal_assembled: FxHashMap<(u32, u32, Vec<u8>, Vec<u8>), u32> = FxHashMap::default();
    for av in &normal.assembled_variants {
        normal_assembled.insert(
            (av.chrom_id, av.pos, av.ref_allele.clone(), av.alt_allele.clone()),
            av.alt_count,
        );
    }

    // 3. Joint Tumor-Normal somatic classification
    let mut paired_calls: Vec<PairedVariantCall> = Vec::with_capacity(tumor_calls.len());
    let mut pass_somatic_for_tmb: Vec<VariantCall> = Vec::new();
    let mut tumor_pass_for_sex: Vec<VariantCall> = Vec::new();

    for mut vc in tumor_calls {
        if vc.is_pass() {
            tumor_pass_for_sex.push(vc.clone());
        }
        let normal_dp = normal.depth_at(idx, vc.chrom_id, vc.pos);
        let (normal_alt, normal_exact_assembled) = if vc.var_type == "SNV" && vc.alt_allele.len() == 1 {
            let a2b = base_to_2bit(vc.alt_allele.as_bytes()[0]);
            let pileup_alt = if a2b < 4 {
                normal
                    .alt_obs
                    .get(&pack_alt_key(vc.chrom_id, vc.pos, a2b))
                    .map(|o| o.total())
                    .unwrap_or(0)
            } else {
                0
            };
            let asm_alt = normal_assembled
                .get(&(
                    vc.chrom_id,
                    vc.pos,
                    vc.ref_allele.as_bytes().to_vec(),
                    vc.alt_allele.as_bytes().to_vec(),
                ))
                .copied()
                .unwrap_or(0);
            (pileup_alt.max(asm_alt), asm_alt)
        } else {
            let exact_assembled = normal_assembled
                .get(&(
                    vc.chrom_id,
                    vc.pos,
                    vc.ref_allele.as_bytes().to_vec(),
                    vc.alt_allele.as_bytes().to_vec(),
                ))
                .copied()
                .unwrap_or(0);
            // Sum left-aligned matched-normal CIGAR/clip indel hints across ±1 bin (handles pos/8 boundary splits!)
            let delta = (vc.alt_allele.len() as i32 - vc.ref_allele.len() as i32)
                .clamp(-30000, 30000) as i16;
            let mut hint_alt = 0u32;
            if delta != 0 {
                let (_, center_b, _) = pack_normal_indel_hint_key(vc.chrom_id, vc.pos, delta);
                for db in center_b.saturating_sub(1)..=center_b.saturating_add(1) {
                    if let Some(&c) = normal.indel_hints.get(&(vc.chrom_id, db, delta)) {
                        hint_alt = hint_alt.saturating_add(c);
                    }
                }
                // In homopolymer / dinucleotide STR tracts, also check same-sign shifted stutter
                // (e.g. -2 vs -1 bp) for `.sprof` mode where raw normal reads are unavailable.
                if hint_alt == 0 && delta.abs() <= 2 {
                    if let Some(tid) = idx.find_target_at(vc.chrom_id, vc.pos) {
                        let t = &idx.targets()[tid as usize];
                        let local = vc.pos.saturating_sub(t.padded_start) as usize;
                        let tseq = idx.target_sequence(tid);
                        let (mhp, _, mstr) = matched_repeat_tract_len(
                            &tseq,
                            local,
                            vc.ref_allele.as_bytes(),
                            vc.alt_allele.as_bytes(),
                        );
                        if mhp >= 7 || mstr >= 12 {
                            let alt_delta = if delta.abs() == 1 {
                                delta * 2
                            } else {
                                delta / 2
                            };
                            for db in center_b.saturating_sub(1)..=center_b.saturating_add(1) {
                                if let Some(&c) = normal.indel_hints.get(&(vc.chrom_id, db, alt_delta)) {
                                    hint_alt = hint_alt.saturating_add(c);
                                }
                            }
                        }
                    }
                }
                if normal_dp > 0 {
                    hint_alt = hint_alt.min(normal_dp);
                }
            } else if vc.var_type == "MNV" && !vc.alt_allele.is_empty() {
                // For MNVs, check MAX across ALL mutated constituent SNV positions in normal pileup!
                for (off, (&rb, &ab)) in vc
                    .ref_allele
                    .as_bytes()
                    .iter()
                    .zip(vc.alt_allele.as_bytes())
                    .enumerate()
                {
                    if rb != ab {
                        let a2b = base_to_2bit(ab);
                        if a2b < 4 {
                            let c = normal
                                .alt_obs
                                .get(&pack_alt_key(vc.chrom_id, vc.pos + off as u32, a2b))
                                .map(|o| o.total())
                                .unwrap_or(0);
                            hint_alt = hint_alt.max(c);
                        }
                    }
                }
            }
            (exact_assembled.max(hint_alt), exact_assembled)
        };
        let normal_dp_eff = normal_dp.max(normal_alt);
        let normal_ref = normal_dp_eff.saturating_sub(normal_alt);
        let normal_vaf = if normal_dp_eff > 0 {
            normal_alt as f64 / normal_dp_eff as f64
        } else {
            0.0
        };

        // Use calibrated somatic Phred QUAL (including repeat-stutter calibration for homopolymer/STR indels)
        let tlod = vc.qual / 10.0;
        let eps = 0.002f64;
        let ll_n_00 = (normal_ref as f64) * (1.0 - eps).ln() + (normal_alt as f64) * (eps / 3.0).ln();
        let ll_n_01 = (normal_dp_eff as f64) * (0.5 - eps / 3.0).ln();
        let nlod = (ll_n_00 - ll_n_01) / std::f64::consts::LN_10;

        let tumor_non_this = vc.dp.saturating_sub(vc.alt_cnt);
        let fisher_p = fisher_exact_two_sided(vc.alt_cnt, tumor_non_this, normal_alt, normal_ref);

        let is_hotspot = vc.hotspot_label != ".";
        let is_indel_like = vc.var_type == "INS" || vc.var_type == "DEL" || vc.var_type == "DELINS";
        let indel_len = vc.ref_allele.len().abs_diff(vc.alt_allele.len());
        // Indels >=22 bp approach/exceed Gotoh KS_BAND=24 and align via soft-clipping, which
        // reduces linear `as1/max_possible` MAPQ even at unique (`as2==0`) loci.
        let is_large_indel = is_indel_like && indel_len >= 22;
        let is_1bp_indel = is_indel_like && indel_len == 1;
        // Rate- and depth-aware matched-normal indel evidence gate:
        // - Always veto if the matched normal Pair-HMM-assembled the exact indel allele, OR has
        //   >=2 normal indel reads (unless rescued by high-VAF deep-WES index-hopping below), OR
        //   has elevated normal VAF (>1.5%) / shallow normal depth (<80x with tumor VAF < 0.35).
        // - On deep normals (>=80x), tolerate 1 stray ±8 bp CIGAR hint read (<=1.5% normal VAF)
        //   when the tumor has strong Pair-HMM indel support (alt >= 5, TLOD >= 8.0, >=5x VAF
        //   enrichment, Fisher p <= 0.025) instead of blindly vetoing genuine somatic indels!
        let deep_stray_hint_ok = normal_dp_eff >= 80
            && normal_alt == 1
            && normal_exact_assembled == 0
            && normal_vaf <= 0.015
            && vc.alt_cnt >= 5
            && tlod >= 8.0
            && vc.vaf >= 5.0 * normal_vaf
            && fisher_p <= 0.025;
        let is_paired_lib = tumor.qc.concordant_pairs > 0;
        let large_indel_orient_artifact = is_large_indel
            && !is_hotspot
            && vc.alt_cnt >= 5
            && if is_paired_lib {
                vc.alt_f1r2.min(vc.alt_f2r1) == 0
                    || (vc.alt_f1r2 + vc.alt_f2r1).saturating_mul(2) < vc.alt_cnt
            } else {
                vc.alt_fwd.min(vc.alt_rev) == 0
            };
        let low_somatic_ev = tlod < cfg.min_tlod
            || (normal_alt > 0 && !deep_stray_hint_ok && fisher_p > cfg.max_fisher_p)
            || (!is_hotspot
                && !is_large_indel
                && vc.mean_mapq < 48.0
                && (tlod < 10.0 || is_indel_like))
            || (!is_hotspot
                && is_large_indel
                && (vc.mean_mapq < 30.0
                    || (vc.mean_mapq < 38.0 && tlod < 10.0)
                    || large_indel_orient_artifact))
            || (!is_hotspot && is_1bp_indel && vc.mean_mapq < 50.0 && (vc.vaf < 0.15 || tlod < 25.0))
            || (!is_hotspot && !is_large_indel && vc.vaf < 0.08 && vc.mean_mapq < 50.0)
            || (!is_hotspot
                && !is_indel_like
                && vc.alt_cnt <= 3
                && (tlod < 6.5 || vc.mean_mapq < 50.0))
            || (!is_hotspot
                && is_indel_like
                && (vc.alt_cnt < 3
                    || (vc.alt_cnt == 3
                        && ((tlod < 6.5
                            && !(tlod >= 6.2 && vc.vaf >= 0.20 && vc.mean_mapq >= 55.0))
                            || (!is_large_indel && vc.mean_mapq < 50.0)))
                    || tlod < cfg.min_tlod));
        let normal_indel_veto = !is_hotspot
            && is_indel_like
            && normal_alt >= 1
            && vc.vaf < 0.35
            && !deep_stray_hint_ok;
        // On deep (>=100x) patterned-flowcell WES (e.g., NovaSeq), 0.5-1.5% index hopping / TiN
        // bleeds 1-3 reads of high-VAF somatic SNVs (e.g. BRAF V600E) or clonal LOH/hom indels
        // (e.g. GRIK4 / CDKN2A) into the matched normal. Allow up to 3 normal reads when normal
        // VAF <= 1.5% and tumor/normal enrichment is overwhelming (15x for SNVs, 25x + VAF>=0.50
        // + TLOD>=30 + Fisher p<=1e-6 for clonal indels).
        let tin_index_hop = if !is_indel_like {
            normal_dp_eff >= 100
                && normal_alt <= 3
                && normal_vaf <= 0.015
                && vc.alt_cnt >= 20
                && vc.vaf >= 0.20
                && vc.vaf >= 15.0 * normal_vaf
                && tlod >= 20.0
                && nlod >= cfg.min_nlod
        } else {
            normal_dp_eff >= 100
                && normal_alt <= 3
                && normal_vaf <= 0.015
                && vc.alt_cnt >= 30
                && vc.vaf >= 0.50
                && vc.vaf >= 25.0 * normal_vaf
                && tlod >= 30.0
                && nlod >= cfg.min_nlod
                && fisher_p <= 1e-6
        };
        let max_n_alt_eff = if tin_index_hop {
            cfg.max_normal_alt.max(3)
        } else {
            cfg.max_normal_alt
        };
        let somatic_class = if !vc.is_pass() {
            SomaticClass::Filtered
        } else if normal_dp_eff < cfg.min_normal_dp {
            vc.filters.push("LOW_NORMAL_DP");
            SomaticClass::LowNormalDepth
        } else if normal_vaf >= 0.15 || (normal_alt >= 3 && nlod < 1.0) {
            vc.filters.push("GERMLINE_NORMAL");
            SomaticClass::Germline
        } else if normal_alt > max_n_alt_eff
            || normal_vaf > cfg.max_normal_vaf
            || nlod < cfg.min_nlod
            || normal_indel_veto
            || (normal_alt > 0 && vc.vaf < 5.0 * normal_vaf)
        {
            vc.filters.push("NORMAL_ARTIFACT");
            SomaticClass::NormalArtifact
        } else if low_somatic_ev {
            vc.filters.push("LOW_SOMATIC_LOD");
            SomaticClass::Filtered
        } else {
            SomaticClass::Somatic
        };

        if somatic_class == SomaticClass::Somatic {
            pass_somatic_for_tmb.push(vc.clone());
        }

        paired_calls.push(PairedVariantCall {
            base: vc,
            somatic_class,
            normal_dp: normal_dp_eff,
            normal_ref,
            normal_alt,
            normal_vaf,
            tlod,
            nlod,
            fisher_p,
        });
    }

    // 4. Control-normalized allele-specific CNV + purity/ploidy (with matched-normal confirmed het SNPs & masked-region exclusion!)
    let pon = CnvPonBaseline::from_matched_normal(idx, normal);
    let cnv = call_cnv_and_purity_full(idx, tumor, Some(normal), Some(&pon), ann, binding);

    // 5. Per-segment purity-aware acquired LOH at matched-normal-confirmed heterozygous germline SNPs
    let loh = compute_acquired_loh(idx, tumor, normal, &cnv.segments, cnv.estimated_purity);

    // 6. Paired TMB, MSI, and QC
    let tmb = compute_tmb(
        idx,
        tumor,
        Some(normal),
        &pass_somatic_for_tmb,
        cfg.variant_cfg.min_dp.max(20),
        cfg.min_normal_dp,
    );
    let msi = compute_msi(idx, &tumor.msi_counts, Some(&normal.msi_counts), 15);
    let tumor_qc = compute_capture_qc(idx, tumor, &pass_somatic_for_tmb);
    let normal_calls_for_qc = call_variants(
        idx,
        normal,
        ann,
        binding,
        None,
        &VariantCallConfig::for_mode(CallingMode::Germline),
    );
    let normal_qc = compute_capture_qc(idx, normal, &normal_calls_for_qc);
    let tumor_contam = estimate_contamination_with_normal(tumor, Some(normal), ann, binding);
    let normal_contam = estimate_contamination(normal, ann, binding);
    let tumor_sex = infer_dna_sex(idx, tumor, &tumor_pass_for_sex);
    let normal_sex = infer_dna_sex(idx, normal, &normal_calls_for_qc);

    PairedSomaticReport {
        tumor_name: tumor_name.to_owned(),
        normal_name: normal_name.to_owned(),
        kinship,
        tumor_qc,
        normal_qc,
        tumor_contam,
        normal_contam,
        tumor_sex,
        normal_sex,
        variants: paired_calls,
        cnv,
        loh,
        tmb,
        msi,
    }
}

/// DB-free same-donor swap-QC kinship from shared high-confidence coding SNVs when no `.sann` DB
/// was supplied (uses sites with `DP >= 20`, `MQ >= 45`, `BQ >= 25` in the matched normal/tumor).
fn compute_dbfree_kinship(
    idx: &MmapIndex,
    tumor_name: &str,
    tumor: &ProfileResult,
    normal_name: &str,
    normal: &ProfileResult,
) -> PairwiseKinshipRow {
    let mut cand_keys: Vec<u64> = Vec::new();
    let mut seen: rustc_hash::FxHashSet<u64> = rustc_hash::FxHashSet::default();
    for (&akey, obs) in normal.alt_obs.iter().chain(tumor.alt_obs.iter()) {
        if obs.total() < 5 || obs.mean_mapq() < 45.0 || obs.mean_bq() < 25.0 {
            continue;
        }
        if seen.insert(akey) {
            cand_keys.push(akey);
        }
    }
    cand_keys.sort_unstable();

    let mut calls_t = FxHashMap::default();
    let mut calls_n = FxHashMap::default();
    for akey in cand_keys {
        let (cid, pos, _) = unpack_alt_key(akey);
        let n_alt = normal.alt_obs.get(&akey).map(|o| o.total()).unwrap_or(0);
        let n_dp = normal.depth_at(idx, cid, pos).max(n_alt);
        let t_alt = tumor.alt_obs.get(&akey).map(|o| o.total()).unwrap_or(0);
        let t_dp = tumor.depth_at(idx, cid, pos).max(t_alt);
        if n_dp < 20 || t_dp < 20 {
            continue;
        }
        let n_af = n_alt as f64 / n_dp as f64;
        let t_af = t_alt as f64 / t_dp as f64;
        // Require at least one sample to carry a clear germline-range variant (VAF >= 0.25)
        if n_af < 0.25 && t_af < 0.25 {
            continue;
        }
        let gn = if n_af < 0.12 {
            crate::sann::CellLineGenotype::HomRef
        } else if n_af > 0.85 {
            crate::sann::CellLineGenotype::HomAlt
        } else {
            crate::sann::CellLineGenotype::Het
        };
        let gt = if t_af < 0.12 {
            crate::sann::CellLineGenotype::HomRef
        } else if t_af > 0.85 {
            crate::sann::CellLineGenotype::HomAlt
        } else {
            crate::sann::CellLineGenotype::Het
        };
        calls_n.insert(akey, (gn, n_af as f32, n_dp));
        calls_t.insert(akey, (gt, t_af as f32, t_dp));
        if calls_n.len() >= 4000 {
            break;
        }
    }
    let sv_t = SampleGenotypeVector {
        sample_name: tumor_name.to_owned(),
        assay_hint: "WES".to_owned(),
        calls: calls_t,
    };
    let sv_n = SampleGenotypeVector {
        sample_name: normal_name.to_owned(),
        assay_hint: "WES".to_owned(),
        calls: calls_n,
    };
    compare_genotype_vectors(&sv_t, &sv_n)
}

fn compute_acquired_loh(
    idx: &MmapIndex,
    tumor: &ProfileResult,
    normal: &ProfileResult,
    segments: &[CnvSegment],
    estimated_purity: f64,
) -> Vec<AcquiredLohRow> {
    // Purity-aware folded BAF shift threshold: catches focal/arm-level LOH even at 35-50% purity!
    let purity = estimated_purity.clamp(0.25, 1.0);
    let site_loh_thresh = (0.50 + 0.30 * purity).clamp(0.62, 0.80);
    let mean_loh_thresh = (0.50 + 0.28 * purity).clamp(0.61, 0.78);

    // Collect matched-normal-confirmed het SNPs with tumor folded BAF (`.sann` or DB-free fallback)
    let mut het_obs: Vec<(u32, u32, f64)> = Vec::new();
    if !normal.tracked_sites.is_empty() {
        for (&gkey, &(_, _, nc)) in &normal.tracked_sites {
            let n_dp = nc.ref_cnt + nc.alt_cnt;
            if n_dp < 15 {
                continue;
            }
            let n_af = nc.alt_cnt as f64 / n_dp as f64;
            if !(0.30..=0.70).contains(&n_af) {
                continue;
            }
            if let Some(&(_, _, tc)) = tumor.tracked_sites.get(&gkey) {
                let t_dp = tc.ref_cnt + tc.alt_cnt;
                if t_dp < 15 {
                    continue;
                }
                let t_af = tc.alt_cnt as f64 / t_dp as f64;
                let folded = t_af.max(1.0 - t_af);
                let (cid, pos) = unpack_genomic_key(gkey);
                het_obs.push((cid, pos, folded));
            }
        }
    } else {
        for (&akey, nobs) in &normal.alt_obs {
            let n_alt = nobs.total();
            if n_alt < 6 || nobs.mean_mapq() < 45.0 || nobs.mean_bq() < 25.0 {
                continue;
            }
            let (cid, pos, _) = unpack_alt_key(akey);
            let n_dp = normal.depth_at(idx, cid, pos).max(n_alt);
            if n_dp < 20 {
                continue;
            }
            let n_af = n_alt as f64 / n_dp as f64;
            if !(0.32..=0.68).contains(&n_af) {
                continue;
            }
            let t_alt = tumor.alt_obs.get(&akey).map(|o| o.total()).unwrap_or(0);
            let t_dp = tumor.depth_at(idx, cid, pos).max(t_alt);
            if t_dp < 15 {
                continue;
            }
            let t_af = t_alt as f64 / t_dp as f64;
            het_obs.push((cid, pos, t_af.max(1.0 - t_af)));
        }
    }

    // Sort het_obs by (chrom_id, pos) so float summation order is 100% invariant between live & .sprof!
    het_obs.sort_unstable_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));

    let mut rows = Vec::new();
    if !segments.is_empty() {
        for seg in segments {
            let mut n_het = 0usize;
            let mut n_loh = 0usize;
            let mut baf_sum = 0.0f64;
            for &(cid, pos, folded) in &het_obs {
                if cid == seg.chrom_id && pos >= seg.start && pos <= seg.end {
                    n_het += 1;
                    if folded >= site_loh_thresh {
                        n_loh += 1;
                    }
                    baf_sum += folded;
                }
            }
            if n_het == 0 {
                continue;
            }
            let frac = n_loh as f64 / n_het as f64;
            let mean_baf = baf_sum / n_het as f64;
            let status = if n_het >= 5 && frac >= 0.50 && mean_baf >= mean_loh_thresh {
                "Acquired_LOH"
            } else {
                "Diploid_Het"
            };
            rows.push(AcquiredLohRow {
                chrom: seg.chrom.clone(),
                start: seg.start,
                end: seg.end,
                normal_het_snps: n_het,
                loh_shifted_snps: n_loh,
                loh_frac: frac,
                mean_tumor_folded_baf: mean_baf,
                status,
            });
        }
        return rows;
    }

    // Fallback when segments are empty: aggregate per chromosome
    let mut by_chrom: FxHashMap<u32, (u32, u32, usize, usize, f64)> = FxHashMap::default();
    for (cid, pos, folded) in het_obs {
        let entry = by_chrom.entry(cid).or_insert((pos, pos, 0, 0, 0.0));
        entry.0 = entry.0.min(pos);
        entry.1 = entry.1.max(pos);
        entry.2 += 1;
        if folded >= site_loh_thresh {
            entry.3 += 1;
        }
        entry.4 += folded;
    }
    let mut cids: Vec<u32> = by_chrom.keys().copied().collect();
    cids.sort_unstable();
    for cid in cids {
        let (s, e, n_het, n_loh, baf_sum) = by_chrom[&cid];
        let frac = n_loh as f64 / n_het.max(1) as f64;
        let mean_baf = baf_sum / n_het.max(1) as f64;
        let status = if n_het >= 5 && frac >= 0.50 && mean_baf >= mean_loh_thresh {
            "Acquired_LOH"
        } else {
            "Diploid_Het"
        };
        rows.push(AcquiredLohRow {
            chrom: idx.chrom_name(cid).to_owned(),
            start: s,
            end: e,
            normal_het_snps: n_het,
            loh_shifted_snps: n_loh,
            loh_frac: frac,
            mean_tumor_folded_baf: mean_baf,
            status,
        });
    }
    rows
}

pub fn write_paired_variants_tsv_gz(path: &Path, calls: &[PairedVariantCall]) -> Result<()> {
    let f = File::create(path)?;
    let mut w = crate::io::BgzfWriter::new(BufWriter::new(f), Compression::fast());
    writeln!(
        w,
        "Chrom\tPos\tRef\tAlt\tType\tSomatic_Class\tFilter\tTumor_DP\tTumor_Ref\tTumor_Alt\tTumor_VAF\tNormal_DP\tNormal_Ref\tNormal_Alt\tNormal_VAF\tTLOD\tNLOD\tFisher_P\tF1R2\tF2R1\tMean_BQ\tMean_MAPQ\tGnomAD_AF\tHotspot\tTier\tGene\tConsequence\tHGVSc\tHGVSp\tNMD_Sensitive\tNMD_Escape"
    )?;
    for p in calls {
        let c = &p.base;
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{:.4}\t{:.2}\t{:.2}\t{:.3e}\t{}\t{}\t{:.1}\t{:.1}\t{:.6}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            c.chrom,
            c.pos,
            c.ref_allele,
            c.alt_allele,
            c.var_type,
            p.somatic_class.as_str(),
            c.filter_string(),
            c.dp,
            c.ref_cnt,
            c.alt_cnt,
            c.vaf,
            p.normal_dp,
            p.normal_ref,
            p.normal_alt,
            p.normal_vaf,
            p.tlod,
            p.nlod,
            p.fisher_p,
            c.alt_f1r2,
            c.alt_f2r1,
            c.mean_bq,
            c.mean_mapq,
            c.gnomad_af,
            c.hotspot_label,
            c.clinical_tier,
            c.orf.gene_name,
            c.orf.consequence.as_str(),
            c.orf.hgvsc,
            c.orf.hgvsp,
            c.orf.is_nmd_sensitive,
            c.orf.nmd_escape.as_str(),
        )?;
    }
    w.finish()?;
    Ok(())
}

pub fn write_paired_variants_vcf_gz(
    path: &Path,
    idx: &MmapIndex,
    tumor_name: &str,
    normal_name: &str,
    calls: &[PairedVariantCall],
) -> Result<()> {
    let f = File::create(path)?;
    let mut w = crate::io::BgzfWriter::new(BufWriter::new(f), Compression::fast());
    writeln!(w, "##fileformat=VCFv4.2")?;
    writeln!(w, "##source=spurfowl-somatic-v{}", env!("CARGO_PKG_VERSION"))?;
    for c in idx.chroms() {
        writeln!(w, "##contig=<ID={},length={}>", idx.str_of(c.name), c.length)?;
    }
    write_vcf_filter_headers(&mut w)?;
    writeln!(w, "##INFO=<ID=SCLASS,Number=1,Type=String,Description=\"Somatic classification\">")?;
    writeln!(w, "##INFO=<ID=TLOD,Number=1,Type=Float,Description=\"Tumor log10 odds\">")?;
    writeln!(w, "##INFO=<ID=NLOD,Number=1,Type=Float,Description=\"Normal log10 odds\">")?;
    writeln!(w, "##INFO=<ID=GENE,Number=1,Type=String,Description=\"Canonical gene symbol\">")?;
    writeln!(w, "##INFO=<ID=CSQ,Number=1,Type=String,Description=\"Coding consequence\">")?;
    writeln!(w, "##INFO=<ID=HGVSP,Number=1,Type=String,Description=\"Protein p. HGVS\">")?;
    writeln!(w, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">")?;
    writeln!(w, "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths (REF,ALT)\">")?;
    writeln!(w, "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Total depth\">")?;
    writeln!(w, "##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Allele fraction\">")?;
    writeln!(w, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{tumor_name}\t{normal_name}")?;

    for p in calls {
        let c = &p.base;
        let ngt = if p.normal_dp == 0 {
            "./."
        } else if p.normal_vaf >= 0.85 {
            "1/1"
        } else if p.normal_vaf >= 0.15 {
            "0/1"
        } else {
            "0/0"
        };
        writeln!(
            w,
            "{}\t{}\t.\t{}\t{}\t{:.1}\t{}\tSCLASS={};TLOD={:.2};NLOD={:.2};GENE={};CSQ={};HGVSP={}\tGT:AD:DP:AF\t{}:{},{}:{}:{:.4}\t{}:{},{}:{}:{:.4}",
            c.chrom,
            c.pos,
            c.ref_allele,
            c.alt_allele,
            c.qual,
            c.filter_string(),
            p.somatic_class.as_str(),
            p.tlod,
            p.nlod,
            vcf_escape_info(&c.orf.gene_name),
            c.orf.consequence.as_str(),
            vcf_escape_info(&c.orf.hgvsp),
            c.genotype,
            c.ref_cnt,
            c.alt_cnt,
            c.dp,
            c.vaf,
            ngt,
            p.normal_ref,
            p.normal_alt,
            p.normal_dp,
            p.normal_vaf
        )?;
    }
    w.finish()?;
    Ok(())
}

pub fn write_acquired_loh_tsv(path: &Path, rows: &[AcquiredLohRow]) -> Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "Chrom\tStart\tEnd\tNormal_Het_SNPs\tLOH_Shifted_SNPs\tLOH_Frac\tMean_Tumor_Folded_BAF\tStatus"
    )?;
    for r in rows {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{}",
            r.chrom, r.start, r.end, r.normal_het_snps, r.loh_shifted_snps, r.loh_frac, r.mean_tumor_folded_baf, r.status
        )?;
    }
    w.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::{build_index_from_memory, IndexBuildConfig, TargetIntervalInput};
    use crate::microbial::MicrobialAccum;
    use crate::pileup::{BgTileCounts, CompactAltObs, ProfileResult, StreamQcStats};

    fn make_minimal_profile(idx: &MmapIndex, dp: u32, pos: u32, alt_b: u8, alt_cnt: u32) -> ProfileResult {
        let total_bp = idx.header().total_padded_bp as usize;
        let target_depth = vec![dp as u16; total_bp];
        let mut alt_obs = FxHashMap::default();
        if alt_cnt > 0 {
            let a2b = base_to_2bit(alt_b);
            alt_obs.insert(
                pack_alt_key(0, pos, a2b),
                CompactAltObs {
                    alt_fwd: alt_cnt / 2,
                    alt_rev: alt_cnt - alt_cnt / 2,
                    alt_f1r2: alt_cnt / 2,
                    alt_f2r1: alt_cnt - alt_cnt / 2,
                    bq_sum: alt_cnt * 37,
                    mapq_sum: alt_cnt * 60,
                    near_end_cnt: 0,
                    clipped_cnt: 0,
                },
            );
        }
        let mut bg_tile_offsets = Vec::with_capacity(idx.targets().len());
        let mut total_tiles = 0usize;
        for t in idx.targets() {
            bg_tile_offsets.push(total_tiles);
            total_tiles += (t.seq_len as usize).div_ceil(50);
        }
        let mut qc = StreamQcStats::default();
        qc.insert_hist.resize(1201, 0);
        ProfileResult {
            target_depth,
            depth_overflow: FxHashMap::default(),
            alt_obs,
            bg_tiles: vec![
                BgTileCounts {
                    fwd: dp / 2,
                    rev: dp / 2,
                    f1r2: dp / 2,
                    f2r1: dp / 2,
                };
                total_tiles
            ],
            bg_tile_offsets,
            target_read_counts: vec![dp as u64; idx.targets().len()],
            target_base_counts: vec![(dp as u64) * 200; idx.targets().len()],
            assembled_variants: Vec::new(),
            active_haplotypes: Vec::new(),
            indel_hints: FxHashMap::default(),
            tracked_sites: FxHashMap::default(),
            builtin_fp_counts: Vec::new(),
            msi_counts: Vec::new(),
            microbial_accum: MicrobialAccum::new(0),
            qc,
        }
    }

    #[test]
    fn test_deep_wes_tin_index_hopping_rescues_driver_snv_but_rejects_shallow_normal_artifact() {
        let dir = tempfile::tempdir().unwrap();
        let mut chr1 = vec![b'A'; 1000];
        for (i, b) in chr1.iter_mut().enumerate() {
            *b = b"ACGT"[i % 4];
        }
        let pos = 500u32; // 1-based, ref base is chr1[499] = 'T'
        let alt_b = b'G';
        let sidx = dir.path().join("tin.sidx");
        build_index_from_memory(
            &[("chr1".into(), chr1)],
            &[TargetIntervalInput {
                chrom: "chr1".into(),
                start_1based: 400,
                end_1based: 600,
                gene_name: "BRAF".into(),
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
        let cfg = PairedSomaticConfig::default();

        // 1. Deep 210x normal with 2 index-hopped reads (0.95%) vs 200/320 (62.5%) tumor -> PASS Somatic!
        let tum = make_minimal_profile(&idx, 320, pos, alt_b, 200);
        let nrm_deep = make_minimal_profile(&idx, 210, pos, alt_b, 2);
        let res_deep = run_paired_somatic(&idx, "T", &tum, "N", &nrm_deep, None, None, None, &cfg);
        let call_deep = res_deep.variants.iter().find(|v| v.base.pos == pos).unwrap();
        assert_eq!(call_deep.somatic_class, SomaticClass::Somatic);

        // 2. Shallow 40x normal with 2 alt reads (5.0%) -> still rejected as NormalArtifact!
        let nrm_shallow = make_minimal_profile(&idx, 40, pos, alt_b, 2);
        let res_shallow =
            run_paired_somatic(&idx, "T", &tum, "N", &nrm_shallow, None, None, None, &cfg);
        let call_shallow = res_shallow.variants.iter().find(|v| v.base.pos == pos).unwrap();
        assert_eq!(call_shallow.somatic_class, SomaticClass::NormalArtifact);

        // 3. Clonal high-VAF somatic indel (190/195 = 97.4%) vs 245x normal with 3 index-hopped reads
        //    (1.22% VAF) -> rescued as Somatic; low-VAF (20/195 = 10.3%) indel with 3 normal reads -> rejected!
        let make_indel_profile = |dp: u32, alt: u32| {
            let mut p = make_minimal_profile(&idx, dp, pos, alt_b, 0);
            if alt > 0 {
                p.assembled_variants.push(crate::active_region::AssembledVariant {
                    chrom_id: 0,
                    target_id: 0,
                    pos: 499,
                    ref_allele: b"GT".to_vec(),
                    alt_allele: b"G".to_vec(),
                    alt_count: alt,
                    ref_count_local: dp.saturating_sub(alt),
                    alt_fwd: alt / 2,
                    alt_rev: alt - alt / 2,
                    alt_f1r2: alt / 2,
                    alt_f2r1: alt - alt / 2,
                    bq_sum: (alt as u64) * 35,
                    mapq_sum: (alt as u64) * 58,
                    haplotype_lod: (alt as f64) * 4.0,
                    is_itd: false,
                    diploid_gt_code: 0,
                    diploid_gq: 0,
                    diploid_qual: 0.0,
                });
            }
            p
        };
        let tum_clonal_del = make_indel_profile(195, 190);
        let nrm_hop_del = make_indel_profile(245, 3);
        let res_del_clonal = run_paired_somatic(
            &idx,
            "T",
            &tum_clonal_del,
            "N",
            &nrm_hop_del,
            None,
            None,
            None,
            &cfg,
        );
        let del_clonal = res_del_clonal.variants.iter().find(|v| v.base.var_type == "DEL").unwrap();
        assert_eq!(del_clonal.somatic_class, SomaticClass::Somatic);

        let tum_lowvaf_del = make_indel_profile(195, 20);
        let res_del_low = run_paired_somatic(
            &idx,
            "T",
            &tum_lowvaf_del,
            "N",
            &nrm_hop_del,
            None,
            None,
            None,
            &cfg,
        );
        let del_low = res_del_low.variants.iter().find(|v| v.base.var_type == "DEL").unwrap();
        assert_eq!(del_low.somatic_class, SomaticClass::NormalArtifact);
    }
}
