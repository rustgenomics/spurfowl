//! DNA-specific statistical variant calling for Germline, Tumor-Only Somatic, and Paired
//! Tumor-Normal modes, emitting VCF 4.2 (`.vcf.gz`) and annotated TSV (`.variants.tsv.gz`).
//!
//! Phase 2 DNA statistical upgrades:
//! - Real 50-bp tile local REF strand & orientation baselines (`profile.bg_tile_at`) — replaces
//!   fabricated `ref_cnt / 2` so asymmetric WES bait shoulders never trigger false `STRAND_BIAS`
//!   or germline `ORIENTATION_BIAS_FFPE` calls.
//! - Multi-allelic `ref_cnt` exact subtraction (`dp - sum_all_alts_at_pos`).
//! - Overdispersion-dampened germline diploid likelihoods + error floor (`eps >= 0.005`) preventing
//!   low-VAF artifacts at high depth from calling `0/1` with `GQ = 99`.
//! - Proper somatic `PL` (`[pl_00, pl_01, pl_11]`), VCF 4.2 INFO escaping, and filtered-MNV guard
//!   (rejected MNVs never suppress valid constituent SNVs).

use crate::active_region::AssembledVariant;
use crate::error::Result;
use crate::index::MmapIndex;
use crate::orf::{CodingConsequence, NmdEscape, OrfAnnotator, VariantOrfAnnotation};
use crate::pileup::{pack_alt_key, unpack_alt_key, BgTileCounts, ProfileResult};
use crate::seq::{base_to_2bit, decode_base_2bit};
use crate::sann::{
    MmapAnn, SannBinding, HOTSPOT_FLAG_CANCER_HOTSPOT, HOTSPOT_FLAG_CLINVAR_PATH,
    HOTSPOT_FLAG_TSG_NMD_RESCUE,
};
use flate2::Compression;
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// DNA variant calling mode.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum CallingMode {
    Germline,
    TumorOnly,
    PairedSomatic,
}

impl CallingMode {
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "germline" | "germ" => Some(Self::Germline),
            "somatic" | "tumor-only" | "tumor_only" | "tumor" => Some(Self::TumorOnly),
            "paired" | "paired-somatic" | "paired_somatic" => Some(Self::PairedSomatic),
            _ => None,
        }
    }

    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Germline => "Germline",
            Self::TumorOnly => "TumorOnly",
            Self::PairedSomatic => "PairedSomatic",
        }
    }
}

/// Configuration for DNA variant calling & filtering.
#[derive(Clone, Debug)]
pub struct VariantCallConfig {
    pub mode: CallingMode,
    pub min_dp: u32,
    pub min_alt: u32,
    pub min_vaf: f64,
    pub min_bq: f64,
    pub min_mapq: f64,
    pub min_qual: f64,
    pub max_somatic_gnomad_af: f64,
    pub orient_bias_p: f64,
    pub strand_bias_p: f64,
    pub max_near_end_frac: f64,
    pub max_clip_frac: f64,
}

impl VariantCallConfig {
    /// Single source of truth for mode-specific calling defaults (`germline`, `tumor-only`, `paired`).
    pub fn for_mode(mode: CallingMode) -> Self {
        match mode {
            CallingMode::Germline => Self {
                mode,
                min_dp: 5,
                min_alt: 2,
                min_vaf: 0.15,
                min_bq: 20.0,
                min_mapq: 38.0,
                ..Self::default()
            },
            CallingMode::TumorOnly | CallingMode::PairedSomatic => Self {
                mode,
                ..Self::default()
            },
        }
    }
}

impl Default for VariantCallConfig {
    fn default() -> Self {
        Self {
            mode: CallingMode::Germline,
            min_dp: 10,
            min_alt: 3,
            min_vaf: 0.03,
            min_bq: 20.0,
            min_mapq: 35.0,
            min_qual: 20.0,
            max_somatic_gnomad_af: 0.001,
            orient_bias_p: 0.01,
            strand_bias_p: 0.005,
            max_near_end_frac: 0.85,
            max_clip_frac: 0.75,
        }
    }
}

/// One called & annotated DNA variant record.
#[derive(Clone, Debug)]
pub struct VariantCall {
    pub chrom_id: u32,
    pub chrom: String,
    pub pos: u32,
    pub ref_allele: String,
    pub alt_allele: String,
    pub var_type: &'static str,
    pub filters: Vec<&'static str>,
    pub mode: CallingMode,
    pub genotype: &'static str,
    pub gq: u32,
    pub pl: [u32; 3],
    pub qual: f64,
    pub dp: u32,
    pub ref_cnt: u32,
    pub alt_cnt: u32,
    pub vaf: f64,
    pub alt_fwd: u32,
    pub alt_rev: u32,
    pub alt_f1r2: u32,
    pub alt_f2r1: u32,
    pub mean_bq: f64,
    pub mean_mapq: f64,
    pub orient_p: f64,
    pub strand_p: f64,
    pub gnomad_af: f64,
    pub hotspot_label: String,
    pub clinical_tier: &'static str,
    pub orf: VariantOrfAnnotation,
}

impl VariantCall {
    #[inline]
    pub fn is_pass(&self) -> bool {
        self.filters.is_empty()
    }

    pub fn filter_string(&self) -> String {
        if self.filters.is_empty() {
            "PASS".to_owned()
        } else {
            self.filters.join(";")
        }
    }
}

/// Natural log of binomial coefficient `ln C(n, k)`.
#[inline]
pub fn ln_binom(n: u32, k: u32) -> f64 {
    genomics_core::stats::ln_choose(n, k)
}

/// Exact two-sided binomial test p-value for `k` successes out of `n` trials under `p = 0.5`.
pub fn binom_two_sided_p_half(k: u32, n: u32) -> f64 {
    if n == 0 {
        return 1.0;
    }
    let lo = k.min(n - k);
    let ln_half_n = -(n as f64) * std::f64::consts::LN_2;
    let mut tail = 0.0f64;
    for i in 0..=lo {
        tail += (ln_binom(n, i) + ln_half_n).exp();
    }
    (2.0 * tail).min(1.0)
}

/// Exact two-sided Fisher's exact test p-value for 2x2 table `[[a, b], [c, d]]`.
#[inline]
pub fn fisher_exact_two_sided(a: u32, b: u32, c: u32, d: u32) -> f64 {
    genomics_core::stats::fisher_exact_2x2(a, b, c, d)
}

/// Overdispersion-dampened diploid genotype likelihoods `LL(0/0), LL(0/1), LL(1/1)`, Phred `PL`,
/// `GQ`, `QUAL`, and best `GT` with alignment/mapping error floor `eps >= 0.005`.
pub fn compute_diploid_gt(
    ref_cnt: u32,
    alt_cnt: u32,
    mean_bq: f64,
    prior_af: f64,
) -> (&'static str, u32, [u32; 3], f64) {
    let eps_bq = 10f64.powf(-(mean_bq.clamp(10.0, 40.0)) / 10.0);
    // Floor at 0.005 to absorb mapping/PCR error so low-VAF noise at 200x doesn't hit GQ=99
    let eps = eps_bq.clamp(0.005, 0.10);
    let dp = ref_cnt + alt_cnt;
    // Beta-Binomial effective sample-size dampening (`rho ~ 0.015`)
    let scale = if dp > 0 {
        1.0 / (1.0 + 0.015 * (dp as f64 - 1.0).max(0.0))
    } else {
        1.0
    };
    let r = (ref_cnt as f64) * scale;
    let a = (alt_cnt as f64) * scale;

    let ll_00 = r * (1.0 - eps).ln() + a * (eps / 3.0).ln();
    let ll_01 = (r + a) * (0.5 - eps / 3.0).ln();
    let ll_11 = a * (1.0 - eps).ln() + r * (eps / 3.0).ln();

    let theta = 2e-3f64;
    let (p00, p01, p11) = if prior_af > 0.0 {
        let p = prior_af.clamp(1e-4, 0.999);
        let q = 1.0 - p;
        // Blend HWE with the coalescent floor so rare known gnomAD variants never receive a
        // *lower* prior than novel variants (theta) and rare homozygotes are not crushed.
        let hwe_01 = (2.0 * p * q).max(theta);
        let hwe_11 = (p * p).max(0.5 * theta).max(0.25 * hwe_01);
        let hwe_00 = (q * q).max(1e-6);
        let s = hwe_00 + hwe_01 + hwe_11;
        (hwe_00 / s, hwe_01 / s, hwe_11 / s)
    } else {
        // Standard GATK/Samtools diploid coalescent prior: P(0/1)=theta, P(1/1)=0.5*theta
        // (2:1 = 3.01 Phred 0/1:1/1 ratio instead of 2000:1 = 33.0 Phred HWE bias!).
        (1.0 - 1.5 * theta, theta, 0.5 * theta)
    };
    let lp_00 = p00.ln();
    let lp_01 = p01.ln();
    let lp_11 = p11.ln();

    let post = [ll_00 + lp_00, ll_01 + lp_01, ll_11 + lp_11];
    let lls = [ll_00, ll_01, ll_11];
    let max_ll = lls[0].max(lls[1]).max(lls[2]);
    let pl = [
        ((-10.0 * (lls[0] - max_ll) / std::f64::consts::LN_10)
            .round()
            .clamp(0.0, 999.0)) as u32,
        ((-10.0 * (lls[1] - max_ll) / std::f64::consts::LN_10)
            .round()
            .clamp(0.0, 999.0)) as u32,
        ((-10.0 * (lls[2] - max_ll) / std::f64::consts::LN_10)
            .round()
            .clamp(0.0, 999.0)) as u32,
    ];

    let mut order = [0usize, 1, 2];
    order.sort_by(|&i, &j| post[j].total_cmp(&post[i]));
    let best_i = order[0];
    let second_i = order[1];
    let gt = match best_i {
        0 => "0/0",
        1 => "0/1",
        _ => "1/1",
    };
    let gq = ((10.0 * (post[best_i] - post[second_i]) / std::f64::consts::LN_10)
        .round()
        .clamp(0.0, 99.0)) as u32;
    let max_nonref = ll_01.max(ll_11);
    let qual = (10.0 * (max_nonref - ll_00).max(0.0) / std::f64::consts::LN_10).min(999.0);
    (gt, gq, pl, qual)
}

/// Compute calibrated somatic Phred QUAL (overdispersion-dampened LLR vs. sequencing error floor).
pub fn compute_somatic_qual(ref_cnt: u32, alt_cnt: u32, mean_bq: f64) -> f64 {
    compute_somatic_qual_with_eps(ref_cnt, alt_cnt, mean_bq, 0.002)
}

/// Compute calibrated somatic Phred QUAL with configurable sequencing error floor `min_eps`.
pub(crate) fn compute_somatic_qual_with_eps(
    ref_cnt: u32,
    alt_cnt: u32,
    mean_bq: f64,
    min_eps: f64,
) -> f64 {
    let dp = ref_cnt + alt_cnt;
    if dp == 0 || alt_cnt == 0 {
        return 0.0;
    }
    let eps = 10f64
        .powf(-(mean_bq.clamp(10.0, 40.0)) / 10.0)
        .clamp(min_eps, 0.10);
    let raw_vaf = alt_cnt as f64 / dp as f64;
    let p_err = eps / 3.0;
    if raw_vaf <= p_err {
        return 0.0;
    }
    let scale = 1.0 / (1.0 + 0.0025 * (dp as f64 - 1.0).max(0.0));
    let r = (ref_cnt as f64) * scale;
    let a = (alt_cnt as f64) * scale;
    let p_alt = (raw_vaf * (1.0 - eps) + (1.0 - raw_vaf) * p_err).clamp(1e-6, 1.0 - 1e-6);
    let ll_err = r * (1.0 - eps).ln() + a * p_err.ln();
    let ll_alt = r * (1.0 - p_alt).ln() + a * p_alt.ln();
    (10.0 * (ll_alt - ll_err).max(0.0) / std::f64::consts::LN_10).min(999.0)
}

/// Compute somatic-consistent `[PL(0/0), PL(0/1), PL(1/1)]` matching somatic `GT`, `GQ`, and `QUAL`.
fn compute_somatic_pl(ref_cnt: u32, alt_cnt: u32, mean_bq: f64, som_qual: f64, gt: &str) -> [u32; 3] {
    let q_phred = som_qual.round().clamp(0.0, 999.0) as u32;
    let (_, _, pl_dip, _) = compute_diploid_gt(ref_cnt, alt_cnt, mean_bq, 0.01);
    if gt == "1/1" {
        [q_phred.max(pl_dip[0]), pl_dip[1].max(1), 0]
    } else {
        // Somatic 0/1 (any subclonal VAF): 0/1 is the MLE (`PL = 0`), 0/0 penalized by `som_qual`.
        let pl_11 = pl_dip[2].saturating_sub(pl_dip[1]).max(if ref_cnt > 0 { 1 } else { 0 });
        [q_phred, 0, pl_11.min(999)]
    }
}

/// Compute local REF `(ref_fwd, ref_rev)` scaled to `ref_cnt` from 50-bp tile background `bg`.
#[inline]
pub fn estimate_local_ref_strand(bg: BgTileCounts, ref_cnt: u32, alt_fwd: u32, alt_rev: u32) -> (u32, u32) {
    let bg_fwd = bg.fwd.saturating_sub(alt_fwd);
    let bg_rev = bg.rev.saturating_sub(alt_rev);
    let bg_tot = bg_fwd + bg_rev;
    if bg_tot >= 10 {
        let rf = ((ref_cnt as f64) * (bg_fwd as f64 / bg_tot as f64)).round() as u32;
        (rf.min(ref_cnt), ref_cnt.saturating_sub(rf.min(ref_cnt)))
    } else if bg.fwd + bg.rev >= 10 {
        // Protect homozygous `1/1` variants on skewed bait shoulders where `bg - alt ≈ 0`!
        let tot = (bg.fwd + bg.rev) as f64;
        let rf = ((ref_cnt as f64) * (bg.fwd as f64 / tot)).round() as u32;
        (rf.min(ref_cnt), ref_cnt.saturating_sub(rf.min(ref_cnt)))
    } else {
        let half = ref_cnt / 2;
        (half, ref_cnt - half)
    }
}

/// Check FFPE (`C>T`/`G>A`) and 8-oxoG (`G>T`/`C>A`) read-orientation bias against the local
/// 50-bp tile REF `(f1r2, f2r1)` baseline (protects high-VAF germline variants on asymmetric baits!).
#[allow(clippy::too_many_arguments)]
pub fn check_orientation_bias_with_bg(
    ref_b: u8,
    alt_b: u8,
    f1r2: u32,
    f2r1: u32,
    bg: BgTileCounts,
    mode: CallingMode,
    vaf: f64,
    p_thresh: f64,
) -> (f64, Option<&'static str>) {
    let tot = f1r2 + f2r1;
    if tot < 4 {
        return (1.0, None);
    }
    // Protect real heterozygous/homozygous germline variants at VAF >= 0.35
    if mode == CallingMode::Germline && vaf >= 0.35 {
        return (1.0, None);
    }
    let bg_f1 = bg.f1r2.saturating_sub(f1r2);
    let bg_f2 = bg.f2r1.saturating_sub(f2r1);
    let bg_tot = bg_f1 + bg_f2;
    let (use_f1, use_tot) = if bg_tot >= 10 {
        (bg_f1, bg_tot)
    } else if bg.f1r2 + bg.f2r1 >= 10 {
        (bg.f1r2, bg.f1r2 + bg.f2r1)
    } else {
        (0, 0)
    };
    let p = if use_tot >= 10 {
        // Scale local REF orientation counts to a well-calibrated 2x2 table (capped at 100 to avoid overpowering)
        let cap = use_tot.min(100);
        let r1 = ((cap as f64) * (use_f1 as f64 / use_tot as f64)).round() as u32;
        let r2 = cap.saturating_sub(r1);
        fisher_exact_two_sided(f1r2, f2r1, r1, r2)
    } else {
        binom_two_sided_p_half(f1r2, tot)
    };

    let min_side = f1r2.min(f2r1) as f64;
    let frac_min = min_side / tot as f64;

    if p < p_thresh && frac_min < 0.10 {
        match (ref_b, alt_b) {
            (b'C', b'T') | (b'G', b'A') => return (p, Some("ORIENTATION_BIAS_FFPE")),
            (b'G', b'T') | (b'C', b'A') => return (p, Some("ORIENTATION_BIAS_OXOG")),
            _ => {
                if p < p_thresh * 0.2 && min_side == 0.0 && tot >= 6 {
                    return (p, Some("ORIENTATION_BIAS"));
                }
            }
        }
    }
    (p, None)
}

/// Escape VCF 4.2 INFO string values (`;`, `=`, `,`, whitespace).
pub fn vcf_escape_info(s: &str) -> String {
    if !s.bytes().any(|b| matches!(b, b';' | b'=' | b',' | b' ' | b'\t' | b'\r' | b'\n')) {
        return s.to_owned();
    }
    let mut out = String::with_capacity(s.len() + 4);
    for ch in s.chars() {
        match ch {
            ';' => out.push_str("%3B"),
            '=' => out.push_str("%3D"),
            ',' => out.push_str("%2C"),
            ' ' | '\t' | '\r' | '\n' => out.push('_'),
            _ => out.push(ch),
        }
    }
    out
}

/// Call, filter, and annotate all DNA variants (pileup SNVs + active-region assembled indels/MNVs/ITDs).
pub fn call_variants(
    idx: &MmapIndex,
    profile: &ProfileResult,
    ann: Option<&MmapAnn>,
    binding: Option<&SannBinding>,
    orf: Option<&OrfAnnotator>,
    cfg: &VariantCallConfig,
) -> Vec<VariantCall> {
    let mut calls: Vec<VariantCall> = Vec::new();
    // Keyed by `(chrom_id, pos, alt_2b)` so trans-haplotype SNVs and unchanged middle bases of gapped MNVs are NEVER suppressed!
    let mut mnv_covered_alleles: FxHashSet<(u32, u32, u8)> = FxHashSet::default();
    let eff_min_vaf = if cfg.mode == CallingMode::Germline {
        cfg.min_vaf.max(0.15)
    } else {
        cfg.min_vaf
    };

    // Collect germline MNV constituent SNPs AND active-region Pair-HMM phased/clustered SNVs
    // into a lookup map so Loop 2 emits standard biallelic SNVs with zero duplicate VCF records.
    let mut assembled_mnv_snvs: FxHashMap<(u32, u32, u8), &AssembledVariant> = FxHashMap::default();
    // Pre-sum total assembled non-SNV ALT counts per `(chrom_id, pos)` for accurate multi-allelic `ref_cnt`.
    let mut total_assembled_at_pos: FxHashMap<(u32, u32), u32> = FxHashMap::default();
    for av in &profile.assembled_variants {
        if av.ref_allele.contains(&b'N') || av.alt_allele.contains(&b'N') {
            continue;
        }
        if av.ref_allele.len() == 1 && av.alt_allele.len() == 1 {
            let a2b = base_to_2bit(av.alt_allele[0]);
            if a2b < 4 && av.ref_allele[0] != av.alt_allele[0] {
                assembled_mnv_snvs
                    .entry((av.chrom_id, av.pos, a2b))
                    .and_modify(|prev| {
                        if av.alt_count > prev.alt_count {
                            *prev = av;
                        }
                    })
                    .or_insert(av);
            }
            continue;
        }
        let is_mnv = av.ref_allele.len() == av.alt_allele.len() && av.ref_allele.len() > 1;
        if is_mnv && cfg.mode == CallingMode::Germline {
            for (off, (&rb, &ab)) in av.ref_allele.iter().zip(&av.alt_allele).enumerate() {
                if rb != ab {
                    let a2b = base_to_2bit(ab);
                    if a2b < 4 {
                        assembled_mnv_snvs
                            .entry((av.chrom_id, av.pos + off as u32, a2b))
                            .and_modify(|prev| {
                                if av.alt_count > prev.alt_count {
                                    *prev = av;
                                }
                            })
                            .or_insert(av);
                    }
                }
            }
            continue;
        }
        *total_assembled_at_pos.entry((av.chrom_id, av.pos)).or_insert(0) += av.alt_count;
    }

    // Track passing Pair-HMM indels per chromosome to suppress un-confirmed linear-alignment
    // mismatch SNV artifacts inside each indel's realignment zone.
    let mut passing_indels_by_chrom: FxHashMap<u32, Vec<(u32, u32)>> = FxHashMap::default();

    // 1. Active-region assembled variants (indels, MNVs, complex delins, ITDs)
    for av in &profile.assembled_variants {
        if av.ref_allele.len() == 1 && av.alt_allele.len() == 1 {
            continue;
        }
        if av.ref_allele.contains(&b'N') || av.alt_allele.contains(&b'N') {
            continue;
        }
        let is_mnv = av.ref_allele.len() == av.alt_allele.len() && av.ref_allele.len() > 1;
        // In germline mode, emit phased adjacent SNPs as standard biallelic SNVs (matching
        // GIAB/GATK/DeepVariant representation) while keeping somatic MNVs (e.g. BRAF V600K) intact.
        if is_mnv && cfg.mode == CallingMode::Germline {
            continue;
        }

        let dp_dense = profile.depth_at(idx, av.chrom_id, av.pos);
        let tot_av_pos = total_assembled_at_pos
            .get(&(av.chrom_id, av.pos))
            .copied()
            .unwrap_or(av.alt_count);
        let hap_dp = tot_av_pos + av.ref_count_local;
        // Use unbiased full-pileup depth `dp_dense.max(hap_dp)` for VAF & artifact filters so
        // late-triggered active tiles cannot inflate VAF on low-VAF homopolymer stutter artifacts.
        let dp = dp_dense.max(hap_dp);
        let ref_cnt = dp.saturating_sub(tot_av_pos);
        if dp < cfg.min_dp || av.alt_count < cfg.min_alt {
            continue;
        }
        let vaf = av.alt_count as f64 / dp.max(1) as f64;
        if vaf < eff_min_vaf {
            continue;
        }
        // For diploid 1/1 vs 0/1 genotyping ONLY: when Pair-HMM confirms almost zero spanning REF
        // fragments AND full-pileup VAF is genuinely homozygous (`vaf >= 0.75` and
        // `tot_av_pos >= 75%` of `dp_dense`), use Pair-HMM fragment counts to eliminate
        // PE-overlap HOM->HET bias without mis-genotyping late-triggered het indels as 1/1!
        let gt_non_this = if av.ref_count_local <= 2
            && vaf >= 0.75
            && tot_av_pos.saturating_mul(4) >= dp_dense.saturating_mul(3)
        {
            let eff_hap_dp = hap_dp.max(dp_dense.div_ceil(2));
            eff_hap_dp.saturating_sub(av.alt_count)
        } else {
            dp.saturating_sub(av.alt_count)
        };
        let mean_bq = if av.alt_count > 0 {
            av.bq_sum as f64 / av.alt_count as f64
        } else {
            25.0
        };
        let mean_mapq = if av.alt_count > 0 {
            av.mapq_sum as f64 / av.alt_count as f64
        } else {
            60.0
        };

        let var_type = if av.is_itd {
            "ITD"
        } else if is_mnv {
            "MNV"
        } else if av.ref_allele.len() > 1 && av.alt_allele.len() > 1 {
            "DELINS"
        } else if av.ref_allele.len() > av.alt_allele.len() {
            "DEL"
        } else {
            "INS"
        };

        let (gnomad_af, hotspot_label, hotspot_flags, in_pon, is_masked) =
            lookup_annotations(ann, binding, av.chrom_id, av.pos, &av.ref_allele, &av.alt_allele);

        let orf_ann = orf
            .map(|o| o.annotate(av.chrom_id, av.pos, &av.ref_allele, &av.alt_allele))
            .unwrap_or_default();

        let non_this_cnt = dp.saturating_sub(av.alt_count);
        let (gt, gq, pl, mut qual) = match cfg.mode {
            CallingMode::Germline => {
                let (mut g, mut gq_v, pl_v, mut q_v) =
                    compute_diploid_gt(gt_non_this, av.alt_count, mean_bq, gnomad_af);
                // Incorporate full diploid `(h1, h2)` Pair-HMM genotype posteriors:
                // - Cleanly emit `1/2` compound-het calls at multi-allelic STR / indel loci!
                // - Confirm `1/1` when Pair-HMM rules out REF fragments.
                if av.diploid_gt_code == 3 && av.diploid_qual >= 15.0 {
                    g = "1/2";
                    gq_v = gq_v.max(av.diploid_gq as u32);
                    q_v = q_v.max(av.diploid_qual as f64);
                } else if av.diploid_gt_code == 2
                    && av.diploid_gq >= 15
                    && av.ref_count_local <= 2
                    && vaf >= 0.75
                    && g == "0/1"
                {
                    g = "1/1";
                    gq_v = gq_v.max(av.diploid_gq as u32);
                    q_v = q_v.max(av.diploid_qual as f64);
                } else if av.diploid_gt_code > 0 && g != "0/0" {
                    q_v = q_v.max(av.diploid_qual as f64);
                }
                (g, gq_v, pl_v, q_v)
            }
            CallingMode::TumorOnly | CallingMode::PairedSomatic => {
                // Calibrated somatic quality: overdispersion-dampened binomial LLR (incorporating
                // ALL non-this-allele fragments so multiallelic 1/1 sites never inflate QUAL/PL!).
                // Multi-base non-repeat indels have lower baseline sequencing error (~0.001) than 1-bp SNVs.
                let min_eps = if av.ref_allele.len().abs_diff(av.alt_allele.len()) >= 2 {
                    0.001
                } else {
                    0.002
                };
                let q = compute_somatic_qual_with_eps(non_this_cnt, av.alt_count, mean_bq, min_eps);
                let g = if vaf >= 0.85 { "1/1" } else { "0/1" };
                let pl_som = compute_somatic_pl(non_this_cnt, av.alt_count, mean_bq, q, g);
                (g, (q.round().min(99.0)) as u32, pl_som, q)
            }
        };

        if cfg.mode == CallingMode::Germline && gt == "0/0" {
            continue;
        }

        let bg = profile.bg_tile_at(idx, av.chrom_id, av.pos);
        let (orient_p, orient_filter) = if is_mnv {
            // Evaluate FFPE/8-oxoG read-orientation bias on MNVs (catches FFPE CC>TT dimers!)
            let (rb, ab) = av
                .ref_allele
                .iter()
                .zip(&av.alt_allele)
                .find(|(r, a)| r != a)
                .map(|(&r, &a)| (r, a))
                .unwrap_or((av.ref_allele[0], av.alt_allele[0]));
            check_orientation_bias_with_bg(
                rb,
                ab,
                av.alt_f1r2,
                av.alt_f2r1,
                bg,
                cfg.mode,
                vaf,
                cfg.orient_bias_p,
            )
        } else if av.alt_f1r2 + av.alt_f2r1 >= 4 {
            let (p, _) = check_orientation_bias_with_bg(
                b'A',
                b'T',
                av.alt_f1r2,
                av.alt_f2r1,
                bg,
                cfg.mode,
                vaf,
                cfg.orient_bias_p,
            );
            (p, None)
        } else {
            (1.0, None)
        };
        let strand_p = if av.alt_fwd + av.alt_rev >= 4 {
            let (rf, rr) = estimate_local_ref_strand(bg, non_this_cnt, av.alt_fwd, av.alt_rev);
            fisher_exact_two_sided(av.alt_fwd, av.alt_rev, rf, rr)
        } else {
            1.0
        };

        let mut filters: Vec<&'static str> = Vec::new();
        if qual < cfg.min_qual {
            filters.push("LOW_QUAL");
        }
        if mean_bq < cfg.min_bq
            || (cfg.mode != CallingMode::Germline && hotspot_flags == 0 && vaf < 0.08 && mean_bq < 25.0)
        {
            filters.push("LOW_BQ");
        }
        let indel_len = av.ref_allele.len().abs_diff(av.alt_allele.len());
        // Reads soft-clipped across large (>=22 bp, approaching/exceeding Gotoh KS_BAND=24)
        // indels/ITDs naturally take a linear alignment score fraction penalty in `compute_mapq`
        // even at unique (`as2==0`) loci; accept MAPQ >= 30.0 (and skip `PARALOG_MAPQ_SKEW`)
        // when Pair-HMM support is strong (`alt >= 3`, `QUAL >= 50`).
        let large_indel_mapq_ok =
            indel_len >= 22 && av.alt_count >= 3 && qual >= 50.0 && mean_mapq >= 30.0;
        if !large_indel_mapq_ok
            && (mean_mapq < cfg.min_mapq
                || (cfg.mode != CallingMode::Germline
                    && hotspot_flags == 0
                    && vaf < 0.08
                    && mean_mapq < 42.0))
        {
            filters.push("LOW_MAPQ");
        }
        if hotspot_flags == 0
            && !large_indel_mapq_ok
            && ((cfg.mode == CallingMode::Germline && mean_mapq < 48.0 && vaf < 0.35)
                || (cfg.mode != CallingMode::Germline && mean_mapq < 42.0 && vaf < 0.25))
        {
            filters.push("PARALOG_MAPQ_SKEW");
        }
        if cfg.mode == CallingMode::Germline && gt == "0/1" && hotspot_flags == 0 {
            let ab_fail = if is_mnv {
                (dp >= 15 && vaf < 0.22)
                    || (dp >= 25 && vaf < 0.26 && binom_two_sided_p_half(av.alt_count, dp) < 1e-4)
            } else {
                (dp >= 15 && vaf < 0.18) || (dp >= 25 && vaf < 0.22 && mean_mapq < 52.0)
            };
            if ab_fail {
                filters.push("LOW_ALLELE_BALANCE");
            }
        }
        if let Some(of) = orient_filter {
            if hotspot_flags == 0 || av.alt_f1r2.min(av.alt_f2r1) == 0 {
                filters.push(of);
            }
        }
        if (strand_p < cfg.strand_bias_p && av.alt_fwd.min(av.alt_rev) == 0 && av.alt_count >= 5)
            || (cfg.mode != CallingMode::Germline
                && hotspot_flags == 0
                && vaf < 0.08
                && av.alt_count >= 4
                && av.alt_fwd.min(av.alt_rev) == 0
                && strand_p < 0.05)
        {
            filters.push("STRAND_BIAS");
        }
        if (var_type == "INS" || var_type == "DEL")
            && av.ref_allele.len().abs_diff(av.alt_allele.len()) <= 60
            && hotspot_flags == 0
        {
            let t = &idx.targets()[av.target_id as usize];
            let local = av.pos.saturating_sub(t.padded_start) as usize;
            let tseq = idx.target_sequence(av.target_id);
            let (matched_hp, is_gc_hp, matched_str) =
                matched_repeat_tract_len(&tseq, local, &av.ref_allele, &av.alt_allele);
            let eps_stutter = repeat_stutter_error_rate(matched_hp, is_gc_hp, matched_str);
            if eps_stutter > 0.01 {
                let stut_qual = compute_repeat_stutter_qual(non_this_cnt, av.alt_count, eps_stutter);
                let is_germ = cfg.mode == CallingMode::Germline;
                let is_1bp_indel = av.ref_allele.len().abs_diff(av.alt_allele.len()) == 1;
                // Protect clean germline diploid indels:
                // - High-VAF calls (1-bp >= 0.30, >=2-bp >= 0.22), OR
                // - Mild capture ref-bias het indels with bidirectional strand support AND real
                //   stutter-aware evidence (`stut_qual >= 14.0`, VAF >= 0.24 for 1-bp HPs / >= 0.20
                //   for >=2-bp STRs — never using stutter-blind Pair-HMM `diploid_qual` to bypass
                //   homopolymer PCR slippage!), OR
                // - Confirmed diploid compound-het (`1/2`) STR indels with balanced VAF >= 0.22 and
                //   stutter-aware evidence.
                // Somatic mode never bypasses repeat-stutter filtering!
                let bidir_strong = av.alt_count >= 4
                    && av.alt_fwd > 0
                    && av.alt_rev > 0
                    && qual >= 25.0;
                let protected_germ = is_germ
                    && ((av.alt_count >= 3
                        && ((is_1bp_indel && vaf >= 0.30) || (!is_1bp_indel && vaf >= 0.22)))
                        || (bidir_strong
                            && stut_qual >= 14.0
                            && ((is_1bp_indel && vaf >= 0.24) || (!is_1bp_indel && vaf >= 0.20)))
                        || (gt == "1/2"
                            && bidir_strong
                            && vaf >= 0.22
                            && (!is_1bp_indel || stut_qual >= 14.0 || vaf >= 0.30)));
                let stut_thresh = if is_germ { 18.0 } else { 20.0 };
                if !protected_germ && stut_qual < stut_thresh {
                    filters.push("HOMOPOLYMER_INDEL");
                } else if !protected_germ {
                    qual = qual.min(stut_qual.max(cfg.min_qual));
                }
            }
        }
        if cfg.mode == CallingMode::TumorOnly {
            if in_pon && hotspot_flags == 0 {
                filters.push("PON_ARTIFACT");
            }
            if gnomad_af >= cfg.max_somatic_gnomad_af && hotspot_flags == 0 {
                filters.push("GERMLINE_GNOMAD");
            }
        }
        if is_masked && hotspot_flags == 0 && cfg.mode != CallingMode::Germline {
            filters.push("MASKED_REGION");
        }

        // Only suppress constituent (pos, alt_2b) SNVs AFTER confirming the MNV passes filters!
        if is_mnv && av.ref_allele.len() <= 6 && filters.is_empty() {
            for (offset, (&rb, &ab)) in av.ref_allele.iter().zip(&av.alt_allele).enumerate() {
                if rb != ab {
                    let a2b = base_to_2bit(ab);
                    if a2b < 4 {
                        mnv_covered_alleles.insert((av.chrom_id, av.pos + offset as u32, a2b));
                    }
                }
            }
        }
        // Record passing non-MNV indels so Loop 2 suppresses un-confirmed linear-alignment
        // mismatch SNV artifacts inside each indel's realignment zone!
        if !is_mnv && filters.is_empty() {
            let span_e = av.pos + av.ref_allele.len().max(av.alt_allele.len()) as u32;
            passing_indels_by_chrom
                .entry(av.chrom_id)
                .or_default()
                .push((av.pos, span_e));
        }

        let tier = classify_clinical_tier(hotspot_flags, &orf_ann);
        calls.push(VariantCall {
            chrom_id: av.chrom_id,
            chrom: idx.chrom_name(av.chrom_id).to_owned(),
            pos: av.pos,
            ref_allele: String::from_utf8_lossy(&av.ref_allele).into_owned(),
            alt_allele: String::from_utf8_lossy(&av.alt_allele).into_owned(),
            var_type,
            filters,
            mode: cfg.mode,
            genotype: gt,
            gq,
            pl,
            qual,
            dp,
            ref_cnt,
            alt_cnt: av.alt_count,
            vaf,
            alt_fwd: av.alt_fwd,
            alt_rev: av.alt_rev,
            alt_f1r2: av.alt_f1r2,
            alt_f2r1: av.alt_f2r1,
            mean_bq,
            mean_mapq,
            orient_p,
            strand_p,
            gnomad_af,
            hotspot_label,
            clinical_tier: tier,
            orf: orf_ann,
        });
    }

    // Pre-sum total ALT counts across all alleles at each genomic position (exact multi-allelic ref_cnt!)
    let mut total_alt_at_pos: FxHashMap<(u32, u32), u32> = FxHashMap::default();
    for (&key, obs) in &profile.alt_obs {
        let (cid, pos, _) = unpack_alt_key(key);
        *total_alt_at_pos.entry((cid, pos)).or_insert(0) += obs.total();
    }

    // 2. Sparse pileup + active-region Pair-HMM SNVs (ZERO A>G/T>C RNA-editing penalty!)
    let mut key_set: FxHashSet<u64> = profile.alt_obs.keys().copied().collect();
    for &(cid, pos, a2b) in assembled_mnv_snvs.keys() {
        key_set.insert(pack_alt_key(cid, pos, a2b));
    }
    let mut sorted_keys: Vec<u64> = key_set.into_iter().collect();
    sorted_keys.sort_unstable();

    for key in sorted_keys {
        let (chrom_id, pos, alt_2b) = unpack_alt_key(key);
        if mnv_covered_alleles.contains(&(chrom_id, pos, alt_2b)) {
            continue;
        }
        let obs_opt = profile.alt_obs.get(&key);
        let asm_opt = assembled_mnv_snvs.get(&(chrom_id, pos, alt_2b)).copied();

        let (near_passing_indel, inside_indel_span) = passing_indels_by_chrom
            .get(&chrom_id)
            .map(|zones| {
                let mut near = false;
                let mut inside = false;
                for &(is, ie) in zones {
                    if pos >= is.saturating_sub(8) && pos <= ie + 8 {
                        near = true;
                        if pos >= is && pos <= ie + 3 {
                            inside = true;
                            break;
                        }
                    }
                }
                (near, inside)
            })
            .unwrap_or((false, false));

        let dp_dense = profile.depth_at(idx, chrom_id, pos);

        // Suppress misaligned linear-alignment mismatch SNV artifacts inside a passing
        // Pair-HMM indel span (regardless of VAF, while protecting clean trans-haplotype SNPs
        // and Pair-HMM-confirmed variants!).
        if near_passing_indel && asm_opt.is_none() && inside_indel_span {
            if let Some(o) = obs_opt {
                let o_cnt = o.total();
                let is_dirty = o.clipped_cnt.saturating_mul(3) >= o_cnt
                    || o.near_end_cnt.saturating_mul(3) >= o_cnt;
                if is_dirty {
                    continue;
                }
            }
        }

        // Use Pair-HMM haplotype-realigned counts when:
        // (a) decomposing a germline MNV or active-region phased/clustered SNV completely missed
        //     in raw linear pileup (`obs_opt.is_none()`), OR
        // (b) rescuing an SNV adjacent to a passing indel (`near_passing_indel`) where linear
        //     alignment clipped/under-counted reads (`av.alt_count > obs_cnt`) with clean strand
        //     balance and high MAPQ!
        let obs_cnt = obs_opt.map(|o| o.total()).unwrap_or(0);
        let use_asm = asm_opt.is_some_and(|av| {
            let mapq_ok_strict = av.mapq_sum >= (av.alt_count as u64) * 50;
            let mapq_ok_near = av.mapq_sum >= (av.alt_count as u64) * 45;
            let bidir = av.alt_fwd > 0 && av.alt_rev > 0;
            if obs_opt.is_none() {
                av.alt_count >= cfg.min_alt.max(4) && mapq_ok_strict && bidir
            } else if near_passing_indel {
                av.alt_count > obs_cnt && av.alt_count >= cfg.min_alt.max(3) && mapq_ok_near && bidir
            } else {
                false
            }
        });

        let (
            alt_cnt,
            dp,
            ref_cnt,
            non_this_cnt,
            alt_fwd,
            alt_rev,
            alt_f1r2,
            alt_f2r1,
            mean_bq,
            mean_mapq,
            near_end_cnt,
            clipped_cnt,
        ) = if use_asm {
            let av = asm_opt.unwrap();
            let o_cnt = obs_opt.map(|o| o.total()).unwrap_or(0);
            let alt_cnt = av.alt_count.max(o_cnt);
            if alt_cnt < cfg.min_alt {
                continue;
            }
            let hap_dp = alt_cnt + av.ref_count_local;
            if dp_dense.max(hap_dp) < cfg.min_dp {
                continue;
            }
            let dp = if av.ref_count_local == 0 && alt_cnt.saturating_mul(3) < dp_dense {
                dp_dense.max(hap_dp)
            } else {
                hap_dp.max(dp_dense.div_ceil(2))
            };
            let ref_cnt = av.ref_count_local.max(dp.saturating_sub(alt_cnt));
            let non_this_cnt = dp.saturating_sub(alt_cnt);
            let mean_bq = if av.alt_count > 0 {
                av.bq_sum as f64 / av.alt_count as f64
            } else {
                25.0
            };
            let mean_mapq = if av.alt_count > 0 {
                av.mapq_sum as f64 / av.alt_count as f64
            } else {
                60.0
            };
            (
                alt_cnt,
                dp,
                ref_cnt,
                non_this_cnt,
                av.alt_fwd,
                av.alt_rev,
                av.alt_f1r2,
                av.alt_f2r1,
                mean_bq,
                mean_mapq,
                0u32,
                0u32,
            )
        } else {
            let Some(obs) = obs_opt else {
                continue;
            };
            let alt_cnt = obs.total();
            if alt_cnt < cfg.min_alt {
                continue;
            }
            let tot_alt_pos = total_alt_at_pos.get(&(chrom_id, pos)).copied().unwrap_or(alt_cnt);
            let dp = dp_dense.max(tot_alt_pos);
            if dp < cfg.min_dp {
                continue;
            }
            let ref_cnt = dp.saturating_sub(tot_alt_pos);
            let non_this_cnt = dp.saturating_sub(alt_cnt);
            (
                alt_cnt,
                dp,
                ref_cnt,
                non_this_cnt,
                obs.alt_fwd,
                obs.alt_rev,
                obs.alt_f1r2,
                obs.alt_f2r1,
                obs.mean_bq(),
                obs.mean_mapq(),
                obs.near_end_cnt,
                obs.clipped_cnt,
            )
        };

        let vaf = alt_cnt as f64 / dp.max(1) as f64;
        if vaf < eff_min_vaf {
            continue;
        }
        let Some(ref_b) = idx.ref_base_at(chrom_id, pos) else {
            continue;
        };
        if ref_b == b'N' || base_to_2bit(ref_b) >= 4 {
            continue;
        }
        let alt_b = decode_base_2bit(alt_2b);
        if ref_b == alt_b {
            continue;
        }

        let ref_slice = [ref_b];
        let alt_slice = [alt_b];
        let (gnomad_af, hotspot_label, hotspot_flags, in_pon, is_masked) =
            lookup_annotations(ann, binding, chrom_id, pos, &ref_slice, &alt_slice);

        let orf_ann = orf
            .map(|o| o.annotate(chrom_id, pos, &ref_slice, &alt_slice))
            .unwrap_or_default();

        let (gt, gq, pl, qual) = match cfg.mode {
            CallingMode::Germline => {
                compute_diploid_gt(non_this_cnt, alt_cnt, mean_bq, gnomad_af)
            }
            CallingMode::TumorOnly | CallingMode::PairedSomatic => {
                let q = compute_somatic_qual(non_this_cnt, alt_cnt, mean_bq);
                let g = if vaf >= 0.85 { "1/1" } else { "0/1" };
                let pl_som = compute_somatic_pl(non_this_cnt, alt_cnt, mean_bq, q, g);
                (g, (q.round().min(99.0)) as u32, pl_som, q)
            }
        };

        if cfg.mode == CallingMode::Germline && gt == "0/0" {
            continue;
        }

        let bg = profile.bg_tile_at(idx, chrom_id, pos);
        let (orient_p, orient_filter) = check_orientation_bias_with_bg(
            ref_b,
            alt_b,
            alt_f1r2,
            alt_f2r1,
            bg,
            cfg.mode,
            vaf,
            cfg.orient_bias_p,
        );

        let strand_p = if alt_cnt >= 4 {
            let (rf, rr) = estimate_local_ref_strand(bg, non_this_cnt, alt_fwd, alt_rev);
            fisher_exact_two_sided(alt_fwd, alt_rev, rf, rr)
        } else {
            1.0
        };

        let mut filters: Vec<&'static str> = Vec::new();
        if qual < cfg.min_qual {
            filters.push("LOW_QUAL");
        }
        if mean_bq < cfg.min_bq
            || (cfg.mode != CallingMode::Germline && hotspot_flags == 0 && vaf < 0.08 && mean_bq < 25.0)
        {
            filters.push("LOW_BQ");
        }
        if mean_mapq < cfg.min_mapq
            || (cfg.mode != CallingMode::Germline && hotspot_flags == 0 && vaf < 0.08 && mean_mapq < 42.0)
        {
            filters.push("LOW_MAPQ");
        }
        if hotspot_flags == 0
            && ((cfg.mode == CallingMode::Germline && mean_mapq < 48.0 && vaf < 0.35)
                || (cfg.mode != CallingMode::Germline && mean_mapq < 42.0 && vaf < 0.25))
        {
            filters.push("PARALOG_MAPQ_SKEW");
        }
        if cfg.mode == CallingMode::Germline
            && gt == "0/1"
            && hotspot_flags == 0
            && ((dp >= 15 && vaf < 0.22)
                || (dp >= 25 && vaf < 0.26 && binom_two_sided_p_half(alt_cnt, dp) < 1e-4))
        {
            filters.push("LOW_ALLELE_BALANCE");
        }
        if let Some(of) = orient_filter {
            if hotspot_flags == 0 || alt_f1r2.min(alt_f2r1) == 0 {
                filters.push(of);
            }
        }
        if (strand_p < cfg.strand_bias_p && alt_fwd.min(alt_rev) == 0 && alt_cnt >= 5)
            || (cfg.mode != CallingMode::Germline
                && hotspot_flags == 0
                && vaf < 0.08
                && alt_cnt >= 4
                && alt_fwd.min(alt_rev) == 0
                && strand_p < 0.05)
        {
            filters.push("STRAND_BIAS");
        }
        if !use_asm && alt_cnt >= 4 && (near_end_cnt as f64 / alt_cnt as f64) >= cfg.max_near_end_frac {
            filters.push("READ_END_BIAS");
        }
        if !use_asm
            && alt_cnt >= 4
            && (clipped_cnt as f64 / alt_cnt as f64) >= cfg.max_clip_frac
            && !(near_passing_indel && vaf >= 0.20 && mean_bq >= 25.0)
        {
            filters.push("CLIP_ARTIFACT");
        }
        if cfg.mode == CallingMode::TumorOnly {
            if in_pon && hotspot_flags == 0 {
                filters.push("PON_ARTIFACT");
            }
            if gnomad_af >= cfg.max_somatic_gnomad_af && hotspot_flags == 0 {
                filters.push("GERMLINE_GNOMAD");
            }
        }
        if is_masked && hotspot_flags == 0 && cfg.mode != CallingMode::Germline {
            filters.push("MASKED_REGION");
        }

        let tier = classify_clinical_tier(hotspot_flags, &orf_ann);
        calls.push(VariantCall {
            chrom_id,
            chrom: idx.chrom_name(chrom_id).to_owned(),
            pos,
            ref_allele: (ref_b as char).to_string(),
            alt_allele: (alt_b as char).to_string(),
            var_type: "SNV",
            filters,
            mode: cfg.mode,
            genotype: gt,
            gq,
            pl,
            qual,
            dp,
            ref_cnt,
            alt_cnt,
            vaf,
            alt_fwd,
            alt_rev,
            alt_f1r2,
            alt_f2r1,
            mean_bq,
            mean_mapq,
            orient_p,
            strand_p,
            gnomad_af,
            hotspot_label,
            clinical_tier: tier,
            orf: orf_ann,
        });
    }

    calls.sort_unstable_by(|a, b| {
        (a.chrom_id, a.pos, &a.ref_allele, &a.alt_allele).cmp(&(
            b.chrom_id,
            b.pos,
            &b.ref_allele,
            &b.alt_allele,
        ))
    });
    calls
}

/// Measure the exact length (bp) of a base-matched homopolymer (any length 1..=24, returning
/// `(matched_hp_bp, is_gc_hp, matched_str_bp)`) or 2–3 bp tandem repeat (1..=6 motif copies)
/// overlapping the VCF anchor `local`/`local + 1`.
/// Non-matching indels adjacent to an A/T homopolymer return `(0, false, 0)`; extreme GC runs
/// (`>= 10 bp` G/C homopolymer) also flag adjacent 1-bp phasing indels.
pub(crate) fn matched_repeat_tract_len(
    seq: &[u8],
    local: usize,
    ref_allele: &[u8],
    alt_allele: &[u8],
) -> (usize, bool, usize) {
    if seq.is_empty() || local >= seq.len() {
        return (0, false, 0);
    }
    let diff = if ref_allele.len() == 1 && alt_allele.len() > 1 {
        &alt_allele[1..]
    } else if alt_allele.len() == 1 && ref_allele.len() > 1 {
        &ref_allele[1..]
    } else {
        return (0, false, 0);
    };
    let check_pos = (local + 1).min(seq.len() - 1);

    let run_of_base = |base: u8| -> usize {
        let mut best_hp = 0usize;
        for &p in &[local, check_pos] {
            if seq[p].to_ascii_uppercase() == base {
                let mut l = p;
                while l > 0 && seq[l - 1].to_ascii_uppercase() == base {
                    l -= 1;
                }
                let mut r = p + 1;
                while r < seq.len() && seq[r].to_ascii_uppercase() == base {
                    r += 1;
                }
                best_hp = best_hp.max(r - l);
            }
        }
        best_hp
    };

    // 1. Pure homopolymer indel of ANY length (e.g. -1 bp A, -3 bp TTT, -6 bp TTTTTT, +3 bp AAA)
    let first_b = diff[0].to_ascii_uppercase();
    if diff.iter().all(|&b| b.to_ascii_uppercase() == first_b) {
        let hp = run_of_base(first_b);
        let is_gc = first_b == b'G' || first_b == b'C';
        if hp >= 6 {
            return (hp, is_gc, 0);
        }
        // Adjacent long GC homopolymer (>= 10 bp G/C phasing error at boundary, e.g. G>GC next to G*14)
        if diff.len() <= 2 {
            let adj_g = run_of_base(b'G');
            let adj_c = run_of_base(b'C');
            let max_gc = adj_g.max(adj_c);
            if max_gc >= 10 {
                return (max_gc, true, 0);
            }
        }
        return (hp, is_gc, 0);
    }

    // 2. Pure 2-bp or 3-bp tandem repeat indel (1..=6 copies of motif, e.g. AT, TGC, CGC, TCC, GCG)
    for unit_len in [2usize, 3usize] {
        if diff.len() < unit_len || !diff.len().is_multiple_of(unit_len) {
            continue;
        }
        let unit = &diff[..unit_len];
        let all_copies = diff.chunks_exact(unit_len).all(|ch| {
            ch.iter()
                .zip(unit.iter())
                .all(|(&a, &b)| a.eq_ignore_ascii_case(&b))
        });
        if !all_copies {
            continue;
        }
        // Check all rotations of `unit` overlapping `check_pos`
        let mut best_str = 0usize;
        let lo = check_pos.saturating_sub(unit_len - 1);
        let hi = check_pos.min(seq.len().saturating_sub(unit_len));
        for s in lo..=hi {
            let mut rot_match = false;
            for rot in 0..unit_len {
                if (0..unit_len).all(|k| {
                    seq[s + k].eq_ignore_ascii_case(&unit[(rot + k) % unit_len])
                }) {
                    rot_match = true;
                    break;
                }
            }
            if !rot_match {
                continue;
            }
            let pat = &seq[s..s + unit_len];
            let mut left = s;
            while left >= unit_len
                && (0..unit_len).all(|k| seq[left - unit_len + k].eq_ignore_ascii_case(&pat[k]))
            {
                left -= unit_len;
            }
            let mut right = s + unit_len;
            while right + unit_len <= seq.len()
                && (0..unit_len).all(|k| seq[right + k].eq_ignore_ascii_case(&pat[k]))
            {
                right += unit_len;
            }
            best_str = best_str.max(right - left);
        }
        if best_str >= 12 {
            return (0, false, best_str);
        }
    }

    (0, false, 0)
}

/// Expected Illumina PCR polymerase-slippage & GC-phasing stutter rate as a smooth function of
/// base-matched homopolymer length (`hp`, with higher error for G/C runs) or 2–3 bp STR length.
pub(crate) fn repeat_stutter_error_rate(matched_hp: usize, is_gc_hp: bool, matched_str: usize) -> f64 {
    let p_hp = if is_gc_hp {
        match matched_hp {
            0..=5 => 0.005,
            6 => 0.045,
            7 => 0.070,
            n => (0.070 + 0.025 * ((n - 7) as f64)).min(0.24),
        }
    } else {
        match matched_hp {
            0..=6 => 0.005,
            7 => 0.020,
            8 => 0.035,
            9 => 0.055,
            10 => 0.080,
            n => (0.080 + 0.018 * ((n - 10) as f64)).min(0.22),
        }
    };
    let p_str = if matched_str < 12 {
        0.005
    } else {
        (0.050 + 0.015 * (((matched_str - 12) / 3) as f64)).min(0.20)
    };
    p_hp.max(p_str)
}

/// Overdispersion-dampened Phred LLR testing `H1: p = observed VAF` vs `H0: p = eps_stutter`
/// for indels inside base-matched homopolymers and 2–3 bp tandem repeats.
pub(crate) fn compute_repeat_stutter_qual(ref_cnt: u32, alt_cnt: u32, eps_stutter: f64) -> f64 {
    let dp = ref_cnt + alt_cnt;
    if dp == 0 || alt_cnt == 0 {
        return 0.0;
    }
    let p_obs = (alt_cnt as f64 / dp as f64).clamp(1e-6, 1.0 - 1e-6);
    let p0 = eps_stutter.clamp(1e-4, 0.45);
    if p_obs <= p0 {
        return 0.0;
    }
    // Overdispersion dampening (rho = 0.010) prevents high-depth systematic stutter from reaching high QUAL
    let scale = 1.0 / (1.0 + 0.010 * (dp as f64 - 1.0).max(0.0));
    let r = (ref_cnt as f64) * scale;
    let a = (alt_cnt as f64) * scale;
    let ll1 = a * p_obs.ln() + r * (1.0 - p_obs).ln();
    let ll0 = a * p0.ln() + r * (1.0 - p0).ln();
    (10.0 * (ll1 - ll0).max(0.0) / std::f64::consts::LN_10).min(999.0)
}

fn lookup_annotations(
    ann: Option<&MmapAnn>,
    binding: Option<&SannBinding>,
    sidx_chrom_id: u32,
    pos: u32,
    ref_a: &[u8],
    alt_a: &[u8],
) -> (f64, String, u32, bool, bool) {
    let (Some(a), Some(b)) = (ann, binding) else {
        return (0.0, ".".to_owned(), 0, false, false);
    };
    let Some(ann_cid) = b.sidx_to_ann.get(sidx_chrom_id as usize).copied().flatten() else {
        return (0.0, ".".to_owned(), 0, false, false);
    };

    let gnomad_af = a
        .find_gnomad_variant_af(ann_cid, pos, ref_a, alt_a)
        .map(f64::from)
        .unwrap_or(0.0);

    let mut hotspot_label = ".".to_owned();
    let mut hotspot_flags = 0u32;
    for h in a.find_hotspots(ann_cid, pos) {
        if a.str_of(h.ref_seq).as_bytes() == ref_a && a.str_of(h.alt_seq).as_bytes() == alt_a {
            hotspot_flags |= h.flags;
            hotspot_label = a.str_of(h.label).to_owned();
        }
    }

    let mut in_pon = false;
    for p in a.find_pon(ann_cid, pos) {
        if a.str_of(p.ref_seq).as_bytes() == ref_a && a.str_of(p.alt_seq).as_bytes() == alt_a {
            in_pon = true;
            break;
        }
    }

    let is_masked = a.is_masked(ann_cid, pos).is_some();

    (gnomad_af, hotspot_label, hotspot_flags, in_pon, is_masked)
}

fn classify_clinical_tier(hotspot_flags: u32, orf: &VariantOrfAnnotation) -> &'static str {
    if (hotspot_flags & (HOTSPOT_FLAG_CANCER_HOTSPOT | HOTSPOT_FLAG_CLINVAR_PATH)) != 0 {
        "Tier1_Hotspot"
    } else if (hotspot_flags & HOTSPOT_FLAG_TSG_NMD_RESCUE) != 0
        || matches!(
            orf.consequence,
            CodingConsequence::NonsensePtc
                | CodingConsequence::FrameshiftPtc
                | CodingConsequence::SpliceSiteCanonical
        )
    {
        "Tier2_Truncating"
    } else if orf.consequence.is_nonsynonymous_coding() {
        "Tier3_Coding"
    } else {
        "Tier4_NonCoding"
    }
}

/// Write standard VCF 4.2 `##FILTER` header lines shared across single-sample and paired VCFs.
pub fn write_vcf_filter_headers(w: &mut impl Write) -> Result<()> {
    writeln!(w, "##FILTER=<ID=PASS,Description=\"All filters passed\">")?;
    writeln!(w, "##FILTER=<ID=LOW_QUAL,Description=\"Phred QUAL below threshold\">")?;
    writeln!(w, "##FILTER=<ID=LOW_BQ,Description=\"Mean ALT base quality below threshold\">")?;
    writeln!(w, "##FILTER=<ID=LOW_MAPQ,Description=\"Mean ALT MAPQ below threshold\">")?;
    writeln!(w, "##FILTER=<ID=PARALOG_MAPQ_SKEW,Description=\"Reduced MAPQ combined with skewed VAF characteristic of paralog mismapping\">")?;
    writeln!(w, "##FILTER=<ID=LOW_ALLELE_BALANCE,Description=\"Germline heterozygous allele balance significantly below 0.5\">")?;
    writeln!(w, "##FILTER=<ID=ORIENTATION_BIAS_FFPE,Description=\"FFPE C>T/G>A F1R2/F2R1 read-orientation artifact\">")?;
    writeln!(w, "##FILTER=<ID=ORIENTATION_BIAS_OXOG,Description=\"8-oxoG G>T/C>A F1R2/F2R1 read-orientation artifact\">")?;
    writeln!(w, "##FILTER=<ID=ORIENTATION_BIAS,Description=\"Extreme F1R2/F2R1 orientation bias\">")?;
    writeln!(w, "##FILTER=<ID=STRAND_BIAS,Description=\"Fisher exact strand bias vs local REF baseline\">")?;
    writeln!(w, "##FILTER=<ID=READ_END_BIAS,Description=\"ALT bases concentrated near read ends\">")?;
    writeln!(w, "##FILTER=<ID=CLIP_ARTIFACT,Description=\"ALT bases concentrated on soft-clipped reads\">")?;
    writeln!(w, "##FILTER=<ID=HOMOPOLYMER_INDEL,Description=\"Low-VAF indel inside >=7 bp homopolymer\">")?;
    writeln!(w, "##FILTER=<ID=PON_ARTIFACT,Description=\"Present in Panel of Normals\">")?;
    writeln!(w, "##FILTER=<ID=GERMLINE_GNOMAD,Description=\"Common population variant in gnomAD\">")?;
    writeln!(w, "##FILTER=<ID=GERMLINE_NORMAL,Description=\"Present in matched normal (germline)\">")?;
    writeln!(w, "##FILTER=<ID=NORMAL_ARTIFACT,Description=\"ALT read support in matched normal\">")?;
    writeln!(w, "##FILTER=<ID=LOW_NORMAL_DP,Description=\"Insufficient matched normal depth\">")?;
    writeln!(w, "##FILTER=<ID=LOW_SOMATIC_LOD,Description=\"Somatic TLOD below threshold\">")?;
    writeln!(w, "##FILTER=<ID=MASKED_REGION,Description=\"Inside HLA/MHC, segmental duplication, or masked region\">")?;
    Ok(())
}

pub fn write_variants_tsv_gz(path: &Path, calls: &[VariantCall]) -> Result<()> {
    let f = File::create(path)?;
    let mut w = crate::io::BgzfWriter::new(BufWriter::new(f), Compression::fast());
    writeln!(
        w,
        "Chrom\tPos\tRef\tAlt\tType\tFilter\tMode\tGT\tGQ\tQUAL\tDP\tRef_Cnt\tAlt_Cnt\tVAF\tAlt_Fwd\tAlt_Rev\tAlt_F1R2\tAlt_F2R1\tMean_BQ\tMean_MAPQ\tOrient_P\tStrand_P\tGnomAD_AF\tHotspot\tTier\tGene\tTranscript\tConsequence\tHGVSc\tHGVSp\tNMD_Sensitive\tNMD_Escape"
    )?;
    for c in calls {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{:.1}\t{:.1}\t{:.3e}\t{:.3e}\t{:.6}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            c.chrom,
            c.pos,
            c.ref_allele,
            c.alt_allele,
            c.var_type,
            c.filter_string(),
            c.mode.as_str(),
            c.genotype,
            c.gq,
            c.qual,
            c.dp,
            c.ref_cnt,
            c.alt_cnt,
            c.vaf,
            c.alt_fwd,
            c.alt_rev,
            c.alt_f1r2,
            c.alt_f2r1,
            c.mean_bq,
            c.mean_mapq,
            c.orient_p,
            c.strand_p,
            c.gnomad_af,
            c.hotspot_label,
            c.clinical_tier,
            c.orf.gene_name,
            c.orf.transcript_id,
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

pub fn write_variants_vcf_gz(
    path: &Path,
    idx: &MmapIndex,
    sample_name: &str,
    calls: &[VariantCall],
) -> Result<()> {
    let f = File::create(path)?;
    let mut w = crate::io::BgzfWriter::new(BufWriter::new(f), Compression::fast());
    writeln!(w, "##fileformat=VCFv4.2")?;
    writeln!(w, "##source=spurfowl-v{}", env!("CARGO_PKG_VERSION"))?;
    for c in idx.chroms() {
        writeln!(w, "##contig=<ID={},length={}>", idx.str_of(c.name), c.length)?;
    }
    write_vcf_filter_headers(&mut w)?;
    writeln!(w, "##INFO=<ID=TYPE,Number=1,Type=String,Description=\"Variant type (SNV/MNV/INS/DEL/DELINS/ITD)\">")?;
    writeln!(w, "##INFO=<ID=GENE,Number=1,Type=String,Description=\"Canonical gene symbol\">")?;
    writeln!(w, "##INFO=<ID=CSQ,Number=1,Type=String,Description=\"Coding consequence\">")?;
    writeln!(w, "##INFO=<ID=HGVSC,Number=1,Type=String,Description=\"Coding c. HGVS\">")?;
    writeln!(w, "##INFO=<ID=HGVSP,Number=1,Type=String,Description=\"Protein p. HGVS\">")?;
    writeln!(w, "##INFO=<ID=GNOMAD_AF,Number=1,Type=Float,Description=\"gnomAD popmax AF\">")?;
    writeln!(w, "##INFO=<ID=HOTSPOT,Number=1,Type=String,Description=\"Curated hotspot / ClinVar label\">")?;
    writeln!(w, "##INFO=<ID=TIER,Number=1,Type=String,Description=\"Clinical actionability tier\">")?;
    writeln!(w, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">")?;
    writeln!(w, "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths (REF,ALT)\">")?;
    writeln!(w, "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Total depth\">")?;
    writeln!(w, "##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Variant allele fraction\">")?;
    writeln!(w, "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">")?;
    writeln!(w, "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred-scaled genotype likelihoods\">")?;
    writeln!(w, "##FORMAT=<ID=F1R2,Number=1,Type=Integer,Description=\"ALT count in F1R2 orientation\">")?;
    writeln!(w, "##FORMAT=<ID=F2R1,Number=1,Type=Integer,Description=\"ALT count in F2R1 orientation\">")?;
    writeln!(w, "##FORMAT=<ID=MBQ,Number=1,Type=Float,Description=\"Mean ALT base quality\">")?;
    writeln!(w, "##FORMAT=<ID=MMQ,Number=1,Type=Float,Description=\"Mean ALT mapping quality\">")?;
    writeln!(w, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}")?;

    for c in calls {
        writeln!(
            w,
            "{}\t{}\t.\t{}\t{}\t{:.1}\t{}\tTYPE={};GENE={};CSQ={};HGVSC={};HGVSP={};GNOMAD_AF={:.6};HOTSPOT={};TIER={}\tGT:AD:DP:AF:GQ:PL:F1R2:F2R1:MBQ:MMQ\t{}:{},{}:{}:{:.4}:{}:{},{},{}:{}:{}:{:.1}:{:.1}",
            c.chrom,
            c.pos,
            c.ref_allele,
            c.alt_allele,
            c.qual,
            c.filter_string(),
            c.var_type,
            vcf_escape_info(&c.orf.gene_name),
            c.orf.consequence.as_str(),
            vcf_escape_info(&c.orf.hgvsc),
            vcf_escape_info(&c.orf.hgvsp),
            c.gnomad_af,
            vcf_escape_info(&c.hotspot_label),
            c.clinical_tier,
            c.genotype,
            c.ref_cnt,
            c.alt_cnt,
            c.dp,
            c.vaf,
            c.gq,
            c.pl[0],
            c.pl[1],
            c.pl[2],
            c.alt_f1r2,
            c.alt_f2r1,
            c.mean_bq,
            c.mean_mapq,
        )?;
    }
    w.finish()?;
    Ok(())
}

#[allow(dead_code)]
fn _nmd_escape_check(_: NmdEscape) {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_diploid_coalescent_prior_fixes_low_depth_hom_alt() {
        // Low-depth 100% ALT homozygous sites (DP=6, DP=12) must call 1/1, NOT 0/1!
        let (gt6, gq6, _, _) = compute_diploid_gt(0, 6, 30.0, 0.0);
        assert_eq!(gt6, "1/1", "AD=0,6 must be 1/1 under coalescent prior");
        assert!(gq6 >= 10, "AD=0,6 GQ should be >=10, got {gq6}");

        let (gt12, gq12, _, _) = compute_diploid_gt(0, 12, 30.0, 0.0);
        assert_eq!(gt12, "1/1", "AD=0,12 must be 1/1");
        assert!(gq12 >= 25, "AD=0,12 GQ should be >=25, got {gq12}");

        // Rare gnomAD AF=0.0005 homozygote at DP=10 must also stay 1/1!
        let (gt_rare, _, _, _) = compute_diploid_gt(0, 10, 30.0, 0.0005);
        assert_eq!(gt_rare, "1/1", "Rare gnomAD homozygote AD=0,10 must be 1/1");

        // True heterozygote (15:15) and homozygous REF (25:1) remain accurate!
        let (gt_het, gq_het, _, _) = compute_diploid_gt(15, 15, 30.0, 0.0);
        assert_eq!(gt_het, "0/1");
        assert!(gq_het >= 50);

        let (gt_ref, _, _, _) = compute_diploid_gt(25, 1, 30.0, 0.0);
        assert_eq!(gt_ref, "0/0");
    }

    #[test]
    fn test_base_aware_tract_scaled_repeat_stutter_qual() {
        let seq = b"GCTAAAAAAAAAGCTA"; // 9-bp A-homopolymer at 3..12
        // Base-matched A-deletion at anchor 2 ('T' before 'A's) -> matched_hp == 9
        assert_eq!(matched_repeat_tract_len(seq, 2, b"TA", b"T"), (9, false, 0));

        // Multi-base homopolymer deletion (-3 bp AAA) -> matched_hp == 9
        assert_eq!(matched_repeat_tract_len(seq, 2, b"TAAA", b"T"), (9, false, 0));

        // Non-matching C-insertion next to A-homopolymer -> NOT penalized!
        let (hp_non, gc_non, str_non) = matched_repeat_tract_len(seq, 2, b"T", b"TC");
        assert_eq!((hp_non, str_non), (0, 0));
        assert!(repeat_stutter_error_rate(hp_non, gc_non, str_non) <= 0.01);

        // Trinucleotide repeat deletion (CGCCGC in poly-CGC tract) -> matched_str >= 18
        let str_seq = b"GCGCTCGCCGCCGCCGCCGCCGCC";
        let (hp_s, _, str_len) = matched_repeat_tract_len(str_seq, 4, b"TCGCCGC", b"T");
        assert_eq!(hp_s, 0);
        assert!(str_len >= 18, "Expected trinucleotide repeat >= 18 bp, got {str_len}");

        // Real germline het in 8-bp A-HP (12 ALT / 24 REF) passes (>= 18 Phred)
        let eps8 = repeat_stutter_error_rate(8, false, 0);
        let q_real = compute_repeat_stutter_qual(24, 12, eps8);
        assert!(q_real >= 20.0, "Real het in 8-bp HP should pass, got Q={q_real:.1}");

        // Low-VAF PCR stutter in 12-bp HP (6 ALT / 34 REF = 15% VAF) fails (< 18 Phred)
        let eps12 = repeat_stutter_error_rate(12, false, 0);
        let q_stut = compute_repeat_stutter_qual(34, 6, eps12);
        assert!(q_stut < 10.0, "Stutter in 12-bp HP should fail, got Q={q_stut:.1}");
    }

    #[test]
    fn test_calibrated_homopolymer_het_retained_vs_stutter_filtered() {
        use crate::active_region::AssembledVariant;
        use crate::index::{build_index_from_memory, IndexBuildConfig, MmapIndex, TargetIntervalInput};
        use crate::pileup::{ProfileResult, StreamQcStats};
        use crate::microbial::MicrobialAccum;

        let dir = tempfile::tempdir().unwrap();
        // Reference with an 9-bp A-homopolymer at 1-based pos 1051..=1059 (anchor T at 1050)
        // and a 12-bp A-homopolymer at 1-based pos 1251..=1262 (anchor T at 1250)
        let mut chr1 = vec![b'G'; 2500];
        for (i, b) in chr1.iter_mut().enumerate() {
            *b = b"ACGT"[(i * 7 + 3) & 3];
        }
        chr1[1049] = b'T';
        chr1[1050..1059].fill(b'A');
        chr1[1059] = b'C';
        chr1[1249] = b'T';
        chr1[1250..1262].fill(b'A');
        chr1[1262] = b'G';

        let sidx = dir.path().join("hp_cal.sidx");
        build_index_from_memory(
            &[("chr1".into(), chr1)],
            &[TargetIntervalInput {
                chrom: "chr1".into(),
                start_1based: 1000,
                end_1based: 1400,
                gene_name: "HPG".into(),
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
        let total_padded = idx.header().total_padded_bp as usize;
        let depth = vec![40u16; total_padded];

        let prof = ProfileResult {
            target_depth: depth,
            depth_overflow: FxHashMap::default(),
            alt_obs: FxHashMap::default(),
            bg_tiles: vec![BgTileCounts { fwd: 20, rev: 20, f1r2: 20, f2r1: 20 }; 64],
            bg_tile_offsets: vec![0],
            target_read_counts: vec![100],
            target_base_counts: vec![40_000],
            assembled_variants: vec![
                // True germline het 1-bp del with mild capture ref-bias (25% VAF = 10/40, bidir, strong diploid_qual)
                AssembledVariant {
                    chrom_id: 0,
                    target_id: 0,
                    pos: 1050,
                    ref_allele: b"TA".to_vec(),
                    alt_allele: b"T".to_vec(),
                    alt_count: 10,
                    ref_count_local: 30,
                    alt_fwd: 5,
                    alt_rev: 5,
                    alt_f1r2: 5,
                    alt_f2r1: 5,
                    bq_sum: 350,
                    mapq_sum: 600,
                    haplotype_lod: 40.0,
                    is_itd: false,
                    diploid_gt_code: 1,
                    diploid_gq: 35,
                    diploid_qual: 45.0,
                },
                // Low-VAF unilateral PCR stutter artifact (15% VAF = 6/40, single-strand)
                AssembledVariant {
                    chrom_id: 0,
                    target_id: 0,
                    pos: 1250,
                    ref_allele: b"TA".to_vec(),
                    alt_allele: b"T".to_vec(),
                    alt_count: 6,
                    ref_count_local: 34,
                    alt_fwd: 6,
                    alt_rev: 0,
                    alt_f1r2: 6,
                    alt_f2r1: 0,
                    bq_sum: 180,
                    mapq_sum: 360,
                    haplotype_lod: 12.0,
                    is_itd: false,
                    diploid_gt_code: 1,
                    diploid_gq: 8,
                    diploid_qual: 10.0,
                },
            ],
            indel_hints: FxHashMap::default(),
            tracked_sites: FxHashMap::default(),
            builtin_fp_counts: Vec::new(),
            msi_counts: Vec::new(),
            microbial_accum: MicrobialAccum::new(0),
            qc: StreamQcStats::default(),
            active_haplotypes: Vec::new(),
        };

        let calls = call_variants(&idx, &prof, None, None, None, &VariantCallConfig::for_mode(CallingMode::Germline));
        let real_het = calls.iter().find(|c| c.pos == 1050).expect("missing true ref-biased het");
        assert!(real_het.is_pass(), "True bidirectional 25% VAF het indel must PASS, got {:?}", real_het.filters);

        if let Some(stut) = calls.iter().find(|c| c.pos == 1250) {
            assert!(
                stut.filters.contains(&"HOMOPOLYMER_INDEL") || !stut.is_pass(),
                "Unilateral 15% VAF homopolymer stutter must NOT PASS: {:?}",
                stut.filters
            );
        }
    }

    #[test]
    fn test_large_indel_mapq_and_long_str_stutter_filtering() {
        use crate::active_region::AssembledVariant;
        use crate::index::{build_index_from_memory, IndexBuildConfig, MmapIndex, TargetIntervalInput};
        use crate::pileup::{BgTileCounts, ProfileResult, StreamQcStats};
        use genomics_qc::microbial::MicrobialAccum;

        let dir = tempfile::tempdir().unwrap();
        let sidx = dir.path().join("ref.sidx");

        // Non-repetitive prefix + 36 bp unique sequence at 1050 + 36 bp (CA)_18 STR at 1250
        let mut seq = Vec::with_capacity(2000);
        let mut state: u64 = 0x1234_5678_9ABC_DEF0;
        for _ in 0..2000 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            seq.push(b"ACGT"[((state >> 60) & 3) as usize]);
        }
        seq[1250] = b'G';
        for i in 0..18 {
            seq[1251 + 2 * i] = b'C';
            seq[1252 + 2 * i] = b'A';
        }
        // 1-based pos 1051 => index 1050; 36 bp unique del with MQ=31.6 (soft-clipped > KS_BAND)
        let del36_ref = seq[1050..1087].to_vec();
        let del36_alt = vec![seq[1050]];
        // 1-based pos 1251 => index 1250; 32 bp (CA)_16 STR deletion (>24 bp, <=60 bp!) at 4/25
        let str32_ref = seq[1250..1283].to_vec();
        let str32_alt = vec![seq[1250]];

        build_index_from_memory(
            &[("chr1".into(), seq)],
            &[TargetIntervalInput {
                chrom: "chr1".into(),
                start_1based: 1000,
                end_1based: 1500,
                gene_name: "GENE1".into(),
            }],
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
        let total_padded = idx.header().total_padded_bp as usize;
        let depth = vec![25u16; total_padded];

        let prof = ProfileResult {
            target_depth: depth,
            depth_overflow: FxHashMap::default(),
            alt_obs: FxHashMap::default(),
            bg_tiles: vec![BgTileCounts { fwd: 12, rev: 13, f1r2: 12, f2r1: 13 }; 64],
            bg_tile_offsets: vec![0],
            target_read_counts: vec![100],
            target_base_counts: vec![25_000],
            assembled_variants: vec![
                AssembledVariant {
                    chrom_id: 0,
                    target_id: 0,
                    pos: 1051,
                    ref_allele: del36_ref,
                    alt_allele: del36_alt,
                    alt_count: 5,
                    ref_count_local: 20,
                    alt_fwd: 3,
                    alt_rev: 2,
                    alt_f1r2: 3,
                    alt_f2r1: 2,
                    bq_sum: 185,
                    mapq_sum: 158, // mean_mapq = 31.6 (>=30.0)
                    haplotype_lod: 60.0,
                    is_itd: false,
                    diploid_gt_code: 1,
                    diploid_gq: 60,
                    diploid_qual: 120.0,
                },
                AssembledVariant {
                    chrom_id: 0,
                    target_id: 0,
                    pos: 1251,
                    ref_allele: str32_ref,
                    alt_allele: str32_alt,
                    alt_count: 4,
                    ref_count_local: 21,
                    alt_fwd: 2,
                    alt_rev: 2,
                    alt_f1r2: 2,
                    alt_f2r1: 2,
                    bq_sum: 148,
                    mapq_sum: 204, // mean_mapq = 51.0
                    haplotype_lod: 30.0,
                    is_itd: false,
                    diploid_gt_code: 1,
                    diploid_gq: 30,
                    diploid_qual: 80.0,
                },
            ],
            indel_hints: FxHashMap::default(),
            tracked_sites: FxHashMap::default(),
            builtin_fp_counts: Vec::new(),
            msi_counts: Vec::new(),
            microbial_accum: MicrobialAccum::new(0),
            qc: StreamQcStats::default(),
            active_haplotypes: Vec::new(),
        };

        let calls = call_variants(
            &idx,
            &prof,
            None,
            None,
            None,
            &VariantCallConfig::for_mode(CallingMode::PairedSomatic),
        );
        let del36 = calls.iter().find(|c| c.pos == 1051).expect("missing 36 bp del");
        assert!(
            del36.is_pass(),
            "Unique 36 bp del with MQ=31.6 and strong QUAL must PASS, got {:?}",
            del36.filters
        );
        let str32 = calls.iter().find(|c| c.pos == 1251).expect("missing 32 bp STR del");
        assert!(
            str32.filters.contains(&"HOMOPOLYMER_INDEL"),
            "32 bp (CA)_16 STR deletion at 16% somatic VAF must be tagged HOMOPOLYMER_INDEL, got {:?}",
            str32.filters
        );
    }
}
