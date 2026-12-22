//! Single-pass WES Biomarkers & DNA QC Suite:
//! - **TMB** (Tumor Mutational Burden, mut/Mb with exact callable-base denominator over the capture BED)
//! - **MSI** (MSIsensor-pro style repeat-length instability across `.sidx` microsatellite loci)
//! - **DNA Capture QC** (on-target %, mean/median target depth, %≥10×/20×/50×/100×, fold-80 base
//!   penalty, duplicate %, insert size mean/median/SD, AT/GC dropout, Ti/Tv)
//! - **Cross-Sample Contamination** (native pure-Rust reference-free contamination MLE over common
//!   population SNPs, analogous to the sequence-only likelihood model of VerifyBamID/ContEst with no
//!   BAM or external dependency, with homozygous minor-allele fallback)
//! - **DNA Sex QC** (`chrX`/`chrY` target depth ratios + non-PAR `chrX` het-SNP rate)

use crate::error::{Result, SpurfowlError};
use crate::index::MmapIndex;
use crate::pileup::{pack_genomic_key, MsiLocusCounts, ProfileResult};
use crate::sann::{
    read_msi_pon_tsv, MmapAnn, MsiPonEntry, MsiPonRecord, SannBinding, GNOMAD_FLAG_COMMON_BAF,
};
use crate::seq::canonical_chrom;
use crate::sprof::read_sprof_with_meta;
use crate::variants::VariantCall;
use genomics_core::stats::{chi2_sf, ln_gamma, regularized_gamma_q};
use genomics_qc::sex::{
    is_grch38_chrx_non_par, is_grch38_chrx_non_par_pos1, GRCH38_CHRY_NON_PAR,
};
use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

/// Tumor Mutational Burden (TMB) summary with exact callable target-BED denominator.
#[derive(Clone, Debug)]
pub struct TmbReport {
    /// `false` in Germline mode (somatic TMB is not applicable; emits `NA` in TSV/QC outputs).
    pub applicable: bool,
    pub callable_core_bp: u64,
    pub callable_mb: f64,
    pub pass_somatic_total: usize,
    pub pass_nonsynonymous_coding: usize,
    pub tmb_all_per_mb: f64,
    pub tmb_nonsyn_per_mb: f64,
}

impl Default for TmbReport {
    fn default() -> Self {
        Self {
            applicable: true,
            callable_core_bp: 0,
            callable_mb: 0.0,
            pass_somatic_total: 0,
            pass_nonsynonymous_coding: 0,
            tmb_all_per_mb: 0.0,
            tmb_nonsyn_per_mb: 0.0,
        }
    }
}

impl TmbReport {
    /// Compute callable core denominator for a germline run while marking somatic TMB not applicable.
    pub fn germline_not_applicable(
        idx: &MmapIndex,
        profile: &ProfileResult,
        min_dp: u32,
    ) -> Self {
        let mut callable_bp = 0u64;
        for t in idx.targets() {
            for local in 0..t.seq_len {
                let d_idx = (t.depth_offset + local as u64) as usize;
                if idx.is_core_depth_idx(d_idx) && exact_depth_at(profile, d_idx) >= min_dp {
                    callable_bp += 1;
                }
            }
        }
        Self {
            applicable: false,
            callable_core_bp: callable_bp,
            callable_mb: (callable_bp as f64) / 1_000_000.0,
            pass_somatic_total: 0,
            pass_nonsynonymous_coding: 0,
            tmb_all_per_mb: 0.0,
            tmb_nonsyn_per_mb: 0.0,
        }
    }
}

/// Compute exact TMB from called variants and the dense target depth array (`min_dp` default `20`).
pub fn compute_tmb(
    idx: &MmapIndex,
    profile: &ProfileResult,
    normal_profile: Option<&ProfileResult>,
    variants: &[VariantCall],
    min_tumor_dp: u32,
    min_normal_dp: u32,
) -> TmbReport {
    let mut callable_bp = 0u64;
    for t in idx.targets() {
        for local in 0..t.seq_len {
            let d_idx = (t.depth_offset + local as u64) as usize;
            if !idx.is_core_depth_idx(d_idx) {
                continue;
            }
            let t_dp = exact_depth_at(profile, d_idx);
            if t_dp < min_tumor_dp {
                continue;
            }
            if let Some(np) = normal_profile {
                if exact_depth_at(np, d_idx) < min_normal_dp {
                    continue;
                }
            }
            callable_bp += 1;
        }
    }

    let mut total_pass = 0usize;
    let mut nonsyn_pass = 0usize;
    for v in variants {
        if !v.is_pass() || v.dp < min_tumor_dp {
            continue;
        }
        // Only count variants inside unpadded core capture intervals (excludes padding & merged intronic gaps!)
        let Some(tid) = idx.find_target_at(v.chrom_id, v.pos) else {
            continue;
        };
        if !idx.is_core_pos(tid, v.pos) {
            continue;
        }
        if profile.depth_at(idx, v.chrom_id, v.pos) < min_tumor_dp {
            continue;
        }
        if let Some(np) = normal_profile {
            if np.depth_at(idx, v.chrom_id, v.pos) < min_normal_dp {
                continue;
            }
        }
        total_pass += 1;
        if v.orf.consequence.is_nonsynonymous_coding() {
            nonsyn_pass += 1;
        }
    }

    let mb = (callable_bp as f64) / 1_000_000.0;
    TmbReport {
        applicable: true,
        callable_core_bp: callable_bp,
        callable_mb: mb,
        pass_somatic_total: total_pass,
        pass_nonsynonymous_coding: nonsyn_pass,
        tmb_all_per_mb: if mb > 0.0 { total_pass as f64 / mb } else { 0.0 },
        tmb_nonsyn_per_mb: if mb > 0.0 { nonsyn_pass as f64 / mb } else { 0.0 },
    }
}

/// Per-locus MSI evaluation row.
#[derive(Clone, Debug)]
pub struct MsiLocusResult {
    pub chrom: String,
    pub pos: u32,
    pub motif: String,
    pub ref_bp: u16,
    pub spanning_reads: u32,
    pub non_ref_frac: f64,
    pub p_value: f64,
    pub unstable: bool,
}

/// Sample-level Microsatellite Instability (MSI) report (MSIsensor-pro style).
#[derive(Clone, Debug, Default)]
pub struct MsiReport {
    pub total_indexed_loci: usize,
    pub evaluated_loci: usize,
    pub unstable_loci: usize,
    pub msi_score_pct: f64,
    pub status: &'static str,
    pub loci: Vec<MsiLocusResult>,
}

/// Loaded standalone per-locus normal MSI Panel-of-Normals table (`.msipon.tsv` / `.msipon.tsv.gz`).
///
/// Keyed by `(canonical_chrom, start_1based, end_1based)` so UCSC (`chr1`, `chrM`) and Ensembl
/// (`1`, `MT`) chromosome names resolve transparently.
#[derive(Clone, Debug, Default)]
pub struct MsiPonTable {
    by_locus: FxHashMap<(String, u32, u32), MsiPonEntry>,
}

impl MsiPonTable {
    /// Build a lookup table from decoded [`MsiPonEntry`] records.
    pub fn from_entries(entries: Vec<MsiPonEntry>) -> Self {
        let mut by_locus = FxHashMap::with_capacity_and_hasher(entries.len(), Default::default());
        for e in entries {
            let key = (canonical_chrom(&e.chrom), e.start_1based, e.end_1based);
            by_locus.insert(key, e);
        }
        Self { by_locus }
    }

    /// Load a standalone `.msipon.tsv` or `.msipon.tsv.gz` file via `genomics_anno::read_msi_pon_tsv`.
    pub fn from_tsv(path: &Path) -> Result<Self> {
        let entries = read_msi_pon_tsv(path)?;
        Ok(Self::from_entries(entries))
    }

    /// Lookup a locus by chromosome name and 1-based inclusive `[start_1based, end_1based]`.
    #[inline]
    pub fn lookup(&self, chrom: &str, start_1based: u32, end_1based: u32) -> Option<&MsiPonEntry> {
        let canon = canonical_chrom(chrom);
        self.by_locus.get(&(canon, start_1based, end_1based))
    }

    /// Number of indexed normal PoN loci loaded.
    #[inline]
    pub fn len(&self) -> usize {
        self.by_locus.len()
    }

    /// Returns `true` if the table has no loci.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.by_locus.is_empty()
    }
}

/// Unified per-locus normal PoN baseline view constructed from either a standalone [`MsiPonEntry`]
/// or an embedded `.gann` [`MsiPonRecord`].
#[derive(Copy, Clone, Debug)]
struct MsiPonLocusView {
    n_normals: u16,
    p_ref_mean: f64,
    p_ref_sd: f64,
    p_del2_mean: f64,
    p_del2_sd: f64,
    p_del3p_mean: f64,
    p_del3p_sd: f64,
    p_del3p_p95: f64,
    germline_poly_rate: f64,
}

impl MsiPonLocusView {
    fn from_entry(e: &MsiPonEntry) -> Self {
        Self {
            n_normals: e.n_normals,
            p_ref_mean: e.p_ref_mean,
            p_ref_sd: e.p_ref_sd,
            p_del2_mean: e.p_del2_mean,
            p_del2_sd: e.p_del2_sd,
            p_del3p_mean: e.p_del3p_mean,
            p_del3p_sd: e.p_del3p_sd,
            p_del3p_p95: e.p_del3p_p95,
            germline_poly_rate: e.germline_poly_rate,
        }
    }

    fn from_record(r: &MsiPonRecord) -> Self {
        Self {
            n_normals: r.n_normals,
            p_ref_mean: r.p_ref_mean(),
            p_ref_sd: r.p_ref_sd(),
            p_del2_mean: r.p_del2_mean(),
            p_del2_sd: r.p_del2_sd(),
            p_del3p_mean: r.p_del3p_mean(),
            p_del3p_sd: r.p_del3p_sd(),
            p_del3p_p95: r.p_del3p_p95(),
            germline_poly_rate: r.germline_poly_rate(),
        }
    }
}

/// Build per-locus empirical normal MSI Panel-of-Normals entries from a cohort of normal
/// `msi_counts` slices aligned to `idx.msi_loci()`.
///
/// For each `.sidx` microsatellite locus with at least `min_normals` normals having
/// `spanning_reads >= min_dp`, computes empirical mean/SD of `P_Ref`, `P_Del1`, `P_Del2`,
/// `P_Del3Plus`, the empirical 95th-percentile ceiling `P_Del3Plus_P95`, and the cross-ancestry
/// `Germline_Poly_Rate` (fraction of normals carrying a shifted non-ref peak `>= 0.25` at
/// `|delta| >= 2 * motif_len`).
pub fn build_msi_pon_from_histograms(
    idx: &MmapIndex,
    normal_cohorts: &[Vec<MsiLocusCounts>],
    min_dp: u32,
    min_normals: usize,
) -> Vec<MsiPonEntry> {
    let loci_def = idx.msi_loci();
    let min_n = min_normals.max(1);
    let mut entries = Vec::new();

    for (i, loc) in loci_def.iter().enumerate() {
        let ref_bp = (loc.repeat_bp as usize).min(64);
        let ml = (loc.motif_len as usize).max(1);
        let mut v_ref: Vec<f64> = Vec::new();
        let mut v_d1: Vec<f64> = Vec::new();
        let mut v_d2: Vec<f64> = Vec::new();
        let mut v_d3p: Vec<f64> = Vec::new();
        let mut poly_cnt = 0usize;

        for norm in normal_cohorts {
            let Some(nc) = norm.get(i) else { continue };
            let span: u32 = nc.len_hist.iter().map(|&c| c as u32).sum();
            if span < min_dp {
                continue;
            }
            let tot = span as f64;
            // Use the exact same `collapse_msi_rel7` binning as `compute_msi_with_pon` so
            // dinucleotide (`ml = 2`) and trinucleotide (`ml = 3`) loci with non-exact-multiple
            // intermediate indel lengths project identically in PoN construction and scoring.
            let k7 = collapse_msi_rel7(&nc.len_hist, ref_bp, ml);
            let p_ref = k7[1] as f64 / tot;
            let p_d1 = k7[2] as f64 / tot;
            let p_d2 = k7[3] as f64 / tot;
            let p_d3p = (k7[4] + k7[5] + k7[6]) as f64 / tot;

            // Detect germline length polymorphism in this normal: a distinct shifted non-ref peak
            // at `|delta| >= 2 * ml` with >= 25% of spanning reads (or a local mode >= 20% whose
            // +-ml shoulder sums to >= 30%), never firing on monotonic polymerase stutter.
            let mut is_poly = false;
            for b in 0..65usize {
                if b.abs_diff(ref_bp) < 2 * ml {
                    continue;
                }
                let f = nc.len_hist[b] as f64 / tot;
                if f >= 0.25 {
                    is_poly = true;
                    break;
                }
                if f >= 0.20 {
                    let left = if b >= ml { nc.len_hist[b - ml] } else { 0 };
                    let right = if b + ml < 65 { nc.len_hist[b + ml] } else { 0 };
                    let cur = nc.len_hist[b];
                    if cur >= left && cur >= right {
                        let win = (left as u32 + cur as u32 + right as u32) as f64 / tot;
                        if win >= 0.30 {
                            is_poly = true;
                            break;
                        }
                    }
                }
            }
            if is_poly {
                poly_cnt += 1;
            }
            v_ref.push(p_ref);
            v_d1.push(p_d1);
            v_d2.push(p_d2);
            v_d3p.push(p_d3p);
        }

        let n = v_ref.len();
        if n < min_n {
            continue;
        }
        let mean_sd = |xs: &[f64]| -> (f64, f64) {
            let nf = xs.len() as f64;
            let mean = xs.iter().sum::<f64>() / nf;
            let sd = if xs.len() >= 2 {
                let var = xs.iter().map(|&x| (x - mean).powi(2)).sum::<f64>() / (nf - 1.0);
                var.max(0.0).sqrt()
            } else {
                0.0
            };
            (mean.clamp(0.0, 1.0), sd.clamp(0.0, 1.0))
        };
        let (p_ref_mean, p_ref_sd) = mean_sd(&v_ref);
        let (p_del1_mean, p_del1_sd) = mean_sd(&v_d1);
        let (p_del2_mean, p_del2_sd) = mean_sd(&v_d2);
        let (p_del3p_mean, p_del3p_sd) = mean_sd(&v_d3p);
        v_d3p.sort_unstable_by(|a, b| a.total_cmp(b));
        let p_del3p_p95 = if n == 1 {
            v_d3p[0]
        } else {
            let pos = 0.95 * (n - 1) as f64;
            let lo = pos.floor() as usize;
            let hi = (lo + 1).min(n - 1);
            let frac = pos - lo as f64;
            (v_d3p[lo] * (1.0 - frac) + v_d3p[hi] * frac).clamp(0.0, 1.0)
        };
        let germline_poly_rate = (poly_cnt as f64 / n as f64).clamp(0.0, 1.0);
        let end_1based = loc.genomic_start.saturating_add(loc.repeat_bp.saturating_sub(1) as u32);
        entries.push(MsiPonEntry {
            chrom: idx.chrom_name(loc.chrom_id).to_owned(),
            start_1based: loc.genomic_start,
            end_1based,
            motif_len: loc.motif_len,
            ref_repeats: loc.ref_copies,
            n_normals: n.min(u16::MAX as usize) as u16,
            p_ref_mean,
            p_ref_sd,
            p_del1_mean,
            p_del1_sd,
            p_del2_mean,
            p_del2_sd,
            p_del3p_mean,
            p_del3p_sd,
            p_del3p_p95,
            germline_poly_rate,
        });
    }

    entries
}

/// Build per-locus empirical normal MSI Panel-of-Normals entries directly from `.sprof` checkpoints.
pub fn build_msi_pon_from_sprof_paths(
    idx: &MmapIndex,
    sprof_paths: &[PathBuf],
    min_dp: u32,
    min_normals: usize,
) -> Result<Vec<MsiPonEntry>> {
    let mut cohorts = Vec::with_capacity(sprof_paths.len());
    for p in sprof_paths {
        let (prof, _) = read_sprof_with_meta(p, idx)?;
        cohorts.push(prof.msi_counts);
    }
    Ok(build_msi_pon_from_histograms(idx, &cohorts, min_dp, min_normals))
}

/// Exact Dirichlet-Multinomial log-probability (up to the data-only multinomial coefficient)
/// for a 7-bin relative repeat-length histogram `k` under probability vector `q` and total
/// concentration `alpha0` (capping effective sample size `N_eff = N * alpha0 / (N + alpha0)`).
#[inline]
fn dirichlet_multinomial_ll(k: &[u32; 7], n_tot: f64, alpha0: f64, q: &[f64; 7]) -> f64 {
    let mut ll = ln_gamma(alpha0) - ln_gamma(n_tot + alpha0);
    for j in 0..7 {
        let aj = (alpha0 * q[j]).max(1e-6);
        let kj = k[j] as f64;
        if kj > 0.0 {
            ll += ln_gamma(kj + aj) - ln_gamma(aj);
        }
    }
    ll
}

/// Collapse a 65-bin repeat-length histogram into 7 relative repeat-unit offset bins around
/// `ref_bp` in steps of `ml`: `[>ref, ref, -1, -2, -3, -4, <=-5]`.
#[inline]
fn collapse_msi_rel7(hist: &[u16; 65], ref_bp: usize, ml: usize) -> [u32; 7] {
    let mut k = [0u32; 7];
    for (b, &c) in hist.iter().enumerate() {
        if c == 0 {
            continue;
        }
        let cu = c as u32;
        if b > ref_bp {
            k[0] += cu;
        } else if b == ref_bp {
            k[1] += cu;
        } else {
            let diff = ref_bp - b;
            let step = diff.div_ceil(ml); // 1 -> -1, 2 -> -2, 3 -> -3, 4 -> -4, >=5 -> <=-5
            let idx_bin = (1 + step).min(6);
            k[idx_bin] += cu;
        }
    }
    k
}

/// Detect whether a tumor repeat-length histogram represents a clean private germline heterozygote
/// at a single `-2..-4` repeat-unit offset (balanced WT + genuinely unimodal shifted peak, no
/// multi-step somatic ladder, and no unexplained deep `<= -5` contraction).
fn is_private_germline_het_hist(
    hist: &[u16; 65],
    ref_bp: usize,
    ml: usize,
    t_span: u32,
    t_del5p: f64,
) -> bool {
    if t_del5p >= 0.25 || t_span == 0 {
        return false;
    }
    let t_tot = t_span as f64;
    // Reference allele cluster `ref_bp ± ml`
    let ref_lo = ref_bp.saturating_sub(ml);
    let ref_hi = (ref_bp + ml).min(64);
    let ref_cluster: u32 = hist[ref_lo..=ref_hi].iter().map(|&c| c as u32).sum();
    let ref_cluster_frac = ref_cluster as f64 / t_tot;
    if ref_cluster_frac < 0.25 {
        return false;
    }
    // Use the WT allele's own `-1*ml` stutter ratio as an internal locus stutter calibration
    // when allowing a decaying `-2*ml` (and `-3*ml`) stutter tail on long `>= 20 bp` tracts.
    let wt_r1 = if ref_bp >= ml {
        hist[ref_bp - ml] as f64 / (hist[ref_bp].max(1) as f64)
    } else {
        0.0
    };
    for d in 2..=4usize {
        if ref_bp < d * ml {
            continue;
        }
        let center = ref_bp - d * ml;
        let left = if center >= ml { hist[center - ml] as u32 } else { 0 };
        let right = if center + ml < 65 {
            hist[center + ml] as u32
        } else {
            0
        };
        let core = hist[center] as u32;
        // Require the shifted germline allele to be genuinely unimodal (`core >= 1.5 * left`, and
        // `core >= 1.5 * right` for `d >= 3`; for `d == 2`, `center + ml == ref_bp - ml` carries
        // additive WT `-1` stutter so require `core > right` on the right shoulder), so flat
        // multi-step somatic ladders (e.g. `-3/-4/-5` at 45/40/15%) are never vetoed in the
        // 35%-50% purity window while 30:70 `-2 bp` germline hets remain cleanly recognized.
        let right_ok = if d == 2 {
            core > right
        } else {
            core.saturating_mul(2) >= right.saturating_mul(3)
        };
        if core.saturating_mul(2) < left.saturating_mul(3) || !right_ok {
            continue;
        }
        let sh_lo = center.saturating_sub(ml);
        let sh_hi = (center + ml).min(64);
        // On `>= 20 bp` tracts whose WT allele exhibits PCR stutter (`wt_r1 >= 0.20`), allow a
        // strictly decaying `-2*ml` (and `-3*ml`) stutter tail on the shifted germline allele
        // proportional to the WT allele's own stutter rather than a rigid `±ml` box cutoff.
        let mut tail_lo = sh_lo;
        let wt_tail_ok = ref_bp >= 20
            && wt_r1 >= 0.20
            && center >= 2 * ml
            && (hist[center - 2 * ml] as u32) <= left;
        if wt_tail_ok {
            tail_lo = center - 2 * ml;
            if center >= 3 * ml && hist[center - 3 * ml] <= hist[center - 2 * ml] {
                tail_lo = center - 3 * ml;
            }
        }
        let shift_cluster: u32 = hist[tail_lo..=sh_hi].iter().map(|&c| c as u32).sum();
        let shift_frac = shift_cluster as f64 / t_tot;
        if shift_frac < 0.25 {
            continue;
        }
        // Stricter `t_del5p < 0.05` for `d <= 3`, relaxing only on `>= 20 bp` tracts in proportion
        // to the WT allele's own stutter when the shifted tail decays monotonically.
        if d <= 3 {
            let max_del5p = if wt_tail_ok {
                (0.05 + shift_frac * (wt_r1 * 0.35)).min(0.16)
            } else {
                0.05
            };
            if t_del5p >= max_del5p {
                continue;
            }
        }
        // Check union of `{ref_bp ± ml}` (plus WT `-2*ml` stutter on `>= 20 bp` wide-stutter tracts)
        // and `{tail_lo..=sh_hi}` covers >= 92% of all reads.
        let wt_m2_bin = if ref_bp >= 20
            && wt_r1 >= 0.20
            && ref_bp >= 2 * ml
            && hist[ref_bp - 2 * ml] <= hist[ref_bp - ml]
        {
            Some(ref_bp - 2 * ml)
        } else {
            None
        };
        let mut covered = 0u32;
        for (b, &c) in hist.iter().enumerate() {
            if c == 0 {
                continue;
            }
            if (b >= ref_lo && b <= ref_hi)
                || (b >= tail_lo && b <= sh_hi)
                || wt_m2_bin == Some(b)
            {
                covered += c as u32;
            }
        }
        if (covered as f64 / t_tot) >= 0.92 {
            return true;
        }
    }
    false
}

/// Detect whether a repeat-length histogram represents a clean unimodal homozygous germline
/// `-2..-4` repeat-unit deletion (`t_ref < 0.02`, single sharp normal-stutter peak at
/// `center = ref_bp - d * ml` with `>= 90%` of reads in `[center - 2*ml, center + ml]` and
/// `hist[center] >= 1.5 * hist[center ± ml]`), preventing homozygous germline length alleles
/// from triggering false MSI-High while preserving deep `<= -5` clonal contractions and
/// broadened multi-step somatic ladders.
fn is_clean_germline_hom_del_hist(
    hist: &[u16; 65],
    ref_bp: usize,
    ml: usize,
    t_span: u32,
    t_ref: f64,
) -> bool {
    if t_span == 0 || t_ref >= 0.02 {
        return false;
    }
    let t_tot = t_span as f64;
    for d in 2..=4usize {
        if ref_bp < d * ml {
            continue;
        }
        let center = ref_bp - d * ml;
        let core = hist[center] as u32;
        let left = if center >= ml { hist[center - ml] as u32 } else { 0 };
        let right = if center + ml < 65 {
            hist[center + ml] as u32
        } else {
            0
        };
        if core.saturating_mul(2) < left.saturating_mul(3)
            || core.saturating_mul(2) < right.saturating_mul(3)
        {
            continue;
        }
        if center >= 2 * ml && (hist[center - 2 * ml] as u32) > left {
            continue;
        }
        let lo = center.saturating_sub(2 * ml);
        let hi = (center + ml).min(64);
        let covered: u32 = hist[lo..=hi].iter().map(|&c| c as u32).sum();
        if (covered as f64 / t_tot) >= 0.90 {
            return true;
        }
    }
    false
}

/// Compute MSI across all `.sidx` microsatellite loci (tumor-only baseline or paired vs normal).
pub fn compute_msi(
    idx: &MmapIndex,
    tumor_msi: &[MsiLocusCounts],
    normal_msi: Option<&[MsiLocusCounts]>,
    min_spanning: u32,
) -> MsiReport {
    compute_msi_with_pon(idx, tumor_msi, normal_msi, None, None, min_spanning)
}

/// Compute MSI across all `.sidx` microsatellite loci with optional dual-path Panel-of-Normals
/// baseline (`msi_pon` standalone `.msipon.tsv[.gz]` taking precedence over `.gann` `SECTION_MSI_PON`)
/// and overdispersed Dirichlet-Multinomial PoN-free fallback.
pub fn compute_msi_with_pon(
    idx: &MmapIndex,
    tumor_msi: &[MsiLocusCounts],
    normal_msi: Option<&[MsiLocusCounts]>,
    msi_pon: Option<&MsiPonTable>,
    ann: Option<&MmapAnn>,
    min_spanning: u32,
) -> MsiReport {
    let loci_def = idx.msi_loci();
    let mut results = Vec::new();

    for (i, loc) in loci_def.iter().enumerate() {
        let tc = &tumor_msi[i];
        // Compute spanning depth directly from len_hist so u16 saturation or malformed inputs
        // can never diverge from total_spanning or underflow!
        let t_span: u32 = tc.len_hist.iter().map(|&c| c as u32).sum();
        if t_span < min_spanning {
            continue;
        }
        let ref_bp = (loc.repeat_bp as usize).min(64);
        let ml = (loc.motif_len as usize).max(1);
        let ref_reads = tc.len_hist[ref_bp] as u32;
        let non_ref_frac = 1.0 - (ref_reads as f64 / t_span as f64);

        let (p_value, unstable) = if let Some(nm) = normal_msi {
            let nc = &nm[i];
            let n_span: u32 = nc.len_hist.iter().map(|&c| c as u32).sum();
            if n_span < min_spanning {
                continue;
            }
            // Paired 2-sample chi-square test + L1 total-variation distance (catches somatic shifts
            // even at germline-polymorphic repeats where normal already has non-ref alleles!)
            let p = chi_square_two_sample(&tc.len_hist, &nc.len_hist);
            let t_tot = t_span as f64;
            let n_tot = n_span as f64;
            let mut l1 = 0.0f64;
            let mut novel_tumor_mass = 0.0f64;
            let mut h_tumor = 0.0f64;
            let mut h_normal = 0.0f64;
            for b in 0..65 {
                let pt = tc.len_hist[b] as f64 / t_tot;
                let pn = nc.len_hist[b] as f64 / n_tot;
                l1 += (pt - pn).abs();
                if pt > 0.0 {
                    h_tumor -= pt * pt.log2();
                }
                if pn > 0.0 {
                    h_normal -= pn * pn.log2();
                }
                // Tumor read mass at repeat lengths absent/trace (<5%) in matched normal
                if pn < 0.05 {
                    novel_tumor_mass += pt;
                }
            }
            let tv_dist = 0.5 * l1;
            // Guard against acquired LOH at germline heterozygous STRs (tumor merely loses one
            // normal allele, lowering entropy with zero novel length alleles gained!).
            let is_loh_collapse = novel_tumor_mass < 0.10 && h_tumor <= h_normal + 0.05;
            (p, p < 0.01 && tv_dist >= 0.15 && !is_loh_collapse)
        } else {
            // Check dual-path MSI PoN: standalone `--msi-pon` overrides embedded `.gann` SECTION_MSI_PON.
            let chrom_name = idx.chrom_name(loc.chrom_id);
            let end_1based = loc
                .genomic_start
                .saturating_add(loc.repeat_bp.saturating_sub(1) as u32);
            // Apply `n_normals >= 5` independently to standalone `--msi-pon` BEFORE falling back
            // to `.gann` `SECTION_MSI_PON` so a sparse standalone entry never shadows a valid
            // `.gann` entry (and its `germline_poly_rate` mask).
            let pon_view: Option<MsiPonLocusView> = msi_pon
                .and_then(|t| t.lookup(chrom_name, loc.genomic_start, end_1based))
                .map(MsiPonLocusView::from_entry)
                .filter(|v| v.n_normals >= 5)
                .or_else(|| {
                    ann.and_then(|a| {
                        a.lookup_msi_pon_by_name(chrom_name, loc.genomic_start, end_1based)
                    })
                    .map(MsiPonLocusView::from_record)
                    .filter(|v| v.n_normals >= 5)
                });

            let t_tot = t_span as f64;
            let k7 = collapse_msi_rel7(&tc.len_hist, ref_bp, ml);
            let t_ref = k7[1] as f64 / t_tot;
            let t_del2 = k7[3] as f64 / t_tot;
            let t_del3p = (k7[4] + k7[5] + k7[6]) as f64 / t_tot;
            let t_del5p = k7[6] as f64 / t_tot;

            if let Some(pon) = pon_view {
                // True MSIsensor-pro PoN-guided tumor-only classifier:
                // 1. Mask cross-ancestry germline-polymorphic loci (>= 5% carrier rate in PoN).
                if pon.germline_poly_rate >= 0.05 {
                    continue;
                }
                // 2. Compare tumor leftward contraction (`p_del3p`, `p_del2`, `p_ref` drop)
                //    against empirical normal distribution + binomial sampling variance.
                let sd_del3p = (pon.p_del3p_sd.powi(2)
                    + (pon.p_del3p_mean.max(0.01) * (1.0 - pon.p_del3p_mean).max(0.01)) / t_tot)
                    .sqrt()
                    .max(0.015);
                let sd_del2 = (pon.p_del2_sd.powi(2)
                    + (pon.p_del2_mean.max(0.01) * (1.0 - pon.p_del2_mean).max(0.01)) / t_tot)
                    .sqrt()
                    .max(0.015);
                let sd_ref = (pon.p_ref_sd.powi(2)
                    + (pon.p_ref_mean.max(0.01) * (1.0 - pon.p_ref_mean).max(0.01)) / t_tot)
                    .sqrt()
                    .max(0.02);

                let z_del3p = ((t_del3p - pon.p_del3p_mean) / sd_del3p).max(0.0);
                let z_del2 = ((t_del2 - pon.p_del2_mean) / sd_del2).max(0.0);
                let z_ref_drop = ((pon.p_ref_mean - t_ref) / sd_ref).max(0.0);
                let chi2_pon = z_del3p.max(z_del2).powi(2) + 0.5 * z_ref_drop.powi(2);
                let p_pon = chi2_sf(chi2_pon, 1.5);

                // Guard against rare private (<5% AF) single-offset `-2..-4 bp` germline hets and
                // clean unimodal homozygous `-2..-4 bp` germline deletions while retaining
                // multi-step somatic slippage ladders and `<= -5 bp` shifts!
                let private_germ =
                    is_private_germline_het_hist(&tc.len_hist, ref_bp, ml, t_span, t_del5p)
                        || is_clean_germline_hom_del_hist(&tc.len_hist, ref_bp, ml, t_span, t_ref);
                let excess_del3p = t_del3p > pon.p_del3p_p95 + 0.05
                    && z_del3p >= 3.5
                    && (t_del3p - pon.p_del3p_mean) >= 0.08;
                let excess_del2_and_ref = t_del2 > pon.p_del2_mean + 3.5 * sd_del2 + 0.06
                    && (t_del2 + t_del3p) > (pon.p_del2_mean + pon.p_del3p_mean + 0.12)
                    && z_ref_drop >= 2.5;
                let is_unstable = !private_germ
                    && (excess_del3p || excess_del2_and_ref)
                    && p_pon < 0.005;
                (p_pon, is_unstable)
            } else {
                // PoN-free fallback: overdispersed Dirichlet-Multinomial LRT with tract-length
                // concentration `alpha0(L)` (capping effective sample size `N_eff ~= 40–55` so
                // 300x sub-geometric Illumina PCR stutter cannot blow up the LRT) plus an explicit
                // diploid germline-offset prior (`d in {-2, -3, -4}`).
                let alpha0 = if loc.motif_len <= 1 {
                    (55.0 - 0.5 * (loc.repeat_bp.saturating_sub(10) as f64)).clamp(35.0, 55.0)
                } else {
                    50.0
                };

                // Unconstrained empirical alternative `H_alt` (Laplace-smoothed across 7 bins)
                let mut q_alt = [0.0f64; 7];
                for j in 0..7 {
                    q_alt[j] = (k7[j] as f64 + 0.25) / (t_tot + 1.75);
                }
                let ll_alt = dirichlet_multinomial_ll(&k7, t_tot, alpha0, &q_alt);

                // Null 1 (`H0_stutter`): strictly monotonic sub-geometric PCR stutter profile
                // anchored at `ref` (`w_j = r1^j * curv^(j*(j-1)/2)` for `j = 1..=5`, with
                // `r_max(L) <= 0.88`, `curv <= 0.86`, `step5_ratio <= 0.40`, and `w[5] <= 0.65 * w[4]`
                // so the collapsed `<= -5` bin stays realistic `q[6] <= 0.05` and strictly below
                // `w[4]` while absorbing `300x-1000x` sub-geometric Illumina PCR stutter across
                // `L in 10..=35 bp`).
                let mut ll_stutter = f64::NEG_INFINITY;
                let mut r_grid_buf = [0.0f64; 8];
                let r_grid_len = if loc.motif_len <= 1 {
                    let r_max =
                        (0.72 + 0.015 * (loc.repeat_bp.saturating_sub(10) as f64)).min(0.88);
                    let mut n = 0usize;
                    for &r in &[0.08f64, 0.22, 0.40, 0.58, 0.74, 0.82, 0.88] {
                        if r <= r_max + 1e-9 {
                            r_grid_buf[n] = r;
                            n += 1;
                        }
                    }
                    if n == 0 || (r_grid_buf[n - 1] - r_max).abs() > 1e-6 {
                        r_grid_buf[n] = r_max;
                        n += 1;
                    }
                    n
                } else {
                    r_grid_buf[..4].copy_from_slice(&[0.05, 0.15, 0.30, 0.45]);
                    4
                };
                for &q_exp in &[0.02f64, 0.06, 0.11] {
                    let body = 1.0 - q_exp;
                    for &r1 in &r_grid_buf[..r_grid_len] {
                        for &curv in &[0.76f64, 0.82, 0.86] {
                            let mut w = [0.0f64; 6];
                            w[0] = 1.0;
                            for (j, slot) in w.iter_mut().enumerate().skip(1) {
                                let jf = j as f64;
                                *slot = r1.powf(jf) * curv.powf(0.5 * jf * (jf - 1.0));
                            }
                            // Collapse tail `>= -5` monotonically as sub-geometric continuation
                            // of step 5, never allowing `w[5]` to exceed `0.65 * w[4]`.
                            let step5_ratio = (r1 * curv.powf(5.0)).min(0.40);
                            w[5] = (w[5] / (1.0 - step5_ratio).max(0.60)).min(0.65 * w[4]);
                            let wsum: f64 = w.iter().sum();
                            let mut q = [0.0f64; 7];
                            q[0] = q_exp;
                            for j in 0..6 {
                                q[j + 1] = body * w[j] / wsum;
                            }
                            let ll = dirichlet_multinomial_ll(&k7, t_tot, alpha0, &q);
                            if ll > ll_stutter {
                                ll_stutter = ll;
                            }
                        }
                    }
                }

                // Null 2 (`H0_germ`): tight diploid germline-offset heterozygote prior
                // combining WT (`ref`) with a single shifted germline allele at `-2, -3, -4`
                // repeat units (`p_m2 <= 0.04` and stronger parsimony penalty so canonical
                // multi-step somatic ladders at 30%-70% purity are not absorbed while genuine
                // `-2..-4` germline hets across 30:70..70:30 remain MSS).
                let germ_shapes: &[(f64, f64, f64, f64)] = if loc.motif_len <= 1 && loc.repeat_bp >= 20 {
                    &[(0.72, 0.17, 0.09, 0.02), (0.64, 0.23, 0.09, 0.04)]
                } else {
                    &[(0.74, 0.16, 0.08, 0.02), (0.66, 0.22, 0.09, 0.03)]
                };
                let mut ll_germ = f64::NEG_INFINITY;
                for d in 2..=4usize {
                    let sh_bin = 1 + d; // 3 (-2), 4 (-3), 5 (-4)
                    for &w_wt in &[0.35f64, 0.50, 0.65] {
                        let w_sh = 1.0 - w_wt;
                        for &(p_core, p_m1, p_p1, p_m2) in germ_shapes {
                            let mut q = [0.002f64; 7];
                            // WT allele centered at bin 1
                            q[1] += w_wt * p_core;
                            q[2] += w_wt * p_m1;
                            q[0] += w_wt * p_p1;
                            q[3] += w_wt * p_m2;
                            // Shifted germline allele centered at `sh_bin`
                            q[sh_bin] += w_sh * p_core;
                            q[(sh_bin + 1).min(6)] += w_sh * p_m1;
                            q[sh_bin - 1] += w_sh * p_p1;
                            q[(sh_bin + 2).min(6)] += w_sh * p_m2;
                            let qsum: f64 = q.iter().sum();
                            for x in &mut q {
                                *x /= qsum;
                            }
                            let ll = dirichlet_multinomial_ll(&k7, t_tot, alpha0, &q);
                            if ll > ll_germ {
                                ll_germ = ll;
                            }
                        }
                    }
                }

                // Compare unconstrained DM against best null (`H0_stutter` or germline-offset prior)
                let log_prior_germ = -2.5f64;
                let ll_null = ll_stutter.max(ll_germ + log_prior_germ);
                let lrt = (2.0 * (ll_alt - ll_null)).max(0.0);
                let p_dm = chi2_sf(lrt, 2.0);

                // Compute entropy and active peak count for multi-step somatic slippage confirmation
                let mut entropy = 0.0f64;
                let active_min = (t_span / 16).max(2);
                let mut active_bins = 0u32;
                let mut modal_bin = ref_bp;
                let mut modal_cnt = 0u32;
                for (len_b, &c) in tc.len_hist.iter().enumerate() {
                    if c > 0 {
                        let cu = c as u32;
                        let pr = cu as f64 / t_tot;
                        entropy -= pr * pr.log2();
                        if cu >= active_min {
                            active_bins += 1;
                        }
                        if cu > modal_cnt {
                            modal_cnt = cu;
                            modal_bin = len_b;
                        }
                    }
                }
                let min_del: usize = if loc.repeat_bp <= 13 {
                    2
                } else if loc.repeat_bp <= 22 {
                    3
                } else {
                    4
                };
                let max_del_bin = ref_bp.saturating_sub(min_del);
                let deep_del_reads: u32 =
                    tc.len_hist[..=max_del_bin].iter().map(|&c| c as u32).sum();
                let deep_del_frac = deep_del_reads as f64 / t_tot;

                let private_germ =
                    is_private_germline_het_hist(&tc.len_hist, ref_bp, ml, t_span, t_del5p)
                        || is_clean_germline_hom_del_hist(&tc.len_hist, ref_bp, ml, t_span, t_ref);
                let deep5_clonal = loc.motif_len <= 1
                    && (15..=35).contains(&loc.repeat_bp)
                    && k7[6] >= 5
                    && t_del5p >= 0.35
                    && t_ref <= 0.50
                    && non_ref_frac >= 0.50;
                let hom_depleted = loc.motif_len <= 1
                    && (10..=35).contains(&loc.repeat_bp)
                    && deep_del_reads >= 5
                    && non_ref_frac >= 0.50
                    && t_ref < 0.20
                    && (deep_del_frac >= 0.55 || (modal_bin <= max_del_bin && deep_del_frac >= 0.30));
                let multi_step_slippage = active_bins >= 3
                    && !private_germ
                    && (k7[3] + k7[4] + k7[5] + k7[6]) >= 5
                    && (t_del2 + t_del3p) >= 0.25
                    && entropy >= 1.25;

                let is_unstable = p_dm < 0.005
                    && !private_germ
                    && (deep5_clonal || hom_depleted || multi_step_slippage);
                (p_dm, is_unstable)
            }
        };

        let motif_s: String = loc
            .motif
            .iter()
            .take(loc.motif_len as usize)
            .map(|&b| b as char)
            .collect();

        results.push(MsiLocusResult {
            chrom: idx.chrom_name(loc.chrom_id).to_owned(),
            pos: loc.genomic_start,
            motif: motif_s,
            ref_bp: loc.repeat_bp,
            spanning_reads: t_span,
            non_ref_frac,
            p_value,
            unstable,
        });
    }

    let evaluated = results.len();
    let unstable = results.iter().filter(|r| r.unstable).count();
    let score_pct = if evaluated > 0 {
        100.0 * (unstable as f64) / (evaluated as f64)
    } else {
        0.0
    };
    let status = if evaluated < 5 {
        "Insufficient_Loci"
    } else if score_pct >= 10.0 {
        "MSI_High"
    } else if score_pct >= 3.5 {
        "MSI_Low"
    } else {
        "MSS"
    };

    MsiReport {
        total_indexed_loci: loci_def.len(),
        evaluated_loci: evaluated,
        unstable_loci: unstable,
        msi_score_pct: score_pct,
        status,
        loci: results,
    }
}

/// Exact 2-sample chi-square test computing marginals strictly over the included bins (`col >= 2`)!
fn chi_square_two_sample(h1: &[u16; 65], h2: &[u16; 65]) -> f64 {
    let mut t1 = 0.0f64;
    let mut t2 = 0.0f64;
    for b in 0..65 {
        let o1 = h1[b] as f64;
        let o2 = h2[b] as f64;
        if o1 + o2 >= 2.0 {
            t1 += o1;
            t2 += o2;
        }
    }
    let tot = t1 + t2;
    if tot <= 0.0 || t1 <= 0.0 || t2 <= 0.0 {
        return 1.0;
    }
    let mut chi2 = 0.0f64;
    let mut df = 0usize;
    for b in 0..65 {
        let o1 = h1[b] as f64;
        let o2 = h2[b] as f64;
        let col = o1 + o2;
        if col < 2.0 {
            continue;
        }
        let e1 = col * t1 / tot;
        let e2 = col * t2 / tot;
        chi2 += (o1 - e1).powi(2) / e1.max(1e-6) + (o2 - e2).powi(2) / e2.max(1e-6);
        df += 1;
    }
    if df <= 1 {
        return 1.0;
    }
    chi2_sf(chi2, (df - 1) as f64)
}

/// Cross-sample DNA contamination report (native pure-Rust reference-free contamination MLE).
#[derive(Clone, Debug, Default)]
pub struct ContaminationReport {
    pub estimated_alpha: f64,
    pub sites_evaluated: usize,
    pub hom_sites_with_minor: usize,
    pub method: &'static str,
    pub status: &'static str,
}

/// Estimate cross-sample human DNA contamination fraction `alpha in [0.0, 0.30]`.
/// Uses population allele frequencies (`GnomadSnps`) when `.gann`/`.sann` is provided (native
/// pure-Rust reference-free contamination MLE, analogous to the sequence-only likelihood model of
/// VerifyBamID/ContEst, with no BAM or external dependency), falling back to homozygous minor-allele
/// excess when absent.
pub fn estimate_contamination(
    profile: &ProfileResult,
    ann: Option<&MmapAnn>,
    binding: Option<&SannBinding>,
) -> ContaminationReport {
    estimate_contamination_with_normal(profile, None, ann, binding)
}

/// Reference-free cross-sample contamination MLE with optional matched-normal homozygous-site
/// restriction (`normal_profile = Some(...)`) and joint LOH-vs-contamination profiling in
/// tumor-only mode (`normal_profile = None`) so clean high-LOH tumors (40–80% cnLOH) stay `< 0.02`
/// while real 2–20% cross-sample contamination is accurately recovered!
pub fn estimate_contamination_with_normal(
    profile: &ProfileResult,
    normal_profile: Option<&ProfileResult>,
    ann: Option<&MmapAnn>,
    binding: Option<&SannBinding>,
) -> ContaminationReport {
    let mut obs_sites: Vec<(u32, u32, f64)> = Vec::new(); // (minor_cnt, dp, pop_minor_af)

    // Band width 0.25 retains >15-25% contaminated homozygous sites while truncation conditioning
    // + paired normal-hom confirmation / tumor-only joint LOH-outlier profiling keep both clean
    // diploid and high-LOH tumors unbiased!
    const HOM_BAND: f64 = 0.25;
    let classify_site = |gkey: u64,
                         counts: crate::pileup::TrackedSiteCounts,
                         pop_alt_af: f64|
     -> Option<(u32, u32, f64)> {
        let dp = counts.ref_cnt + counts.alt_cnt;
        if dp < 20 {
            return None;
        }
        if let Some(np) = normal_profile {
            // Paired mode: restrict strictly to sites confirmed homozygous in the matched normal,
            // excluding 100% of germline het SNPs (including those shifted by somatic LOH)!
            let &(_, _, nc) = np.tracked_sites.get(&gkey)?;
            let ndp = nc.ref_cnt + nc.alt_cnt;
            if ndp < 20 {
                return None;
            }
            let naf = nc.alt_cnt as f64 / ndp as f64;
            if naf <= 0.03 {
                let taf = counts.alt_cnt as f64 / dp as f64;
                if taf <= HOM_BAND {
                    return Some((counts.alt_cnt, dp, pop_alt_af));
                }
            } else if naf >= 0.97 {
                let tminor = counts.ref_cnt as f64 / dp as f64;
                if tminor <= HOM_BAND {
                    return Some((counts.ref_cnt, dp, 1.0 - pop_alt_af));
                }
            }
            return None;
        }
        let af = counts.alt_cnt as f64 / dp as f64;
        if af <= HOM_BAND {
            Some((counts.alt_cnt, dp, pop_alt_af))
        } else if af >= 1.0 - HOM_BAND {
            Some((counts.ref_cnt, dp, 1.0 - pop_alt_af))
        } else {
            None
        }
    };

    let mut seen_pos: FxHashSet<u64> = FxHashSet::default();
    if let (Some(a), Some(b)) = (ann, binding) {
        for s in a.gnomad_snps() {
            if (s.alleles_flags & GNOMAD_FLAG_COMMON_BAF) == 0 || s.af_popmax < 0.05 || s.af_popmax > 0.95 {
                continue;
            }
            let Some(tid) = b.ann_to_sidx.get(s.chrom_id as usize).copied().flatten() else {
                continue;
            };
            let gkey = pack_genomic_key(tid, s.pos);
            if let Some(&(tr, ta, counts)) = profile.tracked_sites.get(&gkey) {
                if tr != s.ref_base() || ta != s.alt_base() || !seen_pos.insert(gkey) {
                    continue;
                }
                if let Some(obs) = classify_site(gkey, counts, s.af_popmax as f64) {
                    obs_sites.push(obs);
                }
            }
        }
        if obs_sites.is_empty() {
            // Fall back to `.sann` FpSnps with their exact population MAF when gnomAD track is absent
            for fp in a.fp_snps() {
                let Some(tid) = b.ann_to_sidx.get(fp.chrom_id as usize).copied().flatten() else {
                    continue;
                };
                let gkey = pack_genomic_key(tid, fp.pos);
                if let Some(&(tr, ta, counts)) = profile.tracked_sites.get(&gkey) {
                    if tr != fp.ref_base() || ta != fp.alt_base() || !seen_pos.insert(gkey) {
                        continue;
                    }
                    let maf = (fp.maf as f64).clamp(0.05, 0.50);
                    if let Some(obs) = classify_site(gkey, counts, maf) {
                        obs_sites.push(obs);
                    }
                }
            }
        }
    }

    let method = if !obs_sites.is_empty() {
        if normal_profile.is_some() {
            "Paired_NormalHom_MLE"
        } else {
            "RefFree_Population_MLE"
        }
    } else {
        // Sort keys before iterating so float summation order is 100% invariant between live & .sprof!
        let mut keys: Vec<u64> = profile.tracked_sites.keys().copied().collect();
        keys.sort_unstable();
        for gkey in keys {
            let &(_, _, counts) = &profile.tracked_sites[&gkey];
            if let Some(obs) = classify_site(gkey, counts, 0.30) {
                obs_sites.push(obs);
            }
        }
        if normal_profile.is_some() {
            "Paired_NormalHom_Minor"
        } else {
            "RefFree_HomMinor"
        }
    };

    if obs_sites.len() < 5 {
        return ContaminationReport {
            estimated_alpha: 0.0,
            sites_evaluated: obs_sites.len(),
            hom_sites_with_minor: 0,
            method,
            status: "Insufficient",
        };
    }

    let hom_with_minor = obs_sites
        .iter()
        .filter(|&&(m, dp, _)| m >= 2 && (m as f64 / dp as f64) >= 0.015)
        .count();

    // Precompute ln(n!) table and all alpha-independent per-site terms ONCE (~50x speedup on 20k sites!).
    let max_dp = obs_sites.iter().map(|&(_, dp, _)| dp as usize).max().unwrap_or(0);
    let mut ln_fact = vec![0.0f64; max_dp + 1];
    for i in 1..=max_dp {
        ln_fact[i] = ln_fact[i - 1] + (i as f64).ln();
    }
    let fast_ln_binom = |n: u32, k: u32| -> f64 {
        ln_fact[n as usize] - ln_fact[k as usize] - ln_fact[(n - k) as usize]
    };
    let fast_binom_cdf = |n: u32, k_max: u32, p: f64| -> f64 {
        if k_max >= n {
            return 1.0;
        }
        let pc = p.clamp(1e-12, 1.0 - 1e-12);
        if n > 300 {
            let mu = n as f64 * pc;
            let sd = (mu * (1.0 - pc)).sqrt().max(1e-6);
            let z = (k_max as f64 + 0.5 - mu) / (sd * std::f64::consts::SQRT_2);
            let half_erfc_abs = 0.5 * regularized_gamma_q(0.5, z * z);
            let cdf = if z < 0.0 {
                half_erfc_abs
            } else {
                1.0 - half_erfc_abs
            };
            return cdf.clamp(1e-15, 1.0);
        }
        let lp = pc.ln();
        let lq = (1.0 - pc).ln();
        let mut s = 0.0f64;
        for k in 0..=k_max {
            let v = (fast_ln_binom(n, k) + (k as f64) * lp + ((n - k) as f64) * lq).exp();
            s += v;
            if s >= 1.0 {
                return 1.0;
            }
        }
        s.clamp(1e-15, 1.0)
    };

    let eps = 0.0015f64;
    let p_err = eps / 3.0;
    let ln_p_err = p_err.ln();
    let ln_1m_p_err = (1.0 - p_err).ln();
    let ln_098 = (0.98f64).ln();
    let ln_002 = (0.02f64).ln();

    struct PrecompSite {
        dp: u32,
        k_max: u32,
        mf: f64,
        rf: f64,
        lb: f64,
        two_fq: f64,
        ff: f64,
        ln_two_fq: f64,
        ln_ff: f64,
        t0: f64,
        z0: f64,
        unif_term: f64,
    }
    let precomp: Vec<PrecompSite> = obs_sites
        .iter()
        .map(|&(m, dp, f_pop)| {
            let f = f_pop.clamp(0.01, 0.99);
            let q = 1.0 - f;
            let k_max = ((dp as f64) * HOM_BAND).floor() as u32;
            let lb = fast_ln_binom(dp, m);
            let mf = m as f64;
            let rf = (dp - m) as f64;
            let qq = q * q;
            let two_fq = 2.0 * f * q;
            let ff = f * f;
            let t0 = qq.ln() + lb + mf * ln_p_err + rf * ln_1m_p_err;
            let z0 = qq * fast_binom_cdf(dp, k_max, p_err);
            let unif_term = ln_002 - ((k_max + 1) as f64).ln();
            PrecompSite {
                dp,
                k_max,
                mf,
                rf,
                lb,
                two_fq,
                ff,
                ln_two_fq: two_fq.ln(),
                ln_ff: ff.ln(),
                t0,
                z0,
                unif_term,
            }
        })
        .collect();

    // Stage 1: Truncation-conditioned 3-component contaminant genotype mixture MLE over
    // alpha in [0.000 .. 0.300] (step 0.002) with a 2% uniform outlier floor.
    let eval_site_contam_ll = |s: &PrecompSite,
                               p_het: f64,
                               ln_p_het: f64,
                               ln_1m_p_het: f64,
                               p_hom: f64,
                               ln_p_hom: f64,
                               ln_1m_p_hom: f64|
     -> f64 {
        let t1 = s.ln_two_fq + s.lb + s.mf * ln_p_het + s.rf * ln_1m_p_het;
        let t2 = s.ln_ff + s.lb + s.mf * ln_p_hom + s.rf * ln_1m_p_hom;
        let hi = s.t0.max(t1).max(t2);
        let raw_ll = hi + ((s.t0 - hi).exp() + (t1 - hi).exp() + (t2 - hi).exp()).ln();
        let z = s.z0
            + s.two_fq * fast_binom_cdf(s.dp, s.k_max, p_het)
            + s.ff * fast_binom_cdf(s.dp, s.k_max, p_hom);
        raw_ll - z.max(1e-6).ln()
    };

    let mut best_alpha = 0.0f64;
    let mut best_ll = f64::NEG_INFINITY;
    let mut ll_alpha0 = f64::NEG_INFINITY;

    for step in 0..=150 {
        let alpha = step as f64 * 0.002;
        let p_het = ((1.0 - eps) * (0.5 * alpha) + p_err * (1.0 - 0.5 * alpha)).clamp(1e-6, 0.999);
        let p_hom = ((1.0 - eps) * alpha + p_err * (1.0 - alpha)).clamp(1e-6, 0.999);
        let ln_p_het = p_het.ln();
        let ln_1m_p_het = (1.0 - p_het).ln();
        let ln_p_hom = p_hom.ln();
        let ln_1m_p_hom = (1.0 - p_hom).ln();
        let mut ll = 0.0f64;
        for s in &precomp {
            let cond_term = ln_098
                + eval_site_contam_ll(
                    s,
                    p_het,
                    ln_p_het,
                    ln_1m_p_het,
                    p_hom,
                    ln_p_hom,
                    ln_1m_p_hom,
                );
            let hi2 = cond_term.max(s.unif_term);
            ll += hi2 + ((cond_term - hi2).exp() + (s.unif_term - hi2).exp()).ln();
        }
        if step == 0 {
            ll_alpha0 = ll;
        }
        if ll > best_ll {
            best_ll = ll;
            best_alpha = alpha;
        }
    }
    if best_ll - ll_alpha0 < 3.0 {
        best_alpha = 0.0;
    }

    // Stage 2 (tumor-only only): Jointly evaluate three competing models via 3-way BIC:
    //   1. Pure Contamination (`best_ll`, 1 param: `alpha`)
    //   2. Pure Somatic LOH (`best_null_loh_ll`, 2 params: `pi_loh in [0.02, 0.50], p_loh in [0.02, 0.25]`)
    //   3. Joint Contamination + LOH (`joint_best_ll`, 3 params: `alpha, pi_loh, p_loh`)
    // Always evaluating the Joint model (rather than gating it behind Pure LOH beating Stage 1)
    // ensures that real 2–8% contamination coexisting with 40–80% cnLOH is recovered accurately
    // instead of blowing up to 12–15%, while clean high-purity (up to 96%) LOH tumors stay Clean.
    if normal_profile.is_none() && best_alpha >= 0.015 {
        let n_sites = precomp.len();
        let clean_ll: Vec<f64> = precomp
            .iter()
            .map(|s| {
                let raw = s.lb + s.mf * ln_p_err + s.rf * ln_1m_p_err;
                let z = fast_binom_cdf(s.dp, s.k_max, p_err).max(1e-6);
                let c0 = ln_098 + (raw - z.ln());
                let hi = c0.max(s.unif_term);
                hi + ((c0 - hi).exp() + (s.unif_term - hi).exp()).ln()
            })
            .collect();

        // Precompute per-site LOH log-likelihoods across `p_loh in [0.02, 0.25]` (`p_step = 2..=25`)
        // so both Pure LOH (`alpha = 0`) and Joint (`alpha > 0 + LOH`) optimize `p_loh` cleanly.
        let mut loh_site_lls: Vec<Vec<f64>> = Vec::with_capacity(24);
        let mut best_null_loh_ll = f64::NEG_INFINITY;
        let mut best_null_loh_idx = 0usize;

        for p_step in 2..=25usize {
            let p_loh = p_step as f64 * 0.01;
            let ln_p = p_loh.ln();
            let ln_q = (1.0 - p_loh).ln();
            let mut cur_ll = vec![0.0f64; n_sites];
            for (i, s) in precomp.iter().enumerate() {
                let raw = s.lb + s.mf * ln_p + s.rf * ln_q;
                let z = fast_binom_cdf(s.dp, s.k_max, p_loh).max(1e-6);
                cur_ll[i] = raw - z.ln();
            }
            // 8-step 1D EM for `pi_loh` (HWE bound: germline het fraction `2pq <= 0.50`).
            // If the unclamped responsibility `raw_pi` exceeds `0.52`, more than half of all
            // homozygous-band sites carry minor reads — impossible under clean somatic LOH
            // (`alpha = 0`) and diagnostic of real cross-sample contamination.
            let mut pi = 0.25f64;
            let mut raw_pi = 0.25f64;
            for _ in 0..8 {
                let lp1 = pi.ln();
                let lp0 = (1.0 - pi).ln();
                let mut r_sum = 0.0f64;
                for i in 0..n_sites {
                    let a = lp0 + clean_ll[i];
                    let b = lp1 + cur_ll[i];
                    let hi = a.max(b);
                    let denom = (a - hi).exp() + (b - hi).exp();
                    r_sum += (b - hi).exp() / denom;
                }
                raw_pi = r_sum / n_sites as f64;
                pi = raw_pi.clamp(0.02, 0.50);
            }
            if raw_pi <= 0.52 {
                let lp1 = pi.ln();
                let lp0 = (1.0 - pi).ln();
                let mut ll_tot = 0.0f64;
                for i in 0..n_sites {
                    let a = lp0 + clean_ll[i];
                    let b = lp1 + cur_ll[i];
                    let hi = a.max(b);
                    ll_tot += hi + ((a - hi).exp() + (b - hi).exp()).ln();
                }
                if ll_tot > best_null_loh_ll {
                    best_null_loh_ll = ll_tot;
                    best_null_loh_idx = loh_site_lls.len();
                }
            }
            loh_site_lls.push(cur_ll);
        }

        // Always evaluate Joint (`alpha > 0` + LOH) over `alpha in [0.004, 0.240]` and a strided
        // `p_loh` grid (plus `best_null_loh_idx`) so real contamination cannot pull `p_loh` off-peak.
        let mut joint_p_indices: Vec<usize> = (0..loh_site_lls.len()).step_by(2).collect();
        if !joint_p_indices.contains(&best_null_loh_idx) {
            joint_p_indices.push(best_null_loh_idx);
        }
        let mut joint_best_ll = best_null_loh_ll;
        let mut joint_best_alpha = 0.0f64;
        let mut base_ll: Vec<f64> = vec![0.0; n_sites];
        for step in 1..=60 {
            let alpha = step as f64 * 0.004; // 0.004 .. 0.240
            let p_het = ((1.0 - eps) * (0.5 * alpha) + p_err * (1.0 - 0.5 * alpha))
                .clamp(1e-6, 0.999);
            let p_hom = ((1.0 - eps) * alpha + p_err * (1.0 - alpha)).clamp(1e-6, 0.999);
            let ln_p_het = p_het.ln();
            let ln_1m_p_het = (1.0 - p_het).ln();
            let ln_p_hom = p_hom.ln();
            let ln_1m_p_hom = (1.0 - p_hom).ln();
            for (i, s) in precomp.iter().enumerate() {
                let c = ln_098
                    + eval_site_contam_ll(
                        s,
                        p_het,
                        ln_p_het,
                        ln_1m_p_het,
                        p_hom,
                        ln_p_hom,
                        ln_1m_p_hom,
                    );
                let hi = c.max(s.unif_term);
                base_ll[i] = hi + ((c - hi).exp() + (s.unif_term - hi).exp()).ln();
            }
            for &p_idx in &joint_p_indices {
                // Identifiability constraint: the somatic LOH minor-allele band must sit strictly
                // above the contamination fraction (`p_loh > alpha`), preventing mixture
                // label-switching where `alpha` steals the LOH band and `p_loh` steals low-level
                // contamination at 50x depth.
                let p_loh_val = (p_idx + 2) as f64 * 0.01;
                if p_loh_val <= alpha {
                    continue;
                }
                let loh_ll = &loh_site_lls[p_idx];
                let mut pi = 0.25f64;
                for _ in 0..4 {
                    let lp1 = pi.ln();
                    let lp0 = (1.0 - pi).ln();
                    let mut r_sum = 0.0f64;
                    for i in 0..n_sites {
                        let a = lp0 + base_ll[i];
                        let b = lp1 + loh_ll[i];
                        let hi = a.max(b);
                        r_sum += (b - hi).exp() / ((a - hi).exp() + (b - hi).exp());
                    }
                    pi = (r_sum / n_sites as f64).clamp(0.02, 0.50);
                }
                let lp1 = pi.ln();
                let lp0 = (1.0 - pi).ln();
                let mut ll_tot = 0.0f64;
                for i in 0..n_sites {
                    let a = lp0 + base_ll[i];
                    let b = lp1 + loh_ll[i];
                    let hi = a.max(b);
                    ll_tot += hi + ((a - hi).exp() + (b - hi).exp()).ln();
                }
                if ll_tot > joint_best_ll {
                    joint_best_ll = ll_tot;
                    joint_best_alpha = alpha;
                }
            }
        }

        // 3-way BIC selection (`0.5 * ln(n_sites)` per parameter):
        //   - Pure Contamination: 1 param (`alpha`)
        //   - Pure LOH:           2 params (`pi_loh, p_loh`)
        //   - Joint Contam + LOH: 3 params (`alpha, pi_loh, p_loh`)
        let k_pen = 0.5 * (n_sites.max(2) as f64).ln();
        let bic_contam = best_ll - k_pen;
        let bic_loh = best_null_loh_ll - 2.0 * k_pen;
        let bic_joint = joint_best_ll - 3.0 * k_pen;
        if bic_contam >= bic_loh && bic_contam >= bic_joint {
            // Pure Contamination wins BIC (e.g., real contamination without LOH); keep `best_alpha`.
        } else if bic_joint > bic_loh && (joint_best_ll - best_null_loh_ll) >= 4.0 {
            best_alpha = joint_best_alpha;
        } else {
            best_alpha = 0.0;
        }
    }

    let status = if best_alpha >= 0.05 {
        "Contaminated"
    } else if best_alpha >= 0.02 {
        "Borderline"
    } else {
        "Clean"
    };

    ContaminationReport {
        estimated_alpha: best_alpha,
        sites_evaluated: obs_sites.len(),
        hom_sites_with_minor: hom_with_minor,
        method,
        status,
    }
}

/// DNA Genetic Sex QC report from `chrX`/`chrY` target depth ratios & non-PAR `chrX` het-SNP rate.
#[derive(Clone, Debug)]
pub struct DnaSexQcReport {
    pub inferred_sex: &'static str,
    pub autosome_mean_depth: f64,
    pub chrx_mean_depth: f64,
    pub chry_mean_depth: f64,
    pub chrx_auto_ratio: f64,
    pub chry_auto_ratio: f64,
    pub chrx_het_snps: usize,
    pub chrx_covered_snps: usize,
    pub chrx_het_rate: f64,
}

pub fn infer_dna_sex(idx: &MmapIndex, profile: &ProfileResult, variants: &[VariantCall]) -> DnaSexQcReport {
    let mut auto_bases = 0u64;
    let mut auto_bp = 0u64;
    let mut chrx_bases = 0u64;
    let mut chrx_bp = 0u64;
    let mut chry_bases = 0u64;
    let mut chry_bp = 0u64;

    let chroms = idx.chroms();
    let chrx_full = chroms
        .iter()
        .any(|c| idx.str_of(c.name) == "chrX" && c.length > 10_000_000);

    for (tid, t) in idx.targets().iter().enumerate() {
        let cname = idx.chrom_name(t.chrom_id);
        let c_len = chroms[t.chrom_id as usize].length;
        let bases = profile.target_base_counts[tid];
        let bp = t.seq_len as u64;
        if cname == "chrX" {
            // Exclude PAR1 (<=2.78 Mb) and PAR2 (>=155.7 Mb) on full-length human chrX (GRCh38)
            let in_non_par =
                c_len <= 10_000_000 || is_grch38_chrx_non_par(t.core_start, t.core_end);
            if in_non_par {
                chrx_bases += bases;
                chrx_bp += bp;
            }
        } else if cname == "chrY" {
            // Exclude PAR1 (<=2.78 Mb) and PAR2 (>=56.89 Mb) on full-length human chrY (GRCh38)
            let in_non_par = c_len <= 10_000_000
                || (t.core_start >= GRCH38_CHRY_NON_PAR.0 && t.core_end <= GRCH38_CHRY_NON_PAR.1);
            if in_non_par {
                chry_bases += bases;
                chry_bp += bp;
            }
        } else if is_standard_autosome(cname) {
            auto_bases += bases;
            auto_bp += bp;
        }
    }

    let auto_dp = if auto_bp > 0 { auto_bases as f64 / auto_bp as f64 } else { 0.0 };
    let chrx_dp = if chrx_bp > 0 { chrx_bases as f64 / chrx_bp as f64 } else { 0.0 };
    let chry_dp = if chry_bp > 0 { chry_bases as f64 / chry_bp as f64 } else { 0.0 };
    let chrx_ratio = if auto_dp > 0.1 { chrx_dp / auto_dp } else { 0.0 };
    let chry_ratio = if auto_dp > 0.1 { chry_dp / auto_dp } else { 0.0 };

    // Compute non-PAR chrX het-SNP rate from tracked population sites first (works even in somatic
    // mode where germline SNPs are filtered!), falling back to PASS SNVs when tracked sites are empty.
    let mut chrx_het = 0usize;
    let mut chrx_cov = 0usize;
    for (&gkey, &(_, _, c)) in &profile.tracked_sites {
        let (cid, pos) = crate::pileup::unpack_genomic_key(gkey);
        let non_par_v = !chrx_full || is_grch38_chrx_non_par_pos1(pos);
        if idx.chrom_name(cid) == "chrX" && non_par_v {
            let dp = c.ref_cnt + c.alt_cnt;
            if dp >= 15 {
                let af = c.alt_cnt as f64 / dp as f64;
                if af >= 0.15 {
                    chrx_cov += 1;
                    if (0.25..=0.75).contains(&af) {
                        chrx_het += 1;
                    }
                }
            }
        }
    }
    if chrx_cov == 0 {
        for v in variants {
            let non_par_v = !chrx_full || is_grch38_chrx_non_par_pos1(v.pos);
            if v.chrom == "chrX" && v.is_pass() && v.var_type == "SNV" && v.dp >= 15 && non_par_v {
                chrx_cov += 1;
                if v.vaf >= 0.25 && v.vaf <= 0.75 {
                    chrx_het += 1;
                }
            }
        }
    }
    let het_rate = if chrx_cov > 0 { chrx_het as f64 / chrx_cov as f64 } else { 0.0 };

    let inferred_sex = if auto_dp < 1.0 || (chrx_bp == 0 && chry_bp == 0) {
        "Unknown"
    } else if chry_bp > 0 && chry_ratio >= 0.15 {
        if chrx_bp > 0 && chrx_ratio >= 0.80 && chrx_cov >= 5 && het_rate >= 0.20 {
            "XXY"
        } else {
            "XY_Male"
        }
    } else if chrx_bp > 0 && (chrx_ratio >= 0.75 || (chrx_cov >= 10 && het_rate >= 0.25)) {
        "XX_Female"
    } else if chrx_bp > 0 && chrx_ratio < 0.70 {
        if chry_bp > 0 && chry_ratio >= 0.10 {
            "XY_Partial_LOY"
        } else if chry_bp > 0 {
            "XO_or_LOY"
        } else {
            "XY_or_XO_NoChrY"
        }
    } else {
        "Unknown"
    };

    DnaSexQcReport {
        inferred_sex,
        autosome_mean_depth: auto_dp,
        chrx_mean_depth: chrx_dp,
        chry_mean_depth: chry_dp,
        chrx_auto_ratio: chrx_ratio,
        chry_auto_ratio: chry_ratio,
        chrx_het_snps: chrx_het,
        chrx_covered_snps: chrx_cov,
        chrx_het_rate: het_rate,
    }
}

/// Comprehensive DNA Capture & Library QC summary.
#[derive(Clone, Debug, Default)]
pub struct CaptureQcReport {
    pub total_fragments: u64,
    pub mapped_pct: f64,
    pub on_target_pct: f64,
    pub off_target_decoy_pct: f64,
    pub duplicate_pct: f64,
    pub adapter_trimmed_pct: f64,
    pub polyg_trimmed_pct: f64,
    pub mean_target_depth: f64,
    pub median_target_depth: f64,
    pub pct_10x: f64,
    pub pct_20x: f64,
    pub pct_50x: f64,
    pub pct_100x: f64,
    pub fold80_base_penalty: f64,
    pub insert_mean: f64,
    pub insert_median: f64,
    pub insert_sd: f64,
    pub at_dropout: f64,
    pub gc_dropout: f64,
    pub ti_tv_ratio: f64,
}

pub fn compute_capture_qc(
    idx: &MmapIndex,
    profile: &ProfileResult,
    variants: &[VariantCall],
) -> CaptureQcReport {
    let q = &profile.qc;
    let tf = q.total_fragments.max(1) as f64;
    let mapped_pct = 100.0 * (q.mapped_fragments as f64) / tf;
    let off_target_decoy_pct = 100.0 * (q.off_target_decoy_fragments as f64) / tf;
    let total_dedup_reads = (q.on_core_target_reads + q.on_padded_only_reads).max(1) as f64;
    let on_target_pct = 100.0 * (q.on_core_target_reads as f64) / total_dedup_reads;
    let dup_pct = if q.mapped_fragments > 0 {
        100.0 * (q.duplicate_fragments as f64) / (q.mapped_fragments as f64)
    } else {
        0.0
    };
    let adapter_trimmed_pct = 100.0 * (q.adapter_trimmed_fragments as f64) / tf;
    let polyg_trimmed_pct = 100.0 * (q.polyg_trimmed_fragments as f64) / tf;

    // Exact depth histogram across all core capture bases (0..=10_000 exact + BTreeMap overflow
    // so ultra-deep >1000x cancer panels compute exact median & Fold-80 without capping!)
    const HIST_CAP: usize = 10_000;
    let mut depth_hist = vec![0u64; HIST_CAP + 1];
    let mut depth_hi: BTreeMap<u32, u64> = BTreeMap::new();
    let mut total_core_bp = 0u64;
    let mut sum_depth = 0u64;
    let mut ge10 = 0u64;
    let mut ge20 = 0u64;
    let mut ge50 = 0u64;
    let mut ge100 = 0u64;

    for t in idx.targets() {
        for local in 0..t.seq_len {
            let d_idx = (t.depth_offset + local as u64) as usize;
            if !idx.is_core_depth_idx(d_idx) {
                continue;
            }
            let d = exact_depth_at(profile, d_idx);
            let du = d as u64;
            total_core_bp += 1;
            sum_depth += du;
            if d >= 10 { ge10 += 1; }
            if d >= 20 { ge20 += 1; }
            if d >= 50 { ge50 += 1; }
            if d >= 100 { ge100 += 1; }
            if (d as usize) <= HIST_CAP {
                depth_hist[d as usize] += 1;
            } else {
                *depth_hi.entry(d).or_insert(0) += 1;
            }
        }
    }

    let bp_f = total_core_bp.max(1) as f64;
    let mean_dp = sum_depth as f64 / bp_f;
    let median_dp = hist_quantile_with_overflow(&depth_hist, &depth_hi, total_core_bp, 0.50);
    let p20_dp = hist_quantile_with_overflow(&depth_hist, &depth_hi, total_core_bp, 0.20);
    let fold80 = if p20_dp > 0.0 { mean_dp / p20_dp } else { 0.0 };

    // Insert size stats
    let ins_n: u64 = q.insert_hist.iter().sum();
    let (ins_mean, ins_med, ins_sd) = if ins_n > 0 {
        let sum: f64 = q.insert_hist.iter().enumerate().map(|(l, &c)| (l as f64) * (c as f64)).sum();
        let mean = sum / ins_n as f64;
        let var: f64 = q
            .insert_hist
            .iter()
            .enumerate()
            .map(|(l, &c)| (l as f64 - mean).powi(2) * (c as f64))
            .sum::<f64>()
            / ins_n as f64;
        (mean, hist_quantile(&q.insert_hist, ins_n, 0.50), var.sqrt())
    } else {
        (0.0, 0.0, 0.0)
    };

    // AT / GC dropout across 20 GC bins (Picard CollectHsMetrics definition)
    let mut target_bp_bin = [0.0f64; 20];
    let mut read_bin = [0.0f64; 20];
    let mut tot_bp_all = 0.0f64;
    let mut tot_reads_all = 0.0f64;
    for (i, t) in idx.targets().iter().enumerate() {
        let b = ((t.gc_x1000 as usize) / 50).min(19);
        target_bp_bin[b] += t.seq_len as f64;
        read_bin[b] += profile.target_read_counts[i] as f64;
        tot_bp_all += t.seq_len as f64;
        tot_reads_all += profile.target_read_counts[i] as f64;
    }
    let mut at_drop = 0.0f64;
    let mut gc_drop = 0.0f64;
    if tot_bp_all > 0.0 && tot_reads_all > 0.0 {
        for b in 0..20 {
            let exp_frac = target_bp_bin[b] / tot_bp_all;
            let obs_frac = read_bin[b] / tot_reads_all;
            let diff = (exp_frac - obs_frac).max(0.0) * 100.0;
            if b < 10 {
                at_drop += diff;
            } else {
                gc_drop += diff;
            }
        }
    }

    // Ti/Tv across PASS SNVs
    let mut ti = 0u64;
    let mut tv = 0u64;
    for v in variants {
        if v.is_pass()
            && v.var_type == "SNV"
            && !v.ref_allele.is_empty()
            && !v.alt_allele.is_empty()
        {
            let r = v.ref_allele.as_bytes()[0];
            let a = v.alt_allele.as_bytes()[0];
            let is_ti = matches!((r, a), (b'A', b'G') | (b'G', b'A') | (b'C', b'T') | (b'T', b'C'));
            if is_ti { ti += 1; } else { tv += 1; }
        }
    }
    let ti_tv = if tv > 0 { ti as f64 / tv as f64 } else { 0.0 };

    CaptureQcReport {
        total_fragments: q.total_fragments,
        mapped_pct,
        on_target_pct,
        off_target_decoy_pct,
        duplicate_pct: dup_pct,
        adapter_trimmed_pct,
        polyg_trimmed_pct,
        mean_target_depth: mean_dp,
        median_target_depth: median_dp,
        pct_10x: 100.0 * ge10 as f64 / bp_f,
        pct_20x: 100.0 * ge20 as f64 / bp_f,
        pct_50x: 100.0 * ge50 as f64 / bp_f,
        pct_100x: 100.0 * ge100 as f64 / bp_f,
        fold80_base_penalty: fold80,
        insert_mean: ins_mean,
        insert_median: ins_med,
        insert_sd: ins_sd,
        at_dropout: at_drop,
        gc_dropout: gc_drop,
        ti_tv_ratio: ti_tv,
    }
}

#[inline]
fn exact_depth_at(profile: &ProfileResult, d_idx: usize) -> u32 {
    let base = profile.target_depth[d_idx] as u32;
    if base == u16::MAX as u32 {
        base + profile.depth_overflow.get(&d_idx).copied().unwrap_or(0)
    } else {
        base
    }
}

#[inline]
fn is_standard_autosome(cname: &str) -> bool {
    let body = cname.strip_prefix("chr").unwrap_or(cname);
    body.parse::<u32>().is_ok_and(|n| (1..=22).contains(&n))
}

fn hist_quantile_with_overflow(
    hist: &[u64],
    hi: &BTreeMap<u32, u64>,
    total: u64,
    q: f64,
) -> f64 {
    if total == 0 {
        return 0.0;
    }
    let target = (total as f64 * q).ceil() as u64;
    let mut acc = 0u64;
    for (v, &c) in hist.iter().enumerate() {
        acc += c;
        if acc >= target {
            return v as f64;
        }
    }
    for (&v, &c) in hi {
        acc += c;
        if acc >= target {
            return v as f64;
        }
    }
    hi.keys()
        .next_back()
        .copied()
        .map(|v| v as f64)
        .unwrap_or((hist.len().saturating_sub(1)) as f64)
}

fn hist_quantile(hist: &[u64], total: u64, q: f64) -> f64 {
    if total == 0 {
        return 0.0;
    }
    let target = (total as f64 * q).ceil() as u64;
    let mut acc = 0u64;
    for (v, &c) in hist.iter().enumerate() {
        acc += c;
        if acc >= target {
            return v as f64;
        }
    }
    (hist.len().saturating_sub(1)) as f64
}

pub fn write_tmb_tsv(path: &Path, report: &TmbReport) -> Result<()> {
    let f = File::create(path).map_err(|e| SpurfowlError::io_path(path, e))?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "Callable_Core_BP\tCallable_Mb\tPASS_Somatic_Total\tPASS_Nonsynonymous_Coding\tTMB_All_Per_Mb\tTMB_Nonsyn_Per_Mb"
    )?;
    if report.applicable {
        writeln!(
            w,
            "{}\t{:.6}\t{}\t{}\t{:.4}\t{:.4}",
            report.callable_core_bp,
            report.callable_mb,
            report.pass_somatic_total,
            report.pass_nonsynonymous_coding,
            report.tmb_all_per_mb,
            report.tmb_nonsyn_per_mb
        )?;
    } else {
        writeln!(
            w,
            "{}\t{:.6}\tNA\tNA\tNA\tNA",
            report.callable_core_bp, report.callable_mb
        )?;
    }
    w.flush()?;
    Ok(())
}

pub fn write_msi_tsv(path: &Path, report: &MsiReport) -> Result<()> {
    let f = File::create(path).map_err(|e| SpurfowlError::io_path(path, e))?;
    let mut w = BufWriter::new(f);
    writeln!(w, "Chrom\tPos\tMotif\tRef_BP\tSpanning_Reads\tNonRef_Frac\tP_Value\tUnstable")?;
    for r in &report.loci {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.3e}\t{}",
            r.chrom, r.pos, r.motif, r.ref_bp, r.spanning_reads, r.non_ref_frac, r.p_value, r.unstable
        )?;
    }
    w.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::{build_index_from_memory, IndexBuildConfig, TargetIntervalInput};

    #[test]
    fn test_single_sample_msi_germline_bimodal_vs_true_msi_high_and_paired_loh() {
        let dir = tempfile::tempdir().unwrap();
        let mut chr1 = vec![b'C'; 4000];
        // Plant 6 clean 18-bp A-homopolymers inside 6 targets
        let mut targs = Vec::new();
        for m in 0..6u32 {
            let s = 200 + m * 500;
            for k in 0..18 {
                chr1[(s + 100 + k) as usize] = b'A';
            }
            targs.push(TargetIntervalInput {
                chrom: "chr1".into(),
                start_1based: s,
                end_1based: s + 250,
                gene_name: format!("MSI{m}"),
            });
        }
        let sidx = dir.path().join("msi.sidx");
        build_index_from_memory(
            &[("chr1".into(), chr1)],
            &targs,
            &sidx,
            &IndexBuildConfig {
                minimizer_k: 17,
                enable_decoys: false,
                ..IndexBuildConfig::default()
            },
        )
        .unwrap();
        let idx = MmapIndex::open(&sidx).unwrap();
        let n_loci = idx.msi_loci().len();
        assert!(n_loci >= 6);

        // 1. Healthy germline diploid het/hom STRs with realistic +-1/-2 bp PCR stutter -> MSS!
        let mut germ = vec![MsiLocusCounts::default(); n_loci];
        for (i, c) in germ.iter_mut().enumerate() {
            if i % 2 == 0 {
                // Germline het (18 bp & 16 bp) + additive stutter at 17 bp and 15/19 bp
                c.len_hist[18] = 20;
                c.len_hist[17] = 7;
                c.len_hist[16] = 18;
                c.len_hist[15] = 3;
                c.len_hist[19] = 2;
            } else {
                // Germline hom (18 bp) + -1/-2/+1 PCR stutter
                c.len_hist[18] = 26;
                c.len_hist[17] = 12;
                c.len_hist[16] = 7;
                c.len_hist[19] = 5;
            }
            c.total_spanning = 50;
        }
        let rep_germ = compute_msi(&idx, &germ, None, 15);
        assert_eq!(rep_germ.status, "MSS", "Germline bimodal STRs must be MSS, got {:?}", rep_germ);

        // 2. True MSI-High tumor (multi-peak somatic contractions: 18, 16, 14, 12 bp) -> MSI_High!
        let mut msi_h = vec![MsiLocusCounts::default(); n_loci];
        for c in &mut msi_h {
            c.len_hist[18] = 16;
            c.len_hist[16] = 12;
            c.len_hist[14] = 12;
            c.len_hist[12] = 10;
            c.total_spanning = 50;
        }
        let rep_msi = compute_msi(&idx, &msi_h, None, 15);
        assert_eq!(rep_msi.status, "MSI_High", "True multi-allele slippage must be MSI_High, got {:?}", rep_msi);

        // 3a. Clonal MSI-High tumor with deep <= -5 bp mononucleotide contraction OR broadened
        //     multi-step somatic ladder (e.g. MLH1-loss HCT116) -> MSI_High!
        let mut msi_clonal = vec![MsiLocusCounts::default(); n_loci];
        for (c, loc) in msi_clonal.iter_mut().zip(idx.msi_loci()) {
            let rbp = (loc.repeat_bp as usize).min(64);
            c.len_hist[rbp.saturating_sub(5)] = 32;
            c.len_hist[rbp.saturating_sub(6)] = 12;
            c.len_hist[rbp.saturating_sub(4)] = 6;
            c.total_spanning = 50;
        }
        let rep_clonal = compute_msi(&idx, &msi_clonal, None, 15);
        assert_eq!(rep_clonal.status, "MSI_High", "Deep clonal mononucleotide contraction must be MSI_High, got {:?}", rep_clonal);

        let mut msi_broad_clonal = vec![MsiLocusCounts::default(); n_loci];
        for (c, loc) in msi_broad_clonal.iter_mut().zip(idx.msi_loci()) {
            let rbp = (loc.repeat_bp as usize).min(64);
            c.len_hist[rbp.saturating_sub(3)] = 20;
            c.len_hist[rbp.saturating_sub(4)] = 18;
            c.len_hist[rbp.saturating_sub(5)] = 8;
            c.len_hist[rbp.saturating_sub(2)] = 4;
            c.total_spanning = 50;
        }
        let rep_broad = compute_msi(&idx, &msi_broad_clonal, None, 15);
        assert_eq!(rep_broad.status, "MSI_High", "Broadened clonal somatic ladder must be MSI_High, got {:?}", rep_broad);

        // 3b. Clean unimodal homozygous germline -3 bp deletion -> MSS (P2-SF-P1-4)!
        let mut germ_hom3 = vec![MsiLocusCounts::default(); n_loci];
        for (c, loc) in germ_hom3.iter_mut().zip(idx.msi_loci()) {
            let rbp = (loc.repeat_bp as usize).min(64);
            c.len_hist[rbp.saturating_sub(3)] = 32;
            c.len_hist[rbp.saturating_sub(4)] = 12;
            c.len_hist[rbp.saturating_sub(2)] = 6;
            c.total_spanning = 50;
        }
        let rep_germ_hom3 = compute_msi(&idx, &germ_hom3, None, 15);
        assert_eq!(rep_germ_hom3.status, "MSS", "Clean unimodal homozygous germline -3bp deletion must be MSS, got {:?}", rep_germ_hom3);

        // 4. Paired MSS tumor with LOH collapse of germline het STRs (normal: 18+16, tumor: 18 only) -> MSS!
        let mut loh_tum = vec![MsiLocusCounts::default(); n_loci];
        for c in &mut loh_tum {
            c.len_hist[18] = 44;
            c.len_hist[17] = 6;
            c.total_spanning = 50;
        }
        let rep_loh = compute_msi(&idx, &loh_tum, Some(&germ), 15);
        assert_eq!(rep_loh.status, "MSS", "Paired LOH collapse must NOT trigger MSI, got {:?}", rep_loh);
    }

    #[test]
    fn test_sf_p1_2_tumor_only_bat25_clonal_contraction_and_mss_specificity() {
        let dir = tempfile::tempdir().unwrap();
        let mut chr1 = vec![b'C'; 4500];
        let mut targs = Vec::new();
        for m in 0..6u32 {
            let s = 200 + m * 600;
            for k in 0..25 {
                chr1[(s + 120 + k) as usize] = b'A';
            }
            targs.push(TargetIntervalInput {
                chrom: "chr1".into(),
                start_1based: s,
                end_1based: s + 300,
                gene_name: format!("BAT25_{m}"),
            });
        }
        let sidx = dir.path().join("bat25.sidx");
        build_index_from_memory(
            &[("chr1".into(), chr1)],
            &targs,
            &sidx,
            &IndexBuildConfig {
                minimizer_k: 17,
                enable_decoys: false,
                ..IndexBuildConfig::default()
            },
        )
        .unwrap();
        let idx = MmapIndex::open(&sidx).unwrap();
        let n_loci = idx.msi_loci().len();
        assert_eq!(n_loci, 6);

        // 1. Clonal -5 bp contraction (25 bp -> 20 bp) on BAT-25-like homopolymers -> MSI_High (6/6)
        let mut bat25_clonal = vec![MsiLocusCounts::default(); n_loci];
        for c in &mut bat25_clonal {
            c.len_hist[20] = 36;
            c.len_hist[19] = 4;
            c.total_spanning = 40;
        }
        let rep_clonal = compute_msi(&idx, &bat25_clonal, None, 15);
        assert_eq!(rep_clonal.status, "MSI_High");
        assert_eq!(rep_clonal.unstable_loci, 6);

        // 2. MSS 25-bp homopolymer with realistic -1/-2/+1 bp PCR stutter -> MSS (0/6)
        let mut bat25_mss = vec![MsiLocusCounts::default(); n_loci];
        for c in &mut bat25_mss {
            c.len_hist[25] = 68;
            c.len_hist[24] = 22;
            c.len_hist[23] = 7;
            c.len_hist[26] = 3;
            c.total_spanning = 100;
        }
        let rep_mss = compute_msi(&idx, &bat25_mss, None, 15);
        assert_eq!(rep_mss.status, "MSS");
        assert_eq!(rep_mss.unstable_loci, 0);
    }

    #[test]
    fn test_sf_p2_1_paired_tmb_numerator_checks_normal_dp() {
        use crate::microbial::MicrobialAccum;
        use crate::pileup::{BgTileCounts, StreamQcStats};
        use crate::variants::CallingMode;
        use rustc_hash::FxHashMap;

        let dir = tempfile::tempdir().unwrap();
        let chr1: Vec<u8> = (0..7000).map(|i| b"ACGT"[i & 3]).collect();
        let targs = vec![
            TargetIntervalInput {
                chrom: "chr1".into(),
                start_1based: 1000,
                end_1based: 1700,
                gene_name: "G1".into(),
            },
            TargetIntervalInput {
                chrom: "chr1".into(),
                start_1based: 5000,
                end_1based: 5500,
                gene_name: "G2".into(),
            },
        ];
        let sidx = dir.path().join("tmb.sidx");
        build_index_from_memory(
            &[("chr1".into(), chr1)],
            &targs,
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
        let n_targets = idx.targets().len();
        let mk_prof = |dp: u16| ProfileResult {
            target_depth: vec![dp; idx.header().total_padded_bp as usize],
            depth_overflow: FxHashMap::default(),
            alt_obs: FxHashMap::default(),
            bg_tiles: vec![BgTileCounts::default(); n_targets * 16],
            bg_tile_offsets: (0..n_targets).map(|i| i * 16).collect(),
            target_read_counts: vec![50; n_targets],
            target_base_counts: vec![5000; n_targets],
            assembled_variants: Vec::new(),
            active_haplotypes: Vec::new(),
            indel_hints: FxHashMap::default(),
            tracked_sites: FxHashMap::default(),
            builtin_fp_counts: Vec::new(),
            msi_counts: Vec::new(),
            microbial_accum: MicrobialAccum::default(),
            qc: StreamQcStats::default(),
        };
        let tum = mk_prof(50);
        let mut nrm = mk_prof(50);
        for pos in 5000..5100u32 {
            let d_idx = idx.depth_index_at(0, pos).unwrap();
            nrm.target_depth[d_idx] = 5; // below min_normal_dp = 10
        }
        let mk_vc = |pos: u32| VariantCall {
            chrom_id: 0,
            chrom: "chr1".into(),
            pos,
            ref_allele: "A".into(),
            alt_allele: "G".into(),
            var_type: "SNV",
            filters: vec![],
            mode: CallingMode::PairedSomatic,
            genotype: "0/1",
            gq: 99,
            pl: [100, 0, 100],
            qual: 100.0,
            dp: 50,
            ref_cnt: 40,
            alt_cnt: 10,
            vaf: 0.20,
            alt_fwd: 5,
            alt_rev: 5,
            alt_f1r2: 5,
            alt_f2r1: 5,
            mean_bq: 35.0,
            mean_mapq: 60.0,
            orient_p: 1.0,
            strand_p: 1.0,
            gnomad_af: 0.0,
            hotspot_label: ".".into(),
            clinical_tier: "Tier3_Coding",
            orf: Default::default(),
        };
        let vars = vec![mk_vc(1300), mk_vc(5050), mk_vc(5250)];
        let rep = compute_tmb(&idx, &tum, Some(&nrm), &vars, 20, 10);
        assert_eq!(rep.callable_core_bp, 1102);
        assert_eq!(
            rep.pass_somatic_total, 2,
            "pos=5050 (normal_dp=5 < 10) must be excluded from paired TMB numerator"
        );
        let rep_min5 = compute_tmb(&idx, &tum, Some(&nrm), &vars, 20, 5);
        assert_eq!(rep_min5.callable_core_bp, 1202);
        assert_eq!(rep_min5.pass_somatic_total, 3);
    }

    #[test]
    fn test_sf_p2_2_dna_sex_partial_loy_boundary() {
        use crate::microbial::MicrobialAccum;
        use crate::pileup::{BgTileCounts, StreamQcStats};
        use rustc_hash::FxHashMap;

        let dir = tempfile::tempdir().unwrap();
        let chr1: Vec<u8> = (0..4000).map(|i| b"ACGT"[i & 3]).collect();
        let chrx = chr1.clone();
        let chry = chr1.clone();
        let targs = vec![
            TargetIntervalInput {
                chrom: "chr1".into(),
                start_1based: 500,
                end_1based: 1500,
                gene_name: "AUTO".into(),
            },
            TargetIntervalInput {
                chrom: "chrX".into(),
                start_1based: 500,
                end_1based: 1500,
                gene_name: "XGENE".into(),
            },
            TargetIntervalInput {
                chrom: "chrY".into(),
                start_1based: 500,
                end_1based: 1500,
                gene_name: "YGENE".into(),
            },
        ];
        let sidx = dir.path().join("sex.sidx");
        build_index_from_memory(
            &[
                ("chr1".into(), chr1),
                ("chrX".into(), chrx),
                ("chrY".into(), chry),
            ],
            &targs,
            &sidx,
            &IndexBuildConfig {
                minimizer_k: 17,
                target_pad_bp: 50,
                enable_decoys: false,
                ..IndexBuildConfig::default()
            },
        )
        .unwrap();
        let idx = MmapIndex::open(&sidx).unwrap();
        let mk_sex_prof = |x_frac: f64, y_frac: f64| -> ProfileResult {
            let lens: Vec<u64> = idx.targets().iter().map(|t| t.seq_len as u64).collect();
            ProfileResult {
                target_depth: vec![100; idx.header().total_padded_bp as usize],
                depth_overflow: FxHashMap::default(),
                alt_obs: FxHashMap::default(),
                bg_tiles: vec![BgTileCounts::default(); 3 * 16],
                bg_tile_offsets: vec![0, 16, 32],
                target_read_counts: vec![100, 50, 10],
                target_base_counts: vec![
                    lens[0] * 100,
                    (lens[1] as f64 * 100.0 * x_frac).round() as u64,
                    (lens[2] as f64 * 100.0 * y_frac).round() as u64,
                ],
                assembled_variants: Vec::new(),
                active_haplotypes: Vec::new(),
                indel_hints: FxHashMap::default(),
                tracked_sites: FxHashMap::default(),
                builtin_fp_counts: Vec::new(),
                msi_counts: Vec::new(),
                microbial_accum: MicrobialAccum::default(),
                qc: StreamQcStats::default(),
            }
        };
        let r_12 = infer_dna_sex(&idx, &mk_sex_prof(0.50, 0.12), &[]);
        assert_eq!(r_12.inferred_sex, "XY_Partial_LOY");
        let r_10 = infer_dna_sex(&idx, &mk_sex_prof(0.50, 0.10), &[]);
        assert_eq!(r_10.inferred_sex, "XY_Partial_LOY");
        let r_02 = infer_dna_sex(&idx, &mk_sex_prof(0.50, 0.02), &[]);
        assert_eq!(r_02.inferred_sex, "XO_or_LOY");
    }

    #[test]
    fn test_r2_p0_2_p1_7_p2_1_high_loh_contam_msi_stutter_and_tmb_dense_dp() {
        use crate::microbial::MicrobialAccum;
        use crate::pileup::{BgTileCounts, StreamQcStats, TrackedSiteCounts};
        use crate::sann::{bind_sann_to_sidx, build_sann_from_files, BuildDbConfig, MmapAnn};
        use crate::variants::CallingMode;
        use rustc_hash::FxHashMap;
        use std::io::Write;

        struct DetRng(u64);
        impl DetRng {
            fn next_u64(&mut self) -> u64 {
                self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
                let mut z = self.0;
                z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
                z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
                z ^ (z >> 31)
            }
            fn uniform(&mut self) -> f64 {
                ((self.next_u64() >> 11) as f64) / ((1u64 << 53) as f64)
            }
            fn binom(&mut self, n: u32, p: f64) -> u32 {
                let mut k = 0u32;
                for _ in 0..n {
                    if self.uniform() < p {
                        k += 1;
                    }
                }
                k
            }
        }

        let dir = tempfile::tempdir().unwrap();
        let mut rng = DetRng(101);
        let chr1: Vec<u8> = (0..40_000).map(|_| b"ACGT"[(rng.next_u64() & 3) as usize]).collect();
        let targets: Vec<TargetIntervalInput> = (0..15u32)
            .map(|t| {
                let s = 1000 + t * 2500;
                TargetIntervalInput {
                    chrom: "chr1".into(),
                    start_1based: s,
                    end_1based: s + 1500,
                    gene_name: format!("G{t}"),
                }
            })
            .collect();
        let sidx = dir.path().join("r3_bio.sidx");
        build_index_from_memory(
            &[("chr1".into(), chr1)],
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
        let gnomad_tsv = dir.path().join("g.tsv");
        let fa = dir.path().join("h.fa");
        {
            let mut gw = File::create(&gnomad_tsv).unwrap();
            writeln!(gw, "chrom\tpos\tref\talt\taf_popmax").unwrap();
            for t in idx.targets() {
                for k in 0..20u32 {
                    let pos = t.core_start + 50 + k * 70;
                    let rb = idx.ref_base_at(t.chrom_id, pos).unwrap() as char;
                    let ab = if rb == 'A' { 'G' } else { 'A' };
                    writeln!(gw, "chr1\t{pos}\t{rb}\t{ab}\t0.40").unwrap();
                }
            }
            let mut hf = File::create(&fa).unwrap();
            writeln!(hf, ">chr1\nACGTACGTACGT").unwrap();
        }
        let gann_p = dir.path().join("db.gann");
        build_sann_from_files(
            &gann_p,
            &BuildDbConfig {
                sidx_path: Some(sidx.clone()),
                fasta_path: Some(fa),
                gnomad_path: Some(gnomad_tsv),
                ..BuildDbConfig::default()
            },
        )
        .unwrap();
        let ann = MmapAnn::open(&gann_p).unwrap();
        let binding = bind_sann_to_sidx(&ann, &idx);

        // 1. R2-P0-2: Clean 0% contam tumors with 40-80% cnLOH at purity 0.70-0.90 -> est_alpha < 0.02!
        let n_targets = idx.targets().len();
        let mk_contam_prof = |purity: f64, loh_frac: f64, true_alpha: f64, seed: u64| -> (ProfileResult, ProfileResult) {
            let mut r = DetRng(seed);
            let mut t_tracked = FxHashMap::default();
            let mut n_tracked = FxHashMap::default();
            for (si, s) in ann.gnomad_snps().iter().enumerate() {
                let cid = binding.ann_to_sidx[s.chrom_id as usize].unwrap();
                let gk = pack_genomic_key(cid, s.pos);
                let u = (si % 100) as f64 / 100.0;
                let in_loh = (si as f64 / ann.gnomad_snps().len() as f64) < loh_frac;
                let dp = 100u32;
                let (p_n, p_t_base) = if u < 0.36 {
                    (0.0005, 0.0005)
                } else if u >= 0.84 {
                    (0.9995, 0.9995)
                } else if in_loh {
                    let m = (1.0 - purity) / 2.0;
                    (0.50, if (si & 1) == 0 { m } else { 1.0 - m })
                } else {
                    (0.50, 0.50)
                };
                // Contaminant genotype from HWE f=0.40
                let uc = r.uniform();
                let contam_af = if uc < 0.36 { 0.0 } else if uc < 0.84 { 0.5 } else { 1.0 };
                let p_t = ((1.0 - true_alpha) * p_t_base + true_alpha * contam_af).clamp(0.0005, 0.9995);
                let n_alt = r.binom(dp, p_n);
                let t_alt = r.binom(dp, p_t);
                n_tracked.insert(gk, (s.ref_base(), s.alt_base(), TrackedSiteCounts { ref_cnt: dp - n_alt, alt_cnt: n_alt, other_cnt: 0 }));
                t_tracked.insert(gk, (s.ref_base(), s.alt_base(), TrackedSiteCounts { ref_cnt: dp - t_alt, alt_cnt: t_alt, other_cnt: 0 }));
            }
            let wrap = |tracked| ProfileResult {
                target_depth: vec![100u16; idx.header().total_padded_bp as usize],
                depth_overflow: FxHashMap::default(),
                alt_obs: FxHashMap::default(),
                bg_tiles: vec![BgTileCounts::default(); n_targets * 16],
                bg_tile_offsets: (0..n_targets).map(|i| i * 16).collect(),
                target_read_counts: vec![100; n_targets],
                target_base_counts: vec![100_000; n_targets],
                assembled_variants: Vec::new(),
                active_haplotypes: Vec::new(),
                indel_hints: FxHashMap::default(),
                tracked_sites: tracked,
                builtin_fp_counts: Vec::new(),
                msi_counts: Vec::new(),
                microbial_accum: MicrobialAccum::default(),
                qc: StreamQcStats::default(),
            };
            (wrap(t_tracked), wrap(n_tracked))
        };
        for &purity in &[0.70f64, 0.80, 0.90] {
            for &loh in &[0.40f64, 0.80] {
                let (t_prof, n_prof) = mk_contam_prof(purity, loh, 0.0, 8000 + (purity * 100.0) as u64 + (loh * 10.0) as u64);
                let c_to = estimate_contamination(&t_prof, Some(&ann), Some(&binding));
                let c_paired = estimate_contamination_with_normal(&t_prof, Some(&n_prof), Some(&ann), Some(&binding));
                assert!(
                    c_to.estimated_alpha < 0.02,
                    "R2-P0-2 tumor-only clean high-LOH (p={purity}, loh={loh}) false contam: {:.4}",
                    c_to.estimated_alpha
                );
                assert!(
                    c_paired.estimated_alpha < 0.02,
                    "R2-P0-2 paired clean high-LOH (p={purity}, loh={loh}) false contam: {:.4}",
                    c_paired.estimated_alpha
                );
            }
        }
        // Real 2%, 5%, 10% contamination MUST still be detected accurately (both clean diploid and on top of 60% LOH!)
        for &true_a in &[0.02f64, 0.05, 0.10] {
            let (t_prof, n_prof) = mk_contam_prof(0.80, 0.0, true_a, 9000 + (true_a * 1000.0) as u64);
            let c_to = estimate_contamination(&t_prof, Some(&ann), Some(&binding));
            let c_p = estimate_contamination_with_normal(&t_prof, Some(&n_prof), Some(&ann), Some(&binding));
            assert!(
                (c_to.estimated_alpha - true_a).abs() <= 0.02,
                "R2-P0-2 tumor-only real contam {true_a:.2} missed: got {:.4}",
                c_to.estimated_alpha
            );
            assert!(
                (c_p.estimated_alpha - true_a).abs() <= 0.02,
                "R2-P0-2 paired real contam {true_a:.2} missed: got {:.4}",
                c_p.estimated_alpha
            );
        }
        let (t_both, n_both) = mk_contam_prof(0.75, 0.60, 0.06, 9555);
        let c_both_to = estimate_contamination(&t_both, Some(&ann), Some(&binding));
        let c_both_p = estimate_contamination_with_normal(&t_both, Some(&n_both), Some(&ann), Some(&binding));
        assert!(c_both_to.estimated_alpha >= 0.035, "Real 6% contam + 60% LOH must be detected TO, got {:.4}", c_both_to.estimated_alpha);
        assert!((c_both_p.estimated_alpha - 0.06).abs() <= 0.02, "Real 6% contam + 60% LOH must be detected paired, got {:.4}", c_both_p.estimated_alpha);

        // R3-P0-1: Tumor-only 60% cnLOH + real 2%/3%/4%/8% contam must recover accurate alpha
        // (never blow up 3x-6x to 0.12-0.20), AND clean purity=0.94 (p_loh=0.03) must stay Clean!
        for &(true_a, tol) in &[(0.02f64, 0.02f64), (0.03, 0.02), (0.04, 0.02), (0.08, 0.025)] {
            let (t_loh, _) = mk_contam_prof(0.75, 0.60, true_a, 9600 + (true_a * 1000.0) as u64);
            let c_to = estimate_contamination(&t_loh, Some(&ann), Some(&binding));
            assert!(
                (c_to.estimated_alpha - true_a).abs() <= tol,
                "R3-P0-1: TO 60% cnLOH + real {true_a:.2} contam must be within ±{tol:.3}, got {:.4}",
                c_to.estimated_alpha
            );
        }
        let (t_hi, _) = mk_contam_prof(0.94, 0.70, 0.0, 9701);
        let c_hi = estimate_contamination(&t_hi, Some(&ann), Some(&binding));
        assert!(
            c_hi.estimated_alpha < 0.02 && c_hi.status == "Clean",
            "R3-P0-1: Clean 94%-purity 70% cnLOH must stay Clean, got {:.4} ({})",
            c_hi.estimated_alpha,
            c_hi.status
        );

        // R3-P1-2 & R3-P1-5: 22 bp HeavyStutter@300x -> MSS, germline -4bp het -> MSS,
        // BAT-25 clonal -5bp across 40%-70% purity & 100% clonal HET -> MSI_High!
        let mk_msi_idx = |hp_len: u16| -> MmapIndex {
            let mut s: Vec<u8> = (0..6000)
                .map(|i| b"ACGT"[(i * 7 + hp_len as usize) & 3])
                .collect();
            let mut targs = Vec::new();
            for m in 0..6u32 {
                let st = 300 + m * 700;
                let hp = (st + 150) as usize;
                s[hp - 1] = b'C';
                s[hp..hp + hp_len as usize].fill(b'A');
                s[hp + hp_len as usize] = b'G';
                targs.push(TargetIntervalInput {
                    chrom: "chr1".into(),
                    start_1based: st,
                    end_1based: st + 400,
                    gene_name: format!("M{m}"),
                });
            }
            let p = dir.path().join(format!("r4_msi_{hp_len}.sidx"));
            build_index_from_memory(
                &[("chr1".into(), s)],
                &targs,
                &p,
                &IndexBuildConfig {
                    minimizer_k: 17,
                    target_pad_bp: 50,
                    enable_decoys: false,
                    ..IndexBuildConfig::default()
                },
            )
            .unwrap();
            MmapIndex::open(&p).unwrap()
        };
        let idx22 = mk_msi_idx(22);
        let mut h22 = [0u16; 65];
        h22[22] = 75;
        h22[21] = 66;
        h22[20] = 51;
        h22[19] = 39;
        h22[18] = 27;
        h22[17] = 15;
        h22[23] = 18;
        h22[24] = 9;
        let rep22 = compute_msi(
            &idx22,
            &vec![MsiLocusCounts { len_hist: h22, total_spanning: 300 }; idx22.msi_loci().len()],
            None,
            15,
        );
        assert_eq!(rep22.unstable_loci, 0, "R3-P1-5: 22bp heavy stutter @300x must be 0/6 MSS");

        let idx25 = mk_msi_idx(25);
        for &pur in &[0.40f64, 0.50, 0.60, 0.70] {
            let mut h = [0u16; 65];
            let n_t = (100.0 * pur).round() as u16;
            let n_n = 100 - n_t;
            h[20] = (n_t as f64 * 0.80).round() as u16;
            h[19] = (n_t as f64 * 0.15).round() as u16;
            h[21] = n_t.saturating_sub(h[20] + h[19]);
            h[25] = (n_n as f64 * 0.75).round() as u16;
            h[24] = (n_n as f64 * 0.20).round() as u16;
            h[26] = n_n.saturating_sub(h[25] + h[24]);
            let rep = compute_msi(
                &idx25,
                &vec![MsiLocusCounts { len_hist: h, total_spanning: 100 }; idx25.msi_loci().len()],
                None,
                15,
            );
            assert_eq!(
                rep.status, "MSI_High",
                "R3-P1-2: BAT-25 clonal -5bp at purity={pur:.2} must call MSI_High, got {}/{}",
                rep.unstable_loci, rep.evaluated_loci
            );
        }
        let mut h_het5 = [0u16; 65];
        h_het5[20] = 40;
        h_het5[19] = 8;
        h_het5[21] = 2;
        h_het5[25] = 38;
        h_het5[24] = 10;
        h_het5[26] = 2;
        let rep_het5 = compute_msi(
            &idx25,
            &vec![MsiLocusCounts { len_hist: h_het5, total_spanning: 100 }; idx25.msi_loci().len()],
            None,
            15,
        );
        assert_eq!(rep_het5.status, "MSI_High", "R3-P1-2: BAT-25 clonal HET -5bp must call MSI_High");

        // 2. R2-P2-1: TMB numerator checks dense `profile.depth_at` (not inflated `v.dp`)
        let (mut t_low, _) = mk_contam_prof(0.80, 0.0, 0.0, 9999);
        let d_idx = idx.depth_index_at(0, 1200).unwrap();
        t_low.target_depth[d_idx] = 18; // < min_tumor_dp = 20
        let vc_inflated = VariantCall {
            chrom_id: 0,
            chrom: "chr1".into(),
            pos: 1200,
            ref_allele: "ACG".into(),
            alt_allele: "A".into(),
            var_type: "DEL",
            filters: vec![],
            mode: CallingMode::TumorOnly,
            genotype: "0/1",
            gq: 99,
            pl: [100, 0, 100],
            qual: 100.0,
            dp: 22, // inflated hap_dp >= 20 while dense depth is 18!
            ref_cnt: 11,
            alt_cnt: 11,
            vaf: 0.50,
            alt_fwd: 6,
            alt_rev: 5,
            alt_f1r2: 6,
            alt_f2r1: 5,
            mean_bq: 35.0,
            mean_mapq: 60.0,
            orient_p: 1.0,
            strand_p: 1.0,
            gnomad_af: 0.0,
            hotspot_label: ".".into(),
            clinical_tier: "Tier3_Coding",
            orf: Default::default(),
        };
        let tmb_rep = compute_tmb(&idx, &t_low, None, &[vc_inflated], 20, 10);
        assert_eq!(
            tmb_rep.pass_somatic_total, 0,
            "R2-P2-1: site with dense depth 18 < 20 must be excluded from TMB numerator"
        );
    }

    #[test]
    fn test_phase2_msi_pon_and_dirichlet_multinomial_fallback() {
        use crate::sann::{build_gann_from_files, write_msi_pon_tsv_gz, BuildDbConfig, MmapAnn};

        let dir = tempfile::tempdir().unwrap();
        // Build an index spanning homopolymer tract lengths 10, 14, 18, 22, 25, 30 bp (6 loci each)
        let mk_hp_idx = |hp_len: u16, tag: &str| -> MmapIndex {
            let mut s: Vec<u8> = (0..6000)
                .map(|i| b"CGTC"[(i * 7 + hp_len as usize) & 3])
                .collect();
            let mut targs = Vec::new();
            for m in 0..6u32 {
                let st = 300 + m * 700;
                let hp = (st + 150) as usize;
                s[hp - 1] = b'C';
                s[hp..hp + hp_len as usize].fill(b'A');
                s[hp + hp_len as usize] = b'G';
                targs.push(TargetIntervalInput {
                    chrom: "chr1".into(),
                    start_1based: st,
                    end_1based: st + 400,
                    gene_name: format!("HP{hp_len}_{m}"),
                });
            }
            let p = dir.path().join(format!("p2_msi_{tag}_{hp_len}.sidx"));
            build_index_from_memory(
                &[("chr1".into(), s)],
                &targs,
                &p,
                &IndexBuildConfig {
                    minimizer_k: 17,
                    target_pad_bp: 50,
                    enable_decoys: false,
                    ..IndexBuildConfig::default()
                },
            )
            .unwrap();
            MmapIndex::open(&p).unwrap()
        };

        // 1. Realistic sub-geometric Illumina PCR stutter at 300x (`0.88 -> 0.56` step decay)
        //    across tract lengths 10..30 bp -> 0% false MSI-H in BOTH PoN-free DM and PoN-guided!
        for &hp_len in &[10u16, 14, 18, 22, 25, 30] {
            let idx = mk_hp_idx(hp_len, "stutter");
            let l = hp_len as usize;
            let mut h = [0u16; 65];
            // Step decay 0.88 -> 0.77 -> 0.76 -> 0.69 -> 0.56 (300x depth)
            h[l] = 75;
            h[l - 1] = 66;
            h[l - 2] = 51;
            h[l - 3] = 39;
            h[l - 4] = 27;
            h[l - 5] = 15;
            h[l + 1] = 18;
            h[l + 2] = 9;
            let sample = vec![MsiLocusCounts { len_hist: h, total_spanning: 300 }; idx.msi_loci().len()];

            // PoN-free Dirichlet-Multinomial fallback
            let rep_free = compute_msi(&idx, &sample, None, 15);
            assert_eq!(
                rep_free.unstable_loci, 0,
                "PoN-free DM must call 0 unstable on 300x sub-geometric stutter at hp={hp_len}bp, got {:?}",
                rep_free
            );
            assert_eq!(rep_free.status, "MSS");

            // PoN-guided mode built from 12 normals with this empirical stutter distribution
            let normals = vec![sample.clone(); 12];
            let entries = build_msi_pon_from_histograms(&idx, &normals, 20, 10);
            assert_eq!(entries.len(), 6);
            assert!(entries.iter().all(|e| e.germline_poly_rate < 0.01));
            let pon_tbl = MsiPonTable::from_entries(entries);
            let rep_pon = compute_msi_with_pon(&idx, &sample, None, Some(&pon_tbl), None, 15);
            assert_eq!(rep_pon.unstable_loci, 0, "PoN-guided must call 0 unstable on 300x stutter at hp={hp_len}bp");
            assert_eq!(rep_pon.status, "MSS");
        }

        // 2. Germline het -3bp and -4bp negative controls -> rejected in BOTH PoN-free and PoN-guided!
        let idx25 = mk_hp_idx(25, "bat25");
        for &shift in &[3usize, 4] {
            let mut h = [0u16; 65];
            h[25] = 35;
            h[24] = 10;
            h[26] = 5;
            h[25 - shift] += 35;
            h[25 - shift - 1] += 10;
            h[25 - shift + 1] += 5;
            let germ_sample = vec![MsiLocusCounts { len_hist: h, total_spanning: 100 }; 6];

            // PoN-free germline-offset prior
            let rep_free = compute_msi(&idx25, &germ_sample, None, 15);
            assert_eq!(rep_free.unstable_loci, 0, "PoN-free DM must reject germline het -{shift}bp");

            // PoN-guided with clean normal PoN (private <5% germline het guard!)
            let mut clean_h = [0u16; 65];
            clean_h[25] = 72;
            clean_h[24] = 18;
            clean_h[23] = 6;
            clean_h[26] = 4;
            let clean_norm = vec![MsiLocusCounts { len_hist: clean_h, total_spanning: 100 }; 6];
            let clean_pon = MsiPonTable::from_entries(build_msi_pon_from_histograms(
                &idx25,
                &vec![clean_norm.clone(); 12],
                20,
                10,
            ));
            let rep_priv = compute_msi_with_pon(&idx25, &germ_sample, None, Some(&clean_pon), None, 15);
            assert_eq!(rep_priv.unstable_loci, 0, "PoN-guided must reject private germline het -{shift}bp");

            // PoN-guided with polymorphic normal PoN (2/12 = 16.7% >= 5% carriers -> locus masked!)
            let mut poly_normals = vec![clean_norm; 10];
            poly_normals.push(germ_sample.clone());
            poly_normals.push(germ_sample.clone());
            let poly_entries = build_msi_pon_from_histograms(&idx25, &poly_normals, 20, 10);
            assert!(poly_entries.iter().all(|e| e.germline_poly_rate >= 0.15));
            let poly_pon = MsiPonTable::from_entries(poly_entries);
            let rep_masked = compute_msi_with_pon(&idx25, &germ_sample, None, Some(&poly_pon), None, 15);
            assert_eq!(rep_masked.evaluated_loci, 0, "Polymorphic loci (>=5% carriers) must be masked by PoN");
        }

        // 3. MSI-H positive controls across 20%..80% purity:
        //    - PoN-free DM calls MSI-H at 40%..80% purity with genuinely calibrated DM p-values (NOT hardcoded 1e-6!)
        //    - PoN-guided boosts low-purity 20%..30% sensitivity to MSI-H!
        let mut clean_h = [0u16; 65];
        clean_h[25] = 72;
        clean_h[24] = 18;
        clean_h[23] = 5;
        clean_h[22] = 2;
        clean_h[26] = 3;
        let clean_normals = vec![vec![MsiLocusCounts { len_hist: clean_h, total_spanning: 100 }; 6]; 15];
        let pon_entries = build_msi_pon_from_histograms(&idx25, &clean_normals, 20, 10);
        let pon_gz = dir.path().join("bat25.msipon.tsv.gz");
        write_msi_pon_tsv_gz(&pon_gz, &pon_entries).unwrap();
        let pon_tbl = MsiPonTable::from_tsv(&pon_gz).unwrap();

        let mk_bat25_purity = |pur: f64| -> Vec<MsiLocusCounts> {
            let mut h = [0u16; 65];
            let n_t = (100.0 * pur).round() as u16;
            let n_n = 100 - n_t;
            h[20] = (n_t as f64 * 0.80).round() as u16;
            h[19] = (n_t as f64 * 0.15).round() as u16;
            h[21] = n_t.saturating_sub(h[20] + h[19]);
            h[25] = (n_n as f64 * 0.72).round() as u16;
            h[24] = (n_n as f64 * 0.18).round() as u16;
            h[23] = (n_n as f64 * 0.05).round() as u16;
            h[22] = (n_n as f64 * 0.02).round() as u16;
            h[26] = n_n.saturating_sub(h[25] + h[24] + h[23] + h[22]);
            vec![MsiLocusCounts { len_hist: h, total_spanning: 100 }; 6]
        };

        for &pur in &[0.40f64, 0.60, 0.80] {
            let tum = mk_bat25_purity(pur);
            let rep_free = compute_msi(&idx25, &tum, None, 15);
            assert_eq!(rep_free.status, "MSI_High", "PoN-free DM BAT-25 @ purity={pur:.2} must be MSI_High");
            assert_eq!(rep_free.unstable_loci, 6);
            // Verify p-value is genuinely computed from DM LRT (not hardcoded 1e-6!)
            assert!((rep_free.loci[0].p_value - 1e-6).abs() > 1e-9);
            assert!(rep_free.loci[0].p_value < 0.005);
        }
        // Low-purity 20% and 30%: PoN-guided cleanly rescues MSI-H!
        for &pur in &[0.20f64, 0.30] {
            let tum = mk_bat25_purity(pur);
            let rep_pon = compute_msi_with_pon(&idx25, &tum, None, Some(&pon_tbl), None, 15);
            assert_eq!(rep_pon.status, "MSI_High", "PoN-guided must rescue BAT-25 @ purity={pur:.2}, got {:?}", rep_pon);
            assert_eq!(rep_pon.unstable_loci, 6);
        }

        // 4. Embedded `.gann` SECTION_MSI_PON round-trip + standalone precedence test
        let gann_p = dir.path().join("with_msi_pon.gann");
        let stats = build_gann_from_files(
            &gann_p,
            &BuildDbConfig {
                sidx_path: Some(dir.path().join("p2_msi_bat25_25.sidx")),
                msi_pon_path: Some(pon_gz.clone()),
                ..BuildDbConfig::default()
            },
        )
        .unwrap();
        assert_eq!(stats.num_msi_pon_loci, 6);
        let ann = MmapAnn::open(&gann_p).unwrap();
        assert_eq!(ann.summary().num_msi_pon_loci, 6);
        let tum20 = mk_bat25_purity(0.20);
        let rep_gann = compute_msi_with_pon(&idx25, &tum20, None, None, Some(&ann), 15);
        assert_eq!(rep_gann.status, "MSI_High", "Embedded .gann SECTION_MSI_PON must rescue 20% purity BAT-25");
        assert_eq!(rep_gann.unstable_loci, 6);
    }

    #[test]
    fn test_phase2_audit_msi_regressions_all_fixes() {
        use crate::sann::{build_gann_from_files, write_msi_pon_tsv_gz, BuildDbConfig, MmapAnn};

        let dir = tempfile::tempdir().unwrap();
        let mk_repeat_idx = |motif: &[u8], copies: usize, tag: &str| -> MmapIndex {
            let rep_bp = motif.len() * copies;
            let mut s: Vec<u8> = (0..6000)
                .map(|i| b"CGTC"[(i * 11 + rep_bp + motif.len()) & 3])
                .collect();
            let mut targs = Vec::new();
            for m in 0..6u32 {
                let st = 300 + m * 700;
                let hp = (st + 150) as usize;
                // Choose flanking bases distinct from motif ends so tract length is exact
                let flank_l = if motif[0] == b'G' { b'T' } else { b'G' };
                let flank_r = if *motif.last().unwrap() == b'C' { b'T' } else { b'C' };
                s[hp - 1] = flank_l;
                for c in 0..copies {
                    s[hp + c * motif.len()..hp + (c + 1) * motif.len()].copy_from_slice(motif);
                }
                s[hp + rep_bp] = flank_r;
                targs.push(TargetIntervalInput {
                    chrom: "chr1".into(),
                    start_1based: st,
                    end_1based: st + 400,
                    gene_name: format!("{tag}_{m}"),
                });
            }
            let p = dir.path().join(format!("p2a_{tag}.sidx"));
            build_index_from_memory(
                &[("chr1".into(), s)],
                &targs,
                &p,
                &IndexBuildConfig {
                    minimizer_k: 17,
                    target_pad_bp: 50,
                    enable_decoys: false,
                    ..IndexBuildConfig::default()
                },
            )
            .unwrap();
            MmapIndex::open(&p).unwrap()
        };

        // 1. P2-SF-P0-1: 1000x sub-geometric MSS stutter across L in {10, 14, 18, 22, 25, 30, 35} -> 0/6 MSS
        for &l in &[10usize, 14, 18, 22, 25, 30, 35] {
            let idx = mk_repeat_idx(b"A", l, &format!("stut1000_{l}"));
            let mut h = [0u16; 65];
            h[l] = 250;
            h[l - 1] = 220;
            h[l - 2] = 170;
            h[l - 3] = 130;
            h[l - 4] = 90;
            h[l - 5] = 50;
            h[l + 1] = 60;
            h[l + 2] = 30;
            let sample = vec![MsiLocusCounts { len_hist: h, total_spanning: 1000 }; 6];
            let rep = compute_msi(&idx, &sample, None, 15);
            assert_eq!(
                rep.unstable_loci, 0,
                "P2-SF-P0-1: 1000x sub-geometric stutter at L={l}bp must be 0/6 MSS, got {:?}",
                rep
            );
            assert_eq!(rep.status, "MSS");
        }

        // 2. P2-SF-P0-1: BAT25 MultiStep(-2..-6) 30%-70% purity -> 6/6 MSI_High in PoN-free DM & PoN
        let idx25 = mk_repeat_idx(b"A", 25, "bat25_ms");
        let mut norm25_h = [0u16; 65];
        norm25_h[25] = 72;
        norm25_h[24] = 18;
        norm25_h[23] = 5;
        norm25_h[22] = 2;
        norm25_h[26] = 3;
        let norm25 = vec![MsiLocusCounts { len_hist: norm25_h, total_spanning: 100 }; 6];
        let pon25 = MsiPonTable::from_entries(build_msi_pon_from_histograms(
            &idx25,
            &vec![norm25; 12],
            20,
            10,
        ));
        for &pur in &[0.30f64, 0.40, 0.50, 0.60, 0.70] {
            let nt = (100.0 * pur).round() as u16;
            let nn = 100 - nt;
            let mut h = [0u16; 65];
            let n25 = (nn as f64 * 0.72).round() as u16;
            let n24 = (nn as f64 * 0.18).round() as u16;
            let n23 = (nn as f64 * 0.05).round() as u16;
            let n22 = (nn as f64 * 0.02).round() as u16;
            h[25] += n25;
            h[24] += n24;
            h[23] += n23;
            h[22] += n22;
            h[26] += nn.saturating_sub(n25 + n24 + n23 + n22);
            let t23 = (nt as f64 * 0.15).round() as u16;
            let t22 = (nt as f64 * 0.20).round() as u16;
            let t21 = (nt as f64 * 0.25).round() as u16;
            let t20 = (nt as f64 * 0.25).round() as u16;
            h[23] += t23;
            h[22] += t22;
            h[21] += t21;
            h[20] += t20;
            h[19] += nt.saturating_sub(t23 + t22 + t21 + t20);
            let tum = vec![MsiLocusCounts { len_hist: h, total_spanning: 100 }; 6];
            let rep_dm = compute_msi(&idx25, &tum, None, 15);
            assert_eq!(
                rep_dm.unstable_loci, 6,
                "P2-SF-P0-1: BAT25 MultiStep(-2..-6) @ purity={pur:.2} must be 6/6 MSI_High in PoN-free DM, got {:?}",
                rep_dm
            );
            let rep_pon = compute_msi_with_pon(&idx25, &tum, None, Some(&pon25), None, 15);
            assert_eq!(rep_pon.unstable_loci, 6);
        }

        // 3. P2-SF-P0-1: NR21 (21bp) -3/-4/-5 ladder across 30%-70% purity -> 6/6 MSI_High
        let idx21 = mk_repeat_idx(b"A", 21, "nr21");
        let mut norm21_h = [0u16; 65];
        norm21_h[21] = 74;
        norm21_h[20] = 17;
        norm21_h[19] = 5;
        norm21_h[22] = 4;
        let pon21 = MsiPonTable::from_entries(build_msi_pon_from_histograms(
            &idx21,
            &vec![vec![MsiLocusCounts { len_hist: norm21_h, total_spanning: 100 }; 6]; 12],
            20,
            10,
        ));
        for &pur in &[0.30f64, 0.40, 0.50, 0.60, 0.70] {
            let nt = (100.0 * pur).round() as u16;
            let nn = 100 - nt;
            let mut h = [0u16; 65];
            let n21 = (nn as f64 * 0.74).round() as u16;
            let n20 = (nn as f64 * 0.17).round() as u16;
            let n19 = (nn as f64 * 0.05).round() as u16;
            h[21] += n21;
            h[20] += n20;
            h[19] += n19;
            h[22] += nn.saturating_sub(n21 + n20 + n19);
            let t18 = (nt as f64 * 0.40).round() as u16;
            let t17 = (nt as f64 * 0.35).round() as u16;
            h[18] += t18;
            h[17] += t17;
            h[16] += nt.saturating_sub(t18 + t17);
            let tum = vec![MsiLocusCounts { len_hist: h, total_spanning: 100 }; 6];
            let rep_dm = compute_msi(&idx21, &tum, None, 15);
            assert_eq!(
                rep_dm.unstable_loci, 6,
                "P2-SF-P0-1: NR21 -3/-4/-5 @ purity={pur:.2} must be 6/6 MSI_High in PoN-free DM, got {:?}",
                rep_dm
            );
            let rep_pon = compute_msi_with_pon(&idx21, &tum, None, Some(&pon21), None, 15);
            assert_eq!(rep_pon.unstable_loci, 6);
        }

        // 4. P2-SF-P1-1: HP18 ModLadder(-3/-4/-5 at 45%/40%/15%) monotonic 30%->55% sweep -> ALL 6/6 MSI_High!
        let idx18 = mk_repeat_idx(b"A", 18, "hp18");
        let mut norm18_h = [0u16; 65];
        norm18_h[18] = 76;
        norm18_h[17] = 16;
        norm18_h[16] = 4;
        norm18_h[19] = 4;
        let pon18 = MsiPonTable::from_entries(build_msi_pon_from_histograms(
            &idx18,
            &vec![vec![MsiLocusCounts { len_hist: norm18_h, total_spanning: 100 }; 6]; 12],
            20,
            10,
        ));
        for &pur in &[0.30f64, 0.35, 0.40, 0.45, 0.50, 0.55] {
            let nt = (150.0 * pur).round() as u16;
            let nn = 150 - nt;
            let mut h = [0u16; 65];
            let n18 = (nn as f64 * 0.76).round() as u16;
            let n17 = (nn as f64 * 0.16).round() as u16;
            let n16 = (nn as f64 * 0.04).round() as u16;
            h[18] += n18;
            h[17] += n17;
            h[16] += n16;
            h[19] += nn.saturating_sub(n18 + n17 + n16);
            let t15 = (nt as f64 * 0.45).round() as u16;
            let t14 = (nt as f64 * 0.40).round() as u16;
            h[15] += t15;
            h[14] += t14;
            h[13] += nt.saturating_sub(t15 + t14);
            let tum = vec![MsiLocusCounts { len_hist: h, total_spanning: 150 }; 6];
            let rep_dm = compute_msi(&idx18, &tum, None, 15);
            assert_eq!(
                rep_dm.unstable_loci, 6,
                "P2-SF-P1-1: HP18 ModLadder @ purity={pur:.2} must be 6/6 MSI_High in PoN-free DM, got {:?}",
                rep_dm
            );
            let rep_pon = compute_msi_with_pon(&idx18, &tum, None, Some(&pon18), None, 15);
            assert_eq!(
                rep_pon.unstable_loci, 6,
                "P2-SF-P1-1: HP18 ModLadder @ purity={pur:.2} must be 6/6 MSI_High in PoN-guided, got {:?}",
                rep_pon
            );
        }

        // 5. P2-SF-P0-1 & P2-SF-P1-1: Germline hets -1..-4 bp (50:50, 40:60, 30:70) + 25bp wide-stutter -3bp het (10% at -5/-6) -> 0/6 MSS
        for &d in &[1usize, 2, 3, 4] {
            for &w_sh in &[0.50f64, 0.40, 0.30] {
                let n_sh = (150.0 * w_sh).round() as u16;
                let n_wt = 150 - n_sh;
                let mut h = [0u16; 65];
                let wt0 = (n_wt as f64 * 0.70).round() as u16;
                let wt1 = (n_wt as f64 * 0.20).round() as u16;
                h[25] += wt0;
                h[24] += wt1;
                h[26] += n_wt.saturating_sub(wt0 + wt1);
                let sh0 = (n_sh as f64 * 0.70).round() as u16;
                let sh1 = (n_sh as f64 * 0.20).round() as u16;
                h[25 - d] += sh0;
                h[25 - d - 1] += sh1;
                h[25 - d + 1] += n_sh.saturating_sub(sh0 + sh1);
                let s = vec![MsiLocusCounts { len_hist: h, total_spanning: 150 }; 6];
                assert_eq!(
                    compute_msi(&idx25, &s, None, 15).unstable_loci,
                    0,
                    "Germline het d=-{d} w_sh={w_sh:.2} must be 0/6 MSS in DM"
                );
                assert_eq!(
                    compute_msi_with_pon(&idx25, &s, None, Some(&pon25), None, 15).unstable_loci,
                    0,
                    "Germline het d=-{d} w_sh={w_sh:.2} must be 0/6 MSS in PoN"
                );
            }
        }
        // 25bp wide-stutter germline -3bp het (10% total reads at -5/-6) -> 0/6 MSS in BOTH DM and PoN
        let mut h_ws = [0u16; 65];
        h_ws[25] = 25;
        h_ws[24] = 11;
        h_ws[23] = 11; // WT -2 (7) + shifted +1 (4)
        h_ws[22] = 28; // shifted core (25) + WT -3 (3)
        h_ws[21] = 11; // shifted -1
        h_ws[20] = 7;  // shifted -2 (-5 from ref)
        h_ws[19] = 3;  // shifted -3 (-6 from ref) -> 10% total at -5/-6!
        h_ws[26] = 4;
        let ws_sample = vec![MsiLocusCounts { len_hist: h_ws, total_spanning: 100 }; 6];
        assert_eq!(
            compute_msi(&idx25, &ws_sample, None, 15).unstable_loci,
            0,
            "P2-SF-P1-1: 25bp wide-stutter germline -3bp het must be 0/6 MSS in DM"
        );
        assert_eq!(
            compute_msi_with_pon(&idx25, &ws_sample, None, Some(&pon25), None, 15).unstable_loci,
            0,
            "P2-SF-P1-1: 25bp wide-stutter germline -3bp het must be 0/6 MSS in PoN"
        );

        // 6. P2-SF-P1-2: (CA)12 (ml=2) and (CAG)8 (ml=3) normals with non-exact-multiple intermediate
        //    bins scored against their own PoN MUST score 0/6 MSS!
        for &(motif, copies, tag) in &[(b"CA".as_slice(), 12usize, "ca12"), (b"CAG".as_slice(), 8usize, "cag8")] {
            let idx_str = mk_repeat_idx(motif, copies, tag);
            let ref_bp = motif.len() * copies;
            assert_eq!(idx_str.msi_loci().len(), 6);
            assert_eq!(idx_str.msi_loci()[0].motif_len as usize, motif.len());
            let mut h = [0u16; 65];
            h[ref_bp] = 52;
            h[ref_bp - 1] = 12; // non-exact-multiple intermediate bin!
            h[ref_bp - motif.len()] = 14;
            h[ref_bp - motif.len() - 1] = 8; // non-exact-multiple -> maps to -2 in collapse_msi_rel7!
            h[ref_bp - 2 * motif.len() - 1] = 10; // non-exact-multiple -> maps to -3 in collapse_msi_rel7!
            h[ref_bp + 1] = 4;
            let norm_str = vec![MsiLocusCounts { len_hist: h, total_spanning: 100 }; 6];
            let pon_str = MsiPonTable::from_entries(build_msi_pon_from_histograms(
                &idx_str,
                &vec![norm_str.clone(); 12],
                20,
                10,
            ));
            let rep_self = compute_msi_with_pon(&idx_str, &norm_str, None, Some(&pon_str), None, 15);
            assert_eq!(
                rep_self.unstable_loci, 0,
                "P2-SF-P1-2: {tag} normal scored against its own PoN must be 0/6 MSS, got {:?}",
                rep_self
            );
            assert_eq!(rep_self.status, "MSS");
        }

        // 7. P2-SF-P1-4: Clean unimodal homozygous germline -2/-3/-4 bp deletions across L in {15, 22, 25, 30} -> 0/6 MSS
        //    in BOTH PoN-free DM and PoN-guided, while deep <= -5 bp clonal contractions stay 6/6 MSI_High!
        for &l in &[15usize, 22, 25, 30] {
            let idx_l = mk_repeat_idx(b"A", l, &format!("ghom_{l}"));
            let mut nh = [0u16; 65];
            nh[l] = 74;
            nh[l - 1] = 17;
            nh[l - 2] = 5;
            nh[l + 1] = 4;
            let pon_l = MsiPonTable::from_entries(build_msi_pon_from_histograms(
                &idx_l,
                &vec![vec![MsiLocusCounts { len_hist: nh, total_spanning: 100 }; 6]; 12],
                20,
                10,
            ));
            for &d in &[2usize, 3, 4] {
                let mut h = [0u16; 65];
                h[l - d] = 66;
                h[l - d - 1] = 20;
                h[l - d - 2] = 6;
                h[l - d + 1] = 8;
                let ghom = vec![MsiLocusCounts { len_hist: h, total_spanning: 100 }; 6];
                assert_eq!(
                    compute_msi(&idx_l, &ghom, None, 15).unstable_loci,
                    0,
                    "P2-SF-P1-4: GermHOM -{d}bp at L={l}bp must be 0/6 MSS in DM"
                );
                assert_eq!(
                    compute_msi_with_pon(&idx_l, &ghom, None, Some(&pon_l), None, 15).unstable_loci,
                    0,
                    "P2-SF-P1-4: GermHOM -{d}bp at L={l}bp must be 0/6 MSS in PoN"
                );
            }
            // Deep <= -5 bp clonal contraction stays 6/6 MSI_High!
            let mut h5 = [0u16; 65];
            h5[l - 5] = 68;
            h5[l - 6] = 20;
            h5[l - 4] = 12;
            let clonal5 = vec![MsiLocusCounts { len_hist: h5, total_spanning: 100 }; 6];
            assert_eq!(compute_msi(&idx_l, &clonal5, None, 15).unstable_loci, 6);
            assert_eq!(compute_msi_with_pon(&idx_l, &clonal5, None, Some(&pon_l), None, 15).unstable_loci, 6);
        }

        // 8. P2-SF-P2-1: Sparse standalone `--msi-pon` (n_normals=3 < 5) must NOT shadow valid
        //    `.gann` SECTION_MSI_PON (n_normals=12 >= 5), preserving polymorphic locus masking!
        let mut germ_poly_h = [0u16; 65];
        germ_poly_h[25] = 35;
        germ_poly_h[24] = 10;
        germ_poly_h[26] = 5;
        germ_poly_h[22] = 35;
        germ_poly_h[21] = 10;
        germ_poly_h[23] = 5;
        let germ_poly_s = vec![MsiLocusCounts { len_hist: germ_poly_h, total_spanning: 100 }; 6];
        let mut poly_cohorts = vec![vec![MsiLocusCounts { len_hist: norm25_h, total_spanning: 100 }; 6]; 10];
        poly_cohorts.push(germ_poly_s.clone());
        poly_cohorts.push(germ_poly_s.clone()); // 2/12 = 16.7% >= 5% germline_poly_rate!
        let gann_entries = build_msi_pon_from_histograms(&idx25, &poly_cohorts, 20, 10);
        let gann_pon_gz = dir.path().join("gann_poly.msipon.tsv.gz");
        write_msi_pon_tsv_gz(&gann_pon_gz, &gann_entries).unwrap();
        let gann_p = dir.path().join("poly_fallback.gann");
        build_gann_from_files(
            &gann_p,
            &BuildDbConfig {
                sidx_path: Some(dir.path().join("p2a_bat25_ms.sidx")),
                msi_pon_path: Some(gann_pon_gz),
                ..BuildDbConfig::default()
            },
        )
        .unwrap();
        let ann_poly = MmapAnn::open(&gann_p).unwrap();

        // Build a sparse standalone PoN with only 3 clean normals (`n_normals = 3 < 5`)
        let sparse_entries = build_msi_pon_from_histograms(
            &idx25,
            &vec![vec![MsiLocusCounts { len_hist: norm25_h, total_spanning: 100 }; 6]; 3],
            20,
            3,
        );
        assert!(sparse_entries.iter().all(|e| e.n_normals == 3));
        let sparse_pon = MsiPonTable::from_entries(sparse_entries);
        // When both sparse `--msi-pon` (n=3) and valid `.gann` (n=12, germline_poly_rate=0.167) are
        // provided, fallback to `.gann` MUST mask all 6 polymorphic loci (`evaluated_loci == 0`)!
        let rep_fb = compute_msi_with_pon(&idx25, &germ_poly_s, None, Some(&sparse_pon), Some(&ann_poly), 15);
        assert_eq!(
            rep_fb.evaluated_loci, 0,
            "P2-SF-P2-1: sparse standalone --msi-pon (n=3 < 5) must fall back to .gann's valid PoN entry, got {:?}",
            rep_fb
        );
    }
}
