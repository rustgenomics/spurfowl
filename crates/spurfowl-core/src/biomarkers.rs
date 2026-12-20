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
use crate::sann::{MmapAnn, SannBinding, GNOMAD_FLAG_COMMON_BAF};
use crate::variants::VariantCall;
use genomics_core::stats::{chi2_sf, regularized_gamma_q};
use genomics_qc::sex::{
    is_grch38_chrx_non_par, is_grch38_chrx_non_par_pos1, GRCH38_CHRY_NON_PAR,
};
use rustc_hash::FxHashSet;
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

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

/// Compute MSI across all `.sidx` microsatellite loci (tumor-only baseline or paired vs normal).
pub fn compute_msi(
    idx: &MmapIndex,
    tumor_msi: &[MsiLocusCounts],
    normal_msi: Option<&[MsiLocusCounts]>,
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
            // Single-sample / tumor-only MSI: model a diploid 1- or 2-allele germline locus PLUS
            // expected ±1-motif-unit PCR stutter shoulders (and -2 bp stutter on >=16 bp
            // homopolymers), requiring genuine multi-allele somatic slippage outside the diploid
            // modal+stutter envelope AND elevated Shannon entropy!
            let ml = (loc.motif_len as usize).max(1);
            let mut bins: Vec<(usize, u32)> = Vec::new();
            let mut entropy = 0.0f64;
            let t_tot = t_span as f64;
            for (len_b, &c) in tc.len_hist.iter().enumerate() {
                if c > 0 {
                    let cu = c as u32;
                    bins.push((len_b, cu));
                    let pr = cu as f64 / t_tot;
                    entropy -= pr * pr.log2();
                }
            }
            bins.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

            let active_min = (t_span / 16).max(2); // >=6.25% per active allele
            let active_bins = bins.iter().filter(|&&(_, c)| c >= active_min).count() as u32;
            let (l1, _c1) = bins.first().copied().unwrap_or((ref_bp, 0));
            let (l2, c2) = bins.get(1).copied().unwrap_or((l1, 0));
            let top3 = bins.get(2).map(|&(_, c)| c).unwrap_or(0);
            let third_frac = top3 as f64 / t_tot;

            // Accept a second diploid germline peak if it carries >=12.5% of reads (or >=20% even if adjacent)
            let has_second_germline = c2 >= 3
                && (c2 * 5 >= t_span || (l1.abs_diff(l2) >= 2 * ml && c2 * 8 >= t_span));
            // For long mononucleotide homopolymers (>=16 bp), allow -2 bp PCR contraction stutter
            let allow_down = if loc.motif_len <= 1 && loc.repeat_bp >= 16 {
                2 * ml
            } else {
                ml
            };
            let in_germline_envelope = |b: usize| -> bool {
                let near_p1 = (b <= l1 && l1 - b <= allow_down) || (b >= l1 && b - l1 <= ml);
                if near_p1 {
                    return true;
                }
                if has_second_germline {
                    let near_p2 = (b <= l2 && l2 - b <= ml) || (b >= l2 && b - l2 <= ml);
                    if near_p2 {
                        return true;
                    }
                }
                false
            };

            let mut far_reads = 0u32;
            for &(b, c) in &bins {
                if !in_germline_envelope(b) {
                    far_reads += c;
                }
            }
            let far_frac = far_reads as f64 / t_tot;
            let env_reads = t_span.saturating_sub(far_reads);

            // Background outside-envelope PCR slippage rate scaled by tract length and GC motif
            let is_gc_hp = loc.motif_len <= 1 && matches!(loc.motif[0], b'G' | b'C');
            let base_far = if loc.motif_len <= 1 {
                let extra = 0.012 * (loc.repeat_bp.saturating_sub(12) as f64);
                let gc_add = if is_gc_hp { 0.05 } else { 0.0 };
                (0.03 + extra + gc_add).clamp(0.03, 0.22)
            } else {
                let copies = (loc.repeat_bp / loc.motif_len as u16).saturating_sub(5) as f64;
                (0.02 + 0.008 * copies).clamp(0.02, 0.14)
            };
            let exp_env = (1.0 - base_far) * t_tot;
            let exp_far = base_far * t_tot;
            let obs_env = env_reads as f64;
            let obs_far = far_reads as f64;
            let chi2 = if obs_far > exp_far {
                (obs_env - exp_env).powi(2) / exp_env.max(1.0)
                    + (obs_far - exp_far).powi(2) / exp_far.max(1.0)
            } else {
                0.0
            };
            let p = chi2_sf(chi2, 1.0);
            let min_far_frac = (base_far + 0.09).min(0.28);
            let polydisperse_slippage = active_bins >= 3
                && top3 >= 3
                && third_frac >= 0.08
                && far_reads >= 3
                && far_frac >= min_far_frac
                && entropy >= 1.25
                && p < 0.005;

            // Clonal mononucleotide homopolymer contraction (Bethesda BAT25/BAT26/NR21/NR24 biology):
            // MMR-deficient tumors (e.g. MLH1-loss HCT116) frequently exhibit clonal >=2 bp contractions
            // on 10-13 bp homopolymers or >=3 bp contractions on 14-22 bp homopolymers, whereas healthy
            // diploid germline polymorphisms are predominantly +-1 bp (or -2 bp on >=14 bp tracts).
            let clonal_hp_contraction = if loc.motif_len <= 1 && (10..=22).contains(&loc.repeat_bp)
            {
                let min_del: usize = if loc.repeat_bp <= 13 { 2 } else { 3 };
                let max_del_bin = ref_bp.saturating_sub(min_del);
                let deep_del_reads: u32 = tc.len_hist[..=max_del_bin].iter().map(|&c| c as u32).sum();
                let deep_del_frac = deep_del_reads as f64 / t_tot;
                let modal_contracted = l1 <= max_del_bin;
                deep_del_reads >= 5
                    && non_ref_frac >= 0.50
                    && (deep_del_frac >= 0.40 || (modal_contracted && deep_del_frac >= 0.30))
            } else {
                false
            };

            let p_out = if clonal_hp_contraction && p >= 0.005 {
                1e-6
            } else {
                p
            };
            (p_out, polydisperse_slippage || clonal_hp_contraction)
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
    let mut obs_sites: Vec<(u32, u32, f64)> = Vec::new(); // (minor_cnt, dp, pop_minor_af)

    // Band width 0.25 retains >15-25% contaminated homozygous sites while truncation conditioning
    // + a 2% uniform LOH outlier floor keep both clean and LOH-heavy tumors unbiased!
    const HOM_BAND: f64 = 0.25;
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
                let dp = counts.ref_cnt + counts.alt_cnt;
                if dp < 20 {
                    continue;
                }
                let af = counts.alt_cnt as f64 / dp as f64;
                if af <= HOM_BAND {
                    obs_sites.push((counts.alt_cnt, dp, s.af_popmax as f64));
                } else if af >= 1.0 - HOM_BAND {
                    obs_sites.push((counts.ref_cnt, dp, 1.0 - s.af_popmax as f64));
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
                    let dp = counts.ref_cnt + counts.alt_cnt;
                    if dp < 20 {
                        continue;
                    }
                    let af = counts.alt_cnt as f64 / dp as f64;
                    let maf = (fp.maf as f64).clamp(0.05, 0.50);
                    if af <= HOM_BAND {
                        obs_sites.push((counts.alt_cnt, dp, maf));
                    } else if af >= 1.0 - HOM_BAND {
                        obs_sites.push((counts.ref_cnt, dp, 1.0 - maf));
                    }
                }
            }
        }
    }

    let method = if !obs_sites.is_empty() {
        "RefFree_Population_MLE"
    } else {
        // Sort keys before iterating so float summation order is 100% invariant between live & .sprof!
        let mut keys: Vec<u64> = profile.tracked_sites.keys().copied().collect();
        keys.sort_unstable();
        for gkey in keys {
            let &(_, _, counts) = &profile.tracked_sites[&gkey];
            let dp = counts.ref_cnt + counts.alt_cnt;
            if dp < 20 {
                continue;
            }
            let af = counts.alt_cnt as f64 / dp as f64;
            if af <= HOM_BAND {
                obs_sites.push((counts.alt_cnt, dp, 0.30));
            } else if af >= 1.0 - HOM_BAND {
                obs_sites.push((counts.ref_cnt, dp, 0.30));
            }
        }
        "RefFree_HomMinor"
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

    // Truncation-conditioned 3-component contaminant genotype mixture MLE over
    // alpha in [0.000 .. 0.300] (step 0.002) with a 2% uniform LOH/outlier floor so:
    //  - 15-30% cross-contamination does NOT suffer downward truncation collapse, AND
    //  - rare LOH-shifted tumor het SNPs near 0.15-0.25 do NOT inflate clean samples!
    let mut best_alpha = 0.0f64;
    let mut best_ll = f64::NEG_INFINITY;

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
            let t1 = s.ln_two_fq + s.lb + s.mf * ln_p_het + s.rf * ln_1m_p_het;
            let t2 = s.ln_ff + s.lb + s.mf * ln_p_hom + s.rf * ln_1m_p_hom;
            let hi = s.t0.max(t1).max(t2);
            let raw_ll = hi + ((s.t0 - hi).exp() + (t1 - hi).exp() + (t2 - hi).exp()).ln();
            let z = s.z0
                + s.two_fq * fast_binom_cdf(s.dp, s.k_max, p_het)
                + s.ff * fast_binom_cdf(s.dp, s.k_max, p_hom);
            let cond_term = ln_098 + (raw_ll - z.max(1e-6).ln());
            let hi2 = cond_term.max(s.unif_term);
            ll += hi2 + ((cond_term - hi2).exp() + (s.unif_term - hi2).exp()).ln();
        }
        if ll > best_ll {
            best_ll = ll;
            best_alpha = alpha;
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
        if chry_bp > 0 && chry_ratio < 0.10 {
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

        // 3. Clonal MSI-High tumor with >=3 bp mononucleotide contraction (e.g. MLH1-loss HCT116) -> MSI_High!
        let mut msi_clonal = vec![MsiLocusCounts::default(); n_loci];
        for (c, loc) in msi_clonal.iter_mut().zip(idx.msi_loci()) {
            let rbp = (loc.repeat_bp as usize).min(64);
            c.len_hist[rbp.saturating_sub(3)] = 32;
            c.len_hist[rbp.saturating_sub(4)] = 12;
            c.len_hist[rbp.saturating_sub(2)] = 6;
            c.total_spanning = 50;
        }
        let rep_clonal = compute_msi(&idx, &msi_clonal, None, 15);
        assert_eq!(rep_clonal.status, "MSI_High", "Clonal mononucleotide contraction must be MSI_High, got {:?}", rep_clonal);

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
}
