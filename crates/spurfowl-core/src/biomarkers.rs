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
            // Scale downward PCR contraction stutter envelope smoothly with homopolymer tract length
            // (`>= 16 bp`: -2 bp; `>= 20 bp`: -3 bp; `>= 28 bp`: -4 bp) so heavy Illumina stutter
            // on 20–35 bp tracts at 300x stays MSS without masking polydisperse MSI slippage.
            let allow_down = if loc.motif_len <= 1 && loc.repeat_bp >= 28 {
                4 * ml
            } else if loc.motif_len <= 1 && loc.repeat_bp >= 20 {
                3 * ml
            } else if loc.motif_len <= 1 && loc.repeat_bp >= 16 {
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
            let min_del: usize = if loc.repeat_bp <= 13 {
                2
            } else if loc.repeat_bp <= 22 {
                3
            } else {
                4
            };
            let max_del_bin = ref_bp.saturating_sub(min_del);
            let deep_del_reads: u32 = tc.len_hist[..=max_del_bin].iter().map(|&c| c as u32).sum();
            let deep_del_frac = deep_del_reads as f64 / t_tot;
            let polydisperse_slippage = (active_bins >= 3
                && top3 >= 3
                && third_frac >= 0.08
                && far_reads >= 3
                && far_frac >= min_far_frac
                && entropy >= 1.25
                && p < 0.005)
                || (active_bins >= 4
                    && top3 >= 3
                    && third_frac >= 0.15
                    && far_reads >= 5
                    && far_frac >= 0.15
                    && deep_del_reads >= 5
                    && deep_del_frac >= 0.35
                    && entropy >= 1.75);

            // Clonal mononucleotide homopolymer contraction (Bethesda BAT25/BAT26/NR21/NR24 biology):
            // MMR-deficient tumors (e.g. MLH1-loss HCT116) frequently exhibit clonal >=2 bp contractions
            // on 10-13 bp homopolymers, >=3 bp contractions on 14-22 bp homopolymers, or >=4 bp
            // contractions on 23-35 bp homopolymers (BAT-25/BAT-26).
            // - For -2/-3/-4 bp shifts, require genuine reference-allele depletion (`ref_frac < 0.20`)
            //   so germline heterozygous -2/-3/-4 bp alleles (`ref_frac ~ 0.35`) and heavy stutter stay MSS.
            // - For deeper `>= 5 bp` contractions (`len <= ref_bp - 5`, hallmark of BAT-25/BAT-26 MSI-H),
            //   neither germline -2/-3/-4 bp hets nor heavy polymerase stutter place >=35% of reads at
            //   `<= ref_bp - 5`, so we retain sensitivity down to 40% tumor purity (`ref_frac <= 0.50`)
            //   and heterozygous somatic contractions!
            let ref_frac = ref_reads as f64 / t_tot;
            let clonal_hp_contraction = if loc.motif_len <= 1 && (10..=35).contains(&loc.repeat_bp)
            {
                let modal_contracted = l1 <= max_del_bin;
                let hom_depleted = deep_del_reads >= 5
                    && non_ref_frac >= 0.50
                    && ref_frac < 0.20
                    && (deep_del_frac >= 0.55 || (modal_contracted && deep_del_frac >= 0.30));
                let deep5_clonal = if ref_bp >= 15 {
                    let deep5_reads: u32 = tc.len_hist[..=ref_bp - 5]
                        .iter()
                        .map(|&c| c as u32)
                        .sum();
                    let deep5_frac = deep5_reads as f64 / t_tot;
                    deep5_reads >= 5
                        && deep5_frac >= 0.35
                        && ref_frac <= 0.50
                        && non_ref_frac >= 0.50
                } else {
                    false
                };
                hom_depleted || deep5_clonal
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
}
