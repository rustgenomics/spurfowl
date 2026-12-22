//! Allele-specific WES Copy Number (CNV), cnLOH, focal amplifications & homozygous deletions
//! (*CDKN2A*, *PTEN*, *BRCA2*, *EGFR*, *ERBB2*, *MYC*, etc.), and joint Tumor Purity & Ploidy
//! estimation.
//!
//! Phase 3 upgrades:
//! 1. **GC-content + target-length normalization** + outlier-clipped PoN PCA projection (`[-1, 1]`).
//! 2. **Iterative Purity-Aware 9-State Viterbi HMM** (`HomDel`, `HemDel`, `Neutral`, `cnLOH`,
//!    `Gain_2_1`, `BalGain_2_2`, `Amp_High`, `LOH_3_0`, `Gain_3_1`): Pass 1 detects altered
//!    segments (with a low-purity probe for 15–25% tumors) -> grid-search `(purity, ploidy)` ->
//!    Pass 2 re-segments using purity-adjusted `log2R(α, ψ)` and `BAF(α)` so 15–100%-purity
//!    diploid, aneuploid, and WGD (`4n`) genomes are accurately recovered!
//! 3. **Overdispersed Beta-Binomial BAF emission (`rho = 0.03`)**: prevents deep 300× SNPs from
//!    overpowering `log2R` log-likelihoods.
//! 4. **Matched-Normal Confirmed Het-SNP Injection** in paired mode: retains high-purity LOH sites
//!    (`tumor_af < 0.05` or `> 0.95`) confirmed heterozygous in Normal, while excluding `.sann`
//!    `HlaMhc` / `SegDupParalog` masked regions!
//! 5. **Per-target `.cnv.tsv.gz`**, `.cnv.segments.tsv`, and `.cnv.focal.tsv` outputs with
//!    single-exon capture-dropout protection on tumor-only `Focal_HomDel`.

use crate::error::Result;
use crate::index::MmapIndex;
use crate::pileup::{unpack_alt_key, unpack_genomic_key, ProfileResult};
use crate::sann::{MaskedRegionKind, MmapAnn, SannBinding};
use crate::variants::ln_binom;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use genomics_core::stats::{ln_gamma, regularized_gamma_p};
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum CnvState {
    HomDel = 0,
    HemDel = 1,
    Neutral = 2,
    CnLoh = 3,
    Gain21 = 4,
    BalGain22 = 5,
    AmpHigh = 6,
    Loh30 = 7,
    Gain31 = 8,
}

impl CnvState {
    pub const ALL: [Self; 9] = [
        Self::HomDel,
        Self::HemDel,
        Self::Neutral,
        Self::CnLoh,
        Self::Gain21,
        Self::BalGain22,
        Self::AmpHigh,
        Self::Loh30,
        Self::Gain31,
    ];

    pub const fn as_str(self) -> &'static str {
        match self {
            Self::HomDel => "HomDel",
            Self::HemDel => "HemDel",
            Self::Neutral => "Neutral",
            Self::CnLoh => "cnLOH",
            Self::Gain21 => "Gain_2_1",
            Self::BalGain22 => "BalGain_2_2",
            Self::AmpHigh => "Amp_High",
            Self::Loh30 => "LOH_3_0",
            Self::Gain31 => "Gain_3_1",
        }
    }

    pub const fn total_cn(self) -> (u8, u8) {
        match self {
            Self::HomDel => (0, 0),
            Self::HemDel => (1, 0),
            Self::Neutral => (1, 1),
            Self::CnLoh => (2, 0),
            Self::Gain21 => (2, 1),
            Self::BalGain22 => (2, 2),
            Self::AmpHigh => (5, 1),
            Self::Loh30 => (3, 0),
            Self::Gain31 => (3, 1),
        }
    }

    /// Purity- and ploidy-adjusted expected `log2R` for state `(maj, min)`.
    #[inline]
    pub fn expected_log2r_for(self, purity: f64, ploidy: f64) -> f64 {
        let (maj, min) = self.total_cn();
        let cn = (maj + min) as f64;
        let denom = (purity * ploidy + (1.0 - purity) * 2.0).max(0.2);
        let num = (purity * cn + (1.0 - purity) * 2.0).max(0.05);
        (num / denom).log2()
    }

    /// Purity-adjusted expected folded major-allele BAF `mu in [0.50, 0.99]`.
    #[inline]
    pub fn expected_baf_mu_for(self, purity: f64) -> f64 {
        let (maj, min) = self.total_cn();
        let cn = (maj + min) as f64;
        let num = purity * (maj as f64) + (1.0 - purity);
        let den = (purity * cn + (1.0 - purity) * 2.0).max(0.1);
        let raw = num / den;
        raw.max(1.0 - raw).clamp(0.50, 0.99)
    }
}

/// Overdispersed Beta-Binomial log-PMF `ln P(k | n, mu, rho)` (`M = (1 - rho) / rho`).
#[inline]
pub fn ln_betabinom_pmf(n: u32, k: u32, mu: f64, rho: f64) -> f64 {
    if k > n {
        return f64::NEG_INFINITY;
    }
    let p = mu.clamp(1e-4, 1.0 - 1e-4);
    let r = rho.clamp(1e-4, 0.5);
    let m = ((1.0 - r) / r).max(1.0);
    let a = p * m;
    let b = (1.0 - p) * m;
    let nf = n as f64;
    let kf = k as f64;
    ln_binom(n, k)
        + ln_gamma(kf + a)
        + ln_gamma(nf - kf + b)
        - ln_gamma(nf + a + b)
        + ln_gamma(a + b)
        - ln_gamma(a)
        - ln_gamma(b)
}

/// Panel-of-Normals target-depth baseline (supports single matched normal OR multi-sample PCA PoN).
#[derive(Clone, Debug)]
pub struct CnvPonBaseline {
    /// Median normalized log2 depth per target (`len == idx.targets().len()`).
    pub target_median_log2: Vec<f64>,
    /// Orthonormal top-K principal components of PoN target-depth variation (`K x num_targets`).
    pub pca_components: Vec<Vec<f64>>,
    /// True if built from a matched normal or PoN with confirmed capture coverage.
    pub has_reference_baseline: bool,
}

impl CnvPonBaseline {
    /// Build a PoN baseline from a matched-normal target depth profile.
    pub fn from_matched_normal(idx: &MmapIndex, normal_profile: &ProfileResult) -> Self {
        let norm_log2 = gc_and_length_normalized_log2_depth(idx, normal_profile);
        Self {
            target_median_log2: norm_log2,
            pca_components: Vec::new(),
            has_reference_baseline: true,
        }
    }

    /// Build a multi-normal PCA-denoised PoN baseline from a matrix of normal samples (`samples x targets`).
    pub fn from_normal_matrix(sample_log2_rows: &[Vec<f64>], max_pcs: usize) -> Option<Self> {
        let n_samples = sample_log2_rows.len();
        if n_samples == 0 {
            return None;
        }
        let n_targets = sample_log2_rows[0].len();
        if n_targets == 0 || sample_log2_rows.iter().any(|r| r.len() != n_targets) {
            return None;
        }

        // Per-target median across normals
        let mut medians = vec![0.0f64; n_targets];
        let mut col = Vec::with_capacity(n_samples);
        for (t, med_slot) in medians.iter_mut().enumerate().take(n_targets) {
            col.clear();
            for row in sample_log2_rows {
                if let Some(&v) = row.get(t) {
                    if v.is_finite() {
                        col.push(v);
                    }
                }
            }
            *med_slot = median_f64(&mut col);
        }

        // Centered residual matrix R (n_samples x n_targets) -> top-K right singular vectors
        let k = max_pcs.min(n_samples.saturating_sub(1)).min(5);
        let mut resid: Vec<Vec<f64>> = sample_log2_rows
            .iter()
            .map(|r| {
                r.iter()
                    .enumerate()
                    .map(|(t, &v)| if v.is_finite() { v - medians[t] } else { 0.0 })
                    .collect()
            })
            .collect();

        let mut pcs: Vec<Vec<f64>> = Vec::with_capacity(k);
        for pc_i in 0..k {
            let mut v = vec![0.0f64; n_targets];
            for (t, slot) in v.iter_mut().enumerate() {
                *slot = (((t.wrapping_mul(31) + pc_i * 17 + 1) % 97) as f64 / 97.0) - 0.5;
            }
            normalize_vec(&mut v);
            let mut converged_nonzero = false;
            for _ in 0..12 {
                let mut u = vec![0.0f64; n_samples];
                for (si, row) in resid.iter().enumerate() {
                    let mut dot = 0.0;
                    for t in 0..n_targets {
                        dot += row[t] * v[t];
                    }
                    u[si] = dot;
                }
                let mut v_next = vec![0.0f64; n_targets];
                for (si, row) in resid.iter().enumerate() {
                    let ui = u[si];
                    for t in 0..n_targets {
                        v_next[t] += row[t] * ui;
                    }
                }
                for prev in &pcs {
                    let dot: f64 = v_next.iter().zip(prev).map(|(a, b)| a * b).sum();
                    for t in 0..n_targets {
                        v_next[t] -= dot * prev[t];
                    }
                }
                if normalize_vec(&mut v_next) < 1e-9 {
                    converged_nonzero = false;
                    break;
                }
                v = v_next;
                converged_nonzero = true;
            }
            if !converged_nonzero {
                break;
            }
            for row in &mut resid {
                let proj: f64 = row.iter().zip(&v).map(|(a, b)| a * b).sum();
                for t in 0..n_targets {
                    row[t] -= proj * v[t];
                }
            }
            pcs.push(v);
        }

        Some(Self {
            target_median_log2: medians,
            pca_components: pcs,
            has_reference_baseline: true,
        })
    }

    /// Load a `cohort_cnv_pon.tsv` (plain or `.gz`) written by `spurfowl cohort-qc`.
    /// Safely handles leading `#` comment lines before the header!
    pub fn from_tsv(path: &Path, expected_targets: usize) -> Result<Self> {
        let mut f = File::open(path)?;
        let mut magic = [0u8; 2];
        let n = f.read(&mut magic)?;
        let is_gz = n >= 2 && magic == [0x1f, 0x8b];
        let f2 = File::open(path)?;
        let reader: Box<dyn BufRead> = if is_gz {
            Box::new(BufReader::new(MultiGzDecoder::new(f2)))
        } else {
            Box::new(BufReader::new(f2))
        };

        let mut rows: Vec<Vec<f64>> = Vec::new();
        let mut header_parsed = false;
        for line_res in reader.lines() {
            let line = line_res?;
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = s.split('\t').collect();
            if !header_parsed && cols.first().is_some_and(|c| *c == "Target_ID") {
                let n_samples = cols.len().saturating_sub(4);
                rows = vec![vec![f64::NAN; expected_targets]; n_samples];
                header_parsed = true;
                continue;
            }
            header_parsed = true;
            if cols.len() >= 5 {
                if rows.is_empty() {
                    let n_samples = cols.len().saturating_sub(4);
                    rows = vec![vec![f64::NAN; expected_targets]; n_samples];
                }
                let tid: usize = match cols[0].parse() {
                    Ok(v) if v < expected_targets => v,
                    _ => continue,
                };
                for (si, &val_s) in cols[4..].iter().enumerate() {
                    if let Some(row) = rows.get_mut(si) {
                        row[tid] = val_s.parse().unwrap_or(f64::NAN);
                    }
                }
            }
        }

        if let Some(pon) = Self::from_normal_matrix(&rows, 4) {
            Ok(pon)
        } else {
            Ok(Self {
                target_median_log2: vec![0.0; expected_targets],
                pca_components: Vec::new(),
                has_reference_baseline: false,
            })
        }
    }

    /// Load a CNV PoN TSV and strictly validate that `Chrom`, `Start`, and `End` match `idx`.
    pub fn from_tsv_for_index(path: &Path, idx: &MmapIndex) -> Result<Self> {
        let mut f = File::open(path).map_err(|e| crate::error::SpurfowlError::io_path(path, e))?;
        let mut magic = [0u8; 2];
        let n = f.read(&mut magic).map_err(|e| crate::error::SpurfowlError::io_path(path, e))?;
        let is_gz = n >= 2 && magic == [0x1f, 0x8b];
        let f2 = File::open(path).map_err(|e| crate::error::SpurfowlError::io_path(path, e))?;
        let reader: Box<dyn BufRead> = if is_gz {
            Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(f2)))
        } else {
            Box::new(BufReader::new(f2))
        };
        let targets = idx.targets();
        let mut checked = 0usize;
        let mut mismatched = 0usize;
        for line_res in reader.lines() {
            let line = line_res?;
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') || s.starts_with("Target_ID\t") {
                continue;
            }
            let cols: Vec<&str> = s.split('\t').collect();
            if cols.len() < 5 {
                continue;
            }
            let Ok(tid) = cols[0].parse::<usize>() else {
                continue;
            };
            let Some(t) = targets.get(tid) else {
                mismatched += 1;
                checked += 1;
                continue;
            };
            let cname = idx.chrom_name(t.chrom_id);
            let s_ok = cols[2].parse::<u32>().ok() == Some(t.core_start);
            let e_ok = cols[3].parse::<u32>().ok() == Some(t.core_end);
            checked += 1;
            if cols[1] != cname || !s_ok || !e_ok {
                mismatched += 1;
            }
        }
        if checked == 0 || mismatched > 0 {
            return Err(crate::error::SpurfowlError::Mismatch(format!(
                "CNV PoN {} does not match .sidx target coordinates ({mismatched}/{checked} targets mismatched)",
                path.display()
            )));
        }
        Self::from_tsv(path, targets.len())
    }
}

/// One segmented allele-specific copy-number region.
#[derive(Clone, Debug)]
pub struct CnvSegment {
    pub chrom_id: u32,
    pub chrom: String,
    pub start: u32,
    pub end: u32,
    pub num_targets: usize,
    pub num_het_snps: usize,
    pub mean_log2r: f64,
    pub mean_baf: f64,
    pub mean_het_dp: f64,
    pub state: CnvState,
    pub major_cn: u8,
    pub minor_cn: u8,
}

/// One focal gene-level amplification or homozygous deletion event.
#[derive(Clone, Debug)]
pub struct FocalCnvEvent {
    pub chrom: String,
    pub start: u32,
    pub end: u32,
    pub gene: String,
    pub event_type: &'static str,
    pub num_targets: usize,
    pub mean_log2r: f64,
    pub est_copy_number: f64,
}

/// Complete WES CNV, cnLOH, focal event, and purity/ploidy report.
#[derive(Clone, Debug)]
pub struct CnvReport {
    pub segments: Vec<CnvSegment>,
    pub focal_events: Vec<FocalCnvEvent>,
    pub estimated_purity: f64,
    pub estimated_ploidy: f64,
    pub target_log2r: Vec<f64>,
    pub target_states: Vec<CnvState>,
}

/// Compute GC-bin and target-length normalized `log2(RPKM)` per target.
pub fn gc_and_length_normalized_log2_depth(idx: &MmapIndex, profile: &ProfileResult) -> Vec<f64> {
    let targets = idx.targets();
    let n = targets.len();
    if n == 0 {
        return Vec::new();
    }
    let total_reads: f64 = profile.target_read_counts.iter().sum::<u64>().max(1) as f64;
    let mut raw_log2 = vec![0.0f64; n];
    let mut gc_bins: [Vec<f64>; 10] = Default::default();

    for (i, t) in targets.iter().enumerate() {
        let len_kb = (t.seq_len.max(1) as f64) / 1000.0;
        let rc = profile.target_read_counts[i] as f64;
        let rpkm = (rc + 0.5) / (len_kb * (total_reads / 1e6).max(1e-6));
        let l2 = rpkm.max(1e-4).log2();
        raw_log2[i] = l2;
        let bin = ((t.gc_x1000 as usize) / 100).min(9);
        if rc > 0.0 {
            gc_bins[bin].push(l2);
        }
    }

    let mut all_pos: Vec<f64> = raw_log2
        .iter()
        .enumerate()
        .filter(|&(i, _)| profile.target_read_counts[i] > 0)
        .map(|(_, &v)| v)
        .collect();
    let global_med = median_f64(&mut all_pos);
    let mut bin_meds = [global_med; 10];
    for b in 0..10 {
        if gc_bins[b].len() >= 5 {
            bin_meds[b] = median_f64(&mut gc_bins[b]);
        }
    }

    for (i, t) in targets.iter().enumerate() {
        let bin = ((t.gc_x1000 as usize) / 100).min(9);
        raw_log2[i] -= bin_meds[bin];
    }
    raw_log2
}

/// Single-sample CNV + purity/ploidy entry point (delegates to full purity-aware engine).
pub fn call_cnv_and_purity(
    idx: &MmapIndex,
    profile: &ProfileResult,
    pon: Option<&CnvPonBaseline>,
) -> CnvReport {
    call_cnv_and_purity_full(idx, profile, None, pon, None, None)
}

/// Full allele-specific CNV, cnLOH, focal event, and iterative purity/ploidy engine supporting
/// matched-normal confirmed het-SNP injection and `.sann` `MaskedRegions` BAF filtering!
pub fn call_cnv_and_purity_full(
    idx: &MmapIndex,
    profile: &ProfileResult,
    normal_profile: Option<&ProfileResult>,
    pon: Option<&CnvPonBaseline>,
    ann: Option<&MmapAnn>,
    binding: Option<&SannBinding>,
) -> CnvReport {
    let targets = idx.targets();
    let n = targets.len();
    if n == 0 {
        return CnvReport {
            segments: Vec::new(),
            focal_events: Vec::new(),
            estimated_purity: 1.0,
            estimated_ploidy: 2.0,
            target_log2r: Vec::new(),
            target_states: Vec::new(),
        };
    }

    let mut log2r = gc_and_length_normalized_log2_depth(idx, profile);

    // If a matched normal is supplied without an explicit PoN, automatically build its baseline!
    let auto_pon = if pon.is_none() {
        normal_profile.map(|np| CnvPonBaseline::from_matched_normal(idx, np))
    } else {
        None
    };
    let eff_pon = pon.or(auto_pon.as_ref());

    // Subtract PoN / matched-normal baseline & project out top-K PCA noise components
    // using outlier-clipped log2R ([-1.0, 1.0]) for projection so focal MYC amps don't skew PCA!
    let has_ref_baseline = eff_pon.is_some_and(|p| p.has_reference_baseline);
    if let Some(p) = eff_pon {
        if p.target_median_log2.len() == n {
            for i in 0..n {
                log2r[i] -= p.target_median_log2[i];
            }
            for pc in &p.pca_components {
                if pc.len() == n {
                    let proj: f64 = log2r
                        .iter()
                        .zip(pc)
                        .map(|(&a, &b)| a.clamp(-1.0, 1.0) * b)
                        .sum();
                    for i in 0..n {
                        log2r[i] -= proj * pc[i];
                    }
                }
            }
        }
    }

    // Autosomal centering:
    // - With a PoN/matched-normal baseline (`has_ref_baseline`), center on the block-median
    //   winsorized linear-scale mean so `log2R_i = log2((α·CN_i + (1-α)·2) / (α·ψ + (1-α)·2))`
    //   remains unbiased on skewed aneuploidies (e.g., 60% CN=2 / 40% CN=4, ψ=2.8) and WGD (`4n`),
    //   while block medians + [-2, 2] clamping cancel exon-level noise and focal outlier amps!
    // - Without a reference baseline (`!has_ref_baseline`), retain autosomal median centering so
    //   wide un-denoised capture-efficiency dispersion does not induce a Jensen's inequality shift.
    if has_ref_baseline {
        let mut lin_sum = 0.0f64;
        let mut w_sum = 0.0f64;
        let mut block_buf: Vec<f64> = Vec::with_capacity(8);
        for (cid, chrom) in idx.chroms().iter().enumerate() {
            if is_sex_or_mt(idx.chrom_name(cid as u32)) {
                continue;
            }
            let first = chrom.first_target as usize;
            let cnt = chrom.num_targets as usize;
            let mut offset = 0usize;
            while offset < cnt {
                let len = (cnt - offset).min(8);
                block_buf.clear();
                block_buf.extend_from_slice(&log2r[first + offset..first + offset + len]);
                let m = median_f64(&mut block_buf).clamp(-2.0, 2.0);
                let w = len as f64;
                lin_sum += w * 2.0f64.powf(m);
                w_sum += w;
                offset += len;
            }
        }
        if w_sum > 0.0 && lin_sum > 0.0 {
            let center = (lin_sum / w_sum).log2();
            for v in &mut log2r {
                *v -= center;
            }
        }
    } else {
        let mut auto_vals: Vec<f64> = targets
            .iter()
            .enumerate()
            .filter(|&(_, t)| !is_sex_or_mt(idx.chrom_name(t.chrom_id)))
            .map(|(i, _)| log2r[i])
            .collect();
        if !auto_vals.is_empty() {
            let center = median_f64(&mut auto_vals);
            for v in &mut log2r {
                *v -= center;
            }
        }
    }

    // Sex-chromosome ploidy adjustment (R2-P1-3 / R3-P1-1):
    // - When `has_ref_baseline` is true (`Paired` or `TO+PoN`), NEVER apply a `+1.0` haploid sex
    //   shift (normal/PoN already normalized sex chromosomes), and set `skip_chry = true` whenever
    //   raw non-PAR `y_dp / auto_dp < 0.08` (female XX, female XO, Turner 45,X).
    // - In baseline-free `TO-Raw` (`!has_ref_baseline`), separate haploid male baseline from
    //   female `skip_chry` using non-PAR `chrX` het-SNP presence:
    //   - True males have either `y_ratio >= 0.20`, OR haploid `chrX` (`x_ratio <= 0.72` with
    //     `< 3` non-PAR `chrX` het SNPs) plus either residual `chrY` (`y_ratio >= 0.04`) or deep
    //     haploid `chrX` (`x_ratio <= 0.65`, recovering complete & partial male LOY with `chrX`
    //     neutral and `chrY` HomDel!).
    //   - Female XO / XX samples have either diploid `chrX` (`x_ratio > 0.65`) or `>= 3` non-PAR
    //     `chrX` germline het SNPs (retained even at 90% purity XO), so they get `male_like = false`
    //     and `skip_chry = true` (leaving `chrX` as `HemDel(1:0)` and `chrY = []`).
    let mut skip_chry = false;
    let chroms = idx.chroms();
    let is_non_par_sex = |cn: &str, t: &crate::index::TargetRecord| -> bool {
        let c_len = chroms[t.chrom_id as usize].length;
        if c_len <= 10_000_000 {
            return true;
        }
        match cn {
            "chrX" | "X" => t.core_start > 2_781_479 && t.core_end < 155_701_383,
            "chrY" | "Y" => t.core_start > 2_781_479 && t.core_end < 56_887_903,
            _ => false,
        }
    };
    let sex_ref_prof = normal_profile.unwrap_or(profile);
    let mut auto_b = 0u64;
    let mut auto_l = 0u64;
    let mut y_b = 0u64;
    let mut y_l = 0u64;
    let mut x_b = 0u64;
    let mut x_l = 0u64;
    for (i, t) in targets.iter().enumerate() {
        let cn = idx.chrom_name(t.chrom_id);
        if cn == "chrY" || cn == "Y" {
            if is_non_par_sex(cn, t) {
                y_b += sex_ref_prof.target_base_counts[i];
                y_l += t.seq_len as u64;
            }
        } else if cn == "chrX" || cn == "X" {
            if is_non_par_sex(cn, t) {
                x_b += sex_ref_prof.target_base_counts[i];
                x_l += t.seq_len as u64;
            }
        } else if !is_sex_or_mt(cn) {
            auto_b += sex_ref_prof.target_base_counts[i];
            auto_l += t.seq_len as u64;
        }
    }
    let auto_dp_sex = if auto_l > 0 { auto_b as f64 / auto_l as f64 } else { 0.0 };
    let y_dp_sex = if y_l > 0 { y_b as f64 / y_l as f64 } else { 0.0 };
    let x_dp_sex = if x_l > 0 { x_b as f64 / x_l as f64 } else { 0.0 };
    if has_ref_baseline {
        if auto_l > 0 && y_l > 0 && auto_dp_sex >= 5.0 && y_dp_sex < 0.08 * auto_dp_sex {
            skip_chry = true;
        }
    } else if auto_l > 0 && auto_dp_sex >= 5.0 {
        let y_ratio = if y_l > 0 { y_dp_sex / auto_dp_sex } else { 0.0 };
        let x_ratio = if x_l > 0 { x_dp_sex / auto_dp_sex } else { 1.0 };
        let mut chrx_het_sites = 0usize;
        for (&gkey, &(_, _, counts)) in &sex_ref_prof.tracked_sites {
            let dp = counts.ref_cnt + counts.alt_cnt;
            if dp < 15 {
                continue;
            }
            let (cid, pos) = unpack_genomic_key(gkey);
            let cn = idx.chrom_name(cid);
            if cn != "chrX" && cn != "X" {
                continue;
            }
            let c_len = chroms[cid as usize].length;
            let non_par = c_len <= 10_000_000 || (pos > 2_781_479 && pos < 155_701_383);
            if !non_par {
                continue;
            }
            let minor = counts.ref_cnt.min(counts.alt_cnt);
            if minor >= 2 && (minor as f64 / dp as f64) >= 0.03 {
                chrx_het_sites += 1;
            }
        }
        let male_like = (y_l > 0 && y_ratio >= 0.20)
            || (x_l > 0
                && x_ratio <= 0.72
                && chrx_het_sites < 3
                && (y_ratio >= 0.04 || x_ratio <= 0.65));
        if male_like {
            for (i, t) in targets.iter().enumerate() {
                let cn = idx.chrom_name(t.chrom_id);
                if (cn == "chrX" || cn == "X" || cn == "chrY" || cn == "Y")
                    && is_non_par_sex(cn, t)
                {
                    log2r[i] += 1.0;
                }
            }
        } else if y_l > 0 && y_dp_sex < 0.08 * auto_dp_sex {
            skip_chry = true;
        }
    }

    // Build matched-normal confirmed heterozygous SNP set when paired normal is available
    let normal_het_keys: Option<FxHashSet<u64>> = normal_profile.map(|np| {
        let mut set = FxHashSet::default();
        for (&gkey, &(_, _, nc)) in &np.tracked_sites {
            let ndp = nc.ref_cnt + nc.alt_cnt;
            if ndp >= 15 {
                let naf = nc.alt_cnt as f64 / ndp as f64;
                if (0.30..=0.70).contains(&naf) {
                    set.insert(gkey);
                }
            }
        }
        set
    });

    // Collect informative germline heterozygous BAF observations per target
    // (excluding HLA/MHC & SegDup masked regions!)
    let mut target_bafs: Vec<Vec<(u32, u32)>> = vec![Vec::new(); n];
    for (&gkey, &(_, _, counts)) in &profile.tracked_sites {
        let dp = counts.ref_cnt + counts.alt_cnt;
        if dp < 15 {
            continue;
        }
        let (cid, pos) = unpack_genomic_key(gkey);
        if let (Some(a), Some(b)) = (ann, binding) {
            if let Some(ann_cid) = b.sidx_to_ann.get(cid as usize).copied().flatten() {
                if matches!(
                    a.is_masked(ann_cid, pos),
                    Some(MaskedRegionKind::Hla | MaskedRegionKind::SegDupParalog)
                ) {
                    continue;
                }
            }
        }
        let include = if let Some(ref nh) = normal_het_keys {
            // Paired mode: include ALL matched-normal confirmed hets (even 100%-purity LOH with af=0.0 or 1.0!)
            nh.contains(&gkey)
        } else {
            let af = counts.alt_cnt as f64 / dp as f64;
            (0.08..=0.92).contains(&af)
        };
        if include {
            if let Some(tid) = idx.find_target_at(cid, pos) {
                target_bafs[tid as usize].push((counts.alt_cnt, dp));
            }
        }
    }
    // DB-free BAF fallback: when no `.sann` tracked SNPs were loaded, harvest high-confidence
    // germline heterozygous SNVs directly from `normal_profile.alt_obs` (paired mode, preserving
    // 100%-purity LOH!) or `profile.alt_obs` (single-sample mode) so BAF & ploidy stay anchored!
    if profile.tracked_sites.is_empty() {
        if let Some(np) = normal_profile {
            for (&akey, nobs) in &np.alt_obs {
                let n_alt = nobs.total();
                if n_alt < 6 || nobs.mean_mapq() < 45.0 || nobs.mean_bq() < 25.0 {
                    continue;
                }
                let (cid, pos, _) = unpack_alt_key(akey);
                let n_dp = np.depth_at(idx, cid, pos).max(n_alt);
                if n_dp < 20 {
                    continue;
                }
                let n_af = n_alt as f64 / n_dp as f64;
                if !(0.32..=0.68).contains(&n_af) {
                    continue;
                }
                let t_alt = profile.alt_obs.get(&akey).map(|o| o.total()).unwrap_or(0);
                let t_dp = profile.depth_at(idx, cid, pos).max(t_alt);
                if t_dp < 15 {
                    continue;
                }
                if let Some(tid) = idx.find_target_at(cid, pos) {
                    target_bafs[tid as usize].push((t_alt, t_dp));
                }
            }
        } else {
            for (&akey, obs) in &profile.alt_obs {
                let alt = obs.total();
                if alt < 5 || obs.mean_mapq() < 45.0 || obs.mean_bq() < 25.0 {
                    continue;
                }
                let (cid, pos, _) = unpack_alt_key(akey);
                let dp = profile.depth_at(idx, cid, pos).max(alt);
                if dp < 20 {
                    continue;
                }
                let af = alt as f64 / dp as f64;
                if (0.20..=0.80).contains(&af) {
                    if let Some(tid) = idx.find_target_at(cid, pos) {
                        target_bafs[tid as usize].push((alt, dp));
                    }
                }
            }
        }
    }
    // Sort per-target BAF observations deterministically by (dp desc, alt desc) so `.take(5)`
    // is 100% invariant across HashMap iteration order and `.sprof` roundtrips!
    for bafs in &mut target_bafs {
        bafs.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| b.0.cmp(&a.0)));
    }

    // Empirical BAF overdispersion `rho_hat` by Method of Moments (`R2-P0-1`):
    // - Paired mode: estimate directly from the matched normal's autosomal het SNPs (`af in [0.15, 0.85]`,
    //   `dp >= 20`) via excess squared deviation `(af - 0.5)^2 - 0.25 / dp`, absorbing both Beta-Binomial
    //   overdispersion and any reference mapping bias, floored at `0.015`.
    // - Tumor-only + PoN mode: estimate per-chromosome `rho_c` across autosomes with `>= 10` het SNPs;
    //   use the lower quartile `q25` on heterogeneous aneuploid tumors (balanced chromosomes), or the
    //   unbiased median `q50` when dispersion is uniform across chromosomes (`q75 <= 1.6 * q25.max(0.015)`,
    //   as in an overdispersed diploid normal), floored at `0.015`.
    // - Un-denoised single-sample mode (`!has_ref_baseline`): floor at `0.025`.
    let emp_baf_rho = estimate_empirical_baf_rho(idx, profile, normal_profile, &target_bafs, has_ref_baseline);

    // Calibrate HMM log2R dispersion & persistence:
    // - Paired / PoN mode: estimate within-chromosome target-to-target noise SD via adjacent-diff
    //   MAD (`1.4826 * median(|Δlr|) / √2`, clamped `[0.12, 0.26]`) and use `emp_baf_rho` (`>= 0.015`).
    // - Un-denoised single-sample mode: capture depth has ~0.55–0.85 exon-to-exon SD; use global
    //   autosomal MAD (`[0.45, 0.90]`) and `emp_baf_rho.max(0.03)` so diploid exomes never shatter.
    let (hmm_sigma, hmm_stay_p, hmm_baf_rho) = if has_ref_baseline {
        let mut adj_diffs: Vec<f64> = Vec::new();
        for (cid, chrom) in idx.chroms().iter().enumerate() {
            if is_sex_or_mt(idx.chrom_name(cid as u32)) {
                continue;
            }
            let first = chrom.first_target as usize;
            let cnt = chrom.num_targets as usize;
            for i in 1..cnt {
                adj_diffs.push((log2r[first + i] - log2r[first + i - 1]).abs());
            }
        }
        let emp_sigma = if adj_diffs.len() >= 10 {
            let mad_diff = median_f64(&mut adj_diffs);
            (1.4826 * mad_diff / std::f64::consts::SQRT_2).clamp(0.08, 0.26)
        } else {
            0.22
        };
        (emp_sigma, 0.995f64, emp_baf_rho)
    } else {
        let mut abs_auto: Vec<f64> = targets
            .iter()
            .enumerate()
            .filter(|&(_, t)| !is_sex_or_mt(idx.chrom_name(t.chrom_id)))
            .map(|(i, _)| log2r[i].abs())
            .collect();
        let mad = median_f64(&mut abs_auto);
        let emp_sigma = (1.4826 * mad).clamp(0.45, 0.90);
        (emp_sigma, 0.9985f64, emp_baf_rho.max(0.03))
    };

    // Iterative Purity-Aware 9-State Viterbi HMM with Multi-Seed Pass-1 & Diploid-Null LRT
    // (`R2-P0-1` & `R2-P1-5`):
    // - In paired/PoN mode, run BOTH a moderate-purity Pass-1 seed (`alpha = 0.65`) AND a
    //   low-purity Pass-1 seed (`alpha = 0.22`) unconditionally (never blocked by a focal amp
    //   making `altered_frac >= 5%`!), refine each through Pass 2, and pick the candidate with
    //   strictly higher autosomal generative HMM log-likelihood.
    // - Accept any non-diploid / low-purity solution ONLY if it beats the all-Neutral diploid
    //   null `(1.0, 2.0)` by a clear likelihood-ratio margin under the sample's own `emp_baf_rho`,
    //   preventing overdispersed diploid normals from EVER emitting false cnLOH!
    let eval_seed = |seed_alpha: f64| -> (f64, f64, Vec<CnvSegment>, Vec<CnvState>, f64) {
        let (segs_p1, _) = run_viterbi_hmm(
            idx,
            &log2r,
            &target_bafs,
            seed_alpha,
            2.0,
            skip_chry,
            hmm_sigma,
            hmm_stay_p,
            hmm_baf_rho,
        );
        let (mut p, mut pl) =
            estimate_purity_ploidy_with_rho(&segs_p1, has_ref_baseline, emp_baf_rho);
        let (mut segs, mut states) = run_viterbi_hmm(
            idx,
            &log2r,
            &target_bafs,
            p,
            pl,
            skip_chry,
            hmm_sigma,
            hmm_stay_p,
            hmm_baf_rho,
        );
        let (p2, pl2) = estimate_purity_ploidy_with_rho(&segs, has_ref_baseline, emp_baf_rho);
        if segs
            .iter()
            .any(|s| !is_sex_or_mt(&s.chrom) && s.state != CnvState::Neutral)
        {
            if (p2 - p).abs() >= 0.05 || (pl2 - pl).abs() >= 0.15 {
                let (segs_r, states_r) = run_viterbi_hmm(
                    idx,
                    &log2r,
                    &target_bafs,
                    p2,
                    pl2,
                    skip_chry,
                    hmm_sigma,
                    hmm_stay_p,
                    hmm_baf_rho,
                );
                segs = segs_r;
                states = states_r;
            }
            p = p2;
            pl = pl2;
        }
        let ll = score_autosomal_cnv_path(
            idx,
            &log2r,
            &target_bafs,
            &states,
            p,
            pl,
            hmm_sigma,
            hmm_stay_p,
            hmm_baf_rho,
        );
        (p, pl, segs, states, ll)
    };

    let (mut purity, mut ploidy, mut segments, mut target_states, mut best_ll) = eval_seed(0.65);
    if has_ref_baseline {
        let cand_low = eval_seed(0.22);
        if cand_low.4 > best_ll + 1.0 {
            purity = cand_low.0;
            ploidy = cand_low.1;
            segments = cand_low.2;
            target_states = cand_low.3;
            best_ll = cand_low.4;
        }
        // Diploid-null likelihood-ratio gate (`R2-P0-1`): compare the winning autosomal path
        // against the all-Neutral `(1.0, 2.0)` null under the empirically estimated `hmm_baf_rho`.
        let has_auto_alt = segments
            .iter()
            .any(|s| !is_sex_or_mt(&s.chrom) && s.state != CnvState::Neutral);
        if has_auto_alt {
            let null_states = vec![CnvState::Neutral; n];
            let null_ll = score_autosomal_cnv_path(
                idx,
                &log2r,
                &target_bafs,
                &null_states,
                1.0,
                2.0,
                hmm_sigma,
                hmm_stay_p,
                hmm_baf_rho,
            );
            let any_lr_alt = segments.iter().any(|s| {
                !is_sex_or_mt(&s.chrom)
                    && s.state != CnvState::Neutral
                    && s.state != CnvState::CnLoh
            });
            let min_lrt = if purity < 0.30 && !any_lr_alt {
                25.0
            } else if purity < 0.30 {
                12.0
            } else {
                8.0
            };
            if best_ll - null_ll < min_lrt {
                purity = 1.0;
                ploidy = 2.0;
                let (segs_null, states_null) = run_viterbi_hmm(
                    idx,
                    &log2r,
                    &target_bafs,
                    1.0,
                    2.0,
                    skip_chry,
                    hmm_sigma,
                    hmm_stay_p,
                    hmm_baf_rho,
                );
                segments = segs_null;
                target_states = states_null;
            }
        }
    }

    let focal_events = detect_focal_gene_events(
        idx,
        &log2r,
        normal_profile,
        has_ref_baseline,
        purity,
        ploidy,
        skip_chry,
    );

    CnvReport {
        segments,
        focal_events,
        estimated_purity: purity,
        estimated_ploidy: ploidy,
        target_log2r: log2r,
        target_states,
    }
}

#[inline]
fn is_sex_or_mt(chrom: &str) -> bool {
    matches!(chrom, "chrX" | "chrY" | "chrM" | "X" | "Y" | "MT" | "M")
}

/// Method-of-moments estimator of Beta-Binomial BAF overdispersion `rho` (including any systematic
/// reference mapping bias) on autosomal heterozygous SNPs (`af in [0.15, 0.85]`, `dp >= 20`).
fn estimate_empirical_baf_rho(
    idx: &MmapIndex,
    profile: &ProfileResult,
    normal_profile: Option<&ProfileResult>,
    target_bafs: &[Vec<(u32, u32)>],
    has_ref_baseline: bool,
) -> f64 {
    let floor_rho = if has_ref_baseline { 0.015 } else { 0.025 };
    if let Some(np) = normal_profile {
        let mut excess_sum = 0.0f64;
        let mut n_snps = 0usize;
        if !np.tracked_sites.is_empty() {
            for (&gkey, &(_, _, nc)) in &np.tracked_sites {
                let (cid, _) = unpack_genomic_key(gkey);
                if is_sex_or_mt(idx.chrom_name(cid)) {
                    continue;
                }
                let dp = nc.ref_cnt + nc.alt_cnt;
                if dp < 20 {
                    continue;
                }
                let af = nc.alt_cnt as f64 / dp as f64;
                if (0.15..=0.85).contains(&af) {
                    let excess = (af - 0.5).powi(2) - 0.25 / (dp as f64);
                    excess_sum += excess;
                    n_snps += 1;
                }
            }
        } else {
            for (&akey, nobs) in &np.alt_obs {
                let n_alt = nobs.total();
                if n_alt < 6 || nobs.mean_mapq() < 45.0 || nobs.mean_bq() < 25.0 {
                    continue;
                }
                let (cid, pos, _) = unpack_alt_key(akey);
                if is_sex_or_mt(idx.chrom_name(cid)) {
                    continue;
                }
                let dp = np.depth_at(idx, cid, pos).max(n_alt);
                if dp < 20 {
                    continue;
                }
                let af = n_alt as f64 / dp as f64;
                if (0.15..=0.85).contains(&af) {
                    let excess = (af - 0.5).powi(2) - 0.25 / (dp as f64);
                    excess_sum += excess;
                    n_snps += 1;
                }
            }
        }
        if n_snps >= 20 {
            let rho_est = 4.0 * (excess_sum / n_snps as f64);
            return rho_est.clamp(floor_rho, 0.08);
        }
        return floor_rho;
    }

    // Tumor-only / PoN mode (no matched normal): compute per-chromosome autosomal BAF dispersion.
    // On aneuploid tumors with LOH/gains, balanced diploid/2:2 chromosomes occupy the lower
    // quartile `q25`; on homogeneous overdispersed normals (`q75 <= 1.6 * q25.max(0.015)`), use
    // the unbiased median `q50` so `rho` is never underestimated by order-statistic bias!
    let _ = profile;
    let mut chr_rhos: Vec<f64> = Vec::new();
    for (cid, chrom) in idx.chroms().iter().enumerate() {
        if is_sex_or_mt(idx.chrom_name(cid as u32)) {
            continue;
        }
        let first = chrom.first_target as usize;
        let cnt = chrom.num_targets as usize;
        let mut ex_sum = 0.0f64;
        let mut ex_n = 0usize;
        for bafs in &target_bafs[first..first + cnt] {
            for &(k, dp) in bafs {
                if dp >= 20 {
                    let af = k as f64 / dp as f64;
                    if (0.15..=0.85).contains(&af) {
                        ex_sum += (af - 0.5).powi(2) - 0.25 / (dp as f64);
                        ex_n += 1;
                    }
                }
            }
        }
        if ex_n >= 10 {
            chr_rhos.push((4.0 * (ex_sum / ex_n as f64)).max(0.0));
        }
    }
    if chr_rhos.len() >= 4 {
        chr_rhos.sort_unstable_by(|a, b| a.total_cmp(b));
        let q25 = chr_rhos[chr_rhos.len() / 4];
        let q50 = chr_rhos[chr_rhos.len() / 2];
        let q75 = chr_rhos[(chr_rhos.len() * 3) / 4];
        let chosen = if q75 <= 1.6 * q25.max(floor_rho) {
            q50
        } else {
            q25
        };
        return chosen.clamp(floor_rho, 0.08);
    }
    floor_rho
}

/// Evaluate exact autosomal joint HMM log-probability of a called state path `(target_states)`
/// under `(purity, ploidy)` for multi-seed model comparison and Diploid-Null LRT gating.
#[allow(clippy::too_many_arguments)]
fn score_autosomal_cnv_path(
    idx: &MmapIndex,
    log2r: &[f64],
    target_bafs: &[Vec<(u32, u32)>],
    target_states: &[CnvState],
    purity: f64,
    ploidy: f64,
    base_sigma: f64,
    stay_p: f64,
    baf_rho: f64,
) -> f64 {
    let baseline_st = if ploidy >= 3.0 {
        CnvState::BalGain22
    } else {
        CnvState::Neutral
    };
    let stay_lp = stay_p.ln();
    let switch_lp = ((1.0 - stay_p) / 8.0).ln();
    let exp_lr: [f64; 9] =
        std::array::from_fn(|s| CnvState::ALL[s].expected_log2r_for(purity, ploidy));
    let exp_mu: [f64; 9] = std::array::from_fn(|s| CnvState::ALL[s].expected_baf_mu_for(purity));

    let mut total_ll = 0.0f64;
    for (cid, chrom) in idx.chroms().iter().enumerate() {
        if is_sex_or_mt(idx.chrom_name(cid as u32)) {
            continue;
        }
        let first = chrom.first_target as usize;
        let cnt = chrom.num_targets as usize;
        for local_i in 0..cnt {
            let tid = first + local_i;
            let st = target_states[tid];
            let s_idx = st as usize;
            let lr = log2r[tid].clamp(-4.0, 4.0);
            let diff = lr - exp_lr[s_idx];
            let sigma = if st == CnvState::AmpHigh || st == CnvState::HomDel {
                (base_sigma * 1.9).max(0.50)
            } else {
                base_sigma
            };
            let mut emit = -0.5 * (diff / sigma).powi(2) - sigma.ln();
            let mu = exp_mu[s_idx];
            for &(k, n_dp) in target_bafs[tid].iter().take(5) {
                let ll1 = ln_betabinom_pmf(n_dp, k, mu, baf_rho);
                let ll2 = ln_betabinom_pmf(n_dp, k, 1.0 - mu, baf_rho);
                let hi = ll1.max(ll2);
                emit += 0.65
                    * (hi
                        + ((ll1 - hi).exp() + (ll2 - hi).exp()).ln()
                        - std::f64::consts::LN_2);
            }
            if local_i == 0 {
                let init_prior = if st == baseline_st { -0.1 } else { -2.0 };
                total_ll += init_prior + emit;
            } else {
                let prev = target_states[tid - 1];
                let trans = if prev == st { stay_lp } else { switch_lp };
                total_ll += trans + emit;
            }
        }
    }
    total_ll
}

#[allow(clippy::too_many_arguments)]
fn run_viterbi_hmm(
    idx: &MmapIndex,
    log2r: &[f64],
    target_bafs: &[Vec<(u32, u32)>],
    purity: f64,
    ploidy: f64,
    skip_chry: bool,
    base_sigma: f64,
    stay_p: f64,
    baf_rho: f64,
) -> (Vec<CnvSegment>, Vec<CnvState>) {
    let targets = idx.targets();
    let mut segments: Vec<CnvSegment> = Vec::new();
    let baseline_st = if ploidy >= 3.0 {
        CnvState::BalGain22
    } else {
        CnvState::Neutral
    };
    let baseline_idx = baseline_st as usize;
    let mut target_states = vec![baseline_st; targets.len()];
    let stay_lp = stay_p.ln();
    let switch_lp = ((1.0 - stay_p) / 8.0).ln();

    let exp_lr: [f64; 9] =
        std::array::from_fn(|s| CnvState::ALL[s].expected_log2r_for(purity, ploidy));
    let exp_mu: [f64; 9] = std::array::from_fn(|s| CnvState::ALL[s].expected_baf_mu_for(purity));

    for (cid, chrom) in idx.chroms().iter().enumerate() {
        let cname = idx.chrom_name(cid as u32);
        if cname == "chrM" || cname == "MT" || (skip_chry && (cname == "chrY" || cname == "Y")) {
            continue;
        }
        let first = chrom.first_target as usize;
        let cnt = chrom.num_targets as usize;
        if cnt == 0 {
            continue;
        }
        let mut dp_mat = vec![[f64::NEG_INFINITY; 9]; cnt];
        let mut back = vec![[0usize; 9]; cnt];

        for local_i in 0..cnt {
            let tid = first + local_i;
            let lr = log2r[tid].clamp(-4.0, 4.0);
            let bafs = &target_bafs[tid];

            for (s_idx, &st) in CnvState::ALL.iter().enumerate() {
                let diff = lr - exp_lr[s_idx];
                let sigma = if st == CnvState::AmpHigh || st == CnvState::HomDel {
                    (base_sigma * 1.9).max(0.50)
                } else {
                    base_sigma
                };
                let mut emit = -0.5 * (diff / sigma).powi(2) - sigma.ln();

                // Overdispersed symmetric 2-component Beta-Binomial BAF emission (capped at 5 SNPs/target)
                let mu = exp_mu[s_idx];
                for &(k, n_dp) in bafs.iter().take(5) {
                    let ll1 = ln_betabinom_pmf(n_dp, k, mu, baf_rho);
                    let ll2 = ln_betabinom_pmf(n_dp, k, 1.0 - mu, baf_rho);
                    let hi = ll1.max(ll2);
                    emit += 0.65
                        * (hi
                            + ((ll1 - hi).exp() + (ll2 - hi).exp()).ln()
                            - std::f64::consts::LN_2);
                }

                if local_i == 0 {
                    let init_prior = if st == baseline_st { -0.1 } else { -2.0 };
                    dp_mat[0][s_idx] = init_prior + emit;
                } else {
                    let mut best_prev = 0usize;
                    let mut best_val = f64::NEG_INFINITY;
                    for (prev_s, &prev_v) in dp_mat[local_i - 1].iter().enumerate() {
                        let trans = if prev_s == s_idx { stay_lp } else { switch_lp };
                        let v = prev_v + trans;
                        if v > best_val {
                            best_val = v;
                            best_prev = prev_s;
                        }
                    }
                    dp_mat[local_i][s_idx] = best_val + emit;
                    back[local_i][s_idx] = best_prev;
                }
            }
        }

        let mut states = vec![baseline_idx; cnt];
        let mut best_end = baseline_idx;
        let mut best_end_v = f64::NEG_INFINITY;
        for (s, &v) in dp_mat[cnt - 1].iter().enumerate() {
            if v > best_end_v {
                best_end_v = v;
                best_end = s;
            }
        }
        states[cnt - 1] = best_end;
        for i in (1..cnt).rev() {
            states[i - 1] = back[i][states[i]];
        }
        for i in 0..cnt {
            target_states[first + i] = CnvState::ALL[states[i]];
        }

        let mut i = 0usize;
        while i < cnt {
            let st_idx = states[i];
            let mut j = i + 1;
            while j < cnt && states[j] == st_idx {
                j += 1;
            }
            let st = CnvState::ALL[st_idx];
            let first_t = &targets[first + i];
            let last_t = &targets[first + j - 1];
            let mean_lr = log2r[first + i..first + j].iter().sum::<f64>() / (j - i) as f64;
            let mut baf_sum = 0.0f64;
            let mut dp_sum = 0.0f64;
            let mut baf_n = 0usize;
            for bafs in &target_bafs[(first + i)..(first + j)] {
                for &(k, dp) in bafs {
                    let af = k as f64 / dp as f64;
                    baf_sum += af.max(1.0 - af);
                    dp_sum += dp as f64;
                    baf_n += 1;
                }
            }
            let mean_baf = if baf_n > 0 {
                baf_sum / baf_n as f64
            } else {
                0.50
            };
            let mean_het_dp = if baf_n > 0 {
                dp_sum / baf_n as f64
            } else {
                50.0
            };
            let (maj, min) = st.total_cn();
            segments.push(CnvSegment {
                chrom_id: cid as u32,
                chrom: idx.chrom_name(cid as u32).to_owned(),
                start: first_t.core_start,
                end: last_t.core_end,
                num_targets: j - i,
                num_het_snps: baf_n,
                mean_log2r: mean_lr,
                mean_baf,
                mean_het_dp,
                state: st,
                major_cn: maj,
                minor_cn: min,
            });
            i = j;
        }
    }

    (segments, target_states)
}

fn detect_focal_gene_events(
    idx: &MmapIndex,
    log2r: &[f64],
    normal_profile: Option<&ProfileResult>,
    has_ref_baseline: bool,
    purity: f64,
    ploidy: f64,
    skip_chry: bool,
) -> Vec<FocalCnvEvent> {
    let mut by_gene: FxHashMap<(u32, String), (u32, u32, Vec<usize>)> = FxHashMap::default();
    for ci in idx.core_intervals() {
        let cname = idx.chrom_name(ci.chrom_id);
        if cname == "chrM" || cname == "MT" || (skip_chry && (cname == "chrY" || cname == "Y")) {
            continue;
        }
        let g = idx.str_of(ci.gene_name);
        if g.is_empty() || g == "." {
            continue;
        }
        let entry = by_gene
            .entry((ci.chrom_id, g.to_owned()))
            .or_insert_with(|| (ci.start_1based, ci.end_1based, Vec::new()));
        entry.0 = entry.0.min(ci.start_1based);
        entry.1 = entry.1.max(ci.end_1based);
        let tid = ci.target_id as usize;
        if !entry.2.contains(&tid) {
            entry.2.push(tid);
        }
    }

    let targets = idx.targets();
    let alpha = purity.clamp(0.10, 1.0);
    let psi = ploidy.clamp(1.2, 6.0);
    let denom = alpha * psi + (1.0 - alpha) * 2.0;
    let amp_cn_thresh = (psi * 2.5).max(5.0);
    let mut events = Vec::new();
    for ((cid, gene), (start, end, tids)) in by_gene {
        let mean_lr = tids.iter().map(|&i| log2r[i]).sum::<f64>() / tids.len().max(1) as f64;
        // Invert purity/ploidy-aware log2R model:
        //   2^mean_lr = (alpha * CN + (1 - alpha) * 2) / (alpha * ploidy + (1 - alpha) * 2)
        let cn = ((2.0f64.powf(mean_lr) * denom - (1.0 - alpha) * 2.0) / alpha).clamp(0.0, 50.0);
        // Require a matched normal (>=10x mean depth on this gene) or PoN reference baseline
        // confirming capture before calling focal CNVs so uncaptured/unevenly captured exons
        // never flood baseline-free single-sample runs with false Focal_Amp or Focal_HomDel calls!
        let has_valid_baseline = if let Some(np) = normal_profile {
            let norm_dp: f64 = tids
                .iter()
                .map(|&i| np.target_base_counts[i] as f64 / targets[i].seq_len.max(1) as f64)
                .sum::<f64>()
                / tids.len().max(1) as f64;
            norm_dp >= 10.0
        } else {
            has_ref_baseline
        };
        let event_type = if !has_valid_baseline {
            None
        } else if cn >= amp_cn_thresh && mean_lr >= 0.80 {
            Some("Focal_Amp")
        } else if cn <= 0.65 && mean_lr <= -0.60 {
            Some("Focal_HomDel")
        } else {
            None
        };
        if let Some(et) = event_type {
            events.push(FocalCnvEvent {
                chrom: idx.chrom_name(cid).to_owned(),
                start,
                end,
                gene,
                event_type: et,
                num_targets: tids.len(),
                mean_log2r: mean_lr,
                est_copy_number: cn,
            });
        }
    }
    events.sort_unstable_by(|a, b| a.chrom.cmp(&b.chrom).then_with(|| a.start.cmp(&b.start)));
    events
}

/// Expected folded major-allele BAF `E[max(X, 1-X)]` under finite-depth overdispersed
/// Beta-Binomial sampling, eliminating Jensen's inequality bias where true diploid `mu = 0.50`
/// het SNPs at finite depth average above `0.50`!
#[inline]
fn expected_folded_baf(mu: f64, mean_dp: f64, baf_rho: f64) -> f64 {
    let m = mu.max(1.0 - mu).clamp(0.50, 0.995);
    let dp = mean_dp.max(15.0);
    let var = m * (1.0 - m) * (1.0 / dp + baf_rho);
    let sd = var.sqrt().max(1e-4);
    let d = m - 0.5;
    let z = d / (sd * std::f64::consts::SQRT_2);
    let exp_f = 0.5
        + d * regularized_gamma_p(0.5, z * z)
        + sd * (2.0 / std::f64::consts::PI).sqrt() * (-(d * d) / (2.0 * sd * sd)).exp();
    exp_f.clamp(0.50, 0.995)
}

/// Grid-search Tumor Purity (`0.10..=1.00`) and Ploidy (`1.6..=4.4`) minimizing target-normalized
/// robust weighted error across ALL autosomal segments (using finite-depth folded-BAF expectations
/// calibrated by the sample's empirical `baf_rho` and fit-based WGD regularization).
#[cfg(test)]
fn estimate_purity_ploidy(segments: &[CnvSegment], has_ref_baseline: bool) -> (f64, f64) {
    estimate_purity_ploidy_with_rho(
        segments,
        has_ref_baseline,
        if has_ref_baseline { 0.015 } else { 0.025 },
    )
}

fn estimate_purity_ploidy_with_rho(
    segments: &[CnvSegment],
    has_ref_baseline: bool,
    baf_rho: f64,
) -> (f64, f64) {
    let min_seg_targets = if has_ref_baseline { 2 } else { 4 };
    let auto_segs: Vec<&CnvSegment> = segments
        .iter()
        .filter(|s| !is_sex_or_mt(&s.chrom) && s.num_targets >= min_seg_targets)
        .collect();
    let total_auto_targets: usize = auto_segs.iter().map(|s| s.num_targets).sum();
    if total_auto_targets == 0 {
        return (1.0, 2.0);
    }

    let lr_thresh = if has_ref_baseline { 0.10 } else { 0.42 };
    let baf_excess_thresh = if has_ref_baseline { 0.035 } else { 0.09 };
    let min_hets = if has_ref_baseline { 3 } else { 5 };

    let mut altered_targets = 0usize;
    let mut baf_imbalanced_targets = 0usize;
    let mut large_lr_targets = 0usize;
    let mut seg_baf_imb: Vec<bool> = Vec::with_capacity(auto_segs.len());
    for s in &auto_segs {
        let exp_bal = expected_folded_baf(0.50, s.mean_het_dp, baf_rho);
        let baf_imb = s.num_het_snps >= min_hets && (s.mean_baf - exp_bal) >= baf_excess_thresh;
        seg_baf_imb.push(baf_imb);
        let lr_alt = s.mean_log2r.abs() >= lr_thresh;
        if baf_imb {
            baf_imbalanced_targets += s.num_targets;
        }
        if lr_alt && s.num_targets >= 8 {
            large_lr_targets += s.num_targets;
        }
        if s.state != CnvState::Neutral || lr_alt || baf_imb {
            altered_targets += s.num_targets;
        }
    }
    let alt_frac = altered_targets as f64 / total_auto_targets as f64;
    if has_ref_baseline {
        if altered_targets < 4 || alt_frac < 0.05 {
            return (1.0, 2.0);
        }
    } else {
        // Without a matched normal or PoN, raw WES capture depth is un-denoised; require either
        // genuine BAF allelic imbalance (>=5% of autosomal targets) OR large coherent multi-target
        // log2R shifts (>=12% of autosomal targets in >=8-target segments) before leaving diploid!
        let baf_frac = baf_imbalanced_targets as f64 / total_auto_targets as f64;
        let large_lr_frac = large_lr_targets as f64 / total_auto_targets as f64;
        if altered_targets < 10 || alt_frac < 0.08 || (baf_frac < 0.05 && large_lr_frac < 0.12) {
            return (1.0, 2.0);
        }
    }

    let total_w = total_auto_targets as f64;
    let base_diploid_reg = if has_ref_baseline {
        0.0035
    } else if (baf_imbalanced_targets as f64 / total_w) < 0.08 {
        0.08
    } else {
        0.03
    };

    const GRID_STATES: &[(u8, u8)] = &[
        (0, 0),
        (1, 0),
        (1, 1),
        (2, 0),
        (2, 1),
        (2, 2),
        (3, 0),
        (3, 1),
        (3, 2),
        (3, 3),
        (4, 0),
        (4, 1),
        (5, 1),
    ];

    // Pass A: compute unregularized robust fit residuals for every `(alpha, psi)` grid point
    // so we know the best non-WGD data-fit residual (`psi <= 3.1`, excluding `homdel_pen`)
    // before deciding whether a tetraploid/WGD solution (`psi >= 3.2`) genuinely improves
    // integer-state fit (`R2-P1-2`/`R3-P1-3`/`R3-P1-4`).
    struct GridEval {
        alpha: f64,
        psi: f64,
        fit_loss: f64,
        raw_loss: f64,
        wgd_bal_w: f64,
        wgd_odd_w: f64,
    }
    let mut evals: Vec<GridEval> = Vec::with_capacity(19 * 29);
    let mut best_non_wgd_fit = f64::INFINITY;

    for p_step in 2..=20 {
        let alpha = p_step as f64 * 0.05; // 0.10 .. 1.00
        for psi_step in 16..=44 {
            let psi = psi_step as f64 * 0.1; // 1.6 .. 4.4
            let mut seg_loss = 0.0f64;
            let mut cn_weighted_sum = 0.0f64;
            let mut homdel_w = 0.0f64;
            let mut wgd_bal_w = 0.0f64;
            let mut wgd_odd_w = 0.0f64;
            let denom = alpha * psi + (1.0 - alpha) * 2.0;

            for (seg_idx, seg) in auto_segs.iter().enumerate() {
                let w = seg.num_targets as f64 / total_w;
                let baf_imb = seg_baf_imb[seg_idx];
                let mut best_seg_err = f64::INFINITY;
                let mut best_state = (1u8, 1u8);
                for &(maj, min) in GRID_STATES {
                    // Balanced states (maj == min) cannot explain a segment with significant
                    // allelic imbalance; however, balanced (1, 1) MUST remain eligible at negative
                    // log2R when genome-wide ploidy > 2.0 (e.g., skewed aneuploidies).
                    if maj == min && baf_imb {
                        continue;
                    }
                    let cn = (maj + min) as f64;
                    let exp_lr = ((alpha * cn + (1.0 - alpha) * 2.0).max(0.05) / denom).log2();
                    let err_lr = (seg.mean_log2r - exp_lr).powi(2);
                    let err_baf = if seg.num_het_snps >= 1 {
                        let raw_baf = (alpha * (maj as f64) + (1.0 - alpha))
                            / (alpha * cn + (1.0 - alpha) * 2.0).max(0.1);
                        let exp_folded = expected_folded_baf(raw_baf, seg.mean_het_dp, baf_rho);
                        // Smooth SNP-count shrinkage `n / (n + 10)` downweights sparse 1–3 SNP
                        // segments cleanly relative to well-supported segments (no hard n>=3 cliff).
                        let n_snps = seg.num_het_snps as f64;
                        let snp_shrink = n_snps / (n_snps + 10.0);
                        5.0 * snp_shrink * (seg.mean_baf - exp_folded).powi(2)
                    } else {
                        0.0
                    };
                    let tot = err_lr + err_baf;
                    if tot < best_seg_err {
                        best_seg_err = tot;
                        best_state = (maj, min);
                    }
                }
                // Robust cap (0.06) prevents subclonal (CCF~0.5) diploid segments from exploding
                // L2 error and pushing a diploid tumor into a phantom tetraploid solution (`R2-P1-2`).
                seg_loss += w * best_seg_err.min(0.06);
                let (bmaj, bmin) = best_state;
                cn_weighted_sum += w * (bmaj + bmin) as f64;
                if best_state == (0, 0) {
                    homdel_w += w;
                } else if matches!(best_state, (2, 2) | (3, 3)) {
                    wgd_bal_w += w;
                } else if matches!(best_state, (3, 1) | (3, 0) | (3, 2)) {
                    // Strictly post-WGD odd-copy/LOH states (3:1, 3:0, 3:2) — NEVER (2:1),
                    // because pure {2:2, 2:1} at purity a is algebraically identical to diploid
                    // {1:1, 1:0} at a' = a / (1 + a).
                    wgd_odd_w += w;
                }
            }
            // Smooth, physically grounded HomDel prior (`0.15 * homdel_w * (1 - alpha)^4`):
            // decays steeply with purity so low-purity phantom HomDel mirrors (e.g. near-triploid
            // 3.30 -> alpha=0.25 with 10% phantom HomDel) are cleanly disfavored while genuine
            // 15–25% hypodiploid HomDels at purity >= 0.35 remain untouched (`R3-P1-4`). Kept
            // outside `fit_loss` so genuine HomDels never inflate `best_non_wgd_fit` into WGD.
            let fit_loss = seg_loss + 0.08 * (cn_weighted_sum - psi).powi(2);
            let homdel_pen = 0.15 * homdel_w * (1.0 - alpha).powi(4);
            let raw_loss = fit_loss + homdel_pen;
            if psi <= 3.1 && fit_loss < best_non_wgd_fit {
                best_non_wgd_fit = fit_loss;
            }
            evals.push(GridEval {
                alpha,
                psi,
                fit_loss,
                raw_loss,
                wgd_bal_w,
                wgd_odd_w,
            });
        }
    }

    // Pass B: apply diploid parsimony regularization, smoothly relaxing it across the
    // near-triploid / tetraploid transition (`psi in [2.95, 3.40]`, C¹ smoothstep — zero
    // discontinuity at `psi == 3.2`) when a balanced `2:2`/`3:3` backbone (`>= 15%`) +
    // strictly post-WGD states (`3:1`/`3:0`/`3:2` >= 8%) achieve a noise-invariant additive
    // fit improvement (`best_non_wgd_fit - fit_loss >= 0.0025`) over the best non-WGD solution.
    let mut best_loss = f64::INFINITY;
    let mut best_purity = 1.0f64;
    let mut best_ploidy = 2.0f64;
    for ev in &evals {
        let wgd_fit_supported = has_ref_baseline
            && ev.wgd_bal_w >= 0.15
            && ev.wgd_odd_w >= 0.08
            && (best_non_wgd_fit - ev.fit_loss) >= 0.0025;
        let diploid_reg = if wgd_fit_supported {
            let t = ((ev.psi - 2.95) / 0.45).clamp(0.0, 1.0);
            let s_psi = t * t * (3.0 - 2.0 * t); // C1 smoothstep: 0 at <=2.95, 1 at >=3.40
            base_diploid_reg + s_psi * (0.0010 - base_diploid_reg)
        } else {
            base_diploid_reg
        };
        let loss = ev.raw_loss + diploid_reg * (ev.psi - 2.0).powi(2);
        if loss < best_loss {
            best_loss = loss;
            best_purity = ev.alpha;
            best_ploidy = ev.psi;
        }
    }
    (best_purity, best_ploidy)
}

fn median_f64(vals: &mut [f64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    vals.sort_unstable_by(|a, b| a.total_cmp(b));
    let mid = vals.len() / 2;
    if vals.len() % 2 == 1 {
        vals[mid]
    } else {
        0.5 * (vals[mid - 1] + vals[mid])
    }
}

fn normalize_vec(v: &mut [f64]) -> f64 {
    let norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
    if norm > 0.0 {
        for x in v.iter_mut() {
            *x /= norm;
        }
    }
    norm
}

/// Write per-target `.cnv.tsv.gz` with target coordinates, GC, `Log2R`, HMM state, and copy number.
pub fn write_cnv_targets_tsv_gz(path: &Path, idx: &MmapIndex, report: &CnvReport) -> Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::new(GzEncoder::new(f, Compression::fast()));
    writeln!(
        w,
        "Target_ID\tChrom\tStart\tEnd\tGene\tGC\tLog2R\tState\tMajor_CN\tMinor_CN"
    )?;
    for (i, t) in idx.targets().iter().enumerate() {
        let lr = report.target_log2r.get(i).copied().unwrap_or(0.0);
        let st = report.target_states.get(i).copied().unwrap_or(CnvState::Neutral);
        let (maj, min) = st.total_cn();
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.4}\t{}\t{}\t{}",
            i,
            idx.chrom_name(t.chrom_id),
            t.core_start,
            t.core_end,
            idx.str_of(t.gene_name),
            t.gc_x1000 as f64 / 1000.0,
            lr,
            st.as_str(),
            maj,
            min
        )?;
    }
    w.flush()?;
    let gz = w.into_inner().map_err(|e| e.into_error())?;
    gz.finish()?;
    Ok(())
}

pub fn write_cnv_segments_tsv(path: &Path, report: &CnvReport) -> Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "Chrom\tStart\tEnd\tNum_Targets\tNum_Het_SNPs\tMean_Log2R\tMean_BAF\tState\tMajor_CN\tMinor_CN"
    )?;
    for s in &report.segments {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{}\t{}\t{}",
            s.chrom,
            s.start,
            s.end,
            s.num_targets,
            s.num_het_snps,
            s.mean_log2r,
            s.mean_baf,
            s.state.as_str(),
            s.major_cn,
            s.minor_cn
        )?;
    }
    w.flush()?;
    Ok(())
}

pub fn write_cnv_focal_tsv(path: &Path, report: &CnvReport) -> Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "Chrom\tStart\tEnd\tGene\tEvent_Type\tNum_Targets\tMean_Log2R\tEst_CN"
    )?;
    for e in &report.focal_events {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.2}",
            e.chrom,
            e.start,
            e.end,
            e.gene,
            e.event_type,
            e.num_targets,
            e.mean_log2r,
            e.est_copy_number
        )?;
    }
    w.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_purity_aware_cnv_state_expectations_and_betabinom() {
        // At 40% purity, diploid ploidy=2.0:
        // HemDel (1,0) -> expected log2R = log2((0.4*1 + 0.6*2)/2) = log2(0.8) = -0.3219
        // cnLOH (2,0)  -> expected log2R = 0.0, expected BAF = (0.4*2 + 0.6)/2 = 0.70
        let lr_hem = CnvState::HemDel.expected_log2r_for(0.40, 2.0);
        assert!((lr_hem - 0.8f64.log2()).abs() < 1e-6);
        let baf_cnloh = CnvState::CnLoh.expected_baf_mu_for(0.40);
        assert!((baf_cnloh - 0.70).abs() < 1e-6);

        // Beta-Binomial is finite and peaks at k ≈ n * mu even at deep DP=400!
        let ll_peak = ln_betabinom_pmf(400, 280, 0.70, 0.03);
        let ll_off = ln_betabinom_pmf(400, 200, 0.70, 0.03);
        assert!(ll_peak.is_finite() && ll_peak > ll_off);
    }

    #[test]
    fn test_single_sample_diploid_ploidy_guard_and_paired_triploid() {
        // 1. Noisy single-sample diploid germline (like HG002 without PoN/normal):
        //    capture log2R jitter ±0.35, balanced folded BAF ~0.57 at 45x -> MUST stay Ploidy = 2.0!
        let mut germ_segs = Vec::new();
        for i in 0..20u32 {
            let lr = if i % 3 == 0 {
                -0.35
            } else if i % 3 == 1 {
                0.32
            } else {
                0.02
            };
            germ_segs.push(CnvSegment {
                chrom_id: i % 10,
                chrom: format!("chr{}", (i % 10) + 1),
                start: 1000 + i * 100_000,
                end: 50_000 + i * 100_000,
                num_targets: 15,
                num_het_snps: 25,
                mean_log2r: lr,
                mean_baf: 0.57,
                mean_het_dp: 45.0,
                state: if lr < -0.25 {
                    CnvState::HemDel
                } else if lr > 0.25 {
                    CnvState::Gain21
                } else {
                    CnvState::Neutral
                },
                major_cn: 1,
                minor_cn: 1,
            });
        }
        let (p_germ, pl_germ) = estimate_purity_ploidy(&germ_segs, false);
        assert!(
            (pl_germ - 2.0).abs() < 1e-6 && (p_germ - 1.0).abs() < 1e-6,
            "Single-sample diploid germline must stay (1.0, 2.0), got ({p_germ:.2}, {pl_germ:.2})"
        );

        // 2. Paired near-triploid aneuploid tumor (like HCC1395: 100% purity, ploidy ~2.8):
        //    30% CN=2 LOH (2,0), 50% CN=3 (2,1), 20% CN=4 (3,1) -> true mean CN = 2.9!
        let tri_segs = vec![
            CnvSegment {
                chrom_id: 0,
                chrom: "chr1".into(),
                start: 1,
                end: 100_000,
                num_targets: 30,
                num_het_snps: 60,
                mean_log2r: (2.0f64 / 2.9).log2(),
                mean_baf: 0.98,
                mean_het_dp: 50.0,
                state: CnvState::CnLoh,
                major_cn: 2,
                minor_cn: 0,
            },
            CnvSegment {
                chrom_id: 1,
                chrom: "chr2".into(),
                start: 1,
                end: 100_000,
                num_targets: 50,
                num_het_snps: 100,
                mean_log2r: (3.0f64 / 2.9).log2(),
                mean_baf: 0.67,
                mean_het_dp: 50.0,
                state: CnvState::Gain21,
                major_cn: 2,
                minor_cn: 1,
            },
            CnvSegment {
                chrom_id: 2,
                chrom: "chr3".into(),
                start: 1,
                end: 100_000,
                num_targets: 20,
                num_het_snps: 40,
                mean_log2r: (4.0f64 / 2.9).log2(),
                mean_baf: 0.75,
                mean_het_dp: 50.0,
                state: CnvState::BalGain22,
                major_cn: 3,
                minor_cn: 1,
            },
        ];
        let (p_tri, pl_tri) = estimate_purity_ploidy(&tri_segs, true);
        assert!(
            p_tri >= 0.90 && (2.7..=3.1).contains(&pl_tri),
            "Paired near-triploid tumor must recover purity ~1.0 & ploidy ~2.9, got ({p_tri:.2}, {pl_tri:.2})"
        );
    }

    #[test]
    fn test_sf_p0_2_and_p1_1_wgd_skewed_low_purity_and_diploid_negative_controls() {
        use crate::index::{build_index_from_memory, IndexBuildConfig, TargetIntervalInput};
        use crate::microbial::MicrobialAccum;
        use crate::pileup::{pack_genomic_key, BgTileCounts, StreamQcStats, TrackedSiteCounts};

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
        let mut chroms: Vec<(String, Vec<u8>)> = Vec::new();
        let mut targets: Vec<TargetIntervalInput> = Vec::new();
        let mut snp_locs: Vec<(u32, u32)> = Vec::new();
        let mut rng = DetRng(777);
        for c in 0..12u32 {
            let name = if c < 10 {
                format!("chr{}", c + 1)
            } else if c == 10 {
                "chrX".into()
            } else {
                "chrY".into()
            };
            let seq: Vec<u8> = (0..25_000)
                .map(|_| b"ACGT"[(rng.next_u64() & 3) as usize])
                .collect();
            chroms.push((name.clone(), seq));
            for t in 0..10u32 {
                let s = 1000 + t * 2000;
                let e = s + 600;
                targets.push(TargetIntervalInput {
                    chrom: name.clone(),
                    start_1based: s,
                    end_1based: e,
                    gene_name: format!("G_{c}_{t}"),
                });
                for k in 0..3u32 {
                    snp_locs.push((c, s + 100 + k * 150));
                }
            }
        }
        let sidx = dir.path().join("cnv_suite.sidx");
        build_index_from_memory(
            &chroms,
            &targets,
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

        let make_prof = |chrom_cn: &[(u8, u8); 10],
                         alpha: f64,
                         base_dp: f64,
                         jitter_lr: f64,
                         seed: u64|
         -> ProfileResult {
            let n_targets = idx.targets().len();
            let mut target_read_counts = vec![0u64; n_targets];
            let mut target_base_counts = vec![0u64; n_targets];
            let mut tracked_sites = FxHashMap::default();
            let mut r = DetRng(seed);
            for (tid, t) in idx.targets().iter().enumerate() {
                let cid = t.chrom_id as usize;
                let (maj, min) = if cid < 10 {
                    chrom_cn[cid]
                } else if cid == 10 {
                    (1, 1)
                } else {
                    (0, 0)
                };
                let eff_cn = if cid == 11 {
                    0.0
                } else {
                    alpha * ((maj + min) as f64) + (1.0 - alpha) * 2.0
                };
                let j = if jitter_lr > 0.0 {
                    // Uniform in [-jitter_lr, +jitter_lr]
                    (2.0 * r.uniform() - 1.0) * jitter_lr
                } else {
                    0.0
                };
                let exp_dp = base_dp * (eff_cn / 2.0) * 2.0f64.powf(j);
                target_read_counts[tid] = ((exp_dp * t.seq_len as f64) / 150.0).round() as u64;
                target_base_counts[tid] = (exp_dp * t.seq_len as f64).round() as u64;
            }
            for &(cid, pos) in &snp_locs {
                let rb = idx.ref_base_at(cid, pos).unwrap();
                let ab = if rb == b'A' { b'G' } else { b'A' };
                let (maj, min) = if (cid as usize) < 10 {
                    chrom_cn[cid as usize]
                } else if cid == 10 {
                    (1, 1)
                } else {
                    continue;
                };
                let cn = (maj + min) as f64;
                let eff_cn = alpha * cn + (1.0 - alpha) * 2.0;
                let dp = (base_dp * (eff_cn / 2.0)).round().max(1.0) as u32;
                let baf_true = if eff_cn > 0.0 {
                    (alpha * (maj as f64) + (1.0 - alpha)) / eff_cn
                } else {
                    0.5
                };
                let p_alt = if (pos / 100) % 2 == 0 {
                    baf_true
                } else {
                    1.0 - baf_true
                };
                let alt_cnt = r.binom(dp, p_alt);
                tracked_sites.insert(
                    pack_genomic_key(cid, pos),
                    (
                        rb,
                        ab,
                        TrackedSiteCounts {
                            ref_cnt: dp - alt_cnt,
                            alt_cnt,
                            other_cnt: 0,
                        },
                    ),
                );
            }
            let mut qc = StreamQcStats::default();
            qc.insert_hist.resize(1201, 0);
            ProfileResult {
                target_depth: vec![base_dp as u16; idx.header().total_padded_bp as usize],
                depth_overflow: FxHashMap::default(),
                alt_obs: FxHashMap::default(),
                bg_tiles: vec![BgTileCounts::default(); n_targets * 16],
                bg_tile_offsets: (0..n_targets).map(|i| i * 16).collect(),
                target_read_counts,
                target_base_counts,
                assembled_variants: Vec::new(),
                active_haplotypes: Vec::new(),
                indel_hints: FxHashMap::default(),
                tracked_sites,
                builtin_fp_counts: Vec::new(),
                msi_counts: Vec::new(),
                microbial_accum: MicrobialAccum::default(),
                qc,
            }
        };

        let diploid_cn = [(1u8, 1u8); 10];
        let normal = make_prof(&diploid_cn, 1.0, 120.0, 0.0, 100);

        // --- Positive Control 1: Pure Diploid 2n ---
        let t_dip = make_prof(&diploid_cn, 1.0, 120.0, 0.0, 101);
        let r_dip = call_cnv_and_purity_full(&idx, &t_dip, Some(&normal), None, None, None);
        assert!(
            (r_dip.estimated_purity - 1.0).abs() < 1e-6
                && (r_dip.estimated_ploidy - 2.0).abs() < 1e-6,
            "Pure diploid failed: ({:.2}, {:.2})",
            r_dip.estimated_purity,
            r_dip.estimated_ploidy
        );
        assert_eq!(
            r_dip.segments.iter().filter(|s| s.state != CnvState::Neutral).count(),
            0
        );

        // --- Positive Control 2: Pure WGD 4n (alpha=1.00, true ploidy=3.70) ---
        let wgd_pure_cn = [
            (2, 2), (2, 2), (2, 2), (2, 2), (2, 2),
            (3, 1), (3, 1), (3, 0), (3, 0), (2, 1),
        ];
        let t_wgd1 = make_prof(&wgd_pure_cn, 1.0, 120.0, 0.0, 102);
        let r_wgd1 = call_cnv_and_purity_full(&idx, &t_wgd1, Some(&normal), None, None, None);
        assert!(
            r_wgd1.estimated_purity >= 0.90 && (3.5..=3.9).contains(&r_wgd1.estimated_ploidy),
            "Pure WGD 4n failed: ({:.2}, {:.2})",
            r_wgd1.estimated_purity,
            r_wgd1.estimated_ploidy
        );
        assert!(
            r_wgd1.segments.iter().any(|s| s.state == CnvState::Gain31)
                && r_wgd1.segments.iter().any(|s| s.state == CnvState::Loh30)
                && r_wgd1.segments.iter().any(|s| s.state == CnvState::BalGain22),
            "WGD 4n must emit BalGain22, Gain31, and Loh30 states"
        );

        // --- Positive Control 3: Impure WGD 4n (alpha=0.70, true ploidy=3.40) ---
        let wgd_imp_cn = [
            (2, 2), (2, 2), (2, 2), (2, 2), (2, 2),
            (3, 1), (3, 1), (3, 0), (2, 0), (2, 0),
        ];
        let t_wgd2 = make_prof(&wgd_imp_cn, 0.70, 120.0, 0.0, 103);
        let r_wgd2 = call_cnv_and_purity_full(&idx, &t_wgd2, Some(&normal), None, None, None);
        assert!(
            (r_wgd2.estimated_purity - 0.70).abs() <= 0.10
                && (3.1..=3.7).contains(&r_wgd2.estimated_ploidy),
            "Impure WGD 4n failed: ({:.2}, {:.2})",
            r_wgd2.estimated_purity,
            r_wgd2.estimated_ploidy
        );

        // --- Positive Control 4: Skewed Aneuploidy (60% 1:1, 40% 3:1, true ploidy=2.80) ---
        let skewed_cn = [
            (1, 1), (1, 1), (1, 1), (1, 1), (1, 1),
            (1, 1), (3, 1), (3, 1), (3, 1), (3, 1),
        ];
        let t_skew = make_prof(&skewed_cn, 1.0, 120.0, 0.0, 104);
        let r_skew = call_cnv_and_purity_full(&idx, &t_skew, Some(&normal), None, None, None);
        assert!(
            r_skew.estimated_purity >= 0.90 && (2.6..=3.0).contains(&r_skew.estimated_ploidy),
            "Skewed aneuploidy failed: ({:.2}, {:.2})",
            r_skew.estimated_purity,
            r_skew.estimated_ploidy
        );
        assert_eq!(
            r_skew.segments.iter().filter(|s| s.state == CnvState::Gain31).count(),
            4
        );

        // --- Positive Control 5: Low-Purity Sweep (15%, 20%, 25%, 35%, 50%, 80%) ---
        let lowp_cn = [
            (1, 0), (1, 0), (1, 0),
            (2, 0), (2, 0),
            (2, 1), (2, 1),
            (1, 1), (1, 1), (1, 1),
        ];
        for (k, &alpha) in [0.15f64, 0.20, 0.25, 0.35, 0.50, 0.80].iter().enumerate() {
            let t_lp = make_prof(&lowp_cn, alpha, 120.0, 0.0, 200 + k as u64);
            let r_lp = call_cnv_and_purity_full(&idx, &t_lp, Some(&normal), None, None, None);
            let hemdel = r_lp.segments.iter().filter(|s| s.state == CnvState::HemDel).count();
            let cnloh = r_lp.segments.iter().filter(|s| s.state == CnvState::CnLoh).count();
            let gain21 = r_lp.segments.iter().filter(|s| s.state == CnvState::Gain21).count();
            assert!(
                (r_lp.estimated_purity - alpha).abs() <= 0.10
                    && (1.7..=2.1).contains(&r_lp.estimated_ploidy),
                "Low-purity alpha={alpha:.2} failed: ({:.2}, {:.2})",
                r_lp.estimated_purity,
                r_lp.estimated_ploidy
            );
            assert_eq!(hemdel, 3, "Low-purity alpha={alpha:.2} missed HemDel");
            let gains = gain21 + r_lp.segments.iter().filter(|s| s.state == CnvState::BalGain22).count();
            if alpha >= 0.20 {
                assert_eq!(gain21, 2, "Low-purity alpha={alpha:.2} missed Gain21");
                assert!(
                    cnloh >= 1,
                    "Low-purity alpha={alpha:.2} missed cnLOH (got {cnloh}/2)"
                );
            } else {
                assert_eq!(gains, 2, "Low-purity alpha={alpha:.2} missed Gain segments");
            }
        }

        // --- MANDATORY NEGATIVE CONTROLS: Diploid with Moderate Aneuploidy (ploidy 2.0-2.4) ---
        // Relaxing diploid_reg for WGD MUST NEVER over-call diploid-aneuploid tumors as 4n!
        type NegControl<'a> = (&'a str, [(u8, u8); 10], f64, f64, f64);
        let neg_controls: &[NegControl<'_>] = &[
            (
                "Neg1_BalancedArmGainLoss_2.00",
                [
                    (2, 1), (2, 1), (1, 0), (1, 0), (1, 1),
                    (1, 1), (1, 1), (1, 1), (1, 1), (1, 1),
                ],
                0.80,
                2.00,
                0.0,
            ),
            (
                "Neg2_ModerateGains_2.30",
                [
                    (2, 1), (2, 1), (2, 1), (1, 1), (1, 1),
                    (1, 1), (1, 1), (1, 1), (1, 1), (1, 1),
                ],
                0.75,
                2.30,
                0.0,
            ),
            (
                "Neg3_GainPlusCnLoh_2.20",
                [
                    (2, 1), (2, 1), (2, 0), (2, 0), (1, 1),
                    (1, 1), (1, 1), (1, 1), (1, 1), (1, 1),
                ],
                0.70,
                2.20,
                0.0,
            ),
            (
                "Neg4_PartialBalGain22_2.40",
                [
                    (2, 2), (2, 2), (1, 1), (1, 1), (1, 1),
                    (1, 1), (1, 1), (1, 1), (1, 1), (1, 1),
                ],
                0.80,
                2.40,
                0.0,
            ),
            (
                "Neg5_MixedModerate_2.20",
                [
                    (2, 1), (2, 1), (2, 1), (1, 0), (2, 0),
                    (1, 1), (1, 1), (1, 1), (1, 1), (1, 1),
                ],
                0.60,
                2.20,
                0.0,
            ),
            (
                "Neg6_NoisyDiploidAneuploidy_2.00",
                [
                    (2, 1), (2, 1), (1, 0), (1, 0), (2, 0),
                    (1, 1), (1, 1), (1, 1), (1, 1), (1, 1),
                ],
                0.75,
                2.00,
                0.08,
            ),
        ];
        for (i, &(label, ref cn, true_p, true_pl, jitter)) in neg_controls.iter().enumerate() {
            let t_neg = make_prof(cn, true_p, 120.0, jitter, 300 + i as u64);
            let r_neg = call_cnv_and_purity_full(&idx, &t_neg, Some(&normal), None, None, None);
            assert!(
                r_neg.estimated_ploidy < 2.8,
                "Negative control {label} over-called as WGD/tetraploid! got purity={:.2} ploidy={:.2} (true {true_p:.2}/{true_pl:.2})",
                r_neg.estimated_purity,
                r_neg.estimated_ploidy
            );
            assert!(
                (r_neg.estimated_ploidy - true_pl).abs() <= 0.30
                    && (r_neg.estimated_purity - true_p).abs() <= 0.15,
                "Negative control {label} inaccurate: got ({:.2}, {:.2}) vs true ({true_p:.2}, {true_pl:.2})",
                r_neg.estimated_purity,
                r_neg.estimated_ploidy
            );
        }
    }

    #[test]
    fn test_r2_p0_1_p1_2_p1_3_p1_5_overdispersed_normals_subclonal_homdel_female_xo_and_lowp_amp() {
        use crate::index::{build_index_from_memory, IndexBuildConfig, TargetIntervalInput};
        use crate::microbial::MicrobialAccum;
        use crate::pileup::{pack_genomic_key, BgTileCounts, StreamQcStats, TrackedSiteCounts};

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
            fn normal(&mut self) -> f64 {
                let u1 = self.uniform().clamp(1e-12, 1.0 - 1e-12);
                let u2 = self.uniform();
                (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
            }
            fn binom(&mut self, n: u32, p: f64) -> u32 {
                let p = p.clamp(0.0, 1.0);
                let mut k = 0u32;
                for _ in 0..n {
                    if self.uniform() < p {
                        k += 1;
                    }
                }
                k
            }
            fn gamma(&mut self, shape: f64) -> f64 {
                if shape < 1.0 {
                    let u = self.uniform().clamp(1e-12, 1.0);
                    return self.gamma(shape + 1.0) * u.powf(1.0 / shape);
                }
                let d = shape - 1.0 / 3.0;
                let c = 1.0 / (9.0 * d).sqrt();
                loop {
                    let x = self.normal();
                    let v = (1.0 + c * x).powi(3);
                    if v <= 0.0 {
                        continue;
                    }
                    let u = self.uniform().clamp(1e-12, 1.0);
                    if u < 1.0 - 0.0331 * x.powi(4)
                        || u.ln() < 0.5 * x * x + d * (1.0 - v + v.ln())
                    {
                        return d * v;
                    }
                }
            }
            fn betabinom(&mut self, n: u32, mu: f64, rho: f64) -> u32 {
                if rho <= 1e-6 {
                    return self.binom(n, mu);
                }
                let p = mu.clamp(1e-4, 1.0 - 1e-4);
                let m = (1.0 - rho) / rho;
                let g1 = self.gamma(p * m);
                let g2 = self.gamma((1.0 - p) * m);
                self.binom(n, g1 / (g1 + g2).max(1e-12))
            }
        }

        let dir = tempfile::tempdir().unwrap();
        let build_idx = |name: &str, n_auto: usize, t_per: usize, with_sex: bool| -> MmapIndex {
            let mut rng = DetRng(4242);
            let mut seqs = Vec::new();
            let mut targets = Vec::new();
            let chr_len = (t_per + 2) * 2000;
            for c in 0..n_auto {
                let cn = format!("chr{}", c + 1);
                let seq: Vec<u8> = (0..chr_len).map(|_| b"ACGT"[(rng.next_u64() & 3) as usize]).collect();
                seqs.push((cn.clone(), seq));
                for t in 0..t_per {
                    let s = (1000 + t * 2000) as u32;
                    targets.push(TargetIntervalInput {
                        chrom: cn.clone(),
                        start_1based: s,
                        end_1based: s + 499,
                        gene_name: format!("G{c}_{t}"),
                    });
                }
            }
            if with_sex {
                for (si, cn) in ["chrX", "chrY"].iter().enumerate() {
                    let seq: Vec<u8> = (0..chr_len).map(|_| b"ACGT"[(rng.next_u64() & 3) as usize]).collect();
                    seqs.push(((*cn).to_owned(), seq));
                    for t in 0..t_per {
                        let s = (1000 + t * 2000) as u32;
                        targets.push(TargetIntervalInput {
                            chrom: (*cn).to_owned(),
                            start_1based: s,
                            end_1based: s + 499,
                            gene_name: format!("S{si}_{t}"),
                        });
                    }
                }
            }
            let sidx = dir.path().join(format!("{name}.sidx"));
            build_index_from_memory(
                &seqs,
                &targets,
                &sidx,
                &IndexBuildConfig {
                    minimizer_k: 17,
                    enable_decoys: false,
                    ..IndexBuildConfig::default()
                },
            )
            .unwrap();
            MmapIndex::open(&sidx).unwrap()
        };

        // 1. R2-P0-1: Overdispersed diploid normals (rho in 0.015..0.040, dp 100/200, rb 0/0.02)
        //    must yield 0/400 altered targets in BOTH Paired and TO+PoN modes!
        let idx20 = build_idx("r3_norm", 20, 20, false);
        let n20 = idx20.targets().len();
        let mk_norm = |dp: f64, lr_sd: f64, rho: f64, rb: f64, seed: u64| -> ProfileResult {
            let mut rng = DetRng(seed);
            let mut rc = vec![0u64; n20];
            let mut bc = vec![0u64; n20];
            let mut tracked = FxHashMap::default();
            for (i, t) in idx20.targets().iter().enumerate() {
                let d = (dp * 2.0f64.powf(rng.normal() * lr_sd)).max(1.0);
                rc[i] = d.round() as u64;
                bc[i] = (d * t.seq_len as f64).round() as u64;
                for k in 0..2u32 {
                    let pos = t.core_start + 50 + k * 100;
                    let rb_b = idx20.ref_base_at(t.chrom_id, pos).unwrap_or(b'A');
                    let ab_b = if rb_b == b'A' { b'G' } else { b'A' };
                    let sdp = d.round().clamp(15.0, 500.0) as u32;
                    let alt_c = rng.betabinom(sdp, 0.50 - rb, rho);
                    tracked.insert(
                        pack_genomic_key(t.chrom_id, pos),
                        (rb_b, ab_b, TrackedSiteCounts { ref_cnt: sdp - alt_c, alt_cnt: alt_c, other_cnt: 0 }),
                    );
                }
            }
            ProfileResult {
                target_depth: vec![dp as u16; idx20.header().total_padded_bp as usize],
                depth_overflow: FxHashMap::default(),
                alt_obs: FxHashMap::default(),
                bg_tiles: vec![BgTileCounts::default(); n20 * 16],
                bg_tile_offsets: (0..n20).map(|i| i * 16).collect(),
                target_read_counts: rc,
                target_base_counts: bc,
                assembled_variants: Vec::new(),
                active_haplotypes: Vec::new(),
                indel_hints: FxHashMap::default(),
                tracked_sites: tracked,
                builtin_fp_counts: Vec::new(),
                msi_counts: Vec::new(),
                microbial_accum: MicrobialAccum::default(),
                qc: StreamQcStats::default(),
            }
        };
        for (si, &(rho, dp, rb)) in [
            (0.015f64, 100.0f64, 0.00f64),
            (0.025, 100.0, 0.00),
            (0.020, 200.0, 0.02),
            (0.040, 200.0, 0.02),
        ]
        .iter()
        .enumerate()
        {
            let nrm = mk_norm(dp, 0.05, rho, rb, 500 + si as u64);
            let tum = mk_norm(dp, 0.10, rho, rb, 600 + si as u64);
            let pon = CnvPonBaseline::from_matched_normal(&idx20, &nrm);
            for (mode, np) in [("Paired", Some(&nrm)), ("TO+PoN", None)] {
                let rep = call_cnv_and_purity_full(&idx20, &tum, np, Some(&pon), None, None);
                let alt_t: usize = rep
                    .segments
                    .iter()
                    .filter(|s| s.state != CnvState::Neutral)
                    .map(|s| s.num_targets)
                    .sum();
                assert_eq!(
                    alt_t, 0,
                    "R2-P0-1: {mode} normal (rho={rho}, dp={dp}, rb={rb}) had {alt_t}/400 false CNVs!"
                );
            }
        }

        // 2. R2-P1-3: Female XO chrX loss (90% purity) & Turner 45,X vs FemPoN
        let idx_sex = build_idx("r3_sex", 10, 15, true);
        let n_sex = idx_sex.targets().len();
        let mk_sex = |is_norm: bool, alpha: f64, tx_maj: f64, tx_min: f64, nx: f64, seed: u64| -> ProfileResult {
            let mut rng = DetRng(seed);
            let mut rc = vec![0u64; n_sex];
            let mut bc = vec![0u64; n_sex];
            let mut tracked = FxHashMap::default();
            for (i, t) in idx_sex.targets().iter().enumerate() {
                let cn = idx_sex.chrom_name(t.chrom_id);
                let (tot_mix, maj_mix, emit_het) = if cn == "chrX" {
                    if is_norm {
                        (nx, nx * 0.5, nx >= 1.5)
                    } else {
                        let mix = alpha * (tx_maj + tx_min) + (1.0 - alpha) * nx;
                        let mmaj = alpha * tx_maj + (1.0 - alpha) * (nx * 0.5);
                        (mix, mmaj, nx >= 1.5)
                    }
                } else if cn == "chrY" {
                    (0.0, 0.0, false)
                } else {
                    (2.0, 1.0, true)
                };
                let d = (100.0 * (tot_mix / 2.0)).max(0.0);
                rc[i] = d.round() as u64;
                bc[i] = (d * t.seq_len as f64).round() as u64;
                if emit_het {
                    for k in 0..2u32 {
                        let pos = t.core_start + 50 + k * 100;
                        let rb = idx_sex.ref_base_at(t.chrom_id, pos).unwrap_or(b'A');
                        let ab = if rb == b'A' { b'G' } else { b'A' };
                        let sdp = d.round().clamp(15.0, 500.0) as u32;
                        let baf = if tot_mix > 0.05 { (maj_mix / tot_mix).clamp(0.005, 0.995) } else { 0.5 };
                        let af = if (k & 1) == 0 { baf } else { 1.0 - baf };
                        let alt_c = rng.betabinom(sdp, if is_norm { 0.5 } else { af }, 0.005);
                        tracked.insert(
                            pack_genomic_key(t.chrom_id, pos),
                            (rb, ab, TrackedSiteCounts { ref_cnt: sdp - alt_c, alt_cnt: alt_c, other_cnt: 0 }),
                        );
                    }
                }
            }
            ProfileResult {
                target_depth: vec![100; idx_sex.header().total_padded_bp as usize],
                depth_overflow: FxHashMap::default(),
                alt_obs: FxHashMap::default(),
                bg_tiles: vec![BgTileCounts::default(); n_sex * 16],
                bg_tile_offsets: (0..n_sex).map(|i| i * 16).collect(),
                target_read_counts: rc,
                target_base_counts: bc,
                assembled_variants: Vec::new(),
                active_haplotypes: Vec::new(),
                indel_hints: FxHashMap::default(),
                tracked_sites: tracked,
                builtin_fp_counts: Vec::new(),
                msi_counts: Vec::new(),
                microbial_accum: MicrobialAccum::default(),
                qc: StreamQcStats::default(),
            }
        };
        let norm_fem = mk_sex(true, 0.0, 2.0, 0.0, 2.0, 701);
        let tum_xo = mk_sex(false, 0.90, 1.0, 0.0, 2.0, 702);
        let pon_fem = CnvPonBaseline::from_matched_normal(&idx_sex, &norm_fem);
        for (mode, np, pon) in [
            ("Paired", Some(&norm_fem), Some(&pon_fem)),
            ("TO+PoN", None, Some(&pon_fem)),
            ("TO-Raw", None, None),
        ] {
            let rep = call_cnv_and_purity_full(&idx_sex, &tum_xo, np, pon, None, None);
            assert!(
                rep.segments.iter().any(|s| s.chrom == "chrX" && s.state == CnvState::HemDel),
                "R2-P1-3: Female XO chrX loss must call HemDel in {mode}, got {:?}",
                rep.segments.iter().filter(|s| s.chrom == "chrX").collect::<Vec<_>>()
            );
            assert!(
                !rep.segments.iter().any(|s| s.chrom == "chrY"),
                "R2-P1-3: Female XO must skip chrY in {mode}"
            );
        }
        let turner = mk_sex(true, 0.0, 1.0, 0.0, 1.0, 703);
        let rep_t = call_cnv_and_purity_full(&idx_sex, &turner, None, Some(&pon_fem), None, None);
        assert!(rep_t.segments.iter().any(|s| s.chrom == "chrX" && s.state == CnvState::HemDel));
        assert!(!rep_t.segments.iter().any(|s| s.chrom == "chrY"));

        // 5. R3-P1-1: TO-Raw Male Complete LOY (y=0.05) & Partial LOY (y=0.19) must keep chrX Neutral
        //    and call chrY loss (not misclassify haploid male chrX as HemDel or drop chrY!).
        let mk_male_loy = |y_mix: f64, seed: u64| -> ProfileResult {
            let mut p = mk_sex(true, 0.0, 1.0, 0.0, 1.0, seed);
            for (i, t) in idx_sex.targets().iter().enumerate() {
                if idx_sex.chrom_name(t.chrom_id) == "chrY" {
                    let d = (100.0 * (y_mix / 2.0)).max(0.0);
                    p.target_read_counts[i] = d.round() as u64;
                    p.target_base_counts[i] = (d * t.seq_len as f64).round() as u64;
                }
            }
            p
        };
        let male_complete_loy = mk_male_loy(0.05, 704);
        let rep_mloy0 = call_cnv_and_purity_full(&idx_sex, &male_complete_loy, None, None, None, None);
        assert!(
            rep_mloy0.segments.iter().any(|s| s.chrom == "chrX" && s.state == CnvState::Neutral),
            "R3-P1-1: TO-Raw male complete LOY must keep chrX Neutral, got {:?}",
            rep_mloy0.segments.iter().filter(|s| s.chrom == "chrX").collect::<Vec<_>>()
        );
        assert!(
            rep_mloy0.segments.iter().any(|s| s.chrom == "chrY" && s.state == CnvState::HomDel),
            "R3-P1-1: TO-Raw male complete LOY must emit chrY HomDel, got {:?}",
            rep_mloy0.segments.iter().filter(|s| s.chrom == "chrY").collect::<Vec<_>>()
        );
        let male_partial_loy = mk_male_loy(0.19, 705);
        let rep_mloyp = call_cnv_and_purity_full(&idx_sex, &male_partial_loy, None, None, None, None);
        assert!(
            rep_mloyp.segments.iter().any(|s| s.chrom == "chrX" && s.state == CnvState::Neutral),
            "R3-P1-1: TO-Raw male partial LOY (y_ratio=0.095) must keep chrX Neutral"
        );
        assert!(
            rep_mloyp.segments.iter().any(|s| s.chrom == "chrY" && matches!(s.state, CnvState::HomDel | CnvState::HemDel)),
            "R3-P1-1: TO-Raw male partial LOY must call chrY loss"
        );

        // 6. R3-P1-3 & R3-P1-4: NoisyPoN WGD (additive fit margin), Near-Triploid 3.30, and
        //    25% HomDel at p=0.35 (smooth HomDel prior) all stay exact!
        let mk_cn20 = |specs: &[(u8, u8); 20],
                       purity: f64,
                       dp: f64,
                       lr_sd: f64,
                       rho: f64,
                       is_norm: bool,
                       seed: u64|
         -> ProfileResult {
            let mut rng = DetRng(seed);
            let mut rc = vec![0u64; n20];
            let mut bc = vec![0u64; n20];
            let mut tracked = FxHashMap::default();
            for (i, t) in idx20.targets().iter().enumerate() {
                let (maj, min) = if is_norm {
                    (1.0, 1.0)
                } else {
                    let (a, b) = specs[t.chrom_id as usize];
                    (a as f64, b as f64)
                };
                let mix = if is_norm { 2.0 } else { purity * (maj + min) + (1.0 - purity) * 2.0 };
                let mmaj = if is_norm { 1.0 } else { purity * maj + (1.0 - purity) * 1.0 };
                let d = (dp * (mix / 2.0) * 2.0f64.powf(rng.normal() * lr_sd)).max(1.0);
                rc[i] = d.round() as u64;
                bc[i] = (d * t.seq_len as f64).round() as u64;
                for k in 0..2u32 {
                    let pos = t.core_start + 50 + k * 100;
                    let rb_b = idx20.ref_base_at(t.chrom_id, pos).unwrap_or(b'A');
                    let ab_b = if rb_b == b'A' { b'G' } else { b'A' };
                    let sdp = d.round().clamp(15.0, 500.0) as u32;
                    let raw_baf = if mix > 0.05 { (mmaj / mix).clamp(0.005, 0.995) } else { 0.5 };
                    let af = if (rng.next_u64() & 1) == 0 { raw_baf } else { 1.0 - raw_baf };
                    let alt_c = rng.betabinom(sdp, if is_norm { 0.50 } else { af }, rho);
                    tracked.insert(
                        pack_genomic_key(t.chrom_id, pos),
                        (rb_b, ab_b, TrackedSiteCounts { ref_cnt: sdp - alt_c, alt_cnt: alt_c, other_cnt: 0 }),
                    );
                }
            }
            ProfileResult {
                target_depth: vec![dp as u16; idx20.header().total_padded_bp as usize],
                depth_overflow: FxHashMap::default(),
                alt_obs: FxHashMap::default(),
                bg_tiles: vec![BgTileCounts::default(); n20 * 16],
                bg_tile_offsets: (0..n20).map(|i| i * 16).collect(),
                target_read_counts: rc,
                target_base_counts: bc,
                assembled_variants: Vec::new(),
                active_haplotypes: Vec::new(),
                indel_hints: FxHashMap::default(),
                tracked_sites: tracked,
                builtin_fp_counts: Vec::new(),
                msi_counts: Vec::new(),
                microbial_accum: MicrobialAccum::default(),
                qc: StreamQcStats::default(),
            }
        };
        let wgd_noisy_spec = [
            (2, 2), (2, 2), (2, 2), (2, 2), (2, 2),
            (2, 2), (2, 2), (2, 2), (2, 2), (2, 2),
            (3, 1), (3, 1), (3, 1), (3, 1),
            (3, 0), (3, 0),
            (2, 1), (2, 1), (2, 1), (2, 1),
        ];
        let norm_noisy_pon = mk_cn20(&wgd_noisy_spec, 0.0, 90.0, 0.18, 0.020, true, 801);
        let tum_noisy_wgd = mk_cn20(&wgd_noisy_spec, 0.65, 90.0, 0.15, 0.020, false, 802);
        let pon_noisy = CnvPonBaseline::from_matched_normal(&idx20, &norm_noisy_pon);
        let rep_nwgd = call_cnv_and_purity_full(&idx20, &tum_noisy_wgd, None, Some(&pon_noisy), None, None);
        assert!(
            rep_nwgd.estimated_ploidy >= 3.40 && (rep_nwgd.estimated_purity - 0.65).abs() <= 0.12,
            "R3-P1-3: NoisyPoN WGD must stay WGD, got P={:.2} Pl={:.2}",
            rep_nwgd.estimated_purity,
            rep_nwgd.estimated_ploidy
        );

        let near_tri_330 = [
            (1, 1), (1, 1),
            (2, 1), (2, 1), (2, 1), (2, 1), (2, 1), (2, 1), (2, 1), (2, 1), (2, 1), (2, 1),
            (3, 1), (3, 1), (3, 1), (3, 1), (3, 1), (3, 1), (3, 1), (3, 1),
        ];
        let norm_nt = mk_cn20(&near_tri_330, 0.0, 90.0, 0.05, 0.015, true, 803);
        let tum_nt = mk_cn20(&near_tri_330, 0.70, 90.0, 0.10, 0.015, false, 804);
        let pon_nt = CnvPonBaseline::from_matched_normal(&idx20, &norm_nt);
        let rep_nt = call_cnv_and_purity_full(&idx20, &tum_nt, Some(&norm_nt), Some(&pon_nt), None, None);
        assert!(
            (rep_nt.estimated_ploidy - 3.30).abs() <= 0.20 && (rep_nt.estimated_purity - 0.70).abs() <= 0.10,
            "R3-P1-4: Near-triploid 3.30 must not alias to alpha=0.25, got P={:.2} Pl={:.2}",
            rep_nt.estimated_purity,
            rep_nt.estimated_ploidy
        );

        let homdel_25 = [
            (0, 0), (0, 0), (0, 0), (0, 0), (0, 0), // 25% HomDel
            (1, 0), (1, 0), (1, 0),
            (2, 1), (2, 1), (2, 1), (2, 1),
            (1, 1), (1, 1), (1, 1), (1, 1), (1, 1), (1, 1), (1, 1), (1, 1),
        ];
        let norm_hd25 = mk_cn20(&homdel_25, 0.0, 100.0, 0.04, 0.010, true, 805);
        let tum_hd25 = mk_cn20(&homdel_25, 0.35, 100.0, 0.08, 0.010, false, 806);
        let pon_hd25 = CnvPonBaseline::from_matched_normal(&idx20, &norm_hd25);
        let rep_hd25 = call_cnv_and_purity_full(&idx20, &tum_hd25, Some(&norm_hd25), Some(&pon_hd25), None, None);
        assert!(
            rep_hd25.estimated_ploidy <= 1.85 && (rep_hd25.estimated_purity - 0.35).abs() <= 0.10,
            "R3-P1-4: 25% HomDel at p=0.35 must stay hypodiploid, got P={:.2} Pl={:.2}",
            rep_hd25.estimated_purity,
            rep_hd25.estimated_ploidy
        );

        // 7. Phase 2 CNV polish validation:
        //    (a) Diploid+aneuploid (ploidy 2.0-2.4) negative controls stay diploid
        let dip_aneu = [
            (2, 1), (2, 1), (2, 1), (2, 1), (2, 1), (2, 1), (2, 1), // 35% Gain21
            (1, 0), (1, 0), (1, 0),                                 // 15% HemDel
            (2, 0), (2, 0),                                         // 10% cnLOH
            (1, 1), (1, 1), (1, 1), (1, 1), (1, 1), (1, 1), (1, 1), (1, 1),
        ]; // true ploidy = 2.20
        let norm_da = mk_cn20(&dip_aneu, 0.0, 100.0, 0.05, 0.015, true, 901);
        let tum_da = mk_cn20(&dip_aneu, 0.65, 100.0, 0.08, 0.015, false, 902);
        let pon_da = CnvPonBaseline::from_matched_normal(&idx20, &norm_da);
        let rep_da = call_cnv_and_purity_full(&idx20, &tum_da, Some(&norm_da), Some(&pon_da), None, None);
        assert!(
            (rep_da.estimated_ploidy - 2.20).abs() <= 0.25 && (rep_da.estimated_purity - 0.65).abs() <= 0.10,
            "Phase2 CNV: diploid+aneuploid (2.20) must stay diploid, got P={:.2} Pl={:.2}",
            rep_da.estimated_purity, rep_da.estimated_ploidy
        );

        //    (b) WGD (4n) across 35%, 55%, 75%, 90% purity
        for (wi, &pur) in [0.35f64, 0.55, 0.75, 0.90].iter().enumerate() {
            let n_w = mk_cn20(&wgd_noisy_spec, 0.0, 100.0, 0.04, 0.015, true, 910 + wi as u64);
            let t_w = mk_cn20(&wgd_noisy_spec, pur, 100.0, 0.08, 0.015, false, 920 + wi as u64);
            let p_w = CnvPonBaseline::from_matched_normal(&idx20, &n_w);
            let r_w = call_cnv_and_purity_full(&idx20, &t_w, Some(&n_w), Some(&p_w), None, None);
            assert!(
                (r_w.estimated_ploidy - 3.70).abs() <= 0.25 && (r_w.estimated_purity - pur).abs() <= 0.10,
                "Phase2 CNV: WGD @ purity={pur:.2} must stay 4n, got P={:.2} Pl={:.2}",
                r_w.estimated_purity, r_w.estimated_ploidy
            );
        }

        //    (c) Low-purity (20%, 30%) recovery
        for (li, &pur) in [0.20f64, 0.30].iter().enumerate() {
            let n_l = mk_cn20(&dip_aneu, 0.0, 120.0, 0.04, 0.015, true, 930 + li as u64);
            let t_l = mk_cn20(&dip_aneu, pur, 120.0, 0.07, 0.015, false, 940 + li as u64);
            let p_l = CnvPonBaseline::from_matched_normal(&idx20, &n_l);
            let r_l = call_cnv_and_purity_full(&idx20, &t_l, Some(&n_l), Some(&p_l), None, None);
            assert!(
                (r_l.estimated_purity - pur).abs() <= 0.10 && (r_l.estimated_ploidy - 2.20).abs() <= 0.30,
                "Phase2 CNV: low-purity {pur:.2} recovery failed, got P={:.2} Pl={:.2}",
                r_l.estimated_purity, r_l.estimated_ploidy
            );
        }

        //    (d) Overdispersed normal sweep (rho = 0.015..0.060) -> 0% false WGD / 0% false cnLOH
        for (ni, &rho) in [0.015f64, 0.025, 0.040, 0.060].iter().enumerate() {
            let n_o = mk_norm(150.0, 0.06, rho, 0.02, 950 + ni as u64);
            let t_o = mk_norm(150.0, 0.12, rho, 0.02, 960 + ni as u64);
            let p_o = CnvPonBaseline::from_matched_normal(&idx20, &n_o);
            for (mode, np) in [("Paired", Some(&n_o)), ("TO+PoN", None)] {
                let r_o = call_cnv_and_purity_full(&idx20, &t_o, np, Some(&p_o), None, None);
                let alt_t: usize = r_o.segments.iter().filter(|s| s.state != CnvState::Neutral).map(|s| s.num_targets).sum();
                assert_eq!(alt_t, 0, "Phase2 CNV: {mode} normal rho={rho} had {alt_t} false CNVs");
                assert!((r_o.estimated_ploidy - 2.0).abs() < 0.05, "Phase2 CNV: {mode} normal rho={rho} ploidy={:.2}", r_o.estimated_ploidy);
            }
        }
    }
}
