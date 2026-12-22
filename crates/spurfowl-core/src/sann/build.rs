//! Builder for canonical `.gann v1` (`GENANN01`) companion DNA annotation, Panel-of-Normals,
//! cell-line fingerprint, and human-subtracted microbial/viral/cross-species screening databases,
//! delegated directly to `genomics_anno::build::build_gann_from_files_with_hooks`.

use crate::error::Result;
use crate::index::MmapIndex;
use crate::microbial::{DEFAULT_MICROBIAL_K, DEFAULT_MICROBIAL_STRIDE_SHIFT};
use genomics_anno::build::{
    build_gann_from_files_with_hooks, BuildGannConfig, BuildGannHooks, BuildGannStats,
};
use std::path::{Path, PathBuf};

/// Build statistics returned by [`build_gann_from_files`] / [`build_sann_from_files`].
pub type BuildDbStats = BuildGannStats;

/// Configuration for `spurfowl build-db` (emits canonical `.gann v1`).
#[derive(Clone, Debug)]
pub struct BuildDbConfig {
    pub sidx_path: Option<PathBuf>,
    pub fasta_path: Option<PathBuf>,
    pub gtf_path: Option<PathBuf>,
    pub gnomad_path: Option<PathBuf>,
    pub min_gnomad_af: f32,
    pub common_baf_min_af: f32,
    pub rediportal_path: Option<PathBuf>,
    pub clinvar_path: Option<PathBuf>,
    pub hotspots_path: Option<PathBuf>,
    pub pon_path: Option<PathBuf>,
    pub fp_snps_path: Option<PathBuf>,
    pub cell_lines_meta_path: Option<PathBuf>,
    pub cellosaurus_synonyms_path: Option<PathBuf>,
    pub cell_lines_gt_path: Option<PathBuf>,
    pub masked_regions_path: Option<PathBuf>,
    pub include_builtin_masks: bool,
    pub microbial_manifest_path: Option<PathBuf>,
    pub microbial_stride_shift: u8,
    pub msi_pon_path: Option<PathBuf>,
}

impl Default for BuildDbConfig {
    fn default() -> Self {
        Self {
            sidx_path: None,
            fasta_path: None,
            gtf_path: None,
            gnomad_path: None,
            min_gnomad_af: 1e-4,
            common_baf_min_af: 0.01,
            rediportal_path: None,
            clinvar_path: None,
            hotspots_path: None,
            pon_path: None,
            fp_snps_path: None,
            cell_lines_meta_path: None,
            cellosaurus_synonyms_path: None,
            cell_lines_gt_path: None,
            masked_regions_path: None,
            include_builtin_masks: true,
            microbial_manifest_path: None,
            microbial_stride_shift: DEFAULT_MICROBIAL_STRIDE_SHIFT,
            msi_pon_path: None,
        }
    }
}

/// Compile open-license annotation, PoN, DepMap cell-line fingerprinting, and human-subtracted
/// microbial/viral/cross-species screening tracks into canonical `.gann v1` (`GENANN01`).
pub fn build_gann_from_files(out_path: &Path, cfg: &BuildDbConfig) -> Result<BuildDbStats> {
    let sidx = match &cfg.sidx_path {
        Some(p) => Some(MmapIndex::open(p)?),
        None => None,
    };

    let extra_chroms: Vec<String> = match sidx.as_ref() {
        Some(idx) => idx
            .chroms()
            .iter()
            .map(|c| idx.str_of(c.name).to_owned())
            .collect(),
        None => Vec::new(),
    };

    let gann_cfg = BuildGannConfig {
        fasta_path: cfg.fasta_path.clone(),
        gtf_path: cfg.gtf_path.clone(),
        gnomad_path: cfg.gnomad_path.clone(),
        min_gnomad_af: cfg.min_gnomad_af,
        common_baf_min_af: cfg.common_baf_min_af,
        pop_balanced_max_af: 0.50,
        rediportal_path: cfg.rediportal_path.clone(),
        clinvar_path: cfg.clinvar_path.clone(),
        hotspots_path: cfg.hotspots_path.clone(),
        pon_path: cfg.pon_path.clone(),
        fp_snps_path: cfg.fp_snps_path.clone(),
        cell_lines_meta_path: cfg.cell_lines_meta_path.clone(),
        cellosaurus_synonyms_path: cfg.cellosaurus_synonyms_path.clone(),
        cell_lines_gt_path: cfg.cell_lines_gt_path.clone(),
        masked_regions_path: cfg.masked_regions_path.clone(),
        masked_regions_0based: true,
        include_builtin_grch38_masks: cfg.include_builtin_masks,
        purge_editing_fp_snps: true,
        microbial_manifest_path: cfg.microbial_manifest_path.clone(),
        microbial_k: DEFAULT_MICROBIAL_K,
        microbial_stride_shift: cfg.microbial_stride_shift,
        msi_pon_path: cfg.msi_pon_path.clone(),
        require_fasta_for_microbial: true,
        extra_chroms,
        extra_splice_flanks: Vec::new(),
    };

    let stats = if let Some(ref idx) = sidx {
        let filter_fn = |bare_chrom: &str, pos: u32| -> bool {
            idx.find_chrom_id(bare_chrom)
                .and_then(|cid| idx.find_target_at(cid, pos))
                .is_some()
        };
        let hooks = BuildGannHooks {
            locus_filter: Some(&filter_fn),
            extra_human_kmer_seqs: None,
        };
        build_gann_from_files_with_hooks(out_path, &gann_cfg, hooks)?
    } else {
        build_gann_from_files_with_hooks(out_path, &gann_cfg, BuildGannHooks::default())?
    };

    Ok(stats)
}

/// Alias for [`build_gann_from_files`] (emits canonical `.gann v1` `GENANN01`).
pub fn build_sann_from_files(out_path: &Path, cfg: &BuildDbConfig) -> Result<BuildDbStats> {
    build_gann_from_files(out_path, cfg)
}
