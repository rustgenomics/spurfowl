//! Companion `.gann v1` (`GENANN01`) — plus legacy `.sann v1` (`SPURAN01`) and Loris `.lann v1`
//! (`LORISAN1`) — zero-copy `mmap` annotation DB backed by `genomics-anno::ann` (zero `unsafe` in
//! `spurfowl-core`).

pub use genomics_anno::ann::{
    compute_sann_header_crc32 as compute_ann_header_crc32, pack_microbial_entry, read_msi_pon_tsv,
    unpack_microbial_kmer, unpack_microbial_taxon, write_msi_pon_tsv_gz, AnnDbKind, AnnFormat,
    AnnSectionEntry, CellLineGenotype, CellLineRecord, FpSnpRecord, GannBuffers, GannChromRecord,
    GannHeader, GannSectionTag, GnomadSnpRecord, HotspotRecord, LannBuffers, MaskedRegionKind,
    MaskedRegionRecord, MicrobialCategory, MicrobialTaxonRecord, MsiPonEntry, MsiPonRecord,
    PonSiteRecord, SannBuffers, SannChromRecord as AnnChromRecord, SannHeader as AnnHeader,
    SannSectionTag as AnnSectionTag, StrRef, ANN_VERSION as SANN_VERSION, FLAG_HAS_CELL_LINES,
    FLAG_HAS_MSI_PON, FLAG_HAS_SECTION_CRC32, FP_FLAG_CHRX, GANN_MAGIC, GNOMAD_FLAG_COMMON_BAF,
    GNOMAD_FLAG_POP_BALANCED, HOTSPOT_FLAG_CANCER_HOTSPOT, HOTSPOT_FLAG_CLINVAR_PATH,
    HOTSPOT_FLAG_CIVIC, HOTSPOT_FLAG_INDEL, HOTSPOT_FLAG_TSG_NMD_RESCUE, LANN_MAGIC,
    MICROBIAL_TAXON_BITS, MICROBIAL_TAXON_MASK, SANN_FLAG_HAS_MICROBIAL as FLAG_HAS_MICROBIAL,
    SANN_FLAG_HAS_PON as FLAG_HAS_PON, SANN_MAGIC, SECTION_ALIGN, TAXON_SHARED_BACTERIA,
    TAXON_SHARED_CROSS_SPECIES, TAXON_SHARED_MYCOPLASMA, TAXON_SHARED_VIRUS,
};

use crate::error::{Result, SpurfowlError};
use crate::index::MmapIndex;
use crate::seq::canonical_chrom;
use bytemuck::Zeroable;
use rustc_hash::FxHashMap;
use std::ops::Deref;
use std::path::Path;

/// Write a validated, 64-byte-aligned canonical `.gann v1` (`GENANN01`) file atomically via `genomics-anno`.
pub fn write_gann(path: &Path, buffers: &GannBuffers) -> Result<()> {
    genomics_anno::ann::write_gann(path, buffers)?;
    Ok(())
}

/// Write a validated, 64-byte-aligned legacy `.sann v1` (`SPURAN01`) file atomically via `genomics-anno`.
pub fn write_sann(path: &Path, buffers: &SannBuffers) -> Result<()> {
    genomics_anno::ann::write_sann(path, buffers)?;
    Ok(())
}

/// Write a validated, 64-byte-aligned legacy `.lann v1` (`LORISAN1`) file atomically via `genomics-anno`.
pub fn write_lann(path: &Path, buffers: &LannBuffers) -> Result<()> {
    genomics_anno::ann::write_lann(path, buffers)?;
    Ok(())
}

/// Zero-copy memory-mapped companion DB reader transparently supporting canonical `.gann v1`
/// (`GENANN01`), legacy Loris `.lann v1` (`LORISAN1`), and legacy Spurfowl `.sann v1` (`SPURAN01`)
/// via `genomics-anno::ann::MmapAnn`.
pub struct MmapAnn {
    inner: genomics_anno::ann::MmapAnn,
    header_compat: AnnHeader,
}

impl Deref for MmapAnn {
    type Target = genomics_anno::ann::MmapAnn;

    #[inline]
    fn deref(&self) -> &Self::Target {
        &self.inner
    }
}

impl MmapAnn {
    /// Open and strictly verify a `.gann v1`, `.lann v1`, or `.sann v1` companion database.
    pub fn open(path: &Path) -> Result<Self> {
        let inner = genomics_anno::ann::MmapAnn::open(path)?;
        let s = inner.summary();
        let mut header_compat = AnnHeader::zeroed();
        header_compat.magic = inner.format().magic();
        header_compat.format_version = SANN_VERSION;
        header_compat.flags = s.raw_flags;
        header_compat.num_chroms = s.num_chroms as u32;
        header_compat.num_gnomad_snps = s.num_gnomad_snps as u32;
        header_compat.num_hotspots = s.num_hotspots as u32;
        header_compat.num_pon_sites = s.num_pon_sites as u32;
        header_compat.num_fp_snps = s.num_fp_snps as u32;
        header_compat.num_cell_lines = s.num_cell_lines as u32;
        header_compat.num_masked_regions = s.num_masked_regions as u32;
        header_compat.num_microbial_taxa = s.num_microbial_taxa as u32;
        header_compat.microbial_k = s.microbial_k as u8;
        header_compat.microbial_stride_shift = s.microbial_stride_shift;
        header_compat.num_microbial_kmers = s.num_microbial_kmers as u64;
        header_compat.header_crc32 = inner.header_crc32();
        Ok(Self {
            inner,
            header_compat,
        })
    }

    #[inline]
    pub fn format(&self) -> AnnFormat {
        self.inner.format()
    }

    #[inline]
    pub fn inner(&self) -> &genomics_anno::ann::MmapAnn {
        &self.inner
    }

    #[inline]
    pub fn header(&self) -> &AnnHeader {
        &self.header_compat
    }

    #[inline]
    pub fn str_of(&self, r: StrRef) -> &str {
        self.inner.get_str(r)
    }

    #[inline]
    pub fn cell_line_gt(&self, cl_idx: usize, snp_idx: usize) -> CellLineGenotype {
        self.inner.cell_line_genotype(cl_idx, snp_idx)
    }

    /// Binary search all gnomAD records matching `(chrom_id, pos)`.
    #[inline]
    pub fn find_gnomad(&self, chrom_id: u32, pos: u32) -> &[GnomadSnpRecord] {
        self.inner.find_gnomad_at(chrom_id, pos)
    }

    /// Binary search all Panel-of-Normals records matching `(chrom_id, pos)`.
    #[inline]
    pub fn find_pon(&self, chrom_id: u32, pos: u32) -> &[PonSiteRecord] {
        self.inner.find_pon_at(chrom_id, pos)
    }

    /// Binary search whether `(chrom_id, pos)` falls inside a masked region.
    #[inline]
    pub fn is_masked(&self, chrom_id: u32, pos: u32) -> Option<MaskedRegionKind> {
        self.inner
            .find_masked_region(chrom_id, pos)
            .map(|r| self.inner.masked_region_kind(r))
    }
}

/// Runtime coordinate binding between `.sidx` chromosome IDs and companion DB chromosome IDs.
#[derive(Clone, Debug)]
pub struct SannBinding {
    pub sidx_to_ann: Vec<Option<u32>>,
    pub ann_to_sidx: Vec<Option<u32>>,
    pub ref_checked: usize,
    pub ref_mismatches: usize,
}

/// Bind `.sann` / `.lann` chromosomes to `.sidx` chromosomes and verify REF-base compatibility.
pub fn bind_sann_to_sidx(ann: &MmapAnn, idx: &MmapIndex) -> SannBinding {
    let mut ann_name_to_id: FxHashMap<String, u32> = FxHashMap::default();
    for (i, name) in ann.chrom_names().iter().enumerate() {
        ann_name_to_id.insert(canonical_chrom(name), i as u32);
    }

    let mut sidx_to_ann = vec![None; idx.chroms().len()];
    let mut ann_to_sidx = vec![None; ann.chrom_names().len()];

    for (tid, c) in idx.chroms().iter().enumerate() {
        let canon = canonical_chrom(idx.str_of(c.name));
        if let Some(&aid) = ann_name_to_id.get(&canon) {
            sidx_to_ann[tid] = Some(aid);
            ann_to_sidx[aid as usize] = Some(tid as u32);
        }
    }

    let mut ref_checked = 0usize;
    let mut ref_mismatches = 0usize;
    for s in ann.gnomad_snps().iter().step_by(1.max(ann.gnomad_snps().len() / 5000)) {
        if let Some(tid) = ann_to_sidx.get(s.chrom_id as usize).copied().flatten() {
            if let Some(rb) = idx.ref_base_at(tid, s.pos) {
                ref_checked += 1;
                if rb != s.ref_base() {
                    ref_mismatches += 1;
                }
            }
        }
    }
    for fp in ann.fp_snps() {
        if let Some(tid) = ann_to_sidx.get(fp.chrom_id as usize).copied().flatten() {
            if let Some(rb) = idx.ref_base_at(tid, fp.pos) {
                ref_checked += 1;
                if rb != fp.ref_base() {
                    ref_mismatches += 1;
                }
            }
        }
    }

    SannBinding {
        sidx_to_ann,
        ann_to_sidx,
        ref_checked,
        ref_mismatches,
    }
}

#[allow(dead_code)]
fn _err_use(_: SpurfowlError) {}
