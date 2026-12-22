//! Canonical `.gann v1` (`GENANN01`) — plus legacy `.sann v1` and Loris `.lann v1` — zero-copy
//! `mmap` companion annotation, Panel-of-Normals, cell-line fingerprint, and microbial/viral/mouse-PDX
//! screening database.

pub mod build;
pub mod format;

pub use build::{build_gann_from_files, build_sann_from_files, BuildDbConfig, BuildDbStats};
pub use format::{
    bind_sann_to_sidx, pack_microbial_entry, read_msi_pon_tsv, unpack_microbial_kmer,
    unpack_microbial_taxon, write_gann, write_lann, write_msi_pon_tsv_gz, write_sann,
    AnnChromRecord, AnnFormat, AnnHeader, AnnSectionEntry, AnnSectionTag, CellLineGenotype,
    CellLineRecord, FpSnpRecord, GannBuffers, GannChromRecord, GannHeader, GannSectionTag,
    GnomadSnpRecord, HotspotRecord, LannBuffers, MaskedRegionKind, MaskedRegionRecord,
    MicrobialCategory, MicrobialTaxonRecord, MmapAnn, MsiPonEntry, MsiPonRecord, PonSiteRecord,
    SannBinding, SannBuffers, StrRef, FLAG_HAS_MSI_PON, GANN_MAGIC, GNOMAD_FLAG_COMMON_BAF,
    HOTSPOT_FLAG_CANCER_HOTSPOT, HOTSPOT_FLAG_CLINVAR_PATH, HOTSPOT_FLAG_TSG_NMD_RESCUE,
    LANN_MAGIC, SANN_MAGIC, SANN_VERSION,
};
