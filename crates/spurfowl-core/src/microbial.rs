//! Unmapped-read microbial, viral, cross-species (mouse PDX), and 17-cassette PerturbAtlas
//! engineering/selection vector screening backed by `genomics-qc::microbial`.

pub use genomics_core::seq::{for_each_sampled_canonical_kmer, is_informative_kmer};
pub use genomics_qc::microbial::{
    builtin_microbial_panel, builtin_microbial_screen, MicrobialAccum, MicrobialCategory,
    MicrobialPanelView, MicrobialQcReport, MicrobialTaxonInfo, MicrobialTaxonSummary,
    OwnedMicrobialPanel, SpikeInSpecies,
};
pub use genomics_qc::vector_cassettes::{BUILTIN_VECTOR_CASSETTES, GRCH38_COLLIDING_VECTOR_K21};

use crate::error::Result;
use crate::sann::MmapAnn;
use std::path::Path;

pub const DEFAULT_MICROBIAL_K: u8 = 25;
pub const DEFAULT_MICROBIAL_STRIDE_SHIFT: u8 = 3;

enum MicrobialScreenInner<'a> {
    Owned(genomics_qc::microbial::MicrobialScreenIndex<'a>),
    Builtin(&'static genomics_qc::microbial::MicrobialScreenIndex<'static>),
}

/// Runtime unmapped-read screening index combining the 17 built-in PerturbAtlas 21-mer vector
/// cassettes with either an external `.gann`/`.lann`/`.sann` microbial panel OR the lazy-loaded
/// built-in 35-taxon microbial/viral/cross-species default QC panel.
pub struct MicrobialScreenIndex<'a> {
    inner: MicrobialScreenInner<'a>,
}

impl<'a> MicrobialScreenIndex<'a> {
    fn build_panel(ann: Option<&'a MmapAnn>, include_kmers: bool) -> Option<MicrobialPanelView<'a>> {
        ann.and_then(|a| {
            let raw_taxa = a.microbial_taxa();
            let kmers = if include_kmers { a.microbial_kmers() } else { &[] };
            if raw_taxa.is_empty() || (include_kmers && kmers.is_empty()) {
                return None;
            }
            let taxa = raw_taxa
                .iter()
                .map(|t| MicrobialTaxonInfo {
                    name: a.str_of(t.name).to_owned(),
                    accession: a.str_of(t.accession).to_owned(),
                    category: MicrobialCategory::from_u32(t.category),
                    indexed_kmers: t.indexed_kmers,
                })
                .collect();
            Some(MicrobialPanelView {
                k: a.microbial_k(),
                stride_shift: a.microbial_stride_shift(),
                taxa,
                kmers,
            })
        })
    }

    /// Build a runtime index from an optional `.gann`/`.lann`/`.sann` companion DB (always screens
    /// the 17 built-in PerturbAtlas vector cassettes even when `ann` is `None` or lacks microbial tracks).
    pub fn build(ann: Option<&'a MmapAnn>) -> Self {
        let panel = Self::build_panel(ann, true);
        // WES treats all non-human organisms as contaminants (no chromatin spike-in normalization).
        let inner = genomics_qc::microbial::MicrobialScreenIndex::new(panel, |_, _| None);
        Self {
            inner: MicrobialScreenInner::Owned(inner),
        }
    }

    /// Borrow the lazy-loaded (`OnceLock`) built-in 35-taxon microbial/viral/cross-species +
    /// 17 PerturbAtlas vector cassette screening index (zero per-run rebuild cost).
    #[inline]
    pub fn builtin() -> Self {
        Self {
            inner: MicrobialScreenInner::Builtin(builtin_microbial_screen()),
        }
    }

    /// Select the runtime microbial screening index for a profiling run:
    /// - External companion DB when `ann` is `Some`
    /// - Built-in 35-taxon microbial/viral/cross-species + 17 vector cassettes when `ann` is `None` and `enable_builtin_qc` is `true`
    /// - `None` (screening disabled) when `ann` is `None` and `enable_builtin_qc` is `false` (`--no-qc`)
    pub fn for_run(ann: Option<&'a MmapAnn>, enable_builtin_qc: bool) -> Option<Self> {
        if let Some(a) = ann {
            Some(Self::build(Some(a)))
        } else if enable_builtin_qc {
            Some(Self::builtin())
        } else {
            None
        }
    }

    /// Build a lightweight metadata-only index (`kmers: &[]`) for [`summarize_microbial`],
    /// preserving full taxon metadata without allocating the microbial k-mer Bloom filter or
    /// 65,536-entry bucket directory.
    pub fn metadata_only(ann: Option<&'a MmapAnn>) -> Self {
        let panel = Self::build_panel(ann, false);
        let inner = genomics_qc::microbial::MicrobialScreenIndex::new(panel, |_, _| None);
        Self {
            inner: MicrobialScreenInner::Owned(inner),
        }
    }

    #[inline]
    pub fn inner(&self) -> &genomics_qc::microbial::MicrobialScreenIndex<'_> {
        match &self.inner {
            MicrobialScreenInner::Owned(idx) => idx,
            MicrobialScreenInner::Builtin(idx) => idx,
        }
    }

    #[inline]
    pub fn num_taxa(&self) -> usize {
        self.inner().num_taxa()
    }

    /// Screen one unmapped read pair (or single-end read when `r2` is `None`) into `acc`.
    #[inline]
    pub fn screen_unmapped_fragment(
        &self,
        r1: &[u8],
        r2: Option<&[u8]>,
        acc: &mut MicrobialAccum,
    ) {
        self.inner()
            .screen_unmapped_pair(r1, r2.unwrap_or(&[]), acc);
    }
}

/// Legacy compatibility hit row (maps directly from [`MicrobialTaxonSummary`]).
#[derive(Clone, Debug)]
pub struct MicrobialHitRow {
    pub taxon_name: String,
    pub category: &'static str,
    pub accession: String,
    pub read_count: u64,
    pub rpm: f64,
    pub distinct_kmers: usize,
    pub indexed_kmers: u32,
    pub breadth_pct: f64,
    pub status: &'static str,
}

/// Spurfowl microbial/viral/cross-species/vector QC summary backed by `genomics-qc`.
#[derive(Clone, Debug)]
pub struct MicrobialReport {
    pub total_fragments: u64,
    pub unmapped_screened: u64,
    pub mycoplasma_status: &'static str,
    pub hits: Vec<MicrobialHitRow>,
    pub raw: MicrobialQcReport,
}

fn build_microbial_report(
    raw: MicrobialQcReport,
    accum: &MicrobialAccum,
    total_fragments: u64,
) -> MicrobialReport {
    let hits = raw
        .all_detected
        .iter()
        .map(|s| MicrobialHitRow {
            taxon_name: s.name.clone(),
            category: s.category,
            accession: s.accession.clone(),
            read_count: s.reads,
            rpm: s.rpm,
            distinct_kmers: s.unique_kmers,
            indexed_kmers: s.indexed_kmers,
            breadth_pct: s.breadth_pct,
            status: s.status,
        })
        .collect();
    MicrobialReport {
        total_fragments,
        unmapped_screened: accum.unmapped_screened,
        mycoplasma_status: raw.mycoplasma_status,
        hits,
        raw,
    }
}

/// Summarize [`MicrobialAccum`] against an optional `.gann`/`.lann`/`.sann` DB into Mycoplasma
/// (with Loris genome-breadth guard), viral, cross-species, and PerturbAtlas vector cassette calls.
pub fn summarize_microbial(
    ann: Option<&MmapAnn>,
    accum: &MicrobialAccum,
    total_fragments: u64,
) -> MicrobialReport {
    let screen = MicrobialScreenIndex::metadata_only(ann);
    let raw = genomics_qc::microbial::summarize_microbial(
        screen.inner(),
        accum,
        total_fragments,
        SpikeInSpecies::None,
        0,
    );
    build_microbial_report(raw, accum, total_fragments)
}

/// Summarize [`MicrobialAccum`] against the built-in 8 *Mycoplasma* + 6 virus + 17 PerturbAtlas
/// vector cassette panel (`genomics_qc::microbial::builtin_microbial_screen()`).
pub fn summarize_microbial_builtin(
    accum: &MicrobialAccum,
    total_fragments: u64,
) -> MicrobialReport {
    let raw = genomics_qc::microbial::summarize_microbial(
        builtin_microbial_screen(),
        accum,
        total_fragments,
        SpikeInSpecies::None,
        0,
    );
    build_microbial_report(raw, accum, total_fragments)
}

pub fn write_microbial_tsv(path: &Path, report: &MicrobialReport) -> Result<()> {
    genomics_qc::microbial::write_microbial_tsv(path, &report.raw)?;
    Ok(())
}
