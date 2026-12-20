//! Memory-disciplined single-pass streaming WES / panel DNA profiler.
//!
//! Architecture & `< 1.5–2.0 GB` peak dirty RSS discipline on 100× human WES:
//! - Flat recycled `QualFastqChunk` / `PairedQualChunk` pools (zero per-read heap allocs; `< 50 MB`
//!   in-flight FASTQ RAM) + per-thread `AlignScratch` via `rayon::map_init`.
//! - Dense target-only depth array (`Vec<u16>`, 2 bytes/bp) + sparse overflow map.
//! - **2-tier sparse alt-allele storage**: compact `singleton_alt: FxHashMap<u64, u32>` (~12 B/entry)
//!   promotes to `alt_obs: FxHashMap<u64, CompactAltObs>` on the 2nd observation, then drops
//!   `singleton_alt` immediately when streaming completes (cutting 100× WES alt RAM by ~3.5×!).
//! - **12 MB 1-bit `tracked_site_bitmap`** eliminating 99.5% of single-threaded HashMap lookups.
//! - **50-bp tile background `(fwd, rev, f1r2, f2r1)` counters** for true local REF strand &
//!   orientation baselines on asymmetric WES bait shoulders.
//! - **256-way sharded `StreamingDeduper`** dropped before active-region assembly.
//! - **R1/R2 overlap deduplication** for both pileup AND MSI repeat-length counting.

use crate::active_region::{
    assemble_all_active_regions_with_probes, ActiveRegionCollector, AssembledVariant,
    NormalIndelHintKey, TumorHaplotypeProbe, MAX_GLOBAL_ARENA_BYTES,
};
use crate::adapter::{
    compute_paired_trim, compute_single_trim, probe_adapter_profile_paired,
    probe_adapter_profile_single, AdapterProfile,
};
use crate::align::{
    align_paired_reads, align_single_read, AlignConfig, AlignScratch, CigarOp, PairedAlignOutcome,
    ReadAlignment, SingleAlignOutcome,
};
use crate::dedup::{
    paired_fragment_key, single_fragment_key, sum_base_qual, StreamingDeduper, UmiMode,
};
use crate::error::Result;
use crate::fingerprint::{builtin_depmap_panel, SiteCounts};
use crate::index::{MmapIndex, TargetRecord};
use crate::io::{
    recommended_pool_capacity, FastqReader, PairedFastqReader, PairedQualChunk, QualFastqChunk,
    DEFAULT_CHUNK_SIZE,
};
use crate::microbial::{MicrobialAccum, MicrobialScreenIndex};
use crate::seq::{append_normalized, append_revcomp_normalized, base_to_2bit};
use crate::sann::{MmapAnn, SannBinding, GNOMAD_FLAG_COMMON_BAF};
use genomics_core::seq::{is_clean_upper_acgt, revcomp_clean_upper_acgt_into};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use smallvec::SmallVec;
use std::path::PathBuf;
use std::sync::Arc;

/// Resolution of background strand & read-orientation tiles (50 bp -> ~12 MB for 60 Mb WES).
pub const BG_TILE_BP: usize = 50;

/// Pack `(chrom_id: 20 bits, pos: 32 bits, alt_2b: 2 bits)` into a compact `u64` key.
#[inline]
pub const fn pack_alt_key(chrom_id: u32, pos: u32, alt_2b: u8) -> u64 {
    (((chrom_id as u64) & 0xF_FFFF) << 34) | ((pos as u64) << 2) | ((alt_2b as u64) & 0x03)
}

#[inline]
pub const fn unpack_alt_key(key: u64) -> (u32, u32, u8) {
    let alt_2b = (key & 0x03) as u8;
    let pos = ((key >> 2) & 0xFFFF_FFFF) as u32;
    let chrom_id = (key >> 34) as u32;
    (chrom_id, pos, alt_2b)
}

/// Pack `(chrom_id: 32 bits, pos: 32 bits)` into a `u64` genomic coordinate key.
#[inline]
pub const fn pack_genomic_key(chrom_id: u32, pos: u32) -> u64 {
    ((chrom_id as u64) << 32) | (pos as u64)
}

#[inline]
pub const fn unpack_genomic_key(key: u64) -> (u32, u32) {
    ((key >> 32) as u32, (key & 0xFFFF_FFFF) as u32)
}

/// Pack a single non-REF observation into 32 bits for 2-tier singleton storage (`~12 B/entry`).
#[inline]
const fn pack_singleton_obs(
    is_rc: bool,
    is_f1r2: bool,
    is_paired: bool,
    near_end: bool,
    is_clipped: bool,
    bq: u8,
    mapq: u8,
) -> u32 {
    let bq_c = if bq > 63 { 63 } else { bq };
    let mq_c = if mapq > 63 { 63 } else { mapq };
    (is_rc as u32)
        | ((is_f1r2 as u32) << 1)
        | ((is_paired as u32) << 2)
        | ((near_end as u32) << 3)
        | ((is_clipped as u32) << 4)
        | (((bq_c as u32) & 0x3F) << 5)
        | (((mq_c as u32) & 0x3F) << 11)
}

#[inline]
const fn unpack_singleton_obs(v: u32) -> CompactAltObs {
    let is_rc = (v & 1) != 0;
    let is_f1r2 = (v & 2) != 0;
    let is_paired = (v & 4) != 0;
    let near_end = (v & 8) != 0;
    let is_clipped = (v & 16) != 0;
    let bq = (v >> 5) & 0x3F;
    let mapq = (v >> 11) & 0x3F;
    CompactAltObs {
        alt_fwd: if is_rc { 0 } else { 1 },
        alt_rev: if is_rc { 1 } else { 0 },
        alt_f1r2: if is_paired && is_f1r2 { 1 } else { 0 },
        alt_f2r1: if is_paired && !is_f1r2 { 1 } else { 0 },
        bq_sum: bq,
        mapq_sum: mapq,
        near_end_cnt: if near_end { 1 } else { 0 },
        clipped_cnt: if is_clipped { 1 } else { 0 },
    }
}

/// Compact sparse observation record for one non-REF SNV allele (`total >= 2` after streaming).
#[derive(Copy, Clone, Debug, Default)]
pub struct CompactAltObs {
    pub alt_fwd: u32,
    pub alt_rev: u32,
    pub alt_f1r2: u32,
    pub alt_f2r1: u32,
    pub bq_sum: u32,
    pub mapq_sum: u32,
    pub near_end_cnt: u32,
    pub clipped_cnt: u32,
}

impl CompactAltObs {
    #[inline]
    pub const fn total(&self) -> u32 {
        self.alt_fwd + self.alt_rev
    }

    #[inline]
    pub fn mean_bq(&self) -> f64 {
        let t = self.total();
        if t == 0 {
            0.0
        } else {
            self.bq_sum as f64 / t as f64
        }
    }

    #[inline]
    pub fn mean_mapq(&self) -> f64 {
        let t = self.total();
        if t == 0 {
            0.0
        } else {
            self.mapq_sum as f64 / t as f64
        }
    }

    #[inline]
    #[allow(clippy::too_many_arguments)]
    pub fn add_one(
        &mut self,
        is_rc: bool,
        is_f1r2: bool,
        is_paired: bool,
        near_end: bool,
        is_clipped: bool,
        phred: u8,
        mapq: u8,
    ) {
        if is_rc {
            self.alt_rev = self.alt_rev.saturating_add(1);
        } else {
            self.alt_fwd = self.alt_fwd.saturating_add(1);
        }
        if is_paired {
            if is_f1r2 {
                self.alt_f1r2 = self.alt_f1r2.saturating_add(1);
            } else {
                self.alt_f2r1 = self.alt_f2r1.saturating_add(1);
            }
        }
        self.bq_sum = self.bq_sum.saturating_add(phred as u32);
        self.mapq_sum = self.mapq_sum.saturating_add(mapq as u32);
        if near_end {
            self.near_end_cnt = self.near_end_cnt.saturating_add(1);
        }
        if is_clipped {
            self.clipped_cnt = self.clipped_cnt.saturating_add(1);
        }
    }

    #[inline]
    pub fn merge_from(&mut self, other: &Self) {
        self.alt_fwd = self.alt_fwd.saturating_add(other.alt_fwd);
        self.alt_rev = self.alt_rev.saturating_add(other.alt_rev);
        self.alt_f1r2 = self.alt_f1r2.saturating_add(other.alt_f1r2);
        self.alt_f2r1 = self.alt_f2r1.saturating_add(other.alt_f2r1);
        self.bq_sum = self.bq_sum.saturating_add(other.bq_sum);
        self.mapq_sum = self.mapq_sum.saturating_add(other.mapq_sum);
        self.near_end_cnt = self.near_end_cnt.saturating_add(other.near_end_cnt);
        self.clipped_cnt = self.clipped_cnt.saturating_add(other.clipped_cnt);
    }
}

/// Per-50-bp-tile background strand & orientation counts `[fwd, rev, f1r2, f2r1]`.
#[derive(Copy, Clone, Debug, Default)]
pub struct BgTileCounts {
    pub fwd: u32,
    pub rev: u32,
    pub f1r2: u32,
    pub f2r1: u32,
}

/// Exact tracked REF/ALT counts at a `.sann` population/fingerprint SNP.
#[derive(Copy, Clone, Debug, Default)]
pub struct TrackedSiteCounts {
    pub ref_cnt: u32,
    pub alt_cnt: u32,
    pub other_cnt: u32,
}

/// Per-locus MSI repeat-length histogram (counts for tract lengths `1..=64` bp).
#[derive(Clone, Debug)]
pub struct MsiLocusCounts {
    pub len_hist: [u16; 65],
    pub total_spanning: u32,
}

impl Default for MsiLocusCounts {
    fn default() -> Self {
        Self {
            len_hist: [0u16; 65],
            total_spanning: 0,
        }
    }
}

/// Configuration for single-pass `spurfowl profile`.
#[derive(Clone, Debug)]
pub struct ProfileConfig {
    pub r1: PathBuf,
    pub r2: Option<PathBuf>,
    pub interleaved: bool,
    pub align: AlignConfig,
    pub dedup: bool,
    /// Enable automatic Wave-0 3'-adapter / poly-G / PE dovetail trimming (default `true`).
    pub adapter_trim: bool,
    pub umi_mode: UmiMode,
    pub min_bq: u8,
    pub min_mapq: u8,
    pub min_overlap_diff_q: u8,
    pub min_active_reads: u32,
    /// Retain 1-read ALT observations in `ProfileResult::alt_obs` (required if `min_alt <= 1`).
    pub keep_singletons: bool,
    /// Optional targeted set of `pack_alt_key`s for which 1-read ALT observations must be retained
    /// (used for matched Normal in paired somatic mode so `normal_alt == 1` is exact at ~0 extra RAM!).
    pub retain_singleton_keys: Option<FxHashSet<u64>>,
    /// Export winning non-SNV tumor haplotypes in `ProfileResult::active_haplotypes` so paired
    /// `spurfowl somatic` can run Mutect2-style matched-normal Pair-HMM verification.
    pub collect_active_haplotypes: bool,
    /// Optional tumor haplotype probes to force-buffer and Pair-HMM-verify in Matched Normal.
    pub forced_haplotypes: Vec<TumorHaplotypeProbe>,
    /// Hard ceiling on total active-region byte-arena RAM (default `MAX_GLOBAL_ARENA_BYTES` = 1024 MiB).
    pub max_arena_bytes: usize,
    /// Enable lazy-loaded built-in DepMap (`4,000` FP SNPs × `1,067` cell lines: 1,042 DepMap +
    /// 15 workhorse + 10 Ewing sarcoma lines) + `35`-taxon microbial/viral/cross-species panel +
    /// 17 PerturbAtlas vector cassettes QC when no external `-d` DB is supplied (default `true`).
    pub enable_builtin_qc: bool,
    pub chunk_size: usize,
    pub chunks_per_wave: usize,
}

impl Default for ProfileConfig {
    fn default() -> Self {
        let n_threads = rayon::current_num_threads().max(1);
        Self {
            r1: PathBuf::new(),
            r2: None,
            interleaved: false,
            align: AlignConfig::default(),
            dedup: true,
            adapter_trim: true,
            umi_mode: UmiMode::None,
            min_bq: 20,
            min_mapq: 10,
            min_overlap_diff_q: 10,
            min_active_reads: 2,
            keep_singletons: false,
            retain_singleton_keys: None,
            collect_active_haplotypes: false,
            forced_haplotypes: Vec::new(),
            max_arena_bytes: MAX_GLOBAL_ARENA_BYTES,
            enable_builtin_qc: true,
            chunk_size: DEFAULT_CHUNK_SIZE,
            chunks_per_wave: recommended_pool_capacity(n_threads),
        }
    }
}

/// Alignment, capture, deduplication, and insert-size QC counters collected during streaming.
#[derive(Clone, Debug, Default)]
pub struct StreamQcStats {
    pub total_fragments: u64,
    pub total_reads: u64,
    pub mapped_fragments: u64,
    pub concordant_pairs: u64,
    pub off_target_decoy_fragments: u64,
    pub unmapped_fragments: u64,
    pub duplicate_fragments: u64,
    pub umi_tagged_fragments: u64,
    pub adapter_trimmed_fragments: u64,
    pub polyg_trimmed_fragments: u64,
    pub on_core_target_reads: u64,
    pub on_padded_only_reads: u64,
    pub low_mapq_reads: u64,
    pub arena_evicted_tiles: u64,
    pub arena_dropped_reads: u64,
    pub insert_hist: Vec<u64>,
}

/// Complete single-pass profiling result passed to variant calling, CNV, TMB, MSI, and QC.
pub struct ProfileResult {
    /// Dense target-only depth array (`len == idx.header().total_padded_bp`, 2 bytes/bp).
    pub target_depth: Vec<u16>,
    /// Sparse depth overflow (`depth_idx -> extra depth above u16::MAX`).
    pub depth_overflow: FxHashMap<usize, u32>,
    /// Sparse non-REF SNV pileup observations keyed by `pack_alt_key(chrom_id, pos, alt_2b)`.
    pub alt_obs: FxHashMap<u64, CompactAltObs>,
    /// Lightweight per-target 50-bp tile background strand & read-orientation totals
    /// (indexed via `bg_tile_offsets[target_id] + local_pos / 50`; never straddles target borders!).
    pub bg_tiles: Vec<BgTileCounts>,
    /// Starting tile index in `bg_tiles` for each target (`len == idx.targets().len()`).
    pub bg_tile_offsets: Vec<usize>,
    /// Per-target deduplicated read counts (for CNV `log2R` & GC-dropout QC).
    pub target_read_counts: Vec<u64>,
    /// Per-target deduplicated base counts (for fast mean target depth).
    pub target_base_counts: Vec<u64>,
    /// Active-region haplotype-assembled indels, MNVs, complex variants, and ITDs.
    pub assembled_variants: Vec<AssembledVariant>,
    /// Compact winning non-SNV haplotypes (populated only when `ProfileConfig::collect_active_haplotypes` is true).
    pub active_haplotypes: Vec<TumorHaplotypeProbe>,
    /// Compact genomic indel-hint counts (retains even 1-read normal indels for paired somatic veto).
    pub indel_hints: FxHashMap<NormalIndelHintKey, u32>,
    /// Exact tracked-site counts for `.gann`/`.lann`/`.sann` `CommonBaf`/population SNPs and `FpSnps`.
    pub tracked_sites: FxHashMap<u64, (u8, u8, TrackedSiteCounts)>,
    /// Per-site counts for the built-in 4,000-SNP GRCh38 DepMap panel (populated when no external DB
    /// is loaded and `ProfileConfig::enable_builtin_qc` is `true`; keeps `tracked_sites` untouched
    /// so DB-free CNV/variant behavior stays 100% bit-identical).
    pub builtin_fp_counts: Vec<SiteCounts>,
    /// Per-locus MSI repeat-length histograms (`len == idx.msi_loci().len()`).
    pub msi_counts: Vec<MsiLocusCounts>,
    /// Unmapped microbial/viral/mouse-PDX screening accumulator.
    pub microbial_accum: MicrobialAccum,
    /// Streaming alignment, capture, dedup, and insert-size statistics.
    pub qc: StreamQcStats,
}

impl ProfileResult {
    /// Exact total depth at 1-based genomic `(chrom_id, pos)` inside a `.sidx` target.
    #[inline]
    pub fn depth_at(&self, idx: &MmapIndex, chrom_id: u32, pos: u32) -> u32 {
        let Some(d_idx) = idx.depth_index_at(chrom_id, pos) else {
            return 0;
        };
        let base = self.target_depth[d_idx] as u32;
        if base == u16::MAX as u32 {
            base + self.depth_overflow.get(&d_idx).copied().unwrap_or(0)
        } else {
            base
        }
    }

    /// Background strand & read-orientation counts for the per-target 50-bp tile containing `(chrom_id, pos)`.
    #[inline]
    pub fn bg_tile_at(&self, idx: &MmapIndex, chrom_id: u32, pos: u32) -> BgTileCounts {
        let Some(tid) = idx.find_target_at(chrom_id, pos) else {
            return BgTileCounts::default();
        };
        let t = &idx.targets()[tid as usize];
        let local = pos.saturating_sub(t.padded_start) as usize;
        let base_off = self.bg_tile_offsets.get(tid as usize).copied().unwrap_or(0);
        self.bg_tiles
            .get(base_off + local / BG_TILE_BP)
            .copied()
            .unwrap_or_default()
    }

    /// Drop low-count noise entries from `alt_obs` (e.g. before streaming matched Normal in `somatic`).
    pub fn prune_alt_obs(&mut self, min_alt: u32) {
        self.alt_obs.retain(|_, obs| obs.total() >= min_alt);
        self.alt_obs.shrink_to_fit();
    }
}

/// Sharded 2-tier alt-allele accumulator: stores 1st observation in compact 4-byte
/// sharded `singletons` (eliminating 400+ MB transient HashMap resize spikes on deep WES)
/// and promotes to `multi` (`CompactAltObs`) on the 2nd observation.
struct TwoTierAltStore {
    singletons: Vec<FxHashMap<u64, u32>>,
    shard_mask: usize,
    multi: FxHashMap<u64, CompactAltObs>,
}

const ALT_SINGLETON_SHARDS: usize = 16;

impl Default for TwoTierAltStore {
    fn default() -> Self {
        Self::with_singleton_shards(ALT_SINGLETON_SHARDS)
    }
}

impl TwoTierAltStore {
    fn with_singleton_shards(n_shards: usize) -> Self {
        let n = n_shards.max(1).next_power_of_two();
        Self {
            singletons: (0..n).map(|_| FxHashMap::default()).collect(),
            shard_mask: n - 1,
            multi: FxHashMap::default(),
        }
    }

    #[inline]
    #[allow(clippy::too_many_arguments)]
    fn record(
        &mut self,
        key: u64,
        is_rc: bool,
        is_f1r2: bool,
        is_paired: bool,
        near_end: bool,
        is_clipped: bool,
        phred: u8,
        mapq: u8,
    ) {
        if let Some(obs) = self.multi.get_mut(&key) {
            obs.add_one(is_rc, is_f1r2, is_paired, near_end, is_clipped, phred, mapq);
            return;
        }
        let shard = ((key >> 2) as usize) & self.shard_mask;
        if let Some(prev_packed) = self.singletons[shard].remove(&key) {
            let mut obs = unpack_singleton_obs(prev_packed);
            obs.add_one(is_rc, is_f1r2, is_paired, near_end, is_clipped, phred, mapq);
            self.multi.insert(key, obs);
        } else {
            self.singletons[shard].insert(
                key,
                pack_singleton_obs(is_rc, is_f1r2, is_paired, near_end, is_clipped, phred, mapq),
            );
        }
    }

    /// Finalize into `out`, merging all multi-read alleles (`>= 2`) plus 1-read alleles
    /// matching `keep_all || retain_keys.contains(k)`, and releasing singleton storage immediately.
    fn merge_into_alt_map(
        self,
        out: &mut FxHashMap<u64, CompactAltObs>,
        keep_all: bool,
        retain_keys: Option<&FxHashSet<u64>>,
    ) {
        out.reserve(self.multi.len());
        for (k, obs) in self.multi {
            out.entry(k)
                .and_modify(|cur| cur.merge_from(&obs))
                .or_insert(obs);
        }
        if keep_all {
            for shard in self.singletons {
                for (k, v) in shard {
                    let obs = unpack_singleton_obs(v);
                    out.entry(k)
                        .and_modify(|cur| cur.merge_from(&obs))
                        .or_insert(obs);
                }
            }
        } else if let Some(keys) = retain_keys {
            for &k in keys {
                let shard = ((k >> 2) as usize) & self.shard_mask;
                if let Some(&v) = self.singletons[shard].get(&k) {
                    let obs = unpack_singleton_obs(v);
                    out.entry(k)
                        .and_modify(|cur| cur.merge_from(&obs))
                        .or_insert(obs);
                }
            }
        }
    }
}

/// Flat CSR table mapping `target_id -> &[msi_locus_idx]` (zero per-read hashing in `merge`).
struct MsiTargetIndex {
    offsets: Vec<u32>,
    loci: Vec<u32>,
}

impl MsiTargetIndex {
    fn build(idx: &MmapIndex) -> Self {
        let num_targets = idx.targets().len();
        let msi_loci = idx.msi_loci();
        let mut counts = vec![0u32; num_targets];
        for loc in msi_loci {
            if let Some(c) = counts.get_mut(loc.target_id as usize) {
                *c += 1;
            }
        }
        let mut offsets = Vec::with_capacity(num_targets + 1);
        let mut total = 0u32;
        for &c in &counts {
            offsets.push(total);
            total += c;
        }
        offsets.push(total);
        let mut loci = vec![0u32; total as usize];
        let mut cursors = offsets[..num_targets].to_vec();
        for (i, loc) in msi_loci.iter().enumerate() {
            let tid = loc.target_id as usize;
            if tid < num_targets {
                let pos = cursors[tid] as usize;
                loci[pos] = i as u32;
                cursors[tid] += 1;
            }
        }
        Self { offsets, loci }
    }

    #[inline]
    fn loci_for(&self, target_id: u32) -> &[u32] {
        let tid = target_id as usize;
        if tid + 1 >= self.offsets.len() {
            return &[];
        }
        let s = self.offsets[tid] as usize;
        let e = self.offsets[tid + 1] as usize;
        &self.loci[s..e]
    }
}

/// Fixed deterministic number of contiguous target shards for paired-end merge.
/// Keeping the shard partition fixed (independent of `-t`) guarantees 100% SHA-256
/// bitwise reproducibility across `-t 1`, `-t 4`, `-t 8`, `-t 12`, and `-t 32` even
/// under tight `--max-arena-mb` eviction and reservoir sampling.
const MERGE_SHARDS: usize = 8;

/// Sub-chunk task granularity inside Rayon alignment waves (preserves exact 4,096-pair logical
/// `best_in_chunk` dedup windows while eliminating tail-stragglers on 8+ cores).
const ALIGN_SUB_CHUNK: usize = 512;

type UmiMemberList = SmallVec<[(u32, bool, bool); 4]>;

/// Deterministic partition of `0..num_targets` into `num_shards <= MERGE_SHARDS` contiguous
/// target ranges balanced by padded target length.
#[derive(Copy, Clone)]
struct ShardPartition {
    num_shards: usize,
    ranges: [(usize, usize); MERGE_SHARDS],
    shard_ends: [u32; MERGE_SHARDS],
}

impl ShardPartition {
    fn single(num_targets: usize) -> Self {
        let mut ranges = [(0usize, 0usize); MERGE_SHARDS];
        ranges[0] = (0, num_targets);
        let shard_ends = [u32::MAX; MERGE_SHARDS];
        Self {
            num_shards: 1,
            ranges,
            shard_ends,
        }
    }

    fn build(idx: &MmapIndex) -> Self {
        let targets = idx.targets();
        let num_targets = targets.len();
        if num_targets <= 1 {
            return Self::single(num_targets);
        }
        // Verify contiguous depth offsets and monotonic MSI target ordering so `split_at_mut`
        // is guaranteed valid even on custom/synthetic `.sidx` files.
        let mut running_depth = 0u64;
        let depth_contiguous = targets.iter().all(|t| {
            let ok = t.depth_offset == running_depth;
            running_depth = running_depth.saturating_add(t.seq_len as u64);
            ok
        }) && running_depth == idx.header().total_padded_bp;
        let msi_monotonic = idx
            .msi_loci()
            .windows(2)
            .all(|w| w[0].target_id <= w[1].target_id);
        if !depth_contiguous || !msi_monotonic {
            return Self::single(num_targets);
        }

        let num_shards = num_targets.clamp(1, MERGE_SHARDS);
        let total_bp = idx.header().total_padded_bp;
        let mut ranges = [(0usize, 0usize); MERGE_SHARDS];
        let mut shard_ends = [u32::MAX; MERGE_SHARDS];
        let mut cur_t = 0usize;
        let mut cum_bp = 0u64;
        for s in 0..num_shards {
            let t_start = cur_t;
            let t_end = if s + 1 == num_shards {
                num_targets
            } else {
                let goal_bp = total_bp.saturating_mul((s + 1) as u64) / num_shards as u64;
                let max_end = num_targets - (num_shards - 1 - s);
                // Always include at least 1 target per shard.
                cum_bp = cum_bp.saturating_add(targets[cur_t].seq_len as u64);
                cur_t += 1;
                while cur_t < max_end && cum_bp < goal_bp {
                    cum_bp = cum_bp.saturating_add(targets[cur_t].seq_len as u64);
                    cur_t += 1;
                }
                cur_t
            };
            ranges[s] = (t_start, t_end);
            shard_ends[s] = t_end.min(u32::MAX as usize) as u32;
        }
        Self {
            num_shards,
            ranges,
            shard_ends,
        }
    }

    #[inline]
    fn shard_for_target(&self, target_id: u32) -> usize {
        let mut s = 0usize;
        while s + 1 < self.num_shards && target_id >= self.shard_ends[s] {
            s += 1;
        }
        s
    }
}

/// Reusable per-shard orientation and reference-unpack scratch buffers.
struct ShardScratch {
    oriented_r1_seq: Vec<u8>,
    oriented_r1_qual: Vec<u8>,
    oriented_r2_seq: Vec<u8>,
    oriented_r2_qual: Vec<u8>,
    tmp_umi_seq: Vec<u8>,
    tmp_umi_qual: Vec<u8>,
    merge_ref_buf: Vec<u8>,
}

impl ShardScratch {
    fn new() -> Self {
        Self {
            oriented_r1_seq: Vec::with_capacity(256),
            oriented_r1_qual: Vec::with_capacity(256),
            oriented_r2_seq: Vec::with_capacity(256),
            oriented_r2_qual: Vec::with_capacity(256),
            tmp_umi_seq: Vec::with_capacity(256),
            tmp_umi_qual: Vec::with_capacity(256),
            merge_ref_buf: Vec::with_capacity(512),
        }
    }
}

/// Target-disjoint mutable pileup & active-region state for one shard `[target_start, target_end)`.
struct TargetShardState<'a> {
    shard_idx: usize,
    target_start: usize,
    depth_base: usize,
    target_depth: &'a mut [u16],
    depth_overflow: FxHashMap<usize, u32>,
    bg_tile_base: usize,
    bg_tiles: &'a mut [BgTileCounts],
    target_read_counts: &'a mut [u64],
    target_base_counts: &'a mut [u64],
    msi_base: usize,
    msi_counts: &'a mut [MsiLocusCounts],
    tracked_sites: FxHashMap<u64, (u8, u8, TrackedSiteCounts)>,
    builtin_fp_counts: Vec<SiteCounts>,
    alt_store: TwoTierAltStore,
    active_collector: ActiveRegionCollector,
    on_core_target_reads: u64,
    on_padded_only_reads: u64,
    low_mapq_reads: u64,
}

/// Owned accumulators extracted from a `TargetShardState` once streaming completes (releasing all
/// `&mut` slice borrows on `ProfileResult`).
struct TargetShardOwned {
    depth_overflow: FxHashMap<usize, u32>,
    tracked_sites: FxHashMap<u64, (u8, u8, TrackedSiteCounts)>,
    builtin_fp_counts: Vec<SiteCounts>,
    alt_store: TwoTierAltStore,
    active_collector: ActiveRegionCollector,
    on_core_target_reads: u64,
    on_padded_only_reads: u64,
    low_mapq_reads: u64,
}

impl<'a> TargetShardState<'a> {
    fn into_owned(self) -> TargetShardOwned {
        TargetShardOwned {
            depth_overflow: self.depth_overflow,
            tracked_sites: self.tracked_sites,
            builtin_fp_counts: self.builtin_fp_counts,
            alt_store: self.alt_store,
            active_collector: self.active_collector,
            on_core_target_reads: self.on_core_target_reads,
            on_padded_only_reads: self.on_padded_only_reads,
            low_mapq_reads: self.low_mapq_reads,
        }
    }

    #[inline]
    fn inc_depth(&mut self, d_idx: usize) {
        let local = d_idx - self.depth_base;
        let cur = self.target_depth[local];
        if cur < u16::MAX {
            self.target_depth[local] = cur + 1;
        } else {
            *self.depth_overflow.entry(d_idx).or_insert(0) += 1;
        }
    }

    #[inline]
    fn dec_depth(&mut self, d_idx: usize) {
        let local = d_idx - self.depth_base;
        if self.target_depth[local] == u16::MAX {
            if let Some(ov) = self.depth_overflow.get_mut(&d_idx) {
                if *ov > 0 {
                    *ov -= 1;
                    return;
                }
            }
        }
        self.target_depth[local] = self.target_depth[local].saturating_sub(1);
    }

    /// Branchless NEON/AVX2-vectorizable depth increment over `[d_start..d_start + q_slice.len())`
    /// gated on `phred >= min_bq`, falling back to `inc_depth` only if any base hits `u16::MAX`.
    #[inline]
    fn inc_depth_span_by_qual(&mut self, d_start: usize, q_slice: &[u8], min_bq: u8) {
        if q_slice.is_empty() || min_bq > 222 {
            return;
        }
        let min_q_ascii = if min_bq == 0 { 0u8 } else { min_bq + 33 };
        let local_start = d_start - self.depth_base;
        let d_slice = &mut self.target_depth[local_start..local_start + q_slice.len()];
        if d_slice.iter().copied().max().unwrap_or(0) < u16::MAX {
            for (d, &q) in d_slice.iter_mut().zip(q_slice) {
                *d += u16::from(q >= min_q_ascii);
            }
        } else {
            for (k, &q) in q_slice.iter().enumerate() {
                if q >= min_q_ascii {
                    self.inc_depth(d_start + k);
                }
            }
        }
    }

    /// Branchless NEON/AVX2-vectorizable depth increment for overlapping paired-end spans
    /// gated on `max(q1, q2) >= min_bq`, with exact `u16::MAX` overflow fallback.
    #[inline]
    fn inc_depth_span_max_qual(&mut self, d_start: usize, q1: &[u8], q2: &[u8], min_bq: u8) {
        let len = q1.len().min(q2.len());
        if len == 0 || min_bq > 222 {
            return;
        }
        let min_q_ascii = if min_bq == 0 { 0u8 } else { min_bq + 33 };
        let local_start = d_start - self.depth_base;
        let d_slice = &mut self.target_depth[local_start..local_start + len];
        if d_slice.iter().copied().max().unwrap_or(0) < u16::MAX {
            for ((d, &a), &b) in d_slice.iter_mut().zip(&q1[..len]).zip(&q2[..len]) {
                *d += u16::from(a.max(b) >= min_q_ascii);
            }
        } else {
            for (k, (&a, &b)) in q1[..len].iter().zip(&q2[..len]).enumerate() {
                if a.max(b) >= min_q_ascii {
                    self.inc_depth(d_start + k);
                }
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn build_target_shards<'a>(
    idx: &MmapIndex,
    part: &ShardPartition,
    cfg: &ProfileConfig,
    bg_tile_offsets: &[usize],
    target_depth: &'a mut [u16],
    bg_tiles: &'a mut [BgTileCounts],
    target_read_counts: &'a mut [u64],
    target_base_counts: &'a mut [u64],
    msi_counts: &'a mut [MsiLocusCounts],
    tracked_sites: FxHashMap<u64, (u8, u8, TrackedSiteCounts)>,
    builtin_fp_len: usize,
) -> Vec<TargetShardState<'a>> {
    let targets = idx.targets();
    let num_targets = targets.len();
    let msi_loci = idx.msi_loci();
    let total_depth = target_depth.len();
    let total_bg = bg_tiles.len();
    let total_msi = msi_counts.len();

    let mut shard_tracked: Vec<FxHashMap<u64, (u8, u8, TrackedSiteCounts)>> = (0..part.num_shards)
        .map(|_| FxHashMap::default())
        .collect();
    if part.num_shards == 1 {
        shard_tracked[0] = tracked_sites;
    } else {
        for (gkey, val) in tracked_sites {
            let (cid, pos) = unpack_genomic_key(gkey);
            let s = idx
                .find_target_at(cid, pos)
                .map_or(0, |tid| part.shard_for_target(tid));
            shard_tracked[s].insert(gkey, val);
        }
    }

    let alt_sub_shards = if part.num_shards > 1 {
        4
    } else {
        ALT_SINGLETON_SHARDS
    };
    let shard_arena_limit = cfg.max_arena_bytes / part.num_shards.max(1);

    let mut rem_depth = target_depth;
    let mut rem_bg = bg_tiles;
    let mut rem_rc = target_read_counts;
    let mut rem_bc = target_base_counts;
    let mut rem_msi = msi_counts;
    let mut depth_cursor = 0usize;
    let mut bg_cursor = 0usize;
    let mut msi_cursor = 0usize;
    let mut shards = Vec::with_capacity(part.num_shards);

    for (s, tracked_map) in shard_tracked.into_iter().enumerate() {
        let (t_start, t_end) = part.ranges[s];
        let t_len = t_end - t_start;
        let depth_end = if s + 1 == part.num_shards || t_end >= num_targets {
            total_depth
        } else {
            targets[t_end].depth_offset as usize
        };
        let bg_end = if s + 1 == part.num_shards || t_end >= num_targets {
            total_bg
        } else {
            bg_tile_offsets[t_end]
        };
        let msi_end = if s + 1 == part.num_shards || t_end >= num_targets {
            total_msi
        } else {
            msi_loci.partition_point(|m| (m.target_id as usize) < t_end)
        };

        let (d_slice, rest_d) = rem_depth.split_at_mut(depth_end - depth_cursor);
        rem_depth = rest_d;
        let (b_slice, rest_b) = rem_bg.split_at_mut(bg_end - bg_cursor);
        rem_bg = rest_b;
        let (rc_slice, rest_rc) = rem_rc.split_at_mut(t_len);
        rem_rc = rest_rc;
        let (bc_slice, rest_bc) = rem_bc.split_at_mut(t_len);
        rem_bc = rest_bc;
        let (m_slice, rest_m) = rem_msi.split_at_mut(msi_end - msi_cursor);
        rem_msi = rest_m;

        let active_collector = ActiveRegionCollector::with_index_target_range_forced_probes_and_limit(
            idx,
            t_start,
            t_end,
            &cfg.forced_haplotypes,
            shard_arena_limit,
        );

        shards.push(TargetShardState {
            shard_idx: s,
            target_start: t_start,
            depth_base: depth_cursor,
            target_depth: d_slice,
            depth_overflow: FxHashMap::default(),
            bg_tile_base: bg_cursor,
            bg_tiles: b_slice,
            target_read_counts: rc_slice,
            target_base_counts: bc_slice,
            msi_base: msi_cursor,
            msi_counts: m_slice,
            tracked_sites: tracked_map,
            builtin_fp_counts: vec![SiteCounts::default(); builtin_fp_len],
            alt_store: TwoTierAltStore::with_singleton_shards(alt_sub_shards),
            active_collector,
            on_core_target_reads: 0,
            on_padded_only_reads: 0,
            low_mapq_reads: 0,
        });

        depth_cursor = depth_end;
        bg_cursor = bg_end;
        msi_cursor = msi_end;
    }

    shards
}

/// Reusable sequential Stage-A merge buffers (dedup & shard worklist routing).
struct PairedMergeScratch {
    best_in_chunk: FxHashMap<u64, (usize, u32, u32, bool, bool)>,
    skip_mask: Vec<u64>,
    umi_members_by_chunk: Vec<FxHashMap<u64, UmiMemberList>>,
}

impl PairedMergeScratch {
    fn new() -> Self {
        Self {
            best_in_chunk: FxHashMap::with_capacity_and_hasher(8192, Default::default()),
            skip_mask: Vec::with_capacity(64),
            umi_members_by_chunk: Vec::new(),
        }
    }
}

/// Zero-copy 12-byte dispatch handle pointing to one surviving fragment/mate inside `WavePayload`.
#[derive(Copy, Clone)]
struct ShardWorkItem {
    chunk_idx: u16,
    part_idx: u16,
    item_idx: u16,
    /// `0` = Concordant same-shard pair,
    /// `1` = Concordant cross-shard R1 mate,
    /// `2` = Concordant cross-shard R2 mate,
    /// `3` = SingleMapped R1 mate,
    /// `4` = SingleMapped R2 mate.
    kind: u8,
    frag_id: u32,
}

/// Immutable per-wave read + alignment payload shared read-only across target shard workers.
struct WavePayload {
    chunk_pool: Vec<PairedQualChunk>,
    aligned_wave: Vec<AlignedChunkParts>,
    umi_members_by_chunk: Vec<FxHashMap<u64, UmiMemberList>>,
}

struct TrackedSiteLookup {
    bitmap: Vec<u8>,
    target_bitmap: Vec<u8>,
    builtin_fp_map: FxHashMap<u64, (usize, u8, u8)>,
    any_sites: bool,
}

impl TrackedSiteLookup {
    #[inline]
    fn target_has_any(&self, target_id: u32) -> bool {
        if !self.any_sites {
            return false;
        }
        let ti = target_id as usize;
        self.target_bitmap
            .get(ti >> 3)
            .is_some_and(|&b| ((b >> (ti & 7)) & 1) != 0)
    }

    #[inline]
    fn target_span_has_any(&self, target_id: u32, d_start: usize, d_end: usize) -> bool {
        self.target_has_any(target_id) && tracked_span_has_any(&self.bitmap, d_start, d_end)
    }

    #[inline]
    fn for_each_set_bit(&self, d_start: usize, d_end: usize, mut f: impl FnMut(usize)) {
        if d_end <= d_start || self.bitmap.is_empty() {
            return;
        }
        let b0 = d_start >> 3;
        let b1 = ((d_end - 1) >> 3).min(self.bitmap.len().saturating_sub(1));
        for (off, &b) in self.bitmap[b0..=b1].iter().enumerate() {
            let mut byte = b;
            if byte == 0 {
                continue;
            }
            let base = (b0 + off) << 3;
            while byte != 0 {
                let tz = byte.trailing_zeros() as usize;
                byte &= byte - 1;
                let d_idx = base + tz;
                if d_idx >= d_start && d_idx < d_end {
                    f(d_idx);
                }
            }
        }
    }

    #[inline]
    fn bit_is_set(&self, d_idx: usize) -> bool {
        ((self.bitmap[d_idx >> 3] >> (d_idx & 7)) & 1) != 0
    }

    #[inline]
    fn record_base(
        &self,
        tracked_sites: &mut FxHashMap<u64, (u8, u8, TrackedSiteCounts)>,
        builtin_fp_counts: &mut [SiteCounts],
        chrom_id: u32,
        gpos: u32,
        base: u8,
        is_rc: bool,
    ) {
        let gkey = pack_genomic_key(chrom_id, gpos);
        if let Some((t_ref, t_alt, counts)) = tracked_sites.get_mut(&gkey) {
            if base == *t_ref {
                counts.ref_cnt += 1;
            } else if base == *t_alt {
                counts.alt_cnt += 1;
            } else if base != b'N' {
                counts.other_cnt += 1;
            }
        } else if let Some(&(fp_idx, t_ref, t_alt)) = self.builtin_fp_map.get(&gkey) {
            let sc = &mut builtin_fp_counts[fp_idx];
            if base == t_ref {
                if is_rc {
                    sc.ref_rev = sc.ref_rev.saturating_add(1);
                } else {
                    sc.ref_fwd = sc.ref_fwd.saturating_add(1);
                }
            } else if base == t_alt {
                if is_rc {
                    sc.alt_rev = sc.alt_rev.saturating_add(1);
                } else {
                    sc.alt_fwd = sc.alt_fwd.saturating_add(1);
                }
            }
        }
    }
}

type AlignedChunkParts = SmallVec<[Vec<AlignedPairRef>; 8]>;

fn align_paired_wave(
    idx: &MmapIndex,
    active_chunks: &[PairedQualChunk],
    adapter_profile: &AdapterProfile,
    microbial_screen: Option<&MicrobialScreenIndex<'_>>,
    cfg: &ProfileConfig,
) -> (Vec<AlignedChunkParts>, MicrobialAccum) {
    let mut sub_tasks: Vec<(usize, usize, usize)> = Vec::with_capacity(active_chunks.len() * 8);
    for (ci, ch) in active_chunks.iter().enumerate() {
        let n = ch.len();
        let mut s = 0usize;
        while s < n {
            let e = (s + ALIGN_SUB_CHUNK).min(n);
            sub_tasks.push((ci, s, e));
            s = e;
        }
    }

    let num_taxa = microbial_screen.map_or(0, |m| m.num_taxa());
    let sub_results: Vec<(usize, Vec<AlignedPairRef>, Option<MicrobialAccum>)> = sub_tasks
        .into_par_iter()
        .map_init(AlignScratch::new, |scratch, (ci, start, end)| {
            let ch = &active_chunks[ci];
            let mut out = Vec::with_capacity(end - start);
            let mut local_microbial: Option<MicrobialAccum> = None;
            for i in start..end {
                let raw_s1 = ch.r1.seq(i);
                let raw_q1 = ch.r1.qual(i);
                let raw_s2 = ch.r2.seq(i);
                let raw_q2 = ch.r2.qual(i);
                let (r1_len, r2_len, trim_flags) = if cfg.adapter_trim {
                    let tr = compute_paired_trim(raw_s1, raw_s2, adapter_profile);
                    let tf = u8::from(tr.trimmed_dovetail || tr.trimmed_adapter)
                        | (u8::from(tr.trimmed_polyg) << 1);
                    (tr.r1_len, tr.r2_len, tf)
                } else {
                    (raw_s1.len(), raw_s2.len(), 0u8)
                };
                let s1 = &raw_s1[..r1_len];
                let q1 = &raw_q1[..r1_len];
                let s2 = &raw_s2[..r2_len];
                let q2 = &raw_q2[..r2_len];
                let umi = ch.r1.umi(i);
                let has_umi = umi != 0;

                match align_paired_reads(idx, s1, s2, &cfg.align, scratch) {
                    PairedAlignOutcome::Concordant {
                        r1,
                        r2,
                        insert_size,
                        is_f1r2,
                        ..
                    } => {
                        let k = paired_fragment_key(
                            r1.chrom_id,
                            r1.unclipped_5p(),
                            r2.unclipped_5p(),
                            is_f1r2,
                            umi,
                        );
                        let qsum = sum_base_qual(q1) + sum_base_qual(q2);
                        out.push(AlignedPairRef::Concordant {
                            rec_idx: i as u32,
                            r1_len: r1_len.min(u16::MAX as usize) as u16,
                            r2_len: r2_len.min(u16::MAX as usize) as u16,
                            trim_flags,
                            dedup_key: k,
                            has_umi,
                            qual_sum: qsum,
                            r1,
                            r2,
                            insert_size,
                            is_f1r2,
                        });
                    }
                    PairedAlignOutcome::SingleMapped { r1, r2 } => {
                        let r1_m = r1.map(|a| {
                            (
                                single_fragment_key(a.chrom_id, a.unclipped_5p(), a.is_rc, umi),
                                sum_base_qual(q1),
                                a,
                            )
                        });
                        let r2_m = r2.map(|a| {
                            (
                                single_fragment_key(a.chrom_id, a.unclipped_5p(), a.is_rc, umi),
                                sum_base_qual(q2),
                                a,
                            )
                        });
                        out.push(AlignedPairRef::SingleMapped {
                            rec_idx: i as u32,
                            r1_len: r1_len.min(u16::MAX as usize) as u16,
                            r2_len: r2_len.min(u16::MAX as usize) as u16,
                            trim_flags,
                            has_umi,
                            r1: r1_m,
                            r2: r2_m,
                        });
                    }
                    PairedAlignOutcome::OffTargetDecoy => {
                        out.push(AlignedPairRef::OffTargetDecoy { trim_flags });
                    }
                    PairedAlignOutcome::Unmapped => {
                        if let Some(mscreen) = microbial_screen {
                            let acc = local_microbial
                                .get_or_insert_with(|| MicrobialAccum::new(num_taxa));
                            mscreen.screen_unmapped_fragment(s1, Some(s2), acc);
                        }
                        out.push(AlignedPairRef::Unmapped { trim_flags });
                    }
                }
            }
            (ci, out, local_microbial)
        })
        .collect();

    let mut aligned_wave: Vec<AlignedChunkParts> = (0..active_chunks.len())
        .map(|_| SmallVec::new())
        .collect();
    let mut wave_microbial = MicrobialAccum::new(num_taxa);
    for (ci, part, local_m) in sub_results {
        aligned_wave[ci].push(part);
        if let Some(m) = local_m {
            wave_microbial.merge_from(m);
        }
    }
    (aligned_wave, wave_microbial)
}

/// Stage A of target-sharded paired merge: runs strictly sequentially in FASTQ order on the
/// merge coordinator (dedup, UMI member grouping, global fragment/insert-size QC, microbial merge)
/// and routes compact 12-byte `ShardWorkItem` handles into `worker_lists[w][local_s]`.
#[allow(clippy::too_many_arguments)]
fn stage_a_dedup_and_route_wave(
    part: &ShardPartition,
    merge_workers: usize,
    aligned_wave: &[AlignedChunkParts],
    wave_microbial: MicrobialAccum,
    store_umis: bool,
    cfg: &ProfileConfig,
    scratch: &mut PairedMergeScratch,
    deduper: &mut StreamingDeduper,
    qc: &mut StreamQcStats,
    microbial_accum: &mut MicrobialAccum,
    worker_lists: &mut [Vec<Vec<ShardWorkItem>>],
) {
    microbial_accum.merge_from(wave_microbial);
    if store_umis {
        if scratch.umi_members_by_chunk.len() < aligned_wave.len() {
            scratch
                .umi_members_by_chunk
                .resize_with(aligned_wave.len(), FxHashMap::default);
        }
        for m in &mut scratch.umi_members_by_chunk[..aligned_wave.len()] {
            m.clear();
        }
    }

    for (ci, chunk_parts) in aligned_wave.iter().enumerate() {
        let chunk_len: usize = chunk_parts.iter().map(|p| p.len()).sum();
        scratch.best_in_chunk.clear();
        if cfg.dedup {
            let mask_words = chunk_len.div_ceil(64);
            scratch.skip_mask.clear();
            scratch.skip_mask.resize(mask_words, 0);
            for (ri, item) in chunk_parts.iter().flat_map(|p| p.iter()).enumerate() {
                if let AlignedPairRef::Concordant {
                    rec_idx,
                    dedup_key,
                    has_umi,
                    qual_sum,
                    ref r1,
                    ref r2,
                    ..
                } = *item
                {
                    match scratch.best_in_chunk.get_mut(&dedup_key) {
                        None => {
                            scratch.best_in_chunk.insert(
                                dedup_key,
                                (ri, qual_sum, rec_idx, r1.is_rc, r2.is_rc),
                            );
                        }
                        Some(cur) => {
                            if has_umi && store_umis {
                                let list = scratch.umi_members_by_chunk[ci]
                                    .entry(dedup_key)
                                    .or_insert_with(|| {
                                        let mut sv = SmallVec::new();
                                        sv.push((cur.2, cur.3, cur.4));
                                        sv
                                    });
                                if list.len() < 16 {
                                    list.push((rec_idx, r1.is_rc, r2.is_rc));
                                }
                            }
                            if qual_sum > cur.1 {
                                let prev_ri = cur.0;
                                scratch.skip_mask[prev_ri >> 6] |= 1u64 << (prev_ri & 63);
                                cur.0 = ri;
                                cur.1 = qual_sum;
                                cur.2 = rec_idx;
                                cur.3 = r1.is_rc;
                                cur.4 = r2.is_rc;
                            } else {
                                scratch.skip_mask[ri >> 6] |= 1u64 << (ri & 63);
                            }
                        }
                    }
                }
            }
        }

        let mut ri = 0usize;
        for (pi, part_vec) in chunk_parts.iter().enumerate() {
            for (ii, item) in part_vec.iter().enumerate() {
                qc.total_fragments += 1;
                qc.total_reads += 2;
                // Derive frag_id directly from the 1-based fragment ordinal so upstream
                // SingleMapped <-> Concordant changes never shift downstream fragment IDs.
                let frag_id = (qc.total_fragments as u32).max(1);
                match item {
                    AlignedPairRef::Concordant {
                        trim_flags,
                        dedup_key,
                        has_umi,
                        r1,
                        r2,
                        insert_size,
                        ..
                    } => {
                        if (*trim_flags & 1) != 0 {
                            qc.adapter_trimmed_fragments += 1;
                        }
                        if (*trim_flags & 2) != 0 {
                            qc.polyg_trimmed_fragments += 1;
                        }
                        qc.mapped_fragments += 1;
                        qc.concordant_pairs += 1;
                        if cfg.dedup {
                            if ((scratch.skip_mask[ri >> 6] >> (ri & 63)) & 1) != 0 {
                                deduper.record_skipped_duplicate(*has_umi);
                                ri += 1;
                                continue;
                            }
                            if !deduper.accept(*dedup_key, *has_umi) {
                                ri += 1;
                                continue;
                            }
                        }
                        let ins_bin = (*insert_size as usize).min(1200);
                        qc.insert_hist[ins_bin] += 1;

                        let s1 = part.shard_for_target(r1.target_id);
                        let s2 = part.shard_for_target(r2.target_id);
                        if s1 == s2 {
                            let w = s1 % merge_workers;
                            worker_lists[w][s1 / merge_workers].push(ShardWorkItem {
                                chunk_idx: ci as u16,
                                part_idx: pi as u16,
                                item_idx: ii as u16,
                                kind: 0,
                                frag_id,
                            });
                        } else {
                            let w1 = s1 % merge_workers;
                            worker_lists[w1][s1 / merge_workers].push(ShardWorkItem {
                                chunk_idx: ci as u16,
                                part_idx: pi as u16,
                                item_idx: ii as u16,
                                kind: 1,
                                frag_id,
                            });
                            let w2 = s2 % merge_workers;
                            worker_lists[w2][s2 / merge_workers].push(ShardWorkItem {
                                chunk_idx: ci as u16,
                                part_idx: pi as u16,
                                item_idx: ii as u16,
                                kind: 2,
                                frag_id,
                            });
                        }
                    }
                    AlignedPairRef::SingleMapped {
                        trim_flags,
                        has_umi,
                        r1,
                        r2,
                        ..
                    } => {
                        if (*trim_flags & 1) != 0 {
                            qc.adapter_trimmed_fragments += 1;
                        }
                        if (*trim_flags & 2) != 0 {
                            qc.polyg_trimmed_fragments += 1;
                        }
                        qc.mapped_fragments += 1;
                        let accepted_frag = if !cfg.dedup {
                            true
                        } else {
                            let frag_key = match (r1, r2) {
                                (Some((k1, _, _)), Some((k2, _, _))) => {
                                    k1.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ k2.rotate_left(17)
                                }
                                (Some((k1, _, _)), None) => *k1,
                                (None, Some((k2, _, _))) => *k2,
                                (None, None) => 0,
                            };
                            deduper.accept(frag_key, *has_umi)
                        };
                        if accepted_frag {
                            if let Some((_, _, a1)) = r1 {
                                let s1 = part.shard_for_target(a1.target_id);
                                let w1 = s1 % merge_workers;
                                worker_lists[w1][s1 / merge_workers].push(ShardWorkItem {
                                    chunk_idx: ci as u16,
                                    part_idx: pi as u16,
                                    item_idx: ii as u16,
                                    kind: 3,
                                    frag_id,
                                });
                            }
                            if let Some((_, _, a2)) = r2 {
                                let s2 = part.shard_for_target(a2.target_id);
                                let w2 = s2 % merge_workers;
                                let f2 = (frag_id ^ (1u32 << 31)).max(1);
                                worker_lists[w2][s2 / merge_workers].push(ShardWorkItem {
                                    chunk_idx: ci as u16,
                                    part_idx: pi as u16,
                                    item_idx: ii as u16,
                                    kind: 4,
                                    frag_id: f2,
                                });
                            }
                        }
                    }
                    AlignedPairRef::OffTargetDecoy { trim_flags } => {
                        if (*trim_flags & 1) != 0 {
                            qc.adapter_trimmed_fragments += 1;
                        }
                        if (*trim_flags & 2) != 0 {
                            qc.polyg_trimmed_fragments += 1;
                        }
                        qc.off_target_decoy_fragments += 1;
                    }
                    AlignedPairRef::Unmapped { trim_flags } => {
                        if (*trim_flags & 1) != 0 {
                            qc.adapter_trimmed_fragments += 1;
                        }
                        if (*trim_flags & 2) != 0 {
                            qc.polyg_trimmed_fragments += 1;
                        }
                        qc.unmapped_fragments += 1;
                    }
                }
                ri += 1;
            }
        }
    }
}

/// Stage B of target-sharded paired merge: executes all routed pileup, tracked-SNP, active-region,
/// and MSI updates for one disjoint target shard with zero locking and zero read cloning.
#[allow(clippy::too_many_arguments)]
fn process_shard_worklist(
    idx: &MmapIndex,
    msi_index: &MsiTargetIndex,
    tracked_bitmap: &TrackedSiteLookup,
    bg_tile_offsets: &[usize],
    active_chunks: &[PairedQualChunk],
    aligned_wave: &[AlignedChunkParts],
    umi_members_by_chunk: &[FxHashMap<u64, UmiMemberList>],
    list: &[ShardWorkItem],
    cfg: &ProfileConfig,
    shard: &mut TargetShardState<'_>,
    scratch: &mut ShardScratch,
) {
    for &wi in list {
        let ci = wi.chunk_idx as usize;
        let ch = &active_chunks[ci];
        let item = &aligned_wave[ci][wi.part_idx as usize][wi.item_idx as usize];
        let frag_id = wi.frag_id;
        match wi.kind {
            0 => {
                if let AlignedPairRef::Concordant {
                    rec_idx,
                    r1_len,
                    r2_len,
                    dedup_key,
                    has_umi,
                    r1,
                    r2,
                    is_f1r2,
                    ..
                } = item
                {
                    let idx_u = *rec_idx as usize;
                    let raw_s1 = ch.r1.seq(idx_u);
                    let raw_q1 = ch.r1.qual(idx_u);
                    let raw_s2 = ch.r2.seq(idx_u);
                    let raw_q2 = ch.r2.qual(idx_u);
                    let l1 = (*r1_len as usize).min(raw_s1.len());
                    let l2 = (*r2_len as usize).min(raw_s2.len());
                    let s1_slice = &raw_s1[..l1];
                    let q1_slice = &raw_q1[..l1];
                    let s2_slice = &raw_s2[..l2];
                    let q2_slice = &raw_q2[..l2];

                    // Lazy `orient_read`: skip sequence revcomp/normalization on low-MAPQ pairs or
                    // clean 0-mm/0-indel unclipped pairs when neither mate needs tracked SNPs,
                    // active-region supporting ref storage, or MSI measurement (100% bit-identical!).
                    let low_mapq_both = r1.mapq < cfg.min_mapq && r2.mapq < cfg.min_mapq;
                    let can_skip_seq_orient = low_mapq_both
                        || (!*has_umi
                            && r1.mismatches == 0
                            && r2.mismatches == 0
                            && r1.indels == 0
                            && r2.indels == 0
                            && r1.left_clip < 5
                            && r1.right_clip < 5
                            && r2.left_clip < 5
                            && r2.right_clip < 5
                            && !tracked_bitmap.target_has_any(r1.target_id)
                            && !tracked_bitmap.target_has_any(r2.target_id)
                            && msi_index.loci_for(r1.target_id).is_empty()
                            && msi_index.loci_for(r2.target_id).is_empty()
                            && !shard.active_collector.may_need_supporting_ref_read(
                                r1.target_id,
                                r1.local_start,
                                r1.ref_len,
                            )
                            && !shard.active_collector.may_need_supporting_ref_read(
                                r2.target_id,
                                r2.local_start,
                                r2.ref_len,
                            )
                            && (idx.targets()[r1.target_id as usize].flags
                                & TargetRecord::FLAG_HAS_AMBIG)
                                == 0
                            && (idx.targets()[r2.target_id as usize].flags
                                & TargetRecord::FLAG_HAS_AMBIG)
                                == 0
                            && memchr::memchr2(b'N', b'n', s1_slice).is_none()
                            && memchr::memchr2(b'N', b'n', s2_slice).is_none());

                    if can_skip_seq_orient {
                        let oq1: &[u8] = if r1.is_rc && !low_mapq_both {
                            scratch.oriented_r1_qual.clear();
                            scratch.oriented_r1_qual.extend(q1_slice.iter().rev().copied());
                            &scratch.oriented_r1_qual
                        } else {
                            q1_slice
                        };
                        let oq2: &[u8] = if r2.is_rc && !low_mapq_both {
                            scratch.oriented_r2_qual.clear();
                            scratch.oriented_r2_qual.extend(q2_slice.iter().rev().copied());
                            &scratch.oriented_r2_qual
                        } else {
                            q2_slice
                        };
                        accumulate_paired_into_pileup(
                            idx,
                            msi_index,
                            tracked_bitmap,
                            bg_tile_offsets,
                            frag_id,
                            r1,
                            s1_slice,
                            oq1,
                            r2,
                            s2_slice,
                            oq2,
                            *is_f1r2,
                            cfg,
                            &mut scratch.merge_ref_buf,
                            shard,
                        );
                    } else if !*has_umi {
                        let (os1, oq1) = orient_read_ref(
                            s1_slice,
                            q1_slice,
                            r1.is_rc,
                            &mut scratch.oriented_r1_seq,
                            &mut scratch.oriented_r1_qual,
                        );
                        let (os2, oq2) = orient_read_ref(
                            s2_slice,
                            q2_slice,
                            r2.is_rc,
                            &mut scratch.oriented_r2_seq,
                            &mut scratch.oriented_r2_qual,
                        );
                        accumulate_paired_into_pileup(
                            idx,
                            msi_index,
                            tracked_bitmap,
                            bg_tile_offsets,
                            frag_id,
                            r1,
                            os1,
                            oq1,
                            r2,
                            os2,
                            oq2,
                            *is_f1r2,
                            cfg,
                            &mut scratch.merge_ref_buf,
                            shard,
                        );
                    } else {
                        orient_read(
                            s1_slice,
                            q1_slice,
                            r1.is_rc,
                            &mut scratch.oriented_r1_seq,
                            &mut scratch.oriented_r1_qual,
                        );
                        orient_read(
                            s2_slice,
                            q2_slice,
                            r2.is_rc,
                            &mut scratch.oriented_r2_seq,
                            &mut scratch.oriented_r2_qual,
                        );
                        if let Some(members) =
                            umi_members_by_chunk.get(ci).and_then(|m| m.get(dedup_key))
                        {
                            apply_umi_base_consensus(
                                &ch.r1,
                                members,
                                true,
                                cfg.min_bq,
                                &scratch.oriented_r1_seq,
                                &mut scratch.oriented_r1_qual,
                                &mut scratch.tmp_umi_seq,
                                &mut scratch.tmp_umi_qual,
                            );
                            apply_umi_base_consensus(
                                &ch.r2,
                                members,
                                false,
                                cfg.min_bq,
                                &scratch.oriented_r2_seq,
                                &mut scratch.oriented_r2_qual,
                                &mut scratch.tmp_umi_seq,
                                &mut scratch.tmp_umi_qual,
                            );
                        }
                        accumulate_paired_into_pileup(
                            idx,
                            msi_index,
                            tracked_bitmap,
                            bg_tile_offsets,
                            frag_id,
                            r1,
                            &scratch.oriented_r1_seq,
                            &scratch.oriented_r1_qual,
                            r2,
                            &scratch.oriented_r2_seq,
                            &scratch.oriented_r2_qual,
                            *is_f1r2,
                            cfg,
                            &mut scratch.merge_ref_buf,
                            shard,
                        );
                    }
                }
            }
            1 | 2 => {
                if let AlignedPairRef::Concordant {
                    rec_idx,
                    r1_len,
                    r2_len,
                    dedup_key,
                    has_umi,
                    r1,
                    r2,
                    is_f1r2,
                    ..
                } = item
                {
                    let is_r1 = wi.kind == 1;
                    let (aln, rlen, qchunk) = if is_r1 {
                        (r1, *r1_len as usize, &ch.r1)
                    } else {
                        (r2, *r2_len as usize, &ch.r2)
                    };
                    let idx_u = *rec_idx as usize;
                    let raw_s = qchunk.seq(idx_u);
                    let raw_q = qchunk.qual(idx_u);
                    let l = rlen.min(raw_s.len());
                    let s_slice = &raw_s[..l];
                    let q_slice = &raw_q[..l];
                    if aln.mapq < cfg.min_mapq {
                        accumulate_single_into_pileup(
                            idx,
                            msi_index,
                            tracked_bitmap,
                            bg_tile_offsets,
                            frag_id,
                            aln,
                            s_slice,
                            q_slice,
                            *is_f1r2,
                            true,
                            cfg,
                            &mut scratch.merge_ref_buf,
                            shard,
                        );
                    } else if !*has_umi {
                        let (os, oq) = orient_read_ref(
                            s_slice,
                            q_slice,
                            aln.is_rc,
                            &mut scratch.oriented_r1_seq,
                            &mut scratch.oriented_r1_qual,
                        );
                        accumulate_single_into_pileup(
                            idx,
                            msi_index,
                            tracked_bitmap,
                            bg_tile_offsets,
                            frag_id,
                            aln,
                            os,
                            oq,
                            *is_f1r2,
                            true,
                            cfg,
                            &mut scratch.merge_ref_buf,
                            shard,
                        );
                    } else {
                        orient_read(
                            s_slice,
                            q_slice,
                            aln.is_rc,
                            &mut scratch.oriented_r1_seq,
                            &mut scratch.oriented_r1_qual,
                        );
                        if let Some(members) =
                            umi_members_by_chunk.get(ci).and_then(|m| m.get(dedup_key))
                        {
                            apply_umi_base_consensus(
                                qchunk,
                                members,
                                is_r1,
                                cfg.min_bq,
                                &scratch.oriented_r1_seq,
                                &mut scratch.oriented_r1_qual,
                                &mut scratch.tmp_umi_seq,
                                &mut scratch.tmp_umi_qual,
                            );
                        }
                        accumulate_single_into_pileup(
                            idx,
                            msi_index,
                            tracked_bitmap,
                            bg_tile_offsets,
                            frag_id,
                            aln,
                            &scratch.oriented_r1_seq,
                            &scratch.oriented_r1_qual,
                            *is_f1r2,
                            true,
                            cfg,
                            &mut scratch.merge_ref_buf,
                            shard,
                        );
                    }
                }
            }
            3 | 4 => {
                if let AlignedPairRef::SingleMapped {
                    rec_idx,
                    r1_len,
                    r2_len,
                    r1,
                    r2,
                    ..
                } = item
                {
                    let (aln_opt, rlen, qchunk) = if wi.kind == 3 {
                        (r1.as_ref().map(|x| &x.2), *r1_len as usize, &ch.r1)
                    } else {
                        (r2.as_ref().map(|x| &x.2), *r2_len as usize, &ch.r2)
                    };
                    if let Some(aln) = aln_opt {
                        let idx_u = *rec_idx as usize;
                        let raw_s = qchunk.seq(idx_u);
                        let raw_q = qchunk.qual(idx_u);
                        let l = rlen.min(raw_s.len());
                        let s_slice = &raw_s[..l];
                        let q_slice = &raw_q[..l];
                        if aln.mapq < cfg.min_mapq {
                            accumulate_single_into_pileup(
                                idx,
                                msi_index,
                                tracked_bitmap,
                                bg_tile_offsets,
                                frag_id,
                                aln,
                                s_slice,
                                q_slice,
                                false,
                                false,
                                cfg,
                                &mut scratch.merge_ref_buf,
                                shard,
                            );
                        } else {
                            let (os, oq) = orient_read_ref(
                                s_slice,
                                q_slice,
                                aln.is_rc,
                                &mut scratch.oriented_r1_seq,
                                &mut scratch.oriented_r1_qual,
                            );
                            accumulate_single_into_pileup(
                                idx,
                                msi_index,
                                tracked_bitmap,
                                bg_tile_offsets,
                                frag_id,
                                aln,
                                os,
                                oq,
                                false,
                                false,
                                cfg,
                                &mut scratch.merge_ref_buf,
                                shard,
                            );
                        }
                    }
                }
            }
            _ => {}
        }
    }
}

/// Pre-aligned paired-end outcome referencing slices in its parent `PairedQualChunk` (zero read clones!).
enum AlignedPairRef {
    Concordant {
        rec_idx: u32,
        r1_len: u16,
        r2_len: u16,
        trim_flags: u8,
        dedup_key: u64,
        has_umi: bool,
        qual_sum: u32,
        r1: ReadAlignment,
        r2: ReadAlignment,
        insert_size: u32,
        is_f1r2: bool,
    },
    SingleMapped {
        rec_idx: u32,
        r1_len: u16,
        r2_len: u16,
        trim_flags: u8,
        has_umi: bool,
        r1: Option<(u64, u32, ReadAlignment)>,
        r2: Option<(u64, u32, ReadAlignment)>,
    },
    OffTargetDecoy {
        trim_flags: u8,
    },
    Unmapped {
        trim_flags: u8,
    },
}

enum AlignedSingleRef {
    Mapped {
        rec_idx: u32,
        r1_len: u16,
        trim_flags: u8,
        dedup_key: u64,
        has_umi: bool,
        qual_sum: u32,
        aln: ReadAlignment,
    },
    OffTargetDecoy {
        trim_flags: u8,
    },
    Unmapped {
        trim_flags: u8,
    },
}

/// Run the memory-disciplined single-pass zero-BAM WES/panel DNA streaming profiler.
pub fn run_single_pass_profile(
    idx: &MmapIndex,
    ann: Option<&MmapAnn>,
    binding: Option<&SannBinding>,
    cfg: &ProfileConfig,
) -> Result<ProfileResult> {
    let total_padded = idx.header().total_padded_bp as usize;
    let num_targets = idx.targets().len();
    let msi_index = MsiTargetIndex::build(idx);
    let microbial_screen = MicrobialScreenIndex::for_run(ann, cfg.enable_builtin_qc);

    // Pre-populate tracked sites AND 1-bit tracked_site_bitmap (~12 MB on 100 Mb WES!)
    let mut tracked_sites: FxHashMap<u64, (u8, u8, TrackedSiteCounts)> = FxHashMap::default();
    let mut tracked_bitmap_bits = vec![0u8; total_padded.div_ceil(8)];
    let mut target_bitmap = vec![0u8; num_targets.div_ceil(8)];
    let mut builtin_fp_map: FxHashMap<u64, (usize, u8, u8)> = FxHashMap::default();
    let mut builtin_fp_counts: Vec<SiteCounts> = Vec::new();
    if let (Some(a), Some(b)) = (ann, binding) {
        for s in a.gnomad_snps() {
            if !s.is_common_baf() && (s.alleles_flags & GNOMAD_FLAG_COMMON_BAF) == 0 {
                continue;
            }
            if let Some(cid) = b.ann_to_sidx.get(s.chrom_id as usize).copied().flatten() {
                if let Some(tid) = idx.find_target_at(cid, s.pos) {
                    if let Some(d_idx) = idx.depth_index_at(cid, s.pos) {
                        tracked_bitmap_bits[d_idx >> 3] |= 1u8 << (d_idx & 7);
                        target_bitmap[tid as usize >> 3] |= 1u8 << (tid & 7);
                        tracked_sites.insert(
                            pack_genomic_key(cid, s.pos),
                            (s.ref_base(), s.alt_base(), TrackedSiteCounts::default()),
                        );
                    }
                }
            }
        }
        for fp in a.fp_snps() {
            if let Some(cid) = b.ann_to_sidx.get(fp.chrom_id as usize).copied().flatten() {
                if let Some(tid) = idx.find_target_at(cid, fp.pos) {
                    if let Some(d_idx) = idx.depth_index_at(cid, fp.pos) {
                        tracked_bitmap_bits[d_idx >> 3] |= 1u8 << (d_idx & 7);
                        target_bitmap[tid as usize >> 3] |= 1u8 << (tid & 7);
                        tracked_sites.insert(
                            pack_genomic_key(cid, fp.pos),
                            (fp.ref_base(), fp.alt_base(), TrackedSiteCounts::default()),
                        );
                    }
                }
            }
        }
    } else if ann.is_none() && cfg.enable_builtin_qc {
        // Default zero-setup built-in GRCh38 DepMap FP tracking (4,000 SNPs; 0 active on non-human/toy chroms).
        let panel = builtin_depmap_panel();
        builtin_fp_counts = vec![SiteCounts::default(); panel.num_fp_sites()];
        for (fi, fp) in panel.fp_snps().iter().enumerate() {
            let cname = panel.chrom_canonical_name(fp.chrom_id);
            let Some(cid) = idx.find_chrom_id(cname) else {
                continue;
            };
            if let Some(tid) = idx.find_target_at(cid, fp.pos) {
                if let Some(d_idx) = idx.depth_index_at(cid, fp.pos) {
                    tracked_bitmap_bits[d_idx >> 3] |= 1u8 << (d_idx & 7);
                    target_bitmap[tid as usize >> 3] |= 1u8 << (tid & 7);
                    builtin_fp_map.insert(
                        pack_genomic_key(cid, fp.pos),
                        (fi, fp.ref_base(), fp.alt_base()),
                    );
                }
            }
        }
    }
    let any_sites = !tracked_sites.is_empty() || !builtin_fp_map.is_empty();
    let tracked_bitmap = TrackedSiteLookup {
        bitmap: tracked_bitmap_bits,
        target_bitmap,
        builtin_fp_map,
        any_sites,
    };

    let mut bg_tile_offsets = Vec::with_capacity(num_targets);
    let mut total_bg_tiles = 0usize;
    for t in idx.targets() {
        bg_tile_offsets.push(total_bg_tiles);
        total_bg_tiles += (t.seq_len as usize).div_ceil(BG_TILE_BP).max(1);
    }

    let num_microbial_taxa = microbial_screen.as_ref().map_or(0, |m| m.num_taxa());
    let mut result = ProfileResult {
        target_depth: vec![0u16; total_padded],
        depth_overflow: FxHashMap::default(),
        alt_obs: FxHashMap::default(),
        bg_tiles: vec![BgTileCounts::default(); total_bg_tiles],
        bg_tile_offsets,
        target_read_counts: vec![0u64; num_targets],
        target_base_counts: vec![0u64; num_targets],
        assembled_variants: Vec::new(),
        active_haplotypes: Vec::new(),
        indel_hints: FxHashMap::default(),
        tracked_sites,
        builtin_fp_counts,
        msi_counts: vec![MsiLocusCounts::default(); idx.msi_loci().len()],
        microbial_accum: MicrobialAccum::new(num_microbial_taxa),
        qc: StreamQcStats {
            insert_hist: vec![0u64; 1201],
            ..StreamQcStats::default()
        },
    };

    let mut deduper = StreamingDeduper::new(cfg.dedup);
    let is_paired = cfg.r2.is_some() || cfg.interleaved;
    let store_umis = cfg.umi_mode != UmiMode::None;

    let mut t_io = std::time::Duration::ZERO;
    let mut t_align = std::time::Duration::ZERO;
    let mut t_merge = std::time::Duration::ZERO;
    let mut next_report_frags: u64 = 2_000_000;

    let builtin_fp_len = result.builtin_fp_counts.len();
    let mut owned_shards: Vec<TargetShardOwned> = Vec::new();

    if is_paired {
        let mut reader = if cfg.interleaved {
            PairedFastqReader::open_interleaved(&cfg.r1, cfg.umi_mode)?
        } else {
            PairedFastqReader::open_separate(&cfg.r1, cfg.r2.as_ref().unwrap(), cfg.umi_mode)?
        };
        let part = ShardPartition::build(idx);
        let tracked_initial = std::mem::take(&mut result.tracked_sites);
        let bg_offsets_ref = &result.bg_tile_offsets;
        let mut shards = build_target_shards(
            idx,
            &part,
            cfg,
            bg_offsets_ref,
            &mut result.target_depth,
            &mut result.bg_tiles,
            &mut result.target_read_counts,
            &mut result.target_base_counts,
            &mut result.msi_counts,
            tracked_initial,
            builtin_fp_len,
        );

        // 3-stage wave pipeline (when `-t >= 2`): dedicated reader thread prefetches/gunzips
        // wave N+1, Rayon aligns wave N in 512-pair work-stealing sub-chunks, and a dedicated
        // merge stage runs sequential Stage-A dedup/routing + target-sharded parallel Stage-B
        // pileup across `merge_workers` persistent shard threads (100% bit-identical across -t!).
        let wave_chunks = cfg.chunks_per_wave.clamp(4, 8);
        let chunk_size = cfg.chunk_size;
        let rayon_threads = rayon::current_num_threads().max(1);
        let use_merge_thread = rayon_threads >= 2;
        let merge_workers: usize = if !use_merge_thread || part.num_shards <= 1 || rayon_threads < 4 {
            1
        } else if rayon_threads < 8 {
            2
        } else if rayon_threads < 16 {
            4
        } else {
            8
        }
        .min(part.num_shards);
        let mut wave0_adapter_profile: Option<AdapterProfile> = None;

        let pipe_res: Result<()> = if use_merge_thread {
            struct MergeWaveMsg {
                chunk_pool: Vec<PairedQualChunk>,
                aligned_wave: Vec<AlignedChunkParts>,
                wave_microbial: MicrobialAccum,
                snap_io: std::time::Duration,
                snap_align: std::time::Duration,
            }
            let qc_ref = &mut result.qc;
            let microbial_ref = &mut result.microbial_accum;
            let deduper_ref = &mut deduper;
            let t_merge_ref = &mut t_merge;
            let next_report_ref = &mut next_report_frags;
            let owned_out_ref = &mut owned_shards;
            let msi_ref = &msi_index;
            let tracked_ref = &tracked_bitmap;

            std::thread::scope(|scope| {
                let (free_tx, free_rx) = std::sync::mpsc::sync_channel::<Vec<PairedQualChunk>>(4);
                let (ready_tx, ready_rx) =
                    std::sync::mpsc::sync_channel::<Result<(Vec<PairedQualChunk>, usize)>>(2);
                let (merge_tx, merge_rx) = std::sync::mpsc::sync_channel::<MergeWaveMsg>(2);
                for _ in 0..4 {
                    let pool: Vec<PairedQualChunk> = (0..wave_chunks)
                        .map(|_| PairedQualChunk::with_capacity(chunk_size, store_umis))
                        .collect();
                    let _ = free_tx.send(pool);
                }

                scope.spawn(move || {
                    let mut chunk_id = 0u64;
                    while let Ok(mut pool) = free_rx.recv() {
                        let mut filled = 0usize;
                        let mut err = None;
                        for ch in &mut pool {
                            match reader.fill_chunk_single_thread(ch, chunk_id, chunk_size) {
                                Ok(true) => {
                                    chunk_id += 1;
                                    filled += 1;
                                }
                                Ok(false) => break,
                                Err(e) => {
                                    err = Some(e.into());
                                    break;
                                }
                            }
                        }
                        if let Some(e) = err {
                            let _ = ready_tx.send(Err(e));
                            break;
                        }
                        if filled == 0 {
                            break;
                        }
                        if ready_tx.send(Ok((pool, filled))).is_err() {
                            break;
                        }
                    }
                });

                scope.spawn(move || {
                    let mut mscratch = PairedMergeScratch::new();
                    if merge_workers <= 1 {
                        let mut shard_scratch = ShardScratch::new();
                        let mut worker_lists: Vec<Vec<Vec<ShardWorkItem>>> = vec![
                            (0..part.num_shards)
                                .map(|_| Vec::with_capacity(4096))
                                .collect(),
                        ];
                        while let Ok(msg) = merge_rx.recv() {
                            let MergeWaveMsg {
                                chunk_pool,
                                aligned_wave,
                                wave_microbial,
                                snap_io,
                                snap_align,
                            } = msg;
                            let t2 = std::time::Instant::now();
                            stage_a_dedup_and_route_wave(
                                &part,
                                1,
                                &aligned_wave,
                                wave_microbial,
                                store_umis,
                                cfg,
                                &mut mscratch,
                                deduper_ref,
                                qc_ref,
                                microbial_ref,
                                &mut worker_lists,
                            );
                            for (shard, list) in shards.iter_mut().zip(worker_lists[0].iter_mut()) {
                                process_shard_worklist(
                                    idx,
                                    msi_ref,
                                    tracked_ref,
                                    bg_offsets_ref,
                                    &chunk_pool,
                                    &aligned_wave,
                                    &mscratch.umi_members_by_chunk,
                                    list,
                                    cfg,
                                    shard,
                                    &mut shard_scratch,
                                );
                                list.clear();
                            }
                            *t_merge_ref += t2.elapsed();
                            let _ = free_tx.send(chunk_pool);
                            if qc_ref.total_fragments >= *next_report_ref {
                                eprintln!(
                                    "[spurfowl stream] {}M frags | io={:.2}s align={:.2}s merge={:.2}s | mapped={:.1}% decoy={:.1}% unmapped={:.1}%",
                                    qc_ref.total_fragments / 1_000_000,
                                    snap_io.as_secs_f64(),
                                    snap_align.as_secs_f64(),
                                    t_merge_ref.as_secs_f64(),
                                    100.0 * qc_ref.mapped_fragments as f64 / qc_ref.total_fragments.max(1) as f64,
                                    100.0 * qc_ref.off_target_decoy_fragments as f64 / qc_ref.total_fragments.max(1) as f64,
                                    100.0 * qc_ref.unmapped_fragments as f64 / qc_ref.total_fragments.max(1) as f64,
                                );
                                *next_report_ref += 2_000_000;
                            }
                        }
                        *owned_out_ref = shards.into_iter().map(TargetShardState::into_owned).collect();
                    } else {
                        // Interleaved worker assignment (`w = s % merge_workers`) balances early
                        // and late chromosomes evenly across persistent shard workers.
                        let mut worker_shards: Vec<Vec<TargetShardState<'_>>> = (0..merge_workers)
                            .map(|_| Vec::new())
                            .collect();
                        for shard in shards {
                            let w = shard.shard_idx % merge_workers;
                            worker_shards[w].push(shard);
                        }
                        let mut worker_lists: Vec<Vec<Vec<ShardWorkItem>>> = worker_shards
                            .iter()
                            .map(|ws| {
                                ws.iter()
                                    .map(|_| Vec::with_capacity(4096))
                                    .collect()
                            })
                            .collect();
                        let mut ws_iter = worker_shards.into_iter();
                        let mut worker0_shards = ws_iter.next().unwrap_or_default();
                        let mut worker0_scratch = ShardScratch::new();

                        let mut finished_shards: Vec<(usize, TargetShardOwned)> =
                            Vec::with_capacity(part.num_shards);

                        std::thread::scope(|mscope| {
                            type HelperWork = (Arc<WavePayload>, Vec<Vec<ShardWorkItem>>);
                            let mut helper_txs = Vec::with_capacity(merge_workers - 1);
                            let mut helper_acks = Vec::with_capacity(merge_workers - 1);
                            let mut helper_handles = Vec::with_capacity(merge_workers - 1);

                            for mut my_shards in ws_iter {
                                let (wtx, wrx) = std::sync::mpsc::sync_channel::<HelperWork>(1);
                                let (atx, arx) =
                                    std::sync::mpsc::sync_channel::<Vec<Vec<ShardWorkItem>>>(1);
                                helper_txs.push(wtx);
                                helper_acks.push(arx);
                                helper_handles.push(mscope.spawn(move || {
                                    let mut local_scratch = ShardScratch::new();
                                    while let Ok((wave, mut lists)) = wrx.recv() {
                                        for (shard, list) in my_shards.iter_mut().zip(lists.iter())
                                        {
                                            process_shard_worklist(
                                                idx,
                                                msi_ref,
                                                tracked_ref,
                                                bg_offsets_ref,
                                                &wave.chunk_pool,
                                                &wave.aligned_wave,
                                                &wave.umi_members_by_chunk,
                                                list,
                                                cfg,
                                                shard,
                                                &mut local_scratch,
                                            );
                                        }
                                        // Release our Arc ref BEFORE signaling completion so the
                                        // coordinator's `Arc::into_inner` always succeeds cleanly.
                                        drop(wave);
                                        for list in &mut lists {
                                            list.clear();
                                        }
                                        if atx.send(lists).is_err() {
                                            break;
                                        }
                                    }
                                    my_shards
                                        .into_iter()
                                        .map(|s| (s.shard_idx, s.into_owned()))
                                        .collect::<Vec<_>>()
                                }));
                            }

                            while let Ok(msg) = merge_rx.recv() {
                                let MergeWaveMsg {
                                    chunk_pool,
                                    aligned_wave,
                                    wave_microbial,
                                    snap_io,
                                    snap_align,
                                } = msg;
                                let t2 = std::time::Instant::now();
                                stage_a_dedup_and_route_wave(
                                    &part,
                                    merge_workers,
                                    &aligned_wave,
                                    wave_microbial,
                                    store_umis,
                                    cfg,
                                    &mut mscratch,
                                    deduper_ref,
                                    qc_ref,
                                    microbial_ref,
                                    &mut worker_lists,
                                );

                                let umi_moved = std::mem::take(&mut mscratch.umi_members_by_chunk);
                                let wave = Arc::new(WavePayload {
                                    chunk_pool,
                                    aligned_wave,
                                    umi_members_by_chunk: umi_moved,
                                });
                                for (hi, wtx) in helper_txs.iter().enumerate() {
                                    let lists = std::mem::take(&mut worker_lists[hi + 1]);
                                    if wtx.send((Arc::clone(&wave), lists)).is_err() {
                                        break;
                                    }
                                }
                                for (shard, list) in
                                    worker0_shards.iter_mut().zip(worker_lists[0].iter_mut())
                                {
                                    process_shard_worklist(
                                        idx,
                                        msi_ref,
                                        tracked_ref,
                                        bg_offsets_ref,
                                        &wave.chunk_pool,
                                        &wave.aligned_wave,
                                        &wave.umi_members_by_chunk,
                                        list,
                                        cfg,
                                        shard,
                                        &mut worker0_scratch,
                                    );
                                    list.clear();
                                }
                                for (hi, arx) in helper_acks.iter().enumerate() {
                                    if let Ok(recycled) = arx.recv() {
                                        worker_lists[hi + 1] = recycled;
                                    }
                                }
                                if let Some(payload) = Arc::into_inner(wave) {
                                    mscratch.umi_members_by_chunk = payload.umi_members_by_chunk;
                                    let _ = free_tx.send(payload.chunk_pool);
                                }
                                *t_merge_ref += t2.elapsed();
                                if qc_ref.total_fragments >= *next_report_ref {
                                    eprintln!(
                                        "[spurfowl stream] {}M frags | io={:.2}s align={:.2}s merge={:.2}s | mapped={:.1}% decoy={:.1}% unmapped={:.1}%",
                                        qc_ref.total_fragments / 1_000_000,
                                        snap_io.as_secs_f64(),
                                        snap_align.as_secs_f64(),
                                        t_merge_ref.as_secs_f64(),
                                        100.0 * qc_ref.mapped_fragments as f64 / qc_ref.total_fragments.max(1) as f64,
                                        100.0 * qc_ref.off_target_decoy_fragments as f64 / qc_ref.total_fragments.max(1) as f64,
                                        100.0 * qc_ref.unmapped_fragments as f64 / qc_ref.total_fragments.max(1) as f64,
                                    );
                                    *next_report_ref += 2_000_000;
                                }
                            }

                            // Shut down helpers cleanly and reclaim all shard accumulators.
                            drop(helper_txs);
                            for s in worker0_shards {
                                finished_shards.push((s.shard_idx, s.into_owned()));
                            }
                            for h in helper_handles {
                                if let Ok(v) = h.join() {
                                    finished_shards.extend(v);
                                }
                            }
                        });

                        finished_shards.sort_unstable_by_key(|(sidx, _)| *sidx);
                        *owned_out_ref = finished_shards.into_iter().map(|(_, o)| o).collect();
                    }
                    drop(free_tx);
                });

                loop {
                    let t0 = std::time::Instant::now();
                    let wave_msg = ready_rx.recv();
                    t_io += t0.elapsed();
                    let (chunk_pool, filled) = match wave_msg {
                        Ok(Ok(v)) => v,
                        Ok(Err(e)) => {
                            drop(merge_tx);
                            return Err(e);
                        }
                        Err(_) => break,
                    };

                    let adapter_profile = wave0_adapter_profile.get_or_insert_with(|| {
                        if cfg.adapter_trim {
                            let prof = probe_adapter_profile_paired(&chunk_pool[..filled]);
                            if prof.probed_fragments >= 10_000 {
                                eprintln!(
                                    "[spurfowl adapter] Wave-0 ({} pairs): dovetail={:.1}% adapter={:.1}% polyG={:.1}% active_kits={} custom_r1={} custom_r2={}",
                                    prof.probed_fragments,
                                    100.0 * prof.dovetail_fragments as f64 / prof.probed_fragments.max(1) as f64,
                                    prof.adapter_pct,
                                    prof.polyg_pct,
                                    prof.active_known_adapters.len(),
                                    prof.detected_r1_adapter.as_deref().map(|s| String::from_utf8_lossy(s).into_owned()).unwrap_or_else(|| ".".into()),
                                    prof.detected_r2_adapter.as_deref().map(|s| String::from_utf8_lossy(s).into_owned()).unwrap_or_else(|| ".".into()),
                                );
                            }
                            prof
                        } else {
                            AdapterProfile::default()
                        }
                    });

                    let t1 = std::time::Instant::now();
                    let (aligned_wave, wave_microbial) = align_paired_wave(
                        idx,
                        &chunk_pool[..filled],
                        adapter_profile,
                        microbial_screen.as_ref(),
                        cfg,
                    );
                    t_align += t1.elapsed();
                    if merge_tx
                        .send(MergeWaveMsg {
                            chunk_pool,
                            aligned_wave,
                            wave_microbial,
                            snap_io: t_io,
                            snap_align: t_align,
                        })
                        .is_err()
                    {
                        break;
                    }
                }
                drop(merge_tx);
                Ok(())
            })
        } else {
            let mut mscratch = PairedMergeScratch::new();
            let mut shard_scratch = ShardScratch::new();
            let mut worker_lists: Vec<Vec<Vec<ShardWorkItem>>> = vec![
                (0..part.num_shards)
                    .map(|_| Vec::with_capacity(4096))
                    .collect(),
            ];
            let res: Result<()> = std::thread::scope(|scope| {
                let (free_tx, free_rx) = std::sync::mpsc::sync_channel::<Vec<PairedQualChunk>>(2);
                let (ready_tx, ready_rx) =
                    std::sync::mpsc::sync_channel::<Result<(Vec<PairedQualChunk>, usize)>>(2);
                for _ in 0..2 {
                    let pool: Vec<PairedQualChunk> = (0..wave_chunks)
                        .map(|_| PairedQualChunk::with_capacity(chunk_size, store_umis))
                        .collect();
                    let _ = free_tx.send(pool);
                }

                scope.spawn(move || {
                    let mut chunk_id = 0u64;
                    while let Ok(mut pool) = free_rx.recv() {
                        let mut filled = 0usize;
                        let mut err = None;
                        for ch in &mut pool {
                            match reader.fill_chunk_single_thread(ch, chunk_id, chunk_size) {
                                Ok(true) => {
                                    chunk_id += 1;
                                    filled += 1;
                                }
                                Ok(false) => break,
                                Err(e) => {
                                    err = Some(e.into());
                                    break;
                                }
                            }
                        }
                        if let Some(e) = err {
                            let _ = ready_tx.send(Err(e));
                            break;
                        }
                        if filled == 0 {
                            break;
                        }
                        if ready_tx.send(Ok((pool, filled))).is_err() {
                            break;
                        }
                    }
                });

                loop {
                    let t0 = std::time::Instant::now();
                    let wave_msg = ready_rx.recv();
                    t_io += t0.elapsed();
                    let (chunk_pool, filled) = match wave_msg {
                        Ok(Ok(v)) => v,
                        Ok(Err(e)) => return Err(e),
                        Err(_) => break,
                    };

                    let adapter_profile = wave0_adapter_profile.get_or_insert_with(|| {
                        if cfg.adapter_trim {
                            let prof = probe_adapter_profile_paired(&chunk_pool[..filled]);
                            if prof.probed_fragments >= 10_000 {
                                eprintln!(
                                    "[spurfowl adapter] Wave-0 ({} pairs): dovetail={:.1}% adapter={:.1}% polyG={:.1}% active_kits={} custom_r1={} custom_r2={}",
                                    prof.probed_fragments,
                                    100.0 * prof.dovetail_fragments as f64 / prof.probed_fragments.max(1) as f64,
                                    prof.adapter_pct,
                                    prof.polyg_pct,
                                    prof.active_known_adapters.len(),
                                    prof.detected_r1_adapter.as_deref().map(|s| String::from_utf8_lossy(s).into_owned()).unwrap_or_else(|| ".".into()),
                                    prof.detected_r2_adapter.as_deref().map(|s| String::from_utf8_lossy(s).into_owned()).unwrap_or_else(|| ".".into()),
                                );
                            }
                            prof
                        } else {
                            AdapterProfile::default()
                        }
                    });

                    let t1 = std::time::Instant::now();
                    let (aligned_wave, wave_microbial) = align_paired_wave(
                        idx,
                        &chunk_pool[..filled],
                        adapter_profile,
                        microbial_screen.as_ref(),
                        cfg,
                    );
                    t_align += t1.elapsed();
                    let t2 = std::time::Instant::now();
                    stage_a_dedup_and_route_wave(
                        &part,
                        1,
                        &aligned_wave,
                        wave_microbial,
                        store_umis,
                        cfg,
                        &mut mscratch,
                        &mut deduper,
                        &mut result.qc,
                        &mut result.microbial_accum,
                        &mut worker_lists,
                    );
                    for (shard, list) in shards.iter_mut().zip(worker_lists[0].iter_mut()) {
                        process_shard_worklist(
                            idx,
                            &msi_index,
                            &tracked_bitmap,
                            bg_offsets_ref,
                            &chunk_pool,
                            &aligned_wave,
                            &mscratch.umi_members_by_chunk,
                            list,
                            cfg,
                            shard,
                            &mut shard_scratch,
                        );
                        list.clear();
                    }
                    t_merge += t2.elapsed();
                    let _ = free_tx.send(chunk_pool);
                    if result.qc.total_fragments >= next_report_frags {
                        eprintln!(
                            "[spurfowl stream] {}M frags | io={:.2}s align={:.2}s merge={:.2}s | mapped={:.1}% decoy={:.1}% unmapped={:.1}%",
                            result.qc.total_fragments / 1_000_000,
                            t_io.as_secs_f64(),
                            t_align.as_secs_f64(),
                            t_merge.as_secs_f64(),
                            100.0 * result.qc.mapped_fragments as f64 / result.qc.total_fragments.max(1) as f64,
                            100.0 * result.qc.off_target_decoy_fragments as f64 / result.qc.total_fragments.max(1) as f64,
                            100.0 * result.qc.unmapped_fragments as f64 / result.qc.total_fragments.max(1) as f64,
                        );
                        next_report_frags += 2_000_000;
                    }
                }
                drop(free_tx);
                Ok(())
            });
            owned_shards = shards.into_iter().map(TargetShardState::into_owned).collect();
            res
        };
        pipe_res?;
    } else {
        let mut reader = FastqReader::open(&cfg.r1, cfg.umi_mode)?;
        let part = ShardPartition::single(num_targets);
        let tracked_initial = std::mem::take(&mut result.tracked_sites);
        let bg_offsets_ref = &result.bg_tile_offsets;
        let mut shards = build_target_shards(
            idx,
            &part,
            cfg,
            bg_offsets_ref,
            &mut result.target_depth,
            &mut result.bg_tiles,
            &mut result.target_read_counts,
            &mut result.target_base_counts,
            &mut result.msi_counts,
            tracked_initial,
            builtin_fp_len,
        );
        let mut chunk_pool: Vec<QualFastqChunk> = (0..cfg.chunks_per_wave.max(1))
            .map(|_| QualFastqChunk::with_capacity(cfg.chunk_size, store_umis))
            .collect();
        let mut wave0_se_profile: Option<AdapterProfile> = None;
        let mut best_in_chunk: FxHashMap<u64, (usize, u32, u32, bool)> = FxHashMap::default();
        let mut skip_mask_se: Vec<u64> = Vec::with_capacity(64);
        let mut umi_members_se: FxHashMap<u64, UmiMemberList> = FxHashMap::default();
        let mut oriented_r1_seq = Vec::with_capacity(256);
        let mut oriented_r1_qual = Vec::with_capacity(256);
        let mut tmp_umi_seq = Vec::with_capacity(256);
        let mut tmp_umi_qual = Vec::with_capacity(256);
        let mut merge_ref_buf = Vec::with_capacity(512);

        loop {
            let t0 = std::time::Instant::now();
            let mut filled = 0usize;
            for ch in &mut chunk_pool {
                if reader.fill_chunk(ch, cfg.chunk_size)? {
                    filled += 1;
                } else {
                    break;
                }
            }
            t_io += t0.elapsed();
            if filled == 0 {
                break;
            }

            let active_chunks = &chunk_pool[..filled];
            let se_profile = wave0_se_profile.get_or_insert_with(|| {
                if cfg.adapter_trim {
                    probe_adapter_profile_single(active_chunks)
                } else {
                    AdapterProfile::default()
                }
            });
            let t1 = std::time::Instant::now();
            let num_taxa_se = microbial_screen.as_ref().map_or(0, |m| m.num_taxa());
            let mscreen_se = microbial_screen.as_ref();
            let aligned_wave: Vec<(Vec<AlignedSingleRef>, Option<MicrobialAccum>)> = active_chunks
                .par_iter()
                .map_init(AlignScratch::new, |scratch, ch| {
                    let n = ch.len();
                    let mut out = Vec::with_capacity(n);
                    let mut local_microbial: Option<MicrobialAccum> = None;
                    for i in 0..n {
                        let raw_seq = ch.seq(i);
                        let raw_qual = ch.qual(i);
                        let (r1_len, trim_flags) = if cfg.adapter_trim {
                            let (len, adp, pg) = compute_single_trim(raw_seq, se_profile);
                            (len, u8::from(adp) | (u8::from(pg) << 1))
                        } else {
                            (raw_seq.len(), 0u8)
                        };
                        let seq = &raw_seq[..r1_len];
                        let qual = &raw_qual[..r1_len];
                        let umi = ch.umi(i);
                        let has_umi = umi != 0;
                        match align_single_read(idx, seq, &cfg.align, scratch) {
                            SingleAlignOutcome::Mapped(aln) => {
                                let k = single_fragment_key(
                                    aln.chrom_id,
                                    aln.unclipped_5p(),
                                    aln.is_rc,
                                    umi,
                                );
                                out.push(AlignedSingleRef::Mapped {
                                    rec_idx: i as u32,
                                    r1_len: r1_len.min(u16::MAX as usize) as u16,
                                    trim_flags,
                                    dedup_key: k,
                                    has_umi,
                                    qual_sum: sum_base_qual(qual),
                                    aln,
                                });
                            }
                            SingleAlignOutcome::OffTargetDecoy { .. } => {
                                out.push(AlignedSingleRef::OffTargetDecoy { trim_flags });
                            }
                            SingleAlignOutcome::Unmapped => {
                                if let Some(mscreen) = mscreen_se {
                                    let acc = local_microbial
                                        .get_or_insert_with(|| MicrobialAccum::new(num_taxa_se));
                                    mscreen.screen_unmapped_fragment(seq, None, acc);
                                }
                                out.push(AlignedSingleRef::Unmapped { trim_flags });
                            }
                        }
                    }
                    (out, local_microbial)
                })
                .collect();
            t_align += t1.elapsed();
            let t2 = std::time::Instant::now();
            for (ci, (chunk_vec, local_m)) in aligned_wave.into_iter().enumerate() {
                if let Some(m) = local_m {
                    result.microbial_accum.merge_from(m);
                }
                best_in_chunk.clear();
                if store_umis {
                    umi_members_se.clear();
                }
                if cfg.dedup {
                    let mask_words = chunk_vec.len().div_ceil(64);
                    skip_mask_se.clear();
                    skip_mask_se.resize(mask_words, 0);
                    for (ri, item) in chunk_vec.iter().enumerate() {
                        if let AlignedSingleRef::Mapped {
                            rec_idx,
                            dedup_key,
                            has_umi,
                            qual_sum,
                            ref aln,
                            ..
                        } = *item
                        {
                            match best_in_chunk.get_mut(&dedup_key) {
                                None => {
                                    best_in_chunk.insert(dedup_key, (ri, qual_sum, rec_idx, aln.is_rc));
                                }
                                Some(cur) => {
                                    if has_umi {
                                        let list = umi_members_se.entry(dedup_key).or_insert_with(|| {
                                            let mut sv = SmallVec::new();
                                            sv.push((cur.2, cur.3, false));
                                            sv
                                        });
                                        if list.len() < 16 {
                                            list.push((rec_idx, aln.is_rc, false));
                                        }
                                    }
                                    if qual_sum > cur.1 {
                                        let prev_ri = cur.0;
                                        skip_mask_se[prev_ri >> 6] |= 1u64 << (prev_ri & 63);
                                        *cur = (ri, qual_sum, rec_idx, aln.is_rc);
                                    } else {
                                        skip_mask_se[ri >> 6] |= 1u64 << (ri & 63);
                                    }
                                }
                            }
                        }
                    }
                }
                let ch = &active_chunks[ci];
                for (ri, item) in chunk_vec.into_iter().enumerate() {
                    result.qc.total_fragments += 1;
                    result.qc.total_reads += 1;
                    let frag_id = (result.qc.total_fragments as u32).max(1);
                    match item {
                        AlignedSingleRef::Mapped {
                            rec_idx,
                            r1_len,
                            trim_flags,
                            dedup_key,
                            has_umi,
                            aln,
                            ..
                        } => {
                            if (trim_flags & 1) != 0 {
                                result.qc.adapter_trimmed_fragments += 1;
                            }
                            if (trim_flags & 2) != 0 {
                                result.qc.polyg_trimmed_fragments += 1;
                            }
                            result.qc.mapped_fragments += 1;
                            if cfg.dedup {
                                if ((skip_mask_se[ri >> 6] >> (ri & 63)) & 1) != 0 {
                                    deduper.record_skipped_duplicate(has_umi);
                                    continue;
                                }
                                if !deduper.accept(dedup_key, has_umi) {
                                    continue;
                                }
                            }
                            let idx_u = rec_idx as usize;
                            let l1 = (r1_len as usize).min(ch.seq(idx_u).len());
                            orient_read(
                                &ch.seq(idx_u)[..l1],
                                &ch.qual(idx_u)[..l1],
                                aln.is_rc,
                                &mut oriented_r1_seq,
                                &mut oriented_r1_qual,
                            );
                            if has_umi {
                                if let Some(members) = umi_members_se.get(&dedup_key) {
                                    apply_umi_base_consensus(
                                        ch,
                                        members,
                                        true,
                                        cfg.min_bq,
                                        &oriented_r1_seq,
                                        &mut oriented_r1_qual,
                                        &mut tmp_umi_seq,
                                        &mut tmp_umi_qual,
                                    );
                                }
                            }
                            accumulate_single_into_pileup(
                                idx,
                                &msi_index,
                                &tracked_bitmap,
                                bg_offsets_ref,
                                frag_id,
                                &aln,
                                &oriented_r1_seq,
                                &oriented_r1_qual,
                                false,
                                false,
                                cfg,
                                &mut merge_ref_buf,
                                &mut shards[0],
                            );
                        }
                        AlignedSingleRef::OffTargetDecoy { trim_flags } => {
                            if (trim_flags & 1) != 0 {
                                result.qc.adapter_trimmed_fragments += 1;
                            }
                            if (trim_flags & 2) != 0 {
                                result.qc.polyg_trimmed_fragments += 1;
                            }
                            result.qc.off_target_decoy_fragments += 1;
                        }
                        AlignedSingleRef::Unmapped { trim_flags } => {
                            if (trim_flags & 1) != 0 {
                                result.qc.adapter_trimmed_fragments += 1;
                            }
                            if (trim_flags & 2) != 0 {
                                result.qc.polyg_trimmed_fragments += 1;
                            }
                            result.qc.unmapped_fragments += 1;
                        }
                    }
                }
            }
            t_merge += t2.elapsed();
        }
        owned_shards = shards.into_iter().map(TargetShardState::into_owned).collect();
    }

    // Strict phase-lifetime drop: release sharded dedup table & bitmap before merging shards!
    result.qc.duplicate_fragments = deduper.duplicate_fragments;
    result.qc.umi_tagged_fragments = deduper.umi_tagged_fragments;
    drop(deduper);
    drop(tracked_bitmap);

    let mut shard_collectors = Vec::with_capacity(owned_shards.len());
    for s in owned_shards {
        result.depth_overflow.extend(s.depth_overflow);
        result.tracked_sites.extend(s.tracked_sites);
        for (dst, src) in result
            .builtin_fp_counts
            .iter_mut()
            .zip(s.builtin_fp_counts)
        {
            dst.ref_fwd = dst.ref_fwd.saturating_add(src.ref_fwd);
            dst.ref_rev = dst.ref_rev.saturating_add(src.ref_rev);
            dst.alt_fwd = dst.alt_fwd.saturating_add(src.alt_fwd);
            dst.alt_rev = dst.alt_rev.saturating_add(src.alt_rev);
        }
        s.alt_store.merge_into_alt_map(
            &mut result.alt_obs,
            cfg.keep_singletons,
            cfg.retain_singleton_keys.as_ref(),
        );
        result.qc.on_core_target_reads += s.on_core_target_reads;
        result.qc.on_padded_only_reads += s.on_padded_only_reads;
        result.qc.low_mapq_reads += s.low_mapq_reads;
        shard_collectors.push(s.active_collector);
    }
    let active_collector = ActiveRegionCollector::merge_disjoint_shards(shard_collectors);
    result.qc.arena_evicted_tiles = active_collector.arena_evicted_tiles;
    result.qc.arena_dropped_reads = active_collector.arena_dropped_reads;
    if active_collector.arena_dropped_reads > 0 {
        eprintln!(
            "[spurfowl profile] WARNING: active-region arena ({} MiB) dropped {} event/forced read(s) after {} cold-tile evictions; consider increasing --max-arena-mb for deep sequencing.",
            cfg.max_arena_bytes / (1024 * 1024),
            active_collector.arena_dropped_reads,
            active_collector.arena_evicted_tiles,
        );
    }

    // Run local active-region assembly + Pair-HMM, extract compact indel hints, drop all arenas!
    let t_ar = std::time::Instant::now();
    let (assembled_variants, indel_hints, active_haplotypes) =
        assemble_all_active_regions_with_probes(
            idx,
            active_collector,
            cfg.min_active_reads,
            cfg.collect_active_haplotypes,
            &cfg.forced_haplotypes,
        );
    let ar_secs = t_ar.elapsed().as_secs_f64();
    if result.qc.total_fragments >= 100_000 {
        eprintln!(
            "[spurfowl profile phases] frags={} | io={:.2}s align={:.2}s merge={:.2}s active_region={:.2}s (assembled={})",
            result.qc.total_fragments,
            t_io.as_secs_f64(),
            t_align.as_secs_f64(),
            t_merge.as_secs_f64(),
            ar_secs,
            assembled_variants.len(),
        );
    }
    result.assembled_variants = assembled_variants;
    result.active_haplotypes = active_haplotypes;
    result.indel_hints = indel_hints;

    Ok(result)
}

/// Per-base verified UMI family consensus:
/// - Boosts Phred by `+6` (capped at Q42) ONLY on bases already `>= min_bq` with strict majority
///   corroboration (`agree >= 2 && agree > disagree`).
/// - Downgrades discordant bases (`disagree >= agree`, e.g., 1-vs-1 sequencing error in a 2-read
///   UMI family) to `Q2` so single-read PCR/sequencing errors are suppressed!
#[allow(clippy::too_many_arguments)]
fn apply_umi_base_consensus(
    chunk: &QualFastqChunk,
    members: &[(u32, bool, bool)],
    use_r1_flag: bool,
    min_bq: u8,
    rep_seq: &[u8],
    rep_qual: &mut [u8],
    tmp_seq: &mut Vec<u8>,
    tmp_qual: &mut Vec<u8>,
) {
    let n = rep_seq.len();
    if n == 0 || members.len() < 2 {
        return;
    }
    let mut agree = vec![0u16; n];
    let mut disagree = vec![0u16; n];
    for &(rec_idx, is_rc1, is_rc2) in members {
        let is_rc = if use_r1_flag { is_rc1 } else { is_rc2 };
        let raw_seq = chunk.seq(rec_idx as usize);
        let raw_qual = chunk.qual(rec_idx as usize);
        // Handle 3'-adapter/poly-G-trimmed UMI families: slice member to representative's trimmed length `n`!
        if raw_seq.len() < n {
            continue;
        }
        orient_read(&raw_seq[..n], &raw_qual[..n], is_rc, tmp_seq, tmp_qual);
        for k in 0..n {
            let b = tmp_seq[k];
            if b == b'N' {
                continue;
            }
            if b == rep_seq[k] {
                agree[k] += 1;
            } else {
                disagree[k] += 1;
            }
        }
    }
    for k in 0..n {
        let phred = rep_qual[k].saturating_sub(33);
        if disagree[k] >= agree[k] && disagree[k] > 0 {
            rep_qual[k] = 33 + 2; // Suppress discordant UMI sequencing error below min_bq!
        } else if phred >= min_bq && agree[k] >= 2 && agree[k] > disagree[k] {
            rep_qual[k] = rep_qual[k].saturating_add(6).min(33 + 42);
        }
    }
}

#[inline]
fn orient_read_ref<'a>(
    raw_seq: &'a [u8],
    raw_qual: &'a [u8],
    is_rc: bool,
    out_seq: &'a mut Vec<u8>,
    out_qual: &'a mut Vec<u8>,
) -> (&'a [u8], &'a [u8]) {
    if !is_rc {
        if is_clean_upper_acgt(raw_seq) {
            return (raw_seq, raw_qual);
        }
        out_seq.clear();
        append_normalized(raw_seq, out_seq);
        (out_seq.as_slice(), raw_qual)
    } else {
        if is_clean_upper_acgt(raw_seq) {
            out_seq.resize(raw_seq.len(), 0);
            revcomp_clean_upper_acgt_into(raw_seq, out_seq.as_mut_slice());
        } else {
            out_seq.clear();
            append_revcomp_normalized(raw_seq, out_seq);
        }
        out_qual.clear();
        out_qual.extend(raw_qual.iter().rev().copied());
        (out_seq.as_slice(), out_qual.as_slice())
    }
}

fn orient_read(
    raw_seq: &[u8],
    raw_qual: &[u8],
    is_rc: bool,
    out_seq: &mut Vec<u8>,
    out_qual: &mut Vec<u8>,
) {
    out_seq.clear();
    out_qual.clear();
    if !is_rc {
        if is_clean_upper_acgt(raw_seq) {
            out_seq.extend_from_slice(raw_seq);
        } else {
            append_normalized(raw_seq, out_seq);
        }
        out_qual.extend_from_slice(raw_qual);
    } else {
        if is_clean_upper_acgt(raw_seq) {
            out_seq.resize(raw_seq.len(), 0);
            revcomp_clean_upper_acgt_into(raw_seq, out_seq.as_mut_slice());
        } else {
            append_revcomp_normalized(raw_seq, out_seq);
        }
        out_qual.extend(raw_qual.iter().rev().copied());
    }
}

type AlignedBaseEntry = (u32, u32, u8, u8, u16);

fn extract_aligned_bases(
    aln: &ReadAlignment,
    seq: &[u8],
    qual: &[u8],
    out: &mut SmallVec<[AlignedBaseEntry; 256]>,
) {
    out.clear();
    let mut r_local = aln.local_start;
    let mut q_pos = 0usize;
    let q_len = seq.len();
    for &op in &aln.cigar {
        match op {
            CigarOp::SoftClip(n) => q_pos += n as usize,
            CigarOp::Ins(n) => q_pos += n as usize,
            CigarOp::Del(n) => r_local += n as u32,
            CigarOp::Match(n) => {
                let nu = n as usize;
                for k in 0..nu {
                    let qi = q_pos + k;
                    if qi >= q_len {
                        break;
                    }
                    let dist_end = qi.min(q_len - 1 - qi) as u16;
                    let phred = qual[qi].saturating_sub(33);
                    out.push((
                        aln.genomic_start + (r_local - aln.local_start),
                        r_local,
                        seq[qi],
                        phred,
                        dist_end,
                    ));
                    r_local += 1;
                }
                q_pos += nu;
            }
        }
    }
}

/// Increment per-target 50-bp background tile counters across EVERY tile overlapped by `[local_s, local_e)`.
#[inline]
#[allow(clippy::too_many_arguments)]
fn record_bg_tiles_span(
    bg_tiles: &mut [BgTileCounts],
    bg_tile_offsets: &[usize],
    bg_tile_base: usize,
    target_id: u32,
    target_len: u32,
    local_s: u32,
    local_e: u32,
    is_rc: bool,
    is_f1r2: bool,
    record_orient: bool,
) {
    let base_off = bg_tile_offsets[target_id as usize] - bg_tile_base;
    let max_tile = (target_len as usize).div_ceil(BG_TILE_BP).saturating_sub(1);
    let t0 = (local_s as usize / BG_TILE_BP).min(max_tile);
    let t1 = (local_e.saturating_sub(1) as usize / BG_TILE_BP).min(max_tile);
    for ti in t0..=t1 {
        let t = &mut bg_tiles[base_off + ti];
        if is_rc {
            t.rev = t.rev.saturating_add(1);
        } else {
            t.fwd = t.fwd.saturating_add(1);
        }
        if record_orient {
            if is_f1r2 {
                t.f1r2 = t.f1r2.saturating_add(1);
            } else {
                t.f2r1 = t.f2r1.saturating_add(1);
            }
        }
    }
}

#[inline]
fn tracked_span_has_any(tracked_bitmap: &[u8], d_start: usize, d_end: usize) -> bool {
    if d_end <= d_start || tracked_bitmap.is_empty() {
        return false;
    }
    let b0 = d_start >> 3;
    let b1 = ((d_end - 1) >> 3).min(tracked_bitmap.len().saturating_sub(1));
    if b0 > b1 {
        return false;
    }
    let mut slice = &tracked_bitmap[b0..=b1];
    while slice.len() >= 8 {
        let w = u64::from_ne_bytes([
            slice[0], slice[1], slice[2], slice[3], slice[4], slice[5], slice[6], slice[7],
        ]);
        if w != 0 {
            return true;
        }
        slice = &slice[8..];
    }
    slice.iter().any(|&b| b != 0)
}

/// Word-wise 8-byte `u64` XOR mismatch scanner for a single ungapped sub-span `[sub_s, sub_e)`.
/// Produces exact bit-identical `mm_out` and `alt_store` entries as `extract_aligned_bases`,
/// visiting only differing lanes while skipping 8 matching bases per iteration.
#[allow(clippy::too_many_arguments)]
#[inline]
fn scan_ungapped_subspan_mismatches(
    sub_s: u32,
    sub_len: usize,
    q_sub_start: usize,
    q_total_len: usize,
    padded_start: u32,
    chrom_id: u32,
    is_rc: bool,
    is_f1r2: bool,
    is_paired: bool,
    is_clipped: bool,
    mapq: u8,
    min_bq: u8,
    seq: &[u8],
    qual: &[u8],
    ref_slice: &[u8],
    mm_out: &mut SmallVec<[u32; 8]>,
    alt_store: &mut TwoTierAltStore,
) {
    let s_slice = &seq[q_sub_start..q_sub_start + sub_len];
    let q_slice = &qual[q_sub_start..q_sub_start + sub_len];
    let r_slice = &ref_slice[..sub_len];
    let mut k = 0usize;
    let q_last = q_total_len.saturating_sub(1);
    let mut handle_lane = |pos_k: usize| {
        let base = s_slice[pos_k];
        let ref_b = r_slice[pos_k];
        if base == ref_b || base == b'N' || ref_b == b'N' {
            return;
        }
        let phred = q_slice[pos_k].saturating_sub(33);
        if phred < min_bq {
            return;
        }
        let qi = q_sub_start + pos_k;
        let dist_end = qi.min(q_last.saturating_sub(qi)) as u16;
        let local_pos = sub_s + pos_k as u32;
        if dist_end >= 4 {
            mm_out.push(local_pos);
        }
        let alt_2b = base_to_2bit(base);
        if alt_2b < 4 {
            alt_store.record(
                pack_alt_key(chrom_id, padded_start + local_pos, alt_2b),
                is_rc,
                is_f1r2,
                is_paired,
                dist_end < 10,
                is_clipped,
                phred,
                mapq,
            );
        }
    };
    while k + 8 <= sub_len {
        let ws = u64::from_le_bytes([
            s_slice[k],
            s_slice[k + 1],
            s_slice[k + 2],
            s_slice[k + 3],
            s_slice[k + 4],
            s_slice[k + 5],
            s_slice[k + 6],
            s_slice[k + 7],
        ]);
        let wr = u64::from_le_bytes([
            r_slice[k],
            r_slice[k + 1],
            r_slice[k + 2],
            r_slice[k + 3],
            r_slice[k + 4],
            r_slice[k + 5],
            r_slice[k + 6],
            r_slice[k + 7],
        ]);
        let mut diff = ws ^ wr;
        while diff != 0 {
            let lane = (diff.trailing_zeros() >> 3) as usize;
            diff &= !(0xFFu64 << (lane * 8));
            handle_lane(k + lane);
        }
        k += 8;
    }
    while k < sub_len {
        if s_slice[k] != r_slice[k] {
            handle_lane(k);
        }
        k += 1;
    }
}

#[allow(clippy::too_many_arguments)]
fn accumulate_single_into_pileup(
    idx: &MmapIndex,
    msi_index: &MsiTargetIndex,
    tracked_bitmap: &TrackedSiteLookup,
    bg_tile_offsets: &[usize],
    frag_id: u32,
    aln: &ReadAlignment,
    seq: &[u8],
    qual: &[u8],
    is_f1r2: bool,
    is_paired: bool,
    cfg: &ProfileConfig,
    merge_ref_buf: &mut Vec<u8>,
    shard: &mut TargetShardState<'_>,
) {
    let target = &idx.targets()[aln.target_id as usize];
    let mid_local = (aln.local_start + aln.ref_len / 2).min(target.seq_len.saturating_sub(1));
    let mid_d_idx = (target.depth_offset + mid_local as u64) as usize;
    if idx.is_core_depth_idx(mid_d_idx) {
        shard.on_core_target_reads += 1;
    } else {
        shard.on_padded_only_reads += 1;
    }
    if aln.mapq < cfg.min_mapq {
        shard.low_mapq_reads += 1;
        return;
    }

    let local_tid = aln.target_id as usize - shard.target_start;
    shard.target_read_counts[local_tid] += 1;
    shard.target_base_counts[local_tid] += aln.ref_len as u64;
    record_bg_tiles_span(
        shard.bg_tiles,
        bg_tile_offsets,
        shard.bg_tile_base,
        aln.target_id,
        target.seq_len,
        aln.local_start,
        aln.local_start + aln.ref_len.max(1),
        aln.is_rc,
        is_f1r2,
        is_paired,
    );

    let is_clipped = aln.left_clip >= 5 || aln.right_clip >= 5;
    let span_start = aln.local_start.min(target.seq_len);
    let span_end = aln.local_start.saturating_add(aln.ref_len).min(target.seq_len);
    let d_base = target.depth_offset as usize;
    let has_tracked = tracked_bitmap.target_span_has_any(
        aln.target_id,
        d_base + span_start as usize,
        d_base + span_end as usize,
    );

    // Zero-SmallVec ungapped fast path (handles BOTH 0-mismatch and >0-mismatch 0-indel reads,
    // with NEON depth increment + sparse bit-scan tracked sites + 8-byte u64 XOR mismatch scan).
    if aln.indels == 0 {
        let q_off = aln.left_clip as usize;
        let n_aln = (aln.ref_len as usize)
            .min(seq.len().saturating_sub(q_off))
            .min((span_end - span_start) as usize);
        let d_start = d_base + span_start as usize;
        shard.inc_depth_span_by_qual(d_start, &qual[q_off..q_off + n_aln], cfg.min_bq);
        if has_tracked {
            tracked_bitmap.for_each_set_bit(d_start, d_start + n_aln, |d_idx| {
                let k = d_idx - d_start;
                let qi = q_off + k;
                if qual[qi].saturating_sub(33) >= cfg.min_bq {
                    let gpos = aln.genomic_start + k as u32;
                    tracked_bitmap.record_base(
                        &mut shard.tracked_sites,
                        &mut shard.builtin_fp_counts,
                        aln.chrom_id,
                        gpos,
                        seq[qi],
                        aln.is_rc,
                    );
                }
            });
        }
        let mut mm_positions: SmallVec<[u32; 8]> = SmallVec::new();
        if aln.mismatches > 0 && n_aln > 0 {
            idx.unpack_target_slice(aln.target_id, span_start, n_aln, merge_ref_buf);
            scan_ungapped_subspan_mismatches(
                span_start,
                n_aln,
                q_off,
                seq.len(),
                target.padded_start,
                aln.chrom_id,
                aln.is_rc,
                is_f1r2,
                is_paired,
                is_clipped,
                aln.mapq,
                cfg.min_bq,
                seq,
                qual,
                merge_ref_buf,
                &mut mm_positions,
                &mut shard.alt_store,
            );
        }
        let clustered_mm_pos = mm_positions
            .windows(2)
            .find(|w| w[1].saturating_sub(w[0]) <= 12)
            .map(|w| w[0]);
        if is_clipped || clustered_mm_pos.is_some() {
            shard.active_collector.record_event_read_prioritized(
                frag_id,
                target.seq_len,
                aln,
                seq,
                qual,
                is_f1r2,
                is_paired,
                clustered_mm_pos,
                |pos| idx.is_core_within_flank(aln.target_id, pos, 25),
            );
        } else {
            shard
                .active_collector
                .record_supporting_ref_read(frag_id, aln, seq, qual, is_f1r2, is_paired);
        }
        let mut dummy_seen: SmallVec<[usize; 4]> = SmallVec::new();
        measure_msi_for_read(
            idx,
            msi_index,
            aln,
            seq,
            shard.msi_counts,
            shard.msi_base,
            &mut dummy_seen,
        );
        return;
    }

    let mut bases = SmallVec::new();
    extract_aligned_bases(aln, seq, qual, &mut bases);

    // Unpack reference span ONCE per read instead of per-base `idx.target_base()` lookups!
    idx.unpack_target_slice(aln.target_id, span_start, (span_end - span_start) as usize, merge_ref_buf);

    let mut mm_positions: SmallVec<[u32; 8]> = SmallVec::new();

    for &(gpos, local_pos, base, phred, dist_end) in &bases {
        if local_pos >= target.seq_len || phred < cfg.min_bq {
            continue;
        }
        let d_idx = d_base + local_pos as usize;
        shard.inc_depth(d_idx);

        // O(1) 1-bit bitmap gate before HashMap lookup!
        if has_tracked && tracked_bitmap.bit_is_set(d_idx) {
            tracked_bitmap.record_base(
                &mut shard.tracked_sites,
                &mut shard.builtin_fp_counts,
                aln.chrom_id,
                gpos,
                base,
                aln.is_rc,
            );
        }

        let ref_b = merge_ref_buf[(local_pos - span_start) as usize];
        if base != ref_b && base != b'N' && ref_b != b'N' {
            if dist_end >= 4 {
                mm_positions.push(local_pos);
            }
            let alt_2b = base_to_2bit(base);
            if alt_2b < 4 {
                shard.alt_store.record(
                    pack_alt_key(aln.chrom_id, gpos, alt_2b),
                    aln.is_rc,
                    is_f1r2,
                    is_paired,
                    dist_end < 10,
                    is_clipped,
                    phred,
                    aln.mapq,
                );
            }
        }
    }

    let clustered_mm_pos = mm_positions
        .windows(2)
        .find(|w| w[1].saturating_sub(w[0]) <= 12)
        .map(|w| w[0]);
    if aln.indels > 0 || is_clipped || clustered_mm_pos.is_some() {
        shard.active_collector.record_event_read_prioritized(
            frag_id,
            target.seq_len,
            aln,
            seq,
            qual,
            is_f1r2,
            is_paired,
            clustered_mm_pos,
            |pos| idx.is_core_within_flank(aln.target_id, pos, 25),
        );
    } else {
        shard
            .active_collector
            .record_supporting_ref_read(frag_id, aln, seq, qual, is_f1r2, is_paired);
    }

    let mut dummy_seen: SmallVec<[usize; 4]> = SmallVec::new();
    measure_msi_for_read(
        idx,
        msi_index,
        aln,
        seq,
        shard.msi_counts,
        shard.msi_base,
        &mut dummy_seen,
    );
}

#[allow(clippy::too_many_arguments)]
fn accumulate_paired_into_pileup(
    idx: &MmapIndex,
    msi_index: &MsiTargetIndex,
    tracked_bitmap: &TrackedSiteLookup,
    bg_tile_offsets: &[usize],
    frag_id: u32,
    r1: &ReadAlignment,
    r1_seq: &[u8],
    r1_qual: &[u8],
    r2: &ReadAlignment,
    r2_seq: &[u8],
    r2_qual: &[u8],
    is_f1r2: bool,
    cfg: &ProfileConfig,
    merge_ref_buf: &mut Vec<u8>,
    shard: &mut TargetShardState<'_>,
) {
    let r1_end = r1.genomic_start + r1.ref_len.saturating_sub(1);
    let r2_end = r2.genomic_start + r2.ref_len.saturating_sub(1);
    if r1.target_id != r2.target_id || r1_end < r2.genomic_start || r2_end < r1.genomic_start {
        accumulate_single_into_pileup(
            idx, msi_index, tracked_bitmap, bg_tile_offsets, frag_id, r1, r1_seq, r1_qual, is_f1r2,
            true, cfg, merge_ref_buf, shard,
        );
        accumulate_single_into_pileup(
            idx, msi_index, tracked_bitmap, bg_tile_offsets, frag_id, r2, r2_seq, r2_qual, is_f1r2,
            true, cfg, merge_ref_buf, shard,
        );
        return;
    }

    let target = &idx.targets()[r1.target_id as usize];
    for aln in [r1, r2] {
        let mid_l = (aln.local_start + aln.ref_len / 2).min(target.seq_len.saturating_sub(1));
        if idx.is_core_depth_idx((target.depth_offset + mid_l as u64) as usize) {
            shard.on_core_target_reads += 1;
        } else {
            shard.on_padded_only_reads += 1;
        }
    }
    if r1.mapq < cfg.min_mapq {
        shard.low_mapq_reads += 2;
        return;
    }

    let local_tid = r1.target_id as usize - shard.target_start;
    shard.target_read_counts[local_tid] += 2;
    let union_start = r1.local_start.min(r2.local_start);
    let union_end = (r1.local_start + r1.ref_len).max(r2.local_start + r2.ref_len);
    shard.target_base_counts[local_tid] += (union_end - union_start) as u64;

    // Record per-tile background counts matching fragment-deduplicated units:
    // - orientation (`f1r2`/`f2r1`): ONCE per covered tile across the fragment union!
    // - strand (`fwd`/`rev`): once per covered tile per mate (balanced on overlap tiles, matching the
    //   deterministic equal-BQ tie-breaker below!).
    record_bg_tiles_span(
        shard.bg_tiles,
        bg_tile_offsets,
        shard.bg_tile_base,
        r1.target_id,
        target.seq_len,
        r1.local_start,
        r1.local_start + r1.ref_len.max(1),
        r1.is_rc,
        is_f1r2,
        false,
    );
    record_bg_tiles_span(
        shard.bg_tiles,
        bg_tile_offsets,
        shard.bg_tile_base,
        r2.target_id,
        target.seq_len,
        r2.local_start,
        r2.local_start + r2.ref_len.max(1),
        r2.is_rc,
        is_f1r2,
        false,
    );
    {
        let base_off = bg_tile_offsets[r1.target_id as usize] - shard.bg_tile_base;
        let max_tile = (target.seq_len as usize).div_ceil(BG_TILE_BP).saturating_sub(1);
        let t0 = (union_start as usize / BG_TILE_BP).min(max_tile);
        let t1 = (union_end.saturating_sub(1) as usize / BG_TILE_BP).min(max_tile);
        for ti in t0..=t1 {
            let t = &mut shard.bg_tiles[base_off + ti];
            if is_f1r2 {
                t.f1r2 = t.f1r2.saturating_add(1);
            } else {
                t.f2r1 = t.f2r1.saturating_add(1);
            }
        }
    }

    let u_s = union_start.min(target.seq_len);
    let u_e = union_end.min(target.seq_len);
    let d_base = target.depth_offset as usize;
    let has_tracked = tracked_bitmap.target_span_has_any(
        r1.target_id,
        d_base + u_s as usize,
        d_base + u_e as usize,
    );

    // Post-alignment concordant dovetail safety guard: any base extending past the opposite mate's
    // 5' ligation boundary is read-through adapter (even if sequencing errors broke pre-trim).
    let (frag_left_5p, frag_right_5p) = if is_f1r2 {
        (r1.unclipped_5p(), r2.unclipped_5p())
    } else {
        (r2.unclipped_5p(), r1.unclipped_5p())
    };
    let apply_dovetail_guard = cfg.adapter_trim && frag_right_5p >= frag_left_5p + 20;
    let r1_clipped = r1.left_clip >= 5 || r1.right_clip >= 5;
    let r2_clipped = r2.left_clip >= 5 || r2.right_clip >= 5;

    // Zero-SmallVec ungapped overlapping-pair fast path (handles ~97% of all pairs, including
    // mismatches, discordant overlap bases, and tracked SNPs, with NEON depth increments, sparse
    // bit-scan tracked-site lookup, and 8-byte u64 XOR mismatch/discordance scanning).
    if r1.indels == 0 && r2.indels == 0 {
        let q1_off = r1.left_clip as usize;
        let q2_off = r2.left_clip as usize;
        let n1 = (r1.ref_len as usize).min(r1_seq.len().saturating_sub(q1_off));
        let n2 = (r2.ref_len as usize).min(r2_seq.len().saturating_sub(q2_off));
        let mut l1_s = r1.local_start;
        let mut l1_e = r1.local_start.saturating_add(n1 as u32).min(target.seq_len);
        let mut l2_s = r2.local_start;
        let mut l2_e = r2.local_start.saturating_add(n2 as u32).min(target.seq_len);
        if apply_dovetail_guard {
            let g_lo = frag_left_5p.saturating_sub(target.padded_start);
            let g_hi = if frag_right_5p >= target.padded_start {
                (frag_right_5p - target.padded_start).saturating_add(1)
            } else {
                0
            };
            l1_s = l1_s.max(g_lo);
            l1_e = l1_e.min(g_hi);
            l2_s = l2_s.max(g_lo);
            l2_e = l2_e.min(g_hi);
        }
        let has1 = l1_s < l1_e;
        let has2 = l2_s < l2_e;
        let clean_zero_mm = r1.mismatches == 0
            && r2.mismatches == 0
            && (target.flags & TargetRecord::FLAG_HAS_AMBIG) == 0
            && !r1_seq.contains(&b'N')
            && !r2_seq.contains(&b'N');
        let mut mm1: SmallVec<[u32; 8]> = SmallVec::new();
        let mut mm2: SmallVec<[u32; 8]> = SmallVec::new();
        let need_ref = !clean_zero_mm && (has1 || has2);
        if need_ref {
            idx.unpack_target_slice(r1.target_id, u_s, (u_e - u_s) as usize, merge_ref_buf);
        }
        let salvage_diff = cfg.min_overlap_diff_q.max(15);

        // Helper closure for single-mate sub-spans (left-only, right-only, or disjoint).
        macro_rules! process_mate_subspan {
            ($mate:expr, $seq:expr, $qual:expr, $q_off:expr, $clipped:expr, $mm:expr, $sub_s:expr, $sub_e:expr) => {{
                let sub_len = ($sub_e - $sub_s) as usize;
                let qs = $q_off + ($sub_s - $mate.local_start) as usize;
                let d_start = d_base + $sub_s as usize;
                shard.inc_depth_span_by_qual(d_start, &$qual[qs..qs + sub_len], cfg.min_bq);
                if has_tracked {
                    tracked_bitmap.for_each_set_bit(d_start, d_start + sub_len, |d_idx| {
                        let k = d_idx - d_start;
                        let qi = qs + k;
                        if $qual[qi].saturating_sub(33) >= cfg.min_bq {
                            let gpos = target.padded_start + $sub_s + k as u32;
                            tracked_bitmap.record_base(
                                &mut shard.tracked_sites,
                                &mut shard.builtin_fp_counts,
                                r1.chrom_id,
                                gpos,
                                $seq[qi],
                                $mate.is_rc,
                            );
                        }
                    });
                }
                if $mate.mismatches > 0 && sub_len > 0 {
                    let ref_off = ($sub_s - u_s) as usize;
                    scan_ungapped_subspan_mismatches(
                        $sub_s,
                        sub_len,
                        qs,
                        $seq.len(),
                        target.padded_start,
                        r1.chrom_id,
                        $mate.is_rc,
                        is_f1r2,
                        true,
                        $clipped,
                        r1.mapq,
                        cfg.min_bq,
                        $seq,
                        $qual,
                        &merge_ref_buf[ref_off..ref_off + sub_len],
                        &mut $mm,
                        &mut shard.alt_store,
                    );
                }
            }};
        }

        match (has1, has2) {
            (true, false) => {
                process_mate_subspan!(r1, r1_seq, r1_qual, q1_off, r1_clipped, mm1, l1_s, l1_e);
            }
            (false, true) => {
                process_mate_subspan!(r2, r2_seq, r2_qual, q2_off, r2_clipped, mm2, l2_s, l2_e);
            }
            (true, true) => {
                let ov_s = l1_s.max(l2_s);
                let ov_e = l1_e.min(l2_e);
                if ov_s < ov_e {
                    // 1) Left-only sub-span
                    if l1_s < ov_s {
                        process_mate_subspan!(r1, r1_seq, r1_qual, q1_off, r1_clipped, mm1, l1_s, ov_s);
                    } else if l2_s < ov_s {
                        process_mate_subspan!(r2, r2_seq, r2_qual, q2_off, r2_clipped, mm2, l2_s, ov_s);
                    }

                    // 2) Overlap sub-span [ov_s, ov_e): NEON max-qual depth + u64 XOR mismatch/discordance scan
                    let q1_ov = q1_off + (ov_s - r1.local_start) as usize;
                    let q2_ov = q2_off + (ov_s - r2.local_start) as usize;
                    let n_ov = (ov_e - ov_s) as usize;
                    let d_ov = d_base + ov_s as usize;
                    shard.inc_depth_span_max_qual(
                        d_ov,
                        &r1_qual[q1_ov..q1_ov + n_ov],
                        &r2_qual[q2_ov..q2_ov + n_ov],
                        cfg.min_bq,
                    );
                    if has_tracked {
                        tracked_bitmap.for_each_set_bit(d_ov, d_ov + n_ov, |d_idx| {
                            let k = d_idx - d_ov;
                            let b1 = r1_seq[q1_ov + k];
                            let b2 = r2_seq[q2_ov + k];
                            let p1 = r1_qual[q1_ov + k].saturating_sub(33);
                            let p2 = r2_qual[q2_ov + k].saturating_sub(33);
                            let gpos = target.padded_start + ov_s + k as u32;
                            if b1 == b2 {
                                if p1.max(p2) >= cfg.min_bq {
                                    let strand_rc = if p1 > p2 {
                                        r1.is_rc
                                    } else if p2 > p1 {
                                        r2.is_rc
                                    } else if ((frag_id ^ gpos) & 1) == 0 {
                                        r1.is_rc
                                    } else {
                                        r2.is_rc
                                    };
                                    tracked_bitmap.record_base(
                                        &mut shard.tracked_sites,
                                        &mut shard.builtin_fp_counts,
                                        r1.chrom_id,
                                        gpos,
                                        b1,
                                        strand_rc,
                                    );
                                }
                            } else {
                                let min_q = p1.min(p2);
                                let diff = p1.abs_diff(p2);
                                if min_q < cfg.min_bq && diff >= salvage_diff && diff >= cfg.min_bq {
                                    if p1 > p2 {
                                        tracked_bitmap.record_base(
                                            &mut shard.tracked_sites,
                                            &mut shard.builtin_fp_counts,
                                            r1.chrom_id,
                                            gpos,
                                            b1,
                                            r1.is_rc,
                                        );
                                    } else {
                                        tracked_bitmap.record_base(
                                            &mut shard.tracked_sites,
                                            &mut shard.builtin_fp_counts,
                                            r1.chrom_id,
                                            gpos,
                                            b2,
                                            r2.is_rc,
                                        );
                                    }
                                }
                            }
                        });
                    }
                    if !clean_zero_mm && n_ov > 0 {
                        let s1_ov = &r1_seq[q1_ov..q1_ov + n_ov];
                        let s2_ov = &r2_seq[q2_ov..q2_ov + n_ov];
                        let q1_sl = &r1_qual[q1_ov..q1_ov + n_ov];
                        let q2_sl = &r2_qual[q2_ov..q2_ov + n_ov];
                        let ref_off = (ov_s - u_s) as usize;
                        let r_ov = &merge_ref_buf[ref_off..ref_off + n_ov];
                        let r1_last = r1_seq.len().saturating_sub(1);
                        let r2_last = r2_seq.len().saturating_sub(1);
                        let both_clipped = r1_clipped && r2_clipped;
                        let mut handle_ov_lane = |pos_k: usize| {
                            let b1 = s1_ov[pos_k];
                            let b2 = s2_ov[pos_k];
                            let ref_b = r_ov[pos_k];
                            let p1 = q1_sl[pos_k].saturating_sub(33);
                            let p2 = q2_sl[pos_k].saturating_sub(33);
                            let local_pos = ov_s + pos_k as u32;
                            let gpos = target.padded_start + local_pos;
                            if b1 == b2 {
                                let best_q = p1.max(p2);
                                if best_q < cfg.min_bq || b1 == ref_b || b1 == b'N' || ref_b == b'N' {
                                    return;
                                }
                                let qi1 = q1_ov + pos_k;
                                let qi2 = q2_ov + pos_k;
                                let d1 = qi1.min(r1_last.saturating_sub(qi1)) as u16;
                                let d2 = qi2.min(r2_last.saturating_sub(qi2)) as u16;
                                let best_dist = d1.max(d2);
                                if best_dist >= 4 {
                                    mm1.push(local_pos);
                                    mm2.push(local_pos);
                                }
                                let alt_2b = base_to_2bit(b1);
                                if alt_2b < 4 {
                                    let strand_rc = if p1 > p2 {
                                        r1.is_rc
                                    } else if p2 > p1 {
                                        r2.is_rc
                                    } else if ((frag_id ^ gpos) & 1) == 0 {
                                        r1.is_rc
                                    } else {
                                        r2.is_rc
                                    };
                                    shard.alt_store.record(
                                        pack_alt_key(r1.chrom_id, gpos, alt_2b),
                                        strand_rc,
                                        is_f1r2,
                                        true,
                                        best_dist < 10,
                                        both_clipped,
                                        best_q,
                                        r1.mapq,
                                    );
                                }
                            } else {
                                // Discordant R1 vs R2 base: revert optimistic depth if discarded!
                                let opt_inc = p1.max(p2) >= cfg.min_bq;
                                let min_q = p1.min(p2);
                                let diff = p1.abs_diff(p2);
                                if min_q < cfg.min_bq && diff >= salvage_diff && diff >= cfg.min_bq {
                                    let (base, dist_end, is_rc, is_clipped, is_r1) = if p1 > p2 {
                                        let qi1 = q1_ov + pos_k;
                                        (
                                            b1,
                                            qi1.min(r1_last.saturating_sub(qi1)) as u16,
                                            r1.is_rc,
                                            r1_clipped,
                                            true,
                                        )
                                    } else {
                                        let qi2 = q2_ov + pos_k;
                                        (
                                            b2,
                                            qi2.min(r2_last.saturating_sub(qi2)) as u16,
                                            r2.is_rc,
                                            r2_clipped,
                                            false,
                                        )
                                    };
                                    if base != ref_b && base != b'N' && ref_b != b'N' {
                                        if dist_end >= 4 {
                                            if is_r1 {
                                                mm1.push(local_pos);
                                            } else {
                                                mm2.push(local_pos);
                                            }
                                        }
                                        let alt_2b = base_to_2bit(base);
                                        if alt_2b < 4 {
                                            shard.alt_store.record(
                                                pack_alt_key(r1.chrom_id, gpos, alt_2b),
                                                is_rc,
                                                is_f1r2,
                                                true,
                                                dist_end < 10,
                                                is_clipped,
                                                diff,
                                                r1.mapq,
                                            );
                                        }
                                    }
                                } else if opt_inc {
                                    shard.dec_depth(d_ov + pos_k);
                                }
                            }
                        };
                        let mut k = 0usize;
                        while k + 8 <= n_ov {
                            let w1 = u64::from_le_bytes([
                                s1_ov[k],
                                s1_ov[k + 1],
                                s1_ov[k + 2],
                                s1_ov[k + 3],
                                s1_ov[k + 4],
                                s1_ov[k + 5],
                                s1_ov[k + 6],
                                s1_ov[k + 7],
                            ]);
                            let w2 = u64::from_le_bytes([
                                s2_ov[k],
                                s2_ov[k + 1],
                                s2_ov[k + 2],
                                s2_ov[k + 3],
                                s2_ov[k + 4],
                                s2_ov[k + 5],
                                s2_ov[k + 6],
                                s2_ov[k + 7],
                            ]);
                            let wr = u64::from_le_bytes([
                                r_ov[k],
                                r_ov[k + 1],
                                r_ov[k + 2],
                                r_ov[k + 3],
                                r_ov[k + 4],
                                r_ov[k + 5],
                                r_ov[k + 6],
                                r_ov[k + 7],
                            ]);
                            let mut diff = (w1 ^ w2) | (w1 ^ wr);
                            while diff != 0 {
                                let lane = (diff.trailing_zeros() >> 3) as usize;
                                diff &= !(0xFFu64 << (lane * 8));
                                handle_ov_lane(k + lane);
                            }
                            k += 8;
                        }
                        while k < n_ov {
                            if s1_ov[k] != s2_ov[k] || s1_ov[k] != r_ov[k] {
                                handle_ov_lane(k);
                            }
                            k += 1;
                        }
                    }

                    // 3) Right-only sub-span
                    if ov_e < l1_e {
                        process_mate_subspan!(r1, r1_seq, r1_qual, q1_off, r1_clipped, mm1, ov_e, l1_e);
                    } else if ov_e < l2_e {
                        process_mate_subspan!(r2, r2_seq, r2_qual, q2_off, r2_clipped, mm2, ov_e, l2_e);
                    }
                } else if l1_s < l2_s {
                    process_mate_subspan!(r1, r1_seq, r1_qual, q1_off, r1_clipped, mm1, l1_s, l1_e);
                    process_mate_subspan!(r2, r2_seq, r2_qual, q2_off, r2_clipped, mm2, l2_s, l2_e);
                } else {
                    process_mate_subspan!(r2, r2_seq, r2_qual, q2_off, r2_clipped, mm2, l2_s, l2_e);
                    process_mate_subspan!(r1, r1_seq, r1_qual, q1_off, r1_clipped, mm1, l1_s, l1_e);
                }
            }
            (false, false) => {}
        }

        let c1 = mm1.windows(2).find(|w| w[1].saturating_sub(w[0]) <= 12).map(|w| w[0]);
        if r1_clipped || c1.is_some() {
            shard.active_collector.record_event_read_prioritized(
                frag_id,
                target.seq_len,
                r1,
                r1_seq,
                r1_qual,
                is_f1r2,
                true,
                c1,
                |pos| idx.is_core_within_flank(r1.target_id, pos, 25),
            );
        } else {
            shard
                .active_collector
                .record_supporting_ref_read(frag_id, r1, r1_seq, r1_qual, is_f1r2, true);
        }
        let c2 = mm2.windows(2).find(|w| w[1].saturating_sub(w[0]) <= 12).map(|w| w[0]);
        if r2_clipped || c2.is_some() {
            shard.active_collector.record_event_read_prioritized(
                frag_id,
                target.seq_len,
                r2,
                r2_seq,
                r2_qual,
                is_f1r2,
                true,
                c2,
                |pos| idx.is_core_within_flank(r2.target_id, pos, 25),
            );
        } else {
            shard
                .active_collector
                .record_supporting_ref_read(frag_id, r2, r2_seq, r2_qual, is_f1r2, true);
        }
        let mut seen_msi: SmallVec<[usize; 4]> = SmallVec::new();
        measure_msi_for_read(
            idx,
            msi_index,
            r1,
            r1_seq,
            shard.msi_counts,
            shard.msi_base,
            &mut seen_msi,
        );
        measure_msi_for_read(
            idx,
            msi_index,
            r2,
            r2_seq,
            shard.msi_counts,
            shard.msi_base,
            &mut seen_msi,
        );
        return;
    }

    let mut b1 = SmallVec::new();
    let mut b2 = SmallVec::new();
    extract_aligned_bases(r1, r1_seq, r1_qual, &mut b1);
    extract_aligned_bases(r2, r2_seq, r2_qual, &mut b2);

    if apply_dovetail_guard {
        b1.retain(|x| x.0 >= frag_left_5p && x.0 <= frag_right_5p);
        b2.retain(|x| x.0 >= frag_left_5p && x.0 <= frag_right_5p);
    }

    // Unpack the reference union span ONCE per fragment!
    idx.unpack_target_slice(r1.target_id, u_s, (u_e - u_s) as usize, merge_ref_buf);

    let mut i = 0usize;
    let mut j = 0usize;
    let mut mm1: SmallVec<[u32; 8]> = SmallVec::new();
    let mut mm2: SmallVec<[u32; 8]> = SmallVec::new();

    while i < b1.len() || j < b2.len() {
        let chosen = if i < b1.len() && (j >= b2.len() || b1[i].0 < b2[j].0) {
            let x = b1[i];
            i += 1;
            Some((x.0, x.1, x.2, x.3, x.4, r1.is_rc, r1_clipped, 1u8))
        } else if j < b2.len() && (i >= b1.len() || b2[j].0 < b1[i].0) {
            let x = b2[j];
            j += 1;
            Some((x.0, x.1, x.2, x.3, x.4, r2.is_rc, r2_clipped, 2u8))
        } else {
            let x1 = b1[i];
            let x2 = b2[j];
            i += 1;
            j += 1;
            if x1.2 == x2.2 {
                let best_q = x1.3.max(x2.3);
                let best_dist = x1.4.max(x2.4);
                // Deterministic balanced strand tie-break on equal-BQ overlapping concordant mates
                // (prevents NovaSeq binned Q-scores from collapsing all overlap bases to R1's strand!).
                let strand_rc = if x1.3 > x2.3 {
                    r1.is_rc
                } else if x2.3 > x1.3 {
                    r2.is_rc
                } else if ((frag_id ^ x1.0) & 1) == 0 {
                    r1.is_rc
                } else {
                    r2.is_rc
                };
                Some((
                    x1.0,
                    x1.1,
                    x1.2,
                    best_q,
                    best_dist,
                    strand_rc,
                    r1_clipped && r2_clipped,
                    3u8,
                ))
            } else {
                // Overlapping R1/R2 disagreement: if BOTH mates carry high quality (>= min_bq)
                // yet disagree on the base, discard the discordant overlap completely. Only
                // salvage the higher-BQ mate when the discordant mate is genuinely low-quality
                // (< min_bq) AND the quality margin is large (>= max(min_overlap_diff_q, 15)).
                let min_q = x1.3.min(x2.3);
                let diff = x1.3.abs_diff(x2.3);
                if min_q < cfg.min_bq && diff >= cfg.min_overlap_diff_q.max(15) {
                    if x1.3 > x2.3 {
                        Some((x1.0, x1.1, x1.2, diff, x1.4, r1.is_rc, r1_clipped, 1u8))
                    } else {
                        Some((x2.0, x2.1, x2.2, diff, x2.4, r2.is_rc, r2_clipped, 2u8))
                    }
                } else {
                    None
                }
            }
        };

        let Some((gpos, local_pos, base, phred, dist_end, is_rc, is_clipped, src_mask)) = chosen
        else {
            continue;
        };
        if local_pos >= target.seq_len || phred < cfg.min_bq {
            continue;
        }

        let d_idx = d_base + local_pos as usize;
        shard.inc_depth(d_idx);

        if has_tracked && tracked_bitmap.bit_is_set(d_idx) {
            tracked_bitmap.record_base(
                &mut shard.tracked_sites,
                &mut shard.builtin_fp_counts,
                r1.chrom_id,
                gpos,
                base,
                is_rc,
            );
        }

        let ref_b = merge_ref_buf[(local_pos - u_s) as usize];
        if base != ref_b && base != b'N' && ref_b != b'N' {
            if dist_end >= 4 {
                if (src_mask & 1) != 0 {
                    mm1.push(local_pos);
                }
                if (src_mask & 2) != 0 {
                    mm2.push(local_pos);
                }
            }
            let alt_2b = base_to_2bit(base);
            if alt_2b < 4 {
                shard.alt_store.record(
                    pack_alt_key(r1.chrom_id, gpos, alt_2b),
                    is_rc,
                    is_f1r2,
                    true,
                    dist_end < 10,
                    is_clipped,
                    phred,
                    r1.mapq,
                );
            }
        }
    }

    let c1 = mm1.windows(2).find(|w| w[1].saturating_sub(w[0]) <= 12).map(|w| w[0]);
    if r1.indels > 0 || r1_clipped || c1.is_some() {
        shard.active_collector.record_event_read_prioritized(
            frag_id,
            target.seq_len,
            r1,
            r1_seq,
            r1_qual,
            is_f1r2,
            true,
            c1,
            |pos| idx.is_core_within_flank(r1.target_id, pos, 25),
        );
    } else {
        shard
            .active_collector
            .record_supporting_ref_read(frag_id, r1, r1_seq, r1_qual, is_f1r2, true);
    }
    let c2 = mm2.windows(2).find(|w| w[1].saturating_sub(w[0]) <= 12).map(|w| w[0]);
    if r2.indels > 0 || r2_clipped || c2.is_some() {
        shard.active_collector.record_event_read_prioritized(
            frag_id,
            target.seq_len,
            r2,
            r2_seq,
            r2_qual,
            is_f1r2,
            true,
            c2,
            |pos| idx.is_core_within_flank(r2.target_id, pos, 25),
        );
    } else {
        shard
            .active_collector
            .record_supporting_ref_read(frag_id, r2, r2_seq, r2_qual, is_f1r2, true);
    }

    // Deduplicate overlapping R1/R2 MSI counts: each fragment contributes at most ONCE per locus!
    let mut seen_msi: SmallVec<[usize; 4]> = SmallVec::new();
    measure_msi_for_read(
        idx,
        msi_index,
        r1,
        r1_seq,
        shard.msi_counts,
        shard.msi_base,
        &mut seen_msi,
    );
    measure_msi_for_read(
        idx,
        msi_index,
        r2,
        r2_seq,
        shard.msi_counts,
        shard.msi_base,
        &mut seen_msi,
    );
}

fn measure_msi_for_read(
    idx: &MmapIndex,
    msi_index: &MsiTargetIndex,
    aln: &ReadAlignment,
    seq: &[u8],
    msi_counts: &mut [MsiLocusCounts],
    msi_base: usize,
    seen_loci: &mut SmallVec<[usize; 4]>,
) {
    if seq.is_empty() {
        return;
    }
    let loci = msi_index.loci_for(aln.target_id);
    if loci.is_empty() {
        return;
    }
    let all_msi = idx.msi_loci();
    let read_start = aln.local_start;
    let read_end = aln.local_start + aln.ref_len;

    for &loc_idx_u32 in loci {
        let loc_idx = loc_idx_u32 as usize;
        if seen_loci.contains(&loc_idx) {
            continue;
        }
        let loc = &all_msi[loc_idx];
        let rep_s = loc.local_start;
        let rep_e = loc.local_start + loc.repeat_bp as u32;
        if read_start + 5 > rep_s || read_end < rep_e + 5 {
            continue;
        }
        let mut r_pos = aln.local_start;
        let mut delta: i32 = 0;
        for &op in &aln.cigar {
            match op {
                CigarOp::SoftClip(_) => {}
                CigarOp::Match(n) => r_pos += n as u32,
                CigarOp::Ins(n) => {
                    if r_pos >= rep_s.saturating_sub(2) && r_pos <= rep_e + 2 {
                        delta += n as i32;
                    }
                }
                CigarOp::Del(n) => {
                    if r_pos + n as u32 >= rep_s.saturating_sub(2) && r_pos <= rep_e + 2 {
                        delta -= n as i32;
                    }
                    r_pos += n as u32;
                }
            }
        }
        let obs_bp = (loc.repeat_bp as i32 + delta).clamp(1, 64) as usize;
        let slot = &mut msi_counts[loc_idx - msi_base];
        slot.len_hist[obs_bp] = slot.len_hist[obs_bp].saturating_add(1);
        slot.total_spanning = slot.total_spanning.saturating_add(1);
        seen_loci.push(loc_idx);
    }
}
