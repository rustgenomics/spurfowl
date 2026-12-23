//! Active-region local haplotype assembly & joint multi-haplotype banded Pair-HMM scoring
//! for clinical-grade DNA indels (1–60+ bp, homopolymers, *EGFR* ex19del, *ERBB2* ex20ins,
//! *CALR* 52 bp del, *FLT3*-ITD) and MNVs (*BRAF* V600K).
//!
//! Phase 2 hardened design:
//! - Lossless `N`-base preservation via 4-bit quality sentinel (`q4 == 0 => 'N'`).
//! - Fragment-level Pair-HMM likelihood aggregation (`frag_id`), eliminating R1/R2 overlap
//!   double-counting on short-insert WES/FFPE/cfDNA libraries.
//! - Per-variant overlapping local REF counting (strictly fragments spanning `[rel_pos, rel_pos+ref_len)`).
//! - Global affine-gap Needleman-Wunsch haplotype decomposition (`diff_haplotypes_minimal`), cleanly
//!   separating phased SNPs from indels and opposite-length indels, with per-indel left-alignment.
//! - Strict `[win_s, win_e)` unclipped-start read slicing + dynamic Pair-HMM band sizing.
//! - Per-tile `event_scale` applied only to `alt_count`/`bq_sum`/`mapq_sum` (unscaled strand/orient
//!   counts for Fisher/binomial tests) + per-target arena quota preventing chromosome starvation.
//! - Left-aligned `CigarIndelHint` + soft-clip ITD/del normal hints preserved across ALL tiles
//!   (including 1-read tiles) for leak-free matched-normal somatic indel/ITD veto.

use crate::align::{CigarOp, ReadAlignment};
use crate::index::MmapIndex;
use crate::seq::{base_to_2bit, decode_base_2bit, pack_2bit_append, unpack_2bit};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};

/// Width of an active-region trigger tile in bp.
pub const ACTIVE_TILE_BP: u32 = 200;
/// Cap on event reads stored per active tile (reservoir-sampled deterministically above cap).
pub const MAX_EVENT_READS_PER_TILE: usize = 128;
/// Separate cap on supporting REF reads per active tile (never evicts event reads!).
pub const MAX_REF_READS_PER_TILE: usize = 64;
/// Cap on buffered reads per forced tumor-probe verification tile in Matched Normal.
pub const MAX_FORCED_READS_PER_TILE: usize = 192;
/// Per-target byte-arena ceiling (8 MB) preventing coordinate-sorted FASTQs from starving later chroms.
pub const MAX_TARGET_ARENA_BYTES: usize = 8 * 1024 * 1024;
/// Global hard ceiling on total active-region byte-arena RAM across a whole human WES (1 GiB).
pub const MAX_GLOBAL_ARENA_BYTES: usize = 1024 * 1024 * 1024;
/// Cap on distinct CIGAR indel hints stored per tile.
const MAX_CIGAR_HINTS_PER_TILE: usize = 64;
/// Cooldown (blocked writes) between cold-tile eviction sweeps when the arena stays saturated.
const EVICTION_COOLDOWN_WRITES: u32 = 8_192;

/// Compact 24-byte metadata header pointing into `ActiveTileBuffer::arena`.
#[derive(Copy, Clone, Debug)]
pub struct CompactReadMeta {
    pub local_start: u32,
    pub arena_off: u32,
    /// Monotonic per-fragment identifier so overlapping R1/R2 mates aggregate likelihoods once per molecule.
    pub frag_id: u32,
    pub seq_len: u16,
    pub left_clip: u16,
    pub right_clip: u16,
    pub tile_idx: u16,
    pub mapq: u8,
    /// Bit 0: `is_rc`, Bit 1: `is_f1r2`, Bit 2: `is_paired`, Bit 3: `is_event_read`.
    pub flags: u8,
}

impl CompactReadMeta {
    #[inline]
    pub const fn is_rc(self) -> bool {
        (self.flags & 1) != 0
    }

    #[inline]
    pub const fn is_f1r2(self) -> bool {
        (self.flags & 2) != 0
    }

    #[inline]
    pub const fn is_paired(self) -> bool {
        (self.flags & 4) != 0
    }

    #[inline]
    pub const fn is_event(self) -> bool {
        (self.flags & 8) != 0
    }

    /// Unpack sequence & quality together, restoring `b'N'` wherever `q4 == 0`.
    fn unpack_seq_qual(self, arena: &[u8]) -> (Vec<u8>, Vec<u8>) {
        let n = self.seq_len as usize;
        let s_bytes = n.div_ceil(4);
        let off = self.arena_off as usize;
        let mut seq = unpack_2bit(&arena[off..off + s_bytes], 0, n);
        let q_off = off + s_bytes;
        let mut qual = Vec::with_capacity(n);
        for (i, sb) in seq.iter_mut().enumerate().take(n) {
            let byte = arena[q_off + (i >> 1)];
            let q4 = if (i & 1) == 0 { byte & 0x0F } else { byte >> 4 };
            if q4 == 0 {
                *sb = b'N';
                qual.push(2);
            } else {
                qual.push((q4 * 3).max(6));
            }
        }
        (seq, qual)
    }
}

/// Direct CIGAR indel hint collected during streaming to seed candidate haplotypes AND preserve
/// exact 1-read matched-normal indel counts for paired somatic veto.
#[derive(Clone, Debug, Eq, PartialEq, Hash)]
pub struct CigarIndelHint {
    pub local_pos: u32,
    pub ref_del_len: u16,
    pub ins_seq: Vec<u8>,
}

/// Compact genomic indel-hint key `(chrom_id, genomic_pos_div8, delta_len_signed)` for matched-normal
/// 1-read somatic indel/ITD veto (left-aligned coordinates with ±8 bp neighbor bin summation).
pub type NormalIndelHintKey = (u32, u32, i16);

#[inline]
pub const fn pack_normal_indel_hint_key(chrom_id: u32, pos: u32, delta_len: i16) -> NormalIndelHintKey {
    (chrom_id, pos / 8, delta_len)
}

/// Deterministic SplitMix64 priority key for thread-invariant reservoir sampling inside a tile.
#[inline]
const fn reservoir_priority_key(frag_id: u32, local_start: u32, is_rc: bool) -> u64 {
    let mut z = ((frag_id as u64) << 32) | ((local_start as u64) << 1) | (is_rc as u64);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

#[inline]
const fn packed_read_byte_len(seq_len: usize) -> usize {
    seq_len.div_ceil(4) + seq_len.div_ceil(2)
}

/// Flat-arena buffered state for one triggered active tile `(target_id, tile_idx)`.
#[derive(Default)]
pub struct ActiveTileBuffer {
    pub event_reads: u32,
    pub ref_reads_stored: u32,
    pub total_tile_reads: u32,
    /// `true` if at least one event on this tile lies in an unpadded core target or `±25 bp` splice flank.
    pub is_core_or_splice: bool,
    /// `true` if read payloads on this tile were evicted under arena pressure (disables count upscaling).
    pub was_evicted: bool,
    pub reads: Vec<CompactReadMeta>,
    pub arena: Vec<u8>,
    pub dead_arena_bytes: usize,
    pub cigar_hints: FxHashMap<CigarIndelHint, u32>,
}

impl ActiveTileBuffer {
    fn pack_payload_into(seq_fwd_ref: &[u8], qual_fwd_ref: &[u8], dst: &mut Vec<u8>) {
        pack_2bit_append(seq_fwd_ref, dst);
        let q_bytes = qual_fwd_ref.len().div_ceil(2);
        dst.reserve(q_bytes);
        let mut i = 0usize;
        while i < qual_fwd_ref.len() {
            // Preserve `b'N'` using `q4 == 0` sentinel; valid ACGT bases use `1..=15`.
            let q0 = if base_to_2bit(seq_fwd_ref[i]) >= 4 {
                0u8
            } else {
                (qual_fwd_ref[i].saturating_sub(33) / 3).clamp(1, 15)
            };
            let q1 = if i + 1 < qual_fwd_ref.len() {
                if base_to_2bit(seq_fwd_ref[i + 1]) >= 4 {
                    0u8
                } else {
                    (qual_fwd_ref[i + 1].saturating_sub(33) / 3).clamp(1, 15)
                }
            } else {
                0u8
            };
            dst.push(q0 | (q1 << 4));
            i += 2;
        }
    }

    fn compact_arena(&mut self) -> usize {
        let old_len = self.arena.len();
        let mut new_arena = Vec::with_capacity(old_len.saturating_sub(self.dead_arena_bytes));
        for m in &mut self.reads {
            let blen = packed_read_byte_len(m.seq_len as usize);
            let old_off = m.arena_off as usize;
            let new_off = new_arena.len() as u32;
            new_arena.extend_from_slice(&self.arena[old_off..old_off + blen]);
            m.arena_off = new_off;
        }
        self.arena = new_arena;
        self.dead_arena_bytes = 0;
        old_len.saturating_sub(self.arena.len())
    }

    #[allow(clippy::too_many_arguments)]
    fn push_read(
        &mut self,
        frag_id: u32,
        tile_idx: u16,
        local_start: u32,
        seq_fwd_ref: &[u8],
        qual_fwd_ref: &[u8],
        mapq: u8,
        is_rc: bool,
        is_f1r2: bool,
        is_paired: bool,
        is_event: bool,
        left_clip: u16,
        right_clip: u16,
    ) -> usize {
        let before = self.arena.len();
        let arena_off = before as u32;
        Self::pack_payload_into(seq_fwd_ref, qual_fwd_ref, &mut self.arena);
        let flags = (is_rc as u8)
            | ((is_f1r2 as u8) << 1)
            | ((is_paired as u8) << 2)
            | ((is_event as u8) << 3);
        self.reads.push(CompactReadMeta {
            local_start,
            arena_off,
            frag_id,
            seq_len: seq_fwd_ref.len() as u16,
            left_clip,
            right_clip,
            tile_idx,
            mapq,
            flags,
        });
        self.arena.len() - before
    }

    /// Deterministically reservoir-sample a read into a saturated tile class (`match_event_flag`)
    /// using `reservoir_priority_key(frag_id, local_start, is_rc)`, reusing arena bytes in place
    /// whenever the new read fits and compacting dead bytes if fragmentation exceeds 50%.
    /// Returns the signed change in `self.arena.len()`.
    #[allow(clippy::too_many_arguments)]
    fn reservoir_replace_read(
        &mut self,
        frag_id: u32,
        tile_idx: u16,
        local_start: u32,
        seq_fwd_ref: &[u8],
        qual_fwd_ref: &[u8],
        mapq: u8,
        is_rc: bool,
        is_f1r2: bool,
        is_paired: bool,
        is_event: bool,
        left_clip: u16,
        right_clip: u16,
        match_event_flag: Option<bool>,
    ) -> isize {
        let incoming_key = reservoir_priority_key(frag_id, local_start, is_rc);
        let mut worst_idx: Option<usize> = None;
        let mut worst_key = 0u64;
        for (idx_r, m) in self.reads.iter().enumerate() {
            if let Some(want_ev) = match_event_flag {
                if m.is_event() != want_ev {
                    continue;
                }
            }
            let k = reservoir_priority_key(m.frag_id, m.local_start, m.is_rc());
            if worst_idx.is_none() || k > worst_key {
                worst_key = k;
                worst_idx = Some(idx_r);
            }
        }
        let Some(slot) = worst_idx else {
            return 0;
        };
        if incoming_key >= worst_key {
            return 0;
        }

        let old_meta = self.reads[slot];
        let old_len = packed_read_byte_len(old_meta.seq_len as usize);
        let new_len = packed_read_byte_len(seq_fwd_ref.len());
        let before = self.arena.len() as isize;
        let flags = (is_rc as u8)
            | ((is_f1r2 as u8) << 1)
            | ((is_paired as u8) << 2)
            | ((is_event as u8) << 3);

        let arena_off = if new_len <= old_len {
            let off = old_meta.arena_off as usize;
            let mut tmp = Vec::with_capacity(new_len);
            Self::pack_payload_into(seq_fwd_ref, qual_fwd_ref, &mut tmp);
            self.arena[off..off + new_len].copy_from_slice(&tmp);
            self.dead_arena_bytes += old_len - new_len;
            old_meta.arena_off
        } else {
            let off = self.arena.len() as u32;
            Self::pack_payload_into(seq_fwd_ref, qual_fwd_ref, &mut self.arena);
            self.dead_arena_bytes += old_len;
            off
        };

        self.reads[slot] = CompactReadMeta {
            local_start,
            arena_off,
            frag_id,
            seq_len: seq_fwd_ref.len() as u16,
            left_clip,
            right_clip,
            tile_idx,
            mapq,
            flags,
        };

        if self.dead_arena_bytes * 2 >= self.arena.len() && self.dead_arena_bytes >= 1024 {
            let _ = self.compact_arena();
        }
        self.arena.len() as isize - before
    }
}

/// Compact winning tumor non-SNV haplotype exported from the Tumor pass of `spurfowl somatic`
/// so Matched Normal buffers reads over that tile and re-scores them with Pair-HMM against
/// the exact phased tumor haplotype (Mutect2-style matched-normal haplotype verification).
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct TumorHaplotypeProbe {
    pub target_id: u32,
    pub win_s: u32,
    pub win_e: u32,
    pub alt_hap: Vec<u8>,
}

/// Synthesize fallback `TumorHaplotypeProbe`s from assembled non-SNV variants when running
/// `spurfowl somatic` from a `.sprof` checkpoint (which does not persist full haplotype sequences).
pub fn synthesize_probes_from_assembled(
    idx: &MmapIndex,
    variants: &[AssembledVariant],
) -> Vec<TumorHaplotypeProbe> {
    let mut probes: Vec<TumorHaplotypeProbe> = Vec::new();
    let targets = idx.targets();
    for av in variants {
        if av.ref_allele.len() == 1 && av.alt_allele.len() == 1 {
            continue;
        }
        let Some(t) = targets.get(av.target_id as usize) else {
            continue;
        };
        if av.pos < t.padded_start {
            continue;
        }
        let local = av.pos - t.padded_start;
        if local >= t.seq_len {
            continue;
        }
        let tile = local / ACTIVE_TILE_BP;
        let win_s = (tile * ACTIVE_TILE_BP).saturating_sub(80);
        let win_e = ((tile + 1) * ACTIVE_TILE_BP + 160).min(t.seq_len);
        if win_e <= win_s + 40 || local < win_s {
            continue;
        }
        let rel = (local - win_s) as usize;
        let del_end = rel + av.ref_allele.len();
        let win_len = (win_e - win_s) as usize;
        if del_end > win_len {
            continue;
        }
        let mut ref_win = Vec::with_capacity(win_len);
        idx.unpack_target_slice(av.target_id, win_s, win_len, &mut ref_win);
        let mut alt_hap = Vec::with_capacity(win_len + av.alt_allele.len());
        alt_hap.extend_from_slice(&ref_win[..rel]);
        alt_hap.extend_from_slice(&av.alt_allele);
        alt_hap.extend_from_slice(&ref_win[del_end..]);
        probes.push(TumorHaplotypeProbe {
            target_id: av.target_id,
            win_s,
            win_e,
            alt_hap,
        });
    }
    probes.sort_unstable_by(|a, b| {
        (a.target_id, a.win_s, a.win_e, &a.alt_hap).cmp(&(b.target_id, b.win_s, b.win_e, &b.alt_hap))
    });
    probes.dedup();
    probes
}

/// Collection of triggered active tiles across all targets during streaming.
pub struct ActiveRegionCollector {
    pub tiles: FxHashMap<(u32, u32), ActiveTileBuffer>,
    pub target_arena_bytes: FxHashMap<u32, usize>,
    pub total_arena_bytes: usize,
    /// Configurable hard ceiling on global active-region arena bytes (default `MAX_GLOBAL_ARENA_BYTES`).
    pub max_global_bytes: usize,
    /// Number of cold tiles deterministically evicted to relieve arena pressure.
    pub arena_evicted_tiles: u64,
    /// Number of event/forced reads dropped because the global arena remained saturated even after eviction.
    pub arena_dropped_reads: u64,
    /// Optional forced `(target_id, tile_idx)` set populated from Tumor haplotype probes in
    /// `spurfowl somatic` so Matched Normal buffers reads even when linear alignment shows 0 indels.
    pub forced_tiles: FxHashSet<(u32, u32)>,
    /// Starting `target_id` represented by `tile_bit_offsets[0]` (`0` for whole-index collectors,
    /// `target_start` for target-sharded collectors).
    tile_bit_target_base: u32,
    /// Per-target starting bit offset into `active_tile_bitmap` (`len == shard_targets + 1` when
    /// constructed with an index, empty otherwise).
    tile_bit_offsets: Vec<u32>,
    /// Compact 1-bit-per-tile (~71 KB on human WES) monotonic presence bitmap for `tiles ∪ forced_tiles`,
    /// allowing `record_supporting_ref_read` to skip ~90% of HashMap lookups on clean reads.
    active_tile_bitmap: Vec<u8>,
    /// Deterministic throttle counter preventing repeated full-map eviction scans when genuinely saturated.
    eviction_cooldown: u32,
    /// Sticky flag flipped once deep-intronic padding tiles have been evicted under arena pressure,
    /// reserving the global arena exclusively for core/splice-flank and forced verification tiles.
    intronic_deprioritized: bool,
}

impl Default for ActiveRegionCollector {
    fn default() -> Self {
        Self {
            tiles: FxHashMap::default(),
            target_arena_bytes: FxHashMap::default(),
            total_arena_bytes: 0,
            max_global_bytes: MAX_GLOBAL_ARENA_BYTES,
            arena_evicted_tiles: 0,
            arena_dropped_reads: 0,
            forced_tiles: FxHashSet::default(),
            tile_bit_target_base: 0,
            tile_bit_offsets: Vec::new(),
            active_tile_bitmap: Vec::new(),
            eviction_cooldown: 0,
            intronic_deprioritized: false,
        }
    }
}

impl ActiveRegionCollector {
    /// Create a collector pre-seeded with forced tiles overlapping `probes`.
    pub fn with_forced_probes(probes: &[TumorHaplotypeProbe]) -> Self {
        Self::with_forced_probes_and_limit(probes, MAX_GLOBAL_ARENA_BYTES)
    }

    /// Create a collector with forced tiles and an explicit global arena byte ceiling.
    pub fn with_forced_probes_and_limit(
        probes: &[TumorHaplotypeProbe],
        max_global_bytes: usize,
    ) -> Self {
        let mut forced_tiles = FxHashSet::default();
        for p in probes {
            if p.win_e > p.win_s {
                let t_s = p.win_s / ACTIVE_TILE_BP;
                let t_e = p.win_e.saturating_sub(1) / ACTIVE_TILE_BP;
                for tidx in t_s..=t_e {
                    forced_tiles.insert((p.target_id, tidx));
                }
            }
        }
        Self {
            forced_tiles,
            max_global_bytes: max_global_bytes.max(1024 * 1024),
            ..Self::default()
        }
    }

    /// Create a collector with a compact L1/L2-resident `active_tile_bitmap` sized to `idx`,
    /// forced tiles overlapping `probes`, and an explicit global arena byte ceiling.
    pub fn with_index_forced_probes_and_limit(
        idx: &MmapIndex,
        probes: &[TumorHaplotypeProbe],
        max_global_bytes: usize,
    ) -> Self {
        Self::with_index_target_range_forced_probes_and_limit(
            idx,
            0,
            idx.targets().len(),
            probes,
            max_global_bytes.max(1024 * 1024),
        )
    }

    /// Create a target-sharded collector scoped to `target_id in [target_start, target_end)`,
    /// storing only bitmap bits and forced tiles for that disjoint target slice.
    pub fn with_index_target_range_forced_probes_and_limit(
        idx: &MmapIndex,
        target_start: usize,
        target_end: usize,
        probes: &[TumorHaplotypeProbe],
        max_shard_bytes: usize,
    ) -> Self {
        let targets = idx.targets();
        let t_s = target_start.min(targets.len());
        let t_e = target_end.clamp(t_s, targets.len());
        let mut forced_tiles = FxHashSet::default();
        for p in probes {
            let tid = p.target_id as usize;
            if tid >= t_s && tid < t_e && p.win_e > p.win_s {
                let tile_s = p.win_s / ACTIVE_TILE_BP;
                let tile_e = p.win_e.saturating_sub(1) / ACTIVE_TILE_BP;
                for tidx in tile_s..=tile_e {
                    forced_tiles.insert((p.target_id, tidx));
                }
            }
        }
        let mut offsets = Vec::with_capacity((t_e - t_s) + 1);
        let mut total_bits = 0u32;
        for t in &targets[t_s..t_e] {
            offsets.push(total_bits);
            let n_tiles = (t.seq_len / ACTIVE_TILE_BP).saturating_add(1);
            total_bits = total_bits.saturating_add(n_tiles);
        }
        offsets.push(total_bits);
        let mut bitmap = vec![0u8; (total_bits as usize).div_ceil(8)];
        for &(tid, tidx) in &forced_tiles {
            let tu = (tid as usize).saturating_sub(t_s);
            if tu + 1 < offsets.len() {
                let b = offsets[tu] as usize + tidx as usize;
                if b < offsets[tu + 1] as usize {
                    bitmap[b >> 3] |= 1u8 << (b & 7);
                }
            }
        }
        Self {
            forced_tiles,
            max_global_bytes: max_shard_bytes.max(128 * 1024),
            tile_bit_target_base: t_s as u32,
            tile_bit_offsets: offsets,
            active_tile_bitmap: bitmap,
            ..Self::default()
        }
    }

    /// Deterministically merge target-disjoint sharded collectors in shard order into a single
    /// collector ready for `assemble_all_active_regions_with_probes`.
    pub fn merge_disjoint_shards(shards: Vec<Self>) -> Self {
        if shards.is_empty() {
            return Self::default();
        }
        if shards.len() == 1 {
            return shards.into_iter().next().unwrap();
        }
        let total_tiles: usize = shards.iter().map(|s| s.tiles.len()).sum();
        let total_targets: usize = shards.iter().map(|s| s.target_arena_bytes.len()).sum();
        let total_forced: usize = shards.iter().map(|s| s.forced_tiles.len()).sum();
        let mut merged = Self {
            tiles: FxHashMap::with_capacity_and_hasher(total_tiles, Default::default()),
            target_arena_bytes: FxHashMap::with_capacity_and_hasher(
                total_targets,
                Default::default(),
            ),
            forced_tiles: FxHashSet::with_capacity_and_hasher(total_forced, Default::default()),
            max_global_bytes: shards
                .iter()
                .fold(0usize, |acc, s| acc.saturating_add(s.max_global_bytes)),
            ..Self::default()
        };
        for s in shards {
            merged.tiles.extend(s.tiles);
            merged.target_arena_bytes.extend(s.target_arena_bytes);
            merged.forced_tiles.extend(s.forced_tiles);
            merged.total_arena_bytes = merged.total_arena_bytes.saturating_add(s.total_arena_bytes);
            merged.arena_evicted_tiles =
                merged.arena_evicted_tiles.saturating_add(s.arena_evicted_tiles);
            merged.arena_dropped_reads =
                merged.arena_dropped_reads.saturating_add(s.arena_dropped_reads);
        }
        merged
    }

    #[inline]
    fn tile_bit_idx(&self, target_id: u32, tile_idx: u32) -> Option<usize> {
        let tid = target_id.checked_sub(self.tile_bit_target_base)? as usize;
        if tid + 1 >= self.tile_bit_offsets.len() {
            return None;
        }
        let base = self.tile_bit_offsets[tid] as usize;
        let next = self.tile_bit_offsets[tid + 1] as usize;
        let b = base + tile_idx as usize;
        if b < next { Some(b) } else { None }
    }

    #[inline]
    fn mark_tile_active(&mut self, target_id: u32, tile_idx: u32) {
        if let Some(b) = self.tile_bit_idx(target_id, tile_idx) {
            self.active_tile_bitmap[b >> 3] |= 1u8 << (b & 7);
        }
    }

    #[inline]
    fn is_tile_potentially_active(&self, target_id: u32, tile_idx: u32) -> bool {
        match self.tile_bit_idx(target_id, tile_idx) {
            Some(b) => ((self.active_tile_bitmap[b >> 3] >> (b & 7)) & 1) != 0,
            None => true,
        }
    }

    /// Fast O(1) check whether any active/forced tile overlaps `[local_start, local_start + ref_len)`.
    #[inline]
    pub fn may_need_supporting_ref_read(&self, target_id: u32, local_start: u32, ref_len: u32) -> bool {
        let t_start = local_start / ACTIVE_TILE_BP;
        let t_end = (local_start + ref_len.saturating_sub(1)) / ACTIVE_TILE_BP;
        for tile_idx in t_start..=t_end {
            if self.is_tile_potentially_active(target_id, tile_idx) {
                return true;
            }
        }
        false
    }

    fn evict_matching(&mut self, pred: impl Fn(&ActiveTileBuffer) -> bool) {
        for (&(tid, tidx), buf) in &mut self.tiles {
            if buf.arena.is_empty() || self.forced_tiles.contains(&(tid, tidx)) {
                continue;
            }
            if pred(buf) {
                let freed = buf.arena.len();
                buf.reads.clear();
                buf.reads.shrink_to_fit();
                buf.arena.clear();
                buf.arena.shrink_to_fit();
                buf.dead_arena_bytes = 0;
                buf.ref_reads_stored = 0;
                buf.was_evicted = true;
                self.total_arena_bytes = self.total_arena_bytes.saturating_sub(freed);
                self.arena_evicted_tiles += 1;
                if let Some(tb) = self.target_arena_bytes.get_mut(&tid) {
                    *tb = tb.saturating_sub(freed);
                }
            }
        }
    }

    /// Deterministically reclaim arena memory from deep-intronic padding and cold/singleton tiles
    /// when `total_arena_bytes` approaches `max_global_bytes`, preserving `event_reads`,
    /// `total_tile_reads`, and `cigar_hints` while freeing read payloads so wide/ultra-deep
    /// (`150-300x`) WES never starves core coding or canonical splice-flank active tiles.
    /// Every pass evicts all tiles matching a pure predicate, so eviction is 100% order-independent
    /// and bitwise-deterministic across `-t 1 == -t 4 == -t 8`.
    pub(crate) fn maybe_evict_cold_tiles(&mut self, max_global_bytes: usize) {
        // Proactive tier: once arena reaches >=75% full, reclaim all deep-intronic padding tiles
        // (`!is_core_or_splice`) first so core exons and ±25 bp splice flanks keep full headroom.
        if !self.intronic_deprioritized && self.total_arena_bytes * 100 >= max_global_bytes * 75 {
            self.evict_matching(|b| !b.is_core_or_splice);
            self.intronic_deprioritized = true;
            if self.total_arena_bytes < max_global_bytes {
                return;
            }
        }
        if self.total_arena_bytes < max_global_bytes {
            return;
        }
        if self.eviction_cooldown > 0 {
            self.eviction_cooldown -= 1;
            return;
        }

        // Pass 1: Evict any remaining non-core deep-intronic padding tiles.
        self.evict_matching(|b| !b.is_core_or_splice);
        // Pass 2: If still >=80% full, evict 1-read singleton noise tiles (cannot assemble variants).
        if self.total_arena_bytes * 100 >= max_global_bytes * 80 {
            self.evict_matching(|b| b.event_reads <= 1);
        }
        // Pass 3: If still >=85% full, evict <2.0% event-rate noise tiles at deep coverage.
        if self.total_arena_bytes * 100 >= max_global_bytes * 85 {
            self.evict_matching(|b| {
                (b.event_reads <= 2 && b.total_tile_reads >= 80)
                    || (b.total_tile_reads >= 60 && b.event_reads.saturating_mul(50) < b.total_tile_reads)
            });
        }
        // Pass 4: If still >=90% full, evict <3.3% event-rate noise tiles at deep coverage.
        if self.total_arena_bytes * 100 >= max_global_bytes * 90 {
            self.evict_matching(|b| {
                b.total_tile_reads >= 100 && b.event_reads.saturating_mul(30) < b.total_tile_reads
            });
        }
        // Pass 5: If still >=92% full on ultra-deep (>=150x) WES, evict <5.0% noise tiles.
        if self.total_arena_bytes * 100 >= max_global_bytes * 92 {
            self.evict_matching(|b| {
                b.total_tile_reads >= 150 && b.event_reads.saturating_mul(20) < b.total_tile_reads
            });
        }

        // If we reclaimed little memory, wait EVICTION_COOLDOWN_WRITES blocked writes before scanning again.
        if self.total_arena_bytes * 100 >= max_global_bytes * 90 {
            self.eviction_cooldown = EVICTION_COOLDOWN_WRITES;
        }
    }
}

/// Returns `true` if a soft-clipped tail is NovaSeq poly-G/poly-C dark-cycle noise or
/// Illumina TruSeq/Nextera adapter read-through (should NOT trigger active-region assembly).
#[inline]
fn is_adapter_or_polyg_clip(tail: &[u8]) -> bool {
    let n = tail.len();
    if n < 6 {
        return false;
    }
    if n >= 8 {
        let g_cnt = tail.iter().filter(|&&b| b == b'G').count();
        let c_cnt = tail.iter().filter(|&&b| b == b'C').count();
        // NovaSeq dark-cycle poly-G/poly-C tails are >=83.3% homopolymer G or C;
        // requiring >=83.3% over >=8 bp avoids clipping genuine GC-rich coding exons.
        if g_cnt * 6 >= n * 5 || c_cnt * 6 >= n * 5 {
            return true;
        }
    }
    memchr::memmem::find(tail, b"AGATCGGA").is_some()
        || memchr::memmem::find(tail, b"TCCGATCT").is_some()
        || memchr::memmem::find(tail, b"CTGTCTCT").is_some()
        || memchr::memmem::find(tail, b"AGAGACAG").is_some()
}

/// Returns `true` if a soft-clipped tail has mean Phred >= 18 (rejecting low-quality 3' sequencing
/// tails while preserving genuine high-BQ ITDs, medium/large indels, and structural breakpoints).
#[inline]
fn is_high_qual_clip_tail(qual_tail: &[u8]) -> bool {
    if qual_tail.is_empty() {
        return false;
    }
    let q_sum: usize = qual_tail.iter().map(|&q| q.saturating_sub(33) as usize).sum();
    q_sum >= qual_tail.len() * 18
}

impl ActiveRegionCollector {
    /// Record an aligned read that carries an indel, interior soft-clip, or clustered mismatch,
    /// treating all events as core-priority.
    #[allow(clippy::too_many_arguments)]
    pub fn record_event_read(
        &mut self,
        frag_id: u32,
        target_len: u32,
        aln: &ReadAlignment,
        seq_fwd_ref: &[u8],
        qual_fwd_ref: &[u8],
        is_f1r2: bool,
        is_paired: bool,
        clustered_mm_local: Option<u32>,
    ) {
        self.record_event_read_prioritized(
            frag_id,
            target_len,
            aln,
            seq_fwd_ref,
            qual_fwd_ref,
            is_f1r2,
            is_paired,
            clustered_mm_local,
            |_| true,
        );
    }

    /// Record an aligned read that carries an indel, interior soft-clip, or clustered mismatch,
    /// keying by the actual **event coordinate** and prioritizing core exons + canonical splice
    /// flanks (`is_core_at(event_pos)`) over deep-intronic padding under arena pressure.
    #[allow(clippy::too_many_arguments)]
    pub fn record_event_read_prioritized(
        &mut self,
        frag_id: u32,
        target_len: u32,
        aln: &ReadAlignment,
        seq_fwd_ref: &[u8],
        qual_fwd_ref: &[u8],
        is_f1r2: bool,
        is_paired: bool,
        clustered_mm_local: Option<u32>,
        is_core_at: impl FnOnce(u32) -> bool,
    ) {
        // Low-MAPQ (<12) paralog/multimapper reads cannot pass variant MAPQ filters (>=35) and
        // must not flood active-region assembly tiles (still preserve forced matched-normal tiles).
        if aln.mapq < 12 {
            if !self.forced_tiles.is_empty() {
                self.record_supporting_ref_read(
                    frag_id,
                    aln,
                    seq_fwd_ref,
                    qual_fwd_ref,
                    is_f1r2,
                    is_paired,
                );
            }
            return;
        }
        let interior_left_clip = aln.left_clip >= 6
            && aln.local_start > 5
            && (aln.left_clip as usize) <= seq_fwd_ref.len()
            && !is_adapter_or_polyg_clip(&seq_fwd_ref[..aln.left_clip as usize])
            && is_high_qual_clip_tail(&qual_fwd_ref[..aln.left_clip as usize]);
        let interior_right_clip = aln.right_clip >= 6
            && (aln.local_start + aln.ref_len + 5) < target_len
            && (aln.right_clip as usize) <= seq_fwd_ref.len()
            && !is_adapter_or_polyg_clip(
                &seq_fwd_ref[seq_fwd_ref.len() - aln.right_clip as usize..],
            )
            && is_high_qual_clip_tail(
                &qual_fwd_ref[qual_fwd_ref.len() - aln.right_clip as usize..],
            );
        let has_interior_clip = interior_left_clip || interior_right_clip;
        if aln.indels == 0 && !has_interior_clip && clustered_mm_local.is_none() {
            if !self.forced_tiles.is_empty() {
                self.record_supporting_ref_read(
                    frag_id,
                    aln,
                    seq_fwd_ref,
                    qual_fwd_ref,
                    is_f1r2,
                    is_paired,
                );
            }
            return;
        }

        // Determine primary event coordinate inside `target_id`.
        // Require CIGAR indels to be strictly interior (>=8 bp from both aligned ends of the read,
        // excluding leading/trailing SoftClips) so terminal alignment artifacts (e.g., 3-5 bp inline
        // duplex UMIs, adapter stubs, or SoftClip+tip-indel edge noise) never flood the arena.
        let mut event_pos = clustered_mm_local.unwrap_or(aln.local_start + aln.ref_len / 2);
        let mut has_interior_indel = false;
        let mut extracted_hints: smallvec::SmallVec<[CigarIndelHint; 2]> = smallvec::SmallVec::new();
        if aln.indels > 0 {
            let mut r_off = aln.local_start;
            let mut q_off = 0usize;
            let mut aln_q_off = 0usize;
            let q_len = seq_fwd_ref.len();
            let aln_q_len = q_len
                .saturating_sub(aln.left_clip as usize)
                .saturating_sub(aln.right_clip as usize);
            for &op in &aln.cigar {
                match op {
                    CigarOp::SoftClip(n) => q_off += n as usize,
                    CigarOp::Match(n) => {
                        r_off += n as u32;
                        q_off += n as usize;
                        aln_q_off += n as usize;
                    }
                    CigarOp::Ins(n) => {
                        let nu = n as usize;
                        if aln_q_off >= 8 && aln_q_off + nu + 8 <= aln_q_len {
                            has_interior_indel = true;
                            event_pos = r_off;
                            if q_off + nu <= q_len {
                                extracted_hints.push(CigarIndelHint {
                                    local_pos: r_off,
                                    ref_del_len: 0,
                                    ins_seq: seq_fwd_ref[q_off..q_off + nu].to_vec(),
                                });
                            }
                        }
                        q_off += nu;
                        aln_q_off += nu;
                    }
                    CigarOp::Del(n) => {
                        if aln_q_off >= 8 && aln_q_off + 8 <= aln_q_len {
                            has_interior_indel = true;
                            event_pos = r_off;
                            extracted_hints.push(CigarIndelHint {
                                local_pos: r_off,
                                ref_del_len: n,
                                ins_seq: Vec::new(),
                            });
                        }
                        r_off += n as u32;
                    }
                }
            }
        }
        if !has_interior_indel {
            if interior_left_clip {
                event_pos = aln.local_start;
            } else if interior_right_clip {
                event_pos = aln.local_start + aln.ref_len;
            } else if clustered_mm_local.is_none() {
                // Only terminal tip indels (<8 bp from read end) — treat as normal supporting read.
                self.record_supporting_ref_read(
                    frag_id,
                    aln,
                    seq_fwd_ref,
                    qual_fwd_ref,
                    is_f1r2,
                    is_paired,
                );
                return;
            }
        }

        if self.total_arena_bytes >= self.max_global_bytes
            || (!self.intronic_deprioritized
                && self.total_arena_bytes * 100 >= self.max_global_bytes * 75)
        {
            self.maybe_evict_cold_tiles(self.max_global_bytes);
        }

        let tile_idx = event_pos / ACTIVE_TILE_BP;
        let is_forced = !self.forced_tiles.is_empty()
            && self.forced_tiles.contains(&(aln.target_id, tile_idx));
        let event_is_core = is_forced || is_core_at(event_pos);
        let allow_intronic = !self.intronic_deprioritized
            && self.total_arena_bytes * 100 < self.max_global_bytes * 65;

        self.mark_tile_active(aln.target_id, tile_idx);
        let entry = self.tiles.entry((aln.target_id, tile_idx)).or_default();
        if event_is_core {
            entry.is_core_or_splice = true;
        }
        entry.event_reads += 1;
        entry.total_tile_reads += 1;

        for hint in extracted_hints {
            if entry.cigar_hints.contains_key(&hint)
                || entry.cigar_hints.len() < MAX_CIGAR_HINTS_PER_TILE
            {
                *entry.cigar_hints.entry(hint).or_insert(0) += 1;
            }
        }

        let is_low_rate_noise = !is_forced
            && self.total_arena_bytes * 100 >= self.max_global_bytes * 50
            && entry.total_tile_reads >= 100
            && entry.event_reads.saturating_mul(50) < entry.total_tile_reads;
        let allow_payload = (entry.is_core_or_splice || allow_intronic) && !is_low_rate_noise;
        let tgt_bytes = self.target_arena_bytes.get(&aln.target_id).copied().unwrap_or(0);
        let event_stored = entry.reads.len() - entry.ref_reads_stored as usize;
        if allow_payload
            && event_stored < MAX_EVENT_READS_PER_TILE
            && tgt_bytes < MAX_TARGET_ARENA_BYTES
            && self.total_arena_bytes < self.max_global_bytes
        {
            let added = entry.push_read(
                frag_id,
                tile_idx.min(u16::MAX as u32) as u16,
                aln.local_start,
                seq_fwd_ref,
                qual_fwd_ref,
                aln.mapq,
                aln.is_rc,
                is_f1r2,
                is_paired,
                true,
                aln.left_clip,
                aln.right_clip,
            );
            *self.target_arena_bytes.entry(aln.target_id).or_insert(0) += added;
            self.total_arena_bytes += added;
        } else if allow_payload && event_stored >= MAX_EVENT_READS_PER_TILE {
            let delta = entry.reservoir_replace_read(
                frag_id,
                tile_idx.min(u16::MAX as u32) as u16,
                aln.local_start,
                seq_fwd_ref,
                qual_fwd_ref,
                aln.mapq,
                aln.is_rc,
                is_f1r2,
                is_paired,
                true,
                aln.left_clip,
                aln.right_clip,
                Some(true),
            );
            if delta > 0 {
                let d = delta as usize;
                *self.target_arena_bytes.entry(aln.target_id).or_insert(0) += d;
                self.total_arena_bytes += d;
            } else if delta < 0 {
                let d = (-delta) as usize;
                if let Some(tb) = self.target_arena_bytes.get_mut(&aln.target_id) {
                    *tb = tb.saturating_sub(d);
                }
                self.total_arena_bytes = self.total_arena_bytes.saturating_sub(d);
            }
        } else if allow_payload
            && event_stored < MAX_EVENT_READS_PER_TILE
            && tgt_bytes < MAX_TARGET_ARENA_BYTES
            && self.total_arena_bytes >= self.max_global_bytes
        {
            self.arena_dropped_reads += 1;
        }
        // If forced tumor-probe tiles exist on this target, also buffer on any other overlapped forced tile!
        if !self.forced_tiles.is_empty() {
            let t_start = aln.local_start / ACTIVE_TILE_BP;
            let t_end = (aln.local_start + aln.ref_len.saturating_sub(1)) / ACTIVE_TILE_BP;
            for other_tile in t_start..=t_end {
                if other_tile != tile_idx && self.forced_tiles.contains(&(aln.target_id, other_tile)) {
                    let tgt_b = self.target_arena_bytes.get(&aln.target_id).copied().unwrap_or(0);
                    let f_entry = self.tiles.entry((aln.target_id, other_tile)).or_default();
                    f_entry.total_tile_reads += 1;
                    if f_entry.reads.len() < MAX_FORCED_READS_PER_TILE
                        && tgt_b < MAX_TARGET_ARENA_BYTES
                        && self.total_arena_bytes < self.max_global_bytes
                    {
                        let added = f_entry.push_read(
                            frag_id,
                            other_tile.min(u16::MAX as u32) as u16,
                            aln.local_start,
                            seq_fwd_ref,
                            qual_fwd_ref,
                            aln.mapq,
                            aln.is_rc,
                            is_f1r2,
                            is_paired,
                            false,
                            aln.left_clip,
                            aln.right_clip,
                        );
                        f_entry.ref_reads_stored += 1;
                        *self.target_arena_bytes.entry(aln.target_id).or_insert(0) += added;
                        self.total_arena_bytes += added;
                    } else if f_entry.reads.len() < MAX_FORCED_READS_PER_TILE
                        && tgt_b < MAX_TARGET_ARENA_BYTES
                        && self.total_arena_bytes >= self.max_global_bytes
                    {
                        self.arena_dropped_reads += 1;
                    }
                }
            }
        }
    }

    /// Attach clean supporting reference reads to ANY tile overlapped by `aln` that has already
    /// reached `event_reads >= 2` (or is in `forced_tiles` for matched-normal verification!).
    #[allow(clippy::too_many_arguments)]
    pub fn record_supporting_ref_read(
        &mut self,
        frag_id: u32,
        aln: &ReadAlignment,
        seq_fwd_ref: &[u8],
        qual_fwd_ref: &[u8],
        is_f1r2: bool,
        is_paired: bool,
    ) {
        let t_start = aln.local_start / ACTIVE_TILE_BP;
        let t_end = (aln.local_start + aln.ref_len.saturating_sub(1)) / ACTIVE_TILE_BP;
        for tile_idx in t_start..=t_end {
            if !self.is_tile_potentially_active(aln.target_id, tile_idx) {
                continue;
            }
            let is_forced = !self.forced_tiles.is_empty()
                && self.forced_tiles.contains(&(aln.target_id, tile_idx));
            if is_forced {
                if self.total_arena_bytes >= self.max_global_bytes
                    || (!self.intronic_deprioritized
                        && self.total_arena_bytes * 100 >= self.max_global_bytes * 75)
                {
                    self.maybe_evict_cold_tiles(self.max_global_bytes);
                }
                let tgt_bytes = self.target_arena_bytes.get(&aln.target_id).copied().unwrap_or(0);
                let entry = self.tiles.entry((aln.target_id, tile_idx)).or_default();
                entry.is_core_or_splice = true;
                entry.total_tile_reads += 1;
                if entry.reads.len() < MAX_FORCED_READS_PER_TILE
                    && tgt_bytes < MAX_TARGET_ARENA_BYTES
                    && self.total_arena_bytes < self.max_global_bytes
                {
                    let added = entry.push_read(
                        frag_id,
                        tile_idx.min(u16::MAX as u32) as u16,
                        aln.local_start,
                        seq_fwd_ref,
                        qual_fwd_ref,
                        aln.mapq,
                        aln.is_rc,
                        is_f1r2,
                        is_paired,
                        false,
                        aln.left_clip,
                        aln.right_clip,
                    );
                    entry.ref_reads_stored += 1;
                    *self.target_arena_bytes.entry(aln.target_id).or_insert(0) += added;
                    self.total_arena_bytes += added;
                } else if entry.reads.len() < MAX_FORCED_READS_PER_TILE
                    && tgt_bytes < MAX_TARGET_ARENA_BYTES
                    && self.total_arena_bytes >= self.max_global_bytes
                {
                    self.arena_dropped_reads += 1;
                }
            } else if let Some(entry) = self.tiles.get_mut(&(aln.target_id, tile_idx)) {
                entry.total_tile_reads += 1;
                // Gate supporting REF-read buffering on genuine multi-read event support (>=3 events
                // and >=3.3% local event fraction) AND core/splice priority under arena pressure
                // so deep-intronic/1%-noise tiles never flood the active-region arena!
                let allow_intronic = !self.intronic_deprioritized
                    && self.total_arena_bytes * 100 < self.max_global_bytes * 65;
                let is_low_rate_noise = self.total_arena_bytes * 100 >= self.max_global_bytes * 50
                    && entry.total_tile_reads >= 100
                    && entry.event_reads.saturating_mul(50) < entry.total_tile_reads;
                let allow_payload = (entry.is_core_or_splice || allow_intronic) && !is_low_rate_noise;
                let ref_worthy = entry.event_reads >= 3
                    && entry.event_reads.saturating_mul(30) >= entry.total_tile_reads;
                if allow_payload
                    && ref_worthy
                    && (entry.ref_reads_stored as usize) < MAX_REF_READS_PER_TILE
                    && self.total_arena_bytes < self.max_global_bytes
                {
                    let tgt_bytes = self.target_arena_bytes.get(&aln.target_id).copied().unwrap_or(0);
                    if tgt_bytes < MAX_TARGET_ARENA_BYTES {
                        let added = entry.push_read(
                            frag_id,
                            tile_idx.min(u16::MAX as u32) as u16,
                            aln.local_start,
                            seq_fwd_ref,
                            qual_fwd_ref,
                            aln.mapq,
                            aln.is_rc,
                            is_f1r2,
                            is_paired,
                            false,
                            aln.left_clip,
                            aln.right_clip,
                        );
                        entry.ref_reads_stored += 1;
                        *self.target_arena_bytes.entry(aln.target_id).or_insert(0) += added;
                        self.total_arena_bytes += added;
                    }
                } else if allow_payload
                    && ref_worthy
                    && (entry.ref_reads_stored as usize) >= MAX_REF_READS_PER_TILE
                {
                    let delta = entry.reservoir_replace_read(
                        frag_id,
                        tile_idx.min(u16::MAX as u32) as u16,
                        aln.local_start,
                        seq_fwd_ref,
                        qual_fwd_ref,
                        aln.mapq,
                        aln.is_rc,
                        is_f1r2,
                        is_paired,
                        false,
                        aln.left_clip,
                        aln.right_clip,
                        Some(false),
                    );
                    if delta > 0 {
                        let d = delta as usize;
                        *self.target_arena_bytes.entry(aln.target_id).or_insert(0) += d;
                        self.total_arena_bytes += d;
                    } else if delta < 0 {
                        let d = (-delta) as usize;
                        if let Some(tb) = self.target_arena_bytes.get_mut(&aln.target_id) {
                            *tb = tb.saturating_sub(d);
                        }
                        self.total_arena_bytes = self.total_arena_bytes.saturating_sub(d);
                    }
                }
            }
        }
    }
}

/// One assembled & joint Pair-HMM-verified variant event (indel, MNV, complex delins, ITD, or
/// phased/clustered SNV inside an active region).
#[derive(Clone, Debug)]
pub struct AssembledVariant {
    pub chrom_id: u32,
    pub target_id: u32,
    pub pos: u32,
    pub ref_allele: Vec<u8>,
    pub alt_allele: Vec<u8>,
    pub alt_count: u32,
    pub ref_count_local: u32,
    /// Unscaled raw fragment counts for Fisher strand / orientation bias tests.
    pub alt_fwd: u32,
    pub alt_rev: u32,
    pub alt_f1r2: u32,
    pub alt_f2r1: u32,
    pub bq_sum: u64,
    pub mapq_sum: u64,
    pub haplotype_lod: f64,
    pub is_itd: bool,
    /// Diploid haplotype-pair MAP genotype code (`0` = unset, `1` = `0/1`, `2` = `1/1`, `3` = `1/2` compound-het).
    pub diploid_gt_code: u8,
    /// Diploid haplotype-pair Phred genotype quality (`0..=99`).
    pub diploid_gq: u16,
    /// Diploid haplotype-pair Phred variant quality (`0.0..=999.0`).
    pub diploid_qual: f32,
}

/// Reusable per-thread Pair-HMM DP + DBG + fragment-likelihood scratch buffers & LUTs.
pub struct PairHmmScratch {
    cur_m: Vec<f64>,
    cur_i: Vec<f64>,
    cur_d: Vec<f64>,
    prev_m: Vec<f64>,
    prev_i: Vec<f64>,
    prev_d: Vec<f64>,
    p_match: [f64; 64],
    p_mismatch: [f64; 64],
    p_match_f32: [f32; 64],
    p_mismatch_f32: [f32; 64],
    ln_match: [f64; 64],
    dbg_kmer_cnt: FxHashMap<u64, u32>,
    dbg_adj: FxHashMap<u64, [u32; 4]>,
    dbg_visited: FxHashSet<u64>,
    dbg_cur_seq: Vec<u8>,
    frag_ref_w: Vec<(f64, f64)>,
    frag_alt_lls: Vec<f64>,
    dip_d_mat: Vec<f64>,
}

impl Default for PairHmmScratch {
    fn default() -> Self {
        Self::new()
    }
}

impl PairHmmScratch {
    pub fn new() -> Self {
        let mut p_match = [0.0f64; 64];
        let mut p_mismatch = [0.0f64; 64];
        let mut p_match_f32 = [0.0f32; 64];
        let mut p_mismatch_f32 = [0.0f32; 64];
        let mut ln_match = [0.0f64; 64];
        for q in 0..64usize {
            let qp = (q as u8).clamp(6, 42) as f64;
            let eps = 10f64.powf(-qp / 10.0);
            p_match[q] = 1.0 - eps;
            p_mismatch[q] = eps / 3.0;
            p_match_f32[q] = (1.0 - eps) as f32;
            p_mismatch_f32[q] = (eps / 3.0) as f32;
            ln_match[q] = (1.0 - eps).ln();
        }
        Self {
            cur_m: Vec::with_capacity(192),
            cur_i: Vec::with_capacity(192),
            cur_d: Vec::with_capacity(192),
            prev_m: Vec::with_capacity(192),
            prev_i: Vec::with_capacity(192),
            prev_d: Vec::with_capacity(192),
            p_match,
            p_mismatch,
            p_match_f32,
            p_mismatch_f32,
            ln_match,
            dbg_kmer_cnt: FxHashMap::default(),
            dbg_adj: FxHashMap::default(),
            dbg_visited: FxHashSet::default(),
            dbg_cur_seq: Vec::with_capacity(1024),
            frag_ref_w: Vec::with_capacity(256),
            frag_alt_lls: Vec::with_capacity(2048),
            dip_d_mat: Vec::with_capacity(2304),
        }
    }
}

/// Left-align a CIGAR indel hint `(local_pos, ref_del_len, ins_seq)` against the target sequence
/// so `normal_indel_hints` match Pair-HMM left-aligned VCF coordinates even inside long homopolymers/STRs!
fn left_align_cigar_hint_pos(idx: &MmapIndex, target_id: u32, h: &CigarIndelHint) -> u32 {
    let target = &idx.targets()[target_id as usize];
    let t_len = target.seq_len as usize;

    if h.ref_del_len > 0 && h.ins_seq.is_empty() {
        let mut r_s = (h.local_pos as usize).min(t_len);
        let mut r_e = (r_s + h.ref_del_len as usize).min(t_len);
        while r_s > 0 && r_e > r_s {
            let prev = idx.target_base(target_id, (r_s - 1) as u32);
            let last = idx.target_base(target_id, (r_e - 1) as u32);
            if prev == last {
                r_s -= 1;
                r_e -= 1;
            } else {
                break;
            }
        }
        r_s.saturating_sub(1) as u32
    } else if h.ref_del_len == 0 && !h.ins_seq.is_empty() {
        let mut pos = (h.local_pos as usize).min(t_len);
        let mut ins = h.ins_seq.clone();
        while pos > 0 && !ins.is_empty() {
            let prev = idx.target_base(target_id, (pos - 1) as u32);
            if prev == *ins.last().unwrap() {
                pos -= 1;
                let last = ins.pop().unwrap();
                ins.insert(0, last);
            } else {
                break;
            }
        }
        pos.saturating_sub(1) as u32
    } else {
        h.local_pos
    }
}

/// Run deterministic local haplotype assembly & joint multi-haplotype Pair-HMM scoring across all
/// triggered active regions in parallel, returning `(assembled_variants, normal_indel_hints)` and
/// dropping all read arenas immediately.
pub fn assemble_all_active_regions(
    idx: &MmapIndex,
    collector: ActiveRegionCollector,
    min_event_reads: u32,
) -> (Vec<AssembledVariant>, FxHashMap<NormalIndelHintKey, u32>) {
    let (vars, hints, _) =
        assemble_all_active_regions_with_probes(idx, collector, min_event_reads, false, &[]);
    (vars, hints)
}

/// Full active-region assembly with optional tumor haplotype probe export (`collect_probes`) and
/// Mutect2-style matched-normal Pair-HMM verification against injected `forced_probes`.
pub fn assemble_all_active_regions_with_probes(
    idx: &MmapIndex,
    collector: ActiveRegionCollector,
    min_event_reads: u32,
    collect_probes: bool,
    forced_probes: &[TumorHaplotypeProbe],
) -> (
    Vec<AssembledVariant>,
    FxHashMap<NormalIndelHintKey, u32>,
    Vec<TumorHaplotypeProbe>,
) {
    // 0. If matched-normal forced tumor-haplotype probes were supplied, unpack buffered Normal
    //    reads overlapping each unique probe window `(target_id, win_s, win_e)` in parallel
    //    BEFORE consuming `collector.tiles`.
    struct ProbeVerifyWork {
        target_id: u32,
        win_s: u32,
        win_e: u32,
        tile_scales: FxHashMap<u16, (f64, f64)>,
        reads: Vec<(Vec<u8>, Vec<u8>, CompactReadMeta)>,
        probe_haps: Vec<Vec<u8>>,
    }
    let mut probe_work_items: Vec<ProbeVerifyWork> = if !forced_probes.is_empty() {
        let mut grouped: FxHashMap<(u32, u32, u32), Vec<Vec<u8>>> = FxHashMap::default();
        for p in forced_probes {
            grouped
                .entry((p.target_id, p.win_s, p.win_e))
                .or_default()
                .push(p.alt_hap.clone());
        }
        let grouped_vec: Vec<_> = grouped.into_iter().collect();
        grouped_vec
            .into_par_iter()
            .filter_map(|((tid, win_s, win_e), mut probe_haps)| {
                probe_haps.sort_unstable();
                probe_haps.dedup();
                if probe_haps.is_empty() || win_e <= win_s + 20 {
                    return None;
                }
                let t_s = win_s / ACTIVE_TILE_BP;
                let t_e = win_e.saturating_sub(1) / ACTIVE_TILE_BP;
                let mut tile_scales: FxHashMap<u16, (f64, f64)> = FxHashMap::default();
                let mut unpacked: Vec<(Vec<u8>, Vec<u8>, CompactReadMeta)> = Vec::new();
                let max_cap = 4 * MAX_FORCED_READS_PER_TILE;
                for t_idx in t_s..=t_e {
                    if let Some(buf) = collector.tiles.get(&(tid, t_idx)) {
                        let mut retained_ev = 0u32;
                        let mut retained_rf = 0u32;
                        for &m in &buf.reads {
                            if unpacked.len() < max_cap {
                                if m.is_event() {
                                    retained_ev += 1;
                                } else {
                                    retained_rf += 1;
                                }
                                let (seq, qual) = m.unpack_seq_qual(&buf.arena);
                                unpacked.push((seq, qual, m));
                            }
                        }
                        // Only extrapolate subsampling scale when genuine deterministic reservoir
                        // sampling above the per-tile cap occurred (never on evicted or arena-truncated tiles).
                        let ev_s = if !buf.was_evicted
                            && retained_ev >= MAX_EVENT_READS_PER_TILE as u32
                            && buf.event_reads > retained_ev
                        {
                            ((buf.event_reads as f64) / (retained_ev as f64)).min(3.0)
                        } else {
                            1.0
                        };
                        let seen_rf = buf.total_tile_reads.saturating_sub(buf.event_reads);
                        let rf_s = if !buf.was_evicted
                            && retained_rf >= MAX_REF_READS_PER_TILE as u32
                            && seen_rf > retained_rf
                        {
                            ((seen_rf as f64) / (retained_rf as f64)).min(4.0)
                        } else {
                            1.0
                        };
                        tile_scales.insert(t_idx.min(u16::MAX as u32) as u16, (ev_s, rf_s));
                    }
                }
                if unpacked.is_empty() {
                    None
                } else {
                    Some(ProbeVerifyWork {
                        target_id: tid,
                        win_s,
                        win_e,
                        tile_scales,
                        reads: unpacked,
                        probe_haps,
                    })
                }
            })
            .collect()
    } else {
        Vec::new()
    };
    // Keep coordinate order `(target_id, win_s, win_e)` for Rayon's recursive slice-splitting:
    // preserves L1/L2 locality on MmapIndex target pages and avoids concentrating heavy windows on thread 0.
    probe_work_items.sort_unstable_by_key(|a| (a.target_id, a.win_s, a.win_e));

    // Extract left-aligned normal indel-hint AND soft-clip ITD/del-hint summary in parallel across
    // ALL tiles (including 1-read tiles!) so matched-normal somatic veto catches 1-read indels/ITDs.
    let tile_entries: Vec<((u32, u32), ActiveTileBuffer)> = collector.tiles.into_iter().collect();
    let normal_indel_hints: FxHashMap<NormalIndelHintKey, u32> = tile_entries
        .par_iter()
        .fold(
            || (FxHashMap::<NormalIndelHintKey, u32>::default(), Vec::<u8>::with_capacity(640)),
            |(mut local_map, mut ref_win), ((tid, tile_idx), buf)| {
                let tid = *tid;
                let tile_idx = *tile_idx;
                let t = &idx.targets()[tid as usize];
                for (h, &cnt) in &buf.cigar_hints {
                    let la_local = left_align_cigar_hint_pos(idx, tid, h);
                    let gpos = t.padded_start + la_local;
                    let delta =
                        (h.ins_seq.len() as i32 - h.ref_del_len as i32).clamp(-30000, 30000) as i16;
                    if delta != 0 {
                        let k = pack_normal_indel_hint_key(t.chrom_id, gpos, delta);
                        *local_map.entry(k).or_insert(0) += cnt;
                    }
                }
                let has_large_clip =
                    buf.reads.iter().any(|m| m.left_clip >= 12 || m.right_clip >= 12);
                if has_large_clip {
                    let win_s = (tile_idx * ACTIVE_TILE_BP).saturating_sub(120);
                    let win_e = ((tile_idx + 1) * ACTIVE_TILE_BP + 200).min(t.seq_len);
                    if win_e > win_s + 24 {
                        idx.unpack_target_slice(tid, win_s, (win_e - win_s) as usize, &mut ref_win);
                        let mut seen_clip_frags: FxHashSet<(u32, i16)> = FxHashSet::default();
                        for &m in &buf.reads {
                            if m.left_clip < 12 && m.right_clip < 12 {
                                continue;
                            }
                            let (seq, _) = m.unpack_seq_qual(&buf.arena);
                            for (rel_anchor, delta) in
                                probe_clip_indel_events(&ref_win, win_s, &seq, m)
                            {
                                let mut la_anchor = rel_anchor;
                                if delta < 0 {
                                    let del_len = (-delta) as usize;
                                    let mut r_s = la_anchor;
                                    let mut r_e = (r_s + del_len).min(ref_win.len());
                                    while r_s > 0
                                        && r_e > r_s
                                        && ref_win[r_s - 1] == ref_win[r_e - 1]
                                    {
                                        r_s -= 1;
                                        r_e -= 1;
                                    }
                                    la_anchor = r_s.saturating_sub(1);
                                } else if delta > 0 {
                                    let dup_len = delta as usize;
                                    let mut pos = la_anchor;
                                    while pos > dup_len
                                        && ref_win[pos - 1] == ref_win[pos - dup_len - 1]
                                    {
                                        pos -= 1;
                                    }
                                    la_anchor = pos.saturating_sub(1);
                                }
                                if seen_clip_frags.insert((m.frag_id, delta)) {
                                    let gpos = t.padded_start + win_s + la_anchor as u32;
                                    let k = pack_normal_indel_hint_key(t.chrom_id, gpos, delta);
                                    *local_map.entry(k).or_insert(0) += 1;
                                }
                            }
                        }
                    }
                }
                (local_map, ref_win)
            },
        )
        .map(|(local_map, _)| local_map)
        .reduce(FxHashMap::default, |mut a, b| {
            if a.len() < b.len() {
                let mut b = b;
                for (k, v) in a {
                    *b.entry(k).or_insert(0) += v;
                }
                b
            } else {
                for (k, v) in b {
                    *a.entry(k).or_insert(0) += v;
                }
                a
            }
        });

    let mut by_target: FxHashMap<u32, Vec<(u32, ActiveTileBuffer)>> = FxHashMap::default();
    for ((tid, tile_idx), buf) in tile_entries {
        if buf.event_reads < min_event_reads || buf.reads.is_empty() {
            continue;
        }
        // Sound noise-tile pre-screen (runs AFTER `normal_indel_hints` and `probe_work_items`
        // have already been extracted across 100% of tiles):
        // - Inside core + splice regions: skip only extreme high-depth pure-clip/mismatch noise
        //   tiles with zero CIGAR indel hints and < 1.5% total event-read fraction.
        // - In deep intronic capture padding (>±20 bp outside target exons): skip pure-clip/mismatch
        //   noise tiles (<4 event reads or <4% event rate) and <2.5% high-depth intronic noise tiles.
        let skip_noise = if buf.is_core_or_splice {
            buf.cigar_hints.is_empty()
                && buf.total_tile_reads >= 100
                && buf.event_reads.saturating_mul(40) < buf.total_tile_reads
        } else if buf.cigar_hints.is_empty() {
            buf.event_reads < 4 || buf.event_reads.saturating_mul(25) < buf.total_tile_reads
        } else {
            buf.total_tile_reads >= 80 && buf.event_reads.saturating_mul(40) < buf.total_tile_reads
        };
        if !skip_noise {
            by_target.entry(tid).or_default().push((tile_idx, buf));
        }
    }

    struct ActiveWindowWork {
        target_id: u32,
        win_s: u32,
        win_e: u32,
        tiles: Vec<(u32, ActiveTileBuffer)>,
    }

    let max_window_reads = 4 * (MAX_EVENT_READS_PER_TILE + MAX_REF_READS_PER_TILE);
    let mut work_items: Vec<ActiveWindowWork> = Vec::new();
    for (tid, mut tiles) in by_target {
        tiles.sort_unstable_by_key(|(idx, _)| *idx);
        let t_len = idx.targets()[tid as usize].seq_len;
        let mut iter = tiles.into_iter().peekable();
        while let Some((start_tile, first_buf)) = iter.next() {
            let mut end_tile = start_tile;
            let mut win_tiles = Vec::with_capacity(4);
            let mut total_reads = first_buf.reads.len();
            win_tiles.push((start_tile, first_buf));
            // Cap merged multi-tile window at <= 4 tiles (<= 800 bp) without dropping reads from later tiles
            while let Some((next_tile, _)) = iter.peek() {
                let next_tile = *next_tile;
                if next_tile <= end_tile + 1 && (next_tile - start_tile) < 4 {
                    let (t_idx, buf) = iter.next().unwrap();
                    end_tile = t_idx;
                    total_reads += buf.reads.len();
                    win_tiles.push((t_idx, buf));
                } else {
                    break;
                }
            }
            let win_s = (start_tile * ACTIVE_TILE_BP).saturating_sub(80);
            let win_e = ((end_tile + 1) * ACTIVE_TILE_BP + 160).min(t_len);
            if win_e > win_s + 40 && total_reads > 0 {
                work_items.push(ActiveWindowWork {
                    target_id: tid,
                    win_s,
                    win_e,
                    tiles: win_tiles,
                });
            }
        }
    }

    // Coordinate order keeps adjacent windows on the same target hot in L1/L2 and evenly
    // distributes heavy windows across Rayon's recursive slice splits.
    work_items.sort_unstable_by_key(|x| (x.target_id, x.win_s, x.win_e));

    let results: Vec<(Vec<AssembledVariant>, Vec<TumorHaplotypeProbe>)> = work_items
        .into_par_iter()
        .map_init(PairHmmScratch::new, |hmm_scratch, item| {
            let mut tile_scales: FxHashMap<u16, (f64, f64)> = FxHashMap::default();
            let mut unpacked: Vec<(Vec<u8>, Vec<u8>, CompactReadMeta)> = Vec::new();
            let mut hints: FxHashMap<CigarIndelHint, u32> = FxHashMap::default();
            for (t_idx, mut buf) in item.tiles {
                let mut retained_events_tile = 0u32;
                let mut retained_refs_tile = 0u32;
                for &m in &buf.reads {
                    if unpacked.len() < max_window_reads {
                        if m.is_event() {
                            retained_events_tile += 1;
                        } else {
                            retained_refs_tile += 1;
                        }
                        let (seq, qual) = m.unpack_seq_qual(&buf.arena);
                        unpacked.push((seq, qual, m));
                    }
                }
                let event_scale = if !buf.was_evicted
                    && retained_events_tile >= MAX_EVENT_READS_PER_TILE as u32
                    && buf.event_reads > retained_events_tile
                {
                    ((buf.event_reads as f64) / (retained_events_tile as f64)).min(3.0)
                } else {
                    1.0
                };
                let seen_refs_tile = buf.total_tile_reads.saturating_sub(buf.event_reads);
                let ref_scale = if !buf.was_evicted
                    && retained_refs_tile >= MAX_REF_READS_PER_TILE as u32
                    && seen_refs_tile > retained_refs_tile
                {
                    ((seen_refs_tile as f64) / (retained_refs_tile as f64)).min(4.0)
                } else {
                    1.0
                };
                tile_scales.insert(t_idx.min(u16::MAX as u32) as u16, (event_scale, ref_scale));
                for (h, c) in std::mem::take(&mut buf.cigar_hints) {
                    *hints.entry(h).or_insert(0) += c;
                }
            }
            assemble_one_window(
                idx,
                item.target_id,
                item.win_s,
                item.win_e,
                &tile_scales,
                &unpacked,
                &hints,
                min_event_reads,
                collect_probes,
                hmm_scratch,
            )
        })
        .collect();

    let mut all_variants: Vec<AssembledVariant> = Vec::new();
    let mut out_probes: Vec<TumorHaplotypeProbe> = Vec::new();
    for (vs, ps) in results {
        all_variants.extend(vs);
        out_probes.extend(ps);
    }

    // Run matched-normal Pair-HMM verification over forced tumor haplotype probes (min_alt = 1!)
    if !probe_work_items.is_empty() {
        let verified: Vec<AssembledVariant> = probe_work_items
            .into_par_iter()
            .map_init(PairHmmScratch::new, |hmm_scratch, item| {
                verify_probe_window(
                    idx,
                    item.target_id,
                    item.win_s,
                    item.win_e,
                    &item.tile_scales,
                    &item.reads,
                    &item.probe_haps,
                    hmm_scratch,
                )
            })
            .flatten()
            .collect();
        all_variants.extend(verified);
    }

    all_variants.sort_unstable_by(|a, b| {
        (a.chrom_id, a.pos, &a.ref_allele, &a.alt_allele)
            .cmp(&(b.chrom_id, b.pos, &b.ref_allele, &b.alt_allele))
            .then_with(|| b.alt_count.cmp(&a.alt_count))
    });
    all_variants.dedup_by(|a, b| {
        a.chrom_id == b.chrom_id
            && a.pos == b.pos
            && a.ref_allele == b.ref_allele
            && a.alt_allele == b.alt_allele
    });
    if !out_probes.is_empty() {
        out_probes.sort_unstable_by(|a, b| {
            (a.target_id, a.win_s, a.win_e, &a.alt_hap)
                .cmp(&(b.target_id, b.win_s, b.win_e, &b.alt_hap))
        });
        out_probes.dedup();
    }
    (all_variants, normal_indel_hints, out_probes)
}

/// Key uniquely identifying an atomic haplotype edit `(rel_pos, ref_allele, alt_allele)` within a window.
type AtomicEditKey = (usize, Vec<u8>, Vec<u8>);

/// Matched-normal Mutect2-style Pair-HMM verification for forced tumor haplotype probes:
/// injects each tumor `probe_hap` PLUS its SNP-only baseline (stripping indels so flanking
/// germline SNPs never cause a false positive normal call!) PLUS Normal's own local DBG
/// haplotypes, and emits any probe non-SNV edit with `>= 1` supporting Normal fragment!
#[allow(clippy::too_many_arguments)]
fn verify_probe_window(
    idx: &MmapIndex,
    target_id: u32,
    win_s: u32,
    win_e: u32,
    tile_scales: &FxHashMap<u16, (f64, f64)>,
    unpacked: &[(Vec<u8>, Vec<u8>, CompactReadMeta)],
    probe_haps: &[Vec<u8>],
    hmm_scratch: &mut PairHmmScratch,
) -> Vec<AssembledVariant> {
    let target = &idx.targets()[target_id as usize];
    let win_len = (win_e - win_s) as usize;
    let mut ref_hap = Vec::with_capacity(win_len);
    idx.unpack_target_slice(target_id, win_s, win_len, &mut ref_hap);

    let mut candidate_haps: Vec<Vec<u8>> = Vec::new();
    let mut seen_haps: FxHashSet<Vec<u8>> = FxHashSet::default();
    seen_haps.insert(ref_hap.clone());

    // Track exact atomic non-SNV edits carried by the injected tumor probes so we emit them at min_alt = 1
    let mut probe_edit_keys: FxHashSet<AtomicEditKey> = FxHashSet::default();
    for ph in probe_haps {
        if *ph != ref_hap && seen_haps.insert(ph.clone()) {
            candidate_haps.push(ph.clone());
        }
        let edits = diff_haplotypes_minimal(&ref_hap, ph);
        let mut snps_only = ref_hap.clone();
        let mut had_snp = false;
        for (rel_pos, ref_a, alt_a) in edits {
            if ref_a.len() == 1 && alt_a.len() == 1 {
                if rel_pos < snps_only.len() {
                    snps_only[rel_pos] = alt_a[0];
                    had_snp = true;
                }
            } else {
                probe_edit_keys.insert((rel_pos, ref_a, alt_a));
            }
        }
        // Always include the indel-stripped flanking-SNP baseline haplotype so Normal reads
        // carrying flanking germline SNPs WITHOUT the somatic indel prefer `snps_only` over `ph`!
        if had_snp && snps_only != ref_hap && seen_haps.insert(snps_only.clone()) {
            candidate_haps.push(snps_only);
        }
    }
    if probe_edit_keys.is_empty() {
        return Vec::new();
    }

    // Also assemble Normal's own local DBG haplotypes so Normal's true diploid haplotypes are present
    // (k=31 primary; k=21 fallback only if k=31 found 0 paths).
    let mut normal_dbg_found = 0usize;
    for &k in &[31usize, 21usize] {
        if k == 21 && normal_dbg_found > 0 {
            break;
        }
        if ref_hap.len() <= k + 10 || candidate_haps.len() >= 18 {
            break;
        }
        for hap in assemble_local_dbg(&ref_hap, unpacked, k, 2, hmm_scratch) {
            normal_dbg_found += 1;
            if seen_haps.insert(hap.clone()) {
                candidate_haps.push(hap);
            }
            if candidate_haps.len() >= 18 {
                break;
            }
        }
    }

    let (mut vars, _) = score_candidate_haps_window(
        target,
        target_id,
        win_s,
        win_e,
        &ref_hap,
        &candidate_haps,
        tile_scales,
        unpacked,
        1,
        false,
        Some(&probe_edit_keys),
        hmm_scratch,
    );
    // Keep only non-SNV edits that were probed from Tumor
    vars.retain(|v| {
        let rel = v.pos.saturating_sub(target.padded_start + win_s) as usize;
        probe_edit_keys.contains(&(rel, v.ref_allele.clone(), v.alt_allele.clone()))
    });
    for v in &mut vars {
        if v.pos == target.padded_start + win_s && win_s > 0 {
            normalize_window_start_indel(idx, target_id, target, v);
        }
    }
    vars
}

#[allow(clippy::too_many_arguments)]
fn assemble_one_window(
    idx: &MmapIndex,
    target_id: u32,
    win_s: u32,
    win_e: u32,
    tile_scales: &FxHashMap<u16, (f64, f64)>,
    unpacked: &[(Vec<u8>, Vec<u8>, CompactReadMeta)],
    hints: &FxHashMap<CigarIndelHint, u32>,
    min_alt: u32,
    collect_probes: bool,
    hmm_scratch: &mut PairHmmScratch,
) -> (Vec<AssembledVariant>, Vec<TumorHaplotypeProbe>) {
    let target = &idx.targets()[target_id as usize];
    let win_len = (win_e - win_s) as usize;
    let mut ref_hap = Vec::with_capacity(win_len);
    idx.unpack_target_slice(target_id, win_s, win_len, &mut ref_hap);

    let mut candidate_haps: Vec<Vec<u8>> = Vec::new();
    let mut seen_haps: FxHashSet<Vec<u8>> = FxHashSet::default();
    seen_haps.insert(ref_hap.clone());

    // 1. Direct CIGAR indel hints: collapse shifted homopolymer/STR CIGAR alignments onto their
    //    exact resulting haplotype sequence BEFORE applying the min_alt count threshold!
    let mut hint_hap_counts: FxHashMap<Vec<u8>, u32> = FxHashMap::default();
    for (hint, &cnt) in hints {
        if hint.local_pos >= win_s && hint.local_pos <= win_e {
            let rel = (hint.local_pos - win_s) as usize;
            let del_end = (rel + hint.ref_del_len as usize).min(ref_hap.len());
            let mut hap = Vec::with_capacity(ref_hap.len() + hint.ins_seq.len());
            hap.extend_from_slice(&ref_hap[..rel]);
            hap.extend_from_slice(&hint.ins_seq);
            hap.extend_from_slice(&ref_hap[del_end..]);
            if hap != ref_hap {
                *hint_hap_counts.entry(hap).or_insert(0) += cnt;
            }
        }
    }
    let mut sorted_hint_haps: Vec<(Vec<u8>, u32)> = hint_hap_counts.into_iter().collect();
    sorted_hint_haps.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    for (hap, cnt) in sorted_hint_haps.into_iter().take(10) {
        if cnt < min_alt.min(2) {
            continue;
        }
        if seen_haps.insert(hap.clone()) {
            candidate_haps.push(hap);
        }
    }

    // 2. Deterministic zero-clone in-place backtracking local de Bruijn graph assembly
    //    Use k=31 first (resolves 6-28 bp coding tandem repeats without DBG cycles, like GATK),
    //    and run k=21 strictly as fallback when k=31 produced no paths (low coverage or dense SNPs)
    //    or failed to recover any length-changing haplotype despite CIGAR indel hints.
    let mut k31_found = 0usize;
    if ref_hap.len() > 31 + 10 {
        let dbg_haps = assemble_local_dbg(&ref_hap, unpacked, 31, min_alt.min(2) as usize, hmm_scratch);
        k31_found = dbg_haps.len();
        for hap in dbg_haps {
            if seen_haps.insert(hap.clone()) {
                candidate_haps.push(hap);
            }
        }
    }
    let need_k21_fallback = k31_found == 0
        || (!hints.is_empty() && candidate_haps.iter().all(|h| h.len() == ref_hap.len()));
    if need_k21_fallback && candidate_haps.len() < 16 && ref_hap.len() > 21 + 10 {
        let dbg_haps = assemble_local_dbg(&ref_hap, unpacked, 21, min_alt.min(2) as usize, hmm_scratch);
        for hap in dbg_haps {
            if seen_haps.insert(hap.clone()) {
                candidate_haps.push(hap);
            }
            if candidate_haps.len() >= 16 {
                break;
            }
        }
    }

    // 3. Soft-clip tandem duplication (ITD) & large deletion rescue (support-ranked!)
    for hap in synthesize_clip_itd_and_del_haplotypes(&ref_hap, win_s, unpacked) {
        if seen_haps.insert(hap.clone()) {
            candidate_haps.push(hap);
        }
    }

    if candidate_haps.is_empty() {
        return (Vec::new(), Vec::new());
    }

    let (mut vars, probes) = score_candidate_haps_window(
        target,
        target_id,
        win_s,
        win_e,
        &ref_hap,
        &candidate_haps,
        tile_scales,
        unpacked,
        min_alt,
        collect_probes,
        None,
        hmm_scratch,
    );
    if win_s > 0 {
        for v in &mut vars {
            if v.pos == target.padded_start + win_s {
                normalize_window_start_indel(idx, target_id, target, v);
            }
        }
    }
    (vars, probes)
}

/// If a pure indel left-aligned all the way to `win_s` (`rel_pos == 0` with `win_s > 0`),
/// `left_align_atomic_edit` fell back to a right-padded allele; continue left-aligning against
/// the full target sequence and prepend a standard 1-bp VCF left anchor!
fn normalize_window_start_indel(
    idx: &MmapIndex,
    target_id: u32,
    target: &crate::index::TargetRecord,
    v: &mut AssembledVariant,
) {
    if v.ref_allele.len() == v.alt_allele.len() || v.pos <= target.padded_start {
        return;
    }
    // Only act on right-padded indels (identical trailing base, non-identical leading base or 1-bp right anchor)
    let mut r = v.ref_allele.clone();
    let mut a = v.alt_allele.clone();
    if r.last() != a.last() || (r.len() > 1 && a.len() > 1) {
        return;
    }
    // Strip the single trailing right-anchor base
    r.pop();
    a.pop();
    let mut local = (v.pos - target.padded_start) as usize;
    while local > 0 {
        let prev = idx.target_base(target_id, (local - 1) as u32);
        if a.is_empty() && !r.is_empty() && prev == *r.last().unwrap() {
            local -= 1;
            r.pop();
            r.insert(0, prev);
        } else if r.is_empty() && !a.is_empty() && prev == *a.last().unwrap() {
            local -= 1;
            a.pop();
            a.insert(0, prev);
        } else {
            break;
        }
    }
    if local > 0 {
        let anchor = idx.target_base(target_id, (local - 1) as u32);
        local -= 1;
        r.insert(0, anchor);
        a.insert(0, anchor);
        v.pos = target.padded_start + local as u32;
        v.ref_allele = r;
        v.alt_allele = a;
    }
}

/// Shared fragment-level multi-haplotype Pair-HMM marginalizer used by both standard active-region
/// assembly (`assemble_one_window`) and matched-normal tumor-haplotype verification (`verify_probe_window`).
#[allow(clippy::too_many_arguments)]
fn score_candidate_haps_window(
    target: &crate::index::TargetRecord,
    target_id: u32,
    win_s: u32,
    win_e: u32,
    ref_hap: &[u8],
    candidate_haps: &[Vec<u8>],
    tile_scales: &FxHashMap<u16, (f64, f64)>,
    unpacked: &[(Vec<u8>, Vec<u8>, CompactReadMeta)],
    min_alt: u32,
    collect_probes: bool,
    only_edits: Option<&FxHashSet<AtomicEditKey>>,
    hmm_scratch: &mut PairHmmScratch,
) -> (Vec<AssembledVariant>, Vec<TumorHaplotypeProbe>) {
    // Dynamic tight Pair-HMM band sizing: ±16 bp for short indels (<=6 bp), ±24..44 bp for
    // medium indels (7..23 bp, staying in the stack NEON `f32` fast-path), and widening by the
    // insertion/indel length (`max_cand_delta + 16`, up to ±200 bp, via the exact `f64` fallback)
    // for long insertions/ITDs (>=24 bp) so homozygous 48–180 bp ITD reads never fall outside the
    // alignment band and get miscounted as REF!
    let max_cand_delta = candidate_haps
        .iter()
        .map(|h| h.len().abs_diff(ref_hap.len()))
        .max()
        .unwrap_or(0);
    let max_ins_delta = candidate_haps
        .iter()
        .map(|h| h.len().saturating_sub(ref_hap.len()))
        .max()
        .unwrap_or(0);
    let band = if max_cand_delta <= 6 {
        16usize
    } else if max_ins_delta >= 24 {
        (max_cand_delta + 16).min(200)
    } else {
        (24usize.max(max_cand_delta + 12)).min(44)
    };

    // Group reads by `frag_id` so overlapping R1/R2 pairs are scored jointly ONCE per molecule!
    // Deduplicate identical read placements that were buffered into multiple adjacent tiles.
    let mut by_frag: FxHashMap<u32, Vec<usize>> = FxHashMap::default();
    let mut frag_order: Vec<u32> = Vec::new();
    for (idx_r, (_, _, r)) in unpacked.iter().enumerate() {
        if r.frag_id == 0 {
            // Standalone synthetic/test read without frag_id -> unique synthetic key
            let synth = u32::MAX - (idx_r as u32);
            frag_order.push(synth);
            by_frag.insert(synth, vec![idx_r]);
        } else {
            let entry = by_frag.entry(r.frag_id).or_insert_with(|| {
                frag_order.push(r.frag_id);
                Vec::with_capacity(2)
            });
            // Avoid duplicate copies of the exact same mate stored across adjacent tiles
            let dup_same_mate = entry.iter().any(|&prev_i| {
                let pm = unpacked[prev_i].2;
                pm.local_start == r.local_start
                    && pm.seq_len == r.seq_len
                    && pm.is_rc() == r.is_rc()
                    && pm.left_clip == r.left_clip
            });
            if !dup_same_mate {
                entry.push(idx_r);
            }
        }
    }

    // Pre-decompose each candidate haplotype into atomic edits BEFORE Pair-HMM scoring so we can
    // perform true GATK ReadLikelihoods.marginalize per-edit likelihood ratio scoring:
    //   delta_E = max_{h carries E} LL(frag | h) - max(LL(frag | REF), max_{h omits E} LL(frag | h))
    // This eliminates false drops when two haplotypes share the same indel + differ at a distant SNP!
    #[derive(Default)]
    struct AtomicEditSpec {
        rel_pos: usize,
        ref_a: Vec<u8>,
        alt_a: Vec<u8>,
        is_itd: bool,
        carrying_haps: Vec<usize>,
        alt_cnt_raw: u32,
        alt_cnt_scaled: f64,
        ref_local: u32,
        ref_local_scaled: f64,
        alt_fwd: u32,
        alt_rev: u32,
        alt_f1r2: u32,
        alt_f2r1: u32,
        bq_sum: f64,
        mapq_sum: f64,
        lod_sum: f64,
    }
    let mut edit_index: FxHashMap<(usize, Vec<u8>, Vec<u8>), usize> = FxHashMap::default();
    let mut edit_specs: Vec<AtomicEditSpec> = Vec::new();
    // Track atomic edit ranges carried by each haplotype so diploid compound-het (`1/2`)
    // classification can verify the partner haplotype carries a distinct overlapping alt edit.
    let mut hap_edit_indices: Vec<Vec<usize>> = vec![Vec::new(); candidate_haps.len()];
    for (hi, alt_hap) in candidate_haps.iter().enumerate() {
        let edits = diff_haplotypes_minimal(ref_hap, alt_hap);
        let non_snv_spans: smallvec::SmallVec<[(usize, usize); 4]> = edits
            .iter()
            .filter(|(_, r, a)| !(r.len() == 1 && a.len() == 1))
            .map(|(p, r, _)| (*p, *p + r.len()))
            .collect();
        if non_snv_spans.is_empty() {
            continue;
        }
        for (rel_pos, ref_a, alt_a) in edits {
            if ref_a.len() == 1 && alt_a.len() == 1 {
                // Keep phased SNVs inside active regions ONLY when within <=15 bp of a non-SNV
                // edit on the same haplotype (recovers SNVs adjacent to indels without running
                // full Pair-HMM + diploid scoring on tens of thousands of SNV-only windows!).
                let near_non_snv = non_snv_spans
                    .iter()
                    .any(|&(s, e)| rel_pos + 15 >= s && rel_pos <= e + 15);
                if !near_non_snv {
                    continue;
                }
            }
            if let Some(filter) = only_edits {
                if !filter.contains(&(rel_pos, ref_a.clone(), alt_a.clone())) {
                    continue;
                }
            }
            let is_itd = alt_a.len() > ref_a.len() + 18
                && is_tandem_dup(ref_hap, rel_pos + 1, &alt_a[1..]);
            let key = (rel_pos, ref_a.clone(), alt_a.clone());
            let ei = match edit_index.get(&key) {
                Some(&idx_e) => idx_e,
                None => {
                    let idx_e = edit_specs.len();
                    edit_index.insert(key, idx_e);
                    edit_specs.push(AtomicEditSpec {
                        rel_pos,
                        ref_a,
                        alt_a,
                        is_itd,
                        ..AtomicEditSpec::default()
                    });
                    idx_e
                }
            };
            if !edit_specs[ei].carrying_haps.contains(&hi) {
                edit_specs[ei].carrying_haps.push(hi);
            }
            if !hap_edit_indices[hi].contains(&ei) {
                hap_edit_indices[hi].push(ei);
            }
            edit_specs[ei].is_itd |= is_itd;
        }
    }
    if edit_specs.is_empty() {
        return (Vec::new(), Vec::new());
    }

    // Precompute each candidate haplotype's exact modified span `[prefix_eq, mod_e)` relative to
    // `ref_hap` plus net length delta `alt_len - ref_len`. Any read sitting strictly inside the
    // byte-identical left prefix (`approx_off + m + band < prefix_eq`) or strictly inside the
    // byte-identical right suffix (`approx_off >= mod_e + band`) has `LL(read | alt_hap) == LL(read | ref_hap)`
    // identically and skips Pair-HMM DP in O(1)!
    struct HapModSpan {
        prefix_eq: usize,
        mod_e: usize,
        len_delta: isize,
    }
    let ref_len = ref_hap.len();
    let mut hap_spans: Vec<HapModSpan> = Vec::with_capacity(candidate_haps.len());
    let mut union_mod_s = usize::MAX;
    let mut union_mod_e = 0usize;
    for alt_hap in candidate_haps {
        let alt_len = alt_hap.len();
        let min_len = ref_len.min(alt_len);
        let mut prefix_eq = 0usize;
        while prefix_eq < min_len && ref_hap[prefix_eq] == alt_hap[prefix_eq] {
            prefix_eq += 1;
        }
        let max_suf = min_len - prefix_eq;
        let mut suffix_eq = 0usize;
        while suffix_eq < max_suf
            && ref_hap[ref_len - 1 - suffix_eq] == alt_hap[alt_len - 1 - suffix_eq]
        {
            suffix_eq += 1;
        }
        let mod_e = ref_len - suffix_eq;
        union_mod_s = union_mod_s.min(prefix_eq);
        union_mod_e = union_mod_e.max(mod_e);
        hap_spans.push(HapModSpan {
            prefix_eq,
            mod_e,
            len_delta: alt_len as isize - ref_len as isize,
        });
    }

    let n_alts = candidate_haps.len();
    let mut alt_lls = vec![0.0f64; n_alts];
    // Flat reusable per-fragment likelihood storage (zero per-fragment Vec heap allocations!).
    hmm_scratch.frag_ref_w.clear();
    hmm_scratch.frag_alt_lls.clear();
    let mut n_scored_frags: usize = 0;
    let mut hap_gain_sum = vec![0.0f64; n_alts];

    for fid in frag_order {
        let mate_indices = &by_frag[&fid];
        let mut ll_ref_frag = 0.0f64;
        alt_lls.fill(0.0);
        let mut any_scored = false;
        let mut any_overlapped_mod = false;
        let mut frag_has_clip = false;
        let mut frag_span_s = usize::MAX;
        let mut frag_span_e = 0usize;
        let mut rep_meta = unpacked[mate_indices[0]].2;
        let mut best_mate_bq = 0u64;
        let mut frag_mean_q_sum = 0u64;
        let mut frag_scored_mates = 0u64;

        for &mi in mate_indices {
            let (seq, qual, r) = &unpacked[mi];
            // Account for left_clip when computing unclipped read start relative to target,
            // and trim Illumina adapter / NovaSeq poly-G clip tails (preserving genuine genomic clips!).
            let unclipped_start = r.local_start as i64 - r.left_clip as i64;
            let mut q_s = (win_s as i64 - unclipped_start).max(0) as usize;
            let mut q_e = (win_e as i64 - unclipped_start).max(0) as usize;
            q_s = q_s.min(seq.len());
            q_e = q_e.min(seq.len());
            if r.left_clip >= 6
                && (r.left_clip as usize) <= seq.len()
                && is_adapter_or_polyg_clip(&seq[..r.left_clip as usize])
            {
                q_s = q_s.max(r.left_clip as usize);
            }
            if r.right_clip >= 6
                && (r.right_clip as usize) <= seq.len()
                && is_adapter_or_polyg_clip(&seq[seq.len() - r.right_clip as usize..])
            {
                q_e = q_e.min(seq.len() - r.right_clip as usize);
            }
            if q_e <= q_s + 20 {
                continue;
            }
            let q_sub = &seq[q_s..q_e];
            let qual_sub = &qual[q_s..q_e];
            let m_len = q_sub.len();
            let approx_off = ((unclipped_start + q_s as i64) - win_s as i64).max(0) as usize;
            let span_s = approx_off.min(ref_len);
            let span_e = (approx_off + m_len).min(ref_len);
            frag_span_s = frag_span_s.min(span_s);
            frag_span_e = frag_span_e.max(span_e);

            let mean_q = qual_sub.iter().map(|&q| q as u64).sum::<u64>() / m_len as u64;
            frag_mean_q_sum += mean_q;
            frag_scored_mates += 1;
            if !any_scored || mean_q > best_mate_bq || (mean_q == best_mate_bq && r.is_event() && !rep_meta.is_event()) {
                best_mate_bq = mean_q;
                rep_meta = *r;
            }
            if r.left_clip >= 6 || r.right_clip >= 6 {
                frag_has_clip = true;
            }
            any_scored = true;

            // Lossless union-span check: if this mate lies strictly outside every haplotype's
            // modified span ± band, then `LL(mate | alt_hap) == LL(mate | ref_hap)` for ALL
            // candidate haplotypes, contributing 0.0 to every relative likelihood!
            let outside_all = approx_off + m_len + band < union_mod_s
                || approx_off >= union_mod_e + band;
            if outside_all {
                continue;
            }
            any_overlapped_mod = true;

            let ll_r = pair_hmm_log_lik_banded(q_sub, qual_sub, ref_hap, approx_off, band, hmm_scratch);
            ll_ref_frag += ll_r;
            for (hi, (alt_hap, hs)) in candidate_haps.iter().zip(hap_spans.iter()).enumerate() {
                if approx_off + m_len + band < hs.prefix_eq || approx_off >= hs.mod_e + band {
                    alt_lls[hi] += ll_r;
                } else {
                    let alt_approx = if approx_off >= hs.mod_e {
                        (approx_off as isize + hs.len_delta).max(0) as usize
                    } else {
                        approx_off
                    };
                    alt_lls[hi] +=
                        pair_hmm_log_lik_banded(q_sub, qual_sub, alt_hap, alt_approx, band, hmm_scratch);
                }
            }
        }

        if !any_scored {
            continue;
        }
        n_scored_frags += 1;
        if !any_overlapped_mod {
            continue;
        }

        let (event_scale, ref_scale) = tile_scales.get(&rep_meta.tile_idx).copied().unwrap_or((1.0, 1.0));
        let scale = if rep_meta.is_event() { event_scale } else { ref_scale };
        // Never extrapolate non-event (`!is_event()`) supporting REF-reservoir reads by `ref_scale`
        // into inflated ALT counts: only reservoir-sampled event reads scale ALT support.
        let alt_scale = if rep_meta.is_event() { event_scale } else { 1.0 };
        let strand_rc = if mate_indices.len() == 2 {
            let m0 = unpacked[mate_indices[0]].2;
            let m1 = unpacked[mate_indices[1]].2;
            if m0.is_rc() != m1.is_rc() {
                // Both + and - mates cover this fragment; use a deterministic alias-free
                // Fibonacci parity bit so periodic fragment IDs never alias to one strand.
                (fid.wrapping_mul(0x9E37_79B9) >> 31) != 0
            } else {
                rep_meta.is_rc()
            }
        } else {
            rep_meta.is_rc()
        };
        let mean_q = (frag_mean_q_sum / frag_scored_mates.max(1)) as f64;

        let mut any_diff_from_ref = false;
        for (hi, &ll) in alt_lls.iter().enumerate() {
            let gain = (ll - ll_ref_frag).clamp(-40.0, 40.0);
            if gain.abs() > 1e-9 {
                any_diff_from_ref = true;
            }
            if gain > 1.0 {
                hap_gain_sum[hi] += gain * scale;
            }
        }
        if any_diff_from_ref {
            hmm_scratch.frag_ref_w.push((ll_ref_frag, scale));
            hmm_scratch.frag_alt_lls.extend_from_slice(&alt_lls);
        }

        // Per-atomic-edit marginalization across all candidate haplotypes!
        for es in &mut edit_specs {
            let edit_end = es.rel_pos + es.ref_a.len();
            let del_pad = es.ref_a.len().saturating_sub(es.alt_a.len());
            let indel_len = es.ref_a.len().abs_diff(es.alt_a.len());
            // A fragment carrying a deletion of `del_pad` bp does NOT consume those `del_pad`
            // reference bases: either it spans `[es.rel_pos, edit_end]` end-to-end (CIGAR `D`)
            // OR it has a soft-clip (`>=6 bp`) crossing at least one deletion breakpoint with
            // >=10 bp anchored on the aligned flank and >=6 bp clipped past the breakpoint.
            // Unclipped reads merely terminating inside a large deletion are rejected!
            let full_span = frag_span_s <= es.rel_pos + 2 && frag_span_e + 2 >= edit_end;
            let clip_spans_del = del_pad > 0
                && frag_has_clip
                && ((frag_span_s + 10 <= es.rel_pos && frag_span_e >= es.rel_pos + 6)
                    || (frag_span_s + 6 <= edit_end && frag_span_e >= edit_end + 10));
            if !full_span && !clip_spans_del {
                continue;
            }
            let mut ll_with = f64::NEG_INFINITY;
            let mut ll_without = ll_ref_frag;
            for (hi, &ll) in alt_lls.iter().enumerate() {
                if es.carrying_haps.contains(&hi) {
                    if ll > ll_with {
                        ll_with = ll;
                    }
                } else if ll > ll_without {
                    ll_without = ll;
                }
            }
            let delta = (ll_with - ll_without).clamp(-40.0, 40.0);
            let is_snv = es.ref_a.len() == 1 && es.alt_a.len() == 1;
            // For 1-bp SNVs, require delta > 3.5 (~15 Phred); for large (>=20 bp) indels/ITDs
            // during de novo assembly (`only_edits.is_none()`), require delta > 8.0 (~35 Phred)
            // to reject short coincidental overhang alignments while keeping matched-normal probe
            // verification (`only_edits.is_some()`) maximally sensitive at delta > 1.2!
            let alt_thresh = if is_snv {
                3.5
            } else if indel_len >= 20 && only_edits.is_none() {
                8.0
            } else {
                1.2
            };
            let ref_thresh = if is_snv { -3.5 } else { -0.5 };
            if delta > alt_thresh {
                es.alt_cnt_raw += 1;
                es.alt_cnt_scaled += alt_scale;
                es.lod_sum += delta / std::f64::consts::LN_10;
                if strand_rc {
                    es.alt_rev += 1;
                } else {
                    es.alt_fwd += 1;
                }
                if rep_meta.is_paired() {
                    if rep_meta.is_f1r2() {
                        es.alt_f1r2 += 1;
                    } else {
                        es.alt_f2r1 += 1;
                    }
                }
                es.bq_sum += mean_q * alt_scale;
                es.mapq_sum += (rep_meta.mapq as f64) * alt_scale;
            } else if delta <= ref_thresh {
                let ref_spans = if del_pad <= 10 {
                    frag_span_s <= es.rel_pos && frag_span_e >= edit_end
                } else {
                    (frag_span_s <= es.rel_pos && frag_span_e >= es.rel_pos + 6)
                        || (frag_span_s + 6 <= edit_end && frag_span_e >= edit_end)
                };
                if ref_spans {
                    es.ref_local += 1;
                    es.ref_local_scaled += scale;
                }
            }
        }
    }

    // Fast abort: if zero atomic edits passed `min_alt`, skip the entire O(M^2) diploid loop!
    if !edit_specs.iter().any(|es| es.alt_cnt_raw >= min_alt) {
        return (Vec::new(), Vec::new());
    }

    // Exact diploid haplotype-pair `(h_i, h_j)` Pair-HMM posterior evaluation across top haplotypes:
    //   LL(h_i, h_j) = sum_frag w_frag * log(0.5 * P(frag | h_i) + 0.5 * P(frag | h_j))
    // Cleanly resolves compound-het (`1/2`) multi-allelic STRs, homozygous (`1/1`) indels, and
    // phased SNV+indel haplotypes without treating the second alt allele as REF!
    let mut top_alt_haps: Vec<usize> = (0..n_alts).filter(|&hi| hap_gain_sum[hi] > 0.0).collect();
    top_alt_haps.sort_unstable_by(|&a, &b| {
        hap_gain_sum[b]
            .total_cmp(&hap_gain_sum[a])
            .then_with(|| a.cmp(&b))
    });
    top_alt_haps.truncate(8); // h_0 = REF + up to 8 top alt haps => M <= 9 (<= 45 unordered pairs)
    let m_haps = 1 + top_alt_haps.len();

    // Coalescent diploid priors (0/0 = 1, 0/1 = theta, 1/1 = 0.5*theta, compound-het 1/2 = theta*0.01)
    let lp_het = (2e-3_f64).ln();
    let lp_hom = (1e-3_f64).ln();
    let lp_comp_het = (2e-5_f64).ln();

    // Helper: log(0.5 * exp(a) + 0.5 * exp(b)) with fast branches skipping exp()/ln() when equal or far apart.
    #[inline]
    fn log_half_sum_exp(a: f64, b: f64) -> f64 {
        let diff = (a - b).abs();
        if diff < 1e-12 {
            return a;
        }
        let hi = a.max(b);
        if !hi.is_finite() {
            return hi;
        }
        if diff > 37.0 {
            return hi - std::f64::consts::LN_2;
        }
        hi + (1.0 + (-diff).exp()).ln() - std::f64::consts::LN_2
    }

    // Overdispersion dampening matching `compute_diploid_gt` (`rho = 0.015`) so diploid GQ/QUAL
    // stay calibrated at high WES depth (100–200x).
    let dip_damp = if n_scored_frags > 1 {
        1.0 / (1.0 + 0.015 * ((n_scored_frags - 1) as f64))
    } else {
        1.0
    };

    // Pack relative clamped deltas `[frag][slot]` into a contiguous L1-hot matrix so the O(M^2)
    // pair loop accesses sequential memory with zero indirect indexing.
    let n_diff_frags = hmm_scratch.frag_ref_w.len();
    hmm_scratch.dip_d_mat.clear();
    hmm_scratch.dip_d_mat.reserve(n_diff_frags * m_haps);
    for (fi, &(ll_ref, _)) in hmm_scratch.frag_ref_w.iter().enumerate() {
        let base = fi * n_alts;
        hmm_scratch.dip_d_mat.push(0.0); // slot 0 = REF
        for &hi in &top_alt_haps {
            let d = (hmm_scratch.frag_alt_lls[base + hi] - ll_ref).clamp(-40.0, 40.0);
            hmm_scratch.dip_d_mat.push(d);
        }
    }

    let mut pair_posts: Vec<(usize, usize, f64)> = Vec::with_capacity(m_haps * (m_haps + 1) / 2);
    let mut best_pair = (0usize, 0usize);
    let mut best_pair_post = f64::NEG_INFINITY;
    let d_mat = &hmm_scratch.dip_d_mat;
    let frag_ref_w = &hmm_scratch.frag_ref_w;
    for i in 0..m_haps {
        for j in i..m_haps {
            let prior = if i == 0 && j == 0 {
                0.0
            } else if i == 0 {
                lp_het
            } else if i == j {
                lp_hom
            } else {
                lp_comp_het
            };
            let mut ll_sum = 0.0f64;
            if i == j {
                if i > 0 {
                    for (fi, &(_, w)) in frag_ref_w.iter().enumerate() {
                        ll_sum += d_mat[fi * m_haps + i] * w * dip_damp;
                    }
                }
            } else {
                for (fi, &(_, w)) in frag_ref_w.iter().enumerate() {
                    let row = fi * m_haps;
                    let d_i = d_mat[row + i];
                    let d_j = d_mat[row + j];
                    ll_sum += log_half_sum_exp(d_i, d_j) * w * dip_damp;
                }
            }
            let post = ll_sum + prior;
            if post > best_pair_post {
                best_pair_post = post;
                best_pair = (i, j);
            }
            pair_posts.push((i, j, post));
        }
    }

    let mut out = Vec::new();
    let mut winning_hap_indices: FxHashSet<usize> = FxHashSet::default();
    for (ei, es) in edit_specs.iter().enumerate() {
        // Require unscaled raw fragment support >= min_alt so 1-read saturated-tile artifacts
        // cannot scale past min_alt!
        if es.alt_cnt_raw < min_alt {
            continue;
        }
        let is_non_snv = !(es.ref_a.len() == 1 && es.alt_a.len() == 1);
        // Only export matched-normal verification probes for candidate non-SNV alleles with
        // >= 3 raw supporting fragments (matching `min_alt = 3` in somatic calling) so 2-read
        // deep-WES sequencing noise does not flood un-evictable `forced_tiles` in Matched Normal.
        if collect_probes && is_non_snv && es.alt_cnt_raw >= 3 {
            for &hi in &es.carrying_haps {
                winning_hap_indices.insert(hi);
            }
        }
        let scaled_alt = es.alt_cnt_scaled.round() as u32;
        let scaled_ref = es.ref_local_scaled.round() as u32;
        // Never extrapolate low-count (<8 raw) fragments upward into artificial high-TLOD calls!
        let final_alt = if es.alt_cnt_raw < 8 {
            es.alt_cnt_raw
        } else {
            scaled_alt.max(es.alt_cnt_raw)
        };
        let mean_bq_eff = if es.alt_cnt_scaled > 0.0 {
            (es.bq_sum / es.alt_cnt_scaled).clamp(0.0, 60.0)
        } else {
            25.0
        };
        let mean_mapq_eff = if es.alt_cnt_scaled > 0.0 {
            (es.mapq_sum / es.alt_cnt_scaled).clamp(0.0, 60.0)
        } else {
            60.0
        };

        // Marginalize diploid haplotype-pair posteriors for atomic edit `ei`:
        let slot_has_edit = |slot: usize| -> bool {
            slot > 0 && es.carrying_haps.contains(&top_alt_haps[slot - 1])
        };
        let mut post_00 = f64::NEG_INFINITY;
        let mut post_01 = f64::NEG_INFINITY;
        let mut post_11 = f64::NEG_INFINITY;
        for &(i, j, post) in &pair_posts {
            let hi_has = slot_has_edit(i);
            let hj_has = slot_has_edit(j);
            match (hi_has, hj_has) {
                (false, false) => post_00 = post_00.max(post),
                (true, false) | (false, true) => post_01 = post_01.max(post),
                (true, true) => post_11 = post_11.max(post),
            }
        }
        // Check if MAP diploid pair `(best_i, best_j)` is a true compound-het (`1/2`) at this locus:
        // one winning haplotype carries `ei` and the partner winning haplotype carries a distinct
        // overlapping/adjacent non-SNV edit (e.g. -2 bp del + +2 bp ins in the same STR).
        let is_compound_het = best_pair.0 > 0
            && best_pair.1 > 0
            && best_pair.0 != best_pair.1
            && (slot_has_edit(best_pair.0) ^ slot_has_edit(best_pair.1))
            && {
                let partner_slot = if slot_has_edit(best_pair.0) {
                    best_pair.1
                } else {
                    best_pair.0
                };
                let partner_hi = top_alt_haps[partner_slot - 1];
                let e_s = es.rel_pos;
                let e_e = es.rel_pos + es.ref_a.len();
                hap_edit_indices[partner_hi].iter().any(|&other_ei| {
                    if other_ei == ei {
                        return false;
                    }
                    let oe = &edit_specs[other_ei];
                    let o_s = oe.rel_pos;
                    let o_e = oe.rel_pos + oe.ref_a.len();
                    o_s <= e_e + 2 && e_s <= o_e + 2
                })
            };

        let (diploid_gt_code, diploid_gq, diploid_qual) =
            if post_00.is_finite() && (post_01.is_finite() || post_11.is_finite()) {
                let max_nonref = post_01.max(post_11);
                let qual_phred =
                    (10.0 * (max_nonref - post_00).max(0.0) / std::f64::consts::LN_10)
                        .clamp(0.0, 999.0) as f32;
                let mut scores = [post_00, post_01, post_11];
                let (best_code, best_s, second_s) = if post_11 >= post_01 && post_11 >= post_00 {
                    (2u8, post_11, post_01.max(post_00))
                } else if post_01 >= post_00 {
                    let code = if is_compound_het { 3u8 } else { 1u8 };
                    (code, post_01, post_11.max(post_00))
                } else {
                    scores.sort_by(|a, b| b.total_cmp(a));
                    (0u8, scores[0], scores[1])
                };
                let gq = if best_s.is_finite() && second_s.is_finite() {
                    (10.0 * (best_s - second_s).max(0.0) / std::f64::consts::LN_10)
                        .round()
                        .clamp(0.0, 99.0) as u16
                } else {
                    0
                };
                (best_code, gq, qual_phred)
            } else {
                (0u8, 0u16, 0.0f32)
            };

        let genomic_pos = target.padded_start + win_s + es.rel_pos as u32;
        out.push(AssembledVariant {
            chrom_id: target.chrom_id,
            target_id,
            pos: genomic_pos,
            ref_allele: es.ref_a.clone(),
            alt_allele: es.alt_a.clone(),
            alt_count: final_alt,
            ref_count_local: scaled_ref.max(es.ref_local),
            alt_fwd: es.alt_fwd,
            alt_rev: es.alt_rev,
            alt_f1r2: es.alt_f1r2,
            alt_f2r1: es.alt_f2r1,
            bq_sum: (mean_bq_eff * final_alt as f64).round() as u64,
            mapq_sum: (mean_mapq_eff * final_alt as f64).round() as u64,
            haplotype_lod: es.lod_sum,
            is_itd: es.is_itd,
            diploid_gt_code,
            diploid_gq,
            diploid_qual,
        });
    }
    let mut probes = Vec::new();
    if collect_probes && !winning_hap_indices.is_empty() {
        let mut his: Vec<usize> = winning_hap_indices.into_iter().collect();
        his.sort_unstable();
        for hi in his {
            probes.push(TumorHaplotypeProbe {
                target_id,
                win_s,
                win_e,
                alt_hap: candidate_haps[hi].clone(),
            });
        }
    }
    (out, probes)
}

#[inline]
fn encode_kmer_2bit(seq: &[u8]) -> Option<u64> {
    let mut v = 0u64;
    for &b in seq {
        let c = base_to_2bit(b);
        if c >= 4 {
            return None;
        }
        v = (v << 2) | (c as u64);
    }
    Some(v)
}

/// Zero-clone in-place backtracking local de Bruijn graph assembler over 2-bit `u64` `(k-1)`-mers
/// with scaled step budget (`4000.max(ref_hap.len() * 8)`), reusing per-worker scratch maps.
fn assemble_local_dbg(
    ref_hap: &[u8],
    reads: &[(Vec<u8>, Vec<u8>, CompactReadMeta)],
    k: usize,
    min_edge_cnt: usize,
    scratch: &mut PairHmmScratch,
) -> Vec<Vec<u8>> {
    if ref_hap.len() < k + 2 || k > 31 {
        return Vec::new();
    }
    let node_k = k - 1;
    let node_mask = (1u64 << (2 * node_k)) - 1;
    let k_mask = (1u64 << (2 * k)) - 1;

    scratch.dbg_kmer_cnt.clear();
    for (seq, _, _) in reads {
        if seq.len() < k {
            continue;
        }
        let mut cur = 0u64;
        let mut valid = 0usize;
        for &b in seq {
            let c = base_to_2bit(b);
            if c >= 4 {
                cur = 0;
                valid = 0;
                continue;
            }
            cur = ((cur << 2) | (c as u64)) & k_mask;
            valid += 1;
            if valid >= k {
                *scratch.dbg_kmer_cnt.entry(cur).or_insert(0) += 1;
            }
        }
    }

    scratch.dbg_adj.clear();
    {
        let mut cur = 0u64;
        let mut valid = 0usize;
        for &b in ref_hap {
            let c = base_to_2bit(b);
            if c >= 4 {
                cur = 0;
                valid = 0;
                continue;
            }
            cur = ((cur << 2) | (c as u64)) & k_mask;
            valid += 1;
            if valid >= k {
                let node = (cur >> 2) & node_mask;
                let edge_b = (cur & 3) as usize;
                let slot = scratch.dbg_adj.entry(node).or_insert([0; 4]);
                slot[edge_b] = slot[edge_b].max(1000);
            }
        }
    }
    let mut non_ref_edges = 0usize;
    for (&km, &cnt) in &scratch.dbg_kmer_cnt {
        if (cnt as usize) >= min_edge_cnt {
            let node = (km >> 2) & node_mask;
            let edge_b = (km & 3) as usize;
            let slot = scratch.dbg_adj.entry(node).or_insert([0; 4]);
            if slot[edge_b] == 0 {
                non_ref_edges += 1;
            }
            slot[edge_b] = slot[edge_b].max(cnt);
        }
    }
    // Zero non-reference branches with >= min_edge_cnt => only `ref_hap` exists in the DBG!
    if non_ref_edges == 0 {
        return Vec::new();
    }

    let Some(start_node) = encode_kmer_2bit(&ref_hap[..node_k]) else {
        return Vec::new();
    };
    let Some(end_node) = encode_kmer_2bit(&ref_hap[ref_hap.len() - node_k..]) else {
        return Vec::new();
    };

    let mut paths: Vec<Vec<u8>> = Vec::new();
    scratch.dbg_cur_seq.clear();
    scratch.dbg_cur_seq.extend_from_slice(&ref_hap[..node_k]);
    scratch.dbg_visited.clear();
    scratch.dbg_visited.insert(start_node);

    let max_len = ref_hap.len() + 180;
    let step_cap = 4000usize.max(ref_hap.len() * 8);
    let mut steps = 0usize;

    #[allow(clippy::too_many_arguments)]
    fn dfs(
        node: u64,
        end_node: u64,
        node_mask: u64,
        max_len: usize,
        step_cap: usize,
        ref_hap: &[u8],
        adj: &FxHashMap<u64, [u32; 4]>,
        cur_seq: &mut Vec<u8>,
        visited: &mut FxHashSet<u64>,
        paths: &mut Vec<Vec<u8>>,
        steps: &mut usize,
    ) {
        *steps += 1;
        if *steps > step_cap || paths.len() >= 12 {
            return;
        }
        if node == end_node && cur_seq.len() > ref_hap.len().saturating_sub(100) {
            if cur_seq.as_slice() != ref_hap {
                paths.push(cur_seq.clone());
            }
            return;
        }
        if cur_seq.len() >= max_len {
            return;
        }
        let Some(&weights) = adj.get(&node) else {
            return;
        };
        let mut order = [0usize, 1, 2, 3];
        order.sort_unstable_by(|&a, &b| weights[b].cmp(&weights[a]).then_with(|| a.cmp(&b)));
        for b_idx in order {
            if weights[b_idx] == 0 {
                break;
            }
            let next_node = ((node << 2) | (b_idx as u64)) & node_mask;
            if visited.contains(&next_node) {
                continue;
            }
            visited.insert(next_node);
            cur_seq.push(decode_base_2bit(b_idx as u8));
            dfs(
                next_node, end_node, node_mask, max_len, step_cap, ref_hap, adj, cur_seq, visited,
                paths, steps,
            );
            cur_seq.pop();
            visited.remove(&next_node);
            if *steps > step_cap || paths.len() >= 6 {
                return;
            }
        }
    }

    dfs(
        start_node,
        end_node,
        node_mask,
        max_len,
        step_cap,
        ref_hap,
        &scratch.dbg_adj,
        &mut scratch.dbg_cur_seq,
        &mut scratch.dbg_visited,
        &mut paths,
        &mut steps,
    );
    paths
}

/// Probe a single soft-clipped read for ITD or large-deletion events `(rel_anchor, delta_len)`.
fn probe_clip_indel_events(
    ref_hap: &[u8],
    win_s: u32,
    seq: &[u8],
    r: CompactReadMeta,
) -> smallvec::SmallVec<[(usize, i16); 2]> {
    let mut events = smallvec::SmallVec::new();
    if r.right_clip >= 12 && seq.len() > r.right_clip as usize + 15 {
        let clip_len = r.right_clip as usize;
        let clip_seq = &seq[seq.len() - clip_len..];
        let anchor_end = (r.local_start.saturating_sub(win_s) as usize
            + (seq.len() - r.left_clip as usize - clip_len))
            .min(ref_hap.len());
        let probe = &clip_seq[..12.min(clip_seq.len())];
        if !probe.contains(&b'N') {
            let mut best_hit: Option<(usize, usize)> = None;
            for hit in memchr::memmem::find_iter(ref_hap, probe) {
                let d = hit.abs_diff(anchor_end);
                let valid = (hit < anchor_end && (15..=180).contains(&(anchor_end - hit)))
                    || (hit > anchor_end + 10 && hit - anchor_end <= 120);
                if valid && best_hit.is_none_or(|(_, bd)| d < bd) {
                    best_hit = Some((hit, d));
                }
            }
            if let Some((hit, _)) = best_hit {
                if hit < anchor_end {
                    events.push((anchor_end, (anchor_end - hit) as i16));
                } else {
                    events.push((anchor_end, -((hit - anchor_end) as i16)));
                }
            }
        }
    }
    if r.left_clip >= 12 && seq.len() > r.left_clip as usize + 15 {
        let clip_len = r.left_clip as usize;
        let clip_seq = &seq[..clip_len];
        let anchor_start = r.local_start.saturating_sub(win_s) as usize;
        if anchor_start < ref_hap.len() {
            let probe = &clip_seq[clip_len.saturating_sub(12)..];
            if !probe.contains(&b'N') {
                let mut best_hit: Option<(usize, usize)> = None;
                for hit in memchr::memmem::find_iter(ref_hap, probe) {
                    let hit_end = hit + probe.len();
                    let d = hit_end.abs_diff(anchor_start);
                    let valid = (hit_end > anchor_start
                        && (15..=180).contains(&(hit_end - anchor_start)))
                        || (hit_end + 10 < anchor_start && anchor_start - hit_end <= 120);
                    if valid && best_hit.is_none_or(|(_, bd)| d < bd) {
                        best_hit = Some((hit_end, d));
                    }
                }
                if let Some((hit_end, _)) = best_hit {
                    if hit_end > anchor_start {
                        events.push((anchor_start, (hit_end - anchor_start) as i16));
                    } else {
                        events.push((hit_end, -((anchor_start - hit_end) as i16)));
                    }
                }
            }
        }
    }
    events
}

/// Returns `true` if a soft-clip probe is low-complexity (homopolymer or dinucleotide STR)
/// and therefore prone to spurious repeat matches inside `synthesize_clip_itd_and_del_haplotypes`.
#[inline]
fn is_low_complexity_probe(probe: &[u8]) -> bool {
    let n = probe.len();
    if n < 8 {
        return true;
    }
    let mut cnt = [0usize; 4];
    for &b in probe {
        let c = base_to_2bit(b);
        if c >= 4 {
            return true;
        }
        cnt[c as usize] += 1;
    }
    cnt.sort_unstable();
    // Single base >= 75% OR top two bases >= 92% with alternating/repetitive dimers
    if cnt[3] * 4 >= n * 3 {
        return true;
    }
    if (cnt[2] + cnt[3]) * 12 >= n * 11 {
        let mut p2_eq = 0usize;
        for i in 2..n {
            if probe[i] == probe[i - 2] {
                p2_eq += 1;
            }
        }
        if p2_eq * 4 >= (n - 2) * 3 {
            return true;
        }
    }
    false
}

/// Support-ranked soft-clip ITD & large deletion haplotype synthesizer (nearest-hit `find_iter`).
/// Requires `>=12 bp` non-low-complexity clip probes and `>=2` supporting reads per candidate
/// haplotype so 1-read repeat/Alu clip artifacts cannot trigger spurious large-deletion calls.
fn synthesize_clip_itd_and_del_haplotypes(
    ref_hap: &[u8],
    win_s: u32,
    reads: &[(Vec<u8>, Vec<u8>, CompactReadMeta)],
) -> Vec<Vec<u8>> {
    let mut counts: FxHashMap<Vec<u8>, u32> = FxHashMap::default();
    for (seq, _, r) in reads {
        if r.right_clip >= 12 && seq.len() > r.right_clip as usize + 15 {
            let clip_len = r.right_clip as usize;
            let clip_seq = &seq[seq.len() - clip_len..];
            let anchor_end = (r.local_start.saturating_sub(win_s) as usize
                + (seq.len() - r.left_clip as usize - clip_len))
                .min(ref_hap.len());
            let probe = &clip_seq[..12.min(clip_seq.len())];
            if !is_low_complexity_probe(probe) {
                let mut best_hit: Option<(usize, usize)> = None;
                for hit in memchr::memmem::find_iter(ref_hap, probe) {
                    let d = hit.abs_diff(anchor_end);
                    let valid = (hit < anchor_end && (15..=150).contains(&(anchor_end - hit)))
                        || (hit > anchor_end + 8 && hit - anchor_end <= 100);
                    if valid && best_hit.is_none_or(|(_, bd)| d < bd) {
                        best_hit = Some((hit, d));
                    }
                }
                if let Some((hit, _)) = best_hit {
                    let hap = if hit < anchor_end {
                        let dup = &ref_hap[hit..anchor_end];
                        let mut h = Vec::with_capacity(ref_hap.len() + dup.len());
                        h.extend_from_slice(&ref_hap[..anchor_end]);
                        h.extend_from_slice(dup);
                        h.extend_from_slice(&ref_hap[anchor_end..]);
                        h
                    } else {
                        let mut h = Vec::with_capacity(ref_hap.len());
                        h.extend_from_slice(&ref_hap[..anchor_end]);
                        h.extend_from_slice(&ref_hap[hit..]);
                        h
                    };
                    *counts.entry(hap).or_insert(0) += 1;
                }
            }
        }
        if r.left_clip >= 12 && seq.len() > r.left_clip as usize + 15 {
            let clip_len = r.left_clip as usize;
            let clip_seq = &seq[..clip_len];
            let anchor_start = r.local_start.saturating_sub(win_s) as usize;
            if anchor_start < ref_hap.len() {
                let probe = &clip_seq[clip_len.saturating_sub(12)..];
                if !is_low_complexity_probe(probe) {
                    let mut best_hit: Option<(usize, usize)> = None;
                    for hit in memchr::memmem::find_iter(ref_hap, probe) {
                        let hit_end = hit + probe.len();
                        let d = hit_end.abs_diff(anchor_start);
                        let valid = (hit_end > anchor_start
                            && (15..=150).contains(&(hit_end - anchor_start)))
                            || (hit_end + 8 < anchor_start && anchor_start - hit_end <= 100);
                        if valid && best_hit.is_none_or(|(_, bd)| d < bd) {
                            best_hit = Some((hit_end, d));
                        }
                    }
                    if let Some((hit_end, _)) = best_hit {
                        let hap = if hit_end > anchor_start {
                            let dup = &ref_hap[anchor_start..hit_end];
                            let mut h = Vec::with_capacity(ref_hap.len() + dup.len());
                            h.extend_from_slice(&ref_hap[..anchor_start]);
                            h.extend_from_slice(dup);
                            h.extend_from_slice(&ref_hap[anchor_start..]);
                            h
                        } else {
                            let mut h = Vec::with_capacity(ref_hap.len());
                            h.extend_from_slice(&ref_hap[..hit_end]);
                            h.extend_from_slice(&ref_hap[anchor_start..]);
                            h
                        };
                        *counts.entry(hap).or_insert(0) += 1;
                    }
                }
            }
        }
    }
    let mut ranked: Vec<(Vec<u8>, u32)> = counts.into_iter().filter(|(_, c)| *c >= 2).collect();
    ranked.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    ranked.into_iter().take(4).map(|(h, _)| h).collect()
}

fn is_tandem_dup(ref_hap: &[u8], pos: usize, ins: &[u8]) -> bool {
    if ins.len() < 12 {
        return false;
    }
    let check_s = pos.saturating_sub(ins.len() + 4);
    let check_e = (pos + ins.len() + 4).min(ref_hap.len());
    memchr::memmem::find(&ref_hap[check_s..check_e], &ins[..12]).is_some()
}

pub fn pair_hmm_log_lik(q: &[u8], qual: &[u8], h: &[u8], approx_h_start: usize) -> f64 {
    let mut scratch = PairHmmScratch::new();
    pair_hmm_log_lik_banded(q, qual, h, approx_h_start, 40, &mut scratch)
}

pub fn pair_hmm_log_lik_with_scratch(
    q: &[u8],
    qual: &[u8],
    h: &[u8],
    approx_h_start: usize,
    scratch: &mut PairHmmScratch,
) -> f64 {
    pair_hmm_log_lik_banded(q, qual, h, approx_h_start, 40, scratch)
}

#[inline]
fn exact_match_pair_hmm_ll(m: usize, qual: &[u8], ln_match: &[f64; 64]) -> f64 {
    const LN_STAY_M: f64 = -0.0002;
    let mut ll = (m as f64) * LN_STAY_M;
    for i in 0..m {
        let q_idx = (qual.get(i).copied().unwrap_or(25) as usize).min(63);
        ll += ln_match[q_idx];
    }
    ll
}

/// Vectorizable stack-allocated `f32` GATK forward Pair-HMM (matches GATK4 `VectorLoglessPairHMM`):
/// splits `cur_m`/`cur_i` (zero horizontal dependency -> NEON `f32x4` SIMD) from the tight
/// register-carried `cur_d` recurrence; returns `None` on underflow/overflow for exact `f64` fallback.
#[allow(clippy::needless_range_loop)]
fn pair_hmm_log_lik_banded_f32<const HAS_N: bool>(
    q: &[u8],
    qual: &[u8],
    h: &[u8],
    center_shift: i32,
    band: usize,
    scratch: &PairHmmScratch,
) -> Option<f64> {
    const MAX_STACK_W: usize = 95;
    let m = q.len();
    let n = h.len();
    let width = 2 * band + 1;
    if width > MAX_STACK_W {
        return None;
    }

    const INIT_SCALE: f32 = 1.0e28;
    const LN_INIT_SCALE: f64 = 28.0 * std::f64::consts::LN_10;
    const P_GAP_OPEN: f32 = 1.0e-4;
    const P_GAP_EXT: f32 = 0.1;
    const P_STAY_M: f32 = 0.999_800_019_998_666_7_f64 as f32; // exp(-0.0002)
    const P_GAP_TO_M: f32 = 0.900_000_464_644_940_2_f64 as f32; // exp(-0.10536)
    const P_INS_EMIT: f32 = 0.25;

    // Index `width` stays permanently 0.0f32 so `prev_m[b+1]`/`prev_i[b+1]` need no branch.
    let mut cur_m = [0.0f32; MAX_STACK_W + 1];
    let mut cur_i = [0.0f32; MAX_STACK_W + 1];
    let mut cur_d = [0.0f32; MAX_STACK_W + 1];
    let mut prev_m = [0.0f32; MAX_STACK_W + 1];
    let mut prev_i = [0.0f32; MAX_STACK_W + 1];
    let mut prev_d = [0.0f32; MAX_STACK_W + 1];

    for (b, slot) in cur_m[..width].iter_mut().enumerate() {
        let j = center_shift + (b as i32 - band as i32);
        if j >= 0 && j <= n as i32 {
            *slot = INIT_SCALE;
        }
    }

    let mut ln_scale_accum = LN_INIT_SCALE;

    for i in 1..=m {
        std::mem::swap(&mut prev_m, &mut cur_m);
        std::mem::swap(&mut prev_i, &mut cur_i);
        std::mem::swap(&mut prev_d, &mut cur_d);

        let qb = q[i - 1];
        let q_idx = (qual.get(i - 1).copied().unwrap_or(25) as usize).min(63);
        let p_match = scratch.p_match_f32[q_idx];
        let p_mismatch = scratch.p_mismatch_f32[q_idx];

        let base_j = (i as i32) + center_shift - (band as i32);
        let b_lo = (1 - base_j).clamp(0, width as i32) as usize;
        let b_hi = (n as i32 - base_j + 1).clamp(0, width as i32) as usize;

        if b_lo >= b_hi {
            return None;
        }
        if b_lo > 0 {
            cur_m[..b_lo].fill(0.0);
            cur_i[..b_lo].fill(0.0);
            cur_d[..b_lo].fill(0.0);
        }
        if b_hi < width {
            cur_m[b_hi..width].fill(0.0);
            cur_i[b_hi..width].fill(0.0);
            cur_d[b_hi..width].fill(0.0);
        }

        let len = b_hi - b_lo;
        let h_start = (base_j + b_lo as i32 - 1) as usize;
        let h_slice = &h[h_start..h_start + len];
        let pm0 = &prev_m[b_lo..b_hi];
        let pi0 = &prev_i[b_lo..b_hi];
        let pd0 = &prev_d[b_lo..b_hi];
        let pm1 = &prev_m[b_lo + 1..b_hi + 1];
        let pi1 = &prev_i[b_lo + 1..b_hi + 1];
        let cm_s = &mut cur_m[b_lo..b_hi];
        let ci_s = &mut cur_i[b_lo..b_hi];

        // Pass 1: branchless NEON `f32x4` vectorizable M & I states
        for k in 0..len {
            let hb = h_slice[k];
            let emit = if HAS_N && (qb == b'N' || hb == b'N') {
                P_INS_EMIT
            } else if qb == hb {
                p_match
            } else {
                p_mismatch
            };
            cm_s[k] = emit * (pm0[k] * P_STAY_M + (pi0[k] + pd0[k]) * P_GAP_TO_M);
            ci_s[k] = P_INS_EMIT * (pm1[k] * P_GAP_OPEN + pi1[k] * P_GAP_EXT);
        }

        // Pass 2: register-carried horizontal D recurrence + row_max
        let cd_s = &mut cur_d[b_lo..b_hi];
        let mut m_prev = 0.0f32;
        let mut d_prev = 0.0f32;
        let mut row_max = 0.0f32;
        for k in 0..len {
            let cd = m_prev * P_GAP_OPEN + d_prev * P_GAP_EXT;
            cd_s[k] = cd;
            let cm = cm_s[k];
            let ci = ci_s[k];
            let m3 = cm.max(ci).max(cd);
            if m3 > row_max {
                row_max = m3;
            }
            m_prev = cm;
            d_prev = cd;
        }

        if row_max <= 0.0 || !row_max.is_finite() {
            return None;
        }
        if row_max < 1.0e-12 {
            for k in 0..len {
                cm_s[k] *= INIT_SCALE;
                ci_s[k] *= INIT_SCALE;
                cd_s[k] *= INIT_SCALE;
            }
            ln_scale_accum += LN_INIT_SCALE;
        }
    }

    let mut total_prob = 0.0f64;
    for b in 0..width {
        total_prob += (cur_m[b] as f64) + (cur_i[b] as f64);
    }
    if total_prob <= 0.0 || !total_prob.is_finite() {
        None
    } else {
        Some(total_prob.ln() - ln_scale_accum)
    }
}

pub fn pair_hmm_log_lik_banded(
    q: &[u8],
    qual: &[u8],
    h: &[u8],
    approx_h_start: usize,
    band: usize,
    scratch: &mut PairHmmScratch,
) -> f64 {
    let m = q.len();
    let n = h.len();
    if m == 0 || n == 0 {
        return -1e9;
    }

    let q_has_n = memchr::memchr(b'N', q).is_some();
    // Instant O(m) 0-mismatch fast-path at `approx_h_start` (skips 3 `memmem` scans on ~70% of REF reads!)
    if !q_has_n && approx_h_start + m <= n && q == &h[approx_h_start..approx_h_start + m] {
        return exact_match_pair_hmm_ll(m, qual, &scratch.ln_match);
    }

    let mut center_shift = approx_h_start as i32;
    if m >= 20 {
        // O(1) exact-anchor check: if any of the 3 11-bp probes matches `h` directly at
        // `approx_h_start + probe_off` (distance 0), no `memmem` scan can strictly beat `dist == 0`.
        let probes = [0usize, m / 2 - 5, m - 11];
        let mut anchored_at_zero = false;
        if approx_h_start + m <= n {
            for &probe_off in &probes {
                let needle = &q[probe_off..probe_off + 11];
                if q_has_n && memchr::memchr(b'N', needle).is_some() {
                    continue;
                }
                if needle == &h[approx_h_start + probe_off..approx_h_start + probe_off + 11] {
                    anchored_at_zero = true;
                    break;
                }
            }
        }
        if !anchored_at_zero {
            let mut best_dist = i32::MAX;
            for &probe_off in &probes {
                let needle = &q[probe_off..probe_off + 11];
                if q_has_n && memchr::memchr(b'N', needle).is_some() {
                    continue;
                }
                for pos in memchr::memmem::find_iter(h, needle).take(4) {
                    let cand = pos as i32 - probe_off as i32;
                    let dist = (cand - approx_h_start as i32).abs();
                    if dist < best_dist {
                        best_dist = dist;
                        center_shift = cand;
                    }
                }
            }
        }
    }

    // Exact 0-mismatch fast-path at shifted anchor: if `q` matches `h[cs..cs+m]` identically with no `N`,
    // gap-path probability mass is < 1e-4, so exact log-likelihood is computed in O(m) without DP!
    if !q_has_n && center_shift >= 0 {
        let cs = center_shift as usize;
        if cs + m <= n && q == &h[cs..cs + m] {
            return exact_match_pair_hmm_ll(m, qual, &scratch.ln_match);
        }
    }

    // Fast vectorizable `f32` Pair-HMM first (GATK4 `VectorLoglessPairHMM`), falling back to exact
    // `f64` DP on underflow/overflow or wide custom bands (`2 * band + 1 > 95`).
    let has_n = q_has_n || memchr::memchr(b'N', h).is_some();
    let f32_ll = if has_n {
        pair_hmm_log_lik_banded_f32::<true>(q, qual, h, center_shift, band, scratch)
    } else {
        pair_hmm_log_lik_banded_f32::<false>(q, qual, h, center_shift, band, scratch)
    };
    if let Some(ll) = f32_ll {
        return ll;
    }

    // Exact `f64` fallback (ZERO exp()/ln() inside DP loop!):
    // Initialized at `INIT_SCALE = 1e200` and dynamically rescaled by `1e200` if row_max < 1e-100.
    let width = 2 * band + 1;
    const INIT_SCALE: f64 = 1e200;
    const LN_INIT_SCALE: f64 = 200.0 * std::f64::consts::LN_10;
    const P_GAP_OPEN: f64 = 1.0e-4; // exp(-9.21034)
    const P_GAP_EXT: f64 = 0.1; // exp(-ln(10))
    const P_STAY_M: f64 = 0.999_800_019_998_666_7; // exp(-0.0002)
    const P_GAP_TO_M: f64 = 0.900_000_464_644_940_2; // exp(-0.10536)
    const P_INS_EMIT: f64 = 0.25;

    scratch.cur_m.clear();
    scratch.cur_m.resize(width, 0.0);
    scratch.cur_i.clear();
    scratch.cur_i.resize(width, 0.0);
    scratch.cur_d.clear();
    scratch.cur_d.resize(width, 0.0);
    scratch.prev_m.clear();
    scratch.prev_m.resize(width, 0.0);
    scratch.prev_i.clear();
    scratch.prev_i.resize(width, 0.0);
    scratch.prev_d.clear();
    scratch.prev_d.resize(width, 0.0);

    for (b, slot) in scratch.cur_m.iter_mut().enumerate().take(width) {
        let j = center_shift + (b as i32 - band as i32);
        if j >= 0 && j <= n as i32 {
            *slot = INIT_SCALE;
        }
    }

    let mut ln_scale_accum = LN_INIT_SCALE;

    for i in 1..=m {
        std::mem::swap(&mut scratch.prev_m, &mut scratch.cur_m);
        std::mem::swap(&mut scratch.prev_i, &mut scratch.cur_i);
        std::mem::swap(&mut scratch.prev_d, &mut scratch.cur_d);
        scratch.cur_m.fill(0.0);
        scratch.cur_i.fill(0.0);
        scratch.cur_d.fill(0.0);

        let qb = q[i - 1];
        let q_idx = (qual.get(i - 1).copied().unwrap_or(25) as usize).min(63);
        let p_match = scratch.p_match[q_idx];
        let p_mismatch = scratch.p_mismatch[q_idx];

        let base_j = (i as i32) + center_shift - (band as i32);
        let b_lo = (1 - base_j).clamp(0, width as i32) as usize;
        let b_hi = (n as i32 - base_j + 1).clamp(0, width as i32) as usize;
        let mut row_max = 0.0f64;

        for b in b_lo..b_hi {
            let j = (base_j + b as i32) as usize;
            let hb = h[j - 1];
            let emit = if qb == b'N' || hb == b'N' {
                P_INS_EMIT
            } else if qb == hb {
                p_match
            } else {
                p_mismatch
            };

            let cm = emit
                * (scratch.prev_m[b] * P_STAY_M
                    + (scratch.prev_i[b] + scratch.prev_d[b]) * P_GAP_TO_M);
            scratch.cur_m[b] = cm;

            let ci = if b + 1 < width {
                P_INS_EMIT
                    * (scratch.prev_m[b + 1] * P_GAP_OPEN + scratch.prev_i[b + 1] * P_GAP_EXT)
            } else {
                0.0
            };
            scratch.cur_i[b] = ci;

            let cd = if b > 0 {
                scratch.cur_m[b - 1] * P_GAP_OPEN + scratch.cur_d[b - 1] * P_GAP_EXT
            } else {
                0.0
            };
            scratch.cur_d[b] = cd;

            let m3 = cm.max(ci).max(cd);
            if m3 > row_max {
                row_max = m3;
            }
        }

        if row_max > 0.0 && row_max < 1e-100 {
            for b in b_lo..b_hi {
                scratch.cur_m[b] *= INIT_SCALE;
                scratch.cur_i[b] *= INIT_SCALE;
                scratch.cur_d[b] *= INIT_SCALE;
            }
            ln_scale_accum += LN_INIT_SCALE;
        }
    }

    // Sum M + I probabilities across the final row (standard forward Pair-HMM marginalization).
    let mut total_prob = 0.0f64;
    for b in 0..width {
        total_prob += scratch.cur_m[b] + scratch.cur_i[b];
    }
    if total_prob <= 0.0 || !total_prob.is_finite() {
        -1e18
    } else {
        total_prob.ln() - ln_scale_accum
    }
}

#[derive(Copy, Clone, Debug, Eq, PartialEq)]
enum AlignStep {
    Match,
    Mismatch,
    Del, // consumes ref only
    Ins, // consumes alt only
}

/// Extract minimal, left-aligned, parsimonious atomic variant representation(s) `(rel_pos, ref, alt)`
/// using affine-gap global Needleman-Wunsch alignment over the trimmed differing span.
/// Cleanly decomposes phased SNPs + indels and opposite-length indels without collapsing them!
pub fn diff_haplotypes_minimal(ref_hap: &[u8], alt_hap: &[u8]) -> Vec<(usize, Vec<u8>, Vec<u8>)> {
    if ref_hap == alt_hap {
        return Vec::new();
    }

    // Trim exact common prefix & suffix first so DP runs only over the minimal differing core.
    let mut prefix = 0usize;
    let min_len = ref_hap.len().min(alt_hap.len());
    while prefix < min_len && ref_hap[prefix] == alt_hap[prefix] {
        prefix += 1;
    }
    let mut r_end = ref_hap.len();
    let mut a_end = alt_hap.len();
    while r_end > prefix && a_end > prefix && ref_hap[r_end - 1] == alt_hap[a_end - 1] {
        r_end -= 1;
        a_end -= 1;
    }

    // Fast path for a pure single insertion or pure single deletion (zero mismatches inside span)
    if prefix == r_end || prefix == a_end {
        return vec![left_align_atomic_edit(ref_hap, prefix, r_end, &alt_hap[prefix..a_end])];
    }

    let r_sub = &ref_hap[prefix..r_end];
    let a_sub = &alt_hap[prefix..a_end];
    let nr = r_sub.len();
    let na = a_sub.len();

    // Fast path for pure equal-length short substitutions (<= 6 bp)
    if nr == na && nr <= 6 {
        return decompose_equal_len_span(ref_hap, alt_hap, prefix, r_end);
    }

    // Affine-gap global Needleman-Wunsch DP on (r_sub, a_sub)
    let neg_inf: i32 = -1_000_000_000;
    const MATCH: i32 = 2;
    const MISMATCH: i32 = -4;
    const GAP_OPEN: i32 = -6;
    const GAP_EXT: i32 = -1;

    let cols = na + 1;
    // If span is huge (> 1200 bp, rare), fall back to single minimal edit
    if (nr + 1) * cols > 1_500_000 {
        return vec![left_align_atomic_edit(ref_hap, prefix, r_end, a_sub)];
    }

    let mut m_dp = vec![neg_inf; (nr + 1) * cols];
    let mut d_dp = vec![neg_inf; (nr + 1) * cols];
    let mut i_dp = vec![neg_inf; (nr + 1) * cols];
    // Backtrack state encoded as: bits 0..2 = prev state (0=M,1=D,2=I) for M, bits 2..4 for D, bits 4..6 for I
    let mut bt = vec![0u8; (nr + 1) * cols];

    m_dp[0] = 0;
    for j in 1..=na {
        i_dp[j] = GAP_OPEN + (j as i32) * GAP_EXT;
        bt[j] |= if j == 1 { 0 } else { 2 << 4 };
    }
    for i in 1..=nr {
        d_dp[i * cols] = GAP_OPEN + (i as i32) * GAP_EXT;
        bt[i * cols] |= if i == 1 { 0 } else { 1 << 2 };
    }

    for i in 1..=nr {
        let rb = r_sub[i - 1];
        for j in 1..=na {
            let idx = i * cols + j;
            let up = (i - 1) * cols + j;
            let left = i * cols + (j - 1);
            let diag = (i - 1) * cols + (j - 1);

            // D state (deletion from ref: consumes r_sub[i-1])
            let d_from_m = m_dp[up] + GAP_OPEN + GAP_EXT;
            let d_from_d = d_dp[up] + GAP_EXT;
            let (d_val, d_prev) = if d_from_d >= d_from_m {
                (d_from_d, 1u8)
            } else {
                (d_from_m, 0u8)
            };
            d_dp[idx] = d_val;

            // I state (insertion into alt: consumes a_sub[j-1])
            let i_from_m = m_dp[left] + GAP_OPEN + GAP_EXT;
            let i_from_i = i_dp[left] + GAP_EXT;
            let (i_val, i_prev) = if i_from_i >= i_from_m {
                (i_from_i, 2u8)
            } else {
                (i_from_m, 0u8)
            };
            i_dp[idx] = i_val;

            // M state (match or mismatch)
            let sub_s = if rb == a_sub[j - 1] { MATCH } else { MISMATCH };
            let mut m_best = m_dp[diag];
            let mut m_prev = 0u8;
            if d_dp[diag] > m_best {
                m_best = d_dp[diag];
                m_prev = 1;
            }
            if i_dp[diag] > m_best {
                m_best = i_dp[diag];
                m_prev = 2;
            }
            m_dp[idx] = m_best + sub_s;
            bt[idx] = m_prev | (d_prev << 2) | (i_prev << 4);
        }
    }

    // Backtrack from (nr, na)
    let end_idx = nr * cols + na;
    let mut state = 0u8;
    let mut best_end = m_dp[end_idx];
    if d_dp[end_idx] > best_end {
        best_end = d_dp[end_idx];
        state = 1;
    }
    if i_dp[end_idx] > best_end {
        state = 2;
    }

    let mut steps: Vec<AlignStep> = Vec::with_capacity(nr + na);
    let mut ci = nr;
    let mut cj = na;
    while ci > 0 || cj > 0 {
        let code = bt[ci * cols + cj];
        match state {
            0 => {
                let prev = code & 3;
                let step = if r_sub[ci - 1] == a_sub[cj - 1] {
                    AlignStep::Match
                } else {
                    AlignStep::Mismatch
                };
                steps.push(step);
                ci -= 1;
                cj -= 1;
                state = prev;
            }
            1 => {
                let prev = (code >> 2) & 3;
                steps.push(AlignStep::Del);
                ci -= 1;
                state = prev;
            }
            _ => {
                let prev = (code >> 4) & 3;
                steps.push(AlignStep::Ins);
                cj -= 1;
                state = prev;
            }
        }
    }
    steps.reverse();

    // Walk aligned steps and group adjacent non-match runs into atomic edits.
    // Separate events whenever >= 2 consecutive Match bases intervene (or > 1 Match for indels).
    let mut events: Vec<(usize, Vec<u8>, Vec<u8>)> = Vec::new();
    let mut r_pos = prefix;
    let mut a_pos = prefix;
    let mut s_idx = 0usize;

    while s_idx < steps.len() {
        if steps[s_idx] == AlignStep::Match {
            r_pos += 1;
            a_pos += 1;
            s_idx += 1;
            continue;
        }
        let ev_r_start = r_pos;
        let ev_a_start = a_pos;
        let mut has_indel = false;
        while s_idx < steps.len() {
            match steps[s_idx] {
                AlignStep::Mismatch => {
                    r_pos += 1;
                    a_pos += 1;
                    s_idx += 1;
                }
                AlignStep::Del => {
                    has_indel = true;
                    r_pos += 1;
                    s_idx += 1;
                }
                AlignStep::Ins => {
                    has_indel = true;
                    a_pos += 1;
                    s_idx += 1;
                }
                AlignStep::Match => {
                    // Merge a 1-bp match gap ONLY between nearby mismatches (creating a <= 4bp gapped MNV like BRAF),
                    // NEVER merge across a match gap into/from an indel!
                    if !has_indel
                        && s_idx + 1 < steps.len()
                        && steps[s_idx + 1] == AlignStep::Mismatch
                        && (r_pos - ev_r_start) < 3
                    {
                        r_pos += 1;
                        a_pos += 1;
                        s_idx += 1;
                    } else {
                        break;
                    }
                }
            }
        }
        events.push(left_align_atomic_edit(
            ref_hap,
            ev_r_start,
            r_pos,
            &alt_hap[ev_a_start..a_pos],
        ));
    }

    events
}

fn decompose_equal_len_span(
    ref_hap: &[u8],
    alt_hap: &[u8],
    start_off: usize,
    end_off: usize,
) -> Vec<(usize, Vec<u8>, Vec<u8>)> {
    let mut events = Vec::new();
    let mut i = start_off;
    while i < end_off {
        if ref_hap[i] == alt_hap[i] {
            i += 1;
            continue;
        }
        let s = i;
        let mut e = i + 1;
        while e < end_off {
            if ref_hap[e] != alt_hap[e] {
                e += 1;
            } else if e + 1 < end_off && ref_hap[e + 1] != alt_hap[e + 1] && (e - s) < 4 {
                e += 2;
            } else {
                break;
            }
        }
        events.push((s, ref_hap[s..e].to_vec(), alt_hap[s..e].to_vec()));
        i = e;
    }
    events
}

/// Normalize & left-align a single atomic edit replacing `ref_hap[r_s..r_e]` with `alt_slice`.
fn left_align_atomic_edit(
    ref_hap: &[u8],
    mut r_s: usize,
    mut r_e: usize,
    alt_slice: &[u8],
) -> (usize, Vec<u8>, Vec<u8>) {
    let mut alt_v = alt_slice.to_vec();
    let mut ref_v = ref_hap[r_s..r_e].to_vec();

    // Trim any shared suffix/prefix on the atomic slice
    while !ref_v.is_empty() && !alt_v.is_empty() && ref_v.last() == alt_v.last() {
        ref_v.pop();
        alt_v.pop();
        r_e -= 1;
    }
    let mut trim_p = 0usize;
    while trim_p < ref_v.len() && trim_p < alt_v.len() && ref_v[trim_p] == alt_v[trim_p] {
        trim_p += 1;
    }
    if trim_p > 0 {
        ref_v.drain(..trim_p);
        alt_v.drain(..trim_p);
        r_s += trim_p;
    }

    // Left-align pure insertions or pure deletions (VCF parsimony)
    if ref_v.is_empty() || alt_v.is_empty() {
        while r_s > 0 {
            let prev_r = ref_hap[r_s - 1];
            if alt_v.is_empty() && !ref_v.is_empty() && prev_r == *ref_v.last().unwrap() {
                r_s -= 1;
                r_e -= 1;
                ref_v.pop();
                ref_v.insert(0, prev_r);
            } else if ref_v.is_empty() && !alt_v.is_empty() && prev_r == *alt_v.last().unwrap() {
                r_s -= 1;
                r_e -= 1;
                alt_v.pop();
                alt_v.insert(0, prev_r);
            } else {
                break;
            }
        }
        // Prepend 1-bp left anchor (or right anchor at pos 0)
        if r_s > 0 {
            let anchor = ref_hap[r_s - 1];
            r_s -= 1;
            ref_v.insert(0, anchor);
            alt_v.insert(0, anchor);
        } else if r_e < ref_hap.len() {
            let anchor = ref_hap[r_e];
            ref_v.push(anchor);
            alt_v.push(anchor);
        }
    }

    (r_s, ref_v, alt_v)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_diff_haplotypes_left_align_and_mnv() {
        let r = b"ACGTAAAAACGT";
        let a = b"ACGTAAAACGT";
        let d = diff_haplotypes_minimal(r, a);
        assert_eq!(d.len(), 1);
        assert_eq!(d[0].0, 3);
        assert_eq!(d[0].1, b"TA");
        assert_eq!(d[0].2, b"T");

        let r2 = b"ACGTGTGACG";
        let a2 = b"ACGTAAGACG";
        let d2 = diff_haplotypes_minimal(r2, a2);
        assert_eq!(d2.len(), 1);
        assert_eq!(d2[0].0, 4);
        assert_eq!(d2[0].1, b"GT");
        assert_eq!(d2[0].2, b"AA");
    }

    #[test]
    fn test_diff_haplotypes_decomposes_phased_snp_plus_indel_and_opposite_indels() {
        // Phased SNP at pos 5 + 6-bp deletion at pos 30 -> MUST decompose into 2 atomic events, NOT a 31-bp delins!
        let r = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let mut a = r.to_vec();
        a[5] = b'T'; // SNP at 5 (C->T)
        a.drain(30..36); // 6-bp deletion
        let d = diff_haplotypes_minimal(r, &a);
        assert_eq!(d.len(), 2, "expected 2 independent atomic events, got {d:?}");
        assert_eq!(d[0].0, 5);
        assert_eq!(d[0].1, b"C");
        assert_eq!(d[0].2, b"T");
        assert_eq!(d[1].1.len() - d[1].2.len(), 6);

        // Equal & opposite indels (+3 ins at pos 10, -3 del at pos 35) -> same total length!
        // Must decompose into 2 indels, NOT a 25-bp fake MNV!
        let mut a2 = r.to_vec();
        a2.drain(35..38);
        a2.splice(10..10, *b"GGG");
        assert_eq!(r.len(), a2.len());
        let d2 = diff_haplotypes_minimal(r, &a2);
        assert_eq!(d2.len(), 2, "expected 2 indels for +3/-3 equal-length hap, got {d2:?}");
        assert!(d2[0].2.len() == d2[0].1.len() + 3);
        assert!(d2[1].1.len() == d2[1].2.len() + 3);
    }

    #[test]
    fn test_pair_hmm_prefers_true_indel_haplotype() {
        let ref_h = b"ACGTTGCAATCGATCGTAGCATCGATCGATCGATCGTAGCTAGCTAGCATCGATCGTACG";
        let mut alt_h = Vec::new();
        alt_h.extend_from_slice(&ref_h[..25]);
        alt_h.extend_from_slice(&ref_h[34..]);
        let qual = vec![35u8; alt_h.len()];
        let ll_ref = pair_hmm_log_lik(&alt_h, &qual, ref_h, 0);
        let ll_alt = pair_hmm_log_lik(&alt_h, &qual, &alt_h, 0);
        assert!(ll_alt > ll_ref + 5.0);
    }

    #[test]
    fn test_compact_read_meta_preserves_n_bases() {
        let mut buf = ActiveTileBuffer::default();
        let seq = b"ACGTNNGTCA";
        let qual = b"IIIIIIIIIJ";
        buf.push_read(7, 0, 100, seq, qual, 60, false, true, true, true, 0, 0);
        let (u_seq, u_qual) = buf.reads[0].unpack_seq_qual(&buf.arena);
        assert_eq!(u_seq, seq);
        assert_eq!(u_qual[4], 2);
        assert_eq!(u_qual[5], 2);
        assert!(u_qual[0] >= 30);
    }

    #[test]
    fn test_active_region_cold_tile_eviction_preserves_hot_tiles_deterministically() {
        let mut col = ActiveRegionCollector::default();
        let seq = vec![b'A'; 100];
        let qual = vec![b'I'; 100];
        let mk_aln = |tid: u32, indels: u16| ReadAlignment {
            target_id: tid,
            chrom_id: 0,
            local_start: 10,
            genomic_start: 1000,
            ref_len: 100,
            is_rc: false,
            score: 180,
            second_best_score: 0,
            decoy_best_score: 0,
            mapq: 60,
            mismatches: 0,
            indels,
            left_clip: 0,
            right_clip: 0,
            cigar: smallvec::smallvec![CigarOp::Match(50), CigarOp::Del(2), CigarOp::Match(50)],
        };

        // 1. Hot tile on target 0 (4 event reads + 2 supporting REF reads)
        for fid in 1..=4u32 {
            col.record_event_read(fid, 500, &mk_aln(0, 1), &seq, &qual, true, true, None);
        }
        col.record_supporting_ref_read(5, &mk_aln(0, 0), &seq, &qual, true, true);
        assert_eq!(col.tiles[&(0, 0)].event_reads, 4);
        assert_eq!(col.tiles[&(0, 0)].ref_reads_stored, 1);

        // 2. Cold singleton tiles on targets 1..=20 (1 event read each; REF reads must NOT buffer!)
        for tid in 1..=20u32 {
            col.record_event_read(100 + tid, 500, &mk_aln(tid, 1), &seq, &qual, true, true, None);
            col.record_supporting_ref_read(200 + tid, &mk_aln(tid, 0), &seq, &qual, true, true);
            assert_eq!(col.tiles[&(tid, 0)].ref_reads_stored, 0);
        }

        let bytes_before = col.total_arena_bytes;
        assert!(bytes_before > 0);
        // Trigger cold-tile eviction at a tight test ceiling
        col.maybe_evict_cold_tiles(bytes_before);

        // Cold singleton payloads must be evicted (counters kept), while hot tile 0 stays intact!
        assert!(col.total_arena_bytes < bytes_before);
        assert_eq!(col.tiles[&(0, 0)].reads.len(), 5);
        assert!(!col.tiles[&(0, 0)].arena.is_empty());
        for tid in 1..=20u32 {
            assert!(col.tiles[&(tid, 0)].reads.is_empty());
            assert_eq!(col.tiles[&(tid, 0)].event_reads, 1);
            assert!(!col.tiles[&(tid, 0)].cigar_hints.is_empty());
        }
    }

    #[test]
    fn test_active_region_prioritizes_core_splice_over_intronic_padding() {
        let mut col = ActiveRegionCollector {
            max_global_bytes: 2_000,
            ..Default::default()
        };
        let seq = vec![b'A'; 100];
        let qual = vec![b'I'; 100];
        let mk_aln = |tid: u32, mapq: u8| ReadAlignment {
            target_id: tid,
            chrom_id: 0,
            local_start: 10,
            genomic_start: 1000,
            ref_len: 100,
            is_rc: false,
            score: 180,
            second_best_score: 0,
            decoy_best_score: 0,
            mapq,
            mismatches: 0,
            indels: 1,
            left_clip: 0,
            right_clip: 0,
            cigar: smallvec::smallvec![CigarOp::Match(50), CigarOp::Del(2), CigarOp::Match(50)],
        };

        // Low-MAPQ (<12) paralog read must not trigger active-region buffering.
        col.record_event_read_prioritized(
            1,
            500,
            &mk_aln(99, 10),
            &seq,
            &qual,
            true,
            true,
            None,
            |_| true,
        );
        assert!(!col.tiles.contains_key(&(99, 0)));

        // Buffer 3 hot deep-intronic padding tiles (4 reads each, ~900 B) + 1 core tile (4 reads, ~300 B).
        for tid in 1..=3u32 {
            for r in 0..4u32 {
                col.record_event_read_prioritized(
                    10 + tid * 10 + r,
                    500,
                    &mk_aln(tid, 60),
                    &seq,
                    &qual,
                    true,
                    true,
                    None,
                    |_| false,
                );
            }
        }
        for r in 0..4u32 {
            col.record_event_read_prioritized(
                100 + r,
                500,
                &mk_aln(0, 60),
                &seq,
                &qual,
                true,
                true,
                None,
                |_| true,
            );
        }

        // Push total arena past 75% (1,500 B) with additional core tiles so proactive eviction fires.
        for tid in 10..=14u32 {
            for r in 0..4u32 {
                col.record_event_read_prioritized(
                    200 + tid * 10 + r,
                    500,
                    &mk_aln(tid, 60),
                    &seq,
                    &qual,
                    true,
                    true,
                    None,
                    |_| true,
                );
            }
        }

        assert!(col.intronic_deprioritized);
        assert_eq!(col.arena_dropped_reads, 0);
        // Core/splice tiles remain completely intact.
        assert_eq!(col.tiles[&(0, 0)].reads.len(), 4);
        assert!(col.tiles[&(0, 0)].is_core_or_splice);
        for tid in 10..=14u32 {
            assert_eq!(col.tiles[&(tid, 0)].reads.len(), 4);
        }
        // Deep-intronic padding tiles were deterministically evicted while keeping CIGAR hints!
        for tid in 1..=3u32 {
            assert!(col.tiles[&(tid, 0)].reads.is_empty());
            assert_eq!(col.tiles[&(tid, 0)].event_reads, 4);
            assert!(!col.tiles[&(tid, 0)].cigar_hints.is_empty());
        }
    }

    #[test]
    fn test_active_region_rate_based_eviction_and_low_bq_clip_filter() {
        let mut col = ActiveRegionCollector {
            max_global_bytes: 2_400,
            ..Default::default()
        };
        let seq = vec![b'A'; 100];
        let hi_qual = vec![b'I'; 100]; // Q40
        let mut lo_clip_qual = vec![b'I'; 100];
        for q in &mut lo_clip_qual[85..100] {
            *q = b'#'; // Q2 low-quality 3' tail
        }

        let clip_aln = ReadAlignment {
            target_id: 77,
            chrom_id: 0,
            local_start: 10,
            genomic_start: 1000,
            ref_len: 85,
            is_rc: false,
            score: 160,
            second_best_score: 0,
            decoy_best_score: 0,
            mapq: 60,
            mismatches: 0,
            indels: 0,
            left_clip: 0,
            right_clip: 15,
            cigar: smallvec::smallvec![CigarOp::Match(85), CigarOp::SoftClip(15)],
        };
        // Low-BQ 3' soft-clip must NOT trigger active-region buffering.
        col.record_event_read_prioritized(1, 500, &clip_aln, &seq, &lo_clip_qual, true, true, None, |_| true);
        assert!(!col.tiles.contains_key(&(77, 0)));

        // High-BQ 3' soft-clip (e.g. ITD / large del) MUST trigger active-region buffering.
        col.record_event_read_prioritized(2, 500, &clip_aln, &seq, &hi_qual, true, true, None, |_| true);
        assert_eq!(col.tiles[&(77, 0)].reads.len(), 1);

        let mk_indel = |tid: u32| ReadAlignment {
            target_id: tid,
            chrom_id: 0,
            local_start: 10,
            genomic_start: 1000,
            ref_len: 100,
            is_rc: false,
            score: 180,
            second_best_score: 0,
            decoy_best_score: 0,
            mapq: 60,
            mismatches: 0,
            indels: 1,
            left_clip: 0,
            right_clip: 0,
            cigar: smallvec::smallvec![CigarOp::Match(50), CigarOp::Del(2), CigarOp::Match(50)],
        };
        let mk_ref = |tid: u32| ReadAlignment {
            indels: 0,
            cigar: smallvec::smallvec![CigarOp::Match(100)],
            ..mk_indel(tid)
        };

        // Deep 175x noise tiles (targets 1..=5): 6 event reads out of 500 reads (1.2% rate).
        // Must NOT buffer 48 REF reads, and MUST be evicted under pressure!
        for tid in 1..=5u32 {
            for r in 0..6u32 {
                col.record_event_read_prioritized(
                    100 + tid * 10 + r,
                    500,
                    &mk_indel(tid),
                    &seq,
                    &hi_qual,
                    true,
                    true,
                    None,
                    |_| true,
                );
            }
            for r in 0..494u32 {
                col.record_supporting_ref_read(
                    10_000 + tid * 1000 + r,
                    &mk_ref(tid),
                    &seq,
                    &hi_qual,
                    true,
                    true,
                );
            }
        }
        // True 10% somatic indel tile (target 0): 10 event reads out of 100 reads (10% rate).
        for r in 0..10u32 {
            col.record_event_read_prioritized(
                500 + r,
                500,
                &mk_indel(0),
                &seq,
                &hi_qual,
                true,
                true,
                None,
                |_| true,
            );
        }
        for r in 0..90u32 {
            col.record_supporting_ref_read(
                20_000 + r,
                &mk_ref(0),
                &seq,
                &hi_qual,
                true,
                true,
            );
        }

        let total_now = col.total_arena_bytes;
        col.maybe_evict_cold_tiles(total_now);

        // True 10% somatic indel tile stays 100% intact; 1.2% noise tiles are deterministically evicted!
        assert_eq!(col.tiles[&(0, 0)].event_reads, 10);
        assert!(!col.tiles[&(0, 0)].reads.is_empty());
        for tid in 1..=5u32 {
            assert!(
                col.tiles[&(tid, 0)].reads.is_empty(),
                "1.2% deep-WES noise tile {tid} should be evicted"
            );
        }
    }

    #[test]
    fn test_active_region_ignores_terminal_tip_indels_within_8bp_of_read_end() {
        let mut col = ActiveRegionCollector::default();
        let seq = vec![b'A'; 150];
        let qual = vec![b'I'; 150];
        let mk = |tid: u32, cigar: smallvec::SmallVec<[CigarOp; 8]>| ReadAlignment {
            target_id: tid,
            chrom_id: 0,
            local_start: 20,
            genomic_start: 1000,
            ref_len: 149,
            is_rc: false,
            score: 260,
            second_best_score: 0,
            decoy_best_score: 0,
            mapq: 60,
            mismatches: 0,
            indels: 1,
            left_clip: 0,
            right_clip: 0,
            cigar,
        };

        // 5'-tip 1-bp deletion at q_off=3 (<4 bp from end) -> ignore!
        col.record_event_read_prioritized(
            1,
            500,
            &mk(10, smallvec::smallvec![CigarOp::Match(3), CigarOp::Del(1), CigarOp::Match(147)]),
            &seq,
            &qual,
            true,
            true,
            None,
            |_| true,
        );
        // 3'-tip 1-bp insertion at q_off=146 (3 bp from read end) -> ignore!
        col.record_event_read_prioritized(
            2,
            500,
            &mk(11, smallvec::smallvec![CigarOp::Match(146), CigarOp::Ins(1), CigarOp::Match(3)]),
            &seq,
            &qual,
            true,
            true,
            None,
            |_| true,
        );
        assert!(!col.tiles.contains_key(&(10, 0)));
        assert!(!col.tiles.contains_key(&(11, 0)));

        // Near-end 1-bp deletion at q_off=4 (<8 bp from aligned end, e.g. 3-5 bp inline duplex UMI) -> ignore!
        col.record_event_read_prioritized(
            30,
            500,
            &mk(14, smallvec::smallvec![CigarOp::Match(4), CigarOp::Del(1), CigarOp::Match(146)]),
            &seq,
            &qual,
            true,
            true,
            None,
            |_| true,
        );
        assert!(!col.tiles.contains_key(&(14, 0)));

        // Strictly interior 1-bp deletion at q_off=8 (>=8 bp from both aligned ends) -> MUST trigger!
        col.record_event_read_prioritized(
            32,
            500,
            &mk(16, smallvec::smallvec![CigarOp::Match(8), CigarOp::Del(1), CigarOp::Match(142)]),
            &seq,
            &qual,
            true,
            true,
            None,
            |_| true,
        );
        assert_eq!(col.tiles[&(16, 0)].event_reads, 1);

        // High-BQ 7-bp interior soft-clip (>=6 bp, mean_Q >= 18) -> MUST trigger!
        let mut clip7_aln = mk(15, smallvec::smallvec![CigarOp::SoftClip(7), CigarOp::Match(143)]);
        clip7_aln.indels = 0;
        clip7_aln.left_clip = 7;
        col.record_event_read_prioritized(31, 500, &clip7_aln, &seq, &qual, true, true, None, |_| true);
        assert_eq!(col.tiles[&(15, 0)].event_reads, 1);

        // Interior 1-bp deletion at q_off=70 (>=8 bp from both ends) -> MUST trigger!
        col.record_event_read_prioritized(
            3,
            500,
            &mk(12, smallvec::smallvec![CigarOp::Match(70), CigarOp::Del(1), CigarOp::Match(80)]),
            &seq,
            &qual,
            true,
            true,
            None,
            |_| true,
        );
        assert_eq!(col.tiles[&(12, 0)].event_reads, 1);
        assert_eq!(col.tiles[&(12, 0)].reads.len(), 1);

        // SoftClip(10) + Match(2) + Del(1) + Match(137): aligned offset is only 2 (<8),
        // even though raw q_off is 12 -> must NOT bypass the aligned-end tip-indel guard!
        let mut sc_aln = mk(
            13,
            smallvec::smallvec![
                CigarOp::SoftClip(10),
                CigarOp::Match(2),
                CigarOp::Del(1),
                CigarOp::Match(137)
            ],
        );
        sc_aln.left_clip = 10;
        // Use low-BQ clip tail so only the tip-indel guard is under test (not interior_left_clip).
        let mut sc_qual = qual.clone();
        for q in &mut sc_qual[..10] {
            *q = b'#';
        }
        col.record_event_read_prioritized(4, 500, &sc_aln, &seq, &sc_qual, true, true, None, |_| true);
        assert!(!col.tiles.contains_key(&(13, 0)));

        // Forced tile in record_supporting_ref_read must track arena_dropped_reads when saturated
        // and enforce the unified MAX_FORCED_READS_PER_TILE total read cap.
        let mut fcol = ActiveRegionCollector {
            max_global_bytes: 200,
            ..Default::default()
        };
        fcol.forced_tiles.insert((20, 0));
        let ref_aln = ReadAlignment {
            target_id: 20,
            chrom_id: 0,
            local_start: 10,
            genomic_start: 1000,
            ref_len: 100,
            is_rc: false,
            score: 200,
            second_best_score: 0,
            decoy_best_score: 0,
            mapq: 60,
            mismatches: 0,
            indels: 0,
            left_clip: 0,
            right_clip: 0,
            cigar: smallvec::smallvec![CigarOp::Match(100)],
        };
        let short_seq = vec![b'A'; 100];
        let short_qual = vec![b'I'; 100];
        for fid in 1..=10u32 {
            fcol.record_supporting_ref_read(fid, &ref_aln, &short_seq, &short_qual, true, true);
        }
        assert!(
            fcol.arena_dropped_reads > 0,
            "forced-tile supporting REF reads dropped at full arena must increment arena_dropped_reads"
        );
    }

    #[test]
    fn test_active_region_zero_eviction_and_deterministic_reservoir_sampling() {
        let mut col1 = ActiveRegionCollector::default();
        let mut col2 = ActiveRegionCollector::default();
        let seq = vec![b'A'; 150];
        let qual = vec![b'I'; 150];
        let ev_aln = ReadAlignment {
            target_id: 7,
            chrom_id: 0,
            local_start: 20,
            genomic_start: 1020,
            ref_len: 148,
            is_rc: false,
            score: 260,
            second_best_score: 0,
            decoy_best_score: 0,
            mapq: 60,
            mismatches: 0,
            indels: 1,
            left_clip: 0,
            right_clip: 0,
            cigar: smallvec::smallvec![CigarOp::Match(70), CigarOp::Del(2), CigarOp::Match(80)],
        };
        let ref_aln = ReadAlignment {
            indels: 0,
            ref_len: 150,
            cigar: smallvec::smallvec![CigarOp::Match(150)],
            ..ev_aln.clone()
        };

        // Feed 500 event reads + 300 supporting REF reads into one saturated high-depth tile
        for fid in 1..=500u32 {
            col1.record_event_read_prioritized(fid, 500, &ev_aln, &seq, &qual, true, true, None, |_| true);
            col2.record_event_read_prioritized(fid, 500, &ev_aln, &seq, &qual, true, true, None, |_| true);
        }
        for fid in 501..=800u32 {
            col1.record_supporting_ref_read(fid, &ref_aln, &seq, &qual, true, true);
            col2.record_supporting_ref_read(fid, &ref_aln, &seq, &qual, true, true);
        }

        assert_eq!(col1.arena_evicted_tiles, 0, "default 1 GiB arena must not evict tiles");
        assert_eq!(col1.arena_dropped_reads, 0, "default 1 GiB arena must not drop reads");

        let buf1 = &col1.tiles[&(7, 0)];
        let buf2 = &col2.tiles[&(7, 0)];
        let ev_stored = buf1.reads.iter().filter(|m| m.is_event()).count();
        let ref_stored = buf1.reads.iter().filter(|m| !m.is_event()).count();
        assert_eq!(ev_stored, MAX_EVENT_READS_PER_TILE);
        assert_eq!(ref_stored, MAX_REF_READS_PER_TILE);
        assert_eq!(buf1.event_reads, 500);
        assert_eq!(buf1.total_tile_reads, 800);

        // Late reads MUST be represented in the reservoir (not blindly dropped after cap!)
        let late_ev = buf1.reads.iter().filter(|m| m.is_event() && m.frag_id > 300).count();
        let late_ref = buf1.reads.iter().filter(|m| !m.is_event() && m.frag_id > 650).count();
        assert!(late_ev > 20, "expected late event reads sampled into reservoir, got {late_ev}");
        assert!(late_ref > 15, "expected late REF reads sampled into reservoir, got {late_ref}");

        // Reservoir sampling must be 100% deterministic across runs
        let fids1: Vec<u32> = buf1.reads.iter().map(|m| m.frag_id).collect();
        let fids2: Vec<u32> = buf2.reads.iter().map(|m| m.frag_id).collect();
        assert_eq!(fids1, fids2, "reservoir sampling must be bit-deterministic");
    }

    #[test]
    fn test_large_del_clip_span_recovery_and_gc_exon_clip_preservation() {
        // 1. GC-rich coding exon clip (75% C over 12 bp) must NOT be discarded as NovaSeq poly-C,
        //    whereas true >=85% poly-G/poly-C dark-cycle tails still trigger rejection.
        assert!(!is_adapter_or_polyg_clip(b"GCCCCAGCCCGC"));
        assert!(is_adapter_or_polyg_clip(b"GGGGGGGGGGGG"));
        assert!(is_adapter_or_polyg_clip(b"CCCCCCCCCCGC"));

        // 2. Build a 400 bp non-repetitive reference and a 36 bp deletion haplotype at offset 180..216.
        let mut ref_hap = Vec::with_capacity(400);
        let mut state: u64 = 0x517C_C1B7_2722_0A95;
        for _ in 0..400 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ref_hap.push(b"ACGT"[((state >> 60) & 3) as usize]);
        }
        let del_s = 180usize;
        let del_e = 216usize; // 36 bp deletion (> KS_BAND=24)
        let mut del_hap = Vec::with_capacity(ref_hap.len() - 36);
        del_hap.extend_from_slice(&ref_hap[..del_s]);
        del_hap.extend_from_slice(&ref_hap[del_e..]);

        // Soft-clipped ALT reads crossing the 36 bp deletion with only 22 bp clipped (< 36 bp del_len!):
        // previously dropped by `frag_span_e + 2 < edit_end`!
        let mut unpacked: Vec<(Vec<u8>, Vec<u8>, CompactReadMeta)> = Vec::new();
        for fid in 1..=5u32 {
            // Left-anchored read: 100 bp left of del_s + 22 bp right-clip from del_e..del_e+22
            let mut rseq = Vec::with_capacity(122);
            rseq.extend_from_slice(&ref_hap[del_s - 100..del_s]);
            rseq.extend_from_slice(&ref_hap[del_e..del_e + 22]);
            let qual = vec![35u8; rseq.len()];
            unpacked.push((
                rseq,
                qual,
                CompactReadMeta {
                    local_start: (del_s - 100) as u32,
                    arena_off: 0,
                    frag_id: fid,
                    seq_len: 122,
                    left_clip: 0,
                    right_clip: 22,
                    tile_idx: 0,
                    mapq: 40,
                    flags: 0b1100 | ((fid & 1) as u8),
                },
            ));
        }
        // Unclipped REF reads spanning the deletion + far-away non-overlapping reads (exercise O(1) span skip!)
        for fid in 10..=20u32 {
            let rseq = ref_hap[del_s - 50..del_e + 50].to_vec();
            let qual = vec![35u8; rseq.len()];
            unpacked.push((
                rseq,
                qual,
                CompactReadMeta {
                    local_start: (del_s - 50) as u32,
                    arena_off: 0,
                    frag_id: fid,
                    seq_len: 136,
                    left_clip: 0,
                    right_clip: 0,
                    tile_idx: 0,
                    mapq: 60,
                    flags: 0b0100,
                },
            ));
        }
        for fid in 30..=34u32 {
            let rseq = ref_hap[0..100].to_vec();
            let qual = vec![35u8; rseq.len()];
            unpacked.push((
                rseq,
                qual,
                CompactReadMeta {
                    local_start: 0,
                    arena_off: 0,
                    frag_id: fid,
                    seq_len: 100,
                    left_clip: 0,
                    right_clip: 0,
                    tile_idx: 0,
                    mapq: 60,
                    flags: 0b0100,
                },
            ));
        }

        let target = crate::index::TargetRecord {
            gene_name: crate::index::StrRef { offset: 0, len: 0 },
            seq_offset: 0,
            depth_offset: 0,
            chrom_id: 0,
            padded_start: 1000,
            padded_end: 1399,
            core_start: 1000,
            core_end: 1399,
            seq_len: 400,
            core_bp: 400,
            gc_x1000: 500,
            flags: 0,
        };
        let scales = FxHashMap::default();
        let mut scratch = PairHmmScratch::new();
        let (vars, _) = score_candidate_haps_window(
            &target,
            0,
            0,
            400,
            &ref_hap,
            &[del_hap],
            &scales,
            &unpacked,
            2,
            false,
            None,
            &mut scratch,
        );
        let del_v = vars
            .iter()
            .find(|v| v.ref_allele.len() == 37 && v.alt_allele.len() == 1)
            .expect("36 bp deletion must be recovered from 22 bp soft-clipped reads");
        assert_eq!(del_v.alt_count, 5, "all 5 soft-clipped spanning reads must be counted");
        assert!(del_v.ref_count_local >= 10, "spanning REF reads must be counted, got {}", del_v.ref_count_local);
    }

    #[test]
    fn test_no_ref_scale_or_post_eviction_alt_inflation_and_probe_min_alt() {
        // 1. Build a 400 bp non-repetitive reference and a 2 bp deletion haplotype at offset 180..182.
        let mut ref_hap = Vec::with_capacity(400);
        let mut state: u64 = 0x1234_5678_9ABC_DEF1;
        for _ in 0..400 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ref_hap.push(b"ACGT"[((state >> 60) & 3) as usize]);
        }
        let mut del_hap = Vec::with_capacity(398);
        del_hap.extend_from_slice(&ref_hap[..180]);
        del_hap.extend_from_slice(&ref_hap[182..]);

        // 4 non-event (`is_event == false`) reads carrying the 2 bp deletion on a deep tile with
        // `ref_scale = 4.0`, plus 20 REF reads. Previously `ref_scale = 4.0` multiplied 4 raw reads
        // into `alt_count = 16` (`TLOD ~ 28`), causing massive somatic indel FPs on 175x WES!
        let mut unpacked: Vec<(Vec<u8>, Vec<u8>, CompactReadMeta)> = Vec::new();
        for i in 0..4u32 {
            let seq = del_hap[110..260].to_vec();
            let qual = vec![35u8; seq.len()];
            unpacked.push((
                seq,
                qual,
                CompactReadMeta {
                    local_start: 110,
                    arena_off: 0,
                    frag_id: 100 + i,
                    seq_len: 150,
                    left_clip: 0,
                    right_clip: 0,
                    tile_idx: 0,
                    mapq: 60,
                    flags: 0b0100 | (((i & 1) as u8) << 1), // paired, NOT event
                },
            ));
        }
        for i in 0..20u32 {
            let seq = ref_hap[110..260].to_vec();
            let qual = vec![35u8; seq.len()];
            unpacked.push((
                seq,
                qual,
                CompactReadMeta {
                    local_start: 110,
                    arena_off: 0,
                    frag_id: 200 + i,
                    seq_len: 150,
                    left_clip: 0,
                    right_clip: 0,
                    tile_idx: 0,
                    mapq: 60,
                    flags: 0b0100,
                },
            ));
        }

        let target = crate::index::TargetRecord {
            gene_name: crate::index::StrRef { offset: 0, len: 0 },
            seq_offset: 0,
            depth_offset: 0,
            chrom_id: 0,
            padded_start: 1000,
            padded_end: 1399,
            core_start: 1000,
            core_end: 1399,
            seq_len: 400,
            core_bp: 400,
            gc_x1000: 500,
            flags: 0,
        };
        let mut scales = FxHashMap::default();
        scales.insert(0u16, (3.0f64, 4.0f64));
        let mut scratch = PairHmmScratch::new();

        // 4 non-event alt reads must stay exact (4, NOT 16) while REF count still reflects ref_scale.
        let (vars4, probes4) = score_candidate_haps_window(
            &target,
            0,
            0,
            400,
            &ref_hap,
            &[del_hap.clone()],
            &scales,
            &unpacked,
            2,
            true,
            None,
            &mut scratch,
        );
        let del4 = vars4
            .iter()
            .find(|v| v.ref_allele.len() == 3 && v.alt_allele.len() == 1)
            .expect("2 bp deletion must be emitted");
        assert_eq!(del4.alt_count, 4, "4 non-event reads must NOT inflate via ref_scale");
        assert_eq!(del4.alt_f1r2 + del4.alt_f2r1, 4);
        assert!(del4.ref_count_local >= 60, "REF reads should retain ref_scale");
        assert_eq!(probes4.len(), 1, "alt_cnt_raw >= 3 must emit matched-normal probe");

        // 2-read noise must NOT emit a TumorHaplotypeProbe into Matched Normal's forced_tiles.
        let unpacked2: Vec<_> = unpacked.iter().skip(2).cloned().collect();
        let (_, probes2) = score_candidate_haps_window(
            &target,
            0,
            0,
            400,
            &ref_hap,
            &[del_hap],
            &scales,
            &unpacked2,
            2,
            true,
            None,
            &mut scratch,
        );
        assert!(probes2.is_empty(), "2-read noise must not emit forced normal probes");

        // Eviction must mark `was_evicted = true` so post-eviction tiles never upscale.
        let mut col = ActiveRegionCollector::default();
        let mut seq = vec![b'A'; 150];
        let qual = vec![b'I'; 150];
        seq[75] = b'C';
        let aln = ReadAlignment {
            target_id: 0,
            chrom_id: 0,
            local_start: 10,
            genomic_start: 1010,
            ref_len: 150,
            is_rc: false,
            mapq: 60,
            score: 140,
            second_best_score: 0,
            decoy_best_score: 0,
            mismatches: 1,
            indels: 1,
            left_clip: 0,
            right_clip: 0,
            cigar: smallvec::smallvec![CigarOp::Match(75), CigarOp::Del(1), CigarOp::Match(75)],
        };
        col.record_event_read_prioritized(1, 500, &aln, &seq, &qual, true, true, None, |_| false);
        assert!(!col.tiles[&(0, 0)].was_evicted);
        col.evict_matching(|b| !b.is_core_or_splice);
        assert!(col.tiles[&(0, 0)].was_evicted, "evict_matching must set was_evicted=true");
        assert!(col.tiles[&(0, 0)].reads.is_empty());
    }
}
