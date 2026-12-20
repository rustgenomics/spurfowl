//! Binary `.sidx` v3 container format: 64-byte-aligned sections, `bytemuck::Pod`
//! zero-copy structs, header + per-section CRC32 & alignment/bounds verification,
//! exact 1-bit `TargetCoreBitmap` + `CoreIntervals`, cache-compact SoA minimizer
//! bucket tables (`u32` offsets + `u32` keys + 8-byte inline/multi `MinSlot`),
//! and zero-copy [`ReadOnlyMmap`] reader/writer.

use crate::error::{Result, SpurfowlError};
use crate::seq::{canonical_chrom, get_2bit_ascii, unpack_2bit, unpack_2bit_into};
use bytemuck::{Pod, Zeroable};
use genomics_core::container::ReadOnlyMmap;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufWriter, Seek, Write};
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering};

pub const SIDX_MAGIC: [u8; 8] = *b"SPURFW01";
pub const SIDX_VERSION: u32 = 3;
pub const SECTION_ALIGN: u64 = 64;

pub const FLAG_HAS_DECOYS: u32 = 1 << 0;
pub const FLAG_HAS_SECTION_CRC32: u32 = 1 << 1;
pub const FLAG_HAS_MSI_LOCI: u32 = 1 << 2;
pub const FLAG_HAS_DECOY_BITMAP: u32 = 1 << 3;
pub const FLAG_HAS_AMBIG_RUNS: u32 = 1 << 4;

/// Resolution of the optional per-tile `TargetDecoyBitmap` (256 bp per bit -> ~54 KB for 111 Mb WES).
pub const DECOY_TILE_BP: usize = 256;

/// Bit 63 of `MinSlot`: `0` = single inline `PackedSeedHit`, `1` = multi-hit range in `Postings`.
pub const SLOT_MULTI_BIT: u64 = 1u64 << 63;
/// Bit 62 of `MinSlot`: `1` = at least one competitive decoy shares this minimizer.
pub const SLOT_HAS_DECOY_BIT: u64 = 1u64 << 62;

#[repr(u32)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum SectionTag {
    StringPool = 1,
    Chroms = 2,
    Targets = 3,
    TargetCoreBitmap = 4,
    CoreIntervals = 5,
    TargetSeq2Bit = 6,
    TargetMinBucketOffsets = 7,
    TargetMinKeys = 8,
    TargetMinPostings = 9,
    Decoys = 10,
    DecoySeq2Bit = 11,
    DecoyMinBucketOffsets = 12,
    DecoyMinKeys = 13,
    DecoyMinPostings = 14,
    MsiLoci = 15,
    TargetDecoyBitmap = 16,
    TargetAmbigRuns = 17,
    TargetMinSlots = 18,
    DecoyMinSlots = 19,
}

impl SectionTag {
    pub const COUNT: usize = 19;

    pub fn from_u32(v: u32) -> Option<Self> {
        match v {
            1 => Some(Self::StringPool),
            2 => Some(Self::Chroms),
            3 => Some(Self::Targets),
            4 => Some(Self::TargetCoreBitmap),
            5 => Some(Self::CoreIntervals),
            6 => Some(Self::TargetSeq2Bit),
            7 => Some(Self::TargetMinBucketOffsets),
            8 => Some(Self::TargetMinKeys),
            9 => Some(Self::TargetMinPostings),
            10 => Some(Self::Decoys),
            11 => Some(Self::DecoySeq2Bit),
            12 => Some(Self::DecoyMinBucketOffsets),
            13 => Some(Self::DecoyMinKeys),
            14 => Some(Self::DecoyMinPostings),
            15 => Some(Self::MsiLoci),
            16 => Some(Self::TargetDecoyBitmap),
            17 => Some(Self::TargetAmbigRuns),
            18 => Some(Self::TargetMinSlots),
            19 => Some(Self::DecoyMinSlots),
            _ => None,
        }
    }
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct IndexHeader {
    pub magic: [u8; 8],
    pub format_version: u32,
    pub flags: u32,
    pub minimizer_k: u16,
    pub minimizer_w: u16,
    pub hash_bits: u16,
    pub target_bucket_bits: u16,
    pub decoy_bucket_bits: u16,
    pub target_pad_bp: u16,
    pub max_target_occ: u16,
    pub max_decoy_occ: u16,
    pub section_count: u32,
    pub num_chroms: u32,
    pub num_targets: u32,
    pub num_core_intervals: u32,
    pub num_decoys: u32,
    pub num_msi_loci: u32,
    pub total_padded_bp: u64,
    pub total_core_bp: u64,
    pub total_decoy_bp: u64,
    pub num_target_keys: u64,
    pub num_target_postings: u64,
    pub num_decoy_keys: u64,
    pub num_decoy_postings: u64,
    pub header_crc32: u32,
    pub _reserved: [u32; 5],
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct SectionEntry {
    pub tag: u32,
    pub crc32: u32,
    pub byte_offset: u64,
    pub byte_len: u64,
    pub elem_count: u64,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Pod, Zeroable)]
pub struct StrRef {
    pub offset: u32,
    pub len: u32,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct ChromRecord {
    pub name: StrRef,
    pub length: u32,
    pub first_target: u32,
    pub num_targets: u32,
    pub _pad: u32,
}

/// One merged padded DNA capture target interval (1-based inclusive genomic coordinates).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct TargetRecord {
    pub gene_name: StrRef,
    /// Base offset inside `TargetSeq2Bit` (2-bit packed).
    pub seq_offset: u64,
    /// Base offset inside dense target-only arrays (`target_depth` and `TargetCoreBitmap`).
    pub depth_offset: u64,
    pub chrom_id: u32,
    /// 1-based inclusive padded start coordinate.
    pub padded_start: u32,
    /// 1-based inclusive padded end coordinate.
    pub padded_end: u32,
    /// 1-based inclusive start of first core interval inside this merged target.
    pub core_start: u32,
    /// 1-based inclusive end of last core interval inside this merged target.
    pub core_end: u32,
    /// Padded length in bp (`padded_end - padded_start + 1`).
    pub seq_len: u32,
    /// Exact number of unpadded capture-BED core bases inside this merged target.
    pub core_bp: u32,
    /// Target GC fraction scaled by 1000 (`0..=1000`).
    pub gc_x1000: u16,
    /// Target flags.
    pub flags: u16,
}

impl TargetRecord {
    pub const FLAG_HAS_AMBIG: u16 = 1 << 0;
    pub const FLAG_HAS_DECOY: u16 = 1 << 1;

    #[inline]
    pub const fn gc_frac(&self) -> f64 {
        (self.gc_x1000 as f64) * 0.001
    }

    #[inline]
    pub const fn genomic_to_local(&self, pos: u32) -> Option<u32> {
        if pos >= self.padded_start && pos <= self.padded_end {
            Some(pos - self.padded_start)
        } else {
            None
        }
    }

    #[inline]
    pub const fn local_to_genomic(&self, local: u32) -> u32 {
        self.padded_start + local
    }
}

/// One unpadded core capture interval belonging to a merged padded `TargetRecord`.
/// Preserves every individual gene symbol and exact core bounds even when neighboring exons
/// or adjacent genes merge under `±target_pad_bp` padding.
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct CoreIntervalRecord {
    pub gene_name: StrRef,
    pub target_id: u32,
    pub chrom_id: u32,
    /// 1-based inclusive core start coordinate.
    pub start_1based: u32,
    /// 1-based inclusive core end coordinate.
    pub end_1based: u32,
}

/// One non-target competitive genomic decoy window extracted from the reference genome.
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct DecoyRecord {
    pub seq_offset: u64,
    pub chrom_id: u32,
    pub genomic_start: u32,
    pub len: u32,
    pub _pad: u32,
}

/// Compact 64-bit packed minimizer posting (fits cleanly inside bits `[0..62)` for inline slots):
/// - bits `[0..24)`: `contig_id` (`target_id` or `decoy_id`, up to 16.7M contigs)
/// - bits `[24..54)`: `local_offset` (30 bits, up to 1.07 Gb per contig)
/// - bit `54`: `is_rc`
/// - bit `55`: `is_decoy`
#[repr(transparent)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Pod, Zeroable)]
pub struct PackedSeedHit(pub u64);

impl PackedSeedHit {
    pub const PAYLOAD_MASK: u64 = (1u64 << 56) - 1;

    #[inline]
    pub const fn pack(contig_id: u32, local_offset: u32, is_rc: bool, is_decoy: bool) -> Self {
        let v = ((contig_id as u64) & 0x00FF_FFFF)
            | (((local_offset as u64) & 0x3FFF_FFFF) << 24)
            | ((is_rc as u64) << 54)
            | ((is_decoy as u64) << 55);
        Self(v)
    }

    #[inline]
    pub const fn contig_id(self) -> u32 {
        (self.0 & 0x00FF_FFFF) as u32
    }

    #[inline]
    pub const fn local_offset(self) -> u32 {
        ((self.0 >> 24) & 0x3FFF_FFFF) as u32
    }

    #[inline]
    pub const fn is_rc(self) -> bool {
        ((self.0 >> 54) & 1) != 0
    }

    #[inline]
    pub const fn is_decoy(self) -> bool {
        ((self.0 >> 55) & 1) != 0
    }
}

/// Compact 8-byte SoA value slot in the zero-copy minimizer hash table (paired 1:1 with
/// `u32` `key_lo` in `TargetMinKeys`/`DecoyMinKeys`, eliminating 4-byte padding and keeping
/// key probes strictly inside dense 4-byte-per-key cache lines).
///
/// Encoding:
/// - `bit 63 == 0` (**inline single hit**, zero `Postings` read!):
///   `bits [0..56)` = `PackedSeedHit`, `bit 62` = `SLOT_HAS_DECOY_BIT`.
/// - `bit 63 == 1` (**multi-hit range**):
///   `bits [0..32)` = `posting_offset: u32`, `bits [32..48)` = `posting_len: u16`,
///   `bit 62` = `SLOT_HAS_DECOY_BIT`.
#[repr(transparent)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Pod, Zeroable)]
pub struct MinSlot(pub u64);

impl MinSlot {
    #[inline]
    pub const fn inline(hit: PackedSeedHit, has_decoy: bool) -> Self {
        let slot = (hit.0 & PackedSeedHit::PAYLOAD_MASK)
            | if has_decoy { SLOT_HAS_DECOY_BIT } else { 0 };
        Self(slot)
    }

    #[inline]
    pub const fn multi(offset: u32, len: u16, has_decoy: bool) -> Self {
        let slot = SLOT_MULTI_BIT
            | (offset as u64)
            | ((len as u64) << 32)
            | if has_decoy { SLOT_HAS_DECOY_BIT } else { 0 };
        Self(slot)
    }

    #[inline]
    pub fn set_has_decoy(&mut self) {
        self.0 |= SLOT_HAS_DECOY_BIT;
    }

    #[inline]
    pub const fn is_multi(self) -> bool {
        (self.0 & SLOT_MULTI_BIT) != 0
    }

    #[inline]
    pub const fn has_decoy(self) -> bool {
        (self.0 & SLOT_HAS_DECOY_BIT) != 0
    }

    #[inline]
    pub const fn inline_hit(self) -> PackedSeedHit {
        PackedSeedHit(self.0 & PackedSeedHit::PAYLOAD_MASK)
    }

    #[inline]
    pub const fn multi_range(self) -> (usize, usize) {
        let off = (self.0 & 0xFFFF_FFFF) as usize;
        let len = ((self.0 >> 32) & 0xFFFF) as usize;
        (off, off + len)
    }
}

/// Zero-allocation result of probing a target or decoy minimizer table.
#[derive(Copy, Clone, Debug)]
pub enum MinimizerLookup<'a> {
    Inline { hit: PackedSeedHit, has_decoy: bool },
    Multi { postings: &'a [PackedSeedHit], has_decoy: bool },
}

impl<'a> MinimizerLookup<'a> {
    #[inline]
    pub const fn has_decoy(&self) -> bool {
        match *self {
            Self::Inline { has_decoy, .. } | Self::Multi { has_decoy, .. } => has_decoy,
        }
    }
}

/// Informative microsatellite locus inside a target interval for single-pass MSI profiling.
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct MsiLocusRecord {
    pub target_id: u32,
    pub chrom_id: u32,
    pub genomic_start: u32,
    pub local_start: u32,
    pub repeat_bp: u16,
    pub motif_len: u8,
    pub ref_copies: u8,
    pub motif: [u8; 3],
    pub _pad: u8,
}

/// Sparse contiguous run of ambiguous (`N`/IUPAC non-ACGT) reference bases inside a target,
/// sorted by `(target_id, local_start)`. Zero overhead for targets with `FLAG_HAS_AMBIG == 0`.
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct AmbigRunRecord {
    pub target_id: u32,
    pub local_start: u32,
    pub len: u32,
    pub _pad: u32,
}

/// Owned buffers assembled during `spurfowl index` before writing to `.sidx`.
pub struct IndexBuffers {
    pub header: IndexHeader,
    pub string_pool: Vec<u8>,
    pub chroms: Vec<ChromRecord>,
    pub targets: Vec<TargetRecord>,
    pub target_core_bitmap: Vec<u8>,
    pub core_intervals: Vec<CoreIntervalRecord>,
    pub target_seq_2bit: Vec<u8>,
    pub target_min_bucket_offsets: Vec<u32>,
    pub target_min_keys: Vec<u32>,
    pub target_min_slots: Vec<MinSlot>,
    pub target_min_postings: Vec<PackedSeedHit>,
    pub decoys: Vec<DecoyRecord>,
    pub decoy_seq_2bit: Vec<u8>,
    pub decoy_min_bucket_offsets: Vec<u32>,
    pub decoy_min_keys: Vec<u32>,
    pub decoy_min_slots: Vec<MinSlot>,
    pub decoy_min_postings: Vec<PackedSeedHit>,
    pub msi_loci: Vec<MsiLocusRecord>,
    pub target_decoy_bitmap: Vec<u8>,
    pub target_ambig_runs: Vec<AmbigRunRecord>,
}

pub fn compute_header_crc32(hdr: &IndexHeader) -> u32 {
    let mut copy = *hdr;
    copy.header_crc32 = 0;
    crc32fast::hash(bytemuck::bytes_of(&copy))
}

fn align_up(v: u64, align: u64) -> u64 {
    (v + (align - 1)) & !(align - 1)
}

pub fn write_sidx(path: &Path, buffers: &mut IndexBuffers) -> Result<()> {
    let file = File::create(path).map_err(|e| SpurfowlError::io_path(path, e))?;
    let mut w = BufWriter::with_capacity(256 * 1024, file);

    let sections_data: [(SectionTag, &[u8], u64); SectionTag::COUNT] = [
        (SectionTag::StringPool, &buffers.string_pool, buffers.string_pool.len() as u64),
        (SectionTag::Chroms, bytemuck::cast_slice(&buffers.chroms), buffers.chroms.len() as u64),
        (SectionTag::Targets, bytemuck::cast_slice(&buffers.targets), buffers.targets.len() as u64),
        (SectionTag::TargetCoreBitmap, &buffers.target_core_bitmap, buffers.target_core_bitmap.len() as u64),
        (SectionTag::CoreIntervals, bytemuck::cast_slice(&buffers.core_intervals), buffers.core_intervals.len() as u64),
        (SectionTag::TargetSeq2Bit, &buffers.target_seq_2bit, buffers.target_seq_2bit.len() as u64),
        (SectionTag::TargetMinBucketOffsets, bytemuck::cast_slice(&buffers.target_min_bucket_offsets), buffers.target_min_bucket_offsets.len() as u64),
        (SectionTag::TargetMinKeys, bytemuck::cast_slice(&buffers.target_min_keys), buffers.target_min_keys.len() as u64),
        (SectionTag::TargetMinPostings, bytemuck::cast_slice(&buffers.target_min_postings), buffers.target_min_postings.len() as u64),
        (SectionTag::Decoys, bytemuck::cast_slice(&buffers.decoys), buffers.decoys.len() as u64),
        (SectionTag::DecoySeq2Bit, &buffers.decoy_seq_2bit, buffers.decoy_seq_2bit.len() as u64),
        (SectionTag::DecoyMinBucketOffsets, bytemuck::cast_slice(&buffers.decoy_min_bucket_offsets), buffers.decoy_min_bucket_offsets.len() as u64),
        (SectionTag::DecoyMinKeys, bytemuck::cast_slice(&buffers.decoy_min_keys), buffers.decoy_min_keys.len() as u64),
        (SectionTag::DecoyMinPostings, bytemuck::cast_slice(&buffers.decoy_min_postings), buffers.decoy_min_postings.len() as u64),
        (SectionTag::MsiLoci, bytemuck::cast_slice(&buffers.msi_loci), buffers.msi_loci.len() as u64),
        (SectionTag::TargetDecoyBitmap, &buffers.target_decoy_bitmap, buffers.target_decoy_bitmap.len() as u64),
        (SectionTag::TargetAmbigRuns, bytemuck::cast_slice(&buffers.target_ambig_runs), buffers.target_ambig_runs.len() as u64),
        (SectionTag::TargetMinSlots, bytemuck::cast_slice(&buffers.target_min_slots), buffers.target_min_slots.len() as u64),
        (SectionTag::DecoyMinSlots, bytemuck::cast_slice(&buffers.decoy_min_slots), buffers.decoy_min_slots.len() as u64),
    ];

    buffers.header.magic = SIDX_MAGIC;
    buffers.header.format_version = SIDX_VERSION;
    buffers.header.flags |= FLAG_HAS_SECTION_CRC32 | FLAG_HAS_AMBIG_RUNS;
    if !buffers.decoys.is_empty() {
        buffers.header.flags |= FLAG_HAS_DECOYS;
    }
    if !buffers.msi_loci.is_empty() {
        buffers.header.flags |= FLAG_HAS_MSI_LOCI;
    }
    if !buffers.target_decoy_bitmap.is_empty() {
        buffers.header.flags |= FLAG_HAS_DECOY_BITMAP;
    }
    buffers.header.section_count = SectionTag::COUNT as u32;
    buffers.header.header_crc32 = compute_header_crc32(&buffers.header);

    let header_bytes = bytemuck::bytes_of(&buffers.header);
    let table_bytes_len = (SectionTag::COUNT * std::mem::size_of::<SectionEntry>()) as u64;
    let mut cur_off = align_up(header_bytes.len() as u64 + table_bytes_len, SECTION_ALIGN);

    let mut entries = Vec::with_capacity(SectionTag::COUNT);
    for &(tag, bytes, elem_count) in &sections_data {
        entries.push(SectionEntry {
            tag: tag as u32,
            crc32: crc32fast::hash(bytes),
            byte_offset: cur_off,
            byte_len: bytes.len() as u64,
            elem_count,
        });
        cur_off = align_up(cur_off + bytes.len() as u64, SECTION_ALIGN);
    }

    w.write_all(header_bytes)?;
    w.write_all(bytemuck::cast_slice(&entries))?;

    let zeros = [0u8; 64];
    for (i, &(_, bytes, _)) in sections_data.iter().enumerate() {
        let pos = w.stream_position()?;
        let target_off = entries[i].byte_offset;
        if target_off > pos {
            w.write_all(&zeros[..(target_off - pos) as usize])?;
        }
        w.write_all(bytes)?;
    }

    w.flush()?;
    Ok(())
}

/// 1-word (64-bit) 3-probe L2/SLC-resident blocked Bloom filter built once on `MmapIndex::open`
/// for large WES indexes (`>= 65,536` keys; zero RAM/time on small panels). Rejects ~93% of absent
/// off-target minimizers in 1 cache-line load before touching the ~400 MiB bucket arrays.
pub(crate) struct BlockedBloom {
    words: Vec<AtomicU64>,
    mask: usize,
}

impl BlockedBloom {
    fn empty() -> Self {
        Self {
            words: Vec::new(),
            mask: 0,
        }
    }

    fn build(
        bucket_bits: u16,
        offsets: &[u32],
        keys: &[u32],
        max_bytes: usize,
    ) -> Self {
        if keys.len() < 65_536 || offsets.len() < 2 {
            return Self::empty();
        }
        let max_words = (max_bytes / 8).max(1 << 14);
        let num_words = (keys.len() / 10)
            .next_power_of_two()
            .clamp(1 << 14, max_words);
        let mask = num_words - 1;
        let words: Vec<AtomicU64> = (0..num_words).map(|_| AtomicU64::new(0)).collect();
        let n_buckets = offsets.len() - 1;
        let bits_u32 = bucket_bits as u32;
        (0..n_buckets).into_par_iter().for_each(|b_idx| {
            let s = offsets[b_idx] as usize;
            let e = offsets[b_idx + 1] as usize;
            let b_lo = b_idx as u64;
            for &key_lo in &keys[s..e] {
                let hash = ((key_lo as u64) << bits_u32) | b_lo;
                let h = hash.wrapping_mul(0x9E37_79B9_7F4A_7C15);
                let wi = ((h >> 32) as usize) & mask;
                let bm = (1u64 << ((h as u32) & 63))
                    | (1u64 << (((h >> 6) as u32) & 63))
                    | (1u64 << (((h >> 12) as u32) & 63));
                words[wi].fetch_or(bm, Ordering::Relaxed);
            }
        });
        Self { words, mask }
    }

    #[inline(always)]
    pub(crate) fn may_contain(&self, hash: u64) -> bool {
        if self.words.is_empty() {
            return true;
        }
        let h = hash.wrapping_mul(0x9E37_79B9_7F4A_7C15);
        let w = self.words[((h >> 32) as usize) & self.mask].load(Ordering::Relaxed);
        let bm = (1u64 << ((h as u32) & 63))
            | (1u64 << (((h >> 6) as u32) & 63))
            | (1u64 << (((h >> 12) as u32) & 63));
        (w & bm) == bm
    }
}

/// Hoisted `.sidx` v3 minimizer lookup tables (avoids repeated `bytemuck` slice casts per read).
#[derive(Copy, Clone)]
pub(crate) struct MinimizerTables<'a> {
    pub(crate) bucket_bits: u16,
    pub(crate) offsets: &'a [u32],
    pub(crate) keys: &'a [u32],
    pub(crate) slots: &'a [MinSlot],
    pub(crate) postings: &'a [PackedSeedHit],
    pub(crate) bloom: &'a BlockedBloom,
}

/// Zero-copy memory-mapped `.sidx` reader with full structural, alignment, and CRC32 verification.
pub struct MmapIndex {
    mmap: ReadOnlyMmap,
    header: IndexHeader,
    sections: [SectionEntry; SectionTag::COUNT],
    chrom_lookup: FxHashMap<String, u32>,
    target_bloom: BlockedBloom,
    decoy_bloom: BlockedBloom,
}

fn validate_typed_section<T: Pod>(raw: &[u8], entry: &SectionEntry, tag: SectionTag) -> Result<()> {
    let align = std::mem::align_of::<T>() as u64;
    let size = std::mem::size_of::<T>() as u64;
    if !entry.byte_offset.is_multiple_of(align) {
        return Err(SpurfowlError::InvalidIndex(format!(
            "section {:?} offset {} not aligned to {}",
            tag, entry.byte_offset, align
        )));
    }
    if size > 0 && !entry.byte_len.is_multiple_of(size) {
        return Err(SpurfowlError::InvalidIndex(format!(
            "section {:?} len {} not divisible by elem size {}",
            tag, entry.byte_len, size
        )));
    }
    let slice = &raw[entry.byte_offset as usize..(entry.byte_offset + entry.byte_len) as usize];
    bytemuck::try_cast_slice::<u8, T>(slice)
        .map_err(|e| SpurfowlError::InvalidIndex(format!("section {:?} cast failed: {e}", tag)))?;
    Ok(())
}

fn validate_str_ref(r: StrRef, pool_len: usize, ctx: &str) -> Result<()> {
    let end = (r.offset as usize)
        .checked_add(r.len as usize)
        .ok_or_else(|| SpurfowlError::InvalidIndex(format!("{ctx} StrRef overflow")))?;
    if end > pool_len {
        return Err(SpurfowlError::InvalidIndex(format!(
            "{ctx} StrRef [{}, {}) out of StringPool bounds ({pool_len})",
            r.offset, end
        )));
    }
    Ok(())
}

impl MmapIndex {
    /// Open and strictly verify a `.sidx` file via zero-copy OS memory mapping.
    pub fn open(path: &Path) -> Result<Self> {
        let mmap = ReadOnlyMmap::open(path)?;
        Self::from_mmap(mmap)
    }

    fn from_mmap(mmap: ReadOnlyMmap) -> Result<Self> {
        let raw: &[u8] = &mmap;
        let hdr_size = std::mem::size_of::<IndexHeader>();
        if raw.len() < hdr_size {
            return Err(SpurfowlError::InvalidIndex("file smaller than IndexHeader".into()));
        }
        let header: IndexHeader = *bytemuck::try_from_bytes(&raw[..hdr_size])
            .map_err(|e| SpurfowlError::InvalidIndex(format!("header cast error: {e}")))?;
        if header.magic != SIDX_MAGIC {
            return Err(SpurfowlError::InvalidIndex(format!(
                "bad magic {:?}, expected {:?}",
                header.magic, SIDX_MAGIC
            )));
        }
        if header.format_version != SIDX_VERSION {
            return Err(SpurfowlError::InvalidIndex(format!(
                "unsupported .sidx version {} (expected {}; rebuild index with `spurfowl index`)",
                header.format_version, SIDX_VERSION
            )));
        }
        if header.header_crc32 != compute_header_crc32(&header) {
            return Err(SpurfowlError::InvalidIndex("header CRC32 mismatch".into()));
        }
        if header.target_bucket_bits >= 30 || header.decoy_bucket_bits >= 30 {
            return Err(SpurfowlError::InvalidIndex("bucket_bits out of valid range (<30)".into()));
        }
        if !(5..=27).contains(&header.minimizer_k) || header.minimizer_k.is_multiple_of(2) {
            return Err(SpurfowlError::InvalidIndex(format!(
                "invalid minimizer_k {}",
                header.minimizer_k
            )));
        }
        if header.minimizer_w == 0 || !(16..=54).contains(&header.hash_bits) {
            return Err(SpurfowlError::InvalidIndex("invalid minimizer_w or hash_bits".into()));
        }
        if (header.num_target_keys > 0
            && header.hash_bits.saturating_sub(header.target_bucket_bits) > 32)
            || (header.num_decoy_keys > 0
                && header.hash_bits.saturating_sub(header.decoy_bucket_bits) > 32)
        {
            return Err(SpurfowlError::InvalidIndex(
                "hash_bits - bucket_bits exceeds 32-bit key_lo capacity".into(),
            ));
        }
        let n_sec = header.section_count as usize;
        if n_sec != SectionTag::COUNT {
            return Err(SpurfowlError::InvalidIndex(format!(
                "unexpected section_count {n_sec} (expected {})",
                SectionTag::COUNT
            )));
        }
        let entry_size = std::mem::size_of::<SectionEntry>();
        let table_end = hdr_size + n_sec * entry_size;
        if raw.len() < table_end {
            return Err(SpurfowlError::InvalidIndex("truncated section table".into()));
        }
        let table: &[SectionEntry] = bytemuck::try_cast_slice(&raw[hdr_size..table_end])
            .map_err(|e| SpurfowlError::InvalidIndex(format!("section table cast error: {e}")))?;

        let mut sections = [SectionEntry::zeroed(); SectionTag::COUNT];
        let mut seen = [false; SectionTag::COUNT];
        for entry in table {
            let tag = SectionTag::from_u32(entry.tag).ok_or_else(|| {
                SpurfowlError::InvalidIndex(format!("unknown section tag {}", entry.tag))
            })?;
            let slot = (tag as usize) - 1;
            if seen[slot] {
                return Err(SpurfowlError::InvalidIndex(format!("duplicate section {:?}", tag)));
            }
            seen[slot] = true;
            if entry.byte_offset < table_end as u64 {
                return Err(SpurfowlError::InvalidIndex(format!(
                    "section {:?} offset {} overlaps header/section table ({table_end})",
                    tag, entry.byte_offset
                )));
            }
            let end = entry
                .byte_offset
                .checked_add(entry.byte_len)
                .ok_or_else(|| SpurfowlError::InvalidIndex("section offset overflow".into()))?;
            if (end as usize) > raw.len() {
                return Err(SpurfowlError::InvalidIndex(format!("section {:?} past EOF", tag)));
            }
            if (header.flags & FLAG_HAS_SECTION_CRC32) != 0 {
                let got_crc = crc32fast::hash(&raw[entry.byte_offset as usize..end as usize]);
                if got_crc != entry.crc32 {
                    return Err(SpurfowlError::InvalidIndex(format!("section {:?} CRC32 mismatch", tag)));
                }
            }
            sections[slot] = *entry;
        }
        if !seen.iter().all(|&s| s) {
            return Err(SpurfowlError::InvalidIndex("missing required section(s)".into()));
        }

        // Validate typed section alignment & element divisibility up-front
        validate_typed_section::<ChromRecord>(raw, &sections[SectionTag::Chroms as usize - 1], SectionTag::Chroms)?;
        validate_typed_section::<TargetRecord>(raw, &sections[SectionTag::Targets as usize - 1], SectionTag::Targets)?;
        validate_typed_section::<CoreIntervalRecord>(raw, &sections[SectionTag::CoreIntervals as usize - 1], SectionTag::CoreIntervals)?;
        validate_typed_section::<u32>(raw, &sections[SectionTag::TargetMinBucketOffsets as usize - 1], SectionTag::TargetMinBucketOffsets)?;
        validate_typed_section::<u32>(raw, &sections[SectionTag::TargetMinKeys as usize - 1], SectionTag::TargetMinKeys)?;
        validate_typed_section::<MinSlot>(raw, &sections[SectionTag::TargetMinSlots as usize - 1], SectionTag::TargetMinSlots)?;
        validate_typed_section::<PackedSeedHit>(raw, &sections[SectionTag::TargetMinPostings as usize - 1], SectionTag::TargetMinPostings)?;
        validate_typed_section::<DecoyRecord>(raw, &sections[SectionTag::Decoys as usize - 1], SectionTag::Decoys)?;
        validate_typed_section::<u32>(raw, &sections[SectionTag::DecoyMinBucketOffsets as usize - 1], SectionTag::DecoyMinBucketOffsets)?;
        validate_typed_section::<u32>(raw, &sections[SectionTag::DecoyMinKeys as usize - 1], SectionTag::DecoyMinKeys)?;
        validate_typed_section::<MinSlot>(raw, &sections[SectionTag::DecoyMinSlots as usize - 1], SectionTag::DecoyMinSlots)?;
        validate_typed_section::<PackedSeedHit>(raw, &sections[SectionTag::DecoyMinPostings as usize - 1], SectionTag::DecoyMinPostings)?;
        validate_typed_section::<MsiLocusRecord>(raw, &sections[SectionTag::MsiLoci as usize - 1], SectionTag::MsiLoci)?;
        validate_typed_section::<AmbigRunRecord>(
            raw,
            &sections[SectionTag::TargetAmbigRuns as usize - 1],
            SectionTag::TargetAmbigRuns,
        )?;

        let mut idx = Self {
            mmap,
            header,
            sections,
            chrom_lookup: FxHashMap::default(),
            target_bloom: BlockedBloom::empty(),
            decoy_bloom: BlockedBloom::empty(),
        };

        // Cross-table bounds verification
        let exp_tb = (1usize << header.target_bucket_bits) + 1;
        if idx.target_min_bucket_offsets().len() != exp_tb {
            return Err(SpurfowlError::InvalidIndex(format!(
                "target bucket offsets len {} != {}",
                idx.target_min_bucket_offsets().len(),
                exp_tb
            )));
        }
        let exp_db = (1usize << header.decoy_bucket_bits) + 1;
        if idx.decoy_min_bucket_offsets().len() != exp_db {
            return Err(SpurfowlError::InvalidIndex(format!(
                "decoy bucket offsets len {} != {}",
                idx.decoy_min_bucket_offsets().len(),
                exp_db
            )));
        }
        let min_bmp_bytes = (header.total_padded_bp as usize).div_ceil(8);
        if idx.target_core_bitmap().len() < min_bmp_bytes {
            return Err(SpurfowlError::InvalidIndex("TargetCoreBitmap truncated".into()));
        }
        let pool_len = idx.string_pool().len();
        let n_chroms = idx.chroms().len();
        let n_targets = idx.targets().len();
        let n_decoys = idx.decoys().len();
        let t_seq_bases = (idx.target_seq_2bit().len() as u64) * 4;
        let d_seq_bases = (idx.decoy_seq_2bit().len() as u64) * 4;
        for (cid, c) in idx.chroms().iter().enumerate() {
            validate_str_ref(c.name, pool_len, "ChromRecord")?;
            let end_t = (c.first_target as usize).saturating_add(c.num_targets as usize);
            if end_t > n_targets {
                return Err(SpurfowlError::InvalidIndex("ChromRecord target range out of bounds".into()));
            }
            let c_tgts = &idx.targets()[c.first_target as usize..end_t];
            for win in c_tgts.windows(2) {
                if win[0].padded_start > win[1].padded_start {
                    return Err(SpurfowlError::InvalidIndex(
                        "TargetRecords not sorted by padded_start within chromosome".into(),
                    ));
                }
            }
            for t in c_tgts {
                if t.chrom_id as usize != cid {
                    return Err(SpurfowlError::InvalidIndex(
                        "TargetRecord chrom_id disagrees with parent ChromRecord".into(),
                    ));
                }
            }
        }
        for t in idx.targets() {
            validate_str_ref(t.gene_name, pool_len, "TargetRecord")?;
            if (t.chrom_id as usize) >= n_chroms {
                return Err(SpurfowlError::InvalidIndex("TargetRecord chrom_id out of bounds".into()));
            }
            let expected_len = t.padded_end.checked_sub(t.padded_start).and_then(|d| d.checked_add(1));
            if expected_len != Some(t.seq_len) {
                return Err(SpurfowlError::InvalidIndex(
                    "TargetRecord seq_len != padded_end - padded_start + 1".into(),
                ));
            }
            if t.seq_offset.saturating_add(t.seq_len as u64) > t_seq_bases
                || t.depth_offset.saturating_add(t.seq_len as u64) > header.total_padded_bp
            {
                return Err(SpurfowlError::InvalidIndex("TargetRecord sequence/depth range out of bounds".into()));
            }
        }
        for d in idx.decoys() {
            if d.seq_offset.saturating_add(d.len as u64) > d_seq_bases {
                return Err(SpurfowlError::InvalidIndex("DecoyRecord sequence range out of bounds".into()));
            }
        }
        for ci in idx.core_intervals() {
            validate_str_ref(ci.gene_name, pool_len, "CoreIntervalRecord")?;
            if (ci.target_id as usize) >= n_targets || (ci.chrom_id as usize) >= n_chroms {
                return Err(SpurfowlError::InvalidIndex("CoreIntervalRecord target/chrom ID out of bounds".into()));
            }
        }
        for m in idx.msi_loci() {
            if (m.target_id as usize) >= n_targets || (m.chrom_id as usize) >= n_chroms {
                return Err(SpurfowlError::InvalidIndex("MsiLocusRecord target/chrom ID out of bounds".into()));
            }
        }
        let ambig_runs = idx.target_ambig_runs();
        for win in ambig_runs.windows(2) {
            if (win[0].target_id, win[0].local_start) > (win[1].target_id, win[1].local_start) {
                return Err(SpurfowlError::InvalidIndex(
                    "TargetAmbigRuns not sorted by (target_id, local_start)".into(),
                ));
            }
        }
        for r in ambig_runs {
            if (r.target_id as usize) >= n_targets {
                return Err(SpurfowlError::InvalidIndex("AmbigRunRecord target_id out of bounds".into()));
            }
            let t = &idx.targets()[r.target_id as usize];
            if r.local_start.saturating_add(r.len) > t.seq_len {
                return Err(SpurfowlError::InvalidIndex("AmbigRunRecord extends past target seq_len".into()));
            }
        }
        // Validate bucket offset monotonicity, strictly sorted per-bucket keys & posting ranges
        let check_buckets = |offsets: &[u32],
                             keys: &[u32],
                             slots: &[MinSlot],
                             postings: &[PackedSeedHit],
                             max_contig: usize,
                             label: &str|
         -> Result<()> {
            if keys.len() != slots.len() {
                return Err(SpurfowlError::InvalidIndex(format!(
                    "{label} keys len {} != slots len {}",
                    keys.len(),
                    slots.len()
                )));
            }
            let blen = keys.len() as u32;
            let plen = postings.len();
            if offsets[0] != 0 || *offsets.last().unwrap_or(&0) > blen {
                return Err(SpurfowlError::InvalidIndex(format!(
                    "{label} bucket offsets invalid endpoints"
                )));
            }
            for win in offsets.windows(2) {
                if win[0] > win[1] || win[1] > blen {
                    return Err(SpurfowlError::InvalidIndex(format!(
                        "{label} bucket offsets non-monotonic or OOB"
                    )));
                }
                let s = win[0] as usize;
                let e = win[1] as usize;
                for kw in keys[s..e].windows(2) {
                    if kw[0] >= kw[1] {
                        return Err(SpurfowlError::InvalidIndex(format!(
                            "{label} bucket keys not strictly sorted"
                        )));
                    }
                }
            }
            for &b in slots {
                if b.is_multi() {
                    let (ps, pe) = b.multi_range();
                    if pe > plen || ps > pe {
                        return Err(SpurfowlError::InvalidIndex(format!(
                            "{label} multi posting range OOB"
                        )));
                    }
                } else if (b.inline_hit().contig_id() as usize) >= max_contig && max_contig > 0 {
                    return Err(SpurfowlError::InvalidIndex(format!(
                        "{label} inline contig_id OOB"
                    )));
                }
            }
            for &p in postings {
                if (p.contig_id() as usize) >= max_contig && max_contig > 0 {
                    return Err(SpurfowlError::InvalidIndex(format!(
                        "{label} posting contig_id OOB"
                    )));
                }
            }
            Ok(())
        };
        check_buckets(
            idx.target_min_bucket_offsets(),
            idx.target_min_keys(),
            idx.target_min_slots(),
            idx.target_min_postings(),
            n_targets,
            "target",
        )?;
        check_buckets(
            idx.decoy_min_bucket_offsets(),
            idx.decoy_min_keys(),
            idx.decoy_min_slots(),
            idx.decoy_min_postings(),
            n_decoys,
            "decoy",
        )?;

        let mut chrom_lookup = FxHashMap::with_capacity_and_hasher(n_chroms * 2, Default::default());
        for (i, c) in idx.chroms().iter().enumerate() {
            let cname = idx.str_of(c.name);
            chrom_lookup.entry(cname.to_owned()).or_insert(i as u32);
            chrom_lookup.entry(canonical_chrom(cname)).or_insert(i as u32);
        }
        idx.chrom_lookup = chrom_lookup;
        // Skip building `target_bloom` (16 MiB): on WES (>90% on-target), direct bucket-offset
        // lookup avoids an extra 16 MiB LLC miss per minimizer and cuts index open latency/RAM.
        idx.decoy_bloom = BlockedBloom::build(
            idx.header.decoy_bucket_bits,
            idx.decoy_min_bucket_offsets(),
            idx.decoy_min_keys(),
            8 * 1024 * 1024,
        );

        Ok(idx)
    }

    #[inline]
    fn section_bytes(&self, tag: SectionTag) -> &[u8] {
        let e = &self.sections[(tag as usize) - 1];
        &self.mmap[e.byte_offset as usize..(e.byte_offset + e.byte_len) as usize]
    }

    #[inline]
    pub fn header(&self) -> &IndexHeader {
        &self.header
    }

    #[inline]
    pub fn file_size_bytes(&self) -> usize {
        self.mmap.len()
    }

    /// Explicitly verify CRC32 checksums of all `.sidx` sections in parallel via Rayon.
    pub fn verify_section_crcs(&self) -> Result<()> {
        if (self.header.flags & FLAG_HAS_SECTION_CRC32) == 0 {
            return Ok(());
        }
        let raw: &[u8] = &self.mmap;
        self.sections.par_iter().try_for_each(|entry| {
            let start = entry.byte_offset as usize;
            let end = start + entry.byte_len as usize;
            let got = crc32fast::hash(&raw[start..end]);
            if got != entry.crc32 {
                let tag = SectionTag::from_u32(entry.tag);
                return Err(SpurfowlError::InvalidIndex(format!(
                    "section {:?} CRC32 mismatch (got {got:#010x}, expected {:#010x})",
                    tag, entry.crc32
                )));
            }
            Ok(())
        })
    }

    #[inline]
    pub fn string_pool(&self) -> &[u8] {
        self.section_bytes(SectionTag::StringPool)
    }

    #[inline]
    pub fn str_of(&self, r: StrRef) -> &str {
        let pool = self.string_pool();
        let s = r.offset as usize;
        let e = s + r.len as usize;
        std::str::from_utf8(&pool[s..e]).unwrap_or("")
    }

    #[inline]
    pub fn chroms(&self) -> &[ChromRecord] {
        bytemuck::cast_slice(self.section_bytes(SectionTag::Chroms))
    }

    #[inline]
    pub fn chrom_name(&self, chrom_id: u32) -> &str {
        self.str_of(self.chroms()[chrom_id as usize].name)
    }

    pub fn find_chrom_id(&self, name: &str) -> Option<u32> {
        if let Some(&id) = self.chrom_lookup.get(name) {
            return Some(id);
        }
        let canon = canonical_chrom(name);
        self.chrom_lookup.get(&canon).copied()
    }

    #[inline]
    pub fn targets(&self) -> &[TargetRecord] {
        bytemuck::cast_slice(self.section_bytes(SectionTag::Targets))
    }

    #[inline]
    pub fn target_core_bitmap(&self) -> &[u8] {
        self.section_bytes(SectionTag::TargetCoreBitmap)
    }

    #[inline]
    pub fn target_decoy_bitmap(&self) -> &[u8] {
        self.section_bytes(SectionTag::TargetDecoyBitmap)
    }

    #[inline]
    pub fn has_decoy_bitmap(&self) -> bool {
        (self.header.flags & FLAG_HAS_DECOY_BITMAP) != 0 && !self.target_decoy_bitmap().is_empty()
    }

    /// O(1) check whether `[local_start, local_end)` inside `target_id` overlaps any 256-bp tile
    /// that shares homologous minimizers with a competitive whole-genome decoy.
    #[inline]
    pub fn target_range_has_decoy(&self, target_id: u32, local_start: u32, local_end: u32) -> bool {
        if self.decoys().is_empty() {
            return false;
        }
        if !self.has_decoy_bitmap() {
            return true;
        }
        let t = &self.targets()[target_id as usize];
        if (t.flags & TargetRecord::FLAG_HAS_DECOY) == 0 {
            return false;
        }
        let bmp = self.target_decoy_bitmap();
        let start_bp = (t.depth_offset + local_start as u64) as usize;
        let end_bp = (t.depth_offset + local_end.saturating_sub(1).max(local_start) as u64) as usize;
        let t0 = start_bp / DECOY_TILE_BP;
        let t1 = end_bp / DECOY_TILE_BP;
        for tile in t0..=t1 {
            let byte_i = tile >> 3;
            if byte_i < bmp.len() && ((bmp[byte_i] >> (tile & 7)) & 1) != 0 {
                return true;
            }
        }
        false
    }

    #[inline]
    pub fn core_intervals(&self) -> &[CoreIntervalRecord] {
        bytemuck::cast_slice(self.section_bytes(SectionTag::CoreIntervals))
    }

    /// Exact O(1) check whether a dense target base index (`depth_offset + local_pos`) is an
    /// unpadded core capture base (excludes padding AND intronic gaps between merged exons!).
    #[inline]
    pub fn is_core_depth_idx(&self, depth_idx: usize) -> bool {
        let bmp = self.target_core_bitmap();
        ((bmp[depth_idx >> 3] >> (depth_idx & 7)) & 1) != 0
    }

    /// Exact O(1) check whether 1-based genomic `(target_id, pos)` is an unpadded core capture base.
    #[inline]
    pub fn is_core_pos(&self, target_id: u32, pos: u32) -> bool {
        let t = &self.targets()[target_id as usize];
        if let Some(local) = t.genomic_to_local(pos) {
            self.is_core_depth_idx((t.depth_offset + local as u64) as usize)
        } else {
            false
        }
    }

    /// Check whether `local_pos` on `target_id` lies within `flank_bp` of any unpadded core base
    /// (covering coding exons and canonical splice-acceptor/donor flanks).
    #[inline]
    pub fn is_core_within_flank(&self, target_id: u32, local_pos: u32, flank_bp: u32) -> bool {
        let t = &self.targets()[target_id as usize];
        if t.seq_len == 0 {
            return false;
        }
        let clamped = local_pos.min(t.seq_len - 1);
        let base_off = t.depth_offset as usize;
        if self.is_core_depth_idx(base_off + clamped as usize) {
            return true;
        }
        let lo = clamped.saturating_sub(flank_bp) as usize;
        let hi = (clamped + flank_bp).min(t.seq_len - 1) as usize;
        for pos in lo..=hi {
            if self.is_core_depth_idx(base_off + pos) {
                return true;
            }
        }
        false
    }

    #[inline]
    pub fn target_seq_2bit(&self) -> &[u8] {
        self.section_bytes(SectionTag::TargetSeq2Bit)
    }

    #[inline]
    pub fn decoys(&self) -> &[DecoyRecord] {
        bytemuck::cast_slice(self.section_bytes(SectionTag::Decoys))
    }

    #[inline]
    pub fn decoy_seq_2bit(&self) -> &[u8] {
        self.section_bytes(SectionTag::DecoySeq2Bit)
    }

    #[inline]
    pub fn msi_loci(&self) -> &[MsiLocusRecord] {
        bytemuck::cast_slice(self.section_bytes(SectionTag::MsiLoci))
    }

    #[inline]
    pub fn target_min_bucket_offsets(&self) -> &[u32] {
        bytemuck::cast_slice(self.section_bytes(SectionTag::TargetMinBucketOffsets))
    }

    #[inline]
    pub fn target_min_keys(&self) -> &[u32] {
        bytemuck::cast_slice(self.section_bytes(SectionTag::TargetMinKeys))
    }

    #[inline]
    pub fn target_min_slots(&self) -> &[MinSlot] {
        bytemuck::cast_slice(self.section_bytes(SectionTag::TargetMinSlots))
    }

    #[inline]
    pub fn target_min_postings(&self) -> &[PackedSeedHit] {
        bytemuck::cast_slice(self.section_bytes(SectionTag::TargetMinPostings))
    }

    #[inline]
    pub fn decoy_min_bucket_offsets(&self) -> &[u32] {
        bytemuck::cast_slice(self.section_bytes(SectionTag::DecoyMinBucketOffsets))
    }

    #[inline]
    pub fn decoy_min_keys(&self) -> &[u32] {
        bytemuck::cast_slice(self.section_bytes(SectionTag::DecoyMinKeys))
    }

    #[inline]
    pub fn decoy_min_slots(&self) -> &[MinSlot] {
        bytemuck::cast_slice(self.section_bytes(SectionTag::DecoyMinSlots))
    }

    #[inline]
    pub fn decoy_min_postings(&self) -> &[PackedSeedHit] {
        bytemuck::cast_slice(self.section_bytes(SectionTag::DecoyMinPostings))
    }

    /// Hoisted target minimizer table slices + blocked Bloom filter.
    #[inline]
    pub(crate) fn target_minimizer_tables(&self) -> MinimizerTables<'_> {
        MinimizerTables {
            bucket_bits: self.header.target_bucket_bits,
            offsets: self.target_min_bucket_offsets(),
            keys: self.target_min_keys(),
            slots: self.target_min_slots(),
            postings: self.target_min_postings(),
            bloom: &self.target_bloom,
        }
    }

    /// Hoisted decoy minimizer table slices + blocked Bloom filter.
    #[inline]
    pub(crate) fn decoy_minimizer_tables(&self) -> MinimizerTables<'_> {
        MinimizerTables {
            bucket_bits: self.header.decoy_bucket_bits,
            offsets: self.decoy_min_bucket_offsets(),
            keys: self.decoy_min_keys(),
            slots: self.decoy_min_slots(),
            postings: self.decoy_min_postings(),
            bloom: &self.decoy_bloom,
        }
    }

    /// Look up a target minimizer hash in O(1) bucket probe with inline 1-hit fast path.
    #[inline]
    pub fn lookup_target_minimizer(&self, hash: u64) -> Option<MinimizerLookup<'_>> {
        let bits = self.header.target_bucket_bits;
        let offsets = self.target_min_bucket_offsets();
        let b_idx = (hash & ((1u64 << bits) - 1)) as usize;
        let key_lo = (hash >> bits) as u32;
        let s = offsets[b_idx] as usize;
        let e = offsets[b_idx + 1] as usize;
        let rel = find_in_bucket_idx(&self.target_min_keys()[s..e], key_lo)?;
        let slot = self.target_min_slots()[s + rel];
        let has_decoy = slot.has_decoy();
        if !slot.is_multi() {
            Some(MinimizerLookup::Inline {
                hit: slot.inline_hit(),
                has_decoy,
            })
        } else {
            let (ps, pe) = slot.multi_range();
            Some(MinimizerLookup::Multi {
                postings: &self.target_min_postings()[ps..pe],
                has_decoy,
            })
        }
    }

    /// Look up a competitive decoy minimizer hash with inline 1-hit fast path.
    #[inline]
    pub fn lookup_decoy_minimizer(&self, hash: u64) -> Option<MinimizerLookup<'_>> {
        let bits = self.header.decoy_bucket_bits;
        let offsets = self.decoy_min_bucket_offsets();
        let b_idx = (hash & ((1u64 << bits) - 1)) as usize;
        let key_lo = (hash >> bits) as u32;
        let s = offsets[b_idx] as usize;
        let e = offsets[b_idx + 1] as usize;
        let rel = find_in_bucket_idx(&self.decoy_min_keys()[s..e], key_lo)?;
        let slot = self.decoy_min_slots()[s + rel];
        if !slot.is_multi() {
            Some(MinimizerLookup::Inline {
                hit: slot.inline_hit(),
                has_decoy: true,
            })
        } else {
            let (ps, pe) = slot.multi_range();
            Some(MinimizerLookup::Multi {
                postings: &self.decoy_min_postings()[ps..pe],
                has_decoy: true,
            })
        }
    }

    #[inline]
    pub fn target_ambig_runs(&self) -> &[AmbigRunRecord] {
        bytemuck::cast_slice(self.section_bytes(SectionTag::TargetAmbigRuns))
    }

    #[inline]
    pub fn has_ambig_runs(&self) -> bool {
        (self.header.flags & FLAG_HAS_AMBIG_RUNS) != 0
    }

    #[inline]
    fn is_target_base_ambig(&self, target_id: u32, local_offset: u32) -> bool {
        let runs = self.target_ambig_runs();
        if runs.is_empty() {
            return false;
        }
        let p = runs.partition_point(|r| (r.target_id, r.local_start) <= (target_id, local_offset));
        if p == 0 {
            return false;
        }
        let r = &runs[p - 1];
        r.target_id == target_id && local_offset < r.local_start.saturating_add(r.len)
    }

    fn apply_ambig_mask(&self, target_id: u32, local_start: u32, dst: &mut [u8]) {
        let runs = self.target_ambig_runs();
        if runs.is_empty() || dst.is_empty() {
            return;
        }
        let slice_end = local_start.saturating_add(dst.len() as u32);
        let mut idx = runs.partition_point(|r| r.target_id < target_id);
        while idx < runs.len() && runs[idx].target_id == target_id {
            let r = &runs[idx];
            if r.local_start >= slice_end {
                break;
            }
            let r_end = r.local_start.saturating_add(r.len);
            if r_end > local_start {
                let ov_s = r.local_start.max(local_start) - local_start;
                let ov_e = r_end.min(slice_end) - local_start;
                for b in &mut dst[ov_s as usize..ov_e as usize] {
                    *b = b'N';
                }
            }
            idx += 1;
        }
    }

    #[inline]
    pub fn target_base(&self, target_id: u32, local_offset: u32) -> u8 {
        let t = &self.targets()[target_id as usize];
        if (t.flags & TargetRecord::FLAG_HAS_AMBIG) != 0 && self.is_target_base_ambig(target_id, local_offset) {
            return b'N';
        }
        get_2bit_ascii(self.target_seq_2bit(), t.seq_offset + local_offset as u64)
    }

    #[inline]
    pub fn unpack_target_slice(&self, target_id: u32, local_start: u32, len: usize, dst: &mut Vec<u8>) {
        let t = &self.targets()[target_id as usize];
        unpack_2bit_into(self.target_seq_2bit(), t.seq_offset + local_start as u64, len, dst);
        if (t.flags & TargetRecord::FLAG_HAS_AMBIG) != 0 {
            self.apply_ambig_mask(target_id, local_start, dst);
        }
    }

    pub fn target_sequence(&self, target_id: u32) -> Vec<u8> {
        let t = &self.targets()[target_id as usize];
        let mut out = unpack_2bit(self.target_seq_2bit(), t.seq_offset, t.seq_len as usize);
        if (t.flags & TargetRecord::FLAG_HAS_AMBIG) != 0 {
            self.apply_ambig_mask(target_id, 0, &mut out);
        }
        out
    }

    #[inline]
    pub fn unpack_decoy_slice(&self, decoy_id: u32, local_start: u32, len: usize, dst: &mut Vec<u8>) {
        let d = &self.decoys()[decoy_id as usize];
        unpack_2bit_into(self.decoy_seq_2bit(), d.seq_offset + local_start as u64, len, dst);
    }

    pub fn find_target_at(&self, chrom_id: u32, pos: u32) -> Option<u32> {
        let c = self.chroms().get(chrom_id as usize)?;
        if c.num_targets == 0 {
            return None;
        }
        let first = c.first_target as usize;
        let end = first + c.num_targets as usize;
        let targets = &self.targets()[first..end];
        let idx = targets.partition_point(|t| t.padded_start <= pos);
        if idx == 0 {
            return None;
        }
        let cand = &targets[idx - 1];
        if pos <= cand.padded_end {
            Some((first + idx - 1) as u32)
        } else {
            None
        }
    }

    #[inline]
    pub fn ref_base_at(&self, chrom_id: u32, pos: u32) -> Option<u8> {
        let tid = self.find_target_at(chrom_id, pos)?;
        let t = &self.targets()[tid as usize];
        Some(self.target_base(tid, pos - t.padded_start))
    }

    #[inline]
    pub fn depth_index_at(&self, chrom_id: u32, pos: u32) -> Option<usize> {
        let tid = self.find_target_at(chrom_id, pos)?;
        let t = &self.targets()[tid as usize];
        Some((t.depth_offset + (pos - t.padded_start) as u64) as usize)
    }
}

/// Probe a strictly sorted per-bucket `u32` `key_lo` slice (4 B/key: up to 32 keys per
/// 128-byte Apple Silicon cache line). Returns the relative index inside `keys`, touching
/// `MinSlot` only on an exact key hit.
#[inline]
pub(crate) fn find_in_bucket_idx(keys: &[u32], key_lo: u32) -> Option<usize> {
    if keys.len() <= 16 {
        for (i, &k) in keys.iter().enumerate() {
            if k < key_lo {
                continue;
            }
            return (k == key_lo).then_some(i);
        }
        None
    } else {
        keys.binary_search(&key_lo).ok()
    }
}
