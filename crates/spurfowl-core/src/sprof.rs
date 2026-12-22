//! Compact gzipped + CRC32-verified binary `.sprof` v2 sample profile checkpoint format.
//!
//! Persists a complete [`ProfileResult`] alongside `.sidx` and `.sann` compatibility metadata and
//! provenance flags (`FLAG_KEPT_SINGLETONS`, `FLAG_HAS_SANN`) so `spurfowl somatic` and `spurfowl cohort-qc`
//! can reuse checkpoints safely with full bounds validation against malformed/truncated inputs.

use crate::active_region::{AssembledVariant, NormalIndelHintKey};
use crate::error::{Result, SpurfowlError};
use crate::index::MmapIndex;
use crate::microbial::MicrobialAccum;
use crate::pileup::{
    unpack_alt_key, unpack_genomic_key, BgTileCounts, CompactAltObs, MsiLocusCounts, ProfileResult,
    StreamQcStats, TrackedSiteCounts, BG_TILE_BP,
};
use crate::sann::MmapAnn;
use flate2::read::GzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::Path;

pub const SPROF_MAGIC: [u8; 8] = *b"SPURPR02";
pub const SPROF_VERSION: u32 = 5;

pub const SPROF_FLAG_KEPT_SINGLETONS: u32 = 1 << 0;
pub const SPROF_FLAG_HAS_SANN: u32 = 1 << 1;

/// Provenance metadata stored in a `.sprof` header.
#[derive(Copy, Clone, Debug, Default)]
pub struct SprofMeta {
    pub flags: u32,
    pub sann_header_crc32: u32,
    pub sann_num_microbial_taxa: u32,
}

impl SprofMeta {
    pub fn from_context(kept_singletons: bool, ann: Option<&MmapAnn>) -> Self {
        let mut flags = 0u32;
        if kept_singletons {
            flags |= SPROF_FLAG_KEPT_SINGLETONS;
        }
        let (sann_crc, sann_taxa) = if let Some(a) = ann {
            flags |= SPROF_FLAG_HAS_SANN;
            (a.header().header_crc32, a.header().num_microbial_taxa)
        } else {
            (0, 0)
        };
        Self {
            flags,
            sann_header_crc32: sann_crc,
            sann_num_microbial_taxa: sann_taxa,
        }
    }

    #[inline]
    pub const fn kept_singletons(self) -> bool {
        (self.flags & SPROF_FLAG_KEPT_SINGLETONS) != 0
    }

    #[inline]
    pub const fn has_sann(self) -> bool {
        (self.flags & SPROF_FLAG_HAS_SANN) != 0
    }
}

struct CrcWriter<W: Write> {
    inner: W,
    hasher: crc32fast::Hasher,
}

impl<W: Write> CrcWriter<W> {
    fn new(inner: W) -> Self {
        Self {
            inner,
            hasher: crc32fast::Hasher::new(),
        }
    }

    fn write_all_crc(&mut self, buf: &[u8]) -> Result<()> {
        self.hasher.update(buf);
        self.inner.write_all(buf)?;
        Ok(())
    }

    fn write_u8(&mut self, v: u8) -> Result<()> {
        self.write_all_crc(&[v])
    }

    fn write_u16(&mut self, v: u16) -> Result<()> {
        self.write_all_crc(&v.to_le_bytes())
    }

    fn write_i16(&mut self, v: i16) -> Result<()> {
        self.write_all_crc(&v.to_le_bytes())
    }

    fn write_u32(&mut self, v: u32) -> Result<()> {
        self.write_all_crc(&v.to_le_bytes())
    }

    fn write_u64(&mut self, v: u64) -> Result<()> {
        self.write_all_crc(&v.to_le_bytes())
    }

    fn write_f32(&mut self, v: f32) -> Result<()> {
        self.write_all_crc(&v.to_le_bytes())
    }

    fn write_f64(&mut self, v: f64) -> Result<()> {
        self.write_all_crc(&v.to_le_bytes())
    }

    fn write_bytes(&mut self, b: &[u8]) -> Result<()> {
        self.write_u32(b.len() as u32)?;
        self.write_all_crc(b)
    }

    fn finish_with_crc(mut self) -> Result<W> {
        let crc = self.hasher.finalize();
        self.inner.write_all(&crc.to_le_bytes())?;
        self.inner.flush()?;
        Ok(self.inner)
    }
}

struct CrcReader<R: Read> {
    inner: R,
    hasher: crc32fast::Hasher,
}

impl<R: Read> CrcReader<R> {
    fn new(inner: R) -> Self {
        Self {
            inner,
            hasher: crc32fast::Hasher::new(),
        }
    }

    fn read_exact_crc(&mut self, buf: &mut [u8]) -> Result<()> {
        self.inner.read_exact(buf)?;
        self.hasher.update(buf);
        Ok(())
    }

    fn read_u8(&mut self) -> Result<u8> {
        let mut b = [0u8; 1];
        self.read_exact_crc(&mut b)?;
        Ok(b[0])
    }

    fn read_u16(&mut self) -> Result<u16> {
        let mut b = [0u8; 2];
        self.read_exact_crc(&mut b)?;
        Ok(u16::from_le_bytes(b))
    }

    fn read_i16(&mut self) -> Result<i16> {
        let mut b = [0u8; 2];
        self.read_exact_crc(&mut b)?;
        Ok(i16::from_le_bytes(b))
    }

    fn read_u32(&mut self) -> Result<u32> {
        let mut b = [0u8; 4];
        self.read_exact_crc(&mut b)?;
        Ok(u32::from_le_bytes(b))
    }

    fn read_u64(&mut self) -> Result<u64> {
        let mut b = [0u8; 8];
        self.read_exact_crc(&mut b)?;
        Ok(u64::from_le_bytes(b))
    }

    fn read_f32(&mut self) -> Result<f32> {
        let mut b = [0u8; 4];
        self.read_exact_crc(&mut b)?;
        Ok(f32::from_le_bytes(b))
    }

    fn read_f64(&mut self) -> Result<f64> {
        let mut b = [0u8; 8];
        self.read_exact_crc(&mut b)?;
        Ok(f64::from_le_bytes(b))
    }

    fn read_bytes(&mut self, max_len: usize) -> Result<Vec<u8>> {
        let len = self.read_u32()? as usize;
        if len > max_len {
            return Err(SpurfowlError::InvalidDb(format!(
                ".sprof byte vector length {len} exceeds limit {max_len}"
            )));
        }
        let mut v = vec![0u8; len];
        self.read_exact_crc(&mut v)?;
        Ok(v)
    }

    fn verify_trailing_crc_and_eof(mut self) -> Result<()> {
        let expected = self.hasher.finalize();
        let mut b = [0u8; 4];
        self.inner.read_exact(&mut b)?;
        let got = u32::from_le_bytes(b);
        if got != expected {
            return Err(SpurfowlError::InvalidDb(format!(
                ".sprof payload CRC32 mismatch (expected {expected:#010x}, got {got:#010x})"
            )));
        }
        let mut extra = [0u8; 1];
        if self.inner.read(&mut extra)? != 0 {
            return Err(SpurfowlError::InvalidDb(
                ".sprof contains unexpected trailing bytes after CRC32".into(),
            ));
        }
        Ok(())
    }
}

/// Write a deterministic, gzipped, CRC32-verified `.sprof` v2 sample profile checkpoint.
pub fn write_sprof(path: &Path, idx: &MmapIndex, profile: &ProfileResult) -> Result<()> {
    write_sprof_with_meta(path, idx, profile, SprofMeta::default())
}

/// Write a `.sprof` v2 checkpoint with explicit singleton & `.sann` provenance metadata.
pub fn write_sprof_with_meta(
    path: &Path,
    idx: &MmapIndex,
    profile: &ProfileResult,
    meta: SprofMeta,
) -> Result<()> {
    let f = File::create(path)?;
    let gz = GzEncoder::new(BufWriter::with_capacity(256 * 1024, f), Compression::fast());
    let mut w = CrcWriter::new(gz);

    let hdr = idx.header();
    w.write_all_crc(&SPROF_MAGIC)?;
    w.write_u32(SPROF_VERSION)?;
    w.write_u32(meta.flags)?;
    w.write_u32(meta.sann_header_crc32)?;
    w.write_u32(meta.sann_num_microbial_taxa)?;
    // `.sidx` compatibility fingerprint
    w.write_u32(hdr.header_crc32)?;
    w.write_u32(hdr.num_targets)?;
    w.write_u64(hdr.total_padded_bp)?;
    w.write_u32(hdr.num_msi_loci)?;

    // 1. Dense target_depth (chunked little-endian bulk write)
    w.write_u64(profile.target_depth.len() as u64)?;
    let mut depth_buf = [0u8; 8192];
    for chunk in profile.target_depth.chunks(4096) {
        for (i, &d) in chunk.iter().enumerate() {
            let le = d.to_le_bytes();
            depth_buf[2 * i] = le[0];
            depth_buf[2 * i + 1] = le[1];
        }
        w.write_all_crc(&depth_buf[..chunk.len() * 2])?;
    }

    // 2. Depth overflow (sorted for strict determinism!)
    let mut ov: Vec<(usize, u32)> = profile.depth_overflow.iter().map(|(&k, &v)| (k, v)).collect();
    ov.sort_unstable_by_key(|x| x.0);
    w.write_u32(ov.len() as u32)?;
    for (k, v) in ov {
        w.write_u64(k as u64)?;
        w.write_u32(v)?;
    }

    // 3. Sparse alt_obs (sorted by key for strict determinism!)
    let mut alts: Vec<(u64, &CompactAltObs)> =
        profile.alt_obs.iter().map(|(&k, v)| (k, v)).collect();
    alts.sort_unstable_by_key(|x| x.0);
    w.write_u32(alts.len() as u32)?;
    for (k, o) in alts {
        w.write_u64(k)?;
        w.write_u32(o.alt_fwd)?;
        w.write_u32(o.alt_rev)?;
        w.write_u32(o.alt_f1r2)?;
        w.write_u32(o.alt_f2r1)?;
        w.write_u32(o.bq_sum)?;
        w.write_u32(o.mapq_sum)?;
        w.write_u32(o.near_end_cnt)?;
        w.write_u32(o.clipped_cnt)?;
    }

    // 4. Per-target bg_tiles & bg_tile_offsets
    w.write_u32(profile.bg_tiles.len() as u32)?;
    for t in &profile.bg_tiles {
        w.write_u32(t.fwd)?;
        w.write_u32(t.rev)?;
        w.write_u32(t.f1r2)?;
        w.write_u32(t.f2r1)?;
    }
    w.write_u32(profile.bg_tile_offsets.len() as u32)?;
    for &off in &profile.bg_tile_offsets {
        w.write_u64(off as u64)?;
    }

    // 5. Per-target read & base counts
    w.write_u32(profile.target_read_counts.len() as u32)?;
    for &c in &profile.target_read_counts {
        w.write_u64(c)?;
    }
    w.write_u32(profile.target_base_counts.len() as u32)?;
    for &c in &profile.target_base_counts {
        w.write_u64(c)?;
    }

    // 6. Assembled variants
    w.write_u32(profile.assembled_variants.len() as u32)?;
    for av in &profile.assembled_variants {
        w.write_u32(av.chrom_id)?;
        w.write_u32(av.target_id)?;
        w.write_u32(av.pos)?;
        w.write_bytes(&av.ref_allele)?;
        w.write_bytes(&av.alt_allele)?;
        w.write_u32(av.alt_count)?;
        w.write_u32(av.ref_count_local)?;
        w.write_u32(av.alt_fwd)?;
        w.write_u32(av.alt_rev)?;
        w.write_u32(av.alt_f1r2)?;
        w.write_u32(av.alt_f2r1)?;
        w.write_u64(av.bq_sum)?;
        w.write_u64(av.mapq_sum)?;
        w.write_f64(av.haplotype_lod)?;
        w.write_u8(av.is_itd as u8)?;
        w.write_u8(av.diploid_gt_code)?;
        w.write_u16(av.diploid_gq)?;
        w.write_f32(av.diploid_qual)?;
    }

    // 7. Indel hints (sorted!)
    let mut hints: Vec<(NormalIndelHintKey, u32)> =
        profile.indel_hints.iter().map(|(&k, &v)| (k, v)).collect();
    hints.sort_unstable_by_key(|x| x.0);
    w.write_u32(hints.len() as u32)?;
    for ((cid, bin, delta), cnt) in hints {
        w.write_u32(cid)?;
        w.write_u32(bin)?;
        w.write_i16(delta)?;
        w.write_u32(cnt)?;
    }

    // 8. Tracked sites (sorted!)
    let mut tracked: Vec<(u64, u8, u8, TrackedSiteCounts)> = profile
        .tracked_sites
        .iter()
        .map(|(&k, &(r, a, c))| (k, r, a, c))
        .collect();
    tracked.sort_unstable_by_key(|x| x.0);
    w.write_u32(tracked.len() as u32)?;
    for (k, r, a, c) in tracked {
        w.write_u64(k)?;
        w.write_u8(r)?;
        w.write_u8(a)?;
        w.write_u32(c.ref_cnt)?;
        w.write_u32(c.alt_cnt)?;
        w.write_u32(c.other_cnt)?;
    }

    // 9. MSI histograms
    w.write_u32(profile.msi_counts.len() as u32)?;
    for m in &profile.msi_counts {
        w.write_u32(m.total_spanning)?;
        for &b in &m.len_hist {
            w.write_u16(b)?;
        }
    }

    // 10. Microbial accumulator
    w.write_u64(profile.microbial_accum.unmapped_screened)?;
    w.write_u32(profile.microbial_accum.taxon_reads.len() as u32)?;
    for &r in &profile.microbial_accum.taxon_reads {
        w.write_u64(r)?;
    }
    w.write_u32(profile.microbial_accum.taxon_unique_kmers.len() as u32)?;
    for set in &profile.microbial_accum.taxon_unique_kmers {
        let mut ks: Vec<u32> = set.iter().copied().collect();
        ks.sort_unstable();
        w.write_u32(ks.len() as u32)?;
        for k in ks {
            w.write_u32(k)?;
        }
    }
    for &s in &profile.microbial_accum.shared_reads {
        w.write_u64(s)?;
    }
    for set in &profile.microbial_accum.shared_unique_kmers {
        let mut ks: Vec<u32> = set.iter().copied().collect();
        ks.sort_unstable();
        w.write_u32(ks.len() as u32)?;
        for k in ks {
            w.write_u32(k)?;
        }
    }

    // 11. StreamQcStats
    let q = &profile.qc;
    w.write_u64(q.total_fragments)?;
    w.write_u64(q.total_reads)?;
    w.write_u64(q.mapped_fragments)?;
    w.write_u64(q.concordant_pairs)?;
    w.write_u64(q.off_target_decoy_fragments)?;
    w.write_u64(q.unmapped_fragments)?;
    w.write_u64(q.duplicate_fragments)?;
    w.write_u64(q.umi_tagged_fragments)?;
    w.write_u64(q.adapter_trimmed_fragments)?;
    w.write_u64(q.polyg_trimmed_fragments)?;
    w.write_u64(q.on_core_target_reads)?;
    w.write_u64(q.on_padded_only_reads)?;
    w.write_u64(q.low_mapq_reads)?;
    w.write_u32(q.insert_hist.len() as u32)?;
    for &h in &q.insert_hist {
        w.write_u64(h)?;
    }

    // 12. v5 additions: active-region arena telemetry & sparse builtin_fp_counts
    w.write_u64(q.arena_evicted_tiles)?;
    w.write_u64(q.arena_dropped_reads)?;
    w.write_u32(profile.builtin_fp_counts.len() as u32)?;
    let nonzero_bfp: Vec<(u32, genomics_qc::fingerprint::SiteCounts)> = profile
        .builtin_fp_counts
        .iter()
        .enumerate()
        .filter(|&(_, sc)| sc.ref_fwd > 0 || sc.ref_rev > 0 || sc.alt_fwd > 0 || sc.alt_rev > 0)
        .map(|(i, &sc)| (i as u32, sc))
        .collect();
    w.write_u32(nonzero_bfp.len() as u32)?;
    for (si, sc) in nonzero_bfp {
        w.write_u32(si)?;
        w.write_u32(sc.ref_fwd)?;
        w.write_u32(sc.ref_rev)?;
        w.write_u32(sc.alt_fwd)?;
        w.write_u32(sc.alt_rev)?;
    }

    let gz = w.finish_with_crc()?;
    let mut bw = gz.finish()?;
    bw.flush()?;
    Ok(())
}

/// Read and CRC32-verify a `.sprof` v2 checkpoint (convenience wrapper discarding metadata).
pub fn read_sprof(path: &Path, idx: &MmapIndex) -> Result<ProfileResult> {
    Ok(read_sprof_with_meta(path, idx)?.0)
}

/// Read, CRC32-verify, and strictly bounds-validate a `.sprof` v2 checkpoint + provenance metadata!
/// Guards all untrusted counts against OOM pre-allocation DoS and post-parse out-of-bounds panics.
pub fn read_sprof_with_meta(path: &Path, idx: &MmapIndex) -> Result<(ProfileResult, SprofMeta)> {
    const MAX_PREALLOC: usize = 65_536;
    const MAX_ALT_ENTRIES: usize = 50_000_000;
    const MAX_ASSEMBLED: usize = 5_000_000;
    const MAX_HINTS: usize = 20_000_000;
    const MAX_TRACKED: usize = 20_000_000;
    const MAX_MICROBIAL_TAXA: usize = 16_368;
    const MAX_MICROBIAL_KMERS_PER_TAXON: usize = 100_000;

    let f = File::open(path)?;
    let gz = GzDecoder::new(BufReader::with_capacity(256 * 1024, f));
    let mut r = CrcReader::new(gz);

    let mut magic = [0u8; 8];
    r.read_exact_crc(&mut magic)?;
    if magic != SPROF_MAGIC {
        return Err(SpurfowlError::InvalidDb(
            "invalid .sprof magic (expected SPURPR02)".into(),
        ));
    }
    let ver = r.read_u32()?;
    if !(2..=SPROF_VERSION).contains(&ver) {
        return Err(SpurfowlError::InvalidDb(format!(
            "unsupported .sprof version {ver}"
        )));
    }
    let meta = SprofMeta {
        flags: r.read_u32()?,
        sann_header_crc32: r.read_u32()?,
        sann_num_microbial_taxa: r.read_u32()?,
    };
    let idx_crc = r.read_u32()?;
    let idx_targets = r.read_u32()?;
    let idx_padded = r.read_u64()?;
    let idx_msi = r.read_u32()?;
    let hdr = idx.header();
    if idx_crc != hdr.header_crc32
        || idx_targets != hdr.num_targets
        || idx_padded != hdr.total_padded_bp
        || idx_msi != hdr.num_msi_loci
    {
        return Err(SpurfowlError::InvalidDb(
            ".sprof index fingerprint does not match the provided .sidx index".into(),
        ));
    }

    let num_chroms = idx.chroms().len() as u32;
    let num_targets = idx.targets().len();
    let expected_bg_tiles: usize = idx
        .targets()
        .iter()
        .map(|t| (t.seq_len as usize).div_ceil(BG_TILE_BP).max(1))
        .sum();

    // 1. target_depth (chunked little-endian bulk read)
    let dp_len = r.read_u64()? as usize;
    if dp_len != hdr.total_padded_bp as usize {
        return Err(SpurfowlError::InvalidDb("target_depth length mismatch".into()));
    }
    let mut target_depth = Vec::with_capacity(dp_len.min(MAX_PREALLOC));
    let mut depth_buf = [0u8; 8192];
    let mut rem = dp_len;
    while rem > 0 {
        let take = rem.min(4096);
        let bytes = &mut depth_buf[..take * 2];
        r.read_exact_crc(bytes)?;
        for pair in bytes.chunks_exact(2) {
            target_depth.push(u16::from_le_bytes([pair[0], pair[1]]));
        }
        rem -= take;
    }

    // 2. depth_overflow (bounded & keys validated < dp_len!)
    let ov_n = r.read_u32()? as usize;
    if ov_n > dp_len {
        return Err(SpurfowlError::InvalidDb("depth_overflow count exceeds padded_bp".into()));
    }
    let mut depth_overflow = FxHashMap::default();
    depth_overflow.reserve(ov_n.min(MAX_PREALLOC));
    for _ in 0..ov_n {
        let k = r.read_u64()? as usize;
        if k >= dp_len {
            return Err(SpurfowlError::InvalidDb("depth_overflow index out of bounds".into()));
        }
        let v = r.read_u32()?;
        depth_overflow.insert(k, v);
    }

    // 3. alt_obs
    let alt_n = r.read_u32()? as usize;
    if alt_n > MAX_ALT_ENTRIES {
        return Err(SpurfowlError::InvalidDb("alt_obs count exceeds safety limit".into()));
    }
    let mut alt_obs = FxHashMap::default();
    alt_obs.reserve(alt_n.min(MAX_PREALLOC));
    for _ in 0..alt_n {
        let k = r.read_u64()?;
        let (cid, _, _) = unpack_alt_key(k);
        if cid >= num_chroms {
            return Err(SpurfowlError::InvalidDb("alt_obs chrom_id out of bounds".into()));
        }
        let o = CompactAltObs {
            alt_fwd: r.read_u32()?,
            alt_rev: r.read_u32()?,
            alt_f1r2: r.read_u32()?,
            alt_f2r1: r.read_u32()?,
            bq_sum: r.read_u32()?,
            mapq_sum: r.read_u32()?,
            near_end_cnt: r.read_u32()?,
            clipped_cnt: r.read_u32()?,
        };
        alt_obs.insert(k, o);
    }

    // 4. bg_tiles & bg_tile_offsets (strictly validated against idx.targets()!)
    let bg_n = r.read_u32()? as usize;
    if bg_n != expected_bg_tiles {
        return Err(SpurfowlError::InvalidDb(format!(
            "bg_tiles length mismatch (expected {expected_bg_tiles}, got {bg_n})"
        )));
    }
    let mut bg_tiles = Vec::with_capacity(bg_n.min(MAX_PREALLOC));
    for _ in 0..bg_n {
        bg_tiles.push(BgTileCounts {
            fwd: r.read_u32()?,
            rev: r.read_u32()?,
            f1r2: r.read_u32()?,
            f2r1: r.read_u32()?,
        });
    }
    let bgo_n = r.read_u32()? as usize;
    if bgo_n != num_targets {
        return Err(SpurfowlError::InvalidDb("bg_tile_offsets length mismatch".into()));
    }
    let mut bg_tile_offsets = Vec::with_capacity(bgo_n.min(MAX_PREALLOC));
    for (ti, t) in idx.targets().iter().enumerate() {
        let off = r.read_u64()? as usize;
        let t_tiles = (t.seq_len as usize).div_ceil(BG_TILE_BP).max(1);
        let end = off
            .checked_add(t_tiles)
            .ok_or_else(|| SpurfowlError::InvalidDb("bg_tile_offset overflow".into()))?;
        if end > bg_n {
            return Err(SpurfowlError::InvalidDb(format!(
                "bg_tile_offset[{ti}]={off} exceeds bg_tiles len {bg_n}"
            )));
        }
        bg_tile_offsets.push(off);
    }

    // 5. target_read_counts & target_base_counts
    let trc_n = r.read_u32()? as usize;
    if trc_n != num_targets {
        return Err(SpurfowlError::InvalidDb("target_read_counts length mismatch".into()));
    }
    let mut target_read_counts = Vec::with_capacity(trc_n.min(MAX_PREALLOC));
    for _ in 0..trc_n {
        target_read_counts.push(r.read_u64()?);
    }
    let tbc_n = r.read_u32()? as usize;
    if tbc_n != num_targets {
        return Err(SpurfowlError::InvalidDb("target_base_counts length mismatch".into()));
    }
    let mut target_base_counts = Vec::with_capacity(tbc_n.min(MAX_PREALLOC));
    for _ in 0..tbc_n {
        target_base_counts.push(r.read_u64()?);
    }

    // 6. assembled_variants (strictly validated: chrom_id, target_id, non-empty alleles, finite lod!)
    let av_n = r.read_u32()? as usize;
    if av_n > MAX_ASSEMBLED {
        return Err(SpurfowlError::InvalidDb("assembled_variants count exceeds limit".into()));
    }
    let mut assembled_variants = Vec::with_capacity(av_n.min(MAX_PREALLOC));
    for _ in 0..av_n {
        let chrom_id = r.read_u32()?;
        let target_id = r.read_u32()?;
        let pos = r.read_u32()?;
        let ref_allele = r.read_bytes(16_384)?;
        let alt_allele = r.read_bytes(16_384)?;
        let alt_count = r.read_u32()?;
        let ref_count_local = r.read_u32()?;
        let alt_fwd = r.read_u32()?;
        let alt_rev = r.read_u32()?;
        let alt_f1r2 = r.read_u32()?;
        let alt_f2r1 = r.read_u32()?;
        let bq_sum = r.read_u64()?;
        let mapq_sum = r.read_u64()?;
        let haplotype_lod = r.read_f64()?;
        let is_itd = r.read_u8()? != 0;
        let (diploid_gt_code, diploid_gq, diploid_qual) = if ver >= 4 {
            let gt_code = r.read_u8()?;
            let gq = r.read_u16()?;
            let dq = r.read_f32()?;
            if !dq.is_finite() {
                return Err(SpurfowlError::InvalidDb(
                    "assembled variant has non-finite diploid_qual".into(),
                ));
            }
            (gt_code, gq, dq)
        } else {
            (0, 0, 0.0)
        };
        if chrom_id >= num_chroms || (target_id as usize) >= num_targets {
            return Err(SpurfowlError::InvalidDb("assembled variant chrom/target out of bounds".into()));
        }
        if ref_allele.is_empty() || alt_allele.is_empty() || !haplotype_lod.is_finite() {
            return Err(SpurfowlError::InvalidDb("assembled variant has empty allele or non-finite LOD".into()));
        }
        assembled_variants.push(AssembledVariant {
            chrom_id,
            target_id,
            pos,
            ref_allele,
            alt_allele,
            alt_count,
            ref_count_local,
            alt_fwd,
            alt_rev,
            alt_f1r2,
            alt_f2r1,
            bq_sum,
            mapq_sum,
            haplotype_lod,
            is_itd,
            diploid_gt_code,
            diploid_gq,
            diploid_qual,
        });
    }

    // 7. indel_hints
    let h_n = r.read_u32()? as usize;
    if h_n > MAX_HINTS {
        return Err(SpurfowlError::InvalidDb("indel_hints count exceeds limit".into()));
    }
    let mut indel_hints = FxHashMap::default();
    indel_hints.reserve(h_n.min(MAX_PREALLOC));
    for _ in 0..h_n {
        let cid = r.read_u32()?;
        if cid >= num_chroms {
            return Err(SpurfowlError::InvalidDb("indel_hints chrom_id out of bounds".into()));
        }
        let bin = r.read_u32()?;
        let delta = r.read_i16()?;
        let cnt = r.read_u32()?;
        indel_hints.insert((cid, bin, delta), cnt);
    }

    // 8. tracked_sites
    let ts_n = r.read_u32()? as usize;
    if ts_n > MAX_TRACKED {
        return Err(SpurfowlError::InvalidDb("tracked_sites count exceeds limit".into()));
    }
    let mut tracked_sites = FxHashMap::default();
    tracked_sites.reserve(ts_n.min(MAX_PREALLOC));
    for _ in 0..ts_n {
        let k = r.read_u64()?;
        let (cid, _) = unpack_genomic_key(k);
        if cid >= num_chroms {
            return Err(SpurfowlError::InvalidDb("tracked_sites chrom_id out of bounds".into()));
        }
        let rb = r.read_u8()?;
        let ab = r.read_u8()?;
        let c = TrackedSiteCounts {
            ref_cnt: r.read_u32()?,
            alt_cnt: r.read_u32()?,
            other_cnt: r.read_u32()?,
        };
        tracked_sites.insert(k, (rb, ab, c));
    }

    // 9. msi_counts
    let msi_n = r.read_u32()? as usize;
    if msi_n != hdr.num_msi_loci as usize {
        return Err(SpurfowlError::InvalidDb("msi_counts length mismatch".into()));
    }
    let mut msi_counts = Vec::with_capacity(msi_n.min(MAX_PREALLOC));
    for _ in 0..msi_n {
        let total_spanning = r.read_u32()?;
        let mut len_hist = [0u16; 65];
        for slot in &mut len_hist {
            *slot = r.read_u16()?;
        }
        msi_counts.push(MsiLocusCounts {
            len_hist,
            total_spanning,
        });
    }

    // 10. microbial_accum
    let unmapped_screened = r.read_u64()?;
    let tr_n = r.read_u32()? as usize;
    if tr_n > MAX_MICROBIAL_TAXA {
        return Err(SpurfowlError::InvalidDb("microbial taxon_reads exceeds limit".into()));
    }
    let mut taxon_reads = Vec::with_capacity(tr_n.min(MAX_PREALLOC));
    for _ in 0..tr_n {
        taxon_reads.push(r.read_u64()?);
    }
    let tuk_n = r.read_u32()? as usize;
    if tuk_n != tr_n {
        return Err(SpurfowlError::InvalidDb(
            "microbial taxon_unique_kmers length != taxon_reads length".into(),
        ));
    }
    let mut taxon_unique_kmers = Vec::with_capacity(tuk_n.min(MAX_PREALLOC));
    for _ in 0..tuk_n {
        let kn = r.read_u32()? as usize;
        if kn > MAX_MICROBIAL_KMERS_PER_TAXON {
            return Err(SpurfowlError::InvalidDb("microbial unique kmer count exceeds limit".into()));
        }
        let mut set = FxHashSet::default();
        set.reserve(kn.min(MAX_PREALLOC));
        for _ in 0..kn {
            set.insert(r.read_u32()?);
        }
        taxon_unique_kmers.push(set);
    }
    let mut shared_reads = [0u64; 4];
    for slot in &mut shared_reads {
        *slot = r.read_u64()?;
    }
    let mut shared_unique_kmers: [FxHashSet<u32>; 4] = std::array::from_fn(|_| FxHashSet::default());
    if ver >= 3 {
        for slot in &mut shared_unique_kmers {
            let kn = r.read_u32()? as usize;
            if kn > MAX_MICROBIAL_KMERS_PER_TAXON {
                return Err(SpurfowlError::InvalidDb(
                    "microbial shared unique kmer count exceeds limit".into(),
                ));
            }
            slot.reserve(kn.min(MAX_PREALLOC));
            for _ in 0..kn {
                slot.insert(r.read_u32()?);
            }
        }
    }

    // 11. StreamQcStats
    let total_fragments = r.read_u64()?;
    let total_reads = r.read_u64()?;
    let mapped_fragments = r.read_u64()?;
    let concordant_pairs = r.read_u64()?;
    let off_target_decoy_fragments = r.read_u64()?;
    let unmapped_fragments = r.read_u64()?;
    let duplicate_fragments = r.read_u64()?;
    let umi_tagged_fragments = r.read_u64()?;
    let (adapter_trimmed_fragments, polyg_trimmed_fragments) = if ver >= 3 {
        (r.read_u64()?, r.read_u64()?)
    } else {
        (0, 0)
    };
    let on_core_target_reads = r.read_u64()?;
    let on_padded_only_reads = r.read_u64()?;
    let low_mapq_reads = r.read_u64()?;
    let ih_n = r.read_u32()? as usize;
    if ih_n > 10_000 {
        return Err(SpurfowlError::InvalidDb("insert_hist length invalid".into()));
    }
    let mut insert_hist = Vec::with_capacity(ih_n);
    for _ in 0..ih_n {
        insert_hist.push(r.read_u64()?);
    }

    // 12. v5 additions: arena telemetry & sparse builtin_fp_counts (v2..v4 default cleanly)
    let (arena_evicted_tiles, arena_dropped_reads, builtin_fp_counts) = if ver >= 5 {
        let evicted = r.read_u64()?;
        let dropped = r.read_u64()?;
        let bfp_len = r.read_u32()? as usize;
        if bfp_len > 1_000_000 {
            return Err(SpurfowlError::InvalidDb(
                "builtin_fp_counts length exceeds limit".into(),
            ));
        }
        let bfp_nnz = r.read_u32()? as usize;
        if bfp_nnz > bfp_len {
            return Err(SpurfowlError::InvalidDb(
                "builtin_fp_counts nonzero count exceeds panel length".into(),
            ));
        }
        let mut bfp = vec![genomics_qc::fingerprint::SiteCounts::default(); bfp_len];
        for _ in 0..bfp_nnz {
            let si = r.read_u32()? as usize;
            let ref_fwd = r.read_u32()?;
            let ref_rev = r.read_u32()?;
            let alt_fwd = r.read_u32()?;
            let alt_rev = r.read_u32()?;
            if si >= bfp_len {
                return Err(SpurfowlError::InvalidDb(
                    "builtin_fp_counts site index out of range".into(),
                ));
            }
            bfp[si] = genomics_qc::fingerprint::SiteCounts {
                ref_fwd,
                ref_rev,
                alt_fwd,
                alt_rev,
            };
        }
        (evicted, dropped, bfp)
    } else {
        (0u64, 0u64, Vec::new())
    };

    r.verify_trailing_crc_and_eof()?;

    let mut microbial_accum = MicrobialAccum::new(taxon_reads.len());
    microbial_accum.unmapped_screened = unmapped_screened;
    microbial_accum.taxon_reads = taxon_reads;
    microbial_accum.taxon_unique_kmers = taxon_unique_kmers;
    microbial_accum.shared_reads = shared_reads;
    microbial_accum.shared_unique_kmers = shared_unique_kmers;

    Ok((
        ProfileResult {
            target_depth,
            depth_overflow,
            alt_obs,
            bg_tiles,
            bg_tile_offsets,
            target_read_counts,
            target_base_counts,
            assembled_variants,
            active_haplotypes: Vec::new(),
            indel_hints,
            tracked_sites,
            builtin_fp_counts,
            msi_counts,
            microbial_accum,
            qc: StreamQcStats {
                total_fragments,
                total_reads,
                mapped_fragments,
                concordant_pairs,
                off_target_decoy_fragments,
                unmapped_fragments,
                duplicate_fragments,
                umi_tagged_fragments,
                adapter_trimmed_fragments,
                polyg_trimmed_fragments,
                on_core_target_reads,
                on_padded_only_reads,
                low_mapq_reads,
                arena_evicted_tiles,
                arena_dropped_reads,
                insert_hist,
            },
        },
        meta,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::{build_index_from_memory, IndexBuildConfig, TargetIntervalInput};

    #[test]
    fn test_sprof_v3_roundtrip_preserves_trim_counters_and_shared_kmers() {
        let dir = tempfile::tempdir().unwrap();
        let sidx_path = dir.path().join("t.sidx");
        build_index_from_memory(
            &[("chr1".into(), vec![b'A'; 1000])],
            &[TargetIntervalInput {
                chrom: "chr1".into(),
                start_1based: 100,
                end_1based: 500,
                gene_name: "G1".into(),
            }],
            &sidx_path,
            &IndexBuildConfig {
                minimizer_k: 17,
                enable_decoys: false,
                ..IndexBuildConfig::default()
            },
        )
        .unwrap();
        let idx = MmapIndex::open(&sidx_path).unwrap();
        let mut ma = MicrobialAccum::new(1);
        ma.shared_reads[0] = 42;
        ma.shared_unique_kmers[0].insert(12345);
        ma.shared_unique_kmers[0].insert(67890);
        let prof = ProfileResult {
            target_depth: vec![17u16; idx.header().total_padded_bp as usize],
            depth_overflow: FxHashMap::default(),
            alt_obs: FxHashMap::default(),
            bg_tiles: vec![
                BgTileCounts::default();
                idx.targets()
                    .iter()
                    .map(|t| (t.seq_len as usize).div_ceil(BG_TILE_BP).max(1))
                    .sum()
            ],
            bg_tile_offsets: vec![0; idx.targets().len()],
            target_read_counts: vec![10; idx.targets().len()],
            target_base_counts: vec![1000; idx.targets().len()],
            assembled_variants: Vec::new(),
            active_haplotypes: Vec::new(),
            indel_hints: FxHashMap::default(),
            tracked_sites: FxHashMap::default(),
            builtin_fp_counts: {
                let mut v = vec![genomics_qc::fingerprint::SiteCounts::default(); 256];
                v[7] = genomics_qc::fingerprint::SiteCounts {
                    ref_fwd: 14,
                    ref_rev: 16,
                    alt_fwd: 0,
                    alt_rev: 0,
                };
                v[199] = genomics_qc::fingerprint::SiteCounts {
                    ref_fwd: 12,
                    ref_rev: 11,
                    alt_fwd: 13,
                    alt_rev: 14,
                };
                v
            },
            msi_counts: vec![MsiLocusCounts::default(); idx.msi_loci().len()],
            microbial_accum: ma,
            qc: StreamQcStats {
                total_fragments: 100,
                adapter_trimmed_fragments: 23,
                polyg_trimmed_fragments: 7,
                arena_evicted_tiles: 19,
                arena_dropped_reads: 347,
                insert_hist: vec![0; 10],
                ..StreamQcStats::default()
            },
        };
        let gp = dir.path().join("sample.sprof");
        write_sprof_with_meta(&gp, &idx, &prof, SprofMeta::default()).unwrap();
        let (loaded, _) = read_sprof_with_meta(&gp, &idx).unwrap();
        assert_eq!(loaded.qc.adapter_trimmed_fragments, 23);
        assert_eq!(loaded.qc.polyg_trimmed_fragments, 7);
        assert_eq!(loaded.qc.arena_evicted_tiles, 19);
        assert_eq!(loaded.qc.arena_dropped_reads, 347);
        assert_eq!(loaded.builtin_fp_counts.len(), 256);
        assert_eq!(loaded.builtin_fp_counts[7].ref_fwd, 14);
        assert_eq!(loaded.builtin_fp_counts[7].ref_rev, 16);
        assert_eq!(loaded.builtin_fp_counts[199].alt_fwd, 13);
        assert_eq!(loaded.builtin_fp_counts[199].alt_rev, 14);
        assert_eq!(loaded.microbial_accum.shared_reads[0], 42);
        assert_eq!(loaded.microbial_accum.shared_unique_kmers[0].len(), 2);
        assert_eq!(loaded.target_depth, prof.target_depth);
    }
}
