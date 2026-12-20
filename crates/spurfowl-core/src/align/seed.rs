//! L1-friendly open-addressing minimizer seeding and diagonal clustering across `.sidx`
//! padded targets (with inline 1-hit fast path) and competitive decoys, plus paired `R1 ∩ R2`
//! target intersection prioritization before extension.

use crate::index::format::find_in_bucket_idx;
use crate::index::{MmapIndex, PackedSeedHit};
use crate::seq::{extract_minimizers_into, Minimizer};

const INIT_TABLE_CAP: usize = 64;
const FIB_HASH_U64: u64 = 0x9E37_79B9_7F4A_7C15;
const EMPTY_KEY: u64 = u64::MAX;

/// One ranked candidate `(contig_id, is_rc, diag)` seed cluster.
#[derive(Copy, Clone, Debug)]
pub struct SeedCandidate {
    pub contig_id: u32,
    pub is_rc: bool,
    /// Representative anchor diagonal: `ref_pos as i32 - q_pos_oriented as i32`.
    pub diag: i32,
    /// Number of distinct minimizer hits supporting this cluster.
    pub hit_count: u16,
    /// True if any seed hit in this cluster differed in exact diagonal (suggesting an indel).
    pub has_diag_shift: bool,
    /// True if diagonal shift exceeds ±6 bp (requires ±24 bp wide Gotoh band immediately).
    pub need_wide_band: bool,
    /// True if paired `R1 ∩ R2` intersection confirmed a concordant mate on this chromosome.
    pub pair_boosted: bool,
}

#[derive(Copy, Clone)]
struct TableSlot {
    /// Packed `(contig_id: 24, is_rc: 1, diag_bucket: 32)` or `EMPTY_KEY`.
    key: u64,
    diag_min: i32,
    diag_max: i32,
    hit_count: u16,
    _pad: u16,
}

impl Default for TableSlot {
    fn default() -> Self {
        Self {
            key: EMPTY_KEY,
            diag_min: 0,
            diag_max: 0,
            hit_count: 0,
            _pad: 0,
        }
    }
}

/// L1-resident open-addressed seed-cluster aggregator (zero per-read heap allocations in steady state).
struct OpenSeedTable {
    slots: Vec<TableSlot>,
    used_indices: Vec<u32>,
    cap_mask: usize,
    last_key: u64,
    last_idx: usize,
}

impl Default for OpenSeedTable {
    fn default() -> Self {
        Self {
            slots: vec![TableSlot::default(); INIT_TABLE_CAP],
            used_indices: Vec::with_capacity(32),
            cap_mask: INIT_TABLE_CAP - 1,
            last_key: EMPTY_KEY,
            last_idx: 0,
        }
    }
}

impl OpenSeedTable {
    #[inline]
    fn clear(&mut self) {
        for &idx in &self.used_indices {
            self.slots[idx as usize].key = EMPTY_KEY;
        }
        self.used_indices.clear();
        self.last_key = EMPTY_KEY;
    }

    #[inline]
    fn grow(&mut self) {
        let new_cap = self.slots.len() * 2;
        let new_mask = new_cap - 1;
        let mut new_slots = vec![TableSlot::default(); new_cap];
        let mut new_used = Vec::with_capacity(self.used_indices.len());
        for &old_idx in &self.used_indices {
            let s = self.slots[old_idx as usize];
            let mut h = ((s.key.wrapping_mul(FIB_HASH_U64)) >> 32) as usize & new_mask;
            while new_slots[h].key != EMPTY_KEY {
                h = (h + 1) & new_mask;
            }
            new_slots[h] = s;
            new_used.push(h as u32);
        }
        self.slots = new_slots;
        self.used_indices = new_used;
        self.cap_mask = new_mask;
        self.last_key = EMPTY_KEY;
    }

    #[inline]
    fn insert_count(&mut self, contig_id: u32, is_rc: bool, diag: i32, count: u16) {
        if count == 0 {
            return;
        }
        let diag_bucket = ((diag >> 5) as u32) as u64;
        let key = ((contig_id as u64) << 33) | ((is_rc as u64) << 32) | diag_bucket;
        if (self.used_indices.len() + 1) * 2 > self.slots.len() {
            self.grow();
        }
        let mut idx = ((key.wrapping_mul(FIB_HASH_U64)) >> 32) as usize & self.cap_mask;
        loop {
            let slot = &mut self.slots[idx];
            if slot.key == EMPTY_KEY {
                slot.key = key;
                slot.diag_min = diag;
                slot.diag_max = diag;
                slot.hit_count = count;
                self.used_indices.push(idx as u32);
                self.last_key = key;
                self.last_idx = idx;
                return;
            }
            if slot.key == key {
                slot.hit_count = slot.hit_count.saturating_add(count);
                if diag < slot.diag_min {
                    slot.diag_min = diag;
                }
                if diag > slot.diag_max {
                    slot.diag_max = diag;
                }
                self.last_key = key;
                self.last_idx = idx;
                return;
            }
            idx = (idx + 1) & self.cap_mask;
        }
    }

    #[inline]
    fn insert(&mut self, contig_id: u32, is_rc: bool, diag: i32) -> u16 {
        // Bucket width = 32 bp (matches ±24 bp Gotoh band cleanly)
        let diag_bucket = ((diag >> 5) as u32) as u64;
        let key = ((contig_id as u64) << 33) | ((is_rc as u64) << 32) | diag_bucket;
        if key == self.last_key {
            let slot = &mut self.slots[self.last_idx];
            slot.hit_count = slot.hit_count.saturating_add(1);
            if diag < slot.diag_min {
                slot.diag_min = diag;
            }
            if diag > slot.diag_max {
                slot.diag_max = diag;
            }
            return slot.hit_count;
        }
        if (self.used_indices.len() + 1) * 2 > self.slots.len() {
            self.grow();
        }
        let mut idx = ((key.wrapping_mul(FIB_HASH_U64)) >> 32) as usize & self.cap_mask;
        loop {
            let slot = &mut self.slots[idx];
            if slot.key == EMPTY_KEY {
                slot.key = key;
                slot.diag_min = diag;
                slot.diag_max = diag;
                slot.hit_count = 1;
                self.used_indices.push(idx as u32);
                self.last_key = key;
                self.last_idx = idx;
                return 1;
            }
            if slot.key == key {
                slot.hit_count = slot.hit_count.saturating_add(1);
                if diag < slot.diag_min {
                    slot.diag_min = diag;
                }
                if diag > slot.diag_max {
                    slot.diag_max = diag;
                }
                self.last_key = key;
                self.last_idx = idx;
                return slot.hit_count;
            }
            idx = (idx + 1) & self.cap_mask;
        }
    }

    fn drain_ranked(&self, max_candidates: usize, out: &mut Vec<SeedCandidate>) {
        out.clear();
        if self.used_indices.is_empty() {
            return;
        }
        if self.used_indices.len() == 1 {
            let s = self.slots[self.used_indices[0] as usize];
            let contig_id = (s.key >> 33) as u32;
            let is_rc = ((s.key >> 32) & 1) != 0;
            let mid_diag = s.diag_min + (s.diag_max - s.diag_min) / 2;
            let diag_span = s.diag_max.saturating_sub(s.diag_min);
            out.push(SeedCandidate {
                contig_id,
                is_rc,
                diag: mid_diag,
                hit_count: s.hit_count,
                has_diag_shift: diag_span > 0,
                need_wide_band: diag_span > 6,
                pair_boosted: false,
            });
            return;
        }
        let mut max_hits = 0u16;
        if self.used_indices.len() > 32 {
            for &idx in &self.used_indices {
                let hc = self.slots[idx as usize].hit_count;
                if hc > max_hits {
                    max_hits = hc;
                }
            }
        }
        let min_keep: u16 = if max_hits >= 5 { 2 } else { 1 };
        out.reserve(self.used_indices.len().min(max_candidates * 2));
        for &idx in &self.used_indices {
            let s = self.slots[idx as usize];
            if s.hit_count < min_keep {
                continue;
            }
            let contig_id = (s.key >> 33) as u32;
            let is_rc = ((s.key >> 32) & 1) != 0;
            let mid_diag = s.diag_min + (s.diag_max - s.diag_min) / 2;
            let diag_span = s.diag_max.saturating_sub(s.diag_min);
            out.push(SeedCandidate {
                contig_id,
                is_rc,
                diag: mid_diag,
                hit_count: s.hit_count,
                has_diag_shift: diag_span > 0,
                need_wide_band: diag_span > 6,
                pair_boosted: false,
            });
        }
        // Merge adjacent 32-bp diagonal buckets on the same (contig_id, is_rc) within <= 24 bp
        if out.len() > 1 {
            out.sort_unstable_by_key(|c| (c.contig_id, c.is_rc, c.diag));
            let mut w = 0usize;
            for r in 1..out.len() {
                if out[r].contig_id == out[w].contig_id
                    && out[r].is_rc == out[w].is_rc
                    && (out[r].diag - out[w].diag) <= 24
                {
                    let span = (out[r].diag - out[w].diag).abs();
                    let total = out[w].hit_count.saturating_add(out[r].hit_count);
                    if out[r].hit_count > out[w].hit_count {
                        out[w].diag = out[r].diag;
                    }
                    out[w].hit_count = total;
                    out[w].has_diag_shift = true;
                    if span > 6 || out[r].need_wide_band {
                        out[w].need_wide_band = true;
                    }
                } else {
                    w += 1;
                    out[w] = out[r];
                }
            }
            out.truncate(w + 1);
        }

        out.sort_unstable_by(|a, b| {
            b.hit_count
                .cmp(&a.hit_count)
                .then_with(|| a.contig_id.cmp(&b.contig_id))
                .then_with(|| a.diag.cmp(&b.diag))
        });
        if out.len() > max_candidates {
            out.truncate(max_candidates);
        }
    }
}

/// Reusable per-thread L1-friendly seeding buffers (zero heap allocation in steady state).
#[derive(Default)]
pub struct SeedScratch {
    pub mins: Vec<Minimizer>,
    table: OpenSeedTable,
    pub target_candidates: Vec<SeedCandidate>,
    pub decoy_candidates: Vec<SeedCandidate>,
    pub saw_decoy_collision: bool,
    pub decoy_collision_hits: u16,
    pub unique_inline_only: bool,
    /// Bitmask over `mins[0..64]`: bit `i` is cleared (`0`) ONLY when `mins[i]` matched a target
    /// slot with `!slot.has_decoy()`, proving `mins[i]` is absent from `decoy_min_keys`.
    pub decoy_possible_mask: u64,
}

impl SeedScratch {
    pub fn clear(&mut self) {
        self.mins.clear();
        self.table.clear();
        self.target_candidates.clear();
        self.decoy_candidates.clear();
        self.saw_decoy_collision = false;
        self.decoy_collision_hits = 0;
        self.unique_inline_only = true;
        self.decoy_possible_mask = u64::MAX;
    }
}

#[inline]
fn record_hit_into_table(
    table: &mut OpenSeedTable,
    p: PackedSeedHit,
    m: Minimizer,
    read_len: i32,
    k: i32,
) -> u16 {
    let read_is_rc = m.is_rc ^ p.is_rc();
    let q_pos = if !read_is_rc {
        m.pos as i32
    } else {
        read_len - (m.pos as i32) - k
    };
    let diag = (p.local_offset() as i32) - q_pos;
    table.insert(p.contig_id(), read_is_rc, diag)
}

/// Unique clean-read target lock returned by Pass 1 (even minimizers) of strided 2-pass seeding.
/// Guarantees every matched even minimizer across the full read was unique inline (`!is_multi`),
/// carried zero decoy collisions (`!has_decoy`), and landed on the exact same `(contig_id, is_rc, diag)`.
#[derive(Copy, Clone, Debug)]
pub struct FastSeedLock {
    pub contig_id: u32,
    pub is_rc: bool,
    pub diag: i32,
    pub even_hits: u16,
}

#[inline]
fn lookup_target_min_indices(
    idx: &MmapIndex,
    read_len: i32,
    start_idx: usize,
    step: usize,
    scratch: &mut SeedScratch,
) {
    let k_i32 = idx.header().minimizer_k as i32;
    let t = idx.target_minimizer_tables();
    let (bits, offsets, keys, slots, all_postings) =
        (t.bucket_bits, t.offsets, t.keys, t.slots, t.postings);
    let mask = (1u64 << bits) - 1;
    let mut ranges = [(0usize, 0usize, 0u32); 64];
    let mut matched = [u32::MAX; 64];
    let mut batch_mins = [Minimizer { hash: 0, pos: 0, is_rc: false }; 64];
    let mut batch_idx = [0usize; 64];
    let total = scratch.mins.len();
    let mut cursor = start_idx;

    while cursor < total {
        let mut clen = 0usize;
        while cursor < total && clen < 64 {
            let m = scratch.mins[cursor];
            batch_mins[clen] = m;
            batch_idx[clen] = cursor;
            let b_idx = (m.hash & mask) as usize;
            let key_lo = (m.hash >> bits) as u32;
            ranges[clen] = (offsets[b_idx] as usize, offsets[b_idx + 1] as usize, key_lo);
            clen += 1;
            cursor += step;
        }
        for i in 0..clen {
            let (s, e, key_lo) = ranges[i];
            matched[i] = if s == e {
                u32::MAX
            } else if let Some(rel) = find_in_bucket_idx(&keys[s..e], key_lo) {
                (s + rel) as u32
            } else {
                u32::MAX
            };
        }
        for i in 0..clen {
            let slot_idx = matched[i];
            if slot_idx == u32::MAX {
                continue;
            }
            let m = batch_mins[i];
            let slot = slots[slot_idx as usize];
            if slot.has_decoy() {
                scratch.saw_decoy_collision = true;
                scratch.decoy_collision_hits = scratch.decoy_collision_hits.saturating_add(1);
            } else if batch_idx[i] < 64 {
                scratch.decoy_possible_mask &= !(1u64 << batch_idx[i]);
            }
            if !slot.is_multi() {
                record_hit_into_table(
                    &mut scratch.table,
                    slot.inline_hit(),
                    m,
                    read_len,
                    k_i32,
                );
            } else {
                scratch.unique_inline_only = false;
                let (ps, pe) = slot.multi_range();
                for &p in &all_postings[ps..pe] {
                    record_hit_into_table(&mut scratch.table, p, m, read_len, k_i32);
                }
            }
        }
    }
}

#[inline]
fn lookup_target_non_stride3(idx: &MmapIndex, read_len: i32, scratch: &mut SeedScratch) {
    let k_i32 = idx.header().minimizer_k as i32;
    let t = idx.target_minimizer_tables();
    let (bits, offsets, keys, slots, all_postings) =
        (t.bucket_bits, t.offsets, t.keys, t.slots, t.postings);
    let mask = (1u64 << bits) - 1;
    let mut ranges = [(0usize, 0usize, 0u32); 64];
    let mut matched = [u32::MAX; 64];
    let mut batch_mins = [Minimizer { hash: 0, pos: 0, is_rc: false }; 64];
    let mut batch_idx = [0usize; 64];
    let total = scratch.mins.len();
    let mut cursor = 1usize;

    while cursor < total {
        let mut clen = 0usize;
        while cursor < total && clen < 64 {
            let m = scratch.mins[cursor];
            batch_mins[clen] = m;
            batch_idx[clen] = cursor;
            let b_idx = (m.hash & mask) as usize;
            let key_lo = (m.hash >> bits) as u32;
            ranges[clen] = (offsets[b_idx] as usize, offsets[b_idx + 1] as usize, key_lo);
            clen += 1;
            // Visit indices 1, 2, 4, 5, 7, 8, ... (everything not divisible by 3).
            cursor += if (cursor % 3) == 1 { 1 } else { 2 };
        }
        for i in 0..clen {
            let (s, e, key_lo) = ranges[i];
            matched[i] = if s == e {
                u32::MAX
            } else if let Some(rel) = find_in_bucket_idx(&keys[s..e], key_lo) {
                (s + rel) as u32
            } else {
                u32::MAX
            };
        }
        for i in 0..clen {
            let slot_idx = matched[i];
            if slot_idx == u32::MAX {
                continue;
            }
            let m = batch_mins[i];
            let slot = slots[slot_idx as usize];
            if slot.has_decoy() {
                scratch.saw_decoy_collision = true;
                scratch.decoy_collision_hits = scratch.decoy_collision_hits.saturating_add(1);
            } else if batch_idx[i] < 64 {
                scratch.decoy_possible_mask &= !(1u64 << batch_idx[i]);
            }
            if !slot.is_multi() {
                record_hit_into_table(
                    &mut scratch.table,
                    slot.inline_hit(),
                    m,
                    read_len,
                    k_i32,
                );
            } else {
                scratch.unique_inline_only = false;
                let (ps, pe) = slot.multi_range();
                for &p in &all_postings[ps..pe] {
                    record_hit_into_table(&mut scratch.table, p, m, read_len, k_i32);
                }
            }
        }
    }
}

/// Strided 2-pass minimizer seeding:
/// - **Pass 1 (`step = 3`: minimizers `0, 3, 6, ...`)**: probes one-third of minimizers evenly
///   across the full read (~10 on 150-bp reads). When every matched Pass-1 minimizer is unique
///   inline (`!is_multi`), has zero decoy collisions, and agrees on a single exact
///   `(contig_id, is_rc, diag)` with `>= 6` hits (`>= mins.len()/5`), returns `Some(FastSeedLock)`
///   directly without touching `OpenSeedTable` or the remaining minimizers!
/// - **Pass 2 (`i % 3 != 0`)**: runs automatically whenever Pass 1 does not uniquely lock a clean
///   target, producing full 100%-exact `target_candidates` for every paralogous, decoy-colliding,
///   indel, clipped, or off-target read.
pub fn collect_target_seeds_strided(
    idx: &MmapIndex,
    fwd_seq: &[u8],
    max_candidates: usize,
    scratch: &mut SeedScratch,
) -> Option<FastSeedLock> {
    scratch.clear();
    let hdr = idx.header();
    let k = hdr.minimizer_k as usize;
    let w = hdr.minimizer_w as usize;
    let hash_bits = hdr.hash_bits as u32;
    let read_len = fwd_seq.len() as i32;

    if fwd_seq.len() < k {
        return None;
    }

    extract_minimizers_into(fwd_seq, k, w, hash_bits, &mut scratch.mins);
    let n_mins = scratch.mins.len();
    if n_mins == 0 {
        return None;
    }
    if !(18..=192).contains(&n_mins) {
        lookup_target_min_indices(idx, read_len, 0, 1, scratch);
        scratch.table.drain_ranked(max_candidates, &mut scratch.target_candidates);
        return None;
    }

    let k_i32 = k as i32;
    let t = idx.target_minimizer_tables();
    let (bits, offsets, keys, slots, all_postings) =
        (t.bucket_bits, t.offsets, t.keys, t.slots, t.postings);
    let mask = (1u64 << bits) - 1;
    let mut ranges = [(0usize, 0usize, 0u32); 64];
    let mut matched = [u32::MAX; 64];
    let mut p1_mins = [Minimizer { hash: 0, pos: 0, is_rc: false }; 64];

    // Pass 1: every 3rd minimizer (0, 3, 6, ...)
    let mut clen = 0usize;
    let mut idx_m = 0usize;
    while idx_m < n_mins {
        let m = scratch.mins[idx_m];
        p1_mins[clen] = m;
        let b_idx = (m.hash & mask) as usize;
        let key_lo = (m.hash >> bits) as u32;
        ranges[clen] = (offsets[b_idx] as usize, offsets[b_idx + 1] as usize, key_lo);
        clen += 1;
        idx_m += 3;
    }
    for i in 0..clen {
        let (s, e, key_lo) = ranges[i];
        matched[i] = if s == e {
            u32::MAX
        } else if let Some(rel) = find_in_bucket_idx(&keys[s..e], key_lo) {
            (s + rel) as u32
        } else {
            u32::MAX
        };
    }

    let mut fast_ok = true;
    let mut single_contig = 0u32;
    let mut single_is_rc = false;
    let mut single_diag = 0i32;
    let mut single_hits = 0u16;

    for i in 0..clen {
        let slot_idx = matched[i];
        if slot_idx == u32::MAX {
            continue;
        }
        let slot = slots[slot_idx as usize];
        if slot.has_decoy() || slot.is_multi() {
            fast_ok = false;
            break;
        }
        let p = slot.inline_hit();
        let m = p1_mins[i];
        let read_is_rc = m.is_rc ^ p.is_rc();
        let q_pos = if !read_is_rc {
            m.pos as i32
        } else {
            read_len - (m.pos as i32) - k_i32
        };
        let diag = (p.local_offset() as i32) - q_pos;
        if single_hits == 0 {
            single_contig = p.contig_id();
            single_is_rc = read_is_rc;
            single_diag = diag;
            single_hits = 1;
        } else if p.contig_id() == single_contig
            && read_is_rc == single_is_rc
            && diag == single_diag
        {
            single_hits = single_hits.saturating_add(1);
        } else {
            fast_ok = false;
            break;
        }
    }

    if fast_ok && single_hits >= 6 && (single_hits as usize) * 5 >= n_mins {
        scratch.target_candidates.push(SeedCandidate {
            contig_id: single_contig,
            is_rc: single_is_rc,
            diag: single_diag,
            hit_count: single_hits,
            has_diag_shift: false,
            need_wide_band: false,
            pair_boosted: false,
        });
        return Some(FastSeedLock {
            contig_id: single_contig,
            is_rc: single_is_rc,
            diag: single_diag,
            even_hits: single_hits,
        });
    }

    // Pass 1 did not uniquely lock: commit already-resolved Pass-1 slots to `OpenSeedTable` (zero
    // redundant DRAM lookups) and complete Pass 2 on remaining minimizers (`i % 3 != 0`).
    for i in 0..clen {
        let slot_idx = matched[i];
        if slot_idx == u32::MAX {
            continue;
        }
        let m = p1_mins[i];
        let slot = slots[slot_idx as usize];
        let orig_mi = i * 3;
        if slot.has_decoy() {
            scratch.saw_decoy_collision = true;
            scratch.decoy_collision_hits = scratch.decoy_collision_hits.saturating_add(1);
        } else if orig_mi < 64 {
            scratch.decoy_possible_mask &= !(1u64 << orig_mi);
        }
        if !slot.is_multi() {
            record_hit_into_table(
                &mut scratch.table,
                slot.inline_hit(),
                m,
                read_len,
                k_i32,
            );
        } else {
            scratch.unique_inline_only = false;
            let (ps, pe) = slot.multi_range();
            for &p in &all_postings[ps..pe] {
                record_hit_into_table(&mut scratch.table, p, m, read_len, k_i32);
            }
        }
    }
    lookup_target_non_stride3(idx, read_len, scratch);
    scratch.table.drain_ranked(max_candidates, &mut scratch.target_candidates);
    None
}

/// Complete Pass 2 (`i % 3 != 0`) after a `FastSeedLock` declined direct clean verification.
pub fn finish_target_seeds_from_fast_lock(
    idx: &MmapIndex,
    read_len: usize,
    max_candidates: usize,
    lock: FastSeedLock,
    scratch: &mut SeedScratch,
) {
    scratch.table.insert_count(lock.contig_id, lock.is_rc, lock.diag, lock.even_hits);
    lookup_target_non_stride3(idx, read_len as i32, scratch);
    scratch.table.drain_ranked(max_candidates, &mut scratch.target_candidates);
}

/// Extract minimizers from `fwd_seq` and cluster target seed hits via L1 open-addressing table.
pub fn collect_target_seeds(
    idx: &MmapIndex,
    fwd_seq: &[u8],
    max_candidates: usize,
    scratch: &mut SeedScratch,
) {
    scratch.clear();
    let hdr = idx.header();
    let k = hdr.minimizer_k as usize;
    let w = hdr.minimizer_w as usize;
    let hash_bits = hdr.hash_bits as u32;
    let read_len = fwd_seq.len() as i32;

    if fwd_seq.len() < k {
        return;
    }

    extract_minimizers_into(fwd_seq, k, w, hash_bits, &mut scratch.mins);
    if scratch.mins.is_empty() {
        return;
    }

    lookup_target_min_indices(idx, read_len, 0, 1, scratch);
    scratch.table.drain_ranked(max_candidates, &mut scratch.target_candidates);
}

/// Prioritize `R1 ∩ R2` concordant target intersections BEFORE expensive extension!
/// Any candidate on `R1` whose `(chrom_id, opposite_strand)` has a mate candidate on `R2`
/// within `max_insert_size + 400 bp` is promoted to the front of both candidate lists.
/// Returns `true` if at least one concordant pair intersection was found.
pub fn boost_paired_target_intersection(
    idx: &MmapIndex,
    s1: &mut SeedScratch,
    s2: &mut SeedScratch,
    max_insert_size: u32,
) -> bool {
    if s1.target_candidates.is_empty() || s2.target_candidates.is_empty() {
        return false;
    }
    let targets = idx.targets();
    let span_lim = max_insert_size.saturating_add(400);
    let mut any_boost = false;

    for c1 in &mut s1.target_candidates {
        let t1 = &targets[c1.contig_id as usize];
        let pos1 = (t1.padded_start as i64 + c1.diag as i64).max(0) as u32;
        for c2 in &mut s2.target_candidates {
            if c1.is_rc == c2.is_rc {
                continue;
            }
            let t2 = &targets[c2.contig_id as usize];
            if t1.chrom_id != t2.chrom_id {
                continue;
            }
            let pos2 = (t2.padded_start as i64 + c2.diag as i64).max(0) as u32;
            if pos1.abs_diff(pos2) <= span_lim {
                c1.pair_boosted = true;
                c2.pair_boosted = true;
                any_boost = true;
            }
        }
    }

    if any_boost {
        s1.target_candidates.sort_unstable_by(|a, b| {
            b.pair_boosted
                .cmp(&a.pair_boosted)
                .then_with(|| b.hit_count.cmp(&a.hit_count))
                .then_with(|| a.contig_id.cmp(&b.contig_id))
        });
        s2.target_candidates.sort_unstable_by(|a, b| {
            b.pair_boosted
                .cmp(&a.pair_boosted)
                .then_with(|| b.hit_count.cmp(&a.hit_count))
                .then_with(|| a.contig_id.cmp(&b.contig_id))
        });
    }
    any_boost
}

/// Collect and cluster competitive decoy seed hits using the already-extracted `scratch.mins`.
pub fn collect_decoy_seeds(
    idx: &MmapIndex,
    read_len: usize,
    max_candidates: usize,
    scratch: &mut SeedScratch,
) {
    scratch.table.clear();
    scratch.decoy_candidates.clear();
    if idx.decoys().is_empty() || scratch.mins.is_empty() {
        return;
    }
    let k_i32 = idx.header().minimizer_k as i32;
    let rlen = read_len as i32;
    let t = idx.decoy_minimizer_tables();
    let (bits, offsets, keys, slots, all_postings, bloom) =
        (t.bucket_bits, t.offsets, t.keys, t.slots, t.postings, t.bloom);
    let mask = (1u64 << bits) - 1;
    let mut ranges = [(0usize, 0usize, 0u32); 64];
    let mut matched = [u32::MAX; 64];

    let n_mins = scratch.mins.len();
    if n_mins <= 64 {
        let valid_bits = if n_mins == 64 {
            u64::MAX
        } else {
            (1u64 << n_mins) - 1
        };
        let mut active = scratch.decoy_possible_mask & valid_bits;
        if active == 0 {
            return;
        }
        let mut active_mins = [Minimizer { hash: 0, pos: 0, is_rc: false }; 64];
        let mut clen = 0usize;
        while active != 0 {
            let mi = active.trailing_zeros() as usize;
            active &= active - 1;
            let m = scratch.mins[mi];
            active_mins[clen] = m;
            if !bloom.may_contain(m.hash) {
                ranges[clen] = (0, 0, 0);
            } else {
                let b_idx = (m.hash & mask) as usize;
                let key_lo = (m.hash >> bits) as u32;
                ranges[clen] = (offsets[b_idx] as usize, offsets[b_idx + 1] as usize, key_lo);
            }
            clen += 1;
        }
        for i in 0..clen {
            let (s, e, key_lo) = ranges[i];
            matched[i] = if s == e {
                u32::MAX
            } else if let Some(rel) = find_in_bucket_idx(&keys[s..e], key_lo) {
                (s + rel) as u32
            } else {
                u32::MAX
            };
        }
        for i in 0..clen {
            let slot_idx = matched[i];
            if slot_idx == u32::MAX {
                continue;
            }
            let m = active_mins[i];
            let slot = slots[slot_idx as usize];
            if !slot.is_multi() {
                record_hit_into_table(
                    &mut scratch.table,
                    slot.inline_hit(),
                    m,
                    rlen,
                    k_i32,
                );
            } else {
                let (ps, pe) = slot.multi_range();
                for &p in &all_postings[ps..pe] {
                    record_hit_into_table(&mut scratch.table, p, m, rlen, k_i32);
                }
            }
        }
        scratch.table.drain_ranked(max_candidates, &mut scratch.decoy_candidates);
        return;
    }

    for chunk in scratch.mins.chunks(64) {
        let clen = chunk.len();
        for (i, &m) in chunk.iter().enumerate() {
            if !bloom.may_contain(m.hash) {
                ranges[i] = (0, 0, 0);
                continue;
            }
            let b_idx = (m.hash & mask) as usize;
            let key_lo = (m.hash >> bits) as u32;
            ranges[i] = (offsets[b_idx] as usize, offsets[b_idx + 1] as usize, key_lo);
        }
        for i in 0..clen {
            let (s, e, key_lo) = ranges[i];
            matched[i] = if s == e {
                u32::MAX
            } else if let Some(rel) = find_in_bucket_idx(&keys[s..e], key_lo) {
                (s + rel) as u32
            } else {
                u32::MAX
            };
        }
        for (i, &m) in chunk.iter().enumerate() {
            let slot_idx = matched[i];
            if slot_idx == u32::MAX {
                continue;
            }
            let slot = slots[slot_idx as usize];
            if !slot.is_multi() {
                record_hit_into_table(
                    &mut scratch.table,
                    slot.inline_hit(),
                    m,
                    rlen,
                    k_i32,
                );
            } else {
                let (ps, pe) = slot.multi_range();
                for &p in &all_postings[ps..pe] {
                    record_hit_into_table(&mut scratch.table, p, m, rlen, k_i32);
                }
            }
        }
    }

    scratch.table.drain_ranked(max_candidates, &mut scratch.decoy_candidates);
}

/// Fast short-circuit check for off-target reads (0 target hits): returns `true` as soon as
/// any decoy diagonal cluster reaches `>= min_hits`, skipping remaining minimizer lookups and
/// avoiding `drain_ranked` sorting whenever possible.
pub fn has_decoy_seed_cluster(
    idx: &MmapIndex,
    read_len: usize,
    min_hits: u16,
    scratch: &mut SeedScratch,
) -> bool {
    scratch.table.clear();
    scratch.decoy_candidates.clear();
    if idx.decoys().is_empty() || scratch.mins.is_empty() || min_hits == 0 {
        return false;
    }
    let k_i32 = idx.header().minimizer_k as i32;
    let rlen = read_len as i32;
    let t = idx.decoy_minimizer_tables();
    let (bits, offsets, keys, slots, all_postings, bloom) =
        (t.bucket_bits, t.offsets, t.keys, t.slots, t.postings, t.bloom);
    let mask = (1u64 << bits) - 1;
    let total_mins = scratch.mins.len();
    let mut matched_mins = 0usize;
    let mut processed = 0usize;
    let mut ranges = [(0usize, 0usize, 0u32); 8];

    for chunk in scratch.mins.chunks(8) {
        for (i, &m) in chunk.iter().enumerate() {
            if !bloom.may_contain(m.hash) {
                ranges[i] = (0, 0, 0);
                continue;
            }
            let b_idx = (m.hash & mask) as usize;
            let key_lo = (m.hash >> bits) as u32;
            ranges[i] = (offsets[b_idx] as usize, offsets[b_idx + 1] as usize, key_lo);
        }
        for (i, &m) in chunk.iter().enumerate() {
            processed += 1;
            let (s, e, key_lo) = ranges[i];
            if s == e {
                if matched_mins + (total_mins - processed) < min_hits as usize {
                    return false;
                }
                continue;
            }
            if let Some(rel) = find_in_bucket_idx(&keys[s..e], key_lo) {
                matched_mins += 1;
                let slot = slots[s + rel];
                if !slot.is_multi() {
                    if record_hit_into_table(
                        &mut scratch.table,
                        slot.inline_hit(),
                        m,
                        rlen,
                        k_i32,
                    ) >= min_hits
                    {
                        return true;
                    }
                } else {
                    let (ps, pe) = slot.multi_range();
                    for &p in &all_postings[ps..pe] {
                        if record_hit_into_table(&mut scratch.table, p, m, rlen, k_i32) >= min_hits
                        {
                            return true;
                        }
                    }
                }
            }
            if matched_mins + (total_mins - processed) < min_hits as usize {
                return false;
            }
        }
    }

    if matched_mins < min_hits as usize {
        return false;
    }
    // Only run bucket-boundary merge if `>= min_hits` minimizers hit decoys without a single
    // bucket reaching `min_hits` (handles clusters straddling a 32-bp bucket edge).
    scratch.table.drain_ranked(1, &mut scratch.decoy_candidates);
    scratch
        .decoy_candidates
        .first()
        .is_some_and(|c| c.hit_count >= min_hits)
}

/// Prioritize concordant `R1 ∩ R2` decoy pairs (same `decoy_id`, opposite strands, within
/// `max_insert_size + 400 bp`) BEFORE running decoy extension!
pub fn boost_paired_decoy_intersection(
    s1: &mut SeedScratch,
    s2: &mut SeedScratch,
    max_insert_size: u32,
) {
    if s1.decoy_candidates.is_empty() || s2.decoy_candidates.is_empty() {
        return;
    }
    let span_lim = max_insert_size.saturating_add(400);
    let mut any_boost = false;
    for c1 in &mut s1.decoy_candidates {
        for c2 in &mut s2.decoy_candidates {
            if c1.contig_id == c2.contig_id
                && c1.is_rc != c2.is_rc
                && c1.diag.abs_diff(c2.diag) <= span_lim
                && c1.hit_count.saturating_add(c2.hit_count) >= 4
            {
                c1.pair_boosted = true;
                c2.pair_boosted = true;
                any_boost = true;
            }
        }
    }
    if any_boost {
        s1.decoy_candidates.sort_unstable_by(|a, b| {
            b.pair_boosted
                .cmp(&a.pair_boosted)
                .then_with(|| b.hit_count.cmp(&a.hit_count))
                .then_with(|| a.contig_id.cmp(&b.contig_id))
        });
        s2.decoy_candidates.sort_unstable_by(|a, b| {
            b.pair_boosted
                .cmp(&a.pair_boosted)
                .then_with(|| b.hit_count.cmp(&a.hit_count))
                .then_with(|| a.contig_id.cmp(&b.contig_id))
        });
    }
}
