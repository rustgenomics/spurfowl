//! Two-stage DNA linear extension:
//! 1. Fast ungapped extension for clean/low-mismatch WES reads (zero DP overhead).
//! 2. SIMD-friendly `i16` stack-banded Gotoh affine-gap DP (`const HAS_N: bool` specialization +
//!    self-padded Kogge-Stone `g1/g2/g4/g8` horizontal `E` prefix-max, zero per-call heap
//!    allocations) with clean CIGAR traceback (no leading `D`/`I` after `S`).
//! 3. Paired `R1 ∩ R2` target intersection prioritization before extension.
//! 4. **Concordant** whole-genome competitive decoy pairing (`decoy_id_1 == decoy_id_2`, FR
//!    within `max_insert_size`) + calibrated MAPQ (`AS1` vs `AS2`).
//! 5. Strict FR inward orientation check (rejects RF outie pairs) & cross-target mate rescue.

use crate::align::seed::{
    boost_paired_decoy_intersection, boost_paired_target_intersection, collect_decoy_seeds,
    collect_target_seeds_strided, finish_target_seeds_from_fast_lock, has_decoy_seed_cluster,
    FastSeedLock, SeedCandidate, SeedScratch,
};
use crate::align::{
    compute_mapq, AlignConfig, CigarOp, PairedAlignOutcome, ReadAlignment, SingleAlignOutcome,
};
use crate::index::MmapIndex;
use crate::seq::{append_normalized, append_revcomp_normalized};
use genomics_core::gotoh::{
    extend_banded_gotoh as core_extend_banded_gotoh, extend_ungapped_ascii, GotohScratch, LinearHit,
};
use genomics_core::seq::{is_clean_upper_acgt, revcomp_clean_upper_acgt_into};
use smallvec::{smallvec, SmallVec};

/// Reusable per-thread scratch space for alignment (zero per-read heap allocations).
pub struct AlignScratch {
    pub seed_r1: SeedScratch,
    pub seed_r2: SeedScratch,
    pub r1_fwd: Vec<u8>,
    pub r1_rc: Vec<u8>,
    pub r2_fwd: Vec<u8>,
    pub r2_rc: Vec<u8>,
    pub ref_buf: Vec<u8>,
    pub gotoh: GotohScratch,
}

impl AlignScratch {
    pub fn new() -> Self {
        Self {
            seed_r1: SeedScratch::default(),
            seed_r2: SeedScratch::default(),
            r1_fwd: Vec::with_capacity(256),
            r1_rc: Vec::with_capacity(256),
            r2_fwd: Vec::with_capacity(256),
            r2_rc: Vec::with_capacity(256),
            ref_buf: Vec::with_capacity(512),
            gotoh: GotohScratch::new(),
        }
    }
}

impl Default for AlignScratch {
    fn default() -> Self {
        Self::new()
    }
}

#[derive(Copy, Clone, Debug)]
struct DecoyScoredHit {
    decoy_id: u32,
    local_start: u32,
    ref_len: u32,
    is_rc: bool,
    score: i32,
}

#[inline]
fn extend_ungapped(q: &[u8], r: &[u8], q_in_r: i32, cfg: &AlignConfig) -> Option<LinearHit> {
    let gcfg = cfg.to_gotoh_config();
    extend_ungapped_ascii(q, r, q_in_r, &gcfg)
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn extend_banded_gotoh(
    q: &[u8],
    r: &[u8],
    diag_offset: i32,
    need_wide_band: bool,
    score_only: bool,
    min_score: i32,
    cfg: &AlignConfig,
    gotoh: &mut GotohScratch,
) -> Option<LinearHit> {
    let gcfg = cfg.to_gotoh_config();
    core_extend_banded_gotoh(
        q,
        r,
        diag_offset,
        need_wide_band,
        score_only,
        min_score,
        &gcfg,
        gotoh,
    )
}

/// Returns `true` if a clipped tail is clearly non-genomic adapter read-through, NovaSeq poly-G/poly-C,
/// or long enough (`>= 26 bp = k + w - 1`) that a genuine indel would have triggered a shifted minimizer.
#[inline]
fn is_non_indel_clip_tail(tail: &[u8]) -> bool {
    let n = tail.len();
    if n == 0 {
        return true;
    }
    if n >= 26 {
        return true;
    }
    let g_cnt = tail.iter().filter(|&&b| b == b'G').count();
    let c_cnt = tail.iter().filter(|&&b| b == b'C').count();
    if n >= 6 && (g_cnt * 4 >= n * 3 || c_cnt * 4 >= n * 3) {
        return true;
    }
    if n >= 8
        && (memchr::memmem::find(tail, b"AGATCGGA").is_some()
            || memchr::memmem::find(tail, b"TCCGATCT").is_some()
            || memchr::memmem::find(tail, b"CTGTCTCT").is_some()
            || memchr::memmem::find(tail, b"AGAGACAG").is_some())
    {
        return true;
    }
    false
}


/// Word-wise 8-byte `u64` XOR fast check for clean full-length `<= 2`-mismatch ungapped alignments
/// (provably optimal when `q` is clean uppercase ACGT and `r` has no `'N'` in the aligned span).
/// Returns `Some(mismatches)` if `mismatches <= max_mm` and no `'N'` was seen in `r`, else `None`.
#[inline]
fn count_mismatches_u64_capped(q: &[u8], r: &[u8], max_mm: u16) -> Option<u16> {
    let n = q.len();
    debug_assert_eq!(n, r.len());
    let mut mm = 0u16;
    let mut i = 0usize;
    while i + 8 <= n {
        let wq = u64::from_le_bytes([
            q[i],
            q[i + 1],
            q[i + 2],
            q[i + 3],
            q[i + 4],
            q[i + 5],
            q[i + 6],
            q[i + 7],
        ]);
        let wr = u64::from_le_bytes([
            r[i],
            r[i + 1],
            r[i + 2],
            r[i + 3],
            r[i + 4],
            r[i + 5],
            r[i + 6],
            r[i + 7],
        ]);
        let mut diff = wq ^ wr;
        while diff != 0 {
            let lane = (diff.trailing_zeros() >> 3) as usize;
            diff &= !(0xFFu64 << (lane * 8));
            if r[i + lane] == b'N' {
                return None;
            }
            mm += 1;
            if mm > max_mm {
                return None;
            }
        }
        i += 8;
    }
    while i < n {
        if q[i] != r[i] {
            if r[i] == b'N' {
                return None;
            }
            mm += 1;
            if mm > max_mm {
                return None;
            }
        }
        i += 1;
    }
    Some(mm)
}

/// Fast 5-bp exact k-mer anchor pre-screen for `±24 bp` wide-band Gotoh retries:
/// to overcome the `-6 - g` (`g >= 9`) gap penalty over `-5` soft-clipping, a clipped tail must
/// share at least one exact 5-bp anchor in the adjacent `±28 bp` reference window.
#[inline]
fn has_5bp_anchor_in_window(tail: &[u8], ref_win: &[u8]) -> bool {
    if tail.len() < 5 || ref_win.len() < 5 {
        return false;
    }
    let pack5 = |s: &[u8]| -> u64 {
        (s[0] as u64)
            | ((s[1] as u64) << 8)
            | ((s[2] as u64) << 16)
            | ((s[3] as u64) << 24)
            | ((s[4] as u64) << 32)
    };
    let n = tail.len();
    let p0 = pack5(&tail[..5]);
    let mid = (n / 2).saturating_sub(2).min(n - 5);
    let p1 = pack5(&tail[mid..mid + 5]);
    let p2 = pack5(&tail[n - 5..]);
    let mut w: u64 = (ref_win[0] as u64)
        | ((ref_win[1] as u64) << 8)
        | ((ref_win[2] as u64) << 16)
        | ((ref_win[3] as u64) << 24);
    for &b in &ref_win[4..] {
        w = (w & 0xFFFF_FFFF) | ((b as u64) << 32);
        if w == p0 || w == p1 || w == p2 {
            return true;
        }
        w >>= 8;
    }
    false
}

#[allow(clippy::too_many_arguments)]
fn score_candidate(
    idx: &MmapIndex,
    is_decoy: bool,
    score_only: bool,
    cand: &SeedCandidate,
    q: &[u8],
    q_clean: bool,
    min_score: i32,
    cfg: &AlignConfig,
    ref_buf: &mut Vec<u8>,
    gotoh: &mut GotohScratch,
) -> Option<(u32, LinearHit)> {
    let contig_len = if is_decoy {
        idx.decoys()[cand.contig_id as usize].len as usize
    } else {
        idx.targets()[cand.contig_id as usize].seq_len as usize
    };
    let pad = (cfg.band_width + 8) as i32;
    let win_start = (cand.diag - pad).max(0) as usize;
    let win_end = (cand.diag + q.len() as i32 + pad)
        .min(contig_len as i32)
        .max(win_start as i32) as usize;
    if win_end <= win_start {
        return None;
    }

    if is_decoy {
        idx.unpack_decoy_slice(cand.contig_id, win_start as u32, win_end - win_start, ref_buf);
    } else {
        idx.unpack_target_slice(cand.contig_id, win_start as u32, win_end - win_start, ref_buf);
    }

    let rel_diag = cand.diag - win_start as i32;
    // Ultra-fast 8-byte u64 XOR bypass for clean full-length <=4-mismatch alignments
    // (100% bit-identical to `extend_ungapped_ascii` + lines 305-332, zero Kadane overhead).
    if q_clean
        && rel_diag >= 0
        && (rel_diag as usize) + q.len() <= ref_buf.len()
        && cfg.mismatch_penalty >= cfg.clip_penalty
    {
        let r_s = rel_diag as usize;
        let qlen = q.len();
        let r_aln = &ref_buf[r_s..r_s + qlen];
        let max_fast_mm = if !cand.has_diag_shift && qlen >= 16 {
            4u16
        } else if qlen >= 16 {
            2u16
        } else {
            1u16
        };
        if let Some(mm) = count_mismatches_u64_capped(q, r_aln, max_fast_mm) {
            // For 2..=4 mm: require 0 mm in outer 5-bp ends so Kadane provably cannot clip
            // either end (clip penalty = -5, 5 matches = +10) and l_mm/r_mm <= 1 holds.
            let no_end_clip =
                mm <= 1 || (q[..5] == r_aln[..5] && q[qlen - 5..] == r_aln[qlen - 5..]);
            if no_end_clip {
                let score = (qlen as i32 - mm as i32) * cfg.match_score
                    + (mm as i32) * cfg.mismatch_penalty;
                let cigar = if score_only || is_decoy {
                    SmallVec::new()
                } else {
                    smallvec![CigarOp::Match(qlen as u16)]
                };
                return Some((
                    win_start as u32 + r_s as u32,
                    LinearHit {
                        score,
                        ref_start: r_s,
                        ref_len: qlen,
                        mismatches: mm,
                        indels: 0,
                        left_clip: 0,
                        right_clip: 0,
                        cigar,
                    },
                ));
            }
        }
    }

    let ungapped = extend_ungapped(q, ref_buf, rel_diag, cfg);

    if ungapped.is_none() && !cand.has_diag_shift && !cand.pair_boosted {
        return None;
    }

    if let Some(ref u) = ungapped {
        // Provably optimal ungapped fast-path:
        // 1) <=1 mismatch with no internal clips (boundary clips at contig start/end cannot be
        //    improved by gapped alignment because no reference bases exist past the contig boundary).
        let boundary_only_clip = (u.left_clip == 0 || win_start + u.ref_start == 0)
            && (u.right_clip == 0 || win_start + u.ref_start + u.ref_len == contig_len);
        if u.mismatches <= 1 && boundary_only_clip {
            return Some((win_start as u32 + u.ref_start as u32, u.clone()));
        }
        // 2) <=4 mismatches with clean inner anchors and no diagonal shift (or <=2 mm),
        //    including reads clipped only at a padded target contig boundary.
        if boundary_only_clip && u.ref_len >= 16 {
            if u.mismatches <= 2 && !cand.has_diag_shift {
                return Some((win_start as u32 + u.ref_start as u32, u.clone()));
            }
            if u.mismatches <= 4
                && (!cand.has_diag_shift || u.mismatches <= 2)
                && (u.left_clip as usize) + u.ref_len <= q.len()
                && u.ref_start + u.ref_len <= ref_buf.len()
            {
                let q_aln = &q[u.left_clip as usize..u.left_clip as usize + u.ref_len];
                let r_aln = &ref_buf[u.ref_start..u.ref_start + u.ref_len];
                let l_mm = q_aln[..5].iter().zip(&r_aln[..5]).filter(|(a, b)| a != b).count();
                let r_mm = q_aln[u.ref_len - 5..]
                    .iter()
                    .zip(&r_aln[u.ref_len - 5..])
                    .filter(|(a, b)| a != b)
                    .count();
                if l_mm <= 1 && r_mm <= 1 {
                    return Some((win_start as u32 + u.ref_start as u32, u.clone()));
                }
                if is_decoy && !cand.has_diag_shift {
                    return Some((win_start as u32 + u.ref_start as u32, u.clone()));
                }
            }
            // Guardrailed multi-mismatch fast-path on full-length/boundary-only reads without
            // diagonal shifts: require ref_len >= 60, <=1 mm in each outer 12-bp anchor (protects
            // STR tip indels), and <=2 mm in every 12-bp sliding window (protects compensating
            // delins/MNVs). Keep decoy cap at <=6 so divergent paralogous decoys always get Gotoh.
            let max_sw_mm = if is_decoy { 6u16 } else { 20u16 };
            if u.mismatches > 4
                && u.mismatches <= max_sw_mm
                && !cand.has_diag_shift
                && u.ref_len >= 60
                && (u.left_clip as usize) + u.ref_len <= q.len()
                && u.ref_start + u.ref_len <= ref_buf.len()
            {
                let q_aln = &q[u.left_clip as usize..u.left_clip as usize + u.ref_len];
                let r_aln = &ref_buf[u.ref_start..u.ref_start + u.ref_len];
                let l_mm = q_aln[..12].iter().zip(&r_aln[..12]).filter(|(a, b)| a != b).count();
                let r_mm = q_aln[u.ref_len - 12..]
                    .iter()
                    .zip(&r_aln[u.ref_len - 12..])
                    .filter(|(a, b)| a != b)
                    .count();
                if l_mm <= 1 && r_mm <= 1 {
                    let mut win_mm = l_mm;
                    let mut dense = false;
                    for i in 12..u.ref_len {
                        win_mm += usize::from(q_aln[i] != r_aln[i]);
                        win_mm -= usize::from(q_aln[i - 12] != r_aln[i - 12]);
                        if win_mm >= 3 {
                            dense = true;
                            break;
                        }
                    }
                    if !dense {
                        return Some((win_start as u32 + u.ref_start as u32, u.clone()));
                    }
                }
            }
        }
        // 3) Clean local ungapped alignment with adapter/poly-G/pigeonhole-verified clip tail
        //    (or <=1 bp edge clip on targets, or <=5 bp edge clip on decoys).
        if !cand.has_diag_shift && u.mismatches <= 2 && u.ref_len >= 50 {
            let max_tiny_clip: u16 = if is_decoy { 5 } else { 1 };
            let l_ok = u.left_clip <= max_tiny_clip
                || win_start + u.ref_start == 0
                || is_non_indel_clip_tail(&q[..u.left_clip as usize]);
            let r_ok = u.right_clip <= max_tiny_clip
                || win_start + u.ref_start + u.ref_len == contig_len
                || is_non_indel_clip_tail(&q[q.len() - u.right_clip as usize..]);
            if l_ok && r_ok {
                return Some((win_start as u32 + u.ref_start as u32, u.clone()));
            }
        }
        // Fast junk-seed prefilter: a non-pair-boosted low-hit minimizer candidate on a >=70 bp read
        // whose ungapped alignment has low exact base identity is a random/Alu partial collision;
        // skip expensive full banded Gotoh DP!
        if !cand.pair_boosted
            && q.len() >= 70
            && (cand.hit_count <= 3 || (is_decoy && cand.hit_count <= 4))
        {
            let matches = u.ref_len.saturating_sub(u.mismatches as usize);
            let min_pct = if is_decoy { 50 } else { 44 };
            if matches * 100 < q.len() * min_pct {
                return Some((win_start as u32 + u.ref_start as u32, u.clone()));
            }
        }
        // Off-target 1–2 hit target collision guard: without a mate match or diagonal shift,
        // a >=100 bp read scoring >44 points below `min_score` on 1–2 minimizer hits cannot reach
        // `min_score` via Gotoh DP.
        if !is_decoy
            && !cand.pair_boosted
            && !cand.has_diag_shift
            && cand.hit_count <= 2
            && q.len() >= 100
            && u.score + 44 < min_score
        {
            return Some((win_start as u32 + u.ref_start as u32, u.clone()));
        }
    }

    let gapped = {
        let need_wide = cand.need_wide_band;
        let dp_score_only = is_decoy || score_only;
        let dp_min = ungapped.as_ref().map(|u| u.score + 1).unwrap_or(min_score).max(min_score);
        let fast = extend_banded_gotoh(
            q, ref_buf, rel_diag, need_wide, dp_score_only, dp_min, cfg, gotoh,
        );
        // Retry ±24 band only on strong target seed clusters when ±8 left a genuine *internal*
        // non-adapter/non-polyG clip >=6 bp (with a 5-bp exact anchor in the adjacent ±28 bp
        // reference window unless `has_diag_shift`) or >=3 mismatches clustered in an outer 15-bp
        // end. Pre-screen with zero-traceback `SCORE_ONLY` DP so non-improving retries skip
        // `dp_tb` memset/packing!
        let needs_wide_retry = if !dp_score_only && !need_wide && cand.hit_count >= 4 {
            let check_hit = |h: &LinearHit, check_viability: bool| -> bool {
                let int_l = if win_start + h.ref_start == 0 { 0 } else { h.left_clip };
                let int_r = if win_start + h.ref_start + h.ref_len == contig_len {
                    0
                } else {
                    h.right_clip
                };
                if check_viability {
                    let matches = h.ref_len.saturating_sub(h.mismatches as usize);
                    if matches * 100 < q.len() * 44 {
                        return false;
                    }
                }
                let l_retry = int_l >= 6
                    && (cand.has_diag_shift
                        || (!is_non_indel_clip_tail(&q[..int_l as usize])
                            && has_5bp_anchor_in_window(
                                &q[..int_l as usize],
                                &ref_buf[h.ref_start.saturating_sub(int_l as usize + 28)
                                    ..(h.ref_start + 28).min(ref_buf.len())],
                            )));
                let r_retry = int_r >= 6
                    && (cand.has_diag_shift
                        || (!is_non_indel_clip_tail(&q[q.len() - int_r as usize..])
                            && has_5bp_anchor_in_window(
                                &q[q.len() - int_r as usize..],
                                &ref_buf[(h.ref_start + h.ref_len).saturating_sub(28)
                                    ..(h.ref_start + h.ref_len + int_r as usize + 28)
                                        .min(ref_buf.len())],
                            )));
                if l_retry || r_retry {
                    return true;
                }
                if h.mismatches >= 4
                    && h.indels == 0
                    && h.ref_len >= 30
                    && (h.left_clip as usize) + h.ref_len <= q.len()
                    && h.ref_start + h.ref_len <= ref_buf.len()
                {
                    let qa = &q[h.left_clip as usize..h.left_clip as usize + h.ref_len];
                    let ra = &ref_buf[h.ref_start..h.ref_start + h.ref_len];
                    let l_mm = qa[..15].iter().zip(&ra[..15]).filter(|(a, b)| a != b).count();
                    if l_mm >= 3 {
                        return true;
                    }
                    let r_mm = qa[h.ref_len - 15..]
                        .iter()
                        .zip(&ra[h.ref_len - 15..])
                        .filter(|(a, b)| a != b)
                        .count();
                    return r_mm >= 3;
                }
                false
            };
            match (&fast, &ungapped) {
                (Some(h), _) => check_hit(h, false),
                (None, Some(u)) => check_hit(u, true),
                (None, None) => false,
            }
        } else {
            false
        };
        if needs_wide_retry {
            let wide_min = fast.as_ref().map(|h| h.score + 1).unwrap_or(dp_min);
            if extend_banded_gotoh(q, ref_buf, rel_diag, true, true, wide_min, cfg, gotoh).is_some()
            {
                extend_banded_gotoh(q, ref_buf, rel_diag, true, false, wide_min, cfg, gotoh)
                    .or(fast)
            } else {
                fast
            }
        } else {
            fast
        }
    };
    let chosen = match (ungapped, gapped) {
        (Some(u), Some(g)) => {
            if g.score > u.score {
                g
            } else {
                u
            }
        }
        (Some(u), None) => u,
        (None, Some(g)) => g,
        (None, None) => return None,
    };

    Some((win_start as u32 + chosen.ref_start as u32, chosen))
}

#[inline]
fn ensure_rc<'a>(
    raw: &[u8],
    raw_clean: bool,
    rc_buf: &'a mut Vec<u8>,
    rc_ready: &mut bool,
) -> &'a [u8] {
    if !*rc_ready {
        if raw_clean {
            rc_buf.resize(raw.len(), 0);
            revcomp_clean_upper_acgt_into(raw, rc_buf.as_mut_slice());
        } else {
            rc_buf.clear();
            append_revcomp_normalized(raw, rc_buf);
        }
        *rc_ready = true;
    }
    rc_buf.as_slice()
}

#[allow(clippy::too_many_arguments)]
fn extend_target_candidates(
    idx: &MmapIndex,
    raw: &[u8],
    fwd: &[u8],
    raw_clean: bool,
    rc: &mut Vec<u8>,
    rc_ready: &mut bool,
    seed: &SeedScratch,
    cfg: &AlignConfig,
    ref_buf: &mut Vec<u8>,
    gotoh: &mut GotohScratch,
    out_hits: &mut SmallVec<[ReadAlignment; 4]>,
) {
    let _ = extend_target_candidates_opt(
        idx, raw, fwd, raw_clean, rc, rc_ready, seed, false, cfg, ref_buf, gotoh, out_hits,
    );
}

#[allow(clippy::too_many_arguments)]
fn extend_target_candidates_opt(
    idx: &MmapIndex,
    raw: &[u8],
    fwd: &[u8],
    raw_clean: bool,
    rc: &mut Vec<u8>,
    rc_ready: &mut bool,
    seed: &SeedScratch,
    stop_after_boosted: bool,
    cfg: &AlignConfig,
    ref_buf: &mut Vec<u8>,
    gotoh: &mut GotohScratch,
    out_hits: &mut SmallVec<[ReadAlignment; 4]>,
) -> bool {
    out_hits.clear();
    let max_possible = (fwd.len() as i32) * cfg.match_score;
    let min_score = ((max_possible as f32) * cfg.min_score_frac).round() as i32;
    let mut best_score = i32::MIN;
    let mut best_hits_count = 0u16;
    let mut best_boosted_score = i32::MIN;
    let mut stopped_before_unboosted = false;
    let mut unboosted_tried = 0u16;

    for cand in &seed.target_candidates {
        if stop_after_boosted && best_boosted_score >= min_score && !cand.pair_boosted {
            stopped_before_unboosted = true;
            break;
        }
        if !cand.pair_boosted {
            if best_score < min_score
                && unboosted_tried >= 4
                && cand.hit_count <= 2
                && fwd.len() >= 100
            {
                break;
            }
            unboosted_tried = unboosted_tried.saturating_add(1);
        }
        if best_score >= min_score && !cand.pair_boosted {
            if best_hits_count >= 4 && cand.hit_count <= 1 {
                break;
            }
            if best_score >= max_possible - 24
                && best_hits_count >= 10
                && (cand.hit_count as u32) * 4 < (best_hits_count as u32)
            {
                break;
            }
        }
        let q: &[u8] = if cand.is_rc {
            ensure_rc(raw, raw_clean, rc, rc_ready)
        } else {
            fwd
        };
        let secondary_fast = !cand.pair_boosted && best_score >= min_score;
        let cand_min = if secondary_fast {
            min_score.max(best_score - 48)
        } else {
            min_score
        };
        let scored = if secondary_fast {
            // Pre-screen non-pair-boosted secondary target candidates with zero-traceback
            // `SCORE_ONLY` DP at `best_score - 48` (`compute_mapq` saturates at delta=18);
            // only compute full traceback on the ~2% that actually clear `cand_min`!
            score_candidate(idx, false, true, cand, q, raw_clean, cand_min, cfg, ref_buf, gotoh)
                .filter(|(_, sh)| sh.score >= cand_min)
                .and_then(|(ls, sh)| {
                    if !sh.cigar.is_empty() {
                        Some((ls, sh))
                    } else {
                        score_candidate(
                            idx, false, false, cand, q, raw_clean, cand_min, cfg, ref_buf, gotoh,
                        )
                    }
                })
        } else {
            score_candidate(idx, false, false, cand, q, raw_clean, cand_min, cfg, ref_buf, gotoh)
        };
        if let Some((local_start, hit)) = scored {
            if hit.score >= cand_min {
                let t = &idx.targets()[cand.contig_id as usize];
                let aln = ReadAlignment {
                    target_id: cand.contig_id,
                    chrom_id: t.chrom_id,
                    local_start,
                    genomic_start: t.padded_start + local_start,
                    ref_len: hit.ref_len as u32,
                    is_rc: cand.is_rc,
                    score: hit.score,
                    second_best_score: 0,
                    decoy_best_score: 0,
                    mapq: 60,
                    mismatches: hit.mismatches,
                    indels: hit.indels,
                    left_clip: hit.left_clip,
                    right_clip: hit.right_clip,
                    cigar: hit.cigar,
                };
                if cand.pair_boosted && aln.score > best_boosted_score {
                    best_boosted_score = aln.score;
                }
                if aln.score > best_score {
                    best_score = aln.score;
                    best_hits_count = cand.hit_count;
                }
                // Merge shifted self-hits (<=48 bp) on the SAME target & strand so VNTR / ITD
                // repeats never artificially compete against themselves as AS2!
                let dup = out_hits.iter_mut().find(|x| {
                    x.target_id == aln.target_id
                        && x.is_rc == aln.is_rc
                        && x.local_start.abs_diff(aln.local_start) <= 48
                });
                if let Some(prev) = dup {
                    if aln.score > prev.score {
                        *prev = aln;
                    }
                } else {
                    out_hits.push(aln);
                }
            }
        }
    }

    out_hits.sort_unstable_by(|a, b| {
        b.score
            .cmp(&a.score)
            .then_with(|| a.target_id.cmp(&b.target_id))
            .then_with(|| a.local_start.cmp(&b.local_start))
    });
    stopped_before_unboosted
}

/// Fallback completion when `stop_after_boosted` stopped early but pair-boosted hits failed strict
/// FR orientation (rare `<0.5%` RF outie pairs): finishes extending the skipped unboosted candidates
/// so discordant/single-mate fallback remains 100% bit-identical.
#[allow(clippy::too_many_arguments)]
fn finish_unboosted_target_candidates(
    idx: &MmapIndex,
    raw: &[u8],
    fwd: &[u8],
    raw_clean: bool,
    rc: &mut Vec<u8>,
    rc_ready: &mut bool,
    seed: &SeedScratch,
    cfg: &AlignConfig,
    ref_buf: &mut Vec<u8>,
    gotoh: &mut GotohScratch,
    out_hits: &mut SmallVec<[ReadAlignment; 4]>,
) {
    let max_possible = (fwd.len() as i32) * cfg.match_score;
    let min_score = ((max_possible as f32) * cfg.min_score_frac).round() as i32;
    let mut best_score = out_hits.first().map(|h| h.score).unwrap_or(i32::MIN);
    let mut best_hits_count = seed
        .target_candidates
        .first()
        .map(|c| c.hit_count)
        .unwrap_or(0);

    for cand in &seed.target_candidates {
        if cand.pair_boosted {
            continue;
        }
        if best_score >= min_score {
            if best_hits_count >= 4 && cand.hit_count <= 1 {
                break;
            }
            if best_score >= max_possible - 24
                && best_hits_count >= 10
                && (cand.hit_count as u32) * 4 < (best_hits_count as u32)
            {
                break;
            }
        }
        let q: &[u8] = if cand.is_rc {
            ensure_rc(raw, raw_clean, rc, rc_ready)
        } else {
            fwd
        };
        let secondary_fast = best_score >= min_score;
        let cand_min = if secondary_fast {
            min_score.max(best_score - 48)
        } else {
            min_score
        };
        let scored = if secondary_fast {
            score_candidate(idx, false, true, cand, q, raw_clean, cand_min, cfg, ref_buf, gotoh)
                .filter(|(_, sh)| sh.score >= cand_min)
                .and_then(|(ls, sh)| {
                    if !sh.cigar.is_empty() {
                        Some((ls, sh))
                    } else {
                        score_candidate(
                            idx, false, false, cand, q, raw_clean, cand_min, cfg, ref_buf, gotoh,
                        )
                    }
                })
        } else {
            score_candidate(idx, false, false, cand, q, raw_clean, cand_min, cfg, ref_buf, gotoh)
        };
        if let Some((local_start, hit)) = scored {
            if hit.score >= cand_min {
                let t = &idx.targets()[cand.contig_id as usize];
                let aln = ReadAlignment {
                    target_id: cand.contig_id,
                    chrom_id: t.chrom_id,
                    local_start,
                    genomic_start: t.padded_start + local_start,
                    ref_len: hit.ref_len as u32,
                    is_rc: cand.is_rc,
                    score: hit.score,
                    second_best_score: 0,
                    decoy_best_score: 0,
                    mapq: 60,
                    mismatches: hit.mismatches,
                    indels: hit.indels,
                    left_clip: hit.left_clip,
                    right_clip: hit.right_clip,
                    cigar: hit.cigar,
                };
                if aln.score > best_score {
                    best_score = aln.score;
                    best_hits_count = cand.hit_count;
                }
                let dup = out_hits.iter_mut().find(|x| {
                    x.target_id == aln.target_id
                        && x.is_rc == aln.is_rc
                        && x.local_start.abs_diff(aln.local_start) <= 48
                });
                if let Some(prev) = dup {
                    if aln.score > prev.score {
                        *prev = aln;
                    }
                } else {
                    out_hits.push(aln);
                }
            }
        }
    }
    out_hits.sort_unstable_by(|a, b| {
        b.score
            .cmp(&a.score)
            .then_with(|| a.target_id.cmp(&b.target_id))
            .then_with(|| a.local_start.cmp(&b.local_start))
    });
}

/// Extend the second mate's decoy candidates given the first mate's already-scored decoys:
/// - Applies a tighter (+25 pt) floor to decoy candidates that cannot pair concordantly with
///   `first_decoys` (since unpaired decoys incur `cfg.unpaired_decoy_penalty`).
/// - Short-circuits immediately as soon as any concordant decoy pair beats `target_pscore`
///   (`PairedAlignOutcome::OffTargetDecoy` is already guaranteed!).
#[allow(clippy::too_many_arguments)]
fn extend_decoy_candidates_paired_second(
    idx: &MmapIndex,
    raw: &[u8],
    fwd: &[u8],
    raw_clean: bool,
    rc: &mut Vec<u8>,
    rc_ready: &mut bool,
    seed: &SeedScratch,
    target_best_score: i32,
    target_best_hits: u16,
    first_decoys: &[DecoyScoredHit],
    first_best: i32,
    target_pscore: i32,
    cfg: &AlignConfig,
    ref_buf: &mut Vec<u8>,
    gotoh: &mut GotohScratch,
    out_decoys: &mut SmallVec<[DecoyScoredHit; 4]>,
) -> i32 {
    out_decoys.clear();
    if idx.decoys().is_empty() || seed.decoy_candidates.is_empty() || first_best <= 0 {
        return 0;
    }
    let max_possible = (fwd.len() as i32) * cfg.match_score;
    let base_min = ((max_possible as f32) * cfg.min_score_frac).round() as i32;
    let min_conc_floor = (target_pscore - first_best - 48).max(0);
    let min_score = base_min.max(min_conc_floor);
    if min_score > max_possible {
        return 0;
    }
    let unpaired_floor =
        (target_pscore - first_best - 48 - cfg.unpaired_decoy_penalty).max(base_min);
    let mut best = 0i32;
    let mut best_hits = 0u16;
    let mut min_decoy_hits = if fwd.len() >= 60 { 2u16 } else { 1u16 };
    if target_best_score >= max_possible - 24 && target_best_hits >= 10 {
        min_decoy_hits = min_decoy_hits.max((target_best_hits / 4).max(3));
    }

    for dcand in &seed.decoy_candidates {
        if !dcand.pair_boosted && dcand.hit_count < min_decoy_hits {
            break;
        }
        if !dcand.pair_boosted && best >= min_score && best_hits >= 5 && dcand.hit_count <= 2 {
            break;
        }
        if !dcand.pair_boosted
            && best > target_best_score
            && best_hits >= 10
            && (dcand.hit_count as u32) * 2 < (best_hits as u32)
        {
            break;
        }
        // Determine best concordant first-mate score on this decoy contig (if any).
        let mut best_mate_on_contig = 0i32;
        for a1 in first_decoys {
            if a1.decoy_id == dcand.contig_id && a1.is_rc != dcand.is_rc {
                best_mate_on_contig = best_mate_on_contig.max(a1.score);
            }
        }
        let mut cand_min_score = if best_mate_on_contig > 0 {
            base_min.max((target_pscore - best_mate_on_contig - 48).max(0))
        } else {
            unpaired_floor
        };
        if cand_min_score > max_possible {
            continue;
        }
        if !dcand.pair_boosted && best >= min_score {
            cand_min_score = cand_min_score.max(best.saturating_sub(4));
        }
        let q: &[u8] = if dcand.is_rc {
            ensure_rc(raw, raw_clean, rc, rc_ready)
        } else {
            fwd
        };
        if let Some((local_start, hit)) = score_candidate(
            idx,
            true,
            true,
            dcand,
            q,
            raw_clean,
            cand_min_score,
            cfg,
            ref_buf,
            gotoh,
        ) {
            if hit.score >= cand_min_score {
                if hit.score > best {
                    best = hit.score;
                    best_hits = dcand.hit_count;
                }
                let scored = DecoyScoredHit {
                    decoy_id: dcand.contig_id,
                    local_start,
                    ref_len: hit.ref_len as u32,
                    is_rc: dcand.is_rc,
                    score: hit.score,
                };
                // Immediate short-circuit if this hit forms a concordant decoy pair beating target!
                let mut beats_target = false;
                if best_mate_on_contig + hit.score > target_pscore {
                    for a1 in first_decoys {
                        if a1.decoy_id != scored.decoy_id || a1.is_rc == scored.is_rc {
                            continue;
                        }
                        let (left_s, right_s, right_e) = if !a1.is_rc {
                            (
                                a1.local_start,
                                scored.local_start,
                                scored.local_start + scored.ref_len.saturating_sub(1),
                            )
                        } else {
                            (
                                scored.local_start,
                                a1.local_start,
                                a1.local_start + a1.ref_len.saturating_sub(1),
                            )
                        };
                        if right_s.saturating_add(10) >= left_s
                            && right_e >= left_s
                            && (right_e - left_s + 1) <= cfg.max_insert_size
                            && a1.score + scored.score > target_pscore
                        {
                            beats_target = true;
                            break;
                        }
                    }
                }
                out_decoys.push(scored);
                if beats_target {
                    return best;
                }
            }
        }
    }
    best
}

#[allow(clippy::too_many_arguments)]
fn extend_decoy_candidates_seeded(
    idx: &MmapIndex,
    raw: &[u8],
    fwd: &[u8],
    raw_clean: bool,
    rc: &mut Vec<u8>,
    rc_ready: &mut bool,
    seed: &SeedScratch,
    target_best_score: i32,
    target_best_hits: u16,
    min_score_floor: i32,
    cfg: &AlignConfig,
    ref_buf: &mut Vec<u8>,
    gotoh: &mut GotohScratch,
    out_decoys: &mut SmallVec<[DecoyScoredHit; 4]>,
) -> i32 {
    out_decoys.clear();
    if idx.decoys().is_empty() || seed.decoy_candidates.is_empty() {
        return 0;
    }
    let max_possible = (fwd.len() as i32) * cfg.match_score;
    let base_min = ((max_possible as f32) * cfg.min_score_frac).round() as i32;
    let min_score = base_min.max(min_score_floor);
    if min_score > max_possible {
        return 0;
    }
    let mut best = 0i32;
    let mut best_hits = 0u16;
    let mut min_decoy_hits = if fwd.len() >= 60 { 2u16 } else { 1u16 };
    if target_best_score >= max_possible - 24 && target_best_hits >= 10 {
        min_decoy_hits = min_decoy_hits.max((target_best_hits / 4).max(3));
    }

    for dcand in &seed.decoy_candidates {
        if !dcand.pair_boosted && dcand.hit_count < min_decoy_hits {
            break;
        }
        if !dcand.pair_boosted && best >= min_score && best_hits >= 5 && dcand.hit_count <= 2 {
            break;
        }
        if !dcand.pair_boosted
            && best > target_best_score
            && best_hits >= 10
            && (dcand.hit_count as u32) * 2 < (best_hits as u32)
        {
            break;
        }
        let q: &[u8] = if dcand.is_rc {
            ensure_rc(raw, raw_clean, rc, rc_ready)
        } else {
            fwd
        };
        let cand_min_score = if !dcand.pair_boosted && best >= min_score {
            min_score.max(best.saturating_sub(4))
        } else {
            min_score
        };
        if let Some((local_start, hit)) = score_candidate(
            idx,
            true,
            true,
            dcand,
            q,
            raw_clean,
            cand_min_score,
            cfg,
            ref_buf,
            gotoh,
        ) {
            if hit.score >= min_score {
                if hit.score > best {
                    best = hit.score;
                    best_hits = dcand.hit_count;
                }
                out_decoys.push(DecoyScoredHit {
                    decoy_id: dcand.contig_id,
                    local_start,
                    ref_len: hit.ref_len as u32,
                    is_rc: dcand.is_rc,
                    score: hit.score,
                });
            }
        }
    }
    best
}

/// Direct 12-ns verification of a `FastSeedLock` from Pass 1 (even minimizers):
/// unpacks ONLY the exact `qlen`-bp target slice and verifies `<= 2` mismatches (with clean 5-bp
/// tips for `mm == 2`), bypassing Pass 2 odd-minimizer lookups, `OpenSeedTable`, `extend_ungapped`,
/// and Gotoh DP on clean unique reads!
#[allow(clippy::too_many_arguments)]
#[inline]
fn verify_fast_clean_target(
    idx: &MmapIndex,
    lock: FastSeedLock,
    raw: &[u8],
    fwd: &[u8],
    raw_clean: bool,
    rc: &mut Vec<u8>,
    rc_ready: &mut bool,
    cfg: &AlignConfig,
    ref_buf: &mut Vec<u8>,
) -> Option<ReadAlignment> {
    if !raw_clean || lock.diag < 0 || cfg.mismatch_penalty < cfg.clip_penalty {
        return None;
    }
    let t = &idx.targets()[lock.contig_id as usize];
    let qlen = fwd.len();
    let local_start = lock.diag as u32;
    if (local_start as usize) + qlen > t.seq_len as usize {
        return None;
    }
    let q: &[u8] = if lock.is_rc {
        ensure_rc(raw, true, rc, rc_ready)
    } else {
        fwd
    };
    idx.unpack_target_slice(lock.contig_id, local_start, qlen, ref_buf);
    let r_aln = &ref_buf[..qlen];
    let mm = count_mismatches_u64_capped(q, r_aln, 2)?;
    if mm == 2 && (q[..5] != r_aln[..5] || q[qlen - 5..] != r_aln[qlen - 5..]) {
        return None;
    }
    let score = (qlen as i32 - mm as i32) * cfg.match_score + (mm as i32) * cfg.mismatch_penalty;
    Some(ReadAlignment {
        target_id: lock.contig_id,
        chrom_id: t.chrom_id,
        local_start,
        genomic_start: t.padded_start + local_start,
        ref_len: qlen as u32,
        is_rc: lock.is_rc,
        score,
        second_best_score: 0,
        decoy_best_score: 0,
        mapq: 60,
        mismatches: mm,
        indels: 0,
        left_clip: 0,
        right_clip: 0,
        cigar: smallvec![CigarOp::Match(qlen as u16)],
    })
}

/// Align a single-end DNA read against `.sidx` with competitive decoy validation & calibrated MAPQ.
pub fn align_single_read(
    idx: &MmapIndex,
    raw_seq: &[u8],
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> SingleAlignOutcome {
    if raw_seq.len() < idx.header().minimizer_k as usize || raw_seq.len() > u16::MAX as usize {
        return SingleAlignOutcome::Unmapped;
    }
    let raw_clean = is_clean_upper_acgt(raw_seq);
    let r1_fwd: &[u8] = if raw_clean {
        raw_seq
    } else {
        scratch.r1_fwd.clear();
        append_normalized(raw_seq, &mut scratch.r1_fwd);
        scratch.r1_fwd.as_slice()
    };
    let mut r1_rc_ready = false;

    let max_possible = (r1_fwd.len() as i32) * cfg.match_score;
    let min_score = ((max_possible as f32) * cfg.min_score_frac).round() as i32;
    let mut hits: SmallVec<[ReadAlignment; 4]> = SmallVec::new();
    let mut decoys: SmallVec<[DecoyScoredHit; 4]> = SmallVec::new();

    if let Some(lock) = collect_target_seeds_strided(
        idx,
        r1_fwd,
        cfg.max_target_candidates,
        &mut scratch.seed_r1,
    ) {
        if let Some(mut best) = verify_fast_clean_target(
            idx,
            lock,
            raw_seq,
            r1_fwd,
            raw_clean,
            &mut scratch.r1_rc,
            &mut r1_rc_ready,
            cfg,
            &mut scratch.ref_buf,
        ) {
            if best.score >= min_score {
                best.mapq = compute_mapq(best.score, 0, max_possible, 1);
                return SingleAlignOutcome::Mapped(best);
            }
        }
        finish_target_seeds_from_fast_lock(
            idx,
            r1_fwd.len(),
            cfg.max_target_candidates,
            lock,
            &mut scratch.seed_r1,
        );
    }
    extend_target_candidates(
        idx,
        raw_seq,
        r1_fwd,
        raw_clean,
        &mut scratch.r1_rc,
        &mut r1_rc_ready,
        &scratch.seed_r1,
        cfg,
        &mut scratch.ref_buf,
        &mut scratch.gotoh,
        &mut hits,
    );

    if hits.is_empty() {
        // Completely off-target read: short-circuit seed-only decoy classification (avoids Gotoh DP!)
        if !idx.decoys().is_empty() {
            let min_h = if r1_fwd.len() >= 60 { 3u16 } else { 2u16 };
            if has_decoy_seed_cluster(idx, r1_fwd.len(), min_h, &mut scratch.seed_r1) {
                return SingleAlignOutcome::OffTargetDecoy { decoy_score: min_score };
            }
        }
        return SingleAlignOutcome::Unmapped;
    }

    let min_decoy_coll = if r1_fwd.len() >= 60 { 2u16 } else { 1u16 };
    let has_decoy_seed = scratch.seed_r1.decoy_collision_hits >= min_decoy_coll;
    let on_decoy_tile = !idx.has_decoy_bitmap()
        || idx.target_range_has_decoy(
            hits[0].target_id,
            hits[0].local_start,
            hits[0].local_start + hits[0].ref_len,
        );
    let need_decoy = !idx.decoys().is_empty()
        && (has_decoy_seed
            || (on_decoy_tile
                && (hits[0].score < max_possible - 12
                    || hits[0].indels > 0
                    || hits[0].total_clips() > 0)));
    let t_best_score = hits[0].score;
    let t_best_hits = scratch.seed_r1.target_candidates.first().map(|c| c.hit_count).unwrap_or(0);
    let decoy_best = if need_decoy && !idx.decoys().is_empty() {
        collect_decoy_seeds(idx, r1_fwd.len(), cfg.max_decoy_candidates, &mut scratch.seed_r1);
        extend_decoy_candidates_seeded(
            idx,
            raw_seq,
            r1_fwd,
            raw_clean,
            &mut scratch.r1_rc,
            &mut r1_rc_ready,
            &scratch.seed_r1,
            t_best_score,
            t_best_hits,
            (t_best_score - 48).max(0),
            cfg,
            &mut scratch.ref_buf,
            &mut scratch.gotoh,
            &mut decoys,
        )
    } else {
        0
    };

    if decoy_best > hits[0].score {
        return SingleAlignOutcome::OffTargetDecoy { decoy_score: decoy_best };
    }

    let second_target = hits.get(1).map(|h| h.score).unwrap_or(0);
    let as2 = second_target.max(decoy_best);
    let best_sc = hits[0].score;
    let near_ties = hits.iter().filter(|h| best_sc - h.score <= 4).count() as u32
        + u32::from(decoy_best > 0 && best_sc - decoy_best <= 4);

    let mut best = hits.swap_remove(0);
    best.second_best_score = as2;
    best.decoy_best_score = decoy_best;
    best.mapq = compute_mapq(best.score, as2, max_possible, near_ties);
    SingleAlignOutcome::Mapped(best)
}

/// Anchored cross-target mate rescue: searches `anchor.target_id` AND neighboring targets on
/// `anchor.chrom_id` within `max_insert_size` using multi-hit 11-mer probing + ungapped/Gotoh DP.
#[allow(clippy::too_many_arguments)]
fn rescue_mate_near(
    idx: &MmapIndex,
    anchor: &ReadAlignment,
    mate_raw: &[u8],
    mate_fwd: &[u8],
    mate_clean: bool,
    mate_rc: &mut Vec<u8>,
    mate_rc_ready: &mut bool,
    cfg: &AlignConfig,
    ref_buf: &mut Vec<u8>,
    gotoh: &mut GotohScratch,
) -> Option<ReadAlignment> {
    let mate_is_rc = !anchor.is_rc;
    let q: &[u8] = if mate_is_rc {
        ensure_rc(mate_raw, mate_clean, mate_rc, mate_rc_ready)
    } else {
        mate_fwd
    };
    let min_score = ((q.len() as i32 * cfg.match_score) as f32 * cfg.min_score_frac).round() as i32;
    let max_ins = cfg.max_insert_size;

    let (g_win_s, g_win_e) = if !anchor.is_rc {
        (anchor.genomic_start, anchor.genomic_start.saturating_add(max_ins))
    } else {
        let a_end = anchor.genomic_start + anchor.ref_len.saturating_sub(1);
        (a_end.saturating_sub(max_ins), a_end)
    };

    // Inspect anchor.target_id and up to ±2 neighboring targets on the same chromosome
    let chrom = &idx.chroms()[anchor.chrom_id as usize];
    let first_t = chrom.first_target;
    let end_t = first_t + chrom.num_targets;
    let t_lo = anchor.target_id.saturating_sub(2).max(first_t);
    let t_hi = (anchor.target_id + 2).min(end_t.saturating_sub(1));

    let mut best_rescued: Option<ReadAlignment> = None;
    for tid in t_lo..=t_hi {
        let t = &idx.targets()[tid as usize];
        let ov_s = g_win_s.max(t.padded_start);
        let ov_e = g_win_e.min(t.padded_end);
        if ov_e < ov_s + 20 {
            continue;
        }
        let local_s = (ov_s - t.padded_start) as usize;
        let local_e = (ov_e - t.padded_start + 1) as usize;
        idx.unpack_target_slice(tid, local_s as u32, local_e - local_s, ref_buf);

        let diags = find_candidate_local_diags(q, ref_buf);
        let pad_bw = cfg.band_width as i32 + 2;
        for diag in diags {
            // Slice `ref_buf` to the exact diagonal band window so `r.len() <= 1024` always hits
            // the vectorized `i16` Kogge-Stone DP instead of falling back to scalar `i32` DP!
            let sub_s = (diag - pad_bw).max(0) as usize;
            let sub_e = (diag + q.len() as i32 + pad_bw).clamp(0, ref_buf.len() as i32) as usize;
            if sub_e <= sub_s {
                continue;
            }
            let sub_r = &ref_buf[sub_s..sub_e];
            let sub_diag = diag - sub_s as i32;
            // Try fast ungapped check first before wide ±24 Gotoh DP!
            let ug = extend_ungapped(q, sub_r, sub_diag, cfg);
            let hit_opt = if let Some(ref u) = ug {
                if u.left_clip == 0 && u.right_clip == 0 && u.mismatches <= 2 {
                    ug
                } else {
                    let dp_min = u.score.max(min_score - 1) + 1;
                    match extend_banded_gotoh(
                        q, sub_r, sub_diag, true, false, dp_min, cfg, gotoh,
                    ) {
                        Some(g) => Some(g),
                        None => ug,
                    }
                }
            } else {
                extend_banded_gotoh(q, sub_r, sub_diag, true, false, min_score, cfg, gotoh)
            };
            if let Some(hit) = hit_opt {
                if hit.score >= min_score
                    && best_rescued.as_ref().is_none_or(|prev| hit.score > prev.score)
                {
                    let local_start = local_s as u32 + (sub_s + hit.ref_start) as u32;
                    best_rescued = Some(ReadAlignment {
                        target_id: tid,
                        chrom_id: t.chrom_id,
                        local_start,
                        genomic_start: t.padded_start + local_start,
                        ref_len: hit.ref_len as u32,
                        is_rc: mate_is_rc,
                        score: hit.score,
                        second_best_score: 0,
                        decoy_best_score: 0,
                        mapq: anchor.mapq,
                        mismatches: hit.mismatches,
                        indels: hit.indels,
                        left_clip: hit.left_clip,
                        right_clip: hit.right_clip,
                        cigar: hit.cigar,
                    });
                }
            }
        }
    }
    best_rescued
}

/// Probe 3 well-spaced 11-mers across `q` and return up to 4 distinct candidate diagonals in `r`.
fn find_candidate_local_diags(q: &[u8], r: &[u8]) -> SmallVec<[i32; 4]> {
    let mut diags: SmallVec<[i32; 4]> = SmallVec::new();
    if q.len() < 15 || r.len() < 15 {
        return diags;
    }
    let probes = [0usize, q.len() / 2 - 5, q.len().saturating_sub(11)];
    for &p in &probes {
        let needle = &q[p..p + 11];
        if needle.contains(&b'N') {
            continue;
        }
        for hit_pos in memchr::memmem::find_iter(r, needle).take(3) {
            let d = hit_pos as i32 - p as i32;
            if !diags.iter().any(|&prev| (prev - d).abs() <= 16) {
                diags.push(d);
                if diags.len() >= 4 {
                    return diags;
                }
            }
        }
    }
    diags
}

/// Compute concordant FR decoy pair score (same `decoy_id`, opposite strands, FR within
/// `max_insert_size`). Falls back to penalized unpaired sum only if no concordant decoy pair exists.
fn best_concordant_decoy_pair_score(
    d1: &[DecoyScoredHit],
    d2: &[DecoyScoredHit],
    best_d1: i32,
    best_d2: i32,
    cfg: &AlignConfig,
) -> i32 {
    let mut best_conc = 0i32;
    for a1 in d1 {
        for a2 in d2 {
            if a1.decoy_id != a2.decoy_id || a1.is_rc == a2.is_rc {
                continue;
            }
            let (left_s, right_s, right_e) = if !a1.is_rc {
                (a1.local_start, a2.local_start, a2.local_start + a2.ref_len.saturating_sub(1))
            } else {
                (a2.local_start, a1.local_start, a1.local_start + a1.ref_len.saturating_sub(1))
            };
            // Strict FR check (allowing <=10 bp adapter read-through, rejecting RF outies)
            if right_s.saturating_add(10) < left_s || right_e < left_s {
                continue;
            }
            let ins = right_e - left_s + 1;
            if ins <= cfg.max_insert_size {
                best_conc = best_conc.max(a1.score + a2.score);
            }
        }
    }
    if best_conc > 0 {
        best_conc
    } else if best_d1 > 0 && best_d2 > 0 {
        // `unpaired_decoy_penalty` is negative (default `-25`), so ADD it!
        (best_d1 + best_d2 + cfg.unpaired_decoy_penalty).max(0)
    } else {
        0
    }
}

/// Guardrailed F1R2/F2R1 anchored mate fast-path:
/// When `a1` is the sole target candidate (`target_candidates.len() == 1`, `< min_coll` decoy
/// collisions, `mismatches <= 2`, 0 indels, boundary-only clips, `score >= max_r1 - 12`),
/// `r1_can_hit_decoy` is provably `false` (so no concordant decoy pair can rival `(r1, r2)`).
/// Directly probe `R2` inside `a1.target_id` in the concordant opposite strand using SIMD
/// `memmem` + word-wise `u64` XOR verification, skipping `R2` minimizer extraction & `.sidx` lookups!
#[allow(clippy::too_many_arguments)]
fn try_anchored_mate_fast_path(
    idx: &MmapIndex,
    a1: &ReadAlignment,
    raw_r2: &[u8],
    r2_fwd: &[u8],
    r2_clean: bool,
    r2_rc: &mut Vec<u8>,
    r2_rc_ready: &mut bool,
    min_r2: i32,
    cfg: &AlignConfig,
    ref_buf: &mut Vec<u8>,
) -> Option<(ReadAlignment, u32, bool)> {
    let mate_is_rc = !a1.is_rc;
    let q2: &[u8] = if mate_is_rc {
        ensure_rc(raw_r2, r2_clean, r2_rc, r2_rc_ready)
    } else {
        r2_fwd
    };
    let qlen = q2.len();
    if qlen < 24 {
        return None;
    }
    let t = &idx.targets()[a1.target_id as usize];
    let max_span = cfg.max_insert_size.min(700);
    let (win_s, win_e) = if !a1.is_rc {
        let s = a1.local_start.saturating_sub(10) as usize;
        let e = a1.local_start.saturating_add(max_span).min(t.seq_len) as usize;
        (s, e)
    } else {
        let a1_end = a1.local_start.saturating_add(a1.ref_len);
        let s = a1_end.saturating_sub(max_span) as usize;
        let e = a1_end.saturating_add(10).min(t.seq_len) as usize;
        (s, e)
    };
    if win_e < win_s + qlen {
        return None;
    }
    idx.unpack_target_slice(a1.target_id, win_s as u32, win_e - win_s, ref_buf);

    // Three spaced 16-bp exact probes guarantee by pigeonhole that any <=2-mismatch mate (>=56 bp)
    // hits at least one exact probe; ~97% of clean mates match on probe #1.
    let p1 = 4usize.min(qlen - 16);
    let p2 = (qlen / 2).saturating_sub(8).min(qlen - 16);
    let p3 = qlen.saturating_sub(20).min(qlen - 16);
    let mut tried_diags: SmallVec<[i32; 4]> = SmallVec::new();
    for &p_off in &[p1, p2, p3] {
        let needle = &q2[p_off..p_off + 16];
        if !r2_clean && needle.contains(&b'N') {
            continue;
        }
        for hit_pos in memchr::memmem::find_iter(ref_buf, needle).take(3) {
            let diag = hit_pos as i32 - p_off as i32;
            if diag < 0 || (diag as usize) + qlen > ref_buf.len() {
                continue;
            }
            if tried_diags.contains(&diag) {
                continue;
            }
            tried_diags.push(diag);

            let r_s = diag as usize;
            let r_aln_full = &ref_buf[r_s..r_s + qlen];
            // Fast word-wise u64 XOR verification for clean <=4-mismatch full-length mates.
            let fast_hit = if r2_clean && cfg.mismatch_penalty >= cfg.clip_penalty {
                count_mismatches_u64_capped(q2, r_aln_full, 4).and_then(|mm| {
                    let tip_safe = mm <= 1
                        || (q2[..5] == r_aln_full[..5]
                            && q2[qlen - 5..] == r_aln_full[qlen - 5..]);
                    if !tip_safe {
                        return None;
                    }
                    let score = (qlen as i32 - mm as i32) * cfg.match_score
                        + (mm as i32) * cfg.mismatch_penalty;
                    if score < min_r2 {
                        return None;
                    }
                    Some(LinearHit {
                        score,
                        ref_start: r_s,
                        ref_len: qlen,
                        mismatches: mm,
                        indels: 0,
                        left_clip: 0,
                        right_clip: 0,
                        cigar: smallvec![CigarOp::Match(qlen as u16)],
                    })
                })
            } else {
                None
            };

            let u = match fast_hit {
                Some(h) => h,
                None => {
                    let Some(u) = extend_ungapped(q2, ref_buf, diag, cfg) else {
                        continue;
                    };
                    if u.left_clip != 0 || u.right_clip != 0 || u.indels != 0 || u.score < min_r2 {
                        continue;
                    }
                    let r_aln = &ref_buf[u.ref_start..u.ref_start + qlen];
                    let tip_safe = u.mismatches <= 1
                        || (u.mismatches == 2
                            && q2[..5] == r_aln[..5]
                            && q2[qlen - 5..] == r_aln[qlen - 5..]);
                    if !tip_safe {
                        continue;
                    }
                    u
                }
            };

            let r2_local = win_s as u32 + u.ref_start as u32;
            let r2_ref_len = u.ref_len as u32;
            let r2_gstart = t.padded_start + r2_local;
            let (left_start, right_start, right_end, is_f1r2) = if !a1.is_rc {
                (
                    a1.genomic_start,
                    r2_gstart,
                    r2_gstart + r2_ref_len.saturating_sub(1),
                    true,
                )
            } else {
                (
                    r2_gstart,
                    a1.genomic_start,
                    a1.genomic_start + a1.ref_len.saturating_sub(1),
                    false,
                )
            };
            if right_start.saturating_add(10) < left_start || right_end < left_start {
                continue;
            }
            let ins = right_end - left_start + 1;
            if ins > cfg.max_insert_size {
                continue;
            }
            let a2 = ReadAlignment {
                target_id: a1.target_id,
                chrom_id: t.chrom_id,
                local_start: r2_local,
                genomic_start: r2_gstart,
                ref_len: r2_ref_len,
                is_rc: mate_is_rc,
                score: u.score,
                second_best_score: 0,
                decoy_best_score: 0,
                mapq: 60,
                mismatches: u.mismatches,
                indels: 0,
                left_clip: 0,
                right_clip: 0,
                cigar: u.cigar,
            };
            return Some((a2, ins, is_f1r2));
        }
    }
    None
}

/// Align a paired-end DNA read pair `(raw_r1, raw_r2)` with `R1 ∩ R2` target intersection,
/// strict FR concordance, concordant competitive decoy validation, calibrated paired MAPQ,
/// and cross-target mate rescue.
pub fn align_paired_reads(
    idx: &MmapIndex,
    raw_r1: &[u8],
    raw_r2: &[u8],
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> PairedAlignOutcome {
    let k = idx.header().minimizer_k as usize;
    let r1_ok = raw_r1.len() >= k && raw_r1.len() <= u16::MAX as usize;
    let r2_ok = raw_r2.len() >= k && raw_r2.len() <= u16::MAX as usize;
    if !r1_ok && !r2_ok {
        return PairedAlignOutcome::Unmapped;
    }
    if !r1_ok {
        return match align_single_read(idx, raw_r2, cfg, scratch) {
            SingleAlignOutcome::Mapped(a2) => PairedAlignOutcome::SingleMapped {
                r1: None,
                r2: Some(a2),
            },
            SingleAlignOutcome::OffTargetDecoy { .. } => PairedAlignOutcome::OffTargetDecoy,
            SingleAlignOutcome::Unmapped => PairedAlignOutcome::Unmapped,
        };
    }
    if !r2_ok {
        return match align_single_read(idx, raw_r1, cfg, scratch) {
            SingleAlignOutcome::Mapped(a1) => PairedAlignOutcome::SingleMapped {
                r1: Some(a1),
                r2: None,
            },
            SingleAlignOutcome::OffTargetDecoy { .. } => PairedAlignOutcome::OffTargetDecoy,
            SingleAlignOutcome::Unmapped => PairedAlignOutcome::Unmapped,
        };
    }

    let r1_clean = is_clean_upper_acgt(raw_r1);
    let r1_fwd: &[u8] = if r1_clean {
        raw_r1
    } else {
        scratch.r1_fwd.clear();
        append_normalized(raw_r1, &mut scratch.r1_fwd);
        scratch.r1_fwd.as_slice()
    };
    let mut r1_rc_ready = false;

    let r2_clean = is_clean_upper_acgt(raw_r2);
    let r2_fwd: &[u8] = if r2_clean {
        raw_r2
    } else {
        scratch.r2_fwd.clear();
        append_normalized(raw_r2, &mut scratch.r2_fwd);
        scratch.r2_fwd.as_slice()
    };
    let mut r2_rc_ready = false;

    let max_r1 = (r1_fwd.len() as i32) * cfg.match_score;
    let max_r2 = (r2_fwd.len() as i32) * cfg.match_score;
    let min_r1 = ((max_r1 as f32) * cfg.min_score_frac).round() as i32;
    let min_r2 = ((max_r2 as f32) * cfg.min_score_frac).round() as i32;

    // Strided 2-pass R1 seeding + direct clean verification + anchored-mate R2 fast path:
    // On clean unique pairs (~65% of WES), Pass 1 probes only half of R1's minimizers (~15),
    // verifies R1 directly via 12-ns u64 XOR, and verifies R2 inside R1's target — skipping Pass 2
    // odd minimizers, `OpenSeedTable`, all R2 minimizers/DRAM lookups, Gotoh DP, and decoy checks!
    let mut r1_hits: SmallVec<[ReadAlignment; 4]> = SmallVec::new();
    let mut r2_hits: SmallVec<[ReadAlignment; 4]> = SmallVec::new();
    let mut r1_stopped_early = false;
    let mut r2_stopped_early = false;

    let r1_fast_verified = if let Some(lock) = collect_target_seeds_strided(
        idx,
        r1_fwd,
        cfg.max_target_candidates,
        &mut scratch.seed_r1,
    ) {
        if let Some(a1) = verify_fast_clean_target(
            idx,
            lock,
            raw_r1,
            r1_fwd,
            r1_clean,
            &mut scratch.r1_rc,
            &mut r1_rc_ready,
            cfg,
            &mut scratch.ref_buf,
        ) {
            if a1.score >= min_r1 {
                if let Some((mut r2, ins, is_f1r2)) = try_anchored_mate_fast_path(
                    idx,
                    &a1,
                    raw_r2,
                    r2_fwd,
                    r2_clean,
                    &mut scratch.r2_rc,
                    &mut r2_rc_ready,
                    min_r2,
                    cfg,
                    &mut scratch.ref_buf,
                ) {
                    let mut r1 = a1;
                    let pscore = r1.score + r2.score;
                    let pair_mapq = compute_mapq(pscore, 0, max_r1 + max_r2, 1);
                    r1.mapq = pair_mapq;
                    r2.mapq = pair_mapq;
                    return PairedAlignOutcome::Concordant {
                        r1,
                        r2,
                        pair_score: pscore,
                        pair_second_best: 0,
                        pair_mapq,
                        insert_size: ins,
                        is_f1r2,
                    };
                }
                r1_hits.push(a1);
                true
            } else {
                finish_target_seeds_from_fast_lock(
                    idx,
                    r1_fwd.len(),
                    cfg.max_target_candidates,
                    lock,
                    &mut scratch.seed_r1,
                );
                false
            }
        } else {
            finish_target_seeds_from_fast_lock(
                idx,
                r1_fwd.len(),
                cfg.max_target_candidates,
                lock,
                &mut scratch.seed_r1,
            );
            false
        }
    } else {
        false
    };

    if r1_fast_verified {
        // R1 is verified clean & unique; anchored R2 declined (e.g., R2 indel/clip/cross-target).
        // Seed & extend R2 using strided 2-pass without re-extending R1!
        let r2_fast_ok = if let Some(lock2) = collect_target_seeds_strided(
            idx,
            r2_fwd,
            cfg.max_target_candidates,
            &mut scratch.seed_r2,
        ) {
            if let Some(a2) = verify_fast_clean_target(
                idx,
                lock2,
                raw_r2,
                r2_fwd,
                r2_clean,
                &mut scratch.r2_rc,
                &mut r2_rc_ready,
                cfg,
                &mut scratch.ref_buf,
            ) {
                if a2.score >= min_r2 {
                    r2_hits.push(a2);
                    true
                } else {
                    finish_target_seeds_from_fast_lock(
                        idx,
                        r2_fwd.len(),
                        cfg.max_target_candidates,
                        lock2,
                        &mut scratch.seed_r2,
                    );
                    false
                }
            } else {
                finish_target_seeds_from_fast_lock(
                    idx,
                    r2_fwd.len(),
                    cfg.max_target_candidates,
                    lock2,
                    &mut scratch.seed_r2,
                );
                false
            }
        } else {
            false
        };
        if !r2_fast_ok {
            boost_paired_target_intersection(
                idx,
                &mut scratch.seed_r1,
                &mut scratch.seed_r2,
                cfg.max_insert_size,
            );
            extend_target_candidates(
                idx,
                raw_r2,
                r2_fwd,
                r2_clean,
                &mut scratch.r2_rc,
                &mut r2_rc_ready,
                &scratch.seed_r2,
                cfg,
                &mut scratch.ref_buf,
                &mut scratch.gotoh,
                &mut r2_hits,
            );
        }
    } else {
        let min_coll_r1_anchor = if r1_fwd.len() >= 60 { 2u16 } else { 1u16 };
        let r1_cands = &scratch.seed_r1.target_candidates;
        let r1_unique_anchor = scratch.seed_r1.decoy_collision_hits < min_coll_r1_anchor
            && r1_cands.len() == 1
            && r1_cands[0].hit_count >= 4;

        if r1_unique_anchor {
            extend_target_candidates(
                idx,
                raw_r1,
                r1_fwd,
                r1_clean,
                &mut scratch.r1_rc,
                &mut r1_rc_ready,
                &scratch.seed_r1,
                cfg,
                &mut scratch.ref_buf,
                &mut scratch.gotoh,
                &mut r1_hits,
            );
            if r1_hits.len() == 1 {
                let a1 = &r1_hits[0];
                let t1_len = idx.targets()[a1.target_id as usize].seq_len;
                let a1_boundary_only_clip = (a1.left_clip == 0 || a1.local_start == 0)
                    && (a1.right_clip == 0 || a1.local_start + a1.ref_len == t1_len);
                if a1_boundary_only_clip
                    && a1.indels == 0
                    && a1.mismatches <= 2
                    && a1.score >= max_r1 - 12
                {
                    if let Some((mut r2, ins, is_f1r2)) = try_anchored_mate_fast_path(
                        idx,
                        a1,
                        raw_r2,
                        r2_fwd,
                        r2_clean,
                        &mut scratch.r2_rc,
                        &mut r2_rc_ready,
                        min_r2,
                        cfg,
                        &mut scratch.ref_buf,
                    ) {
                        let mut r1 = r1_hits.swap_remove(0);
                        let pscore = r1.score + r2.score;
                        let pair_mapq = compute_mapq(pscore, 0, max_r1 + max_r2, 1);
                        r1.mapq = pair_mapq;
                        r2.mapq = pair_mapq;
                        r1.second_best_score = 0;
                        r2.second_best_score = 0;
                        r1.decoy_best_score = 0;
                        r2.decoy_best_score = 0;
                        return PairedAlignOutcome::Concordant {
                            r1,
                            r2,
                            pair_score: pscore,
                            pair_second_best: 0,
                            pair_mapq,
                            insert_size: ins,
                            is_f1r2,
                        };
                    }
                }
            }
            // Anchored fast-path declined: seed & extend R2 using strided 2-pass without re-extending R1!
            let r2_fast_ok = if let Some(lock2) = collect_target_seeds_strided(
                idx,
                r2_fwd,
                cfg.max_target_candidates,
                &mut scratch.seed_r2,
            ) {
                if let Some(a2) = verify_fast_clean_target(
                    idx,
                    lock2,
                    raw_r2,
                    r2_fwd,
                    r2_clean,
                    &mut scratch.r2_rc,
                    &mut r2_rc_ready,
                    cfg,
                    &mut scratch.ref_buf,
                ) {
                    if a2.score >= min_r2 {
                        r2_hits.push(a2);
                        true
                    } else {
                        finish_target_seeds_from_fast_lock(
                            idx,
                            r2_fwd.len(),
                            cfg.max_target_candidates,
                            lock2,
                            &mut scratch.seed_r2,
                        );
                        false
                    }
                } else {
                    finish_target_seeds_from_fast_lock(
                        idx,
                        r2_fwd.len(),
                        cfg.max_target_candidates,
                        lock2,
                        &mut scratch.seed_r2,
                    );
                    false
                }
            } else {
                false
            };
            if !r2_fast_ok {
                boost_paired_target_intersection(
                    idx,
                    &mut scratch.seed_r1,
                    &mut scratch.seed_r2,
                    cfg.max_insert_size,
                );
                extend_target_candidates(
                    idx,
                    raw_r2,
                    r2_fwd,
                    r2_clean,
                    &mut scratch.r2_rc,
                    &mut r2_rc_ready,
                    &scratch.seed_r2,
                    cfg,
                    &mut scratch.ref_buf,
                    &mut scratch.gotoh,
                    &mut r2_hits,
                );
            }
        } else {
            let r2_fast_ok = if let Some(lock2) = collect_target_seeds_strided(
                idx,
                r2_fwd,
                cfg.max_target_candidates,
                &mut scratch.seed_r2,
            ) {
                if let Some(a2) = verify_fast_clean_target(
                    idx,
                    lock2,
                    raw_r2,
                    r2_fwd,
                    r2_clean,
                    &mut scratch.r2_rc,
                    &mut r2_rc_ready,
                    cfg,
                    &mut scratch.ref_buf,
                ) {
                    if a2.score >= min_r2 {
                        r2_hits.push(a2);
                        true
                    } else {
                        finish_target_seeds_from_fast_lock(
                            idx,
                            r2_fwd.len(),
                            cfg.max_target_candidates,
                            lock2,
                            &mut scratch.seed_r2,
                        );
                        false
                    }
                } else {
                    finish_target_seeds_from_fast_lock(
                        idx,
                        r2_fwd.len(),
                        cfg.max_target_candidates,
                        lock2,
                        &mut scratch.seed_r2,
                    );
                    false
                }
            } else {
                false
            };
            let any_boost = boost_paired_target_intersection(
                idx,
                &mut scratch.seed_r1,
                &mut scratch.seed_r2,
                cfg.max_insert_size,
            );

            r1_stopped_early = extend_target_candidates_opt(
                idx,
                raw_r1,
                r1_fwd,
                r1_clean,
                &mut scratch.r1_rc,
                &mut r1_rc_ready,
                &scratch.seed_r1,
                any_boost,
                cfg,
                &mut scratch.ref_buf,
                &mut scratch.gotoh,
                &mut r1_hits,
            );
            if !r2_fast_ok {
                r2_stopped_early = extend_target_candidates_opt(
                    idx,
                    raw_r2,
                    r2_fwd,
                    r2_clean,
                    &mut scratch.r2_rc,
                    &mut r2_rc_ready,
                    &scratch.seed_r2,
                    any_boost,
                    cfg,
                    &mut scratch.ref_buf,
                    &mut scratch.gotoh,
                    &mut r2_hits,
                );
            }
        }
    }

    // Check if pair-boosted candidates already form a strict FR concordant pair; if not and either
    // mate stopped early before unboosted candidates (rare <0.5% RF outies), finish extending them
    // so discordant/single-mate alignment remains 100% bit-identical.
    if r1_stopped_early || r2_stopped_early {
        let mut has_fr = false;
        'fr_chk: for a1 in &r1_hits {
            for a2 in &r2_hits {
                if a1.chrom_id != a2.chrom_id || a1.is_rc == a2.is_rc {
                    continue;
                }
                let (left_start, right_start, right_end) = if !a1.is_rc {
                    (
                        a1.genomic_start,
                        a2.genomic_start,
                        a2.genomic_start + a2.ref_len.saturating_sub(1),
                    )
                } else {
                    (
                        a2.genomic_start,
                        a1.genomic_start,
                        a1.genomic_start + a1.ref_len.saturating_sub(1),
                    )
                };
                if right_start.saturating_add(10) >= left_start
                    && right_end >= left_start
                    && (right_end - left_start + 1) <= cfg.max_insert_size
                {
                    has_fr = true;
                    break 'fr_chk;
                }
            }
        }
        if !has_fr {
            if r1_stopped_early {
                finish_unboosted_target_candidates(
                    idx,
                    raw_r1,
                    r1_fwd,
                    r1_clean,
                    &mut scratch.r1_rc,
                    &mut r1_rc_ready,
                    &scratch.seed_r1,
                    cfg,
                    &mut scratch.ref_buf,
                    &mut scratch.gotoh,
                    &mut r1_hits,
                );
            }
            if r2_stopped_early {
                finish_unboosted_target_candidates(
                    idx,
                    raw_r2,
                    r2_fwd,
                    r2_clean,
                    &mut scratch.r2_rc,
                    &mut r2_rc_ready,
                    &scratch.seed_r2,
                    cfg,
                    &mut scratch.ref_buf,
                    &mut scratch.gotoh,
                    &mut r2_hits,
                );
            }
        }
    }

    // Anchored cross-target mate rescue if one mate mapped cleanly and the other failed seeding
    let mut r1_was_rescued = false;
    let mut r2_was_rescued = false;
    if cfg.enable_mate_rescue {
        if !r1_hits.is_empty() && r2_hits.is_empty() {
            if let Some(rescued) = rescue_mate_near(
                idx,
                &r1_hits[0],
                raw_r2,
                r2_fwd,
                r2_clean,
                &mut scratch.r2_rc,
                &mut r2_rc_ready,
                cfg,
                &mut scratch.ref_buf,
                &mut scratch.gotoh,
            ) {
                r2_hits.push(rescued);
                r2_was_rescued = true;
            }
        } else if r1_hits.is_empty() && !r2_hits.is_empty() {
            if let Some(rescued) = rescue_mate_near(
                idx,
                &r2_hits[0],
                raw_r1,
                r1_fwd,
                r1_clean,
                &mut scratch.r1_rc,
                &mut r1_rc_ready,
                cfg,
                &mut scratch.ref_buf,
                &mut scratch.gotoh,
            ) {
                r1_hits.push(rescued);
                r1_was_rescued = true;
            }
        }
    }

    // Fast off-target shortcut: if NEITHER mate mapped to any target (even after rescue),
    // classify OffTargetDecoy vs Unmapped via short-circuit decoy seed hit-count without Gotoh DP!
    if r1_hits.is_empty() && r2_hits.is_empty() {
        if !idx.decoys().is_empty() {
            let min_h1 = if r1_fwd.len() >= 60 { 3u16 } else { 2u16 };
            if has_decoy_seed_cluster(idx, r1_fwd.len(), min_h1, &mut scratch.seed_r1) {
                return PairedAlignOutcome::OffTargetDecoy;
            }
            let min_h2 = if r2_fwd.len() >= 60 { 3u16 } else { 2u16 };
            if has_decoy_seed_cluster(idx, r2_fwd.len(), min_h2, &mut scratch.seed_r2) {
                return PairedAlignOutcome::OffTargetDecoy;
            }
        }
        return PairedAlignOutcome::Unmapped;
    }

    // Score all strict FR concordant target pairs FIRST so we know whether the winning pair
    // sits inside a unique target tile (0 decoy lookups!) or a paralogous tile!
    type PairCand = (usize, usize, i32, u32, bool);
    let mut concordant_pairs: SmallVec<[PairCand; 8]> = SmallVec::new();
    for (i, a1) in r1_hits.iter().enumerate() {
        for (j, a2) in r2_hits.iter().enumerate() {
            if a1.chrom_id != a2.chrom_id || a1.is_rc == a2.is_rc {
                continue;
            }
            let (left_start, right_start, right_end, is_f1r2) = if !a1.is_rc {
                (a1.genomic_start, a2.genomic_start, a2.genomic_start + a2.ref_len.saturating_sub(1), true)
            } else {
                (a2.genomic_start, a1.genomic_start, a1.genomic_start + a1.ref_len.saturating_sub(1), false)
            };
            // Strict FR inward orientation check (rejects RF outie pairs while allowing <=10 bp read-through)
            if right_start.saturating_add(10) < left_start || right_end < left_start {
                continue;
            }
            let ins = right_end - left_start + 1;
            if ins > cfg.max_insert_size {
                continue;
            }
            let pscore = a1.score + a2.score;
            concordant_pairs.push((i, j, pscore, ins, is_f1r2));
        }
    }
    let mut best_pair: Option<(usize, usize, i32, u32, bool)> = None;
    let mut second_pair_score = 0i32;
    for &(i, j, pscore, ins, is_f1r2) in &concordant_pairs {
        match best_pair {
            None => best_pair = Some((i, j, pscore, ins, is_f1r2)),
            Some((_, _, cur_best, _, _)) => {
                if pscore > cur_best {
                    second_pair_score = cur_best;
                    best_pair = Some((i, j, pscore, ins, is_f1r2));
                } else if pscore > second_pair_score {
                    second_pair_score = pscore;
                }
            }
        }
    }
    let mut near_ties: u32 = if let Some((_, _, cur_best, _, _)) = best_pair {
        concordant_pairs
            .iter()
            .filter(|&&(_, _, ps, _, _)| cur_best - ps <= 4)
            .count() as u32
    } else {
        0
    };

    let r1_best_score = r1_hits.first().map(|h| h.score).unwrap_or(0);
    let r1_best_hits = scratch.seed_r1.target_candidates.first().map(|c| c.hit_count).unwrap_or(0);
    let r2_best_score = r2_hits.first().map(|h| h.score).unwrap_or(0);
    let r2_best_hits = scratch.seed_r2.target_candidates.first().map(|c| c.hit_count).unwrap_or(0);

    if let Some((i, j, pscore, ins, is_f1r2)) = best_pair {
        let a1 = &r1_hits[i];
        let a2 = &r2_hits[j];
        let min_coll_r1 = if r1_fwd.len() >= 60 { 2u16 } else { 1u16 };
        let min_coll_r2 = if r2_fwd.len() >= 60 { 2u16 } else { 1u16 };
        // `best_concordant_decoy_pair_score` is strictly 0 unless BOTH mates match a decoy!
        // Therefore, a concordant target pair can ONLY be rivaled by a decoy pair when BOTH
        // mates individually have decoy seed collisions, were rescued without target seeds,
        // or are divergent on a decoy-homologous target tile.
        let t1_len = idx.targets()[a1.target_id as usize].seq_len;
        let t2_len = idx.targets()[a2.target_id as usize].seq_len;
        let a1_int_clip = (a1.left_clip > 0 && a1.local_start > 0)
            || (a1.right_clip > 0 && a1.local_start + a1.ref_len < t1_len);
        let a2_int_clip = (a2.left_clip > 0 && a2.local_start > 0)
            || (a2.right_clip > 0 && a2.local_start + a2.ref_len < t2_len);
        let r1_divergent = a1.score < max_r1 - 12 || a1.indels > 0 || a1_int_clip;
        let r2_divergent = a2.score < max_r2 - 12 || a2.indels > 0 || a2_int_clip;
        let r1_can_hit_decoy = r1_was_rescued
            || scratch.seed_r1.decoy_collision_hits >= min_coll_r1
            || (r1_divergent
                && (!idx.has_decoy_bitmap()
                    || idx.target_range_has_decoy(
                        a1.target_id,
                        a1.local_start,
                        a1.local_start + a1.ref_len,
                    )));
        let r2_can_hit_decoy = r2_was_rescued
            || scratch.seed_r2.decoy_collision_hits >= min_coll_r2
            || (r2_divergent
                && (!idx.has_decoy_bitmap()
                    || idx.target_range_has_decoy(
                        a2.target_id,
                        a2.local_start,
                        a2.local_start + a2.ref_len,
                    )));
        let need_decoy = !idx.decoys().is_empty() && r1_can_hit_decoy && r2_can_hit_decoy;

        let mut decoy_r1 = 0i32;
        let mut decoy_r2 = 0i32;
        let mut decoy_pair_score = 0i32;
        if need_decoy {
            // Seed the sparser decoy-collision mate first; if it has 0 decoy clusters, skip the
            // other mate's decoy seeding + both Gotoh decoy extensions completely!
            let r1_first = scratch.seed_r1.decoy_collision_hits <= scratch.seed_r2.decoy_collision_hits;
            let both_have_seeds = if r1_first {
                collect_decoy_seeds(idx, r1_fwd.len(), cfg.max_decoy_candidates, &mut scratch.seed_r1);
                if scratch.seed_r1.decoy_candidates.is_empty() {
                    false
                } else {
                    collect_decoy_seeds(idx, r2_fwd.len(), cfg.max_decoy_candidates, &mut scratch.seed_r2);
                    !scratch.seed_r2.decoy_candidates.is_empty()
                }
            } else {
                collect_decoy_seeds(idx, r2_fwd.len(), cfg.max_decoy_candidates, &mut scratch.seed_r2);
                if scratch.seed_r2.decoy_candidates.is_empty() {
                    false
                } else {
                    collect_decoy_seeds(idx, r1_fwd.len(), cfg.max_decoy_candidates, &mut scratch.seed_r1);
                    !scratch.seed_r1.decoy_candidates.is_empty()
                }
            };
            if both_have_seeds {
                boost_paired_decoy_intersection(&mut scratch.seed_r1, &mut scratch.seed_r2, cfg.max_insert_size);
                let mut r1_decoys: SmallVec<[DecoyScoredHit; 4]> = SmallVec::new();
                let mut r2_decoys: SmallVec<[DecoyScoredHit; 4]> = SmallVec::new();
                // Extend whichever mate has fewer decoy candidates first; if it fails to clear its
                // lossless floor, skip the other mate's decoy Gotoh DP completely!
                if scratch.seed_r1.decoy_candidates.len() <= scratch.seed_r2.decoy_candidates.len()
                {
                    let floor_r1 = (pscore - max_r2 - 48).max(0);
                    decoy_r1 = extend_decoy_candidates_seeded(
                        idx,
                        raw_r1,
                        r1_fwd,
                        r1_clean,
                        &mut scratch.r1_rc,
                        &mut r1_rc_ready,
                        &scratch.seed_r1,
                        r1_best_score,
                        r1_best_hits,
                        floor_r1,
                        cfg,
                        &mut scratch.ref_buf,
                        &mut scratch.gotoh,
                        &mut r1_decoys,
                    );
                    if decoy_r1 > 0 {
                        decoy_r2 = extend_decoy_candidates_paired_second(
                            idx,
                            raw_r2,
                            r2_fwd,
                            r2_clean,
                            &mut scratch.r2_rc,
                            &mut r2_rc_ready,
                            &scratch.seed_r2,
                            r2_best_score,
                            r2_best_hits,
                            &r1_decoys,
                            decoy_r1,
                            pscore,
                            cfg,
                            &mut scratch.ref_buf,
                            &mut scratch.gotoh,
                            &mut r2_decoys,
                        );
                        decoy_pair_score = best_concordant_decoy_pair_score(
                            &r1_decoys,
                            &r2_decoys,
                            decoy_r1,
                            decoy_r2,
                            cfg,
                        );
                    }
                } else {
                    let floor_r2 = (pscore - max_r1 - 48).max(0);
                    decoy_r2 = extend_decoy_candidates_seeded(
                        idx,
                        raw_r2,
                        r2_fwd,
                        r2_clean,
                        &mut scratch.r2_rc,
                        &mut r2_rc_ready,
                        &scratch.seed_r2,
                        r2_best_score,
                        r2_best_hits,
                        floor_r2,
                        cfg,
                        &mut scratch.ref_buf,
                        &mut scratch.gotoh,
                        &mut r2_decoys,
                    );
                    if decoy_r2 > 0 {
                        decoy_r1 = extend_decoy_candidates_paired_second(
                            idx,
                            raw_r1,
                            r1_fwd,
                            r1_clean,
                            &mut scratch.r1_rc,
                            &mut r1_rc_ready,
                            &scratch.seed_r1,
                            r1_best_score,
                            r1_best_hits,
                            &r2_decoys,
                            decoy_r2,
                            pscore,
                            cfg,
                            &mut scratch.ref_buf,
                            &mut scratch.gotoh,
                            &mut r1_decoys,
                        );
                        decoy_pair_score = best_concordant_decoy_pair_score(
                            &r1_decoys,
                            &r2_decoys,
                            decoy_r1,
                            decoy_r2,
                            cfg,
                        );
                    }
                }
            }
        }

        if decoy_pair_score > pscore {
            return PairedAlignOutcome::OffTargetDecoy;
        }
        let as2 = second_pair_score.max(decoy_pair_score);
        if decoy_pair_score > 0 && pscore - decoy_pair_score <= 4 {
            near_ties += 1;
        }
        let pair_mapq = compute_mapq(pscore, as2, max_r1 + max_r2, near_ties);
        let mut r1 = r1_hits.swap_remove(i);
        let mut r2 = r2_hits.swap_remove(j);
        r1.mapq = pair_mapq;
        r2.mapq = pair_mapq;
        r1.second_best_score = as2;
        r2.second_best_score = as2;
        r1.decoy_best_score = decoy_r1;
        r2.decoy_best_score = decoy_r2;
        return PairedAlignOutcome::Concordant {
            r1,
            r2,
            pair_score: pscore,
            pair_second_best: as2,
            pair_mapq,
            insert_size: ins,
            is_f1r2,
        };
    }

    // Fall back to discordant / single-mate mapped (validate decoys only on mates that need it!)
    let mut r1_decoys: SmallVec<[DecoyScoredHit; 4]> = SmallVec::new();
    let mut r2_decoys: SmallVec<[DecoyScoredHit; 4]> = SmallVec::new();
    let min_coll_r1 = if r1_fwd.len() >= 60 { 2u16 } else { 1u16 };
    let min_coll_r2 = if r2_fwd.len() >= 60 { 2u16 } else { 1u16 };
    let need_d1 = !idx.decoys().is_empty()
        && r1_hits.first().is_some_and(|h| {
            let has_seed = scratch.seed_r1.decoy_collision_hits >= min_coll_r1;
            let on_tile = !idx.has_decoy_bitmap()
                || idx.target_range_has_decoy(h.target_id, h.local_start, h.local_start + h.ref_len);
            has_seed
                || (on_tile
                    && (h.score < max_r1 - 12 || h.indels > 0 || h.total_clips() > 0))
        });
    let need_d2 = !idx.decoys().is_empty()
        && r2_hits.first().is_some_and(|h| {
            let has_seed = scratch.seed_r2.decoy_collision_hits >= min_coll_r2;
            let on_tile = !idx.has_decoy_bitmap()
                || idx.target_range_has_decoy(h.target_id, h.local_start, h.local_start + h.ref_len);
            has_seed
                || (on_tile
                    && (h.score < max_r2 - 12 || h.indels > 0 || h.total_clips() > 0))
        });
    let decoy_r1 = if need_d1 {
        collect_decoy_seeds(idx, r1_fwd.len(), cfg.max_decoy_candidates, &mut scratch.seed_r1);
        extend_decoy_candidates_seeded(
            idx,
            raw_r1,
            r1_fwd,
            r1_clean,
            &mut scratch.r1_rc,
            &mut r1_rc_ready,
            &scratch.seed_r1,
            r1_best_score,
            r1_best_hits,
            (r1_best_score - 48).max(0),
            cfg,
            &mut scratch.ref_buf,
            &mut scratch.gotoh,
            &mut r1_decoys,
        )
    } else {
        0
    };
    let decoy_r2 = if need_d2 {
        collect_decoy_seeds(idx, r2_fwd.len(), cfg.max_decoy_candidates, &mut scratch.seed_r2);
        extend_decoy_candidates_seeded(
            idx,
            raw_r2,
            r2_fwd,
            r2_clean,
            &mut scratch.r2_rc,
            &mut r2_rc_ready,
            &scratch.seed_r2,
            r2_best_score,
            r2_best_hits,
            (r2_best_score - 48).max(0),
            cfg,
            &mut scratch.ref_buf,
            &mut scratch.gotoh,
            &mut r2_decoys,
        )
    } else {
        0
    };

    let r1_opt = if !r1_hits.is_empty() && decoy_r1 <= r1_hits[0].score {
        let s2 = r1_hits.get(1).map(|x| x.score).unwrap_or(0).max(decoy_r1);
        let bsc = r1_hits[0].score;
        let nt = r1_hits.iter().filter(|h| bsc - h.score <= 4).count() as u32
            + u32::from(decoy_r1 > 0 && bsc - decoy_r1 <= 4);
        let mut a = r1_hits.swap_remove(0);
        a.mapq = compute_mapq(a.score, s2, max_r1, nt);
        a.second_best_score = s2;
        a.decoy_best_score = decoy_r1;
        Some(a)
    } else {
        None
    };
    let r2_opt = if !r2_hits.is_empty() && decoy_r2 <= r2_hits[0].score {
        let s2 = r2_hits.get(1).map(|x| x.score).unwrap_or(0).max(decoy_r2);
        let bsc = r2_hits[0].score;
        let nt = r2_hits.iter().filter(|h| bsc - h.score <= 4).count() as u32
            + u32::from(decoy_r2 > 0 && bsc - decoy_r2 <= 4);
        let mut a = r2_hits.swap_remove(0);
        a.mapq = compute_mapq(a.score, s2, max_r2, nt);
        a.second_best_score = s2;
        a.decoy_best_score = decoy_r2;
        Some(a)
    } else {
        None
    };

    if r1_opt.is_some() || r2_opt.is_some() {
        PairedAlignOutcome::SingleMapped {
            r1: r1_opt,
            r2: r2_opt,
        }
    } else if decoy_r1 >= min_r1 || decoy_r2 >= min_r2 {
        PairedAlignOutcome::OffTargetDecoy
    } else {
        PairedAlignOutcome::Unmapped
    }
}
