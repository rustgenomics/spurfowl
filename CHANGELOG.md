# Changelog

All notable changes to Spurfowl are documented in this file.

## [0.4.5] - 2026-12-20

### Changed
- **Synced `genomics-core`, `genomics-qc`, and `genomics-anno` from `0.3.3` to `0.4.0`:**
  - Expanded embedded GRCh38 DepMap/CCLE fingerprint panel to `8,000` SNPs × `1,069` cell lines (`+2,900` ENCODE cCRE/DHS open-chromatin SNPs, `+1,100` GENCODE v50 exon/3'-UTR SNPs, `WTC11` & `GM23338`/`PGP1` iPSC lines).
  - `>350×` faster 2-line mixture solver, lossless grey-zone `.fp_sites.tsv.gz` reporting, 50:50 `Contam_Alpha` fixes, and 4-bitvector `cohort-qc` with donor clustering.
  - Unified `Contam_Status` to `"Insufficient"` at the 15-site floor across `spurfowl-core`, `spurfowl-cli`, and `genomics-qc`.

## [0.4.4] - 2026-12-20

### Changed
- **Synced `genomics-core`, `genomics-qc`, and `genomics-anno` from `0.3.1` to `0.3.3`:**
  - Two-stage aneuploidy-safe `Contam_Alpha` Beta-Binomial MLE eliminating `>25%` contamination saturation/dip on aneuploid and high-mixture samples.
  - Near-50/50 2-line mixture rescue with `top_matches` deduplication.
  - Trace-regime (`<3%`) minor-line Bonferroni specificity gate preventing false mixture calls on pure lines.

## [0.4.3] - 2026-12-20

### Performance
- **Pass 1 `align` + pileup fast paths (`align/seed.rs`, `align/extend.rs`, `pileup.rs`, `index/format.rs`):**
  - Strided 2-pass minimizer seeding with 1-entry hot-slot cache, bypassing the unused 16 MiB `target_bloom`.
  - Lossless `u64 decoy_possible_mask`, sound concordant decoy pairing check, sparser-mate-first decoy extension, 5-bp exact anchor pre-screen, and 8-byte `u64` XOR ungapped alignment verification.
  - Zero-copy `SmallVec`-free 8-byte `u64` XOR ungapped merge fast paths for single reads and overlapping paired-end mates (handling mismatches, discordant overlaps, and sparse bit-scanned tracked SNPs).
- **Pass 2 deterministic 8-shard target-partitioned parallel `merge` (`pileup.rs`, `active_region.rs`):**
  - Fixed 8-shard contiguous target partitioning balanced by padded target length with zero-copy `split_at_mut` (`#![forbid(unsafe_code)]`) across `target_depth`, `bg_tiles`, `target_read_counts`, `target_base_counts`, and `msi_counts`, plus per-shard `ActiveRegionCollector` budgets (`merge_disjoint_shards`).
  - Sequential Stage-A dedup/routing emitting 12-byte zero-copy `ShardWorkItem` handles into adaptive persistent Stage-B shard worker threads (`2.2×–4.95×` faster `merge` with 100% `-t` SHA-256 bit-reproducibility across `-t 1`, `-t 4`, `-t 8`, `-t 12`, and `-t 16`).
- **Sync to `genomics-rs 0.3.1` (`genomics-core`, `genomics-qc`, `genomics-anno`):**
  - `2.06×–3.18×` faster anti-diagonal `i16` NEON Gotoh DP in `genomics-core::gotoh`.
  - Upgraded zero-external-file built-in QC panel to `4,000` GRCh38 FP SNPs × `1,067` cell lines and `35` microbial/viral/cross-species taxa + `17` PerturbAtlas vector cassettes.
- **Verified Benchmarks (Apple M4 Max):**
  - **GIAB HG002 (`SRR14724472`, 18.65M PE):** `32.40 s → 23.73 s` @ `-t 12` (`-26.8%` vs `v0.4.2`, `-35.6%` vs `v0.2.0`), `align 25.69 s → 18.00 s`, `merge 20.63 s → 4.17 s` (`-t 8`) / `7.79 s` (`-t 12`), `11/11` outputs SHA-256 bit-identical (`-t 8 == -t 12 == -t 16`), exact accuracy parity (`98.30%` SNV F1, `93.06%` Indel F1, `0` evicted tiles).
  - **SEQC2 HCC1395 / HCC1395BL (`68.4M` PE paired `compare`):** `110.75 s` @ `-t 12` (`1.25 GiB` peak footprint, `0` evicted tiles), exact somatic parity (`76.85%` SNV F1, `70.83%` Indel F1).

## [0.4.2] - 2026-12-19
- Synced `genomics-core`, `genomics-qc`, and `genomics-anno` to `0.2.1`.

## [0.4.1] - 2026-12-18
- Synced to `genomics-rs 0.2.0` (`2,000`-SNP × `1,067`-cell-line built-in panel) and migrated to `estimate_ref_free_contam`.

## [0.4.0] - 2026-12-18
- Diploid `(h1, h2)` haplotype-pair Pair-HMM scoring, 4.1× faster active-region engine, 1 GiB active-region arena (`0` evicted tiles on WES), SEQC2 deletion-span & large-indel somatic recovery (`+19.55 pp` Indel F1), overlapping R1/R2 mate-collapse hardening, and `genomics-rs 0.1.7` (`GnomadIndels` tumor-only filtering).
