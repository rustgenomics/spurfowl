# Changelog

All notable changes to Spurfowl are documented in this file.

## [0.5.1] - 2026-12-23

### Fixed
- **Deep-WES / Inline Duplex-UMI Active-Region Hardening (`active_region.rs`, `pileup.rs`):**
  - Restored the strictly interior CIGAR tip-indel guard (`aln_q_off >= 8` from both aligned ends) so `3–5 bp` inline duplex UMI artifacts (e.g., `COLO829`/`COLO829BL` 175×/182× WES) cannot flood the `1024 MiB` active-region arena, eliminating `3.70M` / `5.19M` arena dropped reads (`→ 0` / `0`) and cutting peak memory by `1.03 GiB` (`5.29 GiB → 4.26 GiB`).
  - Added `was_evicted` tracking on `ActiveTileBuffer`, restricted reservoir scaling strictly to non-evicted capped tiles, stopped scaling non-event ALT reads by `ref_scale`, raised the raw-ALT sub-scaling floor (`4 → 8`), and required `alt_cnt_raw >= 3` for `TumorHaplotypeProbe` export — collapsing `COLO829` HC Indel FPs from `248 → 3` (`3.09% → 66.67%` F1) and restoring `TMB` (`13.41 → 5.80/Mb`).
  - Restored read-end mismatch distance `dist_end >= 8` and tightened `clustered_mm` spacing (`<= 6 bp`).
- **Paired Somatic LOD & Triploid/Tetraploid TiN Rescue (`compare.rs`):**
  - Restored `PairedSomaticConfig::default().min_tlod` from `5.0 → 6.3` (cutting low-LOD `5.0–6.3` SNV FPs across deep WES while preserving sub-5% VAF sensitivity) and lowered the deep-WES (`normal_dp >= 100`) `tin_index_hop` SNV/MNV VAF floor from `0.25 → 0.20` for clonal single-copy mutations on triploid/tetraploid tumors, recovering `7/8` UV `CC>TT` MNVs on `COLO829/BL` (`87.79%` HC SNV F1, `90.42%` recall, `0` extra FPs).

### Benchmarks
- Refreshed `README.md` public WES benchmarks on `v0.5.1` (`SEQC2 HCC1395/BL`, `GIAB HG001`, `Parental HCT116`, `COLO829/BL`, and `wes_bench`).

## [0.5.0] - 2026-12-22

### Added
- **True MSIsensor-pro MSI Panel-of-Normals (`SECTION_MSI_PON` & standalone `--msi-pon`):**
  - Dual-path per-locus normal MSI PoN loading in `spurfowl profile` (`--msi-pon <file.msipon.tsv[.gz]>` taking precedence over embedded `.gann` `SECTION_MSI_PON`, with independent `n_normals >= 5` fallback to `.gann`), cross-ancestry germline polymorphism masking (`Germline_Poly_Rate >= 5%`), and unified `collapse_msi_rel7` projection across mono-, di-, and trinucleotide repeats (`0/390 = 0.00%` FP on PoN-covered loci in live 1000G Phase 3 PCR+ WES validation).
  - New `spurfowl build-msi-pon` subcommand (with manifest-relative path resolution and canonicalized `.sprof` deduplication), `spurfowl build-db --msi-pon` for embedding `SECTION_MSI_PON` into `.gann v1`, and `MSI PoN Loci` reporting in `spurfowl inspect-db`.
  - Reproducible zero-disk 1000 Genomes Phase 3 PCR+ WES MSI PoN builder (`scripts/build_1000g_msi_pon.sh`, streaming `sracha fastq --split interleaved -Z | spurfowl profile --interleaved -1 -`) and population BioProject guide (`scripts/1000g_wes_normals_guide.md`).
- **Overdispersed Dirichlet-Multinomial PoN-Free MSI Fallback (`biomarkers.rs`):**
  - Closed-form 7-bin Dirichlet-Multinomial LRT (`N_eff ≈ 35–55`) comparing unconstrained length histograms against strictly monotonic sub-geometric PCR stutter (`H0_stutter`, absorbing `300×–1000×` stutter across `10..=35 bp`) and diploid germline-offset priors (`H0_germ`), plus unimodal private germline het (with WT-calibrated `>= 20 bp` stutter tails) and homozygous `-2..-4 bp` germline deletion guards while recovering `30%–70%` purity multi-step somatic ladders (`BAT-25`, `NR-21`, `HP18`).

### Changed
- **Allele-Specific CNV Polish (`cnv.rs`):**
  - Added smooth SNP-count shrinkage `n / (n + 10)` on segment `err_baf` (replacing the hard `>= 3` SNP cutoff) and replaced the discontinuous `psi >= 3.2` WGD prior step with a C¹ smoothstep ramp over `psi ∈ [2.95, 3.40]`.
- **Synced `genomics-core`, `genomics-qc`, and `genomics-anno` from `0.4.4` to `0.4.5`** (adding optional `.gann` `SECTION_MSI_PON` support).

## [0.4.6] - 2026-12-21

### Fixed
- **Allele-Specific CNV, WGD, Low-Purity & Sex-Chromosome Calling (`cnv.rs`):**
  - Winsorized linear-scale autosomal `log2R` centering, expanded `(3,0)`/`(3,3)` grid & `(3,1)`/`(3,0)` HMM states, and noise-invariant additive WGD fit margin (`best_non_wgd_fit - fit_loss >= 0.0025`) with smooth low-purity HomDel prior (`0.15 * homdel_w * (1 - alpha)^4`), recovering `4n` WGD and near-triploid (`3.3n`) tumors without flipping diploid/subclonal-diploid or `15–25%` HomDel tumors to tetraploid.
  - Method-of-moments empirical BAF overdispersion `rho` (floored at `0.015`) estimated from matched-normal / balanced autosomal het SNPs + Diploid-Null LRT gating and unconditional multi-seed Pass-1 (`0.65`, `0.22`) + widened tumor-only het window (`0.08..=0.92`): `0/400` false CNVs across overdispersed normals (`rho = 0.010–0.060`) while recovering `15–20%` low-purity tumors and sub-chromosomal arms masked by focal amplifications.
  - Unified raw `y_dp / auto_dp` sex-chromosome handling without double-shifting PoN/paired baselines, plus non-PAR `chrX` het-SNP separation in `TO-Raw` mode restoring male complete/partial LOY (`chrX Neutral`, `chrY` loss) alongside Female XO / Turner `HemDel(1:0)`.
- **Contamination, MSI, TMB & DNA Sex QC (`biomarkers.rs`, `compare.rs`):**
  - Paired contamination anchored strictly on matched-normal confirmed homozygous sites (`estimate_contamination_with_normal`), and tumor-only 3-way BIC Stage 2 (Pure Contamination vs Pure LOH with HWE `raw_pi <= 0.52` & `p_loh ∈ [0.02, 0.25]` vs Joint Contamination+LOH with `p_loh > alpha`), eliminating `40–80%` cnLOH contamination FPs (up to `96%` purity) while accurately recovering `2–8%` real contamination in high-LOH tumors.
  - Extended tumor-only clonal homopolymer MSI from `10..=22` to `10..=35 bp` (BAT-25/BAT-26) with `>= 5 bp` deep-contraction sensitivity down to `40%` tumor purity, tract-scaled `20/28 bp` stutter envelopes (`0/6 MSS` at `300×` heavy stutter), and reference-depletion gating keeping germline `-2/-3/-4 bp` hets `MSS`.
  - TMB numerator now enforces both dense `profile.depth_at >= min_tumor_dp` and matched `normal_dp >= min_normal_dp`; DNA sex QC closes the `chrY ∈ [0.10, 0.15)` dead zone as `XY_Partial_LOY`.
- **Variant Calling, Pair-HMM & `.sprof` Checkpoints (`variants.rs`, `compare.rs`, `active_region.rs`, `sprof.rs`):**
  - Passed `non_this_cnt` (`dp - alt_cnt`) instead of `ref_cnt` into multiallelic somatic `QUAL`/`PL`, paired Fisher's exact test, and `estimate_local_ref_strand`.
  - Gated `large_indel_orient_artifact` on `concordant_pairs > 0` with strand-bias fallback for single-end libraries; guarded germline `0/1 -> 1/1` indel override with `vaf >= 0.75`; suppressed unconfirmed dirty pileup SNVs inside Pair-HMM deletion spans while exempting high-confidence (`vaf >= 0.20, mean_bq >= 25`) SNVs near passing indels from `CLIP_ARTIFACT`.
  - Widened Pair-HMM insertion band cap to `200 bp` so `48–140 bp` homozygous ITDs genotype `1/1 (VAF = 1.0)`.
  - Bumped `.sprof` checkpoint format to v5 (with v2–v4 backward-compatible reader) to preserve sparse `builtin_fp_counts`, `arena_evicted_tiles`, and `arena_dropped_reads`.

### Changed
- **Synced `genomics-core`, `genomics-qc`, and `genomics-anno` from `0.4.0` to `0.4.4`.**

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
