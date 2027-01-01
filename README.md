# Spurfowl

<img src="docs/figures/spurfowl_logo.png" align="right" width="165" alt="Spurfowl logo" />

[![CI](https://github.com/rustgenomics/spurfowl/actions/workflows/ci.yml/badge.svg)](https://github.com/rustgenomics/spurfowl/actions/workflows/ci.yml)
[![Crates.io](https://img.shields.io/crates/v/spurfowl.svg)](https://crates.io/crates/spurfowl)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25722259.svg)](https://doi.org/10.5281/zenodo.25722259)
[![MSRV](https://img.shields.io/badge/MSRV-1.87%2B-blue.svg)](https://github.com/rustgenomics/spurfowl/blob/main/Cargo.toml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://github.com/rustgenomics/spurfowl/blob/main/LICENSE)

**Single-pass, zero-BAM genomic profiling directly from whole-exome (WES) and targeted DNA panel FASTQs.**

`spurfowl` (`v0.5.1`) is part of a pure-Rust genomics suite alongside [**`langur`**](https://github.com/rustgenomics/langur) (RNA splicing/APA/expression), [**`loris`**](https://github.com/rustgenomics/loris) (RNA-seq profiling), and [**`drongo`**](https://github.com/rustgenomics/drongo) (chromatin & 3D-genome profiling), sharing `genomics-rs` (`0.4.5`) and the unified `.gann v1` companion database format. It enforces `#![forbid(unsafe_code)]`, guarantees bitwise determinism across thread counts (`-t 1 == -t 16`), writes tabix-ready SAMv1 BGZF outputs, and runs in `~1.2–1.9 GiB` peak memory on 55–85× human WES (`4.26 GiB` on 175× paired duplex-UMI WES).

<br clear="right" />

---

## Highlights

- **Targeted alignment with competitive decoys (`.sidx` v3):** Indexes capture BED intervals or GENCODE CDS/exons (padded `±200 bp` by default) alongside homologous whole-genome pseudogene decoys (*PMS2CL*, *PTENP1*, *KRASP1*, *CHEK2*, MHC) for calibrated MAPQ without emitting BAMs.
- **Automatic adapter, poly-G, and dovetail trimming:** Deterministically probes the first wave of reads to detect TruSeq, Nextera, Small RNA, DNBSEQ, or custom 12-bp adapters, trimming 3'-adapter stubs, 2-color poly-G tails, and paired-end read-through overhangs by default (opt out with `--no-adapter-trim`).
- **Deterministic deduplication & local haplotype realignment:** Collapses PCR and optical duplicates in a single streaming pass, then performs local `k=31/21` de Bruijn assembly and diploid `(h1, h2)` fragment-level Pair-HMM scoring (with up to `200 bp` ITD band width) in active tiles to call SNVs, MNVs, 1–60+ bp indels, and ITDs.
- **DNA-specific variant modeling & annotation:** Models FFPE (`C>T`/`G>A`) and 8-oxoG (`G>T`/`C>A`) orientation bias, strand bias, diploid genotypes, somatic TLOD/NLOD, and optional zero-FASTA GENCODE `MANE_Select` ORF, `c.`/`p.` HGVS, canonical splice, and 50-nt EJC NMD annotation (`--gtf`).
- **Allele-specific CNV, WGD, biomarkers, and `.sprof` v5 checkpoints:** Calls allele-specific CNV, acquired LOH, purity/ploidy (handling `4n` WGD, low-purity `15–25%`, and heavy aneuploidy via empirical MoM `baf_rho`, Diploid-Null LRT, `n / (n + 10)` SNP-count shrinkage, and a C¹ smoothstep `psi` ramp), focal amplifications and homozygous deletions, somatic TMB, native pure-Rust reference-free contamination estimation (3-way BIC LOH-safe in tumor-only mode, matched-normal anchored in paired mode), and chrX/chrY DNA sex QC. Compact `.sprof` v5 checkpoints (backward-compatible with v2–v4) preserve built-in FP counts, arena telemetry, and MSI length histograms for rapid `compare` and `build-msi-pon` reuse.
- **MSIsensor-pro MSI PoN & Dirichlet-Multinomial fallback:** Supports kit-matched per-locus normal MSI Panels-of-Normals built directly from normal `.sprof` checkpoints (`spurfowl build-msi-pon`), loaded standalone (`profile --msi-pon <kit.msipon.tsv.gz>`) or embedded inside `.gann` `SECTION_MSI_PON` (`build-db --msi-pon`), with cross-ancestry germline polymorphism masking (`Germline_Poly_Rate >= 5%`). When no PoN covers a locus, falls back to a closed-form 7-bin overdispersed Dirichlet-Multinomial LRT (`H0_stutter` + `H0_germ`) with unimodal germline het and homozygous `-2..-4 bp` deletion guards. Includes [`scripts/build_1000g_msi_pon.sh`](scripts/build_1000g_msi_pon.sh) and [`scripts/1000g_wes_normals_guide.md`](scripts/1000g_wes_normals_guide.md) for zero-disk 1000G Phase 3 PCR+ WES PoN construction.
- **Zero-setup forensic QC & 4-way cohort kinship:** Runs embedded GRCh38 DepMap/CCLE authentication (`8,000` FP SNPs × `1,069` cell lines via `genomics-qc 0.4.5`) plus a `35`-taxon microbial, viral, and cross-species panel and 17 PerturbAtlas vector cassettes out of the box (pass `-d <.gann>` for full gnomAD/ClinVar/PoN annotation, or `--no-qc` to skip). Use `spurfowl qc` for standalone alignment-free, zero-index forensic QC directly on raw FASTQ/FASTA/stdin streams (`~2.4 s` / `~28 MB` RSS on 5M PE), and `cohort-qc` for cross-assay kinship across `spurfowl`, `loris`, `langur`, and `drongo`.

---

## Installation

### Prebuilt Binaries
Download archives and `SHA256SUMS.txt` for Linux (`x86_64`, `aarch64`) and macOS (`arm64`, `x86_64`) from [GitHub Releases](https://github.com/rustgenomics/spurfowl/releases).

### From crates.io
Requires Rust `>= 1.87` (pure-Rust SIMD `zlib-rs` backend):
```bash
cargo install spurfowl
```

### From Source
```bash
git clone https://github.com/rustgenomics/spurfowl.git
cd spurfowl
cargo build --release
./target/release/spurfowl --help
```

---

## Quick Start & CLI

```bash
# 1. Build and inspect a .sidx v3 target + decoy index (from capture BED or GENCODE GTF)
spurfowl index --fasta GRCh38.fa --bed capture_targets.bed --pad 200 -o wes.sidx
spurfowl inspect-index -x wes.sidx --verify-crc

# 2. Build and inspect an optional .gann v1 companion database (including optional SECTION_MSI_PON)
spurfowl build-db -x wes.sidx --fasta GRCh38.fa --gtf gencode.v50.basic.annotation.gtf.gz \
  --gnomad gnomad.vcf.gz --clinvar clinvar.vcf.gz --hotspots hotspots.tsv \
  --pon pon.vcf.gz --msi-pon kit_normals.msipon.tsv.gz \
  --fp-snps fp_snps.tsv --cell-lines-meta Model.csv \
  --cell-lines-gt depmap_gt.tsv --microbial-manifest microbial.tsv -o wes.gann
spurfowl inspect-db -d wes.gann -x wes.sidx --verify-crc

# 3. Single-sample profiling (germline or tumor-only somatic)
#    Built-in DepMap + Mycoplasma/viral/vector QC runs by default; use -d wes.gann for full
#    annotation, --msi-pon for kit-matched MSI PoN override, or --no-qc to disable built-in QC.
spurfowl profile -t 8 -x wes.sidx -d wes.gann --msi-pon kit_normals.msipon.tsv.gz \
  --gtf gencode.v50.basic.annotation.gtf --mode germline \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  --keep-singletons --emit-profile sample.sprof -o results/SAMPLE

#    Stream directly from sracha via stdin (zero temporary FASTQ):
sracha fastq -t 8 SRR_ACCESSION.sra --split interleaved --qual-defline '+' -Z | \
  spurfowl profile -t 8 -x wes.sidx -d wes.gann -1 - --interleaved -o results/SRR_ACCESSION

# 4. Build a kit-matched normal MSI Panel-of-Normals (.msipon.tsv.gz) from normal .sprof checkpoints
spurfowl build-msi-pon -x wes.sidx --inputs normals/*.sprof --min-dp 20 --min-normals 10 \
  -o refs/kit_normals.msipon.tsv.gz
#    Or stream >= 100 bp 1000 Genomes Phase 3 PCR+ WES normals across all 5 superpopulations:
./scripts/build_1000g_msi_pon.sh --index wes.sidx --manifest 1000g_normals.tsv --out refs/1000g_wes_pcr

# 5. Paired tumor-normal somatic profiling (from FASTQs or .sprof v5 checkpoints)
spurfowl compare -t 8 -x wes.sidx -d wes.gann --gtf gencode.v50.basic.annotation.gtf \
  --tumor-r1 T_R1.fq.gz --tumor-r2 T_R2.fq.gz \
  --normal-r1 N_R1.fq.gz --normal-r2 N_R2.fq.gz -o results/PAIR

spurfowl compare -t 8 -x wes.sidx -d wes.gann --gtf gencode.v50.basic.annotation.gtf \
  --tumor-profile tumor.sprof --normal-profile normal.sprof -o results/PAIR

# 6. Fast alignment-free, zero-index forensic QC on raw FASTQ/FASTA/stdin (~2.4 s / ~28 MB RSS on 5M PE)
spurfowl qc -t 4 -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -o results/SAMPLE_QC

# 7. Cross-assay cohort QC & sample-swap kinship (mix spurfowl, loris, langur, and drongo outputs)
spurfowl cohort-qc -i results/spurfowl_dir results/loris_dir results/langur_dir results/drongo_dir -o results/cohort

#    Or on-the-fly WES batch profiling + CNV Panel-of-Normals builder:
spurfowl cohort-qc -t 8 -x wes.sidx -d wes.gann -s cohort_manifest.tsv -o results/cohort
```

> **Database compatibility:** `-d/--db` and `inspect-db` accept canonical `.gann v1` databases as well as legacy `.sann`/`.lann` files. Pass `--force-db` to bypass the 1% REF-base compatibility check if needed.

### Output Files

- **`spurfowl profile`:** `.variants.vcf.gz` (SAMv1 BGZF), `.variants.tsv.gz` (SAMv1 BGZF), `.fp_sites.tsv.gz` (SAMv1 BGZF, bare-chrom cross-assay kinship table), `.fingerprint.tsv`, `.microbial.tsv`, `.cnv.tsv.gz`, `.cnv.segments.tsv`, `.cnv.focal.tsv`, `.msi.tsv`, `.tmb.tsv`, optional `.sprof` v5 checkpoint, and a unified 2-line `.qc.tsv` starting with the 10 canonical suite columns (`Sample`, `Total_Fragments`, `Mapped_Pct`, `Duplicate_Pct`, `Inferred_Sex`, `Contam_Alpha`, `Contam_Status`, `FP_Status`, `FP_TopMatch`, `Mycoplasma_Status`) followed by WES-specific metrics.
- **`spurfowl build-msi-pon`:** Per-locus empirical normal MSI Panel-of-Normals `<out>.msipon.tsv.gz` (SAMv1 BGZF, with `N_Normals`, `P_Ref/Del1/Del2/Del3Plus` mean & SD, `P_Del3Plus_P95`, and `Germline_Poly_Rate`), usable directly via `profile --msi-pon` or embedded into `.gann` via `build-db --msi-pon`.
- **`spurfowl compare`:** `.somatic.vcf.gz`, `.somatic.variants.tsv.gz`, `.somatic.cnv.tsv.gz`, `.somatic.cnv.segments.tsv`, `.somatic.cnv.focal.tsv`, `.somatic.loh.tsv`, `.somatic.msi.tsv`, `.somatic.tmb.tsv`, `.somatic.qc.tsv`.
- **`spurfowl qc`:** Alignment-free, zero-index forensic QC emitting unified 2-line `<out>.qc.tsv`, `<out>.fp_sites.tsv.gz` (SAMv1 BGZF), `<out>.fingerprint.tsv`, and `<out>.microbial.tsv`.
- **`spurfowl cohort-qc`:** `<out>.cohort_qc.tsv`, `<out>.cohort_kinship.tsv`, `<out>.cohort_swaps.tsv`, plus `<out>.cohort_cnv_pon.tsv` in `-x` + `-s` batch mode.

---

## Benchmarks

Measured on Apple Silicon macOS (M4 Max, zero BAMs, zero external `.gann` DB, `/usr/bin/time -l` wall time and peak memory footprint; evaluation scripts in [`benchmarks/`](benchmarks/README.md)). **GIAB HG002**, **SEQC2 HCC1395/HCC1395BL**, and **HCT116** served as development/calibration datasets; head-to-head benchmarking against `BWA-MEM2 + GATK/DeepVariant/Mutect2` is planned next.

### 1. GRCh38 `.sidx` v3 Indexing (`spurfowl index -t 8`)

| Index | Targets | Core / Padded bp | Competitive Decoys | MSI Loci | Build Time | `.sidx` v3 Size |
|---|---:|---:|---:|---:|---:|---:|
| IDT Exome (`idt_capture_novogene.grch38.bed`, ±200 bp) | 161,067 | 38.86 Mb / 111.27 Mb | 213,399 (223.0 Mb) | 28,363 | **10.6 s** | **727 MiB** |
| GENCODE v50 CDS/Exons (`gencode.v50.basic.annotation.gtf.gz`, ±200 bp) | 172,276 | 37.06 Mb / 114.59 Mb | 221,896 (268.8 Mb) | 31,020 | **12.2 s** | **813 MiB** |

### 2. GIAB HG002 Germline WES (`SRR14724472`, 18.65M 2×151 PE, 55.1× Mean Depth)

Evaluated with [`eval_giab.py`](benchmarks/eval_giab.py) and [`eval_hap_equiv.py`](benchmarks/eval_hap_equiv.py) against NIST `HG002_GRCh38_1_22_v4.2.1` inside `idt_capture_novogene.grch38.bed ∩ benchmark_noinconsistent.bed` (`36.05 Mb`, 25,432 SNVs + 1,129 indels):

| Version | Evaluation | SNV Prec / Rec | **SNV F1** | Indel Prec / Rec | **Indel F1** | **All F1** | GT Conc. | Wall Time | Peak Footprint |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `v0.1.0` | Trimmed exact-allele | 98.98% / 97.61% | 98.29% | 93.38% / 89.90% | 91.61% | 98.01% | 99.37% | 189.8 s (`-t 8`) | 1.63 GiB |
| `v0.2.0` | Local hap-equiv\* | 99.00% / 97.63% | 98.30% | 96.34% / 90.88% | 93.53% | 98.10% | 99.39% | 48.8 s (`-t 8`) / 36.8 s (`-t 12`) | 1.08 GiB |
| `v0.3.0` | Trimmed exact-allele | 99.00% / 97.62% | 98.30% | 95.77% / 90.35% | 92.98% | 98.08% | 99.39% | 45.74 s (`-t 8`) / 33.89 s (`-t 12`) | 1.08 GiB *(1.12 GiB @ `-t 12`)* |
| `v0.4.3` | Trimmed exact-allele | 98.99% / 97.62% | 98.30% | 95.35% / 90.88% | 93.06% | 98.08% | 99.38% | 31.74 s (`-t 8`) / 23.73 s (`-t 12`) | 1.33 GiB *(1.43 GiB @ `-t 12`, `0` evicted)* |
| **`v0.5.0`** | **Trimmed exact-allele** | **99.09% / 97.61%** | **98.34%** | **95.45% / 90.97%** | **93.15%** | **98.13%** | **99.35%** | **33.96 s (`-t 8`) / 26.24 s (`-t 12`)** | **1.34 GiB** *(1.32 GiB @ `-t 12`, `0` evicted)* |

*\*`eval_hap_equiv.py` is a lightweight allele-level local haplotype-equivalence approximation (not full diploid `rtg vcfeval` / `hap.py`). `-t 8`, `-t 12` (`711k PE/s` in `v0.5.0`), and `-t 16` produce 11/11 SHA-256 bit-identical outputs.*

- **Capture & QC (`v0.5.0`):** `Mapped 92.14%`, `On-target 63.76%`, `Decoy 7.13%`, `Duplicates 8.70%`, `Adapter-trimmed 3.69%`, `PolyG-trimmed 0.51%`, `Mean/Median DP 55.1× / 49.0×`, `≥10× 98.00%`, `≥20× 92.42%`, `Fold80 1.84`, `Insert median 253 bp`, `Ti/Tv 2.272`, `MSI 1.88% (MSS)` *(7-bin DM fallback)*, `Contam_Alpha 0.0000 (Clean)`, `XY_Male`, `0` focal CNVs, `Arena_Dropped = 0`.

### 3. SEQC2 HCC1395 / HCC1395BL Paired Somatic WES (`SRR7890876` + `SRR7890880`, 68.4M 2×150 PE)

Evaluated with [`eval_seqc2.py`](benchmarks/eval_seqc2.py) on `grch38_gencode_v50.sidx` against SEQC2 v1.2.1 High-Confidence truth across `GENCODE_v50 ∩ SEQC2_HC` (`40.36 Mb`, `24.05 Mb` at ≥20×; short `168 bp` median insert with `34.2%` TruSeq adapter read-through):

| Version | SNV Prec / Rec | **SNV F1** | SNV FP | **Indel TP / FP** | Swap-QC | Sex QC (T / N) | Purity / Ploidy | Wall Time (`-t 8`) | Peak Footprint |
|---|---:|---:|---:|---|---|---|---|---:|---:|
| `v0.1.0` | 93.55% / 64.12% *(66.5% w/ MNVs)* | 76.08% | 26 | 10 / 5 *(40.4 Mb)* | `Same_Donor_Tumor_LOH` | `XX_Female` / `XX_Female` | 1.00 / 2.80 | 644.1 s | 1.49 GiB |
| `v0.2.0` | 93.77% / 63.95% *(66.33% w/ MNVs)* | 76.04% | 25 | 10 / 5 *(40.4 Mb)* · 8 / 1 *(32.8 Mb CDS)* | `Same_Donor_Tumor_LOH` | `XX_Female` / `XO_or_LOY`† | 1.00 / 2.80 | 184.7 s (`-t 12`) | 1.47 GiB |
| `v0.4.3` | 91.33% / 66.33% *(69.05% w/ MNVs)* | 76.85% | 37 | 17 / 7 *(70.83% F1, 40.4 Mb)* | `Related_or_Contaminated` | `XX_Female` / `XO_or_LOY`† | 1.00 / 2.80 | 110.8 s (`-t 12`) *(1.85 min)* | 1.25 GiB |
| **`v0.5.1`** | **92.31% / 65.31%** *(68.03% w/ MNVs)* | **76.49%** | **32** | **16 / 7** *(68.09% F1, 40.4 Mb)* | **`Related_or_Contaminated`** | **`XX_Female` / `XO_or_LOY`**† | **1.00 / 3.00** | **120.5 s (`-t 12`)** *(2.01 min)* | **1.16 GiB** |

*†Germline calling on the matched normal eliminates low-MAPQ chrX paralog false-hets, recovering `HCC1395BL`'s published monosomy X (`45,X`) karyotype.*

- **Coding accuracy (32.78 Mb unpadded CDS, `v0.5.1`):** `93.07%` SNV precision / `68.15%` recall (`336/493` TP, `25` FP, **`F1 = 78.69%`**, `71.20%` recall incl. MNVs) and **`66.67%` somatic indel F1** (`13/21` TP, `5` FP; up from `53.33%` in `v0.4.3`), with `0` evicted tiles and `0` dropped arena reads.
- **Biological signals recovered (`v0.5.1`):** Near-triploid `Est_Ploidy = 3.00` (`Est_Purity = 1.00`), `MSI = 0.86% (MSS)`, `CDKN2A` `Focal_HomDel` (`est_CN = 0.02`), acquired LOH across chr1p, `BRCA2` `p.E1593*` (`c.4777G>T`, `VAF = 0.422`), `TMB_Nonsyn = 17.01/Mb`, and automatic `34.2%` TruSeq adapter/dovetail trimming.

### 4. Additional Public WES Datasets (`v0.5.1`, `grch38_gencode_v50.sidx`, Zero Vendor BED)

| Dataset (SRA) | Mode / Depth | Validation Metrics & Key Findings | Wall Time (`-t 8`) | Peak Footprint |
|---|---|---|---:|---:|
| **GIAB HG001 / NA12878** (`SRR14724463`, 37.3M PE) | Germline, `80.8×` | Captured CDS (`32.29 Mb`): **SNV F1 94.78%** (`95.42%` P / `94.15%` R), **Indel F1 85.80%** (`93.88%` P / `79.01%` R; `+1.21` pts vs. `v0.2.0`), **GT Conc. 99.55%**. All GENCODE CDS (`33.56 Mb`): SNV F1 `91.46%`, Indel F1 `77.43%`. Built-in QC: `Confirmed_Match: GM12878`, `Mycoplasma Clean`, `Contam_Alpha 0.0000`, `MSI 1.99% (MSS)`, `Ploidy 2.00`, `XX_Female`, `0` focal CNVs, `22.0%` TruSeq adapters auto-trimmed, `0` drops. | **78.7 s** *(474k PE/s; `1.50×` faster vs. `v0.2.0`)* | **1.70 GiB** |
| **Parental HCT116 CRC** (`SRR5192948`, 39.2M PE) | Tumor-only, `82.0×` | **`MSI = 19.59% (MSI_High)`** (`10.4×` separation vs. HG002's `1.88%` under the 7-bin DM fallback), `Confirmed_Match: HCT 116`, `Mycoplasma Clean`, `XO_or_LOY` (`45,X,-Y`), `Ploidy 2.20`, `TMB = NA` (no gnomAD `.gann` DB), `0` drops. Recovered 8/8 hallmark drivers with MANE Select HGVS: *KRAS* `p.G13D`, *PIK3CA* `p.H1047R`, *CTNNB1* `p.S45del`, *MLH1* `p.S252*`, *MSH3* `p.K383fs*32`, *TGFBR2* `p.K128fs*35`, *ACVR2A* `p.K437fs*5`, *BAX* `p.E41fs*19`. | **45.7 s** *(858k PE/s; `1.18×` faster vs. `v0.2.0`)* | **1.92 GiB** |
| **COLO829 / COLO829BL** (`SRR29788256` + `SRR29788255`, 176.7M PE) | Paired somatic, `174× / 182×` | NYGC GRCh38 v6 HC CDS (`37.06 Mb`): **SNV F1 87.79%** (`85.31%` P / `90.42%` R; `302/334` TP, `52` FP), **UV MNVs 7/8** (`0` FP), **HC Indel F1 66.67%** (`5/7` TP, `3` FP; incl. *CDKN2A* `p.A68fs*51`, *GRIK4* `p.Y444fs*46`). Recovered *BRAF* `p.V600E`, *SF3B1* `p.P718L`, `TMB 5.80/Mb`, `Purity 0.95`, `Ploidy 3.10`, `MSI 0.91% (MSS)`, somatic LOY + chrX gain, `0` arena drops. | **516.5 s** *(8.6 min; `1.37×` faster vs. `v0.2.0`)* | **4.26 GiB** |

### 5. Synthetic Smoke & Determinism (`wes_bench`, `v0.5.1`)

End-to-end pipeline verification on a 12 Mb 6-chromosome synthetic panel (1,200 exons, 24 98%-identical paralog decoys, 279,160 2×150 PE reads, 15% duplicates, 78 planted variants, 10 FFPE C>T artifacts):

| Step | `v0.5.1` Result |
|---|---|
| `.sidx` v3 build | **0.06 s**, 6.03 MB index, 43.0 MB peak footprint |
| `spurfowl profile` (`-t 1` / `-t 4` / `-t 8`) | **0.69 s** (`403.2k PE/s`) / **0.22 s** (`1.251M PE/s`) / **0.15 s** (`1.818M PE/s`, 132.1 MB footprint) |
| Accuracy & artifact rejection | **78/78** planted variants (`F1 = 1.0000`), **10/10** FFPE C>T rejected, **0/24** paralog FPs |
| Bitwise determinism (`-t 1` vs `-t 8`) | **100% bit-for-bit identical** `.variants.vcf.gz` |

### 6. MSI PoN & CNV Calibration Validation (`v0.5.0`+)

- **Real 1000 Genomes Phase 3 PCR+ WES MSI PoN (`scripts/build_1000g_msi_pon.sh`):** Streamed 6 diverse `100–101 bp` PE normals across all 5 superpopulations (`EUR/CEU SRR764689`, `AFR/LWK SRR764747`, `EAS/CDX SRR794445`, `SAS/PJL SRR794711`, `AMR/PUR SRR791955`, `AFR/YRI SRR748214`; `21–29 s`/exome at `-t 8`) → `spurfowl build-msi-pon --min-dp 20 --min-normals 5` (`5.23 s`, `447` loci, `11.3 KB` `.msipon.tsv.gz`, `36.0 KB` `.gann` `SECTION_MSI_PON` `CRC32 OK`, flagging `33/447` [`7.4%`] cross-ancestry polymorphic loci). On held-out real normal `SRR764691` (`21.0M` PE, `37.1×`, `21.25 s`), **PoN-covered loci achieved `0 / 390` (`0.00%`) false positives** (masking all 3/3 germline polymorphisms flagged by PoN-free DM; both modes called **`MSS`**, `1.22%` PoN-guided / `1.32%` PoN-free DM).
- **Synthetic MSI & CNV stress matrices (`cargo test --release`, 64/64 passing):** PoN-free 7-bin Dirichlet-Multinomial fallback achieves **`0/6` FPs** on `300×–1000×` sub-geometric Illumina PCR stutter (`L = 10–35 bp`) and heterozygous/homozygous `-2..-4 bp` germline indels while calling canonical `BAT-25`/`NR-21`/`HP18` multi-step MSI-H ladders across `30%–80%` purity (and PoN-guided rescues `20%–30%` low-purity MSI-H). CNV polish (`n/(n+10)` SNP-count shrinkage + C¹ smoothstep `psi` ramp) recorded **0 regressions across 37 held-out scenarios** (`3` sparse-SNP improvements, `4/4` WGD `35%–90%`, `20%/30%` low-purity, and **`0/400` false CNVs** across overdispersed diploid normals `ρ = 0.015–0.060`).

---

## Limitations & Scope

- **Ultra-deep WES arena ceiling:** Active-region read buffering defaults to `1024 MiB` (`--max-arena-mb`) with deterministic reservoir sampling and cold-tile eviction (`0` dropped reads across 55–182× human WES, including 175×/182× inline duplex-UMI `COLO829/BL`). On ultra-deep amplicon panels, inspect `Arena_Dropped_Reads` (`.qc.tsv`) or `Tumor_Arena_Dropped` / `Normal_Arena_Dropped` (`.somatic.qc.tsv`) and raise `--max-arena-mb` if non-zero.
- **Checkpoint `compare` vs. raw-FASTQ `compare`:** Using `--normal-profile` reuses compact `.sprof` v5 checkpoints without raw normal reads, skipping matched-normal Pair-HMM haplotype re-scoring (`Normal_Probe_Verified = false`). Supply raw normal FASTQs when maximum somatic indel specificity is required.
- **Single-pass UMI consensus:** Duplicate collapsing is exact across the entire FASTQ, whereas best-BQ representative selection and UMI consensus run within each 4,096-pair streaming chunk to remain under `< 2 GiB` RAM without BAM sorting.
- **Focal CNV & tumor-only TMB baselines:** Calling `Focal_Amp` / `Focal_HomDel` requires either a matched normal (`>= 10×` mean gene depth) or a `--cnv-pon` baseline. Tumor-only `TMB` requires a `-d <db.gann>` populated with gnomAD allele frequencies; otherwise `spurfowl` reports `NA`.

---

## Verification

```bash
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
cargo build --release --bin spurfowl --example wes_bench
target/release/examples/wes_bench target/release/spurfowl
```

---

## AI Agent Skill

Spurfowl ships a portable Agent Skill at [`.agents/skills/spurfowl/`](.agents/skills/spurfowl/SKILL.md) (CLI workflows, output schemas, and practical defaults) for Claude Code, Codex, Gemini CLI / Antigravity, and Cursor:

```bash
mkdir -p ~/.agents/skills ~/.claude/skills ~/.gemini/config/skills
ln -s "$(pwd)/.agents/skills/spurfowl" ~/.agents/skills/spurfowl
ln -s "$(pwd)/.agents/skills/spurfowl" ~/.claude/skills/spurfowl
ln -s "$(pwd)/.agents/skills/spurfowl" ~/.gemini/config/skills/spurfowl
```

---

## License

MIT License — see [LICENSE](https://github.com/rustgenomics/spurfowl/blob/main/LICENSE).
