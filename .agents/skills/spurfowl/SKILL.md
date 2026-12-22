---
name: spurfowl
description: >-
  Use this skill when building padded-target + competitive-decoy DNA indexes
  (.sidx v3), compiling canonical .gann v1 companion annotation/PoN/fingerprint/
  microbial databases, or running single-pass, zero-BAM germline, tumor-only, or
  paired tumor-normal genomic profiling directly from whole-exome sequencing
  (WES) and targeted DNA panel FASTQs with Spurfowl (`spurfowl index`,
  `spurfowl inspect-index`, `spurfowl build-db`, `spurfowl inspect-db`,
  `spurfowl profile`, `spurfowl compare`, `spurfowl qc`, `spurfowl cohort-qc`,
  `spurfowl build-msi-pon`): calling SNVs, MNVs, 1–60+ bp indels, and ITDs with
  local haplotype realignment and GENCODE ORF/HGVS/NMD annotation, computing
  allele-specific CNV/WGD/LOH, purity/ploidy, TMB, PoN-guided or PoN-free
  Dirichlet-Multinomial MSI, reference-free contamination estimation, and
  chrX/chrY DNA sex QC, authenticating DepMap/CCLE cell lines and screening
  unmapped reads for Mycoplasma, viruses, and 17 PerturbAtlas vector cassettes
  out of the box, or running 4-way cross-assay cohort sample-swap kinship across
  spurfowl, loris, langur, and drongo.
---

# Spurfowl WES & Targeted DNA Panel Workflow

Spurfowl (`v0.5.0`) is a pure-Rust (`#![forbid(unsafe_code)]`), deterministic, zero-BAM genomic profiler for whole-exome sequencing (WES) and targeted DNA panel FASTQs (`index`, `inspect-index`, `build-db`, `inspect-db`, `profile`, `compare`, `qc`, `cohort-qc`, `build-msi-pon`). Powered by `genomics-rs` (`0.4.5`) and the shared `.gann v1` database format (including optional `SECTION_MSI_PON`), it streams directly from plain/gzipped FASTQs or `sracha`/`samtools fastq` stdin pipes in `~1.1–1.5 GiB` peak RAM on 55–85× human WES (or `~2.4 s` / `~28 MB` RSS on 5M PE with zero-index `spurfowl qc`), enforces strict bitwise determinism across thread counts (`-t 1 == -t 4 == -t 8 == -t 16`), emits tabix-ready SAMv1 BGZF outputs, and runs built-in zero-setup DepMap (`8,000` SNPs × `1,069` lines) + `35`-taxon microbial/viral/cross-species + 17-vector forensic QC by default.

## Scope & Tool Selection

- **Use Spurfowl for:** Bulk short-read Illumina/DNBSEQ WES and targeted hybrid-capture or amplicon DNA panels — germline variant calling (`profile --mode germline`), tumor-only profiling (`profile --mode somatic`), paired tumor-normal somatic profiling (`compare`, from FASTQs or `.sprof` v5 checkpoints), allele-specific CNV/WGD/LOH/purity/ploidy (with empirical MoM `baf_rho`, Diploid-Null LRT, `n / (n + 10)` SNP-count shrinkage, and C¹ smoothstep `psi` ramp), MSIsensor-pro PoN-guided (`build-msi-pon` / `--msi-pon` / `.gann` `SECTION_MSI_PON`) and PoN-free Dirichlet-Multinomial MSI, TMB, built-in DepMap cell-line authentication + microbial/vector screening, and multi-assay cohort kinship (`cohort-qc`).
- **Use companion suite tools for other assays:**
  - Bulk RNA-seq splicing, 3'-UTR APA, and DGE → **`langur`**.
  - Bulk RNA-seq expressed SNVs/indels/ITDs, fusions, WASP ASE/ASTS, and RNA CNVs → **`loris`**.
  - Bulk ATAC-seq, CUT&RUN/Tag, ChIP-seq, Hi-C/Micro-C, and low-pass WGS → **`drongo`**.
- **Do not use Spurfowl for:** Uncaptured whole-genome sequencing (WGS) variant calling, long-read (PacBio HiFi / ONT) structural variant calling, or single-cell DNA sequencing.

---

## 1. Build & Inspect a `.sidx` v3 Index (`index`, `inspect-index`)

Spurfowl indexes capture BED intervals (or GENCODE CDS/exons if `--bed` is omitted), symmetrically padded by `--pad 200` bp to cover splice flanks and capture shoulders, together with whole-genome homologous pseudogene/paralog competitive decoys (*PMS2CL*, *PTENP1*, *KRASP1*, *CHEK2*, MHC) for calibrated MAPQ.

```bash
# Build from a vendor capture BED (recommended when the capture kit BED is known)
spurfowl index -t 8 \
  --fasta GRCh38_no_alt.fa \
  --bed capture_targets.bed \
  --pad 200 \
  -o grch38_wes.sidx

# Or build directly from GENCODE GTF CDS/exons when no capture BED is available
spurfowl index -t 8 \
  --fasta GRCh38_no_alt.fa \
  --gtf gencode.v50.basic.annotation.gtf.gz \
  --pad 200 \
  -o grch38_gencode_v50.sidx

# Verify index metadata and parallel CRC32 checksums
spurfowl inspect-index -x grch38_wes.sidx --verify-crc
```

Key `index` flags: `--fasta` (plain or `.fa.gz`), `--bed` or `--gtf`, `-o/--out`, `--pad` (default `200`), `-k` (default `19`), `-w` (default `8`), `--no-decoys`, `--decoy-pad` (default `250`), `--decoy-min-hits` (default `5`).

---

## 2. Build & Inspect an Optional `.gann` v1 Companion DB (`build-db`, `inspect-db`)

An external `.gann` DB is **optional** — `spurfowl profile` already embeds a lazy-loaded GRCh38 DepMap/CCLE fingerprint panel (`8,000` SNPs × `1,069` cell lines via `genomics-qc 0.4.5`) and microbial/vector screen (35-taxon microbial/viral/cross-species panel + 17 PerturbAtlas cassettes). Build a `.gann v1` DB when you want gnomAD SNV/indel germline filtering (required for tumor-only TMB), ClinVar/CancerHotspots tiering, Panel-of-Normals blacklisting, embedded `SECTION_MSI_PON` baselines (`--msi-pon`), or custom cell-line/microbial panels.

```bash
spurfowl build-db -t 8 \
  -x grch38_wes.sidx \
  --fasta GRCh38_no_alt.fa \
  --gtf gencode.v50.basic.annotation.gtf.gz \
  --gnomad gnomad.exomes.vcf.gz \
  --min-gnomad-af 0.0001 \
  --clinvar clinvar.vcf.gz \
  --hotspots cancer_hotspots.tsv \
  --pon panel_of_normals.vcf.gz \
  --msi-pon grch38_wes_normals.msipon.tsv.gz \
  --fp-snps fp_snps.tsv \
  --cell-lines-meta Model.csv \
  --cellosaurus-synonyms cellosaurus.tsv \
  --cell-lines-gt depmap_gt.tsv \
  --microbial-manifest microbial_manifest.tsv \
  --microbial-stride-shift 3 \
  -o grch38_wes.gann

# Verify DB format, track counts (including `MSI PoN Loci:`), CRC32 integrity, and REF compatibility
spurfowl inspect-db -d grch38_wes.gann -x grch38_wes.sidx --verify-crc
```

- `-d/--db` and `inspect-db` accept canonical `.gann v1` as well as legacy `.sann`/`.lann` files, and `inspect-db` reports `MSI PoN Loci:` when `SECTION_MSI_PON` is embedded.
- `--fasta` is required when `--microbial-manifest` is supplied (used to subtract human k-mers).
- Optional masking flags: `--masked-regions <bed>` (0-based half-open) and `--no-builtin-masks` (disables built-in GRCh38 MHC/HLA/Ig/TCR masks).

---

## 3. Single-Sample Profiling (`profile`)

Runs single-pass alignment, automatic Wave-0 adapter/poly-G/dovetail trimming (opt out via `--no-adapter-trim`), deterministic PCR/optical duplicate collapsing (opt out via `--no-dedup`), active-region local `k=31/21` de Bruijn assembly + diploid `(h1, h2)` Pair-HMM realignment, allele-specific CNV/WGD/LOH calling (empirical MoM `baf_rho`, Diploid-Null LRT, `n / (n + 10)` SNP-count shrinkage, C¹ smoothstep `psi` ramp), PoN-guided or PoN-free 7-bin overdispersed Dirichlet-Multinomial MSI, TMB, DNA sex, 3-way BIC LOH-safe contamination, and built-in DepMap + *Mycoplasma*/viral/17-vector QC.

```bash
# Germline WES with built-in zero-setup forensic QC (no -d required) + GENCODE HGVS/NMD
spurfowl profile -t 8 \
  -x grch38_wes.sidx \
  --gtf gencode.v50.basic.annotation.gtf \
  --mode germline \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  --sample-name SAMPLE01 \
  -o results/SAMPLE01

# Full annotation (-d .gann), kit-matched --msi-pon override, CNV PoN, UMI dedup, and .sprof v5 checkpoint
spurfowl profile -t 8 \
  -x grch38_wes.sidx \
  -d grch38_wes.gann \
  --gtf gencode.v50.basic.annotation.gtf \
  --cnv-pon results/cohort.cohort_cnv_pon.tsv \
  --msi-pon refs/kit_normals.msipon.tsv.gz \
  --mode somatic \
  --umi-mode auto \
  --keep-singletons \
  --emit-profile results/TUMOR01.sprof \
  -1 tumor_R1.fastq.gz -2 tumor_R2.fastq.gz \
  -o results/TUMOR01

# Zero-temp-disk stdin streaming from sracha or samtools fastq
sracha fastq -t 8 SRR14724472.sra --split interleaved --qual-defline '+' -Z | \
  spurfowl profile -t 8 -x grch38_wes.sidx -1 - --interleaved -o results/SRR14724472
```

Key `profile` flags:
- **Inputs & checkpointing:** `-x/--index`, `-1/--r1` (plain, `.gz`, comma-separated lanes, or `-`), `-2/--r2`, `--interleaved`, `-o/--out`, `--sample-name`, `--gtf`, `--cnv-pon`, `--msi-pon <kit.msipon.tsv[.gz]>` (overrides embedded `.gann` `SECTION_MSI_PON` when `n_normals >= 5`; otherwise falls back to `.gann`, then to the 7-bin overdispersed Dirichlet-Multinomial + germline-offset/unimodal-hom guard fallback), `--emit-profile <path.sprof>` (`.sprof` v5 preserving built-in FP counts, arena telemetry, and full MSI histograms; v2–v4 backward-compatible), `--keep-singletons` (recommended when saving a normal `.sprof` for later `compare`).
- **QC & DB control:** `-d/--db <.gann|.lann|.sann>` (full DB override), `--no-qc` (disable built-in DepMap/microbial QC when `-d` is omitted), `--force-db` (override `>1%` REF spot-check mismatch).
- **Filtering & tuning:** `--mode germline|somatic` (default `germline`), `--umi-mode none|colon|underscore|tag|auto`, `--min-bq` (`20`), `--min-mapq` (`38` germline / `35` somatic), `--min-dp` (`5` / `10`), `--min-alt` (`2` / `3`), `--min-vaf` (`0.03` somatic; germline floors at `0.15`), `--max-arena-mb` (`1024`).

---

## 3b. Build a Normal MSI Panel-of-Normals (`build-msi-pon`)

Builds a per-locus empirical normal MSI PoN (`.msipon.tsv.gz`, SAMv1 BGZF) directly from normal `.sprof` checkpoints (`build-msi-pon` resolves manifest-relative paths against `manifest.parent()` and canonicalizes/deduplicates inputs automatically):

```bash
# Build from normal .sprof files or a tab-separated manifest (`sample\tpath` or 1 path per line)
spurfowl build-msi-pon -t 8 \
  -x grch38_wes.sidx \
  --inputs normals/*.sprof \
  --min-dp 20 \
  --min-normals 10 \
  -o refs/kit_normals.msipon.tsv.gz

# Or stream >= 100 bp PE 1000 Genomes Phase 3 PCR+ WES normals across all 5 superpopulations
# (zero-disk sracha --split interleaved -Z | spurfowl profile --interleaved -1 - -> build-msi-pon):
./scripts/build_1000g_msi_pon.sh \
  --index grch38_wes.sidx \
  --manifest 1000g_wes_pcr_normals.tsv \
  --out refs/grch38_1000g_wes_pcr \
  --min-dp 20 --min-normals 10 --threads 8
```

Key `build-msi-pon` flags: `-x/--index`, `--inputs <SPROF>...`, `--manifest <TSV>`, `--min-dp` (`20`), `--min-normals` (`10`), `-o/--out` (writes `<out>` if ending in `.tsv.gz`, otherwise `<out>.msipon.tsv.gz`), `-t/--threads`. See `scripts/1000g_wes_normals_guide.md` for verified 1000G Phase 3 population Exome BioProjects (`EUR`/`AFR`/`EAS`/`SAS`/`AMR`).

---

## 4. Paired Tumor-Normal Somatic Profiling (`compare`)

Calls paired somatic SNVs, MNVs, indels, and ITDs with calibrated `TLOD`/`NLOD`, matched-normal Pair-HMM haplotype verification (when raw normal FASTQs are supplied), allele-specific somatic CNV, acquired LOH, purity/ploidy, MSI, TMB, and tumor–normal swap/sex QC.

```bash
# Raw FASTQ paired somatic run (maximum somatic indel specificity via normal Pair-HMM probing)
spurfowl compare -t 8 \
  -x grch38_wes.sidx \
  -d grch38_wes.gann \
  --gtf gencode.v50.basic.annotation.gtf \
  --tumor-name HCC1395 --tumor-r1 T_R1.fastq.gz --tumor-r2 T_R2.fastq.gz \
  --normal-name HCC1395BL --normal-r1 N_R1.fastq.gz --normal-r2 N_R2.fastq.gz \
  -o results/HCC1395_somatic

# Rapid re-analysis from saved .sprof v5 checkpoints
spurfowl compare -t 8 \
  -x grch38_wes.sidx \
  -d grch38_wes.gann \
  --gtf gencode.v50.basic.annotation.gtf \
  --tumor-profile results/HCC1395.sprof \
  --normal-profile results/HCC1395BL.sprof \
  -o results/HCC1395_somatic
```

Key `compare` flags: `-x/--index`, `-d/--db`, `--gtf`, `--tumor-name`/`--normal-name`, `--tumor-r1`/`--tumor-r2`/`--tumor-interleaved` or `--tumor-profile`, `--normal-r1`/`--normal-r2`/`--normal-interleaved` or `--normal-profile`, `-o/--out`, `--umi-mode`, `--no-dedup`, `--no-adapter-trim`, `--no-qc`, `--force-db`, `--max-arena-mb` (`1024`), `--min-bq` (`20`), `--min-mapq` (`35`), `--min-dp` (`10`), `--min-alt` (`3`), `--min-vaf` (`0.03`).

---

## 5. Fast Zero-Index Forensic QC (`qc`)

Runs alignment-free, zero-index forensic QC directly on raw FASTQ/FASTA/stdin streams (`~2.4 s` / `~28 MB` RSS on 5M PE) for DepMap/CCLE cell-line authentication, reference-free contamination estimation, *Mycoplasma*/viral/17-vector screening, sex QC, and `cohort-qc`-compatible `.fp_sites.tsv.gz`:

```bash
# Built-in zero-setup panels (no .sidx or .gann required)
spurfowl qc -t 4 \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  --max-reads 5000000 \
  --assay auto \
  -o results/SAMPLE_QC

# Zero-temp-disk stdin streaming from sracha (always pass --split interleaved -Z to sracha even for SE; omit --interleaved on spurfowl for SE)
sracha fastq -t 4 SRR14724472.sra --split interleaved -Z | \
  spurfowl qc -t 4 -1 - --interleaved -o results/SRR14724472_QC
```

Key `qc` flags: `-1/--r1`, `-2/--r2`, `--interleaved`, `-d/--db` (optional `.gann`/`.lann`/`.sann` override), `-o/--out`, `--sample-name`, `--max-reads` (`5000000`, `0` = unlimited), `--assay auto|rna|dna` (`auto`), `--min-bq` (`20`), `-t/--threads`.

---

## 6. Cross-Assay Cohort QC & CNV PoN (`cohort-qc`)

### Mode A: 4-Way Cross-Assay Cohort QC & Sample-Swap Kinship (Zero `-x`/`-d` Needed)
Ingests directories, sample prefixes, `.fp_sites.tsv.gz`, `.qc.tsv`, or prefix manifests from any combination of **`spurfowl`**, **`loris`**, **`langur`**, and **`drongo`** to aggregate canonical QC metrics and compute pairwise donor kinship and sample-swap flags.

```bash
spurfowl cohort-qc \
  -i results/spurfowl_wes results/loris_rna results/langur_rna results/drongo_atac \
  --kinship-min-dp 10 \
  --min-shared-sites 15 \
  -o results/multiomic_cohort
```

*(Default `--kinship-min-dp` is `5`; raising to `10` with `--min-shared-sites 15` is recommended for stricter high-depth WES/multi-assay swap detection.)*

### Mode B: On-the-Fly WES Batch Profiling + CNV Panel-of-Normals (`-x` + `-s`)
Given a tab-separated manifest (`sample_name\tr1_path[\tr2_path]`), profiles the batch and builds `<out>.cohort_cnv_pon.tsv` for PCA-denoised tumor-only CNV calling (`--cnv-pon`):

```bash
spurfowl cohort-qc -t 8 \
  -x grch38_wes.sidx \
  -d grch38_wes.gann \
  -s normals_manifest.tsv \
  --mode germline \
  -o results/normals_pon
```

---

## 7. Output File Schemas

| Command | File | Format / Key Columns |
|---|---|---|
| `profile` | `<out>.qc.tsv` | Unified 2-line horizontal TSV starting with the 10 canonical suite columns: `Sample`, `Total_Fragments`, `Mapped_Pct`, `Duplicate_Pct`, `Inferred_Sex`, `Contam_Alpha`, `Contam_Status`, `FP_Status`, `FP_TopMatch`, `Mycoplasma_Status`, followed by WES capture/depth/Fold80/insert/TiTv/TMB/MSI/purity/ploidy/sex/arena telemetry (`Arena_Evicted_Tiles`, `Arena_Dropped_Reads`). |
| `profile` | `<out>.variants.vcf.gz` | Tabix-ready SAMv1 BGZF VCFv4.2 with diploid `GT:GQ:PL:DP:AD:VAF`, artifact filters, and optional `ANN` HGVS/NMD fields. |
| `profile` | `<out>.variants.tsv.gz` | SAMv1 BGZF tabular variant report matching VCF calls with strand/F1R2/F2R1/MAPQ/annotation columns. |
| `profile` | `<out>.fp_sites.tsv.gz` | SAMv1 BGZF cross-assay kinship table (`Chrom`, `Pos`, `GT`, `VAF`, `DP`) with bare canonical chrom names (`1`..`22`, `X`, `Y`). |
| `profile` | `<out>.fingerprint.tsv` | DepMap/CCLE cell-line authentication, top matches, 2-line mixture deconvolution, and reference-free contamination `Contam_Alpha`. |
| `profile` | `<out>.microbial.tsv` | Unmapped-read screening across *Mycoplasma*, oncogenic/lab viruses, 17 PerturbAtlas vector cassettes, and optional `.gann` PDX/mouse taxa. |
| `profile` | `<out>.cnv.{tsv.gz,segments.tsv,focal.tsv}` | Per-target log2 depth/BAF, 9-state Beta-Binomial HMM segments (incl. WGD `3:1`/`3:0`, empirical MoM `baf_rho`, Diploid-Null LRT, `n / (n + 10)` SNP-count shrinkage, C¹ smoothstep `psi` ramp), and gene-level `Focal_Amp` / `Focal_HomDel` calls. |
| `profile` | `<out>.msi.tsv` & `<out>.tmb.tsv` | Per-locus microsatellite table (`Chrom`, `Pos`, `Motif`, `Ref_BP`, `Spanning_Reads`, `NonRef_Frac`, `P_Value`, `Unstable`; PoN-guided via `--msi-pon` / `.gann` `SECTION_MSI_PON` or PoN-free 7-bin DM fallback) and unpadded-core callable-base TMB summary (`NA` in germline mode). |
| `build-msi-pon` | `<out>.msipon.tsv.gz` | SAMv1 BGZF per-locus empirical normal MSI PoN (`Chrom`, `Start`, `End`, `Motif_Len`, `Ref_Repeats`, `N_Normals`, `P_Ref/Del1/Del2/Del3Plus` mean & SD, `P_Del3Plus_P95`, `Germline_Poly_Rate`). |
| `compare` | `<out>.somatic.*` | `.somatic.vcf.gz`, `.somatic.variants.tsv.gz` (`Somatic_Class`, `TLOD`, `NLOD`, `Tumor_*`, `Normal_*`, HGVS/NMD), `.somatic.cnv.{tsv.gz,segments.tsv,focal.tsv}`, `.somatic.loh.tsv`, `.somatic.msi.tsv`, `.somatic.tmb.tsv`, `.somatic.qc.tsv`. |
| `qc` | `<out>.{qc.tsv,fp_sites.tsv.gz,fingerprint.tsv,microbial.tsv}` | Alignment-free zero-index forensic QC outputs matching the unified 2-line `.qc.tsv` and SAMv1 BGZF `.fp_sites.tsv.gz` schemas for direct `cohort-qc` ingestion. |
| `cohort-qc` | `<out>.cohort_{qc,kinship,swaps,cnv_pon}.tsv` | Merged cohort QC table, all-pairs genotype concordance/kinship matrix, flagged unexpected swaps/matches, and (in `-x` + `-s` mode) target-depth CNV PoN matrix. |

---

## 8. Verification & Practical Pitfalls

1. **Chromosome naming consistency:** FASTA, capture BED, and `--gtf` must use matching chromosome naming (e.g., all `chr1` or all `1`). Run `spurfowl inspect-db -d db.gann -x index.sidx --verify-crc` before large runs to catch reference mismatches early (`--force-db` overrides the 1% REF spot-check gate only when intentional).
2. **Tumor-only TMB requires gnomAD in `-d <.gann>`:** In `--mode germline` or in `--mode somatic` without a gnomAD-populated `.gann` DB, `spurfowl` intentionally reports `TMB = NA` rather than inflating TMB with unsubtracted germline SNPs.
3. **Focal CNV calls require a baseline:** Calling `Focal_Amp` or `Focal_HomDel` requires either a matched normal (`compare`, `>= 10×` mean gene depth) or `--cnv-pon <cohort_cnv_pon.tsv>` from matched-kit normals to prevent capture-efficiency dropouts from looking like deletions.
4. **Tumor-only MSI PoN matching:** Prefer a kit-matched PCR+ normal PoN (`--msi-pon <kit.msipon.tsv.gz>`, or embedded in `.gann` via `build-db --msi-pon`) built from `>= 100 bp` PE normals spanning multiple ancestries so polymorphic loci (`Germline_Poly_Rate >= 5%`) are masked automatically; standalone entries with `N_Normals < 5` fall back automatically to `.gann`, then to the PoN-free 7-bin Dirichlet-Multinomial LRT.
5. **Checkpoint `compare --normal-profile` trade-off:** Reusing a normal `.sprof` v5 checkpoint is fast but has no raw normal reads, so matched-normal Pair-HMM tumor-haplotype re-scoring is skipped (`Normal_Probe_Verified = false`). Use raw normal FASTQs when maximum somatic indel precision matters; if saving normal `.sprof` files for `compare`, always pass `--keep-singletons`.
6. **Ultra-deep WES (`>150×`) arena ceiling:** Check `Arena_Dropped_Reads` (`.qc.tsv`) or `Tumor_Arena_Dropped` / `Normal_Arena_Dropped` (`.somatic.qc.tsv`). If non-zero on ultra-deep exomes or amplicon panels, increase `--max-arena-mb` (default `1024`).
7. **Determinism & BGZF checks:** Changing `-t` produces bit-identical `.variants.vcf.gz`, `.msi.tsv`, and `.fp_sites.tsv.gz` outputs. Verify compressed outputs with `gzip -t` (or `tabix -p vcf <out>.variants.vcf.gz`) before deleting temporary FASTQs.
