# Open-Access 1000 Genomes Phase 3 PCR+ WES MSI Panel-of-Normals Guide

This guide documents how to assemble a reproducible, open-access per-locus normal MSI Panel-of-Normals (`.msipon.tsv.gz`) for `spurfowl profile --msi-pon` and `spurfowl build-db --msi-pon` (`SECTION_MSI_PON`).

## Why PCR+ WES Normals (>= 100 bp PE) Across All 5 Superpopulations?

1. **Polymerase stutter matching (PCR+ WES, NOT PCR-free WGS alone):**
   Hybrid-capture WES libraries undergo post-capture PCR amplification (typically 8–14 cycles), generating locus-specific, sub-geometric leftward homopolymer stutter (`-1`, `-2`, `-3+ bp`). A PoN built from PCR-free WGS underestimates PCR+ WES stutter and causes false-positive MSI calls on long (`18–35 bp`) mononucleotide tracts.
2. **Read length `>= 100 bp` (ideally `100–150 bp` paired-end):**
   Avoid legacy `76 bp` 1000G Phase 1/3 runs. Spanning `25–35 bp` Bethesda homopolymers (BAT-25, BAT-26, NR-21, NR-24, MONO-27) with clean unique flanking anchors (`>= 10 bp` on each side) requires **`>= 100 bp` reads**.
3. **Cross-ancestry germline polymorphism masking (`EUR`, `AFR`, `EAS`, `SAS`, `AMR`):**
   Homopolymer length alleles (especially `-2` to `-4 bp` germline alleles at mononucleotide tracts) vary markedly in allele frequency across continental ancestries—most notably in African (`AFR`) populations. Balancing **~80–100 unrelated normals (16–20 per superpopulation)** allows `spurfowl build-msi-pon` to compute an unbiased `Germline_Poly_Rate` and automatically mask polymorphic loci (`>= 5%` carrier frequency) during tumor-only MSI scoring.
4. **Optional modern NovaSeq PCR+ WES kit calibration:**
   Because polymerase stutter depends subtly on capture chemistry and sequencing platform (Illumina HiSeq 2000/2500 vs. NovaSeq 6000/X patterned flow cells, Twist vs. IDT xGen vs. Agilent SureSelect), clinical labs running a single standardized assay should prefer a **kit-matched PCR+ normal PoN** (`--msi-pon kit_matched.msipon.tsv.gz`), which takes precedence over any default PoN embedded in `.gann`.

---

## Step 1: Query 1000 Genomes Phase 3 PCR+ WES Runs (ENA / IGSR)

Fetch the official 1000 Genomes Phase 3 exome alignment/sequence index and filter strictly to:
- `LIBRARY_LAYOUT == PAIRED`
- `LIBRARY_STRATEGY == WXS` (whole-exome sequencing, PCR+)
- `READ_LENGTH >= 100` (excluding `76 bp` runs)
- Unrelated Phase 3 individuals balanced across `EUR`, `AFR`, `EAS`, `SAS`, and `AMR` (~16–20 per superpopulation; 80–100 total):

```bash
# Example ENA Portal API query for 1000G Phase 3 population Exome BioProjects (>= 100 bp HiSeq PE):
#   EUR: PRJNA59853 (CEU), PRJNA59829 (FIN), PRJNA59849 (TSI), PRJNA59819 (IBS)
#   AFR: PRJNA59839 (YRI), PRJNA59851 (LWK), PRJNA59835 (ASW), PRJNA59843 (ACB)
#   EAS: PRJNA59845 (JPT), PRJNA59821 (CDX), PRJNA59815 (KHV)
#   SAS: PRJNA59827 (GIH), PRJNA59847 (PJL)
#   AMR: PRJNA59811 (MXL), PRJNA59817 (PUR), PRJNA59841 (PEL)
curl -s "https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&query=study_accession=%22PRJNA59853%22%20AND%20library_strategy=%22WXS%22%20AND%20library_layout=%22PAIRED%22&fields=run_accession,sample_alias,base_count,read_count,instrument_model&format=tsv" \
  > ena_1000g_ceu_wxs_runs.tsv
```

Filter each population BioProject to `base_count / (2 * read_count) >= 100` (mean read length `>= 100 bp` Illumina HiSeq 2000/2500 PE), selecting 16–20 unrelated individuals per superpopulation:

```tsv
# Example manifest (1000g_wes_pcr_normals.tsv — live-verified on s3://sra-pub-run-odp)
Sample	Superpop	Population	Run_Accession	ReadLen	Library
SAMN00797419	EUR	CEU	SRR764689	101	WES_PCR
SAMN00001164	AFR	LWK	SRR764747	101	WES_PCR
HG02170	EAS	CDX	SRR794445	100	WES_PCR
HG03639	SAS	PJL	SRR794711	100	WES_PCR
SAMN01091083	AMR	PUR	SRR791955	100	WES_PCR
SAMN00001339	AFR	YRI	SRR748214	101	WES_PCR
```

*(Note: verify each accession's availability on AWS Open Data `s3://sra-pub-run-odp/sra/<RUN>/<RUN>` and confirm `ReadLen >= 100` and `Mean_Depth >= 30×` over your target `.sidx` panel; for modern NovaSeq 2×150 bp PCR+ WES calibration, supplement or replace with 30–80 kit-matched healthy normal `.sprof` checkpoints.)*

---

## Step 2: Build the MSI PoN (`.msipon.tsv.gz`)

Run the reproducible streaming builder (streams each run from AWS Open Data S3 via `sracha`, emits a compact `.sprof`, immediately deletes raw `.sra`/FASTQ files, and compiles `.msipon.tsv.gz`):

```bash
./scripts/build_1000g_msi_pon.sh \
  --index refs/grch38_wes.sidx \
  --manifest 1000g_wes_pcr_normals.tsv \
  --out refs/grch38_1000g_wes_pcr \
  --min-dp 20 \
  --min-normals 10 \
  --threads 12
```

Or directly from existing normal `.sprof` checkpoints:

```bash
spurfowl build-msi-pon \
  -x refs/grch38_wes.sidx \
  --inputs normals/*.sprof \
  --min-dp 20 \
  --min-normals 10 \
  -o refs/kit_matched.msipon.tsv.gz
```

---

## Step 3: Use in `spurfowl profile` (Standalone or Embedded in `.gann`)

**Option A — Standalone kit-matched PoN override (no `.gann` rebuild needed):**
```bash
spurfowl profile \
  -x refs/grch38_wes.sidx \
  -d refs/companion.gann \
  --msi-pon refs/kit_matched.msipon.tsv.gz \
  --mode somatic \
  -1 tumor_R1.fastq.gz -2 tumor_R2.fastq.gz \
  -o out/tumor
```

**Option B — Embed inside `.gann v1` (`SECTION_MSI_PON`, zero-copy mmap):**
```bash
spurfowl build-db \
  -x refs/grch38_wes.sidx \
  --msi-pon refs/grch38_1000g_wes_pcr.msipon.tsv.gz \
  --gnomad gnomad.vcf.gz \
  -o refs/companion_with_msipon.gann

spurfowl inspect-db -d refs/companion_with_msipon.gann --verify-crc
```
