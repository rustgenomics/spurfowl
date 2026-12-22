#!/usr/bin/env bash
# Reproducible builder for an open-access diverse normal MSI Panel-of-Normals (.msipon.tsv.gz)
# from 1000 Genomes Phase 3 PCR+ WES normals (100-150 bp PE, balanced across EUR/AFR/EAS/SAS/AMR).
#
# Usage:
#   ./scripts/build_1000g_msi_pon.sh \
#     --index refs/grch38_wes.sidx \
#     --manifest 1000g_wes_pcr_normals.tsv \
#     --out refs/grch38_1000g_wes_pcr \
#     [--threads 12] [--min-dp 20] [--min-normals 10] [--workdir /tmp/spurfowl_msi_pon]
#
# Manifest TSV format (tab-separated, '#' comments & header skipped):
#   Sample  Superpop  Population  Run_Accession  [ReadLen]  [Library]
#   NA12878 EUR       CEU         SRR...         101        WES_PCR
#
# Requirements:
#   - spurfowl (>= 0.5.0, with `build-msi-pon`)
#   - sracha (pure-Rust SRA decoder) + aws CLI (`aws s3 cp --no-sign-request` for s3://sra-pub-run-odp)
#
# Disk hygiene:
#   Each normal's temporary .sra and FASTQs are deleted immediately after emitting its compact .sprof.

set -euo pipefail

INDEX=""
MANIFEST=""
OUT_PREFIX=""
THREADS="$(sysctl -n hw.logicalcpu 2>/dev/null || nproc 2>/dev/null || echo 8)"
MIN_DP=20
MIN_NORMALS=10
WORKDIR="/tmp/spurfowl_msi_pon_work"
SPURFOWL_BIN="${SPURFOWL_BIN:-spurfowl}"
SRACHA_BIN="${SRACHA_BIN:-sracha}"

usage() {
  sed -n '2,22p' "$0"
  exit 1
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    -x|--index)       INDEX="$2"; shift 2 ;;
    -m|--manifest)    MANIFEST="$2"; shift 2 ;;
    -o|--out)         OUT_PREFIX="$2"; shift 2 ;;
    -t|--threads)     THREADS="$2"; shift 2 ;;
    --min-dp)         MIN_DP="$2"; shift 2 ;;
    --min-normals)    MIN_NORMALS="$2"; shift 2 ;;
    --workdir)        WORKDIR="$2"; shift 2 ;;
    -h|--help)        usage ;;
    *)                echo "Unknown argument: $1" >&2; usage ;;
  esac
done

[[ -n "$INDEX" && -n "$MANIFEST" && -n "$OUT_PREFIX" ]] || usage
[[ -f "$INDEX" ]] || { echo "Error: index not found: $INDEX" >&2; exit 1; }
[[ -f "$MANIFEST" ]] || { echo "Error: manifest not found: $MANIFEST" >&2; exit 1; }

command -v "$SPURFOWL_BIN" >/dev/null 2>&1 || { echo "Error: $SPURFOWL_BIN not in PATH" >&2; exit 1; }
command -v "$SRACHA_BIN" >/dev/null 2>&1 || { echo "Error: $SRACHA_BIN not in PATH" >&2; exit 1; }
command -v aws >/dev/null 2>&1 || { echo "Error: aws CLI not in PATH (needed for AWS Open Data S3)" >&2; exit 1; }

mkdir -p "$WORKDIR/sprof" "$WORKDIR/scratch"
SPROF_MANIFEST="$WORKDIR/sprof_manifest.tsv"
printf "sample\tsprof\n" > "$SPROF_MANIFEST"

n_done=0
n_failed=0

while IFS=$'\t' read -r sample superpop pop acc read_len library _rest; do
  # Skip empty lines, comments, and header row
  [[ -z "${sample:-}" || "$sample" == \#* ]] && continue
  if [[ "$sample" == "Sample" || "$sample" == "sample" || "$acc" == "Run_Accession" || "$acc" == "run_accession" ]]; then
    continue
  fi

  # Enforce >= 100 bp read length if provided (legacy 76 bp runs truncate 25-35 bp Bethesda tracts)
  if [[ -n "${read_len:-}" && "$read_len" =~ ^[0-9]+$ && "$read_len" -lt 100 ]]; then
    echo "[skip] $sample ($acc): read_len=$read_len < 100 bp (insufficient to span 25-35 bp homopolymers)" >&2
    continue
  fi

  sprof_path="$WORKDIR/sprof/${sample}_${acc}.sprof"
  if [[ -s "$sprof_path" ]]; then
    echo "[reuse] $sample ($superpop/$pop, $acc) -> $sprof_path"
    printf "%s\t%s\n" "${sample}_${acc}" "$sprof_path" >> "$SPROF_MANIFEST"
    n_done=$((n_done + 1))
    continue
  fi

  run_dir="$WORKDIR/scratch/${sample}_${acc}"
  rm -rf "$run_dir"
  mkdir -p "$run_dir"
  echo "[fetch] $sample ($superpop/$pop, $acc) from AWS Open Data S3..."

  sra_file="$run_dir/${acc}.sra"
  if ! aws s3 cp --no-sign-request --only-show-errors "s3://sra-pub-run-odp/sra/${acc}/${acc}" "$sra_file"; then
    echo "[warn] $acc not found on s3://sra-pub-run-odp; skipping (check accession or use sracha get)" >&2
    rm -rf "$run_dir"
    n_failed=$((n_failed + 1))
    continue
  fi

  # Check for optional .vdbcache (required for aligned cSRAs)
  aws s3 cp --no-sign-request --only-show-errors "s3://sra-pub-run-odp/sra/${acc}/${acc}.vdbcache" "${sra_file}.vdbcache" 2>/dev/null || true

  echo "[stream+profile] $sample ($acc) with -t $THREADS (zero-disk interleaved pipe)..."
  if ! "$SRACHA_BIN" fastq \
      --threads "$THREADS" \
      --split interleaved \
      --qual-defline '+' \
      --no-progress \
      -Z \
      "$sra_file" \
    | "$SPURFOWL_BIN" profile \
      -x "$INDEX" \
      --interleaved \
      -1 - \
      -o "$run_dir/${sample}" \
      --mode germline \
      --no-qc \
      --emit-profile "$sprof_path" \
      -t "$THREADS"; then
    echo "[warn] $acc failed interleaved decode/profile; skipping" >&2
    rm -rf "$run_dir" "$sprof_path"
    n_failed=$((n_failed + 1))
    continue
  fi

  # Immediately delete .sra, .vdbcache, and per-sample outputs to keep disk footprint minimal
  rm -rf "$run_dir"

  printf "%s\t%s\n" "${sample}_${acc}" "$sprof_path" >> "$SPROF_MANIFEST"
  n_done=$((n_done + 1))
done < "$MANIFEST"

echo "[build-msi-pon] Assembling PoN from $n_done normal(s) (failed/skipped=$n_failed)..."
"$SPURFOWL_BIN" build-msi-pon \
  -x "$INDEX" \
  --manifest "$SPROF_MANIFEST" \
  --min-dp "$MIN_DP" \
  --min-normals "$MIN_NORMALS" \
  -o "$OUT_PREFIX" \
  -t "$THREADS"

echo "[done] MSI PoN ready! Use standalone via:"
echo "  $SPURFOWL_BIN profile -x $INDEX --msi-pon ${OUT_PREFIX}.msipon.tsv.gz ..."
echo "Or embed inside canonical .gann v1 via:"
echo "  $SPURFOWL_BIN build-db -x $INDEX --msi-pon ${OUT_PREFIX}.msipon.tsv.gz -o companion.gann ..."
