#!/usr/bin/env bash
# Reproduce Study 88 Phase 0 (Dense WGS Anchors vs 1240K Capture for Low-Coverage Shotgun)
# from the repository root.
#
# Required env vars (all absolute paths, zero hardcoded local caches):
#   G1K_DIR         Directory containing ALL.chr{19..22}.biallelic_snps.bcf and chr{19..22}.b37.gmap.gz
#   SITES_1240K_DIR Directory containing sites_1240k_chr{19..22}.tsv
#   PED_FILE        Path to 1000 Genomes pedigree/population manifest (g1k_3202_ped.txt)
#   BCFTOOLS        Path to bcftools binary
#   HTS_INC         Path to htslib include directory (containing htslib/vcf.h)
#   HTS_LIB         Path to htslib library directory (containing libhts.so)
#   PY              Python 3 executable with numpy and scipy
#   WORK_DIR        Scratch directory for extracted chromosome binaries and compiled C helpers
#   OUT_DIR         Output directory for regenerated TSV tables
#
# Optional env vars:
#   WORKERS         Worker processes (1..16, default 8)
#   CHROMS          Comma-separated chromosomes (default 19,20,21,22)
set -euo pipefail

: "${G1K_DIR:?Directory containing 1000G Phase 3 GRCh37 chr19-22 BCFs and b37 gmaps}"
: "${SITES_1240K_DIR:?Directory containing sites_1240k_chr19..22.tsv}"
: "${PED_FILE:?Path to g1k_3202_ped.txt}"
: "${BCFTOOLS:?Path to bcftools binary}"
: "${HTS_INC:?Path to htslib include directory}"
: "${HTS_LIB:?Path to htslib library directory}"
: "${PY:?Python 3 executable with numpy and scipy}"
: "${WORK_DIR:?Scratch working directory}"
: "${OUT_DIR:?Output TSV directory}"

for p in "$G1K_DIR" "$SITES_1240K_DIR" "$PED_FILE" "$BCFTOOLS" "$HTS_INC" "$HTS_LIB" "$PY" "$WORK_DIR" "$OUT_DIR"; do
    [[ "$p" = /* ]] || { echo "Absolute path required: $p" >&2; exit 2; }
done

WORKERS=${WORKERS:-8}
CHROMS=${CHROMS:-19,20,21,22}
[[ "$WORKERS" -ge 1 && "$WORKERS" -le 16 ]] || { echo "WORKERS must be in 1..16" >&2; exit 2; }

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1

mkdir -p "$WORK_DIR" "$OUT_DIR"

echo "[1/3] Running synthetic unit tests..."
"$PY" -B 88_wgs_shotgun_anchors/test_wgs_anchors.py

echo "[2/3] Running Study 88 Phase 0 benchmark (chroms=$CHROMS, workers=$WORKERS)..."
nice -n 15 "$PY" -uB 88_wgs_shotgun_anchors/run_phase0.py \
    --g1k-dir "$G1K_DIR" \
    --sites-1240k-dir "$SITES_1240K_DIR" \
    --ped-file "$PED_FILE" \
    --bcftools "$BCFTOOLS" \
    --hts-inc "$HTS_INC" \
    --hts-lib "$HTS_LIB" \
    --work-dir "$WORK_DIR" \
    --out-dir "$OUT_DIR" \
    --chroms "$CHROMS" \
    --workers "$WORKERS"

echo "[3/3] Running standalone offline verification..."
python3 -BS 88_wgs_shotgun_anchors/verify.py "$OUT_DIR"
