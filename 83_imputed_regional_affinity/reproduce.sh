#!/usr/bin/env bash
# Run from the repository root. W is a new absolute scratch path.
set -euo pipefail
: "${W:?new directory}" "${PREP:?Study 78 preparation}" "${REGISTRY:?Genetic Networks}"
: "${STORE:?catalog store}" "${ATLAS:?Atlas checkout}" "${DISCOVERY:?Discovery checkout}"
: "${H5:?Python with h5py, pysam, NumPy and SciPy}" "${PUB:?public reference root}"
: "${MAMBA:?directory containing bcftools}" "${GL:?GLIMPSE2 phase wrapper}"
: "${ANNOTATION:?Rohland Supplemental Data 1 ZIP}"
for path in "$W" "$PREP" "$REGISTRY" "$STORE" "$ATLAS" "$DISCOVERY" "$H5" "$PUB" "$MAMBA" "$GL" "$ANNOTATION"; do
    [[ "$path" = /* ]] || exit 2
done
export ROOT=${ROOT:-$PWD}
export COLLECTION=5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b
BUNDLE=8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33
export PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$DISCOVERY:$ATLAS"
export OPENBLAS_NUM_THREADS=16 OMP_NUM_THREADS=16
WORKERS=${WORKERS:-12}
[[ "$WORKERS" -ge 1 && "$WORKERS" -le 16 ]] || exit 2
PANEL=$(nice -n 15 python3 -B "$REGISTRY/genotype_bundle.py" "$REGISTRY/releases/$COLLECTION" --bundle-id "$BUNDLE")
export PANEL
mkdir "$W"
ln -s "$ANNOTATION" "$W/data1.zip"
cd 83_imputed_regional_affinity
run_single() { time nice -n 15 "$H5" -uB "$@"; }
run_single prepare.py
run_single archive.py
run_single archive_panel.py
run_single full.py earlier
run_single features.py raw
run_single impute.py pilot
time OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 15 "$H5" -uB impute.py "$WORKERS"
run_single features.py 19 20 21 22 combine
run_single estimate.py
run_single full.py later
run_single adjust.py control 19 20 21 22 combine
run_single checks.py
python3 -BS verify.py "$W/out"
