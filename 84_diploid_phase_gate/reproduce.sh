#!/usr/bin/env bash
# Reproduce Study 84 (Diploid Phase Gate) from the repository root.
# Required env vars: W (new absolute work dir), ROOT, PUB, PREP, GL, MAMBA,
# DISCOVERY (ffe1594), ATLAS (662a5f9), H5 (Python w/ h5py+pysam+scipy),
# TK (Python w/ adaptive_kinship+genetic_network+pattern_atlas).
set -euo pipefail
: "${W:?new work directory}" "${ROOT:?repo root with work/ caches}" "${PUB:?public ref root}"
: "${PREP:?Study 78 preparation}" "${GL:?GLIMPSE2_phase_avx512 binary}" "${MAMBA:?bcftools dir}"
: "${DISCOVERY:?Discovery checkout}" "${ATLAS:?Pattern Atlas checkout}"
: "${H5:?Python with h5py/pysam/scipy}" "${TK:?Python with toolkit}"
for p in "$W" "$ROOT" "$PUB" "$PREP" "$GL" "$MAMBA" "$DISCOVERY" "$ATLAS" "$H5" "$TK"; do
    [[ "$p" = /* ]] || { echo "Absolute path required: $p" >&2; exit 2; }
done
WORKERS=${WORKERS:-14}
[[ "$WORKERS" -ge 1 && "$WORKERS" -le 16 ]] || exit 2

export W ROOT PUB PREP GL MAMBA
export PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$DISCOVERY:$ATLAS:$PWD/84_diploid_phase_gate"

mkdir -p "$W"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$H5" -B -m unittest -v test_gate
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 nice -n 15 "$H5" -uB 84_diploid_phase_gate/prepare.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    nice -n 15 "$H5" -uB 84_diploid_phase_gate/impute.py --workers "$WORKERS"
OPENBLAS_NUM_THREADS=16 OMP_NUM_THREADS=16 \
    nice -n 15 "$H5" -uB 84_diploid_phase_gate/evaluate.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    nice -n 15 "$TK" -uB 84_diploid_phase_gate/transfer82.py --workers "$WORKERS" \
    --source82 "$ROOT/work/linked82/main"
python3 -BS 84_diploid_phase_gate/verify.py "$W/out"
