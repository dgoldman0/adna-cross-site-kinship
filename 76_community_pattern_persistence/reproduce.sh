#!/usr/bin/env bash
# Run from the study directory on the compute host. Write only into a new run directory.
set -euo pipefail
: "${REGISTRY:?Genetic Networks checkout required}"
: "${ATLAS:?Genetic Pattern Atlas snapshot required}"
: "${PUBLIC:?Phase 3 calibration inputs required}"
: "${STORE:?Frozen catalog directory required}"
: "${H5:?Python interpreter with h5py required}"
: "${PY:?Python interpreter with Discovery and NumPy required}"
: "${RUN:?New scratch run directory required}"
collection=5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b
bundle=8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33
release="$REGISTRY/releases/$collection"
mkdir "$RUN"
export PYTHONPATH="$ATLAS" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=16 OMP_NUM_THREADS=16
panel=$(nice -n 15 python3 -B "$REGISTRY/genotype_bundle.py" "$release" --bundle-id "$bundle")
nice -n 15 "$PY" -B -m unittest -v
nice -n 15 "$H5" -B prepare.py modern --public "$PUBLIC" --atlas "$ATLAS" --panel "$panel" --out "$RUN/prepared"
nice -n 15 "$PY" -B prepare.py masks --atlas "$ATLAS" --panel "$panel" --store "$STORE" --release "$release" --out "$RUN/prepared"
for workers in 12 8; do
    bank="$RUN/bank_$workers"
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
        nice -n 15 "$PY" -B -W error simulate.py --prepared "$RUN/prepared" --out "$bank" --workers "$workers"
    nice -n 15 "$PY" -B -W error summarize.py "$bank"
    nice -n 15 "$PY" -B -W error uncertainty.py "$bank"
done
for f in "$RUN"/bank_12/*.tsv; do
    cmp "$f" "$RUN/bank_8/${f##*/}"
done
for f in "$RUN"/prepared/*.tsv "$RUN"/bank_12/*.tsv; do
    cmp "$f" "outputs/${f##*/}"
done
python3 -B verify.py
