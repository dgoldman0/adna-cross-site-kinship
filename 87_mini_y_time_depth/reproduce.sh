#!/usr/bin/env bash
# Run from any directory. RUN is a new location for tables and detailed measurements.
set -euo pipefail
: "${TK:?toolkit Python}" "${DISCOVERY:?Discovery checkout}" "${ATLAS:?Atlas checkout}"
: "${REGISTRY:?Genetic Networks checkout}" "${STORE:?Atlas store}" "${RUN:?fresh run directory}"
HERE=$(cd "$(dirname "$0")" && pwd)
COLLECTION=5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b
BUNDLE=8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33
RELEASE="$REGISTRY/releases/$COLLECTION"
export PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$DISCOVERY:$ATLAS:$HERE:$HERE/../86_mini_y_lineage_benchmark"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
nice -n 15 "$TK" -B -c 'import adaptive_kinship, genetic_kinship, genetic_network, pattern_atlas
versions = [m.__version__ for m in (adaptive_kinship, genetic_kinship, genetic_network, pattern_atlas)]
print("Imported versions", versions)
if versions != ["0.5.0","0.2.6","0.9.0","0.1.0"]: raise SystemExit("Version mismatch")'
nice -n 15 "$TK" -B -m unittest -v test_study87
PANEL=$(nice -n 15 python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" --bundle-id "$BUNDLE")
nice -n 15 "$TK" -uB "$HERE/run.py" --store "$STORE" --panel "$PANEL" --release "$RELEASE" \
    --out "$RUN/outputs" --work "$RUN/measurements" --workers "${WORKERS:-12}"
