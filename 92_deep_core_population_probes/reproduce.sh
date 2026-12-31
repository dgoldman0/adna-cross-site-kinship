#!/usr/bin/env bash
# Reproduce Study 92 (Probes 1-3 on deep OOA predictive cores) from verified public archives.
# Supply all checkout and data paths via environment variables.
set -euo pipefail
: "${DISCOVERY:?Genetic Network Discovery checkout}"
: "${ATLAS:?Genetic Pattern Atlas checkout}"
: "${REGISTRY:?Genetic Networks checkout}"
: "${STORE:?Frozen Atlas catalog store directory}"
: "${RUN:?Fresh output directory}"

HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/.." && pwd)
COLLECTION=5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b
BUNDLE=8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33
RELEASE="$REGISTRY/releases/$COLLECTION"
PY="${PY:-python3}"

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1

"$PY" -B -m unittest -v "$HERE/test_probes.py"
PANEL=$("$PY" -B "$REGISTRY/genotype_bundle.py" "$RELEASE" --bundle-id "$BUNDLE")

"$PY" -uB "$HERE/run_probes.py" \
  --atlas-repo "$ATLAS" \
  --discovery-repo "$DISCOVERY" \
  --store "$STORE" \
  --panel-dir "$PANEL" \
  --release-dir "$RELEASE" \
  --study73-dir "$REPO/73_regional_lineage_markers" \
  --study74-dir "$REPO/74_pedigree_pattern_transmission" \
  --study91-dir "$REPO/91_mini_y_population_triage" \
  --out-dir "$RUN/outputs" \
  --workers "${WORKERS:-8}"

"$PY" -BS "$HERE/verify.py" "$RUN/outputs"
