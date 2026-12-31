#!/usr/bin/env bash
# Reproduce Study 91 (Module A + Module B) from verified public archives.
# Supply all checkout and data paths via environment variables.
set -euo pipefail
: "${DISCOVERY:?Genetic Network Discovery checkout}"
: "${ATLAS:?Genetic Pattern Atlas checkout}"
: "${REGISTRY:?Genetic Networks checkout}"
: "${STORE:?Frozen Atlas catalog store directory}"
: "${AADR_ANNO:?Public AADR v66.p1 .anno path}"
: "${RUN:?Fresh output directory}"

HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/.." && pwd)
COLLECTION=5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b
BUNDLE=8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33
RELEASE="$REGISTRY/releases/$COLLECTION"
PY="${PY:-python3}"

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1

"$PY" -B -m unittest -v "$HERE/test_triage.py"
PANEL=$("$PY" -B "$REGISTRY/genotype_bundle.py" "$RELEASE" --bundle-id "$BUNDLE")

"$PY" -uB "$HERE/run_triage.py" \
  --atlas-repo "$ATLAS" \
  --discovery-repo "$DISCOVERY" \
  --store "$STORE" \
  --panel-dir "$PANEL" \
  --release-dir "$RELEASE" \
  --aadr-anno "$AADR_ANNO" \
  --study73-dir "$REPO/73_regional_lineage_markers" \
  --study89-roster "$REPO/89_mini_y_demographic_profiles/outputs/roster.tsv" \
  --families-tsv "$REPO/13_parental_transmission/network_inventory/outputs/families.tsv" \
  --out-dir "$RUN/outputs" \
  --workers "${WORKERS:-8}"

"$PY" -BS "$HERE/verify.py" "$RUN/outputs"
