#!/usr/bin/env bash
# Reopen a completed RUN with the same environment as reproduce.sh.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
export PYTHONPATH="$DISCOVERY:$ATLAS:$HERE:$HERE/../86_mini_y_lineage_benchmark"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=16 OMP_NUM_THREADS=16
export RELEASE="$REGISTRY/releases/5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b"
nice -n 15 "$TK" -B -c 'import adaptive_kinship, genetic_kinship, genetic_network, pattern_atlas
v = [m.__version__ for m in (adaptive_kinship, genetic_kinship, genetic_network, pattern_atlas)]
print("Imported versions", v)
if v != ["0.5.0","0.2.6","0.9.0","0.1.0"]: raise SystemExit("Version mismatch")'
PANEL=$(nice -n 15 python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
export PANEL
nice -n 15 "$TK" -B "$HERE/inspect_lead.py" "$RUN"
