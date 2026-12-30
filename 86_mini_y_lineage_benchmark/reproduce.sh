#!/usr/bin/env bash
# Reproduce Study 86 (Head-to-Head Mini-Y Benchmark) from the repository root.
# Required env vars: STORE (atlas-catalog store dir), PANEL_DIR (verified 45-panel bundle),
# RELEASE_DIR (genetic-networks collection release dir), DISCOVERY (ffe1594 checkout),
# ATLAS (662a5f9 checkout), TK (Python w/ adaptive_kinship+genetic_network+pattern_atlas+scipy),
# OUT_DIR (new absolute output directory).
set -euo pipefail
: "${STORE:?atlas-catalog store directory}"
: "${PANEL_DIR:?verified genotype bundle directory}"
: "${RELEASE_DIR:?genetic-networks release directory}"
: "${DISCOVERY:?genetic-network-discovery checkout}"
: "${ATLAS:?genetic-pattern-atlas checkout}"
: "${TK:?Python executable with toolkit}"
: "${OUT_DIR:?new absolute output directory}"
for p in "$STORE" "$PANEL_DIR" "$RELEASE_DIR" "$DISCOVERY" "$ATLAS" "$TK" "$OUT_DIR"; do
    [[ "$p" = /* ]] || { echo "Absolute path required: $p" >&2; exit 2; }
done
WORKERS=${WORKERS:-12}
[[ "$WORKERS" -ge 1 && "$WORKERS" -le 16 ]] || exit 2

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export PYTHONPATH="$DISCOVERY:$ATLAS:$PWD/73_regional_lineage_markers:$PWD/86_mini_y_lineage_benchmark"

mkdir -p "$OUT_DIR"
"$TK" -B -m unittest -v test_mini_y
nice -n 15 "$TK" -uB 86_mini_y_lineage_benchmark/run_study86.py \
    --store "$STORE" \
    --panel-dir "$PANEL_DIR" \
    --release-dir "$RELEASE_DIR" \
    --out-dir "$OUT_DIR" \
    --workers "$WORKERS"
python3 -BS 86_mini_y_lineage_benchmark/verify.py "$OUT_DIR"
