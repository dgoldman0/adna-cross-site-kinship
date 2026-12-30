#!/usr/bin/env bash
# Run from the repository root with a fresh absolute working directory.
set -euo pipefail
: "${RUN:?fresh directory}"
: "${PREP:?verified Study 78 preparation}"
: "${PRIOR:?Study 76 preparation with modern.npz}"
: "${PY:?Python executable}"
: "${STORE:?Atlas catalog store}"
: "${DISCOVERY:?Discovery checkout at ffe1594}"
: "${ATLAS:?Genetic Pattern Atlas checkout at 662a5f9}"
WORKERS=${WORKERS:-12}
for path in "$RUN" "$PREP" "$PRIOR" "$PY" "$STORE" "$DISCOVERY" "$ATLAS"; do
    [[ "$path" = /* ]] || exit 2
done
[[ "$WORKERS" -ge 1 && "$WORKERS" -le 16 ]] || exit 2
mkdir "$RUN"
D=82_linked_pattern_affinity
cp --parents 72_*/prepare.py 73_*/classify_lineage_markers.py 73_*/outputs/all_rare_haplotypes.tsv \
    74_*/run_pedigree_transmission.py 76_*/{communities,prepare}.py 78_*/{observations,simulate,sources}.py \
    78_*/outputs/{inputs,europe_grid,markers}.tsv 80_*/verify_design.py 80_*/definition*.tsv \
    81_*/{regions.cpp,generate.py,evidence.py,outputs/{donors,inputs}.tsv} \
    "$D"/{DESIGN.md,PHASE_DESIGN.md,*.py,joint.cpp} "$RUN"
cd "$RUN"
export PYTHONPATH="$DISCOVERY:$ATLAS:$RUN/78_ancestry_through_turnover:$RUN/81_mesoscale_pattern_affinity"
run_pool() { time OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 15 "$PY" -uB "$@"; }
run_single() { time OPENBLAS_NUM_THREADS=16 OMP_NUM_THREADS=16 nice -n 15 "$PY" -uB "$@"; }
run_single "$D/panel.py" "$PREP" "$PRIOR/modern.npz" "$STORE" "$RUN"
time nice -n 15 g++ -std=c++17 -O3 -march=native -shared -fPIC -Wall -Wextra \
    "$RUN/regions82.cpp" "$D/joint.cpp" -o "$RUN/linked.so"
for mode in main repeat weak; do
    run_pool "$D/simulate82.py" "$RUN" "$WORKERS" "$mode"
done
run_single "$D/checks.py" "$RUN"
run_pool "$D/estimate.py" "$RUN" "$((WORKERS < 8 ? WORKERS : 8))"
run_pool "$D/phase.py" "$RUN" "$WORKERS"
run_pool "$D/pairs.py" "$RUN" "$((WORKERS < 8 ? WORKERS : 8))"
