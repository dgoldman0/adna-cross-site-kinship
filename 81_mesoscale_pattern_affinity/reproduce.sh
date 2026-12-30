#!/usr/bin/env bash
# Run from the repository root with the pinned Study 78 preparation, unmodified.
set -euo pipefail
: "${PREP:?Study 78 preparation containing europe.npz and terms.json}"
: "${ATLAS:?Atlas source at 662a5f9}"
: "${DISCOVERY:?Discovery source at ffe1594}"
: "${PY:?analysis Python executable}"
: "${RUN:?new absolute working directory}"
WORKERS=${WORKERS:-14}
SCORE_WORKERS=${SCORE_WORKERS:-9}
CHECK_WORKERS=${CHECK_WORKERS:-6}
for path in "$PREP" "$ATLAS" "$DISCOVERY" "$PY" "$RUN"; do
    [[ "$path" = /* ]] || exit 2
done
[[ "$WORKERS" -ge 1 && "$WORKERS" -le 16 ]] || exit 2
D=81_mesoscale_pattern_affinity
mkdir "$RUN"
cp --parents 72_*/prepare.py \
    73_*/classify_lineage_markers.py \
    73_*/outputs/all_rare_haplotypes.tsv \
    74_*/run_pedigree_transmission.py \
    76_*/{communities,prepare}.py \
    78_*/{observations,simulate,sources}.py \
    78_*/transmit.cpp \
    78_*/outputs/{inputs,europe_grid,markers}.tsv \
    80_*/verify_design.py 80_*/definition*.tsv \
    "$D"/*.py "$D"/regions.cpp "$RUN"
cd "$RUN"
export PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$DISCOVERY:$ATLAS:$RUN/78_ancestry_through_turnover"
run_pool() { time OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 15 "$PY" -uB "$@"; }
run_single() { time OPENBLAS_NUM_THREADS=16 OMP_NUM_THREADS=16 nice -n 15 "$PY" -uB "$@"; }
nice -n 15 g++ -std=c++17 -O3 -shared -fPIC -march=native -Wall -Wextra \
    78_*/transmit.cpp -o 78_ancestry_through_turnover/transmit.so
nice -n 15 g++ -std=c++17 -O3 -shared -fPIC -march=native -Wall -Wextra \
    "$D"/regions.cpp -o "$D"/regions.so
for mode in main weak; do
    run_pool "$D/generate.py" "$PREP" "$RUN" "$WORKERS" "$mode"
    run_pool "$D/evidence.py" "$PREP" "$RUN" "$WORKERS" "$mode"
done
run_pool "$D/score.py" "$RUN" "$(( WORKERS < SCORE_WORKERS ? WORKERS : SCORE_WORKERS ))"
run_pool "$D/diagnostics.py" "$PREP" "$RUN" measure "$WORKERS"
run_pool "$D/diagnostics.py" "$PREP" "$RUN" analyze "$(( WORKERS < CHECK_WORKERS ? WORKERS : CHECK_WORKERS ))"
run_single "$D/controls.py" "$PREP" "$RUN"
