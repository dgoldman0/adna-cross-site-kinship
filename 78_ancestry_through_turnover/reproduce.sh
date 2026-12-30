#!/usr/bin/env bash
# Run from the repository root. All outputs, including compiled code, stay in RUN.
set -euo pipefail
: "${RUN:?set a fresh absolute run directory}"
: "${REGISTRY:?set Genetic Networks checkout}"
: "${DISCOVERY:?set Discovery source at ffe1594}"
: "${ATLAS:?set Genetic Pattern Atlas source at 662a5f9}"
: "${STORE:?set frozen Atlas store}"
: "${GRAPH:?set absolute historical graph file}"
: "${PUBLIC:?set verified public Phase 3 directory}"
: "${PRIOR:?set Study 76 prepared directory}"
: "${PY:?set Python executable for analysis}"
: "${H5:?set Python executable with h5py}"
WORKERS=${WORKERS:-14}
if [[ "$RUN" != /* || "$WORKERS" -lt 1 || "$WORKERS" -gt 16 ]]; then exit 2; fi
mkdir "$RUN"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=16 OMP_NUM_THREADS=16
export PYTHONPATH="$DISCOVERY:$ATLAS:$RUN/78_ancestry_through_turnover"
collection=5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b
bundle=8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33
panel=$(nice -n 15 python3 -B "$REGISTRY/genotype_bundle.py" "$REGISTRY/releases/$collection" --bundle-id "$bundle")
cp --parents 72_*/prepare.py 73_*/classify_lineage_markers.py 73_*/outputs/all_rare_haplotypes.tsv \
  74_*/run_pedigree_transmission.py 76_*/{communities,prepare}.py 76_*/outputs/inputs.tsv \
  7[789]_*/*.py 78_*/transmit.cpp 80_*/*.py 80_*/definition*.tsv "$RUN"
cd "$RUN"
mkdir -p results/{77,78,79,80}
run_single() { time nice -n 15 "$PY" -uB "$@"; }
run_pool() { time OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 15 "$PY" -uB "$@"; }
nice -n 15 g++ -std=c++17 -shared -fPIC -O3 -march=native -Wall -Wextra 78_*/transmit.cpp -o 78_ancestry_through_turnover/transmit.so
run_single 80_*/verify_design.py --store "$STORE" --graph "$GRAPH"
run_single 78_*/sources.py "$STORE" "$panel" "$REGISTRY" "$GRAPH" "$PRIOR" prep
time nice -n 15 "$H5" -B 78_*/harmonize.py "$panel" prep "$ATLAS" "$PUBLIC" "$PRIOR" results/78
run_single 80_*/coverage.py prep results "$panel"
cp prep/{identity,quarantine,skeletal,markers}.tsv results/78/
cp prep/reserved.tsv results/77/
run_pool 78_*/simulate.py prep pilot "$WORKERS" 0 32
run_pool 78_*/simulate.py prep bank "$WORKERS" 32 1056
run_pool 78_*/compare.py bank results/78 "$(( WORKERS < 5 ? WORKERS : 5 ))"
run_pool 78_*/branches.py prep results/78 "$WORKERS"
run_single 77_*/power.py results
run_pool 77_*/discovery.py prep "$panel" results/77 "$WORKERS" prepare
run_pool 77_*/timing.py prep results/77 "$WORKERS"
run_pool 79_*/calibrate.py prep results/79 "$WORKERS"
run_single 78_*/audit.py results prep "$REGISTRY" "$STORE" "$ATLAS" bank
for i in 77 78 79 80; do
    dir=$(echo "${i}"_*)
    ln -s "$RUN/results/$i" "$dir/outputs"
    python3 -BS "$dir/verify.py"
done
