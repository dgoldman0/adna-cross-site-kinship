#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
: "${PUBLIC:?Directory with the public data caches}" "${AKBARI:?Akbari capture intake}"
export PUBLIC AKBARI SEEDS=${SEEDS:-"$PUBLIC/historical_network/18_sb604_19panel_modern_snowball/work/prepared"}
export PYTHONPATH="$PWD/work/discovery"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_THREAD_LIMIT=1
export WORKERS=${WORKERS:-10}
((WORKERS > 0 && WORKERS <= 16))
py=${PYTHON:-"$PUBLIC/.venv_study3/bin/python"}
run_study() { nice -n 15 "$py" -Bu "$@"; }
step=${1:-all}
case "$step" in
  all|screen|collect) ;;
  *) echo "Expected all, screen or collect" >&2; exit 2 ;;
esac
if [[ "$step" != collect ]]; then
    test -s work/discovery/tools/experimental/backward-snowball-v1.json
    test ! -e work/results
    run_study prepare.py
    OMP_THREAD_LIMIT=4 run_study partners.py
    run_study direct.py pilot
    run_study direct.py all
    run_study extend.py pilot
    run_study extend.py all
    run_study neighbors.py
    run_study publish_tables.py
    run_study opportunity.py
    run_study all_arrays.py
    run_study stability.py
fi
if [[ "$step" != screen ]]; then
    run_study -S summarize.py
    run_study -S recurrence.py
    run_study -S verify.py work/results
fi
