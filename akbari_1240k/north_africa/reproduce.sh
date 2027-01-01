#!/usr/bin/env bash
set -euo pipefail
: "${PYTHON:=python3}" "${DISCOVERY:?Set DISCOVERY}" "${REGISTRY:?Set REGISTRY}"
export PYTHONPATH="$DISCOVERY"
here=$(cd "$(dirname "$0")" && pwd)
base=${BASE:-"$here/../screen/work/first"}
root=${1:?Usage: bash reproduce.sh FRESH_DIRECTORY [prepare|pairs|internal|affinity|collect|all]}
step=${2:-all}
case "$step" in all|prepare|pairs|internal|affinity|collect) ;; *) exit 2 ;; esac
run() { nice -n 15 "$PYTHON" -uB "$@"; }
export OPENBLAS_NUM_THREADS=16 OMP_NUM_THREADS=16
if [[ $step == all || $step == prepare ]]; then
    run "$here/prepare.py" "$REGISTRY" "$base" "$root"
fi
if [[ $step == all || $step == pairs || $step == internal ]]; then
    for pool in punic southeast southwest internal; do
        if [[ $step == internal && $pool != internal ]]; then continue; fi
        dir="$root/$pool"
        (
            export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
            run -c 'import sys; sys.path.insert(0,sys.argv[1]); from prepare import versions; versions()' "$here"
            run -m tools.stage2_validate --bundle "$dir" --embedding "$dir/embedding.npz" \
                --pairs-tsv "$dir/pairs.tsv" --out "$dir/tests" --het-policy reject \
                --workers 2 --peer-exclude-col eligible=0 --peer-k 20 --peer-min-snps 200000 \
                --peer-min-ratio 0.94 --null-peers 15 --peer-ratios adjusted \
                --with-pedigree-model --with-genetic-kinship --loco
        )
    done
fi
if [[ $step == all || $step == affinity ]]; then
    run "$here/affinity.py" "$root"
fi
if [[ $step == all || $step == collect ]]; then
    run "$here/specimens.py" "$root/results" "${RINGBAUER:?Ringbauer supplementary tables}" \
        "${AKBARI_TABLES:?Akbari supplementary tables}"
    run "$here/summarize.py" "$root"
    run "$here/verify.py" "$root/results"
fi
