#!/usr/bin/env bash
# Use one fresh root for all three fits. Individual steps can resume from the verified fit.
set -euo pipefail
: "${DISCOVERY:?Path to Genetic Network Discovery source}"
: "${REGISTRY:?Path to Genetic Networks}"
: "${CAPTURE:?Path to the verified Akbari capture_panel}"
: "${INPUTS:?Directory containing the original public TGENO files}"
: "${PYTHON:=python3}" "${COUNT_BACKEND:=numpy}"
export PYTHONPATH="$DISCOVERY" OPENBLAS_NUM_THREADS=16 OMP_NUM_THREADS=16
here=$(cd "$(dirname "$0")" && pwd)
base=${1:?Usage: bash reproduce.sh FRESH_DIRECTORY [all|prepare|fit|nominate|validate|followup|sensitivity|collect] [first|common|native]}
action=${2:-all}
mode=${3:-all}
run() {
    nice -n 15 "$PYTHON" -uB "$@"
}
case "$action" in all|prepare|fit|nominate|validate|followup|sensitivity|collect) ;; *) exit 2 ;; esac
case "$mode" in all|first|common|native) ;; *) exit 2 ;; esac
validate() {
    if [[ $(wc -l <"$2") -le 1 ]]; then return; fi
    (
        export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
        run -c 'import sys; sys.path.insert(0,sys.argv[1]); from fit import versions; versions()' "$here"
        run -m tools.stage2_validate --bundle "$1/panel" \
            --embedding "$1/embedding.npz" --pairs-tsv "$2" \
            --out "$3" --het-policy reject --workers 4 \
            --peer-exclude-col basis=0 --peer-exclude-col tv_only_guard=1 \
            --peer-k 30 --peer-min-ratio 0.94 --null-peers 15 --peer-ratios adjusted \
            --with-pedigree-model --with-genetic-kinship --loco
    )
}
run "$here/test_screen.py"
for pass in first common native; do
    if [[ $mode != all && $mode != "$pass" ]]; then continue; fi
    work="$base/$pass"
    args=(--capture "$CAPTURE" --work "$work" --backend "$COUNT_BACKEND")
    for step in prepare fit; do
        if [[ $action != all && $action != "$step" ]]; then continue; fi
        if [[ $pass == first ]]; then
            run "$here/fit.py" "$step" --registry "$REGISTRY" "${args[@]}"
        else
            run "$here/internal.py" "$step" "$pass" --inputs "$INPUTS" "${args[@]}"
        fi
    done
    if [[ $action == all || $action == nominate ]]; then
        compare=()
        if [[ $pass != first ]]; then compare+=(--joint "$base/first"); fi
        if [[ $pass == native ]]; then compare+=(--common "$base/common"); fi
        run "$here/nominate.py" "$work" --registry "$REGISTRY" "${compare[@]}"
    fi
    if [[ $action == all || $action == validate ]]; then
        validate "$work" "$work/outputs/targets.tsv" "$work/validation"
    fi
done
if [[ $action == followup || ( $action == all && $mode == all ) ]]; then
    run "$here/followup.py" "$base"
    for pass in native first; do
        validate "$base/$pass" "$base/additional/$pass.tsv" "$base/additional/$pass"
    done
fi
if [[ $action == sensitivity || ( $action == all && $mode == all ) ]]; then
    run "$here/sensitivity.py" "$base"
    for pass in common first; do
        validate "$base/$pass" "$base/sensitivity/$pass.tsv" "$base/sensitivity/$pass"
    done
fi
if [[ $action == collect || ( $action == all && $mode == all ) ]]; then
    run "$here/collect.py" "$base" --out "$base/results" --discovery "$DISCOVERY"
    run "$here/dates.py" "$base/results" --registry "$REGISTRY" \
        --carrion "${CARRION:-$here/../../32_roman_iberia/work/raw_public/mmc3.xlsx}"
    run "$here/verify.py" "$base/results"
fi
