#!/usr/bin/env bash
# Supply a fresh local work directory. Leave the reference release unchanged.
set -eu
: "${REGISTRY:?Path to Genetic Networks}"
: "${DISCOVERY:?Path to the Discovery source checkout}"
: "${INPUTS:?Path to the input directory}"
: "${ANNO:?Path to the public AADR v66.p1 annotation}"
: "${PYTHON:=python3}"
root=$(cd "$(dirname "$0")" && pwd)
export PYTHONPATH="$DISCOVERY" OPENBLAS_NUM_THREADS=16 OMP_NUM_THREADS=16
if [[ $# -ne 2 || -e "$2" ]]; then
    echo "Usage: bash reproduce.sh {full|ranges} FRESH_DIRECTORY" >&2
    exit 2
fi
run() {
    nice -n 15 "$PYTHON" -uB "$@"
}
run "$root/test_ingest.py"
case "$1" in
    full)
        run "$root/fetch.py" "$INPUTS"
        source_args=(--geno "$INPUTS/akbari_2026_v4_1240k.geno")
        ;;
    ranges) source_args=(--replay-ranges) ;;
    *) echo "Expected full or ranges" >&2; exit 2 ;;
esac
run "$root/ingest.py" --registry "$REGISTRY" --inputs "$INPUTS" --annotation "$ANNO" \
    --work "$2" "${source_args[@]}"
run "$root/identity.py" --registry "$REGISTRY" --work "$2" --count-backend "${COUNT_BACKEND:-numpy}"
run "$root/verify.py" "$2/outputs"
