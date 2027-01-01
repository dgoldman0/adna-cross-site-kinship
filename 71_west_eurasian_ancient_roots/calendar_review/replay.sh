#!/usr/bin/env bash
# Supply absolute paths, including a new output directory. Run only on a free compute host.
set -euo pipefail
: "${TK:?Python}" "${DISCOVERY:?}" "${REGISTRY:?}" "${ATLAS:?}" "${ATLAS73:?}" "${ATLAS91:?}"
: "${STORE:?}" "${AADR_ANNO:?}" "${RUNS:?new absolute output directory}"
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
X=$ROOT/73_regional_lineage_markers
L=$ROOT/87_mini_y_time_depth
REL=$REGISTRY/releases/5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b
export RELEASE=$REL TK DISCOVERY REGISTRY ATLAS STORE
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export PYTHONPATH=$DISCOVERY:$ATLAS:$L:$ROOT/86_mini_y_lineage_benchmark
PY=$TK
G=$RUNS
[[ $G = /* ]]
mkdir "$G"
cd "$G"
PANEL=$(nice -n 15 python3 -B "$REGISTRY/genotype_bundle.py" "$REL" --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
export PANEL
RUNNER=$HERE/impact.py

study_review() {
    local num=$1 mode=$2 out=$3 workers=$4
    local src=$ATLAS key=ATLAS$num
    if [[ $num == 73 || $num == 91 ]]; then src=${!key}; fi
    local params=(--store "$STORE" --workers "$workers")
    if [[ $num == 87 ]]; then params+=(--panel "$PANEL" --release "$REL" --out "$G/$out/outputs" --work "$G/$out/measurements")
    else params+=(--panel-dir "$PANEL" --release-dir "$REL" --out-dir "$G/$out/outputs")
    fi
    if [[ $num == 73 || $num == 91 ]]; then params+=(--atlas-repo "$src"); fi
    if [[ $num == 91 ]]; then
        params+=(--discovery-repo "$DISCOVERY" --study73-dir "$X"
                 --study89-roster "$ROOT/89_mini_y_demographic_profiles/outputs/roster.tsv"
                 --families-tsv "$ROOT/13_parental_transmission/network_inventory/outputs/families.tsv" --aadr-anno "$AADR_ANNO")
    fi
    PYTHONPATH=$DISCOVERY:$src nice -n 15 "$PY" -Bu "$RUNNER" "$num" "$mode" "${params[@]}" > "$out.log" 2>&1 || { tail -20 "$out.log";exit 1; }
    tail -4 "$out.log" | cut -c1-170
    grep 'Serial checks passed' "$out.log"
}
baseline() {
    for path in "$ROOT"/"$1"_*/outputs/*.tsv; do
        if [[ $1 == 87 && ${path##*/} == lead.tsv ]]; then continue; fi
        cmp "$path" "$2/outputs/${path##*/}"
    done
}

RUN=$G/baseline87 WORKERS=8 bash "$L/reproduce.sh"
baseline 87 baseline87
study_review 87 bounds revised87 7
study_review 87 bounds replay87 4
for table in revised87/outputs/*.tsv revised87/measurements/*.npz; do
    cmp "$table" "replay87/${table#*/}"
done
nice -n 15 "$TK" -B "$L/check_measurements.py" revised87
nice -n 15 "$TK" -B "$L/inspect_lead.py" revised87
nice -n 15 "$TK" -B "$HERE/quartets.py" baseline87/measurements revised87/measurements > quartets.tsv
study_review 86 original base86 5
baseline 86 base86
study_review 86 mid mid86 5
python3 -BS "$ROOT/86_mini_y_lineage_benchmark/verify.py" "$G/mid86/outputs"
study_review 91 original old91 4
baseline 91 old91
study_review 91 mid mid91 4
python3 -BS "$ROOT/91_mini_y_population_triage/verify.py" "$G/mid91/outputs"
RUNNER=$HERE/late.py
study_review 91 mid updated91 4
RUNNER=$HERE/impact.py
study_review 73 original base73 5
baseline 73 base73
for mode in mid early late; do
    study_review 73 "$mode" "${mode}73" 5
done
nice -n 15 python3 -BS "$HERE/compare.py" "$G" "$G/review"
(cd "$G/review" && sha256sum -c "$HERE/impact.sha256")
