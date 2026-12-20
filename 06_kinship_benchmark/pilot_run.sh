#!/usr/bin/env bash
# One size at a time. The PLINK comparison has its own fresh work area.
set -euo pipefail
umask 077
here=$(cd "$(dirname "$0")" && pwd)
root=$(dirname "$here")
: "${ADAPTIVE_PY:?Absolute Python path required}"
: "${CALIBRATION_WORK:?Set an absolute working directory}"
: "${ARCHIVE_DIR:?Set the public marker directory}"
: "${PILOT_FILE:?Set the verified Stage 2 script path}"
size=${1:?Supply pilot size}
shift
case $size in 64|128|256) ;; *) exit 2 ;; esac
tools=$CALIBRATION_WORK/tools
base=$CALIBRATION_WORK/n$size
if [[ ${1:-} == plink ]]; then
    : "${PLINK_BIN:?Set the absolute path to the pinned PLINK 1.9 executable}"
    [[ $# == 1 && $size != 64 && $CALIBRATION_WORK == /* && $PLINK_BIN == /* ]] || exit 2
    pin=$(awk -F '\t' '$1=="plink1.9" {print $4}' "$here/outputs/inputs.tsv")
    printf '%s  %s\n' "$pin" "$PLINK_BIN" | sha256sum --check -
    "$PLINK_BIN" --version
    mkdir -p "$CALIBRATION_WORK"
    mkdir "$base"
    mkdir "$base/plink"
    options=$(sha256sum "$here/plink.args")
    printf 'plink_sha256\toptions_sha256\n%s\t%s\n' "$pin" "${options%% *}" > "$base/plink/software.tsv"
    set -- prepare plink_convert plink_check plink_distance adaptive_top plink_top \
        plink_top_stable adaptive_top_stable
else
    for stage in "$@"; do
        case $stage in
            prepare|convert|roundtrip|read|ordinary|wide|sweep|native|follow) ;;
            *) echo "Unknown pilot stage. Use 'plink' for the complete PLINK pilot." >&2; exit 2 ;;
        esac
    done
    mkdir -p "$base"
    printf '%s  %s\n' 63e8915a9887b756173547d0655611a796450cc5cef28c17f79daff4ad1e3134 "$tools/READ2.py" | sha256sum --check -
fi
measure_stage() {
    local job=$1
    shift
    systemd-run --user --wait --collect --pipe --working-directory="$PWD" \
        -p MemoryMax=32G -p MemorySwapMax=0 -p RuntimeMaxSec=1140 -p Nice=15 \
        -E OPENBLAS_NUM_THREADS=1 -E OMP_NUM_THREADS=1 -E MKL_NUM_THREADS=1 \
        -E NUMEXPR_NUM_THREADS=1 -E MPLBACKEND=Agg -E MPLCONFIGDIR="$base/mpl" \
        /usr/bin/python3 -B "$here/measure.py" "$job" "$@"
}
for stage in "$@"; do
    action=$stage
    case $stage in
        prepare) cd "$base" ;;
        convert) mkdir "$base/read"; cd "$base/read" ;;
        roundtrip|read) cd "$base/read" ;;
        plink_convert) cd "$base/plink"; action=convert ;;
        plink_check|plink_distance) cd "$base/plink" ;;
        ordinary|wide|sweep|native|follow|adaptive_top|plink_top|adaptive_top_stable|plink_top_stable)
            mkdir "$base/$stage"; cd "$base/$stage" ;;
        *) exit 2 ;;
    esac
    echo "$size $stage" "$(date -u)"
    if [[ $stage == plink_distance ]]; then
        measure_stage "$stage" "$PLINK_BIN" --script "$here/plink.args"
    elif [[ $stage == read ]]; then
        test -s roundtrip.time.tsv && awk -F '\t' 'NR==2 && $3==0 {ok=1} END {exit !ok}' roundtrip.time.tsv || exit 1
        measure_stage read "$tools/.venv/bin/python" -Bu "$tools/READ2.py" -i calls
    else
        measure_stage "$stage" "$ADAPTIVE_PY" -Bu "$here/calibrate.py" "$action" \
            --size "$size" --source "$root/05_americas/continent/work/unique" \
            --base "$base" --snp "$ARCHIVE_DIR/v66.p1_2M_compatibility.aadr.patch.PUB.snp" \
            --pilot "$PILOT_FILE"
    fi
done
