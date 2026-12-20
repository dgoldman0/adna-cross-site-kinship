#!/usr/bin/env bash
# Run one population under a memory limit. Only coded calls feed either process.
set -euo pipefail
umask 077
here=$(cd "$(dirname "$0")" && pwd)
: "${ADAPTIVE_PY:?}" "${PLINK_BIN:?}" "${READ_TOOLS:?}" "${SNP_FILE:?}" "${PILOT_FILE:?}" "${CODED:?}"
population=$1
case $population in S|V) ;; *) exit 2;; esac
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export MPLBACKEND=Agg MPLCONFIGDIR="$CODED/mpl"
run_engine() {
    "$ADAPTIVE_PY" -Bu "$here/run.py" "$population" "$1" --coded "$CODED" --snp "$SNP_FILE" \
        --pilot "$PILOT_FILE" --tools "$READ_TOOLS" --plink "$PLINK_BIN"
}
run_engine prepare
run_engine read >> "$CODED/$population.read.log" 2>&1 &
reader=$!
status=0
run_engine sweep >> "$CODED/$population.sweep.log" 2>&1 || status=$?
wait "$reader" || status=$?
echo "$population exit $status"
exit "$status"
