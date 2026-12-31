#!/usr/bin/env bash
# Two independent numerical runs against a verified read-only registry release.
set -euo pipefail
: "${TK:?toolkit interpreter}" "${DISCOVERY:?Discovery checkout}" "${ATLAS:?Atlas checkout}"
: "${ARCHIVE:?Atlas archives}" "${REGISTRY:?Genetic Networks checkout}" "${WORK:?work parent}"
STUDY=$(cd "$(dirname "$0")" && pwd)
RUN=$(mktemp -d "$WORK/mini90.XXXXXXXX")
printf 'Study 90 working directory %s\n' "$RUN"
mkdir "$RUN/atlas" "$RUN/discovery"
git -C "$ATLAS" archive 66d36809d738dd8242b968e36300d8153ad9a26f \
    pattern_atlas audits/mini_y_prepare.py | tar -xf - -C "$RUN/atlas"
git -C "$DISCOVERY" archive ffe1594e551a1f5f306ce1114f6decdd2987febe \
    adaptive_kinship genetic_kinship genetic_network | tar -xf - -C "$RUN/discovery"
export PYTHONPATH="$RUN/atlas:$RUN/discovery"
RELEASE="$REGISTRY/releases/5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b"
STORE="$ARCHIVE/by-manifest/91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41/store"
CENSUS="$ARCHIVE/mini-y/34553f9f2629b364a6ea5685066362e7cc782c89da945a60c675413bc49e9c21"
nice -n 15 "$TK" -B -c 'import adaptive_kinship, genetic_kinship, genetic_network, pattern_atlas, numpy
v = tuple(m.__version__ for m in (adaptive_kinship, genetic_kinship, genetic_network, pattern_atlas, numpy))
print("Imported versions", v, flush=True)
if v != ("0.5.0", "0.2.6", "0.9.0", "0.1.0", "2.5.5"):
    raise SystemExit("Version mismatch")'
replay_fragments() {
    local label="$1" jobs="$2" panel
    panel=$(nice -n 15 python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
        --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
    nice -n 15 "$TK" -B -W error "$STUDY/test_study.py"
    env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
        nice -n 15 "$TK" -B -W error "$STUDY/extract.py" \
        --store "$STORE" --release "$RELEASE" --panel "$panel" --census "$CENSUS" \
        --workers "$jobs" --work "$RUN/arrays$label" --out "$RUN/output$label"
    nice -n 15 "$TK" -B -W error "$STUDY/analyze.py" \
        --work "$RUN/arrays$label" --out "$RUN/output$label"
    nice -n 15 "$TK" -B -W error "$STUDY/all_weak.py" \
        --tables "$RUN/output$label" --work "$RUN/arrays$label" --out "$RUN/strict$label"
}
replay_fragments A 12
replay_fragments B 8
for part in arrays output strict; do
    diff -qr "$RUN/${part}A" "$RUN/${part}B"
done
diff -qr "$STUDY/outputs" "$RUN/outputA"
for file in all_weak.tsv all_weak_donors.tsv; do
    cmp "$STUDY/checks/$file" "$RUN/strictA/$file"
done
nice -n 15 "$TK" -B -W error "$STUDY/supplement.py" "$RUN/checks"
for file in opportunity.tsv uncertainty.tsv; do
    cmp "$STUDY/checks/$file" "$RUN/checks/$file"
done
nice -n 15 "$TK" -B -W error "$STUDY/verify.py" --masks
