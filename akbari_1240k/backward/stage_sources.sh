#!/usr/bin/env bash
# Extract only pinned public sources and small tables from the three checkouts.
set -euo pipefail
cd "$(dirname "$0")"
: "${JEWISH:?Jewish genetics checkout}" "${DISCOVERY:?Genetic Network Discovery checkout}"
ADNA=${ADNA:-$(git rev-parse --show-toplevel)}
mkdir -p work
mkdir work/source work/inputs work/discovery
git -C "$JEWISH" archive b93c56acee0441bc04b86715c764a56eead0c2e6 \
  modern_placement/04_backward/{common.py,modern.py,pairs.cpp,direct.cpp,outputs/inputs.tsv} \
  modern_placement/03_blind/{arrays.py,records.py,outputs/labels.tsv} \
  modern_placement/02_snowball/{data.py,study.py} \
  modern_placement/08_single_seed/outputs/{historical_lock,modern_lock}.tsv \
  medieval_jewish_diaspora/04_sepharad_segments/outputs/people.tsv \
  medieval_tsarfat/02_diaspora_ibd_and_european_source/outputs/ashkenazi_cline_per_individual.tsv \
  se_2075bp_cohort/i34375/outputs/inputs.tsv | tar -xf - -C work/source
git -C "$DISCOVERY" archive c8ce6a219d297095e39413d5c6535008dccb0912 \
  tools genetic_network genetic_kinship adaptive_kinship | tar -xf - -C work/discovery
git -C "$ADNA" archive 89bf31346ccbb5be8252718aeaaa384a62a314ae \
  akbari_1240k/screen/outputs/{components,identity_review}.tsv \
  akbari_1240k/outputs/{coverage,capture,identity_review,bundle}.tsv | tar -xf - -C work/inputs
