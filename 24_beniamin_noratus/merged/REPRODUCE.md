# Checking the wider search

The [design](DESIGN.md) in `0ce866b` fixes the comparison before
scoring. The identity checks stopped on 11 Pacific comparisons.
The [review](identity_review.tsv) in `0d6b13f` compares them with the
island-specific measurements and the published relationships before
the genetic fits. Each pair has distinct specimen codes and a published
first-degree relationship. The mixed reference lowered their chromosome
ratios. We kept all 11 comparisons and the known Liarsang-Bon twins on
hold. None of these pairs belonged to the planned set of genetic tests.

## Check the saved measurements

Use a complete checkout and run the following from this directory.
The first check needs only the Python standard library.

```sh
python3 -B -S verify.py
```

This checks the recorded inputs in this repository and the measurement
digests, enumerates the requested pairs, checks the two search modes,
compares the lineage matches with Study 22 and reconstructs the summaries.
The [regional verifier](../../20_middle_east/verify.py) independently
counts votes in both sets of 20 marker selections and checks the
chromosome mask, score cutoffs, damage restrictions and omission records.
The measurement files contain summaries, so replaying extraction and
genetic scoring requires the source genotypes.

For the toolkit replay set `BUILDER` to [Discovery](https://github.com/dgoldman0/genetic-network-discovery/tree/9918977b19a82bdccd97ec60a1e3246dcb81660a)
at `9918977b19a82bdccd97ec60a1e3246dcb81660a`. Set `RELEASE` to the
complete saved [registry](https://github.com/dgoldman0/genetic-networks)
release named `ac3643e7e47b3d867428e1a0465212121fae27806141b762c2bf128841db6175`,
the SHA-256 of its checksum table. The release includes the Armenian
panel under `additional/`. The study reads the release without installing
the temporary union. It checks the source tables and original tree
projections before including the four observations for the Beniamin
men, including two uncalled mitochondrial results. The other five
people already have records in the Lake Sevan panel.

```sh
python3 -B -S verify.py --builder "$BUILDER" --release "$RELEASE"
```

## Repeat extraction and scoring

Set `ARCHIVE` to a directory containing the four [public files](outputs/inputs.tsv)
from the [Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW).
The metadata check reads the annotation and sample index. Each full
genetic run verifies all four files and extracts 826 assays. Use the
[regional analysis environment](../../14_south_caucasus/armenia/REPRODUCE.md#repeating-the-measurements)
with NumPy, a C++ compiler and Zstandard. Use fresh directories. The
two full runs took 90.0 and 99.1 seconds. The reverse run changed the
panel order and the order of scoring tasks.

```sh
set -eu
mkdir -p work
run=$(mktemp -d work/replay.XXXXXX)
python3 -B -S verify.py --archive "$ARCHIVE" --builder "$BUILDER" --release "$RELEASE"
python3 -B -S cohort_merged.py --archive "$ARCHIVE" --release "$RELEASE" --out "$run/roster"
python3 -B -S paths_merged.py --src "$run/roster" --builder "$BUILDER" \
  --release "$RELEASE" --out "$run/graph"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 15 python3 -B scan.py --archive "$ARCHIVE" --prepared "$run/roster" \
  --out "$run/main" --workers 10
nice -n 15 python3 -B scan.py --archive "$ARCHIVE" --prepared "$run/roster" \
  --out "$run/reverse" --workers 7 --reverse
python3 -B -S collect.py --prepared "$run/roster" --graph "$run/graph" \
  --main "$run/main" --reverse "$run/reverse" --out "$run/result"
diff -qr outputs "$run/result"
```

## Reading the tables

* [People](outputs/people.tsv) maps the archive master ID to the
  genetic assay, specimen and original panel memberships. `group`
  selects the primary fit. `family` and `representative` preserve the
  Armenian reference selections. Outside people enter individually.
  The [plan](outputs/plan.tsv) records the gap between date ranges in
  calendar years, with zero for overlapping ranges. The original dates
  for the seven people come from [Study 14](../../14_south_caucasus/armenia/outputs/dates.tsv).
* [Routes](outputs/routes.tsv) counts people who connect two endpoints.
  `via` identifies the person considered in the local family analysis.
  `intermediaries` lists the actual results. The tests substituting
  the other Beniamin man admit 828 candidates because the two disputed
  pairs remain on hold. The [components](outputs/reach.tsv) describe
  graph connectivity before hiding the positive control. The union
  has 212 active measured pairs. Paths may span different source maps
  without implying a shared segment across them.
* [Lineages](outputs/lineages.tsv) gives both calls, their use under the
  study rules, the toolkit finding and any shared branch for each
  comparison. [Matches](outputs/matches.tsv) gives site, dates and
  genetic evidence. A missing call, warning or lack of a tree placement
  limits what the comparison can say.
* [Measurements](outputs/measurements) includes the four fitted reference
  groups, chromosome medians, identity results for all requested or held
  pairs and full identity table digests for 203,944 comparisons counted
  across fits. The identity screen used all 22 autosomes. Genetic scoring
  omitted chromosome 18. `_draws` retains both marker selection procedures.
  `_windows` records mismatches after dropping the chromosome containing
  the best recurring window, with the fitted expectations held fixed.
  [Replay hashes](outputs/replays.tsv) cover all 28 files.
* [Review](outputs/review.tsv), [alternate fits](outputs/sensitivity.tsv)
  and [controls](outputs/controls.tsv) separate distinct outside pairs,
  repeated panel memberships and internal tests. `overlap` and `tv` count
  all shared markers and shared transversions. `z` measures the
  standardized mismatch deficit and `ratio` the observed fraction of
  expectation. `trigger` applies the numerical thresholds, `lead` also
  requires balanced sharing, `recurrent` marks a repeated window and
  `stable_lead` requires both. `wider` marks the weaker balanced
  comparisons. `NA` denotes an unavailable result. The [counts](outputs/summary.tsv)
  use the primary fit and count people within each row. The same person
  can appear in more than one calendar band with different partners.
