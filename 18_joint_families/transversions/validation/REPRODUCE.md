# Reproducing the recorded-family comparison

The [design](DESIGN.md) was registered in `f2af49e` using the earlier
studies at `1032174`. The [input ledger](outputs/inputs.tsv) gives file
sizes, public accessions and SHA-256 digests. The [worker ledger](outputs/code.tsv)
identifies the measurement code and protocol. The [table manifest](checksums.sha256)
covers seven measurement tables and two analysis tables.

## Offline checks

From this directory the first command needs only Python's standard
library. The second requires NumPy and g++ with C++17. Both use the
archived tables without reading the genotype matrix.

```sh
python3 -B -S verify.py
OPENBLAS_NUM_THREADS=1 python3 -B verify.py --numerical
```

The [verifier](verify.py) checks the inputs, original target selection,
pair checks, maps, chromosome partition, fit inventory, retained
relationships and counts. The numerical option repeats 17 small checks,
reconstructs the original 336 reference fits and regenerates both
analysis tables including the chromosome omissions. The offline analysis
used Python 3.13.7 and NumPy 2.3.3.

## Repeat the measurements

Use Linux, Python 3.13.18, NumPy 2.5.5 and g++ with C++17. Set `ARCHIVE`
and `RECOVERY` as described in the [Study 18 instructions](../../REPRODUCE.md#measurement-replay).
These folders supply the public [Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW)
annotation and genetic map, the corresponding prepared single-allele
panel and identifier key, and the supplementary archive for
[Wang et al.](https://doi.org/10.1038/s41586-024-08418-5).
Each measurement needs a fresh output directory.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p work
trial=$(mktemp -d work/observed.XXXXXXXX)
nice -n 15 python3 -B score.py --archive "$ARCHIVE" --recovery "$RECOVERY" \
  --out "$trial/outputs" --workers 8
nice -n 15 python3 -B score.py --archive "$ARCHIVE" --recovery "$RECOVERY" \
  --out "$trial/repeat" --workers 4
python3 -B verify.py --numerical --replay "$trial/repeat"
python3 -B summarize.py "$trial/outputs"
for table in outputs/*.tsv
do
  cmp "$table" "$trial/$table"
done
```

The eight-worker run took 11.8 seconds. The four-worker repeat took
16.9 seconds and reproduced all seven measurement tables byte for byte.
These times exclude data acquisition, transfers and offline analysis.

## Read the tables

The [worker](score.py) reconstructs the original source records from the
archive and Wang et al. Table S4. It compares the 31 longer paths with
the [six-person identity records](../../extension/outputs/identity.tsv)
and the other 22 with the [quartet identity records](../../outputs/identity.tsv).
The 597 checks count fifteen pairs per six-person path and six per quartet.
Individuals and pairs can occur in several paths. The [roster](outputs/roster.tsv)
keeps the original trio label, the path in computational order and the
zero-based leftmost index of each nested view. The original trio can
appear in reverse order.

The [marker selection](../paired.py) takes a single outside reference and
the same eligible positions for each complete path. The [panels](outputs/panels.tsv)
record the full spaced map (`all`), its transversion subset (`current`)
and transversions selected before spacing (`first`). Gaps use adjacent
positions within each evaluation chromosome. The column `shared_current`
counts positions shared with the original transversion selection.

The [score table](outputs/scores.tsv) gives the highest log likelihood
ratio for each relationship. Screening chromosomes 1, 6, 11, 16 and 21
are absent from every fit. For the all-marker and current transversion
views, `max_error` compares all four scores to the original chromosome
contributions from the [quartet](../../outputs/scores.tsv) or
[six-person](../../extension/outputs/chromosomes.tsv) calculation on the
same 17 chromosomes. The largest difference was below 0.00000000045
natural log units. The [new chromosome table](outputs/chromosomes.tsv)
contains contributions for every allowed history and view.

The [analysis](summarize.py) recomputes the best fit for each relationship
after every chromosome omission. The [assessment](outputs/assessment.tsv)
records the leading degree (`top`), degrees within two units (`retained`),
unpooled alternatives (`routes`), surviving histories (`models`) and
the lead of the recorded degree over the strongest rival (`lead`).
For the grandmother control, `LLR_1` denotes the recorded history in the
[extension notation](../../extension/REPRODUCE.md#selection-measurement-and-controls).
The [grouped results](outputs/summary.tsv) compare each selection with
`current` at the same family size. Gains and losses refer to a unique
first choice, with ties defined within 0.00001 log units. The columns
`gained_sole` and `lost_sole` apply the two-unit margin. For background
comparisons these fields measure agreement with the two-parent explanation.
The `maximum` column separates the two cohorts throughout.
