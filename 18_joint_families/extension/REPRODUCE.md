# Reproducing the three-to-six-person study

The [design](DESIGN.md) was registered in `842f7b0`. The worker uses the
original Study 18 source and measurement files at `c064137`. The
[public input manifest](outputs/inputs.tsv) gives the accessions, file sizes
and SHA-256 digests. The [worker manifest](outputs/code.tsv) identifies the
design and the programs used for measurement. The [table manifest](checksums.sha256)
covers the 15 measurement tables and eight results tables.

## Offline verification

Run these commands from this directory. The first requires only the
Python standard library. The second also needs NumPy and g++ with C++17.
Both use the saved public tables and local source files. Neither requires
access to the genome matrix.

```sh
python3 -B -S verify.py
OPENBLAS_NUM_THREADS=1 python3 -B verify.py --numerical
```

The [verifier](verify.py) checks the manifests, eligibility and ordering,
specimen and chromosome checks, extent of the measured paths, simulation
labels, summary counts and decision criteria. The numerical option
reruns 13 [small controls](outputs/checks.tsv), enumerates the paths from
the pilot records and regenerates all eight results tables in a temporary
directory. The local summary run used Python 3.13.7 and NumPy 2.3.3.

## Repeating the measurements

Use Linux, Python 3.13.18, NumPy 2.5.5 and g++ with C++17. Set `ARCHIVE`
and `RECOVERY` as described in the [pilot instructions](../REPRODUCE.md#measurement-replay).
These locations identify the public [Allen Ancient DNA Resource, version 66.p1](https://doi.org/10.7910/DVN/FFIDCW)
annotation and genetic map, the previously prepared single-allele Vienna
Basin panel and its identifier key, and the supplementary archive for
[Wang et al.](https://doi.org/10.1038/s41586-024-08418-5).
Keep the ordered chromosome arrays under ignored working storage. Each
run needs fresh cache and output directories.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p work
trial=$(mktemp -d work/extension.XXXXXXXX)
nice -n 15 python3 -B run.py --archive "$ARCHIVE" --recovery "$RECOVERY" \
  --workers 10 --out "$trial/outputs" --cache "$trial/ordered"
python3 -B verify.py --numerical --replay "$trial/outputs"
python3 -B report.py "$trial/outputs"
for table in outputs/*.tsv
do
  cmp "$table" "$trial/$table"
done
```

Measurement took about 98 seconds with ten workers. The replay with eight
workers took about 123 seconds and reproduced all 15 worker tables byte for
byte. These times exclude data acquisition, transfer and summary generation.
The worker prepares the model tables once before forking.

## Selection, measurement and controls

The [cohort code](cohort.py) repeats the pilot's extraction of the
[source records](../outputs/source.tsv) and [target paths](../outputs/paths.tsv).
It requires exact agreement with both ledgers before extending the trios.
The [346 candidates](outputs/options.tsv) include one record per eligible
path and original trio. The [roster](outputs/roster.tsv) also keeps 22
trios without a six-person extension. The column `start` is the zero-based
index of the first person in the target trio on the oriented path. A
value of zero leaves a single end to extend. A value of one allows a
choice. Each [pair audit](outputs/identity.tsv) uses all 22 autosomes.
The [cache records](outputs/cache.tsv) give the input keys, ordered
observation digests and counts. The worker repeats the real measurements
after reloading the cache and requires identical results.

The [worker](run.py) uses chromosomes 1, 6, 11, 16 and 21 to measure
overlap and the margin for full siblings in the [observed](outputs/screen.tsv)
and [simulated](outputs/nominations.tsv) pairs. The middle person's calls
are missing for that calculation. The column `person` identifies a possible
addition and `other` the person two links inward. The [analysis](report.py)
uses only the relative's screening margin and overlap to choose the next
available end. A sibling margin must exceed two natural log units to take
precedence over overlap. The ordering uses all screening markers for both
evaluations. The other 17 autosomes contribute the joint fits.

The [model](pathmodel.py) admits 5, 12, 28 and 64 histories at sizes three
through six. In the [history table](outputs/histories.tsv), R means the
parent is on the left and L means the parent is on the right. Digits after
the underscore locate the first member of each full-sibling pair. People
are numbered from zero. Indices at or above the number observed identify
unsampled parents. A history with opposing arrows pointing away from one
parent permits half siblings or full siblings where the other parent is
consistent with the surrounding links.

At each marker the model averages over the two possible chromosome copies
per person. Copies inherited from the same founder chromosome share one
allele. Integrate the founder frequency over the outside reference counts
plus one half per allele and use an error probability of 0.005 per call.
The [forward calculation](../forward.cpp) propagates inheritance states
along the ordered genetic map and resets at each chromosome. Each marker
enters a joint fit once. A marker with fewer than two calls in a view
contributes a likelihood ratio of one. No screening score or overlapping
pair or trio score enters the joint fit.

The [controls](controls.py) compare direct state summation for selected
five- and six-person examples, reversed paths, missing endpoints, and the
original trio and quartet calculations. In the [Mödling control](outputs/control.tsv)
we also repeat the 22-chromosome measurement of MGS080, MGS060, MGS055
and MGS230 from the pilot. The maximum discrepancy with the saved
chromosome scores was below 0.00000000005 natural log units.

## Interpreting the tables

The [scores](outputs/scores.tsv) and [simulated draws](outputs/trials.tsv)
record every contiguous view of the chosen path that contains the target
trio. The column `left` identifies where a view of length `n` begins.
For each relationship we maximize the log likelihood over compatible
histories. The real [chromosome scores](outputs/chromosomes.tsv) permit
the same maximization after dropping each evaluation chromosome in turn.
The [individual comparisons](outputs/assessment.tsv) show the routes
retained within two units, the degrees after pooling the two second-degree
routes, and the number of omissions preserving the leading degree.
The [observed alternatives](outputs/choice.tsv) and [simulated alternatives](outputs/sensitivity.tsv)
distinguish disagreement between the selection rules from disagreement
between any two available views.

In the [Mödling summary](outputs/observed.tsv) and [simulation summary](outputs/simulation.tsv),
`correct` counts unique first choices, with ties defined to 0.00001 log
units. The columns `resolved` and `false_single` count correct and wrong
answers standing alone within two units. An `excluded` answer can have
more than one competitor in the margin. Initial ambiguity uses the four
routes even where the recorded answer covers only degree. Gains and
losses in these summaries compare consecutive stages for the same rule.

For the simulations we cycle through four [marker maps](outputs/templates.tsv)
within each of 64 histories, preserving missing calls. The simulator draws
explicit crossover positions independently of the forward calculation.
There are four draws per map and history, with seed 18262026 plus the
draw index. The [paired differences](outputs/comparisons.tsv) compare
each targeted size with the trio or the two orders at the same size.
The [registered decisions](outputs/decisions.tsv) use only these comparisons.
The additional [balanced accuracy table](outputs/balanced.tsv) weights
the four correct first-choice rates equally across the full cohort.

For each 95% interval we use the 2.5th and 97.5th percentiles of 10,000
resamples with seed 18262027. We resample the four draws with replacement
within each of the 256 map and history combinations, keeping a draw's
entire trajectory together. We recalculate the denominator of initially
ambiguous cases in every resample. Balanced accuracy differences use the
same resampling scheme with all cases included.
