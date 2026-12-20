# Reproducing the four-person comparison

The main [protocol](DESIGN.md) was registered in `76c6ac1`. The
[alternative-relative diagnostic](alternatives/DESIGN.md) was registered in
`d7041a0` after the main results were available. Both use the same previously
released public data. The study has no dependency on a running discovery
service, private samples or a particular network checkout.

## Offline checks

Run from this study directory. The first command uses the Python standard
library. It verifies the published digests, enumerates the eligible paths
from the saved source records, checks the identity decisions, verifies
the marker groups, counts agreement and confirms the recorded decision
criteria. The second requires NumPy and a C++17 compiler. It also evaluates
the numerical controls, rebuilds the summaries including chromosome omissions
from the archived scores and repeats every simulated calendar inference.
Neither command requires genome files.

```sh
python3 -B verify.py
OPENBLAS_NUM_THREADS=1 python3 -B verify.py --numerical
```

The [table manifest](checksums.sha256) covers the primary and supplementary
tables. The [worker manifest](outputs/code.tsv) identifies the model, study
design and measurement code. The [input manifest](outputs/inputs.tsv) binds
the public sources and study dependencies. The [diagnostic manifest](alternatives/outputs/inputs.tsv)
adds its own code, design and frozen path roster.

## Measurement replay

Use Linux, Python 3.13, NumPy 2.5.5 and g++ with C++17. The worker forks
after decoding the reference panel. Set `ARCHIVE` to the folder with the
two AADR v66.p1 annotation and SNP map files from the manifest.
Set `RECOVERY` to the [Study 6 recovery directory](../06_kinship_benchmark/recovery/REPRODUCE.md)
with `restricted/key.tsv`, `coded/V0/panel.npz` and
`sources/41586_2024_8418_MOESM3_ESM.zip`. The key maps the public study's
masked identifiers back to published Vienna Basin samples. The worker
rejects different source digests. Use the original two-bit single-allele
matrix. A diploid genotype file would require a different emission model.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p work
trial=$(mktemp -d work/families.XXXXXXXX)
nice -n 15 python3 -B run.py --workers 6 --archive "$ARCHIVE" \
  --recovery "$RECOVERY" --out "$trial/outputs" --cache "$trial/cache"
python3 -B verify.py --numerical --replay "$trial/outputs"
python3 -B report.py "$trial/outputs"
nice -n 15 python3 -B alternatives/run.py --archive "$ARCHIVE" \
  --recovery "$RECOVERY" --out "$trial/alternatives/outputs" --cache "$trial/alt-cache"
python3 -B report.py "$trial/outputs" --alternatives
for table in outputs/*.tsv alternatives/outputs/*.tsv
do
  cmp "$table" "$trial/$table"
done
```

The supplementary worker reads the committed primary manifests and path
selection and checks the latter against a new source extraction. The
worker directories must be fresh. Keep ordered calls and maps in ignored
working storage. Only digests, counts, model scores, simulation summaries
and provenance belong in the public outputs. The main worker took 20.04
seconds with six processes and 33.47 seconds with three on the study
machine. The serial supplementary worker took 17.18 seconds. Times exclude
source acquisition and transfers.

## Reading the calculations

The [source table](outputs/source.tsv) preserves the row numbers in sheet
2 of Wang et al. Table S4, archive labels, KIN classifications and margins,
and BREADR classifications. A path has ordered roles A, B, C and D.
The [path ledger](outputs/paths.tsv) identifies the primary path for
each unordered A–C pair, the first selected path per component and the
three-generation control. Component IDs refer to the parent–child graph.
The larger Study 8 exclusion groups also include more distant connections.

In the [history table](outputs/histories.tsv), R points from the person
on the left to the next person. L points in the reverse direction.
U denotes the unobserved second parent of two full siblings. The suffix
describes the sibling pair anywhere on the path. The route column always
describes A and C. For example, LLR_full has C as the parent of B and D,
B as the parent of A, and U as the other parent of B and D. The observed
second-degree class pools grandparents and half siblings. The parents
class assumes A and C have no recent shared ancestry.

The [likelihood calculation](model.py) averages over the 16 choices of
one observed copy per person. Each choice gives one of 15 partitions by
shared ancestral copy. At a marker, integrate distinct ancestral alleles
over a beta distribution with parameters equal to the reference counts
plus one half. Sum out missing observations. Divide the emission by that
for four unrelated founders at that marker. The [forward recursion](forward.cpp)
moves between inheritance states with switch probability
`(1 − exp(−0.02 × distance in cM)) / 2` per transmission. Each chromosome
starts with uniform state probabilities. Markers with fewer than two
observed calls in a view contribute a likelihood ratio of one. The
[coverage table](outputs/coverage.tsv) identifies the informative counts.

The [score table](outputs/scores.tsv) contains chromosome contributions
for each history and view. The [assessment](outputs/assessment.tsv) records
the best degree, compatible degrees, best and retained routes, best histories,
and counts of omissions preserving the best degree or recovering the target.
The [simulation ledger](outputs/trials.tsv) preserves each draw's generating
history and all twelve fits. The unrelated substitution replaces only D's
observations and preserves D's missing markers.

The [calendar calculation](births.py) uses zero as the first person's
birth year, sums over all possible years for B and weights each history by
its joint genetic likelihood where applicable. Each admissible tuple of
three generation lags has equal mass within a history. A fourth parent link
between observed people truncates that set, so the model divides by the
remaining count. A missing co-parent needs at least one feasible year.
The [calendar ledger](outputs/calendar.tsv) gives the known B, C and D
birth years, interval bounds, posterior median and preferred route for
each draw. Coverage counts both bounds. Interval width is the difference
between upper and lower years.
