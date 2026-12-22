# Reproducing the breakpoint review

The [input ledger](outputs/inputs.tsv) lists the four
[AADR v66.p1 archive files](https://doi.org/10.7910/DVN/FFIDCW),
the historical network release recorded by Studies 30 and 31, local
sources and the Genetic Network Discovery checkout containing Genetic
Kinship. The [additional digest](outputs/spacing_input.tsv) identifies
the Study 31 integration routine used for the spacing comparison.

## Check the saved results

Run from the repository root with Python 3.11 or newer. These checks use
the standard library and the saved tables.

```sh
set -eu
python3 -BS 30_family_haplotypes/verify.py
python3 -BS 31_inverted_search/verify.py
study=33_breakpoint_review
python3 -BS "$study/verify.py"
check=$(mktemp -d)
python3 -BS "$study/verify.py" --summarize "$check/tables"
for f in "$check/tables"/*.tsv
do
    cmp "$f" "$study/outputs/${f##*/}"
done
python3 -BS "$study/figure.py" > "$check/switches.svg"
cmp "$check/switches.svg" "$study/figures/switches.svg"
```

The verifier checks the roster, relationship and identity holds,
previous inputs, selection rules, frozen training and ranking digests,
trial counts and thresholds. It rebuilds eight summaries from the counts
and checks the figure. A printed false decision records a scientific
criterion that failed. Verification errors stop execution. The offline
check uses the recorded archive hashes. The numerical replay reads the
archive again and recomputes the observations.

## Replay from the archive

Set `TOOLKIT` to the complete checkout of
[Genetic Network Discovery](https://github.com/dgoldman0/genetic-network-discovery)
at revision `2688a5c833703862ab6b4e6164706f88024634cc` and `AADR` to
the directory containing the first four files in the ledger. The replay
uses the historical rosters and shortlists already stored here. Their
original preparation is documented in [Study 30](../30_family_haplotypes/REPRODUCE.md)
and [Study 31](../31_inverted_search/REPRODUCE.md).

The numerical runs used Linux, Python 3.13.18, NumPy 2.5.5 and
`zstdcat`. Use a system with the `fork` start method, several gigabytes
of free memory and about 2 GB of scratch space per replay. Numerical
library changes can affect byte comparisons.

```sh
set -eu
study=33_breakpoint_review
export PYTHONPATH="$TOOLKIT" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -BS "$study/verify.py" --toolkit "$TOOLKIT"
python3 -B "$study/test_model.py" -v
scratch=$(mktemp -d)
nice -n 15 python3 -B "$study/prepare_data.py" --archive "$AADR" \
    --work "$scratch/work" --out "$scratch/prep"
for stage in diagnose train evaluate
do
    nice -n 15 python3 -B "$study/run.py" "$stage" --workers 4 \
        --work "$scratch/work" --prep "$scratch/prep" \
        --out "$scratch/$stage" --frozen "$scratch/train"
done
nice -n 15 python3 -B "$study/precision.py" --work "$scratch/work" \
    --prep "$scratch/prep" --frozen "$scratch/train" --out "$scratch/precision"
nice -n 15 python3 -B "$study/spacing.py" --work "$scratch/work" \
    --prep "$scratch/prep" --out "$scratch/spacing"
for f in "$scratch"/*/*.tsv
do
    cmp "$f" "$study/outputs/${f##*/}"
done
python3 -BS "$study/verify.py" --toolkit "$TOOLKIT"
```

The archive reader checks file sizes, SHA-256 digests and assay row
identities. Preparation excludes the held and damage-restricted records,
requires unique identifiers, checks known skeletal codes within each
site and preserves the earlier chromosome mask. The resulting arrays
contain 1,145 people and 1,227,946 marker positions. They matched the
earlier extraction byte for byte. The analysis scripts read the arrays
from scratch space and write new directories. Individual calls stay
outside the repository.

For a second run, use a new scratch directory and replace `--workers 4`
with `--workers 2 --reverse` on `run.py`. Add `--reverse` to
`precision.py` and `spacing.py` for reversed tasks on two workers.
Random streams depend on comparison and trial batch. The four-worker
stages took about 83 seconds in total on GEEKOM. The reversed stages
took about 138 seconds, including a separate archive extraction in each
total. The 17 numerical tables agreed byte for byte. The six numerical
tests include independent enumerations of founder alleles, comparison
with 186 toolkit output rows, exhaustive fits of small cases, all 24
orders of four carriers and a comparison with the Study 31 integral.

## Reading the tables

* [Candidates](outputs/candidates.tsv) use chromosome, starting cM
  and sorted master identifiers as the key. A regional selection takes
  precedence when both policies selected the same people and interval.
  [Controls](outputs/controls.tsv) account for all recorded pairs.
  [Array hashes](outputs/arrays.tsv) identify the decoded inputs.
  [Coverage](outputs/coverage.tsv) uses the whole group over the core
  and flanks. The partner test uses the first three people only.
* [Partner counts](outputs/partners.tsv) and the
  [classification summary](outputs/classification.tsv) distinguish
  initial winners (`best_`) from retained calls (`call_`).
  `coverage_ok` in the summary counts comparisons out of 72.
  `stable` and `replicated` count trials passing each check separately.
  `within025` and `within050` require the correct explanation and
  every fitted boundary within the stated tolerance. `stress` is
  zero for ordinary and one for reduced coverage with errors.
* [Family windows](outputs/windows.tsv) give the support for sharing
  over independence in each marker class. [Family counts](outputs/families.tsv)
  separate the selected constant state from agreement in both classes.
  [Parental labels](outputs/origin.tsv) and [order trials](outputs/roles.tsv)
  supply the [phase](outputs/phase.tsv) and [role](outputs/order.tsv)
  summaries. `ts` and `tv` denote transitions and transversions.
* [Training](outputs/train.tsv) fixes the [rankings](outputs/ranking.tsv)
  and median thresholds. [Evaluation](outputs/evaluate.tsv) and the
  [larger repeat](outputs/precision.tsv) record exact bin counts and
  age successes. Ties receive half credit for age and no credit for
  exact membership. When carrier sets tie, distance uses the midpoint
  between the smallest and largest fraction of pairs still sharing.
* [Matched age counts](outputs/spacing.tsv) and [membership counts](outputs/spacing_bins.tsv)
  reuse simulated individuals across marker selections. [Performance](outputs/performance.tsv)
  reports means of comparison-level percentages. [Decisions](outputs/decisions.tsv)
  use differences in percentage points. [Group size](outputs/size.tsv)
  reranks the same frozen lists within each size for a descriptive check.
  The [review table](outputs/review.tsv) joins ranks, map flags and
  simulation results for each interval and group.
