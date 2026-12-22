# Reproducing the family search

The [input inventory](outputs/inputs.tsv) identifies the public
[AADR v66.p1 archive](https://doi.org/10.7910/DVN/FFIDCW), the merged
registry and Genetic Network Discovery 9d142de. The
[additional inputs](outputs/extension_inputs.tsv) supply the later
memberships and earlier measurements. All identifiers are public
historical assay or master identifiers. The membership export reads
only historical people from the union. The modern observations have
no role in the analysis.

## Compact checks

From the repository root with Python 3.11 or newer, run

```sh
python3 -BS 30_family_haplotypes/verify.py
```

This needs only the standard library. It reconstructs the rankings,
control counts and decisions, checks identity and reference records,
validates the marker classes, compares the maxima of the 45 assignments
and checks the flanks and quarter omissions. Use `--summarize` to rebuild
the derived tables. This does not recompute genotypes.

## Numerical replay

Set `REGISTRY` to the public registry checkout containing the archived
release under `releases/`, `TOOLKIT` to the pinned Discovery checkout
and `AADR` to the folder holding the four public inputs. Use a Linux
host with NumPy and zstd. The primary and supplementary scripts each
read the compressed archive and verify its size and SHA-256 digest.
Run the commands below from the repository root. The commands stop
on the first differing table.

```sh
set -e
export PYTHONPATH="$TOOLKIT" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
study=30_family_haplotypes
python3 -BS "$study/freeze.py" --registry "$REGISTRY" --toolkit "$TOOLKIT" --check
python3 -BS "$study/members.py" --registry "$REGISTRY" --toolkit "$TOOLKIT" --check
python3 -B "$study/test_model.py"
python3 -B "$study/joint.py"
tmp=$(mktemp -d)
for name in scan fourth joint audit
do
    nice -n 15 python3 -B "$study/$name.py" --archive "$AADR" --out "$tmp/$name"
    for f in "$tmp/$name/"*.tsv
    do
        cmp "$f" "$study/outputs/${f##*/}"
    done
done
python3 -BS "$study/verify.py"
```

The primary scan took 37 seconds on three workers and 45 seconds
on two. The fourth-person scan took 24 and 28 seconds respectively.
The five primary tables and four extension tables matched byte for
byte between worker counts. The joint calculation and an independent
audit each took about 8.5 seconds on one worker. Neither requires new
downloads when the public cache is present.

The joint calculation enumerates 16 choices of observed copies, then
assigns alleles to those copies. The audit independently enumerates
128 assignments of alleles to the seven possible founder labels and
uses the observed genotype fractions. It reproduced the 1,800 scores
and 200 model contrasts to within 0.000000005 natural log units.
The numerical tests check this implementation. They cannot establish
the true underlying genotypes.

## Reading the outputs

* [Anchors](outputs/anchors.tsv) records explicit parent roles.
  [Labels](outputs/labels.tsv) supplies evaluation relationships and
  holds. [Inventory](outputs/inventory.tsv) covers the four panels with
  named parents. [Members](outputs/members.tsv) covers all 1,154 available
  unique historical assays in the supplementary search.
* [Coverage](outputs/coverage.tsv) distinguishes failed marker coverage
  from failed nominal rankings. [Peaks](outputs/peaks.tsv) gives the
  winning window for every scorable query, target and ranking rule.
  On the discovery grid, use half-open windows starting at zero.
  Six map positions preceding zero fall outside the grid.
* [Review](outputs/review.tsv) contains the first five ranks per search.
  The `recorded_arms` count uses registry family annotations. The
  `prior_flags` and `prior_stable` columns count the earlier genome-wide
  and stable pair results for each target with the two relatives.
  A prior interval can lie elsewhere. [Controls](outputs/controls.tsv)
  also includes the designated I14601 comparison, identified by zero
  recorded arms. [Performance](outputs/performance.tsv) counts directed
  queries except for `distinct` and `stringent`, which count unordered
  control triples. The `unlisted` count includes checked nominations
  with zero recorded arms, even when previous pair measurements exist.
* [Regional data](outputs/region.tsv) gives the two preselected chromosome
  18 tests and four quarter omissions. [Quarters](outputs/quarters.tsv)
  reports individual quarters, with zero indicating the whole window.
  The `ts` and `tv` marker sets are transitions and transversions.
  The field `checked` requires the transmission to beat background and
  each single alternative. The field `stringent` also requires it to
  beat the two-path model. In [simulations](outputs/simulation.tsv)
  the corresponding columns count positive calls in 1,000 replicates
  under each true model. The seed is 20261222.
* [Fourth-person comparisons](outputs/fourth.tsv) list the targets with
  enough markers for the three selected windows. A direct match is to
  I14601. The family score tests the transmission from I14619 to I14617.
  Every person in this table faces both tests on the same markers.
  [Locations](outputs/locations.tsv) gives the strongest passing person
  at each location and the number tested. For the background windows
  the table retains winners and counts only.
* [Joint comparisons](outputs/joint.tsv) give natural log score differences
  between the best all-four explanation and the best other assignment.
  The [summary](outputs/joint_summary.tsv) counts positive differences
  among four full-window fits and among all 20 fits including omissions.
  Each comparison reuses people and markers. The 20 fits are sensitivity
  checks. The selected windows overlap and cannot be tallied as separate
  discoveries.

In the local copy notation, the father has T and U, and his son has
T and M. V and W represent additional copies in the uncle. X and Y
represent additional copies in I14601. A slash separates the uncle's
copies from those assigned to I14601. Thus `TV/TX` gives both men the
paternal transmission. In `UV/TX` the uncle shares the father's other
copy. V and W can be exchanged in some configurations, so the 45
labelled assignments include equivalent fits. Each assignment holds
throughout the tested interval. The scores omit explicit switches,
allele error, reference uncertainty and linkage between sites.
