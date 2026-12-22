# Reproducing the chromosome search

Run commands from the repository root. The public [input ledger](outputs/inputs.tsv)
pins the four [AADR v66.p1 files](https://doi.org/10.7910/DVN/FFIDCW),
the nine-panel historical release, toolkit sources at revision
`9d142de045a9fb4df8bef35cddfc1eeae3bd425b` and prior study inputs.
[Study 30](../30_family_haplotypes/REPRODUCE.md) supplies the checked
roster and archive reader. Names in the panel column identify source
collections. They carry no individual ancestry inference.

## Check the saved result

The portable check uses the Python 3.11 or newer standard library.

```sh
python3 -BS 30_family_haplotypes/verify.py
python3 -BS 31_inverted_search/verify.py
```

The second command checks local inputs, traverses both complete ranked
tables, checks exclusions, reselects the seven lists under both budgets,
recounts stored matches and reconstructs the decision from integer
trial counts. Use `--summarize` to regenerate the six derived reports.
The numerical replay below is necessary to recompute genotypes or
simulate new observations.

## Replay the measurements

Set `REGISTRY` to the public registry checkout containing the pinned
release, `TOOLKIT` to the matching toolkit checkout, and `AADR` to the
directory with the public archive files. The numerical run used Linux,
Python 3.13.18, NumPy 2.5.5, zstd, GNU C++ 15.2 and OpenMP, with one
BLAS thread. The code requires a host with the memory for the genotype
array and temporary arrays, a C++17 compiler and Python's fork start
method. Allow about 2 GB of scratch space per replay. Different NumPy
or compression library versions can affect byte-level comparisons.

```sh
set -eu
study=31_inverted_search
export PYTHONPATH="$TOOLKIT" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -BS "$study/index.py" --registry "$REGISTRY" --toolkit "$TOOLKIT" --check
scratch=$(mktemp -d)
for step in sweep support rank recover
do
    set -- --work "$scratch/work" --out "$scratch/$step" --workers 4
    case "$step" in
        sweep) set -- "$@" --archive "$AADR" ;;
        recover) set -- "$@" --extra ;;
    esac
    nice -n 15 python3 -B "$study/$step.py" "$@"
    for file in "$scratch/$step"/*.tsv*
    do
        cmp "$file" "$study/outputs/${file##*/}"
    done
done
python3 -BS "$study/verify.py"
```

The public tables are frozen inputs between steps. The loop compares
each generated stage with them before continuing. For example, the
recovery run reads the frozen shortlists. The first step validates
assay identities and archive hashes. It checks 48 whole pair counts
against direct array counts, and the second checks 48 local scores
per policy against an independent calculation. Recovery checks all
selected windows, reproduces their ranking scores from independently
built masks, and tests the integration weights against a three-marker
example. No script writes to the network or the archive.

The four-worker replay from the archive took 109 seconds on GEEKOM.
All 25 numerical output files matched the original six-worker results
byte for byte. Separate two-worker runs also reproduced the rankings
and primary simulation tables. The coordinate review uses the earlier
study's published mask as a retrospective check. It preserves the
rankings, trial outcomes and decision.

## Reading the tables

* [People](outputs/people.tsv), [links](outputs/links.tsv) and
  [relationships](outputs/relationships.tsv) come from the historical
  release and the recorded earlier decisions. The first possible birth
  plus independent zero-based uniform draws of widths `years` and
  `ages` gives the calendar distribution. Coordinates without an
  explicit calendar range stay outside the date comparison.
* [Grid](outputs/grid.tsv) uses half-open intervals in centimorgans.
  [Projected intervals](outputs/projected.tsv) retain the original
  record key. A stored nomination needs at least 6 cM in an 8 cM grid
  window. [Counts](outputs/counts.tsv) precede the new [pair holds](outputs/holds.tsv).
  [Pooled groups](outputs/blocks.tsv) use the [close pair list](outputs/close.tsv).
  [Regional groups](outputs/regional_blocks.tsv) use [panel medians](outputs/medians.tsv).
  Both preserve recorded and previous adaptive connections.
* [Support](outputs/support.tsv) counts pair-window requests.
  Direct and stored rows overlap in the row labelled both. The
  [coverage report](outputs/coverage.tsv) counts each source interval
  or pair once when any of its windows meets the specified condition.
  The direct nomination count precedes local checks. Recovered requires
  both. Coverage for parent–child records refers to stored intervals.
* Each policy has `_stored.tsv` for projected windows and `_cliques.tsv`
  for the number of complete groups at each window. The compressed
  [regional](outputs/regional_ranks.tsv.gz) and [pooled](outputs/pooled_ranks.tsv.gz)
  rankings keep one central window per carrier set. The key joins
  chromosome, start in cM and sorted master identifiers. A stored or
  direct flag requires that route for all pairs at that window. The
  transversion flag is −1 for a pair, 0 for a group beating independence
  only in at least one triple, and 1 when every triple beats every
  alternative. Margins are minimum log score differences across triples.
  Rarity counts the smallest number of agreements at reference frequency
  at most 10% over the pairs. Flank gaps are measured in cM after thinning.
* The [regional](outputs/regional_shortlist.tsv) and [pooled](outputs/pooled_shortlist.tsv)
  review lists were committed with the rankings before simulation.
  A value of 1 in `single` limits the list to one item per chromosome.
  `_recovery.tsv` records correct calls out of 500 per class. Young means
  6 generations, old means the age in `older`. Exact uses the simulated
  endpoints. Found requires a successful blind insertion at the same
  replicate index. In `_detection.tsv`, checked means all local support
  checks at a supplied location. Direct also requires every initial
  pair nomination. Usable substitutions retain sufficient call counts.
* The later `_validation.tsv` files record the threshold, a probability
  of correct ordering (`auc`, from zero to one) and correct calls out of
  2,000 per class at two cutoffs. The `_spans.tsv` files give internal
  gaps in bases, jointly usable positions and intermediate detection
  counts. The [review table](outputs/review.tsv) adds a retrospective
  flag using the [Study 4 mask](outputs/mask_input.tsv). It records
  centromere overlap, a 2 Mb margin, chromosome 6 from 25 to 35 Mb
  or chromosome 8 from 7 to 13 Mb. A dash means none of those flags.
  It does not certify map quality.
* The [inventory](outputs/inventory.tsv) counts all retained groups
  and the subset with dates. The [comparison](outputs/performance.tsv)
  reports accuracy and recall in percent, with raw counts of eligible
  items, disruptions, trials and recoveries. The [decision](outputs/decision.tsv)
  gives differences from each comparator in counts and percentage points.
  The simulated tests share items between rules and between policies.

## Interpreting the clock

For a pair with a total path of `g` generations, survival at distance
`d` cM from a core edge is `exp(−g d / 100)`. Differences between
successive survival probabilities give the weights on the number of
intact observations. Include the mass before the first marker and
after the last. For each possible endpoint, multiply the sharing ratios
up to that point and average the products with those weights. Sum the
log contrasts across pairs and both sides. Reused paths make this a
composite score. Its numerical size gives no calibrated confidence
interval. Conditioning on an intact core also leaves its chance of
survival to the sampled people out of the age test. Simulations at
the selected masks do not reproduce selection of a winner across the
genome, local linkage disequilibrium or population history.
