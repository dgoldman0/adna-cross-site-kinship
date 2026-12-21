# Reproducing the three-person comparisons

The [main design](DESIGN.md) at `ce42aa1` precedes the primary scores.
The [extension](DESIGN.md#exploratory-extension-after-the-main-fits)
at `7189901` follows the primary fits and an exploratory calendar check.
It precedes the extra DNA scores. The analyses use the
[public inputs](outputs/inputs.tsv) from Studies 14 and 24 at `11caec8`.
The [parent study](../REPRODUCE.md) documents the specimen and publication
records and how to reproduce their extraction. No new sequence reads
enter the three-person comparison.

## Check the saved results

Run the following from this directory in a complete checkout. The
first command uses the Python standard library. It checks the paired
hashes from each replay, the selected people and reference counts,
the graph routes by direct enumeration, the number of visible calls
on each arm, the expected degrees, chromosome sums and held comparisons.
It rebuilds the derived tables and checks the age bounds against birth
and death calendars that attain both ends. Example years in the tests
are hypothetical.

```sh
python3 -B verify.py
```

Set `BUILDER` to a checkout of
[Genetic Network Discovery](https://github.com/dgoldman0/genetic-network-discovery/tree/9918977b19a82bdccd97ec60a1e3246dcb81660a)
at `9918977b19a82bdccd97ec60a1e3246dcb81660a`. With NumPy installed,
the following command also reruns the toolkit searches and compares
the family structures and inheritance states with the saved catalogue.

```sh
python3 -B verify.py --builder "$BUILDER"
```

## Extract the alleles and repeat the fits

Set `ARCHIVE` to the directory containing the four pinned public
[Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW)
files. Use Python with NumPy, a C++ compiler and Zstandard, as in
[the pair study](../REPRODUCE.md#genetic-replay). The full fits
took 42.3 seconds with ten workers and 53.4 seconds in reverse order
with seven. The two additional fits took 10.6 and 10.4 seconds with
six and four workers. These are elapsed times for the four computations,
including the fresh extractions. They exclude setup and file transfers.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p work
run=$(mktemp -d work/check.XXXXXXXX)
nice -n 15 python3 -B fit_trios.py --archive "$ARCHIVE" --builder "$BUILDER" \
  --out "$run/main" --workers 10
nice -n 15 python3 -B fit_trios.py --archive "$ARCHIVE" --builder "$BUILDER" \
  --out "$run/reverse" --workers 7 --reverse
nice -n 15 python3 -B aunt.py --archive "$ARCHIVE" --builder "$BUILDER" \
  --base "$run/main" --out "$run/aunt_main" --workers 6
nice -n 15 python3 -B aunt.py --archive "$ARCHIVE" --builder "$BUILDER" \
  --base "$run/reverse" --out "$run/aunt_reverse" --workers 4 --reverse
python3 -B assess.py --main "$run/main" --replay "$run/reverse" \
  --extra "$run/aunt_main" --extra_replay "$run/aunt_reverse" \
  --builder "$BUILDER" --out "$run/results"
diff -qr outputs "$run/results"
```

All four runs repeat the regional checks on public source hashes,
library selection, chromosome medians and 7,875 identity comparisons
among 126 people, including five lower-coverage individuals outside
the 121-person graph. The [paired hashes](outputs/replays.tsv) matched
for all seven measurement files. Reversing the order of work tests
reproducibility. Reversing the mask changes which observations enter
a fit. Both reuse the same genomes.

## Read the measurements

* [The case graph](outputs/case.jsonl) retains the seven original
  person records and their admitted measured intervals. The header
  identifies the regional panel by digest and retains the source
  measurement and input digests. [Search results](outputs/search.tsv)
  give the number of possible intermediaries, how many have two or one
  measured connections, and the rank and missing side for the designated
  intermediary. The [overlaps](outputs/overlaps.tsv) intersect all three
  pairs in both map and physical coordinates. They use the regional
  segment estimates, including measurements outside the graph.
* [The maps](outputs/maps.tsv) identify A, B and C in each trio and the
  number of remaining frequency references. The starting 107 family
  representatives exclude the families of all three people and the
  additional Tomb 1 family exclusions in the [original protocol](../DESIGN.md).
  The `omit_sites` comparison also excludes both sites. Sites require
  at least 14 reference observations and two of each allele. We select
  transversions before enforcing the 0.05 centimorgan spacing separately
  on each map. [Observation counts](outputs/counts.tsv) give the number
  of sites at which each pair or all three could be seen. Site hashes
  identify row indices in the eligible trio input before spacing.
* [The tree catalogue](outputs/trees.tsv) gives one generation per
  parent-to-child arrow. Expected degrees are ordered A–B, B–C, A–C.
  Zero means the tree contains no recent connection for that pair.
  `common` indicates that all three can inherit one ancestral copy.
  The model admits independent founders and simple outbred families.
  Sex, Y and mitochondrial labels supply no constraints. A and C can
  be related to opposite sides of B's family, or one pair alone may
  be related. The generating branches have a fourth-degree limit.
  An induced third relationship can be more distant.
* The toolkit follows parental transmissions and integrates uncertainty
  about founder allele frequencies. It models a single observed allele
  per person and site, with error probability 0.005. Each variable
  transmission is a binary choice. At a given position the model sums
  over the eight ways to sample one copy from each person. [Fit code](fit_trios.py)
  groups transmission states with equal observation probabilities,
  refining each group by counts of its neighbors one transmission away
  until those counts agree. With A–C hidden, only the A–B and B–C
  sharing probabilities affect the observations. Every transmission
  switches with the same probability for a given genetic distance.
  The transition operator is therefore a polynomial in the adjacency
  matrix for single switches. Group totals suffice at every step.
  Histories with equal state group counts can use one calculation.
  We also checked each history against its representative on 64
  synthetic positions for both views.
* For each [score](outputs/scores.tsv) use the `joint` or `hidden`
  representative in the catalogue. Both masks use `hidden`. There
  are 980 joint and 824 masked representatives. [Summaries](outputs/summary.tsv)
  show the highest natural log likelihood relative to unrelated founders
  for those same data. A loss is the difference from that highest score
  to the best tree in the named class. `loss_ac0` forces no recent
  A–C relationship. `loss_no_common` forces no copy available to all
  three. Both allow all other degrees to change. [Details](outputs/near.tsv)
  retain all trees within two units, using 0.00001 for ties. Differences
  between scores from different people, marker sets or masks have no
  such interpretation. The 88 [omissions](outputs/omissions.tsv) subtract
  each [autosome's contribution](outputs/parts.tsv) before comparing trees.

## Read the calendars

We used [the parent study's calendar solver](../limits.py) on every
tree. In years, the adult scenario allows parenthood at 15–45 and death
at 15–60, the broad scenario 12–60 and 0–100, and the extreme scenario
12–75 and 0–110. Observed parents must live through the births of
their sampled or inferred children. Unsampled parents have the same
childbearing limits. Each person's birth is shared across all paths.
Only the Beniamin measurement changes interpretation in the childhood
calculation. The carbon can date to any time from birth through age
five while the individual was alive. Calendar years below zero denote
BCE. Intervals include both endpoints.

[Date fits](outputs/date_fits.tsv) compare the best compatible score
with the unconstrained score. `near` counts compatible trees within
two units of the unconstrained maximum. `near_same_tree` requires a
single tree to meet this condition on both marker sets. [The leaders](outputs/date_leaders.tsv)
give the event range after all constraints and include tied trees.
[The separate degree check](outputs/anchor_dates.tsv) keeps the published
second- or third-degree relationship at Noratus and fixes the proposed
cross-site degree. [Paired assignments](outputs/date_pairs.tsv) use
the four original date ranges. `near_both` requires a fit for each
family on each marker set. `same_trees` additionally requires that
each family keep the same tree across marker sets. No scores are
added across marker sets, families or calendars.

In [the extension](outputs/aunt_trees.tsv), D is A's full sibling
and C's parent. The branch names apply the [pair templates](../outputs/models.tsv)
to U, a parent of A and D, and B. Thus `full2_1` places U two
generations and B one generation from their ancestral couple.
[Scores](outputs/aunt_scores.tsv) cover both maps, reference choices
and the same views as the primary Tomb 19 fits. [The comparison](outputs/aunt_comparison.tsv)
measures loss from the original best on identical data. The five
overlapping trees reproduce the primary scores within 0.00001. The
last decimal can differ because the primary joint fit sums rounded
chromosome scores. [The calendar check](outputs/aunt_dates.tsv)
reports marginal ages under all three dates. Each `free` range
releases one date while keeping the other two fixed. `shift` is the
minimum distance in years from the recorded interval to that range.
A missing range (`..`) means the other two dates already conflict
with that tree. None of the alternative dates replaces an observation.
