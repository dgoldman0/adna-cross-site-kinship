# What a second look adds to the Xinjiang screen

The ordinary screen found the same 19 pairs among 11,306 scorable
Xinjiang comparisons. The [review rules](DESIGN.md) selected another
14 pairs. Seven shared at least one stretch of 12 centimorgans (cM)
under both marker choices and both directions of marker selection.
The other seven remain in the [comparison table](outputs/comparison.tsv).
These results leave the ordinary calls and the portable networks unchanged.

## Does the order of the trio change the result?

For each of [four clusters](outputs/trios.tsv) Genetic Kinship 0.2.1
compared 152 distinct directed family trees. Every history within two
log-likelihood units of the best used the same middle person as the
original Study 28 analysis. This held on all markers and on transversions
alone. A middle position describes the model's two connections. The
person in that position need not be a parent of either endpoint.

| Cluster | Middle person | Best log likelihood ratio, all markers | Transversions | Histories within two units, all / transversions |
|---|---|---:|---:|---:|
| Liushui and Wutulan, XJ_C03 | C1633 | 156.99 | 101.21 | 2 / 2 |
| Chaganguole and Xianshuiquangucheng, XJ_C08 | C2043 | 44.85 | 29.61 | 3 / 5 |
| Zhagunluke, XJ_C10 | C833 | 497.91 | 322.03 | 3 / 3 |
| Zhagunluke, XJ_C15 | C812 | 331.80 | 113.00 | 4 / 1 |

The [ordered fits](outputs/centres.tsv) recover the earlier failure
when people are listed alphabetically. In the last two clusters that
ordering limits the best all-marker score to 322.39 and 274.20.
The [complete scores](outputs/trio_scores.tsv) retain the ordered
aliases of each tree. The 29 histories shared by all three orders
each contribute once. Near ties preserve uncertainty about direction
and intervening relatives. Reassessing the order adds no dating evidence
for the two cross-site clusters.

## Which pairs merit review?

The local rule selected 11 of 189 unflagged same-site comparisons
within 10 km with at least 100,000 shared markers. The rule for two
people who share a flagged neighbour selected four pairs. Only C3671
and C830 qualified both ways. All seven pairs with consistent stretches
qualified under the local rule. The three additional pairs selected
only through a neighbour had no four-way overlap. Two of those pairs
also have minimum date gaps of 328 and 2,097 years.

The 103-person Hetian fit uses a subset of the 153 Xinjiang people.
Across the entire smaller panel the ordinary screen flagged 12 of
5,232 scorable comparisons, including the one flagged pair among the
eight Hetian burials. Its 11 review pairs were the same 11 selected
locally in Xinjiang. These overlapping panels measure sensitivity to
the reference population. They share the underlying observations.

The registered interval measure is the longest intersection of four
segment tracks within one fit. The final column adds a descriptive
check after scoring. It intersects all eight tracks at the same
genomic positions across the two fits. The longest interval can fall
on a different chromosome when the reference panel changes.

| Site and people | Xinjiang, cM | Hetian fit, cM | Longest shared across both fits, chromosome and cM |
|---|---:|---:|---|
| Hetian, C388 and C392 | 91.60 | 90.88 | 5, 90.75 |
| Wutulan, C1646 and C1647 | 63.47 | 61.44 | 15, 61.00 |
| Wutulan, C1647 and C1649 | 55.71 | 53.13 | 10, 52.37 |
| Tangbalesayi, C627 and C785 | 50.08 | 31.99 | 22, 31.99 |
| Simutasi, C1678 and C1679 | 30.99 | 44.61 | 9, 30.99 |
| Jierzankale, C1227 and C1230 | 23.36 | 29.48 | 1, 23.36 |
| Zhagunluke, C3671 and C830 | 20.46 | 18.57 | 2, 18.57 |

Both Tangbalesayi assays have provisional quality status. The 12 cM
comparison uses deterministic thinning from either end of each
chromosome. It does not establish the original 20-draw stability
criterion or eligibility for network export. These are research leads.
Publication checks and independent corroboration remain open.

### How well can we resolve the degree?

At **Wutulan**, C1647 shares intervals on chromosomes 15 and 20 with
C1646 and on chromosomes 2, 10 and 19 with C1649. The fourth-degree
lineage model ranked first for each pair on each marker map in both
panels, including all 22 single-chromosome omissions. Third degree
remained within two log units in every full fit. The three burials
share a broad 450–50 BCE bracket. Neither the bracket nor the two
pair fits establish one family tree.

At **Hetian**, C388 and C392 retain stretches on chromosomes 5 and 8
across both panels. In the smaller fit both marker maps preferred
fourth degree in 22 of 22 omissions. In Xinjiang the all-marker
score for fifth degree (27.360) barely exceeds fourth (27.303).
Fourth degree leads on transversions. All six substitution classes
have fewer mismatches than expected in the chromosome 5 interval
under both fits. Both alleles show excess sharing in six classes in
the smaller fit and five in Xinjiang. The location is more consistent
than the precise degree.

At **Zhagunluke**, third degree leads for C3671 and C830, with fourth
degree within two units in three of four full fits. The other triangle's
endpoints, C814 and C822, have only 976 retained transversions. The
unrelated model lies within two units on both maps, and no segment
survives the four-way comparison.

## What the controls show

The archive's first-degree pair C390 and C402 and second-degree pair
C1699 and C1703 passed the ordinary Xinjiang screen. Neither study
roster provided unambiguous fourth-degree controls. Three [simulated
panels](simulate.py) tested the rules with known relationships and
unrelated people at one fictional site.

| Simulated endpoints | Pairs | Ordinary flags | Additional reviews | Reviews with a common 12 cM interval |
|---|---:|---:|---:|---:|
| Three-generation line | 18 | 15 | 3 | 3 |
| Four-generation line | 18 | 0 | 18 | 18 |
| First cousins once removed | 18 | 0 | 18 | 18 |
| Five-generation line | 18 | 0 | 14 | 13 |
| Unrelated parents of one child | 18 | 0 | 18 | 0 |
| Unrelated people from separate families | 28,920 | 0 | 0 | 0 |

Of 36 fourth-degree pairs, 30 qualified locally and 32 shared a
flagged neighbour. The overlap was 26, so the neighbour rule added six
and the local rule added four. The all-marker likelihood ranked degree
four first for 25 of 36. Transversions did so for 23 of 36. The method
therefore recovered sharing more often than it identified the correct
degree. All 18 unrelated co-parent pairs shared a flagged neighbour.
The unrelated model ranked first for every one on both marker sets.

The simulations supply dense observations, a sampled intermediary or
shared grandparent and independent founder haplotypes without population
structure. They give favourable conditions for finding distant relatives.
Pairs share individuals, and chromosome omissions reuse almost all the
same observations. These counts cannot estimate real-world sensitivity
or false discovery rates. The two routes remain experimental pending
independently documented fourth-degree relationships and matched negative
controls.

## Data and reproducibility

The [input inventory](outputs/inputs.tsv) records AADR v66.p1
(doi:10.7910/DVN/FFIDCW), the [public Study 28 roster](../../28_silk_road/xinjiang/outputs/people.tsv)
from Kumar et al. (doi:10.1126/science.abk1534), study sources and the
three toolkit packages. The [protocol](DESIGN.md) specifies all exclusions
and cutoffs. A full rerun reproduced all ten scoring tables byte for byte.

* [Counts](outputs/counts.tsv) give all denominators, including simulated
  arms. [Pairs](outputs/pairs.tsv) lists ordinary flags, review candidates
  and within-family simulated controls. The two deficit scores use all
  markers and transversions respectively.
* [Reviews](outputs/reviews.tsv) lists the matched peers and longest four-way
  overlap. [Segments](outputs/segments.tsv) retains every track, including
  empty ones. [Substitutions](outputs/substitutions.tsv) reports genome-wide
  and interval-specific allele checks.
* [Chromosome omissions](outputs/omissions.tsv) uses zero for the full map
  and 1–22 for the excluded chromosome. Model zero means unrelated.
  Models 1–6 are direct lineages used as degree proxies. The comparison
  cannot distinguish all pedigrees at the same degree. The [trio references](outputs/trio_references.tsv)
  exclude the entire original flag graph.

From this directory the offline verifier needs only Python. Set
`TOOLKIT` to the root of a clean Genetic Network Discovery checkout at
`9d142de045a9fb4df8bef35cddfc1eeae3bd425b` to check its sources too.

```sh
python3 -B -S verify.py
python3 -B -S verify.py --toolkit "$TOOLKIT"
```

To rerun, supply the four public files in `AADR`, Linux, Python with
NumPy and SciPy, GCC, a C++17 compiler and zstdcat. Use a fresh output
directory. The runner validates the toolkit fingerprint, then the four
archive hashes before extracting any calls. The temporary packed panels
stay on the compute machine. The two registered panels and simulations
took 63–67 seconds per run with one numerical thread.

```sh
export PYTHONPATH="$TOOLKIT" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B test_followup.py
python3 -B run.py --archive "$AADR" --out rerun
python3 -B compare.py rerun
python3 -B -S verify.py --out rerun --toolkit "$TOOLKIT"
```

For a separate registered panel, [the selection function](distant.py)
takes the prepared Adaptive Kinship panel, the quality-filtered fit and
the regional results. Supply each person's master identifier, site,
coordinates and earliest and latest dates. Apply identity holds before
the regional fit. The returned rows retain the original trigger and
mark each nomination with its local and triangle reasons. Only the
separate review function evaluates those pairs.
