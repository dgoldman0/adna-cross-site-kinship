# Study 11. Choosing among families from shared DNA

**The strongest individual match identified a recorded family outright for
61 of 62 people and all 95 pairs of relatives.** Combining the two best
comparisons with different family members matched those results. It helped
in a narrower setting. Using transversions alone, the two comparisons
recovered two families that the single best match missed, one on Guam and
one on Saipan.

The [external validation](validation/README.md) found one extra transversion
recovery in 148 searches across six panels. The gain came from a well-covered
British pair. Both rules made the same all-marker choices. Keep the strongest
individual match as the ranking rule and retain genome-wide leads. The one
unresolved person in the Pacific scan had no qualifying stretch with anyone
in any candidate family. Both earlier genome-wide screens had flagged his
recorded relationship.

[Registered design](DESIGN.md) · [Family choices](outputs/results.tsv) ·
[Recovery by method](outputs/summary.tsv) · [Background comparisons](outputs/background.tsv) ·
[Input records](outputs/inputs.tsv)

## What the search knew

[Study 10](../10_dated_networks/README.md) asked whether sharing remained
unusual after removing the strongest comparison to a known family. Here we
withheld each person in turn, removed all their relationships and rebuilt the
families from the remaining records. We repeated the search for each pair of
known relatives, withholding all their outside relationships together.

Each method could nominate one of six to ten families on the same island.
A family qualified for review if at least two people remained connected
through recorded relationships. A correct choice contained a recorded
relative of at least one query member. Removing people sometimes split
their original family into several qualifying groups. Any such group counted.

The [Pacific measurements](../02_pacific/network/README.md) cover all 7,140
pairs among 120 people. We used all 110 recorded relationships, including
one with no measured stretch. The [query census](outputs/queries.tsv)
accounts for searches without a family to recover.

| Query | Total | No recorded outside relative | Only isolated relatives remained | Could choose a recorded family | Original groups represented in eligible searches |
|---|---:|---:|---:|---:|---:|
| One person | 120 | 44 | 14 | 62 | 8 |
| Two known relatives | 110 | 6 | 9 | 95 | 5 |

The Allen Ancient DNA Resource and Liu et al. Table S33 informed the earlier
relationship review.
The original DNA comparison used family information to choose reference
samples. Hiding the links therefore tests the ranking retrospectively.
A connected group can span many relationships and both sides of a pedigree.

## Which family came first?

For each comparison we added the lengths of called stretches of at least
eight centimorgans (cM), retaining measured zeros. We calculated each score
anew for every candidate family. The table counts uniquely correct first
choices on all markers.

| Family score | One person, out of 62 | Two relatives, out of 95 |
|---|---:|---:|
| Largest individual total | 61 | 95 |
| Mean after removing that total | 52 | 92 |
| Mean of all totals | 58 | 91 |
| Mean of the two best comparisons with distinct family members | 61 | 95 |
| Mean after removing both people in the strongest comparison | Inapplicable | 87 |

For two relatives, the two best comparisons also had to use different query
members. The [scores](outputs/scores.tsv) identify the people in both
comparisons. All 156 outright wins by the maximum came from **53 distinct
recorded pairs**. The searches reuse people, often in the same large family.

The unresolved Guam man, I25188, had one recorded relative, I25191. His
comparisons to all eight families tied at zero. Sharing one slot equally
among tied leaders gives the maximum 61.125 expected correct choices among
62 people. The mean after removal scored 52.25, with eight losses and two
ties. Choosing uniformly among families would yield about 9.0 correct
choices for individuals and 14.9 for pairs. When each original group gets
equal weight, the maximum and the mean after removal scored 94.5% and
69.1% for individuals, and 100% and 99.0% for pairs.

### What the earlier screens missed

In seven single-person and nine two-person searches, **no comparison with
any correct family** had advanced through either the pooled or later-period
adaptive screen. The exhaustive maximum and the best two comparisons each
selected a correct family in all 16 searches. The 16 individual maxima
represented ten distinct recorded relationships. Removing the
strongest comparison still left six of seven people and seven of nine pairs
with a correct first choice. The exhaustive search supplied the improvement
over the earlier screens. Combining comparisons added no all-marker recovery.

### Where a second comparison helped

We repeated the search separately for transitions and transversions, two
disjoint classes of DNA changes. With transitions the maximum again scored
61 and 95 outright successes. With transversions, the maximum and the best two comparisons
each recovered 59 of 62 individuals. For pairs, the maximum recovered 91 of
95 and the best two recovered 93. The latter gained two and lost none. The
mean after removal gained the same two but lost three others.

Each gain involved two relatives from an original five-person group. The
largest individual total favored a different family. Requiring two
comparisons involving four distinct people reversed both choices.

| Query, by archive identifier | Largest total for target vs best rival | Two totals contributing to target | Their mean vs best rival's mean |
|---|---:|---:|---:|
| Guam, I24240 and I24530 | 78 vs 85 cM | 49 and 71 cM | 60 vs 52.5 cM |
| Saipan, I24507 and I24607 | 38.5 vs 60.5 cM | 25.5 and 38.5 cM | 32 vs 30.25 cM |

The two-comparison rule chose the same recorded family across all three
scans in both examples. Each had already triggered an earlier screen. Both
were also recoverable by the maximum on all markers. Across all pairs, the
two-comparison rule chose the same target in all scans 90 times, compared
with 89 for the maximum. The scans reuse the same specimens. These two
examples justify testing the rule when information is sparse.

## How often did local sharing compete?

After deleting the strongest comparison, an unlisted family beat the best
target for eight of 62 people and three of 95 pairs on all markers. With
the maximum, no unlisted family won outright. An unlisted family can still
contain relatives.

We also substituted other people or recorded pairs from the same island,
matching each person's marker count within a factor of 1.25 and mean burial
year within 200 years. Each substitute searched all available families
after excluding its own recorded and conservative reference groups. We
counted how often its **best** score equaled or exceeded the original
target score. The table uses the mean after removing the largest comparison.

| Island and query | Queries with substitutes | Queries with at least one such rival score | Mean fraction of substitutes reaching the target |
|---|---:|---:|---:|
| Guam, one person | 46 of 47 | 11 | 8.61% |
| Saipan, one person | 15 of 15 | 6 | 7.23% |
| Guam, two relatives | 84 of 84 | 2 | 0.63% |
| Saipan, two relatives | 11 of 11 | 0 | 0% |

Each tested query contributes equally to the last column. For the maximum
and best two comparisons, no substitute reached the target score. Only
14 Saipan single-person searches had at least 19 substitutes, enough to
resolve an upper 5% rank. Every two-person search had at most five.
Substituting a pair can remove a competing family from the search.
The [matched searches](outputs/substitutes.tsv) measure competition from
the available background. Unrecorded kin, coverage and the number and
sizes of families prevent estimating a false-positive rate.

### The original three breaks on Guam

For direct comparison with Study 10 we also used its 109 measured links
and offered the smaller side of each break a choice of families. The
maximum and best two comparisons recovered all eleven one-person breaks
and all three larger breaks. Removing the maximum left six of eleven and
two of three. For the group of three seeking the group of 27, the remaining
mean reached 69.7 cM against 84.1 cM for a rival. All three breaks come
from the same 30 people. Ranking the alternatives answers which group comes
first while the shortage of comparable families still limits calibration.

## Can the European panels supply an independent test?

The [released European benchmark](../06_kinship_benchmark/recovery/README.md)
measured whether a 12 cM interval recurred under repeated marker selections.
Its [prediction records](../06_kinship_benchmark/recovery/predict.py) lack
the complete 8 cM length totals needed here. An unavailable score cannot
stand in for a measured zero.

| Pooled benchmark | People | Possible pairs | Adaptive scores available | Archive controls with scores |
|---|---:|---:|---:|---:|
| Falbygden, Sweden | 94 | 4,371 | 4,028 | 100 of 101 |
| Vienna Basin, Austria | 570 | 162,165 | 155,286 | 3,223 of 3,454 |

The [inventory](outputs/europe.tsv) reports combined and archive controls
separately. The Swedish source review found 422 of 580 publication-only
degrees outside the ranges implied by its midpoint rule. The Austrian
benchmark retained one identity warning outside its eligible comparisons.
Any replication needs to preserve the exclusions and resolve or withhold
that warning.

For [Mödling in Austria](../08_joint_pedigrees/moedling/README.md) we
restored the documented grandmother–granddaughter relationship withheld
in the earlier study. The [graph inventory](outputs/moedling.tsv) found
eight multi-person groups among 375 people. Only two supplied eligible
queries. One 298-person component accounted for 298 of 307 eligible people
and 1,637 of 1,651 eligible pairs. The earlier study measured 35 of the
70,125 possible comparisons with its segment scanner. No eligible search
had complete measurements.

The [subsequent validation](validation/README.md) measured six other
panels with the same scanner. It included 19 groups supplying pairs of
relatives and a separate check of 39 lower-coverage searches.

## Reproduction

The [protocol](DESIGN.md) was committed as `bd753be` before ranking.
From this folder with Python 3.11 or later, run the offline verification
or write a fresh replay to an unused directory.

```sh
python3 -B verify.py
python3 -B run.py --out work/replay
```

The replay used 2.7 seconds and about 59 MiB of peak memory on the laptop.
The verifier reproduced all ten tables, rebuilt the [candidate families](outputs/families.tsv)
by merging sets and exhaustively enumerated eligible pairs of comparisons
to check the optimized ranking. It checked 4,023 family scores and 3,903
substitute searches across three scans. The source manifest includes
inherited checksums for the public archive and supplements. The replay
reads the saved tables. It requires no genotype files or external services.

In the tables, `one` and `two` denote the main queries. The `split` rows
repeat the earlier breaks separately. A family's first identifier in sorted
order labels its membership within a search. The scan codes `all`, `ts`
and `tv` denote all markers, transitions and transversions. Rankings use
exact fractions before rounding for display. `credit` divides one review
slot among tied leaders. `same_target` requires the same unique correct
choice in all scans. `stable_gain` additionally requires the maximum to
miss every target in every scan.
