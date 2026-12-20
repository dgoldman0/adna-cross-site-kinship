# Choosing among families in six populations outside the Pacific

**Keep the strongest individual match as the ranking rule.** On all markers,
both rules chose the recorded family outright in 145 of 148 searches. In
the other three searches every candidate family tied at zero. On
transversions alone, combining two comparisons improved one choice in
one British family. The advantage disappeared when we omitted that panel.

[Registered design](DESIGN.md) · [Results](outputs/summary.tsv) ·
[Individual searches](outputs/rankings.tsv) · [Family groups](outputs/groups.tsv) ·
[Source records](outputs/inputs.tsv)

## What replicated?

The [Pacific test](../README.md) found that using two comparisons instead
of one improved transversion recovery from 91 to 93 of 95 searches. We
froze both rules and repeated the comparison in six other public panels.
We hid the outside relationships of each pair of known relatives. Each
rule had one chance to nominate a family of two or more other people from
the same panel. A correct family contained at least one of their recorded
relatives. A search needed at least one correct family and one rival.

One rule took the greatest total length of shared segments of at least
eight centimorgans (cM) between any query member and any family member.
The other took the highest mean of two such totals involving four distinct
people. The table counts uniquely correct first choices.

| Marker set | Strongest comparison | Best two comparisons | Every family tied at zero |
|---|---:|---:|---:|
| All markers | 145/148 | 145/148 | 3 |
| Transitions only | 144/148 | 144/148 | 3 |
| Transversions only | 71/148 | 72/148 | 70 |

The 148 pair searches came from 19 connected family groups. We divided
one slot equally among tied leaders and averaged the credit within each
original group. Giving all 19 groups equal weight, the transversion result
rose from **60.93% to 61.37%**, a gain of 0.44 percentage points. The
all-marker result was 95.07% under both rules. The first and second rules
chose the same correct family across all three scans in 70 and 71 searches
respectively.

| Source panel | Groups | Pair searches | Correct with all markers, either rule | Correct with transversions, strongest | Correct with transversions, best two |
|---|---:|---:|---:|---:|---:|
| Cassidy, Britain | 3 | 24 | 24 | 17 | 18 |
| Furtwängler, Switzerland | 3 | 46 | 46 | 0 | 0 |
| Gretzinger, Britain | 2 | 10 | 10 | 10 | 10 |
| Liu, China | 3 | 23 | 21 | 20 | 20 |
| Narasimhan, Russia | 2 | 8 | 8 | 8 | 8 |
| Villalba-Mouco, Spain | 6 | 37 | 36 | 16 | 16 |

All 820 Swiss comparisons had observed transversion markers, but none
produced an eight-centimorgan stretch on that subset. Both rankings
therefore tied every family in all 46 Swiss searches. An absence of
callable stretches can leave the choice unresolved even when the
all-marker scan identifies the recorded family.

## The one changed choice

At Winterbourne Kingston in Dorset, the archive records two people,
WBK17 and WBK40, as second-degree relatives. On transversions the strongest
comparison favored a rival family by 41.5 to 28.5 cM. That rival had no
second qualifying match involving two different people. Its two-comparison
mean was 20.75 cM. Two members of the recorded family shared 22.5 and
28.5 cM with different query members, giving a mean of 25.5 cM. On all
markers the strongest comparison already favored the recorded family by
2,554 to 133.5 cM. The [candidate scores](outputs/scores.tsv) identify
each contributing pair.

This gain persisted when we required a family member at the same locality
and within 200 mean burial years of a query member. Across 134 eligible
local searches, both rules recovered all 134 with the full scan. On
transversions they recovered 69 and 70. [Omitting the Cassidy panel](outputs/omit.tsv)
left both rules with 54 of 124 outright transversion successes. None of
the other five panels showed a gain.

Both Dorset query members had over 690,000 reported archive markers.
Among the 39 searches with at least one member below 300,000 markers, both
rules recovered 36 families with all markers and 11 with transversions.
All 28 remaining transversion searches tied at zero. The evidence gives
no advantage to the second rule in this lower-coverage subset.

In the secondary test of one person seeking a family, both rules recovered
134 of 142 on all markers and 63 on transversions. On transitions the
second rule lost one previously correct choice in Switzerland, reducing
recovery from 131 to 130.

## Evidence and limits

The [inventory](outputs/inventory.tsv) covers 202 people in recorded
groups and 284 separate reference samples. We selected the panels using
archive metadata before scoring. Of 220 [recorded pairs](outputs/controls.tsv),
28 had no recorded outside relative and 44 had only isolated relatives
after withholding. The [query census](outputs/queries.tsv) includes these
cases. All 3,636 comparisons passed the [chromosome identity checks](outputs/identity.tsv).

The [Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW)
supplied the labels and genotypes. The [sample table](outputs/people.tsv)
records each publication, specimen, locality, warning and unavailable
field. The unlinked reference samples came from the same publication and
country, with 30 to 56 per panel. They can differ in date, coverage and
ancestry from the families. Sex is unknown in the Chinese archive records.
The samples, rival families and reference data recur across searches.
These tests measure recovery of existing records. They cannot establish
a new pedigree or the frequency of false leads.

## Reproduction

The design was committed as `59d6079` and measurement code as `34a1b46`
before the scan. From this folder run the offline check with Python 3.11
or later. It verifies source and table digests, repeats the analysis from
the [saved measurements](outputs/measurements.tsv), reconstructs the groups,
and tests both rankings by enumerating every allowed pair of comparisons.

```sh
python3 -B verify.py
python3 -B evaluate.py --measurements outputs --out work/replay
```

For a fresh measurement, use an unused output directory on the compute
host. Supply the four public files in the manifest through `ARCHIVE`. The
original run used NumPy 2.5.5, a C++17 compiler, zstdcat and four workers.
It took 29.8 seconds including digest checks, extraction and scanning.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  nice -n 15 python3 -B measure.py --archive "$ARCHIVE" --out work/fresh
python3 -B evaluate.py --measurements work/fresh --out work/recalculated
```

The evaluation checks the five frozen input digests before ranking.
The measurement table gives lengths in cM and mismatch counts divided
by observed counts in chromosome order. The codes `ts` and `tv` denote
transitions and transversions. The `local` and `sparse` rows in the summary
are separate checks of the main comparison.
