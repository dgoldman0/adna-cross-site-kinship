# Study 10. Dates and missing family connections

**Allowing a second intermediary recovered 14 more hidden comparisons. Dates
helped rule out a simple search rule.** Requiring every step to move to an
equal or earlier mean burial date would have lost 37 of the 154 recoveries
at this depth. Allowing the dates to vary within their ranges preserved all
154. Using those ranges to break ranking ties brought no improvement in the
first 25 suggestions.

The most informative group comparison involved a man on Guam. After removing
his strongest match, his mean sharing with the other 28 members of the group
still exceeded the corresponding mean for each of 20 matched people. Both
earlier genome-wide screens had missed his recorded relationship. The tests
involving several people on *both* sides had too few comparable families to
establish how unusual their remaining sharing was.

[Registered design](DESIGN.md) · [Results by panel](outputs/summary.tsv) ·
[Masked comparisons](outputs/hidden.tsv) · [Group results](outputs/groups.tsv) ·
[Sources](outputs/inputs.tsv)

## Searching through relatives

We hid each of 180 measured links in turn in the integrated network of
507 historical people. A recovery means the search suggested a comparison
between the two endpoints. The graph includes recorded Pacific relatives with
measured intervals, screened medieval intervals and two control pairs outside
those groups. These links have different evidence for kinship.

| Maximum intermediaries | Open pairs on the intact graph | Hidden comparisons recovered out of 180 | With earlier or equal means required | With at least 4 cM matching the hidden comparison |
|---|---:|---:|---:|---:|
| 1 | 251 | 140 | 107 | 87 |
| 2 | 417 | 154 | 117 | 87 |
| 3 | 530 | 156 | 118 | 87 |
| Unlimited | 645 | 156 | 118 | 87 |

The [candidate table](outputs/candidates.tsv) covers the unlimited search.
Its first 417 pairs are the default two-intermediary result. They have
[789 shortest routes](outputs/paths.tsv). Of these pairs, 136 have two
routes with no intermediary in common. That includes 42 of the 166 additional
pairs beyond the first depth. The search records route diversity separately.
Members of the same family can contribute to several routes.

All 14 additional recoveries at two intermediaries came from the same
25-person Erfurt–Tàrrega group. Six had disjoint alternatives, compared
with 31 of the 67 other newly reachable pairs within this group. The third
intermediary added two recorded Guam pairs involving the same person. None of
the 16 additional recoveries had a shortest route sharing four centimorgans
(cM) of the hidden interval throughout. The 24 remaining hidden links each
split a group in two. No path length can recover those comparisons from the
remaining links alone.

### The mother and son from Erfurt

The archive records I14850 as the mother of I14853. With their own evidence
hidden, the shortest route went through ROQ7 from Tàrrega and I13863 from
Erfurt. Their mean burial years along the route were 1346, 1348, 1325 and
1344 CE. The measured intervals were on chromosomes 4, 14 and 11. Searching
only backwards through the means missed the comparison from either end.
A mother and son can die in either order. The other two people need not be
intervening generations.

This example also shows the difference between finding a pair and reviewing
it early. The dated ranking placed the mother and son 330th of 414 in their
masked search. For the previously investigated Erfurt–Tàrrega pair I14852 and
ROQ7 the position was 368th of 415. Both pairs required two intermediaries.
The ranking puts every one-intermediary suggestion first.

### What the dates contributed

The [calendar records](outputs/dates.tsv) retain the reviewed bounds from
[Study 9](../09_network_bridges/README.md) and the Pacific burial ranges.
Two contradictory dates remain on hold. For the 505 other people, the
[calculation](outputs/calendar.tsv) gives equal weight to each integer year
in the burial interval and each age from 0 to 100 years at death. We subtract
age from burial year. Specific ages could narrow these distributions.
A common contextual date may induce correlations absent from this model.

We allowed up to 180 years between births on each untyped arm, including peers.
The joint mass is the fraction of the calendar distribution that permits all
those constraints simultaneously. Every route retained some compatible years.
The forward and reverse columns separately test one directed generation of
12–60 years per arm. A shared intermediate person must have the same birth
year on both arms. The scores depend on the assumed date distributions and
make no inference about which relative transmitted a chromosome.

The primary comparison ranked by depth, weakest evidence grade and continuous
overlap. The dated ranking broke remaining ties by joint compatibility. In each
of 180 masked searches we allowed 25 review slots, dividing credit evenly among
ties at the boundary. Across these searches the original order recovered
61⅔ comparisons in expectation and the dated order recovered 61. Only one
boundary decision changed. A Guam comparison tied at positions 24–26 moved to
26th. All credited comparisons came from the Pacific panel. The pooled ranking
favors the extensive interval evidence available there. The study provides no
estimate of the benefit of fine-grained dates in a better dated cohort.

## Looking across a break in the graph

The [Pacific archive](../02_pacific/network/README.md) supplied the complete
7,140 comparisons among 120 people on Guam and Saipan. The [110 recorded
relationships](../02_pacific/network/outputs/relationships.tsv) include 109
with measured links. Removing one link at a time produced 21 splits. Seven
separated two individuals, eleven separated one person from a group and
three left several people on each side. The other three breaks in the merged
graph involved the Hvar and Qornet ed-Deir control pairs and one medieval link.

In each split we compared the total length of called segments of at least
8 cM for every pair across the break. We retained zeros. The recorded pair
had the largest total in all 21 splits on all markers, in all 21 using
transitions and in 18 using transversions. The original graph itself selected
recorded pairs with measured intervals. These comparisons describe recovery
within a known split, a much easier problem than choosing among all families.

### One person against a group

The [record for I24613 and I24255](../02_pacific/network/outputs/relationships.tsv)
places them in the second- or third-degree range at Naton Beach on Guam.
Neither the pooled nor the later adaptive screen advanced any of the 29
comparisons across this split. In the separate archive scan, their 647.5 cM
was the largest total. After dropping that comparison, I24613 still averaged
102.6 cM across the other 28 people. We repeated the same selection and
deletion for every substitute.

| Marker set | Largest total for I24613 | Mean after dropping the strongest pair | Rank of the mean including 20 substitutes |
|---|---:|---:|---:|
| All | 647.5 cM | 102.6 cM | 1 of 21 |
| Transitions | 627.5 cM | 99.9 cM | 1 of 21 |
| Transversions | 135.0 cM | 11.1 cM | 1 of 21 |

Of eleven one-person splits, six had at least 19 [matched substitutes](outputs/peers.tsv).
Three, including this one, reached the upper 5% after deleting the strongest
pair on each of the three scans. The other two involved I24568 and I24607.
Each marker set uses the same people. The results show that other comparisons
can retain a signal. The maximum alone already identified the recorded pair
within each group. Additional discovery power remains unproved.

### Two groups

All three examples split the same group of 30 people on Guam. For the first
two, neither earlier genome-wide screen selected any comparison across the
split. Only the third had a qualifying individual pair. The table uses the
all-marker scan and counts the target in each rank.

| People per side | Cross pairs | Strongest pair | Remaining mean | Mean without either strongest endpoint | Matched groups | Rank of remaining mean |
|---|---:|---:|---:|---:|---:|---:|
| 20 and 10 | 200 | 396.0 cM | 76.5 cM | 70.9 cM | 0 | Unknown |
| 27 and 3 | 81 | 336.5 cM | 69.7 cM | 66.9 cM | 2 | 2 of 3 |
| 28 and 2 | 56 | 1,373.5 cM | 50.7 cM | 32.8 cM | 3 | 1 of 4 |

Using transversions changed the strongest pair in both examples missed by the
earlier screens. For the last split, removing both people in the strongest
pair moved the all-marker mean from first to third of four. Even the best
attainable rank here is 1 of 4. These observations leave the collective
discovery hypothesis open.

We held the larger side fixed and matched the other side by island, coverage
and mean date, excluding the conservative reference families on both sides.
The [membership table](outputs/members.tsv) gives the actual sides. The group
calendar check connects breadth-first trees rooted at the strongest endpoints.
Its joint mass depends on the chosen tree, the number of people and the date
ranges. A different genealogy can have a different likelihood. Family-informed
reference selection, shared population history and repeated people further
limit interpretation. No new relationship entered the network.

## Use and verification

Run from this folder with Python 3.11 or later. The offline verification checks
the tracked inputs, shortest distances, disjoint routes, hidden comparisons,
calendar bounds, recorded group splits, strongest pairs, residual means and
rank calculations. It needs no external checkout.

```sh
python3 -B verify.py
```

For the full replay set `BUILDER` to Genetic Network Discovery at `d34c1b7`
and `COLLECTION` to the portable release listed in the [input manifest](outputs/inputs.tsv).
The code digest covers sorted Python paths relative to the package, each
followed by a zero byte and the binary SHA-256 digest of the file. Upstream
archive checksums come from the Pacific input record. This replay reads the
saved measurements and never opens the raw matrix. The original and reversed
runs each took about four seconds locally and produced identical tables.
The [design](DESIGN.md) was committed as `416e9e6` before the new calculations.

```sh
export PYTHONPATH="$BUILDER"
python3 -B verify.py --builder "$BUILDER" --collection "$COLLECTION"
python3 -B run.py --builder "$BUILDER" --collection "$COLLECTION" --out work/replay
python3 -B test_interfaces.py
```

The interface tests also need NumPy and a C++17 compiler for a synthetic trio.
Use a fresh directory for each command below. The first search uses the merged
release. The group example prepares separate measurements bound to the
Pacific release and hides the recorded link in the graph only.

```sh
python3 -B -m genetic_network.pedigrees "$COLLECTION/merged.jsonl" --chains \
  --dates outputs/dates.tsv --max-intermediaries 2 --out work/chains
python3 -B prepare_groups.py --out work/inputs
python3 -B -m genetic_network.pedigrees ../02_pacific/network/outputs/panel.jsonl \
  --groups I24255.AG I24613.AG --hide I24255.AG I24613.AG \
  --measurements work/inputs/measurements.tsv --covariates work/inputs/covariates.tsv \
  --out work/guam
```

For a completed genetic screen or joint fit, use the [separate date
review](../03_adaptive_kinship/METHOD.md#review-dates-after-scoring).
