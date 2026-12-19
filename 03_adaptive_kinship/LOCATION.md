# How much evidence survives when the segments have to coincide?

Requiring both marker panels to support the same lengths removed four of six cross-period positives in the [regional experiment](REGIONAL.md). **Both survivors involve the earlier man from Burumbe.** The [Epi pair](EPI.md) had 67.01 centimorgans of coincident support. The other comparison, I4096 with I4419 from Banana Bay on Efate, had 55.94. Neither cleared the initial screen.

## How the rule works

We [registered two checks](DESIGN.md#requiring-support-in-the-same-location) after examining Epi. We replayed 7,993 panel comparisons under each of the four existing settings. Every original score, disposition, length and overlap in the archived comparison tables reproduced. The larger marker set includes transversions, so agreement between the two sets is partially dependent.

For each pair already meeting the segment criteria, we intersected stretches on each chromosome at the saved precision of 0.01 centimorgan (cM). We took the union and kept continuous intersections of at least 12 cM, the existing minimum segment length. The simpler check accepts any one such intersection. The primary check substitutes the sum and maximum of the qualifying lengths for the separate totals and maxima in the three existing routes to segment support. The routes then require one of the following combinations.

| Total coincident span | Longest coincident span | Minimum log likelihood ratio on all markers | Minimum on transversions |
|---|---|---:|---:|
| 80 cM or more | No further minimum | 10 | 3.5 |
| 50 cM or more | 20 cM or more | 8 | 3.5 |
| 50 cM or more | No further minimum | 5.5 | 8 |

The likelihoods and allele checks still use the original evidence, including evidence elsewhere in the genome. A failed location check removes the segment designation. The pair keeps any genome-wide flag. No extra pairs enter the screen. The initial score, eligibility, identity review, thinning, model and segment boundaries stay fixed.

## What the checks retain

The table uses the combination that produced the six cross-period positives. It estimates ordinary sharing regionally and sets the chromosome percentile multiplier to one. All scorable pairs in the listed groups went directly through the segment test for diagnosis. The last column shows how many still have segment support **after requiring the initial screen as well**. The pooled and separate fits reuse people and many groups overlap.

| Group | Tested | Previous | One intersection | Joint lengths | Joint lengths after screening |
|---|---:|---:|---:|---:|---:|
| Pooled Pacific relatives | 128 of 129 | 125 | 123 | 115 | 89 |
| More distant archive category, 2.5d | 76 | 76 | 74 | 66 | 40 |
| Previously missed relatives, pooled | 35 | 35 | 33 | 26 | 1 |
| Early Pacific relatives | 14 of 15 | 12 | 12 | 12 | 12 |
| Later Pacific relatives | 114 | 113 | 112 | 103 | 67 |
| Earlier cross-period flags across sites | 51 | 6 | 4 | 2 | 0 |
| Earlier cross-period flags within sites | 75 | 0 | 0 | 0 | 0 |
| Six original Pacific candidates, pooled | 6 | 5 | 3 | 1 | 0 |
| Guam–Saipan, pooled | 3,375 | 7 | 7 | 4 | 0 |
| Guam–Saipan, later fit | 3,375 | 9 | 9 | 5 | 0 |
| Fiji classified as unrelated, pooled | 9 | 9 | 6 | 2 | 0 |
| Same Fiji pairs, later fit | 9 | 1 | 0 | 0 | 0 |
| Viking Age relatives | 68 | 51 | 51 | 51 | 49 |
| Viking pilot cross-site segment pairs | 5 | 5 | 5 | 5 | 2 |
| Viking background | 594 of 600 | 0 | 0 | 0 | 0 |
| Erfurt relatives | 4 | 4 | 4 | 4 | 4 |
| Norwich siblings | 3 | 0 | 0 | 0 | 0 |

All ten losses among known pooled Pacific relatives occurred in the more distant archive category. Nine had already missed the initial screen. The remaining pair, I24507 and I24508, retained 13.47 cM of overlap and kept its genome-wide flag. Of 93 flagged known pairs, 89 retained segment evidence, down from 90. The five Viking cross-site comparisons retained segment support when tested directly, including the [independently supported pair](REGIONAL.md) VK20 and wes056 with 90.09 cM. Three of the five still failed the initial screen.

The [complete results](outputs/location/summary.tsv) also show the cost of applying this check to the released adaptive model with its original percentile multiplier. Direct pooled Guam–Saipan positives fell from 907 to 173. Among known relatives already flagged, the segment count fell from 90 to 89 in the pooled Pacific panel, 47 to 46 in the Viking Age panel and five to four in the medieval panel. All retained their genome-wide flags. The location rule alone leaves substantial population sharing in that model.

## What remains unresolved on Epi?

The [chromosome tests](outputs/location/epi.tsv) now fail when chromosome 9 or 13 is removed. The other chromosome supplies only 47.65 or 19.36 cM respectively. Removing both leaves zero shared length. Those two chromosomes alone still fail the original likelihood requirements, so other chromosomes contribute to the positive result on the whole genome.

Using disjoint marker sets leaves 51.03 cM and passes. Reversing the direction of marker selection leaves 72.52 cM and passes on chromosomes 4 and 11, entirely outside the original intersections. The location check addresses agreement between panels at a fixed selection of markers. It does not establish that the same stretch recurs across selections. Keep it as a diagnostic while assessing that sensitivity. The current evidence offers no basis for using it alone to recover relatives missed by the initial screen.

## Reproduction

Use the [regional caches](REGIONAL.md#reproduction-and-records) and the [saved Epi analysis](EPI.md). The replay took 104 seconds with eight workers. The optional `location_disposition` function in [location.py](location.py) accepts the original segment model output, tract list and disposition. The existing screen retains its defaults. The [positive records](outputs/location/positives.tsv) include the intersection coordinates before the 12 cM minimum. In the summary, `direct` is unavailable for groups with incomplete diagnostic testing. The `screen` columns include every trigger.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
map=../02_pacific/work/v66.p1_2M_compatibility.aadr.patch.PUB.snp
nice -n 15 python3 -B location.py --snp "$map" --workers 8
python3 -B -m unittest -q
python3 -B verify.py
```
