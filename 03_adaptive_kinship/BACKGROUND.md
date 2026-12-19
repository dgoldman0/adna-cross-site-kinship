# How unusual is a shared segment in this population?

**Genetic background changed the estimated frequency of sharing. It rarely changed which stable pairs ranked in the top 5% when both methods could resolve that rank.** The practical limit was finding enough comparable families. In the pooled Pacific fit, 108 pairs of known relatives had stable segments. Only 38 of those pairs had at least 19 matched comparisons. The Viking Age fit supplied 64 for every stable pair. The [automatic procedure](METHOD.md#learning-the-background-of-segment-sharing) reports the evidence and the amount of support separately. The earlier screens keep their original calls.

## What did the program learn?

For each pair, the program found other pairs with similar amounts of DNA available and similar mixtures of the genetic groups learned from the panel. It excluded both people and their inferred families. Within each comparison group, each other family contributed at most one person. A second calculation matched on marker counts alone, keeping the family exclusions. We [specified the rules](DESIGN.md#learning-how-unusual-segment-sharing-is) before these runs, after studying the earlier results on these same people.

The comparison below uses the **same 157 stable pairs in the pooled Pacific fit** with at least six reference pairs under each method. Each row first averages within the comparison group, including zeros, then gives each of the 157 focal pairs equal weight. A stretch requires at least 12 centimorgans (cM) in the same place on the full marker panel and its transversion subset. The [stability test](STABILITY.md) requires the same complete 12 cM interval to recur in at least 11 of 20 marker selections after passing the joint length and allele checks.

| Measurement in the reference pairs | Genetic background and coverage | Coverage alone |
|---|---:|---:|
| At least one coincident stretch | 19.81% | 7.06% |
| Mean total length | 12.98 cM | 2.38 cM |
| Mean longest stretch | 7.27 cM | 1.91 cM |
| Passed the joint test | 4.46% | 0.59% |
| Stable stretch | 2.67% | 0.28% |
| Mean length retained over 20 selections | 4.62 cM | 0.29 cM |
| Between-person mismatch on all markers | 23.45% | 26.58% |
| Between-person mismatch on transversions | 24.55% | 27.75% |

These are [conditional averages](outputs/background/contrast.tsv) around pairs selected for stable sharing. They describe this comparison procedure. A reference pair can recur in different comparisons, and some unrecognized relatives may remain. The later Pacific fit gave a similar contrast in stable sharing, 3.67% against 0.40% around 119 pairs. The Viking Age fit learned one group in each rotation, so both methods used the same comparisons there.

## Can the rank distinguish the strongest pairs?

For each of 20 marker selections we measured how much of the original stretches recurred. The score is the mean of these lengths. Only continuous overlaps of at least 12 cM contribute. A failed selection contributes zero. For a pair with 19 comparisons, exceeding all 19 gives a rank of 1/20. One tie or exceedance changes it to 2/20. With only 18 comparisons, the best attainable rank is 1/19, already above 5%. The program reports **insufficient** support below six comparisons, **limited** support from six through 18 and **resolved** support from 19 upward. Resolved means the sample can express a rank of 5%. The rank has no calibrated error probability.

![Known relatives with stable segments. The pooled Pacific fit supplied at least 19 comparison pairs for 38 of 108, the later fit for 15 of 95, and the Viking Age fit for all 49. Neither the early nor medieval fit reached 19.](figures/background.svg)

Two effects limited discrimination.

* **Few comparable families.** The median stable pair of known Pacific relatives had 17 comparisons in the pooled fit, 12 in the later fit and five in the early fit. In the pooled fit all 108 stable known pairs had enough comparisons under coverage alone. Requiring the genetic match left 38. The medieval panel had 29 distinct inferred families in total. Even before matching, 19 disjoint reference pairs require 38 other families.
* **Few similarly strong segments in the reference pairs.** Among all 214 stable pooled pairs in the wider search, 49 had enough comparisons under both methods. In 41 of these 49 groups no matched reference pair had stable sharing. All 49 focal pairs ranked in the top 5% under coverage alone and 48 did so under genetic matching. The one exception was a known relative pair. It retained 42.28 cM on average. One of its 19 comparisons retained 45.31 cM, giving the focal pair a rank of 2/20. In the later fit all 19 comparable stable pairs passed both rankings. In the Viking Age fit all 67 did. The matched rank therefore supplied little additional discrimination in the cases where we could compare decisions.

## What did the wider search recover?

The [combined regional screen](REGIONAL.md) supplied the baseline. We also tested for segments at lower genome-wide scores, without the 5% mismatch deficit requirement. This part of the experiment changes who reaches the segment test. The final column below counts known pairs the combined screen missed that entered automatically, retained stable sharing and ranked at or below 0.05. It is a subset of the preceding column. Early and later Pacific samples also appear in the pooled fit.

| Known pairs | Scorable | Flagged by combined screen | Missed | Stable among missed in wider search | Also exceptional among matched pairs |
|---|---:|---:|---:|---:|---:|
| Pacific, pooled | 128 | 93 | 35 | 20 | 4 |
| Pacific, early | 14 | 14 | 0 | 0 | 0 |
| Pacific, later | 114 | 68 | 46 | 28 | 3 |
| Medieval | 7 | 4 | 3 | 0 | 0 |
| Viking Age | 68 | 66 | 2 | 2 | 2 |

Of the 20 stable pooled misses, four had enough comparisons and all four passed. The remaining 16 had fewer than 19 comparisons. The separation came from **reference sample size**. Counting both the original flags and the extra experimental results would give 97 of 128 pooled known pairs. The wider search also added nine local pairs outside that known set, whose status is undetermined. Using the matched rule alone would retain only 37 of 128 known pairs. The procedure can estimate these backgrounds without a manual choice of population. The results support retaining the existing screen and reporting the new rank alongside it.

The [group totals](outputs/background/summary.tsv) distinguish comparisons forced through the test for diagnosis from those selected by the wider search.

* None of the pooled cross-site pairs spanning the two periods produced an automatic result. Of 16,109 scorable comparisons, 162 entered the wider search and none were stable. The earlier 51 cross-site flags were all examined directly. The two that passed the joint test had zero and six votes. Neither the pooled nor the later fit found stable sharing among the 3,375 Guam–Saipan comparisons.
* Two of nine pooled Fiji pairs previously classified as unrelated retained stable stretches with 18 and 20 votes. Both missed the wider search and had just four matched comparisons apiece. This leaves the original ambiguity unresolved. The initial scores already excluded them, so the automatic results cannot establish whether the rank could separate them from relatives.
* The wider search recovered two earlier Viking cross-site positives, VK342 with VK517 and VK342 with VK527, bringing the total to four of five. The [independently supported comparison](STABILITY.md) of VK20 with wes056 exceeded all 64 reference lengths. Its mean retained length was 24.70 cM, but only seven selections supported the same interval. A stability requirement can still lose genuine sharing. None of the 594 scorable Viking background controls produced an automatic result.

For the benchmark we withheld the exact known relationships and prior Viking positives from the comparison pool. We also repeated the calculation with inferred family exclusions alone. That removed the need for external relationship labels. The pooled count of stable, exceptional pairs changed from 48 to 44, including a change from 37 to 35 among known pairs. Both calculations recovered the same four missed known pairs. The unlabelled run added seven other local pairs of undetermined status. The other four panels had unchanged automatic counts.

## Variation within each person

The five screening matrices record one allele per observed site. The [pair table](outputs/background/pairs.tsv) gives differences between people and the corresponding background mean for each marker panel. Direct estimates of variation within people require additional observations. We had [public alignment data](outputs/epi_reads/inputs.tsv) for the Epi pair, I4096 and I4106. The ranking uses the archive calls alone. The read counts supply a separate check.

| Positions with confident genotypes in both men | Sites | Between men | Within I4096 | Within I4106 | Between minus average within |
|---|---:|---:|---:|---:|---:|
| Autosomes | 380,303 | 12.87% | 6.87% | 6.68% | 6.10% |
| Original two stretches | 5,834 | 10.96% | 6.11% | 5.46% | 5.17% |
| Remaining positions | 374,469 | 12.90% | 6.88% | 6.70% | 6.11% |

The [read table](outputs/background/reads.tsv) gives mismatch probabilities on the same sites, including transversion results. Between people, draw one read independently from each. Within a person, draw two different reads without replacement. The original stretches show less variation by both measures. These raw averages use every qualifying position. The [earlier read analysis](EPI_READS.md) compared matched positions and found repeated high-depth conflicts with an intact shared copy. Here the Epi pair had four matched comparisons, 11.60 cM of average recurrent length and six votes. The automatic procedure cannot assign a reliable background rank to this pair.

## Reproduction

Prepare the [regional fits](REGIONAL.md#reproduction-and-records), [stability tables](STABILITY.md#reproduce-the-experiment) and [two public alignments](EPI_READS.md#reproduction) first. Use the [new-panel command](METHOD.md#learning-the-background-of-segment-sharing) for an unlabelled panel. From this directory, the following commands reproduce the benchmark including the separate read measurements. Use a fresh measurement cache to repeat every segment calculation.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
map=../02_pacific/work/v66.p1_2M_compatibility.aadr.patch.PUB.snp
nice -n 15 python3 -B background_reads.py --snp "$map" --out work/background/epi.npz
nice -n 15 python3 -B background.py --benchmark --snp "$map" --workers 11 \
    --counts work/background/epi.npz --cache work/background/independent --replay
nice -n 15 python3 -B replay_background.py --study pooled --snp "$map" \
    --work work/check-pooled --workers 4
nice -n 15 python3 -B replay_background.py --study medieval --snp "$map" \
    --work work/check-medieval --workers 4
python3 -B background_figure.py
python3 -B -m unittest -q
python3 -B verify.py
```

To generate a fresh result, replace `--replay` with `--out work/background-copy`. The initial measurement of 125,288 panel comparisons took 4 minutes 49 seconds with 12 workers. Matching and tabulation took 42 seconds. Recounting the two existing alignments took 41 seconds. All 405 earlier joint positives reproduced their original intervals and priority votes. The [reference record](outputs/background/reference.tsv) gives the number of measurements, sampling and exclusion counts and comparison hashes for each panel.

An independent measurement with 11 workers took 5 minutes 21 seconds, followed by 40 seconds for comparison and replay. All 127 measurement blocks and ten compact tables agreed byte for byte. The public command then used only identifiers, roles and any damage restrictions, without the frozen fits, diagnostic list, withheld relationships or read evidence. In 4 minutes 55 seconds with four workers it reproduced the inferred-only results for all 1,100 pooled search targets, including the 261 joint positives and the order of their selected reference pairs. The medieval command reproduced all 36 search targets, including five joint positives. A fresh medieval replay with a different worker count also reproduced all ten public output tables. These tests establish computational reproducibility on the development data. An independent population remains necessary to test generalization.
