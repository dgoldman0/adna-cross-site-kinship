# Does estimating ordinary sharing along the genome help?

**The regional adjustment did little for the relatives the adaptive screen missed.** It improved predictions of ordinary DNA differences slightly in the pooled and later Pacific panels. The pooled screen gained one known pair and lost one. The later screen lost four. A separate change to the segment test had a much larger effect on apparent sharing between Guam and Saipan. Several comparisons with strong evidence against recent kinship still passed that test. The [adaptive screen](METHOD.md) and earlier studies keep their existing settings.

## What changed in the full screen?

The [registered comparison](DESIGN.md#regional-mismatch-experiment) used the same people, marker sets, inferred groups, family exclusions, score cutoffs and identity checks in both versions. Within each 10-centimorgan interval of a chromosome, the experimental version adjusted expected differences using other pairs with similar genetic backgrounds and coverage. The two versions scored the same pairs. One early Pacific control lacked sufficient overlap in both.

| Panel | Known pairs scored | Flagged before | Flagged with regional adjustment | Lost | Gained | Change in local prediction error, all markers | Transversions only |
|---|---:|---:|---:|---:|---:|---:|---:|
| Pacific pooled | 128 | 93 | 93 | 1 | 1 | −1.12% | −0.65% |
| Early Pacific | 14 | 14 | 14 | 0 | 0 | +0.46% | +0.21% |
| Later Pacific | 114 | 72 | 68 | 4 | 0 | −1.42% | −0.68% |
| Viking Age | 68 | 66 | 66 | 0 | 0 | +0.59% | +0.38% |
| Medieval Erfurt and Norwich | 7 | 5 | 5 | 0 | 0 | +1.15% | +0.57% |

The [prediction errors](outputs/regional/prediction.tsv) cover all eligible pairs with at least 30 jointly observed markers in an interval. Negative changes indicate more accurate predictions. In the pooled Pacific panel, peers supplied a correction in 97.8% of these intervals on all markers and 95.4% on transversions. The pooled and separate panels reuse the same people. The pair and interval counts overlap extensively.

The model flags a pair only when observed differences fall at least 5% below expectation, the standardized scores reach 4.43 on all markers and 2.0 on transversions, both alleles support sharing and the identity check clears. All [changes among known Pacific relatives](../02_pacific/adaptive/outputs/regional/pooled/checks.tsv) involved the archive's more distant 2.5d category. In the pooled fit the shortfall for I24253 and I24526 rose from 4.88% to 5.15%. For I24243 and I24238 it fell from 5.17% to 4.87%. Both pairs cleared both standardized scores throughout.

In the [later fit](../02_pacific/adaptive/outputs/regional/late/checks.tsv), three previously flagged controls fell below the 5% minimum, with shortfalls of 4.86%, 4.996% and 4.91%. The fourth still cleared 5%, but its all-marker score fell from 4.46 to 4.26. All four retained segment evidence. Those small changes near the cutoffs explain how better average local predictions could coincide with lower recovery. Among the original 35 pooled misses, the median shortfall moved from 3.35% to just 3.40%.

The [full results](outputs/regional/calls.tsv) show zero Pacific cross-site flags with either version among 36,490 scorable pooled pairs, 1,946 early pairs and 18,436 later pairs. Neither version flagged any of the 16,109 cross-site or 103 local comparisons between periods. Both retained two of the Viking pilot's five cross-site pairs with segment evidence and three of its eight other cross-site flags. Both retained four Erfurt pairs and one of three Norwich sibling pairs. The other two Norwich comparisons required identity review.

## Why did the segment test change so much?

For each chromosome the adaptive screen divides observed differences by expected differences. The segment model takes the 85th percentile of those ratios and multiplies the pair's expected differences throughout the genome by that value, bounded between 0.95 and 1.15. It uses one when fewer than eight chromosomes qualify. In the pooled Guam–Saipan comparisons the median genome-wide ratio was 0.9988, close to the expected value of one. Yet the percentile multiplier exceeded one in every pair, with a median of 1.0333. Raising the expected differences by 3.33% makes a run of similar calls appear more unusual. We set this multiplier to one separately to measure that effect. This leaves the initial scores unchanged.

The table counts [pairs meeting the segment criteria](outputs/regional/support.tsv) when sent directly to that test, including pairs that failed the initial screen. **These counts are diagnostic.** A pair can qualify on both marker sets with the segments in different places.

| Pairs examined | Scored | Current | Regional | Percentile off | Regional and percentile off |
|---|---:|---:|---:|---:|---:|
| Pooled Pacific relatives previously missed | 35 | 35 | 35 | 35 | 35 |
| Later Pacific relatives previously missed | 42 | 42 | 42 | 41 | 42 |
| Guam–Saipan, pooled fit | 3,375 | 907 | 677 | 19 | 7 |
| Guam–Saipan, later fit | 3,375 | 925 | 784 | 16 | 9 |
| Earlier Pacific candidates, pooled fit | 6 | 5 | 5 | 5 | 5 |
| Fiji pairs classified as unrelated, pooled fit | 9 | 9 | 9 | 9 | 9 |
| Same Fiji pairs, later fit | 9 | 1 | 1 | 1 | 1 |
| Previously flagged across periods and sites | 51 | 8 | 9 | 6 | 6 |
| Previously flagged across periods within sites | 75 | 7 | 5 | 0 | 0 |
| Viking pilot cross-site pairs with segment evidence | 5 | 5 | 5 | 5 | 5 |
| Viking background sample | 594 of 600 | 0 | 0 | 0 | 0 |
| Norwich sibling pairs | 3 | 1 | 1 | 0 | 0 |

With both changes, the two marker sets identified overlapping stretches in 33 of 35 pooled misses and all 42 later misses. The same was true of all seven remaining pooled Guam–Saipan positives. Six of those seven also passed the segment criteria in the later fit. Their relationships remain unknown. The effect of the percentile adjustment on these comparisons gives no general false positive rate. All 3,375 Guam–Saipan pairs failed the initial screen in both fits, so none became a kinship flag.

There are concrete limits to using segments alone. Even with both changes, seven of the nine [Fiji comparisons classified as unrelated in Feldman Table S1Q](../02_pacific/outputs/pooled/fiji_review.tsv) showed overlapping stretches in the pooled fit. All nine involve SIG052. Six comparisons involving the early Vanuatu individual I4096 still passed the segment test across a gap of hundreds of years, with overlapping stretches in five. These six persist after setting aside [the disputed Guam date](../02_pacific/outputs/pooled/date_review.tsv). Removing the multiplier also moved the one previously flagged Norwich sibling pair into identity review. The two marker sets share data because transversions are a subset of all markers.

The [Epi Island follow-up](../02_pacific/adaptive/EPI.md) traced the largest overlap among those six time-gap cases. Only one of seven windows had enough comparison pairs for a regional adjustment on all markers. None qualified on transversions. Changing the order of marker selection moved the overlap to different chromosomes while the pair continued to pass the diagnostic.

## Did the Viking segments match previous evidence?

The [Viking pair VK20 and wes056](../01_viking_age_pilot/README.md) met the segment criteria in all four versions. The all-marker shortfall fell from 3.00% to 2.93% with regional adjustment, and its standardized score fell from 4.37 to 4.27. Both values remained below the screen's cutoffs.

For this pair, 13 autosomal intervals of at least 8 centimorgans were identified previously by [ancIBD on imputed genotypes](../01_viking_age_pilot/outputs/c1_ibd_tracts.tsv). We mapped each segment's endpoints back to the [retained marker positions](outputs/regional/viking/coordinates.tsv) on GRCh37 and [compared physical spans](outputs/regional/viking/intervals.tsv). With all markers, each version covered at least half of 5 of the 13 intervals. With transversions the count rose from two to three after regional adjustment, adding a chromosome 16 interval. **Only two reference intervals met the half-coverage rule on both marker sets** in every version. Removing the percentile adjustment left those counts unchanged. The different assays, inference procedures and length thresholds limit agreement. A positive segment result for a pair provides little assurance about each inferred stretch.

## Reproduction and records

Use the [public inputs and original adaptive fits](METHOD.md#reproduce-the-three-studies) and the [separate period fits](../02_pacific/adaptive/PERIODS.md#reproduction). Run from this directory on the compute host with Python, NumPy, SciPy and GCC. The first step estimates the corrections, the second runs the four segment models, and the third joins the results to the archived control groups. The initial five-panel run took about 3 minutes 13 seconds with cached chromosome summaries and eight segment workers. A repeat with the same inputs reproduced all 20 regional tables byte for byte. No new sequence data were downloaded.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
map=../02_pacific/work/v66.p1_2M_compatibility.aadr.patch.PUB.snp
nice -n 15 python3 -B regional.py --snp "$map"
nice -n 15 python3 -B regional_segments.py --snp "$map" --workers 8
nice -n 15 python3 -B regional_report.py
python3 -B -m unittest -q
python3 -B verify.py
```

For each rotation [the estimator](regional.py) uses memberships, family components and coverage from the other two chromosome sets to [choose up to 16 disjoint peer pairs](regional_peers.c). It excludes both focal components. In each interval it clips each peer's observed minus expected differences at ±25% of that peer's expectation. The change to a multiplier of one equals the weighted sum of clipped differences divided by the weighted expected count plus 500. At least six peer pairs need 30 shared observations each. Otherwise the multiplier stays at one. The process repeats separately for transversions. Population allele frequencies still include the focal people. Peers supply information on the scoring chromosome, so this assesses prediction for a pair within a panel.

For each marker set and interval, let `M` denote observed mismatches, `E` the original expectation and `E′` the regional expectation. We compare the root mean square of `(M − E) / E` with that of `(M − E′) / E` on identical observations including fallbacks. The aggregate score uses the sum of the adjusted expectations, with the original residual variance and a recalculated sampling term. The [segment comparison](regional_segments.py) applies the regional multiplier once per retained marker on top of the original pair scale. The original chromosome ratios supply the percentile and the chromosome identity check in all variants.

Each panel has a directory under [Pacific results](../02_pacific/adaptive/outputs/regional/) or [the other benchmark results](outputs/regional/). Its `inputs.tsv` records the roster, genotype matrix and marker map hashes. The `windows.tsv` files contain interval counts and error sums. The `checks.tsv` files contain both sets of initial scores and all four outcomes for each inspected pair. The `base_pass` and `new_pass` columns mark entry to the downstream check. The `plain` and `plain_regional` columns omit the percentile multiplier. The [report script](regional_report.py) counts full flags only after the corresponding initial screen passes. The `overlap_any` column counts segment positives with any common span, while median lengths use all inspected pairs in the row. Large coefficient arrays remain in the untracked work directory.
