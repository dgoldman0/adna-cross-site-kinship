# What changed when both periods shared a calibration?

**Keep the two periods separate for interpretation.** Pooling made the method more sensitive to known relatives. It also flagged every later Guam–Saipan comparison, including 3,135 at the strongest threshold. Flags from this calibration cannot distinguish close kinship from the similarity shared by much of a population.

## The same people under two calibrations

The [registered follow-up](DESIGN.md#follow-up-experiment-with-pooled-calibration) combined the same 79 early and 223 later people. The second record from one Sigatoka burial remained a same-person control. Both primary screens and the pooled experiment required 50 calls per marker. The pooled panel retained 517,511 markers including 99,883 transversions. Each comparison required 3,000 shared markers including 600 transversions. A damage-restricted partner prevented a flag.

| Comparisons after the Na Island location review | Eligible pairs | Tier 1 | Tier 2 only |
|---|---:|---:|---:|
| Early, separate | 1,462 | 0 | 0 |
| Early, pooled | 1,946 | 0 | 0 |
| Later, separate | 18,436 | 0 | 3 |
| Later, pooled | 18,436 | 3,167 | 242 |
| Across periods, pooled | 16,109 | 50 | 1 |

Tier 1 requires genome-wide and segment support on both marker panels. Tier 2 meets the genome-wide conditions alone. The [coverage table](outputs/pooled/coverage.tsv) distinguishes eligibility from overlap. The [original six flags and subsequent outcomes](outputs/pooled/flag_comparison.tsv) include the three Na Island comparisons excluded under the 10 km rule. One of those three retained Tier 1. All three eligible original flags rose from Tier 2 to Tier 1.

The clearest change appears among the **same 3,375 pairs** of 75 later Guam and 45 Saipan individuals. The separate screen flagged none. The pooled screen flagged all 3,375. Their median score rose from 0.53 to 8.36. Across the 150 eligible pairs shared by both runs in the original later same-country background sample, flags rose from 3 to 20.

### Why changing the reference population mattered

Guam and Saipan supplied more than half of the all-marker comparisons entering the individual mismatch medians for all 223 later people. After pooling, only one person retained that majority. The median share fell from 53.6% to 39.9%.

An independent [numerical check](outputs/pooled/mismatch_check.tsv) matched all 303 genotype rows to their original IDs and recalculated every scored overlap and normalized mismatch for the later and pooled panels. All overlap counts agreed. Normalized mismatch ratios agreed within 0.000006 on both marker panels.

For the later Guam–Saipan pairs, the median fraction of mismatching calls changed from 23.14% to 22.59% as the marker set changed. The larger shift came from the individual baselines. The median divisor used to normalize each pair rose from 0.885 to 1.002. The median adjusted mismatch ratio fell from 0.998 to 0.861. The pooled screen consequently treated the usual similarity of this entire group as strong evidence of kinship. Marker selection, allele frequencies and the distant reference distribution changed together, so these data cannot isolate any single cause.

The [matched regions](outputs/pooled/matched_regions.tsv) changed in different directions. Median scores within Fiji fell from 18.73 to 6.62 and within Vanuatu from 23.59 to 11.54. All nine pooled Fiji flags involved SIG052 from Sigatoka. [Feldman et al., Table S1Q](https://ars.els-cdn.com/content/image/1-s2.0-S0092867426008767-mmc4.xlsx) favored unrelated over third degree for [each of those nine pairs](outputs/pooled/fiji_review.tsv).

## The gap between periods

Of 17,617 potential early–late comparisons, 17,512 were cross-site and 17,092 met the overlap floor. There were 51 flags among 16,109 eligible pairs. Only two early people account for all of them.

* **Guam.** I24239 was flagged with all 45 Saipan individuals. In a separate local check, the same individual was flagged with all 75 later Guam individuals, accounting for all 75 flags among 103 eligible local comparisons across periods.
* **Vanuatu.** I4096 from Burumbe was flagged with five later Vanuatu individuals and one later Fijian. The closest ends of their reported date intervals are 600–980 years apart. All six reached Tier 1. The [original Vanuatu supplement](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/Vanuatu_published_online_SupM.pdf) reports two radiocarbon measurements for I4096.

One date warrants caution. [Liu et al., Table S2](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/2022_Liu_Science_Micronesia_Supplement_OnlineTables.zip) assigns Guam burial 94, sample P8292, a contextual interval of 1000–1700 CE. [AADR v66.p1](https://doi.org/10.7910/DVN/FFIDCW) lists a direct date of 262–425 calibrated CE (PSUAMS-11594) and a provisional pass. The screen retained the archive mean of 385 CE as registered. The original table does not document the later radiocarbon result. [Setting this person aside](outputs/pooled/date_sensitivity.tsv) leaves six flags among 15,970 eligible cross-site time comparisons. This changes the reporting denominator only. The pooled calibration uses no age information to score a pair. The concentration of flags on two people limits any general estimate of false positives.

## Sensitivity to known relationships

Among the same 127 testable known relationships, the [control rule](outputs/pooled/control_comparison.tsv) recovered all 127 in both analyses. The strongest threshold retained 98 separately and 126 together. The original 20-call early sensitivity check already recovered the same 12 early Tier 1 relationships and the same 38 testable early comparisons involving the person from Luzon. No Luzon pair passed, including the 188 eligible comparisons across periods. The separate early calculation therefore retained those particular gains without changing the later calibration.

## Reproduction

Use the [independent study inputs and setup](README.md#reproduction-and-records). Run the first three commands on the compute host after preparing and exporting the independent screens. Supply the independent [distance review](outputs/distance_review.tsv) for the comparison step. The fourth command uses the 2022 Liu supplement and Feldman workbook from the input manifest.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 15 python3 pooled.py work
nice -n 15 python3 compare.py
nice -n 15 python3 check_marianas.py work
python3 review_pooled.py work
python3 verify.py
```

The [pooled output directory](outputs/pooled/) retains the original geography in the engine tables. The roster's `source_index` joins back to each period's separate roster. The comparison tables apply the site correction and retain the original background sample membership. The original flags and background samples entered the segment model even when their scores dropped. Every cross-site flag also met the pilot's ordinary trigger. The local time controls did not enter the cross-site counts.
