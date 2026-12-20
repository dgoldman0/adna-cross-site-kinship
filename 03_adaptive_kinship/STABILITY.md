# Does the same segment recur when the markers change?

**The toolkit can now measure this automatically for every qualifying comparison.** On the pooled Pacific panel, 88 of the 89 known pairs with segment support after screening kept a stable stretch. Both cross-period comparisons that had survived the [location test](LOCATION.md) in direct testing fell short. So did one independently supported Viking pair. The program reports stability separately and preserves the genome-wide flags.

## What counts as stable?

The [previous location test](LOCATION.md) required the all-marker and transversion panels to support enough length in the same places. Its original marker selection starts at one end of each chromosome and keeps the first available marker at least 0.035 centimorgans (cM) beyond the last one. On Epi, [starting at the opposite end](../02_pacific/adaptive/EPI.md) moved the overlapping stretches to different chromosomes.

We [registered a test](DESIGN.md#reproducibility-under-alternative-marker-selections) that gives each eligible pair 20 new selections. Each uses a fixed shuffle to prioritize markers and preserves the 0.035 cM spacing. The segment model reads the retained sites in chromosome order. The regional correction, multiplier of one, genotype and identity checks, likelihoods used for the decision, and thresholds follow the combined regional method. Each draw recomputes its own segment evidence.

A draw contributes a vote only if it passes the joint-length test and covers the entire interval on both marker panels. The program searches every possible 12 cM interval within the original qualifying stretches and reports the highest count. **At least 11 of 20 selections must support the same complete interval.** Different majorities at either end cannot substitute for 11 selections that span both ends. Failed draws contribute zero. A tie between locations goes to the earliest chromosome and start coordinate for reporting. Ties do not affect classification.

## What changed in the benchmark?

We tested all 405 qualifying panel comparisons, representing 253 distinct pairs of identifiers. The pooled and separate Pacific fits reuse people. The left two columns of results include diagnostic comparisons that bypassed the initial screen. The right two columns count only pairs that passed it. Every count refers to segment support.

| Group | Direct, before | Direct, stable | Screened, before | Screened, stable |
|---|---:|---:|---:|---:|
| Known Pacific relatives, pooled | 115 | 108 | 89 | 88 |
| More distant pooled relatives, archive category 2.5d | 66 | 59 | 40 | 39 |
| Known early Pacific relatives | 12 | 12 | 12 | 12 |
| Known later Pacific relatives | 103 | 95 | 67 | 67 |
| Earlier pooled flags across periods and sites | 2 | 0 | 0 | 0 |
| Guam–Saipan, pooled | 4 | 0 | 0 | 0 |
| Guam–Saipan, later fit | 5 | 0 | 0 | 0 |
| Fiji pairs classified as unrelated, pooled | 2 | 2 | 0 | 0 |
| Original Pacific candidates, pooled | 1 | 1 | 0 | 0 |
| Medieval relatives | 4 | 4 | 4 | 4 |
| Viking Age relatives | 51 | 49 | 49 | 47 |
| Viking pilot cross-site pairs with segment evidence | 5 | 4 | 2 | 2 |

![Counts of qualifying pairs by the number of selections supporting the same stretch. The two cross-period comparisons have zero and six votes. The Fiji comparisons have 18 and 20.](figures/stability.svg)

The seven losses among known pooled Pacific relatives were all in the more distant category. Six had already missed the initial screen. The remaining pair received 10 votes. The pooled fit still flagged 93 of 128 scorable known relatives genome-wide. The [full table](outputs/stability/summary.tsv) retains scored and unscorable denominators, including groups with no qualifying pairs.

### Did the location requirement add discrimination?

Of 405 comparisons, 380 passed the joint-length rule somewhere in at least 11 selections. Requiring the **same** interval reduced this to 371. Eight of the nine additional losses were known relatives, including one pair counted in both Pacific fits. The two cross-period comparisons and all nine pooled and later Guam–Saipan results had already fallen short on the number of successful selections anywhere.

For I4096 and I4106 on Epi, the original separate-panel segment criteria passed in all 20 selections. Seven passed the joint-length test, and six supported the same 12 cM on chromosome 13. The comparison between I4096 and I4419 had zero joint-length passes. Neither pair had cleared the initial screen.

The [Viking comparison of VK20 and wes056](../01_viking_age_pilot/README.md) illustrates the cost of treating instability as evidence against relatedness. It has independent inheritance evidence, yet only seven selections supported the same stretch. Conversely, the two Fiji comparisons classified as unrelated received 18 and 20 votes. The earlier [Epi read analysis](../02_pacific/adaptive/EPI_READS.md) also showed how a real deficit in mismatches can coexist with genetic conflicts along a proposed shared stretch.

### How much depends on the number of markers?

Random priority generally retains fewer markers than the original forward selection. Across the 8,100 randomized runs, the median retained counts were 89.3% of the forward count for all markers and 96.5% for transversions. Each run therefore had a companion run drawn from the original markers with **exactly the same count on each chromosome and panel**.

In the count-matched controls, 392 comparisons received at least 11 votes. In 23 cases the control reached a majority and the new selection fell short. Two showed the reverse. Both cross-period pairs received 10 votes in the controls, so reducing the count alone could push either below the threshold. VK20 and wes056 received 15 control votes against seven with changed priorities. The controls favor the original locations because they retain a subset of the markers that selected them.

### How sensitive is the result to the vote threshold?

| Minimum votes out of 20 | All qualifying comparisons | Known pooled Pacific relatives | Pooled cross-period flags across sites | Pooled Guam–Saipan | Pooled unrelated Fiji | Viking pilot cross-site |
|---|---:|---:|---:|---:|---:|---:|
| 5 | 389 | 114 | 1 | 0 | 2 | 5 |
| **11** | **371** | **108** | **0** | **0** | **2** | **4** |
| 15 | 351 | 101 | 0 | 0 | 2 | 4 |
| 20 | 293 | 81 | 0 | 0 | 1 | 3 |

The registered majority describes robustness to marker choice. The selections reuse observations, and the two marker panels share some sites. These counts cannot establish kinship probabilities or a universally optimal cutoff. A hard exclusion would discard independently supported sharing while retaining some population-level similarities.

## Reproduce the experiment

For an unlabelled public panel, use [the single-command workflow](METHOD.md#automatic-marker-stability). To reproduce the benchmark, first prepare the [regional fits](REGIONAL.md#reproduction-and-records) and [joint-length results](LOCATION.md#reproduction). Run from this directory with the original public inputs and pinned Stage 2 pilot. With the published result tables present, use the following commands.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
map=../02_pacific/work/v66.p1_2M_compatibility.aadr.patch.PUB.snp
nice -n 15 python3 -B stability.py --benchmark --snp "$map" --workers 5 --replay
nice -n 15 python3 -B ../02_pacific/adaptive/replay_stability.py --snp "$map" --workers 8
python3 -B stability_figure.py
python3 -B -m unittest -q
python3 -B verify.py
```

To generate a separate copy use `--benchmark --out work/stability-copy` without `--replay`. The first run took 68 seconds with eight workers. Reversing pair scheduling with five workers reproduced all six tables byte for byte in 91 seconds. The second command strips the Pacific roster to identifiers, role and damage status. It invokes the new-panel command with no fitted caches or reference labels, then compares the results to the screened part of the benchmark. In 25 seconds it reproduced the 167 triggers, 142 joint positives and 138 stable results, including all their draw records and position profiles. This tests reproducibility on the same data. Validation in other populations remains open.
