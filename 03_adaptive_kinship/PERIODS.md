# Does pooling the two Pacific periods cost us relatives?

Pooling recovered seven more known pairs than fitting the periods separately. Neither approach flagged any cross-site pairs. The pooled hierarchy put people from both periods together on four of its five recurring branches. The evidence supports learning a shared genetic background here. Dates still need an independent check.

## The same people under three calibrations

The first adaptive fit used all 302 people. The [registered follow-up](DESIGN.md#follow-up-on-the-two-pacific-periods-and-losses-of-sensitivity) fitted the 79 people from 1–650 CE and 223 from 1242–1881 CE separately. Each independent fit estimated the population background using only its own people, markers and allele frequencies. A third comparison retained the pooled markers and frequencies and changed only the people used to fit the background.

| People used for the background | Markers and frequencies | Early controls flagged | Later controls flagged | Total |
|---|---|---:|---:|---:|
| Both periods | Pooled | 14 of 14 | 79 of 114 | 93 of 128 |
| Each period separately | Pooled | 14 of 14 | 78 of 114 | 92 of 128 |
| Each period separately | Within each period | 14 of 14 | 72 of 114 | 86 of 128 |

One additional early first-degree pair lacked the required overlap in every fit. All 128 scorable controls were identical across fits. [Matching individual pairs](outputs/periods/matched.tsv) shows one loss when restricting the background to the later sample and six more when rebuilding its marker set and frequencies. There were no offsetting gains. These differences depend on the order of the comparisons. Rebuilding the later panel changed both the marker set, from 517,511 to 470,580 markers, and the frequency estimates. The experiment cannot apportion the six losses between those changes.

Both approaches retained all 20 testable first-degree pairs, 21 second-degree pairs and 11 additional published controls. Among the 76 pairs in the archive's more distant 2.5d category, the pooled fit retained 41 and the independent fits retained 34. The three early pairs in this category passed both ways. These are counts of overlapping pairs, often involving the same people.

The two independent fits flagged none of 1,946 early or 18,436 later scorable cross-site pairs after site review. One candidate from each period reached the segment check but did not show excess sharing of both alleles. The pooled fit scored one fewer early cross-site pair because its background prediction was unstable. It alone tested the 16,109 cross-site and 103 local pairs spanning the periods. None was flagged. All 3,375 later Guam–Saipan pairs were scored and none was flagged either way. The independent fits retained [three early groups](outputs/periods/early/consensus.tsv) and [five later groups](outputs/periods/late/consensus.tsv) by the same descriptive agreement rule. Branch names have meaning only within each fit.

## Could the pooled hierarchy tell the periods apart?

There was no clean division by time. For a descriptive count, assign each person to the branch receiving their greatest weight. The fitted model itself uses fractional weights.

| Pooled branch | Early people | Later people |
|---|---:|---:|
| R00 | 1 | 51 |
| R01 | 0 | 69 |
| R10 | 26 | 79 |
| R110 | 18 | 19 |
| R111 | 34 | 5 |

The only branch with exclusively later individuals comprised 66 from Guam and three from Saipan. All 32 Taiwanese individuals were early and favored R111. Sampling location alone can therefore predict period for some people. The two periods' [average branch weights](outputs/periods/branch_periods.tsv) overlapped by 58.5% across the five branches. Omitting the [disputed early Guam record](../02_pacific/outputs/pooled/date_review.tsv) left 57.8% overlap. This is the sum of the smaller mean weights on each branch. It measures mixing in this fit, with no direct interpretation as dating accuracy.

Only [four exact localities](outputs/periods/temporal_overlap.tsv) include both periods. Naton Beach has one early and 71 later people, Sigatoka has 26 early and one later, and Omedokel Cave and Reber-Rakival each have three people in total. Comparing each site's lone person from one period to all others there puts the Naton Beach individual sixth of 72 in distance from their peers. The Sigatoka individual tied for first of 27. These individual differences cannot establish a recurring time division. Even Fiji, the only region with at least six people per period, has 26 early people from Sigatoka and 20 of 21 later people from other sites. Temporal structure within a well-sampled locality remains untested.

## Why did the screen miss known relatives?

**Pacific.** The [35 pooled misses](outputs/periods/losses.tsv) represent 37 people. Thirty-two pairs were within Guam and three within Saipan. On the same markers, the former pooled method estimated a median 19.0% shortfall in genetic differences relative to its background. The adaptive model expects more ordinary sharing there, leaving a median shortfall of 3.35%. The median uncertainty actually shrank from 1.70 to 1.00 percentage points. Applying the old shortfalls with the new uncertainties still cleared both score thresholds for all 35. Applying the new shortfalls with the old uncertainties cleared them for none. This diagnostic isolates the change in expected sharing as the main source of the Pacific losses.

The old scores also overstated sharing between islands. The median adjusted mismatch ratio for Guam–Saipan rose from 0.861 to 0.999, where 1 means the pair matches the model's expectation. A baseline that flagged every one of those comparisons provided little discrimination in this region. Some of its apparent sensitivity came from the same effect.

| Reason a scored control stopped | Pooled Pacific | Later period alone |
|---|---:|---:|
| Only the 5% minimum shortfall | 5 | 4 |
| Both the minimum shortfall and all-marker score | 27 | 31 |
| Those two requirements and the transversion score | 3 | 5 |
| Only the all-marker score | 0 | 2 |
| Total | 35 | 42 |

Could the model have absorbed the very pairs it was testing? Withholding each missed pair's direct contribution while learning the background, and keeping both people and their allele calls, moved [five of 35 pooled misses and twelve of 42 later misses](outputs/periods/withheld_pairs.tsv) above the initial thresholds. The median increase in the mismatch shortfall was 0.09 and 0.18 percentage points respectively. These separate refits retain the influence of relatives through other people. They test one source of bias and do not replace the original calls.

**Viking Age.** None of the three rotations split this panel. The 5% rule alone excluded two known relatives and two of the five earlier cross-site pairs with segment support. The other missed cross-site pair, VK20 and wes056, had nearly the same shortfall under the old and new models, 2.96% and 3.00%. The old uncertainty was 0.342 percentage points. Combining a sampling term of 0.333 with the new minimum residual term of 0.600 in quadrature gave 0.686 percentage points. The score fell from 8.66 to 4.37, just below 4.43. This pair failed both requirements. Its [independent evidence](../01_viking_age_pilot/README.md) remains intact.

**Medieval Jewish samples.** All seven controls passed both score cutoffs and the 5% rule. The identity safeguard held two of the three published Norwich sibling pairs for review. The issue arose after scoring.

## Would a different route recover the missed pairs?

Removing only the 5% rule would have retained 98 of 128 pooled Pacific controls and 76 of 114 later controls under the independent fit. It would also have retained all 68 Viking known pairs and four of the five original cross-site pairs with segment support. The [stage counts](outputs/periods/stages.tsv) show no additional Pacific cross-site flags in this comparison.

Sending missed pairs directly to the segment model gave segment support to all 35 pooled Pacific misses, all 42 independent later misses and all three missed Viking cross-site pairs. The same check also supported [907 of 3,375 Guam–Saipan comparisons](outputs/periods/prior_flags.tsv), six comparisons hundreds of years apart involving the early Vanuatu individual I4096 and [all nine pooled Fiji pairs](../02_pacific/outputs/pooled/fiji_review.tsv) classified as unrelated in Feldman Table S1Q. The segment and genome-wide tests share markers. Bypassing the first test would reintroduce extensive population sharing. The [diagnostic results](outputs/periods/trace.tsv) confer no new calls.

For this panel, keep the pooled adaptive fit as a comparison for population structure and evaluate temporal compatibility separately. Retain the earlier screen's candidates for independent validation. No cutoff or accepted relationship changed.

## Reproduction

First [prepare and score the three public panels](METHOD.md). Use the same environment and marker map. Run from this directory on the compute host.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
map=../02_pacific/work/v66.p1_2M_compatibility.aadr.patch.PUB.snp
nice -n 15 python3 -B periods.py --snp "$map"
nice -n 15 python3 -B period_overlap.py
nice -n 15 python3 -B period_influence.py --snp "$map"
nice -n 15 python3 -B score_trace.py --snp "$map"
nice -n 15 python3 -B prior_flags.py --snp "$map"
python3 -B -m unittest -q
python3 -B verify.py
```

The independent runs have their own marker maps after filtering. Outputs with the suffix `_fixed` inherit pooled marker statistics, hashes and the 50-call floor applied in the full panel. All four fits exclude repeated assays, check identities and apply the same coverage, damage, transversion and segment rules. Their rosters come from the frozen Pacific roster in the original order. Selection by period occurs before each independent fit.

In the trace table, `screen` gives the actual outcome. The column `no_floor` removes only the 5% requirement and `diagnostic` records what the downstream check would return on the selected pairs. Only `segment` denotes segment support. The earlier scores are reconstructed on identical markers and compared with the saved pilot values, including the 20-call early sensitivity run. The earlier deficit uses the pilot's distant-pair center and the uncertainty uses the same units. The new center is 1. The uncertainty components are in fractions of expected mismatch. The earlier-flag table covers all 3,460 reviewed cross-site flags, one reclassified Na Island pair and 75 local time comparisons. The 3,375 Guam–Saipan pairs are a stress test, with no assumption that every individual pair is unrelated.
