# What changes when five burials move in time?

**Two people at Xingyi move from the first centuries CE into the second millennium BCE. That reverses one comparison with a burial in Czechia and changes which ancient pattern looks most promising. No individual pattern establishes how long a surrounding stretch of DNA survived.** In Tibet, a direct date adds one person to the late, high-coverage comparison. We found no additional qualifying match.

This 1 January 2027 [sensitivity analysis](DESIGN.md) uses the [four revised Xingyi ranges and the direct date at Qulongsazha](README.md). The source studies retain their original results. We repeated the original analyses on their original 14,478 assay rows and unchanged 13,152-person catalog partition. All **36 original analysis tables** reproduced byte for byte. The [table comparisons](outputs/tables.tsv) isolate the date changes from any new interval, exclusion or assignment to the training sample. Study 87 uses possible birth intervals. Studies 73, 86 and 91 require a point year, so we used burial midpoints for sensitivity only. The midpoints have no standing as new calibrated estimates.

## How much time separates observations of the same pattern?

In [Study 73](../../73_regional_lineage_markers/README.md), eight histories originally named M2 or M5 as a first or last observation. Looking only at those histories misses the cases in which either person **becomes** the first observation. At the midpoint, 17 of 3,204 histories change. Eleven spans lengthen and six shorten. At the early and late endpoints the counts are 18 and 16. The same 16 change in all three runs. Neither classification nor tier changes for any pattern.

The [comparison by pattern](outputs/spans73.tsv) separates all held-out observations from observations in the region of highest frequency. Among the 452 regional patterns, four spans change at the early endpoint and midpoint and three at the late endpoint. For `rcl_a10037912ad6d42a:h1`, M5 replaces a Gaozhai observation as the first in the region. The interval to C5164 grows from 1,400 to 2,793 years at the midpoint. For `rcl_3ec1effd584cc9b0:h1`, the order of M5 and M17 depends on the point chosen. No unique order follows. Repeated regional observations alone cannot establish continuity of a chromosome copy.

In [Study 86](../../86_mini_y_lineage_benchmark/README.md), DA111 appeared 1,007 years earlier than M5 at the original means. Even the latest possible burial of M5, 1624 BCE, precedes the earliest burial of DA111, 909 BCE, by **715 years**. Their separation in the midpoint comparison is 941 years. The two people were selected for state `h1` of chromosome 2 cluster `rcl_25978aeb469536e4`. [Study 73](../../73_regional_lineage_markers/README.md) lists `h2` at that cluster for East and Southeast Asia. Sharing a cluster name with the Tibetan comparison supplies no evidence for dispersal of an adaptive haplotype from one burial to another.

In the [list of 60 comparisons](outputs/pairs86.tsv), 58 person–pattern pairs remain, including the reversed one. Two leave and two enter. With no added error the strict regional markers trail matched single variants by 4.664 percentage points in the regional test, previously 4.670. For pairs spanning Europe and other regions, the excess agreement immediately outside the strict markers changes from 2.232 points in 1,544 comparisons to 2.202 in 1,561. The corresponding single-variant estimates are 1.018 and 0.947 points. This local advantage did not meet the joint regional criterion in any of eight settings. The pedigree results are unchanged. The only passes there required simulated errors and the shuffled-parent control still failed.

## Why did the leading candidate change?

[Study 87](../../87_mini_y_time_depth/README.md) assigned one control to each eligible carrier. Among the 1,853 representatives, only the possible births of M2 and M5 changed, to 1979–1632 and 1962–1624 BCE respectively. All 224 assignments involving either person missed the original date rule. Rebuilding each match set also displaced 104 other assignments because carriers compete for controls. [The full comparison](outputs/assignments.tsv) records 328 lost and 328 added assignments in 266 pattern–method sets. Another 211 sets changed order only. Carrier identities, excluded relatives and the 957 candidate definitions stayed fixed.

Each observation compares two matched pairs at sites measured in all four people. Across three methods and all time bands, 3,753 of the original 279,855 observations left the analysis and 3,917 entered. All 276,102 retained [four-person observations](outputs/quartets.tsv) stayed in the same band with identical agreement and coverage. The score compares agreement close to the pattern with agreement farther away, adjusting for the controls. The minimum gap is between possible births. It cannot date a common ancestor.

| Minimum gap in years | Revised patterns | Revised comparisons | Original excess, percentage points | Revised excess | Revised adjusted lower bound | Original → revised individual tests |
|---|---:|---:|---:|---:|---:|---:|
| 500–1,999 | 861 | 24,637 | +0.604 | +0.637 | −0.583 | 189 → 189 |
| 2,000–4,999 | 847 | 25,037 | +0.543 | +0.576 | −0.571 | 191 → 191 |
| 5,000 or more | 578 | 9,592 | +0.819 | +0.809 | −0.752 | 83 → 81 |

All [nine pooled tests](outputs/summary87.tsv) remain inconclusive, including both single-variant comparisons per band. The placebo checks passed and the long-segment control still recovered 5.152 percentage points in 853 usable intervals. Of 957 patterns, the same 207 were testable somewhere. Two [lost their oldest test](outputs/inventory87.tsv) because only 17 carriers contributed, below the required 18. That leaves 461 tests and zero successes after correction.

The [new leading pattern](outputs/lead87.tsv) lies at 35,561,947–35,872,426 on chromosome 3 (GRCh37). M5 remains a carrier. I10998 replaces TUH001 as the control. In the 2,000–4,999 year band the number of comparisons rises from 50 to 53 and excess agreement from 3.286 to 4.031 percentage points. Its Holm-adjusted probability falls from 1 to 0.0844, above the 0.05 threshold. The former chromosome 2 lead goes from 146 to 145 comparisons, 2.241 to 2.157 points and 0.0848 to 0.1158. The burial at Ranis still contributes no measured comparison to that result. These [changes in estimates](outputs/markers87.tsv) show how the choice of controls can change the ranking even with the same carriers.

## Who enters the later comparison?

In [Study 91](../../91_mini_y_population_triage/README.md), XueshanT0505_3 at 570 BCE replaces M5 at 205 CE as the latest regional observation for `core_83745ebe365e2b53cd6a`. The span contracts from 2,855 to 2,080 years. For `core_373e0cfa98dde605a166` the number of exact observations from 1 CE onward falls from 58 to 57. Three case histories change their period counts.

The separate depth screen reads the original public annotation. The direct date of QLSZ2 places the entire burial interval after 1 CE. At 9.7658× coverage this person adds one to the capture counts at both thresholds. The four affected Xingyi assays have provisional status and remain outside the screen.

| Capture set | People before → after | Family groups before → after |
|---|---:|---:|
| ≥4× in the public resource | 707 → 708 | 608 → 609 |
| ≥4× in the bundle | 706 → 707 | 607 → 608 |
| ≥8× in the bundle | 80 → 81 | 74 → 75 |

With 124 shotgun genomes at ≥4×, the late screen now includes 205 people. For QLSZ2 an observed major allele conflicts with the required minor alleles in 47 cores and 65 extensions. Two further extensions lack a measurement. No qualifying hit was added. All 50 branch assessments agree with the original. In family 48 the mean year shifts from 100 BCE to 139.5 CE in this calculation. The least covered member remains at 0.33×. Fourteen later families still clear the 2× depth and date requirements and thirteen have a strong signal. This family remains excluded. Its [unresolved dates](README.md#qulongsazha-and-yasynuvatka) also preclude timing the trio in Study 74. In Study 89 M3 was excluded and contributed no evaluated pair.

[Replay and checks](REPLAY.md) · [Study 73 fields](outputs/changes73.tsv) · [Study 86 fields](outputs/changes86.tsv) · [Study 91 fields](outputs/changes91.tsv) · [Study 87 table digests](outputs/revised87.sha256)
