# Learning population structure while screening ancient DNA for kinship

The adaptive screen learned a broad Pacific division and several smaller groups from the genotypes alone. It recognized the sharing common to people sampled on Guam and Saipan while retaining many close relatives. It lost sensitivity to more distant relatives, including an independently supported Viking connection. **Use this mode alongside the original screen.** A negative result here gives weak evidence against distant kinship.

This is a development test on public data. The [registered design](DESIGN.md) precedes scoring. The [consensus display and additional comparisons](DIAGNOSTICS.md) follow inspection of the results. Both earlier studies retain their original methods and findings.

The Genetic Network Discovery toolkit now includes Adaptive Kinship 0.1.0 as a separate package. The [migration checks](portability/README.md) repeated all five genotype fits with the installed package and recovered the archived scores, intervals and marker votes. The study commands retain their original implementations.

An experimental [follow-up for unflagged pairs](followup/README.md) preserved the 19 ordinary Xinjiang flags and selected 14 other pairs by site or shared neighbour. Seven retained the same stretch of at least 12 centimorgans across marker sets and directions. All 18 simulated pairs of unrelated parents with a child in common qualified for review, and none retained such a stretch. The automatic screen remains unchanged.

The [Pacific analyses](../02_pacific/adaptive/README.md) cover the independent periods, the pooled hierarchy and three read investigations. The results below compare the pooled Pacific panel with the other benchmark populations.

The [regional experiment](REGIONAL.md) adjusted ordinary sharing in 10-centimorgan intervals. It left pooled recovery at 93 of 128 and reduced later recovery from 72 to 68 of 114. When tested separately, removing the segment model's upper chromosome percentile adjustment reduced segment support between Guam and Saipan from 907 pairs to 19, and combining both changes left seven. The full screen flagged none of those pairs. The segment test still supported all nine pooled Fiji comparisons classified as unrelated.

The [location experiment](LOCATION.md) counted only lengths where the marker panels agreed. Under the combined regional settings, two of six cross-period segment positives remained, including the Epi pair. Of the 93 known relatives flagged in the pooled Pacific fit, 89 retained segment support, down from 90. The Epi result still moved to different chromosomes when the direction of marker selection changed.

The [automatic stability check](METHOD.md#automatic-marker-stability) tests every qualifying pair under 20 reproducible marker selections. In the [five-panel benchmark](STABILITY.md), 88 of 89 known pooled Pacific pairs with screened segment evidence retained the same 12-centimorgan stretch in at least 11 selections. Neither cross-period comparison met that requirement in direct testing. One independently supported Viking comparison also fell short, while two Fiji comparisons classified as unrelated remained stable. The toolkit reports this sensitivity alongside the original genome-wide flags.

The [segment background experiment](BACKGROUND.md) matched each pair to other families with similar coverage and genetic backgrounds. For 157 stable pooled Pacific pairs with at least six comparisons under both methods, apparent stretches occurred in 19.8% of genetically matched comparisons on average, against 7.1% under coverage matching alone. The [wider automatic search](METHOD.md#learning-the-background-of-segment-sharing) found stable sharing in 20 of 35 known pairs the combined screen missed. Only four of those 20 had enough comparisons to resolve the top 5%. The rank remains a supplementary measure.

The optional [calendar review](METHOD.md#review-dates-after-scoring) applies
birth and burial constraints after the genetic fit. It can also reassess
saved three-person comparisons. The [dated network study](../10_dated_networks/README.md)
compares review priorities with and without calendar information.

## Which divisions recur?

The [Pacific consensus](../02_pacific/adaptive/README.md#which-divisions-recur) retained five groups. The other panels retained one each under the same agreement rule.

On chromosomes held out of each fit, the Pacific hierarchy reduced the root mean squared error in predicting normalized genetic differences by **66–67%** across all markers and **47–49%** using transversions alone. The comparator used the same family exclusions and individual adjustments with one common population. [Pacific prediction errors](../02_pacific/adaptive/outputs/pacific/validation.tsv) include close relatives. The [Viking fits](outputs/viking/validation.tsv) retained one population in every rotation. The [medieval fits](outputs/medieval/validation.tsv) retained two, one and two respectively, improving prediction by less than 0.6%. Neither panel yielded a recurring subdivision by this rule. Small or continuous ancestry differences may remain.

## What happened to kinship calls?

A flag requires excess sharing on the full marker panel and on transversions, with support for both alleles. Segment support also requires stretches of sharing that meet the Viking pilot's rules. An identity check holds a pair for review. Unscored pairs contribute to neither positive nor negative counts. The [comparison table](outputs/comparison.tsv) lists every denominator. Rows overlap.

| Comparison | Pairs listed | Scored | Flagged | With segment support |
|---|---:|---:|---:|---:|
| Pacific known relatives | 129 | 128 | 93 | 90 |
| Later Guam and Saipan | 3,375 | 3,375 | 0 | 0 |
| Fiji pairs classified as unrelated in the original study | 9 | 9 | 0 | 0 |
| Pacific cross-site pairs spanning the two periods | 17,512 | 16,109 | 0 | 0 |
| Viking known relatives | 68 | 68 | 66 | 47 |
| Viking cross-site pairs with prior segment support | 5 | 5 | 2 | 2 |
| Viking background sample | 600 | 594 | 0 | 0 |
| Erfurt annotated relatives | 4 | 4 | 4 | 4 |
| Norwich published sibling pairs | 3 | 3 | 1 | 1 |

**Pacific.** The [period comparison](../02_pacific/adaptive/PERIODS.md) accounts for all 35 testable relatives missed in the pooled fit. They belong to the more distant archive category. The [read investigations](../02_pacific/adaptive/README.md#what-the-reads-showed) examine two burials at different sites on Epi, two people at the same site on Saipan and a possible Guam–Saipan connection.

**Viking.** The earlier screen flagged 13 cross-site pairs. The adaptive screen retained two with segment support and three with genome-wide evidence alone among 529,556 scored cross-site comparisons. A consequential miss is the [previously supported link between VK20 and wes056](../01_viking_age_pilot/README.md). Their adjusted deficit was 3.0% and their all-marker score was 4.37, below both thresholds. All three missing pairs from the original five with segment support fell short of the deficit rule. Here the model chose no splits, so the sensitivity loss arose from other changes to the screen. Six of the 600 background pairs contained damage-restricted samples.

**Medieval Jewish samples.** The public archive supplied 31 people from [Erfurt](https://doi.org/10.1016/j.cell.2022.11.002) and five from [Norwich](https://doi.org/10.1016/j.cub.2022.08.036) after quality and coverage selection. None of the 146 scored comparisons between sites was flagged. The panel does not include Tàrrega. All seven controls reached segment checks. Two of the three published Norwich sibling pairs triggered the identity safeguard. Their skeleton codes differ and the study identifies them as siblings. Their unusually low mismatch ratios show why the safeguard needs review. Other Norwich flags remain unresolved. With only five people, Norwich cannot supply six independent observations for a separate branch.

The [review table](outputs/review.tsv) includes all control pairs and all score triggers. The [identity table](outputs/identity.tsv) records skeletal identifiers, locations, sex, lineages and chromosome ranges, including three Viking pairs requiring identity review. This analysis establishes neither new pedigrees nor a general false positive rate. The read analyses address three selected Pacific pairs separately.

## Using the toolkit

The [genotype and read calculations](read_stats.py) and [pedigree model](pedigree_model.py) are reusable components. The [Pacific analyses](../02_pacific/adaptive/README.md) supply the study-specific inputs and tests for the inheritance simulations.

See [input formats, commands and score rules](METHOD.md) to run a new panel or reproduce all three benchmarks. The [replay record](outputs/replay.tsv) compares every pair and all eleven analysis tables per panel after rebuilding from public genotype files with only identifier, role and damage columns retained. All 639,586 pair records, including unscored pairs, matched byte for byte. The earlier studies provide the control sets, site review and comparison results. The adaptive screen can run independently of those annotations.
