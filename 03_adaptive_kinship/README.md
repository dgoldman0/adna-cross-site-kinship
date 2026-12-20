# Learning population structure while screening ancient DNA for kinship

The adaptive screen learned a broad Pacific division and several smaller groups from the genotypes alone. It recognized the sharing common to people sampled on Guam and Saipan while retaining many close relatives. It lost sensitivity to more distant relatives, including an independently supported Viking connection. **Use this mode alongside the original screen.** A negative result here gives weak evidence against distant kinship.

This is a development test on public data. The [registered design](DESIGN.md) precedes scoring. The [consensus display and additional comparisons](DIAGNOSTICS.md) follow inspection of the results. Both earlier studies retain their original methods and findings.

**The Pacific fit below pooled both periods.** The [independent refits and analysis of missed relatives](PERIODS.md) recovered 86 of the same 128 testable controls, compared with 93 when pooled. All seven additional losses occurred in the later sample. Assigning each person to their highest-weight group placed people from both periods together in four of the five pooled groups. Only four localities spanned both periods, each with just one person in the less represented period. This sample cannot establish whether the model can recover time differences independently of geography.

The [regional experiment](REGIONAL.md) adjusted ordinary sharing in 10-centimorgan intervals. It left pooled recovery at 93 of 128 and reduced later recovery from 72 to 68 of 114. When tested separately, removing the segment model's upper chromosome percentile adjustment reduced segment support between Guam and Saipan from 907 pairs to 19, and combining both changes left seven. The full screen flagged none of those pairs. The segment test still supported all nine pooled Fiji comparisons classified as unrelated.

The [Epi Island case](EPI.md) shows how a pair separated by at least 960 years could pass the segment test despite failing the full screen. The two marker panels initially agreed on 67.01 centimorgans. Removing both chromosomes where they agreed left enough evidence in different locations for the segment test to pass.

The [location experiment](LOCATION.md) counted only lengths where the marker panels agreed. Under the combined regional settings, two of six cross-period segment positives remained, including the Epi pair. Of the 93 known relatives flagged in the pooled Pacific fit, 89 retained segment support, down from 90. The Epi result still moved to different chromosomes when the direction of marker selection changed.

The [Epi capture reads](EPI_READS.md) show lower average mismatch in both sets of stretches across all nine between-person library comparisons. Yet the two men carried opposite alleles at high depth at 57 positions in the original stretches and 79 in the reverse stretches. The conflicts span 28 of 29 intervals of up to five centimorgans. Uncommon alleles showed no clear excess of sharing. The evidence weighs against a continuously shared chromosome copy across any of these stretches.

The [automatic stability check](METHOD.md#automatic-marker-stability) tests every qualifying pair under 20 reproducible marker selections. In the [five-panel benchmark](STABILITY.md), 88 of 89 known pooled Pacific pairs with screened segment evidence retained the same 12-centimorgan stretch in at least 11 selections. Neither cross-period comparison met that requirement in direct testing. One independently supported Viking comparison also fell short, while two Fiji comparisons classified as unrelated remained stable. The toolkit reports this sensitivity alongside the original genome-wide flags.

The [segment background experiment](BACKGROUND.md) matched each pair to other families with similar coverage and genetic backgrounds. For 157 stable pooled Pacific pairs with at least six comparisons under both methods, apparent stretches occurred in 19.8% of genetically matched comparisons on average, against 7.1% under coverage matching alone. The [wider automatic search](METHOD.md#learning-the-background-of-segment-sharing) found stable sharing in 20 of 35 known pairs the combined screen missed. Only four of those 20 had enough comparisons to resolve the top 5%. The rank remains a supplementary measure.

The [Saipan read analysis](SAIPAN.md) supports shared inheritance between a woman and a man buried at Anaguan. They carried no opposite homozygotes at 2,049 matched positions in a recurrent 37.05-centimorgan stretch on chromosome 2, against 39.6 expected elsewhere on that chromosome. Four more chromosomes showed very few conflicts. Parts of the longer calls on chromosomes 1 and 2 contained clusters of conflicts. A [genome-wide reconstruction and pedigree test](PEDIGREE.md) found 866 centimorgans across 18 chromosomes, consistent with first cousins or other relationships of similar closeness. Multiple ancestral connections remain possible. The first filter detected all three documented parent–child pairs, but only one fit the pedigree simulation at its own marker coverage.

A [Guam–Saipan follow-up](MARIANAS.md) found evidence of a possible family connection across 212 km. I24575 and I24607 missed the genome-wide screen in both fits but ranked first by total sharing in a separate scan of all 3,375 inter-island pairs. The read scan recovered 336 centimorgans across ten chromosomes. First cousins once removed, second cousins and several more distant connections fit the simulations. The Guam library fell short of the original sample identity requirement, so the read analysis remains exploratory.

## Which divisions recur?

Each of three rotations uses different chromosomes to propose divisions, test them and score pairs. The three Pacific fits ended with 17, 14 and 13 groups. Their broadest division agreed closely. Correlations between rotations in the weight given to placing each pair together ranged from 0.994 to 0.995 at the first split and 0.532 to 0.864 at the final branches. The finer structure depends on the chromosomes used.

![A tree above a table of mean membership weights. Guam and Saipan have different dominant branches within the same larger division.](figures/pacific.svg)

The tree summarizes splits that recur across all three rotations with at least 75% overlap on each side. Four splits meet this display rule, leaving five groups. The last split barely qualifies at 75.1%. These are groups useful for predicting genetic differences within this sample. Their number depends on the reporting threshold. Different rotations share development chromosomes, so agreement within this panel still needs testing in other samples. Each pair's score uses its own chromosome rotation's predictions.

The locations in the figure entered after fitting. The model placed most of the weight for Guam and Saipan together at the broadest split, then gave the two sets of people different weights in the next division. The eight Indonesian samples spread across several groups. The Philippines has one individual here. That person's weights cannot characterize a country. [Individual weights](outputs/pacific/consensus_memberships.tsv) and [regional sums](outputs/composition.tsv) describe this sample only.

On chromosomes held out of each fit, the Pacific hierarchy reduced the root mean squared error in predicting normalized genetic differences by **66–67%** across all markers and **47–49%** using transversions alone. The comparator used the same family exclusions and individual adjustments with one common population. [Pacific prediction errors](outputs/pacific/validation.tsv) include close relatives. The [Viking fits](outputs/viking/validation.tsv) retained one population in every rotation. The [medieval fits](outputs/medieval/validation.tsv) retained two, one and two respectively, improving prediction by less than 0.6%. Neither panel yielded a recurring subdivision by this rule. Small or continuous ancestry differences may remain.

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

**Pacific.** The [previous pooled analysis](../02_pacific/POOLED.md) flagged 3,460 cross-site pairs after site review, including every later Guam–Saipan pair. All 3,460 received scores here. None was flagged among the 36,490 cross-site pairs scored. The [six original independent-screen candidates](../02_pacific/outputs/candidates.tsv), including three subsequently classified as local, also received scores below the required thresholds. The nine Fiji comparisons come from [Feldman et al., Table S1Q](../02_pacific/outputs/pooled/fiji_review.tsv).

The smallest gap between the archive mean dates of an early and a later individual is 592 years. Setting aside the [disputed date for the Guam individual I24239](../02_pacific/outputs/pooled/date_review.tsv) leaves zero flags among 15,970 scored cross-site comparisons across periods. The screen also flagged none of the 103 scored local comparisons across periods. No dates entered the scores.

The earlier pooled screen flagged all 128 testable relatives. The adaptive screen retained all 20 testable first-degree and all 21 second-degree archive pairs, all 11 published controls from the Pacific source study, and 41 of 76 pairs in the archive's more distant 2.5d category. One further first-degree pair lacked enough shared markers. All 35 missed pairs fell short of the 5% mismatch deficit, and 30 also missed the all-marker score threshold. Lowering the deficit threshold alone could rescue at most five of them under the other score rules.

A separate check isolates part of the effect of fitting groups. With the same masked families and new score rules, a single population sent 32 of 128 known relatives to segment checks. The fitted hierarchy sent 93. Both sent zero Guam–Saipan pairs. Several changes from the older pooled method contribute to the result, including how the spread of background scores is estimated. The disappearance of the island-wide flags alone cannot establish the value of nesting.

**Viking.** The earlier screen flagged 13 cross-site pairs. The adaptive screen retained two with segment support and three with genome-wide evidence alone among 529,556 scored cross-site comparisons. A consequential miss is the [previously supported link between VK20 and wes056](../01_viking_age_pilot/README.md). Their adjusted deficit was 3.0% and their all-marker score was 4.37, below both thresholds. All three missing pairs from the original five with segment support fell short of the deficit rule. Here the model chose no splits, so the sensitivity loss arose from other changes to the screen. Six of the 600 background pairs contained damage-restricted samples.

**Medieval Jewish samples.** The public archive supplied 31 people from [Erfurt](https://doi.org/10.1016/j.cell.2022.11.002) and five from [Norwich](https://doi.org/10.1016/j.cub.2022.08.036) after quality and coverage selection. None of the 146 scored comparisons between sites was flagged. The panel does not include Tàrrega. All seven controls reached segment checks. Two of the three published Norwich sibling pairs triggered the identity safeguard. Their skeleton codes differ and the study identifies them as siblings. Their unusually low mismatch ratios show why the safeguard needs review. Other Norwich flags remain unresolved. With only five people, Norwich cannot supply six independent observations for a separate branch.

The [review table](outputs/review.tsv) includes all control pairs and all score triggers. The [identity table](outputs/identity.tsv) records skeletal identifiers, locations, sex, lineages and chromosome ranges, including three Viking pairs requiring identity review. This analysis establishes neither new pedigrees nor a general false positive rate. The read analyses address three selected Pacific pairs separately.

## Using the toolkit

See [input formats, commands and score rules](METHOD.md) to run a new panel or reproduce all three benchmarks. The [replay record](outputs/replay.tsv) compares every pair and all eleven analysis tables per panel after rebuilding from public genotype files with only identifier, role and damage columns retained. All 639,586 pair records, including unscored pairs, matched byte for byte. The earlier studies provide the control sets, site review and comparison results. The adaptive screen can run independently of those annotations.
