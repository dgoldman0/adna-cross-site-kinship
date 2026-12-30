# Study 77. Does a nested pattern improve ancestry estimates?

[Results and limits](README.md) · [Series methods](../PATTERN_METHODS.md)

## Original design

Two people can have similar genome-wide ancestry scores and carry different combinations of the same local states. Can the arrangement of those states predict which historical samples their DNA resembles on chromosomes excluded from the prediction? A gain for a smaller group inside a larger one would give the project a reason to preserve that distinction.

## The comparison

The [Atlas identity study](../PATTERN_ANCESTRY.md#atlas-evidence) found that the four states on chromosomes 5, 6, 7 and 12 reduced adjusted error by 2.21% when predicting one member from the other three. The enclosing sixteen-member group lost its adjusted advantage. Substituting ancestry-matched predictors preserved most of the larger group's unadjusted gain. Those tests predicted the pattern's own members. Here we measure genetic affinity on different chromosomes.

Fix the four-member definition `hpat_a23560e85d63`, its sixteen-member parent `hpat_e7a7b55f1bc9` and the remaining twelve states by exact Atlas identity. Keep the [common protocol](../PATTERN_ANCESTRY.md#common-protocol). Use the [earlier seven-versus-nine split](../PATTERN_ANCESTRY.md#atlas-evidence) as a secondary partition. Test the early West Eurasian trio on chromosomes 8, 13 and 22 and its larger Carpathian group `hpat_685c92bd9ef3` separately as exploratory cases with their own chromosome exclusions. Their previous assessment and sparse support preclude independent discovery claims.

## Measure affinity at two scales

Use [Study 73's region definitions](../73_regional_lineage_markers/classify_lineage_markers.py) for Europe and the Pontic Steppe versus East and Southeast Asia, excluding cases assigned to Europe solely by the code's fallback rule. Within Europe use [Study 72's two geographic anchors](../72_ancient_migration_links/calibrate_migration.py). Compare samples within 250 km of 56° N, 12.5° E near the Danish and Swedish coasts with those within 250 km of 47.5° N, 19° E in the Carpathian Basin. Compare people dated to years 0–999 in two 500-year bins using curated birth intervals wholly inside one bin. Score the broad contrast among samples from the two broad regions and the finer contrast among European samples. Also compare both predictions on the same European test people. The reference regions locate samples. A closer genetic match cannot name an ancestral people.

Before scoring, count independent source components, sites and callable markers by period. Estimate source frequencies on catalog representatives outside evaluation sites. Require at least 20 independent components across three sites per source and period. For each training site exclude that site and its neighbors within 25 km from both frequency profiles when deriving its training outcomes. Use only bins with at least ten evaluation sites and 40 independent test components in the target pool. Otherwise report a coverage limit. Test on `fit` sites held out in their entirety, grouping nearby sites within 25 km before splitting. Use the same eligible people in every model. Set the site groups by connecting sites within 25 km and treating each connected group as one unit.

For the main pattern, chromosomes **8, 13, 17, 19, 20 and 21** contain none of its sixteen states. Reserve all six for measurement. On each chromosome take one common transversion per two-centimorgan bin, choosing the best observed in the reference sample and breaking ties by physical position. Require reference minor allele frequency of at least 5% and measurements in at least ten source components per side at each marker. Let `p` and `q` denote the two source frequencies and `x` a test person's observed allele fraction. Use the projection

`sum((x − (p + q)/2) × (p − q)) / sum((p − q)²)`

over observed markers. Require 200 markers across at least four reserved chromosomes and a nonzero denominator. Quantify measurement reliability by repeating on alternating reserved chromosomes. Report this signed affinity without converting it to a mixture proportion. Freeze all source labels, masks and predictors before opening evaluation affinities.

## Separate the effects of ancestry, components and grouping

Fit ridge regressions on discovery sites. Standardize on training observations and choose the penalty from 0.1, 1, 10 or 100 by leaving out whole training sites. Use date bin, assay and call fraction on predictor chromosomes in every model. Construct ten ancestry axes on the reference sample from the 16 predictor chromosomes outside the focal intervals and a two-centimorgan buffer. Include squared ancestry scores. The six reserved chromosomes supply outcomes only. Tuning may use training outcomes. Keep evaluation outcomes sealed until all predictions are fixed.

| Model | Information added to the ancestry baseline |
|---|---|
| Individual markers | Additive allele measurements on the same focal markers |
| Local states | Individual markers plus the sixteen estimated carrier probabilities and observation masks |
| Whole pattern | Local states plus the average product over all observed pairs of centered probabilities |
| Nested pattern | Whole pattern plus separate averages for the six pairs inside the quartet, the remaining twelve members' internal pairs and pairs crossing the boundary |
| Unrestricted interactions | Local states plus every individual two-member product, with the same penalty search |

Require three measured quartet members and six of the other twelve. Compute products over observed pairs only. Use training means for other missing predictors with explicit missingness indicators. Compare equally site-weighted mean squared prediction error. Retain negative gains. Compare against the strongest baseline selected on training sites. Specifically report the difference from the whole pattern and the unrestricted model. Remove the quartet, then remove the other twelve instead, keeping the test people fixed. On the common European test sample compare how much each removal increases relative error on the fine and broad tasks. Claim finer resolution specific to the quartet only if its removal costs more on the fine task and the difference survives the same paired controls. Report fits with the focal markers and groups but without the ancestry axes to measure the broad signal that adjustment removes.

A second control substitutes groups of four drawn from the same sixteen. Enumerate all 1,819 alternatives. Report where the actual quartet ranks and repeat among those matched within ten percentage points in mean training carrier frequency and callability. Require at least 20 matched sets for a claim specific to that quartet. Repeat after exchanging focal markers, their states and their masks together independently by chromosome among families within site, period, assay and quintile of the first ancestry axis. Keep outcomes and background scores fixed. Repeat with ancestry-matched replacement states from the same chromosomes as in the Atlas. Record how many observations could move. If too few exchanges can change the result, report insufficient information.

## Decision

The primary outcome is the reduction in error for the **within-Europe** comparison on held-out sites. Require at least 1% relative improvement over the strongest baseline, a positive lower 95% bound from 10,000 paired site-cluster resamples and a one-sided whole-search probability ≤0.05 against 999 stratified exchanges. Repeat model selection in every control. Require performance above the 95th percentile of matched quartets and a positive gain after leaving out each contributing site. Report the broad contrast separately. Correct simultaneous claims across contrasts by the maximum standardized gain.

First check the procedure on simulated ancestral mixtures with ordinary inheritance, frequency differences alone, known within-group associations and a deliberate assay imbalance. Match actual sample sizes. Use 512 independent runs per condition. Estimate power at 1%, 2% and 5% true error reductions by adding a standardized quartet effect to the simulated target with independent noise calibrated on separate draws. Require at most 5% false advantages under zero gain. Report the smallest effect at which the full decision reaches 80% power. A failure at lower power leaves effects of that size unresolved.

Report per-site errors, calibration by coverage, source stability, subgroup ranks, controls and eligible denominators. Finer geographic prediction alone cannot date the underlying separation.

## A separate test of time depth

In the [Study 78 simulator](../78_ancestry_through_turnover/DESIGN.md) fix 20 generations of reproduction and introduce five parents from the other source once, 5, 10 or 20 generations before sampling. Match founder pools, present-day masks and realized source fractions within two percentage points. Withhold the dates and any earlier samples. Compare the models above on mean absolute error in generations using separate training and evaluation histories. Include a baseline with local haplotype lengths and one with the exact source fraction. Randomize the contact times within matched sets as a control. Report the improvement separately for the four and sixteen members. This exploratory test concerns the recency of simulated contact. It supplies no date for a population split or an ancient pattern.

## Execution after the sample census

The sample census used marker availability and reference allele frequencies without test outcomes. Europe requires a European or western Eurasian source panel or an explicit European country from Study 73 in addition to the region code. Include the Slavic period panel. Reserve eligible fit sites and their connected 25 km neighbors. Keep ambiguous-strand markers out of all tests. Before opening the reserved affinities, check detection power with the effect and direction supplied to an oracle under independent normal residuals. Its residualized quartet predictor has unit variance. With known nuisance parameters this gives the most powerful one-sided test for the specified mean shift at fixed type I error. If even this test has power below 80% at all three effect sizes, keep the reserved outcomes sealed. Report the sample size needed in that favorable model, the simulated detection rates, and dependence on the assumptions. The oracle bound is specific to this calibration model. It cannot bound every possible source of historical variation.

The evaluation count of 46 gave only 46.5% power at a five-percent effect in the favorable calibration. Retain the reserved outcomes untouched. As a separate descriptive diagnostic, compute site-deletion errors **within the discovery sample** in the one supported bin. Remove the held sites throughout. Use catalog representatives to estimate all template weights, reference representatives for ancestry axes, and all 1,820 partitions of the 16 states for comparison. Use unambiguous transversions. Compute the affinity outcome outside each sample's own site group. Report tuning errors, rank and site stability. All comparisons reuse discovery observations in the common transforms and penalty selection. They cannot qualify a pattern, so leave the confirmatory searches and exchanges closed.
