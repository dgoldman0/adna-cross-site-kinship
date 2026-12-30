# Study 82. Do linked markers distinguish regional connections across family turnover?

## Population question and evidence

Two neighboring populations can have similar allele frequencies while different combinations occur on the same chromosome copy. Does that additional information help identify each population's regional partners across tens to hundreds of generations? Can part of a combination change while the association of the remaining markers with their new partners still identifies the region?

[Study 81](../81_mesoscale_pattern_affinity/README.md) added several local summaries together. It did not isolate which alleles occur together. Here the primary comparison keeps the people, sites, error draws and missing calls identical. We measure within-population associations separately, then test what survives when one member changes between samples. We expect the shortest combinations to retain the most information over long intervals. Dense phased observations should help if sparse observations obscure the signal.

The unit of inference is a simulated population network. We test whether the measurements recover known regional connections under neutral inheritance. No historical population, personal ancestry, migration direction or selected trait is inferred. We will neither add historical links nor penalize a missing link from these results.

## Histories and sample selection

Retain [Study 81's population design](../81_mesoscale_pattern_affinity/DESIGN.md#target-network), including provincial rivals, 80 adults, six provincial generations, 12 regional generations, the same mating and crossover rules, ten generations on sister branches and the random ordering of communities. An early and a middle sample match if they represent branches of the same region. The same rule defines a middle to late match. A corridor requires both connections in the same middle community. In the primary history, independent settlements and families there account for the two sides. Use the five existing layouts.

| History | True adjacent connections among 32 candidates | True corridors among 64 candidates |
|---|---:|---:|
| Turnover of families | 6 | 2 |
| Continuing settlement | 6 | 2 |
| Connections divided among middle communities | 4 | 0 |
| Related endpoints bypassing the middle | 0 | 0 |
| No connections | 0 | 0 |

Keep all five alternatives from each seed together. Compare gaps of 20, 50 and 100 generations per side, giving total spans of 40, 100 and 200 generations. Use new random streams. Fit on 384 networks, calibrate on 768 more and evaluate on 768. Repeat the 100-generation comparison with another 768 networks and the frozen fits and thresholds. Also apply these fits at that span to 768 fresh networks with just two regional generations before the split. The latter tests transport to less differentiated neighbors. Repeated histories use the same finite donor pools. Inference is conditional on these pools, the fitted models, the map and the selected sites.

Use the verified public [Study 76](../76_community_pattern_persistence/prepare.py) phased 1000 Genomes Phase 3 preparation and [Study 78](../78_ancestry_through_turnover/outputs/inputs.tsv) transversion grid, call masks and European preparation. Check their digests. Keep the [Study 81 donor split](../81_mesoscale_pattern_affinity/outputs/donors.tsv) into 122 reference people and separate fitting and evaluation pools of 91 each. Calibration uses the fitting pool. The source preparation excluded listed relatives. Require unique donor indices and unordered genotypes, sample each provincial chromosome without repeating a donor, test for duplicate simulated diploid genotypes and exclude shared parents or grandparents within settlement samples. As in Study 81, provinces may share founders. Check crossover fractions against the map and verify all sample layouts. Record any sampling redraws.

All sites are strand-unambiguous transversions. This restriction applies throughout, including the replication. Reconstruct the 776 cemetery coverage templates by exact mask match within site on the old grid. Exclude the Study 78 identity holds. Use only the binary masks, never the ancient genotypes, for these observations. Randomly assign cemetery libraries independently of ancestry, preserving paired coverage, copy choices and error draws in substitute settlements. Compare the following samples.

* Eight people per community with one random chromosome copy per typed marker and 0.5% error is the primary observation. Each middle settlement contributes four people.
* Sixteen people with the same observation process include those eight.
* For the same eight people, retain both phased copies without errors or missingness. This measures the combined benefit of complete data and phase.
* At 100 generations, draw one consistent copy per chromosome per person with the same masks and error draws as the sparse sample. This isolates consistency of copy sampling at fixed coverage. It is an idealized observation.

## One marker budget at three genetic distances

Keep the 1,710 background sites and ten reference ancestry axes of Study 81. Select 64 disjoint stretches across all 22 autosomes before simulation from the wider phased donor grid. Exclude the previous 2,801 sites. Require reference minor allele frequency of at least 5%. Within a stretch, take eight groups of three markers. Place the centers at the eight subset sums of 0.25, 0.76 and 1.96 centimorgans from the origin. Require three sites within 0.095 centimorgans of each center and take the nearest three. Scan origins in increasing 0.025-centimorgan steps, spacing accepted origins by at least 3.5 centimorgans. Sample one eligible stretch per chromosome and the balance without replacement using a fixed seed. This selects marker-rich intervals. No association with a population label enters selection.

Pair groups by changing one of the three offsets. This gives 256 windows at each distance. Each distance uses every one of the 1,536 markers exactly once in the pairing. The possible cross-group separations in centimorgans are 0.06–0.44, 0.57–0.95 and 1.77–2.15. Different pairings change the local haplotypes available. A distance trend alone cannot identify a causal effect of recombination.

Within each three-marker group choose the most strongly correlated pair by absolute correlation on the 244 reference copies, with map order breaking ties. Orient the second to agree in sign with the first. Either can accompany the remaining anchor. Each two-group window therefore defines four overlapping four-marker configurations. Allow a substitution on the left between early and middle, then on the right between middle and late. Compare both directions of each swap. Each step retains three markers. These are specified alternatives for reading an evolving population. The transmission model neither forces a substitution nor certifies that one occurred.

## What the scores use

Use the same marginal baseline for all three distances. Compare community marker frequencies standardized on the reference people, separately for background and focal sites. Include coverage, ancestry axes, dot products, distances and contrasts relative to competing communities as in Study 81. No hidden population or family label enters any measurement.

For a block with anchor A and alternatives B and C, code observed alleles as ±1. Form the five values A, B, C, AB and AC. Across paired blocks measure the sample covariance of each left and right value in a community. Use at least three jointly observed rows. A row is a known chromosome copy for phased data or an observed person for sparse samples. In the latter, the association can reflect the mixture of settlements and sampling of different copies. It cannot establish physical phase. The 25 comparisons include nine two-marker associations and 16 involving three or four markers. The higher terms can carry lower-order information. Treat them as summaries of the joint distribution. Report eligible support for each order. Restrict every comparison to shared measurable terms, give no positive credit to unsupported terms and count missing support.

Compare covariances between populations by their mean product and its contrast to contemporaneous rivals. Measure within-block covariance first. Next compare the same cross-block terms, separating two-marker from higher-order terms. Finally compare the terms involving a replaced marker with their corresponding terms after replacement. Keep the opposite block fixed. Retain the same number of predictors per distance. Compare these nested models.

| Model | Information added |
|---|---|
| Sites | Individual marker frequencies and shared controls |
| Blocks | Three within-block pairs per group |
| Pairs | All fixed cross-block two-marker terms |
| Fixed | Fixed three- and four-marker terms |
| Changing | Comparisons with a replaced member |
| Each distance separately | All terms from one distance added to Blocks |
| Shuffled | Recompute all associations after shuffling observed alleles independently within community and marker, keeping each missing cell and frequency fixed |
| Phase control | On complete phased data randomly exchange the two copies independently at each marker within person, retaining every diploid genotype |

[Study 73](../73_regional_lineage_markers/README.md) reported 452 regionally enriched haplotypes. The input inventory shows 449 distinct clusters, 54 with at least two sites both aligned and variable in the reference sample. In a separate comparison use those clusters once each. Compare the same background plus their individual marker frequencies with the addition of all within-cluster pair covariances. Tabulate full and partial alignment. This measures usable information at these sites in the European donor experiment. It cannot validate the identities or historical paths of the original haplotypes.

## Scoring and decisions

Fit the Discovery ridge logistic model with penalty one on all adjacent edges of all layouts, weighting each layout equally with total weight one per layout per seed. Score each corridor by its weaker edge, a rule examined in Study 81. Calibrate separately for each method, view, gap and target. Use the 750th smallest of 768 maxima over all false candidates across the five histories per calibration seed. Accept only strictly higher scores. This targets about 2.5% of seeds with any false call and gives a margin against the 5% evaluation limit. Retain counts of all candidates, calls and errors by history. Report both the unconditional search and ranking given a connected middle, with fractional credit for ties. Also compare the true adjacent partner with the other candidate from the same province.

The **primary outcome** is recovery of true turnover corridors across 100 generations with eight sparse observations. Compare Changing against Sites. Require at least five percentage points of additional recovery, a positive lower paired 95% limit and at most 5% of evaluation seeds with any false corridor in either method. Require a positive gain on the repeat and evidence beyond Shuffled. To attribute an advantage to changing membership, require a positive lower limit against Fixed as well. Compare Blocks against Sites, Fixed against Pairs and each distance against Blocks to locate the source of any improvement. Treat these and all other settings as diagnostic. No search across settings can substitute for the primary test.

Resample entire calibration seeds and evaluation seeds separately with paired indices across methods, at least 4,000 times. Recalculate cutoffs on each draw. Keep the fit fixed. Report uncertainty on recovery differences and the effect of recalibration. If the upper bound excludes five points, limit the conclusion to this observation model and comparison. Otherwise distinguish insufficient precision from evidence against a useful gain. Flag saturated comparisons. A forced choice cannot validate discovery when the existence of a connection is unknown.

Before interpretation, check an artificial positive control with equal marker frequencies and regional four-marker associations. Replace the specified member between epochs, compare the correct and wrong partners under fixed and changing definitions and show what survives missingness. Require above 90% correct four-way partner ranking under ideal observation for the changing rule. Also check null rankings with random labels or coverage alone, agreement of the covariance computation with direct arithmetic, invariance of the marginal data under shuffling, and repeatability across worker counts. A sensitivity failure limits the corresponding negative interpretation. No absent network call is evidence of population isolation.
