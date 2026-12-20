# How closely were the two people at Anaguan related?

**I24591 and I24592 shared about as much DNA as first cousins.** The woman and man buried at Anaguan on Saipan had 34 apparent shared stretches totaling 866 centimorgans (cM) across 18 autosomes. A single third-degree relationship fits the amount and distribution of sharing. Two more distant connections through different sides of the family also fit. Their [burial dates](SAIPAN.md#specimens-and-sources) come from archaeological context and leave the generation gap open.

The evidence for substantial shared inheritance is stronger than the evidence for any particular family tree. A check for inheritance through both parents favors a single recent connection, with an ambiguous result on chromosome 15. The local controls also show that our relationship model sometimes rejects a documented pedigree.

![Genetic map of the two people from Anaguan. The read scan recovers parts of all six original calls and additional stretches across the genome. Simulations for first cousins and for two fourth-degree connections cover much of the same range.](figures/pedigree.svg)

## Why the total increased

The [first read analysis](SAIPAN.md) asked whether six stretches selected by the screening method were continuous. Their combined length of 246.74 cM measured where two marker panels agreed. The new scan uses read counts to search all 22 autosomes and places boundaries without consulting those earlier calls. Of its 866 cM, 194.58 cM overlap the six stretches and 671.42 cM lie elsewhere. These lengths describe model calls on a genetic map. Their precision does not measure confidence in the endpoints.

On chromosome 2, the original 91.28 cM call separates into two stretches at 88.5–109 and 143.5–189.5 cM. The latter contains 36.98 cM of the 37.05 cM that recurred across marker selections. The longest new stretch spans 79 cM on chromosome 3. Across all [34 stretches](outputs/pedigree/segments.tsv), 36 of 60,584 confident genotype pairs carried opposite homozygotes. At high depth, six of 27,048 positions showed unanimous support for opposite alleles. Errors and uncertain endpoints remain possible. These diagnostics reuse the reads that placed the stretches.

The [sensitivity checks](outputs/pedigree/scans.tsv) changed one setting at a time. With more widely spaced markers the total fell to 838 cM. Changing the cost of starting a stretch gave 839.5–919 cM. Including all eligible local people in the frequency reference gave 905 cM. Transversions alone supplied fewer markers and identified 295 cM, of which 286.5 cM overlapped the primary calls. We simulated the transversion scan at its own marker density.

## Detection and pedigree assignment can fail at different stages

On Saipan, the first genome-wide filter passed 16 of 19 archive-listed relative pairs in the pooled Pacific fit and 14 of 19 in the later fit. All six first-degree pairs passed both times. For example, I24500 and I24507 fell below both thresholds, yet the [repeated marker selections](../../03_adaptive_kinship/outputs/stability/draws.tsv) covered 80–92 cM on chromosome 11 in 20 of 20 pooled trials and 19 of 20 later trials. Their local reconstruction gave 383.5 cM and was compatible with their recorded second- or third-degree group. The [earlier screen](../../03_adaptive_kinship/outputs/background/pairs.tsv) and the [local comparisons](outputs/pedigree/local.tsv) measure different parts of this evidence.

The reverse discrepancy also matters. Both screens flagged I24591 and I24592. Neither the [public archive roster](../outputs/pooled/roster.tsv) nor the family list in [Liu et al., Table S33](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/2022_Liu_Science_Micronesia_Supplement_OnlineTables.zip) records this pair. Their absence from those lists supports investigating the pair. It does not establish novelty. We selected this pair for its strong result and have no estimate of how often unlisted pairs would survive the same follow-up.

For a common measurement across Saipan we repeated the scan using only one archive allele per person at each position. This gave **599.5 cM** for I24591 and I24592. Among 875 comparisons across separate local family groups the median was 21.5 cM and the maximum 289 cM. The 13 controls grouped as second- or third-degree relatives ranged from 187.5 to 1,579 cM. These groups overlap and reuse people. The 875 comparisons can include unrecognized kin. Family grouping used relatedness evidence, so this contrast cannot supply an unbiased false positive rate.

### How well did the simulations fit known relatives?

For this check we counted a pair as compatible if at least one model for its recorded relationship passed the registered test. We first simulated the focal pair's single-allele marker coverage. After seeing the poor fit for parent–child pairs, we [registered a second check](DESIGN.md#saipan-follow-up-on-control-coverage-and-two-shared-copies) using each control pair's own positions and local frequency estimates.

| Recorded relationship | Pairs | Fitted at focal marker coverage | Fitted at own marker coverage |
|---|---:|---:|---:|
| Mother and son | 3 | 0 | 1 |
| Siblings | 3 | 2 | 3 |
| Second or third degree | 13 | 11 | 11 |
| Total | 19 | 13 | 15 |

The two remaining mother–son discrepancies concern the pedigree model. The scan itself found 2,822 and 2,860 cM, against [coverage-matched simulated medians](outputs/pedigree/matched.tsv) of 2,988 and 3,066.5 cM. One of these mothers appears in two controls. All 19 controls use single-allele observations, so their results do not directly validate the more informative read analysis. The grouped labels give limited evidence about distinguishing individual degrees.

## Which family histories fit?

The [primary comparison](outputs/pedigree/fits.tsv) uses four measurements. The pair had 866 cM in stretches of at least 8 cM, 801.5 cM in 27 stretches of at least 12 cM, and a maximum length of 79 cM. Five of the 31 models were compatible. They remained compatible in every sensitivity analysis with a simulated comparison. Some less informative settings admitted additional models.

| Selected model | Median total at least 8 cM | Middle 90% of totals (cM) | Median count at least 12 cM | Median longest (cM) | Joint fit |
|---|---:|---:|---:|---:|---|
| Local background alone | 21 | 0–85 | 1 | 17 | Poor |
| Aunt or uncle and niece or nephew | 1,679 | 1,377–1,972 | 41 | 119.5 | Poor |
| Direct line, three generations | 846.5 | 538–1,194 | 20 | 109.5 | Compatible |
| Half aunt or uncle and niece or nephew | 839 | 569–1,142 | 23 | 95.5 | Compatible |
| First cousins | 826.5 | 592–1,088 | 25 | 82.5 | Compatible |
| Two fourth-degree connections | 769 | 537–1,032 | 24 | 78 | Compatible |
| Fourth- and fifth-degree connections | 590 | 384–834 | 19 | 68.5 | Compatible |
| First cousins once removed | 418.5 | 241–626 | 14 | 61.5 | Poor |

The fit uses the four measurements jointly. The middle 90% range in the table describes one measurement only. Of 512 [held-out first-cousin simulations](outputs/pedigree/confusion.tsv), 477 also fit two fourth-degree connections. Of 512 generated with two fourth-degree connections, 490 also fit first cousins. A model's compatibility score measures how typical these observations are within that model. It gives no probability that the model is true.

### Could both chromosome copies help distinguish the paths?

Two connections on opposite parental sides can overlap and make both copies of a chromosome stretch identical by descent. In a [supplementary scan](outputs/pedigree/two_copy.tsv) the full marker set showed no such stretch of at least 8 cM under any of the three penalties. Transversions alone gave one exactly 8 cM long on chromosome 15. That result did not persist on the larger marker set.

In the [corresponding simulations](outputs/pedigree/two_simulated.tsv) with the local background included, the full scan detected at least one such stretch in 33.6% of first cousins, 93.2% of pairs with two fourth-degree connections and 77.6% with fourth- and fifth-degree connections. The absence of a full-panel call therefore favors a single path. These percentages depend on how we added local sharing. They do not represent odds of a particular family tree. Multiple connections on the same parental side could behave differently. We tested only the specified arrangements.

## How to reproduce the analysis

The [registered design](DESIGN.md#reconstructing-shared-stretches-and-testing-pedigrees-on-saipan) fixes the cohort, scoring rule, simulations and checks. The [source manifest](outputs/pedigree/sources.tsv) identifies the marker panel, local families, comparison labels and preceding read tables. The [alignment manifest](outputs/saipan/inputs.tsv) gives the public accessions and hashes. Each specimen has only one library. The program verifies the original identity, coverage, concordance and independent recount tables before scanning.

**Local frequencies.** Of the 43 other individuals, 29 represented different [family groups](outputs/pedigree/members.tsv) after joining recorded relatives and members of the same inferred family. Each comparison excludes the tested people's groups and uses the person with most archive markers in each remaining group. The frequency calculation requires at least 14 observed alleles including at least two of each kind. The primary read scan retained 57,284 positions after spacing markers at least 0.02 cM apart. The single-allele scan samples the existing archive calls and retains 57,896 positions. It uses the same specimens, so it is a sensitivity check.

**Likelihoods.** At each position the [observation model](../../03_adaptive_kinship/pedigree_model.py) integrates over the local frequency using a beta distribution with one half added to each allele count. With no sharing, four founder alleles give the two genotypes. With one shared copy, three founder alleles suffice. The read likelihoods use a symmetric 1% error rate and at least one passing panel read per person. For the single-allele comparison we marginalize over which copy was sampled. The two-copy diagnostic compares a common diploid genotype to the one-copy model.

The [path algorithm](../../03_adaptive_kinship/pedigree.cpp) sums site log likelihood ratios clipped to the range −3 to 3. It maximizes the score after subtracting 10 for each stretch and 0.05 per cM. It restarts at empty half-centimorgan bins and chromosome boundaries. We keep stretches of at least 8 cM after fitting the path. The [map](outputs/pedigree/maps.tsv) uses half-open intervals rounded outward at chromosome ends. The observed calls span bins containing markers, so estimated endpoints can extend past the outermost reads. Nearby markers can still be correlated.

**Pedigrees.** The [transmission simulation](outputs/pedigree/transmission.tsv) draws independent starting homologs and Poisson crossovers at one per Morgan on each autosome. It tracks founder copies at 7,065 bin centres. A full collateral relationship has a common ancestral couple. A half relationship has one common ancestor. With degree d, the two branches have d + 1 parent–child links in total for full relationships and d for half relationships. We balanced branch lengths as evenly as possible. A direct relationship spans d generations. This choice omits alternatives such as a great-aunt and great-nephew at the same degree as first cousins. Two-path models combine two full collateral relationships on opposite sides. The simulation checks the mean fraction with one or two shared copies against its expected value in every model.

**From transmission to observations.** For each model the program simulates 8,192 pairs. It samples from [128 simulated observation profiles per state](outputs/pedigree/banks.tsv) by chromosome at the measured positions and depths, then reruns the scan. Markers in a simulated profile are independent conditional on the inheritance state and sampled frequencies. To approximate additional sharing, each replicate draws one of the 875 local comparisons and adds its reconstructed stretches as another inherited copy, up to two. This approximation can miss short stretches and can count an unknown relative as background. The single-allele comparison keeps the sampled local pair's actual scores outside the simulated inheritance. Sensitivity analyses omit the extra sharing or lower the underlying read error rate to 0.3% while scoring with the original model. The [two-copy check](pedigree_checks.py) reuses the same simulated transmissions.

**Compatibility.** The [comparison program](pedigree.py) divides the four summaries by 200 cM, 200 cM, 6 stretches and 40 cM, respectively, and takes square roots. It measures Euclidean distance to the 64th nearest of 4,096 simulated reference pairs. Of another 4,096 simulations, it counts those at least as distant from that same reference. The reported tail fraction adds one to the count and denominator. A value below 5% marks a poor fit. The [control results](outputs/pedigree/controls.tsv) and [confusion counts](outputs/pedigree/confusion.tsv) assess this rule at different levels. The latter use 512 of the calibration simulations for each generating model and therefore measure separation within the simulation, without testing the realism of the model.

### Commands

Use the [Saipan public inputs and dependencies](SAIPAN.md#verification-and-reproduction) and the [background experiment](../../03_adaptive_kinship/BACKGROUND.md#reproduction) from this study directory. The simulation additionally uses a C++17 compiler. The reference environment used Python 3.13, NumPy 2.5.5, SciPy 1.18.1 and pysam 0.24.1. Exact replay of simulated numbers depends on the random number and numerical libraries. All inputs had already been downloaded. The complete analysis took 47 seconds with eight workers. Replaying with four workers reproduced all 14 tables in 73 seconds. The earlier 14 Saipan read tables also reproduced unchanged.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
map=../work/v66.p1_2M_compatibility.aadr.patch.PUB.snp
nice -n 15 python3 -B pedigree.py --snp "$map" --workers 4 --replay
python3 -B pedigree_figure.py
python3 -B -m unittest -q
python3 -B verify.py
```

For a fresh set of tables, replace `--replay` with `--out work/pedigree-copy` and use an empty directory. The standalone verifier requires only the Python standard library and checked-in results.
