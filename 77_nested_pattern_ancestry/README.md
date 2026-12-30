# Study 77. Does a subgroup of a genetic pattern improve ancestry prediction?

**The four states on chromosomes 5, 6, 7 and 12 gave no practical advantage in the discovery data.** We tried to predict genetic similarity to two European reference groups using chromosomes outside the pattern to measure the outcome. Adding the pattern and its internal grouping to individual allele measurements and their coverage indicators increased mean squared error by 1.53%. Of the 1,819 alternative four-member groups inside the same sixteen, 1,629 gave smaller errors than the proposed quartet. These are internal tuning results. The reserved test remains underpowered.

![Distribution of percentage increases in discovery prediction error for 1,820 quartets. The proposed quartet ranked 1,630th.](figures/results.png)

## Measuring ancestry on separate chromosomes

The earlier [Atlas result](../PATTERN_ANCESTRY.md#atlas-evidence) concerned how well the members predicted one another. Our outcome measured similarity on chromosomes 8, 13, 17, 19, 20 and 21. Positive values favored the northern reference near the Danish and Swedish coasts, negative values the Carpathian reference. The measure is a signed projection. Its magnitude does not estimate an ancestry percentage.

Only the European comparison in 500–999 CE passed the initial sample floors. It supplied 33 northern and 27 Carpathian reference components at six and seven site groups. Of 186 European discovery representatives, 115 in 59 site groups met the measurement rules. The outcome used up to 352 common markers. Even and odd positions in the six-chromosome list gave two measurements with a correlation of just 0.108. That weak agreement limits what the test can tell us about fine ancestry. [Coverage by interval](outputs/eligibility.tsv) · [Training data summary](outputs/training.tsv) · [Reserved marker grid](outputs/reserved.tsv)

## A check on what the model learned

We used ten ancestry axes, their squares, assay type and coverage as the background. Each model used the same people. The estimates below average the errors of site groups equally. The regressions omitted each group in turn, with template fitting, standardization and penalty selection shared within the discovery sample. The outcome for each person omitted that person's site group from both source profiles. A group name in the [error table](outputs/site_errors.tsv) is the lexical representative of connected sites within 25 km across the archive.

| Predictors added to the background | Mean squared error |
|---|---:|
| None | 0.040199 |
| Which focal markers were observed | 0.035966 |
| Measured alleles with mean imputation, without observation indicators | 0.041347 |
| Alleles and observation indicators | 0.034449 |
| Also the sixteen state probabilities | 0.035085 |
| Also the average interaction across the whole pattern | 0.035008 |
| Also the quartet, remainder and cross-group interactions | 0.034977 |
| All separate pair interactions added to the local states | 0.035407 |

Coverage indicators alone reduced error by 10.53% relative to the background. Alleles and indicators together reduced it by 14.30%. Consequently, the difference between background and pattern models can be misleading about genetic structure. Splitting the whole pattern did improve on the single pooled interaction by about 0.09%, but every [four-member partition](outputs/quartets.tsv) trailed alleles with coverage indicators. All 1,819 alternatives fell within the ten-point frequency and callability tolerances. Masking the regions flagged in Study 73 would remove all four quartet members from the regional sensitivity test. Overlap with a flagged interval does not classify the entire local state as ancient or structural. [Model comparisons](outputs/tuning.tsv)

## What remains unresolved

The reserved set contained 46 people from 15 groups. Including every reported family connection reduced that to 31, below the floor of 40. In the more favorable set of 46, a test given the true standardized effect, its direction and the nuisance response would have 16.8%, 25.0% and 46.5% power for 1%, 2% and 5% reductions in error with independent normal residuals. At 5% it would require at least 118 independent people to reach 80% power. The [512 simulations per condition](outputs/power.tsv) check that specific model. These numbers do not estimate the power of a fully trained historical predictor. The oracle test has nominal 5% false detections, with 23–31 in 512 simulated null trials across the four conditions.

We kept the held-out affinities closed. There was no confirmatory permutation search, external validation or inference about broad versus fine ancestry. In the earlier European bin only one northern source component remained. The broader comparison had just five or six eastern source components in either bin. The West Eurasian exploratory pattern received a coverage count only.

## Could the quartet date contact?

In a separate simulation we introduced five incoming parents once, 5, 10 or 20 generations before the final sample. All communities reproduced for 20 generations. We matched trios of histories to within two percentage points in realized ancestry contribution. Of 512 potential evaluation trios, 510 matched. The pooled estimates of mean absolute error were 5.58 generations for the ancestry baseline, 6.33 for the whole-pattern model and 6.34 for the nested model. A constant guess of ten generations has an error of five generations in these balanced sets. The observed-marker models did poorly even against that simple benchmark.

Supplying the true ancestry fraction and mean ancestry tract length reduced the error to 2.17 generations. This comparison used the simulator's founder records. It cannot be interpreted as accuracy achievable in ancient data. With those same records the whole and nested models had errors of 2.54 and 2.54 generations. [Timing comparisons and shuffled dates](outputs/recency.tsv) · [Matched predictions](outputs/age_predictions.tsv) · [Design](DESIGN.md) · [Reproduction](../PATTERN_METHODS.md)
