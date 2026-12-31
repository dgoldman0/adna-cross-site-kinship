# Study 89. Can different mini-Ys connect people across time?

**A mini-Y's peak region leaves out useful demographic information.** For 64 later people, we asked which of two earlier people was genetically closer. Using only the regional labels of their mini-Ys gave 63.34% accuracy. Using the distributions of those same mini-Ys across places and periods gave **71.51%**. Within the same broad region, accuracy was 52.67% among the 22 people we could test.

The [registered comparison](DESIGN.md) asked how much the full histories added to a model that already included ancestry, individual variants, mini-Y counts and peak regions. Accuracy rose from **87.49% to 87.52%**, a gain of **0.029 percentage points**. We had specified a minimum gain of one percentage point. Reassigning the histories among mini-Ys with the same peak region produced a gain at least as large in 210 of 999 trials (one-sided p = 0.211).

[Ranking results](outputs/rankings.tsv) · [Decision](outputs/decision.tsv) · [Who contributed](participation.tsv) · [Reproduction](REPRODUCE.md)

## What information can survive a change of markers?

A mini-Y here is a particular combination of alleles at nearby positions on one autosome. The [93 mini-Ys](outputs/states.tsv) occupy **92 local intervals on 21 chromosomes**, with 3 to 20 positions in each definition. One interval on chromosome 15 has two qualifying combinations. Neither reached the carrier threshold in the evaluation sample. A person can carry several of these local patterns. Their inheritance follows the autosomes, so neither the name nor the regional label identifies a paternal line.

The [Genetic Pattern Atlas recurrence test](https://github.com/dgoldman0/genetic-pattern-atlas/blob/66d36809d738dd8242b968e36300d8153ad9a26f/audits/MINI_Y_FORMATION.md) counted 80 triples in both samples, against 80.53 expected after preserving each person's mini-Y count. That comparison required the same three patterns in each sample. Two completely different sets could still be frequent among the same historical populations.

We therefore asked a question about **people**. Suppose a later burial and two earlier burials each yielded several mini-Ys. The later person has no detected mini-Y in common with either earlier person. If one earlier person's mini-Ys have a more similar history of occurrence, does that person also resemble the later person more closely at other markers?

In the [direct comparison of the two descriptions](labels.tsv), the peak labels tied for 29.37% of the weighted choices. For 53 later people we could restrict the candidates so that **neither earlier person even shared a peak region with the later one**. The labels then tied on every choice. The full profiles still identified the genetically closer person with 65.61% accuracy. This descriptive comparison shows what the labels omit. The stronger genetic baseline reached 83.57% on those same choices.

## What a regional label leaves out

The [public sample BLSM27S](outputs/roster.tsv) from Banla Mountain in Liaoning, China, had ten calls across eight chromosomes. Five patterns peaked in East or Southeast Asia, three in the Americas and two in Oceania, the Pacific or island Southeast Asia. In the earlier Atlas analysis, this one person accounted for 104 of the 284 observations of triples in the evaluation sample.

The full distributions reveal overlap that the three labels obscure. Consider the chromosome 2 pattern labeled Americas and the chromosome 7 pattern labeled Oceania, Pacific and island Southeast Asia. When we estimated their histories at other sites, **both gave their greatest weight to China before year −3000**. Of 36 people sampled there in that period, 19 had some observations at the chromosome 2 pattern and 21 at the chromosome 7 pattern. Two and six, respectively, met the strict carrier rule.

![Weights in five sampled periods in China for the ten mini-Ys of BLSM27S, grouped by their original regional labels.](figures/liaoning.png)

[Full-size figure](figures/liaoning.pdf) · [Support for each pattern](outputs/histories.tsv) · [Leading places and periods for each person](outputs/profiles.tsv)

Across all 96 country and period combinations, the three highest weights for this person were in China. In descending order they covered years −3000 to −1001 (8.53%), −1000 to −1 (6.91%) and before −3000 (6.24%). The first two periods **postdate** the person's estimated birth interval of −3650 to −3050. The observations can describe how widely the patterns occur in the archive. They cannot establish migration from any of the labeled regions. The weights depend partly on sampling and have no interpretation as ancestry percentages.

We chose this example because its unusually large number of triples was already known. Only four earlier people qualified for comparison with BLSM27S, one short of the required five. BLSM27S did enter as an earlier candidate for 39 later people. Omitting the entire site left a gain of 0.044 percentage points.

## How we checked the prediction

We reconstructed the [Atlas calls](outputs/roster.tsv) for 8,586 people from separate groups of recorded relatives. A call required at least half the positions, two observed minor alleles and an estimated carrier probability of at least 0.80. The observations matched the archived census, including the 6,115 people without any qualifying call. The 93 patterns had qualified without using the 587 evaluation people. The prior Atlas studies had already examined this sample.

We reserved all evaluation sites, excluded 2,552 discovery people from the new estimates and divided the remaining sites between two tasks. We estimated each pattern's distribution from **3,801 people at 1,514 sites** and fitted the ranking models on **5,938 pairs** from a separate group of 1,646 people at 746 sites. The original Atlas models for calling local patterns used the full catalog before this subdivision.

For each pattern we estimated its frequency by place and period in the first group. We drew sparse estimates toward the pooled frequency and gave larger samples more weight. We then averaged the distributions of a person's detected mini-Ys, giving each represented chromosome equal weight. Similarity increases when two profiles give weight to the same places and periods. We used both countries and broad regions. Neither person's actual location entered the genetic prediction. The history estimates can use periods later than either person, so this is a retrospective comparison.

To check genetic similarity, we removed the 92 intervals and two centimorgans on either side from the background and outcome markers. We used odd chromosomes to predict affinity on even chromosomes, then reversed the roles. The outcome measured agreement relative to reference allele frequencies at [28,533 common transversions on odd chromosomes and 28,688 on even chromosomes](outputs/markers.tsv), using only positions observed in both people. Both sets required at least 2,000 joint observations. The profiles could draw on mini-Ys on either set of chromosomes.

| [Evaluation sample](outputs/flow.tsv) | People or pairs remaining |
|---|---:|
| At least one mini-Y | 208 of 587 people |
| Mini-Ys on at least two chromosomes | 80 people |
| Known site and dates | 73 people |
| Different sites | 2,621 pairs |
| At least 500 years between the closest possible birth dates | 1,866 pairs |
| No common mini-Y call and adequate markers on both chromosome sets | 1,603 pairs |
| At least five earlier candidates from at least three sites | 64 later people at 57 sites |

For each later person we compared every two earlier candidates from different sites. In total, 51 earlier people from 47 sites contributed to 23,481 orderings in each chromosome direction. Prediction ties received half credit. We averaged accuracy within each later person, then within each later site, then across sites and the two chromosome directions. The same people contribute repeatedly, so the number of orderings greatly exceeds the number of independent observations.

![Six ranking accuracies and the distribution of gains after 999 reassignments of histories among mini-Ys with the same peak region.](figures/ranking.png)

[Full-size figure](figures/ranking.pdf) · [Pair predictions](outputs/pairs.tsv) · [Results for each later person](outputs/queries.tsv) · [Reassignments](outputs/permutations.tsv)

The ancestry model included genetic affinity, ancestry coordinates, assay, coverage, marker overlap and the time gap. We added individual variants' geographic and temporal distributions, shared alleles, counts and frequencies, then the similarity of the two people's peak-region labels. Against this baseline, the full histories changed accuracy by −0.046 percentage points with odd chromosomes as predictors and +0.104 points with even chromosomes as predictors. Pooling the mini-Y histories over time gave 87.48% accuracy.

The ancestry comparison exceeded chance and the study met the minimum sample requirements. The gain fell short of the size and permutation criteria, and [leaving out one site at a time](outputs/omit_site.tsv) gave changes from −0.038 to +0.081 percentage points. Two of 66 omissions reversed the gain. The shuffles kept the calls, individual counts, peak labels, background and outcomes fixed and refitted the model each time. Patterns with the same peak can still differ in frequency and measurement quality, which limits the interpretation of the permutation probability.

## What happens when the comparisons get harder?

| Comparison | Later people | Profiles alone | Full baseline | With profiles | Gain in percentage points |
|---|---:|---:|---:|---:|---:|
| Primary | 64 | 71.51% | 87.49% | 87.52% | +0.029 |
| Good measurements at each other's patterns | 51 | 69.49% | 86.66% | 86.71% | +0.043 |
| No peak region in common with the later person | 53 | 65.61% | 83.57% | 83.71% | +0.139 |
| All three people in the same broad region | 22 | 52.67% | 70.69% | 71.00% | +0.310 |
| Allow one or more chromosomes per person | 180 | 68.89% | 83.27% | 83.31% | +0.044 |
| Predict the same modern country of burial | 28 | 75.16% | 83.88% | 83.66% | −0.225 |

The [secondary comparisons](outputs/rankings.tsv) are descriptive. Gains use unrounded scores. In the primary sample, a missing call could reflect poor coverage. We therefore required each person to have measurements at half or more of the positions in each pattern detected in the other person, with zero minor alleles observed there and carrier probability at most 0.05. This left 639 pairs and the gain remained small. Allowing a single chromosome required a separate fit and yielded 13,311 pairs. For the country check, the same genetic predictions ranked a candidate from the later person's country against one from a different country.

The within-region result rests on 398 orderings. Its gain changed sign between chromosome directions. These data give little reason to use the full profiles to choose among similar candidates when the baseline evidence is available. They leave open finer population histories, the causes of high mini-Y counts and the value of well-measured patterns in more densely sampled places and periods. No individual ancestry path, family relationship or absence of descent follows from these rankings.
