# Study 18. What does a fourth relative add?

At Mödling, Austria, adding a fourth relative corrected **five of 41**
relationship classifications when we used only transversions, a subset of
markers less susceptible to common ancient DNA damage. With all markers the
three-person calculation already agreed with the recorded degree in every
case. Adding a fourth person introduced one disagreement, and that result
survived the omission of every autosome in turn.

The exact calculation passed its numerical checks. The gain in relationship
accuracy fell short of the [registered criteria](DESIGN.md). Retain the
four-person comparison as a research diagnostic. The existing network
and ranking rules remain unchanged.

[Source comparisons](outputs/source.tsv) · [Individual results](outputs/assessment.tsv) ·
[Decision tests](outputs/decisions.tsv) · [Reproduction](REPRODUCE.md)

A [separate test with up to six people](extension/README.md) followed
350 simulated trios in which both half siblings and grandparent–grandchild
fit the all-marker evidence. The correct relationship stood alone in
106 cases with four people, 192 with five and 228 with six. Four of the
six-person fits left a single wrong answer. The published Mödling
classifications allow us to check second degree but leave the distinction
between these relationships open.

A [marker calibration](transversions/README.md) on the same 1,024
simulated families found that the order of two filters affected accuracy.
Selecting transversions before spacing the positions kept about three
times as many usable markers. With six observed people the correct
relationship stood alone in 807 families, compared with 632 under the
original order. Wrong single answers increased from six to nine.
In the [recorded-family comparison](transversions/validation/README.md),
the revised order improved agreement most at three and four people.
At six it preserved all 24 positive labels and introduced one
disagreement among seven background comparisons. The [published family](transversions/validation/README.md#one-family-with-two-paths-of-descent)
behind that disagreement also accounts for one of the 24 labels. The
authors proposed two children with the same mother and fathers who
were brothers. Our model cannot represent both relationships at once.

The [joint pedigree command](../03_adaptive_kinship/joint/README.md)
uses Genetic Kinship for new observations. The [package replay](transversions/validation/REPRODUCE.md#check-the-current-implementation)
reproduced the revised transversion and all-marker fits for all 53 targets.
The original measurement code remains here for the registered studies.
Use `--path` to compare the original trio with larger groups on a supplied
chain of parent–child links. The scores describe alternatives within the
simple model and require independent review.

## A grandmother, two sons and a granddaughter

The [earlier three-person study](../08_joint_pedigrees/moedling/README.md)
identified a grandmother (MGS055), her son (MGS060) and his daughter (MGS080).
A second son of the grandmother, MGS230, supplies a fourth observation.
The public archive lists the two men as brothers. KIN and BREADR in
[Wang et al., Table S4](https://doi.org/10.1038/s41586-024-08418-5)
support first-degree kinship between them and second-degree kinship
between the granddaughter and grandmother.

We gave the calculation just a path of parent–child links, with every
direction hidden. From the granddaughter the path passed through her
father and grandmother to the other son. We asked how the first and third
people were related. For the [twelve possible histories in this test](outputs/histories.tsv),
the endpoints could be full siblings, half siblings, grandparent and
grandchild, or the two parents of the intervening person.

The first three people's DNA left five histories tied for first on both
marker sets. They all implied a grandparent and grandchild. Half siblings
also fell within the two-unit log likelihood margin. When the second son's
DNA entered the calculation, only the recorded three-generation family
remained within that margin on either marker set. The model placed him
as the girl's paternal uncle. Of 37,714 positions available for comparison,
6,144 had calls for all four people. The remainder still contributed where
two or three people had data.

This example illustrates a gain in the **specific family structure** that
a test of degree alone would miss. Other second-degree comparisons lack
equally clear directional evidence.

## How often did the fourth person help?

We found [228 ordered paths](outputs/paths.tsv) of three qualifying
parent–child links among the 375 people in the earlier roster. After
checking labels and selecting one path per target pair, 53 remained.
All passed the [identity checks](outputs/identity.tsv). The 41 documented
positive comparisons involved 18 sibling pairs and 23 second-degree pairs.
A separate group of 12 comparisons had no recorded close relationship
between the endpoints. All three views placed these endpoints as the two
parents of the intervening person on both marker sets. Lack of a recorded
connection cannot establish that those parents had no shared ancestry.

| DNA available to the model | Recorded degrees recovered with all markers | With transversions only |
|---|---:|---:|
| Target pair | 41 of 41 | 36 of 41 |
| Pair and intervening relative | 41 of 41 | 36 of 41 |
| All four people | 40 of 41 | 41 of 41 |

The [paired comparisons](outputs/agreement.tsv) use the same ordered map
within a quartet. All-marker and transversion results share observations.
The 53 targets involved 64 people in eight connected groups of parent–child
links. One group contributed 25 of the 41 positive comparisons and four of
the five transversion improvements. All three methods agreed with the
reference on both marker sets when we retained just one high-coverage
comparison per group. The previously published classifications also draw
on genetic data from these people. The experiment measures agreement given
three selected links. It cannot estimate discovery rates in new families.

### A stable disagreement

For MGS039 and MGS253 the archive and both published methods favor second
degree. With MGS053 between them and MGS067 as the fourth person, the
all-marker fit favored full siblings by 21.50 natural log likelihood units
over the best second-degree history. It retained that preference in all
22 chromosome omissions. Transversions favored second degree in all 22.
The two marker sets therefore disagreed even under strong internal stability.
The [source table](outputs/source.tsv) also records no close link between
MGS053 and MGS067. A joint history has to account for all of these people,
including the possibility that a given link or a model assumption is wrong.

We registered a [supplementary check](alternatives/DESIGN.md) after seeing
that disagreement. We fixed the first three people, the outside reference
and the map of positions observed in at least two of the three. We then
added each eligible fourth relative separately. This map differs from
the primary one because D has no influence on site selection.

| Fourth person with MGS039, MGS053 and MGS253 | Preferred relationship of MGS039 and MGS253, all markers | Transversions |
|---|---|---|
| MGS067, the primary choice | Full siblings | Second degree |
| MGS079 | Second degree | Full siblings |
| MGS245 | Second degree | Full siblings |

Across the [25 trios with alternative relatives](alternatives/outputs/sensitivity.tsv),
the top classification changed in two on all markers and three on
transversions. One of 91 possible four-person fits across all 53 trios
was [held](alternatives/outputs/identity.tsv) because a pair lacked calls
in common on an autosome. A change of fourth person can reveal a conflict.
Choosing the person who gives the expected answer would bias the test.

## What the simulations could distinguish

We simulated 64 families under each of twelve histories, using the map and
missing observations of the best-covered eligible path. Each family supplied
all three views. Here the exact simulated relationship was known, so the
[route comparison](outputs/recovery.tsv) could distinguish grandparents
from half siblings. Balanced accuracy gives the four relationship categories
equal weight.

| Markers | Pair | Trio | Four people |
|---|---:|---:|---:|
| All | 92.3% | 92.0% | 94.1% |
| Transversions | 83.6% | 83.9% | 86.6% |
| Every tenth position | 79.5% | 80.3% | 82.6% |

The [all-marker increase](outputs/balanced.tsv) from three to four people
was 2.07 percentage points. The registered minimum was five. Correct
grandparent classifications rose from 280 to 304 of 320, while half-sibling
classifications rose from 103 to 104 of 128. On transversions the corresponding
counts went from 211 to 254 and from 89 down to 86. All four categories
contribute to the aggregate even when they move in opposite directions.

When the fourth person belonged to the simulated family, the two-unit
margin excluded the true relationship in 10 of 768 all-marker fits.
Replacing that person with an unrelated founder while still assuming the
link increased exclusions to **47 of 768**. The margin is a descriptive
way to retain competing fits. It carries no fixed probability of being right.

A [computational shortcut](outputs/shortcuts.tsv) kept the two highest
ranking routes from the trio, including ties. It lost no exhaustive winner
in the simulations. At Mödling it dropped the winning route once in
53 all-marker fits and three times in 53 transversion fits. The full
enumeration remains the reference for small families.

## Predicting a missing birth year

For each simulated family we supplied exact birth years for A, C and D
and withheld B's. Each method used all three known dates. The DNA views
differed in whose genetic observations they included. We used a uniform
12–60 year generation model for inference in both exercises.

| True simulated generation lengths | Evidence | Median absolute error | Median width of central 90% interval | Birth years within interval |
|---|---|---:|---:|---:|
| 12–60 years | Calendar | 12 years | 89 years | 693 of 768 |
| | Calendar and trio DNA | 8 years | 33 years | 708 of 768 |
| | Calendar and quartet DNA | 8 years | 32 years | 707 of 768 |
| 18–40 years | Calendar | 6 years | 100 years | 768 of 768 |
| | Calendar and trio DNA | 5 years | 37 years | 767 of 768 |
| | Calendar and quartet DNA | 5 years | 37 years | 767 of 768 |

The [dating comparison](outputs/dating.tsv) passed the registered criteria
against the calendar alone. In both exercises the trio already achieved
the same median error as the quartet. The wider intervals under the
misspecified model included almost all true years, indicating conservative
coverage. These examples use exact dates for the other people and a small
set of possible relationships. All the Mödling burials share a contextual
range of 650–800 CE. The test supplies no individual birth dates for them
and no calibration for dating a distant ancestor from shared segments.

## Computational scope

The [model](model.py) integrates the observations at each position once
under the possible inherited chromosome copies. The study worker keeps
the ordered marker data and [records their checksums](outputs/cache.tsv).
Aggregate pair and trio counts
cannot recover that order or every four-person pattern. The [numerical
controls](outputs/checks.tsv) include both counterexamples, a direct sum over
inheritance histories and a comparison with the earlier trio calculation.
Every original and cached fit agreed exactly. Repeating the main calculation
with three workers instead of six reproduced all thirteen worker tables
byte for byte.

All results condition on a restricted family model. The perfect all-marker
baseline left no room to meet the requirement for a gain in both marker
sets at this cemetery. The pilot leaves the
[broader design](https://github.com/dgoldman0/genetic-network-discovery/blob/main/CLUSTER_INFERENCE.md)
open for larger families, multiple ancestry paths, uncertain burial dates
and endogamy. It provides no basis for promoting a screening lead to a
recorded relationship.
