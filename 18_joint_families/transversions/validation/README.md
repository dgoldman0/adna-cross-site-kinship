# Testing transversion order on recorded families at Mödling

**Choosing transversions before spacing improved agreement with recorded
degrees when only three or four people supplied DNA.** Among 24 documented
pairs with a six-person path, the revised selection recovered 22 recorded
degrees with three people and all 24 with four. The original selection
recovered 19 and 22 respectively. With six people both recovered all 24.
One of seven background comparisons changed from agreement to disagreement.

The [simulation](../README.md) measured accuracy against known family
histories. Here the public records establish which degree to check for
each positive pair. A second-degree record alone leaves open whether two
people were half siblings or one was the other's grandparent.

[Registered design](DESIGN.md) · [Individual fits](outputs/assessment.tsv) ·
[Results by group](outputs/summary.tsv) · [Reproduction](REPRODUCE.md)

## The same people and chromosomes under each selection

We kept one original trio per target from [Study 18](../../README.md).
Each trio joins two parent–child pairs. We hid the parental directions and
asked how the two people at the ends were related. We kept the choice and
order of additional relatives fixed. All three selections used the same
17 evaluation chromosomes and a minimum distance of 0.05 centimorgans
between consecutive markers. The original method spaced all eligible
sites and then kept transversions. The revised method first restricted
the eligible sites to transversions.

For the 31 paths with six people, the revised order increased the
[mean number of usable positions](outputs/panels.tsv) from 5,965 to
18,758. It reduced the mean number of gaps longer than one centimorgan
from 573 to 32. Positions counted here have calls in at least two of the
six people. Each smaller view uses only the calls of those present.

## The 31 paths with six people

The registered rule classified ten target pairs as full siblings and 14
as second-degree relatives. The published pedigree complicates one of
the ten sibling labels, as detailed below. The other seven pairs had a
child in common under the background interpretation and no recorded
close relationship to one another. We report these seven separately.

| People observed | Recorded degree first, original transversions | Recorded degree first, revised transversions | Recorded degree first, all markers | Background agreement, original → revised |
|---:|---:|---:|---:|---:|
| 3 | 19/24 | 22/24 | 24/24 | 7/7 → 7/7 |
| 4 | 22/24 | 24/24 | 24/24 | 7/7 → 7/7 |
| 5 | 24/24 | 24/24 | 23/24 | 6/7 → 6/7 |
| 6 | 24/24 | 24/24 | 24/24 | 7/7 → 6/7 |

At three people the revised selection corrected five disagreements and
introduced two. At four it corrected two and introduced none. All of
these changes came from the larger of the two connected groups, which
supplied 22 of the 24 positive comparisons. The 31 paths involved only
33 distinct people.

We also asked when the recorded degree stood alone within two natural log
likelihood units of the best fit. The revised selection increased this
count from 14 to 22 of 24 at three people and from 21 to 23 at four.
At six people the recorded degree stood alone for all 24 pairs under
both orders and led after each of 17 single-chromosome omissions.

At six people the revised transversion selection and the all-marker fit
retained exactly the same relationship alternatives for all 31 targets.
Among the 14 second-degree pairs, the number with one remaining explanation
rose from ten to 13. In three cases the grandparent explanation remained
after half siblings fell outside the margin. The marker sets share data
and the degree labels cannot establish which of those three narrower
answers was right.

### Two comparisons that call for caution

**MGS039 and MGS253.** The archive and both published estimates favor
second degree. With MGS053 as the third person, the revised fit favored
full siblings by 4.41 natural log likelihood units. This disagreement
survived all 17 chromosome omissions. Adding MGS067 restored second
degree. At six people both grandparent and half-sibling explanations
remained plausible under all three marker selections. The second trio
loss, MGS463 and MGS253, was much closer. Full siblings led second
degree by only 0.00053 units.

**MGS413 and MGS323.** The [source records](../../outputs/source.tsv)
show no archive link between these two people. KIN and BREADR classified
them as unrelated. With six people the original transversion fit favored
the two as parents of MGS289. The revised selection and the all-marker
fit favored a grandparent and grandchild by 15.10 and 9.71 units,
respectively. Both retained that preference in all 17 chromosome omissions.

The [winning history](../../extension/outputs/histories.tsv) under the
revised order places MGS413 as a parent of MGS289 and MGS289 as a parent
of MGS323. The archive identifies MGS323 as the father of MGS289.
The same history also makes MGS413 a parent of MGS478, reversing a
second archive direction. The model had no access to those directions.
The disagreement appeared when MGS478 entered as the fifth person and
persisted at six.

### One family with two paths of descent

A subsequent review of [Wang et al., Extended Data Fig. 5a](https://pmc-oa-opendata.s3.amazonaws.com/PMC11864967.1/PMC11864967.1.pdf#page=16)
identified a family structure outside the fitted set. In the authors'
reconstruction, MGS413 had MGS289 with MGS323 and MGS478 with an inferred
brother of MGS323. Under that reconstruction the two children were both
maternal half siblings and paternal first cousins. The authors list the
union as a possibility in [Supplementary Table 7, row 12](https://pmc-oa-opendata.s3.amazonaws.com/PMC11864967.1/41586_2024_8418_MOESM3_ESM.zip).
The figure connects the grave numbers 490_A and 505_A in that table to
the laboratory identifiers MGS413 and MGS323.

The age evidence resolves one discrepancy. The figure identifies MGS478
as a newborn and the son of MGS413. The [archive entry](../../outputs/source.tsv)
places him as her father. The six-person fit agrees with the figure on
this direction but places the young child MGS289 as a parent of the
adult MGS323. Table S3B, row 65353, reports only one shared segment of
8.29 centimorgans for MGS413 and MGS323. The 14 registered second-degree
pairs on the longer paths shared totals of 1,416 to 2,066 centimorgans
at the same eight-centimorgan threshold. The grandparent interpretation
has little support from the pair's own DNA.

The maternal relationship also warrants review. Table S1A reports
different mitochondrial lineages for MGS413 (H13a1) and MGS289 (HV9+152),
although the figure places them as mother and daughter. The proposed
reconstruction remains provisional.

The same six people supplied a second target, MGS478 and MGS289. Their
full-sibling fit counted as a success under the registered archive and
Table S4 rule. The reported **24 of 24** counts agreements with the
registered labels. A single history can reproduce one label and conflict
with another in the same family. We retain both targets in the original
denominators. Neither observation establishes a new link.

## The 22 targets without a six-person path

We retained their original quartets and used the same 17 evaluation
chromosomes. These targets span eight connected groups, including the two
above. The original pilot used 22 chromosomes, so its scores answer a
slightly different question.

Both transversion selections placed the recorded degree first for all
17 positive pairs with three and four people. The recorded degree stood
alone in 15 of 17 original trio fits and all 17 revised fits. Both
selections agreed with the five background comparisons at both sizes.

The positive control involved the granddaughter MGS080, her father
MGS060, his mother MGS055 and his brother MGS230. With the three people
in the direct line, both second-degree explanations remained plausible
under every selection. Adding the uncle left the recorded four-person
history alone under all three.

## Interpretation

The revised filter order retained the six-person positive results and
helped most with smaller groups of relatives. The two new trio losses
and the background disagreement show why the alternatives still matter.
A stable first choice can conflict with the archive even when every
chromosome omission agrees.

The comparisons condition on the selected links and partly reuse the
genetic evidence behind the source classifications. They support using
the denser transversion fit as a check on ambiguous pedigrees. They do
not establish a general accuracy rate or confirm the simulated gain for
half siblings. The [joint command](../../../03_adaptive_kinship/joint/README.md)
now selects transversions before spacing alongside the all-marker
calculation. The original tables, public relationships and discovery
rankings remain unchanged.
