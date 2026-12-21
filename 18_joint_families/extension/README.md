# How much can a fifth and sixth relative tell us?

In **350 of 1,024 simulated families**, the DNA of three people left two
relationships close in score. The people at the ends of the trio could be
half siblings, or one could be the other's grandparent. Adding one relative
left the correct relationship alone in 106 of those 350 cases. Adding two
raised that count to 192, and adding three raised it to **228**. With six
people, 118 comparisons still allowed more than one explanation and four
favored a single wrong answer.

The [four-person pilot](../README.md) asked how often an additional person
improved overall accuracy. This [separately registered test](DESIGN.md)
asks how often additional relatives distinguish alternatives that were
initially hard to separate. The number of relatives with usable DNA and
their position in the family both mattered. The effect of selecting a
particular relative was clearest when only one more person could be added.

[Simulation results](outputs/simulation.tsv) · [Mödling comparisons](outputs/assessment.tsv) ·
[Decision tests](outputs/decisions.tsv) · [Reproduction](REPRODUCE.md)

## What counts as resolving a relationship?

Suppose A and B are parent and child, and so are B and C. We withhold which
person is the parent in each pair. A and C might be full siblings, half
siblings, grandparent and grandchild, or the two parents of B. Each new
person connects to either end of the chain through another parent–child
link of unknown direction. The target remains the relationship between
A and C.

For each of the four possibilities we use the best joint fit across the
allowed [family histories](outputs/histories.tsv). We call a comparison
ambiguous when at least two possibilities lie within two natural log
likelihood units of the best fit. We count a simulation as resolved when
the true relationship alone remains in that range. A relationship can rank
first and still have a close competitor. The margin carries no calibrated
probability of correctness. Even a single remaining relationship can allow
several histories, including different directions of descent.

We reserved five chromosomes for choosing relatives and used the remaining
17 autosomes to assess the relationship. We repeated the assessment with
transversions, a subset of the same markers. The two marker selections
produced different sets of ambiguous trios. We followed each set unchanged
as relatives entered the calculation.

## What changed with each additional person?

The following counts use the order that prioritized evidence of a sibling
relationship. The correct answer ranks first in every case where it stands
alone. Each row follows the same families from their original trios.

| Marker set and outcome | 3 people | 4 people | 5 people | 6 people |
|---|---:|---:|---:|---:|
| All markers, correct first of 350 | 253 | 273 | 297 | 302 |
| All markers, correct alone | 0 | 106 | 192 | 228 |
| All markers, wrong alone | 0 | 5 | 6 | 4 |
| Transversions, correct first of 631 | 383 | 453 | 488 | 496 |
| Transversions, correct alone | 0 | 112 | 185 | 242 |
| Transversions, wrong alone | 0 | 6 | 6 | 6 |

With all markers the fifth person resolved 93 additional cases and reversed
seven previous resolutions. The sixth resolved another 38 and reversed two.
Across all three additions, the correct relationship moved into first place
in 63 cases and lost it in 14. That net gain of 49 in 350 is **14.0 percentage
points** (paired 95% interval 10.2 to 18.0). Many of the 228 resolutions
therefore strengthened an answer that already ranked first.

The [registered size criterion](outputs/decisions.tsv) passed. At six people
the correct answer stood alone in 65.1% of the ambiguous all-marker cases
(95% interval 61.3% to 69.0%) and 38.4% of the ambiguous transversion cases
(36.3% to 40.4%). We required at least a five-point increase with all
markers, improvement on transversions and at most two percentage points of
additional exclusions of the true answer on each marker set.
[Exclusions](outputs/comparisons.tsv) rose from zero to four of 350 and from
one to six of 631, respectively. These decisions use point estimates. The
all-marker exclusion increase of 1.14 points had an interval of 0.28 to
2.19 points, which extends above the limit.

The distinction was harder for half siblings. At six people the correct
relationship stood alone for 49 of 86 initially ambiguous half-sibling
pairs and 179 of 264 grandparent–grandchild pairs with all markers. With
transversions those figures were 41 of 159 and 188 of 458. All six wrong
single answers among the ambiguous transversion comparisons classified
half siblings as grandparent and grandchild.

## Which relative should enter first?

The coverage rule chose the person who shared the most measured positions
with the person two links inward. The targeted rule first looked for
evidence that these two people were full siblings. For example, a sibling
of B can help distinguish descent through B from two children of B. When
neither end supplied that evidence, the rule used coverage. Both rules
had access to the same six people. The [screening scores](outputs/nominations.tsv)
determined the order only.

| Stage | Correct answer alone with targeted selection | With coverage selection | Difference in percentage points (95% interval) |
|---|---:|---:|---:|
| Four people, all markers | 106 of 350 | 90 of 350 | +4.57 (2.80 to 6.36) |
| Four people, transversions | 112 of 631 | 80 of 631 | +5.07 (4.40 to 5.75) |
| Five people, all markers | 192 of 350 | 189 of 350 | +0.86 (−0.29 to 2.03) |
| Five people, transversions | 185 of 631 | 178 of 631 | +1.11 (0.63 to 1.73) |

The two rules [chose different fourth people](outputs/sensitivity.tsv) for
only 21 of the 350 ambiguous all-marker cases. The targeted choice gained
17 resolutions and lost one, with the same number of exclusions. It changed
the number of correct first choices by just one, from 272 to 273. The
registered two-point advantage in resolution on both marker sets appeared
at four people. By five people the two orders gave similar results. At six
they necessarily used the same observations.

## How does this compare with overall accuracy?

As a **supplementary comparison**, we calculated the pilot's
[balanced accuracy](outputs/balanced.tsv) over all 1,024 simulations.
It gives equal weight to the four relationships and scores the first choice.

| People observed | All markers | Transversions |
|---:|---:|---:|
| 3 | 90.85% | 80.54% |
| 4 | 91.93% | 84.45% |
| 5 | 94.46% | 86.60% |
| 6 | 95.36% | 86.79% |

All 112 full-sibling comparisons and all 288 comparisons between the two
parents of a child already ranked first with three people on all markers.
Half the weight of balanced accuracy therefore had no room to improve.
The gain from three to six people was **4.51 percentage points** (95%
interval 3.10 to 5.97). The pilot's five-point benchmark was for a
different three-to-four-person experiment with a different distribution
of histories, map and chromosomes. Its original result stands.

The transversion gain of 6.25 points (4.07 to 8.45) also conceals a loss.
Grandparent–grandchild classifications improved from 266 to 387 of 464,
while correct half-sibling classifications fell from 108 to 102 of 160.
A smaller set of plausible answers can coexist with worse first choices
for a particular relationship.

A [subsequent marker calibration](../transversions/README.md) repeated
these simulations while changing when the transversion filter ran.
Applying it before the minimum spacing rule raised six-person balanced
accuracy from 86.79% to 93.89%. Correct half-sibling classifications
rose from 102 to 134 of 160. The [paired Mödling check](../transversions/validation/README.md)
reports how the revised selection affected agreement with recorded degrees.
The results below retain the original marker selection.

## What could be checked at Mödling?

Of the pilot's 53 target pairs, [31 had an eligible six-person path](outputs/roster.tsv).
Nineteen allowed additions at both ends and twelve allowed additions at
one end only. The 31 paths involved **33 people in two connected groups**,
with 27 paths in the larger group. Several paths used the same people in
different roles. The registered labels comprise ten full-sibling pairs and
14 second-degree pairs. The two second-degree explanations count together
here. A later [comparison with the published pedigree](../transversions/validation/README.md#one-family-with-two-paths-of-descent)
identified a more complex explanation for one of the sibling labels.

| People observed | Recorded degree ranked first, all markers | Recorded degree ranked first, transversions | Recorded degree alone, transversions |
|---:|---:|---:|---:|
| 3 | 24 of 24 | 19 of 24 | 14 of 24 |
| 4 | 24 of 24 | 22 of 24 | 21 of 24 |
| 5 | 23 of 24 | 24 of 24 | 22 of 24 |
| 6 | 24 of 24 | 24 of 24 | 24 of 24 |

At six people every positive comparison retained the recorded degree in
each of 17 tests omitting one evaluation chromosome. Seven second-degree
trios initially allowed both half siblings and grandparent–grandchild on
all markers. With six people, five favored grandparent–grandchild alone,
one favored half siblings alone and one retained both explanations.
**The recorded degree cannot establish which of those choices was right.**

The remaining ambiguous comparison involved MGS039 and MGS253, the pair
that disagreed with the archive in the [original pilot](../README.md#a-stable-disagreement).
Here the all-marker fit favored second degree at three and four people,
full siblings at five and second degree again at six. Both second-degree
explanations remained close at six on both marker sets. This extension
uses a fixed six-person map and 17 evaluation chromosomes, so its quartet
has different observations from the original 22-chromosome fit.

The [seven background comparisons](outputs/observed.tsv) involved parents
of a child with no recorded close relationship to each other. At six people,
the all-marker fit favored second degree for MGS413 and MGS323 in all 17
chromosome omissions. Transversions favored the background explanation for
all seven. A missing recorded relationship cannot establish unrelatedness.
The two selection rules chose different fourth people in only two of the
19 cases where a choice existed. These overlapping families and the use of
genetic evidence in the published classifications limit what this cemetery
can establish about accuracy in other families.

## What the test supports

The simulations support using additional relatives to examine an unresolved
choice between specific family relationships. They assume correct
parent–child links, unrelated founders and no further recent paths through
the family. All four simulated marker maps came from the larger Mödling
group. Among initially ambiguous cases the proportion resolved with all
markers ranged from 47 of 82 to 57 of 68 across maps. The reported
intervals measure simulation variability within the chosen histories and
maps. They carry no estimate of how often such families occur in a network.

This study tests the local family around a known pair. It does not measure
the effect of enlarging a whole network, finding previously unknown pairs
or inferring dates. The discovery tools, rankings and public pedigrees
remain unchanged.
