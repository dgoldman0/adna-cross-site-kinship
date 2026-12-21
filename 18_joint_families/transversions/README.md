# How much evidence does the order of marker selection cost?

**Choosing transversions before spacing the markers raised six-person
balanced accuracy from 86.79% to 93.89%.** The minimum distance stayed at
0.05 centimorgans. The revised order preserved 3.11 times as many usable
positions on average. It recovered about 83% of the original accuracy gap
between transversions and all markers in these simulations.

We compared the same 1,024 families from the [three-to-six-person
experiment](../extension/README.md). Their relationships, original
simulated calls, crossover events, relatives added at each step and
evaluation chromosomes stayed fixed. We used four public Mödling maps
to reproduce the distribution of available observations. The relationship
answers come from simulated pedigrees. This experiment made no new
classifications of people buried at Mödling.

[Registered design](DESIGN.md) · [Marker counts](outputs/panels.tsv) ·
[Outcomes](outputs/outcomes.tsv) · [Paired comparisons](outputs/contrasts.tsv) ·
[Reproduction](REPRODUCE.md)

## Where the observations went

Consider a transition at 10.00 centimorgans followed by a transversion
at 10.02. The [original spacing step](../../08_joint_pedigrees/observations.py)
can keep the first site and skip the second because they are less than
0.05 centimorgans apart. The [subsequent filter](../extension/run.py)
then drops the first site. If the transversion filter runs first, the
second site can represent that part of the chromosome.

Across the four maps, the original selection kept an average of 5,864.5
positions on the 17 evaluation chromosomes. The revised order kept
18,261.5, of which 4,581.75 on average were also in the original set.
Changing the order replaced some positions as it added others.
The average number of gaps longer than one centimorgan between successive
positions on the same chromosome fell from about 585 to 37.

## What did a comparable reduction in coverage cost?

We drew eight random subsets of the spaced all-marker map for each
family. Each subset contained exactly as many positions as the original
transversion selection on each chromosome for every pattern of which
people had a call. This also matched the amount of usable data at each
family size. The [random subsets](outputs/matched.tsv) could contain both
transitions and transversions. We averaged the eight results within each
family.

Balanced accuracy gives equal weight to four relationships between the
people at the ends of the original trio. They could be full siblings,
half siblings, grandparent and grandchild, or the parents of a common
child. The table counts a correct first choice, even when a close
alternative remained.

| Selection | Mean usable positions with six people | 3 people | 4 people | 5 people | 6 people |
|---|---:|---:|---:|---:|---:|
| All markers | 29,800.75 | 90.85% | 91.93% | 94.46% | 95.36% |
| Original transversion selection | 5,864.50 | 80.54% | 84.45% | 86.60% | 86.79% |
| Random markers at matched coverage | 5,864.50 | 79.60% | 82.69% | 86.81% | 88.11% |
| Transversions selected first | 18,261.50 | 87.97% | 90.24% | 93.29% | 93.89% |

Reducing the all-marker comparison to matched coverage cost **7.24
percentage points** of six-person balanced accuracy (paired 95% interval
6.05 to 8.42). The original transversion selection scored a further 1.33
points lower than the random subsets (95% interval for the difference
−2.96 to +0.28). Loss of observations therefore reproduces most of the original
8.57-point deficit. The interval extends outside the registered range of
±2 points for similarity and includes zero. The remaining difference is
unresolved. Allele frequencies, local gaps and the particular alleles
observed can still differ at matched counts.

## Which answers changed?

At six people, selecting transversions first moved the correct
relationship into first place in 97 families and displaced it in 26.
Balanced accuracy improved on all four maps. The overall gain of
**7.10 percentage points** had a paired 95% interval of 5.31 to 8.92.
All 112 full-sibling pairs and all 288 pairs of parents of a common
child ranked correctly with either order.

| Six-person outcome | Original transversions | Transversions first | All markers |
|---|---:|---:|---:|
| Half siblings ranked correctly, out of 160 | 102 | 134 | 142 |
| Grandparent and grandchild ranked correctly, out of 464 | 387 | 426 | 430 |
| Correct answer alone, out of 1,024 | 632 | 807 | 885 |
| Several plausible answers, out of 1,024 | 386 | 208 | 133 |
| Wrong answer alone, out of 1,024 | 6 | 9 | 6 |

An answer stands alone when every alternative trails by more than
two natural log likelihood units. This margin has no fixed probability
of being right. Of the nine [wrong single answers](outputs/confusion.tsv)
under the revised order, seven classified half siblings as grandparent
and grandchild, and two made the reverse error. The corresponding counts
under the original order were six and zero. All 64 incorrect first
choices under the revised order involved those same two second-degree
relationships. The broader degree was correct in all 1,024 cases.

Exclusions of the true relationship rose by 0.29 percentage points
(interval −0.29 to +0.88). The revised order met both [registered
criteria for further validation](outputs/decisions.tsv), a gain of at
least two points with a positive lower interval limit and at most two
points of additional exclusions.

Among the 631 trios originally ambiguous on transversions, the correct
relationship stood alone at six people in 242 cases with the original
selection and 416 with transversions selected first. We defined this
subset using the original measurements, which can favor alternative
selections. The primary comparison retains all 1,024 families.

## Scope

The simulations use a common error rate of 0.5% per observed allele.
They show how marker selection affects the joint fit even in the absence
of damage specific to transitions. They cannot determine how well the
denser selection works with real damage, additional ancestral paths or
populations outside these maps. Uncertainty intervals describe repeated
simulations within the same 64 histories and four maps.

A [paired check on recorded Mödling families](validation/README.md)
subsequently compared both orders. Among 24 positive pairs with six-person
paths, agreement with the recorded degree rose from 19 to 22 with three
people and from 22 to 24 with four. Both orders recovered all 24 at six
people. One of seven background comparisons changed to a second-degree
fit that conflicts with an archived parental direction.

The [Mödling segment scanner](../../03_adaptive_kinship/pedigree_model.py)
already filters transversions before spacing and has separate continuity
and score requirements. Its [missed parent–child segments](../../08_joint_pedigrees/moedling/README.md#finding-the-middle-person)
remain a distinct calibration problem. The [joint pedigree command](../../03_adaptive_kinship/joint/README.md)
now selects transversions before spacing and retains the all-marker fit.
The earlier results and network rankings remain unchanged.
