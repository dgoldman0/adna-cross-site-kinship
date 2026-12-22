# Study 38. Can several people reveal a shared chromosome copy?

**Keep reconstruction experimental.** The observations from several people
improved estimates of the allele they inherited together. The harder
problem was deciding how far that inheritance extended. In ordinary
simulations, 58 of 60 false calls extended real sharing across the
rest of a window. Under poorer coverage and less accurate assumptions,
5.2–14.1% of calls were false, above the 5% target in every comparison.

Consider a parent and two children. Both children can match the parent
at the same location while inheriting different copies. If they inherited
the same copy, each child's DNA can supply evidence where the other
child has no observation. The two questions require different tests.
First, did the same copy pass to both children throughout this interval?
Second, how well can we predict the allele on that copy at a marker
held out of the interval test?

This is a step toward the [search from a chromosome position](../31_inverted_search/README.md).
The study takes the people and the interval as given. It estimates
probabilities at individual markers and leaves the boundaries and
phase across gaps unresolved. It assigns no haplotype, date or new
relationship to anyone in a historical network.

## How much of a shared interval can we recognize?

We drew intact chromosome 22 segments from the public
[1000 Genomes high-coverage panel](https://www.internationalgenome.org/data-portal/data-collections/1000genomes_30x/)
and imposed known patterns of inheritance. This preserves the tendency
of nearby markers to travel together. We used 8,000 trials in two
populations to set the thresholds. Four other populations supplied
16,000 test trials, repeated under stress with the same founders.
One fifth of the nominated intervals had a common copy across the
entire span. A network search could have a much lower proportion
and consequently a higher fraction of false calls.

In each group, two people supplied one randomly sampled allele at 80%
of markers. The rest supplied both alleles without phase. We compared
all 16 possible assignments of copies for three people and all 139 for
four under the [design](DESIGN.md), allowing two people to share both
copies. A competing explanation could change once inside the interval.
Transitions and transversions had to favor sharing separately. We also
scored the same sites after reducing everyone to one allele and by
requiring support from every pair.

![Recovery and false calls by group size and interval length. Stress raises the false fraction above 5% throughout.](figures/intervals.png)

Each row includes 800 true shared intervals. Recovery includes losses
from insufficient coverage. The fraction of false calls uses all calls
from the mixed model as its denominator. A centimorgan (cM) measures
genetic distance.

| People and span | Mixed recovery | One allele per person | All pairs | False calls | False under stress |
|---|---:|---:|---:|---:|---:|
| 3 people, 5 cM | 46.0% | 26.4% | Abstained | 18/386 (4.7%) | 29/206 (14.1%) |
| 3 people, 10 cM | 86.1% | 76.1% | 9.8% | 16/705 (2.3%) | 69/564 (12.2%) |
| 4 people, 5 cM | 56.1% | 26.4% | 44.6% | 17/466 (3.6%) | 22/224 (9.8%) |
| 4 people, 10 cM | 84.0% | 50.4% | 78.5% | 9/681 (1.3%) | 23/445 (5.2%) |

The [registered screen](outputs/decision.tsv) required at least 50%
recovery, a gain of at least ten percentage points over each control
and at most 5% false calls in all four ordinary comparisons. Three
people at 5 cM fell short on recovery. Four at 10 cM gained only 5.5
points over the pairwise rule. The 5 cM pairwise rule for triples
could not meet the calibration requirement, so it offers no operating
point for comparison. The stress test lowered coverage to 55%, doubled
allele errors from 1% to 2%, shifted the frequency reference and added
a short background match. It tests those changes together.

Even in ordinary simulations, the [95% interval](outputs/performance.tsv)
for the 4.7% false fraction was 3.0–7.3%. The estimate ranged from 3.5%
to 7.0% across the four test populations. These intervals describe trial
variation conditional on the finite donor pools. The two lengths use
overlapping territory.

In [trials with sharing across half the interval](outputs/scenarios.tsv),
both marker classes identified the correct half and breakpoint in
25/400 triples at 5 cM and 139/400 at 10 cM. For four people the
corresponding counts were 61/400 and 197/400. Most failures resulted
in abstention or a different fit. Extending half an interval to the
whole accounted for 58 of the 60 ordinary false calls. The other two
involved matches on opposite copies.

## What real families show

The panel contained 602 complete parent–child trios from 597 distinct
parent pairs in 594 connected families. We selected one child per pair.
A child normally matches the two parents through different copies.
In the 199 ten-centimorgan controls where the child retained both
alleles, a common copy led in both marker classes 64 times when we
excluded opposite copies in the child as an explanation. Allowing
that explanation reduced the count to two. This is
a [comparison of raw scores](outputs/parent_controls.tsv).
The restricted model could not establish a calibrated threshold for
triples. Some families could also have genuine background sharing.

Five modern families had two children. We also used the medieval
[Västerhus family](../13_parental_transmission/README.md) on chromosomes
14 and 22. For each parent, we inferred whether the two children
received the same or opposite copies using markers reserved for this
purpose. We scored other markers without those labels. The modern
children's observations were masked. At Västerhus we used the daughter's
observed single alleles and sampled one allele from the son's archived
high-confidence imputed calls. Labels and parental genotypes there
also depend on imputation. They can share errors.

| Family source and span | Same copy detected | Single-allele control on same | Calls on opposite copies | Calls on ambiguous windows |
|---|---:|---:|---:|---:|
| Modern, 5 cM | 39/76 | 28/76 | 1/46 | 1/28 |
| Modern, 10 cM | 23/33 | 22/33 | 0/18 | 2/19 |
| Västerhus, 5 cM | 15/38 | 8/38 | 0/24 | 1/10 |
| Västerhus, 10 cM | 12/16 | 13/16 | 0/9 | 3/9 |

The advantage was largest at 5 cM. For Västerhus at 10 cM the
single-allele control recovered one more interval. Each denominator
includes windows that failed coverage. For example, only 15 of the 24
opposite-copy windows at Västerhus at 5 cM could be scored. The
[family results](outputs/family_detail.tsv) reuse each family across
windows and parental directions. Ambiguous windows cannot establish
accuracy. These data check triples only.

## How much can we reconstruct?

At a third set of markers, we hid the second child's genotype and the
other parent's genotype from the predictor. We used those two genotypes
to check which allele the second child received when the other parent
had two identical alleles. The predictor used both of the focal
parent's alleles and the first child's single allele. We first examined windows that
the reserved transmission markers labeled as same-copy, including
windows the interval test missed.

The most revealing markers are those where the focal parent has two
different alleles. A probability near one half expresses uncertainty
about which allele was transmitted. We measure that uncertainty with
the Brier score, the mean squared difference between the probability of
the alternative allele and its observed outcome. Lower is better.

| Same-copy windows at 5 cM | Informative site observations | Parent alone | Parent and first child | Simple rule¹ | Correct at ≥90% confidence |
|---|---:|---:|---:|---:|---:|
| Five modern families | 14,367 | 0.2507 | 0.1835 | 0.1913 | 270/275 |
| Västerhus | 805 | 0.2493 | 0.1685 | 0.1737 | 10/10 |

¹ In a supplementary check we assigned 75% probability to the first
child's observed allele. The model and this simple rule chose the
correct allele equally often, 74.2% in the modern families and 77.8%
at Västerhus. The model improved the probability estimates. Only 1.9%
and 1.2% of these informative predictions reached 90% confidence.
Including homozygous parents would raise the modern yield to 76.7%
because either parental copy then gives the same answer.

The [registered prediction comparison](outputs/transmission_detail.tsv)
improved on the parent alone and the population frequency in all five
modern families, including on transversions. At 5 cM, restricting the
test to the 39 modern windows that both passed and had a same-copy
label gave a score of 0.1845 on 7,499 informative observations. Taking
all 41 calls regardless of label gave 0.1890 for predicting the second
transmission, including transmissions through a different copy. The
Västerhus results follow the same direction on only 151 informative
transversions in the same-copy windows. In simulation, using all
contributors improved on both controls in every held-out population.
The simulated truth is known, whereas the family comparisons depend
on the transmission labels.

### What the supplementary tests add

The [supplementary comparisons](SUPPLEMENT.md) reuse the primary data.
Alongside the simple transmission rule above, we tested two ways in
which observations from different carriers interact.

* **Complementary coverage.** With the parent hidden at prediction
  sites, the two sparse carriers together supplied at least one
  observation at 96.0% of markers in ordinary 5 cM simulations with
  independent other copies. Either alone covered about 80%. Across
  all 512,850 site observations, including those with neither call,
  [prediction loss](outputs/complement.tsv) fell from 0.1126 or 0.1124
  alone to 0.0937 together. The modern family check gave 0.0635 or
  0.0642 alone and 0.0585 together. Only hidden parents with identical
  alleles could confirm this directly. At Västerhus the son's imputed
  genotype already covered 99.9% of eligible positions.
* **Dependence between carriers.** When two simulated carriers also
  shared their other copy, treating their evidence as independent
  made the model overconfident. At 5 cM with a heterozygous diploid
  contributor, [averaging over both histories](outputs/mixture.tsv)
  raised accuracy among confident calls from 86.5% to 92.4%, while
  the share of sites reaching 90% confidence fell from 25.3% to
  3.8%. Under stress the revised accuracy was 88.4%. With independent
  other copies the loss changed little. The two histories both
  assume the target copy exists throughout the window. In the masked
  parent check at 5 cM, accounting for both histories also lowered
  loss from 0.0585 to 0.0567 in the modern families and from 0.0710
  to 0.0702 at Västerhus. These small changes concern only sites
  where the hidden parent had identical alleles.

## Implication for discovery

The strongest result is the value of testing whether different
matches use opposite copies. The largest remaining error is extending
sharing past its endpoint. Before a toolkit decision, a new benchmark
should start from independently nominated matches and test whether
the method can narrow the interval or abstain near a boundary. It
should include real mixed-coverage families, independent phased checks,
and comparison with established segment callers. The present evidence
supports further investigation of allele probabilities conditional
on sharing. It does not validate a phased ancestral sequence or its age.

[Reproduction and table guide](REPRODUCE.md)
