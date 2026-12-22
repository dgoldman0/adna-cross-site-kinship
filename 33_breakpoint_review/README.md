# Study 33. What changes when the matching partners change?

A person can match one group on the left of a chromosome interval and
another on the right. The most useful question for review is **who still
shares the proposed copy as we move away from the strongest match?**
Allowing different people to stop sharing at different positions improved
reconstruction in simulations. A short gap or overlap often looked like
an immediate switch from one partner to the other. An actual crossover
would require further evidence.

In ordinary simulations the model retained a direct switch in 56.4% of
true switches. It also reported one in **44.0% of short gaps** where
neither partner matched for one centimorgan (cM). Only 41.0% of true
switches were both retained and located within 0.5 cM. The
[registered requirements](DESIGN.md) for routine breakpoint calls failed.
The results support an optional review of competing explanations.
The toolkit, network, classifications, discovery thresholds and earlier
leads remain unchanged.

## A change can be clear while its cause stays uncertain

The [72 comparisons](outputs/candidates.tsv) cover all 22 three-person
and 50 four-person groups at their respective locations in the
[Study 31 review](../31_inverted_search/README.md). Some people and
locations recur. We kept all 13 intervals flagged for crossing the
centromere mask and two in its margin. The public
[AADR v66.p1 data](outputs/inputs.tsv) supplied the marker map, patterns
of missing calls and allele frequencies from people outside each target
group and its regional family blocks.

For each comparison we took the first three people in identifier order
and simulated one focal person and two partners. The model saw 24 cM
of single-allele observations. We hid the position of each change,
varying its center by up to 3 cM on either side of the midpoint.
Each pattern had 40 trials per comparison in ordinary conditions. For
the 40 stress trials we dropped alternate markers and flipped each
observed allele with a probability of 1%. In all, the test covered
57,600 simulated windows.

![A direct switch survived checks in 56.4% of true switches, 44.0% of one-centimorgan gaps and 27.1% of same-copy overlaps that wide.](figures/switches.svg)

We used Genetic Kinship's copy scores in a separate experimental model.
We first fitted the *transitions*, one class of genetic markers, on a
0.25 cM grid. Each additional boundary cost four natural log units.
We then required a lead of at least two units, stability at costs of two and eight,
coverage without holes longer than 2 cM, and support at the fitted
positions from the *transversions*, the other marker class. The
transversion comparison applied the same penalty again. With few
markers inside a short gap or overlap, the second boundary can cost
more than the evidence for it in both comparisons.

| Pattern in the simulation | Direct switch retained | Correct pattern retained | Correct pattern and all boundaries within 0.5 cM | Same location test under stress |
|---|---:|---:|---:|---:|
| Direct switch | 1,625 | 1,625 | 1,182 | 461 |
| Gap of 1 cM | 1,267 | 1 | 0 | 0 |
| Gap of 4 cM | 274 | 85 | 44 | 0 |
| Same-copy overlap of 1 cM | 781 | 11 | 4 | 1 |
| Same-copy overlap of 4 cM | 64 | 472 | 269 | 17 |
| Opposite copies over 4 cM | 204 | 126 | 59 | 1 |

Each cell counts successes or calls out of 2,880 trials. The first three
result columns use ordinary coverage. Unresolved trials stay in the
denominator. In both conditions, every changing pattern had to reach
80% correct location. For each pattern without a direct switch, at
most 10% of trials could yield a false direct switch.
[Full results](outputs/classification.tsv) include
the stricter 0.25 cM test and the winners before checks.

Across these six patterns the first fit favored *some change* in 17,185
of 17,280 ordinary trials, compared with 9 of 8,640 constant controls.
The checks retained 4,910 changes and no changes in the constant controls.
Under stress those counts were 16,148 and 63 before checks, then 2,831
and zero. When we hid the central 8 cM, the ordinary first fit chose a
direct switch 2,729 times. The coverage rule withheld all 2,880 decisions.
A switch, a short gap and a short overlap can give exactly the same
observations in such a hole.

These are conditional tests at supplied locations with specified partners.
They cannot give a false discovery rate for a search of the whole network.
Simulated sites are independent given their frequencies. The model knows
those frequencies and the map. Nearby markers in historical genomes can
carry correlated information, and reference populations can differ from
the people being compared. Score differences supply a way to compare
explanations. They carry no calibrated probability of recombination.

## What the recorded families tell us

A child inherits a copy along each autosome from a parent. Recombination
can change which of that parent's two copies supplied it while the
parent and child continue sharing. This makes a documented parent and
child useful for testing apparent interruptions. Their relationship
alone cannot locate the crossovers.

Of the 21 [recorded pairs](outputs/controls.tsv) from
[Study 30](../30_family_haplotypes/README.md), one lacked a direction
and seven remained on hold after the earlier identity and relatedness
checks. For the other 13 pairs we examined 116 disjoint windows of
24 cM per pair across the 22 autosomes. The first fit favored a gain,
loss or internal gap in 51 of 1,508 windows. **None survived the checks.**

The [family results](outputs/families.tsv) also show why this control
needs care. Of the 1,508 windows, 467 remained unresolved, including
110 that failed coverage. Among the 1,041 retained constant fits,
1,013 favored continuous sharing and 28 favored no sharing. Both
marker classes favored the selected constant state in 895 and 8 windows,
respectively. The checks compare constancy with change. They leave
room for disagreement over which constant state fits best. These windows
reuse families, and the 28 apparent negatives cannot overturn the
recorded relationships.

## Which chromosome copy did each partner match?

With disjoint left and right matches, exchanging the focal person's
two copies on the right leaves every unphased observation probability
unchanged under this model. Even complete coverage cannot identify
the parental side from such calls alone. Overlap can help because
matching the same copy and matching opposite copies then predict
different joint observations.

As a positive control we supplied perfect parental labels for the
observed focal alleles on the outer 6 cM of each side. For each of
two mirrored assignments, this resolved 2,838 of 2,880 trials correctly
with 42 unresolved. Under stress there were 2,796 correct decisions,
four errors and 80 unresolved. The two assignments reuse the same
observations. The [labels](outputs/phase.tsv) exist only in the simulation.

**The order of the people matters in the current family model.**
The four-person test asked whether all four carried the copy that
the parent transmitted to the child.
After the parent and child, the third person can match the parent's
copies. The fourth can also match the child's other copy. The 45
assignments give 41 distinct probability tables, only 26 of which
survive exchanging the two additional people. In 4,000 ordinary
four-person trials that exchange reversed the preferred explanation
in 94 transition comparisons and 360 transversion comparisons (9.0%).
Under stress the counts were 214 and 387.

Combining the possibilities from both orders gave 56 distinct tables
and an order-independent result. On ordinary transversions this gave
3,296 correct decisions, between 3,360 for the intended roles and 3,212
for the reversed roles. A review should name known roles and show
sensitivity to ordering when those roles are uncertain.
[Model audit](outputs/audit.tsv) · [Order comparisons](outputs/order.tsv)

## Following the people who still share a copy

We supplied an intact 8 cM core and its carriers, then hid the true
membership over the next 24 cM on each side. At each half-centimorgan
step, the model could keep the group together or lose one or more
carriers. Once fewer than two remained, the correct answer was no
detectable shared group. A comparison model required everyone to
stop together. A third used only transversions and allowed separate
endpoints.

| Method | Balanced reconstruction | Balanced under stress | Exact remaining group after some carriers leave | Exact remaining group under stress |
|---|---:|---:|---:|---:|
| One endpoint per side for everyone | 61.7% | 62.0% | 0.0% | 0.0% |
| Separate endpoints | 83.9% | 75.9% | 65.8% | 48.8% |
| Separate endpoints, transversions only | 59.9% | 47.3% | 29.7% | 19.8% |

Balanced reconstruction gives equal weight to exact membership when
at least two people still share and to correctly recognizing the absence
of such a group. Each comparison contributes equally. Under stress,
the separate-endpoint model scored 58.4% on the first task and 93.5%
on the second. Its hardest useful task is identifying *which* people
remain when some have left. The single-endpoint model cannot represent
that situation. Tied sets receive no exact credit. An empty interval
can favor continuing the current group because changing costs four
units. A continuation through missing data needs a coverage warning.

These measurements describe membership around an assumed shared core.
They leave the sequence of the ancestral copy and the existence of
that core in the historical people open.

## Which comparisons deserve closer inspection?

We [froze five rankings](outputs/ranking.tsv) before evaluating them
on new simulations. Each ranking picked 12 of the same 72 comparisons.
All lists used the same separate-endpoint model at evaluation.

| Selection rule | Reconstruction under stress | Age discrimination under stress |
|---|---:|---:|
| Best simulated reconstruction in training | 87.85% | 80.83% |
| Best simulated age discrimination in training | 82.06% | 81.71% |
| Study 31 estimate of information on both sides | 79.56% | 82.27% |
| Most carriers, then strongest minimum pair score | 72.19% | 73.22% |
| Fixed random order | 75.76% | 72.46% |

The reconstruction list passed the [registered comparison](outputs/decisions.tsv)
against all three baselines. Its advantage over the earlier information
score was 8.29 percentage points under stress and 5.44 in ordinary
conditions. A larger [precision check](PRECISION.md) put the stress
advantage at 8.51 points.

**The two lists selected different sizes of group.** All 12 reconstruction
choices were triples and all 12 information choices were quartets.
In a [follow-up comparison within group size](outputs/size.tsv), the
advantage under stress fell to 0.35 points among triples and 0.83 among
quartets. An exact answer for three people is easier to obtain here.
The overall gain offers little reason to replace the earlier ranking
when choosing among groups of the same size. The proposed age ranking
failed its separate criterion.

The [individual results](outputs/review.tsv) illustrate the distinction.
The first reconstruction choice was the chromosome 3 interval from
64 to 72 cM for people from Koksijde, Rákóczifalva-Bagi-földek and
Chémeré. Under stress, simulated reconstruction reached 90.8% in the
first evaluation and 91.7% in the larger check. Yet the
[earlier search](../31_inverted_search/README.md#two-regions-to-inspect)
found 67 pooled triples in this window. The local background still
needs explaining before attributing a founder copy to these three people.

## Can the recovered lengths distinguish two ages?

We simulated a common ancestor 6 or 24 generations before the oldest
person's birth. We drew births from the earlier calendar distributions.
Ordinary simulations used 28 years per generation. Stress also varied
the generation interval from 24 to 32 years and gave the first two
people a shared part of the path from the ancestor.

For each group and condition, 100 examples per age set the threshold
on mean shared distance across pairs and flanks, capped at 24 cM per
flank. Longer distances favored the younger age. On 100 new examples
per age, 27 of 72 comparisons with separate endpoints met the requirement of 80% average
accuracy and 70% recovery of each age in both conditions. One did so
with a common endpoint and none with transversions alone. With 1,000
fresh examples per age and the same thresholds, 24 passed with separate
endpoints. **Only 19 passed both evaluations.** At 80% recovery, the
standard error for one age falls from about 4 to 1.3 percentage points across
these two experiments. This measures simulation precision.

### Marker spacing changes the result

In a separate [matched comparison](SPACING.md), we evaluated two age
scores on the same simulated alleles. The Study 31 score sums the
evidence for each age over pairs, averaging over possible endpoints
within each pair. The alternative uses the reconstructed group lengths.
We used 100 new training examples and 300 test examples per age.
The table gives mean balanced accuracy over all 72 comparisons and
counts those meeting the age requirement in both conditions.

| Usable positions | Age score | Ordinary | Stress | Passing out of 72 |
|---|---|---:|---:|---:|
| All | Reconstructed lengths | 78.8% | 74.7% | 23 |
| All | Pairwise evidence | 80.2% | 77.0% | 35 |
| At least 0.02 cM apart | Reconstructed lengths | 71.6% | 65.9% | 0 |
| At least 0.02 cM apart | Pairwise evidence | 75.7% | 70.1% | 2 |

Spacing reduced the mean number of positions on the two flanks from
3,841 to 849 in ordinary conditions and from 1,921 to 425 under stress.
A further [count of carrier sets on these same draws](outputs/spacing_bins.tsv)
found that exact recovery of the remaining subset under stress dropped
from 48.8% to 22.7%. This diagnostic was added after the age comparison.

The pairwise method performed better at both densities here. This
experiment used positions observed in every carrier and the same
outside frequency estimates for both methods. Study 31 allowed positions
observed in just two people and used its own reference groups. Thinning
independent sites tests loss of information. It cannot reproduce the
correlation between nearby markers in real genomes. The results supply
no historical dates. [Performance by method and list](outputs/performance.tsv)

## Implications for discovery

A useful review would show which people support each stretch, which
alternatives remain competitive and where usable markers run out.
It should distinguish a measured loss of support from an unobserved
interval, preserve the parental ambiguity of disjoint matches and
make changes under different participant roles visible. The evidence
here favors retaining separate endpoints as an experimental display.

A search for a shared historical boundary would still need independent
carriers, control for recurrent matches at the same location and a test
of how often the search itself selects misleading patterns. This study
evaluates supplied candidates. It leaves network-wide discovery, ancestral
sequence reconstruction and dating for separate validation.

[Design](DESIGN.md) · [Reproduction and table guide](REPRODUCE.md)
