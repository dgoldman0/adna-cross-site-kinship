# Study 31. Which chromosome regions are worth trying to date?

**Genetic Network Discovery can support a search that starts at a
chromosome position. Keep the search experimental.** Ranking regions
by the information on either side of a possible shared copy improved
simulated age discrimination by 15–16 percentage points over a fixed
random order. A simpler rule based on the number of carriers matched
that performance in one analysis. Across both analyses, none of the
164 distinct combinations of people and location reviewed met the
dating standard. No historical haplotype received an age.

[Design](DESIGN.md) · [Reviewed regions](outputs/review.tsv) ·
[Comparison](outputs/performance.tsv) · [Decision](outputs/decision.tsv) ·
[Reproduction](REPRODUCE.md)

## Starting with a location

The [historical network](outputs/inputs.tsv) has 1,160 people in nine
panels, with 2,817 stored intervals for 248 pairs. The Pacific panel
contributes 2,335 intervals. Restricting discovery to stored intervals
would miss people with no recorded match. A read-only adapter indexed
the intervals, used the network's family records and birth ranges,
and put them on the same map as the public archive. A separate scan
tested every eligible pair across 827 overlapping windows on the
22 autosomes.

Of 1,154 available assays, eight remained on hold and one was excluded
for damage. The 1,145 eligible people gave 654,940 pairs. A chromosome
check held 12 more **pairs**, including eight labelled parent and child.
Those exclusions illustrate the danger of comparing diverse populations
to a single mismatch rate. The pooled family rule also placed all
120 Pacific people in one group. The parallel regional rule retained
the same holds and recorded kinships, but measured unusually low
mismatch against panel-specific rates. Both analyses allowed one
person per family group in each dating test.

The [blind scan](outputs/counts.tsv) nominated 2,256,436 of 470,027,783
eligible pair and window comparisons. Candidates had to show support
on two classes of DNA substitutions and in both halves of the window.
Every pair in a group had to pass. For three or four people, each
triple also had to favor one shared copy over alternative ways for
different pairs to match on transitions, then beat independence on
transversions. The separate transversion comparison with all alternatives
was stricter. These tests generate hypotheses. Choosing transversion
support as a condition of entry uses up part of its independence.

| [Search inventory](outputs/inventory.tsv) | Regional family groups | Pooled family groups |
|---|---:|---:|
| Family groups | 968 | 914 |
| Distinct pairs passing outside families | 124,768 | 127,369 |
| Three-person hypotheses | 25,154 | 6,920 |
| Four-person hypotheses | 3,812 | 228 |
| Groups with dates for everyone | 153,047 | 133,789 |
| Distinct items reviewed across all lists | 107 | 108 |

For each set of people the experiment retained a central 8-centimorgan
(cM) window from its longest qualifying run. Fifty-one review items
occurred under both rules. A group can recur in different lists, and
groups can overlap one another. The large counts above cannot be read
as numbers of independently inherited segments.

Hiding stored labels gave a check on discovery. Among 223 searchable
pairs the direct scan recovered at least one stored interval for
149 pairs regionally and 150 with pooled groups. Of 21 labelled
parent–child pairs, 18 had a stored interval, ten remained searchable,
eight had enough usable markers and four were recovered. The direct
screen measures a *local* drop in mismatch relative to the same pair
on other chromosomes. Close relatives can already have low mismatch
across their genomes. All prior relationships and leads remain intact.
[Coverage by group](outputs/coverage.tsv)

## Can the flanks distinguish two ages?

The ranking predicts how much the observed markers on both sides
could reveal about where inheritance from one ancestor ends. It uses
carrier call masks and calendar ranges. The scoring step sees neither
the simulated ages nor the carriers' flanking alleles. Each rule
selected 12 items before simulation. A second list limited each rule
to one item per chromosome.

Given an intact 8 cM core, the primary comparison placed its common
ancestor 6 or 24 generations before the oldest person's birth, about
168 or 672 years at 28 years per generation. For each candidate, the
test simulated 500 examples of each age under each condition. The
stress test halved the flanking markers, introduced 1% allele error,
varied generation length and allowed partially shared paths in groups
of three or four. Each entry below is mean balanced accuracy, the
average of the fractions correctly recognized at the two ages.

| Selection rule | Regional | Regional stress | Pooled | Pooled stress |
|---|---:|---:|---:|---:|
| Predicted information on both sides | 78.7% | 72.9% | 78.5% | 72.8% |
| Most carriers, then strongest support | 79.4% | 73.2% | 69.4% | 64.4% |
| Longest run | 73.0% | 68.6% | 72.0% | 67.9% |
| Strongest minimum pair score | 67.3% | 62.9% | 66.1% | 61.9% |
| Fixed random order | 60.8% | 57.8% | 58.4% | 56.5% |
| Predicted information among stored matches | 74.1% | 69.1% | 74.1% | 69.1% |
| Widest separation in birth ranges across sites | 52.6% | 51.9% | 51.5% | 50.2% |

The [registered test](DESIGN.md) required at least 80% balanced accuracy
and at least 70% recovery of each age in both conditions. On the regional
information list, the stress test recognized 52.2% of the younger cases
and 93.7% of the older ones. The pooled figures were 56.7% and 88.9%.
Distinguishing 6 from 12 generations was harder still, at 61.4% and
62.3% balanced accuracy under stress. At 80% accuracy, 1,000 independent
trials give a simulation standard error of about 1.3 percentage points.
These errors do not describe uncertainty in the historical model.

Two diagnostics clarify the shortfall.

* With exact simulated crossover endpoints, six of the twelve regional
  items and seven of the twelve pooled items passed both conditions.
  The diagnostic grants uncensored endpoints even beyond the observed
  flanks. It measures the value of information we lack.
* A subsequent calibration used each item's original simulations to set
  a decision threshold and tested it on 2,000 fresh examples per age
  per condition. Regional stress accuracy rose from 72.9% to 75.5%
  on those new trials, and pooled accuracy from 72.7% to 73.4%.
  Even with the simulation conditions known, no item passed both tests.

## Finding the core is a separate problem

All twelve regional information choices were four-person Pacific
groups. Only two favored the same copy over all alternatives in every
transversion comparison. The pooled list contained nine triples and
three quartets, seven of which passed the stricter comparison. A
simulated age can be distinguishable even when the proposed carriers
do not have a reliably detectable shared segment.

The insertion check placed a real shared core in the simulation at
each selected position and repeated the local tests. The table counts
successes among 6,000 insertions per list. Every row requires all the
later marker checks, with progressively stronger requirements for the
initial mismatch screen.

| Initial evidence required | Regional | Pooled |
|---|---:|---:|
| Location given, no preliminary screen | 1,427 | 3,047 |
| At least one pair nominated | 545 | 1,816 |
| Nominated pairs connect all people | 97 | 870 |
| Every pair nominated, as in blind discovery | 3 | 277 |

The regional quartets require six nominations at the same location.
The sharp losses make that requirement a priority for further testing.
The simulation draws independent sites from local reference frequencies
and compares them with the pair's actual background mismatch. Differences
between those backgrounds, the number of people and the distribution of
sites can all affect detection. These values apply to the selected masks
and the exact window. They do not estimate sensitivity across all
historical chromosomes.

No independent background insertion on either information list passed
the complete direct screen. A more demanding check kept the observed
transitions and substituted another outside person's transversions.
The match survived 144 of 1,779 informative regional replacements and
48 of 1,103 pooled replacements. These substitutes share population
history and can contribute to the frequency estimate. Neither control
gives a false discovery rate for the original genome-wide search.

## Two regions to inspect

**Chromosome 3, 64–72 cM.** A three-person group from Koksijde
(KOS006), Rákóczifalva-Bagi-földek (RKF116) and Chémeré
(fra016_France) ranked ninth on the pooled one-per-chromosome list.
Their calendar ranges overlap. The comparison favored the same copy
over the alternatives on both marker classes, with 1,416 jointly
observed usable positions. Three of 111 informative substitutions
retained the match. Inserting a shared core at this position led to
365 detections in 500 trials. Age discrimination reached 84.2% under
ordinary conditions and 76.4% under stress. The same window supported
67 pooled triples. Its local background deserves scrutiny before
assigning the three people a common haplotype.

**Chromosome 11, 64–72 cM.** The highest pooled priority involved
four people at Baq'ah (I3985, I3987, I6464 and I6564). Both marker
classes favored a common copy in all four triples. Yet the core crosses
the [earlier study's centromere mask](outputs/mask_input.tsv), and the
largest internal gap between usable positions is 3,565,173 base pairs.
The smallest transversion advantage over a competing explanation was
only 0.071 natural log units. Of 500 insertions, 225 passed the local
checks at a given position and none passed the complete direct screen.
The age test fell from 81.6% to 72.2% under stress. Map flags were
added after ranking and left the original lists intact.

These are examples of what to review. Neither establishes a phased
copy, a new relationship, a route of movement or a historical date.
The [review table](outputs/review.tsv) gives coordinates and the
separate tests for every chosen item.

## Toolkit decision

The useful component is a read-only list of locations, possible
carriers, family and date constraints, marker gaps and competing
copy explanations. It can be built from the existing network interfaces
plus public genotype data. The [family relationship explorer](../30_family_haplotypes/README.md#family-relationship-explorer)
remains available for examining inheritance within a proposed family.

Keep the dating score and discovery thresholds in this study.
The ranking failed the required gain over simpler rules, including
when each chromosome supplied at most one item. The next discriminating
test would use independently established copies and breakpoints,
then check how often a search from one supporting pair can find the
remaining carriers without admitting more background matches. The
present experiment used one observed allele per person per site.
It leaves family-phased templates, larger carrier sets and continuous
age estimates open.
