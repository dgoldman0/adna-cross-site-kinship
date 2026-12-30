# Study 81. Regional ancestry across changing families

**Across 100 simulated generations, we could usually identify both regional partners of a community known to have two connections, even when different families accounted for each. Tracking changes in multichromosome patterns added little.** Given a middle community known to have both connections, the model ranked the correct early and late populations first in 1,430 of 1,536 comparisons. Using the same local measurements without the associations across chromosomes gave 1,429 correct choices.

Discovering which communities had both connections was harder. With sparse DNA from eight people per community, the model accepted **131 of 1,536 true corridors** and one false corridor. The comparison without cross-chromosome associations accepted **139** true corridors and one false corridor. Across 768 simulated networks the model with changing groups recovered both true corridors without an error just seven times. A missing corridor carries little weight against shared ancestry under these conditions.

[Explore the five histories and three time spans](figures/affinity.html) · [Design and decision rules](DESIGN.md) · [Methods and reproduction](METHODS.md)

![Regional connections with different settlements on the two sides. Ranking reached 93.1 percent and discovery recovered 8.5 percent of true corridors.](figures/affinity.png)

## What counts as a population connection?

Suppose that four early and four late communities are plausible relatives of four communities in between. One settlement in a middle community shares regional ancestry with an early group. A second settlement there shares regional ancestry with a later group. Together those observations establish two population connections. The families in the two settlements need never have intermarried. We call the two connections a corridor. The term describes a pattern of affinity across time and leaves the direction of movement open.

In [Study 78](../78_ancestry_through_turnover/README.md), the distinction between the two sets of families determined whether a route counted as real. Here the two connections count in their own right. We generated neighboring regions from the same broad European ancestry mixture. They shared older provincial ancestry, then accumulated regional differences before splitting into sister populations. The main comparison spans two intervals of 50 generations each, about 2,500 years in all at 25 years per generation. Four people from each middle settlement represent its community. No two sampled people in a settlement share a parent or grandparent.

We tested every possible pair between neighboring periods and every possible triple across all three. Two of the four middle communities have both connections. One has only the earlier connection and one has only the later connection. Each test therefore has rivals that look convincing on one side. Three alternative histories have no true corridor. The [network design](DESIGN.md#target-network) gives the full comparison.

## Where the information comes from

For each middle community with two real connections, there are 16 possible pairs of endpoints. Random choices succeed 6.25% of the time. Even perfect knowledge of one side gives only 25% if the other endpoint is chosen at random. The first numerical column below shows the fraction of correct first choices. The second asks how many true corridors clear a cutoff when all 64 possible triples compete and the model can abstain. Each method has its own cutoff, calibrated on separate histories.

| Evidence | Both endpoints ranked first | True corridors accepted out of 1,536 | False corridors accepted |
|---|---:|---:|---:|
| 1,710 background markers and ancestry estimates | 86.7% | 21 | 1 |
| Also include the 1,091 focal markers | 93.0% | 118 | 1 |
| Also include local allele patterns and their frequencies | 93.0% | 139 | 1 |
| Also include associations within fixed groups | 93.0% | 131 | 1 |
| Also follow members as their partners change | 93.1% | 131 | 1 |
| Shuffle the people independently by chromosome before measuring associations | 92.8% | 139 | 1 |
| Use only the associations within fixed and changing groups | 8.6% | 1 | 12 |
| Use only the associations with changing partners | 7.1% | 1 | 20 |

[All rankings and calls](outputs/performance.tsv) · [Paired differences](outputs/contrasts.tsv) · [Whole-search error rates](outputs/limits.tsv)

The extra associations changed recovery by **−0.52 percentage points** relative to the same local measurements. Two of 768 networks gained a correct corridor and ten lost one. With the original cutoffs held fixed, the paired 95% interval was −0.98 to −0.13 points. [Resampling the calibration histories too](outputs/recalibration.tsv) widened it to **−2.08 to +0.65 points**. The data are consistent with a small effect in either direction. A second set of 768 networks gave 124 correct calls with changing groups, 122 without them and 126 after shuffling. None of the tested settings met the [five-point improvement criterion](outputs/decision.tsv).

At the level of individual connections, the model accepted 899 of 4,608 true links, compared with 894 without cross-chromosome associations. When forced to choose a partner among four, it ranked the correct population first 97.1% of the time. Against just the other candidate from the same province, it succeeded 97.4% of the time. This shows resolution within the broader background of these simulations. It depends on how much regional differentiation the populations had acquired.

### Why so few corridors cleared the cutoff

A strong connection on one side could make a spurious pairing on the other look convincing. In the model with changing groups, all nine [false corridors at or above the calibration cutoff](outputs/false_maxima.tsv) had one true connection. Seven came from histories where a settlement continued into the final population. Across **all five histories together**, 17 of 768 evaluation trials had at least one false corridor (2.2%, 95% interval 1.4–3.5%). The one false call in the table concerns just the history with different settlements.

The difference between ranking and discovery matters for historical use. When every middle community had exactly one connection, the model reported four false corridors across 768 networks. When the two ends shared regional ancestry that bypassed the sampled middle, it reported none. Conversely, in the main experiment the model made no corridor call at all in 643 of 768 networks even though every one contained two. In the [fresh simulations](outputs/fresh.tsv), scoring each path by its weaker side raised recovery from 124 to 137 corridors with changing groups. The ungrouped comparison recovered 141 by the same rule.

## When the answer changes

**The later population’s relationship to the middle settlement mattered.** When the settlement related to the early population continued into the late one, the model accepted 1,042 of 1,536 true corridors (67.8%). Different settlements gave 131 (8.5%). In the first history the later people descend from the sampled settlement's population. In the second they share an older regional source with a separate settlement. That change strengthens the later connection as well as preserving continuity. The difference cannot be assigned to family turnover alone.

Increasing the number of people or observing both copies of each chromosome also helped. In the following comparisons, different settlements still account for the two connections. Each cell gives the percentage of true corridors recovered by the model **with changing groups / without cross-chromosome associations**. The three time spans reuse histories and cannot count as independent replications.

| Total span | 8 sparse observations | 16 sparse observations | 16 fully observed diploids |
|---|---:|---:|---:|
| 40 generations | 11.1 / 10.8 | 45.4 / 46.0 | 100 / 100 |
| 100 generations | 8.5 / 9.0 | 27.9 / 29.9 | 97.7 / 99.2 |
| 200 generations | 5.1 / 6.6 | 20.4 / 22.2 | 74.7 / 88.3 |

[Recovery intervals](outputs/intervals.tsv) · [Each interval separately](outputs/sides.tsv)

The two sparse 200-generation tests exceeded the 5% error limit for individual connections with changing groups (5.2% and 5.3%). Corridor calls passed the error limit. Fully observed diploids still lack markers absent from the phased donor panel.

When the regional populations had only two generations to diverge before the sister populations split, the original model ranked 38.7% of the endpoint pairs correctly and accepted **zero** true corridors. The ungrouped comparison ranked 39.3% correctly and also accepted zero. This stress test used the original cutoffs. The 93.1% ranking result assumes substantially differentiated regional sources.

### Does the choice of markers help?

Adding 1,091 markers to an existing background helped in the first experiment. A [separate comparison at equal marker counts](outputs/fresh_comparisons.tsv) asked whether those focal regions were a particularly informative choice. We matched background markers to the focal markers on frequency and callability. The 1,091 focal markers ranked both endpoints correctly in 71.9% of trials and recovered three true corridors. The 1,091 matched markers reached 81.6% and recovered 35. With another 619 shared background markers the corresponding counts were seven and 34. The panels differ in spacing, linkage and how the markers were selected. These comparisons favor distributed markers for this population task, without isolating the reason.

## What complete pattern turnover could reveal

In a separate [positive control](outputs/positive.tsv), we gave each region a distinctive set of associations while keeping every member equally common in every region. The group changed from eight members to eight others in two steps, retaining four at each step. Each retained member became associated with a new partner. Whether the two tended to occur together or apart depended on the region. We supplied the correct sequence of groups. This is a favorable test of the measurement.

With 64 people per community and complete observations, following changing partners correctly ranked **99.95%** of endpoint pairs. Comparing fixed pairs gave 6.49%. With eight people, accuracy fell from 60.2% with complete observations to 6.4% after randomly masking half the states. In the latter test only 734 of 2,048 correct pairs had enough measurements for a score. The denominator includes those we could not assess. With 64 people and that same masking it reached 91.4%. Even with complete observations at 64 people, reducing the imposed coupling to half the pairs on average cut success to 25.8%.

The control identifies a specific observation that could make changing groups useful. A retained member would have to preserve a regional association with successive partners that the individual frequencies miss. We imposed that relationship in the control. The neutral simulations allowed ordinary inheritance and drift to generate associations and tested 24 possible sequences. They supplied no comparable advantage. They also did not establish that a naturally occurring pattern actually went through complete replacement.

## Consequences for historical work

Use population-wide allele evidence to rank regional affinities and report the two sides separately. A well-supported connection can survive a change of families. The current simulations give no reason to promote a corridor because an overlapping sequence of Atlas patterns accompanies it, or to exclude a connection because the sequence is missing.

All 25 [local definitions](outputs/states.tsv) were partially represented. Eight remained after excluding intervals flagged for deep ancestry or structural variation in [Study 73](../73_regional_lineage_markers/README.md). **None of the 24 sequences remained intact**, including the example involving chromosomes 5, 6, 7 and 12. The screening flags indicate overlapping intervals. They do not prove that a specific local pattern has a particular origin. The reduced comparison added 239 markers and the eight remaining states to the background and recovered 45 corridors. No historical population was ranked, and no change to the public network follows from this experiment.
