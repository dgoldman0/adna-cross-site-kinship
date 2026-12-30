# Study 82. Can linked markers reveal regional population connections?

**Yes, when we can tell which alleles occur together on a chromosome copy.** In two simulations spanning 200 generations, adding linked patterns raised recovery of regional connections by 15.4 and 17.2 percentage points with complete, phased data. Fixed marker pairs accounted for most of the gain. We found little additional benefit from following changes in the membership of larger patterns.

For the sparse ancient DNA that motivated the project, the answer remains more limited. In the [primary test](DESIGN.md) over 100 simulated generations, we observed one random copy per marker in eight people per community. We recovered 188 of 1,536 true corridors with linked patterns and 193 from the individual markers. The repeat recovered 209 and 224 respectively. These results give us a reason to test phase quality in real ancient samples before using linked patterns to promote a historical connection.

[Explore all six experiments and compare methods](figures/phase.html) · [Methods and reproduction](METHODS.md) · [Population study synthesis](../PATTERN_ANCESTRY.md)

## A population connection can survive a change of families

Imagine a valley where one settlement shares regional ancestry with an earlier group and another shares ancestry with a later group. Together those connections form a corridor through the valley. They count even if the two sets of families never intermarried. We asked whether DNA could identify both regional partners among nearby alternatives. The simulations allow the combinations of alleles within each population to change by inheritance, recombination and drift.

Each network has four early, four middle and four late communities. Of the 64 possible corridors, two are real in the family turnover experiment. We searched all 64 and allowed the model to abstain. Separate calibration networks included a divided set of connections, related endpoints that bypass the middle and networks with no matches. We set a limit of 5% on the fraction of test networks with any false corridor call across five histories.

This distinction matters. With eight sparse samples spanning 100 generations, we could rank the correct pair of partners first **93.5%** of the time if we knew the middle community had two connections. When we had to discover which connections existed, only **12.2%** of the true corridors cleared the cutoff. A high ranking can guide a comparison. A missing call leaves considerable uncertainty.

## When knowledge of phase helped

Phase tells us which alleles a person inherited together on each chromosome copy. The original 200-generation result prompted a [separate experiment](PHASE_DESIGN.md) with fresh pedigrees, new fits and new calibration networks. It used the same set of donors and markers. Both experiments sampled eight people per community at three times, 100 generations apart.

| Information available in the fresh experiment | Individual markers | With linked patterns | Change in percentage points, paired 95% interval |
|---|---:|---:|---:|
| Both copies at all sites, phase known | 1,116 | 1,380 | +17.2 [10.9, 21.5] |
| Exchange copies at 10% of sites | 1,116 | 1,331 | +14.0 [7.4, 18.2] |
| Exchange copies at 25% of sites | 1,116 | 1,286 | +11.1 [3.6, 14.5] |
| Both copies at the sites covered by the ancient samples, phase known | 244 | 342 | +6.4 [0.3, 12.2] |
| One consistent chromosome copy at covered sites | 150 | 159 | +0.6 [−2.1, 3.2] |
| One random copy per covered marker | 105 | 120 | +1.0 [−2.3, 3.1] |

All counts are out of 1,536 true corridors. [Recoveries and false calls](outputs/phase_performance.tsv) · [Paired differences](outputs/phase_contrasts.tsv) · [Error across all histories](outputs/phase_limits.tsv)

The first three rows hold every person's genotype constant. Randomly assigning the two copies at every marker reduced the linked model's recovery from 89.8% to 80.1%. It still had access to associations within each person. Shuffling observed alleles among people independently at each marker preserved every community frequency and brought recovery down to 73.2%, close to the 72.7% obtained from individual markers. Both who carries the alleles and which copy carries them contributed information.

With complete phase, the linked model accepted zero false corridors in the turnover history and the individual-marker model accepted one. Across all five histories, 18 of 768 test networks had at least one false call with the linked model, compared with 19 for individual markers. Both methods already ranked the correct partners first in more than 99.8% of cases given a connected middle. Most of the practical gain came from accepting true connections while screening out plausible rivals.

[![Recovery and paired intervals for six observation conditions across 200 simulated generations.](figures/phase.png)](figures/phase.html)

## How much of the pattern matters?

We arranged the same 1,536 markers into 256 windows at each of three genetic distances. Each window has two blocks of three markers. A four-marker configuration retains one anchor in each block and chooses one of two nearby partners for each anchor. In the changing comparison, the first step replaces a partner on one side and the second replaces a partner on the other. We compared how the associations changed while allowing all of the individuals to turn over.

| Measurements with complete phase | First 200-generation experiment | Fresh 200-generation experiment |
|---|---:|---:|
| Individual markers and background ancestry | 1,173 | 1,116 |
| Add pairs within each three-marker block | 1,183 | 1,232 |
| Add fixed pairs across blocks | 1,366 | 1,360 |
| Add fixed three- and four-marker associations | 1,388 | 1,379 |
| Allow a partner to change at each step | 1,410 | 1,380 |

In the fresh test, **fixed pairs increased the count by 244 corridors.** The full model increased it by 264. Allowing substitutions added just one recovery over fixed groups. The paired interval for that last increment ranged from −0.7 to +2.4 percentage points. The simulations give us no basis for inferring that a particular pattern changed membership in history.

Short distances mattered. With the same individual markers and within-block pairs available to both models, adding combinations across 0.06–0.44 centimorgans yielded 1,377 recoveries. Across 1.77–2.15 centimorgans it yielded 1,226. The short-distance advantage was 9.8 percentage points [4.3, 17.7] in the fresh experiment and 7.9 points [1.2, 14.0] in the first. The distance refers to separation between blocks. Different pairings can also differ in their initial associations.

We then asked how much a [simpler score](outputs/pairs_only.tsv) could recover. We added just the fixed pairs across blocks at one distance to the individual markers. In the two fully phased 200-generation experiments, the shortest pairs raised recovery by 7.8 and 10.8 percentage points. The longest pairs added 0.8 and 1.0 points. This exploratory comparison uses the same networks as the preceding tests.

The associations themselves contained regional information even after a partner changed. When the only choice was between the true partner and another population from its province, [short-distance association after replacement](outputs/phase_similarity.tsv) chose correctly 86.0% of the time with full phase. The same comparison with sparse random copies reached 53.6%, against 50% for a random choice. A pattern can retain a clue to affinity after a substitution while adding little to stronger available evidence.

## What can we use with sparse ancient DNA?

The original simulations show why the length of the study period matters. A corridor spans two equal intervals. The table gives the difference in recovery when we add linked measures to the same sites, in percentage points.

| Total generations | Eight sparse samples | Sixteen sparse samples | Eight fully phased samples |
|---|---:|---:|---:|
| 40 | −3.2 [−5.3, 1.1] | +1.6 [−2.9, 5.6] | +0.1 [−0.1, 0.2] |
| 100 | −0.3 [−2.3, 2.1] | +0.2 [−4.6, 4.2] | +3.8 [1.7, 5.4] |
| 200 | +0.7 [−2.0, 2.8] | +0.8 [−2.1, 5.0] | +15.4 [9.9, 19.4] |

[Original searches](outputs/performance.tsv) · [Paired intervals including recalibration](outputs/contrasts.tsv) · [Decision on the primary test](outputs/decision.tsv)

At 40 generations with full phase, individual markers already recovered 1,535 of 1,536 corridors. The larger gain at 200 generations partly reflects more room for improvement. In a separate stress test we shortened the period of regional differentiation before the split from twelve generations to two. At 100 generations neither main model accepted any true turnover corridor at the original cutoffs, even with complete phase. Regional differentiation places a substantial limit on discovery.

The ordinary sparse observation can draw a different chromosome copy at every marker. Even when two communities represent the same region, this can obscure which alleles occur together. In an [artificial control](outputs/positive.tsv), each region had a distinctive changing four-marker association with identical single-marker frequencies. Following substitutions chose the right partner among four in 100% of comparisons with 16 complete copies, 64.7% with eight consistently sampled but incomplete copies and 25.8% with the ordinary sparse observations. Chance gives 25%. These observations have limited power to exclude real organization.

### The regional Atlas markers

[Study 73](../73_regional_lineage_markers/README.md) found 452 regional haplotypes at 449 distinct clusters worldwide. Only 54 clusters had two or more sites both aligned and variable in our European reference sample. Just 26 retained every constituent as a variable marker. The [inventory](outputs/atlas.tsv) distinguishes the unassessable intervals from those we tested.

In those 54 clusters we compared the same 141 markers, first individually and then with 151 within-cluster associations. With eight sparse people at 100 generations, recovery went from 77 to 70 corridors. In the fresh fully phased experiment at 200 generations, both methods recovered 583. These results concern site combinations in the represented intervals. They leave the utility of the original worldwide haplotypes unresolved.

**For the population studies, short linked pairs are the first measurement worth validating in data with reliable phase.** The masked two-copy experiment suggests that recovering both copies could matter even with incomplete coverage. It assumes that phase is known at the surviving sites. No imputed or historical samples were tested for accuracy here. For ordinary single-copy ancient calls, use the individual markers as the baseline and keep missing connections open.
