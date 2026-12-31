# Study 90. Can several ambiguous fragments identify a minor ancestry source?

**The 93 regional mini-Ys rarely supplied enough fragments to decide.** We gave the scorer the exact locations of a simulated 2% contribution and a choice between two source groups. In 51,584 placements, ten yielded weak mini-Y evidence on two chromosomes and none on three. Even when we could choose the most informative weak fragments anywhere in each donor's recorded genome, only eight of 403 donors had at least three such chromosomes. The [registered test](DESIGN.md) therefore lacked sufficient support.

We could test the idea more often with other markers. Combining weak signals from common variants on different chromosomes improved accuracy from 55.60% to 58.07% at 2%. That comparison set stronger clues aside. When we required the entire contribution to lack strong clues, too few source groups remained to establish a gain. A broader collection of rare patterns also gave no clear advantage over the strongest single clue.

[Primary decision](outputs/decision.tsv) · [Figure](figures/fragments.pdf) · [Reproduction and table guide](REPRODUCE.md)

## What the scorer knew

[Study 85](../85_outlier_source_attribution/README.md) searched a person's genome for a minor contribution and tried to name its source. [Study 89](../89_mini_y_demographic_profiles/README.md) asked which earlier person most closely resembled the later person across the genome. A small contribution might tell us little about that overall ranking while still carrying information about the particular people who contributed it.

Here we used [403 public ancient donors from 259 sites](outputs/donors.tsv) in ten fixed comparisons. For instance, given fragments from a person buried in Italy or Spain, could the scorer choose the right group? We used sampling locations as labels. People grouped under the same modern country can differ in date, ancestry and sequencing quality. The task measures recovery of the donor's group, and the two choices can be much easier to separate in some comparisons than in others.

The [reference observations](outputs/sources.tsv) came from separate sites and families. We compared how frequently a local pattern occurred in the two groups. A *weak* clue favored one group by a factor of at least 1.1 but less than 3. We set stronger clues aside, kept at most one weak observation per chromosome and summed the signed log frequency ratios. Missing patterns contributed nothing. With two unequal clues the sum always follows the stronger one. **A third chromosome gives two agreeing clues the opportunity to overrule a stronger, misleading clue.**

For each donor we placed fragments randomly 128 times at each ancestry share. We spread the contribution across all 22 autosomes and counted a local pattern only when the whole interval fell inside the known fragments. We first supplied all of the donor's recorded observations inside them. This favorable test removes interference from the background person. The actual ancient observations remain sparse and unphased. A separate test mixed the donor and background observations. Neither test reconstructs the true transmission of a particular ancestral chromosome.

## How often could pooling change the answer?

| Simulated share of diploid length | Placements with any regional mini-Y | Weak regional clues on exactly two chromosomes | Weak regional clues on at least three | At least three after mixing, also detected in donor |
|---|---:|---:|---:|---:|
| 2% | 1,072 | 10 | 0 | 0 |
| 5% | 2,628 | 71 | 2 | 0 |
| 10% | 4,977 | 194 | 27 | 1 |

Each row contains 51,584 [placements](outputs/coverage.tsv) of the same 403 donors. At 2%, an [analytical check](checks/opportunity.tsv) gives an expectation of **0.19 placements with at least three weak regional clues**. We calculated how far each fragment could move while covering an observed pattern and combined those probabilities over chromosomes. The zero count is compatible with a small positive probability under this particular placement model.

The shortage begins before any fragments are drawn. Only 132 donors had a regional mini-Y call anywhere in their recorded genome. Of those, 87 had a weak clue for their source comparison, 20 had weak clues on at least two chromosomes and eight had them on at least three. Giving the scorer the donor's period and requiring adequate contemporary reference data left only three donors with weak clues on at least three chromosomes.

Among the [eight eligible donors](outputs/selected.tsv), pooling agreed with the strongest clue in all eight cases. Both chose correctly for seven. Three donors represented only the Colombian side of the Argentina–Colombia comparison and one represented only the Russian side of the Russia–Ukraine comparison. The remaining four comprised three people from China and one from Siberia. No contrast reached three eligible sites per side. Seven correct choices here cannot estimate performance on balanced alternatives.

## What changed with more markers?

![Numbers of placements with at least three weak chromosomes and gains in accuracy across marker sets and ancestry shares.](figures/fragments.png)

[Full-size figure](figures/fragments.pdf) · [Coverage and rankings by source](outputs/coverage.tsv) · [Descriptive intervals](checks/uncertainty.tsv)

The first comparison below admits all 3,131 Atlas rare clusters, including widespread and two-position patterns. The second sums the evidence from common variants inside each known donor interval. We excluded the rare-cluster positions from that comparison. The table compares the sum of at least three weak chromosome scores against the strongest of those scores in the **same placements**. Each method qualifies different placements. The interval estimates come from an additional analysis resampling burial sites within each source.

| Marker set | Share | Qualifying placements | Strongest | Pooled | Gain in percentage points, with 95% interval |
|---|---:|---:|---:|---:|---:|
| All rare clusters | 2% | 337 | 55.20% | 54.31% | −0.89 [−6.09, +4.25] |
| All rare clusters | 5% | 2,897 | 58.43% | 59.51% | +1.08 [−1.15, +3.22] |
| All rare clusters | 10% | 10,057 | 55.09% | 56.21% | +1.12 [−1.61, +3.86] |
| Common variants | 2% | 50,115 | 55.60% | 58.07% | +2.47 [+1.69, +3.26] |
| Common variants | 5% | 45,445 | 54.38% | 56.11% | +1.73 [+0.40, +3.45] |
| Common variants | 10% | 39,685 | 53.03% | 54.01% | +0.98 [−1.57, +3.91] |

Counts include every qualifying placement. We averaged accuracy over repeated placements within each donor, donors within each site, sites within each source, and both sources in each contrast. Each complete contrast received equal weight. At 2%, the rare-cluster comparison could use both sides in nine contrasts covering 109 of the 112 qualifying donors. The common-variant comparison covered all 403 donors. Longer fragments can make individual chromosome scores strong enough to leave the weak category.

We also allowed deliberate selection of weak rare patterns across the entire donor genome. The [broader collection](outputs/selection.tsv) yielded 284 donors with at least three weak chromosomes. Nine contrasts met the site minimum, covering 274 donors at 191 sites. Pooling corrected 31 wrong choices and spoiled 21 correct ones. Balanced accuracy rose from 56.45% to 59.70%, a gain of 3.24 percentage points with a 95% site bootstrap interval from −3.29 to +9.97 points. Scoring individual variants at those same positions gave 57.88%. This selection exaggerates how often a small contribution can provide the required markers.

## Does the result hold when every clue is ambiguous?

There is a difference between ignoring a strong clue and having none available. In the [additional check](checks/DESIGN.md) we removed whole placements whenever the method detected any strong clue. At 2% the common-variant comparison fell from 50,115 placements to [1,042 placements in 61 donors](checks/all_weak.tsv). Only three source pairs met the site minimum, below the required four. Pooling gained 3.92 percentage points across those three pairs and lost 3.63 points across all five pairs with observations on both sides. For the broader rare clusters, the intervals at 5% and 10% included zero. The regional mini-Ys remained too sparse.

Using **all** common variants inside the known fragments gave 66.45%, 68.45% and 69.38% accuracy at 2%, 5% and 10%, respectively. At 10%, none of 999 [site-label permutations](outputs/control.tsv) matched the result (one-sided p = 0.001). Even the 2% test averaged about 1,668 measured common positions per placement. Evidence varied considerably by source. At 2%, accuracy was 91.85% for Argentina versus Colombia and 50.90% for Hungary versus Croatia.

For an independently located minor contribution, these results favor using the available common variants throughout the fragments. They give some evidence that weak chromosome scores can help one another. They leave open whether a set of genuinely ambiguous mini-Ys could identify a source in a denser archive. They do not validate finding the fragments, reconstructing a migration or tracing descent from an individual burial.
