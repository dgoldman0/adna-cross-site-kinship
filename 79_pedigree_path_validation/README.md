# Study 79. Which parent connects a grandparent to a child?

**In the same-source simulation, genome-wide sharing identified the connecting parent in 468 of 512 families. The proposed two-sided pattern score alone identified 13.** An ordinary combination of predictors made 415 correct assignments. Adding the pattern score to those same predictors produced 414. Both parents contributed to the child, so resemblance to the child alone could favor either one.

![Genome-wide sharing led the parent identification test. The combined model made 415 correct choices before the grouped score was added and 414 after.](figures/results.png)

## How much DNA survived?

The simulation recorded the source of every transmitted marker on the measured portions of chromosomes 5, 6, 7 and 12. The intermediate parent received a copy from the grandparent in every family. The grandchild inherited the grandparent's DNA across all the measured positions in all four regions in only 28 of 512 cases. In 34 cases no region passed in full. Three of those children inherited some measured positions in one region. The other 31 inherited none in the four regions. Genome-wide sharing still identified 32 of the 34 connecting parents.

These [inheritance records](outputs/inheritance.tsv) describe the origin of the measured positions. The values 0, 1 and 2 mean no positions, some positions or all positions in that region came from the sampled grandparent. In the decoy test the two true parents have been replaced as candidates. The code records the child's actual inheritance from the sampled grandparent even there. Inheriting an interval does not by itself demonstrate possession of an Atlas state.

## A test with missing observations

We sampled the marker masks of the eligible historical families. We tested whether a candidate resembled the grandparent on one part of an intermediate definition and the child on the other, taking the weaker of those two scores. Both candidates needed coverage on the same states. Each candidate could use the best of the 24 definitions in either orientation. The two-sided method made eight mistakes and abstained 491 times in the same-source test. Genome-wide agreement across the 2,801 retained markers abstained 44 times and chose the wrong parent zero times. It made nine calls when the sampled grandparent came from neither line and 19 when both candidate parents were decoys, each out of 512 trials.

With half the parents' remaining calls removed, the ordinary combination recovered 153 cases and the augmented combination 165. This difference of 12 choices, or 2.34 percentage points, fell short of the five-point criterion. Even the better result reached only 32.2% recovery. The original and further thinned samples use the same simulated families. [All conditions](outputs/benchmark.tsv) · [Individual assignments](outputs/simulated.tsv) · [Differences and intervals](outputs/gain.tsv)

## Why the historical ranking remains closed

Study 74 recorded 153 three-generation paths. We lost 61 with only one recorded parent, seven without a consistent ordering of birth years and 29 after applying component, role and identity rules. The [56 remaining paths](outputs/selection.tsv) provided 25 distinct couples at three sites and **six independent family groups**. Nine paths were outside the Carpathian panel. Counting all reported links reduced the six groups to five. Fourteen of 38 longer paths had two recorded candidates at both steps before other checks.

The [source records](outputs/evidence.tsv) show that earlier analyses of these genomes helped establish the parent relationships. A historical comparison with ordinary kinship would therefore reuse evidence. Furthermore, a one-sided sign exchange needs at least five independently favorable groups even if there are no regressions. In a simple model where one group in ten benefits and the rest tie, six groups give a probability of 0.0055% of reaching five favorable groups. This is an illustrative power calculation for that response model. Small benefits distributed across every family would behave differently. [Family counts](outputs/family_counts.tsv) · [Power calculation](outputs/power.tsv)

The combined score failed the required gain in the simulations, and the historical families provide little independent replication. We did not rank real parents, test longer pedigrees beyond eligibility, or promote a family score to population analysis. [Design](DESIGN.md) · [Reproduction](../PATTERN_METHODS.md)
