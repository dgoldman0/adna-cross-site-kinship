# Study 78. Can a sequence of changing patterns identify a line of descent?

**The simulated burials usually identified the community involved in both contacts. They gave little indication of whether the same families connected the two.** We held the earlier and intermediate samples fixed and changed which families contributed to the final population. Forced to pick one of two communities, the model including the Atlas groupings picked the community involved in both contacts in 496 of 512 continuous histories and 503 of 512 interrupted histories. It made the same choice on both sides of 491 pairs.

![When the model had to choose, it favored the intermediate community in 496 continuous and 503 interrupted histories. When it could abstain, those numbers fell to 13 and 12.](figures/results.png)

## What happened to the DNA?

We simulated small communities with two successive exchanges of parents. One branch of the intermediate community received five parents from the early population. A second branch received five from a different population with similar ancestry. The two branches had children separately. Halfway through each continuous history, five members of the first branch became parents in the later community. In the paired interruption the five came from the second branch. A competing community shared the same expected ancestry proportions. It contributed nobody to the final population.

The main test used southern and northern European founders, eight observations per community and 20 generations per step. At 25 years per generation, the endpoints were 1,000 years apart. **All 20 members of the last generation descended from the early population in all 512 continuous trials.** A median of 5.91% of their mapped autosomal DNA followed that route, ranging from 1.31% to 16.74%. In the interrupted histories the fraction was zero. The difference between the histories was real, even where the available markers gave the model little power to detect it. [Founder contributions and endpoints](outputs/truth.tsv)

## What the methods could establish

We calibrated a separate cutoff for each method using simulations with no qualifying route. A call had to beat the most demanding cutoff across six alternative histories. A tie or abstention counted as a miss for a real connection. All rows below concern the same 512 pairs. A forced choice just ranks the two communities. For an interrupted history the correct route decision is to abstain.

| Evidence | Preferred the middle community when connected | Preferred it when interrupted | Correct route calls | False calls on interruptions |
|---|---:|---:|---:|---:|
| Genome-wide background, dates and coverage | 490 | 494 | 23 | 17 |
| Include focal markers in genome-wide sharing | 495 | 502 | 17 | 11 |
| Include separate states and local blocks | 495 | 500 | 14 | 9 |
| Add grouping and joint carriage | 496 | 503 | 13 | 12 |
| Group observations alone | 276 | 279 | 9 | 15 |

The grouped comparison recovered 2.54% of real routes (95% interval 1.49–4.30%). It fell 10 choices behind the strongest baseline, a difference of −1.95 percentage points (paired 95% interval −3.52 to −0.59). The [design](DESIGN.md) called for 410 correct choices and at least 26 more than the best baseline. The grouped comparison made 499 abstentions and no wrong-community call on genuine routes. At the same cutoff it also made one false call in the shared-source control. The route statistic was higher for the genuine history than its interruption in 272 of 512 pairs. [Forced rankings](outputs/forced.tsv) · [Cutoffs, other controls and intervals](outputs/operating.tsv) · [Paired differences](outputs/gain.tsv) · [Individual choices](outputs/paired.tsv)

| Sources | Generations per step | Correct grouped calls under sparse sampling | False calls on interruptions | Correct with both copies observed |
|---|---:|---:|---:|---:|
| European | 5 | 34 | 29 | 109 |
| European | 10 | 10 | 21 | 90 |
| European | 20 | 13 | 12 | 49 |
| European and East Asian | 5 | 6 | 14 | 26 |
| European and East Asian | 10 | 20 | 28 | 50 |
| European and East Asian | 20 | 20 | 12 | 34 |

Each cell counts 512 trials. The false-call limit was 25 per alternative. Both copies means that every retained marker was phased and observed. The ancestry of founders, their grouping, the mating process and the limited marker grid constrain these results. The experiments did not sample cases where the simulated route left no DNA. A separate decision for loss of genetic contribution is therefore unavailable.

## Did the patterns themselves change in order?

We asked whether each of the three definitions showed its strongest positive association between its two parts at the expected time. For the 24 triples in both orientations, at least one such sequence occurred in **62 continuous histories and 74 interruptions**. Both histories met that criterion in 50 pairs. In 12 pairs only the continuous history qualified, and in 24 only the interruption did. These are descriptive counts using the full census and phased state estimates. They show how easily a search over definitions can find an orderly sequence when different families account for the two contacts. The grouped model's winning assignment met this condition only twice on the connected side and three times on the interrupted side. [Selected assignments](outputs/selected.tsv)

For the [fixed eight-member middle group](../PATTERN_ANCESTRY.md#a-worked-example-from-the-atlas), just one continuous history had the three peaks in order. Its endpoint correlation in the final population was 0.239. Of the 512 continuous histories, 111 had absolute correlation below 0.10 and 56 had effectively constant scores. **None met both the peak and low-correlation conditions.** After adjustment, three met both and the model called no route in those three. The two ten-member variants adding 9 and 16 or 1 and 10 each recovered 13 connections with eight false calls on interruptions. This leaves the specific application to complete turnover open. [Conditional counts](outputs/strata.tsv)

The [donor alignment](outputs/harmonization.tsv) explains an important limit. The phased public data supported 1,091 of 1,403 focal positions across the route and parent definitions. Of the rest, 203 were absent and 109 had ambiguous strand. All 25 local states in the route search were incomplete. Probabilistic Atlas templates can have very little support in these modern donors. For example, 13 of 32 states used across both tests reached the minimum scale of 0.00001 under phased European calibration. The study uses posterior probabilities on the verified columns. It supplies neither true historical carrier labels nor a frequency-matched reconstruction of the ancient populations. The proposed enrichment of exact turnover cases and replay in historical layouts consequently remain unqualified. [State inventory](outputs/markers.tsv) · [Reference estimates](outputs/discovery_states.tsv)

## Why sampling one family branch looked so successful

An intentionally biased sample took all eight middle observations from the branch that received the early migrants, including four siblings. It produced 491 correct grouped calls. Genome-wide agreement including the same markers reached 498. The sample design itself told the model which branch mattered. Conversely, thinning by observed allele agreement left just one final representative in every main trial. The grouped method needed two and always abstained. [Actual sample sizes](outputs/sample_sizes.tsv)

We followed up on fresh seeds. The model divided the eight middle individuals into two sets of four by genetic similarity on alternating chromosomes and measured endpoint agreement on the others. It recovered the division in 2,044 of 2,048 checks across the two candidates and chromosome allocations. These checks reuse the same 512 histories. Correctly assigning people to groups still leaves the question of which group received the ancestors. Adding the division to conventional sharing yielded 22 correct choices. Using the known division also yielded 22. Adding Atlas structure to the comparison with linked markers raised the count from 22 to 23, with 24 false calls on interruptions. Omitting the common states on chromosomes 5 and 6 yielded 26 correct choices. This exploratory test concerned two completely isolated branches. [Follow-up results](outputs/branches.tsv) · [Paired choices](outputs/branch_pairs.tsv)

## Scope and reproduction

The [technical controls](outputs/imposed.tsv) fixed marginal frequencies and moved a four-member group one locus per period for five periods. With 64 people and strong association, a positive association between the two halves in all periods occurred in 511 of 512 histories. It also occurred in 224 after breaking the middle association. Identical observations given opposite labels allowed exactly 50% classification. The [earlier Atlas controls](outputs/atlas.tsv) reproduce the published counts directly from the frozen report. Neither test follows real descent.

See the [series methods, departures from the design and reproduction instructions](../PATTERN_METHODS.md). The results support studying independent contacts as separate events. They do not support a historical claim of descent through the same population on the basis of pattern overlap.
