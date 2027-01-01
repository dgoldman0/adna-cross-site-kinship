# Study 76. Marriage networks and the persistence of genetic patterns

**Opening four isolated communities to intermarriage nearly erased the association among parts of a genetic pattern, even as more children carried the complete pattern.** With founders drawn from Europe and East Asia, the [excess joint carriage](outputs/trajectory.tsv) of pairs fell by 93% in four generations. Over that interval the mean number of children carrying all four parts of a given pattern rose from 21.7 to 23.5 per 80 births. Communities that remained isolated averaged 20.1 at the same point.

The average decline across repeated simulations was clear. How often could someone studying the burials from one simulated history recognize it? With uneven sampling across the four sites and uncertain dates, the [test based on three patterns](outputs/detection.tsv) detected the opening in **21 of 256 trials** within ten generations. The spread of genome-wide ancestry scores detected it in **255 of 256**. When the founders came from two parts of Europe, neither method reliably identified the change. These tests give no support for using the three combinations as an earlier indicator of changing marriage practices.

[Explore the simulated histories offline](figures/communities.html) · [Download the figure as a PDF](figures/community_change.pdf) · [Read the registered design](DESIGN.md)

![The association between parts of genetic patterns declines as sites open, while the number of children carrying all the parts increases. Ancestry detects the opening more often.](figures/community_change.png)

## How a combination can become more common as the association among its parts weakens

Each pattern consists of four particular eight-marker sequences, each on a different chromosome. A child carries the complete pattern if at least one copy at each of those four locations matches. A second measure asks how often the child carries two parts together above the frequency expected from their separate frequencies. If each occurs in half the children, independent carriage predicts both in a quarter. An observed frequency of 26% would be about one percentage point above that prediction. We use the sample covariance, averaged over the six pairs in a group and then equally over three groups.

The distinction matters because children can inherit different parts from different parents. Among all the pairs of parts carried by children in the last isolated generation, 3.9% occurred together in neither parent. That proportion rose to 5.7% in the first generation after opening. Meanwhile, children lacked 30.0% of the pairs carried by at least one parent in that first open generation. Each child and pair contribute once to the relevant denominator. These counts document assembly and loss in families. They leave open whether a combination ever disappeared from the population.

In the wider founder comparison, mean excess joint carriage fell from 0.981 percentage points in generation 10 to 0.071 in generation 14. The matched communities that stayed isolated retained 0.882 points. The difference attributable to opening under these rules was −0.811 percentage points (95% simulation interval −0.948 to −0.674). Differences between sites accounted for 0.960 percentage points of excess before opening and just 0.005 four generations later. Meanwhile, the communities that opened averaged **3.46 more children carrying a complete pattern per 80 births** (2.93 to 4.00) than the communities that stayed isolated.

Dividing a population that had already mixed for ten generations did little to restore the original association. After ten further generations of isolation, the difference from continued open marriage was −0.025 percentage points (−0.124 to +0.074). The division kept people at their existing sites. It did not sort families back into the original founder groups. Even the simulated ancestry labels showed too little change in overall dispersion for reliable detection. This result concerns the original groups of markers over ten generations. It leaves longer-term divergence and the emergence of other combinations open.

## Where persistence came from

The [generation-by-generation results](outputs/trajectory.tsv) distinguish associations among people born at the same site from those that arise when data from sites with different frequencies are pooled. For example, two local sequences might each be common at the first two sites and rare at the others. Pooling the four sites would then associate the sequences even if they occur independently inside every site.

| Marriage rule throughout the 20 generations | Within sites | Between sites | Total excess | Complete carriers per 80 births |
|---|---:|---:|---:|---:|
| Open across all sites | −0.013 | +0.009 | −0.004 | 22.0 |
| Isolated sites | +0.014 | +0.842 | +0.856 | 18.0 |
| Women move between paired sites | −0.018 | +0.884 | +0.866 | 21.3 |
| Exchanges with adjacent sites | +0.068 | +0.037 | +0.105 | 21.8 |
| Matching by similar ancestry | +1.050 | +1.236 | +2.286 | 22.7 |
| Open with repeated immigration | +0.034 | +0.019 | +0.053 | 23.2 |

Entries are generation 20 means for the wider founder comparison. The first three columns give percentage points of joint carriage above or below independence. Counts average over patterns. The same child may carry several patterns.

Under isolation, **98% of the mean pooled excess came from differences between sites**. Requiring every woman to move to a paired site with a similar founder mix produced almost the same total. The marriage networks remained separate in both cases. When participants instead paired by similarity in their inherited source fractions across the entire population, the association also persisted within sites. The within-site contribution was 1.050 percentage points (0.930 to 1.171), compared with 0.014 (−0.030 to +0.058) under isolation. The model gives that matching rule access to inherited ancestry, an idealized mechanism.

The three groups also differed. At generation 20 in the isolated communities, the group on chromosomes 1, 15, 9 and 14 had 1.875 percentage points of excess. The group on chromosomes 7, 11, 16 and 19 had 0.711. The group on chromosomes 2, 18, 4 and 11 remained near zero (−0.017). With the European sources alone, all six stable rules gave pooled estimates within 0.05 percentage points of zero. The ability to observe persistence thus depended on which parts we followed and how much the founders differed at those locations.

## Could a sampled cemetery reveal the change?

We gave each method the transition time and the direction of change to test. The methods compared the latest available generations after the transition with generations 7–10 and could signal at six successive opportunities. The primary comparison applies ancient coverage and dating uncertainty and keeps one sampled child per full sibship. A positive result required at least 80% detection and no more than 5% alerts under continuation of the prior rule. All 256 evaluation trials count, including any that were too sparse at a given opportunity.

| Rule change after generation 10 | Patterns, wide | Ancestry, wide | Patterns, European | Ancestry, European |
|---|---:|---:|---:|---:|
| Isolated sites open | 21 | 255 | 7 | 28* |
| Open population divides by site | 5 | 7 | 11 | 9 |
| Ancestry matching ends | 41 | 256 | 9 | 31 |
| Ancestry matching begins | 3 | 9 | 9 | 10 |
| Immigration begins under open marriage | 7 | 125 | 9 | 7 |

Numbers count trials with at least one alert by the tenth generation after the switch, out of 256 per column and row. The asterisk marks a failed false-alarm check for European ancestry scores under continued isolation (15/256, 5.9%). The three switches from an open population share the same test for increasing dispersion or association. Its responses to immigration demonstrate why a positive result could not uniquely identify a change in partner choice.

In the wide opening comparison, false alarms under continued isolation occurred in 4 of 256 trials for the patterns and 5 for ancestry. After ten generations, the pattern detection rate was 8.2% (95% Wilson interval 5.4–12.2%) and the ancestry rate was 99.6% (97.8–99.9%). The [paired difference](outputs/paired.tsv) was −91.4 percentage points (−94.8 to −88.0). Averaging agreement at the same markers without reconstructing sequences detected 13 cases. The pattern advantage over that comparison was 3.1 percentage points (−0.1 to +6.4). After adjustment for ancestry and coverage, the patterns detected 11 cases.

Timing mattered. In the complete census, genome-wide ancestry reached the 80% requirement one generation after opening. With the cemetery sample and accurate dates it took two generations. Adding date uncertainty delayed it to six generations, both with and without siblings retained. Four generations after opening, when the actual association had already fallen by 93%, the primary sample had produced just 4 pattern alerts and 193 ancestry alerts. Even in the complete census, the pattern test detected only 62 openings by the tenth generation. No pattern comparison met the 80% rule. Seven of 102 distinct tests on unchanged histories exceeded the false-alarm limit. The [full table](outputs/detection.tsv) flags each one.

This is a comparison with the variance of **one** genome-wide principal component estimated from the designated reference populations. It tests a specified change point and direction. Finding an unknown transition, learning new patterns after separation and distinguishing multiple social causes are separate problems.

## Simulation and evidence

The [design](DESIGN.md) and [code frozen before evaluation](simulate.py) specify the two linked experiments. We tested six stable rules and five changes, with 640 replicate seeds for each of two founder comparisons. That produced **14,080 histories**, including the shared first ten generations of paired branches. In each comparison, the first 128 seeds set scales, 256 more set cutoffs and the last 256 tested the results. Repeated arms, generations, siblings and groups within a replicate are dependent. The 95% intervals for means and paired differences measure uncertainty across the 256 evaluation seeds, conditional on the donor pools, pattern definitions and observation templates.

**Founders and transmission.** Each replicate used 80 different founders across four sites. The first two sites started with 80% from the first source. The other two started with 20%. Fathers stayed at their site. Each generation had 40 couples, with sibling pairing excluded, and 80 births. The model permits more distant relatives to pair. We simulated crossovers on the genetic map across all 22 autosomes at the selected markers. A parent's two copies have equal probability of contributing at the start of each chromosome. Alleles and their founder-source labels travel together. None of the rules select the focal sequences directly. Pairing by ancestry uses the rank of each adult's true source fraction at background markers with independent noise. The immigration rule introduces one new woman from each source per generation. These choices illustrate mechanisms in small communities. They do not reconstruct any historical population.

**Marker definitions and ancestry.** The [three frozen groups](outputs/patterns.tsv) come from the Atlas [modern pattern search](https://github.com/dgoldman0/genetic-pattern-atlas/blob/e39ac325900de912300afa1157b3caa0007f0d69/audits/MODERN_BACKWARD.md). Choosing the groups before simulation prevents selection on their performance in these experiments. They had already been selected for association in modern people. They differ from the ancient patterns followed in [Study 74](../74_pedigree_pattern_transmission/README.md). The [source counts](outputs/sources.tsv) give the population codes and disjoint roles for modern founders (validate), immigrant donors (fit) and reference donors (select). The same pools recur across seeds. The wide and European comparisons share some donors.

All 125,036 aligned markers available for selection were strand-unambiguous transversions. Each simulation used 96 focal markers and either 1,763 or 1,764 background markers on the GRCh37 grid. Reference donors supplied the phased eight-marker sequence frequencies and a fixed principal component estimated outside the focal windows. In the simulated observations we drew a single copy per typed marker and applied 0.5% independent error. The Atlas two-copy likelihood integrated over possible pairs of local sequences. We projected ancestry scores using the observed-marker ridge estimator from Genetic Network Discovery. The adjusted comparison removed a linear and quadratic function of that score and a linear coverage term separately per window.

**Observation and dating.** The four [template sets](outputs/observation_templates.tsv) supplied 776 unique masks and date ranges. Their mean background coverage varied from 42% to 70%. We assigned each set to one randomly chosen simulated site without reusing a birth or a template. Sampling across birth slots over 20 generations approximates uneven cemetery sampling. The dates determine error widths, with one generation assumed to be 25 years. We use birth time as the underlying date and omit age at death. The original sites supply neither historical allele values for scoring nor labels for marriage rules.

The pilot exposed [nine inconsistent dates](outputs/date_exceptions.tsv) at Rákóczifalva. The interval labels say BCE while the recorded means are positive. We retained the widths and centered the errors at zero before evaluation. The intended dates remain unresolved. The source files are unchanged. In the first generation after opening, just 166 of the 256 wide trials had enough observations for all pattern covariances in the primary analysis. All 256 were assessable by the second generation. [Window counts](outputs/support.tsv) and [method eligibility](outputs/by_delay.tsv) distinguish missing evidence from eligible tests without an alert.

**Interpretation.** Study 74 established a contrast in transmission conditional on which parents carried the parts. The [Atlas replacement simulations](https://github.com/dgoldman0/genetic-pattern-atlas/blob/e39ac325900de912300afa1157b3caa0007f0d69/audits/CONCORDANCE_STRESS.md) tested recovery of imposed associations. Here the associations arise as parents form couples and transmit chromosomes. [Zaitlen and colleagues](https://doi.org/10.1534/genetics.116.192138) studied how ancestry assortment and migration affect associations between ancestry tracts. [Wang and colleagues](https://doi.org/10.1038/s41586-024-08418-5) used ancient pedigrees and relatedness to examine partner networks around Leobersdorf and Mödling. The present experiment asks what three particular patterns would reveal under known conditions. The contrast with paired-site exchange shows the ambiguity of inferring local isolation from pooled recurrence.

## Reproduction and audit

The [input ledger](outputs/inputs.tsv) binds the [1000 Genomes Phase 3 panel](https://doi.org/10.1038/nature15393) distributed with [hapROH](https://zenodo.org/records/4992532), the [pedigree source](https://www.ebi.ac.uk/ena/browser/view/PRJEB55077), the [Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW) compatibility grid and the complete Genetic Networks 45-panel bundle. The Atlas loader applies registry screening and verifies 13,152 unique dated people before template selection. The Phase 3 adapter excludes recorded parents and children, leaving 1,399 donors. Exact duplicate diploid genotypes on the aligned grid would stop preparation. All public reference chromosomes, the registry bundle and the derived arrays remain outside Git.

The study design was recorded in commit `53c0c3c`. Commit `c122768` recorded the pilot amendment and the implementation before calibration and evaluation. The simulation took 173 seconds with twelve workers on GEEKOM. A replay with eight workers took 257 seconds using the same prepared inputs. Both runs produced identical hashes for the complete numerical arrays and byte-identical result tables, including the additional intervals.

Run `python3 -B verify.py` from this directory to check the input ledger, file digests, trajectory arithmetic, intervals and alert decisions offline. It needs only the standard library. Full replay with [reproduce.sh](reproduce.sh) checks the external inputs and uses a new scratch directory. Define the following environment variables before invoking `bash reproduce.sh`.

| Variable | Content |
|---|---|
| `REGISTRY` | Genetic Networks checkout with collection `5b5f6c49` and registered complete bundle `8baa81f0` |
| `ATLAS` | Genetic Pattern Atlas source snapshot at `e39ac325900de912300afa1157b3caa0007f0d69`, including audits and calibration inputs |
| `STORE` | Catalog with manifest SHA-256 beginning `91f503e7` |
| `PUBLIC` | Phase 3 directory containing `ref/chr1.hdf5` through `ref/chr22.hdf5`, `pedigree.txt` and `population.tsv` |
| `H5` | Python 3.11.18 with NumPy 2.4.6 and h5py 3.16.0 for reading phased chromosomes |
| `PY` | Python 3.13.18 with NumPy 2.5.5, Adaptive Kinship 0.5.0, Genetic Kinship 0.2.6 and Genetic Network Discovery 0.9.0 |
| `RUN` | New writable scratch directory on the compute host |

The engine uses Linux process forking. [Numerical tests](test_community.py) exercise independent inheritance, map distances, sibling exclusions, observation limits and alert timing. The [replicate hashes](outputs/stream_hashes.tsv) cover the prepared arrays and complete numerical streams. [Thresholds](outputs/thresholds.tsv) apply to the strongest change across six looks per method. [First alerts](outputs/first_calls.tsv) encode evaluation seeds 384 through 639 in order, with 0 for no alert and A for delay 10. The [additional interval table](outputs/uncertainty.tsv) was calculated after reviewing the primary results. It gives descriptive paired intervals for count and site contributions at generations 10, 11, 14 and 20 without changing the tests.

Run `python3 -B make_figures.py` with Matplotlib 3.10.6 and `python3 -B explore.py` to render the static and interactive figures from the tables. Open the HTML file locally to change founder populations, marriage rules, pattern groups and measures.
