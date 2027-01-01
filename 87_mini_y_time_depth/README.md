# Study 87. How far back can we follow an autosomal mini-Y?

**We could not establish a reliable time depth for any individual pattern.**
We found 957 candidates without selecting for geography. Of these, 207
had enough observations for at least one test across 500 years or more.
None passed after correction for 463 tests. The other 750 had too little
evidence for an individual test in any of the three time bands.

There was a small positive signal on average. Carriers agreed more often
at positions just outside the pattern than we would expect from their
overall ancestry and their agreement elsewhere on the chromosome. The
estimated excess ranged from 0.54 to 0.82 percentage points. The same
people contributed to many comparisons. Once we accounted for that
repetition, the uncertainty in every band included zero. We also found
no reliable advantage over a single rare variant.

**Revised dates, 1 January 2027.** The [complete rematch](../71_west_eurasian_ancient_roots/calendar_review/RESULTS.md#why-did-the-leading-candidate-change) replaced 328 assignments. Two patterns lost their oldest test. The strongest comparison moved from chromosome 2 to chromosome 3. Neither cleared the threshold, and all nine pooled tests remained inconclusive. The figure, tables and worked example below preserve the original 463 tests.

![Mean excess agreement is positive in all three time bands, with lower bounds below zero. Of 957 patterns, 189, 191 and 83 were individually testable.](figures/time_depth.png)

[Download the figure](figures/time_depth.pdf) · [Read the registered design](DESIGN.md) · [Browse all 957 histories](outputs/inventory.tsv)

## What would identify an inherited pattern?

A mini-Y is a proposed lineage marker on a chromosome inherited from
either parent. Nearby variants can travel together across generations.
If two people inherited the same local sequence, we might see agreement
extend beyond the variants that identified them as carriers. We therefore
hid the entire candidate interval and measured the DNA on either side.

[Study 86](../86_mini_y_lineage_benchmark/README.md) had found a larger
estimate for strict mini-Ys than for single variants in one comparison
between European and non-European burials. That study selected regionally
concentrated markers and gave credit for regional agreement. Here we
rebuilt the patterns from pooled observations, divided the discovery
sample by family identifier, and kept widespread and very early patterns
eligible. We reserved burial geography for describing the results and
checking the comparisons. Both studies draw on the same ancient genomes.

For each carrier we sought one person with evidence against carriage,
similar ancestry measured on other chromosomes, similar DNA coverage
and a comparable date. We compared two carriers and their two controls
at exactly the positions observed in all four people. The score measures
how often the two carriers and the two controls agreed within their
respective pairs, relative to the two pairings that cross those groups.
We subtracted the same measurement at distant positions. This extra
comparison helps separate local inheritance from general resemblance.

## What remained at each time separation?

The gap is the **smallest possible separation between the carriers'
birth dates** given their recorded intervals. People in the last row
were at least 5,000 years apart. That figure places no upper bound on
the age of a shared ancestor.

| Minimum gap in years | Patterns contributing to mean | Usable four-person comparisons | Excess agreement, percentage points | Adjusted lower bound, percentage points | Individual tests |
|---|---:|---:|---:|---:|---:|
| 500–1,999 | 860 | 24,669 | +0.60 | −0.62 | 189 |
| 2,000–4,999 | 845 | 24,880 | +0.54 | −0.62 | 191 |
| 5,000 or more | 579 | 9,615 | +0.82 | −0.72 | 83 |

A single usable comparison contributes to the mean for a pattern.
Each pattern has equal weight in the overall mean. The individual test
requires at least 18 carriers with matched controls and 20 usable
comparisons in that band. Some patterns qualify in several bands. The
set of measurable patterns changes with time, so the last row cannot
tell us that sharing increased over time.

In all three time bands, the [agreement estimates](outputs/sensitivity.tsv)
were highest immediately beside the pattern. For people at least 5,000
years apart, the contrast between matched groups was +0.78 percentage
points at 0.05–0.5 centimorgans from the pattern, −0.16 at 0.5–1.5 and
−0.02 at 1.5–4. These figures precede subtraction of the distant estimate.
The concentration of agreement near the pattern is consistent with a
short inherited sequence. The same people supplied these observations,
and coverage varied across the three distances.

The excess agreement in the table remained positive in all three time
bands when we omitted any one chromosome.
Omitting one person at a time gave larger standard errors, from 0.42 to
0.55 percentage points, compared with 0.13 to 0.30 from chromosome
omissions. The [registered calculation](DESIGN.md#decisions-controls-and-uncertainty)
takes the larger error and allows for nine tests. The
[summary](outputs/summary.tsv) gives the lower bounds for a positive
effect and for each comparison with a single variant.

### Does the linked pattern add information?

We first selected the single variant inside each pattern that best
identified its carriers in the discovery sample. We then selected a
separate rare variant on that chromosome with a similar detection rate
and coverage. We asked whether knowing the rest of the pattern improved
prediction outside the masked interval.
For each comparison we kept only candidates measurable by both methods.

| Minimum gap in years | Patterns compared with a constituent | Gain over constituent, percentage points | Patterns compared with a separate variant | Gain over separate variant, percentage points |
|---|---:|---:|---:|---:|
| 500–1,999 | 824 | +0.27 | 759 | +0.07 |
| 2,000–4,999 | 812 | −0.10 | 720 | −0.44 |
| 5,000 or more | 519 | +0.40 | 362 | −0.53 |

All six adjusted lower bounds were below zero. The single constituent
gave more comparisons in every band. Our rule for calling a mini-Y
requires at least two observed rare alleles, and sparse observations
can hide either one. The
[matching table](outputs/patterns.tsv) records both alternatives,
including the discovery frequencies and the fit of the constituent.

### Where geography mattered

Carriers came from different broad regions in 38,920 of the 59,164
usable mini-Y comparisons across at least 500 years. In those comparisons,
the estimates for mini-Ys were +0.63, +0.46 and +0.71 percentage points
in order of increasing time separation. For separate rare variants they
were +0.43, +0.50 and +0.51. These descriptive means include different
sets of patterns and people. They give no consistent geographical
advantage to the linked patterns.

Requiring each comparison person to come from the same broad region as
their carrier gave +0.65, +0.57 and +0.95 percentage points. Requiring
the carriers to come from different sites changed each primary estimate
by less than 0.01 percentage point. The [sensitivity table](outputs/sensitivity.tsv)
also restricts dates to intervals that stay entirely inside one band.
These checks describe the existing observations. They supply no new
replication.

## The strongest individual lead

An eight-position cluster on chromosome 2 yielded two fitted patterns.
The second, at bases 39,848,879–40,002,002 on GRCh37, gave the smallest
adjusted probability. Over minimum gaps of 2,000–4,999 years, 38 carriers
contributed 146 comparisons. The estimated excess was **2.24 percentage
points**, compared with 1.11 for the best single position in the same
interval. The two estimates used different sets of carriers.
Removing any one carrier and their matched control left at
least 1.79 percentage points. The one-sided probability from swapping
whole matched units was 0.000183. Holm correction for the 463 eligible
tests raised it to **0.0848**, above the registered 0.05 threshold. The
swaps hold the comparisons fixed and assume the control can stand in for
the carrier under the null. Imperfect ancestry and date matches can limit
that approximation.

A [post hoc inspection](outputs/lead.tsv) of all 39 assigned carriers
shows why appearances alone give a misleading impression of time depth.
The earliest, from Ranis in Germany, had a recorded birth interval of
47,700–40,250 BCE. Two of the four characteristic minor alleles were
visible there. This person had no eligible control and contributed
**zero** comparisons. The Ranis observation cannot extend the measured
signal back forty millennia.

The first four positions have the highest fitted rare-allele probabilities
for this pattern. Only two people, from Guam and the Northern Mariana
Islands, showed all four characteristic rare alleles. Ten showed three
and 27 showed two.
At each position the analysis observes one allele, which can come from
either chromosome copy. Even four matches leave the physical arrangement
uncertain. Omitting the carriers at Naton Beach on Guam removed 53 of the
146 comparisons and raised the estimate to 3.28 percentage points.
Neither that omission nor the other inspections changed the decision.

[View the eight observations for every carrier](figures/chromosome_2.pdf)

![Observed rare, other and missing alleles for the 39 inferred carriers, ordered by birth interval midpoint. The oldest person contributed no comparisons.](figures/chromosome_2.png)

## What the archive could resolve

The [chromosome census](outputs/census.tsv) starts with 65,451 rare
transversions. Of 764,590 nearby pairs examined in discovery, 7,574
passed the recurrence rules. Among 3,140 connected groups, 1,076 had
at least three positions. The span and structural checks retained 897
groups. Fitting up to two rare states per group produced the 957
patterns. Of these, 765 came from groups with the exact same positions
as a frozen Atlas component. That correspondence concerns the positions
alone.

We found 13,187 carrier assignments among 1,620 of the 1,853 test
representatives. All had date bounds. We matched 13,154 assignments
to controls. The [assignment records](outputs/matches.tsv) and
[blocked pairs](outputs/excluded_pairs.tsv) identify the exact comparisons
enumerated for each marker. Counts below refer to comparisons across
at least 500 years. Any one person can contribute to several rows.

| Marker | Nominated | After relationship exclusions | Enough nearby positions | Also enough distant positions |
|---|---:|---:|---:|---:|
| Mini-Y | 80,156 | 80,114 | 61,244 | 59,164 |
| Single constituent | 121,469 | 121,414 | 80,461 | 76,760 |
| Separate rare variant | 76,585 | 76,560 | 50,756 | 48,468 |

At known long segments the [positive control](outputs/positive.tsv)
found 5.15 percentage points of excess agreement across 853 of 1,392
segments with sufficient observations. The distant-window placebo stayed
within two standard errors in every primary band. Long segments supply
a technical check. They cannot establish sensitivity to a much weaker
signal surrounding a short ancient sequence.

Of the 957 patterns, 918 contributed to at least one average across
500 years or more. Only 83 qualified individually in the oldest band.
**The evidence leaves the lifetime of these patterns open.** It limits
how confidently we can follow one of them through this archive. Neither
a shared pattern nor its absence establishes a particular route between
burials.

## Reproduction and records

The [input ledger](outputs/inputs.tsv) identifies the public collection,
complete genotype bundle, Atlas manifest, chronology and analysis files.
The [design](DESIGN.md) gives the two source revisions, roles and
thresholds. Use Linux with the [recorded packages](outputs/versions.tsv).
Export absolute paths for the toolkit Python interpreter (`TK`), Discovery
and Atlas sources (`DISCOVERY`, `ATLAS`), Genetic Networks (`REGISTRY`),
the pinned catalog (`STORE`) and a fresh output directory (`RUN`). From
the study directory run the following commands.

```sh
WORKERS=12 bash reproduce.sh
bash inspect_lead.sh
OPENBLAS_NUM_THREADS=16 OMP_NUM_THREADS=16 nice -n 15 "$TK" -B check_measurements.py "$RUN"
python3 -BS verify.py "$RUN/outputs"
```

Use a second fresh directory and eight workers to repeat. The
[run record](runtime.tsv) covers both runs and the separate inspection.
All twelve primary tables and 22 full measurement files matched byte for
byte. Both inspections produced the same carrier table. Six synthetic
tests ran before each analysis. The independent measurement check removed
every comparison involving each person in turn and reproduced all
person-deletion errors across 279,855 comparisons, including the short
gap and both single-variant methods.

For the archived tables alone, run `python3 -BS verify.py`. The verifier
checks file hashes, reconstructs the nominations and exclusions, and
checks the chromosome errors, pooled decisions and individual corrections.
The figure scripts `figure.py` and `lead_figure.py` use Matplotlib on the
saved tables. The inspection writes `lead.tsv` beside the generated
`outputs` directory. The archived copy sits inside it. The verifier accepts
either location.

The [roster](outputs/roster.tsv) identifies each public assay and the
inclusive birth bounds. In the [assignment records](outputs/matches.tsv),
each pair of row numbers denotes a carrier followed by their control.
The [measurements by pattern](outputs/markers.tsv) record every time band,
including sparse rows. Marker keys combine chromosome, first and last
zero-based grid columns and the fitted state number. Genetic distances
use centimorgans. Agreement scores in the tables are fractions. Multiply
by 100 for percentage points. In the [lead inspection](outputs/lead.tsv),
one denotes the rare allele, zero the other allele and a question mark
an unavailable or ambiguous observation.
