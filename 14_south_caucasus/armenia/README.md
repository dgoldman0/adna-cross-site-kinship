# Families beyond Lake Sevan, Armenia, 1500–800 BCE

Two people buried at Beniamin, about 118 km from Noratus, each show a strong
genetic connection to a different person at Noratus. The [Allen Ancient DNA
Resource](https://doi.org/10.7910/DVN/FFIDCW) already lists both pairs. Their
burial dates are difficult to reconcile with close kinship. **Neither pair
has independent, overlapping dates.**

In [Study 24](../../24_beniamin_noratus/README.md), comparing family trees
without dates consistently favored second-degree kinship for the Tomb 19 pair.
Treating the archive ranges as death dates and allowing lifespans up to
100 years and parenthood from 12 to 60, the 203-year gap requires an aunt
who died by age five and a nephew who lived to at least 95. If the
Beniamin radiocarbon date reflects early childhood, even this arrangement
falls at least 90 years short. The Tomb 1 comparison remains consistent
with either second or third degree.

We added 69 people at 16 sites to the [52 around Lake Sevan](../lake_sevan/README.md).
All 3,588 comparisons between the two groups had sufficient data. The two
Beniamin pairs were the only ones to pass the genome-wide test. We found
no additional qualifying pair among the other 3,586 comparisons, including
199 with overlapping direct dates. The expansion adds five supported
relationships within the new sites to the [network](outputs/panel.jsonl).

![Archive and published burial ranges for the two Beniamin pairs and two men in Noratus Tomb 1. The two comparisons with I18470 change in opposite directions.](figures/dates.svg)

## Two connections to Noratus

The dates below are burial ranges in years BCE. A gap measures the shortest
time between the reported ranges. The distance between sites comes from
archive coordinates. We compared [archive and publication dates](outputs/dates.tsv)
for the same individuals throughout, retaining both calendars even where
the source of a revision is known.

| Noratus and Beniamin | Archive relationship | Archive dates | Published dates |
|---|---|---|---|
| I18470 and R11675 | Second or third degree | 1550–1300 and 1492–1325 | 1150–1050 and 1490.5–1323.5 |
| I18467 and R11536 | Second degree | 1450–1250 and 1047–926 | 1420–1250 and 1045.5–924 |

**Tomb 1 and Burial 7.** The [Southern Arc study](https://doi.org/10.1126/science.abm4247)
places I18470 and two other men in Noratus Tomb 1 at 1150–1050 BCE
(Data S1, rows 116–118). That range begins 173.5 years after the end
of the published radiocarbon range for R11675 at Beniamin. The archive
moves I18470 earlier using radiocarbon dates of close genetic relatives.
Its method field does not identify which relative supplied the constraint.
The revised range overlaps R11675 and leaves a 150-year gap to both of the
other men in Tomb 1, including I19321, his published relative. A date
inferred from relatives cannot independently validate the relationship.

This conflict matters for the [earlier unlisted Tomb 1 comparison](../lake_sevan/README.md#another-comparison-in-tomb-1).
I18470 and I18481 again passed the genome-wide screen. The original
12-centimorgan window on chromosome 10 recurred in [17 of 20 marker
selections](outputs/tomb1.tsv) in the larger sample. A window on chromosome
6 recurred in all 20. The two fits use the same ancient genomes. The result
shows that the lead survives a change of reference sample. I18481 and
I19321 have distinct specimen codes, libraries and mitochondrial lineages
despite sharing the shortened burial code 1/4. Their own comparison did
not pass. Neither man passed with R11675.

**Tomb 19 and Burial 17.** I18467 is a woman whose date rests on archaeological
context. R11536 is a man directly dated from Beniamin. The gap is 203 years
in the archive and 204.5 years in the original tables. The [Beniamin sample
table](https://cdn.elifesciences.org/articles/79714/elife-79714-supp2-v1.zip)
lists a first-degree relationship between R11536 and R11655 from the same
burial. The investigators excluded R11655 for contamination. R11536 passes
archive quality checks and has his own specimen and [dating record](https://cdn.elifesciences.org/articles/79714/elife-79714-supp3-v1.zip).
R11655 contributed no observations here. The exclusion alone gives no
explanation for the gap to Noratus.

The two [genome-wide results](outputs/review.tsv) extend beyond the
chromosomes that supplied the most reproducible intervals. The percentages
below compare observed allele differences with the regional expectation
after omitting the named chromosome. Transversions are a subset of the
markers less affected by common forms of ancient DNA damage.

| Pair | Shared markers | Shared transversions | Most reproducible 12 cM window | Differences remaining, all markers | Transversions |
|---|---:|---:|---|---:|---:|
| I18470 and R11675 | 291,177 | 55,846 | Chr 6, 135.06–147.06 | 91.4% of expected | 91.3% |
| I18467 and R11536 | 162,885 | 30,628 | Chr 1, 169.63–181.63 | 86.9% of expected | 86.4% |

Each window survived 20 of 20 marker selections. Both pairs also had
a window in 20 of 20 density controls, which can select a different
location. A [separate segment model](outputs/measurements/measures.tsv)
estimated 1,037 and 1,293 centimorgans (cM) respectively in stretches
at least 8 cM long. With transversions alone, the corresponding totals
fell to 403 and 26 cM. In particular, the second length estimate depends
strongly on marker choice. We leave the exact relationships open.

There are weaker signals involving the published relatives of the Noratus
individuals. I19321 and R11675 showed 96.9% of the expected genome-wide
differences and failed the allele symmetry check. I19323, a relative of
I18467, shared a chromosome 11 window with R11536 in 19 of 20 selections.
Their genome-wide differences reached 98.0% of expectation and their
archive dates are at least 303 years apart. Neither result meets the
prespecified 95% ceiling. Direct dates for I18470 and I18467 tied to the
tested specimens would help most in deciding how to interpret the two
stronger comparisons.

## The separate paternal question

An [external lineage catalogue](https://ftdnastat.github.io/en/c/armenia/ancient/)
groups R11675 with I15732 and I15733 at Nerkin Getashen under E-FTD267.
All three men's direct archive ranges overlap between 1434 and 1325 BCE.
They share no qualifying genome-wide connection with one another. The
Beniamin result above involves a different man at Noratus, I18470.

The [Y-chromosome comparison](outputs/y_matrix.tsv) counts distinct passing
fragments carrying the derived allele. A dash means no usable observation.
All four positions fall in repeats or duplicated sequence.

| Man | Archive Y label | FTD267 | FTD268 | FTD269 | FTD270 |
|---|---|---:|---:|---:|---:|
| R11675, Beniamin | E-FT278388 | — | 1 | — | — |
| I15732, Nerkin Getashen | E-S11387 | 4 | 1 | 3 | 3 |
| I15733, Nerkin Getashen | E-Y6186 | 8 | — | 4 | 2 |

Only FTD268 can be compared directly between Beniamin and Nerkin Getashen.
One fragment in each of R11675 and I15732 carries the derived C, short
of the two-fragment requirement in each man. At Beniamin, R11536 has a
single ancestral observation at FTD267 and another at FTD268. R11668 has
no observations at these sites. The catalogue placement of R11675
remains unconfirmed. The stronger [earlier observations in the other two
men](../../23_levant_sevan/hazor/README.md) cannot fill his missing positions.

## What entered the network

The [combined panel](outputs/panel.jsonl) contains the original 52
profiles and 146 intervals byte for byte. It adds 69 profiles and 124
intervals across five pairs already described in Southern Arc Data S1.
Four pairs come from Bagheri-Tchala. Two brothers and one brother's son
account for three comparisons. A mother and son account for the fourth.
The fifth pair is a father and son at Brardzryal. All five passed again
when the 69 additions formed their own reference sample.

The [family evidence](outputs/evidence.jsonl) marks both Beniamin pairs
for date review. The original seven relationships keep their previous
status, including I18470 and I19321. The 100-year gap rule applies to
new links. The [network search](outputs/network.tsv) connects 20 people
in nine groups through 12 active pairs. The only two-step suggestion
remains the [Tomb 4 comparison](../lake_sevan/tomb4/README.md). The
new panel includes the entire Lake Sevan panel. The [expanded
registry](../../27_registry_update/README.md) counts those 52 people
once among the 121 Armenian profiles. It preserves the earlier panel
in its archive and retains both date holds.

## Coverage and checks

The [archive inventory](outputs/inventory.tsv) contains 234 nonmodern
Armenian assays, of which 133 have mean dates in 1500–800 BCE. Seven
[excluded assays](outputs/excluded.tsv) fall short on quality or coverage
or duplicate another assay. We used 121 people with at least 50,000
markers for the main study. A separate comparison retained five people
with 10,000–49,999 markers, including one at Nerkin Getashen. They are
outside the [released sample](outputs/membership.tsv).

| Comparison | Attempted | Scored | Recorded pairs | Genome-wide leads | Leads with a stable window |
|---|---:|---:|---:|---:|---:|
| Within original Lake Sevan, refitted | 1,326 | 1,326 | 7 | 8 | 8 |
| Between Lake Sevan and the 16 other sites | 3,588 | 3,588 | 2 | 2 | 2 |
| Among the 69 additions | 2,346 | 2,344 | 5 | 5 | 5 |
| **Main study** | **7,260** | **7,258** | **14** | **15** | **15** |
| Additions fitted separately | 2,346 | 2,344 | 5 | 5 | 5 |
| Pairs involving the five lower-coverage people | 615 | 558 | 6 | 4 | 0 |

The last two rows are sensitivity checks. The two missing main scores
both involve RISE396 at Kapan and fewer than 3,000 jointly observed
markers. Among the lower-coverage comparisons, two more recorded pairs
met the numerical thresholds but failed allele symmetry. All four
qualifying leads there remain visible without a stable window.

Of the 3,588 between-group pairs, 2,148 overlap using archive dates,
1,759 using publication dates where available and 1,727 under both
calendars. None of the 1,727 passed. The [80 site comparisons](outputs/sites.tsv)
show how much each locality contributes. The [summary](outputs/summary.tsv)
keeps recurrent windows below the genome-wide threshold separate from
leads. The sample is uneven in time and place. An absence of further
qualifying pairs gives limited information about movement between communities.

See the [design](DESIGN.md), [source and measurement checks](REPRODUCE.md),
[full pair plan](outputs/plan.tsv) and [main scores](outputs/measurements/main.tsv).
