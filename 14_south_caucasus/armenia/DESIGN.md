# Armenia beyond Lake Sevan, 1500–800 BCE

## Scope and prior information

Can a larger Armenian sample connect the [Lake Sevan families](../lake_sevan/README.md)
to people buried elsewhere? Keep the original network intact. Construct a
separate, nested South Caucasus panel using only public data. This study
starts at repository revision `76930455b0826c90bb6bfff4ffad0958b87eb7a6`.
The original Sevan scores are known. The archive labels and publications
below informed selection. None of the new pairs has been scored here.

1. Use the [Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW)
   metadata and public 2M compatibility matrix with the four hashes in
   [Study 14](../lake_sevan/outputs/inputs.tsv). Apply the same geographic
   rule to all of present-day Armenia. Keep mean burial years 1500–800 BCE
   inclusive, calculated as 1950 minus mean years before present, a matching
   index row, Pass, Merge Pass or Provisional Pass, and no damage-selected
   assays. Take the highest 1240K autosomal count per master ID, breaking
   ties by ascending assay ID. The primary threshold of 50,000 markers
   selects 121 people at 21 localities. Retain the original 52 at five
   localities and add 69 at 16. Keep five with 10,000–49,999 markers
   separate. Record excluded assays and the full Armenian inventory.
2. Test all 7,260 primary pairs. The central comparison is the 3,588
   across the two samples, including all 2,148 whose archive burial
   ranges overlap. Report separately the 199 overlaps with two direct
   dates. Refit the 2,346 pairs among the 69 additions in isolation.
   Separately score all 615 pairs involving the lower-coverage additions
   against the enlarged background. Date, family and site never select
   comparisons within the primary fit. Keep the three fits distinct.
3. Recover the seven original relationships and five additional annotated
   within-site pairs. Inspect the two Beniamin–Noratus annotations as
   tests of a claim. Keep tentative labels and conflicting dates visible.
   Revisit the unlisted I18470–I18481 Tomb 1 lead, including the prior
   chromosome 10 interval. Review all pairs among the four people at Beniamin,
   the five people I18467, I19323, I18470, I19321 and I18481 at Noratus
   and the two men I15732 and I15733 at Nerkin Getashen. These comparisons
   are selected in advance because of their records. They cannot provide
   independent estimates of discovery rates.

## Identity and time

Check master and assay IDs, library and skeletal codes, dates, sex and
lineage annotations. Use one row per person, including I18478 with two
burial codes. Resolve repeated libraries or skeletal identifiers before
scoring. Check [Southern Arc](https://doi.org/10.1126/science.abm4247)
Data S1 and S2 for families and dates, [the Lernakert tables](https://doi.org/10.1038/s41586-024-08113-5)
for reported relationships and [Antonio et al.](https://doi.org/10.7554/eLife.79714)
supplements 2 and 3 for Beniamin. Retain the excluded Burial 17 record
R11655 only as a warning about R11536. Its authors marked it contaminated.
Archive declarations are prior evidence, including those added after
publication. Review original kinship tables for cross-site candidates
before considering novelty. Absence from a table cannot establish novelty.

Use the [Study 20 identity check](../../20_middle_east/score.py) on all
7,875 pairs before scoring. Hold any pair with fewer than 22 observed
autosomes or maximum chromosome mismatch rate at most 65% of the respective
different-family medians. Stop for specimen review on a uniform identity
alert or a subsequent regional identity flag. Keep the original and
archive burial ranges side by side. The archive date for I18470 depends
on genetic relatives and cannot independently confirm kinship with R11675.
Use source intervals where available, archive intervals elsewhere, and
report the two calendars separately. Distances use archive coordinates
and remain approximate.

## Measurements and release

Reuse the [regional method](../../03_adaptive_kinship/METHOD.md) with its
masks, three chromosome rotations, 3,000 joint observations, 600 joint
transversions, stability checks and allele symmetry requirements. A
genome-wide lead requires an identity-cleared, quality-cleared pair with
standardized mismatch deficits of at least 4.43 overall and 2 on
transversions and overall mismatch at most 95% of expectation. Preserve
these leads even without a stable interval. Report separately the subset
with a joint all-marker and transversion interval containing the same
12-centimorgan window in at least 11 of 20 priority draws. Keep density
controls and residual counts with its chromosome omitted from the sums.
A recurrent interval alone is exploratory. Include failures in denominators.

Repeat the [Lake Sevan segment measurement](../lake_sevan/DESIGN.md)
on primary recorded pairs, the 55 prespecified comparisons above and
any additional primary leads. Estimate frequencies with one high-coverage
representative per primary recorded family and exclude the tested families.
Report all markers, transitions and transversions separately, with half-
centimorgan bins, a 0.02-centimorgan spacing floor, at least 14 reference
calls and two of each allele. Segment lengths from this separate model
cannot substitute for the adaptive test or assign a degree.

Keep all original people, starting roles, links, map offsets and evidence
in the combined file, updating the evidence digest. Give all new profiles
starting roles. Admit new links only on primary recorded relationships
with a genome-wide lead, a reproducible joint window and measured
all-marker spans of at least eight centimorgans on the Sevan map.
Keep a pair with a burial gap over 100 years on either calendar under
review, outside the new active links. This conservative publication rule
does not decide biological feasibility. Keep unresolved records separate
from measured connections. Test the combined panel and its two-step
suggestions in Genetic Network Discovery. Preserve the original panel
and registry. No evidence from the new sites changes the Lake Sevan
baseline.

## The Beniamin Y comparison

The [catalogue](https://ftdnastat.github.io/en/c/armenia/ancient/) places
R11675 with I15732 and I15733 on E-FTD267. The earlier [marker counts](../../23_levant_sevan/hazor/outputs/comparison_markers.tsv)
are known. Check FTD267–270 individually against the same GRCh37
coordinates, substitutions and masking flags in the public Beniamin
alignments. Use the two other men as local comparisons where retrievable.
Check header, sample, index, reference length, byte ranges and Y counts.
Retain primary, mapped, nonduplicate, quality-passing fragments at mapping
quality 30–254, base quality at least 30 and three bases from either end.
Count once per name. Repeat with a ten-base margin. Record mixed and
missing states. Require at least two distinct fragment boundaries with
one interior observation for replication at a site. All four sites
overlap repeats or segmental duplications. Even concordant reads can
support only the reported pattern, never independent branch confirmation
or a recent relationship. Keep the separate Noratus kinship test independent
of Y results.

Run two sequential low-priority measurements in different worker orders
and compare compact outputs byte for byte. Budget 2–4 minutes of machine
time for scoring and replay, plus source retrieval and review. Use only
indexed portions of the sequencing files. Stop and review any unanticipated
major increase in resource use.

## Source checks before measurement

Data S1 has two nonoverlapping date revisions in this cohort. I18470 is
the Tomb 1 case above. I20436 at Sarukhan now has a direct date, whereas
the earlier table borrowed another burial's date. Keep the archive
selection and show both. Flag the two codes each for I18478, I11855
and I19340. The last two codes of I19340 refer to one burial. I11855's
codes refer to different skeleton numbers and require caution. Preserve
each master ID once. Withhold new active links for unresolved multi-
skeleton assignments. The five Lernakert individuals have ten pair
comparisons in each of two published methods. Retain those classifications
for comparison without treating a reported absence of kinship as proof.

The Beniamin sample consists of three males and one female. The archive
and Supplementary file 2 agree on all four. This corrects the count of
males in the initial design before reading any genotypes. R11545, a
female, remains in every applicable autosomal comparison. Only R11536
and R11668 are male controls for R11675.

The archived Lake Sevan segment routine also retains the unlinked
Noratus Tomb 4 endpoints as a baseline check. In the Southern Arc table
the two entries that describe the six-member Bagheri-Tchala pedigree are
rows 134 and 143. Several other relatives' own cells say no relatives were
detected. Keep the family description rows separate from each individual's
own row number. I14603 fails archive quality and contributes no genotype.
