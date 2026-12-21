# The Bronze Age Levant and Lake Sevan

**None of the 51 paternal or maternal matches showed enough genome-wide
sharing to qualify as a close-kin lead.** We tested every pairing between
68 people from the Bronze Age Levant and 52 from the Lake Sevan region
in present-day Armenia. All 3,536 pairs had sufficient coverage. None
passed the genome-wide screen or shared a qualifying segment in any of
three analyses.

The Y chromosome reads narrow the interpretation of the largest group
of paternal matches. Two brothers at Tel Megiddo and a man at Hazor carry
one form of a marker on a finer paternal branch. Two men at Nerkin
Getashen carry the other. The third man there lacks a usable observation
at that position. Shared ancestry farther back on the paternal tree
remains plausible. These data cannot date that ancestry or establish a
movement between the regions.

The [follow-up at Hazor and Megiddo](hazor/README.md) expanded the
comparison from 97 to 3,088 Y positions. The three men still share only
one observed change specific to E-PF6748 or a finer branch. At FT178874
each brother has one fragment carrying the derived form, while the Hazor
man has two carrying the ancestral form. The brothers' observations fall
near fragment ends. Hazor also carries the ancestral form at S1896,
an earlier step toward the brothers' reported branch.

[Study design](DESIGN.md) · [All 51 comparisons](outputs/focus.tsv) ·
[Marker counts by man](outputs/y_matrix.tsv) · [Reproduction](REPRODUCE.md)

## What changed when we looked at the Y reads?

Eight of the 11 paternal matches involve six men whose reported branches
belong to E-M84. The [branch search](../22_network_sweep/README.md)
accepts a broad label when the other man's label descends from it. We
examined all nine comparisons between these three men on each side,
including I10769 and I15733, whose reported branches diverge below
E-PF6751. The
[reported paths](outputs/y_paths.tsv) use the same version of the
Yleaf tree as [Study 21](../21_lineage_branches/README.md).

The most informative difference is at **YP4759**, position 14,279,114
on the GRCh37 Y chromosome. The tree assigns its G-to-A change to
E-PF6748. The first count below uses reads with at least three bases
between the observed base and each end. After seeing the counts, we
repeated the comparison with a ten-base margin. All counted fragments
at this site have distinct alignment boundaries within each person.

| Burial and person | Burial range, BCE | Reported Y branch | YP4759 base | Fragments | With ten-base margin |
|---|---|---|---|---:|---:|
| Hazor, I3966 | 1800–1600, context | E-Y5413 | A | 4 | 4 |
| Tel Megiddo, I10769 | 1550–1450, context | E-PF6748 | A | 9 | 6 |
| Tel Megiddo, I10770 | 1550–1450, context | E-M84 | A | 5 | 5 |
| Nerkin Getashen, I15732 | 1439–1293, direct | E-S11387 | G | 3 | 3 |
| Nerkin Getashen, I15733 | 1434–1300, direct | E-Y6186 | G | 4 | 2 |
| Nerkin Getashen, RISE423 | 1407–1211, direct | E-Y5413 | Unobserved | 0 | 0 |

In the original panel the [brothers](https://doi.org/10.1016/j.cell.2020.04.024)
agree at all six callable positions they share. Of the two, I10770 has the
broader reported label. One of his fragments also carries the derived
base at PF6748 itself. **The evidence for a shared finer branch is strongest
within the Levant.** After seeing YP4759, we compared Hazor with each
brother. All three men agree at the only three of the 97 selected sites
covered in Hazor.
Two of those sites mark the broad E-M84 branch. The
[earlier genome-wide comparisons](outputs/hazor.tsv) recovered no
close-kin lead in either analysis. Their archaeological ranges leave
at least 50 years between the burials.

YP4759 accounts for the one difference in each of the six comparisons
with I15732 and I15733. Those comparisons reuse one marker and include
two brothers. [Damage near ancient DNA fragment ends](https://doi.org/10.1073/pnas.0704665104)
can produce apparent G-to-A changes. Even with the end check, this
single position cannot settle the finer branch assignments. Each man
had calls at only 3–14 of the selected positions.
None of the nine pairs had a transversion covered in both people. These
substitutions are less susceptible to common ancient DNA damage. We
retain the archive labels throughout.

The sole exact paternal label match, **Hazor and RISE423**, illustrates
the remaining uncertainty. Both labels read E-Y5413, yet the two men
have **zero jointly callable positions** among the 97. RISE423 shares
three positions with each brother, all on the broad E-M84 branch.
His reads also contain an ancestral observation at Z20970 on that
branch alongside six derived positions. The [pair counts](outputs/y_pairs.tsv)
and [individual calls](outputs/y_calls.tsv) distinguish disagreement
from missing coverage. Hazor and RISE423 have at least 193 years between
their burial ranges. Their autosomal mismatch rate across 140,292
markers was 100.18% of expectation.

## How much of the original signal came from dates and broad labels?

The 51 pairs involve 18 Levantine and 25 Lake Sevan individuals. Only
three pairs have identical labels. The other 48 match through a broader
branch on one side. One individual at Ashkelon, ASH033, accounts for 17 of
the 40 maternal matches through the broad mitochondrial label N. Her
burial range ends at least 176 years before the other burials in those
pairs. The maternal comparisons use the published labels throughout.
The read analysis concerned the Y chromosomes of the six men above
and the autosomal checks needed to identify their files.

The initial search allowed ages from birth to 100 years and a gap of
up to 180 years between possible birth years. That convention admits
burial ranges as much as 280 years apart. The [archive dates and
source dates](outputs/focus.tsv) give a more detailed picture.

| Minimum gap between burial ranges | Matched pairs | All Bronze Age comparisons |
|---|---:|---:|
| Overlap | 10 | 1,218 |
| 1–50 years | 7 | 330 |
| 51–100 years | 5 | 298 |
| 101–280 years | 29 | 641 |
| Over 280 years | 0 | 1,049 |

All ten overlapping pairs are maternal matches. None has direct dates
for both individuals. Ten other matched pairs have two direct dates.
The only exact label with overlapping archive ranges, mitochondrial
H+152 at Megiddo and Lchashen, has a 16-year gap using the published
Lchashen range. That leaves nine overlaps. Two further matches involve
I20436 at Sarukhan. The archive gives 1199–989 cal BCE from a direct
date. The [original sample table](../14_south_caucasus/lake_sevan/outputs/source_review.tsv)
gives 200 BCE–50 CE, which would put both comparisons outside the
initial time limit. We used the registered archive dates for selection.
The [Lake Sevan study](../14_south_caucasus/lake_sevan/README.md) also
documents discrepancies in coordinates. Distances are approximate.

## Do the matches stand out against people from the same sites?

For 33 pairs we could replace at least one person with someone from
another family at the same site. We required comparable marker counts,
the same birth-window category and a mapped lineage without a match
in that system. For 23 of those pairs, replacements were possible on
both sides. We compared each original score with the median among its
alternatives and averaged the two differences where available.

Eighteen of 33 matched pairs scored higher than their alternatives.
The mean difference was +0.09 standardized score units overall and
−0.11 on transversions. Omitting ASH033 left 32 comparable pairs with
differences of +0.14 and −0.06 respectively. Only one of ASH033’s 17 pairs
had a suitable replacement. These
[descriptive comparisons](outputs/contrasts.tsv) reuse people and markers.
They give little indication of a consistent excess of autosomal sharing.

## How well did the screen work?

The main analysis estimates expected mismatch from the 120 people in
the two samples. A larger positive score means fewer mismatches than
expected. The [screen](../03_adaptive_kinship/METHOD.md) requires scores
of at least 4.43 overall and 2 on transversions, at least 5% fewer
mismatches than expected overall, and identity and allele checks.
The highest overall score among the 51 was 1.03, ranking 119th of 3,536.
None reached the exploratory thresholds of 1.5 overall and 0.5 on
transversions with a passing allele check.

| People used to estimate background | Autosomes | Highest score among 51 | Recorded pairs recovered out of 15 | With a reproducible segment |
|---|---|---:|---:|---:|
| Two study samples | All 22 | 1.03 | 13 | 11 |
| Two study samples | Omit chromosome 18 | 0.91 | 13 | 11 |
| Wider regional sample of 283 | Omit chromosome 18 | 0.98 | 14 | 12 |

All six first-degree pairs passed in every analysis. Five had a
reproducible segment. The brothers at Megiddo scored 34.75 overall
and 27.02 on transversions, with recurring intervals on 17 chromosomes
in common across the three analyses. The two missed controls in the
main analysis have less precise second- or third-degree assignments.
One of them, I3707 and I3985 at Baq’ah, had a recurrent segment but
fell just short of the 5% deficit. These controls test recovery within
the samples. Sensitivity to distant relatives across regions remains
uncertain. The three analyses reuse observations.

Two of the 3,485 other comparisons passed only the exploratory criteria
in all three analyses. Neither had a qualifying segment.

* **Tel Megiddo and Lchashen, I10263 and I18276.** The main scores were
  2.09 overall and 1.55 on transversions across 52,742 markers including
  9,384 transversions. The mismatch deficit was 1.99%. The archive ranges
  leave 50 years between burials, rising to 80 with the source date.
* **Tel Megiddo and Noratus, I10101 and RISE412.** The main scores were
  2.85 and 1.08. Only 5,556 markers overlapped, including 1,066
  transversions, and the minimum burial gap was 299 years.

The wider reference analysis alone yielded 11 additional exploratory
comparisons. The [review table](outputs/review.tsv) retains them alongside
the controls and the nine E-branch comparisons. The same analysis also
tested 104 comparisons with two later people at Qornet ed-Deir in
Lebanon. None qualified. The [summary](outputs/summary.tsv) separates
those comparisons and their additional family control.

## Which files belong to the brothers?

The [European Nucleotide Archive submissions](https://www.ebi.ac.uk/ena/browser/view/PRJEB37057)
named for I10769 and I10770 have read groups for other libraries.
We withheld both from the Y analysis. We compared the first part of
each of five files against all 68 archived Levantine assays. The
best eligible assay agreed with the library in every case.

| Run | Filename begins with | Library points to | Eligible assays | Mismatches / positions compared with that person |
|---|---|---|---:|---:|
| ERR4174116 | I10769 | I10270 | 59 | 2 / 5,457 |
| ERR4174114 | I10770 | I10359 | 52 | 2 / 4,132 |
| ERR4174034 | I10263 | I10769 | 3 | 2 / 1,070 |
| ERR4174112 | I10270 | I10770 | 26 | 1 / 1,607 |
| ERR4174102 | I3966 | I3966 | 48 | 22 / 3,997 |

We used the last three rows for the Levantine Y comparisons. Both
brothers agreed with all comparable transversions in the respective
files, 205 and 331 positions. Only three assays had enough overlap to
rank for ERR4174034. The other brother agreed at 870 of 930 positions
in that file, below the required 1,000 positions. The
[file comparisons](outputs/file_comparisons.tsv) preserve every assay,
including those below the minimum. These checks support correspondence
with the public genotypes. They cannot locate the source of the naming
discrepancy or establish sample custody. The genome-wide screen used
the separately indexed [public genotype archive](https://doi.org/10.7910/DVN/FFIDCW).
The sequencing reads and archive calls can come from the same material.
No source label, pedigree or registry entry changed.
