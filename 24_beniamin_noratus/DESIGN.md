# The two Beniamin connections to Noratus

## What a date can establish

This follow-up begins at `2a6ac06897c43f6bf35ad1b6fc2115314da26fa9`.
The [two genome-wide leads](../14_south_caucasus/armenia/README.md), repeat windows, estimated segment
lengths, family labels, earlier archaeological dates, changes in public metadata
and a warning about homozygosity in I18467 are already known. This design precedes
the new transmission fits. The purpose is to test the compatibility of specific
family histories with the dates. Keep the original network, its date holds and
all earlier scores unchanged.

Read Southern Arc Data S1 and S2 for all Noratus individuals including those
outside the regional date cut, and the two Antonio et al. tables for Beniamin.
Compare specimen codes, dating methods, laboratory numbers and ranges across
the publications and the public v54.1.p1, v62.0.p1 and v66.p1 annotation
files of the [Allen Ancient DNA Resource](https://doi.org/10.7910/DVN/FFIDCW).
Use v66.p1 for genotypes. Trace each directly dated person by their own specimen.
Keep archaeological layers, dates of other occupants and dates derived from
relatives distinct. A shortened grave number cannot resolve duplicate codes.
Treat R11655 (excluded for contamination) only as a documentary record.

## Genetic test without chronological information

Use the existing 121 primary individuals, archive order, calls and control
rules from the [Armenia design](../14_south_caucasus/armenia/DESIGN.md). Reproduce the input hashes,
assay membership, library guard and identity decisions on all 22 autosomes.
Withhold results on an identity alert. Use the 76 comparisons between the
four Beniamin and 19 Noratus people to show local background, including
the two targets I18467–R11536 and I18470–R11675. Other pairs can include
relatives. Keep every combination within Noratus Tomb 1 (I18468, I18470,
I18481, I19321) and Tomb 19 (I18467, I18486, I19329), including the two
pairs sharing shortened numbers. Include all twelve active pairs as controls,
retaining the degree ranges in the source table. Also check I18470 and
I19328 who have the same reported mitochondrial label. Score each pair
once per condition. Do not promote any additional comparison from this test.

Use the Genetic Kinship transmission model in Genetic Network Discovery at
`9918977b19a82bdccd97ec60a1e3246dcb81660a` with the third person unobserved.
Compare no recent link, direct descent and full collateral relationships
of degrees one through four, and half relationships of degrees two through
four. Include each distinct split of transmissions between the two lines
and use both directions for date tests. Do not use sex, burial dates, lineage
labels, previously estimated segments or graph connections to choose which
history wins. Use the original archive calls, so this is a sensitivity test
of the earlier evidence. Each candidate model has the same selection of
markers for its pair. The recombination map is sex averaged.

Keep one representative per recorded family, removing both families tested
and the other Tomb 1 leads from the reference when a Tomb 1 participant or
R11675 is tested. Require 14 reference calls and at least two copies of each
allele. Exclude repeated positions, chromosome 6 at 25–35 Mb and chromosome 8
at 7–13 Mb as in Study 8. Use the toolkit's 0.05-centimorgan spacing,
choosing transversions separately before spacing. Use the default error
rate 0.005. Repeat the two targets with all Noratus and Beniamin families
excluded, and at 0.1-centimorgan spacing with the primary reference.
For each target and the controls check the direction of the degree
preference after omitting each autosome in turn. Compare all markers and
transversions. Retain log likelihoods, ties within 0.00001 and the best
alternative degree. Repeat in reverse pair order. Compare output bytes.

As a separate stress test for I18467, allow her parents to be first cousins.
Test her grandchild, her half-sibling, a sibling of one parent, one of the
two common great-grandparents, a full sibling of her two related grandparents,
and a child of that sibling. Include an unrelated man. This small selection
asks whether routes through shared ancestors can reproduce the pair's
signal. Runs of homozygosity motivate this sensitivity check and cannot
identify her parents' exact relationship. These templates are illustrative.
A single sampled allele at a position cannot itself establish within-person
homozygosity. Report both marker sets and do not promote an exact pedigree.

## Dates tested after fitting

Use calendar years increasing forward, with BCE years negative. Keep half-year
limits from the source. Treat observed dates as death dates, allowing no
extra burial delay. Keep source ranges separate from archive ranges and
treat I18470's archive date only as a conditional calculation. For each
simple outbred history in both directions, bound age at parenthood and
death. A parent must survive to the child's birth. Check the following
assumptions, applied irrespective of sex to give broad envelopes.

| Scenario | Years at a child's birth | Years at death |
|---|---:|---:|
| Adult sensitivity | 15–45 | 15–60 |
| Broad, as in the earlier Sevan comparison | 12–60 | 0–100 |
| Extreme stress test | 12–75 | 0–110 |

Enumerate allowable differences using shortest paths for birth and death
year inequalities. Check the maximum death separation, whether each pair
of intervals admits a solution, and the extrema of possible ages. Also
drop the Noratus date to obtain the range implied by Beniamin alone.
Ask whether the same person's life could then accommodate the published
relative at Noratus (I19323 or I19321) in a second- or third-degree
relationship. Treat the two arms as necessary pairwise constraints on a
shared life, allowing unsampled ancestors to differ across arms. A feasible
assignment does not establish a joint pedigree. Keep ages, generations and
gaps explicit. Feasibility is an existence test without population probabilities.
Check the algorithm against direct enumeration on a small calendar and
analytic maximum separations. Apply the same calendar check to the controls.

A relative-based date, a different occupant's radiocarbon measurement or a
fit among these models cannot decide when either disputed individual lived.
Date envelopes depend on assumptions about generations, lifespan, specimen
identity, calibration and burial. Do not infer migration, shared residence,
novel kinship or a date correction. Budget up to ten minutes of low-priority
compute for the two runs, with small public metadata downloads only.

## Retrospective review of reference families and dates

The original design is preserved in `cf0312e`. The results in `f219556`,
the pair ranks, the Bagheri-Tchala uncle comparison and the effect of
exchanging the two Beniamin dates were known before the separate case
review. The tables below document those observations after selection.
They add no fitted relationships.

* Describe every recorded comparison in the Armenian study, separating
  its 12 primary controls, two targets and six lower-coverage comparisons.
  Rank the primary pairs by the ratio of observed to expected mismatches
  among all scored primary pairs before the allele checks. Preserve the
  original eligibility decisions, transversion results and date holds.
* For the two Noratus burial periods show every ordered choice of two
  different radiocarbon intervals from the four Beniamin panel members.
  Preserve the published assignment as the sole observed one. Keep
  relatives' dates out of this diagnostic. An alternative with a smaller
  gap says nothing about the probability of a specimen error.
* Identify public nuclear alignments and coverage for the two pairs,
  the two published Noratus relatives, and the two fathers and sons at
  Bagheri-Tchala. This is a metadata inventory. A further analysis of
  the reads would require a separate design with matched controls.
