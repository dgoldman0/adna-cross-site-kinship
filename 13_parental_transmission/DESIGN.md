# Study 13. Testing an absent parent's contribution against that parent's DNA

[Harney and colleagues (2023)](https://doi.org/10.1126/science.ade4995)
already used a historical family to investigate connections through an
unsampled parent. At Catoctin Furnace they identified a mother and two sons,
inferred aspects of the father's ancestry and considered how modern families
could connect to Family A. Among 8,721 linked modern pedigrees, 83% had their
most likely connection through an ancestor of the sons' father
([Fig. 7 and discussion of table S19](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/Catoctin_main_Science_2.pdf#page=9)).
This describes the routes favored by their model. Their sample of about
9.3 million modern participants supplied no independent truth labels for
those routes.

We extend that line of inquiry with an independent public implementation
and a test possible at Västerhus. Both parents were sampled. How often does
a prediction made from a child and one parent agree with the other parent's
DNA? Can the distinction between the two parental contributions help a
search recover a known comparison? These questions separate the recovery
of transmitted alleles from the discovery of relatives.

## Registration and prior knowledge

Freeze this plan before calculating new outcomes. [Study 1](../01_viking_age_pilot/README.md)
already established the working pedigree, selected the comparison and
published the intervals, directions and a raw chromosome 1 check. We know
that 195 of 199 informative sites favored the father on chromosome 1 and
that the other 12 long intervals favored the mother. All 13 count as
ascertained positive controls. The off-interval ratio was 16,991 paternal
to 42,280 maternal. A 50% null would be misleading. These data can test
allele recovery and retrospective ranking within one family. They cannot
estimate performance on newly encountered families.

Use the published Kindred 1 roles in [Krzewińska et al.](https://doi.org/10.1126/sciadv.aeb8588)
and Study 1's reviewed sample assignments. The mother mbv111, father
mbv190, daughter wes056 and son mbv250 are distinct individuals. VK20
from Staraya Ladoga is the historical comparison. Use the published roles,
not ages or the genetic score, to orient the family. Check public runs,
sample order, sex, skeleton and master identifiers where available,
duplicate flags, family annotations and prior genome-wide quality checks.
Use only one primary assay per person. Do not treat repeated assays,
siblings, linked sites, windows or repeated masks as independent families.
No new cross-site relationship, calendar direction or degree will be claimed.

Use Study 1's separately imputed GRCh37 calls from ENA projects PRJEB87513,
PRJEB57364 and PRJEB37976, and the public AADR v66.p1 2M Viking subset.
Record SHA-256 digests, reference orientation, exact input scope and any
retrieval failures. Check matching marker identities and the first three
samples between the three- and five-person archives. Investigate material
disagreement before interpreting results. Shared reference panels can still
produce correlated errors.

## 1. Reciprocal parental masks

Use chromosomes 14 and 22, the two autosomes with both parents and both
children in the archive. For each child separately give the inference only
the child and one parent, reversing parental roles in turn. Restrict to
biallelic single bases with panel alternate allele frequency 0.05–0.95
inclusive. Require probability at least 0.99 for each called genotype.
Repeat at 0.95 and 0.999 and independently tabulate transversions, which
avoid the common ancient DNA transition errors. Apply the same confidence
cut to the hidden parent only at evaluation. Check all nine dosage pairs
against enumeration of parental gametes.

* Opposite homozygotes conflict. Two heterozygotes leave two assignments.
  Abstain in both cases and report them separately from low confidence.
* A compatible homozygous child identifies an allele both parents passed.
  These sites contribute to recovery, but cannot tell the two sides apart.
* In a heterozygous child with a homozygous observed parent, the other
  allele must have come from the hidden parent if all calls and roles are
  correct. This is the primary test.

For each class count resolved sites, hidden low confidence, hidden
heterozygotes and agreement or disagreement with hidden homozygotes.
Only a confident homozygote gives a unique allele check. Compare the
panel's more frequent allele (reference at a tie) and, at distinguishing
sites, the other transmission. Report both directions and both children
separately. A heterozygote can carry either prediction. Count the extra
positions gained from the son and test whether opposite transmissions
in the siblings predict a heterozygous parent.

Repeat the primary comparison retaining 50%, 25% and 10% of one-centimorgan
blocks with 100 fixed pseudorandom masks per fraction. Report yield, masks
without checks and agreement across masks. This tests sparse coverage of
the marker grid. Re-imputation at lower sequencing depth is a separate test.

## 2. Independent read check of the father

Predict from the daughter and mother alone on chromosome 1, bases
165,000,000–205,000,000 inclusive. Separate the previously selected
175,389,466–193,411,741 interval from both flanks combined. Use only
distinguishing sites at 0.99. Inspect mbv190 reads (ERR16680394) without
requiring a call in VK20. Follow Study 1's pileup filters, mapping and base
qualities at least 30, five bases trimmed from either end, no secondary,
supplementary or duplicate reads. Count reference and alternate observations.
Compare with unanimous support from at least six such reads, repeating at
four and eight and on transversions. Report mixed and insufficient evidence.
Read unanimity can miss a heterozygote. Compare with the more frequent
allele and keep direct observations separate from imputed checks.

The ENA index request returned an empty directory listing. Use a bounded
slice of the coordinate-sorted public BAM with both boundaries outside
the analysis span. Check block integrity, reference, ordering, and reproduce
both rows of Study 1's chromosome 1 read summary at published precision,
including checks against VK20 and wes056, before accepting the result.
Record digests of the exact byte ranges. The original index and whole-file
digest remain unverified in this retrieval.

## 3. Previous matches and a search comparison

Reproduce the archived trio counts on all 22 autosomes, including the
secondary 6.43 cM chromosome 3 window and the background outside all
ancIBD v0.8 intervals of at least 8 cM. Keep Study 1's maximum genotype
probability rule for this reproduction. Report transversions separately.
No votes means unresolved. Keep the original 13 long intervals fixed for
the ranking comparison. Include full nonoverlapping 12 cM map tiles
outside every archived ancIBD interval as background checks. Neither the
tiles nor the comparison people are certified unrelated.

Rank VK20 among primary shotgun individuals in the same AADR publication
(MargaryanWillerslevNature2020) with Pass assessment, no annotated family
relation and 300,000–700,000 covered 1240k markers. Exclude other people
listed in Study 1's candidate table with VK20 or wes056. Require unique
master records. Join unique positions by chromosome, base and unordered
allele pair, orient the AADR observation to the imputed alternate allele
and discard missing or heterozygous direct calls. Require over 98% agreement
with each of VK20 and wes056 at their own confident homozygotes across
autosomes as an orientation control.

Use the same candidates and positions for both searches, omitting the
queried candidate from its reference at each position. Require five other
observations per site. The baseline sums observed minus expected agreement
with the daughter's confident homozygous calls. The family score adds
the absolute sum of observed minus expected agreement with the inferred
paternal copy at distinguishing sites. The sign identifies the favored side.
Divide each score by the square root of its contributing site count. Apply
the same two-sided choice to every candidate. These are ranking statistics,
not normal deviates. Rank ties against the target. Compare top 1, 5 and 10
at equal review budgets. Keep cases with insufficient information visible.
Require at least 30 baseline and 30 distinguishing observations for paired
ranks. Check the direction against at least six distinguishing transversions,
both physical halves and each omission of a physical quarter. Abstain on
a zero, missing or inconsistent direction in this stability check. Measure
how often background windows also favor a side.

These intervals were selected using the same people. A gain here would
motivate testing on withheld families with unseen intervals, a frozen
search budget, matched populations and independent confirmation. It
would not establish an increase in discovery. An inferred transmission
stays attached to the observed family and contributes no extra person,
edge or placement route. No modern target, tool or network change is part
of this validation.
