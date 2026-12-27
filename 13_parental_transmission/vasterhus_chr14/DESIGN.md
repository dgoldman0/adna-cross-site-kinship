# Can the family test distinguish the two maternal transmissions?

The [Västerhus family comparison](../../01_viking_age_pilot/outputs/k1_ancibd_tracts.tsv)
places a chromosome 14 match with the Staraya Ladoga man VK20 inside
a longer maternal match with the daughter. The son shares the shorter
interval. Test whether direct observations in VK20 favor the predicted
maternal alleles where both siblings received the same allele and
favor the daughter's allele where the siblings received different
alleles. Both outcomes are needed to recover the known pattern.

## What is already known

The reported boundaries, family roles, [previous ranks](../outputs/ranks.tsv),
genotype checks, numbers of informative sites and coverage in VK20 and
candidate peers were known before this test. The original ranking used
the daughter's homozygous calls and her heterozygous calls with a
homozygous mother. Both comparisons below require heterozygosity in
mother and daughter. The father's genotype resolves the ambiguity.
The new sites were unused in that ranking. The original interval calls
and the imputation still share observations with this test. This is a
retrospective test of discrimination within a known family.

## Inputs and fixed comparisons

Use the five separately imputed public samples in Study 1, the Study 13
input hashes and the common GRCh37 marker grid. Compare overlapping
three-person and five-person files. Require assigned dosage probability
at least 0.99 for each family member and reference allele frequency
0.05–0.95. Use observed single alleles from the AADR v66.p1 Viking
subset (doi:10.7910/DVN/FFIDCW) for VK20 and peers. Require unique
physical positions and exact allele pairs in either orientation. Reproduce
Study 13's orientation counts, individual identifiers, publication and
run identities and its 72-person roster. Audit the public Viking rows
for duplicates over 22 autosomes, including the daughter. Check the
reported pedigree and Study 1's sample and sex records for the four
family members. Stop on unresolved identities or holds.

The mother is mbv111, the father mbv190, the daughter wes056 and the
son mbv250. Withhold the mother independently for each child where
the father is homozygous and the child heterozygous. Compare the allele
opposite the father's with the mother's homozygous calls on the full
daughter interval. Require at least 100 checks with 98% agreement and
20 transversions with 95% agreement for each child and the distinct
union. Failure limits interpretation to diagnostics.

Use these inclusive base coordinates. Keep the small tail beyond the
son's reported end outside both primary comparisons.

1. In the son's reported overlap, 57,306,910–90,082,265 (53.07–86.41
   centimorgans), require a homozygous father and heterozygous mother
   and children. The inferred maternal allele in both children is the
   alternative to the father's.
2. In the preceding part of the daughter's reported match,
   30,575,473–57,306,909, retain a heterozygous daughter and mother,
   a homozygous father and a son homozygous for the father's allele.
   Compare VK20 with the daughter's maternal allele and with the son's
   opposite allele at exactly the same sites.

Use the seven other Russian burials in the [fixed shotgun panel](../outputs/candidates.tsv)
as the primary peers. Exclude all peers with any arm in release a3e4119d.
Repeat with the full eligible panel and with the same burial site alone.
Report genotype and marker losses. Compare calls and transversions in
each half, at 0.999 dosage probability and at the same marker classes on
chromosome 22 (39,316,732–49,178,311) as diagnostics. That chromosome
has a reported daughter match and no reported son match. Missing calls
or a missing segment are inconclusive.

## Decision

For each primary comparison require 20 target observations including
five transversions and at least three peers each sharing ten called
positions with VK20 including three transversions. For each usable
peer compare agreement on the same positions. Require VK20 to beat
at least 80% of peers strictly, with positive mean differences over
peers both overall and on transversions. In the second interval also
require more agreements with the daughter's allele than with the son's
overall and on transversions. Give each peer equal weight. The
transversion checks matter especially for untreated libraries.

Report each outcome separately. A result on one interval cannot rescue
the other. For each primary marker class, omit VK20 and substitute each
regional peer in turn. For a positive control, replace each observed
allele with the predicted one with probability one half, retaining
missingness, for 1,000 draws per usable peer in ID order (seed 1314
for the overlap and 1315 for the preceding interval). Report sensitivity
of the peer rule under this idealized model. One family cannot supply
a population error rate, independent replication or a precise crossover.
Retain the earlier family evidence regardless of this result.
