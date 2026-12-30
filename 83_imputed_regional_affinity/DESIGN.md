# Study 83. Do imputed chromosome patterns improve regional comparisons?

Registered before regional or allele scoring. Study 82 estimated the potential of
linked variants with known phase and simulated migration. Here the quantities we
can check independently are withheld ancient allele observations and the ordering
of regional genetic affinities on other chromosomes. Neither gives a ground truth
map of movement. We ask whether short linked patterns improve that ordering over
frequencies at the same markers, whether donor choice changes it and whether two
sources of additional evidence or a correction help.

## Samples and independence

Use the Study 78 public roster with its 45-panel collection, Atlas primary
identities, recorded family groups, all measured relationship components and
duplicate holds. Select 16 people in each of two periods in each of France,
Germany, Hungary, Italy, Poland, Ukraine, the United Kingdom, Georgia and Turkey.
These present-day labels delimit sampling areas. The first seven form the primary
comparison. Adding Georgia and Turkey tests sensitivity to larger differences in
ancestry. Use calendar midpoints from 2500–500 BCE and 250–1750 CE with intervals
at most 700 years wide, known sites, 1240K or shotgun data and at least 25%
callability in the Study 78 chromosome 1 mask. Prefer sites in round-robin order,
then higher chromosome 1 callability within site. Require two sites per cell,
one person per all-evidence component globally, no held identities, no site
appearing in both periods. Record all decisions. The samples reflect preservation,
excavation and study selection. Times refer to groups, never a pedigree.

Independently describe all paired autosomal GLIMPSE2 checkpoints and raw read
counts available in the ten work directories of Studies 37, 42, 43, 47, 48, 51,
52, 62 and 65. Require exact identity on the primary roster, no holds and one
representative per component for the summary. Require the reported fraction of
genotypes reaching posterior probability 0.99 to be at least 65%. Check polarity
against transversion read counts for confident homozygotes. Report discordances
and all exclusions. The reads may have contributed to imputation. Agreement
measures consistency only. These selected people do not define regional samples.

## Interventions

Run GLIMPSE2 separately per person on chromosomes 19–22. Use the public Phase 3
GRCh37 haplotypes on the ancient imputation grid, keeping biallelic SNPs variable
in both panels. Start with 488 non-European donors and the 312 European donors
in the Study 76 unrelated set. Replace all 312 with the next non-European donors
in the same fixed random ordering (seed 831). These are population labels of
reference donors. The swap cannot remove every trace of European ancestry.

Use unambiguous exact position and allele matches between the 2M grid and
imputation grid, excluding strand-ambiguous pairs, duplicate coordinates, explicit
heterozygotes and missing calls. Interpret each surviving ancient call as one
allele with 1% error (relative phred likelihoods 0/3/20 or reverse). Withhold
one fifth of sites as a group across all people before imputing. Validate on
transversions and repeat imputation with only transversion input in the original
panel. The reduced grid and single observations intentionally differ from the
full sequencing pipeline. Exclude deep and structurally problematic Study 73
intervals from focal comparisons. No segment or relative will be called.

Give both panels an identical second dataset with the observed alleles permuted
independently across people within each period, area and marker. Preserve every
missing call, allele total and holdout. This destroys within-person linkage in
expectation. A pattern on that input can come from the remaining frequency,
coverage or reference information. Use the same imputation seed per person and
chromosome in all conditions.

## Comparisons and interpretation

* Estimate each early area's affinity to each later one by the mean product of
  their allele frequencies after subtracting each period's mean across areas at
  each site. Use raw transversions on chromosomes 1–18 as the independent
  criterion. Require at least four observations per area and period at a site.
  Check agreement between odd and even chromosomes, and between 1240K targets and
  other coordinates using Rohland et al. Supplemental Data 1. Separate non-target
  sites within 100 base pairs of targets from more distant ones. Report missing
  support. Also test whether adding nearby non-target observations on chromosomes
  19–22 to the observed target baseline improves agreement on other chromosomes.
  This is a capture check. A nearby observation can share a molecule with a bait.
* Use common transversions (minor frequency at least 5% across all 1,399 donors)
  on chromosomes 19–22 and all pairs 0.06–0.44 cM apart, with the same endpoints
  for frequencies and linkage. Estimate within-area haplotype covariance by
  averaging the phased product and removing the product between distinct people.
  Use posterior mean dosages for frequencies and weight phase by the two
  heterozygote probabilities. Repeat without phase and at 1.77–2.15 cM. Compare
  the panels and their shuffled controls. For bias adjustment subtract each
  area's shuffled covariance before matching areas. Test the average across the
  panels as a second sensitivity check.
* Measure the fraction of pairwise orderings of later areas reproduced per
  early area, splitting ties. Compare raw frequencies, imputed frequencies,
  linked scores alone, and an added linkage term calibrated on the other early
  areas by least squares with standardized predictors and a unit ridge penalty.
  Hold out an entire early area in each fold. Report per-area changes, donor
  reversals and sensitivity to removing each predictor chromosome. Treat shared
  people, markers, folds and comparisons as dependent. An improvement must
  survive both panels, exceed the shuffled improvement and be positive in at
  least three chromosome omissions per panel to recommend linked scores here.
  Prefer a correction only if it improves prediction in both panels and reduces
  disagreement between panels. Reordering alone measures sensitivity. It does
  not establish which ordering is closer to the historical one.
* Repeat the short comparison for pairs with at least one minor frequency from
  0.5% to below 5% and neither below 0.5%, and for their addition to common
  scores. Check held-out minor-allele probability separately on observed minor
  and major alleles and report squared error against the observed draw. Use
  donor frequencies as a baseline. Check the direction of the imputed shift
  toward the changed donor frequencies. A rare signal needs improved ordering
  as well as support from observed alleles. Conditioning only on recovered rare
  alleles would hide false positives.
* Require 100 assessable sites or pairs for reporting any ranking, and 100
  withheld minor observations before comparing their probabilities. With fewer
  than seven qualifying primary areas or poor odd/even agreement (below 65%),
  regard the primary exercise as descriptive. Even a success validates a
  regional affinity proxy at these dates and sample sizes. No exact historical
  phase, true corridors, selection, or cause of regional similarity is known.
