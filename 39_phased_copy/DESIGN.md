# Study 39. Can a phased chromosome identify a copy shared across several people?

This is a prospective exploratory study of nominated intervals. Can
retaining the order of the two alleles in one person improve recognition
of a common copy, including when phase changes inside the interval?
Can we read the right allele at a withheld position, and what can we
recover if both of that person's alleles are missing there? Keep these
questions separate. Do not discover new intervals, assign ancestry,
date a segment, edit a toolkit or change any relationship or network.

## Inputs and separation

Use the public 1000 Genomes high-coverage panel (PRJEB55077), pedigree
and Phase 3 labels. Use chromosome 21 on GRCh38, distinct from the
[previous chromosome 22 study](../38_shared_copy/README.md). Retain
unique, fully called, phased biallelic SNPs with frequency 0.05–0.95,
genetic position supplied and unique unphased chromosome per person.
Use the previous pedigree exclusions and marker hash. Exclude everyone
listed as a parent or child, including incomplete trios, from simulated
founders and frequency references. Check roles and distinct IDs. Use
the first 40 eligible IDs per population for frequency, the rest as
donors, with at least eight donors. Calibrate on JPT and TSI. Hold out
KHV, GBR, PJL and YRI. Reserve the five two-child families and all 597
distinct parental pairs for empirical checks. Reusing their pedigrees
limits independence from Study 38.

Use complete nonoverlapping intervals of 5 and 10 centimorgans (cM) per
length, aligned to multiples of that length. Use the Study 38 position
hash with buckets 0 and 1 for transmission labels, 2 for prediction,
3 and 4 for detection. Keep at most one detection marker per 0.01 cM
bin and substitution class by hash priority. Classes are transitions
and transversions. Reserve all positions in the prediction bucket.
Genetic linkage and reuse across lengths prevent treating markers or
lengths as independent replications.

## Models and readout

P denotes the person with both copies in estimated order, D a person
with an unordered diploid genotype and S a person with a single randomly
sampled allele. Test PDS, PSS and PDDS. Enumerate every assignment of
two distinct founder copies per person up to renaming and order except
in P. Include both orientations in P. At each site average over founder
alleles with the local population frequency and 1% symmetric error per
observed allele. Use the same frequency grid as Study 38. Condition
on complete observations at detection sites. Record insufficient
coverage and retain it in the denominator. Each marker class requires
at least 16 sites and two on either side of the midpoint.

Compare the best common assignment with every static noncommon
assignment. Include complete independence, a participant matching on
opposite copies in any role, and every possible subgroup, in particular
all others sharing while one is independent. Include one change of
assignment at any internal eighth of the interval with at least one
side lacking common sharing. Charge four natural log units per change.
The primary phased fit also allows the same common assignment with the
two observed copies of P exchanged after one cut for the same penalty.
A change in observed phase can have more than one biological or
technical cause. Compare a constant-phase fit without this positive
option, and a control that discards phase by averaging over orientations
at each site in all models. Give the controls the same noncommon
competitors. Use the smaller of the margins across the marker classes.
A passing score must strictly exceed its own calibrated threshold.
Report the best pooled explanation and breakpoint as diagnostics.
Check the inferred side of partial sharing and its endpoint within
0.5 cM. For switched positives check the same tolerance on the phase
switch. Retain misses and abstentions in these rates.

## Simulated inheritance

Use seed 39021, 60 replicates per population, length, layout and
scenario. Sample a window and distinct donors without replacement
within a trial. Take one intact chromosome per founder. Impose the
following histories with balanced counts within each layout.

* Everyone carries A, with independent secondary copies, or with the
  final two participants sharing their secondary copy as well.
* Drop each participant in turn while all others share. Separately
  make each participant a bridge through opposite copies. Include
  background, a three-way triangle or four-way overlap with five
  matching pairs, and a change in matching partner.
* Give the final participant the common copy only on one side of a
  boundary uniform between 30% and 70% of the interval. Alternate
  sides. Keep the underlying order of P randomized independently.

S has 80% availability. Flip observed alleles with probability 1%.
Pair every held-out trial with three perturbations using the same
founders. Exchange the observed order of P from one point uniform
between 30% and 70% onward. Separately move the frequency reference
halfway toward the pooled calibration populations. Finally combine
both perturbations with 55% S availability and 2% errors. Apply the
same frozen thresholds throughout. These are controlled stressors.
They do not represent the frequency of phase errors in a population.

Freeze thresholds after calibration and before testing. For every
layout, length and method use the lowest cutoff on 0–30 by 0.5 giving
at least 20 calls and (wrong + 1)/(calls + 1) at most 0.05. Otherwise
abstain. To advance, require at most 5% observed false discoveries,
at least 50% recovery and at least ten percentage points over the
unphased control on ordinary and switched trials in every layout and
length. An abstaining comparator cannot establish a gain. Report other
stress failures separately. Include population breakdowns, paired
differences and uncertainty conditional on finite pools. Prevalence
is artificial. Calibration here cannot set thresholds for a full search.

## Alleles and empirical checks

On simulated positives evaluate complete withheld sites where the two
true alleles in P differ. At such sites use the pooled common fit to
choose a side of P from detection data alone. Compare the selected
observed allele to the true A allele. Separately hide P entirely.
Estimate A from all remaining participants, the first or last alone
and the outside frequency. Use the conditional shared-allele model
from Study 38 assuming independent other copies. Report squared
probability error, accuracy and yield at 90% confidence, all sites
and transversions, all labeled windows and the called subset. Report
extra sharing separately and keep the ambiguity of two shared copies
explicit. Assess whether the joint predictor improves on each single
participant across test populations. No phase information exists
within a gap containing no differentiating observations.

In the five public two-child families put each parent in turn in P.
Score the children as DS and SS using the same masks. Infer transmitted
alleles at labeling sites by subtraction where the focal parent has
different alleles and the other parent has identical alleles. Use
Study 38's same, opposite and ambiguous labels (at least 12 sites,
two per half, at least 95% concordance or discordance). Count errors.
Use nonpedigree superpopulation references. At held-out heterozygous
sites check the selected copy against the second child's transmission.
Hide both parents and the second child at prediction sites for a
separate prediction from the first child alone. The two children
cannot both contribute to this independent transmission check. Compare
natural and artificially exchanged phase. For controls put one child
per parent pair in P and the parents in DS. Expect opposite copies in
the child. Use a single randomly chosen interval per length and family
unit. The panel phase may incorporate pedigree information. Only
transmission labels derived without phase serve as empirical checks.

## Historical challenges with unresolved inheritance

Use the pre-existing public candidates in the [frozen target list](targets.tsv)
on GRCh37. Retain the wide design boundaries and report later choices
separately. Include all six original comparisons, including the pair
with no third participant. Give that pair only a descriptive mismatch
check. Keep the related ROQ2 and ROQ13 together as one family. Require
distinct archaeological sample IDs and public library runs, combine
replicates within person, check allele orientation and reject duplicate
profiles. Use public PRJEB107193 single alleles, ordered 1000 Genomes
Phase 3 genotypes and unphased Behar genotypes. Never treat selected
candidates, imputed matches or agreement between libraries as truth.

There are no transmission labels here. For diagnosis use all available
positions with the same spacing and coverage rules, reporting the
two classes, strongest alternatives, exclusion of each individual,
and pooled side and breakpoint. Compare merged, shotgun and capture
observations. Vary the frequency background among European, pooled and
the focal modern population excluding that person. Record the effect
of alternative spans and missing coverage. Use no simulation cutoff
to classify these ascertainment-selected historical comparisons.
Preserve the distinction between score sensitivity, transmission
checks and actual genealogy. Even a favorable study requires independent
families, matched negative controls and external caller comparisons
before implementation.

### Eligibility correction before scoring

A pedigree-only inventory after registration found 20 eligible PJL and
10 YRI individuals. Neither can supply 40 frequency references plus
eight donors. Replace them with ITU (98) and MSL (66) from the same
broad regions. KHV (59) and GBR (91) qualify as specified. The final
test groups are KHV, GBR, ITU and MSL. Calibration groups, minimums,
windows and all outcome criteria are unchanged. No chromosome scores
were available for this decision.
