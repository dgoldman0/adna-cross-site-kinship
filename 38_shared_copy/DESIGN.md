# Study 38. Identifying a shared copy and predicting its alleles

This prospective exploratory comparison has two outcomes. Can retaining
both alleles in one or two people distinguish a common chromosome copy
from overlapping matches on different copies? Given evidence for sharing,
how well do the observations predict the allele on that copy? Test the
questions separately. Keep the research code outside the packages. Do
not update networks, dates, relationships, discovery rules or ancestry
assignments. No external lead is a truth label.

## Observations and separation

Use [IGSR high-coverage chromosome 22](https://www.internationalgenome.org/data-portal/data-collections/1000genomes_30x/)
(GRCh38, PRJEB55077, April 2022 phased panel, 3,202 samples) and its
pedigree, with Phase 3 population labels. Use biallelic SNPs with panel
frequency 0.05 to 0.95 and the supplied CM field. Panel ascertainment
is shared. Ignore supplied phase in empirical scoring and in assigning
transmissions. Use phased chromosomes only as simulation inputs.

Use complete nonoverlapping windows of 5 and 10 centimorgans (cM) from
map multiples of their length. These overlap across lengths. Reserve
positions by a fixed integer hash of base position modulo five, before
inspection of inheritance. Use buckets 0 and 1 to label transmissions,
2 to check predicted alleles and 3 and 4 to identify sharing. Choose
at most one site per 0.01 cM bin per marker class and purpose by hash
priority. For transmission labels use all reserved markers. Classify
transitions and transversions separately. Use all eligible survivors
at prediction sites. Alleles at entirely unobserved positions are
unidentifiable in this sitewise model.

Exclude every known parent and child, including incomplete records, from
the reference and simulation pools. Require distinct people and unique
labels. Reject a reused person, duplicate assay, identical complete
chromosome or a pedigree inconsistent with the recorded roles. Keep
related families together. Estimate background frequencies separately
from each simulation donor pool using the first 40 eligible reference
individuals by ID in its population, with half-count smoothing. Use
nonpedigree superpopulation frequencies for empirical trios, pooling
where metadata is insufficient. Keep the five extended families out of
calibration. Their two-child structure is known before scoring. Additional
generations in three of the families do not constitute separate replicates.

## Inheritance test

On a nominated interval, enumerate all distinct assignments of two
different founder labels to each of three or four people, up to relabeling
and within-person order. Permit shared pairs of copies. Compare a single
copy common to everyone with every assignment lacking such a copy,
including pair only, opposite copies in any role, cycles and background.
Sum over independent founder alleles with the outside frequency at each
marker. Use an unordered genotype observation for a diploid participant
and a uniform draw from their two copies for a single-allele participant.
Allow 1% symmetric error per observed allele. Require complete observations
at a scored marker. In each marker class compare the best constant common
assignment against the best constant alternative and a single change at
a quarter, half or three quarters of the span, with at least one side
lacking a common copy. Charge four natural log units per change. Use
the smaller of the two class margins. Require 20 markers per class and
at least two per quarter per class. Keep every coverage failure in
the denominators. Report whether a constant common assignment still
leads in both classes when each quarter is omitted.

Compare on the same sites with (i) 20 draws of a single allele per typed
person, averaging the two class margins over draws before taking their
minimum, (ii) the weakest of the pairwise one-copy versus independent
scores and (iii) a diagnostic restriction omitting opposite-copy
alternatives through a diploid participant. These are controlled score
comparisons. The single-allele control extends the previous copy test to
the same assignments. Check compatible likelihoods against the existing
Genetic Kinship formulas. Do not count draws as new samples.

## Linked simulations

Use seed 38038 and independent streams. Use JPT and TSI for calibration,
then CHB, FIN, GIH and LWK for testing without retuning. Randomly draw
distinct donors within population and an intact chromosome per founder
over a random window. Keep marker correlation and allow incidental
sharing. Simulated labels denote the imposed transmissions. Include
every participant as the opposite-copy bridge in triples. Include
unrelated, one pair, a triangle of three pairwise matches with no common
copy, partner changes, and sharing limited to part of the window. For
quartets include a five-pair overlap without a common copy, a three-person
subset, and competing pairs. Include simple common copies and a common
copy with additional sharing. Use a balanced mixture of these named
scenarios, 100 trials per scenario, population, length and group size.
Report exact interval recovery for the constant common target on the
nominated span. For the partial target, separately measure whether the
best split finds the true common side and boundary to within 0.5 cM in
both classes. This experiment does not locate unrestricted endpoints.

Retain one diploid in triples and two in quartets. For the other two
people observe one allele per site independently with 80% availability.
Flip observed alleles at 1%. Repeat the held-out experiment with 55%
availability, 2% errors, background halfway toward the pooled frequency,
and an extra short shared block on private copies to stress background
structure. Use the same underlying founders and imposed core. This stress
does not capture all forms of endogamy, imputation or laboratory error.

Calibrate each method separately per length and group size. Choose the
lowest strictly exceeded threshold on 0 to 30 by 0.5 with at least
20 calls and (false calls + 1)/(calls + 1) at most 5%. Otherwise abstain.
Freeze those rules before testing. Report observed false discovery
fraction (undefined without calls), sensitivity, counts and uncertainty
including population variation. The mixture prevalence is artificial.
The exploratory screen requires at most 5% false discoveries, at least
50% recall and a gain of at least ten percentage points over each of
the single-allele and pairwise controls in both lengths and sizes on
ordinary held-out trials. Report stress separately and flag any
failure of error control. No post hoc selection of easier strata.

## Empirical checks

Use all complete IGSR parent pairs and one child per distinct parent
pair, first child by ID. The child shares opposite parental copies under
ordinary transmission. A call for a common copy is a conflict with this
simple history. Background relatedness remains possible. Rotate the
diploid role and select a window deterministically by family, independent
of scores. Report the bridge role separately.

For all five two-child families compare each parent with both children,
using the parent as diploid. At reserved sites where that parent is
heterozygous and the other homozygous, infer the allele passed to each
child by subtraction. Require at least 12 informative sites including
two in each half and at least 95% agreement or at least 95% disagreement
to label a window same or opposite. Report ambiguous windows explicitly.
Ignore Mendelian errors for labels and record their count. Score every
window blind to those labels. The two parental directions and windows
are clustered within family. Report yields by family. These masks mimic
sparse data on modern calls. They cannot replicate ancient DNA damage.

Repeat the sibling and parental comparisons on the archived Västerhus
family from [Study 13](../13_parental_transmission/README.md), chromosomes
14 and 22 only. Use the four published, separate ENA runs listed in that
study, verified roles and distinct sample and skeletal identities. Exclude
the unrelated comparison. Require confident imputed genotypes (at least
0.99) for labels and diploid calls, use the daughter's actual AADR v66.p1
single-allele observations at exactly aligned sites, and draw one allele
from the son's confident genotype. Check call orientation against the
daughter's homozygotes. Apply the same marker and coverage rules. Record
the [AADR source](https://doi.org/10.7910/DVN/FFIDCW), public run IDs and
SHA-256 digests. Shared imputation references and sparse coverage make
this a transfer check only. No claimed new relatives.

## Reconstruction and decision

At disjoint prediction markers assume one common copy and independent
other copies. Estimate the probability of the shared allele using the
same emission model. Compare mean squared probability error (Brier loss)
against the outside frequency and the first diploid alone. Report accuracy
and yield above 90% confidence, using the larger allele probability.
In simulations evaluate all simple common trials and those passing the
interval rule separately, including the effect of extra sharing. In
families with a same-copy label, hide the second child's entire prediction
genotype and the other parent's calls from prediction. Score against the
second child's transmitted allele where the other parent is homozygous.
Require both first-child and focal-parent observations. Report the
heterozygous focal-parent subset separately. Scores conditional on true
sharing show potential even when the end-to-end test abstains.

Seek lower loss than both controls in held-out populations and most
informative modern families with transversion replication. Report
whether the ancient records can discriminate. These tests cannot
recover phase across gaps or validate a historical sequence. Even a
pass warrants a larger independent replication including externally
called intervals, imputation donor exclusion, calibrated genotype
uncertainty and direct benchmarks against specialist callers before
a release decision. A failed gate keeps the method experimental.
