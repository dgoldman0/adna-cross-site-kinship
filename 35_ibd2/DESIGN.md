# Study 35. Can sparse observations distinguish one shared copy from two?

## Decision before scoring

Test two uses of a three-state hidden Markov model on prepared autosomal
genotypes. First, given a first-degree pair, does the pattern of mismatches
favor full siblings or a parent and child? Second, given full siblings,
where did they inherit both chromosome copies identical by descent (IBD2)?
The expected normalized mismatch is 0.75 for either relationship. Only
the distribution along chromosomes distinguishes them in this model.

This is a conditional experiment. Keep the scanner, thresholds, identity
holds, genome-wide leads, segment records and network unchanged. The
Rumin labels, first-degree mismatch and locations below are already known.
Use them for a case study. Evaluate accuracy separately on simulations
with known transmissions and agreement with archive classifications.

## People and inputs

Use the frozen [Study 3 Viking panel](../03_adaptive_kinship/README.md),
its regional correction and the [Study 1 roster](../01_viking_age_pilot/outputs/viking_roster.tsv)
from [AADR v66.p1](https://doi.org/10.7910/DVN/FFIDCW). Include all
unordered primary pairs explicitly labelled 1.0d siblings or brothers,
or 1.0d father or mother with son or daughter in either order, including
unknown direction. Deduplicate mirrored records. Omit unspecified,
malformed and conflicting relationships. For a family-level comparison
give equal weight to each connected component within each class, using
all included first-degree links to define components. Archive labels may
use overlapping genetic evidence. Withhold them from likelihoods.

Require different master IDs and distinct identified specimens, review
locality, sex and lineages, exclude repeat assays, retain Study 3 quality
and identity holds, and hold any pair with all 22 chromosome ratios within
0.12 of 0.50. Record exclusions. Never require a positive segment call.
Score PCA0244 and PCA0246 separately. Include the Study 1 cross-library
mixture PCA0333 and PCA0386 as an adverse example outside both models.
No other pair is eligible. This experiment makes no discovery claims.

Use the original autosome and marker exclusions. Require a single
observed allele per person per site. Report any discarded heterozygous
calls. Thin forward at 0.035 centimorgans (cM) on all markers and
independently on transversions, which are less susceptible to common
damage. These observations overlap. Never combine their likelihoods.
Retain the frozen pair adjustments at published six-place precision and
10 cM regional factors. Hold them fixed under resampling.

## Comparison

For zero, one and two shared copies the baseline probabilities of mismatch
are b, 0.75b and 0.5b, where b is the Study 3 expected mismatch clipped
to [0.005, 0.495]. This assumes uniform independent draws, outbred parents
and the same background for unshared copies. The multipliers follow
[Popli, Peyrégne and Peter](https://doi.org/10.1186/s13059-023-02847-7).
Use individual markers. KIN's read-based homozygosity estimates and
window-level estimates of overdispersion are unavailable here.

Reset at each autosome. Under parent–child hold the state at one.
For siblings start at (1/4, 1/2, 1/4). Each parent's match indicator
flips independently with probability (1 − exp(−4d))/2 across d Morgans,
from two independent Poisson crossover processes. Sum over states and
compare the natural log likelihood of siblings minus parent–child.
Report positive and negative signs, ties as unresolved, and separately
require absolute difference at least log(10) for strong support.
These are model comparisons conditional on a first-degree choice.

Compare the ability to rank siblings above parent–child pairs by area
under the receiver operating characteristic curve (AUC, ties half).
Use the same positions for the existing two-state likelihood minus the
constant one-copy likelihood, and for the three-state contrast.
The two-state comparator uses the scanner's starting sharing probability
0.04 and rates 0.35 and 3.5 per Morgan. It supplies a baseline statistic.
The production scanner itself assigns no sibling label. Also compare
the standard deviation of chromosome mismatch ratios. Assess omission
of each chromosome. Downsample every sufficient control 20 times to
13,444 transitions and 3,784 transversions before thinning, matching
Rumin's counts. Average draws within a pair. Repeated draws are dependent.

## Rumin and local resolution

Smooth state probabilities under the sibling model at the midpoint of
each full 1 cM bin of the retained autosomal map. Integrate by summing
those values across bins. A chromosome with no data returns 25% IBD2.
Track positions with probability at least 0.80 separately. Test whether
mean IBD2 probability exceeds 0.50 on chromosome 3 at 22.88–66.94 cM
and mean IBD1 probability exceeds 0.50 on chromosome 4 at 45.13–166.22 cM.
Require both on each marker set and in at least 16 of 20 Study 3 priority
draws per set for a replicated contrast. Also vary the background by
±5%, allow independent 1% and 2% allele flips per person, and compare
all Study 1 Rumin diploid segments of at least 8 cM, with each segment
weighted equally. These imputed segments have one label per merged
stretch. Their endpoints and labels carry uncertainty.

## Calibration and interpretation

Use seed 3500244. Generate 256 independent transmissions per relationship
with the Rumin marker positions and expected mismatches, repeating on
half and quarter density and on the densest eligible control by raw
overlap. For each child independently switch the transmitted homolog
from each parent with probability (1 − exp(−2d))/2. Draw one copy per
person. Identical sampled copies agree, others differ with probability b.
Track true inherited copy counts at grid points. At Rumin density also
introduce 1% independent allele errors, and separately collapse the two
homologs of one parent for 20 cM in each 100 cM. Retain the original
transmission counts as the target in this homozygosity stress test.
Use the same simulated observations wherever marker sets overlap.
Report both stresses under the original fitted model. They cannot
reproduce all sequencing artifacts, ancestry or linkage disequilibrium.

For a promising relationship diagnostic require at least 80% correct
signs in each class in both full-density Rumin simulations and the
count-matched controls on all markers, plus a higher AUC than the
two-state comparator in both. Require 80% precision and 50% recall
for high-probability IBD2 bins among simulated siblings and at most
5% of bins so labelled in simulated parent–child pairs fitted as siblings
at Rumin density. Report transversion performance separately. Count
uncertainty across independent simulated genomes, never across bins
as independent trials. The local calibration and Rumin replication
are separate tests. These pilot criteria can justify further testing
only. None qualifies a production rule.
