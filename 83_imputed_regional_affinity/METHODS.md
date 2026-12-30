# How we checked imputed regional affinity

Two groups can have similar allele frequencies at each of two sites and differ
in how often the alleles occur together on one chromosome copy. Study 82
could read both copies directly in simulation. Here we only have observations
from ancient remains and the combinations that GLIMPSE2 reconstructs with the
aid of present-day donors.

## What can be checked independently

The [sampling and analysis design](DESIGN.md) fixes the dates, regions, donor
swap and decision rules. The [scoring specification](SCORING.md) gives the
details fixed after examining coverage. Two supplementary analyses check
[archived imputation products](ARCHIVE_DESIGN.md) and
[ways to reduce dependence on the reference](ADJUSTMENT.md). The latter
followed the first chromosome's withheld-allele results.

Each area contributes 16 people per period, one per family component across
the entire study. We use the [Study 78](../78_ancestry_through_turnover/README.md)
identity and family audit with all its measured relationship links. Earlier
sites cannot supply later observations. We assign periods by date midpoint.
Individual date ranges can extend beyond the boundaries. Among eligible
people we sample one from each site before taking a second person from any
site. Better chromosome 1 coverage takes priority within a round. The
[selection table](outputs/selection.tsv) identifies each candidate in the
pinned roster, its component and disposition. Assay 0 denotes 1240K and
assay 1 denotes shotgun sequencing.

For site $s$, subtract the unweighted mean frequency across early areas
from each early frequency, and do the same separately for the later areas.
The affinity of early area $i$ and later area $j$ is

$$
 A_{ij}=\frac{1}{S}\sum_s
  (p_{is}-\bar p_{\mathrm{early},s})
  (p_{js}-\bar p_{\mathrm{late},s}).
$$

The criterion uses only observed transversions on chromosomes 1–18. Each site
must have four observations in every group. Adding the same constant to
every area's frequency at a site cancels under this centering. Moving every
area the same fraction of the way toward the donor mean can still matter.
It reduces frequency differences at that site and changes its weight relative
to other sites.

For each early group we ask which of two later groups has higher affinity.
Seven early groups times 21 unordered pairs gives 147 choices. Agreement
counts a tie as half. A separate nine-area analysis including Georgia and
Turkey recalculates means, eligibility and rankings. It is a sensitivity check
for larger ancestry differences. The [coverage table](outputs/coverage.tsv)
shows how the eligible sites differ. The nine-area analysis has no qualifying
non-target subset. Its expanded raw score therefore repeats the target score.

The criterion is independent of the predictor chromosomes. It shares people,
laboratory histories, archaeological sampling and broad ancestry with the
predictors. Repeated choices and validation folds share observations too.
Splitting the criterion by chromosome parity measures reproducibility. It
places no absolute ceiling on agreement. A rank order conveys neither a date
of gene flow nor a direction of travel.

## The imputation experiment

We used [GLIMPSE2](https://doi.org/10.1038/s41588-023-01438-3) version 2.1.0,
the project's accelerated single-sample build, on chromosomes 19–22 separately.
The reference comprises the intersection of polymorphic biallelic SNPs on
the public GRCh37 ancient imputation grid in two sets of 800 people. The
[donor table](outputs/donors.tsv) identifies the common 488 and both sets of
312 from the unrelated Phase 3 panel in Study 76. Donor sets use 1,600
haplotypes apiece. The two sets differ in composition and the identity of
individuals. This single, large change measures sensitivity to that particular
choice. It does not estimate variation across all possible modern panels.

We require exact alleles in either order at unique positions and exclude
strand-ambiguous pairs. The input is one available allele at each site,
including transitions in the main experiment. Missing and explicitly
heterozygous codes contribute flat likelihoods. A further run admits only
transversions. The same excluded structural and deep-ancestry intervals
from [Study 73](../73_regional_lineage_markers/README.md) apply to the ancient
observations. No region was selected for an apparent genetic match.

One fifth of sites are masked in expectation, independently per site, using
the same mask across people. All reported prediction errors concern hidden
transversions. Only sites at least 0.5 centimorgans from either end of the
imputation grid contribute to the test. The [jobs table](outputs/jobs.tsv)
gives the exact inputs and number of runs. Each person has five conditions
per chromosome. Two use the original observations, two use shuffled observations
and the fifth uses transversion input with European donors included. Seeds
match across conditions. Single-allele likelihoods cannot restore the depth
of a sequence pileup. High-confidence individual segments require separate
validation. The [concordance audit](outputs/concordance.tsv) compares
homozygotes with posterior probability at least 0.99 to the single-allele
observations, separately inside and outside the masked set. This is a check
on allele orientation at confident genotypes. It does not evaluate phase
between heterozygotes.

At a masked site we score the predicted probability that a random allele is
the pooled minor allele against the hidden draw, using mean squared error.
The [calibration table](outputs/hidden.tsv) gives sums, so divide by the number
of observations before comparing groups. A high probability conditional on a
rare observation measures enrichment. Error across both alleles also accounts
for predictions at the many sites where a person contributed the major
allele. These probabilities describe allele draws, not the probability of
carrying at least one copy. The frequency bands use the unrelated donors,
which can differ from the ancient groups. Variants absent from either reference
are outside this experiment.

The donor shift coefficient is the sum of products of the change in predicted
probability and the change in donor frequency divided by the sum of squared
donor frequency changes. Both changes run from inclusion to omission. Its sign
measures alignment. This alone cannot distinguish useful prior information
from harmful bias. The [regional table](outputs/regional.tsv) instead compares
the differences in frequency among areas after centering within periods.

## What the linkage term measures

Let $d_{is}$ be half the posterior expected count of the alternative allele
in person $i$. Define $h_{is}$ as the probability of heterozygosity times
the difference between the two phased binary allele calls. For two sites,
our within-area estimate is

$$
 D_{st}=\frac{1}{N}\sum_i
 \left(d_{is}d_{it}+\frac{h_{is}h_{it}}4\right)
 -\frac{1}{N(N-1)}\sum_{i\ne j}d_{is}d_{jt}.
$$

With known genotypes and phase, the first term averages products on the
same chromosome copy. The second term compares different people and avoids
subtracting the same observation from itself. For imputed genotypes we
approximate the joint distribution using marginal probabilities and the phase
of the hard call. Phase uncertainty can remain even at high genotype confidence.
Setting the signed term to zero removes this dependence on phase while retaining
covariance between unphased dosages.

We substitute these estimates for frequencies in the affinity equation,
centering within each period and averaging across pairs. The primary comparison
uses transversions with pooled minor frequency of at least 5%, at separations
of 0.06–0.44 centimorgans. The rare-pair subset requires one or both frequencies
in the range 0.5% to below 5%, with neither below 0.5%. The longer comparison
uses 1.77–2.15 centimorgans. Each model's frequency baseline uses the unique
endpoints of its own pairs. The [pair counts](outputs/pairs.tsv) include
overlapping pairs. The rare-pair subset can contain common endpoints. The
[separate frequency analysis](outputs/adjustment.tsv) uses exclusively rare
markers in its rare score.

Regress the criterion on frequency affinity alone or with linkage added.
Estimate coefficients from all other early areas. Standardize each predictor
on those training cells, fit a free intercept and add one to the diagonal
of the standardized cross-product matrix. The held-out row supplies the
predictions. A direct frequency score without fitting is also retained.
The comparison with shuffled inputs refits both scores. For the subtraction
test, first subtract within-area covariance from a single permutation
of the inputs, then center and multiply as above. Subtraction can add sampling
noise. No model chooses its weight from its held-out early area's ranking.

The [rankings](outputs/metrics.tsv) include each chromosome omission and the
omission of each area from both eras. Area omissions retain the original
site support and recenter the reduced matrices. The [donor comparisons](outputs/sensitivity.tsv)
count reversals directly, including cases where losses in one direction cancel
gains in the other. The [alternative criteria](outputs/criterion.tsv) separate
direct capture targets and nearby observations.

## Two different kinds of panel

We matched the GRCh37 coordinates to the 1240K flag in
[Rohland and colleagues' Supplemental Data 1](https://doi.org/10.1101/gr.276728.122).
This labels the intended targets of capture. Non-target status is a statement
about a coordinate. It cannot establish how the molecule entered a particular
library, especially for shotgun samples. The [nine EPAS1 positions](outputs/capture.tsv)
come from the [short paper's marker table](../paper2/epas1/analysis/outputs/markers.tsv).
Non-target observations on the compatibility grid can add information even
though they were absent from the imputation grid. This test concerns the
positions retained in that resource. It does not estimate genome-wide recovery
outside capture targets.

The imputation panel supplies possible haplotypes. To reduce its influence
we also kept each available ancient allele and filled only missing entries
with posterior means. At a masked site all entries still come from imputation.
The equal-marker comparison uses 500 overlapping partitions. It tests the
amount of information in extra observed positions at equal count. It does
not equate their chemistry, coverage, or allele-frequency distributions.

The separate [frequency-band check](outputs/frequency_bands.tsv) and
[mixed estimates](outputs/mixed.tsv) are exploratory follow-ups to the
four-chromosome scores. We compared the two donor panels and their shuffled
versions at the same available sites in each band. This check uses all
eligible markers, so the 4,163 available common markers include eight that
had no eligible common short partner. We then held the imputed common score
fixed and fitted the recorded rare score in a separate term. The two versions
use either all imputed common sites or only the sites with enough observations.
The [saved scores](outputs/weights.tsv) include the shuffled experiments
and the original fit with separate weights for each frequency band. These
analyses reuse the primary samples, folds and outcomes.

## Archived sequencing products

The [archive audit](outputs/archive.tsv) includes all 76 pairs of files.
Match by case-insensitive full master identifier only and select the highest
reported genome-wide coverage at genotype probability 0.99 per eligible
component. Unresolved names stay outside the comparison. The read check counts
both alleles at transversions on the original reference grid against homozygote
posteriors of at least 0.99. The same alignments can underlie both products.
An [additional comparison to the primary historical calls](outputs/archive_panel.tsv)
requires unambiguous transversions at unique positions and checks polarity
after exact allele alignment. These genotypes can also come from the same
source material.

For the [mixed comparison](outputs/archive_ranking.tsv), use original imputed
calls for 16 later people and experimental imputations for the earlier groups.
Average observed read fractions per person before forming later frequencies.
The three groups and exclusions are recorded in the [sample table](outputs/archive_sample.tsv).
The comparison of northern and central Europe with the central Mediterranean
contains seven choices. The other 14 involve the Levant. They have different
power to resolve closely related regional groups.

## Reproduction

Run `python3 -BS 83_imputed_regional_affinity/verify.py` from the repository
root for the portable checks. They verify inclusion and marker accounting,
recompute the primary fitted predictions with an independent two-predictor
solution and check rankings, donor changes, hidden-observation totals and the
embedded figure. The checks require no historical genotype files.

For the computational replay, see [reproduce.sh](reproduce.sh) and the
[input hashes](outputs/inputs.tsv). Supply the Study 76 and 78 preparations,
the verified Genetic Networks release and bundle, the catalog store, pinned
Atlas and Discovery trees, public reference files, the capture supplement and
the archived public checkpoints and read counts named in the archive audit.
The root of the source study work directories is supplied as `ROOT`. The
script verifies the collection before using its panel and writes to a new
scratch directory. `checks.py` checks the masked matrices and every output
array, and compares three phased BCFs per chromosome and condition to their
checkpoints. Array digests in `jobs.tsv` hash the dtype, shape and bytes in
the order given there. Timings depend on the machine. The two small timing
trials use random input and never enter the study.

The compact release keeps the combined tables, omitting the temporary
per-chromosome fragments. Rebuild the interactive view with
`python3 -BS 83_imputed_regional_affinity/figure.py` after placing them in
`outputs/`. The study makes no changes to the kinship graph or Atlas catalog.
