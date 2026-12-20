# Study 18. Does a fourth person improve a family inference?

This is a prospective scoring plan for an offline feasibility study. The source
relationships, family sizes and Study 8 results are already known. The two
synthetic counterexamples below also preceded registration. No pedigree scores
from this four-person model informed selection.

The [cluster proposal](https://github.com/dgoldman0/genetic-network-discovery/blob/bc4d53624c47457d6476e6b45a79340c922ca3f0/CLUSTER_INFERENCE.md)
suggests inferring relationships and dates jointly. We test the smallest
extension of [Study 8](../08_joint_pedigrees/README.md) that can reuse a pair
in two different trios. The general network, its measurement rules and
the earlier studies remain fixed.

## Question and observations

Suppose A–B, B–C and C–D are parent–child pairs of unknown direction.
Can D improve the inference about **A and C**? Compare the same target and
same ordered markers with the calls of A and C alone, then A, B and C,
then all four. Withhold parental directions, sex, dates, lineage labels,
all other relationships and all earlier segment scores from genetic fitting.
Treat the three given links as conditions. We do not test how to find them.

Use the [375-person Mödling roster](../08_joint_pedigrees/moedling/outputs/people.tsv)
and frozen public Vienna matrix from the Allen Ancient DNA Resource v66.p1
([AADR](https://doi.org/10.7910/DVN/FFIDCW)). Check against
[Wang et al., Table S4, sheet 2](https://doi.org/10.1038/s41586-024-08418-5).
Retain distinct people with at least 50,000 archive markers and passing
Study 8 quality filters. Require an explicit parent–child designation
in AADR, KIN pc with margin above 3 and BREADR first degree for each arm.
Preserve direction conflicts without resolving them from the fitted data.
Enumerate every ordered simple path of three such arms.

Keep three A–C comparisons for assessment.

* For full siblings require an AADR sibling label, KIN sib with margin above
  3 and BREADR first degree.
* For second degree require AADR 2.0d, KIN sec with margin above 3 and BREADR
  second degree. This label leaves grandparent and half-sibling possibilities
  open.
* For a background comparison require no archive kin label, KIN un and
  BREADR unrelated. This gives a proxy for parents with no close connection.
  It cannot prove they had no common ancestors.

Use one path per unordered A–C pair, maximizing the minimum archive marker
count across all four and breaking ties lexicographically by ordered IDs.
Retain an audit of alternatives. Include the previously documented
MGS080–MGS060–MGS055 line extended by MGS230 as a separately reported
control if another path wins selection. Report one highest-coverage path
per parent–child component separately. Relatives, components and source
methods can share data. These comparisons test conditional agreement with
previous classifications made from related evidence.

Verify source digests, specimen and master IDs, assays, site, sex, mitochondrial
and Y labels. The laboratory IDs do not supply independent skeletal codes.
For all six pairs use chromosome mismatch rates relative to the same-marker
median among reference pairs, as in Study 8. Hold a quartet with an identity
collision, absent chromosome or all 22 ratios at most 0.65. Preserve held
rows and their reasons. Do not substitute another path after scoring.

## Joint observation model

Use Study 8 single-allele calls and filters, one representative from each
outside reference group, at least 14 reference observations and two per
allele, at least two people observed and spacing of at least 0.05 cM.
Select the map once per quartet. Repeat on its transversions. Integrate
missing calls and reference-frequency uncertainty. Use the existing 0.005
observation error, chromosome resets and distance-dependent switches.
Represent each individual once per site and each transmitted copy once in
the pedigree. Marginalize unobserved copies. The observations share a
founder frequency within each locus. The model assumes independent founder
alleles conditional on that frequency and independent loci given inheritance.

Enumerate all eight orientations of the three arms. Whenever two children
share a parent, compare full and half siblings. A full sibling shares the
observed second parent when present, otherwise the model includes a common
unsampled parent. These twelve models include a two-parent, two-child
family. Founders have no additional recent ties. A crossover can change the
inherited copy. Local overlap cannot label a chromosome globally.

Score each view against its own unrelated baseline using one joint likelihood
per chromosome. Do not sum overlapping pair, trio or segment evidence.
Group by the A–C relationship. Take the maximum over nuisance histories
in each group. For real comparisons combine both second-degree routes.
Retain ties within 0.00001 natural log units. Report unique wins, exclusions,
and sizes of the sets within two natural log units of the best score.
This fixed descriptive margin has no assigned probability. Omit each autosome
in turn. Report changes in the preferred class and whether marker sets agree.
Test a shortcut retaining only the best two **route** classes from the trio
before fitting the quartet, including ties at the boundary. Measure lost
quartet winners against exhaustive fits.

### Numerical controls before interpretation

* Compare a short chromosome and reset against direct summation over
  inheritance histories. Recover the Study 8 paired and three-person scores
  where the models overlap. A missing fourth observation and duplicating a
  path description must leave the appropriate scores unchanged.
* Compare original ordered data with a release-, assay-, map-, reference-
  and filter-bound cache at every real fit. Reject duplicate sites, stale
  keys and changed payloads. Require identical saved scores on replay.
  Summary counts may shortlist work but cannot supply final likelihoods.
* Retain two negative examples. The even and odd four-bit patterns have
  identical pair and trio counts. Grouping twenty 010 and forty 001 calls
  or interleaving them at 0.05 cM spacing reverses the Study 8 preference
  between descent and separate parents under 20 reference calls per allele.
* Check hidden-parent feasibility and compare the small calendar calculation
  with enumeration. Require agreement to 0.000001 in the numerical controls.
  Investigate failures before interpreting results.

## Simulations and calendar

Use the eligible primary quartet with the highest minimum marker count,
breaking ties by ordered IDs. With its actual marker map, frequencies and
missingness simulate 64 families under each of the twelve histories using
independent founder draws and physical chromosome crossovers (seed base
18052026). Compare four A–C routes, separating half siblings and grandparents,
on all sites, transversions and every tenth site (starting with the first).
Report per-route results as well as balanced accuracy, giving each route equal
weight and counting ties as unresolved. Use the same draws for all views.
Stress the assumption about D by independently replacing D with an unrelated
founder in a supplementary all-marker check. Report how often the conditional
model then excludes the true A–C route. The generator shares assumptions with
the scorer. This measures model behavior under specified conditions.

Separately, simulate the birth years of these families. Fix A at zero and
draw independent uniform integer lags of 12–60 years along the three directed
links, conditioning on any additional observed parent–child link. Require a
feasible shared birth year for any missing parent. Hide B. Give A, C and D
exact birth years. Enumerate B's possible years with the same lag model,
normalizing each pedigree for the conditioning step and using equal prior
mass per history. Compare the calendar alone with the calendar plus the
three- and four-person genetic fits. Report median absolute error in years,
central 90% interval coverage and widths. Repeat with true lags 18–40 years
and unchanged inference. This idealized check isolates generational direction
from archaeological uncertainty. The common Mödling context of 650–800 CE
cannot validate individual birth years. No burial dates derived from family
relationships enter as independent data.

## Decisions

A numerical pass requires every control and exact cache replay. A promising
genetic gain requires at least five percentage points more simulated balanced
route accuracy than the trio on all markers, no loss on transversions and
at most two percentage points more exclusions of the true route on either.
Report real gains and losses separately. Require improved unique agreement
over the trio on both marker sets with no increase in wrong unique choices
to claim improvement in this cemetery. Score the background group separately
from the positive pairs. Count reused groups explicitly. A useful dating
signal requires smaller median error and narrower median intervals than the
calendar alone, with at least 85% coverage in both simulations. These are
pilot criteria, insufficient to assign real ages or change production rules.

Further work would require validation across independent families, weaker
links, population structure and multiple ancestry paths, uncertain or shared
dates, and comparisons at equal search budgets. The pilot cannot establish
general discovery performance, resolve single-tract dating or authorize a
new network link.
