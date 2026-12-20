# Three through six observed relatives

## Question and scope

The [four-person study](../README.md) found mixed performance overall.
A subsequent review of its simulation ledger suggested that the fourth
person helped most when the original three left competing relationships
close in score and the new relative was a sibling of the intervening
parent. Those observations motivated this test. The earlier criteria and
results stand. Freeze the following rules before scoring new observations.

Measure the relationship of A and C given two undirected parent–child links
A–B–C. Compare three, four, five and six observed people from the same family.
The third through fifth links extend one end at a time. Each added person
must connect to a current endpoint through an undirected parent–child link.
A second question is whether a separate genetic screen for an informative
relative can outperform choosing the next relative by marker coverage alone.

## Cohort and selection

Use the 53 primary ordered trios from Study 18, including its background
comparisons. Rebuild that study's source selection from the same public
archives, Wang et al. Table S4 and roster. Keep only its confirmed
parent–child edges (explicit in the archive, KIN pc with margin above three
and BREADR first degree), marker floor of 50,000 and prior quality filters.
Enumerate every simple six-person path extending each trio. Prefer extensions
on both ends to allow a choice. Within that stratum maximize the minimum
reported marker count of the six, then their sum, then choose the
lexicographically smallest ordered path in the original A to C direction.
Retain one-sided paths separately when no two-sided extension exists.
Orient the chosen path for computation with fewer additions on the left.
A and C can exchange labels. Preserve the original IDs and target.
No target degree, direction, sex, lineage, earlier ranking or new DNA score
may influence selection.

Audit all fifteen pairs. Check distinct master, specimen and assay IDs
against the locked study inputs, sex, site, mitochondrial and Y labels.
Use the same reference-group exclusions and chromosome identity screen as
the pilot. Hold the entire path if a pair lacks a chromosome, if all 22
reference-normalized mismatch ratios are at most 0.65 or if identities
collide. Preserve all holds without replacement. These are conditional
checks against previously classified relatives, not independent family
discoveries. Report distinct people, target pairs and components.

## Information and comparison rules

Use Study 18's single-allele model and filters with spacing of at least
0.05 cM and at least two calls among the six people. Freeze one map
and one outside reference for all views of a family. Mask unobserved
people completely in each view. Reserve chromosomes 1, 6, 11, 16 and 21
for selecting relatives. Evaluate every stage on the other 17 autosomes,
first on all retained markers, then on the transversion subset. Use the
same selection in both. A selected relative brings its original measurements
on the evaluation chromosomes only. Do not enter the selection score
as evidence or pass any sibling label to the pedigree fit.

For each addition choose between available path ends. The coverage rule
maximizes the number of joint calls in the screening partition between
the proposed person and the person two steps inward. Break ties on the
left. The targeted rule first asks whether that pair's full-sibling fit
beats each of the grandparent, half-sibling and unrelated fits by more
than two natural log units. Use the pilot pair model on the screening
chromosomes. If either end qualifies, prefer the strongest such margin,
then coverage and the left end. Otherwise use coverage. Keep adding
until all six are present. Test these two frozen orders on the same people.
Use every admissible intermediate contiguous subpath as a sensitivity
check. The orders must converge at six. Assess selection separately in
families with a choice, including how often the orders differ. One-sided
families test size alone.

Enumerate every directed orientation for the observed path at each stage.
For a fork, compare half siblings and full siblings. Full siblings share
the other observed parent when one is present, otherwise include an
unsampled parent. Omit histories requiring two distinct observed people to
be a single parent, inconsistent fork assignments or cycles. Beyond these
relationships assume unrelated founders and no additional recent paths.
Hold every other direction and relationship hidden, including edges
outside the current path. Maximize the exact joint likelihood within
each target route as in the original pilot. Never add overlapping scores.
Compare the full enumeration to the pilot for three and four people,
explicitly including the original MGS080–MGS060–MGS055–MGS230 control.
Compare small synthetic five- and six-person cases to direct state
summation, test missing observations, cache replay, chromosome resets
and path reversal. Require agreement within 0.000001 for scores and
exact agreement of saved results on replay.

## Evaluation

Generate 1,024 new families with the pilot's independent physical crossover
generator generalized to six people. Use all admissible six-person histories
equally, sixteen draws each for the 64 histories. Use seed 18262026 plus
the zero-based draw index. Cycle within each history through four actual
two-sided maps, sorted by minimum reported marker count then path IDs.
Select the first, one-third, two-thirds and last order statistics using
zero-based indices rounded down on the range from zero to n minus one.
Use distinct paths. Preserve their actual missing calls. Separate these
known answers from the Mödling assessments. Keep full sibling, half sibling,
grandparent and parents of a common child as distinct simulated routes.
For real targets only, group the two second-degree explanations and
separate the background group. The primary real labels assess degree.

Define initial ambiguity before any added DNA on the evaluation partition.
At least two target routes must lie within two natural log units of the
best trio fit. Classify it separately for all markers and transversions.
Keep this subset fixed at every size. Use a tie tolerance of 0.00001.
Report correct unique calls, losses as well as corrections at each
addition, unresolved ties, reference exclusions and sizes of retained
sets. A resolved case requires the true route to stand alone within
the two-unit set. Report wrong singleton decisions separately. Agreement
with the recorded degree cannot validate a particular route within it.
Show marker agreement, chromosome omissions on real fits, results per
simulated map and class, and the full cohort alongside the ambiguous subset.

The primary size comparison uses the targeted order on initially ambiguous
simulations. Flag a promising gain only if the fraction with the correct
route alone rises by at least five percentage points between three and
six, improves on transversions too and the increase in true-route exclusions
is at most two percentage points on each marker set. For the distinct
selection question, compare correct singleton rates at four and five with
coverage order. Require a gain of at least two percentage points at either
size on both marker sets at that size, with at most two points of extra
exclusions. Report both stages even if a criterion passes. Report paired
uncertainty from 10,000 resamples within generating history and map
(seed 18262027). No inference about population prevalence follows from the
simulator. No change in discovery rankings, toolkit behavior or real dates
follows from this test.
