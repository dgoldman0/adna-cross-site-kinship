# Study 31. Which chromosome regions could distinguish ancestral dates?

## Decision and scope

Search by genomic position. The [family explorer](../30_family_haplotypes/README.md)
remains a separate research application for comparing inheritance models.
No family, cemetery, known target, starting person or named chromosome
enters the new search. An item to rank is a chromosome interval together
with people who might carry the same ancestral copy. The primary endpoint
is the ability to distinguish two simulated times to their most recent
common ancestor. Relative retrieval, copy reconstruction and documented
time span answer separate questions.

Use the public nine-panel historical release
90042b3ae9d3e817741ef9403e4c7defb685eb3bba69ca3a077390c905d51943
and Genetic Network Discovery 9d142de. Read its Panel, pedigree Layer
and calendar without changing them. Index the 2,817 historical intervals
by chromosome and base position. Preserve the source labels and genetic
coordinates. Reproject from GRCh37 physical endpoints onto one archive
map before combining intervals. Also scan all eligible historical assays
directly, including people with no existing edge. Keep the evidence from
the two searches identifiable. Test a read-only adapter outside the
toolkit. A search must survive changes of record order and must not
silently use a changed release. Do not write any proposals to the registry.

## Eligibility and identity

Use the Study 30 roster and checked public AADR v66.p1 archive only.
Count repeated memberships once. Keep its six missing assays, eight
held identifiers and one damage restriction outside the two-marker
analysis. Check master and assay uniqueness, skeletal codes at a site,
archive assessments, sex and lineage metadata. Require one observed
allele per called position. Use the same unique autosomal map and
masks as Study 30. Apply the 22-autosome identity rule to **all** pairs.
Hold any with a missing autosome or a maximum mismatch ratio at most
0.65 against chromosome medians. Retain prior holds even where a new
test would clear them.

Count close relatives conservatively. Connect people with recorded
kinship, parent–child labels or prior ordinary adaptive flags from
Study 29, and also pairs at or below 0.85 of the pooled median genome-wide
mismatch rate with at least 50,000 joint calls. Exclude held pairs from
these connections. Keep at most one person per connected family for
the dating comparison. Report family-only overlaps separately. Distinct
groups can still share more recent ancestry. Use reviewed possible birth
ranges, then explicit burial dates with ages 0–100. Unknown dates cannot
enter the clock. A calendar gap is descriptive, never proof of migration.

## Discovery and independent marker checks

Use 8-centimorgan (cM) windows every 4 cM from zero, keeping full windows
only. Use the archive map to index positions. A registry segment nominates
a pair in each window it covers for at least 6 cM. Separately scan every
pair for unusually low mismatch on transitions. Require at least 120
transitions in the window, 10,000 off that chromosome and a deficit of
at least 3.75 binomial standard deviations relative to that pair off the
chromosome. Reserve transversion alleles for checking. Retain the source
and counts at every filtering step. Keep every earlier flag and network
decision.

For marker checks take up to 40 nearest outside people per endpoint
using off-chromosome mismatch, at least 30,000 observations, and at
most one per outside family in each list. Combine the lists, exclude
all candidate families, and estimate allele frequencies with a half
count of each allele. Require at least 20 references per union,
14 observations and two copies of each allele per site. For each
concordant observation use the ratio 0.75 + 0.25/p, where p is the
frequency of the observed allele. For disagreement use 0.75.
These ratios compare sharing one copy to independent background draws
when each person contributes a random allele. Use sums of natural logs
as descriptive scores. Require 120 usable transitions and 35 transversions,
transition score at least 4, positive transversion score and positive
combined scores in both halves. Neither the scores nor the screen
deficits are calibrated significance tests.

Within each window require pairwise support between **all** proposed
carriers. Keep pairs and extend up to four people. Compare every triple
on the same jointly observed markers against independence, any single
matching pair, two matches using different copies of the middle person
and a triangle with three distinct pairwise copies. Require at least
60 transitions and 15 transversions. Require the common-copy model to
beat all these alternatives on transitions and beat independence on
transversions. Report separately how often it also wins against all
alternatives on transversions. For four people require all four triple
checks. Comparisons share observations. A clique is a hypothesis about
one copy and cannot resolve phase. Count how many stored pair intervals
and pairs are recovered by the direct screen with their labels hidden.
Use documented first-degree pairs as coverage controls. Neither a
missing registry label nor a pair at another site is a known negative.

## Ranking before simulation

Eligible units have at least two distinct family groups with known dates.
For each carrier set retain its longest contiguous run of qualifying
windows and take a central qualifying window, breaking ties by chromosome
and position. Keep the run length as a simple comparator. Take no
more than one unit per overlapping region with a shared person within
a shortlist. Also compare a one-per-chromosome sensitivity. Record
calendar separation, group size, marker density, rarity of observed
matches, map gaps and held-out support. These can have different uses.
For persistence prioritize nonoverlap of possible birth ranges across
sites and require coherent marker support. Do not use a Y or maternal
match to define an autosomal carrier.

For dating, use only the **design** of the flanks to predict resolution.
Use joint markers up to 24 cM on either side, including partial observations
where at least two people are called. Thin to 0.02 cM after eligibility.
For each pair at distance d Morgans from the core calculate the difference
in the probability both paths remain unbroken at 6 versus 24 generations
before the oldest birth. Use midpoint birth years, 28 years per generation
and exponential survival on each path. Sum squared differences at
observed pair positions, giving each side equal opportunity. Rank by
the harmonic mean across sides, scaling the pair sum by 2/k for k
carriers to temper repeated paths. A zero side gives zero priority.
This is a prediction of information under a model. It uses no
simulated outcomes or observed flanking alleles.

Review 12 units per rule or all if fewer. Against this ranking compare
longest contiguous run, strongest weakest pair (combined score),
most independent groups then strongest weakest pair, and a fixed
pseudorandom order (SHA-256 of the unit key). Break residual ties by
unit key. Retain the public shortlist and complete ranking before
examining date recovery. For context report a ranking restricted to
registry-supported candidates and the number added by the direct scan.

## Held-out recovery and decision

The primary task asks whether the common ancestor lived 6 or 24
generations (168 or 672 years) before the oldest sampled birth.
A harder comparison uses 6 versus 12. No historical date will be
assigned. Simulate a real, unbroken 8 cM core, conditional on finding
that core. Draw tip years within their possible ranges using the
toolkit calendar weights. On either side draw the distance to the
first crossover independently down each lineage, exponential in
Morgans with rate equal to its path in generations. Draw one allele
per site for the founder. Where sharing persists each person observes
it with probability one half, otherwise an independent background
allele. Keep the actual observed marker masks and reference frequencies.
Use 500 independent trials per class per shortlisted unit and setting
with deterministic seeds. Do not use core length or allele agreement
a second time to estimate age.

For each pair and flank integrate over the unknown last intact marker
using exponential survival, including no observed crossover. Use the
sum of the log likelihood contrasts between the two dates at midpoint
tip years. Call the better supported class, assigning ties evenly.
Report balanced accuracy and each class recall. In a stress test
drop half the flank observations by thinning alternate sites, allow a
1% allele error, vary generation length between 24 and 32 years and
allow two tips of groups of three or more to share half the path from
the root. Count error-free endpoint recovery separately as a diagnostic.
Test simulations of genuinely shared cores and background on the same
marker masks to check detection. These conditional experiments cannot
estimate a historical false-positive rate. The screen and longer-run
comparators can themselves select particular flanks. Test the separate
full-pipeline effect of mask quality with inserted known cores and
retain the distinction between power given sharing and evidence that
a shared haplotype exists.

A useful dating candidate must reach 80% balanced accuracy with at
least 70% recall in both classes on the primary comparison, in both
ordinary and stress conditions. For a default toolkit ranking require
at least two more useful units per 12 reviews and five percentage points
of mean stress accuracy above each deterministic baseline, with positive
mean gains under chromosome restriction. Require independent empirical
validation before reporting historical dates. If the evidence supports
only an inventory or exploratory diagnostic, say so. All conclusions
are conditional on the sample composition, clocks and reference model.

## Regional sensitivity after the first count pass

The pooled 0.85 rule grouped all 120 Pacific people into one connected
component. The 0.65 chromosome rule also held several recorded Pacific
parents and children. These ratios are sensitive to the background
population. Treat those calls as exclusions rather than new identities.
Before examining any local scores, retain the pooled analysis and add
a parallel regional analysis using the same nominations and holds.
For each panel, calculate its median mismatch rate among nonheld pairs
with at least 50,000 calls. Use the geometric mean of the two people's
panel medians for the 0.85 comparison, averaging memberships for people
in multiple panels. Keep all recorded family and prior adaptive links.
Use the same off-chromosome peer selection in each analysis. Neither
can release a held pair. Report both; require any recommendation of
routine integration to survive this choice.

For clarity the date comparison uses each independently searchable
group of two to four distinct family blocks. A group of three or four
also requires a common-copy check. Record the distinction between those
groups and pairs throughout, including how many shortlists actually
offer three or more potential branches. Count prior-only nominations
separately. Check false coincidences with a matched disruption experiment
before interpreting any regions as evidence of ancient persistence.

## Frozen comparison protocol

The ranking has 107 regional and 108 pooled unique review items across
the seven rules and two budgets. Reuse each simulation wherever an item
recurs within one policy. Derive independent random streams from SHA-256
of the item key and test name. Use the same streams across policies for
the same key. The four baseline rules for the decision are length,
strength, group count and the fixed random order. The stored-only and
calendar separation lists answer separate questions. Require positive
mean stress gains against the four baselines in the chromosome check.

Measure recovery of the inserted core at the exact nominated window.
Simulate 500 shared and 500 independent cores with the actual call masks.
Draw background alleles using the reference union for the entire group,
keeping each pair and triple's original scoring frequencies and each
pair's measured off-chromosome mismatch. Apply all pair, half-window,
marker-class and triple checks again, with and without the initial blind
mismatch screen. Pair the inserted-core results in order with the 500
age trials per class to measure joint detection and correct classification
under the ordinary model. This checks the steps from local nomination to
age discrimination at one fixed position. It does not simulate competition
for twelve places across the whole genome or the history of registry entries.

For a matched disruption keep the observed transitions. In turn replace
one person's observed transversion alleles with those of each of their
eligible outside peers, keeping the intersection of calls and reapplying
the same checks. Count informative substitutions separately. This asks
whether a peer can substitute for a particular carrier after selection.
Shared population history, relatedness among peers and inclusion in the
frequency estimate limit its interpretation. Also report how often the
observed group beats all split-copy alternatives on transversions.

For the endpoint diagnostic give the same classifier both exact
uncensored pair endpoints, using exponential densities. This favorable
comparison can still reuse correlated paths. For the stress simulation
draw a continuous uniform generation time per trial and share half of
the root-to-oldest path between the first two people in sorted order in
groups of at least three. Alternate the class on exact ties. Keep the
two-class reporting thresholds fixed through both comparisons.

## Exploratory calibration after the primary test

The initial classifier missed more young ancestors than old ones. Test
whether its decision threshold hides usable separation between the ages.
Keep the original results and decision. For each item and condition,
use the median log contrast in the balanced primary simulation as a
threshold. Apply it to four fresh blocks of 500 trials per age using
the same masks, with seed keys extended by /validation/1 through
/validation/4. Compare zero and median thresholds on the same new trials
and report how often the score for a young ancestor exceeds the score
for an old one, splitting ties equally. Use the original 80% and 70%
criteria descriptively. This favorable calibration knows the simulation
conditions for each group. Its performance on historical data remains
unknown. Neither the review lists nor the primary decision can change.

For interpretation report the first and last observed marker positions
on each reviewed core and the largest internal physical gap among sites
passing the union reference check with at least two people called.
Summarize the drift in detection through each pair's initial mismatch
gate on the original insertions. Compare requiring at least one passing
pair, a connected set of passing pairs and every passing pair, keeping
the later support checks in every comparison. These three counts diagnose
the local screen. They cannot justify relaxing a genome-wide threshold.
