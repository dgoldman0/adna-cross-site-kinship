# Study 10. What do dates and related groups add to a kinship search?

This is a retrospective diagnostic on saved public observations. The counts of
paths and bridge types, the two missed Guam controls and their first places by
all-marker length were known before registration. The question about the other
comparisons across each split remains open. No new genotypes, thresholds, family
labels or edges enter the source studies. Keep the original adaptive fit, interval
calls, date-directed expansion and placement, and Study 9 decisions unchanged.

## Calendar and search

Start with the [Study 9 release](../09_network_bridges/outputs/inputs.tsv)
of 507 historical people and 180 measured links, without supplementary links,
modern entries or proposals. Verify the release digest and reconstruct the pair
set from the saved links. Use the reviewed calendar bounds and two date holds
of [Study 9](../09_network_bridges/outputs/people.tsv) and the published Pacific
archive bounds used in [Study 8](../08_joint_pedigrees/DESIGN.md). Keep mean
dates for the directed comparison. For this experiment treat each integer
burial year and each age at death from 0 through 100 years as equally likely
and independent. Subtract age from burial year. This is a sensitivity model for
missing ages. The intervals do not supply calibrated year probabilities and
contextual dates can share errors. Never infer birth order from burial means.

Enumerate distinct missing endpoint pairs at one, two (primary), three and
unlimited intermediaries. Keep all shortest routes, counts with at least two
internally disjoint shortest paths, arm evidence and single-chromosome physical
and genetic intersection of at least 4 centimorgans (cM) on compatible maps.
Measure hidden-link recovery after removing all observations for one pair at a
time. Compare with traversal to equal or earlier means from either end. Count a
hit when the endpoints are suggested. Check the hidden interval separately after
ranking. Report per source and pooled. No recovery is a new genetic observation.

Use 12–60 years per generation. On a proposed chain, allow a broad close-family
window of plus or minus 180 years per untyped link, corresponding to at most
three 60-year steps in either direction. Preserve peer relationships and test
directed descent separately. Require a single birth year per person across the
whole hypothesis. Integrate compatible mass over the joint calendar and report
the assumed windows. Inspect the original ranking by depth, weakest arm evidence
and overlap alongside the ordering that breaks ties using joint compatibility.
Compare recovery among the first 25 pairs at two intermediaries with fractional
credit for ties crossing the boundary. Include unreachable pairs in the denominator.
Check disjointness as a description only. Hold missing or contradictory dates out
of numerical comparisons without removing the underlying lead. Controls include
the Erfurt mother and son I14850 and I14853 and the previously studied
I14852 and ROQ7 pair. Check calendar arithmetic, shared intermediaries, branches
and unsampled generations against small enumerations. Compatibility under a
hypothesis cannot identify a relationship or establish a common chromosome copy.

## Can evidence survive removal of the strongest comparison?

Use the complete [Mariana Islands measurements](../02_pacific/network/README.md).
Verify the 120 primary public people, distinct master and skeletal identifiers,
quality, sex, locality, lineage fields, the 7,140 usable 22-chromosome identity
checks, and the 110 archive relationships reconciled with Liu et al. Table S33.
Use only the 109 measured recorded pairs to construct groups. Never add a
hypothesis, an inferred exclusion group or an adaptive lead as a connecting edge.

Hide each recorded measured bridge in turn. Retain isolated people. Orient the
larger group as the fixed side, breaking equal sizes by lexicographic order.
Distinguish two groups, one person against a group and two individuals. The three
two-group controls split the same Guam group into 10 and 20, 3 and 27, or 2 and
28 people. Treat these as dependent. Report whether any comparison across
each split reached the pooled or later adaptive screen.

For each complete rectangle of comparisons, use total called length at the
original 8 cM minimum including zeros. Compare the strongest single pair to the
mean of the remaining cells after deleting that maximum (primary collective
statistic). Also remove both people in that pair to test dependence on one
person, when both sides have other members. Break length ties by sorted pair
identifiers. Repeat with transitions alone and transversions alone, removing
each scan's own strongest pair and recording its identity. The scans reuse
specimens. Separate transversion results measure sensitivity to marker choice.
Keep group scores separate from the temporal compatibility of the strongest
pair and of the proposed connection through the two remaining groups. Use a
deterministic breadth-first spanning tree on each side starting at that pair,
with the same untyped 180-year windows. Extra links, shared contextual dates
and alternative family histories limit this diagnostic.

Compare with other groups on the same island. Keep the fixed side unchanged.
Exclude both target sides and their conservative reference families. For each
remaining connected group with enough members, take one subset of the required
size. Match the replacement side in descending order of marker count to the
nearest available log marker count, breaking ties by identifier. Require marker
counts within a factor of 1.25 and mean dates within 200 years for every
replacement. Keep at most one substitute per conservative family. Require the
same number of observed cross comparisons. Report ranks including ties against
the target, with one count added to numerator and denominator. Fewer than 19
substitutes cannot resolve a top 5% rank. No substitutes leaves the rank unknown.
An unresolved comparison is a result. No pooling across islands or tuning
thresholds to achieve a rank. Background families may have unrecorded ties.
The earlier reference selection used family information. Matching cannot remove
all effects of structure, group size and coverage or supply independent validation.

Use the frozen compact tables and a single local Python process. Budget under
a minute of machine time per replay with no sequence downloads. Preserve source
identifiers and hashes. Keep model fitting for four or more genomes separate.
