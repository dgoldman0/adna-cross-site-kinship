# Calibration of transversion selection in joint family fits

## Questions fixed before the new comparisons

The [earlier experiment](../extension/README.md) distinguished four
relationships on a fixed map. Transversions left more of the simulated
answers ambiguous. The scores, the half-sibling errors and the original
marker counts are already known. This paired sensitivity experiment asks
how much accuracy a random reduction to the same coverage would cost and
how much could be recovered by selecting transversions before spacing.
Keep the earlier endpoints, study results and software defaults intact.

## Families and controls

Use every one of the 1,024 simulated six-person families from the extension
at `5919275`. Each of the 64 histories has four draws on each of the same
four public Mödling maps. Rebuild the extension roster, retaining its public
input digests, exclusion groups, quality filters, specimen, assay and master
identity checks. Match the original ordered observations and all fifteen
chromosome-based identity checks per template to their saved records.
Abort on a discrepancy. No new empirical pairs or relationship claims
enter this calibration.

Keep the original seed 18262026 plus draw index, simulated alleles,
missingness and crossover events on the entire original map. Simulate new
positions using the same transmitted chromosome copies at their genetic
coordinates. Extend crossover processes independently outside the original
chromosome spans. Use a separate random stream seeded with [1803, draw, 0]
for new founder alleles, extra events, sampled copies and errors. The same
0.005 error rate applies to every observed allele, with no damage process
specific to transitions. Require exact agreement of the original calls
with an independent replay using the existing simulator. Check the
inheritance calculation on artificial maps with interleaved positions,
duplicate genetic coordinates and chromosome ends.

Keep the original order of relatives from the targeted screen on
chromosomes 1, 6, 11, 16 and 21. Use the other 17 chromosomes for every
fit. Require the all-marker and current transversion scores for each of
the four relationship alternatives to reproduce the archived scores to
within 0.000001 natural log units at each size. Repeat the extension's
synthetic likelihood controls before scoring. Preserve a deterministic
subset of the work for a repeat under a different worker count, covering
each history and each map at least once.

## Marker comparisons

Use the original outside reference and the exact Study 8 marker filters
including calls in at least two of the six people. Spacing means taking
the first eligible position in physical order on each chromosome and then
the first position at least 0.05 centimorgans beyond the preceding retained
one. The three selections share a fixed all-marker reference fit.

1. **Current.** Space all eligible positions, then retain transversions.
2. **Matched.** Draw without replacement from the spaced all-marker map,
   including both transitions and transversions. Within each chromosome
   and exact six-person pattern of missing calls, retain as many positions
   as in the current selection. Make eight independent selections per
   family, using seeds [1803, draw, 1] through [1803, draw, 8]. Use one
   uniform random priority per eligible position within a draw and order
   selected positions by the original map. Check the exact stratum counts.
   This matches availability at every family size. Local spacing beyond the
   minimum, allele frequencies and the particular alleles can still differ.
3. **Transversions first.** Apply the transversion filter before spacing
   the eligible positions on each chromosome. This can replace old positions
   as well as add new ones. Record both counts, the intersection, the number
   of sites informative in each view and the gaps in the genetic map.

Preserve every other fitting rule, including which three people form the
target, the directions hidden, the maximization within a relationship,
the tolerance of 0.00001 for ties and the two-unit likelihood margin.
Score each selection separately. Never add evidence across selections.
All six people supply the primary comparison. Also report the original
nested views of three, four and five people.

## Outcomes and interpretation

The primary outcome is the percentage with the correct relationship
uniquely ranked first, averaged with equal weight over full siblings,
half siblings, grandparent and grandchild, and the two parents of a child.
For the matched selections average the eight indicators per family before
aggregation. Do not choose the best replicate or use a vote. Also count
correct and wrong answers standing alone within the margin, exclusions of
the truth, unresolved comparisons, ties, top degree after combining the
two second-degree alternatives, and first-choice gains and losses.
Report results by true relationship and template. Separately follow the
631 initially ambiguous trios from the original transversion fit across
all selections. Selection on that fit may favor alternatives in this
secondary comparison.

Compare matched with all markers, current with matched, transversions
first with current, and transversions first with all markers. Report
paired percentage-point changes with 95% percentile intervals from
10,000 resamples using seed 18032027. Resample four families with
replacement within each history and map combination, retaining all
selections, sizes and random replicates together. Intervals are pointwise
and conditional on these histories and maps.

For a practical similarity check, require the entire interval for current
minus matched six-person balanced accuracy to lie within two percentage
points of zero. A wider interval that includes zero leaves similarity
unresolved. Treat the revised order as promising for further validation
if the six-person balanced gain is at least two points with a positive
lower interval limit and the fraction of all families excluding the true
relationship rises by at most two points. Show any rise in wrong single
answers separately, including half siblings. These are research criteria.
The experiment cannot estimate the cost of real DNA damage, calibrate
a segment scanner or justify a change to the discovery pipeline.
