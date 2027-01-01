# Kinship screen of the Akbari capture cohort

Which pairs within the capture cohort or across the historical panels
show a deficit of mismatches after adjustment for population structure?
Can we detect additional candidates around the previously selected
southeastern group without assuming that its date or region defines a
cemetery? This is a discovery screen of observed calls.

## Population and controls

Use the [verified intake](../README.md) at commit
`6073ec11183d88dd4a927e05041a5cac80e3f93c`. Preserve its source hashes
and exact registry and bundle bindings. Reapply registry identity filters
and the intake’s bidirectional 22-autosome guard by checking the original
rosters, genotype digests and [review list](../outputs/identity_review.tsv).
Omit all 55 flagged capture assays. Keep the established historical
representatives as comparison targets only. No held or retired registry
row may enter the analysis.

Evaluate all 9,371 remaining captures against one another and against
14,399 historical profiles. Use no date, geography, lineage or unrelated-set
filter to nominate pairs. Report the 27 assays labelled SE at 2,075 or
2,026 years before 1950 separately, distinguishing internal, other capture
and historical comparisons. This subset was chosen before this study.

Partition the historical panel with Discovery’s measured and recorded
family graph. Only historical singletons with at least 20,000 called
markers including 4,000 transversions can fit the ancestry model. Exclude
damage-flagged rows, counterparts of the 55 review cases and all endpoints
of positive controls from that basis. Hold out every registry parent–child
and full-sibling pair marked existing or accepted in the release’s
relationships table. Count coverage, misses and detections separately by
type. These controls are enriched for measurable relatives. They cannot
estimate the discovery false positive rate or establish sensitivity to
distant relatives. Compare the result with the authors’ unrelated-set flag
only after selection.

## Screening rule

Use the observed capture columns on the common GRCh37 map after the
standard chromosome 6 and 8 exclusions. Check exact GPU overlap and
mismatch counts against a fixed set of CPU pairs on each chromosome
for both marker sets. Run Discovery’s rank-25 three-fold chromosome
out-of-fold SVD with reference projection, seed 42 and robust calibration
on the reference basis. Save adjusted ratios, overlap counts and calibrated
scores for every pair. Inspect the background median and spread in each
fit. Flag an absolute median above 0.05 for interpretation.

Require at least 20,000 joint calls including 4,000 transversions. A
primary lead requires an observed to expected mismatch ratio at most
0.975, an all-marker score of at least 4.5 and a transversion score of at
least 2.5. Report a conservative subset with ratios at most 0.85 in
both fits. Check transversions separately at 4,000 joint calls, a ratio
at most 0.85 and a score of at least 4.5. Keep additional candidates
separate. These correlated tests use the same people. Neither threshold
assigns a relationship degree. Flag ratios at or below 0.65 in either
fit among primary leads for renewed identity review.

Retain the complete comparison arrays outside Git and publish compact
pair records, coverage counts, and connected components of the conservative
subset after removing identity concerns. Count each pair once. Audit
components with respect to date differences, region, shared mitochondrial
labels and existing historical families. A chain of nominated pairs does
not establish relatedness between every member.

## Focused follow-up and limits

For a check on the ranked results, order primary leads by the larger
of their two ratios, smallest first, then by decreasing transversion
score and identifiers. Set aside renewed identity concerns. Take the
first 10 within the capture cohort and first 10 against historical
profiles, plus up to five in each of the three southeastern comparison
pools. Include up to two assessable positive controls per relationship
type in identifier order. Deduplicate before testing.

Use the saved adjusted ratios and 30 nearby historical peers outside
known families and damage flags. Set the minimum peer ratio to 0.94
and use 15 peers for interval nulls. Check both directions on all markers
and on transversions, all six substitution classes, peer provenance,
and genetic kinship with each chromosome left out. Separate a genome-wide
lead from segment support. A segment under consideration for later review
needs at least 12 cM in four directions and marker sets, no equally strong
interval in either set of 135 null comparisons, at least five concordant
substitution classes, and transversion support on all chromosome omissions.
Local ancestry and bottleneck sensitivity, independent transversion
replication for damage, compatible dates, repeat specimens and published
family tables must be resolved before any promotion.

Report selection and verification separately. Broad regions and mean dates
leave archaeological context unresolved. Do not assign sites, parental
direction, cultural identity, novelty or registry links from this screen.
