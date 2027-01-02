# How far can modern matches lead us back through the Akbari captures?

For a stretch chosen from modern DNA, does a strong historical match help
identify an earlier person who fell below the direct threshold? Test the
two historical people at sites unavailable to the modern search. Shared
population history, linked markers, repeated relatives and differences in
coverage can all produce agreement. This survey nominates intervals for
review. It cannot establish a pedigree, affiliation or direction of travel.

## Cohorts fixed before scoring

Use the [observed GRCh37 panel](../README.md) and its full age range.
Account for every one of the 9,426 assays. Set aside all 55 [identity
flags](../outputs/identity_review.tsv) before the primary search, leaving
9,371. Use only these additions for both historical steps. Give one
entry per source person and verify the roster, map, alleles, counts and
input hashes. Do not impute missing markers. Retain the assay, damage
guard, source unrelated subset, region and reported mean date.

1. Replay the [41,315 fixed starts](https://github.com/dgoldman0/jewish-genetics/tree/b93c56acee0441bc04b86715c764a56eead0c2e6/modern_placement/08_single_seed)
   from 1,449 Behar and 467 Bray participants. A start identifies a pair
   and a chromosome interval. Either person can initiate the search.
   Score each start once, counting both participants for reach.
2. Restore the 325 Behar pilot rows. Add every qualifying comparison
   involving these rows with the original Behar and Bray marker grids,
   allele frequencies and window boundaries. Keep the pilot label.
3. Test the 272 public Gladstein–Hammer rows within their own array and
   against both complete panels on intersecting markers. Verify the public
   fields separately, orientation against reference frequencies and
   duplicates within and across arrays. Exclude later repeated profiles at
   less than 2% discordance over at least 2,000 calls, preferring the
   original participants, then the pilot. Flag sparse comparisons.

Use no population labels to select intervals. Preserve the original close
pair filter (kinship at least 0.0884), two-half modern likelihood tests,
conflict limit and removal of overlapping 12 cM windows within a pair.
Keep counts for cohorts, pair grids and original public labels separately.
Check stable orientation on the original participants and audit each
additional grid against a scalar calculation. Repeated partners and
overlapping windows are dependent.

## Tests on the fixed interval

Use the [Discovery backward protocol](https://github.com/dgoldman0/genetic-network-discovery/blob/c8ce6a219d297095e39413d5c6535008dccb0912/tools/experimental/BACKWARD_SNOWBALL.md)
with the previously defined half-window boundaries and tract likelihood.
Estimate historical frequencies from the eligible Akbari unrelated subset
and restrict them to 0.05–0.95. Exclude the standard chromosome 6 and 8
regions in both steps. Verify compiled calculations against the original
numerical routines. Benchmark a distributed sample before the full scan.

* On each half require 25 observations, five transversions, a positive
  transversion score and a centered score of at least 2.5. Require positive
  contributions from both alleles overall, positive tract gains on all
  markers and transversions, and peak probability at least 0.5 in each
  half to admit an intermediate. Keep weaker targets at 1.5 on both
  halves with the same counts and transversion screens. Separate those
  already at 2.5 on both halves even if later checks failed.
* Test every earlier target for each admitted intermediate on the same
  interval, excluding the entire aligned Behar and Bray arrays before
  marker filtering. For searches involving Gladstein–Hammer also remove
  all of that array's positions. Keep the earlier survey comparable when
  adding panels. Require 100 joint calls including 20 transversions,
  scores of at least 3 overall and 2 on transversions, positive scores
  on both halves and positive tract gains overall and on transversions.
  Stop after one historical extension. A new path requires a target below
  the original two-half score threshold. Report unique people, distinct
  pairs and new person–interval results separately.
* Order only by the published mean dates. Exclude ties from directional
  tests, retain counts, and repeat summaries requiring a gap of at least
  250 years. Assess dependence by setting aside guard assays and pairs
  connected in the [joint screen](../screen/README.md) and counting the
  unrelated subset separately. Require both marker tests even for
  corrected libraries. Flag any result involving a damage guard for
  separate review before interpretation.

## Controls and interpretation

Measure direct recovery in synthetic carriers by replacing one half of the
observations in expectation with the supported modern allele, preserving
missingness. Compare with unchanged backgrounds. Test the extension
calculation on planted sharing and on unaltered comparisons. Retain sparse
tests in the denominators. No failure establishes absence.

The source roster lacks reliable sites. A within-site exchange across this
cohort is unavailable. As an exploratory control, exchange intermediates
within broad region, 250-year mean-date band, assay and call-count class
(below 400,000, 400,000–599,999 or at least 600,000). Require at least
five members and dates allowing every substitute. Use 39 seeded
reassignments with the same mapping across intervals. Compare the fraction
of assessable new opportunities passing the score tests with its distribution
after reassignment. Count exclusions. These coarse groups cannot resolve
cemetery structure. Check promising paths again using regional frequencies
to distinguish broad similarity from persistent interval evidence.

Report the original, restored and additional comparisons separately.
Rank leads by evidence across both steps, describe how much depends on
repeated families or modern partners, and preserve a compact reproducible
survey record. Keep detailed working tables outside Git. Do not change the
network registry. Population-specific historical interpretation belongs
in its own study.
