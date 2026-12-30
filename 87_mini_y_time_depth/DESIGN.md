# Study 87. How far apart in time can carriers of a mini-Y share the surrounding DNA?

## Question registered before scoring

A mini-Y here is a candidate inherited pattern of rare variants on one
autosome. When two people carry the same pattern, does similarity extend
into DNA withheld from the search? Over what time separations can we
detect that extension in aggregate and for **individual patterns**? Does
knowing the pattern add information beyond knowing one rare variant?

[Study 86](../86_mini_y_lineage_benchmark/README.md) selected patterns
concentrated in particular regions and required a gain in regional agreement
as well as nearby genetic similarity. The two marker types gave similar
results on the original calls overall. The larger estimate for strict
patterns in pairs spanning Europe and other regions motivates this test.
Those observations come from the same archive. This follow-up tests a
different prediction and cannot supply independent replication of that
subgroup difference.

A match can reflect ancient population structure, recurrent association,
or a shared local sequence. Predict excess agreement next to the pattern
over matched people and distant positions, with weaker agreement farther
away. A regional label earns no credit and costs none. No geographic field
enters discovery, matching for the primary analysis or the decision. The
geographic analysis follows the genetic test.

## Frozen observations and roles

Use the public GRCh37 45-panel archive and Study 86 versions of Discovery
(ffe1594e551a1f5f306ce1114f6decdd2987febe) and Genetic Pattern Atlas
(662a5f9368008a9f330651ac6815609f97a5ce1f). The grid derives from
[AADR v66.p1](https://doi.org/10.7910/DVN/FFIDCW). The collection and
complete bundle include the registered Tàrrega assays.

| Input | SHA-256 |
|---|---|
| Genetic Networks checksums | `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b` |
| Complete bundle merge manifest | `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33` |
| Atlas catalog manifest | `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41` |

Verify the registered bundle, assay order and catalog partition with
`genotype_bundle.py` and `load_catalog`. Inherit the screened primary
assays and identity holds. Require unique people and assay identifiers,
disjoint family roles, 2,069 reference people, 8,273 catalog people and
1,853 test representatives, one per nuclear family. Use the 22 autosomes
on the common transversion map throughout, including untreated libraries.
Keep only observed single-allele draws. A missing call carries no direction.

Use Discovery's inclusive birth bounds from the reviewed pedigree records,
calendar text and date overrides. Missing bounds exclude a person from
timed comparisons. Record all time exclusions. Block every pair connected
by a recorded segment, pedigree arm or reviewed relationship, including
disputed rows, anywhere among the four people in a comparison. This is
a conservative exclusion. Missing links give no evidence against kinship.
No named relationship or migration is being tested or added to the graph.

## Discovery without geographic labels

1. Estimate allele frequencies and eligibility on the reference role.
   Use rare transversions below 3% and reserve common transversions at or
   above 5% for validation. Fit ten ancestry components on reference people
   on the opposite parity of chromosomes from the test chromosome. Project
   the other roles there, including for coverage matching.
2. Rebuild the Atlas rare pairs from the catalog. Split by the low bit
   of a salted SHA-256 of family identity in place of burial site. Use
   the Atlas ancestry, assay and coverage strata within each half. Require
   distinct positions within 0.5 centimorgans (cM) on the same chromosome
   arm, at least 64 joint observations, four double carriers and a
   standardized excess of 1.5 per half, pooled excess at least eight and
   pooled standardized excess at least 4.5. Join pairs sharing a variant.
3. Require at least three markers per connected component, span at most
   1 cM and the structural exclusions of Study 86 (centromere buffers,
   chromosome 17 inversion and low recombination). Fit the Atlas two-copy
   model on the catalog with at most two rare states. Retain each rare
   state with at least four expected copies and four strict catalog calls.
   Include widespread patterns and early carriers. Record exact component
   overlaps with the frozen Atlas for interpretation only.
4. Require at least half the positions observed, posterior at least 0.80
   and at least two observed minor alleles to call a carrier. A control
   needs at least half observed, posterior at most 0.05 and no observed
   minor allele. All other calls remain uncertain. This detects a pattern
   compatible with a shared copy. The ancient draws do not resolve phase.
5. Compare with the single constituent whose catalog minor calls best
   predict strict carriage by F1 (twice the overlap divided by the sum
   of the two counts, ties by marker order). Use the identical masked
   interval. Also pair each candidate without replacement to a structurally
   eligible single rare variant outside all retained rare pairs on its
   chromosome. Match on catalog detection rate per person and fraction
   callable, minimizing absolute log rate ratio plus absolute callability
   difference, rarest patterns first. Record the match quality. Use
   observed minor and major calls for single-variant carriers and controls.

## Comparing four people at exactly the same positions

For each marker match each dated carrier to one distinct observed
noncarrier without replacement, scarce choices first. Exclude recorded
links. Require a difference in projected coverage of at most 0.25 and
in birth midpoint of at most the larger of 1,000 years and one fifth of
the carrier's absolute calendar year. Minimize squared distance in the
ten ancestry coordinates scaled by their pooled root mean square distance,
plus squared differences in coverage (unit 0.1) and time (unit 1,000
years) and a cost of one for unlike assay classes. Precompute choices
without inspecting either flank. Enumerate every unordered pair of
matched units. Exclude the four-person comparisons containing a blocked
pair. Save unit assignments and the exact comparison rule for replay.

Use the minimum separation between the birth intervals of the two
carriers, in years. Report below 500 as context, then 500–1,999,
2,000–4,999 and at least 5,000. An open band gives a lower bound on
separation. The analysis does not date a mutation. Also report comparisons
where all possible carrier dates stay in one band.

Mask the entire pattern plus 0.05 cM on either side. Pool both sides
from 0.05 to 0.5 cM, then from 0.5 to 1.5 and 1.5 to 4 cM as decay
checks. Use half-open windows. For distant controls pool copies of the
near windows shifted by −30, −20, +20 and +30 cM on the same chromosome.
Use at least five common transversions observed in all four people in
the near window and at least ten in the pooled distant windows. Require
five separately for each decay measurement. Report lost comparisons.

At each jointly observed position, let A and B be the carriers' zero or
one draws and a and b their respective controls' draws. Average
`(A − a)(B − b)`. This equals half the sum of the two within-group
agreements minus half the sum of the two crossed agreements. It removes
a general tendency for either person to match everyone. Subtract the
distant mean from the near mean. A unit of 0.01 represents one percentage
point of extra agreement. Keep marker-specific estimates, raw pair counts
and the number of distinct contributing carriers.

## Decisions, controls and uncertainty

- Average comparisons within each marker and band, then give each
  informative marker equal weight. The primary estimate uses all markers
  with at least one usable comparison. For contrasts use the intersection
  with each comparator separately. Use deletion jackknives over whole
  chromosomes and over people (delete every affected comparison, including
  controls, then reaverage). Report both errors. Require at least ten
  chromosomes, 30 markers and 100 comparisons per method. Use the larger
  error and Student's t with chromosomes minus one degrees of freedom.
  Use one-sided 5% family error over the three deep bands and three
  questions (positive excess and two gains), Bonferroni corrected. Require
  a positive lower limit, a positive near estimate and positive estimates
  on each chromosome omission for support. Report depth by band even
  if intermediate bands are inconclusive. Require both gains for a
  general advantage in a band. The estimates address information per
  marker. Report yield separately.
- For individual mini-Ys require at least 18 distinct matched units and
  20 usable comparisons per deep band. Swap the two people within each
  matched unit as a single block, retaining every use of that unit.
  Use 131,071 seeded sign randomizations per eligible marker and band
  (one-sided, add one to numerator and denominator) with Holm adjustment
  across all eligible tests. Require adjusted probability at most 0.05,
  positive near agreement and a positive corrected effect after removing
  any one unit. These conditional tests assume exchangeability within
  the matching tolerances. Show the oldest supported band for each pattern
  and distinguish sparse, inconclusive and supported results. Do not
  extend an aggregate result to individual carriers.
- Verify positive signal in recorded long shared segments (at least
  12 cM on the standard map) against distant windows for the same people.
  Require at least 30 usable segments and positive mean excess. The
  segment calls use related observations and serve as a technical check.
  Check the near and shifted windows on synthetic data with known signal,
  missing calls, swaps and a zero contrast. Use a separate placebo
  comparing the negative and positive shifts (five positions on each
  side). Flag a band if the absolute placebo mean exceeds two conservative
  standard errors. Withhold support there or on positive-control failure.
- Describe the same comparisons after requiring each control to share
  its carrier's broad Study 86 region, after requiring distinct carrier
  sites and by same versus different carrier regions. Geography never
  changes a primary verdict. Publish a dated inventory of carrier
  observations so that recurrence and geographic range can be read
  separately from genetic support. Reuse of sites, ancestry structure,
  local selection, uncertain phase and uneven observation can all
  generate or obscure an association. No result establishes a specific
  ancestral route or an uninterrupted line of descent.
- Run at two worker counts. Require byte-identical study tables and
  an offline check of cohort counts, exclusions, summaries and decisions.
  Retain the study files, compact tables and figure locally. Retain
  full comparison details on the compute host.
