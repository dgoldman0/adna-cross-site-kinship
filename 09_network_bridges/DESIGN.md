# Study 9. Can a direct comparison join disconnected groups?

## Fixed search space

Test the first proposed boundary in the integrated historical network. Use the primary
[portable release](outputs/inputs.tsv) with SHA-256 digest
`bb4f2ccfce4f104d003531f1873fd51fb2088df532085c6f7f5bf5cf5f60a378` for
`merged.jsonl`. Form undirected components from distinct measured historical
pairs before using any candidate scores. Keep singletons. Count a reviewed shared
identity once. Compare every person exclusive to the Mediterranean panel with
every person exclusive to the Erfurt and Tàrrega study panel in a different
component. The latter includes many historical comparison people. Panel membership
does not assign ancestry or religious identity.

This gives 8 × 375 = 3,000 comparisons. Distinguish joins between two linked
groups, additions to one group and pairs of isolated people. Keep all four people
common to both panels in the graph and the fit. Leave the Pacific components in
the graph but outside this comparison and its frequency estimates. Modern entry
intervals, alternative releases, unmeasured leads and family annotations cannot
create a measured edge. Record prior search coverage, individual measurements
and direct segment tests separately. A missing row in a selected results table
leaves earlier measurement uncertain. Repeat the whole rectangle under one fit
so that prior selection cannot decide eligibility. Retesting shared calls gives
no independent replication.

## Dates, identity and controls

Use the public historical matrix and marker digests from the
[archived search](../04_eastern_mediterranean/network/baseline/modern_placement/05_discovery/outputs/inputs.tsv).
Verify its 5,939 identifiers in order. Use exactly one profile for each of the
387 distinct public people in the two panels. Require the archived GRCh37 quality
review, release pass, no exclusion, concordant identity, site, date and assay.
Carry warnings, unknown contamination estimates and library flags. Quarantine
damage-restricted calls, known aliases, unresolved dates and repeated skeletons.
Compare master and skeletal codes, locality, sex, mitochondrial and Y lineages
and the archive family field in both directions. Missing identifiers give no
positive evidence of identity. Include same-site pairs separately. A different
label needs geographic review before claiming a distinct settlement.

Use archive mean years for the 200-year distinction in the earlier Mediterranean
search. Also record the minimum separation of the reported date ranges, using
the published Qornet ed-Deir and Venosa bounds. Keep pairs within 200 mean
years for the primary review, including pairs separated by a century whose
dates are uncertain. Report pairs with greater mean separation and overlapping
ranges separately. More distant results can identify background sharing or
data issues. They cannot extend the close-family search here. Date overlap
alone cannot establish contemporaneity.

Run four positive controls separately from discovery. Use QED-2 with QED-7
in Lebanon, I33886 with I33888 and I33810 on Hvar, and the existing Hvar link
I33809 with I33893. Report losses at every step. Test seven archived Erfurt
technical repeats outside training. Check normalized mismatch across all 22
autosomes solely for identity. Flag either pooled marker ratio below 0.62,
all 22 informative ratios within 0.12 of 0.50, or the scanner's identity warning.
The ratios for this audit divide observed mismatches by expected mismatches
from panel frequencies, with at least 30 expected per chromosome for a profile.
Hold exceptionally low adjusted ratios below 0.62 as well. Inspect flagged
identities before any use. Test the two known I33886 connections as a separate
recovery exercise. Ask whether adding recovered connections suggests a comparison
of the outer two people. Keep control edges out of discovery.

## Measurements fixed before scoring

1. Decode the public 1,145,078-marker grid. Use the [adaptive method](../03_adaptive_kinship/METHOD.md)
   at revision `233f9d4`. Mask the standard regions of chromosomes 6 and 8.
   Require at least 50 calls and expected mismatch at least 0.02. Exclude
   chromosome 18 from discovery, fitting, interval tests and follow-up because
   it informed the original choice of Mediterranean profiles. Reserve it for
   the identity check only. Fit the three rotations and regional adjustment
   without date, site, prior links or family labels. Record withheld prediction
   errors, lack of support and unstable fits. Require 3,000 joint observations
   and 600 transversions. Separately recompute overlap and mismatch counts on
   the target pairs to check the matrix calculation.
2. Report the ordinary regional screen (scores at least 4.43 and 2, all-marker
   ratio at most 0.95) and wider route (scores at least 1.5 and 0.5). Retain
   ordinary genome-wide leads passing quality and identity review even if a
   stable segment is absent. Record allele asymmetry for follow-up.
3. Send **every scorable pair** and scorable control directly to the same
   [regional segment and marker stability tests](../03_adaptive_kinship/STABILITY.md).
   Require the established two-allele, likelihood, length and same-location
   gates on all markers and transversions. For joint positives repeat 20
   priority selections and 20 density controls. Stability means that the same
   12-centimorgan window recurs in at least 11 priority draws. Retain direct
   results missed by either filter as a separate diagnostic.
4. For every joint positive compare retained length to at most 64 matched
   pairs with disjoint inferred families from the standard seeded sample
   of up to 50,000 eligible pairs. Compute only the selected donor measurements.
   Replace identity holds using the original selection order. Count ties against
   the target. With fewer than six references leave rank unresolved. With
   fewer than 19 it cannot qualify. As in the [Americas screen](../05_americas/sweep/DESIGN.md),
   flag stable wider-route pairs with (1 + exceedances)/(1 + references)
   at most 0.05. These ranks describe contrast with the fitted background.
   They give no calibrated probability of kinship or control of false discoveries.
5. For a provisional graph test require the automatic flag above, no holds,
   the primary date band, and a common 12-centimorgan window with at least
   11 votes in **each** sampling scheme. Require positive excess sharing on
   both marker sets after removing that chromosome, keeping the fitted
   background fixed. Rebuild components and list newly suggested comparisons
   through a third person on a separate copy. Check available endpoint
   measurements. Never feed implied relationships back as measurements.
   Different source maps permit a test of adjacency only. Until map alignment,
   independent evidence and publication review, keep the portable release
   unchanged. Loss of a control limits sensitivity. An empty result cannot
   exclude kinship, particularly with sparse markers or distant generations.

The search uses the cached public matrix read-only on GEEKOM, four workers at
low priority and one numerical thread per worker. Estimated cost is 3–8 minutes,
less than 10 GiB of memory and less than 1 GB of temporary disk, with no sequencing
downloads. Only compact records return to the repository.
