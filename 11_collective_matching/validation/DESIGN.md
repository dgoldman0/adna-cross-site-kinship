# Does a second comparison improve family choice outside the Pacific?

[Study 11](../README.md) found two extra correct choices among 95 pairs
when only transversions were available. Both came from five-person groups.
On all markers the single strongest match already found all 95. This
external test holds the two ranking rules, the segment scanner and the
review budget fixed at revision `1cbe3c7`. The unit of interest is a pair of
recorded relatives seeking a family of at least two other people. One
person seeking a family supplies a secondary comparison.

## Sample fixed before measurement

Metadata inspection identified six publication and country combinations
with several eligible families and at least 30 unlinked references each.
They have no participants in the Pacific discovery panel. This purposive
sample tests transfer to other groups. It does not represent all ancient
societies. Keep the two British studies separate. Use the following rows
of the [Allen Ancient DNA Resource, v66.p1](https://doi.org/10.7910/DVN/FFIDCW).
The counts are from archive annotations before genetic identity checks.

| Publication DOI | Country field | People in recorded groups | Recorded pairs | Eligible pair queries | Groups supplying queries |
|---|---|---:|---:|---:|---:|
| [Cassidy et al.](https://doi.org/10.1038/s41586-024-08409-6) | United Kingdom | 26 | 31 | 24 | 3 |
| [Furtwängler et al.](https://doi.org/10.2144/btn-2020-0100) | Switzerland | 41 | 61 | 46 | 3 |
| [Gretzinger et al.](https://doi.org/10.1038/s41586-022-05247-2) | United Kingdom | 34 | 28 | 10 | 2 |
| [Liu et al.](https://doi.org/10.1038/s41467-025-56555-w) | China | 24 | 29 | 23 | 3 |
| [Narasimhan et al.](https://doi.org/10.1126/science.aat7487) | Russia | 24 | 19 | 8 | 2 |
| [Villalba-Mouco et al.](https://doi.org/10.1126/sciadv.abi7038) | Spain | 53 | 52 | 37 | 6 |

Require a positive mean age before 1950, at least 50,000 reported autosomal
1240K markers, an entry in the 2M index and a Pass, Provisional Pass or
Merge Pass assessment. Exclude damage-selected representations. For a
repeated master identifier choose the highest marker count, then ascending
assay ID. Check unique master and assay identities and specimen codes
within locality across the six panels and against the Pacific sample.
Retain locality, dates, sex, mitochondrial and Y fields, warnings and
unknowns. Stop on conflicting identities or degrees. Keep explicit archive
relationships through third degree, including 2.5, as positive controls.
The cited publications identify the source samples. No new links or
directions of descent are under investigation.

## Measurements and exclusions

Use the same GRCh37 map, autosomal exclusions, duplicate-position removal,
frequency calculation, marker thinning, half-centimorgan bins, path costs
and 8 cM segment floor as the [Pacific scan](../../02_pacific/network/DESIGN.md).
Require one allele per called position. In each panel take up to 56 people
with an empty archive relationship list (..), in descending marker count
and then assay order, as the fixed allele reference. This keeps every
candidate and query out of the frequency counts. The Pacific reference
also drew representatives from other families. The number, dates, origins
and coverage of these references can influence absolute sharing.

Measure all 3,636 unordered comparisons among recorded group members within
panels. Scan all markers, transitions and transversions separately. Preserve
called zeros. For identity use all jointly called, unmasked positions before
frequency filtering and thinning. Normalize mismatch rates chromosome by
chromosome against the panel median for pairs from different recorded groups.
Hold comparisons missing any autosome or with all 22 ratios at most 0.65.
Also check for the same duplicate-like profile on the thinned all-marker
set where complete. Withhold searches using a held comparison or an absent
score, including any affected candidate group, and show unavailable counts.
A measured zero remains an observation. No replacement of missing data by
zero. Keep earlier genome-wide decisions intact.

## Ranking and interpretation

Remove all external links of the query before constructing families.
Compare all remaining connected groups of at least two people in that panel.
A target contains at least one directly recorded relative of a query member.
Require a target and a non-target. Track every exclusion. For each family
rank by the largest single total length, then independently by the greatest
mean of two totals with distinct family members and, for a pair, distinct
query members. The latter uses four different people. Give each method one
review slot and divide credit uniformly over tied leaders, including zero
ties. Count outright correct choices separately.

The primary contrast is the two-comparison rule's change in transversion
credit for pair queries. Average changes within each original connected
group, then give every group equal weight. Report the same comparison on
all markers and transitions, the unweighted totals, outright gains and
losses, and each panel separately. An outright gain requires a unique
correct winner when the other rule has no target in first place. Reverse
that test for losses. Report ties and consistent choices separately.

Check dependence on any one publication by dropping each panel in turn.
For a harder local comparison, restrict candidate groups to those with a
member at the same archive locality and within 200 mean years of at least
one query member, requiring a target and a rival again. Also report the
subset with at least one query member below 300,000 archive markers.
These are separate sensitivity checks. Dates describe burials and imply
no direction of transmission.

Look for positive family-weighted gains across multiple panels that
survive omission of any one panel, with no aggregate cost on all markers.
A gain confined to a single panel, ties or a few repeated relatives provides
weak support for changing a search. Record any loss as well as any gain.
These are descriptive recovery tests. Different groups can share background,
rivals and reference samples. The archive used some of the same DNA.
Unlisted relationships have unknown status. These comparisons cannot
estimate a false-positive rate or confirm pedigrees.

Use the cached public archive read-only, four scanner workers at niceness
15 on the compute host and single-threaded numerical libraries. Estimate
one to three minutes, under 1 GB temporary storage and no sequence download.
Return compact tables only. Reproduce rankings and verify counts locally.
