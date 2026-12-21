# Repeating the registry update and historical searches

Use Python 3.11 or later from this directory. The offline check uses
the standard library and the tracked tables in this repository.

```sh
python3 -B -S verify.py
```

It checks the recorded input digests, reconstructs the lineage comparisons
from reported names and the parent paths, checks the backward searches
and person identifiers, reconciles historical scores and verifies the
birth windows. It compares the original people with Study 22, counts
shortest paths independently, checks the family controls and reads all
8,759 pairs back from the explorer. It does not require the source
genotype matrix.

## Pinned sources and portable release

The [138 input records](outputs/inputs.tsv) identify committed files by
repository revision, relative path, byte count and SHA-256. The study uses
[Discovery](https://github.com/dgoldman0/genetic-network-discovery/tree/9918977b19a82bdccd97ec60a1e3246dcb81660a)
and the [public registry](https://github.com/dgoldman0/genetic-networks/tree/42a9c09a82e9f21ec484ea743789d1ffede9c077).
The latter includes the [preceding 763-person release](https://github.com/dgoldman0/genetic-networks/tree/42a9c09a82e9f21ec484ea743789d1ffede9c077/releases/ac3643e7e47b3d867428e1a0465212121fae27806141b762c2bf128841db6175)
and the [837-person release](https://github.com/dgoldman0/genetic-networks/tree/42a9c09a82e9f21ec484ea743789d1ffede9c077/releases/d59993f6d77ef741a91fb700c0747d34860d5278f9ede1f77550eba7f4d290c5).
The panel file, the complete release and the tree projection each have
their own digest. The registry keeps older releases intact. Extraction
uses the named Git objects even if the current pointer has since moved.

The [archive inputs](outputs/archive_inputs.tsv) reproduce the eleven
source files used by Study 22. The [additional inputs](outputs/study_inputs.tsv)
identify the subsequent genome-wide results, observations and original
sweep tables. The corresponding source studies use the
[Allen Ancient DNA Resource, version 66.p1](https://doi.org/10.7910/DVN/FFIDCW).
The data in these searches are public historical study results and
the existing public placement panel.

### Recreate the lineage handoff

The [source list](handoff/inputs.tsv) gives the reference URLs and file
hashes. Save the Yleaf YFull 14 and PhyloTree RSRS 17.2 files as
`y.json` and `mt.xml` under `REFS`. Set `IRAN` to the supplementary
workbook `41598_2025_99743_MOESM1_ESM.xlsx` from the
[Iranian study](https://doi.org/10.1038/s41598-025-99743-w).
The [earlier instructions](../21_lineage_branches/REPRODUCE.md)
also describe how to obtain the trees. The workbook is needed only for
the following source check.

```sh
python3 -B -S sources.py --iran "$IRAN" --refs "$REFS" --out work/review
diff -r handoff work/review
```

The extraction checks specimen IDs, library names, sex and reported calls
in tables S1, S3 and S4, where present. The registry checks the review
files against their digests, validates both regional replacements,
checks the evidence holds and intervals and generates a projection tied
to the merged observations. Neither manual Y assignments nor provisional
Iranian assignments qualify for automatic matching. An exact eligible
label can match even if its name is absent from the reference tree.
Matching at different resolutions requires both labels on the same path.
The comparison assumes stable meaning for names carried across versions.

### Repeat the searches

The following commands assume sibling checkouts. Use fresh work directories.
The six-worker historical lineage and transmission run took about 59 seconds
on the study machine. The graph searches and table joins took about seven
seconds. The inputs contain the committed Discovery implementation.

```sh
python3 -B -S snapshot.py prepare --registry ../../genetic-networks \
  --tool ../../genetic-network-discovery --out work/input
python3 -B -S snapshot.py search --input work/input --refs "$REFS" \
  --out work/search --workers 6
python3 -B -S verify.py --input work/input --lineages work/search
```

The second command checks the compact projection against a traversal of
both complete trees. It repeats the exact, branch-aware and backward
searches with every historical person as the origin. The last command
reruns the graph and score comparisons in a temporary directory and
compares every output byte with this study. Omit `--lineages` to reuse the
saved lineage tables. To retain a separate set of tables use
`python3 -B -S sweep.py --input work/input --lineages work/search --out work/results`.
The optional `python3 -B check_explorer.py` uses Playwright and an installed
Chromium browser to test filters, pagination, empty results and three
viewport widths with the page offline.

## Definitions and limits

- [Lineage coverage](outputs/coverage.tsv) includes 1,278 distinct
  observations from 1,285 exports. Seven observations have two origins.
  Of 921 tree placements, 352 are paternal and 569 maternal. We recovered
  the two father–son comparisons at Zaflah and the mother–daughter
  comparison on Guam. Different descendants of J-M205 stayed separate.
- [All origins](outputs/starts.tsv) and [ordered routes](outputs/routes.tsv)
  use equal or earlier panel mean dates in backward mode. The 247 registered
  starts reach 250 historical people including themselves. Allowing every
  person to start separately gives 585 nonself routes through measured
  intervals. The [calendar](outputs/calendar.tsv) independently determines
  the birth gaps and leaves two inconsistent dates unresolved.
- [Panel counts](outputs/panel_counts.tsv) include the panel margins for
  all memberships. The same pair can appear in two margins. The
  [membership combinations](outputs/cross_counts.tsv) count each
  cross-panel pair exactly once. The [three-panel comparisons](outputs/three_panels.tsv)
  record which two or three pairs actually match. Membership in the same
  branch as a third person need not imply a match between the other two.
- [Screen coverage](outputs/cross_panel.tsv) uses both genetic assay and
  master IDs and counts only rows marked scored. Study 9 and the two
  Study 20 comparisons retain their original criteria. Study 23 supplies
  all 3,536 Levant–Lake Sevan comparisons after excluding its controls.
  The merged Beniamin–Noratus and Iron Age Levant tables supply 4,928
  and 4,127 scored comparisons respectively. Each is a source count
  before intersecting with the matches. Multiple sources can cover one
  pair. An absent score gives no evidence against kinship.
- [Armenian date review](outputs/armenian_dates.tsv) is exploratory.
  The two burial-gap columns give the minimum difference in years
  between the reported intervals. The birth-gap columns subtract up to
  100 years for age at death. A gap of zero means the windows overlap.
  The alternate column substitutes the earlier dates for Armenia only.
  Rows marked `archive_only` have no alternative. The R-M12149 subset
  includes matches on that branch and any descendant in the reviewed
  tree. We selected this branch after seeing the sweep. The counts
  provide no test of enrichment.
- [Evidence by pair](outputs/joint.tsv) distinguishes links with segments,
  recorded relationships and indirect paths. Both graph versions
  preserve all three pair holds. Hiding each of the 212 measured links
  in turn recovered alternate paths for [162 pairs using segments](outputs/measured_hidden.tsv)
  and [173 with family evidence](outputs/family_hidden.tsv). In both
  searches 95 pairs had a path carrying at least four centimorgans.
  A path alone cannot confirm the endpoint relationship. The
  [transmission tests](outputs/trios.tsv) assess 70 models for each of
  1,032 choices of two arms and an intermediary. The
  [Pacific checks](outputs/pacific.tsv) use the same archived scans as
  Study 22. The [modern reassignment analysis](outputs/calibration.tsv)
  retains the original ten blocks, seed 1348 and 9,999 draws.
