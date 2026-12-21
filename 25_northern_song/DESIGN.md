# Two Northern Song burials at Xigao and the merged historical network

## Population and dates

Compare every person assigned specifically to the Northern Song at Xigao
in [Qin et al.](https://doi.org/10.1016/j.celrep.2026.118122) with every
historical person in the five primary panels. Require agreement between
the archaeological and analysis tables (S1 and S2). LX_8 is the woman
in grave M5 and LX_9 the man in M9. The publication reports mitochondrial
B4h and G2a5 respectively and no informative Y assignment. The two
Chaocheng individuals discussed in the paper for their ancestry have
the broader Tang and Song designation and belong outside this comparison.
Check the within-site kinship table S4, including the relation between
the two queries. Keep archaeological codes local to each cemetery.

Use registry release
`ac3643e7e47b3d867428e1a0465212121fae27806141b762c2bf128841db6175`,
merged SHA-256
`011fa7aac661179587bb12c59932c3cb00dd75b3a671a6bb324a131e82448cc3`,
and Discovery `9918977b19a82bdccd97ec60a1e3246dcb81660a`.
Verify the release and all five shared identities and count each of
the 763 people once per query. Use the primary memberships, including
people without a link. The extra Armenian and Levantine studies are
outside this release. Modern starting observations have no lineage
records here and fall outside the historical question. Keep all
existing identity holds, flags and incomplete calls. Leave the
registry unchanged.

Use [960–1127 CE](https://www.metmuseum.org/essays/northern-song-dynasty-960-1127)
as an inclusive archaeological interval for both graves. Compare with
the [recorded burial ranges](../24_beniamin_noratus/merged/outputs/people.tsv)
after verifying the identifiers and dates against the release. Count
overlap, complete containment, and gaps of 1–100, 101–280 and over
280 years as in [Study 24](../24_beniamin_noratus/merged/DESIGN.md).
Report the people and sites in the overlap, including how many have a
usable maternal assignment. Preserve any dependence of dates on known
relatives. A calendar overlap allows contemporaneity. It cannot locate
a person within a dynasty. Search all periods regardless of the dates.

## Genetic evidence

Compare the two published mitochondrial assignments with every
historical target using the [Study 21 rules](../21_lineage_branches/DESIGN.md).
Check exact unflagged labels first and then matching or nested branches
on PhyloTree RSRS Build 17.2. Extend the pinned paths from the original
tree only by exact node name and retain the original placements. Verify
the U1a1 mother and child I21108 and I20702 and the E2a and E2 mother
and child I24581 and I24531 as exact and nested positive controls. Test
that a flagged call cannot match and that sibling branches remain
separate. Report the deepest shared node among different descendants
as context only, with the contributing labels, never as a match.
Replicate classifications by tracing each direction independently.
A reported branch alone establishes neither recent kinship nor origin.
Neither person has a usable published Y result. No Y comparison can
be called negative.

Seek the two public trimmed alignment files in GSA-Human HRA021148.
Require a specimen-to-run mapping, file integrity, genome build, and
alignment and allele checks before using them. Preserve unavailable
pairs if the archive cannot be reached. Published marker counts,
within-site kinship estimates and population averages cannot substitute
for the two individuals' genotypes.

If accessible, use the public v66.p1 compatibility grid and register
the extraction and reference selections before fitting. Follow the
[regional screen](../24_beniamin_noratus/merged/DESIGN.md), including
checks of specimen, library, sex, lineage, archive aliases, family
annotations and all 22 autosomes for duplicates. Hold uniform normalized
differences at or below 0.65 and incomplete identity checks for review.
Omit chromosome 18 in discovery, respect damage holds and require at
least 3,000 shared markers and 600 shared transversions. Check known
first-degree families and their recovery at the queries' coverage.
Keep genome-wide leads with stable fits, both orientations and maps,
standardized mismatch deficits of at least 4.43 overall and 2 on
transversions, and observed mismatch at most 95% of expectation.
Report common 12 cM windows recurring in at least 11 of 20 draws
separately. Replay in reverse order. Check source kinship tables
and identity before interpreting any lead. A missing or weak
measurement cannot exclude distant kinship. No result here identifies
the people buried at Xigao as residents of Kaifeng or members of a
particular community.

## Resolving a broader label

Inspection of the published calls after the initial design identified
KFJ036, a woman at Kunszállás-Fülöpjakab with the broader label G2a.
This follow-up uses that observation to ask whether the reads in
[ERR12669451](https://www.ebi.ac.uk/ena/browser/view/ERR12669451)
support the more specific G2a5 reported for LX_9. Specify this test
before inspecting any base in those reads. It cannot independently
verify the Xigao assignment.

Check the ENA sample, library, alignment index and reference. Use
the revised Cambridge Reference Sequence NC_012920.1 for coordinates.
Read every defining substitution for G2a as a positive control and for
G2a1, the intermediate node at 152, and G2a2 through G2a5 as competing
placements on the same tree. For G2a5 these are 4688C, 12192A, 13383T,
14861A, 15562G and 16234T. Report reversions separately. All six
substitutions are transitions, so transversions alone cannot test this
branch. Do not count the reference at an unobserved site.

Retain primary mapped reads passing quality checks without duplicate
flags, mapping quality 30–254 and base quality at least 30. Count a
fragment name once per position, keeping discordance and strand. Trim
three bases from each end and repeat at zero and five. Require at
least two distinct fragments in agreement and no contrary base at a
site for a resolved observation. Require at least two non-reversion
G2a control sites and two G2a5 positions, each with the same result
at both three and five bases, for evidence in either direction. Keep
mixed results visible. A single repeated contradiction limits branch
assignment even when two other sites support it. Check against an
independent pileup. This is a test of branch compatibility, with no
new haplogroup assignment from a partial sequence.

## Calendar holds and the second broad assignment

The range validation stopped on RKF074, whose recorded BCE endpoints
run in reverse order and disagree with the CE mean. Preserve both
[Study 22 holds](../22_network_sweep/REPRODUCE.md) in the primary
calendar analysis, including GRO021, whose mean predates the stated
interval. Keep both people in every genetic comparison. Report the
effect of reading their date text literally.

The first branch search also returned ASH033 from Ashkelon. The
assignment N is much broader than LX_8's B4h. Check this candidate
under the same fragment and quality rules before examining the
[Ashkelon reads](https://www.ebi.ac.uk/ena/browser/view/ERR3134224).
Report positions on the direct path from N through B4h including
the two distinct substitutions 5093C and 13269G, and separately
the reversion at 16129. Examine the nine-base deletion using reads
anchored on both sides of the repeated motif. Allow equivalent
placements of the gap in the repeat. Do not call a deletion absent
from a read ending within the repeat. Require two stable N control
sites and concordant support at both non-reversion B4h sites to
support that specific placement. Report contradictions, uncertain
states and absences individually. A handful of reads cannot refine
a broad N call by exclusion.
