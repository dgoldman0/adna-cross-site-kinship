# Can Hazor and Megiddo be placed more precisely on the paternal tree?

## Prior observations and hypotheses

This follow-up starts from [Study 23](../README.md) at
`1ce0b2079d5065b3c414bbd6981c85b1d9b033b0`. The earlier YP4759
observations, the single PF6748 fragment in I10770, the 97-site
results and the earlier negative autosomal comparisons are known.
None of the additional sites has yet been counted here.

The [external index of ancient samples](https://ftdnastat.github.io/en/c/israel/ancient/)
lists the brothers at E-FT178874 and flags the Hazor assignment to
[E-S21355](https://ftdnastat.github.io/en/clade/e-s21355/) as uncertain.
These reports can derive from the same sequencing material. They specify
the hypotheses to test. The [YFull tree](https://www.yfull.com/tree/E-CTS5265/)
uses E-Y6720 for the branch that includes S21355. The [Z20966](https://ftdnastat.github.io/en/clade/e-z20966/)
and [S1896](https://ftdnastat.github.io/en/clade/e-s1896/) pages place the
brothers farther downstream. Use marker coordinates and allele direction
for comparisons between trees. Preserve differences in node resolution.

1. Does each man carry evidence beyond E-PF6748, particularly S21355
   or FGC55451? Test the alternative E-Y37831 route as well. Report
   Y6720 separately because the pinned catalogue places the same
   substitution on another branch outside E.
2. Does any man have direct support for Z20966, Z20967, S1896 or
   FT178874? Record ancestral, contradictory and missing calls at the
   same resolution. Test each brother separately.
3. Are there additional high-quality shared variants, including
   positions outside the named branches? Distinguish variants shared
   with Hazor from observations confined to the brothers or widespread
   in the comparison set.

## People, sources and checks

Use only the public alignments for the man at Hazor (I3966), both
recorded brothers from burial 45 at Tel Megiddo (I10769 and I10770)
and the three Nerkin Getashen comparisons (I15732, I15733 and RISE423)
from [Study 23](../DESIGN.md). Include the two complete public files for
J-M205 men from [Study 21](../../21_lineage_branches/README.md), I7003
and I20695, as more distant comparators. Require the archived inputs,
validated read groups and original Y record totals. Retain the
[autosomal identification criteria](../outputs/identity_check.tsv) and
the original exclusions of the two misleading filenames. Require the
prior 22-autosome identity audit to clear the focal pairs and the
three Lake Sevan comparisons. Keep the two J samples as checks only.

The brothers give a positive control for within-family agreement. All
six earlier profiles must reproduce the registered counts at all 97
positions. Check the two J profiles against their earlier marker counts.
The opposite bases at YP4759 in the two earlier Nerkin Getashen calls
check direction. No identity, archive label, pedigree, genome-wide
result or network edge changes here.

## Markers and evidence

Use the GRCh37 Y sequence, one-based coordinates 2,649,521–59,034,049.
Include every single-base marker in the pinned Yleaf E-M84 subtree
and its parent E-M34. Collapse synonymous positions, retain repeated
branch assignments for inspection and exclude them from branch
decisions. Add the named tests above using YBrowse ancestral alleles
and reciprocal UCSC hg38 and hg19 coordinate conversion. Require a
compatible reference base and cross-check shared sites against the
original positions. Keep tree-specific definitions distinct.

Use the original Study 23 filters and one vote per fragment name and
position. Require primary mapped reads free of duplicate and failure
flags, mapping quality 30–254, base quality at least 30 and three
positions between the base and either end. Record alignment boundaries,
orientation and counts with a ten-base end margin. Inspect rejected
observations at the named sites without admitting them. Show
transversions separately, including whether they replicate any
inference using transitions. Flag repeats and segmental duplications.

A single unanimous observation is a lead. Replication at one site
requires at least two distinct alignment boundaries with the same
base and at least one fragment meeting the ten-base margin. For a
conservative placement require two distinct unambiguous derived
positions on the same route at or below the proposed node, including
one replicated site and one transversion. Require no replicated
ancestral contradiction along that route. Show weaker support and
conflicts explicitly. Use the closest shared node supported separately
in each person, without pooling the brothers. A catalogue placement
requires its own observations. A missing marker cannot contradict it.

## Exploratory search and limits

Search the same Y intervals for every position where two focal
individuals agree on a single base and differ from GRCh37 or from
at least one unambiguous comparator. Include reference matches
contrasting with comparators to limit reference bias. Recount candidate
sites by fragment, distinguish the three-way comparison, each Hazor
comparison and the brother control, and annotate against both catalogues.
Human reference differences alone cannot establish a derived state.

For additional evidence of a shared finer lineage, require concordance
in all three with the replication rule above for each person, a
different concordant allele in at least two comparators with none
carrying the focal allele, and exclusion of soft-masked reference bases
and UCSC segmental duplications. Require concordance with an assigned
ancestral state in the comparators to call a shared derived variant.
Report unpolarized candidates separately, retaining weaker evidence
and the transversion subset. A match to only one brother is exploratory
and cannot override contradictory data from the other.

Repeat the read measurements in reverse person order and compare
compact outputs byte for byte. The named comparison should take
1–3 minutes of machine time or less. Allow a further 1–4 minutes for
the broader search and replay. These capture libraries cover a selected
part of the chromosome. A negative result can reflect sparse coverage.
Shared branches cannot determine the date of a common ancestor,
close kinship or movement between burial places.

## Coordinate review before read scoring

[Eleven named sites](outputs/named.tsv) pass the round-trip conversion.
The expanded [panel](outputs/panel.tsv) contains 3,088 positions.
Report a sensitivity comparison excluding segmental duplications and
lowercase reference sequence. Several named markers overlap these
features, including YP4759 in soft-masked sequence. Retain their primary
counts with an explicit warning. Compare both catalogues by physical
position. Add the external S21355, Z20966, S1896 and FT178874 path for
the named markers only. Keep the other Yleaf descendants on their own
paths. An unresolved assignment in either tree cannot support a more
specific inference. The YBrowse variant list supplies coordinates and
ancestral alleles, with the tree sources above defining branch membership.

## Supplement after the wider search

The wider comparison yielded four positions with replicated focal
agreement and at least two callable comparators showing a consistent
different base. All four overlap repeat or duplication flags. Three
involve substitutions labelled E-FTD267 by YBrowse and point to derived
bases in the Lake Sevan comparison samples. The [external Armenian
index](https://ftdnastat.github.io/en/c/armenia/ancient/) assigns the
two men to that branch. The external assignments can reuse the reads.

Inspect all four E-FTD267 entries (FTD267–270) in the same eight files,
including the previously unselected FTD268. Apply the original quality
checks and both end margins. Compare the actual substitutions and
preserve other alternatives at the same positions. This check addresses
the direction of the observed differences. It changes neither the
original panel nor the acceptance rules. Report the observations
separately from the prespecified tests.
