# Ashkelon and the Iron Age Levant

**Extending the Eastern Mediterranean network from 80 to 85 people
yielded no new close relative.** The strongest change concerns a
maternal lineage already in the network. The public reads support I1c1
for the man from Noratus Tomb 1. They disagree at one of the two markers
used here to distinguish I1c1a. The Ashkelon infant has too little
mitochondrial coverage to establish a shared branch at that depth.

## Five people beyond the earlier date cutoff

The [original panel](../bronze_age/README.md) included 68 people from
the Levant with archive mean dates of 2000–1200 BCE. Keeping the same
countries and eligibility rules and extending the mean dates through
900 BCE added [five people](outputs/additions.tsv). The [extended panel](outputs/mediterranean.jsonl)
retains the original four starting people and all 21 measured intervals
connecting five pairs. The [pedigree records](outputs/evidence.jsonl)
and [maternal and paternal observations](outputs/lineages.jsonl) accompany
this panel. The [expanded registry](../../../27_registry_update/README.md)
now uses all 85 people and preserves the earlier panel in its archive.

| Person | Site | Archive range, BCE | Maternal label | Paternal label |
|---|---|---:|---|---|
| ASH008 | Ashkelon | 1259–1020 | H2c | J-PF4816 |
| ASH087 | Ashkelon | 1200–1100 | H4a1c | L-L595 |
| ASH135 | Ashkelon | 1200–1100 | JT | — |
| I4517 | Tel Megiddo | 1109–923 | K1a | J-ZS2435 |
| I2201 | Abel-Beth-Maacah | 1014–836 | X2 | T-L208 |

Nine of the ten people in the [Ashkelon publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC6609216/)
are now represented. The archive flags ASH066 as critical. The earlier
date window included three Bronze Age burials and three early Iron Age
infants at this site. All three additions are from the later cemetery.
Only ASH008 has a direct radiocarbon determination. The excavators
placed cemetery use in the tenth and ninth centuries BCE and warned
that dietary marine carbon could make the radiocarbon dates appear
too early. The archive ranges for ASH087 and ASH135 are contextual
estimates. Chronological overlap with Noratus depends on which evidence
one uses.

The [publication records](outputs/publication.tsv) distinguish the
original dates and labels from archive updates. The Ashkelon study
found no first- or second-degree pair among the ten. The
[Southern Levant study](https://doi.org/10.1016/j.cell.2020.04.024)
recorded no relatives for I4517 or I2201. I2201 passed the archive
assessment with a warning. We kept his lineage calls visible and
withheld them from accepted matches.

## What the wider comparison found

We compared the five people with each other and with all 832 in the
[historical comparison](../../../24_beniamin_noratus/merged/README.md).
We scored **4,127 of 4,170 distinct pairs**. The remaining 43 involved
six unavailable assays (30 pairs), a damage-restricted assay (five)
or too few shared markers (eight). Of 931 comparisons with date ranges
up to 280 years apart, 929 were scorable. The dates use the archive
ranges above and the original published dates for the seven people in
the Noratus–Beniamin study. The 280-year allowance is a guide to review.

* No new pair reached the genome-wide threshold or had a qualifying
  segment on both marker sets. The largest standardized mismatch
  deficit was 2.72 against a threshold of 4.43. This result held
  across the [2,220 alternate comparisons](outputs/sensitivity.tsv).
  All 35 comparisons with the seven people from Noratus and Beniamin
  were measurable. None showed even the weaker balanced signal or a
  qualifying maternal or paternal match.
* Of [four weaker results](outputs/weaker.tsv) in the primary comparisons,
  two connect ASH087 to Armenia. Both recurred with three of four
  reference groups. RISE408 at Norabak shared 9,400 tested positions
  with ASH087 in the primary fit. Their archive dates overlap, but
  Norabak's 1212–1010 BCE range ends before the proposed cemetery period.
  I16536 at Brardzryal shared 25,539 positions. His 897–798 BCE range
  is at least 203 years later than the archive range for ASH087 and
  overlaps the proposed cemetery period. Another person at Noratus,
  I18469, met the weaker criterion only in two alternate fits. These
  comparisons reuse the same genomes. None supplies a family link.
* There were [140 maternal and 36 paternal matches](outputs/matches.tsv).
  Only two were exact labels. I4517 at Megiddo and I6428 at Hasanlu
  shared K1a with overlapping date ranges. Their mismatch rate was
  99.27% of expectation across 214,455 shared markers. ASH087 and I2923
  at Tepe Hissar shared L-L595 across at least 1,432 years. Of the
  remaining 174 matches, 92 involve the broad maternal branch JT and
  34 involve the paternal branch J-PF4816.

The [local controls](outputs/controls.tsv) recovered all four published
sibling pairs at the genome-wide threshold and three with a recurring
segment. Two of four second- or third-degree pairs passed, one with a
recurring segment. Each of the four wider fits recovered all 12 Armenian
controls and both disputed Beniamin pairs with recurring segments. Only
183 of the 4,127 new comparisons passed the check for excess sharing
on both allele orientations and both marker sets. The controls therefore
leave substantial uncertainty about sensitivity to distant relatives
across populations.

## Can the infant and the Noratus man share I1c1a?

The earlier match paired ASH2-3, an infant buried beneath an early Iron
Age house at Ashkelon, with I18481, a man from Noratus Tomb 1. The
[archive label I1](../../../24_beniamin_noratus/merged/outputs/matches.tsv)
for the infant contains the man's published I1c1a branch. Their earlier
autosomal comparison showed no excess sharing. The 17-year intersection
of the archive ranges becomes 16 years using the infant's original
1378–1134 BCE calibration and the man's archaeological range of
1150–1050 BCE. Neither calculation resolves when they lived.

We examined eight substitutions on the path from I1 through I1c and
I1c1 to I1c1a in [PhyloTree build 17](https://www.familytreedna.com/mtDNA-Haplogroup-Mutations.aspx).
A call required at least three distinct qualifying fragments with 80%
agreement after trimming three bases at each end and again after trimming
five. All eight changes are transitions, so a test limited to transversions
cannot check this path. The table gives fragment counts after the longer trim.

| Step | Expected change | Ashkelon infant | Noratus mitochondrial capture | Noratus second capture |
|---|---|---|---|---|
| I1c | G8573A | Low mapping quality | 191 A, 3 G | 10 A |
| I1c | C16264T | 2 C | 40 T | 65 T |
| I1c | G16319A | No coverage | 92 A, 2 G | 35 A |
| I1c | T16362C | No coverage | 215 C, 1 T | 214 C |
| I1c1 | T9386C | No coverage | 87 C, 4 T | 15 C |
| I1c1 | C16270T | 1 C | 35 T | 58 T |
| I1c1a | G6267A | No coverage | **237 G** | **168 G** |
| I1c1a | A6359G | No coverage | 191 G, 7 A | 127 G, 3 A |

**Ashkelon.** Only 215 mitochondrial reads were present in the
[public alignment](https://www.ebi.ac.uk/ena/browser/view/ERR3134231).
At 16264 the two qualifying fragments came from different libraries
and both retained C. One of those same fragments also retained C at
16270. Both are on the forward strand. Two additional reads at 8573
carry G but have mapping quality 23, below the cutoff of 30.
These [observations](outputs/infant_reads.tsv) lean away from I1c.
They are insufficient to exclude it. Even the upstream I1 label cannot
be independently recovered under these rules. The 166 [positions called
in both people](outputs/mt_shared.tsv) all match the reference sequence.
They supply no shared distinguishing variant.

**Noratus.** The [Southern Arc study](https://doi.org/10.1126/science.abm4247)
lists I1c1a for specimen P5810 in Data S1, row 117. The
[mitochondrial capture](https://www.ebi.ac.uk/ena/browser/view/ERR10043705)
and the [second capture](https://www.ebi.ac.uk/ena/browser/view/ERR10042921)
support all six changes through I1c1 on both strands. They also support
6359G, but every qualifying fragment retains G at 6267. The two captures
use the same library and may contain the same molecules. Their counts
must stay separate. On this tree, **I1c1 with 6359G** describes the
observed sequence through the last fully supported step. The discrepancy
at 6267 leaves the finer assignment open. The published label remains
in the network. These reads do not establish a recent maternal relationship
between Ashkelon and Noratus.

[Design](DESIGN.md) · [Reproduction and checks](REPRODUCE.md) · [Counts](outputs/summary.tsv) · [Marker evidence](outputs/mt_sites.tsv)
