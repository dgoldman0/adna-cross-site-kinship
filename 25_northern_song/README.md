# Two Northern Song burials at Xigao

Neither person buried at Xigao has an exact mitochondrial match among
the 572 people with usable maternal assignments in the merged historical
network. Allowing broader assignments returned two women, one buried
in Hungary and one at Ashkelon. Both predate the Northern Song.
The surviving reads from Hungary disagree with the finer Xigao branch at
five positions. The Ashkelon reads leave the corresponding question open.
Neither comparison establishes a connection between families.

The [study design](DESIGN.md) separates these maternal comparisons from
genome-wide kinship. **Genome-wide comparisons remain unmeasured.**
[Qin et al.](https://doi.org/10.1016/j.celrep.2026.118122) report the
release of the alignments. [GSA-Human HRA021148](https://ngdc.cncb.ac.cn/gsa-human/browse/HRA021148)
lists them under controlled access. The [public catalogue](../26_chaocheng/outputs/archive.tsv)
identifies LX_8 as run HRR3547250 and LX_9 as HRR3547251.
Both are absent from the public archive version used
in the network. All 1,526 cross-study pairs therefore lack a direct
autosomal score in this study. The registry remains unchanged.

## Which people could have lived at the same time?

The [archaeological table](https://ars.els-cdn.com/content/image/1-s2.0-S2211124726012015-mmc2.xlsx)
places two graves at Xigao in Shandong specifically in the
[Northern Song period, 960–1127 CE](https://www.metmuseum.org/essays/northern-song-dynasty-960-1127).
This is a period assignment for the graves. The authors report the
following [measurements](https://ars.els-cdn.com/content/image/1-s2.0-S2211124726012015-mmc3.xlsx).

| Person | Grave | Sex | Maternal branch | Reported markers on the 1.24 million marker panel |
|---|---|---|---|---:|
| LX_8 | M5 | Female | B4h | 114,157 |
| LX_9 | M9 | Male | G2a5 | 59,805 |

The authors could not assign LX_9 a Y branch. Their
[within-site comparison](outputs/within_site.tsv) classified LX_8
and LX_9 as unrelated on 5,735 shared markers. Those data describe
the pair at Xigao. The two people with a reported Central Asian or
West Eurasian component, CC_32 and CC_35, came from Chaocheng and
carry the broader Tang and Song designation. [Study 26](../26_chaocheng/README.md)
examines them separately.

Of 763 distinct people in the five primary networks, [37 burial ranges](outputs/overlap.tsv)
overlap 960–1127 CE. Twenty-two come from Soqotra, four from Guam and
eleven from Europe. Nine have direct radiocarbon dates, while twelve
derive their dates from relatives. Only two ranges fall wholly inside
the period. Both belong to people at Zaflah on Soqotra, I20698
(991–1036 CE, J2a2) and I21108 (993–1030 CE, U1a1). A shared date
range establishes only the possibility that two people were contemporaries.

Twenty-four of the 37 have eligible mitochondrial assignments. Neither
Xigao branch matched any of them. Five other calls have quality warnings
and eight are missing. We retained [two earlier calendar holds](../22_network_sweep/REPRODUCE.md)
in the genetic search. Using the printed intervals despite contradictory
mean dates would add one person from Groningen, GRO021 (J1c2), to the overlap.

## What the two broader labels mean

The [branch search](outputs/summary.tsv) compared exact labels for 572
network members. Of these, 529 could also be placed on the same reference
tree as the Xigao assignments. The remaining 43 were eligible only for
literal agreement. The full roster includes another 110 flagged and
81 missing observations. Both [positive family controls](outputs/controls.tsv)
passed. The [review table](outputs/review.tsv) distinguishes the two
nested matches from the closest splits on the reference tree. The
latter involve separate descendants of a shared branch.

**LX_9 and KFJ036.** The woman from Kunszállás-Fülöpjakab was buried
in Hungary around 650–850 CE, at least 110 years before the earliest
possible Northern Song date. Her published G2a assignment allows G2a5
among several possible descendants. We examined her
[public alignment](https://www.ebi.ac.uk/ena/browser/view/ERR12669451)
at all six [G2a5 positions](https://www.phylotree.org/tree/G.htm).
After excluding three bases at each fragment end, we found opposing
bases on 3, 9, 4, 12 and 17 fragments at positions 12192, 13383,
14861, 15562 and 16234 respectively. Trimming five bases preserved
each disagreement. Position 4688 had no coverage. The single supporting
base at 14861 in the untrimmed data disappeared after trimming.

These observations weigh against a shared G2a5 assignment. The
[predefined control](outputs/checks.tsv) required two ordinary G2a
substitutions to support a formal decision. Only position 9377 qualified.
Position 7600 lacked coverage and 16227 disagreed. PhyloTree places
16227 in parentheses to flag instability or uncertainty. The reversion
at 16278 agreed and counts separately. We therefore leave the classification
open. All six G2a5 changes are transitions, so a transversion-only
replication cannot resolve this question.

**LX_8 and ASH033.** The woman at Ashkelon dates to 1745–1626 BCE.
The archive assigns her to N, a branch encompassing B4h and many
other lineages. Only 35 of 49 mitochondrial alignment records passed
the alignment filters in [her public file](https://www.ebi.ac.uk/ena/browser/view/ERR3134224).
One fragment covered a control position. None covered a
[B4h marker](https://www.phylotree.org/tree/B.htm) or spanned the repeat
needed to test the characteristic nine-base deletion. The broad N
assignment carries little information about a possible connection here.

[Reproduction and source checks](REPRODUCE.md) · [All direct comparisons](outputs/comparisons.tsv) · [Marker observations](outputs/markers.tsv)
