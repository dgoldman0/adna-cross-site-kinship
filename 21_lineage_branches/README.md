# What a branch search adds to reported Y and mitochondrial labels

A search for identical Y chromosome labels missed both father–son pairs
in a [documented family at Zaflah on Soqotra](https://doi.org/10.1038/s41559-024-02322-x).
The archive gave each man a different label. Once we allowed a broad
label to match a more specific one on the same branch, the search found
both pairs. On Guam the same method recovered a mother and daughter
at Naton Beach. Starting with the daughter's mitochondrial label E2
gave eight exact matches. Allowing more specific branches raised the
count to 79 and brought in her mother, whose label was E2a.

Across the five public panels, that change added **4,290 distinct pairs**
to the 3,495 found by identical labels. Twelve of the additions already
had measured autosomal segments in the registry. The distinction matters
most across regions, where this search can trace the distribution of a
lineage over long periods and has limited power to identify close relatives.

## What counts as a match

We used [the same 763 people](DESIGN.md) for both searches. Of 1,165
exported observations, seven had two sources each. Counting each once
gave 1,158 records. Of the 763 people, 606 had at least one usable label.
The search kept quality warnings, missing observations and the twin
identity hold in force. It used only the main panels. The registry's
modern participants have no lineage observations in this release.

For each observation, we checked the complete name against a specific
reference tree. Of 328 eligible Y labels, 325 mapped to the
[Yleaf distribution of YFull v14](https://github.com/genid/Yleaf/blob/eaf7b30fd50ec015360f2e0d64b23be7e0929d2f/yleaf/data/hg_prediction_tables/tree.json).
Of 572 eligible mitochondrial labels, 529 mapped to
[PhyloTree Build 17 rooted at the reconstructed ancestral sequence](https://github.com/genepi/phylotree-rsrs-17/blob/0e79ddf1b78f7a1b81fb5d607bc31a6ddea7b18b/src/tree.xml).
[The archive](https://doi.org/10.7910/DVN/FFIDCW) uses YFull 12.03
and supplies no common mitochondrial tree version. These comparisons
assume that identical names retain their meaning on the comparison tree.
[All original labels](outputs/coverage.tsv) remain visible. The three Y
calls from another source and the 43 unmapped mitochondrial labels
remain eligible for exact comparison only.

We compared each pair directly. A match requires either equal labels
or one label on the path from the other to the root. For example, the
Yehud label J-M205 matches both J-BY81244 at Driffield Terrace and
J-Y45546 at Zaflah. The two more specific labels lie on different
branches. Starting at either one leaves the other out. A branch above
another in the tree describes the relationship between the labels.
It says nothing about which person lived first.

| Pairs of historical people | Eligible | Identical labels | Including nested branches | Added |
|---|---:|---:|---:|---:|
| Y chromosome | 53,628 | 839 | 2,544 | 1,705 |
| Mitochondrial DNA | 163,306 | 2,980 | 6,053 | 3,073 |
| Either system, counted once | 173,863 | 3,495 | 7,785 | 4,290 |
| No panel in common, either system | 119,375 | 101 | 1,850 | 1,749 |
| Eastern Mediterranean and Middle East, either system | 7,064 | 15 | 311 | 296 |

The [search totals](outputs/summary.tsv) count people as well as pairs.
The number of people with a match rose from 361 to 583. Of the 7,785
pairs, 77 have a measured segment in the registry, including 65 found
by exact labels. No pair without a panel in common has such a segment.
The search adds no measured edges and changes no earlier study result.

The [14 directed family comparisons](outputs/controls.tsv) include three
exact matches, three recovered through nested labels and eight left
unresolved by quality warnings. The two Lake Sevan mother–child pairs
and the two involving the Erfurt mother have identical labels but remain
unresolved. The Zaflah example motivated the test. Recovery in this small,
selected set cannot establish sensitivity or a false positive rate.

## Eastern Mediterranean and Middle East

The Y count rose from **2 to 94** and the mitochondrial count from
**13 to 218**. One pair appears in both, giving 311 distinct pairs.
[Four mitochondrial labels](outputs/branches.tsv), H, E2, HV and N, account for
2,392 of the 3,073 mitochondrial additions across all five panels.
Between the two regions, N alone accounts for 96 of 205 mitochondrial
additions. A single person with a broad label can match many people
whose more specific labels differ from one another.

We then [compared the 311 pairs](outputs/regional.tsv) with the date
ranges and saved scores from the [earlier genome-wide screen](../20_middle_east/mediterranean/README.md).
This descriptive follow-up did not select or rescore pairs. Of the
296 additions, 14 had overlapping ranges and five more had ranges
up to 50 years apart. The earlier study scored all 19 and found no
qualifying genome-wide lead. The remaining 277 lay outside that screen,
including 181 with more than 1,000 years between their burial ranges.

The only pair matching in both systems illustrates the time scale.
At Tepe Hissar in Iran, I2512 has Y label T-L206 and mitochondrial
label HV. At Tel Megiddo in the Levant, I4518 has more specific labels
on both branches, T-Y261958 and HV2a1. At least 1,236 years separate
the radiocarbon range at Tepe Hissar (2917–2786 BCE) and the
archaeological range at Megiddo (1550–1300 BCE). The comparison leaves
the dates and locations of any common ancestors open.

### Starting from Bronze Age Yehud

The [Y search from I7003](outputs/yehud.tsv), dated by context to
2000–1550 BCE, returned 16 people across the five panels. Twelve were
buried on medieval Soqotra. Two of the twelve carry the same J-M205
label, nine have more specific labels and one has the broader J-Z533
label. Several men belong to one family. These observations cannot
count independent migrations or determine a route between the sites.

## What the Y reads resolve

The [published family](https://pmc-oa-opendata.s3.amazonaws.com/PMC11009077.1/NIHMS1961394-supplement-Supplementary_Information.pdf)
runs from I20694 through I20695 to I20691. The father in the middle has
the broadest archive assignment. His two usable positions both fall at
J-M205. The remaining 125 positions lack usable reads, so his broad label
leaves the finer branches open.

| Burial | Y label in the archive | Y label in the Soqotra study | Derived sites | Ancestral sites | Missing sites |
|---|---|---|---:|---:|---:|
| I20694, Zaflah grandfather | J-FT263689 | J-PF7321 | 12 | 1 | 114 |
| I20695, Zaflah father | J-M205 | J-M205 | 2 | 0 | 125 |
| I20691, Zaflah grandson | J-Y45546 | J-Y45076 | 4 | 0 | 123 |
| I21114, Wadi Asserho | J-M205 | J-M205 | 4 | 1 | 122 |
| I7003, Yehud | J-M205 | Outside study | 1 | 2 | 124 |

We counted the [127 positions](outputs/y_sites.tsv) on the reference
path from J-M205 through J-FT263689. A derived base is the change
assigned to a branch by this marker table. An ancestral base retains
the earlier state. A person with a broad call can carry the ancestral
state at a more specific branch. A missing base favors neither state.
The [published labels](outputs/published.tsv) and [read observations](outputs/y_calls.tsv)
draw on overlapping data, so their agreement supplies a consistency check.

* **Within Zaflah**, the grandfather and grandson each have one derived
  G at marker Y59419 on J-Y45546. The grandfather also has derived
  observations at two transversions on the more specific J-Y45076.
  At another J-Y45546 marker (FGC88581, also called Y155737), four
  reads from the grandfather show the ancestral G, two on each strand.
  The man from Wadi Asserho has the same ancestral observation alongside
  a derived call at Y45076. This inconsistency remains unresolved. The
  grandfather lacks a usable base at the sole retained J-FT263689 site.
  We cannot confirm his terminal assignment from these data.
* **Across sites**, the Yehud man has the ancestral A at Y59419 where
  the Zaflah grandfather and grandson have G. Each man contributes
  one read. The two original J-M205 matches differ in coverage.
  Yehud and Wadi Asserho share one derived base at PF7344 on J-M205.
  Yehud and the Zaflah father have no usable site in common on this path.
  None of the ten [pairwise comparisons](outputs/overlap.tsv) has a
  jointly observed transversion among the 49 tested. The single-read
  differences warrant caution about a finer shared branch. We retain all
  reported labels and make no new assignments.

The [reproduction guide](REPRODUCE.md) includes a search command, source
versions, checksums and the limits of the sequencing retrieval.
