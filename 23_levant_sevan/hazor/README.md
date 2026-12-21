# Where do the paternal lines from Hazor and Megiddo diverge?

**The three men may share the branch called E-PF6748. The evidence
points away from placing the Hazor man on the finer branch reported
for the Megiddo brothers.** The brothers each carry the newer form of
the marker FT178874 on one readable DNA fragment. The Hazor man carries
the older form on two. He also carries the older form at S1896, an
earlier step on the same path. The exact point where the three men's
paternal histories diverged remains unresolved.

The [first comparison](../README.md) covered 97 selected Y positions.
Only three were readable in all three men. Expanding the panel to
3,088 positions gave us **139** in common. FT178874 was the sole
disagreement. Most of the other positions retain the older form, which
many lineages share. Only three carry an unambiguous derived form in
all three men. Two mark the broad E-M84 branch. The third, YP4759,
provides the evidence for E-PF6748.

## Which observations distinguish the men?

The [external catalogue](https://ftdnastat.github.io/en/c/israel/ancient/)
places both brothers on E-FT178874 and tentatively assigns the Hazor
man to [E-S21355](https://ftdnastat.github.io/en/clade/e-s21355/).
The route to the brothers passes through [E-Z20966](https://ftdnastat.github.io/en/clade/e-z20966/)
and [E-S1896](https://ftdnastat.github.io/en/clade/e-s1896/).
Those assignments may draw on the same public reads. We tested each
person separately against the [registered criteria](DESIGN.md).

The table gives each observed DNA base and the number of fragments
carrying it. Parentheses give the number left after requiring ten
bases between the observation and either end, up from three. A dash
means no usable observation. The change runs from ancestral to derived.

| Y marker | Change | Hazor I3966 | Megiddo I10769 | Megiddo I10770 |
|---|---|---:|---:|---:|
| YP4759 | G → A | A 4 (4) | A 9 (6) | A 5 (5) |
| PF6748 | A → T | — | — | T 1 (1) |
| S21355 | G → A | — | — | — |
| Y6720 | G → A | A 1 (0) | A 1 (0) | — |
| S1896 | G → A | G 2 (2) | — | — |
| FT178874 | G → T | G 2 (1) | T 1 (0) | T 1 (0) |

At FT178874 the brothers' [fragments](outputs/fragments.tsv) start at
different positions and end at the same coordinate on the same strand.
The observations lie seven and three bases from the nearest end. Neither
survives the ten-base check. Hazor's two S1896 observations lie 24 and
16 bases from the nearest end on fragments with different boundaries.
They weigh against Hazor carrying this later branch. Neither brother
has a call at S1896 to confirm his own placement there.

The [YFull tree](https://www.yfull.com/tree/E-CTS5265/) groups S21355
with Y6720. The same Y6720 change appears on another branch of the
reference tree and the position lies in duplicated sequence. We excluded
it from placement. A third marker listed by YFull, Y489409, has no
entry under that name in either of our two coordinate catalogues and
remains untested. No man had a usable call at S21355, FGC55451,
Z20966, Z20967 or the alternative branch marker Y37831. The
[11 targeted markers](outputs/named_counts.tsv) therefore leave
the proposed S21355 connection open.

## How far does each man's own evidence reach?

We required two unambiguous derived positions at or below a branch on
the same path, with at least one replicated position, at least one
transversion and no replicated ancestral contradiction. Transversions
are less susceptible to the [common damage that can mimic G-to-A changes](https://doi.org/10.1073/pnas.0704665104).
The [results by branch](outputs/route_scores.tsv) give the following
limits for this test. The archive column uses the [Study 23 records](../outputs/people.tsv)
from the [Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW).

| Person | Archive label | Primary test | Ten-base margin | Without YP4759 |
|---|---|---|---|---|
| I3966 | E-Y5413 | E-M34 | E-M34 | E-M34 |
| I10769 | E-PF6748 | E-PF6748 | E-Y5427 | E-M84 |
| I10770 | E-M84 | E-PF6748 | E-PF6748 | E-M84 |

Hazor has repeated observations at two E-M84 markers and at YP4759.
All three changes are transitions. His deepest qualifying transversion
is at M34, so **E-M34 is the deepest branch supported independently in
all three men under this rule**. The test leaves Hazor's finer archive
assignment plausible. For I10769 the transversion at FT178874 supplies
the second position at or below E-PF6748. I10770 also has PF6748 itself.

YP4759, S1896 and FT178874 all lie in sequence flagged as repetitive.
[Excluding repeats and segmental duplications](outputs/placements.tsv)
leaves Hazor at E-M34 and too few qualifying markers to place either
brother even at E-M34 in this panel. Across all 50 transversion positions
readable in the three men, none gives a shared, unambiguous derived call.

## Did the wider search find another shared variant?

We found [494,242 Y positions](outputs/opportunities.tsv) with a single
readable base in each man. Of 1,410 shared observations differing from
the reference or a comparison sample, 482 had repeated support in all
three. At only four positions did at least two comparison men agree on
a different base with no contrary calls. All four fell in repetitive
or duplicated sequence. **No further shared derived variant passed
the [full test](outputs/search_summary.tsv).**

One of the four was YP4759. At the other three the derived bases belong
to the two men from Nerkin Getashen, I15732 and I15733. Those changes
are FTD267, FTD269 and FTD270. The [supplementary check](outputs/comparison_markers.tsv)
distinguished the observed C-to-A change at FTD270 from two other
substitutions at that position. At FTD268 only I15732 and I10770 had
calls, one derived and one ancestral, each on a single fragment.
This pattern agrees with the [Armenian catalogue](https://ftdnastat.github.io/en/c/armenia/ancient/).
It helps distinguish the Lake Sevan lineages from the Levantine samples.
It adds no finer shared branch within the Levant.

Two unmasked positions distinguish Hazor and I10769 from the men
with comparison calls. BY26125 and BY26126 lie six bases apart.
Hazor and I10769 carry the ancestral bases. The other brother lacks
coverage. As a family control, the
[brothers agreed at 217 of 218 panel positions](outputs/paired.tsv).
The exception, Y143990, has multiple branch assignments. Neither call
survives the stricter end check.

The Hazor burial dates to 1800–1600 BCE by context, the Megiddo burials
to 1550–1450 BCE. Their [earlier genome-wide comparisons](../outputs/hazor.tsv)
gave no close-kin lead. The Y observations cannot date their common
ancestor or establish a pedigree. The original labels and network
remain unchanged.

## Deferred question about the ruling families of Hazor and Megiddo

Could the shared YP4759 variant in the Megiddo brothers and I3966 at
Hazor reflect recent kinship between the two cities’ ruling families?
An older paternal lineage shared more widely in the Levant could also
explain the match.

The [excavators of Tomb 45](https://doi.org/10.1371/journal.pone.0281020)
infer high status for the Megiddo brothers from their burial near the
palace and the quality of their grave goods. A [connection to the royal
family](https://carmelab.huji.ac.il/Publications/AgranatTamir_Carmel_2025.pdf#page=12)
remains possible. At Hazor, [I3966 was buried beside a monumental
staircase](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/2020_AgranatTamir_Cell_Levant_Bronze_Age.pdf#page=17).
His social standing is unknown.

The brothers' [genome-wide ancestry](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/2020_AgranatTamir_Cell_Levant_Bronze_Age.pdf#page=10)
raises a broader question. Did elite households in the Bronze Age Levant
acquire ancestry from the northeast through the arrival of new paternal
lines, intermarriage with established local families, or both? Even a confirmed
match at E-PF6748 would leave the date of the shared ancestor and the
origins of the brothers' other ancestors unresolved.

[Public inputs and reproduction](REPRODUCE.md) · [Individual observations](outputs/observations.tsv) · [Exploratory positions](outputs/search.tsv)
