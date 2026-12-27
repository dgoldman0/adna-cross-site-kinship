# Which families could support a two-sibling comparison?

**Across the whole registered network, 37 families have two identified
parents and at least two children.** Only Karasuk-3 has passing direct
diploid records for both parents and two children in the public Allen
Ancient DNA Resource (AADR) v66.p1 files checked here. The
[Västerhus test](../vasterhus_chr14/README.md) illustrates a second
route using separately imputed genomes archived in a study.

## Family coverage

The [inventory](outputs/counts.tsv) covers all 43 primary panels and
12 evidence layers in the [pinned release](outputs/inputs.tsv) of
`genetic-networks` beginning `a3e4119d`. Its 13,955 historical people
have 878 registered parent–child relationships. For 208 pairs the
direction remains unknown. The 670 directed relationships identify
358 children with one known parent and 156 with both.

The latter children form [95 sets of parents](outputs/families.tsv).
Of these, 58 have a single identified child and 37 have two or more.
Taking every pair of children from the latter families gives
[95 four-person combinations](outputs/quartets.tsv). The two counts
of 95 refer to different units. No combination touches an identity hold.

| Availability of direct diploid genotypes | Four-person combinations |
|---|---:|
| All four individuals have passing indexed records | 1 |
| All four have known AADR identities, none with qualifying records | 86 |
| All four identifiers lack an exact AADR cross-reference | 8 |

The [inclusion rules](DESIGN.md) allow a diploid record under a
second sample identifier for the same AADR individual. The eight
unresolved combinations are from Niederwünsch. Unmatched identifiers
leave availability unknown. The inventory covers the registered
relationships and one direct-call archive. It cannot count families
that could be imputed from alignments held elsewhere.

## Where do two measured links overlap?

We examined all 7,591 historical links and 1,918 entries for modern
pairs. An outside person or the same modern pair had to share overlapping
positions with two different family members on the same chromosome and
map, spanning at least four centimorgans (cM). We found
[35 intersections](outputs/intersections.tsv) across 25 combinations
in 15 families, all historical. No modern pair met this specific rule.
Shared coordinates alone cannot identify the chromosome copy involved.

In 28 intersections the outside person was already connected to the
family by a chain of parent–child or full-sibling relationships. The
remaining seven rows represent five distinct comparisons after
collapsing repeated pairs of links that arise when a family has three
children. None involves an identity hold.

| Outside person | Two family members | Chromosome | Overlap (cM) | Evidence already recorded |
|---|---|---:|---:|---|
| MGS457.AG | MGS036.AG and MGS314.AG | 2 | 67.54–77.81 | Two kinship annotations |
| MGS017.AG | MGS417.AG and MGS328.AG | 6 | 99.76–109.51 | Two kinship annotations |
| MGS128.AG | MGS306.AG and MGS328.AG | 11 | 53.40–64.49 | Two kinship annotations |
| RKF131.AG | RKF081.AG and RKF145.AG | 1 | 169.86–179.88 | Two kinship annotations |
| NDW088 | NDW140 and NDW184 | 3 | 105.00–112.26 | Two measured segments |

The first four comparisons have AADR annotations of roughly second
to third degree on both links. The six [Study 37 imputed samples](../../37_carpathian_migration/outputs/stage3_bam_imputation_qc.tsv)
cover other individuals. In the fifth, the [Study 54 records](../../54_slavic_period/outputs/people.tsv)
place NDW088 at Niederwünsch, Germany, with father NDW140 and son NDW184.
The same 7.26 cM overlap appears with either of the son's two sisters in
the family. Both rows depend on the same two links. The untreated
single-allele data leave the parental copies unresolved. A transmission
test would require reliable diploid genotypes across that interval and
a separate transversion check.

This survey uses measured network links. The [Asparn-Schletz nomination](../../63_karasuk3_consensus_snowball/asparn_schletz/README.md)
came from a family template search, which can identify a candidate
without two registered links. The [reproduction instructions](../INTERVALS.md)
describe both sources. No genotypes were scored for this inventory.
