# Study 30. Can a parent and child find a shared chromosome copy?

**Keep family-based ranking experimental.** With five people to review
per parent and child, the family score recovered seven of ten scorable
three-person groups with recorded relationships. Adding the two direct
pair scores recovered seven as well. At Bagheri-Tchala in Armenia the
family model helped distinguish which chromosome copy might connect
four men. That narrower use deserves further testing.

[Design and timing](DESIGN.md) · [Recovery by method](outputs/performance.tsv) ·
[Control ranks](outputs/controls.tsv) · [Four-person results](outputs/joint_summary.tsv) ·
[Reproduction and table definitions](REPRODUCE.md)

## Finding relatives with the same review budget

The [nine-panel registry](outputs/inputs.tsv) contains 1,160 historical
people. Of 21 [relationships explicitly labelled parent–child](outputs/anchors.tsv),
20 identify the parent. Those 20 come from four panels. Other records
can mention a relationship without identifying which person is the
parent. Two directed pairs lacked enough markers for any usable
comparison, leaving 18 searches and 90 review places per method.

Each search asked which third person in the same panel might carry
the copy passed to the child. The archive provides one observed allele
per marker in the eligible assays. We calculated how likely each
candidate's observation would be given the observations in both relatives.
The alternatives used the parent and child separately. All methods used
the same people, positions and 12-centimorgan (cM) windows. They searched
with transitions and checked the chosen window on transversions, a class
of substitutions less affected by typical ancient DNA damage. Family
records served only to assess the ranks after scoring.

Across 3,441 possible comparisons, 2,957 had at least one eligible
window. Of 21 queries with a documented relative of both people, 13
were scorable. Several queries reverse the roles of the same three
people. They represent ten scorable triples among 16 distinct recorded
triples. Some triples share relatives.

| Ranking rule | Recorded queries in top five | Distinct triples passing the transversion check | Also passed against two separate paths | Checked candidates with neither relationship recorded |
|---|---:|---:|---:|---:|
| Parent and child jointly | 9 | 7 | 5 | 46 |
| Stronger pair | 8 | 6 | 5 | 34 |
| Weaker pair | 8 | 6 | 5 | 48 |
| Sum of pair scores | 9 | 7 | 6 | 47 |

The family method and the pair sum chose 71 of the same 90 people
when counted by query. The family method recovered one additional
Middle Eastern triple and missed one Pacific triple found by the sum.
The [registered criterion](outputs/decisions.tsv) required at least
two extra distinct triples with gains in at least two panels and no
increase in checked candidates with neither relationship recorded.
The result falls short. This comparison tests ranking rules on a
common set of markers. It leaves the Adaptive Kinship screen intact.

The controls document family relationships. They cannot establish
which interval a relative inherited. Likewise, an unrecorded relationship
is a poor negative control. Of the 46 [unlisted family nominations](outputs/review.tsv)
that passed the first transversion check, 43 had no stable segment
on either arm in Study 29. Their number illustrates the follow-up work
that even a short list can create. None entered the network.

## A father, his son and a third man

The [recorded family](../14_south_caucasus/armenia/outputs/relationships.tsv)
includes father I14619, son I14617 and the father's brother I14065.
The archive lists I14603 as the boy's mother. Her questionable quality
assessment kept her [outside the original panel](../14_south_caucasus/armenia/outputs/excluded.tsv).
I14601 has no listed relationship to the family. The four men have
overlapping burial ranges. The boy has a direct radiocarbon date of
1042–906 calibrated BCE. His father and uncle have dates informed by
relatives, and the date for I14601 comes from archaeological context.
The [dating records](../14_south_caucasus/armenia/outputs/people.tsv)
therefore offer limited independent time information.

All four rankings put the uncle first and I14601 second among 117
scorable people. The joint search and pair sum both chose chromosome 11
at 60–72 cM for I14601. [Study 29](../29_regional_followup/README.md)
had highlighted chromosome 18. The earlier pairwise scans give a reason
for the difference. On chromosome 11 the son and I14601 lacked a segment
when the transversion scan selected markers from the right. This remains
a qualification even though our fixed window passed.

Across the selected 40.94–89.75 cM on chromosome 18, I14601 ranked
[first of 119](outputs/regional_ranks.tsv) on each marker set, also
when Bagheri-Tchala was omitted from the reference group. The common
transmission scored above all four alternatives under both references
and after each omission of one quarter. In the first quarter alone,
transversions slightly favored two separate paths. The earlier study
used both classes of markers for interval selection. This is a
retrospective interpretation.

### Why two paths matter

The third man could carry the father's other copy and the child's
other copy. This can make him resemble each of them while missing
the transmission that connects them. In [simulations](outputs/simulation.tsv)
at the 12 cM core of chromosome 18, a simple test mistook this alternative
for a common copy in 775 of 1,000 transversion trials. Explicitly including
the alternative reduced that count to 116, still above the limit of 50.

Over the full 48.81 cM the stricter test recovered 960 of 1,000 simulated
common transmissions on transversions and misclassified 32 of 1,000
two-path examples. Transitions separated all simulated cases at this
length. The simulations conditioned on the observed father and son and
generated independent markers under the scoring model. That favorable
test establishes that separation is possible in the model. Real markers
are linked and the assignment can change across a region.

## Looking for a fourth carrier

After the ranking test we searched the historical union for people who
matched both the inferred transmission and I14601. Six assays were absent,
eight were on identity hold and one was damage-restricted. Excluding the
three query people left 1,142 potential candidates. All passed the
[22-autosome identity check](outputs/identities.tsv). Marker availability
further reduced the eligible count at each position.

| Chromosome and window | Fourth people tested | Passed both comparisons on both marker classes |
|---|---:|---|
| 18, 45.23–57.23 cM | 1,051 | None |
| 18, 40.94–89.75 cM | 1,053 | None |
| 11, 60–72 cM | 1,076 | I14065, the paternal uncle |

The uncle also passed in six of the 244 [other 12 cM windows](outputs/locations.tsv),
including three adjacent windows on chromosome 8. Four other people each
passed in one window. No one passed in the 40 other windows of 48.81 cM.
These backgrounds were not selected for prior evidence among the three
people. Their counts cannot calibrate significance. The screen uses
Armenian frequencies for targets from many populations. Allele frequencies,
marker availability and shared ancestry can all affect those comparisons.

### Which copy fits all four men?

For the uncle we compared 45 possible [assignments](outputs/assignments.tsv)
of local chromosome copies to the four people. On chromosome 18, the
best full-span explanation on both marker classes has the uncle sharing
the father's **other** copy while I14601 shares the transmission to the
boy. This illustrates why a known relative can give different answers
at different loci.

On chromosomes 8 and 11, models in which all four men carry the transmitted
copy scored highest across the full selected regions. This held in both
reference groups and after omitting any quarter. Separating the observations
at large [physical gaps](outputs/map.tsv) changed the interpretation.

| Region in genetic coordinates | Largest gap between jointly usable transitions | Before the gap | After the gap |
|---|---:|---|---|
| Chromosome 8, 36–72 cM | 3.27 million bases | Both marker classes favor a common copy | Transversions favor another assignment. Transitions depend on the reference group. |
| Chromosome 11, 60–72 cM | 3.61 million bases | Both marker classes favor a common copy | Transversions favor another assignment. Transitions favor a common copy. |

The [separate sides](outputs/flanks.tsv) locate the strongest evidence.
Two adjacent chromosome 8 windows spanning **36–60 cM** each favored
the common copy under both references, on both marker classes and after
every quarter omission. On chromosome 11 the corresponding observations
before the gap cover roughly 40.8–51.2 million bases on GRCh37. The scores
on the far sides are sensitive to the marker class. Neither whole region
can yet be treated as one continuously inherited copy.

The four men come from one cemetery and include three close relatives.
No additional carrier outside this family passed the fourth-person test
at the three selected locations. The present results leave the precise
relationship to I14601, the transmission boundaries and the age of the
common ancestor open. There is no basis here for a migration route or
a recombination date.

## Implications for the toolkit

Keep the current discovery ranking. The four-person calculation can
help decide which part of an observed overlap to investigate. Its
strongest example here emerged during exploratory follow-up. Testing
it as a reusable diagnostic would require independently established
transmissions, ideally in families with both parents sampled, and a
test of copy recovery on intervals withheld from selection.

### Family relationship explorer

Preserve the four-person comparison as a candidate application. Starting
from a possible family, it can show which local inheritance assignments
fit, where the preferred assignment changes and how much support remains
on either side of a gap. The [four-person table](outputs/joint_summary.tsv)
and [separate sides](outputs/flanks.tsv) illustrate the output. The
seven-of-ten result concerns relative retrieval alone. [Study 31](../31_inverted_search/README.md)
starts from chromosome regions and evaluates the prospects for dating.
