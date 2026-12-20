# Families around Lake Sevan

A woman buried in Tomb 4 at Noratus had a son buried at Lchashen. The man who shared her tomb was also related to her son. [Lazaridis and colleagues](https://doi.org/10.1126/science.abm4247) identified both relationships. **Our comparison of all three people favors a connection through the son's father.** The [follow-up using the original sequence reads](tomb4/README.md) supports second-degree kinship. A paternal uncle and a paternal half-brother both fit the evidence.

Across five sites around Lake Sevan in present-day Armenia, the regional screen recovered all seven published pairs in the sample. It also identified one further comparison in Tomb 1 at Noratus. The dates assigned to one of those two men differ substantially between sources.

![Six groups of relatives around Lake Sevan. Two links connect the Lchashen son with the occupants of Tomb 4. A dashed line marks the additional Tomb 1 lead.](figures/families.svg)

## How the two people in Tomb 4 connect

This section describes the first assessment, which used a single observed allele per person at each position. The [read comparison](tomb4/README.md#what-the-mother-tells-us) uses observations from both chromosome copies.

The [Southern Arc supplement](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/ChalcolithicBronzeAge_Supplement%20.zip), pages 77–80 and Data S1 rows 68, 86 and 87, identifies the mother as I18483, her son as I18276 and the other man as I19326. It places the men in the second- or third-degree range. We used those two known connections to ask whether the mother and the man also shared recent ancestry.

The network [suggested just that comparison](outputs/suggestions.tsv). On chromosome 5, the two intervals involving the son overlap for 182.5 centimorgans (cM), a measure of genetic length. Each parent contributes a copy of that chromosome. The son could therefore share this region with his mother through one copy and with the man through the other. Comparing the two people in the tomb directly yielded **no qualifying interval** on any of the three [marker selections](outputs/measures.tsv). An undetected relationship remains possible.

We compared [20 inheritance histories](outputs/models.tsv) with the [three-person model](../../03_adaptive_kinship/joint/README.md). Giving each DNA position to only one of the two comparisons with the son removed all direct comparisons between the tomb occupants. Under that restriction a maternal uncle, a paternal uncle and a nephew tied for first. When all three individuals could contribute together at the same positions, the model favored the paternal side.

| Joint genetic comparison | Positions | Best fit | Lead over paternal half-brother¹ | Lead over best alternative outside the paternal group¹ |
|---|---:|---|---:|---:|
| All markers | 40,515 | Paternal uncle | 0.813 | 29.469 |
| Transversions only | 7,880 | Paternal uncle | 0.032 | 11.293 |

¹ Differences in natural log likelihood. The strongest alternative outside the paternal group placed the man as the son's grandson in both fits. These are relative fits among the specified pedigrees. They carry no calibrated probability of a given relationship.

The [chromosome omissions](outputs/comparisons.tsv) retained a paternal explanation in all 22 runs per marker set. With all markers, the paternal uncle ranked first each time. With transversions, the paternal uncle ranked first 15 times and the paternal half-brother seven times. These checks reuse the same people and the transversions are a subset of the full observations. The distinction between an uncle and a half-brother remains unresolved. Other pedigrees, including multiple family connections, could fit the data.

The mother's and son's mitochondrial labels agree (N1b1a3). The other man's label is C1. Data S1 gives both men the paternal lineage I-L596. The archive reports I-Y16419 for the son and I-L596 for the other man. We used no assumed equivalence between these Y-chromosome labels in the genetic fit.

The archive places the son in 1450–1250 BCE and the two people at Noratus in 1250–1150 BCE. The published range for the son begins at 1420 BCE. All three dates come from archaeological context. The intervals meet at 1250 BCE, and all 20 models admit a calendar assignment under the [registered age bounds](DESIGN.md). Burial dates alone establish neither the sequence of births nor a direction of movement.

## Another comparison in Tomb 1

The [source records](outputs/source_review.tsv) assign three men to the same tomb and period, 1150–1050 BCE. Data S1 rows 116–118 report a relationship between I18470 and I19321. The additional lead connects **I18470 and I18481**. The two men had 313,593 comparable markers, including 59,643 transversions. Their regional scores were 8.86 and 6.99 respectively. The common chromosome 10 window from 108.88 to 120.88 cM recurred in all 20 priority selections.

Two checks matter here. First, I18481 and I19321 both carry the shortened burial number 1/4. They have distinct specimen codes (P5810 and P5852), libraries and mitochondrial lineages (I1c1a and H15a1b). Their direct comparison passed the identity checks and did not meet the kinship threshold. The lead and the recorded relationship thus involve different comparisons. Second, the archive gives I18470 a date of 1550–1300 BCE based on relatives. This leaves a 150-year gap to both other men, including the published relative. The two sources disagree about chronology. Neither source supplies a direct date for I18470.

The [review table](outputs/cases.tsv) keeps this additional lead separate from the published relationships. It has no assigned degree and contributes no link to the portable network. Its status depends on resolving the specimen and dating history and on independent genetic evidence. Absence from the two lists examined here cannot establish novelty.

## Coverage and recovery

The [roster](outputs/people.tsv) contains 19 people at Noratus, 17 at Lchashen, nine at Nerkin Getashen, five at Sarukhan and two at Norabak. Fifteen have direct dates, 35 have archaeological dates and two have dates informed by relatives. The [52-person selection](DESIGN.md) uses mean dates between 1500 and 800 BCE. Individual ranges can extend outside those years. We selected the region after seeing the family records, which limits conclusions about sensitivity elsewhere.

| Burial locations | Pairs scored | Published pairs recovered | Genome-wide leads | Leads with reproducible segments |
|---|---:|---:|---:|---:|
| Same locality | 354 | 3 of 3 | 4 | 4 |
| Different localities | 972 | 4 of 4 | 4 | 4 |
| Total | 1,326 | 7 of 7 | 8 | 8 |

The [regional fit](outputs/fit.tsv) retained one population group in each chromosome rotation. All 1,326 comparisons had data on all 22 autosomes and cleared the [identity check](outputs/identity.tsv). For each of the eight leads, at least one common 12 cM window recurred in all 20 priority selections in the [adaptive screen](outputs/screen.tsv). Resampling the same genotypes tests stability. It supplies no independent replication. No additional comparison between sites met the screen.

Four published pairs span different site names, including a second mother and son at Lchashen and Nerkin Getashen. Archive coordinates put the closest pair, Noratus and Sarukhan, 10.047 km apart, close to our 10 km cutoff. Data S1 and the archive coordinates differ by about 5 km for Noratus and 107 km for Nerkin Getashen. Treat distances as provisional. We also retain I18478 once under the archive master identifier. Data S1 row 158 and S2 rows 215–216 associate two burial codes with that record, so its precise burial assignment remains open.

## Using the network

The [standalone panel](outputs/panel.jsonl) contains 52 people and 146 measured intervals for the seven published pairs. Use the matching [family and date records](outputs/evidence.jsonl) with it. The [map offsets](outputs/map.tsv) convert the original genetic positions to nonnegative panel coordinates. The network uses a separate interval scanner from the adaptive screen. For example, the network's transversion-only scan found no qualifying interval for the Nerkin Getashen mother–son comparison, while the adaptive screen recovered that pair with a reproducible window.

The [reproduction guide](REPRODUCE.md) covers source selection, the measurements and the offline checks. The [full pair ledger](outputs/pairs.tsv) retains the comparisons that did not pass. The [Tomb 4 pedigree study](tomb4/README.md) keeps its read measurements separate from the original network. The other regional investigations remain proposals.
