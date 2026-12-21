# Families in Iran, Iraq and Arabia

The first Middle East network recovers known family relationships within five burial sites. **None of the 410 comparisons between people whose dates overlap at sites at least 10 km apart passed the genome-wide screen.** Those pairs cover 33 combinations of sites, with 86 comparisons between Dinkha Tepe and Hasanlu alone. Only 60 cross-country pairs had both overlapping dates and enough markers. The search has little power to describe connections across the region as a whole.

Two families illustrate what the evidence can resolve. At Zaflah on the Yemeni island of Soqotra, adding a fourth person to a genetic comparison favored the published three-generation relationship over a half-sibling explanation. At Hajji Firuz in Iran, a lower-coverage sample shows excess sharing with members of a recorded family around 6000 BCE. [One comparison](hajji_firuz/README.md) survived both changes of reference population. How closely the two people were related remains open.

![The main sample has 25 genome-wide leads within five sites in Iran and on Soqotra. Sixteen have a reproducible segment.](figures/network.svg)

## What the network connects

Of 9,316 possible pairs among 137 people, 9,294 had enough data and passed identity review for scoring. We found **25 genome-wide leads**, all among the 44 pairs in the [relationship register](outputs/relationships.tsv). The screen recovered all seven reported first-degree pairs. Four of those seven also had reproducible segments. A segment requirement alone would have missed three close relationships in this sample.

| Site | Genome-wide leads | Also supported by a reproducible segment |
|---|---:|---:|
| Zaflah, Soqotra | 19 | 11 |
| Sayiher Di Hadiboh, Soqotra | 1 | 1 |
| Hajji Firuz, Iran | 3 | 3 |
| Ganj Dareh, Iran | 1 | 1 |
| Tepe Hissar, Iran | 1 | 0 |
| **Total** | **25** | **16** |

[Sirak and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC11009077/) describe 18 members of one extended family buried across eight rock cavities at Zaflah. Across Soqotra, 11 of our 20 leads join people buried in different cavities at the same site. Seven of these 11 also have a reproducible segment. At Sayiher Di Hadiboh the pair I20723 and I21117 appears in the paper's Supplementary Data 13, row 6, despite having no family annotation in the archive.

The [downloadable network](outputs/panel.jsonl) lets a search start from any of the 137 people. Its 16 links connect 21 people in six groups. The largest contains seven people at Zaflah. For each link the all-marker and transversion scans identified the same interval of 12 centimorgans in at least 11 of 20 marker selections. Centimorgans measure genetic distance along a chromosome. Each pair also showed fewer mismatches than expected after we removed the chromosome carrying that interval and kept the background fit fixed.

The [comparison table](outputs/comparisons.tsv) retains the nine other genome-wide leads, all recorded controls and six pairs with recurrent intervals below the genome-wide thresholds. One of those six, I21117 and I21118 at Sayiher Di Hadiboh, was absent from the relationship register. All 20 selections recovered a window on chromosome 7, but the pair's overall mismatch rate was 96.2% of expectation, above the 95% cutoff. The pair also failed the allele check in the island-only fit.

The choice of reference population mattered most on Soqotra. Fitting the background to the island alone recovered 12 of the 20 leads and six of the 12 segment-supported pairs. This also reduced the usable marker set from 654,465 to 239,095. The effects of family concentration, local population history and marker loss are difficult to separate. Fitting Iran and Iraq alone retained all five Iranian leads and the same four with segment support. Neither local fit added a lead.

The [expanded registry](../27_registry_update/README.md) keeps all 137
people and adds the [published lineage assignments](../27_registry_update/handoff/iran.tsv)
for IRN02, IRN31 and IRN85 as review records. Their archive assessments
remain provisional. The assignments enter no automatic matches.

## Where the cross-site test had evidence

We assigned Iran, Iraq and Arabia to this study. The Levant and Anatolia remain in the [Eastern Mediterranean network](../04_eastern_mediterranean/README.md). The [country inventory](outputs/countries.tsv) counts 204 nonmodern assays in the public [Allen Ancient DNA Resource, version 66.p1](https://doi.org/10.7910/DVN/FFIDCW). After quality checks and selection of one assay per person, the main sample covers 25 localities. Each person has observations at 50,000 or more of the archive's targeted autosomal markers.

| Present-day country | People | Sites | Range of mean dates | Additional people with 10,000–49,999 markers |
|---|---:|---:|---|---:|
| Iran | 100 | 17 | 8850 BCE to 1561 CE | 7 |
| Iraq | 4 | 2 | 8750 to 1350 BCE | 2 |
| Bahrain | 4 | 2 | 50 to 612 CE | 0 |
| Yemen | 29 | 4 | 668 to 1168 CE | 6 |

The Yemeni samples all come from Soqotra. The archive search under Saudi Arabia, Oman, Qatar, Kuwait and the United Arab Emirates returned no ancient assays. The network therefore has no coverage of mainland Arabia. The four people in Iraq come from Shanidar and Nemrik 9. Only one has a direct date, and the two early contextual ranges at Nemrik 9 span 1,500 years each.

Of 8,577 scored pairs from different sites, 8,158 had disjoint date ranges. We used the full reported burial ranges to identify 419 pairs that could be contemporary. Nine of those were from sites less than 10 km apart. Of the remaining 410, the archive labels both dates as direct for 137 pairs, including 132 without a dating warning. Overlap can arise from a broad archaeological range or a date assigned from a relative. The genetic scores use neither dates nor distance. The [site table](outputs/sites.tsv), [country comparisons](outputs/regions.tsv) and [individual date gaps](outputs/geography.tsv) show how these counts arise.

We also compared people with overlapping dates in the neighboring studies, excluding chromosome 18 because of its role in earlier searches. The [comparison](outputs/neighbors.tsv) included 578 pairs with the Bronze Age Levant, 219 with the historical Levant and 649 with [Lake Sevan](../14_south_caucasus/lake_sevan/README.md). None qualified. The same analysis recovered 15 of 16 controls from the neighboring studies, 13 with reproducible segments. No membership or link changed in either earlier network.

The [wider Eastern Mediterranean comparison](mediterranean/README.md) scored 2,286 pairs with overlapping dates and 185 Levantine pairs whose burial ranges were 1–50 years apart. None qualified. Both genetic backgrounds recovered all 11 first-degree controls and seven of them with reproducible segments.

## What a fourth person added at Zaflah

In Supplementary Note 10, [Sirak and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC11009077/) identify I20694 as father of I20695, who fathered I20691. The same rock cavity, F, also contained I20693, a daughter of I20694. We supplied the parent–child connections to [Genetic Kinship](https://github.com/dgoldman0/genetic-network-discovery/tree/08acf8cfe1549621cd51083ccb2c7f06ab7cd3c0/genetic_kinship) without their directions or the relationship labels for the people two steps apart. The model compared possible family structures using the genetic observations directly.

| People in the comparison | Preferred relationship between I20694 and I20691 | Lead over the next model, all markers | Lead on transversions |
|---|---|---:|---:|
| I20694, I20695 and I20691 | Half siblings | 0.69 | 0.63 |
| The same three plus I20693 | Grandparent and grandchild | 35.99 | 20.18 |

The margins are differences in natural log likelihood. With three people both explanations fall within the two-unit margin retained for review. Removing chromosome 2 even reverses their order on the all-marker map. The fourth person's DNA also constrains how I20695 fits into the family. The model favors full siblings for I20693 and I20695 with either three or four people. With all four it favors the published grandparent relationship on both marker sets after [every single-chromosome omission](outputs/omissions.tsv).

This result depends on the reference sample. Excluding the extended family left ten island representatives. Adding four from Bahrain provided only one eligible marker overall and no usable transversions, the class of changes less susceptible to common ancient DNA damage. Adding 22 historical Levantine representatives provided 28,441 spaced markers overall and 12,037 on the separately selected transversion map. The [fits](outputs/path.tsv) test recovery of a published interpretation conditional on the assumed parent–child links, simple family structures and borrowed allele frequencies. They reuse the family's DNA and cannot independently validate the pedigree.

## What the network suggests for review

The [interval search](outputs/reach.tsv) follows equal or earlier mean burial dates and requires at least four centimorgans of common interval along a path. Nine starting people can reach another person. The largest reach is six from I20694, all at Zaflah. Burial dates determine search order. They give no direction of descent.

The toolkit also asks about two people linked to the same third person. Its [19 questions from measured links](outputs/endpoints.tsv) include 12 endpoint pairs already in the register. Five of the 19 pass the genome-wide screen and none has a reproducible segment as a pair. In the only question with overlapping intervals, I20692 and I20708 each match I20694 over the same 9.71 centimorgans on chromosome 1. The publication places the two endpoints in the third- to fourth-degree range. Their own comparison falls below our threshold, and the direct burial dates of I20692 and I20694 are at least 122 years apart. The overlap alone cannot establish that all three shared the same inherited copy.

Including the [recorded family evidence](outputs/evidence.jsonl) produces 69 questions about 46 distinct endpoint pairs. None adds a genome-wide lead. Allowing unlisted pairs with reproducible segments and genome-wide support leaves the [measured network](outputs/network.tsv) unchanged.

## Lower coverage and identity checks

Of 15 additional profiles, 14 entered the supplementary fit. The archive labels BOE001 and BOE002 as first-degree relatives, yet their mismatch rates were unusually low on all 22 autosomes and their archive dates are at least 241 years apart. The [source records](DESIGN.md#identity-review-after-the-22-chromosome-check-and-before-kinship-scoring) leave their identity unresolved. We withheld all 151 comparisons involving BOE002 and three other pairs with observations on only 21 autosomes. In the main sample we kept two [documented twins](https://pmc.ncbi.nlm.nih.gov/articles/PMC12075576/) as distinct people and withheld their mutual comparison.

The [supplementary screen](outputs/lower.tsv) scored 1,503 of 2,160 planned pairs. After the 154 identity holds, 503 pairs had too few shared markers. Four genome-wide leads remained, all within sites and all without reproducible segments. One reproduces the reported relationship between I20721 and I21117 at Sayiher Di Hadiboh. The other three motivated the [Hajji Firuz comparison](hajji_firuz/README.md).

The [registered design](DESIGN.md), [results by comparison group](outputs/summary.tsv) and [reproduction guide](REPRODUCE.md) document the thresholds, controls, source checks and repeat calculations.
