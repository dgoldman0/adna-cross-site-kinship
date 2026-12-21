# The Bronze Age Levant and the Mediterranean network

Adding **68 people from eight sites** left the four original searches without a supported family connection to the Levant. The three people whose earlier searches led to Qornet ed-Deir in Lebanon do show a small excess of allele sharing with the Bronze Age sample relative to their peers. Its magnitude is uncertain. The clearest additional family lead concerns two people buried at Baq’ah in Jordan.

[Study design](DESIGN.md) · [Pair counts](outputs/summary.tsv) · [Family comparisons](outputs/families.tsv) · [80-person panel](outputs/panel.jsonl) · [Reproduction](REPRODUCE.md)

## What changed for the original twelve people?

The original [Mediterranean panel](../../network/README.md) contains four starting burials, their highest-ranked comparisons and other people who appeared in several searches. Only QED-2 and QED-7, the two relatives at Qornet ed-Deir, had a measured family connection. We estimated the genetic background first with 356 historical people and then with the 68 earlier people included. The 356 comprise the 351 people in the regional inventory and five additional profiles from the panel.

In both fits, **only the Qornet pair qualified among the 66 original comparisons**. Both Hvar control pairs outside the panel also retained reproducible segments. None of the eight comparisons between the starts and the two Qornet relatives passed. All 816 comparisons of earlier people with the original twelve were measurable. None produced a genome-wide lead or a reproducible segment. Even the closest archive date ranges in those 816 comparisons were 632 years apart. For the four starts the minimum gap was 1,412 years.

| Comparison | Possible pairs | Scored | Genome-wide leads | Leads with reproducible segments |
|---|---:|---:|---:|---:|
| Bronze Age people against all 356 historical people | 24,208 | 23,873 | 0 | 0 |
| Of those, against the 12 original profiles | 816 | 816 | 0 | 0 |
| Of those 24,208, against the 26 historical Levantines | 1,768 | 1,768 | 0 | 0 |
| Between Bronze Age sites, local fit | 1,743 | 1,736 | 0 | 0 |
| Within Bronze Age sites, local fit | 535 | 535 | 8 | 6 |
| Within Bronze Age sites, pooled fit | 535 | 535 | 12 | 10 |

Rows overlap. Among the mixed-period comparisons, 267 pairs lacked sufficient jointly observed markers and 68 involved a damage-restricted assay. The local fit uses only the 68 Bronze Age people. The pooled fit uses all 424. No cross-site lead emerged among the 1,738 Bronze Age pairs scored across sites in the pooled fit either. In the local fit, 751 of 754 comparisons at least 10 km apart with overlapping date ranges could be scored. Only 45 pairs had direct dates for both people. The results place little constraint on distant ancestry or unsampled connections.

The [comparison with the Middle East](../../../20_middle_east/mediterranean/README.md) also tested 578 Bronze Age pairs with overlapping dates and 120 with burial ranges 1–50 years apart. None produced a genome-wide lead.

## A weak resemblance beyond the Lebanese family

Dobrić, Venosa and İznik had each ranked a member of the Qornet family first in the [earlier searches](../../network/outputs/first.tsv). All three show more allele sharing with the Bronze Age sample relative to a fixed Balkan reference than their six previously matched peers do. Zeytinliada, whose first choice was at Osijek, shows the opposite sign. These directions persist on transversions, the marker subset less susceptible to common ancient DNA damage. The Qornet relatives themselves change sign when compared as one family with five other Lebanese people from 1–700 CE.

![Allele-sharing differences and two standard errors for each comparison](figures/contrasts.svg)

The [individual comparisons](outputs/effects.tsv) all lie within two chromosome jackknife standard errors of zero. After seeing the directions, we calculated an [exploratory mean](outputs/combined.tsv) for the three whose earlier searches pointed to Qornet. Their mean excess is 0.000087 with a standard error of 0.000047 across all markers and 0.000111 with a standard error of 0.000057 on transversions. Omitting any one earlier site, starting person or chromosome leaves this mean positive in both calculations. The corresponding averages across **all four** are 0.000052 and 0.000060, only 1.18 and 0.93 standard errors above zero.

The values are averages of products of allele-frequency differences. We weighted the eight earlier sites equally, using 61 people after counting each recorded family once, and used 211 separate Balkan references. The two Marmara starts share their six peers. The two marker sets overlap, and the three-person average was selected after inspection. Broader regional ancestry could contribute to the earlier rankings. These comparisons establish neither a specific family connection nor an ancestry percentage. The [question about other Lebanese families of the same period](../../network/DESIGN.md) remains open.

## Two pairs warrant a closer look

The local fit recovered **six of eight published pairs**, including all four sibling pairs. Four of the six also had a reproducible segment. The pooled fit recovered seven published pairs, five with reproducible segments. That variation matters for interpreting both the unrecorded relationships and the absence of cross-site leads.

Two further pairs passed both the genome-wide and segment requirements in both fits. [Table S1 of Agranat-Tamir et al.](https://ars.els-cdn.com/content/image/1-s2.0-S0092867420304876-mmc2.xlsx) lists no family for these four individuals. The [source cross-check](outputs/publication.tsv) matches the library identifiers, reported sex and mitochondrial assignments. The [identity screen](outputs/identity.tsv) covered all 22 autosomes for both pairs. We retain both for review without assigning a degree or claiming priority.

* **Baq’ah, I6566 and I6570.** This man and woman have the same archaeological range of 1550–1150 BCE. Their dates permit contemporaneity but span four centuries. The same 12-centimorgan windows on chromosomes 1, 2 and 9 recurred in all 20 marker selections in both fits. On chromosome 10 a fourth window recurred in 12 of 20 in each fit. The archive passes I6566 with a contamination warning. The two labels in I6570’s skeletal code differ in their numbering. These details and possible sharing across the cemetery warrant review before any pedigree assignment.
* **Tel Megiddo, I10264 and I2198.** One window on chromosome 17 recurred in all 20 selections in both fits. The directly dated ranges of 1881–1697 and 1506–1431 BCE leave at least 191 years between the burials. The two men share a broad paternal lineage, J-P58, and have different mitochondrial assignments. The time gap and concentration of the repeatable signal on one chromosome make a close family interpretation difficult.

After scoring, we [checked whether the same windows repeated in both fits](outputs/common_windows.tsv). The fits reuse the Bronze Age people and many of the same markers. Agreement shows how sensitive the results are to the reference sample. Three other Baq’ah pairs qualified only in the pooled fit. I3703 with I6567 and I6459 with I6566 had recurrent intervals locally but missed the genome-wide mismatch cutoff. I3987 with I6460 also failed the local allele check. The [pair ledger](outputs/families.tsv) keeps these distinctions.

## What the three-person calculation adds

The [published family table](https://doi.org/10.1016/j.cell.2020.04.024) identifies I6461 and I3707 as siblings at Baq’ah and reports a second- or third-degree relationship between I3707 and I3985. It gives no degree for I6461 with I3985. The network toolkit returned that missing comparison as its [one suggestion](outputs/suggestions.tsv) using the recorded relationships. In the local fit, both comparisons with I3985 failed the allele check. In the pooled fit, only the published comparison passed the genome-wide screen. The brother’s comparison with I3985 had a reproducible segment there but still missed the 5% mismatch deficit.

The joint calculation favors histories in which **I3985 is related to both siblings**. Of [14 histories](outputs/models.tsv), the two leading ones place him either as their parent’s half brother or as their half sibling’s son. The first leads by 0.04 natural log units on all markers, the second by 0.21 on transversions. The order changes when individual chromosomes are omitted. A first cousin also falls within the two-unit review margin on all markers. These leading alternatives imply third-degree kinship. The calculation cannot securely distinguish the generations or establish an exact pedigree.

The joint fit used 60 other Bronze Age representatives and two independently spaced maps of 38,325 markers and 22,869 transversions. It reuses observations from the pairwise screen. The possible histories assume independent founders and do not model every relationship within the cemetery. The [chromosome omissions](outputs/omissions.tsv) measure sensitivity within those assumptions.

## What the comparison panel contains

The [80-person panel](outputs/panel.jsonl) preserves the original 12 profiles, four starting roles and 17 Qornet intervals. It adds the 68 earlier profiles and one representative 12-centimorgan window for each of four published pairs that passed the local tests, including the chromosome omission check. There are five linked pairs in total. The [separate evidence file](outputs/evidence.jsonl) records all eight published Bronze Age comparisons and the Qornet pair. A recorded relationship can therefore inform a three-person question even if its segment evidence is insufficient for a network path. [None of the four starts reaches another profile](outputs/reach.tsv) in either panel. The comparison leaves the original release unchanged.

## Sample and sensitivity

[Public archive version 66.p1](https://doi.org/10.7910/DVN/FFIDCW) contains 97 assays for 95 Master IDs in the selected countries and mean-date window of 2000–1200 BCE. We [excluded 29 assays](outputs/excluded.tsv), 14 for assessment, 14 for coverage and one restricted to damaged molecules. The [selected roster](outputs/people.tsv) includes 21 directly dated individuals. Only 50 of the 68 have their complete date ranges inside the window.

| Site | People | Directly dated | Representatives in the allele comparison |
|---|---:|---:|---:|
| Tel Megiddo, Israel | 25 | 7 | 21 |
| Baq’ah, Jordan | 20 | 7 | 17 |
| Ebla / Tell Mardikh, Syria | 7 | 1 | 7 |
| Ashkelon, Israel | 6 | 5 | 6 |
| Hazor, Israel | 3 | 0 | 3 |
| Yehud, Israel | 3 | 0 | 3 |
| College Site, Sidon, Lebanon | 3 | 0 | 3 |
| Tel Shadud, Israel | 1 | 1 | 1 |

Chromosome 18 informed the original selection and contributes only to the identity audit. One comparison between historical Balkan references, I15498 and I15550, lacked calls on one chromosome and remains withheld. That pair falls outside the target comparisons. The [registered rules](DESIGN.md) preserve genome-wide leads without reproducible segments. The [review table](outputs/review.tsv) also includes recorded controls, weaker comparisons and contrary allele evidence.
