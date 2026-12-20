# Study 5 · Kinship in the Americas before and around European contact

Can we detect relatives buried in different places when the surviving dates and genetic coverage vary widely? The [public inventory](outputs/people.tsv) contains **1,014 people at 338 recorded localities**. Four separate rosters are ready for review. **No genotypes have been scored in this study.**

The strongest starting point is the **Caribbean in 1000–1491 CE**. Of 102 people whose entire reported ranges fall in that window, 87 have direct dates. They supply 1,176 pairs from different locality labels with overlapping direct dates. The [earlier island group](outputs/caribbean_400_999.tsv) adds two recorded family connections between localities for testing whether the method can recover them.

## Four proposed comparisons

| Roster | People | Locality labels | Directly dated people | Recorded pairs across labels / all recorded pairs | Pairs across labels | Of those, overlapping direct dates |
|---|---:|---:|---:|---:|---:|---:|
| [Caribbean, 400–999 CE](outputs/caribbean_400_999.tsv) | 35 | 14 | 30 | 2 / 7 | 521 | 141 |
| [Caribbean, 1000–1491 CE](outputs/caribbean_1000_1491.tsv) | 102 | 27 | 87 | 0 / 12 | 4,559 | 1,176 |
| [Santiago del Estero, Argentina, means in 1492–1700 CE](outputs/santiago_1492_1700.tsv) | 42 | 16 | 9 | 3 / 4 | 774 | 35 |
| [Early colonial Mexico, two burial contexts](outputs/mexico_colonial.tsv) | 13 | 2 | 5 | 0 / 0 | 30 | 5 |

The [comparison counts](outputs/panels.tsv) describe opportunities before checking marker overlap or confirming settlement boundaries. A locality is the archive's country and place label. The last column requires a direct date for each person and at least one calendar year in common. Relatives can live in different generations. Overlap alone cannot establish that they were contemporaries.

**Can the scanner tell how unusual a match is?** A [top 5% rank](../03_adaptive_kinship/BACKGROUND.md) requires at least 19 other pairs, each drawn from two different families with no family used twice. If every set of people connected by recorded relationships counts as one family, the most comparisons available to any pair would be **14** in the earlier Caribbean group, **45** in the later one, **18** in Santiago del Estero and **5** in Mexico. The scanner will infer its own families. Matching for genetic background and coverage can further reduce those numbers. All four groups can still contribute evidence about shared segments.

**Caribbean.** The larger group gives the best coverage of directly dated comparisons. Its 12 recorded pairs all come from within localities, and 11 have at least one contextual or family-based date. A rule requiring two direct dates would therefore discard most controls. [Fernandes and colleagues](https://doi.org/10.1038/s41586-020-03053-2) already tested relatives across sites and islands. Their Supplementary Table 5 and the published sharing analyses are essential when checking leads absent from the archive's family field.

**Santiago del Estero.** The four recorded pairs include three across localities. For each of the three, the archive used one person's date to estimate the other's. These pairs can test genetic recovery. Their dates cannot independently validate that recovery. Only 11 of the 42 ranges fall wholly in 1492–1700 CE. The [regional study](https://doi.org/10.1038/s41586-025-09731-3) and its supplementary data provide the starting point for reviewing local chronology and prior kinship calls.

**Mexico.** The two source studies identify early colonial contexts for ten people in [Campeche's parish cemetery](https://doi.org/10.15184/aqy.2022.79) and three from the [San José de los Naturales hospital in Mexico City](https://doi.org/10.1016/j.cub.2020.04.002). One hospital burial, SJN003, has a reported range of 1436–1472 CE. The authors discuss how a marine diet could make the radiocarbon date appear older. The roster retains the original dates and the burial context separately. The small group has no recorded family pair for measuring sensitivity.

## Coverage across the Americas

The [Allen Ancient DNA Resource](https://doi.org/10.7910/DVN/FFIDCW) release v66.p1 supplies the dates, assay descriptions and [family entries](outputs/relations.tsv). The inventory covers all eligible positive ages in the release, including earlier and later material outside the four rosters. The [country breakdown](outputs/coverage.tsv) uses archive mean dates. The table counts people once each.

| Burial region | Before 1 CE | 1–999 CE | 1000–1491 CE | 1492–1700 CE | After 1700 CE | Total |
|---|---:|---:|---:|---:|---:|---:|
| Canada, Greenland and USA | 57 | 40 | 64 | 16 | 27 | 204 |
| Mexico and Central America | 26 | 80 | 23 | 13 | 0 | 142 |
| Caribbean islands | 15 | 56 | 149 | 5 | 1 | 226 |
| South America | 124 | 97 | 146 | 61 | 14 | 442 |
| **Total** | **222** | **273** | **382** | **95** | **42** | **1,014** |

**1492–1700 CE is a planning window.** Of the 95 people with mean dates in it, 71 have ranges extending before 1492, one more has a range extending past 1700, and 23 have ranges entirely inside. Local histories and excavation records determine what evidence there is for contact or colonial rule. A burial location alone establishes neither community affiliation nor ancestry.

The archive lists 103 distinct pairs with both people in this inventory. Eight join different locality labels. The [design](DESIGN.md) separates control recovery, date conflicts, interval evidence and independent validation. It also specifies which comparisons can support a geographical claim.

## Reproduction

Run these commands from this directory with Python 3.10 or later. The offline check uses only the standard library and the ten deposited tables.

```sh
python3 -B verify.py
```

For a full replay, set `AADR` to the directory containing the two public files in the [input manifest](outputs/inputs.tsv). The first command checks their digests, rebuilds the tables in temporary storage and compares every byte. The second exports a copy to a new or empty directory.

```sh
python3 -B verify.py --source "$AADR"
python3 -B inventory.py --source "$AADR" --out work/inventory
```

The [assay ledger](outputs/assays.tsv) records exclusions and alternate representations. Each proposed roster carries one primary genetic identifier per person, the matching zero-based row in the public 2M index and the damage flag. The [adaptive method](../03_adaptive_kinship/METHOD.md) will also need the corresponding genotype rows and marker map before any scoring can begin.
