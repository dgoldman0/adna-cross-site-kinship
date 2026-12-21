# Kinship across the eastern Mediterranean

The [Mediterranean network investigation](network/README.md) follows four searches that repeatedly led to one family at Qornet ed-Deir in Lebanon. The [Bronze Age Levant study](levant/bronze_age/README.md) added 68 people at eight sites to a separate comparison panel. None of the 816 comparisons with the original 12 profiles yielded a family lead. There is a weak resemblance between the earlier sample and the three starting people whose first choices came from Qornet. The most promising additional family comparison involves two people at Baq’ah in Jordan.

The [Iron Age extension](levant/iron_age/README.md) adds three people at Ashkelon, one at Megiddo and one at Abel-Beth-Maacah. The [85-person network](levant/iron_age/outputs/mediterranean.jsonl) retains all five previously linked pairs. No new comparison met the kinship threshold.

## Regional inventory

Two men buried about 245 km apart at Gardun and Ščitarjevo in present-day Croatia are the first pair to check. Their radiocarbon ranges overlap in the sixth century CE. An earlier scan using one observed allele per person at each marker found a possible shared stretch of 30.5 centimorgans (cM). That gives us a place to look for a family connection across settlements. How often comparable people share such a stretch remains open.

The original inventory brought together earlier public results without scoring new genomes. Its [review list](outputs/leads.tsv) distinguishes preliminary matches from cases already examined in the original sequencing reads.

## Where the search reached

| Region | People, 1–1850 CE | Settlements | People, 1000–1850 CE | Settlements in that period |
|---|---:|---:|---:|---:|
| [Balkans](balkans/README.md) | 235 | 45 | 36 | 14 |
| [Anatolia](anatolia/README.md) | 90 | 17 | 41 | 9 |
| [Levant](levant/README.md) | 26 | 8 | 12 | 3 |
| Total | 351 | 70 | 89 | 26 |

The [roster](outputs/people.tsv) groups burial grounds by settlement and uses the archive mean date for counting. A pair belongs to the band of its earlier member. Each person can therefore be compared with others in the same period and with people from later periods. The full date ranges matter when interpreting a particular result.

| Earlier mean date | Pairs scored across the genome | Regional segment test | Croatian single-allele scan only | Neither segment test |
|---|---:|---:|---:|---:|
| 1000–1850 CE | 3,828 | 3,828 | 0 | 0 |
| 501–999 CE | 11,049 | 13 | 462 | 10,574 |
| 1–500 CE | 45,750 | 16 | 525 | 45,209 |

The [counts](outputs/coverage.tsv) include only pairs drawn from the three regions. A pair tested both ways appears in the regional column. The late search tested all 3,607 eligible pairs between settlements and 221 within settlements. None of the 3,607 produced a recurrent interval. Most earlier pairs received only the initial genome-wide comparison. This difference in coverage limits comparisons across periods.

Among 900 [Croatian reference comparisons](outputs/croatia.tsv) between settlements, 25 had at least one candidate stretch of 8 cM or more. Sixteen reached 12 cM. The regional method required agreement across marker sets and repeated selections.

In a separate comparison within the Sveta Ana cemetery, both methods found sharing between two women whom the first genome-wide filter missed. That case motivates extending direct segment testing to the earlier periods.

## Evidence and next comparisons

The [design](DESIGN.md) separates the known results from the proposed tests. The [Balkan review](balkans/README.md) covers the Croatian leads and the inconclusive comparison at Barç. [Anatolia](anatolia/README.md) and the [Levant](levant/README.md) supply documented relatives that help measure losses during screening. At Tell Qarassa North, the reads support local similarity on chromosome 9. How recently those two people shared ancestors remains unresolved.

The [source manifest](outputs/inputs.tsv) identifies the public tables and upstream data. The earlier [historical survey](https://github.com/dgoldman0/jewish-genetics/tree/7ccc03adbcd5c20d58b0d4dd5d3339169df1ca5b/eastern_mediterranean/02_historical_search) and [read checks](https://github.com/dgoldman0/jewish-genetics/tree/7ccc03adbcd5c20d58b0d4dd5d3339169df1ca5b/eastern_mediterranean/03_interval_validation) preserve the original analyses. This inventory follows general kinship between burials. Community affiliation and transmission through a wider network require separate evidence.

## Reproducing the inventory

Run `python3 -B verify.py` from this folder with Python 3.11 or later. The offline check uses the standard library and the six deposited tables. To compare all six byte for byte with a fresh extract, set `SURVEY` to a Git checkout containing the public survey revision above and run the first command below. The second command exports the same records to a new or empty directory.

```sh
python3 -B verify.py --source "$SURVEY"
python3 -B inventory.py --source "$SURVEY" --out work/inventory
```

Both commands read the pinned Git objects, independent of the checkout's active branch. They require no genotype files or sequencing alignments.
