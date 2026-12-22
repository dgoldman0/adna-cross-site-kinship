# Roman and Byzantine Anatolia, Levant, and North Africa Kinship (`04_eastern_mediterranean/anatolia/`)

![Phase 3 Roman and Byzantine Anatolia, Levant, and North Africa summary](figures/roman_anatolia_summary.png)

## Overview

This study completes Phase 3 of the contiguous Roman and Late Antique Mediterranean corridor (`200 BCE–1000 CE`), connecting `04_eastern_mediterranean/balkans/` eastward across Roman and Byzantine Anatolia (`Turkey`, `62`), Roman and Byzantine Levant (`Lebanon`, `14`; `Syria`, `3`), and Roman North Africa (`Algeria`, `3`) using public `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`, `2M` compatibility panel). Across `82` passing, non-damage-restricted burials (`>= 50,000` autosomal `1240k` SNPs, `24` localities), split into `79` focal profiles plus `3` `med_anchor` profiles already owned by `mediterranean` (`NEV021.AG`, `QED-2.SG`, `QED-7.SG`), alongside `129` Mediterranean background genomes (`77` Bronze/Iron Age Levantine burials `>= 100k`, `36` Roman/Early Medieval Gaul, and `16` Iron Age Iberia), the study evaluates `22,118` scored pairs (`main`) and `3,320` internal pairs (`focal_only`) under `03_adaptive_kinship` and `Genetic Kinship 0.2.1`.

**Headline findings:**

- **Unannotated later-generation relative in the `Qornet ed-Deir` chamber tomb (`QED-2.SG × QED-4.SG`, Mount Lebanon):** `AADR v66.p1` and the live `mediterranean` panel record `QED-2.SG` (`M`, `250–416 calCE`, `Y = T-CTS9882`, `mt = T1`) and `QED-7.SG` (`F`, `246–405 calCE`, `mt = HV1b`) as `2.5d` relatives from the Roman-Byzantine built chamber tomb at Qornet ed-Deir (Haber et al. AJHG 2019/2020), leaving `QED-4.SG` (`F`, `433–641 calCE`, `mt = U3b`, `697,422` SNPs) unannotated. Scoped local distant review identifies `QED-2 × QED-4` across `330,743` overlapping SNPs with a **`38.21 cM` 4-way ungated Stage-2 pHMM interval** (`chr11:45.15–83.36`), **`6/6` substitution classes balanced on both alleles** (`ratio = 0.666–0.825`), `pedigree_model` `182.5 cM` (all) / `175.5 cM` (TV), `Genetic Kinship` `onlyAB_4` `LLR = +19.78` (all) / **`+23.16` (TV)**, and **`22/22` LOCO replication** on both marker sets. Unordered `152`-history trio fitting on `(QED-2, QED-4, QED-7)` centers `QED-2` across both marker sets (`centres_within_2ll = QED-2`, gain `+6.30` all / `+2.36` TV), consistent with `QED-4` representing a multi-generation descendant-era relative (`~150–250` years later) buried in the same Mount Lebanon family chamber tomb.
- **Zero identity holds, zero cross-site triggers, and full control recovery across fits:** The `22`-autosome identity audit logs `0` held pairs across all `211` single-allele individuals. Zero cross-site (`>= 10 km`) or missing-coordinate (`EphesosOctagonI.SG`) pairs trigger on the adaptive screen or pass distant review. Across the `6` focal documented `AADR` controls, `5/6` trigger in both `main` and `focal_only` (`I8366 × I8367`, `I20264 × I20265`, `I8366 × I8368`, `R12245 × R12246`, `I8367 × I8368`), with `3/6` passing `main` joint stability for `panel.jsonl` export (`I8366 × I8367`, `I20264 × I20265`, `I8366 × I8368`) and `R12245 × R12246` additionally passing `focal_only` stability (`17/17` votes, `both_alleles_excess = 1`). The `6`th focal control (`R12229 × R12233` at Ej-Jaouze Tombs, `r = 0.9564`, `18/18` votes in `main`, `19/19` in `focal_only`) is recovered in distant review (`34.13 cM` 4-way pHMM, `6/6` substitution classes balanced, `pm_all = 255.0 cM`, `pm_tv = 173.5 cM`, `GK LLR = +80.05 / +51.91`, `22/22` and `21/22` LOCO), alongside the `med_anchor` control `QED-2 × QED-7` (`20/20` votes).
- **Ancestry-sensitive TellQarassa trigger (`syr005.SG × syr013.SG`, Umayyad Syria):** Two late 7th–8th century individuals from `TellQarassa`, southern Syria (`665–768 calCE`, Srigyan et al. Commun Biol 2022; `111,082` overlapping SNPs; `AADR` unannotated) trigger genome-wide in both `main` (`r = 0.9375`, `z = 8.03`, `z_tv = 6.33`, `joint = 0`) and `focal_only` (`z = 8.65`, `z_tv = 6.74`, `20/20` votes on `chr9:76.74–88.74`, `both_alleles_excess = 1`, `pedigree_model all = 237.0 cM`, `tv = 0.0 cM`). Srigyan et al. (2022) noted that `syr005` and `syr013` share strongly Arabian-Peninsula/Bedouin-shifted ancestry relative to surrounding Roman/Byzantine Anatolian and Levantine groups without close first-degree kinship; adding `77` Bronze Age Levantine references in `main` drops `syr005 × syr013` to `joint = 0`, so it is conservatively excluded from `panel.jsonl` and retained as an ancestry-confounded research lead pending a larger Arabian-Peninsula reference panel.
- **Samantaş local distant nominations (`I20259 × I20320`, `I20265 × I20266`):** Two unannotated within-site pairs at Roman/Byzantine Samantaş (`Muğla`, Turkey) yield moderate genome-wide `Genetic Kinship` signals (`I20259 × I20320`: `GK LLR = +16.91 / +8.03`, `22/22` LOCO; `I20265 × I20266`: `GK LLR = +11.69 / +4.00`, `pm_all = 129.0 cM`) with `0.0 cM` 4-way pHMM overlap, consistent with distant relatedness or local community background sharing.
- **Cross-panel lineages (`12`-panel release `a5cd5236...`):** Against `1,765` registry people, the `79` focal profiles yield `1,653` retained uniparental branch matches (`1,646` within `180` years; `117` exact within `180` years, including `13` exact Y-branch matches). Exact Y-branch matches (`<= 180` years) trace shared Roman-era paternal clades across the entire corridor from Anatolia and Syria through the Balkans to Iberia (`J-BY94`: `I20139` Camandras-and-Dalagöz ↔ `I15529` Viminacium ↔ `I35943` Lucena; `J-Z2317`: `syr005` TellQarassa & `R3359` Tell Masaikh ↔ `I26749` Glina ↔ `I20278` Girona; `I-Y3120`: `I10430` Ilıpınar ↔ `I15541/I15542` Timacum-Minus; `E-V13`: `I8367` İznik-Basilica ↔ `I15553/I15525` Serbia). These represent shared broad clades rather than close autosomal kinship.

## Cohort & Fit Summary

| Fit | Total people | Focal East Med/NAfr | Focal triggered | Focal reproducible | Focal cross-site (`>= 10 km`) | Focal archive controls triggered | Exported `panel.jsonl` links |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `main` (+ Levant BA, Gaul, Iberia IA) | 211 | 79 | 6 | 3 | 0 | 5/6 | 3 |
| `focal_only` (East Med/NAfr incl. `3` anchors) | 82 | 79 | 6 | 5 | 0 | 5/6 | — |

## Audited Distant-Kinship Pairs (`4` Nominated)

| Pair | Site | Status in `AADR` | Overlap SNPs | `z` / `z_tv` | 4-way pHMM longest (cM) | `pm_all` / `pm_tv` `total12` (cM) | `GK` best all / TV (`LLR`) | LOCO (`all`/`tv`) |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: |
| `QED-2 × QED-4` | Qornet ed-Deir | **Unannotated** (`med_anchor` × focal) | 330,743 | 3.32 / 2.17 | **38.21** (`6/6` sub) | 182.5 / 175.5 | `onlyAB_4` (+19.78) / `onlyAB_4` (+23.16) | 22/22 |
| `R12229 × R12233` | Ej-Jaouze Tombs | Recorded (`2.5d`) | 188,372 | 6.12 / 4.35 | **34.13** (`6/6` sub) | 255.0 / 173.5 | `onlyAB_4` (+80.05) / `onlyAB_3` (+51.91) | 22/21 |
| `I20259 × I20320` | Samantaş | Unannotated | 135,019 | 4.28 / 2.23 | 0.00 | 43.0 / 0.0 | `onlyAB_4` (+16.91) / `onlyAB_4` (+8.03) | 22/22 |
| `I20265 × I20266` | Samantaş | Unannotated | 391,798 | 3.07 / 2.10 | 0.00 | 129.0 / 48.5 | `onlyAB_4` (+11.69) / `onlyAB_4` (+4.00) | NA/NA |

## Later-Period Notes Retained from Earlier Inventory

Two later-period Anatolian comparisons (`> 1000 CE`, outside this `-200..1000 CE` focal window) remain archived in `../outputs/`:

- **Çapalıbağ (`I20327, I20329, I20570`, `1450–1650 CE`):** Earlier regional comparisons showed `I20329 × I20570` retaining a common interval in `20/20` draws while `I20327 × I20329` (`r = 0.9553`) recovered `17/20` draws in a separate comparison and `20/20` in the wider panel, illustrating background sensitivity.
- **Kalehöyük (`MA2195`, `1400–1600 CE`) × Romania (`I10495`, `ASZK-1`):** Long chronological gaps and lack of recurrent intervals supported by both marker sets leave both as null background comparisons.

## Reproducibility & Offline Verification

- **Design & provenance:** `DESIGN.md`, `outputs/inputs.tsv`, `outputs/lineage_inputs.tsv`
- **Scripts:** `cohort.py`, `score.py`, `lineages.py`, `make_figure.py`, `verify.py`
- **Registry export:** `outputs/panel.jsonl` (`79` focal people, `3` links, digest `803451d3080c7d8c2e77a6a2d8959d4ea85b7626b257acdd412792dd52f870fb`), `outputs/evidence.jsonl` (`79` births, `6` arms), and `outputs/trees.tsv` (`2,803` nodes extending `04_eastern_mediterranean/balkans/outputs/trees.tsv`)
- **Offline verification:** `python3 -B 04_eastern_mediterranean/anatolia/verify.py --builder <path-to-genetic-network-discovery>`
