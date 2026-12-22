# Study 34 — Roman and Late Antique Italy Cross-Site Kinship and Alpine Bridge (`34_roman_italy/`)

![Study 34 Roman and Late Antique Italy summary](figures/roman_italy_summary.png)

## Overview

Study 34 extends the public Mediterranean paleogenomic corridor from Roman and Visigothic Iberia (`32_roman_iberia/`) eastward across Roman, Late Antique, and Early Medieval Italy (`200 BCE–1000 CE`) using public `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`, `2M` compatibility panel). Across `189` passing, non-damage-restricted Italian burials (`187` focal + `2` `med_anchor` individuals already present in the live `mediterranean` regional panel, spanning `43` localities across peninsular Italy, Sicily, and Sardinia), `36` contemporaneous Roman and Early Medieval Gaul (`France`) burials, and `40` Mediterranean background genomes (`24` Roman/Byzantine western Anatolians and `16` Iron Age Iberians), the study evaluates `34,893` scored pairs (`main`) and `17,736` Italy-only pairs (`focal_only`) under the `03_adaptive_kinship` and `Genetic Kinship 0.2.1` pipelines.

**Headline findings:**

- **Zero hidden duplicate skeletons and zero cross-site or trans-Alpine close-kinship triggers:** The `22`-autosome identity audit logs `0` held pairs across all `265` single-allele individuals. No pair `>= 10 km` apart within Italy, between Italy and the `36`-genome Roman/Early Medieval Gaul bridge, or linking the `2` `med_anchor` burials (`R68.SG` at ANAS necropolis; `VEN015.AG` at Venosa) to any focal Italian burial triggers on the adaptive screen or passes cross-site distant review (`z >= 3.5`, `z_tv >= 2.0`).
- **Control recovery and clean ref/alt gating:** In `main` (`focal_only`), `24/25` (`24/25`) documented `AADR v66.p1` Italian relative pairs trigger on the ordinary screen (`ratio <= 0.95`, `z >= 4.43`, `z_tv >= 2.0`), and `22/25` pass all stability (`>= 11/20` forward and reverse votes), both-allele window balance, and chronological gates for `panel.jsonl` export. The `25`th documented pair (`CL145 × CL92` at Collegno, `ratio = 0.9564`, `z = 6.57`, `z_tv = 5.36`, `18/20` votes) is recovered in scoped distant review (`26.92 cM` 4-way pHMM, `pedigree_model` `463.0 cM` all / `304.5 cM` TV, `Genetic Kinship` `LLR = +94.18` all / `+42.28` TV). The sole unannotated ordinary trigger (`CL93 × CL97`, `overlap = 40,551`, `z = 5.60`, `z_tv = 3.63`, `13/13` votes in `main`, `7/7` in `focal_only`) fails the ref/alt window balance gate (`r11 = -7.44`, `both_alleles_excess = 0`) and is excluded from `panel.jsonl`.
- **Unannotated Sardinian triangle closure (`Sant'Imbenia`, `IT_C05`):** `AADR v66.p1` records `R11833 × R11836` (`2.5d`) and `R11834 × R11836` (`2.5d`) among three Roman-period females from Sant'Imbenia, Sardinia (`129–378 CE`), leaving `R11833 × R11834` unannotated. Scoped distant review recovers `R11833 × R11834` across `334,524` SNPs (`z = 5.58`, `z_tv = 4.55`) with a `44.83 cM` 4-way pHMM interval (`chr3:134.73–179.56`), `pedigree_model` `270.0 cM` (all) / `177.0 cM` (TV), `Genetic Kinship` `onlyAB_4` `LLR = +57.26` (all) / `+26.05` (TV), `22/22` LOCO replication on both marker sets, and `5/6` substitution classes balanced on both alleles. Unordered `152`-history trio fitting (`R11833, R11834, R11836`) favors `R11836` as the sole central hub within `2` log-likelihood units (`R11836:branches_3_2`, gain over best single pair `+146.39` all / `+91.57` TV).
- **Re-bridging the `10`-person Lombard-era Collegno kindred (`IT_C01`):** While `AADR v66.p1` annotates pairwise `1st–2.5d` edges within two separate `5`-person Collegno sub-branches (`CL102/CL87/CL83/CL84/CL97` and `CL151/CL145/CL146/CL93/CL92`, consistent with the extended kindred described in Amorim et al. 2018), Study 34's scoped distant review independently bridges both halves across `7` unannotated high-coverage cross-branch pairs—led by `CL145 × CL84` (`24.48 cM` 4-way pHMM, `6/6` substitution classes balanced, `GK LLR = +48.30 / +41.79`, `22/22` LOCO), `CL145 × CL83` (`14.98 cM` 4-way, `22/22` LOCO), and `CL83 × CL93` (`13.82 cM` 4-way, `22/22` LOCO). Joint unordered trio fitting on `(CL145, CL84, CL87)` centers `CL84` with transversion support for `CL84:separate_3_1` (`gain = +21.99` TV), indicating that `CL84` shares with `CL145` on the parental chromosome opposite its mother `CL87` (while carrying `Y = R-U198`, distinct from the `R-S17624` paternal line of `CL92/CL93/CL145/CL146`, pointing to an intervening female link through `CL84`'s father's side).
- **Cross-panel lineages (`10`-panel release `5baabc16...`):** Against `1,447` registry people, the `187` focal Italian burials yield `4,370` retained uniparental branch matches (`4,329` within `180` years; `360` exact within `180` years, including `62` exact Y-branch matches). Specific non-basal exact matches (`<= 180` years) link Imperial/Late Antique Italy to Roman Iberia (`R73.SG` at ANAS necropolis ↔ three Lucena Cortijo Coracho burials on `mtDNA J2a1a1a`; `R104.SG` at Crypta Balbi ↔ `I13573.AG` at Girona/Pla de l'Horta on `Y I-L160`; `R134.SG` ↔ `I13571.AG` on `mtDNA K1a4c1`), Dalmatia (`R116.SG` ↔ `I34294.TW` Hvar-Radošević on `Y J-Z631`), Gaul (`R1291.SG` ↔ `R11557.SG` Pons Saravi-Marxberg on `Y I-Y38933`), and northern Europe (`CL38.AG` ↔ `IND009.AG` Alt-Inden on `Y E-BY3880`; `CL63.AG` ↔ `VK492.SG` Salme on `Y I-L121`). These uniparental matches indicate shared broad paternal or maternal ancestry rather than close autosomal relatedness.

## Cohort & Fit Summary

| Fit | Total people | Focal Italy | Focal triggered | Focal reproducible | Focal cross-site (`>= 10 km`) | Focal archive controls triggered | Exported `panel.jsonl` links |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `main` (Italy + Gaul + Med refs) | 265 | 187 | 25 | 23 | 0 | 24/25 | 22 |
| `focal_only` (Italy only, incl. `2` `med_anchor`) | 189 | 187 | 26 | 22 | 0 | 24/25 | — |

Group composition in `outputs/people.tsv`: `187` `focal` Italy, `2` `med_anchor` Italy (`R68.SG`, `VEN015.AG`), `36` `ref_gaul` (`France`, `200 BCE–1000 CE`), `24` `ref_west_anatolia`, and `16` `ref_iberia_ia` (`48` non-qualifying rows logged in `outputs/excluded.tsv`).

## Positive Distant-Kinship Pairs (`9/15` Nominated)

| Pair | Site | Status in `AADR` | Overlap SNPs | `z` / `z_tv` | 4-way pHMM longest (cM) | `pedigree_model` all / TV `total12` (cM) | `GK` best all / TV (`LLR`) | LOCO (`all`/`tv`) |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: |
| `R11833 × R11834` | Sant'Imbenia | Unannotated | 334,524 | 5.58 / 4.55 | **44.83** | 270.0 / 177.0 | `onlyAB_4` (+57.26) / `onlyAB_4` (+26.05) | 22/22 |
| `CL145 × CL92` | Collegno | Recorded (`2.5d`) | 357,651 | 6.57 / 5.36 | **26.92** | 463.0 / 304.5 | `onlyAB_4` (+94.18) / `onlyAB_3` (+42.28) | 8/17 |
| `CL145 × CL84` | Collegno | Unannotated | 383,221 | 5.19 / 4.41 | **24.48** | 161.0 / 168.0 | `onlyAB_4` (+48.30) / `onlyAB_4` (+41.79) | 22/22 |
| `CL145 × CL83` | Collegno | Unannotated | 326,294 | 3.55 / 2.67 | **14.98** | 140.5 / 125.5 | `onlyAB_4` (+25.43) / `onlyAB_4` (+18.42) | 22/22 |
| `CL83 × CL93` | Collegno | Unannotated | 310,444 | 4.64 / 3.43 | **13.82** | 187.5 / 162.5 | `onlyAB_4` (+45.20) / `onlyAB_4` (+21.98) | 22/22 |
| `CL146 × CL83` | Collegno | Unannotated | 331,086 | 3.61 / 3.21 | 0.00 | 118.0 / 87.0 | `onlyAB_4` (+36.03) / `onlyAB_4` (+12.77) | 22/22 |
| `CL146 × CL84` | Collegno | Unannotated | 388,807 | 3.93 / 3.21 | 0.00 | 117.0 / 125.5 | `onlyAB_4` (+34.23) / `onlyAB_4` (+20.99) | 22/22 |
| `CL145 × CL97` | Collegno | Unannotated | 42,641 | 4.81 / 3.55 | 0.00 | 90.0 / 0.0 | `onlyAB_3` (+28.07) / `onlyAB_3` (+10.43) | 16/22 |
| `CL84 × CL93` | Collegno | Unannotated | 364,976 | 4.79 / 3.86 | 0.00 | 176.5 / 111.5 | `onlyAB_4` (+27.00) / `onlyAB_4` (+19.97) | 22/22 |

The remaining `6` nominated Collegno open-triangle pairs (`CL92 × CL97`, `CL151 × CL93`, `CL102 × CL97`, `CL146 × CL97`, `CL151 × CL92`, `CL87 × CL97`) have `0.0 cM` 4-way pHMM overlap and low or null transversion LLR (`<= 6.58`).

## Key Resolved Unordered Joint Trios (`outputs/trios.tsv`)

| Cluster | Trio | Peak LLR (all / TV) | Gain over single pair (all / TV) | Top model(s) (all / TV) | Centres within `2` LL (all / TV) |
| --- | --- | ---: | ---: | --- | --- |
| `IT_C05` (Sant'Imbenia) | `R11833, R11834, R11836` | 345.29 / 214.31 | +146.39 / +91.57 | `R11836:branches_3_2` / `R11836:branches_3_2` | `R11836` / `R11836` |
| `IT_C02` (Collegno) | `CL47, CL53, CL57` | 592.16 / 337.55 | +189.38 / +100.26 | `CL53:branches_2_2` / `CL53:branches_2_2` | `CL53` / `CL53` |
| `IT_C01` (Collegno) | `CL145, CL84, CL87` | 852.28 / 502.82 | +23.29 / +21.99 | `CL84:descent_3_1,reverse_3_1` / `CL84:separate_3_1` | `CL84` / `CL84` |
| `IT_C01` (Collegno) | `CL145, CL84, CL93` | 344.38 / 195.69 | +32.55 / +36.85 | `CL145:descent_3_2,reverse_3_2` / `CL145:descent_3_2,reverse_3_2` | `CL145,CL93` / `CL145` |

## Reproducibility & Offline Verification

- **Design & provenance:** `DESIGN.md`, `outputs/inputs.tsv`, `outputs/lineage_inputs.tsv`
- **Scripts:** `cohort.py`, `score.py`, `lineages.py`, `make_figure.py`, `verify.py`
- **Registry export:** `outputs/panel.jsonl` (`187` focal people, `22` links, digest `42516644aa58eba27fcbc36c55745c29244cdc6f233cb68b480033a6be9bdefa`), `outputs/evidence.jsonl` (`187` births, `25` arms), and `outputs/trees.tsv` (`2,601` nodes extending `32_roman_iberia/outputs/trees.tsv`)
- **Offline verification:** `python3 -B 34_roman_italy/verify.py --builder <path-to-genetic-network-discovery>`
