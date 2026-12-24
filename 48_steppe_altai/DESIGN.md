# Study 48 Pre-Registration: Joint Iron Age & Early Migration Eurasian Steppe, Altai & Tian Shan (`48_steppe_altai`)

**Directory:** `48_steppe_altai/`
**Date frozen:** `2026-12-23` (prior to autosomal scoring)
**Public genotype archive:** `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`, read-only `2M` matrix)
**Registry ownership pin:** `genetic-networks` immutable 19-panel release `cd1cc150202b1515f8860c976a29541755f3b283436b996a08c0a5ac684f043a`
**Toolkit pin:** `Genetic Network Discovery` (`0637720`)

---

## 1. Motivation & Scope

Study 46's full 19-panel sweep uncovered two cross-border, cross-panel, cross-publication Iron Age Steppe kinship bridges—Karaganda Tasmola (`iron_age_kazakhstan`) × Eminhuojierte (`xinjiang`) across `713–735 km` (`Y = R-YP1548`) and Chaganguole (`xinjiang`) × Tsagaan-Uul Pazyryk (`xiongnu_mongolia`) across `302 km` (`mt = H5a1`)—while highlighting a `~285`-genome unowned belt immediately surrounding those three panels across the Russian Altai/Tuva/Minusinsk/Urals/West Siberia, Kyrgyzstan Tian Shan, Uzbekistan/Tajikistan/Turkmenistan Oxus corridor, and remaining unowned Iron Age/Early Migration Kazakhstan, Mongolia, and Xinjiang burials.

Study 48 screens this entire unowned Steppe/Altai/Tian Shan belt (`1200 BCE – 600 CE`) **jointly alongside all `~315` already-owned profiles from `iron_age_kazakhstan`, `xiongnu_mongolia`, and `xinjiang` as read-only seam anchors (`~600` genomes, `~180,000` scored pairs)** in order to:
1. Build a standalone, disjoint portable kinship panel (`outputs/panel.jsonl`) for the `~285` newly screened Steppe/Altai/Tian Shan burials;
2. Directly test whether any Russian Altai/Tuva/Pazyryk, Minusinsk Tagar, Kyrgyz Tian Shan Saka/Wusun, Uzbek Kushan/Kangju, Kazakh Berel/Konyrtobe, Mongolian Ulaangom/Shunkhlai, or Xinjiang Shirenzigou burial connects biologically into our existing Steppe families or Study 46's two cross-border bridges;
3. Audit cross-publication duplicate skeletons across overlapping Steppe papers (*Damgaard 2018*, *Järve 2019*, *Jeong 2020*, *Gnecchi-Ruscone 2021 & 2025*, *Wang 2021*, *Kumar 2021 & 2022*, *Gyuris 2025*, *McColl 2025*, *Rymbekova 2025*).

---

## 2. Cohort Definition

1. **Focal cohort (`focal`, `>= 20,000` autosomal 1240k SNPs, `Pass` / `PROVISIONAL_PASS` / `MERGE_PASS`, non-damage-restricted primary assay per `Master ID`, mean date `-1200.0 <= CE <= 600.0`, disjoint from all `19` regional panels and active `jewish` roots/arms):**
   - **Russia Steppe, Urals, West Siberia, Altai, Tuva, Khakassia, Krasnoyarsk & Buryatia/Baikal:** `country == "Russia"` with `48.0 <= lon <= 145.0` (excluding European Russia `< 48°E` and Bering Strait Chukotka `lon < 0`).
   - **Tian Shan & Oxus Central Asia:** All eligible `Kyrgyzstan`, `Uzbekistan`, `Tajikistan`, and `Turkmenistan` burials.
   - **Remaining unowned core Steppe:** All unowned eligible `Kazakhstan` (`Berel`, `Zevakinskiy`, `Konyrtobe`, etc.), `Mongolia` (`Ulaangom`, `Shunkhlai`, etc.), and `Xinjiang` (`China` with `"xinjiang"` in locality or *Kumar 2022* / *Ning 2019* `Shirenzigou`).
2. **Read-only Steppe seam anchors (`steppe_seam_anchor`, `>= 10,000` SNPs):**
   - Every profile already owned by `iron_age_kazakhstan`, `xiongnu_mongolia`, or `xinjiang` in release `cd1cc150...` present in `AADR v66.p1`. Read-only for screening and cross-panel bridge logging (`outputs/seam_bridges.tsv`); never re-claimed into `48_steppe_altai/outputs/panel.jsonl`.

---

## 3. Pre-Registered Screening, Nearest-Ancestry Validation & Export Rules

1. **22-autosome duplicate-skeleton guard (`outputs/identity.tsv`):** Identical hold criteria across all `~180,000` pairs (both `focal × focal` and `focal × steppe_seam_anchor`).
2. **Primary adaptive screen (`03_adaptive_kinship`):** Full all-pairs 3-fold `cross_fit` + `regional_fit` (`r <= 0.95`, `z >= 4.43`, `z_tv >= 2.0`), empirical control recovery audit on all archive controls, `20`-seed forward/reverse stability across triggers, controls, and relaxed cross-site/cross-publication/seam leads (`z >= 3.5`, `z_tv >= 2.0`), plus dedicated `minus_tv_screen.tsv` auditing all untreated `ds.minus`/`ss.minus` libraries.
3. **Pair-specific 30-peer nearest-ancestry Stage-2 validation:** Because this cohort spans the full West–East Steppe ancestry cline (Urals Sarmatians to Altai Pazyryk to Baikal Xiongnu), every prioritized unannotated lead, every cross-site/cross-publication lead, and every `focal × steppe_seam_anchor` bridge is validated using **pair-specific `30` nearest-ancestry unrelated UDG-treated Steppe peers** (ranked in the cohort's 25-dimensional mismatch SVD embedding, excluding relatives of either endpoint or of each other), running:
   - Ungated 4-way pHMM (`>= 12 cM`), `pedigree_model` (`all_c10` / `tv_c6`), `Genetic Kinship` pairwise ladder (`all` & `tv`), 22-chromosome LOCO jackknife, `6`-class substitution audit,
   - **15-peer (`135`-interval: `30` `endpoint × peer` + `105` `peer × peer`) segment null checks** on every cross-site (`>= 10 km`) or cross-panel discovery (`outputs/cross_site_tracts.tsv`),
   - Unordered 152-history pedigree trios (`outputs/trios.tsv`).
4. **Standalone panel export & novelty rule:** Export disjoint `focal` owners to `outputs/panel.jsonl` (`min_cm="4"`, schema 1) + `outputs/evidence.jsonl` + `outputs/clusters.tsv`, log all cross-panel `focal × steppe_seam_anchor` discoveries separately in `outputs/seam_bridges.tsv`, and verify archive/publication novelty before claiming any new cross-site link.
