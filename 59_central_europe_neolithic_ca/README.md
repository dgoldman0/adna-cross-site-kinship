# Study 59 — Central Europe Neolithic & Copper Age Horizon (`59_central_europe_neolithic_ca`)

![Study 59 Summary](figures/study59_central_europe_neolithic_ca.png)

## Overview & Main Findings

Study 59 extends the Central European `canonical-registry-v1` sequence backward across the Holocene Mesolithic, Neolithic, and Copper Age (`10000–3021 BCE`, `central_europe_neolithic_ca`, `schema: 1`, `build: "GRCh37"`, `min_cm: "4"`, `map_id: "grch37_1240k_std"`). The `-3020 BCE` upper boundary docks onto Study 58 (`central_europe_steppe_ba`, `[-3020, -950)` CE) with zero temporal gap and zero `AADR v66.p1` `Family relations` annotations crossing either edge. Keeping pre-Steppe *Oberbipp Horgen* (`-3025`, `-3042`) and *Niedertiefenbach Wartberg* (`-3280..-3045`, `36/36`) inside Study 59 allows direct cross-panel testing against Study 58's *Aesch*, *Muttenz*, *Oberbipp* (`MX204.AG`, `-3000`), *Kierzkowo* (`I2433.AG`/`I2440.AG`, `-3000`), and Polish Globular Amphora burials.

Filtering `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`) for unowned `Pass`/`PROVISIONAL_PASS`/`MERGE_PASS` non-damage-restricted profiles with `>= 20,000` autosomal `1240K` SNPs across Hungary (`296`), Germany (`169`), Austria (`87`), Czechia (`54`), Slovakia (`54`), Poland (`29`), and Switzerland (`15`) yields `704` unique-`Master ID` candidates (`141` pre-excluded: `77` same-`Master ID` replicates, `36` non-`PASS`, `19` below `20k` SNPs, `9` damage-restricted `_d`), carrying `260` pre-registered within-cohort AADR family control pairs (`5` cross-site) and `59` `UDG = minus`/unrecorded libraries (`8.4%`). Library selection favored pseudo-haploid `KO1.AG` (`797,882` SNPs, `ds.half`, `Pass`) over diploid `KO1.DG` (`158,837` heterozygotes), yielding `0` heterozygous profiles across all `704` focal records. Calendar auditing repaired two `calBP`-mislabeled-as-`calBCE` entries (`Bockstein.AG`, `OST002.AG`) and one uncalibrated BP entry in AADR `Date mean in BP` (`I30421.TW` at *Asparn Schletz*, `5205–4847 calBCE` listed at `-4125 CE`).

Five empirical results define the exported panel (`704` unique focal profiles, `161` measured `>= 12 cM` links, `239` pedigree arms across `54` clusters unifying `191` individuals):

1. **Zero cross-panel duplicates or `>= 12 cM` bridges against the `29`-panel release, Study 58, or Study 60, and WHG duplicate-guard calibration:** Screening all `704` Study 59 profiles inside the unified `11,510`-profile `29 + 58 + 59 + 60` bundle (`prescreen_global.py --uniform-bundle-mask --basis-col cohort_role=isolated`, `med_z = -0.0126` all / `-0.0010` TV, `0` heterozygotes) yields `0` cross-panel duplicates and `0` within-cohort duplicates. One global-baseline `identity_audit.tsv` hold (`GFW001.AG × GFW007.AG` at *Gross Fredenwalde*, `median_ratio = 0.5808` against post-Neolithic global baselines) pairs opposite-sex Mesolithic hunter-gatherers (`M × F`, `Individual 1` vs. `Individual 3`, AADR `1.0d`) whose raw mismatch rate (`p0 = 0.0898` all / `0.0754` TV) sits at `0.73–0.75×` the local WHG unrelated baseline (`GFW001 × GFW004`, `0.1233` / `0.1011`), matching a `1st`-degree WHG relative rather than a `0.50×` duplicate; both profiles are retained (`outputs/identity.tsv`). Across all `22` Stage-2 cross-panel seam targets—including *Oberbipp Horgen* (`MX150..MX211 × MX204`), *Kierzkowo* (`I2405 × I2433`, `I2440 × I2441`), *Aesch–Oberbipp*, *Muttenz–Oberbipp*, *Kettőshalom–Khvalynsk*, and *Asparn–Kaf Taht el-Ghar*—`22/22` return `0.0 cM` `4`-way IBD both globally and under local Central European Neolithic peers, leaving `0` cross-panel `>= 12 cM` bridges (with modest local `GK` signals at *Kierzkowo* `I2405 × I2433`, `+44.7/+16.6`, `22/22` LOCO, and *Oberbipp* `MX150 × MX204`, `+34.0/+4.8`, documented in `outputs/stage2_audit.tsv`).
2. **Cross-publication Hungarian Neolithic pedigrees (*Debrecen*, *Gorzsa*, *Polgár*, *Vésztő*) and *Praha-Jinonice*:** Strict `main` `Adaptive Kinship` produces `153` passing `12 cM` links (`6` cross-site), supplemented by `4` `main`-absent `tv_only` rescues, `2` `main`-triggered `tv_only` windows, and `2` local-peer Stage-2 `4`-way links (`161` total, `8` cross-site). Two cross-publication links surface without AADR kinship annotations:
   - **`I17366.AG` (*Mikepercsi-úti-Sportpálya*, *Gelabert et al. 2024*, `5321–5127 calBCE`) × `NE2.AG` (*Debrecen-Tócópart-Erdőalja*, *Mathieson et al. 2015*, `5297–5048 calBCE`, `4.14 km`):** `20/20` `main` + `tv_only`, `232.1 cM` local CE Neo (`614.4 cM` global, `GK onlyAB_2 +231.6/+97.7`, `22/22` LOCO).
   - **`HGO-26.SG` (*Maróti et al. 2022*) × `I0449.AG` (*Lipson et al. 2017*, `mt = U5b2c`) × `NEO148.SG` (*Allentoft et al. 2024*, *Gorzsa Cukormajor*, `mt = U5b2c`):** AADR records only `2.0d:HGO-26:I0449` (`516.7 cM` local); our screen links `I0449.AG × NEO148.SG` at `1st`-degree (`20/20` `main` + `tv_only`, `510.4 cM` local `4`-way, `GK onlyAB_1 +404.3/+131.2`, `22/22` LOCO) and `HGO-26.SG × NEO148.SG` (`19/19` `main`, `20/20` `tv_only`, `GK onlyAB_2 +68.4/+25.3`, `22/22` LOCO). Unordered `152`-history trios (`outputs/trios.tsv`) favor `I0449.AG` (`branches_2_1`, `gain = +125.9` all / `+87.7` TV) as the sole hub within `2` LL.
   - At *Polgár*, unordered trios recover `I29888.TW:separate_1_1` (`1` template within `2` LL on both all `+1,357.8` and TV `+729.5`) connecting *Polgár-Nagy-Kasziba* parents `I16551.AG` (`3,121.3 cM` local) and `I16560.AG` (`1,937.4 cM` local) to their *Polgár-Csőszhalom* daughter `I29888.TW`. In Germany, `Stuttgart.SG` (*Viesenhaeuser Hof*, *Akbari et al. 2026*) × `XN164.AG` (*Stuttgart-Mühlhausen-1*, *Rivollat et al. 2020*) yields a conservative cross-publication `lead` arm (`0.0 cM` `4`-way, `GK onlyAB_4 +63.7/+19.1` local, `22/22` LOCO).
3. **Paired `tv_only` rescues on *Oberbipp Horgen* (`MX187.AG`) and *Ostorf* (`OST002 × OST003`):** Four `main`-absent pairs pass `19–20/20` `tv_only` and local Stage-2 validation: three pairs linking `MX187.AG` inside *Oberbipp Horgen* (`MX150 × MX187` `577.0 cM` local vs. `251.2 cM` global; `MX182 × MX187` `114.8 cM` local vs. `0.0 cM` global; `MX183 × MX187` `GK +107.6/+32.8`, `22/22` LOCO) plus unannotated *Ostorf* `OST002.AG × OST003.AG` (`387.5 cM` local CE Neo / `349.8 cM` pure WHG, `22/22` LOCO). Stage-2 local `4`-way IBD also recovers `MX187.AG × MX211.AG` (`135.9 cM`, `GK +127.6/+45.4`, `22/22` LOCO).
4. **Within-site baseline auditing (`25` cemeteries with `>= 5` focal profiles):** Twenty-one sites sit at `0.990–1.000` (`outputs/within_site_baselines.tsv`), including *Asparn Schletz* (`n = 82`, `0.9982`), *Polgár-Ferenci-hát* (`n = 46`, `0.9976`), *Nitra-Horné-Krškany* (`n = 44`, `0.9978`), and *Niedertiefenbach* (`n = 36`, `0.9969`). Depressed medians at *Oberbipp Horgen* (`0.9872`), *Kolín-Šťáralka* (`0.9753`), *Balatonlelle* (`0.9875`), and *Gross Fredenwalde* (`0.9759`) reflect dense family structure and low-heterozygosity Mesolithic WHG ancestry rather than coarse-leaf compression.
5. **Three-tier peer-drift audit on Mesolithic WHG (`Global` vs. `Local CE Neo` vs. `Pure WHG`):** In global Stage-2, non-WHG peers (`central_eu`, `pontic_volga`, `medieval_nw_europe`) inflated the `883`-year diachronic Mesolithic pair `BDB001.AG` (*Bad-Dürrenberg*, `-6650`) × `DOB001.AG` (*Urdhöhle*, `-7533`) to `1,586.1 cM` (`13` tracts) and *Gross Fredenwalde* `GFW007 × GFW008` to `976.7 cM` (`5` tracts). Re-scoring against `local_ce_neo` (`30` peers) and `pure_whg` (`15` peers from `49` Mesolithic/WHG profiles) collapsed `BDB001 × DOB001` `25×` (`1,586.1 → 236.9 → 63.4 cM`, `sub = 0.930`, `GK +11.3` TV; unpromoted) and collapsed `GFW007 × GFW008` to `0.0 cM` (`GK +16.6` TV; conservative `lead` arm), while `GFW001 × GFW007` remained stable across all three tiers (`3,505.3 / 3,442.7 / 3,428.3 cM`, `21/22` `0`-null TV) and `OST002 × OST003` persisted across all three tiers (`723.1 / 387.5 / 349.8 cM`).

---

## Key Stage-2 Cross-Site, Seam & Peer-Sensitivity Audit (`outputs/stage2_audit.tsv`)

| Pair | Sites (`km`) | `4`-Way TV IBD (`Global / Local CE Neo / Pure WHG`, cM) | Local `GK` (`LLR all / TV`, LOCO TV) | Disposition |
|---|---|---:|---|---|
| `I16551.AG × I29888.TW` | Polgár-Nagy-Kasziba ↔ Csőszhalom (`0.0`) | `3158.9 / 3121.3 / —` | `onlyAB_1` (`+839.9 / +453.0`, `22/22`) | `panel.jsonl` Tier 3 (trio `separate_1_1`) |
| `I16560.AG × I29888.TW` | Polgár-Nagy-Kasziba ↔ Csőszhalom (`0.0`) | `2859.7 / 1937.4 / —` | `onlyAB_1` (`+887.8 / +431.4`, `22/22`) | `panel.jsonl` Tier 1 (`main` `20/20`) |
| `HGO-26.SG × I0449.AG` | Hódmezővásárhely-Gorzsa (`19.4`, x-pub) | `807.3 / 516.7 / —` | `onlyAB_2` (`+283.4 / +162.4`, `22/22`) | `panel.jsonl` Tier 1 (`main` `20/20`) |
| `I0449.AG × NEO148.SG` | Gorzsa ↔ Gorzsa Cukormajor (`11.3`, x-pub) | `421.1 / 510.4 / —` | `onlyAB_1` (`+404.3 / +131.2`, `22/22`) | `panel.jsonl` Tier 1 (`main` `20/20`, `mt=U5b2c`) |
| `HGO-26.SG × NEO148.SG` | Gorzsa ↔ Gorzsa Cukormajor (`8.2`, x-pub) | `0.0 / 0.0 / —` (`ov 50k`) | `onlyAB_2` (`+68.4 / +25.3`, `22/22`) | `panel.jsonl` Tier 2b (`main` `19` / `tv` `20`) |
| `I17366.AG × NE2.AG` | Mikepercsi-út ↔ Debrecen-Tócópart (`4.1`, x-pub) | `614.4 / 232.1 / —` | `onlyAB_2` (`+231.6 / +97.7`, `22/22`) | `panel.jsonl` Tier 1 (`main` `20/20`) |
| `I14190.AG × I7197.AG` | Praha-Jinonice ↔ Zahradnictví (`0.5`) | `644.6 / 220.6 / —` | `onlyAB_2` (`+202.9 / +99.0`, `16/22`) | `panel.jsonl` Tier 1 (`main` `19/19`) |
| `I2746.AG × VM-33.SG` | Vésztő-Mágor (`15.6`, x-pub) | `0.0 / 0.0 / —` (`ov 73k`) | `onlyAB_2` (`+152.7 / +37.7`, `22/22`) | `panel.jsonl` Tier 1 (`main` `16/16`) |
| `GFW001.AG × GFW007.AG` | Gross Fredenwalde (WHG `1.0d`, `M×F`) | `3505.3 / 3442.7 / 3428.3` | `onlyAB_1` (`+1100.2 / +560.7`, `22/22`) | `panel.jsonl` Tier 1 (non-duplicate audited) |
| `OST002.AG × OST003.AG` | Ostorf (within-site LN/HG) | `723.1 / 387.5 / 349.8` | `onlyAB_3` (`+137.6 / +78.5`, `22/22`) | `panel.jsonl` Tier 2a (`tv_only` `20/20`) |
| `MX150.AG × MX187.AG` | Oberbipp Horgen (within-site LN) | `251.2 / 577.0 / —` | `onlyAB_1` (`+425.2 / +113.8`, `22/22`) | `panel.jsonl` Tier 2a (`tv_only` `20/20`) |
| `MX182.AG × MX187.AG` | Oberbipp Horgen (within-site LN) | `0.0 / 114.8 / —` | `onlyAB_2` (`+214.0 / +76.6`, `22/22`) | `panel.jsonl` Tier 2a (`tv_only` `20/20`) |
| `Stuttgart.SG × XN164.AG` | Viesenhaeuser Hof ↔ Mühlhausen-1 (`0.0`, x-pub) | `0.0 / 0.0 / —` | `onlyAB_4` (`+63.7 / +19.1`, `22/22`) | `evidence.jsonl` `lead` |
| `I2405.AG × I2433.AG` | Kierzkowo (`59 ↔ 58` seam) | `0.0 / 0.0 / —` | `onlyAB_3` (`+44.7 / +16.6`, `22/22`) | Unpromoted (`0 cM` cross-panel seam) |
| `MX150.AG × MX204.AG` | Oberbipp Horgen (`59 ↔ 58` seam) | `0.0 / 0.0 / —` | `onlyAB_3` (`+34.0 / +4.8`, `19/22`) | Unpromoted (`0 cM` cross-panel seam) |
| `GFW007.AG × GFW008.AG` | Gross Fredenwalde (WHG within-site) | `976.7 / 128.3 / 0.0` | `onlyAB_2` (`+129.1 / +50.6`*) | `evidence.jsonl` `lead` (pure-WHG `0 cM`) |
| `BDB001.AG × DOB001.AG` | Bad-Dürrenberg ↔ Urdhöhle (`74.4`, `883` yr) | `1586.1 / 236.9 / 63.4` | `onlyAB_3` (`+123.0 / +75.7`*) | Unpromoted (`25×` WHG-drift collapse, `883` yr) |

*\*Pure-WHG (`15`-peer) TV `GK` LLR drops to `+16.6` (`GFW007 × GFW008`) and `+11.3` (`BDB001 × DOB001`). Full `57`-pair global, `44`-pair local CE Neo, and `6`-pair pure WHG audits are in [`outputs/stage2_audit.tsv`](outputs/stage2_audit.tsv) and [`outputs/stage2_tracts.tsv`](outputs/stage2_tracts.tsv).*

---

## Reproducibility & Offline Verification

All scripts, curated TSVs, portable `panel.jsonl` (`704` people, `161` links), `evidence.jsonl` (`704` births, `239` arms), monotonic `trees.tsv` (`6,064 → 6,109`, `+31` YFull 14 + `+14` PhyloTree RSRS 17.2 nodes), and figures are tracked in Git with zero private paths. Run the standalone offline verifier:

```bash
python3 -B 59_central_europe_neolithic_ca/verify.py
```

Key files:
- [`DESIGN.md`](DESIGN.md) — Pre-registered boundaries, duplicate guards, and validation gates.
- [`prepare_cohort.py`](prepare_cohort.py) — AADR v66.p1 selection, non-diploid `Master ID` deduplication, calendar repair, and AADR control extraction.
- [`pack_bundle.py`](pack_bundle.py) — Streams `2M.geno.zst` onto the `1,243,531`-SNP `2M_compatibility` grid.
- [`run_regional_screen.py`](run_regional_screen.py) — Duplicate resolution with opposite-sex WHG safeguard, paired `main` + `tv_only` `Adaptive Kinship` screens, and site baseline audit.
- [`build_panel.py`](build_panel.py) — Exports curated TSVs, portable `panel.jsonl` / `evidence.jsonl`, and monotonic `trees.tsv`.
- [`make_figure.py`](make_figure.py) — Rebuilds [`figures/study59_central_europe_neolithic_ca.png`](figures/study59_central_europe_neolithic_ca.png) and [`.pdf`](figures/study59_central_europe_neolithic_ca.pdf).
- [`verify.py`](verify.py) — Offline integrity, schema, digest, and privacy-boundary suite.
