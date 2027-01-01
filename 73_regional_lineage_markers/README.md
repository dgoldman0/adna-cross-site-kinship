# Study 73. Separating Regional Autosomal Lineage Markers from Out-of-Africa and Structural Blocks

**Regional concentration and multi-millennial persistence answer different questions: roughly three-quarters of deeply persistent rare haplotypes in the Genetic Pattern Atlas fall into the deep Out-of-Africa or pre-Last Glacial Maximum category rather than qualifying as post-glacial regional lineage markers.** Using exact coverage-unbiased two-copy EM across all `3,204` fitted rare-cluster states (`3,131` connected clusters) and `13,152` dated individuals, this audit reproduces the `biographies.json` persistence anchor to the exact integer (`1,903 → 1,537` global; `1,386 → 1,092` West Eurasia). Within those deeply persistent sets, only `158` of `1,537` globally (`10.3%`) and `94` of `1,092` in West Eurasia (`8.6%`) survive structural, Out-of-Africa, and pre-LGM filters as regional lineage markers (noting that early or widespread observations place a state in the deep category without by themselves dating its origin to a specific dispersal). Opening the full `3,204`-state catalog to post-Paleolithic and Holocene lineages recovers **`452` held-out-replicated regional lineage markers (`123` Tier-1 multi-marker `m >= 3` "mini-Y" states across `122` clusters)** spanning `11` of `12` global regions, with `403 / 452` overall and `115 / 123` Tier-1 states retaining `>= 2×` enrichment on strict `fit_only` checks. Within-region frequency tagging also quantifies the `< 3%` pooled-reference ascertainment split: because Europe accounts for `60.2%` of the reference panel, `139` of `142` (`97.9%`) European regional markers are rare inside Europe (`< 5%`), whereas `289` of `310` (`93.2%`) non-European regional markers are regionally common (`>= 5%`) haplotypes admitted below `3%` globally. For earliest-to-latest carrier spans under revised burial dates, see the [calendar comparison](../71_west_eurasian_ancient_roots/calendar_review/RESULTS.md#pattern-observation-time-spans).

All criteria, genomic masks, positive controls, and negative-evidence definitions were pre-registered in [`DESIGN.md`](DESIGN.md) before scoring. Primary (`12`-worker, `135.7 s`) and repeat (`8`-worker, `169.5 s`) builds produced byte-identical outputs across all five tracked files in [`outputs/`](outputs/).

## 1. Taxonomy of All `3,204` Rare Haplotypes and the `1,537` / `1,092` Persistent Strata

Strict `catalog` nomination (`8,273` individuals) followed by disjoint held-out validation (`3,915` `fit + reference` family representatives) partitions the full catalog and both `BIOGRAPHIES.md` `deep_persistent` strata into five mutually exclusive classes:

| Primary class | All rare haplotypes (`n = 3,204`) | Global `deep_persistent` (`n = 1,537`) | WestEurasia `deep_persistent` (`n = 1,092`) | Interpretation |
|---|---:|---:|---:|---|
| `deep_ooa_or_pre_lgm` | `2,103` (`65.6%`) | **`1,163` (`75.7%`)** | **`807` (`73.9%`)** | Shared across Sub-Saharan Africa & Eurasia (`1,437` OOA-only + `505` both) or pre-LGM `> 20 ka` (`161` pre-LGM-only), e.g., `chr10` `rcl_c0320066f77f841e:h1` |
| **`regional_lineage_marker`** | **`452` (`14.1%`)** | **`158` (`10.3%`)** | **`94` (`8.6%`)** | Non-structural, non-OOA/pre-LGM, held-out-replicated regional markers (`123` Tier-1 `m >= 3` multi-millennial; `329` Tier-2) |
| `pan_continental_diffuse` | `333` (`10.4%`) | `121` (`7.9%`) | `128` (`11.7%`) | Powered non-structural/non-OOA haplotypes spread across regions below the `5×` regional nomination threshold |
| `regional_unreplicated` | `191` (`6.0%`) | `19` (`1.2%`) | `10` (`0.9%`) | Nominated on `catalog` (`>= 5×`) but failing held-out replication (`>= 2.5×` and minimum carrier floor) |
| `structural_or_pericentromeric` | `125` (`3.9%`) | `76` (`4.9%`) | `53` (`4.9%`) | GRCh37 pericentromeric (`100`), map-measured recombination desert `< 0.20 cM/Mb` (`37`), or `chr17q21.31` inversion (`1`: `rcl_1d6e8466325274f5:h1`) |

All five pre-registered positive controls classified as specified ([`outputs/study73_summary.json`](outputs/study73_summary.json)):
- **Structural control:** `chr16` `rcl_cdc6304067ed8d6f:h1` (`16` markers across the chr16 centromere) → `structural_or_pericentromeric` (`flag_pericentromeric = 1`, `flag_recomb_desert = 1`).
- **Deep Out-of-Africa / pre-LGM control:** `chr10` `rcl_c0320066f77f841e:h1` (`13` markers) → `deep_ooa_or_pre_lgm` (`flag_ooa_shared = 1`, `flag_pre_lgm_cat = 1`, `flag_pericentromeric = 0`), with exact two-copy EM frequency `41.9%` in catalog and `55.3%` in held-out Sub-Saharan Africa (`28.6×` / `46.6×` over the rest of the catalog).
- **Regional controls:** Americas-exclusive Holocene markers (`rcl_b61c16b0f72a6a52:h1`, `rcl_9e9d471ea40c50db:h1`) → `regional_lineage_marker` (`Americas`, `521×` and `2,081×` held-out enrichment), and the Africa-private cluster `rcl_6ee0dcf87b91a2e7:h1` → `regional_lineage_marker` (`SubSaharan_Nubia_Swahili`, `49.2%` held-out EM, `4,921×` enrichment, `flag_ooa_shared = 0`), separating Africa-private lineages from Eurasian-shared Out-of-Africa blocks.

## 2. Regional Catalog Across 12 Global Regions

Full per-state records live in [`outputs/all_rare_haplotypes.tsv`](outputs/all_rare_haplotypes.tsv) (`3,204` fitted allele combinations) and [`outputs/regional_mini_y_catalog.tsv`](outputs/regional_mini_y_catalog.tsv) (`452` replicated states, with cluster `rcl_8473ad3319a0b995` contributing both `h1` and `h2` to Tier-1 in East and Southeast Asia—accounting for `123` Tier-1 states across `122` clusters); regional state totals live in [`outputs/region_summary.tsv`](outputs/region_summary.tsv), and comparing an external fit at any shared cluster requires aligning markers, alleles, and competing states before matching state labels:

| Region | Dated people (`ref %`) | Replicated markers | Tier-1 `mini-Y` (`m >= 3`) | Tier-2 | Of global `deep_persistent` | Regionally rare (`< 5%`) | Regionally common (`>= 5%`) | Unreplicated nom. |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Europe_and_PonticSteppe` | `8,190` (`60.2%`) | `142` | `26` | `116` | `76` | **`139`** (`26` T1) | `3` | `15` |
| `Americas` | `1,076` (`9.5%`) | `88` | `24` | `64` | `32` | `9` (`2` T1) | `79` | `6` |
| `SubSaharan_Nubia_Swahili` | `185` (`1.5%`) | `79` | **`28`** | `51` | `0` | `0` | `79` | `79` |
| `East_SE_Asia` | `722` (`4.7%`) | `65` | `20` | `45` | `24` | `5` (`1` T1) | `60` | `30` |
| `Oceania_Pacific_ISEA` | `320` (`2.0%`) | `49` | `18` | `31` | `17` | `0` | `49` | `16` |
| `Siberia_FarEast` | `370` (`3.0%`) | `10` | `3` | `7` | `6` | `2` (`2` T1) | `8` | `8` |
| `CentralAsia_Steppe_Xinjiang` | `920` (`7.5%`) | `8` | `3` | `5` | `2` | `3` (`1` T1) | `5` | `14` |
| `North_Africa_Canaries` | `82` (`0.5%`) | `8` | `0` | `8` | `1` | `1` | `7` | `7` |
| `South_Asia_Himalayas` | `173` (`1.3%`) | `1` | `1` | `0` | `0` | `0` | `1` | `4` |
| `Anatolia_Aegean` | `438` (`3.6%`) | `1` | `0` | `1` | `0` | `1` | `0` | `2` |
| `South_Caucasus` | `430` (`3.8%`) | `1` | `0` | `1` | `0` | `0` | `1` | `4` |
| `Levant_NearEast_Iran` | `246` (`2.3%`) | `0` | `0` | `0` | `0` | `0` | `0` | `6` |

*(Inside `Europe_and_PonticSteppe`, `141` of the `142` replicated markers peak in a single European archaeological horizon—`Slavic_Viking_Medieval_NW` `36`, `Paleo_Meso_HG` `33`, `Neolithic_CA` `25`, `IronAge_NW_Balkans` `16`, `Roman_Punic_Greek_Med` `14`, `Steppe_BronzeAge` `13`, and `Carpathian_Migration` `4`—with `1` multi-horizon marker [`rcl_94dfcf920a502465:h1`] spanning Mesolithic Serbia through Iron Age Italy. East Eurasian steppe markers arriving in the Carpathian Basin classify under East/Central Asia or Siberia globally rather than Europe.)*

## 3. Notable Regional Exemplars and Structural Findings

- **Divergent `K = 2` bridged loci (`14` of `73` bridged clusters carry at least one regional marker):** At `chr2` `rcl_25978aeb469536e4` (`20` markers across `0.31 cM`), two competing multi-marker haplotypes occupy the same interval. Haplotype `:h2` is East/Southeast Asia's top Tier-1 lineage marker (`11.1%` catalog / `15.9%` held-out EM, `80×` / `120×` enrichment, `41` held-out carriers from `-3032 BCE` to `1823 CE` in China, Nepal, and Thailand), whereas `:h1` is a European lineage (`15.9×` held-out) held out of Tier-1 because its earliest held-out carrier is pre-LGM `Vestonice16` (`-27,850 BCE`). Similarly, `rcl_76fe8a827712e614` (`chr8`, `6` markers) splits into two Americas lineages (`:h1` and `:h2`), and `rcl_8473ad3319a0b995` (`chr15`, `5` markers) splits into two East Asian lineages.
- **Multi-millennial Tier-1 "mini-Y" exemplars across macro-regions:**
  - **Americas (`24` Tier-1):** `rcl_2417f2ec6b9b907c:h1` (`chr1`, `6` markers, `38` held-out carriers from `-6624 BCE` Argentina `I2230` to `1850 CE` Tierra del Fuego `Yaghan894`, `8,474`-yr span, `27.6×` held-out); `rcl_28e14f66220900bf:h1` (`chr2`, `5` markers, `-9475 BCE` Alaska `USR1` to `1375 CE` Mexico, `10,850`-yr span); plus regionally rare (`< 5%`) `rcl_64adb90307ee0a22:h1` (`chr9`, `3` markers, `10,576`-yr span from `USR1` to `1101 CE` Dominican Republic).
  - **Sub-Saharan Africa / Nubia / Swahili (`28` Tier-1, strictly Africa-private rather than OOA-shared):** `rcl_48b00a6095b15108:h1` (`chr1`, `10` markers, `49.6%` / `45.4%` EM, `169×` / `217×`, `-1185 BCE` Cameroon `I10874` to `1890 CE` Saint Helena `STH_347`, `3,075`-yr span) and `rcl_bbcb9a6d14640500:h2` (`chr1`, `9` markers, `264×` held-out, Cameroon to Kenya, Sudan, and Sint Maarten). None appear in `BIOGRAPHIES.md`'s `deep_persistent` set because the held-out `Paleo/Neo` stratum contains only `2` African families.
  - **East & SE Asia (`20` Tier-1):** `rcl_25978aeb469536e4:h2` (`chr2`, `20` markers, `120×` held-out), `rcl_9ea13e5bd1bb3962:h2` (`chr12`, `9` markers, `6,837`-yr span in China, `-5600 BCE` to `1237 CE`), and `rcl_2b031e0ba015ba26:h1` (`chr4`, `11` markers, `4,350`-yr span in China).
  - **Oceania / Pacific / ISEA (`18` Tier-1):** `rcl_899ad04184b94bcc:h1` (`chr19`, `7` markers, `28` held-out carriers from `-310 BCE` to `1815 CE` across Vanuatu, Guam, and Papua New Guinea, `78×` held-out) and `rcl_81e5ebbd8ae87320:h1` (`chr11`, `4` markers, `31` held-out carriers, `58×`).
  - **Europe & Pontic Steppe (`26` Tier-1, all `26 / 26` rare `< 5%`):** `rcl_d1675b696433b9e5:h2` (`chr4`, `8` markers, `Paleo_Meso_HG`, `-5597 BCE` Russia to `85 CE` Sweden), `rcl_f6453c553b76a441:h1` (`chr7`, `6` markers, `Neolithic_CA`, `-6268 BCE` Greece `Nea3` to `1346 CE` Belgium `ST0657`, `7,614`-yr span), `rcl_af2045247c8e9b41:h1` (`chr16`, `5` markers, `27` held-out carriers from `-9248 BCE` Serbia `I5241` to `1250 CE` Cambridgeshire, `10,498`-yr span), and `rcl_71ac86071bf91058:h2` (`chr5`, `5` markers, `20` held-out carriers from `-5737 BCE` Hungary to `1700 CE` Ukraine).
  - **Central Asia/Steppe (`3` Tier-1), Siberia (`3` Tier-1), North Africa (`8` Tier-2), South Asia (`1` Tier-1), Anatolia (`1` Tier-2), South Caucasus (`1` Tier-2):** Mongolia `-5550 BCE` to `700 CE` (`rcl_9adeb90f835ea209:h1`, `4` markers, `10.7×` held-out), Holocene Siberia (`rcl_27a2119276e3dc70:h1`, `12.8×`; `rcl_bcfd2e5f9081bc67:h1`, `20.8×`), Neolithic Maghreb (`rcl_bf237ba83268d9d6:h1`, `27.9%` held-out EM, `92×`, Tunisia/Morocco), Swat Valley/Pakistan (`rcl_76beb9e27c51c9e4:h1`, `6` markers, `-900 BCE` to `24 CE`), Bronze Age Anatolia–Aegean (`rcl_4e0bc1b1c792b436:h1`, `10.7×`), and Iron Age Armenia (`rcl_8c16bba5d80f6890:h1`, `6.4×`).
- **Why Levant/Near East/Iran (`0`), Anatolia (`1`), and South Caucasus (`1`) are sparse under a `>= 5×` global exclusivity gate:** Two factors account for this pattern. First, ancient Near Eastern, Anatolian, and Caucasus ancestry spread broadly across Europe and Central Asia during the Neolithic, Bronze Age, and Roman periods, keeping post-LGM haplotypes from those crossroads below a `5×` global exclusivity cutoff (`pan_continental_diffuse`). Second, smaller `catalog` (`170`) and held-out (`70` family representatives) sample sizes in `Levant_NearEast_Iran` limit power for low-frequency private variants (`6` catalog nominations fell below the held-out replication floor and remain logged in [`outputs/all_rare_haplotypes.tsv`](outputs/all_rare_haplotypes.tsv)).

## 4. Verification & Reproduction

Run the standalone standard-library verifier locally (checks all input SHA-256 pins, exact `3,204` / `1,537` / `1,092` parity, TSV/JSON consistency, all five pre-registered controls, and public-data hygiene):

```sh
python3 -B verify.py
```

To reproduce the two-copy EM build from the public release, 45-panel genotype bundle, and frozen `atlas-catalog` store (reproduced byte-identically on Linux with Python `3.13.18`, NumPy `2.5.5`, `pattern_atlas 0.1.0`, and Discovery `0.5.0 / 0.2.6 / 0.9.0` across `--workers 12` and `--workers 8`):

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
nice -n 15 python3 -B classify_lineage_markers.py \
  --store "$ATLAS_STORE" \
  --panel-dir "$PANEL_DIR" \
  --release-dir "$RELEASE_DIR" \
  --atlas-repo "$ATLAS_REPO" \
  --out-dir outputs \
  --workers 12
```
