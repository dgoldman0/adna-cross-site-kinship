# Substudy 28C — Full Xinjiang Kinship Screen (`28_silk_road/xinjiang/`)

**Screening all `153` unique `PASS` non-damage-restricted individuals across `38` Xinjiang archaeological sites from *Kumar et al. (2022, Science)* (`doi:10.1126/science.abk1534`) in public `AADR v66.p1` recovers both AADR-annotated control pairs (`2/2`) and identifies `15` within-site pairs with reproducible 20-seed IBD segments across `10` cemeteries—including two three-person Iron Age families at Zhagunluke (Zaghunluq)—while era-stratified follow-up weighs against recent cross-site kinship for all three cross-site genome-wide leads.** Only `2` pairs in this cohort (`C1699 × C1703` at Tuoganbai and `C390 × C402` at Hetian) carried `AADR v66.p1` column-31 `Family relations` annotations. Because *Kumar et al. (2022)* performed within-site `READ`/`lcMLkin` kinship filtering in their original study (Supplementary Table S2), the within-site pairs recovered here represent **AADR-unannotated kinship reconstructed independently from public genotypes** rather than discoveries claimed as absent from the original publication's supplementary tables.

[Pre-registered design](DESIGN.md) · [Summary](outputs/summary.tsv) · [People](outputs/people.tsv) · [Excluded](outputs/excluded.tsv) · [Recorded controls](outputs/relationships.tsv) · [Identity audit](outputs/identity.tsv) · [Main leads](outputs/main_leads.tsv) · [IA/Hist leads](outputs/ia_hist_leads.tsv) · [Bronze Age leads](outputs/bronze_age_leads.tsv) · [Consensus windows](outputs/main_windows.tsv) · [Pedigree measures](outputs/pedigree_measures.tsv) · [Clusters](outputs/clusters.tsv) · [Trios](outputs/trios.tsv) · [Targeted era/edge audit](outputs/targeted_audit.tsv) · [Lineage matches](outputs/lineage_matches.tsv) · [Portable panel](outputs/panel.jsonl)

The [follow-up comparison](../../03_adaptive_kinship/followup/README.md) tested all three choices of middle person in each trio and recovered the same four centres. Among 14 additional pairs outside the ordinary flags, seven shared consistent stretches. At Wutulan, C1647 shared different stretches with C1646 and C1649. The broad burial ranges and close third- and fourth-degree fits leave the family structure open.

## 1. Cohort, exclusions & 22-autosome identity audit

Filtering `KumarFuScience2022` in `AADR v66.p1` under the pre-registered criteria in [`DESIGN.md`](DESIGN.md) retained **`153` unique individuals across `38` sites** (`27` Bronze Age [`BP > 2800`], `109` Iron Age [`1800 <= BP <= 2800`], `17` Historical [`BP < 1800`]; `50` rejected or alternate assays documented in [`outputs/excluded.tsv`](outputs/excluded.tsv): `43` assessment failures, `4` alternate assays, `3` `_d` damage-restricted duplicates).

Across all `11,628` pairwise comparisons on the 22-autosome identity audit ([`outputs/identity.tsv`](outputs/identity.tsv)), **`0` pairs triggered an identity hold** (`minimum autosomes = 22`, `maximum ratio > 0.65` for every pair), weighing against duplicate or re-sequenced skeletons within the retained 153-person roster.

## 2. Era-stratified adaptive screen & positive controls

| Fit | People | Scored pairs | Triggered (`z >= 4.43`, `z_tv >= 2`, `ratio <= 0.95`) | Reproducible segments (`>= 11/20` fwd & rev) | Within-site triggers | Cross-site triggers | AADR controls recovered |
|---|---:|---:|---:|---:|---:|---:|---:|
| `main` (`all_xinjiang`) | 153 | `11,306` | 19 | **15** | 17 | 2 | **2 / 2** |
| `ia_hist` (`BP <= 2800`) | 126 | `7,654` | 16 | **14** | 15 | 1 | **1 / 1** (`C390 × C402`) |
| `bronze_age` (`BP > 2800`) | 27 | `344` | 2 | **1** | 2 | 0 | **1 / 1** (`C1699 × C1703`) |

Both AADR-recorded controls triggered in every fit where they appeared: `C1699 × C1703` (Tuoganbai, recorded `2.0d`, `20/20` forward and reverse votes in both `main` and `bronze_age`) and `C390 × C402` (Hetian, recorded `1.0d`, `genome`-only at `1,736–1,788` shared transversions in both `main` and `ia_hist`). All 15 triggered pairs with reproducible segments yielded **identical priority vote counts in forward and reverse thinning order** (`12/20` to `20/20`, [`outputs/main_leads.tsv`](outputs/main_leads.tsv)).

## 3. Within-site kinship across 10 Xinjiang cemeteries

| Pair | Site (Era) | Sex | Y-DNA (`a / b`) | mtDNA (`a / b`) | Overlap (all / TV) | Ratio (all / TV) | `z` / `z_tv` (`main`) | Votes fwd/rev (`main` / era) | `pedigree_model` `c=10` all / TV (`cM`) | Status / notes |
|---|---|---|------|------|---:|---:|---:|---|---:|---|
| `C4278 × C4280` | Wulanbuluke (IA) | F–F | — | `C4+152` / `C4+152` | `446k / 92.6k` | `0.751 / 0.748` | `38.30 / 31.20` | `20/20` / `20/20` | `3,160.0 / 2,378.5` | 1st-degree, in `panel.jsonl` |
| `C785 × C787` | Tangbalesayi (IA) | M–M | `R-M12149` / `R-M269` | `..` / `C4` | `404k / 83.8k` | `0.763 / 0.752` | `36.20 / 30.00` | `20/20` / `20/20` | `3,141.5 / 2,067.0` | 1st-degree (`R-M12149 < R-M269`), in `panel.jsonl` |
| `C1220 × C1227` | Jierzankale (IA) | M–F | `Q-YP4000` / — | `C4a2c1` / `C4a2c1` | `169k / 30.9k` | `0.752 / 0.756` | `34.18 / 21.52` | `20/20` / `20/20` | `2,288.5 / 149.0` | 1st-degree, in `panel.jsonl` |
| `C3314 × C3315` | Caishichang (IA) | F–M | — / `J-Y958` | `M3` / `M3` | `84.9k / 15.8k` | `0.768 / 0.757` | `27.93 / 16.65` | `20/20` / `20/20` | `2,055.0 / 0.0` | 1st-degree; held from `panel.jsonl` (`48 yr` arch. vs. direct date gap) |
| `C1362 × C1368` | Jirentaigoukou (IA) | M–M | `R-Z94` / `R-M459` | `R1b1` / `H15b` | `66.1k / 12.2k` | `0.766 / 0.763` | `26.48 / 14.57` | `20/20` / `20/20` | `1,450.0 / 0.0` | 1st-degree father–son (`R-Z94 < R-M459`, distinct mt), in `panel.jsonl` |
| `C3671 × C833` | Zhagunluke (IA) | M–M | `R-Y81807` / `R-Y81807` | `H2b` / `R2+13500` | `415k / 85.5k` | `0.844 / 0.851` | `23.82 / 18.05` | `20/20` / `20/20` | `1,805.0 / 961.5` | 2nd-degree (`XJ_C10` patrilineal trio), in `panel.jsonl` |
| `C1633 × C1635` | Wutulan (IA) | M–F | `D-F901` / `..` | `D4i` / `..` | `51.9k / 9.2k` | `0.796 / 0.766` | `21.63 / 12.63` | `20/20` / `20/20` | `323.0 / 0.0` | 1st/2nd-degree, in `panel.jsonl` |
| `C1699 × C1703` | Tuoganbai (BA) | F–F | — | `H2a1` / `U4a1` | `409k / 79.4k` | `0.862 / 0.860` | `21.07 / 16.39` | `20/20` / `20/20` | `1,882.5 / 1,079.0` | Recorded `2.0d` control, in `panel.jsonl` |
| `C4127 × C4132` | Abusanteer (IA) | F–F | — | `C4` / `C4` | `461k / 95.6k` | `0.875 / 0.869` | `19.24 / 16.29` | `20/20` / `20/20` | `1,597.5 / 1,134.5` | 2nd-degree, in `panel.jsonl` |
| `C1197 × C1203` | Jierzankale (IA) | F–F | — | `A+152+16362` / `U2e1h` | `89.6k / 16.4k` | `0.855 / 0.854` | `17.59 / 10.06` | `12/20` / `13/20` | `417.5 / 0.0` | 2nd-degree (distinct mt), in `panel.jsonl` |
| `C812 × C822` | Zhagunluke (IA) | F–F | — | `H5a1` / `H5a1` | `33.5k / 6.1k` | `0.810 / 0.811` | `17.43 / 8.53` | `20/20` / `13/20` | `62.0 / 0.0` | 1st-degree (`XJ_C15`); held from `panel.jsonl` (window `r11 = -2.61`, gw both alleles `+`) |
| `C812 × C814` | Zhagunluke (IA) | F–M | — / `R` | `H5a1` / `D4j5` | `45.5k / 8.2k` | `0.871 / 0.864` | `13.17 / 7.00` | `17/20` / `13/20` | `190.0 / 0.0` | 2nd-degree (`XJ_C15` trio), in `panel.jsonl` |
| `C1705 × C1706` | Kalatasi (IA) | M–M | `C` / `C-FT411734` | `F1c1a1` / `D4c1b1` | `244k / 46.1k` | `0.895 / 0.890` | `12.54 / 9.99` | `20/20` / `20/20` | `1,263.5 / 250.5` | 2nd/3rd-degree (`C-FT411734 < C`, distinct mt), in `panel.jsonl` |
| `C390 × C402` | Hetian (Hist) | M–M | `O-CTS1642` / `O-M1706` | `N` / `C4a1a+195` | `8.1k / 1.7k` | `0.762 / 0.802` | `12.17 / 4.80` | `NA` (`genome`) | `0.0 / 0.0` | Recorded `1.0d` control (`O-CTS1642 < O-M1706`, father–son) |
| `C1673 × C1675` | Kuokesuxi (IA) | M–F | `R1a` / — | `U2e1b` / `T2b34` | `114k / 21.2k` | `0.907 / 0.914` | `12.01 / 6.66` | `20/20` / `20/20` | `1,041.0 / 0.0` | 2nd/3rd-degree (distinct mt), in `panel.jsonl` |
| `C830 × C833` | Zhagunluke (IA) | M–M | `R-FTD16668` / `R-Y81807` | `T1a1b1` / `R2+13500` | `576k / 119.7k` | `0.938 / 0.936` | `9.75 / 8.37` | `20/20` / `20/20` | `708.0 / 460.0` | 3rd-degree (`XJ_C10` patrilineal trio), in `panel.jsonl` |
| `C2043 × C2045` | Chaganguole (BA) | M–F | `C-M217` / — | `C4` / `W3a1a` | `31.4k / 5.6k` | `0.937 / 0.947` | `5.58 / 2.26` | `NA` (`genome`) | `0.0 / 0.0` | Unconfirmed BA `genome`-only (`ba_only` `gw_d00 < 0`, `pm = 0 cM`) |

*(Two within-site reproducible-segment pairs were automatically held out of [`outputs/panel.jsonl`](outputs/panel.jsonl) by pre-registered criteria: `C3314 × C3315` at Caishichang because `C3314`'s archaeological bracket `400–200 BCE` sits `48` years before `C3315`'s direct radiocarbon date `152–23 calBCE`, and `C812 × C822` at Zhagunluke because its narrow `140`-site consensus slice `chr5:69.92–81.92 cM` had `r11_excess = -2.61` even though its genome-wide ref/alt balance in [`outputs/targeted_audit.tsv`](outputs/targeted_audit.tsv) is strongly positive on both alleles: `d00 = +881.4 / d11 = +722.2` all, `+179.5 / +95.4` TV, `onlyAB_1 = +288.8 all / +71.0 TV`.)*

## 4. Two three-person Iron Age families at Zhagunluke (Zaghunluq)

Clustering all triggered edges yielded two three-person within-site clusters at Iron Age Zhagunluke (`550 BCE–100 CE`), both evaluated with hub-centered `genetic_kinship.fit_trio` (placing the degree-2 cluster hub in slot `B`, [`outputs/trios.tsv`](outputs/trios.tsv)) and pairwise third-edge audits ([`outputs/targeted_audit.tsv`](outputs/targeted_audit.tsv)):

1. **`XJ_C10` (`C3671`, hub `C833`, `C830` — three males on `R1b-PH200 > R-Y81807`):**
   - `C3671 × C833` is second-degree (`1,805.0 cM` all / `961.5 cM` TV) and `C830 × C833` is third-degree (`708.0 cM` all / `460.0 cM` TV).
   - **Third edge (`C3671 × C830`):** Missed the automatic `ratio <= 0.95` gate, yet [`outputs/targeted_audit.tsv`](outputs/targeted_audit.tsv) yields **`onlyAB_3/4` `LLR = +99.56` all / `+42.37` TV** on `all100` (`+97.60 / +41.41` TV on `ia_hist`), **`316.0 cM` (`305.5 cM` `ia_hist`) at `cost = 10` all, `312.0 cM` (`291.5 cM` `ia_hist`) at `cost = 6` TV**, and positive both-allele genome-wide excess (`+1,980.7 / +1,098.4` all; `+339.9 / +96.2` TV).
   - **Joint trio (`C3671–C833–C830`):** `fit_trio` scores **`LLR = +497.91` on all markers (`44,239` sites)** and **`+322.03` on transversions (`30,972` sites)**, restricting the `<= 2 LLR` set on **both** marker maps exclusively to the three same-side `2–3` topologies (`descent_2_3`, `reverse_2_3`, `branches_2_3`), while separating `separate_2_3` by `> 2 LLR`.
   - **Uniparental concordance:** In YFull 14 (`y.json`), `C830`'s branch `R-FTD16668` is a direct subclade of `R-Y81807` (`R-FTD16668 < R-FT313798 < R-FT452135 < R-FT185950 < R-Y81807 < R-PH200 < R1b`), placing all three men on the same patrilineage while each carries a distinct mitochondrial haplogroup (`H2b`, `R2+13500`, `T1a1b1`). Together, the autosomal and Y/mtDNA data support an extended multi-generation patrilineal kinship group at Zaghunluq.
2. **`XJ_C15` (`C814`, hub `C812`, `C822` — two-sided family through `C812`):**
   - `C812` (female, `400–100 BCE`, `mt = H5a1`) and `C822` (female, `541–389 calBCE`, `mt = H5a1`) share a first-degree relationship (`onlyAB_1 = +288.8` all / `+71.0` TV; `+282.5 / +70.9` TV on `ia_hist`), while `C812` and `C814` (male, `550 BCE–100 CE`, `Y = R`, `mt = D4j5`) share a second-degree relationship (`ratio = 0.871`, `190.0 cM`, `17/20` votes).
   - **Third edge (`C814 × C822`):** Across `7,475` spaced all-marker and `1,622` transversion sites ([`outputs/targeted_audit.tsv`](outputs/targeted_audit.tsv)), **`best_model = unrelated` (`LLR = 0.0`)** with every `onlyAB_1..4` model negative on both `all100` and `ia_hist`, `0.0 cM` IBD even at `tv_c4`, and `gw_both_alleles = 0`.
   - **Joint trio (`C814–C812–C822`):** `fit_trio` scores **`LLR = +331.80` on all markers** (`descent_2_1`, `reverse_2_1`, `separate_2_1`, `branches_2_1`) and **`+113.00` on transversions**, where **`separate_2_1` stands alone within `2` LLR**.
   - **Genealogical interpretation:** Together with `C812` and `C822` sharing `mt = H5a1`, `C814` carrying `mt = D4j5`, `C814 × C822` scoring unrelated, and `C822`'s earlier calibrated radiocarbon date (`541–389 calBCE`), the evidence favors a two-sided topology in which **`C812` connects her first-degree maternal relative (mother `C822`) to a second-degree paternal-side relative (`C814`, e.g., paternal uncle, grandfather, or half-brother)** who is unrelated to `C822` (while leaving reversed mother–daughter direction or alternative two-sided first/second-degree pairings open pending higher coverage).

## 5. Cross-site leads: ancestry substructure & chronological exclusions

Three cross-site (`>= 10 km`) pairs entered lead review in `main` ([`outputs/main_leads.tsv`](outputs/main_leads.tsv)), and era-stratified testing ([`outputs/targeted_audit.tsv`](outputs/targeted_audit.tsv)) weighs against recent cross-site kinship for all three:

| Pair | Sites (`km`) | Dates (`gap`) | `main` (`z / z_tv`, votes) | Era fit (`z / z_tv`, votes) | `all100` `pm_c10` / TV `LLR` | Era-matched `pm_c10` / TV `LLR` | Interpretation |
|---|---|---|---:|---:|---:|---:|---|
| `C2032 × C2043` | Xianshuiquangucheng × Chaganguole (`675 km`) | `50–250 BCE` × `2600–1950 BCE` (`1,700 yr`) | `11.45 / 5.14`, `joint = 0` | — | `0.0 cM` / `+22.7` | `0.0 cM` (`ba_only` `+16.0`) | Chronologically impossible (`1,700 yr`); uniform BA/steppe drift (`0 cM` IBD) |
| `C1235 × C1633` | Liushui × Wutulan (`822 km`) | `825–778 calBCE` × `400–150 BCE` (`378 yr`) | `7.98 / 4.40`, `joint = 0` | `ia_hist` `8.01 / 4.29`, `joint = 0` | `0.0 cM` / `+9.3` | `0.0 cM` (`ia_hist` `+9.3`) | `378 yr` date gap; `0 cM` localized IBD (`joint = 0`) |
| `C1701 × C3349` | Tuoganbai × Songshugou (`80.3 km`) | `2400–2100 BCE` × `3093–2069 calBCE` (`0 yr`) | `5.61 / 3.64` (`ratio=0.952`), `12/20` (`chr2`) | **`bronze_age` `5.26 / 3.02`, `joint = 0`** | `195.0 cM` / `+21.4` | **`0.0 cM` / `+4.31` (`gw_both = 0`)** | **Bronze Age Chemurchek/northern-Xinjiang substructure** under IA-dominated `all100` |

`C1701 × C3349` provides a direct methodological caution: evaluated against the Iron-Age-dominated `all100` Xinjiang background, the two contemporaneous Bronze Age burials showed `12/20` votes on `chr2:51.68–63.68 cM` and `195.0 cM` on `pedigree_model`. Once evaluated on the era-matched Bronze Age background (`bronze_age` fit and `ba_only` `n = 21` reference panel), `joint` dropped to `0`, `pedigree_model` collapsed to **`0.0 cM`** (even at `tv_c4`), genome-wide both-allele excess failed (`+83.0 / -4.7` all; `-3.4 / +7.4` TV), and `onlyAB_3` transversion LLR fell from `+21.37` to `+4.31`. No cross-site pair enters [`outputs/panel.jsonl`](outputs/panel.jsonl).

*(In the two cross-site 3-person clusters [`XJ_C03` and `XJ_C08`] in [`outputs/trios.tsv`](outputs/trios.tsv), `C1235 × C1633` and `C2032 × C2043` represent the same genome-wide ancestry drift links noted above rather than biological cross-site trios.)*

## 6. Registry lineage comparison & standalone portable panel

Comparing all `34` members of the `15` triggered Xinjiang clusters against the 837-person `genetic-networks/current` release (`YFull 14` + `PhyloTree RSRS 17.2`, [`outputs/lineage_matches.tsv`](outputs/lineage_matches.tsv)) returned **`1,003` compatible uniparental pairs** (`35` exact, `310` within `180` years of possible birth, **`4` exact within `180` years**):
- `C1197.AG` (Jierzankale, `750–350 BCE`, `mt = A+152+16362`) matching Steppe/Sarmatian comparators `DA136.SG` (Nesvetay-2, `A+152+16362`) and `SGZ002.AG` (Segizsay, basal `A`) bundled in the `jewish` study panel.
- `C1699.AG` (Tuoganbai, `2400–2100 BCE`, `mt = H2a1`) matching Bronze Age Dinkha Tepe `I4236.AG` (`2000–1000 BCE`, `mt = H2a1`) in `middle_east`.
- `C3671.AG.SG` (Zhagunluke, `550 BCE–100 CE`, `mt = H2b`) matching Starokirgizovo `I16644.AG` (`94 calBCE–58 calCE`, `mt = H2b`) bundled in the `jewish` study panel.
- Among Y-DNA matches within `180` years (`94` pairs), `C1220.AG` (Jierzankale, `Y = Q-YP4000`) sits directly ancestral to Iron Age Kurgan Oblast comparator `SHD001.AG` (`500–200 BCE`, `Y = Q-Y125584`); zero matches involve medieval Jewish burials.

A standalone validated portable panel [`outputs/panel.jsonl`](outputs/panel.jsonl) (`153` people, `13` qualifying within-site reproducible-segment links, digest `3db565058290aca6d2ad44e901836960e8f2d8cc0ce53d3c56fa78df37ba7d66`) and companion [`outputs/evidence.jsonl`](outputs/evidence.jsonl) are exported here without modifying `genetic-networks/current`.
