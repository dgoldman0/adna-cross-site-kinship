# Study 61 — Full 32-Panel Topology-Partitioned Global Network Sweep (`61_network_sweep_32panel`)

![Study 61 Summary](figures/study61_network_sweep_32panel.png)

## Overview & Main Findings

Across the immutable `32`-panel `canonical-registry-v1` `genetic-networks` release (`ca634257abef6cd5e86aad45b3ee1530655a66a6a6e558ba88ae4988dbc09c35`, `11,510` distinct historical profiles, `3,431` unique measured linked pairs across `6,476` segments, `35` reviewed identity holds, and `4` `role: evidence` layers), three pre-1200 BCE cohorts from Studies 58–60 (`central_europe_steppe_ba` `746`, `central_europe_neolithic_ca` `704`, `pontic_volga_steppe_ba` `813`; `+2,263` profiles) and Study 57's `isolated_connected_sweeps` layer have reshaped both the family graph and the global ancestry space. Study 61 combines a full `32`-panel projected uniparental lineage sweep (Part A) with a single-pass topology-partitioned global autosomal screen across `11,503 / 11,510` genotyped profiles (`99.94%`, `66,153,753` unordered pairs; only the `7` non-AADR Tàrrega `PRJEB107193` profiles sit outside the `11`-bundle genotype grid).

Fitting the kin-free `3`-fold rank-`25` OOF-SVD basis strictly on all **`8,470` family-graph singletons** (`+1,568` prehistoric European and Steppe singletons over Study 57's `6,902`-profile basis) and projecting all **`3,033` connected profiles** (`741` components) via Wigner-damped Nyström extension (`prescreen_global.py --uniform-bundle-mask --basis-col cohort_role=isolated --save-ratio-matrix`) evaluates all three topologies (`isolated × isolated`, `isolated × connected`, `connected × connected`) on one consistent manifold in `673.5 s`. Five empirical findings define the sweep:

1. **Zero unannotated cross-panel duplicate holds and `97.1%` built-in link recall across `66.15M` pairs:** On the uniform `691,045`-SNP `11`-bundle intersection (`0` raw heterozygotes, `med_z = -0.0104` all / `-0.0137` TV), the `22`-autosome duplicate guard flags `0` real unannotated cross-panel duplicates (the single cross-panel `sparse_hold`, `Falkenstein_alt.AG × WEZ74.SG`, pairs opposite-sex Mesolithic and Bronze Age profiles across `698.7 km` and `5,642 yr` on `12` sparse chromosomes). Across `3,416` scorable built-in `merged.jsonl` links, the `8,470`-singleton reference projection recovers **`97.1%`** at primary thresholds (`97.5%` relaxed, median `z = 31.26`), including **`99.7%`** inside `51+`-member dynasties and **`99.3%`** (`99.7%` relaxed) across the `591` links in Studies 58–60.
2. **Projected uniparental coverage reaches `11,808` placements and `14,889` cross-panel `<= 180 yr` exact matches (`+102.7%` over Study 53):** Adding `slavic_period`, `viking_scandinavia`, Studies 58–60, and `270` audited Y-DNA crosswalk placements raises disjoint cross-panel `<= 180 yr` exact matches from `7,347` (Study 53, `27` panels) to **`14,889`** (`5,767` Y + `9,122` mt; `7,542` involving the `5` new panels since Study 53, `1,796` involving Studies 58–60, and `756` unlocked by the Y crosswalk) and expands cross-panel dual-exact (`Y + mt`) pairs from `13` to **`24`**. None of the `11` newly surfaced cross-panel dual-exact pairs triggers autosomally (`VK148.SG × VK491.SG` at `r = 0.98084` and `Aes12.AG × MX212.AG` at `r = 0.99523` both return `0.0 cM` and `GK = unrelated` in Stage-2).
3. **Zero new cross-panel `>= 12 cM` bridges involving Studies 58–60, and one diachronic Uralic `chr12` lead (`I19117.AG × I32779.TW`):** Across `156` prioritized unaudited Stage-2 targets spanning cross-panel seams, cross-site leads, and component merges, all `13/13` cross-panel candidates involving Studies 58–60 and all `7/7` Norwich (`SB676.SG`/`SB605.SG`) × NW Europe/Viking/Mediterranean candidates return `0.0 cM` `4`-way IBD. The single `>= 12 cM` cross-panel hit, **`I19117.AG` (*Uelgi*, `800–900 CE`) × `I32779.TW` (*Starolybaevo-4*, `1–300 CE`, `303.0 km`, `carpathian_migration × steppe_altai`)**, shares `83.04 cM` on `chr12:0.15–83.19 cM` (`0/135`-null, `6/6` sub, `22/22` LOCO, trio centering `I19117.AG` at `+13.7` TV) across a `500–800`-year contextual archaeological offset parallel to Study 49/53's `I19121 × I33844` Uralic ancestral haplotype; it is recorded conservatively as an `arm`-only `lead`.
4. **Six regionally replicated cross-site bridges—led by a `125.2 km` Late Neolithic/WHG bridge (`Ostorf ↔ Tangermünde`), a `348.4 km` Xiongnu imperial tie, and Hallstatt Jura expansion:** Mandatory regional non-minus local-peer sensitivity across `8` regional bundles plus `25` unordered `152`-history joint trios (`50` all/TV rows) retains `36 / 37` global Stage-2 `4`-way hits while collapsing *Barç* `I13833.AG.TW × I13836.AG.TW` from `27.6 cM` to `0.0 cM`:
   - **Ostorf ↔ Tangermünde (`125.2 km`, `central_europe_neolithic_ca`, cross-publication *Posth et al. Nature 2023 × Rivollat et al. Sci Adv 2020*):** `OST003.AG × TGM009.AG` (`ds.half / ds.half`, overlapping direct C14 `3364–3102` vs. `3483–3104 calBCE`) persists across every tested peer tier—`62.5 cM` global, `61.4 cM` local CE BA+Neo, `115.2 cM` pure pre-Steppe Neolithic, `62.5 cM` on `30` pre-`4800 BCE` Mesolithic/HG peers (`genome_sub_median = 0.9874`, all `6` substitution classes `0.55–0.81`, `GK +57.2/+31.6`, `22/22` LOCO), and `119.3 cM` on `30` Central European WHG/EN peers (`6/6` sub)—while same-site `OST002.AG × TGM009.AG` stays `0.0 cM` on every tier and `(OST002.AG, OST003.AG, TGM009.AG)` uniquely centers `OST003.AG` (`gain = +27.5` TV on pure HG peers, `+41.0` TV on local CE peers).
   - **Atsyn-Am ↔ Gol Mod 2 / Ikh-Tamir (`348.4 km`, `xiongnu_mongolia`, cross-publication *Jeong et al. Cell 2020 × Damgaard et al. Nature 2018*):** Blind recovery of the published Xiongnu imperial elite tie (`ATS001.AG × DA39.SG`, *Lee et al. Sci Adv 2023*), previously unlinked in `xiongnu_mongolia`: `129.7 cM` across `3/3` `0/135`-null tracts on `30` East Steppe/Xiongnu non-minus peers (`sub = 0.9956`, `6/6` sub, `GK +64.6/+62.2`, `21/22` LOCO, overlapping IntCal20 dates `23–121 calCE` vs. `150 calBCE – 125 calCE`; tagged `study61/cross_site_udg_minus` for `DA39.SG` `ds.minus`).
   - **Hallstatt Jura expansion (`2.1 km` Les Moidons ↔ Parançot, `iron_age_nw_europe`):** Isolated `CGG_2_023691.SG` attaches to Study 57's `20`-person kindred across three `0/135`-null NW EU local-peer links (`× CGG_2_023678.SG` `134.1 cM`, `× CGG_2_023700.SG` `45.1 cM`, `× CGG_2_023698.SG` `32.8 cM`; trios centering `023678` `+85.0` TV and `023698` `+25.3` TV), alongside within-site `CGG_2_023676.SG × CGG_2_023707.SG` (`234.3 cM`), lifting the kindred to `22` individuals.
   - **Southern Urals (`205.1 km` Uelgi ↔ Karanayevo, `carpathian_migration`, *Gyuris et al. Cell 2025*):** `I19117.AG × I25535.AG` (`800–900` vs. `900–1000 CE`, shared `mt = N1a1a1a1a`) holds at `40.0 cM` on `chr1` (`0/135`-null, `6` sub ratios `0.70–0.93`, `22/22` LOCO, trio `+13.7` TV).
   - **North Caucasus Maykop (`48.0 km` Maryinskaya-5 ↔ Vinsady-5, `pontic_volga_steppe_ba`, *Wang 2019 × Ghalichi 2024*):** `MK5001.AG × VS5001.AG` persists at `25.2 cM` (`chr5`) across all four peer tiers (global, PV non-minus, Caucasus, and PV all-UDG) with `(ESY005, MK5001, VS5001)` centering `ESY005.AG` (`+17.9` TV), and is kept conservatively as an `arm`-only `lead` due to `VS5001.AG` `ss.minus` and its `149`-year contextual-vs-C14 offset.
5. **Twenty-six locally replicated within-site pedigree merges and rescues across Studies 58–60 (`16`) and older panels (`10`):** Under the enriched `8,470`-singleton basis, multi-component merges validate across **Aesch** (`Aes1 × Aes12` `255.9 cM`, `Aes18 × Aes4` `125.4 cM`, `Aes10 × Aes23` `98.4 cM` on pure pre-Steppe Neolithic peers; trios `+67.7`, `+46.1`, `+100.3` TV), **Polgár-Ferenci-hát** (`I11933 × I21843` `179.7 cM` cross-pub, merging `6+5 → 11`), **Polgár-Basatanya** (`I10010 × I8795` `174.3 cM` and cross-pub `I21896 × I5107` `102.5 cM`, merging `10+6 → 16`), **Brandýsek** (`I7249 × I7278` `271.3 cM`, trio with brother `I7271.AG` `+61.3` TV across `160`-yr direct C14 span), **Radovesice** (`I7286 × I7290` `163.4 cM` cross-pub), **Evdyk-1** (`I32851 × I32868/I32871` `324.5`/`210.8 cM`, trio `+54.6` TV), **Ekaterinovskiy-Mys** (`I8282 × I8286` `250.6 cM`), **Sakhtysh-2/2a** (`I12962 × I8437` `184.8 cM`, trio `+31.3` TV), **Murzikha-2** (`I11030 × I8448`, `I8448 × I8450`, `I8450 × I8455`, trios `+75.8`/`+62.3` TV), **Caishichang** (`C3314 × C3315` `727.8 cM` `1st`-degree, *Kumar 2022* `CSC_M2_1_Kin`), **Árkus-Homokbánya** (`ARK-17 × ARK-36/29` `569.7`/`167.4 cM`, trios `+149.0`/`+53.3` TV), **Rákóczifalva** (`RKC022 × RKF150` `365.1 cM`, trio `+64.2` TV; `RKF007 × RKF047` `42.4 cM`), **Csokorgasse** (`CSK022 × CSK035` `135.9 cM`, trio `+31.7` TV), **Kowalewko** (`PCA0051 × PCA0059` `456.0 cM`, forming a `3`-sibling triad with `PCA0031.SG`, unique `siblings` model `+95.8` TV), **Bucy-le-Long** (`CGG_2_022421 × 022461` `308.5 cM`), and **Brücken** (`BRC004 × BRC025` `217.8 cM`, `20/22` LOCO, `UDG = minus`).

---

## 1. Release Growth & 32-Panel Uniparental Sweep (Part A)

Full counts and cross-panel tables are tracked in [`outputs/graph_summary.tsv`](outputs/graph_summary.tsv), [`outputs/lineage_panel_counts.tsv`](outputs/lineage_panel_counts.tsv), [`outputs/lineage_exact_180yr.tsv`](outputs/lineage_exact_180yr.tsv), and [`outputs/lineage_dual_exact_180yr.tsv`](outputs/lineage_dual_exact_180yr.tsv):

| Metric | Study 46 (`19` panels) | Study 49 (`22` panels) | Study 53 (`27` panels) | Study 57 (`29` panels) | Study 61 (`32` panels, `ca634257`) |
|---|---:|---:|---:|---:|---:|
| Distinct historical profiles (`roots`) | 6,088 (`5,770`) | 6,463 (`6,163`) | 8,180 (`7,880`) | 9,247 (`8,947`) | **11,510** (`11,210`) |
| Autosomal sweep profiles (`unordered pairs`) | 5,898 (`17.39M`) | 6,273 (`19.67M`) | 8,173 (`33.39M`) | 9,240 (`42.68M`) | **11,503** (`66.15M`, `11` bundles) |
| Kin-free singleton basis (`connected` / `comps`) | — | — | — | 6,902 (`2,338` / `540`) | **8,470** (`3,033` / `741`) |
| Measured linked pairs (`segments`) | 2,120 (`4,700`) | 2,152 (`4,755`) | 2,379 (`4,982`) | 2,776 (`5,431`) | **3,431** (`6,476`) |
| Projected placements (`Y` [cw] / `mt`) | 5,590 (`2,101` / `3,489`) | 5,988 (`2,258` / `3,730`) | 7,865 (`3,031` [`80`] / `4,834`) | — | **11,808** (`4,477` [`270`] / `7,331`) |
| Cross-panel `<= 180 yr` exact (`Y` / `mt`) | 4,843 (`1,581` / `3,262`) | 5,775 (`1,955` / `3,820`) | 7,347 (`2,478` / `4,869`) | — | **14,889** (`5,767` / `9,122`) |
| Cross-panel `<= 180 yr` nested (`Y` / `mt`) | 73,031 | 89,008 | 149,345 | — | **293,995** (`179,103` / `114,892`) |
| Cross-panel `<= 180 yr` dual-exact (`Y + mt`) | 7 | 12 | 13 | — | **24** (`+11` new) |
| Cross-panel exact w/ BAM supp / Y crosswalk | 465 / — | — | 554 / 122 | — | **616** / **756** |

---

## 2. Selected Stage-2, Regional Local-Peer & Joint Trio Outcomes

Complete `156`-pair global Stage-2 metrics, `50`-row regional local-peer audits, `50`-row unordered trio results, and tract coordinates live in [`outputs/stage2/stage2_global_summary.tsv`](outputs/stage2/stage2_global_summary.tsv), [`outputs/local_sensitivity/local_sensitivity_summary.tsv`](outputs/local_sensitivity/local_sensitivity_summary.tsv), and [`outputs/trios/trios_summary.tsv`](outputs/trios/trios_summary.tsv):

| Pair (`panels`) | Scope (`km`) | `4`-Way IBD (`Global → Local`, cM) | Local `GK` (`LLR all/TV`, LOCO) | Trio TV Gain (Hub) | Export Disposition |
|---|---|---:|---|---:|---|
| `OST003.AG × TGM009.AG` (`ce_neo`) | Cross-site (`125.2`, x-pub) | `62.5 → 62.5` (HG) / `119.3` (WHG) | `onlyAB_3` (`+57.2/+31.6`, `22/22`) | `+27.5` / `+41.0` (`OST003`) | Measured `grch37_1240k_std` |
| `ATS001.AG × DA39.SG` (`xiongnu`) | Cross-site (`348.4`, x-pub, *Lee 2023*) | `171.2 → 129.7` (`3/3`, `6/6` sub) | `onlyAB_3` (`+64.6/+62.2`, `21/22`) | — | Measured (`cross_site_udg_minus`) |
| `CGG_2_023678.SG × 023691.SG` (`ia_nw`) | Cross-site (`2.1`, Jura expand) | `132.0 → 134.1` (`3` TV 0-null) | `onlyAB_4` (`+91.2/+71.1`, `20/22`) | `+85.0` (`023678`) | Measured (`jura_expand`, 3 edges) |
| `I19117.AG × I25535.AG` (`carpath`) | Cross-site (`205.1`, `mt=N1a1a1a1a`) | `55.3 → 40.0` (`chr1`) | `onlyAB_4` (`+32.5/+36.9`, `22/22`) | `+13.7` (`I19117`) | Measured `grch37_1240k_std` |
| `C3314.AG × C3315.AG` (`xinjiang`) | Within-site (*Kumar 2022* `1st`-deg) | `771.6 → 727.8` (`4/4`, `6/6` sub) | `onlyAB_1` (`+470.8/+174.8`, `22/22`) | — | Measured `grch37_1240k_std` |
| `ARK-17.SG × ARK-36.SG` (`carpath`) | Within-site (Árkus attach) | `524.9 → 569.7` (`5/5`, `6/6` sub) | `onlyAB_3` (`+172.6/+125.4`, `22/22`) | `+149.0` (`ARK-36`) | Measured (+ `ARK-17×29` `167.4 cM`) |
| `PCA0051.SG × PCA0059.SG` (`ia_nw`) | Within-site (Kowalewko `mt=K2a`) | `326.1 → 456.0` (`3/3`) | `onlyAB_2` (`+242.0/+100.0`, `22/22`) | `+95.8` (`siblings`) | Measured (3-sibling triad) |
| `RKC022.AG × RKF150.AG` (`carpath`) | Within-site (Rákóczifalva `[164]`) | `366.8 → 365.1` (`4/4`, `6/6` sub) | `onlyAB_3` (`+114.7/+60.8`, `19/22`) | `+64.2` (`RKF150`) | Measured (+ `CSK022×035` `135.9 cM`) |
| `I32851.TW × I32868.TW` (`pv_ba`) | Within-site (Evdyk-1 Yamnaya) | `324.4 → 324.5` (`5/5`, `6/6` sub) | `onlyAB_3` (`+136.8/+72.4`, `19/22`) | `+54.6` (`I32851`) | Measured (+ `I32851×32871` `210.8 cM`) |
| `I7249.SG × I7278.SG` (`ce_ba`) | Within-site (Brandýsek `Y=R-L2`) | `271.8 → 271.3` (`4/4`, `6/6` sub) | `onlyAB_4` (`+114.2/+68.0`, `22/22`) | `+61.3` (`I7271/78`) | Measured (`160`-yr C14 `3rd`-deg) |
| `Aes1.AG × Aes12.AG` (`ce_ba`) | Within-site (Aesch merge `[5]+[6]`) | `255.9 → 255.9` (`2/2`, pure Neo) | `onlyAB_2` (`+163.6/+71.4`, `22/22`) | `+67.7` (`Aes12`) | Measured (+ `Aes18×4`, `Aes10×23`) |
| `BRC004 × BRC025` (`slavic`) | Within-site (`UDG=minus`, `Y=R-Z331`) | `191.9 → 217.8` (`2/2`) | `onlyAB_3` (`+112.9/+64.8`, `20/22`) | — | Measured (`within_site_udg_minus`) |
| `I11933.AG × I21843.AG` (`ce_neo`) | Within-site (Polgár-FH `[6]+[5]`) | `179.7 → 179.7` (`2/2`, `6/6` sub) | `onlyAB_4` (`+94.5/+57.3`, `22/22`) | — | Measured (+ Basatanya `[10]+[6]`) |
| `I19117.AG × I32779.TW` (`cm × sa`) | Cross-panel (`303.0`, `500–800 yr`) | `83.0 → 83.0` (`chr12`, `6/6` sub) | `onlyAB_4` (`+24.6/+22.0`, `22/22`) | `+13.7` (`I19117`) | `arm`-only `lead` (diachronic offset) |
| `MK5001.AG × VS5001.AG` (`pv_ba`) | Cross-site (`48.0`, `ss.minus`) | `25.2 → 25.2` (all 4 tiers) | `onlyAB_4` (`+39.6/+13.2`, `21/22`) | `+17.9` (`ESY005`) | `arm`-only `lead` (`149`-yr / `ss.minus`) |
| `I14618.AG × I14620.AG` (`sevan`) | Within-site (`grch37_armenia_offset`) | `74.8 → 74.8` (`chr6`, `6/6` sub) | `onlyAB_4` (`+100.5/+42.6`, `17/22`) | — | `arm`-only `lead` (legacy map) |
| `I19323.AG × R11536.SG` (`sevan`) | Cross-site (`117.9`, Study 24 review) | `79.4 → 79.4` (`chr11`, `203 yr`) | `onlyAB_4` (`+33.2/+20.2`, `22/22`) | — | `arm`-only `lead` (legacy map / gap) |
| `I13833.AG.TW × I13836.AG.TW` (`med`) | Within-site (Barç, Albania) | **`27.6 → 0.0`** (local collapse) | `onlyAB_4` (`+30.5/+12.3`, `22/22`) | — | **Excluded** (local-peer collapse) |

---

## 3. Portable `canonical-registry-v1` Evidence Layer (`outputs/evidence_layer.jsonl`)

[`export_evidence_layer.py`](export_evidence_layer.py) packages the `32` locally validated `0/135`-null `>= 12 cM` `grch37_1240k_std` pairs (`80` measured link segments across `65` `person_check` records) plus `4` conservative `arm`-only `lead` records (`36` total pedigree arms) into [`outputs/evidence_layer.jsonl`](outputs/evidence_layer.jsonl) (`kind: "evidence_layer"`, `schema: 1`, `build: "GRCh37"`, `min_cm: "4"`, `map_id: "grch37_1240k_std"`). Dry-run merge verification against `genetic-networks` release `ca634257` confirms `0` map, hold, or arm conflicts, raising unique measured linked pairs from `3,431` to `3,463` (`+32`), reducing family-graph singletons from `8,471` to `8,446` (`-25`), and expanding the top pedigrees (`Csokorgasse/Mödling 424 → 425`, `Rákóczifalva 164 → 166`, `Hallstatt Jura 20 → 22`, `Polgár-Basatanya 10+6 → 16`, `Polgár-Ferenci-hát 6+5 → 11`, `Aesch 5+6+1 → 12`).

---

## 4. Reproducibility & Verification

Run the standalone offline verification suite (zero network access, zero private paths):

```bash
python3 -B 61_network_sweep_32panel/verify.py
```

Key scripts:
- [`DESIGN.md`](DESIGN.md) & [`cohort_spec_partitioned.json`](cohort_spec_partitioned.json) — Pre-registered cohort partitioning and validation gates.
- [`sweep_lineages.py`](sweep_lineages.py) — Part A `32`-panel graph and projected uniparental lineage sweep.
- [`triage_32panel.py`](triage_32panel.py) — Three-topology duplicate-guard audit, built-in link recovery calibration, and prior-audit subtraction.
- [`build_stage2_targets.py`](build_stage2_targets.py) & [`merge_and_audit_stage2.py`](merge_and_audit_stage2.py) — `156`-target sharded Stage-2 queue assembly and `peers.tsv` drift audit.
- [`run_local_sensitivity.py`](run_local_sensitivity.py) & [`run_trios_and_checks.py`](run_trios_and_checks.py) — `8`-pool regional non-minus local-peer sensitivity, strict CE-WHG / Brandýsek / Maykop checks, and `25` unordered `152`-history joint trios.
- [`export_evidence_layer.py`](export_evidence_layer.py) — Exports [`outputs/evidence_layer.jsonl`](outputs/evidence_layer.jsonl).
- [`make_figure.py`](make_figure.py) — Rebuilds [`figures/study61_network_sweep_32panel.png`](figures/study61_network_sweep_32panel.png) and [`.pdf`](figures/study61_network_sweep_32panel.pdf).
- [`verify.py`](verify.py) — Standalone offline integrity, schema, and privacy verifier.
