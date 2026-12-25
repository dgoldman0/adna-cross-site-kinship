# Study 53 — Full 27-Panel Unified Cross-Panel Network Sweep (`53_network_sweep_27panel`)

**Main result.** Across the immutable `27`-panel `genetic-networks` release (`7a520ab9a9f1c345d311d385ad904527ffd23996985d00abd31d7f679e9ccb1e`, `8,180` distinct historical people, `34` reviewed holds, `7,865` projected lineage placements including `80` audited Poseidon/Tàrrega Y-DNA crosswalk placements), this study executes the first near-complete multi-archive autosomal sweep (`8,173 / 8,180` profiles = `99.9%` of the merged graph, unifying `AADR v66.p1` `2M` with all five cached non-`AADR` Poseidon and Cell releases: `2025_Schuetz_Sarmatians`, `2026_Golubinski_Maslomecz`, `2026_Ghalichi_IAEliteNomads`, `2026_Feldman_Oceania`, `2026_Sirak_Colombia`, and `Carrión et al. Cell 2026`, `33,394,878` pairwise comparisons) using the decoupled `genetic-network-discovery/tools/experimental/` pipeline (`pack_panel.py` → `merge_panels.py` → `prescreen_global.py` → `stage2_validate.py`):

1. **Zero unannotated cross-panel duplicate skeletons across all `27` panels and `6` public archives:** On the `691,051`-SNP uniform autosomal intersection across all six source bundles (`0` raw heterozygotes), the `22`-autosome duplicate guard flags `113` within-panel identity rows and **`0` cross-panel holds or review flags** across `33.39M` pairs.
2. **Automatic blind recovery of all `17` known Steppe and Carpathian cross-panel bridges and zero undiscovered cross-panel biological kinship:** Out-of-fold rank-`25` SVD (`355 s` end to end) recovers **`2,278 / 2,364`** scorable within-panel `merged.jsonl` links at primary thresholds (`2,286 / 2,364` relaxed, median control `z = 30.38`) and surfaces every previously documented cross-panel Steppe–Danube bridge (`17 / 17`) at the top of the `33.39M`-pair scan—led by the `406.3 km` Kazakhstan Saka seam **`ESZ001.AG × KOT002`** (`340.89 cM` `4`-way across `chr9` `126.1 cM`, `chr14` `116.3 cM`, and `chr16` `98.5 cM`, `3/3` `0/135`-null all & TV, `GK onlyAB_2 +191.5 / +76.9 LL`), **`ESZ003.AG × KOT002`** (`40.26 cM` `4`-way `chr2`, `0/135`-null, `GK onlyAB_3 +95.2 / +36.3 LL`), the three-study Berel Pazyryk ties (`BRE025 × I0563` `448.1 cM` `4`-way; `BRE024 × I0562` `323.8 cM`; `BRE027 × I0562` `60.0 cM`), and the `162.7 km` published Sarmatian–Avar control **`OFU-168_MNT × TMH-509.SG`** (`pm = 416.5 / 141.0 cM`, `GK onlyAB_3 +100.8 / +54.3 LL`, `22/22` LOCO), alongside `KDS-138_MNT × CGG_2_021922.SG`, `BSB002 × MJ-56`, `C2042 × I6263`, `AKB001 × C4255`, and the `~600`-yr Uralic haplotype pair `I19121 × I33844`.
3. **Zero cross-panel triggers for `swahili_coast`, `2026_Sirak_Colombia`, or `2026_Golubinski_Maslomecz`, and clear separation of ancestry outliers on all `82` remaining targets:** Across `615,372` cross-panel comparisons involving `swahili_coast`, zero pairs cross even relaxed pre-screen thresholds (`r <= 0.975, z >= 4.0, z_tv >= 2.0`). All `82 / 82` non-prior Stage-2 targets return `0.0 cM` `4`-way pHMM IBD and `0` `0/135`-null tracts, falling into three documented background classes: (a) the historically known Polynesian-ancestry Brazil Botocudo individual **`Bot17.SG`** (`americas`) × `oceania_isea` (`9` pairs, led by Society Islands `TAP003.AG` at `GK +83.8 / +25.1` yet `0.0 / 0.0 cM` `pedigree_model` and `0.0 cM` `4`-way, while its brand-new Part A dual-exact lineage match `I10968.AG` [`Y = C-M208`, `mt = B4a1a1`] scores `unrelated` `0.0 / 0.0`), (b) `4,553–12,232`-year diachronic ancient Maghreb (`TAF*`/`IAM*`/`oub002`/`I20824–22580`) × Punic/Roman Mediterranean and `Carrión 2026` burials (`45` pairs), and (c) `7,000–8,500`-year Lagoa Santa (`Sumidouro4/5/6_d.SG`) and `Yaghan890.SG` × Eurasia/Norwich (`25` pairs) plus `3` unrelated background pairs (including `I9033.AG × SB676.SG`, `unrelated 0.0 / 0.0`).
4. **First full sweep of the audited Poseidon/non-AADR Y-DNA crosswalk (`+122` exact `<= 180 yr` Y matches):** Cross-panel `<= 180 yr` exact lineage matches climb from `5,775` (`22` panels) to **`7,347`** (`2,478` Y + `4,869` mt; `1,312` involving the five new panels; `165` between `oceania_isea × pacific`). The audited Y-DNA crosswalk unlocks `122` exact `<= 180 yr` Y matches (lifting `sarmatian_wielbark × carpathian_migration` to `262` exact and `3,005` total contacts, and `sarmatian_wielbark × iron_age_nw_europe` to `118` exact); none of the `122` crosswalked-Y exact matches triggers autosomally at `r <= 0.975, z >= 4.0`, consistent with shared Iron Age / Migration Period paternal clades (`R-CTS1450`, `R-P312`, `E-V13`, `R-YP1269`) rather than close kin.

![Study 53 summary figure](figures/study53_network_sweep_27panel.png)

---

## 1. Release Growth & 27-Panel Projected Uniparental Sweep (Part A)

Enumerating disjoint cross-panel matches (`<= 180 yr` possible birth gap, excluding `34` held pairs; [`outputs/graph_summary.tsv`](outputs/graph_summary.tsv), [`outputs/lineage_panel_counts.tsv`](outputs/lineage_panel_counts.tsv), [`outputs/lineage_exact_180yr.tsv`](outputs/lineage_exact_180yr.tsv), [`outputs/lineage_dual_exact_180yr.tsv`](outputs/lineage_dual_exact_180yr.tsv)):

| Metric | Study 27 (`5` panels) | Study 46 (`19` panels) | Study 49 (`22` panels) | Study 53 (`27` panels, `7a520ab9...`) |
|---|---:|---:|---:|---:|
| Distinct historical profiles (`historical roots`) | 837 (`763`) | 6,088 (`5,770`) | 6,463 (`6,163`) | **8,180** (`7,880`) |
| Autosomal sweep profiles (`pairwise comparisons`) | — | 5,898 (`17.39M`) | 6,273 (`19.67M`) | **8,173** (`33.39M`, `6` archives) |
| Measured linked pairs (`intervals`) | — | 2,120 (`4,700`) | 2,152 (`4,755`) | **2,379** (`4,982`) |
| Connected measured components (`largest`) | — | 305 (`269`) | 320 (`269`) | **411** (`269`) |
| Reviewed identity holds | — | 29 | 32 | **34** |
| Projected reference placements (`Y` / `mt`) | — | 5,590 (`2,101` / `3,489`) | 5,988 (`2,258` / `3,730`) | **7,865** (`3,031` [incl. `80` cw] / `4,834`) |
| Cross-panel `<= 180 yr` exact matches (`Y` / `mt`) | — | 4,843 (`1,581` / `3,262`) | 5,775 (`1,955` / `3,820`) | **7,347** (`2,478` / `4,869`; `1,312` new) |
| Cross-panel `<= 180 yr` nested matches (`Y` / `mt`) | — | 73,031 (`37,268` / `35,763`) | 89,008 (`47,210` / `41,798`) | **149,345** (`84,790` / `64,555`) |
| Cross-panel `<= 180 yr` exact dual-lineage (`Y + mt`) | — | 7 | 12 | **13** (`+1`: `Bot17.SG × I10968.AG`) |
| Cross-panel `<= 180 yr` exact with BAM supplemental / Y crosswalk | — | 465 / — | — | **554** / **122** |

Standalone alternative panel `alternatives/levant_modern.jsonl` carries `159` deduplicated public HGDP/SGDP modern participants and `25` audited `>= 8 cM` entries alongside the `1,916` modern participants in `merged.jsonl` without modifying primary union counts.

---

## 2. Unified `33.39M`-Pair Pre-Screen, Duplicate Guard & Stage-2 Audit (Part B)

Running `pack_panel.py` + `merge_panels.py` (`34 s`), `prescreen_global.py --uniform-bundle-mask --rank 25` (`355 s`), and 4-shard parallel `stage2_validate.py` (`241 s`) on `geekom` (`outputs/control_calibration.tsv`, `outputs/cross_panel_identity.tsv`, `outputs/cross_panel_triggers.tsv`, `outputs/cross_panel_validated.tsv`, `outputs/cross_panel_tracts.tsv`, `outputs/bundle_inputs.tsv`):

- **Bundle coverage:** `7,481` `AADR v66.p1` + `235` Study 51 Poseidon (`Schütz`/`Golubiński`/`Ghalichi`) + `61` `2026_Feldman_Oceania` + `212` `2026_Sirak_Colombia` + `184` `Carrión et al. Cell 2026` = **`8,173` profiles** (`0` raw heterozygotes; `691,051` uniform autosomal SNPs for duplicate centering; `1,229,976` autosomal markers for OOF-SVD and Stage-2). Only the `7` non-AADR Tàrrega `PRJEB107193` profiles (`ROQ2/3/4/5/7/12/13`) sit outside this genotype grid.
- **Calibration & duplicate guard:** OOF rank-`25` SVD (`all`: `med_z = -0.0093`, `mad_scale = 0.9090`; `tv`: `med_z = -0.0045`, `mad_scale = 0.8024`) recovers `2,278 / 2,364` scorable built-in links at primary thresholds (`2,286 / 2,364` relaxed, median `z = 30.38`) and logs `0` cross-panel duplicate holds and `0` cross-panel identity review rows (`113` within-panel rows).
- **Trigger & Stage-2 summary:** `329` cross-panel triggers (`232` Tier 1 `km <= 10` split-panel cemetery seams, `51` Tier 2 new-panel/non-AADR triggers, `37` Tier 2b new legacy triggers, `1` prior audited, `8` Tier 3 benchmarks) plus `3` Tier 4 dual-exact lineage pairs → **`99` pairs audited via `stage2_validate.py`** (`30` nearest unrelated non-minus peers, `15`-peer `135`-interval null calibration, `pedigree_model`, and `22`-chromosome LOCO `genetic_kinship`).

### Key Stage-2 Validated Cross-Panel Outcomes (`outputs/cross_panel_validated.tsv`)

| Pair (`panels`) | Distance / Gap | `4-way` cM (max) | `0/135` null | `pm` all / TV cM | `GK` (`LLR all / TV`) | LOCO | Assessment |
|---|---|---:|---:|---:|---|---:|---|
| `BRE025.AG × I0563.AG` (`sa × kz`) | `0.0 km` / `300 yr`* | `448.1` (`115.2`) | `5/5` | `745.5 / 171.0` | `onlyAB_3` (`+158.1 / +72.9`) | `22/22` | Known Study 48/49 Berel Pazyryk 3rd-deg seam (*AADR date offset). |
| `ESZ001.AG × KOT002` (`kz × ke`) | `406.3 km` / `0 yr` | `340.9` (`126.1`) | `3/3` | `745.0 / 235.0` | `onlyAB_2` (`+191.5 / +76.9`) | `14/22, 22/22` | Known Study 51 Saka seam (`chr9/14/16`, top un-imputed distant lead). |
| `BRE024.AG × I0562.AG` (`sa × kz`) | `0.0 km` / `300 yr`* | `323.8` (`138.3`) | `3/3` | `723.0 / 0.0` | `onlyAB_2` (`+196.8 / +86.9`) | `22/22` | Known Study 48/49 Berel Pazyryk 2nd-deg seam (*AADR date offset). |
| `BRE027 × I0562.AG` (`ke × kz`) | `65.5 km` / `0 yr` | `60.0` (`60.0`) | `1/1` | `234.5 / 32.5` | `onlyAB_4` (`+52.7 / +14.7`) | `22/22` | Known Study 51 Stage-3 diploid-supported Berel bridge (`308.0 cM`). |
| `ESZ003.AG × KOT002` (`kz × ke`) | `406.3 km` / `0 yr` | `40.3` (`40.3`) | `1/1` | `444.5 / 56.0` | `onlyAB_3` (`+95.2 / +36.3`) | `22/22` | Known Study 51 Saka seam (`chr2` `40.3 cM` `4`-way). |
| `AKB001.AG × C4255.AG.SG` (`kz × xj`) | `735.4 km` / `0 yr` | `25.1` (`25.1`) | `1/1` | `59.5 / 64.0` | `onlyAB_4` (`+21.2 / +19.3`) | `22/22` | Known Study 46/49 Tasmola–Xinjiang clan bridge (`chr10`). |
| `OFU-168_MNT × TMH-509.SG` (`sw × cm,jw`) | `162.7 km` / `368 yr` | `0.0` (`0.0`) | `0/0` | `416.5 / 141.0` | `onlyAB_3` (`+100.8 / +54.3`) | `22/22` | Published Schütz 2025 4th-deg control (`506.2 cM >= 12 cM`), recovered blind. |
| `CGG_2_021922.SG × KDS-138_MNT` (`ia × sw`) | `61.6 km` / `0 yr` | `0.0` (`0.0`) | `0/0` | `230.0 / 154.5` | `onlyAB_4` (`+29.6 / +21.3`) | `22/22` | Known Study 51 Stage-3 diploid Sarmatian bridge (`275.1 cM`). |
| `BSB002.AG × MJ-56.SG` (`kz × sa`) | `160.5 km` / `0 yr` | `0.0` (`0.0`) | `0/0` | `187.0 / 0.0` | `onlyAB_2` (`+181.5 / +59.4`) | `22/22` | Known Study 48 Stage-3 diploid Sarmatian bridge (`1,622.5 cM`). |
| `I19121.AG × I33844.TW` (`cm × sa`) | `328.5 km` / `~600 yr` | `0.0` (`0.0`) | `0/0` | `102.5 / 88.5` | `onlyAB_4` (`+7.8 / +11.5`) | `22/22` | Known Study 49 diachronic Uralic ancestral haplotype (*Gyuris 2025*). |
| `Bot17.SG × TAP003.AG` (`am × oc`) | `11,339 km` / `0 yr` | `0.0` (`0.0`) | `0/0` | `0.0 / 0.0` | `onlyAB_2` (`+83.8 / +25.1`) | `22/22` | Shared Eastern Polynesian ancestry (Botocudo × Society Islands; `0 cM` IBD). |
| `Bot17.SG × I10968.AG` (`am × oc`) | dual `C-M208+B4a1a1` | `0.0` (`0.0`) | `0/0` | `0.0 / 0.0` | `unrelated` (`0.0 / 0.0`) | `6/22, 22/22` | New Part A dual-exact lineage pair; unrelated on Stage-2 (`sub = 1.062`). |
| `I9033.AG × SB676.SG` (`ab × jw`) | `2,360 km` / `2,328 yr` | `0.0` (`0.0`) | `0/0` | `0.0 / 0.0` | `unrelated` (`0.0 / 0.0`) | `22/22` | Unrelated (`0 cM` IBD, `sub = 1.007`). |

*(Full 99-row audit in [`outputs/cross_panel_validated.tsv`](outputs/cross_panel_validated.tsv) and all 14 `4`-way tracts in [`outputs/cross_panel_tracts.tsv`](outputs/cross_panel_tracts.tsv).)*

---

## 3. Portable `genetic-networks` Cross-Panel Evidence Layer (`outputs/evidence_layer.jsonl`)

Validated Steppe–Altai–Xinjiang–Sarmatian–Carpathian cross-panel bridges compiled across Studies 46, 48, 51, and 53 are packaged via [`export_evidence_layer.py`](export_evidence_layer.py) as a standalone `canonical-registry-v1` `role: evidence` layer (`kind: "evidence_layer"`, `schema: 1`, `build: "GRCh37"`, `min_cm: "4"`, `map_id: "grch37_1240k_std"`). It emits `33` `person_check` records, `62` measured `>= 12 cM` `link` segments across `17` cross-panel pairs (`5` Study 48 `Adaptive Kinship` windows for `AKB001 × C4255`, `C2042 × I6263`, `BRE024 × I0562`, `BRE025 × I0563`, and `BSB002 × MJ-56`; `4` Study 53 `0/135`-null `4`-way Saka tracts for `ESZ001/ESZ003 × KOT002`; and `53` Study 51 Stage-3 diploid `ancIBD` non-MHC `>= 12 cM` `>= 220` SNP/cM tracts across `10` Stage-3-only bridges), and `27` pedigree `arm` records (`17` `screen_segment`, `4` Schütz 2025 `recorded` Sarmatian–Avar controls kept arm-only where endpoints carry `grch37_jewish_imputed` links, and `6` Stage-2 validated Steppe `lead` arms).

---

## 4. Reproducibility & Verification

All outputs, portable evidence-layer JSONL, and provenance manifests (`outputs/registry_inputs.tsv`, `outputs/bundle_inputs.tsv`) are tracked in Git. Re-verify standalone without network access or hardcoded paths:

```bash
python3 -B 53_network_sweep_27panel/verify.py --registry ../genetic-networks
```

Scripts:
- [`sweep_lineages.py`](sweep_lineages.py) — Part A `27`-panel graph and projected lineage sweep (including audited Y-DNA crosswalk).
- [`build_27panel_bundle.py`](build_27panel_bundle.py) — Part B1 multi-archive `8,173`-profile harmonization via `tools/experimental/{pack_panel.py, merge_panels.py}`.
- [`triage_prescreen.py`](triage_prescreen.py) — Part B2 duplicate-guard audit, built-in calibration, and trigger triage on `prescreen_global.py` outputs.
- [`finalize_outputs.py`](finalize_outputs.py) — Part B3 assembly of tracked Stage-2 diagnostic and tract tables from `stage2_validate.py`.
- [`export_evidence_layer.py`](export_evidence_layer.py) — Exports [`outputs/evidence_layer.jsonl`](outputs/evidence_layer.jsonl) (`role: evidence`, `map_id: grch37_1240k_std`).
- [`make_figure.py`](make_figure.py) — Rebuilds [`figures/study53_network_sweep_27panel.png`](figures/study53_network_sweep_27panel.png) and [`.pdf`](figures/study53_network_sweep_27panel.pdf).
- [`verify.py`](verify.py) — Standalone regression and provenance verifier.
