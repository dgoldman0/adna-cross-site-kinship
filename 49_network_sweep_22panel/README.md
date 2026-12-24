# Study 49 — Full 22-Panel Cross-Panel Network Scan (`49_network_sweep_22panel`)

**Main result.** Across the immutable `22`-panel `genetic-networks` release (`d9ddd37cd2a9c5d9e5466706c9f0d8bbc1c789629c45fbaa80bf65ef146f8d9c`, `6,463` distinct historical people, `6,273` present in `AADR v66.p1` `2M` = `19,672,128` pairwise comparisons), the full cross-panel scan reports **zero unannotated cross-panel duplicate skeletons** (`0` holds, `0` flagged rows across all `22` autosomes), recovers **`2,030 / 2,115`** scorable built-in within-panel `merged.jsonl` links at primary thresholds (`2,040 / 2,115` at relaxed thresholds), replicates every Study 46 cross-panel finding under the expanded `22`-panel nearest-`30`-peer embedding, and audits all `19` autosomal/lineage leads involving the four newly integrated additions (`maghreb_canaries`, `nubia_kulubnarti`, `steppe_altai`, and `SB604.SG`):

1. **All three `iron_age_kazakhstan × steppe_altai` cross-panel kinship bridges surface automatically at the top of the `19.67M`-pair scan:** the `160.5 km` Kazakhstan–Russia Sarmatian 2nd-degree seam pair **`BSB002.AG × MJ-56.SG`** (`GK onlyAB_2 +211.8 / +58.5 LL`, `22/22` LOCO, `8` `0/135`-null tracts — independently resolved at `1,622.5 cM >= 8 cM` in Study 48 Stage 3), and the two cross-publication Berel cemetery relatives linking `Gnecchi-Ruscone & Hofmanová PNAS 2025` contextual `100–500 CE` burials to `Unterländer Nat Commun 2017` `400–300 BCE` Pazyryk burials (**`BRE024.AG × I0562.AG`**, 2nd-degree, `291.2 cM` 4-way, `GK +188.7 / +88.0 LL`, `12` `0/135`-null tracts; **`BRE025.AG × I0563.AG`**, 3rd-degree, `360.6 cM` 4-way, `GK +163.8 / +81.0 LL`, `18` `0/135`-null tracts).
2. **A `~600`-year Uralic ancestral-haplotype continuity bridge emerges between `steppe_altai` and `carpathian_migration`:** `I33844.TW` (`Ipkul'`, Tyumen Oblast, `250–320 CE` Late Sargatka, `Y = N-Z1936`, *Gyuris et al. Cell 2025*) and `I19121.AG` (`Uelgi`, Chelyabinsk Oblast, `879–1150 calCE` Trans-Ural Karayakupovo Horizon, `Y = N-Y24361` downstream of `N-Z1936`, *Gyuris et al. Cell 2025*, `328.5 km`) register `pm_all_c10 = 76.0 cM`, `pm_tv_c6 = 75.5 cM`, `GK onlyAB_4 +7.4 / +13.4 LL` (`22/22` LOCO), and a non-MHC `chr6q` stretch (`chr6:86.5–131.5 cM`, `45.0 cM`, `0/135` null on all SNPs and transversions) alongside a companion `Ipkul' × Uelgi` contact to `I19115.AG` (`Y = N-Y24374`). Given the `~550–700` year separation (`~20` generations) and `0.0 cM` 4-way Viterbi score, this signal reflects multi-century Late Sargatka–to–Early Magyar ancestral haplotype continuity already highlighted by *Gyuris et al. 2025* rather than recent family kinship.
3. **Zero cross-panel biological kinship links connect `SB604.SG`, `maghreb_canaries`, or `nubia_kulubnarti` to outside panels, and zero new European, Mediterranean, or Jewish cross-panel links emerge:** across `5,880` disjoint non-Jewish profiles, `SB604.SG`'s highest contemporary trigger (`LP123_8.TW`, São Miguel de Odrinhas, Portugal) drops to `0.0 cM` 4-way and `0.0 / 0.0 cM` `pedigree_model` under nearest-`30` peers (`gmed = 1.0171`), matching the background Mediterranean/Iberian affinity pattern observed for `SB605.SG` and `SB676.SG`. `nubia_kulubnarti` produces zero cross-panel triggers across all `21` other panels, `maghreb_canaries` yields one `3,550`-year diachronic trigger (`KEB.4.WGC.SG × PCA0034.SG`) that collapses to `0.0 cM` / `unrelated`, and the `6` `dulan × steppe_altai` triggers (`BB2005–2011 × GD2-4.AG`, `1,500.6 km`) plus `6` remaining Steppe/Mongolia/Carpathian leads all collapse to `0` `0/135`-null tracts and `0.0 cM` 4-way under nearest-`30` peers.
4. **Full replication of Study 46's Steppe cross-border bridges with the `+280`-profile Steppe subspace:** `C2042.AG` (`xinjiang`) × `I6263.AG` (`xiongnu_mongolia`, `302.4 km`) replicates at `pm = 220.0 / 97.0 cM`, `GK onlyAB_4 +55.4 / +29.4 LL` (`22/22` LOCO, `5` `0/135`-null tracts), and the Karaganda Tasmola clan (`AKB001.AG`, `NUR002.AG`, `KSH001.AG`) × `C4255.AG.SG` (`xinjiang`, `713–735 km`) replicates across all three clan members (`22/22` LOCO) against negative control `KSH003.AG` (`GK +1.7 / +2.9 LL`).

![Study 49 summary figure](figures/study49_network_sweep_22panel.png)

---

## 1. Release Growth & 22-Panel Uniparental Sweep (Part A)

Enumerating disjoint cross-panel matches across all `6,463` profiles (`outputs/graph_summary.tsv`, `outputs/lineage_panel_counts.tsv`, `outputs/lineage_exact_180yr.tsv`) captures the `22`-panel lineage contact landscape (`56` contextual arms supplied with calendar fallback ranges):

| Metric | Study 27 (`5` panels) | Study 46 (`19` panels) | Study 49 (`22` panels, `d9ddd37c...`) |
|---|---:|---:|---:|
| Distinct historical profiles (`historical roots`) | 837 (`763`) | 6,088 (`5,770`) | **6,463** (`6,163`) |
| `AADR v66.p1` `2M` profiles (`pairwise comparisons`) | — | 5,898 (`17.39M`) | **6,273** (`19.67M`) |
| Measured linked pairs (`intervals`) | — | 2,120 (`4,700`) | **2,152** (`4,755`) |
| Connected measured components (`largest`) | — | 305 (`269`) | **320** (`269`) |
| Reviewed identity holds | — | 29 | **32** |
| Projected reference placements (`Y` / `mt`) | — | 5,590 (`2,101` / `3,489`) | **5,988** (`2,258` / `3,730`) |
| Cross-panel `<= 180 yr` exact matches (`Y` / `mt`) | — | 4,843 (`1,581` / `3,262`) | **5,775** (`1,955` / `3,820`; `606` new-panel) |
| Cross-panel `<= 180 yr` nested matches (`Y` / `mt`) | — | 73,031 (`37,268` / `35,763`) | **89,008** (`47,210` / `41,798`) |
| Cross-panel `<= 180 yr` exact dual-lineage (`Y + mt`) | — | 7 | **12** (`4` Leobersdorf seam, `1` `C2031 × M15-1`, `7` European/Med) |

Among the `12` exact dual-lineage (`Y + mt <= 180 yr`) cross-panel pairs, `4` are within-cemetery Leobersdorf Avar split-panel contacts (`carpathian_migration × jewish`), `6` scorable European/Mediterranean cross-site pairs score as unrelated (`0.0 cM`), and the single new cross-panel dual-exact pair—**`C2031.AG` (`xinjiang`) × `M15-1.SG` (`steppe_altai`, both `Y = R-Y81807` and `mt = I1b`, `0` yr gap)**—falls below the `20,000`-SNP autosomal threshold (`4,477` overlapping all-SNPs, `1,008` TVs because `C2031.AG` has `32,847` autosomal SNPs total), with a direct raw mismatch check (`p_all = 0.1514`, `p_tv = 0.1220`) sitting at regional unrelated background (`0.1445–0.1492` all, `0.1156–0.1253` TV). `SB604.SG` (`mt = J1c5c1`, `Y = J-ZS4306`) has `0` exact `<= 180 yr` cross-panel lineage matches across all `21` non-Jewish panels.

---

## 2. Full `19.67M`-Pair Duplicate Guard, Calibration & Stage-2 Audit (Part B)

Running the unified single-pass `22`-chromosome exact GEMM + 3-fold out-of-fold rank-`25` SVD screen across all `6,273` AADR `2M` profiles (`outputs/control_calibration.tsv`, `outputs/cross_panel_identity.tsv`, `outputs/cross_panel_triggers.tsv`, `outputs/cross_panel_validated.tsv`):

- **Duplicate-skeleton guard:** `0` cross-panel holds and `0` close-usable flagged rows across all `19,672,128` pairs and all dates.
- **Built-in calibration:** Out-of-fold rank-`25` SVD (`all`: `med_z = -0.0140, mad_scale = 0.9005`; `tv`: `med_z = -0.0094, mad_scale = 0.7926`) recovers **`2,030 / 2,115`** scorable within-panel `merged.jsonl` links at primary cutoffs (`r <= 0.96, z >= 5.0, z_tv >= 2.5`) and **`2,040 / 2,115`** at `r <= 0.97, z >= 4.0, z_tv >= 2.0` (`control_median_z = 27.64`).
- **Trigger & Stage-2 triage:** `252` total cross-panel triggers across Tiers 1–4 (`201` prior `km = 0` `carpathian_migration × jewish` cemetery seams logged and skipped for redundant Stage-2 re-scoring; all `51` remaining leads—including all `19` new-panel leads—audited against `30` nearest unrelated non-minus SVD peers plus `15`-peer `135`-interval segment null tests).

### Key New-Panel & Anchor Stage-2 Outcomes (`outputs/cross_panel_validated.tsv`)

| Pair (`panels`) | Distance / Gap | OOF `r` (`z / z_tv`) | `4-way` cM (max) | `pm` all / TV cM | `GK` (`LLR all / TV`) | LOCO | `0/135` tracts | Assessment |
|---|---|---:|---:|---:|---|---:|---:|---|
| `BRE025.AG × I0563.AG` (`sa × kz`) | `0.0 km` / `300 yr`* | `0.9207` (`21.7 / 9.5`) | `360.6` (`115.2`) | `730.5 / 267.0` | `onlyAB_3` (`+163.8 / +81.0`) | `22/22` | **18** | Known Study 48 Berel Pazyryk 3rd-deg seam (*AADR date discrepancy). |
| `BRE024.AG × I0562.AG` (`sa × kz`) | `0.0 km` / `300 yr`* | `0.8693` (`23.8 / 11.4`) | `291.2` (`106.7`) | `649.5 / 0.0` | `onlyAB_2` (`+188.7 / +88.0`) | `22/22` | **12** | Known Study 48 Berel Pazyryk 2nd-deg seam (*AADR date discrepancy). |
| `BSB002.AG × MJ-56.SG` (`kz × sa`) | `160.5 km` / `0 yr` | `0.8641` (`18.2 / 9.0`) | `75.2` (`75.2`) | `314.5 / 0.0` | `onlyAB_2` (`+211.8 / +58.5`) | `22/22` | **8** | Stage 3-validated 2nd-deg cross-border KZ–RU Sarmatian bridge. |
| `I19121.AG × I33844.TW` (`cm × sa`) | `328.5 km` / `~600 yr` | `0.9766` (`7.6 / 3.9`) | `0.0` (`0.0`) | `76.0 / 75.5` | `onlyAB_4` (`+7.4 / +13.4`) | `22/22` | **1** | Diachronic Late Sargatka–Uelgi Uralic ancestral haplotype (`chr6q` `45 cM`, *Gyuris 2025*). |
| `LP123_8.TW × SB604.SG` (`mm × jw`) | `1,732.7 km` / `0 yr` | `0.9596` (`6.1 / 2.8`) | `0.0` (`0.0`) | `0.0 / 0.0` | `onlyAB_4` (`+6.1 / +2.9`) | `NA` | **0** | Top `SB604.SG` cross-panel hit (`5,880` tested); unrelated Mediterranean background (`gmed = 1.017`). |
| `BB2005–2011 × GD2-4.AG` (`du × sa`, `6` pairs) | `1,500.6 km` / `0 yr` | `0.967–0.974` | `0.0` (`0.0`) | `0.0 / 0.0` | `<= +11.7 / <= +6.7` | `NA` | **0** | Unrelated Tibetan/High-Plateau ancestry background (`gmed = 1.017–1.038`). |
| `KEB.4.WGC.SG × PCA0034.SG` (`mc × ia`) | `2,333.0 km` / `3,550 yr` | `0.9310` (`5.0 / 2.6`) | `0.0` (`0.0`) | `0.0 / 0.0` | `unrelated` (`0.0 / 0.0`) | `NA` | **0** | Only `maghreb_canaries` trigger; unrelated (`gmed = 1.036`). |
| `C2042.AG × I6263.AG` (`xj × mn`, anchor) | `302.4 km` / `0 yr` | `0.9649` (`10.4 / 3.6`) | `0.0` (`0.0`) | `220.0 / 97.0` | `onlyAB_4` (`+55.4 / +29.4`) | `22/22` | **5** | Study 46 Altai bridge replicated under `22`-panel peer space. |
| `AKB001/NUR002/KSH001 × C4255` (`kz × xj`) | `713–735 km` / `0 yr` | `0.970–0.980` | `25.1` (`AKB001`) | `51–129 / 35–61` | `onlyAB_4` (`+18.8–28.5 / +2.9–18.4`) | `22/22` | **2–3** | Study 46 Tasmola–Xinjiang clan bridge replicated vs. `KSH003` (`+1.7 / +2.9`). |

*(Full breakdowns in [`outputs/cross_panel_validated.tsv`](outputs/cross_panel_validated.tsv), [`outputs/cross_panel_tracts.tsv`](outputs/cross_panel_tracts.tsv), [`outputs/sb604_top_cross_panel.tsv`](outputs/sb604_top_cross_panel.tsv), and [`outputs/cross_panel_trios.tsv`](outputs/cross_panel_trios.tsv).)*

---

## 3. Reproducibility & Verification

All outputs and SHA-256 provenance manifests (`outputs/registry_inputs.tsv`, `outputs/aadr_inputs.tsv`) are tracked in Git. Re-verify standalone without network access or hardcoded paths:

```bash
python3 -B 49_network_sweep_22panel/verify.py --registry ../genetic-networks
```

Scripts:
- [`sweep_lineages.py`](sweep_lineages.py) — Part A `22`-panel uniparental & graph sweep.
- [`scan_22panel.py`](scan_22panel.py) — Part B unified `6,273`-profile (`19.67M`-pair) duplicate guard, OOF rank-`25` SVD screen, `SB604.SG` sweep, lineage reconciliation, and nearest-`30`-peer Stage-2 audit.
- [`make_figure.py`](make_figure.py) — Rebuilds [`figures/study49_network_sweep_22panel.png`](figures/study49_network_sweep_22panel.png) and [`.pdf`](figures/study49_network_sweep_22panel.pdf).
- [`verify.py`](verify.py) — Standalone regression and provenance verifier.
