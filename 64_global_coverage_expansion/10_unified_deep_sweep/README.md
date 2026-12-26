# Study 64 Wave 5 — Unified 41-Panel Topology-Partitioned Global Deep Sweep (`10_unified_deep_sweep`)

Wave 5 audits the integrated `41`-panel `genetic-networks` release (`a165601a485027b7ff3e443fe09cb8cd09b209a40a74c68fa9187f77eada8f4e`: `13,713` distinct historical profiles, `3,720` linked pairs across `41` `main` panels and `6` `role: evidence` layers) through a single topology-partitioned global OOF-SVD prescreen, sharded global Stage-2 `4`-way pHMM validation, `15`-pool regional ancestry-matched local-peer sensitivity audits, and `54` unordered `152`-history joint `Genetic Kinship` trios. It exports `outputs/evidence_layer.jsonl` (`global_expansion_evidence`, `grch37_1240k_std`), adding **`582` zero-null `>= 12 cM` segments across `85` locally audited pairs** (`1` cross-panel reunion, `17` cross-site bridges, `8` within-site component merges, and `59` within-site pedigree rescues) plus **`4` cross-library bleed / duplicate `hold` arms**.

## Pipeline & Calibration Summary

1. **Cohort assembly & uniparental sweep ([`outputs/graph_summary.tsv`](outputs/graph_summary.tsv), [`outputs/lineage_dual_exact_180yr.tsv`](outputs/lineage_dual_exact_180yr.tsv)):**
   - Partitioned all `13,706` genotyped `GRCh37` profiles (`13` source bundles, `snp_sha256 = 8ded7425...`, `691,044` uniform duplicate-guard markers, `0` het) into `10,250` family-isolated basis singletons and `3,456` connected relatives across `881` components.
   - Cross-panel uniparental sweep (`<= 180 yr`) enumerated `7,105` exact Y-DNA and `11,506` exact mtDNA links, with `28` dual-exact pairs (`4` touching Study 64 panels; all `4/4` autosomally unrelated at `r_all = 0.995–1.012` in [`outputs/triage/dual_exact_autosomal.tsv`](outputs/triage/dual_exact_autosomal.tsv)).
2. **Global rank-`25` reference-projection OOF-SVD prescreen ([`outputs/prescreen_manifest.tsv`](outputs/prescreen_manifest.tsv), [`outputs/calibration.tsv`](outputs/calibration.tsv), [`outputs/triage/control_calibration.tsv`](outputs/triage/control_calibration.tsv)):**
   - Scored all `93.92M` pairs in `916.7 s` (`med_z = -0.0138` all-SNP, `-0.0096` TV), emitting `88,243` prescreen leads.
   - Built-in positive-control recovery reached **`97.3%` (`3,604/3,705`)** primary / **`97.7%`** relaxed overall and **`99.6%` (`255/256`)** across the `9` Study 64 surface panels (`median z_all = 38.67`).
3. **Curated Stage-2 global validation ([`outputs/stage2/stage2_global_summary.tsv`](outputs/stage2/stage2_global_summary.tsv)):**
   - Validated `356` prioritized pairs across `4` parallel shards (`T0_identity_audit = 4`, `T1_xpanel_seams = 83`, `T2_s64_parked_xsite = 59`, `T3_s64_new_global_xsite = 67`, `T4_s64_wsite_merges = 45`, `T5_s64_parked_wsite_rescues = 98`), returning `123` positive global `4`-way hits (`122 >= 12 cM`).
4. **Regional local-peer sensitivity ([`outputs/local_sensitivity/local_sensitivity_summary.tsv`](outputs/local_sensitivity/local_sensitivity_summary.tsv)) & joint trios ([`outputs/trios/trios_summary.tsv`](outputs/trios/trios_summary.tsv)):**
   - Evaluated `135` unique pairs (`123` global positives + `12` high-GK `0 cM` leads) across `15` regional pools (`236` pair-pool evaluations: `7` regional non-minus pools + `8` tight local all-UDG / sub-regional pools), requiring dual-pool `>= 12 cM` `0/135`-null replication on both all-SNP and TV channels.
   - Ran `54` unordered `152`-history joint `Genetic Kinship` trios (`108` all-SNP + TV rows) across every multi-relative discovery cluster.

## Key Outcomes ([`outputs/final_disposition.tsv`](outputs/final_disposition.tsv))

| Disposition | Count | Summary |
|---|---:|---|
| `promoted_measured_link` | **85** | `582` zero-null `>= 12 cM` tracts (`grch37_1240k_std`, `screen_segment` arms): `1` cross-panel reunion, `17` cross-site bridges, `8` within-site component merges, `59` within-site rescues |
| `hold_emitted` | **4** | Confirmed flat genome-wide cross-library bleed / duplicate holds (`0.0 cM` 4-way, `sub = 0.66–0.70`, `GK = onlyAB_1 22/22`) |
| `withheld_arm_only_lead` / `recorded` | **7** | Retained as arm-only `lead` (`6`) or `recorded` (`1`) due to identifiability, substitution balance, chronology, or local-allUDG drop |
| `excluded_founder_drift` | **17** | Extreme founder/bottleneck pockets matching intra-pocket `r_all` baselines (Jomon `5`, Cape LSA HG `2`, Tarim EMBA `1`, Cape York Australia `3`, Kamchatka/Okhotsk `4`, Boismana-2 diachronic `2`) |
| `excluded_local_peer_collapse` | **15** | Global `4`-way hits collapsing to `0.0 cM` under regional non-minus or tight local all-UDG peers (incl. `FUT002 × I4096`, `DA337 × DA356`, `I15933 × yak022`, `Huaqiao × Huatuyan`, `DZN004 × NDZ009`, `BQ4619 × BQ4649`, `L1 × L2`) |
| `null_global_0cm` | **228** | Returned `0.0 cM` in global Stage-2 validation (`81/83` cross-panel seams returned `0.0 cM`) |

### Highlighted Findings

- **Cross-panel same-site reunion (`1`):** `R11653.SG` (`jewish`) × `R11713.SG` (`south_caucasus`, Beniamin Necropolis, Shirak Province, Armenia; both `AntonioPritchardeLife2024`, ~50 CE): `232.5 cM` across `3` zero-null tracts (`c7`, `c13`, `c14`), `6/6` balanced substitution classes (`0.70–0.80` inside tracts vs `0.996` genome-wide), replicated identically on `local_caucasus_nm` and `local_caucasus_alludg`.
- **Promoted cross-site bridges (`17`):**
  - *Mae Hong Son Log Coffin caves* (`mainland_se_asia`, Tham Lod ↔ Yappa Nhae 2, `4.9 km`, aligns with `CarlhoffKrauseNatComm2023`): `THL002.SG × YPN001.SG` (`305.6 cM`), `THL002.SG × YPN030.SG` (`286.7 cM`), `THL002.SG × YPN021.SG` (`269.4 cM`); trios uniquely center `THL002.SG` (`+41.3`/`+35.5 TV LLR`).
  - *Okunevo Minusinsk Basin tri-site network* (`siberia_far_east`, `47–70 km`, unannotated across sites in AADR): `RISE662.AG × RISE683.SG` (`125.6 cM`, `6/6`), `RISE664.SG × RISE683.SG` (`116.2 cM`, `6/6`), `RISE516.SG × RISE662.AG` (`36.2 cM`, `6/6`, shared mtDNA `H6a1b`); three-site trio `(RISE516, RISE662, RISE683)` uniquely centers `RISE662.AG` (`+28.1 TV LLR`).
  - *Afanasievo long-range pastoralist bridges* (`siberia_far_east`, `tvG=0`): `I11752.AG × I32499.TW` (*Inskoy-Dol ↔ Kamyshta-1*, `565.7 km`, `60.7 cM`, `6/6` at `0.37–0.49` across all classes, trios `+11.7/+5.0 TV`), `I25161.AG × I32819.TW` (*Inskoy-Dol ↔ Elo-1*, `185.1 km`, `47.2 cM`, `5/6`, `22/22` LOCO).
  - *Mongolia & Lake Baikal* (`central_asia_bmac_steppe`, `siberia_far_east`): *Arbulag-2007-9 ↔ 10* (`ARS007.AG × ARS008.AG`, `0.1 km`, `236.9 cM`, `6/6`), *Marzyn-Khutul ↔ Kharuulyn-Gozgor* (`50.2 km`, `I13698.AG × I14000.AG` `88.9 cM` & `I11698.AG × I14000.AG` `64.7/149.2 cM`, trio `+57.7 TV`), *Shamanka-2 ↔ Glazkovo* (`DA248.SG × DA341.SG`, `75.4 km`, `93.5 cM`, trio `+11.3 TV`), *Zhigalovo ↔ Makrushyno* (`STB001.AG × mak026.SG`, `126.3 km`, `47.9 cM`, shared mt `C4`).
  - *Upper Ob / Altai Neolithic* (`siberia_far_east`): *Ust'-Isha ↔ Solontcy-5* (`I1965.SG × I2073.AG`, `41.9 km`, `74.7 cM`, trio `+37.9 TV`), *Tuzovskie-Bugry-1 ↔ Novoaltaysk* (`I11748.AG × NVR001.SG`, `25.3 km`, `65.1 cM`, `22/22` LOCO).
  - *South Caucasus Georgia* (`south_caucasus`, `ss.minus`, Poseidon `thirdToFifth`): *Zhinvali ↔ Nedzikhi* (`DZN004_ss × NDZ005_ss`, `8.9 km`, `131.9 cM` across `3` tracts on `local_caucasus_alludg`, trio `+40.4 TV`), *Bazaleti ↔ Varsimaantkari* (`BZT001_ss × VRS008_ss`, `2.1 km`, `44.5 cM`, `6/6`, trio `VRS008_ss:separate_3_1` `n<=2LL=1`, `+20.6 TV`).
- **Notable within-site rescues, merges & AADR metadata catches (`67`):**
  - *Shum Laka* (`sub_saharan_africa`, Cameroon): rescues West/Central African `2nd`-degree pairs `I10873.SG × I10874.AG` (`1,818.0 cM` on `sub_saharan_africa:30`, `6/6`) and `I10871.SG × I10872.AG` (`106.2 cM`, `22/22` LOCO).
  - *Xingyi* (`east_asia_tibet_sw`, Yunnan, `WangFuScience2025`): identifies an AADR `v66.p1` BCE/BP conversion bug (`1698–1880 BP` copied from `calBCE` on `XingyiM19/M2/M3/M5`) and recovers `10` contemporary and published pedigree links (`+208.4`, `+113.7`, `+96.4`, `+63.8 TV` trios).
  - *Qulongsazha* (`east_asia_tibet_sw`, Tibet): resolves AADR's `450-200 BCE` vs `250-450 CE` contextual phase split across `5` `1st/2nd`-degree relatives (`3,351.5 cM`, trios `+672.3/+312.5/+207.9 TV`).
  - *Ust'-Belaya* (`siberia_far_east`): rescues AADR `2.5d` `I7336.AG × NEO229.SG` (`172.7 cM`), flagging an AADR geographic mixup that assigned `NEO229.SG` to Chukotka (`3,960 km` away) instead of Ust'-Belaya, Irkutsk Oblast.
  - *Nepluyevsky Barrow* (`7`), *Verkhny-Askiz* (`4`), *Devil's-Gate-Cave* (`5`), *Atskuri* (`4`), *Zongri* (`2`), *Gebusailu* (`2`), *Kyang* (`2`), *Tatarka-Hill* (`2`), *Kamenka-2* (`2`), *BeiQian* (`2`), *Yappa Nhae 2* (`2`), plus single rescues at *Udegram* (`3,343 cM`), *Jinlianshan* (`2,214 cM`), *Glazkovo* (`1,183 cM`, Lake Baikal FRE), *Aghitu-3* (`1,036 cM`), *Kumsay*, *Zarechnoye-1*, *Marzyn-Khutul*, *Tuzovskie-Bugry-1*, *Ust'-Isha*, *Ust'-Ida*, *Kamarakhevi*, *Jiangxifen*, and *Mebrak Tomb*.
- **Confirmed cross-library bleed / duplicate `hold` arms (`4`):**
  - `BSB004.AG` (`iron_age_kazakhstan`, `0.053×`) × `KLK002.AG` (`central_asia_bmac_steppe`, `1.04×`, `Gnecchi-RusconeKrauseSciAdv2021` `ENA:PRJEB42930`, `1,791 km` & `~1,000 yr` apart, flat `sub = 0.695`, `0.0 cM` 4-way).
  - `BQ4623.AG × BQ4625.AG` (*BeiQian*, `24×` coverage ratio, `sub = 0.688`), `M21.TW × M24_Wd.TW` (*Wadian*, `sub = 0.666`), and `NAG012.AG.SG × NAG038.AG.SG` (*Nagabaka*, `M × F`, AADR `"possible wrong bam"`, `sub = 0.661`).
- **Prime Stage-3 diploid BAM follow-up leads (withheld arm-only):** `I11048.AG.TW × I20305.AG` (*Rostovka ↔ Tatarka-Hill*, `1,210.5 km` Seima-Turbino `24.4–40.9 cM` chr3 lead, trios `+62.0/+31.7 TV`) and `KK1.SG × NEO281.SG` (*Kotias Klde* Mesolithic CHG `n = 1` peer-limited lead).

## Verification

```sh
python3 64_global_coverage_expansion/10_unified_deep_sweep/verify.py
```
