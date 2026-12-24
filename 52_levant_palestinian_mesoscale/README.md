# Study 52: Mesoscale Continuity, Corridor Structure, and 26-Panel Kinship Completion for Modern HGDP Palestinians and Ancient Levantine–Circum-Mediterranean Transects (`52_levant_palestinian_mesoscale`)

**Status:** Stage 1 complete and verified (`verify.py PASS`); optional Stage 2 (`4–8 cM` phased `ancIBD` / `hapROH` / `phase_review` on `10` post-0 CE `AWS S3` aligned burials) scoped for cost–benefit approval.  
**Data boundary:** Public-only `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`), the `26`-panel `genetic-networks` release (`d149e9c352d1...`), and Study 51 Poseidon panels (`2025_Schuetz_Sarmatians`, `2026_Ghalichi_IAEliteNomads`, `2026_Golubinski_Maslomecz`). All paths are passed via CLI flags; no private genomes or local paths appear in code or outputs.

---

## Summary of Stage-1 Findings

Modern `HGDP` Palestinians (`46` unique high-coverage diploid `.DG` genomes, resolving to an unrelated core of `38` individuals after removing one member of each of `8` close within-sample kin pairs) show strong continuity with the Roman-through-Medieval Levantine–Eastern Mediterranean substrate alongside two post-Roman additions: an Arabian/Natufian-enriched shift and a heterogeneous, dual-corridor Sub-Saharan African component that spans both Northeast African (Nilotic/Nubian/Horn) and West African haplotype origins.

1. **Full 26-panel `>= 8–12 cM` kinship completion (`Module 1A`):** Screening all `46` `HGDP` Palestinians against the `7` newly added `genetic-networks` panels plus `7` unowned Medieval Soqotra burials (`1,766` ancient profiles, `80,727` cross-panel pairs) yields `0` Tier A/B/Btv triggers, `0` stable cross-panel `Adaptive Kinship 0.2.0` leads, and `0` low-OH `>= 8 cM` segments—including exhaustive pair-by-pair `>= 8–12 cM` HMM across all `5,474` Maghreb/Canaries, Christian Kulubnarti Nubia, and Medieval Soqotra pairs. All `72/72` within-panel regional positive controls recover as expected with `0` forward/reverse schedule-replay mismatches. Together with earlier `19`-panel screening, this completes the `26`-panel `>= 8–12 cM` kinship audit (`~5,831` ancient profiles) and reflects the expected recombination decay of `>= 8–12 cM` IBD1 across `500–4,000+` years.
2. **Bulk Levantine–Mediterranean continuity with an Arabian/Natufian shift (`Module 1B`):** Across the full `1,243,531`-SNP `AADR v66.p1` `2M` grid (transversion-replicated throughout), five-source ancient-anchored `NNLS` models (`Ref_San` deep outgroup, `TV`-only) fit the `38`-person unrelated Palestinian core (`RMS = 5.8e-5`) as **`29.0% ± 5.2%` `Anc_Levant_BA` + `56.2% ± 4.1%` `Anc_Anatolia_Roman_Byz` + `7.4% ± 1.5%` `Anc_Levant_Natufian` + `5.2% ± 2.3%` `Ref_Nilotic` + `2.2% ± 2.1%` `Ref_YRI`**—virtually identical to the full `46`-person sample (`28.8% / 56.7% / 7.4% / 4.6% / 2.7%`). The combined Bronze Age Levantine + Roman/Byzantine Anatolian–Mediterranean axis (`~85%` in Palestinians) tracks the shift already present in Roman/Byzantine Lebanon (`57.2%` + `41.5%`) and local Crusader-period Sidon (`37.5%` + `62.5%`). The `7.4%` excess Natufian/Arabian pull is absent in `Anc_Levant_Roman_Byz_Lebanon` (`0.0%`), local Sidon (`0.0%`), `Mod_Druze` (`0.0%`), and `Mod_Samaritan` (`0.0%`), appears in `715 CE` Umayyad Tell Qarassa Syria (`14.3%`) and `1550 CE` Ottoman Tell el-Hesi (`11.4%`), and peaks in `Mod_BedouinB` (`17.4%`). On outgroup-$f_3(\text{Mbuti}; \text{Target}, \text{Ancient})$ (`TV`-only), `Anc_Syria_Umayyad_715` ranks first for `Mod_Palestinian_Unrel` (`0.04251`), `Mod_BedouinA` (`0.04190`), and `Mod_BedouinB` (`0.04469`), while `Mod_Palestinian_Unrel` stays closer to Roman/Byzantine Levantine and Anatolian strata than `Mod_BedouinB`, which is markedly closer to Ottoman Tell el-Hesi (`f4` `TV` `Z = +19.7`) and Umayyad Syria (`Z = +16.2`).
3. **Chronological rise, individual gradient, and dual-corridor polarity of Sub-Saharan African haplotypes (`Module 1C`):** On a balanced, archaic-excluded human-derived Sub-Saharan panel (`49,460` SNPs, `9,876` transversions, spanning `1,319` autosomal `2 Mb` windows = `~2,638 Mb`), mean derived `TV` dosage remains low from Bronze Age Levant (`0.0041`, `5.5 Mb/ind`) through Iron Age (`0.0053`), Roman/Byzantine Lebanon (`0.0052`), Umayyad Syria (`0.0062`), local Sidon (`0.0058`), `Mod_Samaritan` (`0.0054`), and `Mod_Druze` (`0.0064`, `32.2 Mb/ind`), then rises in `1222 CE` Tell Masaikh (`0.0096`), `668–1168 CE` Medieval Yemen (`0.0098`), and `1550 CE` Ottoman Tell el-Hesi (`0.0119`), reaching `0.0145` (`111.7 Mb/ind`) in `Mod_Palestinian_Unrel` and `0.0184` (`148.3 Mb/ind`) in `Mod_BedouinA`. Within the `46` `HGDP` Palestinians, individual Sub-Saharan ancestry spans a `2.8×` gradient (`gw_ssa_der_frac` `0.0110–0.03095`; `NNLS` total SSA `2.7%–19.5%`, peaking in `HGDP00692.DG` with `318 Mb` and `11` tracts `>= 8 Mb` up to `22 Mb`). Using an `N = 4`-matched carried-only Bayes classifier calibrated out-of-sample (`Ctrl_West_YRI5` `46.8%` East < `Ctrl_Bantu_LWK5` `57.5%` < `Ctrl_Horn_MS3` `63.6%` <= `Anc_Nubia_Kulubnarti_Med` `64.1%`), `Mod_Palestinian_Unrel` sits midway between the West African/Maghreb pole (`Mod_Mozabite` `46.7%`) and the Northeast African/Druze pole (`Mod_Druze` `63.6%`) at **`51.7%` East** (`50.8%` on the `74` tracts `>= 8 Mb`: `31` East vs `30` West, with `10` individuals carrying both East and West `>= 8 Mb` tracts). Direct prehistoric Maghreb (`Taforalt`) excess in `Mod_Palestinian_Unrel` (`3.5% ± 1.8%` in 6-source `NNLS`) matches `Mod_Druze` (`3.2% ± 2.0%`), remaining well below `Mod_BedouinA` (`9.3% ± 1.8%`), `Mod_BedouinB` (`10.2% ± 3.3%`), `Anc_Levant_Ottoman_TellElHesi` (`15.8% ± 7.2%`), and `Mod_Mozabite` (`35.0% ± 3.2%`).
4. **`chr3p21.31` (`46–51 Mb`) carrier audit:** On the balanced derived-SSA panel, `HGDP00683.DG` (`0.137` core `46–48 Mb`, `2/8` `R70.SG`-matched sites) is the single highest Palestinian carrier of derived African haplotypes at `chr3p21.31`, below the strong Maghreb/Bedouin/Druze clade carriers (`HGDP01270.DG`, `HGDP00638.DG`, `HGDP00635.DG`, `HGDP00631.DG`, `HGDP00561/568.DG` at `0.20–0.35`, `5–6/8` `R70.SG` sites).

---

## Compact Stage-1 Reference Tables

### Table 1. Module 1A `Adaptive Kinship 0.2.0` 7-Panel + Soqotra Completion

| Partition | Targets | Scorable Pairs | Tier A/B/Btv/D | Stable Cross | Low-OH `>= 8 cM` | Exh. HMM | Reg. Ctrls | Rev. Mismatches |
|---|---:|---:|---|---:|---:|---|---:|---:|
| `maghreb_canaries` | 47 | 2,162 | 0/0/0/0 | 0 | 0 | Yes (`2,162`) | 0/0 | 0 |
| `nubia_kulubnarti` | 65 | 2,990 | 0/0/0/0 | 0 | 0 | Yes (`2,990`) | 4/4 | 0 |
| `unowned_soqotra_yemen` | 7 | 322 | 0/0/0/0 | 0 | 0 | Yes (`322`) | 0/0 | 0 |
| `steppe_altai` | 280 | 12,880 | 0/0/0/0 | 0 | 0 | — | 18/18 | 0 |
| `sarmatian_wielbark` (Poseidon `1240K∩2M`) | 192 | 8,832 | 0/0/0/0 | 0 | 0 | — | 7/7 | 0 |
| `kazakh_elite_nomads` (Poseidon `1240K∩2M`) | 43 | 1,978 | 0/0/0/0 | 0 | 0 | — | 1/1 | 0 |
| `oceania_isea` (neg. ctrl) | 121 | 5,428 | 0/0/0/0 | 0 | 0 | — | 16/16 | 0 |
| `americas_b1` / `b2` / `b3` | 1,011 | 46,135 | 0/0/0/1 | 0 | 0 | — | 26/26 | 0 |
| **Total** | **1,766** | **80,727** | **0/0/0/1** | **0** | **0** | **`5,474`** | **72/72** | **0** |

### Table 2. Five-Source Ancient-Anchored `NNLS` (`TV`-Only, `Ref_San` Outgroup) & Genome-Wide Derived-SSA Tracts (`~2,638 Mb`)

| Stratum | `n` | `Levant_BA` | `Natufian` | `Anatolia_RB` | `Nilotic` | `YRI` | `M6 Maghreb` | Derived SSA `TV` | Mean Tracts (`Mb/ind`) | Polarity `%E` (`E/W`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Anc_Levant_BA` | 75 | — | — | — | — | — | — | 0.00414 | 2.7 (`5.5`) | 58.8% (`10/7`) |
| `Anc_Levant_IA` | 26 | 0.727±0.124 | 0.052±0.033 | 0.219±0.097 | 0.002 | 0.000 | 0.006±0.021 | 0.00527 | 2.6 (`5.3`) | — (`5/0`) |
| `Anc_Levant_Roman_Byz_Lebanon` | 11 | 0.572±0.059 | 0.000 | 0.415±0.058 | 0.010 | 0.003 | 0.015±0.039 | 0.00520 | 6.7 (`13.8`) | — (`2/3`) |
| `Anc_Syria_Umayyad_715` | 2 | 0.857±0.110 | 0.143±0.110 | 0.000 | 0.000 | 0.000 | 0.000 | 0.00616 | 4.5 (`9.0`) | — (`2/0`) |
| `Anc_Levant_Sidon_Local_1150_1252` | 3 | 0.375±0.278 | 0.000 | 0.625±0.279 | 0.000 | 0.000 | 0.000 | 0.00581 | 7.3 (`16.7`) | — (`1/0`) |
| `Anc_Syria_TellMasaikh_1222_oAfrica` | 1 | 0.778±0.332 | 0.091±0.105 | 0.113±0.245 | 0.000 | 0.018 | 0.000 | 0.00957 | 11.0 (`32.0`) | — (`0/1`) |
| `Anc_Levant_Ottoman_TellElHesi` | 2 | 0.855±0.052 | 0.114±0.050 | 0.000 | 0.032 | 0.000 | 0.158±0.072 | 0.01191 | 12.0 (`26.0`) | — (`1/0`) |
| `Anc_Arabia_Yemen_Medieval` | 27 | 0.260±0.196 | 0.248±0.043 | 0.469±0.160 | 0.023 | 0.000 | 0.118±0.042 | 0.00978 | 4.3 (`9.9`) | 69.2% (`9/4`) |
| `Mod_Samaritan` | 1 | 0.714±0.117 | 0.000 | 0.261±0.118 | 0.019 | 0.006 | 0.000 | 0.00538 | 12.0 (`28.0`) | — (`2/4`) |
| `Mod_Druze` | 44 | 0.252±0.046 | 0.000 | 0.728±0.046 | 0.020 | 0.000 | 0.032±0.020 | 0.00644 | 12.9 (`32.2`) | 63.6% (`187/107`) |
| `Mod_Palestinian_Unrel` | 38 | **0.290±0.052** | **0.074±0.015** | **0.562±0.041** | **0.052** | **0.022** | **0.035±0.018** | **0.01451** | **38.7 (`111.7`)** | **51.7% (`433/404`)** |
| `Mod_Palestinian_46` | 46 | 0.288±0.054 | 0.074±0.015 | 0.567±0.042 | 0.046 | 0.027 | 0.032±0.018 | 0.01436 | 37.9 (`108.4`) | 53.1% (`531/469`) |
| `Mod_BedouinB` | 21 | 0.737±0.102 | 0.174±0.028 | 0.043±0.081 | 0.046 | 0.000 | 0.102±0.033 | 0.01213 | 31.1 (`79.1`) | 58.5% (`197/140`) |
| `Mod_BedouinA` | 25 | 0.208±0.085 | 0.128±0.024 | 0.568±0.066 | 0.085 | 0.011 | 0.093±0.018 | 0.01843 | 50.0 (`148.3`) | 54.6% (`378/314`) |
| `Mod_Mozabite` | 29 | 0.000 | 0.464±0.036 | 0.318±0.034 | 0.000 | 0.219 | 0.350±0.032 | 0.04212 | 104.7 (`446.5`) | 46.7% (`837/955`) |
| *OOS Controls:* `YRI` / `LWK` / `Horn` / `Kulubnarti` | 5/5/3/45 | — | — | — | — | — | — | 0.180 / 0.149 / 0.107 / 0.062 | — | **46.8% / 57.5% / 63.6% / 64.1%** |

---

## Reproducibility & Outputs

- Design & gates: [`DESIGN.md`](DESIGN.md)
- Module 1A script: [`run_module1a_ak_7panel.py`](run_module1a_ak_7panel.py)
- Modules 1B & 1C script: [`run_module1bc_mesoscale.py`](run_module1bc_mesoscale.py)
- Offline verification suite: [`verify.py`](verify.py) (`python3 52_levant_palestinian_mesoscale/verify.py`)
- Tracked outputs (`outputs/`): `inputs.tsv`, `gate1_qc.tsv`, `within_palestinian_clusters.tsv`, `within_palestinian_pairs.tsv`, `ak_7panel_partition_summary.tsv`, `ak_7panel_cross_candidates.tsv`, `ak_7panel_pal_controls.tsv`, `ak_7panel_stability.tsv`, `ak_7panel_diploid_oh_audit.tsv`, `ak_7panel_exhaustive_hmm_summary.tsv`, `cohort_strata_summary.tsv`, `f3_outgroup_matrix.tsv`, `f4_transect_summary.tsv`, `nnls_population_models.tsv`, `individual_46_palestinians.tsv`, `african_tract_summary.tsv`, `african_tracts_palestinians.tsv`, `chr3p21_corridor_check.tsv`, `levant_ba_rare_allele_affinity.tsv`.

---

## Scope Caveats & Optional Stage 2

- **Sampling bounds:** The `46` `HGDP` Palestinians (with `8` within-cohort kin pairs) were sampled in central Israel/Palestine and represent a lower bound on regional Palestinian diversity rather than a complete geographic survey. Ancient post-`750 CE` Levantine sampling in public `AADR v66.p1` remains sparse (`2` Ottoman Tell el-Hesi sisters, `3` local Crusader-period Sidon burials, `1` `1222 CE` Tell Masaikh African-outlier burial, `2` `715 CE` Umayyad Syria burials).
- **Optional Stage 2 (`4–8 cM` phased `ancIBD` + `hapROH` + `genetic_kinship.phase_review`):** Ten high-coverage (`0.58×–7.10×`) post-0 CE Levantine, Arabian, and Nubian burials (`I11095.AG`, `I11094.AG`, `R3361.SG`, `R3359.SG`, `R12229.SG`, `R3473.SG`, `I20705.AG`, `I20703.AG`, `I6326.AG`, and `syr013.SG`) are available on `AWS S3` (`SRA Normalized` with `PRIMARY_ALIGNMENT`, totaling `6.0 GB` wire transfer—`2.5 GB` without `7.10×` `syr013.SG`). Phasing them via `GLIMPSE2_phase_avx512` against the `46` `HGDP` Palestinians and public modern comparators would probe the `4–8 cM` IBD1 window (`~15–40` generations) and ancient `ROH` profiles directly.
