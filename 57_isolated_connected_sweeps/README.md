# Study 57: Topology-Partitioned Global Kinship Sweeps (`57_isolated_connected_sweeps`)

## Overview

Across the `29`-panel `canonical-registry-v1` `genetic-networks` release (`0da4119fa5f4ff4be87548b70d832cfb356538c760dfa833c5f0f41da7e56ebd`, `9,247` distinct historical profiles, `9,240` synchronized onto the unified `1,229,976`-autosomal-SNP genotype grid), `2,338` genotyped profiles (`25.3%`) sit inside `540` connected family components led by `405`- and `164`-person dynasties, while `6,902` (`74.7%`) are family-graph singletons (`family_degree == 0`). Standard all-pairs OOF-SVD fits ancestry axes across both groups at once, allowing giant cemetery pedigrees to absorb low-rank variance and compress kinship ratios inside large components.

Study 57 partitions the `29`-panel network by graph topology via `select_cohort.py` (`cohort_schema: 1`) and fits a kin-free `3`-fold rank-`25` OOF-SVD basis strictly on the `6,902` isolated individuals, projecting the `2,338` connected individuals out-of-sample through Wigner-damped Nyström extension (`prescreen_global.py --basis-col cohort_role=isolated`). Using that shared manifold, the study evaluates three complementary sweeps—Isolated-only (Phase 1), Isolated vs. Connected bipartite (Phase 2), and Connected vs. Connected cross-component plus a naive connected-only SVD ablation (Phase 3)—and audits `170` prioritized pairs (`55 + 55 + 60`) with Stage-2 `4`-way pHMM (`fwd/rev × all/tv`), `15`-peer (`135`-interval) null calibration, `6`-class substitution balance, `pedigree_model`, `22`-chromosome TV LOCO `Genetic Kinship`, and local ancestry-matched peer sensitivity checks.

Pre-registered design rules and inclusion criteria live in [`DESIGN.md`](DESIGN.md); exact public input digests are recorded in [`outputs/inputs.tsv`](outputs/inputs.tsv). This initial commit checkpoints the completed Phase 1–3 screens and Stage-2 audits prior to deeper case-level pedigree follow-ups or any `genetic-networks` evidence-layer export.

## Reference-Basis Projection vs. Naive Connected-Only Ablation

Fitting `prescreen_global.py` strictly on the `2,338` connected profiles (`select_cohort.py --complement`, [`outputs/phase3_connected/naive_prescreen_manifest.tsv`](outputs/phase3_connected/naive_prescreen_manifest.tsv)) shifts pairwise mismatch ratios upward in proportion to component size relative to the `6,902`-singleton reference projection ([`outputs/phase3_connected/connected_ablation_summary.tsv`](outputs/phase3_connected/connected_ablation_summary.tsv)):

| Component size | Known links ($n$) | Median `r_ref` | Median `r_naive` | Median shift | `r_ref <= 0.95` | `r_naive <= 0.95` | `r_ref <= 0.975` | `r_naive <= 0.975` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `2` | 256 | 0.8588 | 0.8587 | `+0.0001` | 97.7% | 97.7% | 99.6% | 99.6% |
| `3–5` | 417 | 0.8698 | 0.8712 | `+0.0011` | 98.6% | 98.1% | 99.8% | 99.8% |
| `6–15` | 375 | 0.8926 | 0.8970 | `+0.0038` | 97.3% | 95.7% | 99.7% | 99.7% |
| `16–50` | 198 | 0.9355 | 0.9465 | `+0.0037` | 62.6% | 54.0% | 88.4% | 82.8% |
| `51+` | 1,515 | 0.8648 | 0.8929 | `+0.0151` | 99.7% | 89.0% | 100.0% | 98.9% |
| **All** | **2,761** | **0.8742** | **0.8927** | **`+0.0091`** | **96.4%** | **89.7%** | **99.1%** | **98.1%** |

Inside `51+`-member pedigrees, naive connected-only SVD loses `162` known links at `r <= 0.95` (`89.0%` vs. `99.7%`) and shifts individual close-kin cross-component bridges substantially (for example, 1st-degree siblings `MGS047.AG × MGS316.AG` bridging `CSK001[405] ↔ MGS039[5]` move from `r_ref = 0.7384` to `r_naive = 0.8797`, a `+0.1413` distortion).

## Phase 1–3 Summary

All three phases report `0` unannotated cross-panel duplicate holds on the uniform `22`-autosome identity guard (`681,475` / `691,045` uniform autosomal markers; the lone cross-component `r_ref <= 0.65` pair `KFP-7.SG × KUP004.AG` is an existing `hold`). Full Stage-2 metrics, tracts, and manifests are stored in the per-phase output directories rather than duplicated inline:

| Phase | Cohort & prescreen | Stage-2 audited | Local-peer `4`-way IBD hits | Key patterns & outputs |
| --- | --- | ---: | ---: | --- |
| **Phase 1: Isolated-only** | `6,902` singletons (`cohort_spec_isolated.json`), `21,301` leads (`med_z = -0.0098`, `mad = 0.9250`), `23,013` exact `<= 180 yr` lineage matches (`468` dual) | 55 | **28** (`1` Guam collapse excluded) | `1` cross-panel Berel seam (`BRE001.AG × BRE020.AG`, `32.8 cM`, `175 yr` contextual AADR offset); `3` unaudited within-panel cross-site ties (`94.7 km` Cifer-Pac ↔ Mödling `CGG_2_018917 × MGS054.AG` `141.6 cM`; `12.2 km` Zealand; `0.3 km` Sint-Truiden); `11` unaudited within-site pairs; `13` prior export-gate/fold rescues (`BRC023×024`, `7`-person Niederwünsch `H1c` cluster, `CGG_2_018917` triad, `KK2-429×445`). See [`outputs/phase1_isolated/`](outputs/phase1_isolated/). |
| **Phase 2: Isolated vs. Connected** | `6,902 × 2,338` ref-projected (`cohort_spec_partitioned.json`), `18,725` cross-role leads (`med_z = -0.0065`, `mad = 0.9292`), `48,230` lineage matches (`1,114` dual) | 55 | **22** (`0/13` sub-threshold collective hits) | `1` new cross-panel Mount Lebanon seam (`QED-4.SG → QED-2.SG[2]`, `152.8 cM`, `ds.minus` library with `6/6` sub balance) + `4` `jewish` Avar control seams; `4` unaudited cross-site extensions (`566.1 km` `CSP002.AG → AKB001[11]` `39.3 cM`; `45.2 km` cross-pub `BIY007.AG → I30387.TW` `211.5 cM`; `5.1 km` `CGG_2_023659.SG` bridging `CGG_2_023660[14]` and `CGG_2_023682[3]` into an `18`-person Jura kindred); `7` Niederwünsch stitches attaching Phase 1's `H1c` cluster into `NDW012[17] + NDW013[3]`; `6` within-site attachments (including Mtwapa `I17412 × I19384`). See [`outputs/phase2_bipartite/`](outputs/phase2_bipartite/). |
| **Phase 3: Connected × Connected** | `2,338` connected across `540` components on ref-projected `r_all`, `480` actionable component bridges (`ov >= 20k/4k`, `z >= 4.5` or lineage `z >= 3.5`) | 60 | **20** (`1` Aguazuque collapse excluded) | `5` AADR-annotated `jewish` seams (`1,006–3,362 cM`) + `1` additional Winterbourne Kingston seam (`WBK105.SG × WBK15.SG`, `22.5 cM`); `14` unaudited same-site component merges (`NDW084×NDW158` `2,379.6 cM` directly bridging `NDW012[17] ↔ NDW013[3]`, `NDW047×107` and `NDW029×141` extending `NDW004[61]` to `74` people; `CGG_2_023682×023702` `79.7 cM` independently bridging the Jura `[14]+[3]` components; Bucy-le-Long `[2]+[2]+[3]`; Winterbourne Kingston; Kunpeszér; Mödling `MGS219 → CSK001[405]`; Lasithi `HGC011×HGC017`; Mtwapa `[4]+[2]+[3]`; CA-SRI-3). Zero new distant cross-site `4`-way IBD bridges. See [`outputs/phase3_connected/`](outputs/phase3_connected/). |

## Peer-Drift Audits & Methodological Caveats

- **Local ancestry-matched peer sensitivity is mandatory for bottlenecked or peripheral cohorts:** Global SVD peers drifted away from local populations in two bottlenecked cases that collapsed completely to `0.0 cM` `4`-way IBD upon re-running with local isolated peers—Guam (`I24239.AG × I25187.AG`, `81.4 cM → 0.0 cM` on `30/30` Pacific/Marianas peers, [`outputs/phase1_isolated/guam_local_sensitivity.tsv`](outputs/phase1_isolated/guam_local_sensitivity.tsv)) and Aguazuque, Colombia (`I23672_bespokeKendraMerge.AG.TW × I23787.AG.TW`, `528.3 cM → 0.0 cM` on `30/30` Colombian peers, [`outputs/phase3_connected/phase3_local_sensitivity.tsv`](outputs/phase3_connected/phase3_local_sensitivity.tsv)). Conversely, removing Nubian peer drift on Mtwapa (`23` local `swahili_coast` isolated peers) strengthened both bridges (`268.6 → 303.6 cM`, `217.7 → 360.3 cM`, lifting both to `6/6` tract substitution balance), while California CA-SRI-3 (`I11558.AG × I2711.AG`) attenuated from `439.7 cM` to `153.7 cM` on `30/30` USA peers (`1/2` zero-null TV tracts).
- **`UDG = minus` libraries:** All `slavic_period` Niederwünsch (`NDW*`) and Mount Lebanon `QED-4.SG` (`ds.minus`) hits pass `6/6` substitution-class balance and `0/135`-null `4`-way TV checks against non-minus regional peers, yet retain the `UDG = minus` provenance caveat pending dedicated `tv_only` / raw-read review if promoted to a registry layer.
- **Unpromoted borderline `pm_tv`-positive / `4`-way-zero candidates:** Phase 3 flagged `6` pairs with `>= 75 cM` in `pedigree_model` TV and `gk_llr_tv >= 8` that returned `0.0 cM` in strict `>= 12 cM` `4`-way pHMM (including `7.2 km` `NDW022 × SDN030` and Berel seam `BRE005.AG × BRE006.AG`); these remain recorded in `phase3_stage2_summary.tsv` and unpromoted.
- **Sub-threshold collective attachments:** In Phase 2, all `13/13` orphan-to-component collective leads lacking a primary pairwise lead returned `0.0 cM` `4`-way IBD.

## Reproduction & Verification

Run the offline regression suite (checks inputs, specs, manifests, calibration, ablation monotonicity, Stage-2 summary/tract consistency, local-peer sensitivity outcomes, and public-path hygiene):

```bash
python3 57_isolated_connected_sweeps/verify.py
```

Cohort extraction and screening rely on `genetic-network-discovery/tools/experimental/` (`select_cohort.py`, `prescreen_global.py`, `stage2_validate.py`) plus the study triage scripts [`triage_isolated.py`](triage_isolated.py), [`triage_bipartite.py`](triage_bipartite.py), [`triage_connected.py`](triage_connected.py), and [`score_connected_bridges.py`](score_connected_bridges.py) with external bundle, registry, and `AADR v66.p1` `.anno` paths supplied via CLI flags.
