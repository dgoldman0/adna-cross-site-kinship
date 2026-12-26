# Study 64 — Persistent Progress Ledger (`64_global_coverage_expansion`)

Updated after every completed substudy and wave so full state survives session compaction.

- **Base `genetic-networks` release:** `c78b7e05cd8e84aa61dad7eb6591f0961ae1ea94de771eab0873a9910d9382c1` (`32` main panels, `11,510` historical profiles, `3,464` linked pairs, `trees.tsv = 6,260`).
- **Integrated 41-panel + Wave 5 `genetic-networks` release:** `21ce64963ac7491c5c0cb5ab9e6ee652b8593375a24425775b9a96abd06a3fb0` (`41` main panels + `7` `role: evidence` layers, `13,713` historical profiles, `3,805` linked pairs, `7,438` segments, `7,291` arms [`39` holds], `13,832` projected lineages, `trees.tsv = 6,914`; supersedes pre-Wave-5 release `a165601a485027b7ff3e443fe09cb8cd09b209a40a74c68fa9187f77eada8f4e`).
- **Compute bundle on `geekom`:** `~/adna-cross-site-kinship/61_network_sweep_32panel/work/partitioned_cohort` (`11,503` profiles, `snp_sha256 = 8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0`).
- **AADR `v66.p1` cache on `geekom`:** `~/adna-cross-site-kinship/02_pacific/work/`.
- **Poseidon South Caucasus archive:** `2025_SkourtaniotiJia_SCaucasus` (`v1.0.1`, `PRJEB89747`, ZIP SHA-256 `d650c8ec03b1c21a8f3ad224a21a32ba867c7fd1acc93fdfff2bfa94f14cba2b`, `5/5` MD5 verified, `711,580` direct 1240K matches, `0` het).
- **Reference trees (`y.json`, `mt.xml`) on laptop:** `21_lineage_branches/work/refs/`.

## Substudy Status Table

| # | Wave | Subfolder / Panel | Status | Focal | Links (ws) | Arms (seg/rec/lead) | Parked Distant | Seam Leads | Dups (xp/wc) | Trees | Panel Digest |
|---|---|---|---|---:|---:|---|---:|---:|---|---|---|
| 01 | 1A | `01_mainland_se_asia` (`mainland_se_asia`) | **PASS** | 60 | 5 | 19 (5/2/12) | 14 | 56 | 0 / 0 | 6260→6316 | `3eda681a1630...` |
| 02 | 1B | `02_oceania_australia_ext` (`oceania_australia_ext`) | **PASS** | 61 | 0 | 13 (0/2/11) | 13 | 3,129 | 0 / 1 | 6316→6331 | `b724069a6fee...` |
| 03 | 1C | `03_sub_saharan_africa` (`sub_saharan_africa`) | **PASS** | 74 | 0 | 2 (0/2/0) | 2 | 284 | 0 / 0 | 6331→6414 | `b7be2c41e98d...` |
| 04 | 1D | `04_south_caucasus` (`south_caucasus`) | **PASS** | 336 | 49 | 85 (49/14/22) | 36 | 19 | 0 / 3 | 6414→6447 | `5146130cf304...` |
| 05 | 2A | `05_east_asia_tibet_sw` (`east_asia_tibet_sw`) | **PASS** | 320 | 54 | 112 (54/10/48) | 58 | 621 | 0 / 8 | 6447→6566 | `ede5706d3681...` |
| 06 | 2B | `06_east_asia_plains_ne_jp_kr` (`east_asia_plains_ne_jp_kr`) | **PASS** | 351 | 52 | 96 (52/3/41) | 44 | 267 | 0 / 1 | 6566→6716 | `a8a1f43c4308...` |
| 07 | 3 | `07_south_asia_himalayas` (`south_asia_himalayas`) | **PASS** | 203 | 26 | 49 (26/7/16) | 23 | 243 | 0 / 1 | 6716→6805 | `98e690961610...` |
| 08 | 4A | `08_siberia_far_east` (`siberia_far_east`) | **PASS** | 443 | 57 | 275 (57/90/128) | 194 | 592 | 0 / 22 | 6805→6829 | `0a3017ed49a2...` |
| 09 | 4B | `09_central_asia_bmac_steppe` (`central_asia_bmac_steppe`) | **PASS** | 355 | 13 | 46 (13/12/21) | 31 | 740 | 0 / 0 | 6829→6914 | `e2d9e28a96c3...` |
| 10 | 5 | `10_unified_deep_sweep` (`global_expansion_evidence`) | **INTEGRATED** | 13,706 (`10,250` iso / `3,456` conn) | 85 (`582` segs) | 89 (`85` seg / `4` hold) | 356 Stage-2 audited | 1 xpanel reunion + 17 xsite | **4 bleed holds (`BSB004×KLK002` + 3 ws)** | — | `21ce64963ac7...` |

## Milestone Log

- `2026-12-25`: Locked Study 64 `DESIGN.md`, `PROGRESS.md`, and shared pipeline (`common/*.py`) with:
  1. Population-adjusted OOF-SVD duplicate guard (`svd_r <= 0.58`, same-BAM `gmed <= 0.35`, or same-site low-cov hold `gmed <= 0.50 & n_le65 >= 17`).
  2. Small-pocket deep-ancestry/drift guard (`cross_site trigger == 1` or `mean_ce < -6000` parked unless `r & r_tv <= 0.85`).
  3. Dual-compressed site median guard (`ratio > site_med - 0.05` parked; cleanly pruned 5 near-median `Devil's-Gate-Cave` pairs while keeping 3 genuine 1st-degree pairs).
  4. Strict Tier-2 `tv_only` rescue requiring `trigger == 1 & joint == 1` plus `main` quarantine/absence.
- `2026-12-25`: **Waves 1–4 COMPLETE & VERIFIED (`verify.py` PASS across all 9 panels: `+2,203` unique focal people, `+256` strict within-site `12 cM` links, `0` cross-site links in `panel.jsonl`, `36` within-cohort duplicate clusters collapsed, `0` cross-panel ID or `master_id` collisions across `13,713` profiles, `trees.tsv` `6,260 -> 6,914`, `415` focal leads + `5,951` seam leads queued for Wave 5).**
- `2026-12-25`: **Wave 5 Step 1 + Heavy Step A COMPLETE (`10_unified_deep_sweep/`):**
  - Unified `13,706`-profile bundle (`13` `source_bundle` layers, `691,044` uniform duplicate-guard markers, `0` het) partitioned into `10,250` singletons (`isolated`) + `3,456` connected across `881` components.
  - `41`-panel uniparental sweep: `7,105` exact Y + `11,506` exact mt cross-panel (`<= 180 yr`), `28` dual-exact (`4` touching Study 64, all `4/4` autosomally unrelated at `r_all = 0.995–1.012`).
  - Unified `93.92M`-pair rank-`25` OOF-SVD prescreen completed in `916.7 s` (`med_z = -0.0138` all / `-0.0096` TV); built-in link recovery **`97.3%` primary / `97.7%` relaxed** overall (`3,705` links) and **`99.6%` (`255/256`)** across the `9` Study 64 panels (`med_z = 38.67`).
  - **Key duplicate/bleed catch:** Unannotated cross-panel flag **`BSB004.AG` (`iron_age_kazakhstan`, `0.053×`) × `KLK002.AG` (`central_asia_bmac_steppe`, `1.04×`)**, both from `Gnecchi-RusconeKrauseSciAdv2021` (`ENA:PRJEB42930`), `1,791 km` & `~1,000 yr` apart, nested `C-L1373`/`C-Y4464`, flat `p0 = 0.102` (`0.65×` baseline, `std = 0.0087` across all `22` chroms) — clear cross-library bleed/swap requiring a `hold` arm; also flagged within-panel low-coverage suspects `M21.TW × M24_Wd.TW` (`Wadian`, `0.59×`, `19/22 <= 0.65`) and `BQ4623.AG × BQ4625.AG` (`BeiQian`, `0.60×`, `24×` cov ratio, flat `std = 0.0116`).
  - **Wave 5 Heavy Step B COMPLETE (`10_unified_deep_sweep/`):**
    - 4-shard global Stage-2 validation (`356` targets, `6m 34s`) returned `123` global `4`-way positives and confirmed `4/4` `T0_identity_audit` flat genome-wide bleeds (`0.0 cM` 4-way, `sub = 0.66–0.70`, `GK = onlyAB_1 22/22`).
    - `15` regional local-peer sensitivity pools (`135` unique pairs, `236` evaluations) + `54` unordered `152`-history joint `Genetic Kinship` trios (`108` rows) separated `85` dual-pool locally replicated pairs (`582` zero-null `>= 12 cM` tracts) from `17` founder-drift pocket pairs, `15` local-peer collapses, and `7` caveated arm-only leads.
    - Exported `outputs/evidence_layer.jsonl` (`130` `person_check`, `582` links across `85` pairs, `89` arms: `85` `screen_segment` + `4` `hold`; `82` upgrade existing Study 64 surface `lead`/`recorded` arms) and passed `10_unified_deep_sweep/verify.py`.
    - **Integrated into `genetic-networks` release `21ce64963ac7491c5c0cb5ab9e6ee652b8593375a24425775b9a96abd06a3fb0`:** passed `catalog.py --check`, `catalog.py --verify current`, `verify.py --annotation` on `geekom` (`50` panels, `12,211` AADR rows, `2,106` routes), and `66/66` `unittest` cases.
