# Study 64 — Persistent Progress Ledger (`64_global_coverage_expansion`)

Updated after every completed substudy and wave so full state survives session compaction.

- **Base `genetic-networks` release:** `c78b7e05cd8e84aa61dad7eb6591f0961ae1ea94de771eab0873a9910d9382c1` (`32` main panels, `11,510` historical profiles, `3,464` linked pairs, `trees.tsv = 6,260`).
- **Integrated 41-panel `genetic-networks` release:** `a165601a485027b7ff3e443fe09cb8cd09b209a40a74c68fa9187f77eada8f4e` (`41` main panels + `6` `role: evidence` layers, `13,713` historical profiles, `3,720` linked pairs, `6,856` segments, `7,284` arms, `13,832` projected lineages, `trees.tsv = 6,914`).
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
| 10 | 5 | `10_unified_deep_sweep` (`global_expansion_evidence`) | pending | — | — | — | — | — | — | — | Unified topology-partitioned global sweep + Stage-2/trio/Stage-3 deep pass |

## Milestone Log

- `2026-12-25`: Locked Study 64 `DESIGN.md`, `PROGRESS.md`, and shared pipeline (`common/*.py`) with:
  1. Population-adjusted OOF-SVD duplicate guard (`svd_r <= 0.58`, same-BAM `gmed <= 0.35`, or same-site low-cov hold `gmed <= 0.50 & n_le65 >= 17`).
  2. Small-pocket deep-ancestry/drift guard (`cross_site trigger == 1` or `mean_ce < -6000` parked unless `r & r_tv <= 0.85`).
  3. Dual-compressed site median guard (`ratio > site_med - 0.05` parked; cleanly pruned 5 near-median `Devil's-Gate-Cave` pairs while keeping 3 genuine 1st-degree pairs).
  4. Strict Tier-2 `tv_only` rescue requiring `trigger == 1 & joint == 1` plus `main` quarantine/absence.
- `2026-12-25`: **Waves 1–4 COMPLETE & VERIFIED (`verify.py` PASS across all 9 panels: `+2,203` unique focal people, `+256` strict within-site `12 cM` links, `0` cross-site links in `panel.jsonl`, `36` within-cohort duplicate clusters collapsed, `0` cross-panel ID or `master_id` collisions across `13,713` profiles, `trees.tsv` `6,260 -> 6,914`, `415` focal leads + `5,951` seam leads queued for Wave 5).**
- `2026-12-25`: **Integration into `genetic-networks` COMPLETE & VERIFIED:** Published release `a165601a485027b7ff3e443fe09cb8cd09b209a40a74c68fa9187f77eada8f4e` (`41` main panels, `13,713` historical profiles, `3,720` linked pairs, `6,856` segments, `7,284` merged arms, `20,875` lineage observations, `13,832` tree placements across `6,914` nodes). Passed `catalog.py --check`, `catalog.py --verify current`, `verify.py --annotation` (`12,211` AADR records reproduced, `50` source panels, `2,106` routes), and `65/65` `unittest` cases. Next — checkpoint for Wave 5 (`10_unified_deep_sweep/`).
