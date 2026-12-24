# Study 50 — Portable Network Packaging for Oceania/ISEA (`oceania_isea`) and the Americas (`americas`) (`50_oceania_americas_panels`)

**Main result.** This housekeeping study packages two previously screened, already-ingested public cohorts from Studies 2, 3, and 5—covering both earlier Poseidon community-archive datasets (`2026_Feldman_Oceania` and `2026_Sirak_Colombia`) alongside their companion `AADR v66.p1` regional rosters—into two disjoint standalone `schema: 1` `GRCh37` portable `genetic-networks` panels (**`+1,405` distinct historical profiles**, `0` overlap with the existing `22`-panel collection) and monotonically extends the `genetic-networks` reference tree from `5,142` to **`5,548` nodes (`+406`: `Y = +176`, `mt = +230`)**:

| Panel | Focal profiles (`AADR` / `Poseidon`) | Controls (`recorded`) | Identity holds | Measured `12 cM` links | Pedigree arms (`evidence.jsonl`) | `panel.jsonl` SHA-256 |
|---|---:|---:|---:|---:|---:|---|
| **`oceania_isea`** | `182` (`121` / `61` `FeldmanCell2026`) | `19` (`8` AADR, `11` Feldman S1Q) | `0` | `55` (`100%` within-site) | `62` | `e3b2a949...` |
| **`americas`** | `1,223` (`1,011` / `212` `SirakCell2026`) | `196` (`103` AADR, `93` Sirak S1) | `1` (`UC12_25 × UC8_8173`) | `159` (`99` recorded + `60` reg.-stable screen) | `257` | `86df1a08...` |

---

## 1. `oceania_isea` (`182` Profiles, Disjoint from Marianas `pacific.jsonl`)

All `182` primary individuals from Study 2 ([`02_pacific/outputs/roster.tsv`](../02_pacific/outputs/roster.tsv)) not already owned by the `120`-person Guam/Saipan panel (`pacific.jsonl`)—`61` `2026_Feldman_Oceania` (`47` Fiji, `8` Vanuatu, `4` Tonga, `2` Solomon Islands) and `121` `AADR v66.p1` (`36` Papua New Guinea, `32` Taiwan, `15` Palau, `12` Vanuatu, `11` Micronesia/Pohnpei, `8` Indonesia, `2` Malaysia, `2` French Polynesia, `1` Philippines, `1` early Guam, `1` Solomon Islands)—were evaluated alongside the `120` read-only `pacific_anchor` burials (`302` primary genomes, excluding the `SELF_CTRL` replicate `SIG050.A0101.TF1.1`).

- **Identity audit ([`oceania_isea/outputs/identity.tsv`](oceania_isea/outputs/identity.tsv)):** Zero focal duplicate holds (the `3` logged `hold` rows belong to `pacific_anchor` Guam pairs already owned by `pacific.jsonl`).
- **Measured `12 cM` links ([`oceania_isea/outputs/panel.jsonl`](oceania_isea/outputs/panel.jsonl), `55` links):** Every admitted link passes `trigger = 1`, `joint = 1`, forward + reverse 20-seed stability (`>= 11/20`), `date_gap_yr <= 100`, `all_observed < all_expected`, `tv_observed < tv_expected`, and `both_alleles_excess = 1` ([`oceania_isea/outputs/main_windows.tsv`](oceania_isea/outputs/main_windows.tsv)). All `55` are within-site (`32` Sigatoka, `8` Nebira, `6` Bourewa, `4` Blihun/Hanben, `3` Man Nadol/Pohnpei, `1` Mound J28 Tonga, `1` Eriama PNG), organized into `16` clusters in [`oceania_isea/outputs/clusters.tsv`](oceania_isea/outputs/clusters.tsv) (led by the `15`-person Sigatoka kindred `OC_C001`).

---

## 2. `americas` (`1,223` Profiles, Full Study 5 Continental Roster)

The complete identity-corrected Study 5 continental roster ([`05_americas/continent/outputs/people.tsv`](../05_americas/continent/outputs/people.tsv))—`1,011` `AADR v66.p1` profiles and `212` `2026_Sirak_Colombia` profiles across `25` countries/territories—reproduces Study 5's `cross_fit` ratios to `5 × 10⁻⁸` max absolute difference on the cached `unique/all.npz` bundle and adds exact `window_audit` allele-balance and physical-coordinate tables across all `393` pairs with `>= 11/20` votes ([`americas/outputs/main_windows.tsv`](americas/outputs/main_windows.tsv)).

- **Identity & assay hold ([`americas/outputs/identity.tsv`](americas/outputs/identity.tsv)):** Zero remaining `22`-autosome duplicates (Study 5 already deduplicated `I9056/JBT019`, `I9057/JBT013`, `PI-51/PDI010` and separated `I9054_alt.AG`), plus `1` explicit audited `hold` for Study 5's unresolved Chincha Valley cross-assay disagreement (`UC12_25_alt.SG × UC8_8173.SG`, `05_americas/sweep/outputs/chincha.tsv`), kept out of `panel.jsonl` and emitted as a `hold` arm in `evidence.jsonl`.
- **Regional-stability admittance ([`americas/outputs/panel.jsonl`](americas/outputs/panel.jsonl), `159` links):** In addition to the standard continental `trigger = 1`, `joint = 1`, `votes >= 11/20`, `date_gap_yr <= 100`, and `both_alleles_excess = 1` gates, `americas` requires `regional_result == "stable"` from Study 5's regional fits (`north`, `central`, `islands`, `south`). This filters out `64` continental-only isolate-drift pairs (including all `11` California Channel Island cross-island leads and `33` collapsed Jabuticabeira II pairs) while retaining `99` recorded control links (incl. `116.0 km` Santiago del Estero `I12738 × I12742` and `113.7 km` Dominican Republic `I15601 × I17906`) and `60` regionally-replicated screen links (incl. `13.7 km` Colombian `I23672 × I23895`, `ARG_22640 × ARG_22647`, and `EPS003 × EPS011`). All `196` Study 5 controls remain preserved in [`americas/outputs/evidence.jsonl`](americas/outputs/evidence.jsonl) (`257` total arms).

---

## 3. Monotonic Reference Tree Extension & Verification

[`extend_trees.py`](extend_trees.py) extends the `22`-panel `genetic-networks` `trees.tsv` (`5,142` nodes) monotonically to **`5,548` nodes** ([`outputs/trees.tsv`](outputs/trees.tsv), `+176` `YFull 14` nodes and `+230` `PhyloTree RSRS 17.2` nodes) without modifying or deleting any existing node.

Verify offline with standard library + `genetic-network-discovery`:

```bash
python3 -B 50_oceania_americas_panels/verify.py --builder ../genetic-network-discovery
```
