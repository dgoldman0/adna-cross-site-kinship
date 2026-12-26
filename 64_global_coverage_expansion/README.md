# Study 64 — Global Underrepresented-Region Coverage Expansion (`64_global_coverage_expansion`)

Study 64 expands the `32`-panel `genetic-networks` release (`c78b7e05...`, `11,510` historical profiles, `73.9%` European) across the largest remaining public ancient-DNA coverage blind spots outside Europe via **9 standalone `canonical-registry-v1` `main` panels** (`+2,203` unique historical profiles, `+256` strictly audited within-site `>= 12 cM` links, `0` unverified cross-site links in `panel.jsonl`, and `+654` monotonic `YFull 14` / `PhyloTree RSRS 17.2` tree nodes from `6,260 -> 6,914`), integrated into `genetic-networks` release `a165601a485027b7ff3e443fe09cb8cd09b209a40a74c68fa9187f77eada8f4e` (`41` main panels, `13,713` historical profiles, `3,720` linked pairs, `6,856` segments), while cleanly parking `299` `lead` arms (`415` focal distant/cross-site pairs in `distant_leads.tsv`) and `5,951` cross-panel `seam_leads.tsv` rows for unified Wave 5 topology-partitioned local-peer Stage-2/3 verification (`10_unified_deep_sweep/`).

## Design & Surface-Pass Guardrails

Full pre-registered rules live in [DESIGN.md](DESIGN.md) and live milestone state in [PROGRESS.md](PROGRESS.md). Every panel enforces:

1. **Exact GRCh37 `2M_compatibility` grid (`1,243,531` SNPs, `snp_sha256 = 8ded7425...`, `0` heterozygotes)** across `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`) and Poseidon `community-archive` `2025_SkourtaniotiJia_SCaucasus` (`v1.0.1`, `PRJEB89747`, `5/5` `POSEIDON.yml` MD5s verified, `711,580` direct `1240K` matches).
2. **Population-adjusted `22`-autosome duplicate-skeleton guard** (`prescreen_global.py --uniform-bundle-mask --basis-col cohort_role=isolated`) across all `11,503` existing profiles plus every Study 64 wave: collapsing `36` confirmed cross-study / cross-archive within-cohort duplicate clusters (`svd_r <= 0.58` or same-BAM `gmed <= 0.35`, plus same-site low-coverage holds at `gmed <= 0.50` — catching `DDN006_ss × geo029.SG` [Didnauri Grave 46], a Poseidon `geo015`/`gur017` metadata swap, Taiwan Liangdao-2 `LD2.AG × tai002.SG`, Nepal `Suila.SG × U1.AG`, `8` Yunnan duplicates, `CZY4657 × H393-2` at Chengziya, and `22` Siberian duplicates incl. `6` Rostovka graves) while preventing the predominantly European global median from falsely collapsing drifted Oceanian/Australian pairs (`Guam`, `Australia`, `Vanuatu`). Zero cross-panel duplicates entered any panel (`10` archaic Denisovan/Neanderthal rows excluded from Siberia; `NAT002_ss` package-scoped to avoid colliding with AADR `NAT002`).
3. **Paired all-SNP (`main`) + strict transversion-only (`tv_only`) `Adaptive Kinship` screens** with `within_site_baselines.tsv` coarse-leaf compression checks, a small-pocket deep-ancestry/drift guard (parking Mesolithic Kotias Klde CHG `KK1 × NEO281` and Cape York Mapoon `MH6/7/8` as `lead` arms), and a `site_median - 0.05` guard on dually compressed sites (retaining the `3` genuine 1st-degree `Devil's-Gate-Cave` pairs while parking `5` near-median pairs).
4. **Conservative surface-pass promotion:** `panel.jsonl` carries only audited **within-site** `>= 12 cM` links (`0` cross-site links); all cross-site, date-gap (`> 100 yr`), compressed-site, and sub-`12 cM` leads stay in `evidence.jsonl` (`lead` arms) and `distant_leads.tsv` (`role: context`) for Wave 5.

## Waves 1–4 Summary (`9` Standalone Main Panels)

| Wave | Subfolder | Panel | Unique Focal | Within-Site `12 cM` Links | Arms (`seg/rec/lead`) | Parked Distant (`distant_leads.tsv`) | Seam Leads (`seam_leads.tsv`) | Collapsed Dups (wc) | Trees (`nodes`) |
|---|---|---|---:|---:|---|---:|---:|---:|---|
| 1A | [`01_mainland_se_asia/`](01_mainland_se_asia/outputs/panel_summary.tsv) | `mainland_se_asia` | 60 | 5 | 19 (`5/2/12`) | 14 | 56 | 0 | `6260 → 6316` |
| 1B | [`02_oceania_australia_ext/`](02_oceania_australia_ext/outputs/panel_summary.tsv) | `oceania_australia_ext` | 61 | 0 | 13 (`0/2/11`) | 13 | 3,129 | 1 | `6316 → 6331` |
| 1C | [`03_sub_saharan_africa/`](03_sub_saharan_africa/outputs/panel_summary.tsv) | `sub_saharan_africa` | 74 | 0 | 2 (`0/2/0`) | 2 | 284 | 0 | `6331 → 6414` |
| 1D | [`04_south_caucasus/`](04_south_caucasus/outputs/panel_summary.tsv) | `south_caucasus` | 336 | 49 | 85 (`49/14/22`) | 36 | 19 | 3 | `6414 → 6447` |
| 2A | [`05_east_asia_tibet_sw/`](05_east_asia_tibet_sw/outputs/panel_summary.tsv) | `east_asia_tibet_sw` | 320 | 54 | 112 (`54/10/48`) | 58 | 621 | 8 | `6447 → 6566` |
| 2B | [`06_east_asia_plains_ne_jp_kr/`](06_east_asia_plains_ne_jp_kr/outputs/panel_summary.tsv) | `east_asia_plains_ne_jp_kr` | 351 | 52 | 96 (`52/3/41`) | 44 | 267 | 1 | `6566 → 6716` |
| 3 | [`07_south_asia_himalayas/`](07_south_asia_himalayas/outputs/panel_summary.tsv) | `south_asia_himalayas` | 203 | 26 | 49 (`26/7/16`) | 23 | 243 | 1 | `6716 → 6805` |
| 4A | [`08_siberia_far_east/`](08_siberia_far_east/outputs/panel_summary.tsv) | `siberia_far_east` | 443 | 57 | 275 (`57/90/128`) | 194 | 592 | 22 | `6805 → 6829` |
| 4B | [`09_central_asia_bmac_steppe/`](09_central_asia_bmac_steppe/outputs/panel_summary.tsv) | `central_asia_bmac_steppe` | 355 | 13 | 46 (`13/12/21`) | 31 | 740 | 0 | `6829 → 6914` |
| **Total** | **Waves 1–4 (`9` panels)** | — | **2,203** | **256** | **697 (`256/142/299`)** | **415** | **5,951** | **36 clusters** | **`6260 → 6914` (`+654`)** |

## Verification

Run the standalone regression suite across all `9` panels:

```sh
python3 64_global_coverage_expansion/verify.py
```

## Wave 5: Unified 41-Panel Deep Verification Sweep ([`10_unified_deep_sweep/`](10_unified_deep_sweep/README.md))

Running one topology-partitioned rank-`25` OOF-SVD prescreen across all `13,706` genotyped profiles (`10,250` isolated basis singletons, `97.3%` overall / `99.6%` Study-64 link recall), `4`-shard global Stage-2 validation (`356` targets), `15` regional local-peer sensitivity pools (`236` evaluations), and `54` unordered `152`-history joint `Genetic Kinship` trios yields [`10_unified_deep_sweep/outputs/evidence_layer.jsonl`](10_unified_deep_sweep/outputs/evidence_layer.jsonl) (`global_expansion_evidence`, `grch37_1240k_std`):

- **`582` zero-null `>= 12 cM` segments across `85` locally replicated pairs:** `1` cross-panel same-site reunion (`R11653.SG` `jewish` × `R11713.SG` `south_caucasus`, Beniamin), `17` cross-site bridges (Mae Hong Son Log Coffin caves, Okunevo Minusinsk Basin tri-site network, Afanasievo `Inskoy-Dol ↔ Kamyshta-1/Elo-1`, Arbulag, Bulgan Mongolia, Lake Baikal, Upper Ob/Altai, South Caucasus Georgia), `8` within-site component merges, and `59` within-site pedigree rescues (including *Shum Laka*, *Nepluyevsky Barrow*, *Qulongsazha*, *Xingyi*, *Udegram*, *Devil's-Gate-Cave*, *Atskuri*, and *Ust'-Belaya*).
- **`4` confirmed flat cross-library bleed / duplicate `hold` arms:** `BSB004.AG × KLK002.AG` (cross-panel `iron_age_kazakhstan × central_asia_bmac_steppe`), `BQ4623.AG × BQ4625.AG`, `M21.TW × M24_Wd.TW`, and `NAG012.AG.SG × NAG038.AG.SG`.
- **`32` global positives excluded cleanly (`17` founder-drift pockets + `15` local-peer collapses)** and `7` caveated pairs retained as arm-only `lead`/`recorded` records (including Seima-Turbino `I11048.AG.TW × I20305.AG` and Mesolithic CHG `KK1.SG × NEO281.SG`).

Verify Wave 5 independently via:

```sh
python3 64_global_coverage_expansion/10_unified_deep_sweep/verify.py
```
