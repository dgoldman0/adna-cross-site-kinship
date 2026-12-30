# Study 72. Reconstructing overlooked movements between ancient communities

**Pre-unblinding Stage 1 halt.** Following the pre-registered stopping rule in [DESIGN.md](DESIGN.md), Study 72 halts after Step 1 component-collapse accounting and 200-draw artificial-history calibration without unblinding historical validation alleles or making migration claims. Two independent constraints prevent reliable directional migration inference in the frozen 45-panel archive: (1) enforcing connected-component independence and anchor-site exclusion collapses the `1,400` pre-screening opportunities to **`317` assessable comparisons** (`155` unique 4-cell validation sets; `269` when also uniting `pedigrees.jsonl` arms), **`100%` of which sit in the smallest `5–9` validation size band (`max min_cell = 8`, zero comparisons in `10–19` or `20+`)** with `90.2%` (`286/317`) concentrated in a single Central European `0–999 CE` corridor; and (2) across `200`-draw disjoint `catalog` artificial-history calibrations, local autosomal patterns achieve **`0.0%–1.0%` (`0–2/200`)** directional recovery at `25%` migrant introduction in the realistic West Eurasian regimes (`WithinEurope` and `InterRegional`, across all three size bands) and only **`7.0%` (`14/200`)** even in a `CrossContinental` (`EastAsia -> Carpathian`, `20+` band) stress test—trailing same-marker single SNPs (`13.0%`, `26/200`) and 10-PC genome-wide ancestry (`43.0%`, `86/200`), collapsing to `2.5%` (`5/200`) under 10-PC ancestry adjustment, while ambiguous demographic controls (`symmetric_exchange_25pct`, `common_third_source_25pct`) produce **`16.0%–25.0%`** false directional calls for patterns (`44.0%–54.0%` for `pca10`).

![Study 72 Stage 1 bottleneck and calibration summary](figures/fig1_study72_calibration_and_bottleneck.png)

## 1. Pre-Collapse vs. Post-Collapse Coverage Bottleneck

The [coverage census](outputs/coverage.tsv) counts one representative per nuclear family and separates `catalog` (`6,964 / 8,273` retained), `fit` (`1,593 / 1,853` retained), and `reference` (`1,732 / 2,062` retained). Before collapsing connected components across the release, [outputs/opportunities.tsv](outputs/opportunities.tsv) counts:

| Gap between period centers | Distant pairs of site-periods | Nonoverlapping birth ranges | Earlier local comparison available | Both regions sampled in both periods | Earlier source comparison also available |
|---|---:|---:|---:|---:|---:|
| 500 years | 629,792 | 471,507 | 118,989 | 1,282 | 1,181 |
| 1,000 years | 538,709 | 538,709 | 100,251 | 195 | 195 |
| 1,500 years | 434,913 | 434,913 | 45,356 | 27 | 24 |

That pre-collapse ceiling gives **1,400 overlapping comparisons** (`1,181 + 195 + 24`) before enforcing Step 1 relatedness collapse, anchor-site exclusion, spanning-component removal, exchangeability, and blind marker observability.

Applying Step 1 (`calibrate_migration.py`, [outputs/step1_identity_audit.tsv](outputs/step1_identity_audit.tsv), [outputs/post_collapse_opportunities.tsv](outputs/post_collapse_opportunities.tsv)) unites all measured release links and accepted pedigree relationships into `725` clean `fit` connected components (`622` valid dated lexical representatives; `0` 22-autosome duplicate hits at `p0 / 0.3177 <= 0.65`; `517/622` between-site exchangeable under discovery-derived within-assay TV coverage tertiles; identical `317` result when omitting the `1` `unresolved` relationship):

| Collapse definition | Lag (yr) | Pre-collapse | Post-component & spanning excl. | Band `5–9` | Band `10–19` / `20+` | Max min-cell | Assessable & exchangeable | Unique 4-cell sets |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Primary (`links + accepted rels`) | `500` | `1,181` | `302` | `302` | `0` / `0` | `8` | `302` | `150` |
| Primary (`links + accepted rels`) | `1,000` | `195` | `15` | `15` | `0` / `0` | `5` | `15` | `5` |
| Primary (`links + accepted rels`) | `1,500` | `24` | `5` | `5` | `0` / `0` | `5` | `0` | `5` |
| Strict (`+ pedigrees.jsonl arms`) | `500` | `1,181` | `269` | `269` | `0` / `0` | `7` | `269` | `118` |
| Strict (`+ pedigrees.jsonl arms`) | `1,000 / 1,500` | `219` | `0` | `0` | `0` / `0` | `0` | `0` | `0` |

Across all `317` primary assessable comparisons ([outputs/corridor_breakdown.tsv](outputs/corridor_breakdown.tsv)), `90.2%` (`286/317`) are Lag-1 `0–499 CE -> 500–999 CE` Central European pairs (`Germany <-> Hungary`: `245`; `Germany <-> Croatia/Slovakia/Serbia`: `37`; `Croatia/Slovakia <-> Hungary`: `4`), with the remaining `31` split between `UK <-> Germany/Czechia` (`15`, Lag-2) and `Armenia/Georgia <-> Germany/Czechia` (`16`, Lag-1). None of the `317` pairs already share a direct cross-site link in `merged.jsonl`.

## 2. Pre-Unblinding Artificial-History Calibration (`200` Draws per Condition)

Calibration uses strictly disjoint `catalog` discovery families partitioned into sample-disjoint `cal` (threshold-setting, `200` null draws per `(regime, band, method)`) and `eval` (`200` evaluation draws per condition) halves across `6` geographic hubs (`Carpathian_HU_AT`, `NorthSea_DK_SE`, `Britain_UK`, `Italy_Med`, `Caucasus_AM_GE`, `EastAsia_CN_MN`), with exact batched masked-donor transfer retaining recipient assay, coverage, and missingness mask, and ridge-logistic ancestry expectations fitted strictly on the `6,383` `catalog` individuals outside all calibration hubs ([outputs/calibration_thresholds.tsv](outputs/calibration_thresholds.tsv), [outputs/calibration_summary.tsv](outputs/calibration_summary.tsv)).

### 25% Introduction Recovery vs. Pre-Registered `80%` Gate (`n = 200` draws each)

| Regime & validation band | Local `patterns` (`evF` / `full`) | `patterns` S73-clean (`evF`) | `same_markers` (`evF`) | `< 3%` `rare_tvs` (`evF`) | `pca10` ancestry (`evF` / `full`) | `patterns_pc10_adj` (`evF`) | Mean `A₀ − B₀` (`pat` / `sm` / `pca10`) |
|---|---:|---:|---:|---:|---:|---:|---|
| `WithinEurope` `5–9` *(actual archive)* | `1.0%` (`2/200`) / `0.0%` | `1.0%` (`2/200`) | `2.0%` (`4/200`) | `2.5%` (`5/200`) | `5.0%` (`10/200`) / `2.0%` | `1.0%` (`2/200`) | `0.013` / `0.018` / `0.984` |
| `WithinEurope` `20+` *(ideal)* | `0.0%` (`0/200`) / `0.0%` | `1.0%` (`2/200`) | `1.0%` (`2/200`) | `1.5%` (`3/200`) | `9.5%` (`19/200`) / `1.0%` | `0.5%` (`1/200`) | `0.015` / `0.042` / `0.964` |
| `InterRegional` `5–9` *(actual archive)* | `1.0%` (`2/200`) / `0.0%` | `3.5%` (`7/200`) | `0.5%` (`1/200`) | `1.5%` (`3/200`) | `32.0%` (`64/200`) / `18.0%` | `2.0%` (`4/200`) | `0.020` / `0.074` / `0.949` |
| `InterRegional` `20+` *(ideal)* | `3.5%` (`7/200`) / `0.5%` | `2.5%` (`5/200`) | `2.5%` (`5/200`) | `1.0%` (`2/200`) | `42.0%` (`84/200`) / `22.0%` | `0.5%` (`1/200`) | `0.030` / `0.071` / `0.945` |
| `CrossContinental` `5–9` *(stress)* | `2.0%` (`4/200`) / `1.5%` | `3.0%` (`6/200`) | `10.0%` (`20/200`) | `2.5%` (`5/200`) | `22.5%` (`45/200`) / `18.5%` | `1.0%` (`2/200`) | `0.148` / `0.249` / `1.015` |
| `CrossContinental` `20+` *(stress)* | `7.0%` (`14/200`) / `6.0%` | `8.5%` (`17/200`) | `13.0%` (`26/200`) | `1.5%` (`3/200`) | `43.0%` (`86/200`) / `39.0%` | `2.5%` (`5/200`) | `0.227` / `0.327` / `1.019` |

*Notes:* At `5%` and `10%` introductions, `patterns` even-chromosome recovery stays `0.0%–2.0%` (`0–4/200`) across every regime and size band. In `CrossContinental 20+`, reverse introduction (`Carpathian -> EastAsia`, `25%`) recovers `21.5%` (`43/200`) for `patterns` (`23.0%` S73-clean, `18.0%` `same_markers`, `39.5%` `pca10`), reflecting European-weighted ascertainment and higher within-East-Asia variance across China/Mongolia. Removing Study 73 structural/OOA rare clusters (`patterns_no_ooa_struct`) leaves performance essentially unchanged (`+0.0` to `+1.5 pp`).

### Why Local Patterns Lose to Genome-Wide Ancestry—and Where Controls Fail

1. **Weak per-chromosome regional contrast under winner's curse:** Selecting one local pattern per even chromosome yields an out-of-sample `A₀ − B₀` contrast of only `0.013–0.030` across West Eurasia (`1,045–2,171 km`), so even a `25%` migrant pulse shifts `B₁` by only `0.003–0.008`—several times smaller than finite-sample noise in `|A₁ − A₀|` and `|A₀ − B₁|`. Even across continents (`EastAsia -> Carpathian`), where `A₀ − B₀` rises to `0.227`, same-marker single SNPs achieve larger contrast (`0.327`) and nearly twice the directional recovery (`13.0%` vs `7.0%`), while pooling ~`15,000` unlinked markers in `pca10` retains `A₀ − B₀ ≈ 1.0` (`43.0%` directional recovery, `92.5%` top-1 source accuracy).
2. **Nearly all cross-continental pattern contrast is captured by broad ancestry:** Conditioning on `10` within-set LOCO ancestry PCs (`patterns_pc10_adj`) cuts the `CrossContinental 20+` contrast by `97%` (`+0.227 -> +0.006`) and reduces `25%` recovery to `2.5%` (`5/200`; `0.0%` under `20` PCs + panel indicators).
3. **Odd-chromosome nomination alone is not specific:** Under `0%` migration (`null_0pct`, `20+` band), `>= 2` odd-chromosome rare matches fire in `70%–100%` of draws, and `>= 1` pattern still clears independent replication (`early_A > 0` and `late_B > early_B`) in `10%–40%` of null draws for `patterns` and `100%` for `same_markers` and `rare_tvs`.
4. **Technical robustness vs. demographic confounding (`20+` band):** Two-copy pattern posteriors remain calibrated under a `50%` artificial missingness drop (`lab_coverage_shift`: `2.5%–4.0%` FPR vs. `11.5%` for `same_markers` in `InterRegional`) and single-site kin clusters (`kin_cluster`: `2.5%–4.5%` FPR). However, once divergence is strong enough to generate signal (`CrossContinental 20+`), ambiguous demographic histories breach the `<= 5%` FPR gate across every unadjusted method:
   - `symmetric_exchange_25pct`: `16.0%` (`32/200`) `patterns`, `21.5%` (`43/200`) `same_markers`, `44.0%` (`88/200`) `pca10` (independent binomial fluctuations between symmetric migration draws create spurious asymmetry).
   - `common_third_source_25pct`: `25.0%` (`50/200`) `patterns`, `19.0%` (`38/200`) `same_markers`, `54.0%` (`108/200`) `pca10` (a third source closer to B pulls A toward B faster than B moves, imitating `B -> A` migration).
   - `founder_drift` (3-founder bottleneck, `0%` migration): `6.0%` `patterns`, `14.5%` `same_markers`, `14.0%` `pca10` (`14.5%–16.0%` for `pca10` across all three regimes).
   - `masked_source_25pct` (true source hidden): `39.5%` (`79/200`) false source localization for `pca10` in `InterRegional 20+` (Italy absorbs hidden Caucasus affinity along the West Eurasian cline), vs. `3.0%` for `patterns` and `0.0%` across `CrossContinental 20+`.

## 3. Verification and Reproduction

Offline verification checks all frozen metadata tables, synthetic fixtures, and all six Stage 1 output digests and stopping-rule invariants:

```sh
python3 -B 72_ancient_migration_links/verify.py
python3 -B 72_ancient_migration_links/verify.py --registry "$REGISTRY" --store "$STORE"
```

Full Stage 1 replay (verified byte-identical on `geekom` across `--workers 12` [`590.2 s`] and `--workers 8` [`877.8 s`], `diff -qr` clean):

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B 72_ancient_migration_links/calibrate_migration.py \
  --registry "$REGISTRY" \
  --store "$STORE" \
  --panel "$PANEL" \
  --study73-tsv 73_regional_lineage_markers/outputs/all_rare_haplotypes.tsv \
  --out 72_ancient_migration_links/work/replay_stage1 \
  --workers 8 --draws 200
```

Tracked Stage 1 outputs: [outputs/step1_identity_audit.tsv](outputs/step1_identity_audit.tsv), [outputs/post_collapse_opportunities.tsv](outputs/post_collapse_opportunities.tsv), [outputs/corridor_breakdown.tsv](outputs/corridor_breakdown.tsv), [outputs/calibration_thresholds.tsv](outputs/calibration_thresholds.tsv), [outputs/calibration_summary.tsv](outputs/calibration_summary.tsv), [outputs/study72_stage1_summary.json](outputs/study72_stage1_summary.json), and [figures/fig1_study72_calibration_and_bottleneck.png](figures/fig1_study72_calibration_and_bottleneck.png).
