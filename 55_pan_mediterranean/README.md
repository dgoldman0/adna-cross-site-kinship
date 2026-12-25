# Study 55 — Unified Pan-Mediterranean `Adaptive Kinship` Screen (`55_pan_mediterranean`)

![Study 55 Summary](figures/study55_pan_mediterranean.png)

## Overview & Main Takeaways

Pooling all eight historical Mediterranean panels (`3000 BCE – 1850 CE`, `1,602` profiles across `aegean_anatolia_ba`, `mediterranean`, `punic_greek_med`, `roman_iberia`, `roman_italy`, `roman_balkans`, `roman_anatolia`, and `medieval_mediterranean`) together with four Mediterranean-basin burials owned solely by `jewish` (`I33809.TW`, `I33893.TW`, `I19500.AG`, `I5696.SG`) into one synchronized `1,606`-profile `cohort_schema: 1` cohort via `select_cohort.py both` (`0` duplicate `master_id`s, `1,278,623` scored pairs) runs `adaptive-kinship screen` (`92.3 s`, `4.9 GiB` RSS) and `stability --workers 16` (`187.3 s`, `7.9 GiB` RSS) with zero fold-variance quarantines (`unstable_prediction = 0`, `few_peers = 0`, `iteration_limit = 0`). Excluding `maghreb_canaries` (`26` Paleolithic–Neolithic Maghreb genomes `< -3000 BCE` and `21` Atlantic Canary Islands profiles) keeps the fitted `[6, 5, 5]` recursive tree focused on historical circum-Mediterranean variation (`R0` Western/Central Mediterranean `n = 934`; `R10` Aegean–Anatolian `476`; `R1100` Imperial Roman/Eastern Mediterranean `53`; `R1101` Levantine `90`; `R1110`/`R1111` Punic–North African `34`/`19`).

Four empirical results emerge from the unified screen and its Stage-2 validation across `42` audited targets:

1. **Near-complete recovery of single-panel screens and automatic cross-panel seam stitching:** Across the seven regional studies with unified `main_leads.tsv` tables, the single Pan-Mediterranean run recovers **`171 / 172`** single-panel triggers (the sole dropped pair, `I3810.AG × LP115_5.TW` in `medieval_mediterranean`, was an `asymmetric` cross-site false trigger in Study 44 that scores `0.0 cM` `4`-way and `unrelated` in Stage 2) and **`144 / 145`** single-panel `stable` pairs (`145 / 146` existing `merged.jsonl` measured links across all eight panels + Hvar; the sole drop, `I13518.AG × I19364.AG` at Palace of Nestor, drops to `8/20` votes and `0.0 cM` `4`-way). All **`3 / 3`** cross-panel within-cemetery seams stitch automatically at `20/20` stability votes: Tarquinia `TAQ005.AG × TAQ015.AG` (`3,375.5 cM` `4`-way, `punic_greek_med × roman_italy`), `TAQ015.AG × TAQ018.AG` (`1,274.4 cM`), and Oylum Höyük `I14790.AG × I14791.AG` (`2,583.9 cM`, `roman_anatolia × medieval_mediterranean`).
2. **Zero undiscovered long-distance cross-panel Mediterranean kinship:** Outside those three cemetery boundary seams, zero cross-panel pairs cross `Adaptive Kinship` trigger thresholds. All `6 / 6` relaxed cross-panel `DIFF_SITE` pairs (`z >= 3.5, z_tv >= 2.0` or `z >= 4.2` — four Turkic-admixed Ottoman `MA2195.SG` pairs, the `835`-year Arabian-corridor pair `syr013.SG × I11095.AG` previously analyzed on diploid data in Study 52, and low-overlap `AID014.AG × I19722.AG`) and all `5 / 5` relaxed within-panel `DIFF_SITE` pairs (including Viminacium `R6759.SG × R9673.SG` and `MA2195.SG × Çapalıbağ`) yield `0.0 cM` `4`-way pHMM IBD in Stage 2. On the synchronized standalone graph, `1,404` exact `<= 180 yr` Y/mtDNA matches (`607` cross-panel: `142` Y, `465` mt) include `4` dual-exact pairs, of which the `3` unlinked pairs sit at unrelated autosomal baseline (`adjusted = 0.988–0.999`, `z <= 1.01`).
3. **Genuine distant-kinship rescues from diluting dense sites in tiny regional panels:** Diluting `Baq'ah` (`n = 20`) from `25%` of Study 4's `80`-person Levant panel to `1.2%` of the Pan-Mediterranean cohort restores a calibrated local baseline (`Within-Baq'ah` median `adjusted = 0.9945`) and automatically promotes **`4` unannotated `20/20` `stable` `Baq'ah` relatives** validated against `7–9 / 30` same-site `Baq'ah` peers (`genome_sub_median = 0.971–1.003`, `0/135` peer-null): `I6566 × I6570` (`538.4 cM` `4`-way across `5` autosomes), `I6459 × I6566` (`271.9 cM`, `4` chrs), cross-publication `I3987 × I6460` (`209.2 cM`, `2` chrs, *Akbari 2026 × Agranat-Tamir 2020*), and `I3703 × I6567` (`103.8 cM`). Pooling also automatically rescues `Smiljan` `I23995 × I23996` (`20/20`, `78.5 cM` `4`-way), `7` `Lasithi` Minoan cave relatives that survive Aegean-matched peer checks (including cross-publication `HGC011 × I0073` `358.7 cM`, `HGC003 × I0073` `86.3 cM`, and `HGC001 × HGC040` `129.1 cM` against `30/30` Greek peers), `syr005 × syr013` (`45.4 cM`, retaining the Arabian-peer and ROH caveats of Studies 4 and 52), and `8` recorded `pedigrees.jsonl` controls newly elevated to `16–20/20` `stable` (including `Lucena` `I35948 × I37207` and `roman_anatolia` `R12245 × R12246`).
4. **Three concrete cohort-pooling failure modes that mandate independent guards:**
   - **Built-in `check_identity` missed `4 / 4` reviewed holds (`check_identity = 0`):** Sparse duplicate skeleton `EV19.SG × EV7A.SG` (`adjusted = 0.5065` over `9,755` SNPs, `min_chr_post1 = 0.1824`) and the three high-endogamy Iberian holds (`I3983 × I4054`, `ldo048 × ldo249`, `ldo058 × ldo263`, `adjusted = 0.757–0.769`) all passed as `20/20` `stable` segments, showing that an explicit `22`-autosome duplicate-skeleton guard (`prescreen_global.py --identity-only`) cannot be replaced by `Adaptive Kinship`'s internal check.
   - **Coarse-leaf compression produced `5` `stable` within-site triggers that collapse to `0.0 cM` `4`-way on local peers:** Because `Lasithi` (`Within-Lasithi` median `adjusted = 0.9858`, `-1.4%` bottleneck shift inside `476`-person `R10`) and Northern-shifted Lombard `Collegno` (inside `934`-person `R0`) were not split into separate leaves, `5` newly `stable` within-site triggers fell to `0.0 cM` `4`-way IBD once checked against local peers: `I10264 × I2198` (`Tel Megiddo`, `330` yr apart, `20/20`), `CL93 × CL97` (`Collegno`, `13/20`, collapsing against Northern-European peers), `HGC020 × HGC024` (`Lasithi`, `20/20`), and `HGC024 × I0070` (`18/20`) / `HGC063 × I0070` (`19/20`) after correcting Stage-2 peer drift.
   - **Global Stage-2 peer drift on endogamous sites:** Under default `--peer-min-ratio 0.97`, global nearest-peer selection excluded `Lasithi`'s own Cretan neighbors (`p25 = 0.9770`), pulling Spanish and Carthaginian peers (`0/30` Lasithi peers) and inflating `HGC024 × I0070` (`128.6 → 0.0 cM`) and `HGC063 × I0070` (`115.0 → 0.0 cM`). Restricting Stage 2 to Aegean peers (`--peer-min-ratio 0.93`, `12–15/30` Lasithi and `23–30/30` Greek peers) separated `HGC011 × I0073` (`358.7 cM`), `HGC001 × HGC040` (`129.1 cM`), and `HGC003 × I0073` (`86.3 cM`) from those two `0.0 cM` pairs.

---

## Single-Panel vs. Unified Pan-Mediterranean Recovery

Comparison against the seven regional studies with unified `main_leads.tsv` outputs ([`outputs/single_panel_comparison.tsv`](outputs/single_panel_comparison.tsv)):

| Panel | Profiles | `merged.jsonl` Links (`PM stable`) | Single-Panel Triggers | Recovered in Pan-Med | Lost | Single-Panel Stable | Recovered Stable | Gained Triggers (`Stable`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `aegean_anatolia_ba` | 203 | 30 (`29`) | 35 | 35 | 0 | 31 | 30 | +17 (`+10`) |
| `punic_greek_med` | 396 | 26 (`26`) | 34 | 34 | 0 | 29 | 29 | +2 (`+2`)* |
| `roman_iberia` | 296 | 36 (`36`) | 45 | 45 | 0 | 36 | 36 | +5 (`+4`)* |
| `roman_italy` | 187 | 22 (`22`) | 25 | 25 | 0 | 23 | 23 | +1 (`0`) |
| `roman_balkans` | 186 | 12 (`12`) | 13 | 13 | 0 | 12 | 12 | 0 (`0`) |
| `roman_anatolia` | 79 | 3 (`3`) | 6 | 6 | 0 | 3 | 3 | 0 (`+2`) |
| `medieval_mediterranean` | 170 | 11 (`11`) | 14 | 13 | 1† | 11 | 11 | 0 (`0`) |
| **Total (`7` regional)** | **1,517** | **140 (`139`)** | **172** | **171** | **1†** | **145** | **144** | **+25 (`+18`)** |
| `mediterranean` (multi-stage) | 85 | 5 (`5`) | — | — | — | — | — | `14` total (`11` stable) |
| `jewish` Med anchors + seams | 4 | 1 (`1`) | — | — | — | — | — | `+3` cross-panel seams (`20/20`) |

*\*Includes the `4` previously reviewed holds retained as `PRIMARY` controls (`EV19 × EV7A` in `punic_greek_med`; `I3983 × I4054`, `ldo048 × ldo249`, `ldo058 × ldo263` in `roman_iberia`). †Sole dropped trigger is `I3810.AG × LP115_5.TW`, an `asymmetric` cross-site false trigger in Study 44.*

---

## Key Stage-2 Audited Pairs (`outputs/stage2_audit.tsv`)

| Pair (`Panel`) | Site(s) / Gap | Pan-Med `Z` (`all / TV`, `votes`) | `4`-Way IBD (`cM`, `0/135` null) | Local Peer Check | `GK` Best (`LLR all / TV`, LOCO TV) | Assessment |
|---|---|---:|---:|---|---|---|
| `TAQ005 × TAQ015` (`pg × ri`) | Tarquinia (`0 km`, seam) | `37.2 / 29.1` (`20/20`) | `3,375.5` (`22/22`) | `sub = 0.779` | `onlyAB_1` (`+951.7 / +504.9`, `22/22`) | Cross-panel seam stitched |
| `I14790 × I14791` (`ra × mm`) | Oylum Höyük (`0 km`, seam) | `32.5 / 23.7` (`20/20`) | `2,583.9` (`16/16`) | `sub = 0.807` | `onlyAB_1` (`+615.1 / +372.3`, `22/22`) | Cross-panel seam stitched |
| `TAQ015 × TAQ018` (`ri × pg`) | Tarquinia (`0 km`, seam) | `18.0 / 14.8` (`20/20`) | `1,274.4` (`13/13`) | `sub = 0.912` | `onlyAB_2` (`+409.3 / +214.1`, `22/22`) | Cross-panel seam stitched |
| `I6566 × I6570` (`med`) | Baq'ah (`-1350 BCE`) | `10.5 / 7.9` (`20/20`) | `538.4` (`5/5`) | `9/30` Baq'ah (`sub = 0.971`) | `onlyAB_3` (`+178.2 / +72.3`, `22/22`) | Rescued distant kin (new) |
| `HGC006-035 × HGC017-023-029` (`ab`) | Lasithi (`-2179/-2100`) | `8.1 / 7.3` (`20/20`) | `389.1` (`5/5`) | `2/30` Lasithi, `9` Gr. (`sub = 0.985`) | `onlyAB_4/3` (`+119.9 / +73.7`, `22/22`) | Rescued distant kin (St. 41 dist.) |
| `HGC011 × I0073` (`ab`) | Lasithi (cross-pub) | `9.7 / 7.5` (`20/20`) | `358.7`† (`4/4`) | `12/30` Lasithi (`sub = 0.977`)† | `onlyAB_3` (`+112.0 / +76.5`, `22/22`)† | Rescued cross-pub kin |
| `HGC011 × HGC018` (`ab`) | Lasithi (`-2100 BCE`) | `9.1 / 6.8` (`20/20`) | `280.0` (`3/3`) | `4/30` Lasithi, `13` Gr. (`sub = 0.983`) | `onlyAB_3` (`+133.6 / +47.2`, `22/22`) | Rescued distant kin (St. 41 dist.) |
| `I6459 × I6566` (`med`) | Baq'ah (`-1284/-1350`) | `7.9 / 7.1` (`20/20`) | `271.9` (`4/4`) | `8/30` Baq'ah (`sub = 0.979`) | `onlyAB_3` (`+100.4 / +67.5`, `22/22`) | Rescued distant kin (new) |
| `I3987 × I6460` (`med`) | Baq'ah (cross-pub) | `7.9 / 7.3` (`20/20`) | `209.2` (`2/2`) | `8/30` Baq'ah (`sub = 1.003`) | `onlyAB_3` (`+123.9 / +55.3`, `22/22`) | Rescued cross-pub kin |
| `HGC001 × HGC017-023-029` (`ab`) | Lasithi (`-2124/-2100`) | `8.6 / 7.3` (`20/20`) | `187.5` (`3/3`) | `4/30` Lasithi, `11` Gr. (`sub = 0.988`) | `onlyAB_3` (`+127.8 / +79.1`, `22/22`) | Rescued distant kin (St. 41 dist.) |
| `HGC001 × HGC040` (`ab`) | Lasithi (`-2124/-2156`) | `7.0 / 5.9` (`17/20`) | `129.1`† (`1/1`) | `12/30` Lasithi, `30` Gr. (`sub = 0.989`)† | `onlyAB_3` (`+64.9 / +24.5`, `21/22`)† | Rescued distant kin (new) |
| `I3703 × I6567` (`med`) | Baq'ah (`-1350 BCE`) | `8.0 / 5.4` (`20/20`) | `103.8` (`1/1`) | `7/30` Baq'ah (`sub = 0.990`) | `onlyAB_3` (`+111.0 / +31.1`, `21/22`) | Rescued distant kin (new) |
| `I23995 × I23996` (`pg`) | Smiljan (`-779/-794`) | `7.6 / 5.7` (`20/20`) | `78.5` (`1/1`) | `sub = 0.997` | `onlyAB_4` (`+74.0 / +44.4`, `17/22`) | Rescued distant kin (St. 36 dist.) |
| `syr005 × syr013` (`ra`) | Tell Qarassa (`717/715 CE`) | `8.7 / 6.7` (`20/20`) | `45.4` (`1/1`) | `0/30` Arabian (`sub = 0.994`) | `onlyAB_3` (`+53.7 / +29.7`, `22/22`) | Arabian-peer / ROH caveat |
| `HGC024 × I0070` (`ab`) | Lasithi (cross-pub) | `10.1 / 6.5` (`18/20`) | `0.0`† (`128.6` glob) | `15/30` Lasithi (`sub = 0.982`)† | `onlyAB_3` (`+86.6 / +48.9`, `22/22`)† | Collapsed on local peers (peer drift) |
| `HGC063 × I0070` (`ab`) | Lasithi (cross-pub) | `7.1 / 5.0` (`19/20`) | `0.0`† (`115.0` glob) | `14/30` Lasithi (`sub = 0.968`)† | `onlyAB_3` (`+37.0 / +16.7`, `22/22`)† | Collapsed on local peers (peer drift) |
| `I10264 × I2198` (`med`) | Tel Megiddo (`330 yr` gap) | `6.7 / 3.3` (`20/20`) | `0.0` (`0/0`) | `10/30` Megiddo (`sub = 0.974`) | `onlyAB_3` (`+53.4 / +12.0`, `22/22`) | Collapsed on local peers (diachronic) |
| `CL93 × CL97` (`ri`) | Collegno (`600 CE`) | `5.6 / 3.7` (`13/20`) | `0.0` (`0/0`) | `17` UK, `2` Col. (`sub = 0.983`) | `onlyAB_3` (`+41.9 / +10.7`, `22/22`) | Collapsed on N. European peers |
| `syr013 × I11095` (`ra × mm`) | Syria ↔ Palestine (`835 yr`) | `3.7 / 2.6` (`untrig`) | `0.0` (`0/0`) | `sub = 1.031` | `onlyAB_4` (`+2.7 / +2.5`, `21/22`) | Cross-panel Arabian drift (St. 52) |
| `R6759 × R9673` (`rb`) | Viminacium (`2` necropolises) | `4.4 / 3.8` (`untrig`) | `0.0` (`0/0`) | `sub = 1.023` | `unrelated` (`0.0 / 0.0`, `22/22`) | Unrelated cross-site null |

*†Aegean-matched Stage-2 run (`--peer-min-ratio 0.93`, `203`-profile `aegean_anatolia_ba` peer pool). Full `42`-row breakdown in [`outputs/stage2_audit.tsv`](outputs/stage2_audit.tsv).*

---

## Portable `genetic-networks` Evidence Layer (`outputs/evidence_layer.jsonl`)

Validated cross-panel seams, rescued distant-kin links, and newly promoted recorded controls are packaged as a standalone `canonical-registry-v1` `role: evidence` layer (`kind: "evidence_layer"`, `schema: 1`, `build: "GRCh37"`, `min_cm: "4"`, `map_id: "grch37_1240k_std"`) via [`export_evidence_layer.py`](export_evidence_layer.py). It carries `37` `person_check` records, `20` measured `12 cM` `link` intervals (`3` cross-panel cemetery seams at Tarquinia and Oylum Höyük, `3` rescued `Baq'ah` pairs whose endpoints carry no legacy map conflict, `6` Aegean-validated `Lasithi` pairs, `Smiljan` `I23995 × I23996`, and `7` newly `stable` recorded controls), and `16` new pedigree `arm` records (`14` `screen_segment` arms including arm-only `I3703.AG × I6567.AG` to respect `I3703.AG`'s `grch37_mediterranean_legacy` map, plus `2` conservative `lead` arms for `HGC005 × HGC011` and `syr005 × syr013`), excluding all `4` held pairs and all `5` coarse-leaf/peer-drift collapses.

---

## Reproducibility & Offline Verification

All summary tables, manifests, scripts, portable evidence-layer JSONL, and figures are tracked in Git without hardcoded private paths. Verify all outputs offline:

```bash
python3 -B 55_pan_mediterranean/verify.py
```

Key files:
- [`DESIGN.md`](DESIGN.md) & [`cohort_spec.json`](cohort_spec.json) — Pre-registered `cohort_schema: 1` specification and protocol.
- [`build_summary_tables.py`](build_summary_tables.py) — Curated table assembly and seven-study comparison builder.
- [`export_evidence_layer.py`](export_evidence_layer.py) — Exports [`outputs/evidence_layer.jsonl`](outputs/evidence_layer.jsonl) (`role: evidence`, `map_id: grch37_1240k_std`).
- [`make_figure.py`](make_figure.py) — Rebuilds [`figures/study55_pan_mediterranean.png`](figures/study55_pan_mediterranean.png) and [`.pdf`](figures/study55_pan_mediterranean.pdf).
- [`verify.py`](verify.py) — Standalone offline integrity and consistency verifier.
- [`outputs/`](outputs/) — `evidence_layer.jsonl`, `inputs.tsv`, `cohort_manifest.tsv`, `screen_summary.tsv`, `stability_summary.tsv`, `validation.tsv`, `agreement.tsv`, `consensus.tsv`, `nodes.tsv`, `iterations.tsv`, `leaf_summary.tsv`, `within_site_baselines.tsv`, `single_panel_comparison.tsv`, `triggers.tsv`, `stage2_audit.tsv`, `pedigree_arms_audit.tsv`, `lineage_summary.tsv`, `dual_exact_lineages.tsv`.
