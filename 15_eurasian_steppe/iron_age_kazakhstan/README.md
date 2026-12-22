# Substudy 15B — Iron Age Kazakhstan (`15_eurasian_steppe/iron_age_kazakhstan`)

**Main result.** Across `86` quality-passing Iron Age burials from Kazakhstan (`1750 <= BP <= 2950`, `1000 BCE – 200 CE`, `45` sites) in public `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`), the adaptive kinship screen recovered all `14` of `14` archive-annotated internal family controls on `main` and `external` (`11/12` in the tighter `core_800_300` subset where `KSH001 × NUR002` had `ratio = 0.9510` just above the `0.95` cutoff) and surfaced four notable findings unannotated in AADR `v66.p1`:

1. **Duplicate-skeleton identity hold on `MJ-51 × TAL003` (`Taldy-2`, `Järve et al. 2019` × `Gnecchi-Ruscone et al. 2021`):** the pre-registered 22-autosome identity audit flagged `MJ-51.SG` (`M`, `U5a1f1`, `R-M417`) and `TAL003.AG` (`M`, `U5a1f1`, downstream `R-YP1455`) across `22/22` autosomes (`min = 0.4449`, `max = 0.5931`, `<= 0.65` threshold). AADR `v66.p1` annotates both separately as `1.0d father-son(orderUnknown)` to `DA13.SG` (`Taldy-2`) without merging or flagging `MJ-51 × TAL003` as identical. Consequently, `KZ_C05` (`{DA13, MJ-51, TAL003}`) represents a two-person father–son pair sequenced across three studies rather than a three-person pedigree.
2. **Cross-border, cross-study Sarmatian pair `BSB002 × MJ-56` (`Bisoba`, Aqtöbe, Kazakhstan × `Perevolochan-2`, Bashkortostan, Russia, `160.46 km`):** surfaced in the `external` sensitivity fit linking `BSB002.AG` (`Gnecchi-Ruscone et al. 2021`, `F`, `500–200 BCE`) and `MJ-56.SG` (`Järve et al. 2019`, `F`, `727–396 calBCE`), both carrying maternal haplogroup `U5b2c` and distinct skeletal/kurgan codes (`id = [0.6941, 1.0978]`, non-duplicate). It passed `z = 14.93`, `z_tv = 9.27`, `20/20` forward and reverse votes, `both_alleles_excess = 1`, `84.25 cM` across two four-way pHMM intervals (`chr13: 55.29 cM`, `chr3: 28.96 cM`), and `onlyAB_2` (`LLR = 165.3` all / `53.3` TV, `22/22` LOCO) under the 30-peer nearest-ancestry bank.
3. **Distant-kinship pair `SGZ001 × SGZ002` (`Segizsay`, Aqtöbe, Kazakhstan, `0.0 km`):** surfaced by the scoped distant-kinship review (`F × F`, `375–201 calBCE` vs `500–300 BCE`, `mt = K1b1a` vs `A`). It carries **`90.34 cM` across four separate four-way pHMM intervals** (`chr5: 28.96 cM`, `chr1: 24.03 cM`, `chr16: 20.57 cM`, `chr3: 16.78 cM`), `5/6` substitution classes with both-alleles excess (`common_4way_tv = 0.655` regional / `0.701` nearest-ancestry), `onlyAB_4` (`LLR = 68.0` all / `25.2` TV), `22/22` LOCO stability, and no genome-wide inflation (`genome_tv = 1.0372`). Both `SGZ001.AG` and `SGZ002.AG` are already present in `genetic-networks/current` (`jewish.jsonl` Sarmatian comparators) without a recorded kinship edge.
4. **Low-overlap within-site trigger `KBU002 × KBU003` (`Kaynbulak-2`, Aqtöbe, Kazakhstan, `0.0 km`):** unrecorded `F × M` pair (`500–200 BCE`) sharing `mtDNA I4a` (`22,814` SNPs, `z = 9.28`, `z_tv = 5.28`, non-duplicate `id = [0.7810, 1.1247]`, `onlyAB_2` `LLR = 47.4` all / `12.1` TV and `22/22` LOCO under nearest-ancestry peers). Because low marker density prevents 12 cM window localization (`0.0 cM` four-way), it is retained as a genome-level lead rather than a measured segment link.

---

## 1. Cohort & Sensitivity Fits

Cohort definition follows [`DESIGN.md`](DESIGN.md) (`Kazakhstan`, `1750 <= BP <= 2950`, `Assessment = Pass`, `>= 10,000` autosomal SNPs, non-damage-restricted primary row per `Master ID`). Twenty-one candidate assays were logged in [`outputs/excluded.tsv`](outputs/excluded.tsv).

| Fit | People (`focal`) | Scored pairs | Focal triggered | Focal reproducible | Cross-site triggers | AADR controls | Table |
|---|---:|---:|---:|---:|---:|---:|---|
| `main` (Iron Age Kazakhstan) | 86 (`86`) | 3,612 | 15 | 14 | 3 | 14/14 (`14/14` repro) | [`main_leads.tsv`](outputs/main_leads.tsv) |
| `core_800_300` (`800–300 BCE`) | 63 (`63`) | 1,916 | 14 | 11 | 4 | 11/12 (`11/12` repro) | [`core_800_300_leads.tsv`](outputs/core_800_300_leads.tsv) |
| `external` (`+83` Central/West Steppe) | 169 (`86`) | 14,146 | 15 | 14 | 3 | 14/14 (`14/14` repro) | [`external_leads.tsv`](outputs/external_leads.tsv) |

On `core_800_300`, `KSH001 × NUR002` shifted slightly across the `0.95` ceiling (`ratio = 0.9510`, `z = 6.02`, still `19/20` stable on segment verification), while two `BIR012` pairs (`BIR012 × KBO001`, `170.7 km`, `date_gap = 142 yr`; `BIR012 × BIR013`) triggered only as `asymmetric` (`joint = 0`, no segments) and disappeared on `main` and `external`. In the `external` reference pool itself (`pair_role = ref`), the screen also recovered recorded `DA55 × DA56` (`Uchkun × Utrabat`, `610.5 km`, `2.0d`) plus unannotated external-pool relatives at `Bogdanovo-2` (`I30386 × I30387`) and `Boz-Barmak` (`BB.K.10.1, BB.K.12, BB.K.15, BB.K.6`).

---

## 2. Ordinary Triggered Focal Pairs & External Cross-Border Lead

| Pair | Sites (`km`) | AADR | Overlap (`TV`) | Ratio (`TV`) | `z` (`z_tv`) | Votes (fwd/rev) | Both alleles | `pm` all (`TV`) cM | Notes |
|---|---|---|---:|---:|---:|---:|---:|---:|---|
| `KSH001 × KSH003` | Karashoky-1 (`0.0`) | `1.0d sib` | 409,116 (`79,441`) | 0.7132 (`0.6987`) | 43.93 (`36.17`) | 20/20 | 1 | 2,502.0 (`1,834.0`) | `KZ_C01`; `mt = U5b2a1a2`; `panel.jsonl` link |
| `DA13 × TAL003` | Taldy-2 (`0.0`) | `1.0d F-S` | 444,470 (`89,812`) | 0.7570 (`0.7455`) | 37.51 (`31.55`) | 20/20 | 1 | 3,184.5 (`1,958.5`) | `KZ_C05`; `panel.jsonl` link |
| `ESZ001 × ESZ003` | Eleke-Sazy-2 (`0.0`) | `1.0d sib` | 433,048 (`85,408`) | 0.7700 (`0.7626`) | 35.39 (`28.96`) | 20/20 | 1 | 2,201.5 (`1,407.0`) | `KZ_C06`; `mt = J1b1a1e`; `panel.jsonl` link |
| `BSB001 × BSB003` | Bisoba (`0.0`) | `1.0d sib` | 100,768 (`18,673`) | 0.7476 (`0.7498`) | 31.71 (`18.55`) | 20/20 | 1 | 2,048.0 (`0.0`) | `KZ_C03`; `date_gap = 41 yr` (`evidence.jsonl` recorded) |
| `AKB001 × NUR002` | Akbeit-1 × Nurken-2 (`34.6`) | `1.0d` | 405,812 (`79,211`) | 0.8059 (`0.8025`) | 29.71 (`23.62`) | 20/20 | 1 | 2,010.5 (`1,093.5`) | `KZ_C01`; `Y = R-YP1548`; `panel.jsonl` link |
| `DA13 × MJ-51` | Taldy-2 (`0.0`) | `1.0d F-S` | 47,635 (`9,834`) | 0.7510 (`0.7222`) | 25.97 (`16.00`) | 20/20 | 0 | 871.0 (`0.0`) | `KZ_C05`; `MJ-51` duplicates `TAL003` (`evidence.jsonl` recorded) |
| `KZL001 × KZL003` | Kyzyl (`0.0`) | `1.0d` | 45,833 (`8,351`) | 0.7720 (`0.7414`) | 23.44 (`13.66`) | 20/20 | 0 | 300.5 (`0.0`) | `KZ_C08`; sparse window `both_alleles = 0` (`evidence.jsonl` recorded) |
| `AKB001 × KSH003` | Akbeit-1 × Karashoky-1 (`37.3`) | `2.0d` | 422,661 (`82,271`) | 0.8529 (`0.8480`) | 22.59 (`18.37`) | 20/20 | 1 | 1,564.5 (`1,192.5`) | `KZ_C01`; `Y = R-YP1548`; `panel.jsonl` link |
| `AKB001 × KSH001` | Akbeit-1 × Karashoky-1 (`37.3`) | `2.0d` | 488,446 (`96,404`) | 0.8802 (`0.8741`) | 18.60 (`15.81`) | 20/20 | 1 | 1,243.5 (`941.0`) | `KZ_C01`; `panel.jsonl` link |
| `CSP003 × CSP004` | Kaspan-6 (`0.0`) | `2.5d` | 195,751 (`36,387`) | 0.9107 (`0.9058`) | 12.68 (`9.01`) | 20/20 | 1 | 1,014.0 (`0.0`) | `KZ_C04`; `panel.jsonl` link |
| `BRE005 × BRE009` | Berel (`0.0`) | `2.5d` | 476,821 (`93,628`) | 0.9351 (`0.9250`) | 10.07 (`9.34`) | 20/20 | 1 | 667.5 (`445.0`) | `KZ_C02`; `panel.jsonl` link |
| `BRE003 × BRE009` | Berel (`0.0`) | `2.5d` | 437,639 (`85,451`) | 0.9370 (`0.9357`) | 9.70 (`7.84`) | 20/20 | 1 | 613.0 (`240.0`) | `KZ_C02`; `mt = B5b2a*`; `panel.jsonl` link |
| `KSH003 × NUR002` | Karashoky-1 × Nurken-2 (`2.7`) | `2.5d` | 346,048 (`66,476`) | 0.9367 (`0.9272`) | 9.56 (`8.32`) | 20/20 | 1 | 545.5 (`218.5`) | `KZ_C01`; `Y = R-YP1548`; `panel.jsonl` link |
| **`KBU002 × KBU003`** | **Kaynbulak-2 (`0.0`)** | **`-`** | **22,814 (`4,132`)** | **0.8846 (`0.8609`)** | **9.28 (`5.28`)** | **NA** | **NA** | **0.0 (`0.0`)** | **`KZ_C07`; `mt = I4a`; genome-level only (`22.8k` overlap)** |
| `KSH001 × NUR002` | Karashoky-1 × Nurken-2 (`2.7`) | `2.5d` | 392,571 (`76,439`) | 0.9499 (`0.9450`) | 7.65 (`6.53`) | 20/20 | 1 | 410.0 (`111.5`) | `KZ_C01`; `panel.jsonl` link |
| **`BSB002 × MJ-56`** | **Bisoba × Perevolochan-2 (`160.5`)** | **`-`** | **60,771 (`11,370`)** | **0.8646 (`0.8452`)** | **14.93 (`9.27`)** | **20/20** | **1** | **637.5 (`0.0`)** | **`external` fit (`focal × ref`); `mt = U5b2c`; 84.3 cM 4-way** |

---

## 3. Scoped Distant-Kinship Review & Ancestry-Matched Audits

Two focal pairs met the pre-registered scoped nomination rules (`outputs/distant_leads.tsv`): local pair `SGZ001 × SGZ002` (`Segizsay`) and open-triangle third edge `BRE003 × BRE005` (`Berel`, `ratio = 0.9979`, `z = 0.33`, `common_4way = 0.0 cM`, `gk_all_llr = 1.63`, consistent with unrelated parents/branches meeting at `BRE009`). Combined with `BSB002 × MJ-56` and `KBU002 × KBU003`, all three unrecorded Kazakhstan leads were evaluated under `regional_outside` (`n = 63`) and `nearest_ancestry_30` (`n = 30`) in [`../outputs/targeted_audits.tsv`](../outputs/targeted_audits.tsv):

| Pair | 22-chr ID (`min–max`) | 4-way cM (`segs`) | `genome_tv` (reg → near30) | `4way_tv` (near30) | `gk` best (`LLR all / TV`, near30) | LOCO (near30) | Classification |
|---|---:|---:|---:|---:|---|---:|---|
| `BSB002 × MJ-56` | 0.694–1.098 | 84.3 (`2`) | 0.876 → 0.902 | 0.418 (`5/6` both) | `onlyAB_2` (`165.3 / 53.3`) | 22 / 22 | Cross-border (`160.5 km`) `focal × ref` lead |
| `SGZ001 × SGZ002` | 0.853–0.995 | 90.3 (`4`) | 0.994 → 1.037 | 0.701 (`5/6` both) | `onlyAB_4` (`68.0 / 25.2`) | 22 / 22 | Distant-kinship lead (`Segizsay`, 4 chromosomes) |
| `KBU002 × KBU003` | 0.781–1.125 | 0.0 (`0`) | 0.831 → 0.889 | NA | `onlyAB_2` (`47.4 / 12.1`) | 22 / 22 | Low-overlap genome-level lead (`Kaynbulak-2`) |

Note on literature status: *BSB002*, *MJ-56*, *SGZ001*, and *SGZ002* appear in published Sarmatian ancient-DNA datasets (*Järve et al. 2019*; *Gnecchi-Ruscone et al. 2021*) and later trans-steppe Sarmatian IBD discussions; none of the three pairs above carries a `Family relations` entry in `AADR v66.p1`, and `SGZ001 × SGZ002` is currently unlinked inside `genetic-networks/current`.

---

## 4. Unordered 152-History Trios & Panel Export

`Genetic Kinship 0.2.1` (`fit_unordered_trio`, `outputs/trios.tsv` and `outputs/trio_centres.tsv`) was run across all three connected `>= 3`-person clusters:

- **`KZ_C02` (`{BRE003, BRE005, BRE009}`, `Berel`):** uniquely pins **`BRE009`** (`F`, `mt = B5b2a2`) as the central hub (`BRE009:branches_3_3`, next centre loses `116.46` all / `66.45` TV; gain over best single-pair history `+122.26` all / `+73.95` TV), matching the unrelated third edge `BRE003 × BRE005` (`ratio = 0.9979`) and shared maternal lineage `B5b2a*` between `BRE003` and `BRE009`.
- **`KZ_C01` (`{AKB001, KSH001, KSH003, NUR002}`, `Akbeit-1` × `Karashoky-1` × `Nurken-2`, `34.6–37.3 km`, shared `Y = R-YP1548`):** both sub-trios crossing all three sites (`{AKB001, KSH001, NUR002}` and `{AKB001, KSH003, NUR002}`) uniquely pin **`AKB001`** (`Akbeit-1`, `826–547 calBCE`) as the central hub (`AKB001:branches_2_2`, next centre loses `137.0–194.8` all / `78.8–92.5` TV; gain `+383.3` to `+437.2` all). On `{AKB001, KSH001, KSH003}`, `siblings` takes the top rank because the 152-history library does not include an explicit "full-siblings + shared 2nd-degree uncle/grandfather" template, highlighting template coverage limits when full siblings appear alongside an avuncular/grandparental relative.
- **`KZ_C05` (`{DA13, MJ-51, TAL003}`, `Taldy-2`):** peaks at `DA13:parent_siblings` (`1349.89` all / `890.57` TV) because `fit_unordered_trio` contains no duplicate-individual state, reinforcing why the 22-autosome identity hold (`MJ-51 × TAL003`) takes precedence over trio modeling.

Standalone registry artifacts: [`outputs/panel.jsonl`](outputs/panel.jsonl) (`86` people, `11` measured links passing all quality gates, digest `c13f6f0248cf6462767be582a1c6b982374b7f9e434c664ef6928e90b7bbb715`; the three profiles shared with `jewish.jsonl`—`SBL001.AG`, `SGZ001.AG`, `SGZ002.AG`—carry `review: "mt_unknown"` matching AADR missing mtDNA contamination CIs) and [`outputs/evidence.jsonl`](outputs/evidence.jsonl) (`86` birth records, `15` arm records including `evidence = "hold"` for `MJ-51.SG × TAL003.AG` and `recorded` for `BSB001 × BSB003`, `DA13 × MJ-51`, and `KZL001 × KZL003`).

---

## 5. Comparison Against the 1,000-Person 7-Panel Collection

Three focal burials (`SBL001.AG`, `SGZ001.AG`, `SGZ002.AG`) already appear in `genetic-networks/current` (`jewish.jsonl` Sarmatian comparators). Excluding self-matches, comparing all `86` focal burials against the `1,000`-person 7-panel collection (`dcf30796a3b723b9e0aa716a14a69ad2887b56ec6455d699bf11bcc13b4b2a11`, [`outputs/lineage_matches.tsv`](outputs/lineage_matches.tsv)) returned `976` matches with `min_birth_gap <= 180 yr` (`99` exact: `27` Y-DNA, `72` mtDNA). Notable exact contemporaneous Y-DNA connections across regions include:

- **`Y = N-Y147969` (`gap = 0 yr`):** `DA220` (`Turgen-2`, Semirechye, Kazakhstan) matches both `C1650.AG.SG` (`xinjiang`, Junmachanyilian, Yili Valley) and `I10944.AG` (`jewish` comparator, Battle of Himera, Sicily, `480 BCE`).
- **`Y = R-YP1548` (`gap = 0 yr`):** `KZ_C01` (`AKB001`, `NUR002`, `KSH003`), `DA13` (`Taldy-2`), `ESZ001` (`Eleke-Sazy-2`), `BKT001`, and `DA15` all match `C4255.AG.SG` (`xinjiang`, Eminhuojierte, northern Xinjiang).
- **`Y = Q-Y125584` (`gap = 0 yr`):** `WAR001` (`Kurgan "37-warriors"`) matches `SHD001.AG` (`jewish` comparator, Shadrinsk, Kurgan Oblast).
