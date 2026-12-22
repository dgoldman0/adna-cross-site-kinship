# Hetian / Khotan Antiquity, Xinjiang (`28_silk_road/hetian/`)

**At Hetian (Luopu County, `200–400 CE`, *Kumar et al. 2022, Science*, `doi:10.1126/science.abk1534`), the documented first-degree control `C390.AG × C402.AG` triggers genome-wide across both reference fits (`z = 12.18 / z_tv = 5.00`, `onlyAB_1`), while unannotated `C388.AG × C392.AG` shows a consistent multi-chromosome ~fourth-degree kinship signal that persists across ancestry-matched Xinjiang peers (`xinjiang_matched40`), 22 of 22 LOCO chromosome omissions (all markers and transversions), six-class `ss.minus` substitution checks, and un-gated forward/reverse Stage-2 pHMM scans (`~90 cM` on chromosome 5 plus chromosomes 8 and 14), while remaining below the automatic `z >= 4.43` / `ratio <= 0.95` adaptive pair cutoff.**

[People](outputs/people.tsv) · [Excluded](outputs/excluded.tsv) · [Recorded controls](outputs/relationships.tsv) · [Identity check](outputs/identity.tsv) · [Main pairs](outputs/main_pairs.tsv) · [Central Asia pairs](outputs/central_asia_pairs.tsv) · [Pedigree measures](outputs/pedigree_measures.tsv) · [Pedigree models](outputs/pedigree_models.tsv) · [Background comparison](outputs/background_comparison.tsv) · [Chromosome audit](outputs/chrom_audit.tsv) · [Trios](outputs/trios.tsv) · [Hetian ancestry profile](outputs/followup_hetian_ancestry.tsv) · [Reference sensitivity](outputs/followup_ref_sensitivity.tsv) · [LOCO jackknife](outputs/followup_loco.tsv) · [Substitution audit](outputs/followup_substitutions.tsv) · [Un-gated pHMM tracts](outputs/followup_ungated_phmm.tsv)

The [extended comparison](../../03_adaptive_kinship/followup/README.md#how-well-can-we-resolve-the-degree) included fifth- and sixth-degree models. C388 and C392 retained 90.75 centimorgans on chromosome 5 across both panels, both marker maps and both directions of marker selection. Fourth degree still led in the Hetian fit. In the wider Xinjiang fit fifth degree led by only 0.057 log-likelihood units on all markers. The exact degree remains open.

## Sample & identity audit

Eight distinct `PASS`/`MERGE_PASS` Hetian burials (`C387`, `C388`, `C389`, `C390`, `C392`, `C393`, `C401`, `C402`; `24,979–571,207` SNPs, `ss.minus` libraries) entered primary screening (`28` within-site pairs, including documented `1.0d` control `C390 × C402`). Three alternate/damage libraries of `C390` (`C390_alt1.AG`, `C390_alt2.AG` [`PROVISIONAL_CRITICAL`], and `C390_d.AG`) are documented in [`outputs/excluded.tsv`](outputs/excluded.tsv). All 28 Hetian pairs passed the 22-autosome identity audit (`0` identity holds; `C388 × C392` spans `0.864–1.056`, `C390 × C402` spans `0.522–0.884`).

Two independent reference panels were fitted:
- `main`: `95` non-Hetian `KumarFuScience2022` Xinjiang Iron Age & Historical genomes (`1 <= BP <= 2600`, same capture pipeline).
- `central_asia`: `123` ancient Kyrgyzstan & Kazakhstan genomes (`400 <= BP <= 2300`, containing `6` documented AADR reference controls alongside `C390 × C402`).

## Adaptive screen & positive controls

| Fit | Controls triggered / scored | Pair | Overlap (all / TV) | Ratio (all / TV) | `z` / `z_tv` | Rank by `z` | Disposition |
|---|---:|---|---:|---:|---:|---:|---|
| `main` (`xinjiang`) | **1 / 1** | `C390 × C402` (recorded `1.0d`) | `8,405 / 1,791` | `0.7631 / 0.7955` | `12.18 / 5.00` | 11 / 5,232 | `genome` (`trigger = 1`) |
| `main` (`xinjiang`) | — | **`C388 × C392`** (unannotated) | `177,161 / 35,577` | `0.9769 / 0.9745` | `3.20 / 2.36` | 25 / 5,232 | below (`z < 4.43`, `ratio > 0.95`) |
| `central_asia` | **6 / 7** (`BRE006×BRE007` `z=7.34`) | `C390 × C402` (recorded `1.0d`) | `8,818 / 1,812` | `0.7637 / 0.7951` | `12.14 / 5.02` | 9 / 8,511 | `genome` (`trigger = 1`) |
| `central_asia` | — | **`C388 × C392`** (unannotated) | `186,760 / 36,171` | `0.9795 / 0.9761` | `2.84 / 2.21` | 30 / 8,511 | below (`z < 4.43`, `ratio > 0.95`) |

In `central_asia`, all 6 triggered reference controls (`DA104×DA105`, `DA385×DA71`, `DA57×DA59`, `DA55×DA56`, `BRE003×BRE009`, `BRE005×BRE009`) also achieved reproducible 20-seed segments (`6/6`). For `C390 × C402`, only `1,791–1,812` shared transversions were available, so it triggered genome-wide without accumulating a 12 cM transversion-replicated stretch—consistent with Study 7's coverage floor. No Hetian × reference pair triggered in either fit (`0` cross-site triggers).

## Distant kinship evaluation of `C388.AG × C392.AG`

Because a fourth-degree relationship (`r = 0.0625`, theoretical mismatch ratio `~0.969`) naturally sits above the `ratio <= 0.95` adaptive pair cutoff, we evaluated `C388 × C392` across both primary and targeted follow-up tests:

1. **Single-allele IBD intervals & 31-model simulation (`pedigree_model.py`, [`outputs/pedigree_measures.tsv`](outputs/pedigree_measures.tsv), [`outputs/pedigree_models.tsv`](outputs/pedigree_models.tsv)):**
   - On all `0.02 cM`-thinned markers (`51,936` sites, `cost = 10`), `pedigree_model` calls **two long segments totaling `154.0 cM`**: **`chr5:3.5–90.5 cM`** (`87.0 cM`, `1,292` thinned markers) and **`chr8:51.0–118.0 cM`** (`67.0 cM`, `1,097` thinned markers).
   - Against 31 diploid Mendelian gene-dropping models (`8,192` replicates/model, all transmission checks within `6 SE`), the highest-ranked models are **`direct_4` (`p = 0.0909`)**, **`half_4` (`p = 0.0831`)**, and **`direct_5` (`p = 0.0815`)**.
   - **Transversion penalty caveat:** At `cost = 10` on transversions alone (`21,291` thinned sites), no segment crossed `10` LLR units (`14.5 cM` on `chr5:7.0–21.5 cM` at `cost = 6`; `158.0 cM` across 8 segments `>= 12 cM` at `cost = 4`).
2. **Per-chromosome transversion & both-allele audit ([`outputs/chrom_audit.tsv`](outputs/chrom_audit.tsv)):** Six chromosomes show positive both-allele excess on **both all markers and transversions**: `chr5` (`3.5–90.5 cM`, `ALL maxLLR = +47.40`, `TV maxLLR = +22.72`, `tv d00/d11 = +28.2 / +48.5`), `chr8` (`48.0–119.0 cM`, `ALL +25.31`, `TV +12.84`), `chr14` (`46.5–63.5 cM`, `ALL +4.88`, `TV +13.33`), `chr17` (`83.5–117.0 cM`, `ALL +11.30`, `TV +6.57`), `chr4` (`62.5–92.5 cM`, `ALL +10.84`, `TV +8.67`), and `chr18` (`88.0–119.0 cM`, `ALL +11.18`, `TV +6.04`).
3. **Joint three-person pedigree check (`genetic_kinship.fit_trio`, [`outputs/trios.tsv`](outputs/trios.tsv)):** Across all 6 third burials at Hetian (`C387, C389, C390, C393, C401, C402`), **`onlyAB_4`** is consistently favored over `unrelated` on both independently spaced `0.05 cM` maps (`LLR = +20.96` to `+37.71` all; **`+25.61` to `+36.72` TV**), with no third burial improving the joint likelihood by `>= 2.0`. On control `C390 × C402`, `fit_trio` recovers `onlyAB_1` across all 6 trios (`+14.8–109.0` all / `+19.8–32.3` TV).
4. **Empirical Hetian & Xinjiang background rank ([`outputs/background_comparison.tsv`](outputs/background_comparison.tsv)):** **`0 of 26`** other non-control Hetian pairs reached `all_c10 = 154.0 cM` (next highest: `C388 × C390` at `33.0 cM`) or `tv_c4 = 158.0 cM` (next highest: `27.5 cM`). Across `276` Xinjiang reference pairs, only **`2 of 276`** exceeded `C388 × C392`, both within-site close-relative pairs evaluated further in [Substudy 28C (`../xinjiang/`)](../xinjiang/README.md) (`C4127 × C4132` at Abusanteer and `C830 × C833` at Zhagunluke).

## Deep follow-up tests (`followup_*.tsv`)

Four targeted follow-up checks tested whether ancestry substructure, `ss.minus` deamination damage, or reference choice could account for `C388 × C392`:

1. **No within-Hetian ancestry-outlier confound ([`outputs/followup_hetian_ancestry.tsv`](outputs/followup_hetian_ancestry.tsv)):** Comparing all 8 Hetian burials' mean transversion mismatch against the `40` Xinjiang peers closest to `C388`/`C392` (`matched40`) versus the `40` most distant (`distant40`) places `C388` (`0.11705` vs. `0.12038`, diff `+0.00333`) and `C392` (`0.11750` vs. `0.12127`, diff `+0.00376`) squarely alongside the other high-coverage Hetian burials (`C387`: `0.11728 / 0.12148`, `C390`: `0.11665 / 0.11976`, `C389`: `0.11445 / 0.11714`).
2. **Four-reference & ancestry-matched sensitivity ([`outputs/followup_ref_sensitivity.tsv`](outputs/followup_ref_sensitivity.tsv)):**

| Reference panel (`ref_n`) | `all` sites | `all` best model (`LLR`) | `tv` sites | `tv` best model (`LLR`) | `pm all c10` total / longest (`cM`) | `pm tv c4` total (`cM`) |
|---|---:|---|---:|---|---:|---:|
| `xinjiang_all95` (`95`) | `33,322` | `onlyAB_4` (**+39.07**) | `17,047` | `onlyAB_4` (**+35.40**) | `154.0 / 87.0` | `158.0` |
| **`xinjiang_matched40`** (`40`) | `30,955` | `onlyAB_4` (**+39.33**) | `14,402` | `onlyAB_4` (**+24.22**) | `201.0 / 87.5` | `58.5` |
| `central_asia100` (`100`) | `33,382` | `onlyAB_4` (**+44.71**) | `17,235` | `onlyAB_3` / `onlyAB_4` (**+36.30 / +36.08**) | `248.0 / 87.0` | `137.0` |
| `xinjiang_distant40` (`40`) | `31,764` | `onlyAB_4` (**+46.00**) | `15,380` | `onlyAB_4` (**+36.05**) | `198.0 / 87.0` | `39.5` |

   Even against the `40` most ancestry-matched Xinjiang peers (`xinjiang_matched40`), `onlyAB_4` retains `LLR = +39.33` (all) and **`+24.22` (TV)**, while `pedigree_model` increases to `201.0 cM` (longest `87.5 cM`).
3. **22-chromosome LOCO jackknife ([`outputs/followup_loco.tsv`](outputs/followup_loco.tsv)):** **`onlyAB_4` ranks first on 22 of 22 chromosome omissions on all four combinations**: `xinjiang_all95` all (`+15.79` to `+39.59`) and TV (`+16.83` to `+36.09`), and **`xinjiang_matched40`** all (`+16.14` to `+40.05`) and TV (**`+10.42` to `+24.88`**). Omitting chromosome 5 still leaves `LLR = +16.14` (all) and **`+10.42` (TV)** under `xinjiang_matched40`, supporting multi-chromosome IBD rather than a single-chromosome anomaly.
4. **Six-substitution-class `ss.minus` damage audit ([`outputs/followup_substitutions.tsv`](outputs/followup_substitutions.tsv), `matched40` allele frequencies):** On `chr5:3.5–90.5 cM`, **all six substitution classes show mismatch ratios `<= 0.78` with positive excess on both alleles (`both_alleles = 1`)**, and every transversion class shows a deeper deficit (**`A/C = 0.5784`**, **`C/G = 0.5844`**, **`G/T = 0.6532`**, **`A/T = 0.6783`**) than both transition classes (`C/T = 0.7597`, `A/G = 0.7797`). That pattern indicates `ss.minus` cytosine deamination on both strands added transition mismatch noise rather than fabricating a false tract. On `chr8:48–119 cM`, all four major classes drop below `0.80` with `both_alleles = 1` (`A/C = 0.7180`, `G/T = 0.7537`, `A/G = 0.7781`, `C/T = 0.7924`), whereas across the remaining 16 autosomes (`other_16_chrs`) all major classes sit flat at `1.04–1.06` (`C/T = 1.0576`, `A/G = 1.0591`, `A/C = 1.0461`, `A/T = 1.0429`, `G/T = 1.0508`).
5. **Un-gated Stage-2 two-state pHMM scan ([`outputs/followup_ungated_phmm.tsv`](outputs/followup_ungated_phmm.tsv)):** Running the Stage-2 two-state `0.75 e0` pHMM (`0.035 cM` thinning) directly with `03_adaptive_kinship`'s learned pair multipliers—bypassing only the `ratio <= 0.95` gate—recovers the same **`~90 cM` chromosome 5 tract in both forward and reverse order across both `main` and `central_asia` fits on both all markers and transversions**:
   - `main` (`xinjiang`): `chr5:0.00–91.35 cM` fwd all (`LLR = +28.19`, `mean_post1 = 0.963`) & **`chr5:0.03–90.90 cM` fwd TV (`LLR = +12.01`, `mean_post1 = 0.848`)**; `chr5:0.03–90.67 cM` rev all (`+21.73`) & **`chr5:0.32–90.36 cM` rev TV (`+14.78`, `mean_post1 = 0.898`)**.
   - `central_asia`: `chr5:0.00–90.90 cM` fwd all (`+26.93`) & **`chr5:2.48–89.91 cM` fwd TV (`+10.45`)**; `chr5:0.03–90.33 cM` rev all (`+20.34`) & **`chr5:0.03–89.91 cM` rev TV (`+14.16`)**.
   - Secondary tracts recur on **`chr8`** (`61.9–98.8 cM` fwd/rev all; `53.4–59.3 cM` rev TV, `LLR = +7.59–+7.70`) and **`chr14`** (`25.5–34.1 cM` fwd/rev TV on both fits, `LLR = +5.88–+9.38`).

## Caveats & status

Updated AADR annotation tables place both `C388.AG` (`R-Z2124`) and `C392.AG` (`R-Z93`) on the `R1a-Z93` paternal branch (`AADR v66.p1` lists broad `CT`; mtDNA differs: `M3` vs. `J1b1a1`), consistent with a paternal-side ~fourth-degree connection within Luopu County (`223–375 calCE`). These follow-up tests weigh against ancestry-panel mismatch, single-chromosome artifacts, and `ss.minus` deamination bias as explanations for the signal, and show that `C388 × C392` missed the automatic `03_adaptive_kinship` trigger primarily because a fourth-degree relative's expected mismatch ratio (`~0.969`) lies above the fixed `ratio <= 0.95` gate. Still, because (a) it remains outside the pre-registered automatic `z >= 4.43` / `ratio <= 0.95` panel-export criteria, (b) `C392.AG` carries `~10 cM` of background ROH in AADR metadata, and (c) raw alignments (`PRJCA005576`) are controlled access and unavailable for diploid imputation, we retain `C388 × C392` as a **well-supported ~fourth-degree candidate** without emitting an automatic `panel.jsonl` link.

## Registry lineage comparison (`genetic-networks/current`)

Against the 837-person `genetic-networks/current` release ([`outputs/lineage_matches.tsv`](outputs/lineage_matches.tsv)), `531` compatible lineage pairs occurred (`189` within `180` years; `7` exact within `180` years: `C389` `U5b1b`, `C393` `T1a1`, and `C401` `U4a2` matching Late Antique / Early Medieval European and Avar comparators inside the `jewish` study panel; zero medieval Jewish burials matched).
