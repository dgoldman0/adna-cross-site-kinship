# Hetian / Khotan Antiquity, Xinjiang (`28_silk_road/hetian/`)

**At Hetian (Luopu County, `200–400 CE`, *Kumar et al. 2022, Science*, `doi:10.1126/science.abk1534`), the documented first-degree control `C390.AG × C402.AG` triggers genome-wide across both reference fits (`z = 12.18 / z_tv = 5.00`, `onlyAB_1`), while unannotated `C388.AG × C392.AG` displays a consistent distant (~fourth-degree) kinship signal across `pedigree_model`, `genetic_kinship.fit_trio` (transversions `LLR = +25.6` to `+36.7`), per-chromosome transversion both-allele checks, and empirical background ranking (`0/26` Hetian exceedance; `2/276` Xinjiang exceedance), while remaining below the automatic `z >= 4.43` / `ratio <= 0.95` adaptive pair threshold.**

[People](outputs/people.tsv) · [Excluded](outputs/excluded.tsv) · [Recorded controls](outputs/relationships.tsv) · [Identity check](outputs/identity.tsv) · [Main pairs](outputs/main_pairs.tsv) · [Central Asia pairs](outputs/central_asia_pairs.tsv) · [Pedigree measures](outputs/pedigree_measures.tsv) · [Pedigree models](outputs/pedigree_models.tsv) · [Background comparison](outputs/background_comparison.tsv) · [Chromosome audit](outputs/chrom_audit.tsv) · [Trios](outputs/trios.tsv)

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

Because a fourth-degree relationship (`r = 0.0625`, theoretical mismatch ratio `~0.969`) naturally sits above the `ratio <= 0.95` adaptive pair cutoff, we evaluated `C388 × C392` across four complementary modules:

1. **Single-allele IBD intervals & 31-model simulation (`pedigree_model.py`, [`outputs/pedigree_measures.tsv`](outputs/pedigree_measures.tsv), [`outputs/pedigree_models.tsv`](outputs/pedigree_models.tsv)):**
   - On all `0.02 cM`-thinned markers (`51,936` sites, `cost = 10`), `pedigree_model` calls **two long segments totaling `154.0 cM`**: **`chr5:3.5–90.5 cM`** (`87.0 cM`, `1,292` thinned markers) and **`chr8:51.0–118.0 cM`** (`67.0 cM`, `1,097` thinned markers).
   - Against 31 diploid Mendelian gene-dropping models (`8,192` replicates/model, all transmission checks within `6 SE`), the highest-ranked models are **`direct_4` (`p = 0.0909`)**, **`half_4` (`p = 0.0831`)**, and **`direct_5` (`p = 0.0815`)**.
   - **Transversion penalty caveat:** At `cost = 10` on transversions alone (`21,291` thinned sites), no segment crossed `10` LLR units (`14.5 cM` on `chr5:7.0–21.5 cM` at `cost = 6`; `158.0 cM` across 8 segments `>= 12 cM` at `cost = 4`).
2. **Per-chromosome transversion & both-allele audit ([`outputs/chrom_audit.tsv`](outputs/chrom_audit.tsv)):** Because both `C388.AG` (`damage = 0.183`) and `C392.AG` (`damage = 0.106`) are untreated single-stranded (`ss.minus`) libraries, checking transversions and both alleles directly is essential. Six chromosomes show positive both-allele excess on **both all markers and transversions**:
   - `chr5` (`3.5–90.5 cM`): `ALL maxLLR = +47.40` (`d00 = +114.6, d11 = +162.2`); **`TV maxLLR = +22.72`** (`d00 = +28.2, d11 = +48.5`).
   - `chr8` (`48.0–119.0 cM`): `ALL maxLLR = +25.31` (`d00 = +116.6, d11 = +122.1`); **`TV maxLLR = +12.84`** (`d00 = +16.0, d11 = +39.0`).
   - `chr14` (`46.5–63.5 cM`): `ALL maxLLR = +4.88` (`+57.0 / +40.9`); **`TV maxLLR = +13.33`** (`+17.9 / +14.2`).
   - `chr17` (`83.5–117.0 cM`): `ALL maxLLR = +11.30` (`+50.5 / +48.6`); **`TV maxLLR = +6.57`** (`+4.6 / +9.9`).
   - `chr4` (`62.5–92.5 cM`): `ALL maxLLR = +10.84` (`+4.8 / +48.7`); **`TV maxLLR = +8.67`** (`+4.2 / +10.7`).
   - `chr18` (`88.0–119.0 cM`): `ALL maxLLR = +11.18` (`+18.1 / +39.4`); **`TV maxLLR = +6.04`** (`+2.5 / +11.1`).
3. **Joint three-person pedigree check (`genetic_kinship.fit_trio`, [`outputs/trios.tsv`](outputs/trios.tsv)):**
   - Across all 6 third burials at Hetian (`C387, C389, C390, C393, C401, C402`), **`onlyAB_4` (fourth-degree kinship between `C388` and `C392`)** is consistently favored over `unrelated` on **both** independently spaced `0.05 cM` maps: `LLR = +20.96` to `+37.71` on all markers and **`LLR = +25.61` to `+36.72`** on transversions-before-spacing.
   - No third burial improves the joint likelihood by `>= 2.0` on either marker map (`max connected − onlyAB_4 = +1.34`).
   - *(On the control `C390 × C402`, `fit_trio` consistently recovers **`onlyAB_1`** across all 6 trios [`LLR = +14.8–109.0` all / `+19.8–32.3` TV], with no third burial passing `+2.0` on both marker sets.)*
4. **Empirical Hetian & Xinjiang background rank ([`outputs/background_comparison.tsv`](outputs/background_comparison.tsv)):**
   - Against all `26` other non-control Hetian pairs: **`0 of 26`** reached `C388 × C392`'s `all_c10 = 154.0 cM` (next highest Hetian pair: `C388 × C390` at `33.0 cM`) or `tv_c4 = 158.0 cM` (next highest: `27.5 cM`).
   - Against `276` Xinjiang reference pairs: only **`2 of 276`** exceeded `C388 × C392`, and both are apparent unannotated close-relative pairs in `KumarFuScience2022` (`C4132 × C4127`: `1,587.5 cM` all / `1,305.0 cM` TV at `cost = 6`; `C830 × C833`: `711.0 cM` all / `534.5 cM` TV at `cost = 6`).

## Caveats & status

Updated AADR annotation tables place both `C388.AG` (`R-Z2124`) and `C392.AG` (`R-Z93`) on the `R1a-Z93` paternal branch (`AADR v66.p1` lists broad `CT`; mtDNA differs: `M3` vs. `J1b1a1`), consistent with a paternal-side ~fourth-degree connection within Luopu County (`223–375 calCE`). However, because (a) `C388 × C392` did not reach the automatic `z >= 4.43` / `ratio <= 0.95` adaptive pair trigger, (b) both libraries are `ss.minus` with lower `tv_c6` (`14.5 cM`) than `all_c10` (`154.0 cM`), and (c) `C392.AG` carries `~10 cM` of background ROH in AADR metadata, we classify `C388 × C392` as an **unannotated ~fourth-degree candidate** rather than exporting an automatic `panel.jsonl` link. Resolving the exact tract boundaries and excluding subtle population-substructure inflation would require diploid read/imputation checks on the original alignments.

## Registry lineage comparison (`genetic-networks/current`)

Against the 837-person `genetic-networks/current` release ([`outputs/lineage_matches.tsv`](outputs/lineage_matches.tsv)), `531` compatible lineage pairs occurred (`189` within `180` years; `7` exact within `180` years: `C389` `U5b1b`, `C393` `T1a1`, and `C401` `U4a2` matching Late Antique / Early Medieval European and Avar comparators inside the `jewish` study panel; zero medieval Jewish burials matched).
