# Study 65 — Stage-3 Raw-BAM Diploid Validation of the Seima-Turbino (`Rostovka ↔ Tatarka-Hill`) and Kotias Klde (`KK1 × NEO281`) Leads (`65_seima_turbino_kotias_klde_stage3`)

## 1. Scientific Questions & Pre-Registered Hypotheses

Study 64 Wave 5 (`64_global_coverage_expansion/10_unified_deep_sweep`) left two prime high-value kinship leads withheld as arm-only `lead` records pending raw-BAM diploid validation:

### Lead 1 — Seima-Turbino `1,210.5 km` Cross-Site Lead (`Rostovka ↔ Tatarka-Hill`, *Zeng et al. Nature 2025*, `PRJEB86428`)
- **Focal individuals (`5`):**
  - `I11048.AG.TW` (`I32545`, `ERR14766873`): Rostovka grave 5, Omsk Oblast (`M`, `2021–1884 calBCE`, `Y = N-CTS1223 [N1a1a1a1a2~]`, `mt = G2a1`, `1,096,801/1,101,111` SNPs in `I11048.TW`).
  - Tatarka-Hill family (`Bolshoye Ozero`, Krasnoyarsk Krai, `1,210.5 km` east): `I20305.AG` (burial 3, `M`, `2288–2058 calBCE`, `Y = N-CTS6967`, `mt = C4b1`), `I20549.AG` (burial 55, `F`, `2454–2201 calBCE`, `mt = Z1a1a`), `I10998.AG` (burial 26, `F`, `2021–1884 calBCE`, `mt = ..`), and `I20547.AG` (burial 27A, `F`, `2134–1936 calBCE`, `mt = D4e4`).
- **Matched negative controls (`4`, all from `PRJEB86428`):**
  - Three closest non-Tatarka `Yakutia_LNBA` / East Siberian genomes to `I11048` in the `13,706`-genome cohort: `I23448.AG` (*Ogonyok*, Sakha Belkachi, `M`, `651,633` SNPs, `#5` closest), `I20528.AG` (*Chuiya*, Sakha BA, `F`, `372,920` SNPs, `#6` closest), and `I20309.AG` (*Sosnoviy Mys-2*, Irkutsk Glazkovo, `M`, `811,847` SNPs, `#8` closest).
  - One same-site Rostovka control with non-`Yakutia_LNBA` ancestry: `I11049.AG.TW` (`I33398`, `ERR14766879`, grave 7, `M`, `Y = R-M417`, `mt = R1a1a`).
- **Pre-registered question & on-disk motivation:** On-disk `hapROH` shows elevated small-deme ROH across all five focal individuals (`149.5–223.0 cM >= 4 cM`), including an overlapping ROH at `chr3:87.5–96.6 cM` (`9.2 cM`) in `I11048` and `chr3:87.9–95.2 cM` (`7.3 cM`) in `I20549` where `I11048 × I20549` drops to `p0_tv = 0.0102` (`4/391`), while `I11048 × I20305` (no `chr3` ROH) extends across `chr3:80–100 cM` (`r = 0.622` at `80–90 cM`, `r = 0.389` at `90–95 cM`). Stage-3 diploid validation tests whether `I11048` shares **genuine recent cross-site kinship IBD (`>= 12–20 cM` extending outside ROH, elevated above `Yakutia_LNBA` controls)** with the Tatarka-Hill pedigree, or only **small-deme `Yakutia_LNBA` background IBD (`4–10 cM`) amplified by overlapping `chr3` ROH**. Secondary goals: resolve the internal diploid Tatarka-Hill pedigree (`I20549–I20305–I10998–I20547`), recover `I10998`'s missing mtDNA via `HaploGrep 3`, and compare male `chrX`/`chrY` (`I11048` vs. `I20305`).

### Lead 2 — Kotias Klde Mesolithic CHG (`KK1.SG` × `NEO281.SG`, `~9,678 BP`, Georgia; `PRJEB11364` + `PRJEB64656`)
- **Focal individuals (`2`):**
  - `KK1.SG` (*Jones et al. Nat Commun 2015*, `ERR1138701`, `12.2×` WGS, `M`, `7940–7599 calBCE`, `Y = J2a1 [J-Y12379]`, `mt = H13c`).
  - `NEO281.SG` (*Allentoft et al. Nature 2024*, `ERR12119457`, `4.06×` WGS, `M`, `7939–7601 calBCE` [own `UBA-40023: 8735±44 BP`], `Y = J2b [J-Z533*]`, `mt = H13c`).
- **Matched Georgian UP/CHG controls (`2`):**
  - `SATP.SG` (*Satsurblia* Late UP, `PRJEB11364`, `ERR1138702`, `1.22×` WGS, `M`, `11461–11225 calBCE`, `Y = J1`, `mt = K3`).
  - `NEO283.SG` (*Kotias Klde* UP, same cave, `PRJEB64656`, `ERR12053471`, `0.88×` WGS, `F`, `24059–23311 calBCE`, `mt = U4'9`).
- **Pre-registered question & on-disk motivation:** `KK1.SG` and `NEO281.SG` are distinct individuals (`J2a1` vs. `J2b`) buried in the same cave at the same horizon carrying rare `mt = H13c`. On-disk diagnostics showed that Wave 5's `165 cM` (`chr4`) and `92 cM` (`chr18`) pseudo-haploid tracts were over-extended by non-CHG peer-baseline mismatch (`KN/S_tv = 0.893` across `chr4`), while five localized `10–23 cM` intervals (`chr4:48–60`, `chr7:180–190`, `chr11:30–40`, `chr12:96–119`, `chr18:70–90`) dip to `KN/S_tv = 0.568–0.775` against a high-ROH CHG background (`KK1`: `62.2 cM`, `NEO281`: `114.8 cM`, `SATP`: `133.0 cM`, `NEO283`: `91.7 cM`). Because both focal genomes are multi-x WGS (`12.2×` and `4.06×`), Stage 3 applies **imputation-free direct diploid genotyping (`KING-robust`, `DP >= 4/6/8` & `GQ >= 20/30` all-SNP + TV `IBS0`, raw-read diploid `GL`-Cotterman uHMM, direct diploid ROH, hemizygous male–male `chrX`, `chrY` divergence, and base-by-base `MT H13c` sequence comparison)** alongside `GLIMPSE2_phase_avx512` + `ancIBD` + `ancIBD_chrX` calibrated against `SATP` and `NEO283`.

---

## 2. Pre-Registered Target Roster (Verified AWS S3 `SRA Normalized` MD5s)

| Lead | Sample ID | Canonical Genetic ID | Role | Sex | ENA Study | Run Accession | AWS S3 `SRA Norm` MB | Expected `AADR` SNPs |
|---|---|---|---|:---:|---|---|---:|---:|
| Lead 1 | `I32545` | `I11048.AG.TW` | Focal Rostovka grave 5 (`I11048.TW`) | M | `PRJEB86428` | `ERR14766873` | `218.8` | `1,096,801` |
| Lead 1 | `I20305` | `I20305.AG` | Focal Tatarka burial 3 | M | `PRJEB86428` | `ERR14766842` | `167.1` | `695,613` |
| Lead 1 | `I20549` | `I20549.AG` | Focal Tatarka burial 55 | F | `PRJEB86428` | `ERR14766851` | `306.2` | `861,677` |
| Lead 1 | `I10998` | `I10998.AG` | Focal Tatarka burial 26 | F | `PRJEB86428` | `ERR14936915` | `311.0` | `718,679` |
| Lead 1 | `I20547` | `I20547.AG` | Focal Tatarka burial 27A | F | `PRJEB86428` | `ERR14766850` | `76.1` | `228,823` |
| Lead 1 | `I23448` | `I23448.AG` | Control Sakha Belkachi (`#5` closest) | M | `PRJEB86428` | `ERR14766869` | `314.3` | `651,633` |
| Lead 1 | `I20309` | `I20309.AG` | Control Irkutsk Glazkovo (`#8` closest) | M | `PRJEB86428` | `ERR14766844` | `230.2` | `811,847` |
| Lead 1 | `I20528` | `I20528.AG` | Control Sakha BA (`#6` closest) | F | `PRJEB86428` | `ERR14766848` | `79.4` | `372,920` |
| Lead 1 | `I33398` | `I11049.AG.TW` | Control Rostovka grave 7 (`I11049.TW`) | M | `PRJEB86428` | `ERR14766879` | `108.1` | `500,830` |
| Lead 2 | `KK1` | `KK1.SG` | Focal Kotias Klde Mesolithic (`12.2×` WGS) | M | `PRJEB11364` | `ERR1138701` | `19,159.2` | `1,149,077` |
| Lead 2 | `NEO281` | `NEO281.SG` | Focal Kotias Klde Mesolithic (`4.06×` WGS) | M | `PRJEB64656` | `ERR12119457` | `2,458.6` | `1,111,547` |
| Lead 2 | `SATP` | `SATP.SG` | Control Satsurblia Late UP (`1.22×` WGS) | M | `PRJEB11364` | `ERR1138702` | `1,798.6` | `809,757` |
| Lead 2 | `NEO283` | `NEO283.SG` | Control Kotias Klde UP (`0.88×` WGS) | F | `PRJEB64656` | `ERR12053471` | `613.2` | `622,371` |

---

## 3. Pre-Registered Quality Gates & Promotion Criteria

1. **Identity & provenance gate (fail-closed):** Every genome must pass MD5 verification on download, GRCh37 `chr1` length `249,250,621`, and `>= 99.0%` (`>= 98.0%` for `ds.minus`) raw-BAM transversion concordance against its canonical `AADR v66.p1` genotype (`I32545` vs. `I11048.AG.TW`; `I33398` vs. `I11049.AG.TW`), plus `>= 99.0%` `GP >= 0.99` AADR TV concordance.
2. **Imputation floor:** `chr3_GP99 >= 0.70` and `aut_GP99 >= 0.65` for `ancIBD` promotion; any lower-coverage genome (e.g., `I20547`, `229k` SNPs) is flagged if below floor and audited via raw-BAM / unphased checks.
3. **Diploid kinship promotion vs. small-deme background resolution:**
   - **Lead 1 (`I11048` × Tatarka-Hill):** Promote a cross-site `grch37_1240k_std` `role: evidence` link ONLY if at least one `I11048 × Tatarka-Hill` pair yields density-filtered (`>= 220 SNPs/cM`) `ancIBD` `sum >= 12 cM >= 20 cM` (or `>= 1` tract `>= 16 cM` with `>= 12 cM` non-ROH span), **exceeds all `26` matched negative-control pairs** on `sum >= 12 cM` and `max_cm`, AND shows clean `GP >= 0.99` `IBS0` (`< 0.5%`) plus imputation-free raw-BAM `R_tv` and `>= 2×` `IBS0` depression inside vs. outside the tract. Otherwise, record the resolution cleanly as small-deme `Yakutia_LNBA` background sharing (`4–12 cM` / overlapping ROH) without forcing a network link.
   - **Lead 2 (`KK1` × `NEO281`):** Because `1000G` lacks `9,700 BP` CHG haplotypes, **imputation-free direct diploid genotyping** is co-primary with `ancIBD`: promote a `grch37_1240k_std` `role: evidence` link ONLY if `KK1 × NEO281` demonstrates genuine `>= 12 cM` diploid IBD tracts (`ancIBD >= 220 SNPs/cM` corroborated by near-zero direct diploid `GQ >= 20` TV `IBS0` and raw-read `GL`-Cotterman support, exceeding `SATP`/`NEO283` controls and `>= 30 cM` sum `>= 12 cM` or `>= 1` tract `>= 16 cM` OR clear hemizygous `chrX` IBD `>= 12 cM`). If direct diploid `IBS0 > 0` across candidate intervals and only `4–10 cM` small-deme CHG tracts appear, resolve cleanly as small-deme Mesolithic CHG endogamy without forcing a link.
4. **Repository hygiene:** All local/remote reference paths are supplied strictly via CLI flags; zero private paths or personal genomes appear in any committed file.
