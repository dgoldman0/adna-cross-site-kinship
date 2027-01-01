# Study 65 — Stage-3 Raw-BAM Diploid Validation of the Seima-Turbino (`Rostovka ↔ Tatarka-Hill`) and Kotias Klde (`KK1.SG × NEO281.SG`) Leads

## Summary

Raw-BAM diploid validation across `13` public ancient genomes—reusing burials previously studied for Seima-Turbino diversity ([Childebayeva et al., 2024](https://www.nature.com/articles/s42003-024-06343-x)) and wider northern Eurasian ancestry ([Zeng et al., 2025](https://www.nature.com/articles/s41586-025-09189-3))—keeps both withheld Study 64 Wave 5 leads outside the measured kinship graph under small-deme founder-bottleneck calibration, while rescuing one previously unlinked Tatarka-Hill pedigree edge and recovering a missing mitochondrial lineage.

- **Lead 1 (`Rostovka I11048.AG.TW` ↔ `Tatarka-Hill`, `1,210.5 km`, `PRJEB86428`, *Zeng et al. Nature 2025*):** `I32545` (`I11048.AG.TW`, Rostovka grave 5) shares `56.17–71.72 cM` of density-filtered diploid `ancIBD >= 12 cM` (`4–5` tracts, `max 16.1–21.0 cM`; [stage3_pair_summary.tsv](outputs/lead1/stage3_pair_summary.tsv)) with the three high-coverage Tatarka-Hill burials (`I20305`, `I20549`, `I10998`), yet shares **`85.95 cM >= 12 cM`** (`5` tracts, `max 22.06 cM` on `chr17`) with the **`3,280.4 km`** distant Sakha BA comparison `I20528` (*Chuiya*, whose `0.08×` coverage falls below the `chr3_GP99 >= 0.70` link floor while raw transversion reads support elevated similarity inside those tracts). Raw-BAM `hapROH` places the `Yakutia_LNBA` founder deme at `MLE Ne = 205–407`, under which unrelated contemporaneous pairs share `84–166 cM >= 12 cM`; accordingly, cross-site `Rostovka ↔ Tatarka-Hill` links remain withheld while noting that a single distant control cannot bound the full population maximum. Within Tatarka-Hill, all three high-coverage pairs (`aut_GP99 = 0.853–0.939`) rise `3.4–4.2×` above the Chuiya observation (`294.5–363.5 cM >= 12 cM`, `112.6–151.9 cM >= 20 cM`), promoting **`I10998.AG × I20305.AG`** (`316.86 cM >= 12 cM`, `16` tracts, `40/55,643` `GP99` OH, `chrX = 20.59 cM`) to measured diploid links alongside diploid refinements of `I20305.AG × I20549.AG` and `I10998.AG × I20549.AG`. BAM consensus calling also recovers `I10998.AG`'s missing mtDNA at `579.4×` depth as **`C4b1`** (`Q = 0.9649`), matching `I20305.AG` across all `16,252` comparable positions and sharing private mutation `16390A`.
- **Lead 2 (`Kotias Klde` Mesolithic CHG `KK1.SG × NEO281.SG`, `~9,678 BP`, `PRJEB11364` + `PRJEB64656`, *Jones et al. Nat Commun 2015* + *Allentoft et al. Nature 2024*):** Imputation-free symmetric-depth diploid WGS genotyping (`DP >= 6`, `122,256` sites) breaks apart Study 64 Wave 5's pseudo-haploid `chr4` (`165 cM`: `190/5,537 = 3.43%` `IBS0`) and `chr18` (`92 cM`: `98/2,938 = 3.34%` `IBS0`) tracts while corroborating `11` genuine `8.2–15.1 cM` diploid haplotypes (`3` tracts `>= 12 cM` totaling `39.38 cM`, `0.0 cM >= 16 cM`, pooled `DP >= 8` `>= 12 cM` `IBS0 = 0/269`, local `phi_KING = +0.257`). Genome-wide symmetric-DP `KING-robust` kinship sits near zero (`+0.0098` all-SNP, `-0.0188` transversions across `22,500` sites), `ancIBD_chrX >= 8 cM = 0.0 cM`, `chrY` splits cleanly (`J2a1` vs. `J2b`, `jaccard = 0.252`), and the `H13c` mitogenomes differ at `1` coding substitution (`10289:G->A` in `KK1`) plus `9420.1ACA` in `NEO281`. Raw-BAM `hapROH` yields a joint Kotias Klde Mesolithic `MLE Ne = 407` (`95% CI 280–612`), predicting `48–84 cM >= 12 cM` (`63.3 cM` at `100 yr` separation) for unrelated band members; `KK1.SG × NEO281.SG` therefore remains withheld as small-deme Mesolithic CHG endogamy.

---

## 1. Sequencing Provenance & Identity Gates

All `13` public ancient sequencing files (`9` `PRJEB86428` capture/Twist libraries; `4` `PRJEB11364`/`PRJEB64656` WGS archives) passed MD5 verification, GRCh37 `chr1` coordinate verification (`249,250,621 bp`), and canonical `AADR v66.p1` transversion concordance gates (`98.73–99.89%` raw-BAM TV concordance; `99.93–99.99%` `GP >= 0.99` TV concordance). Full provenance and SHA-256 checksums are recorded in [outputs/inputs.tsv](outputs/inputs.tsv), [outputs/lead1/stage3_provenance.tsv](outputs/lead1/stage3_provenance.tsv), and [outputs/lead2/stage3_provenance.tsv](outputs/lead2/stage3_provenance.tsv).

During Lead 1 ingestion, `8` of `9` `PRJEB86428` NCBI AWS `SRA Normalized` archives omitted primary contigs `1–22` (retaining only unplaced `GL000...` contigs); `run_stage3.py` detected the missing contigs automatically and fell back to MD5-verified ENA plain-HTTP BAMs (`ftp.sra.ebi.ac.uk`), while `ERR14766873` (`I32545`) and all `4` Lead 2 WGS `.sra` archives reconstructed all primary contigs directly from AWS S3.

| Lead | Sample ID | Canonical ID | Role | Sex | `cov22` | `trim_bp` | `aut_GP99` | `chr3_GP99` | Raw TV conc (`n`) | `GP99` TV conc (`n`) | `hapROH >=4` (`>=12`) | `HaploGrep 3` MT (`depth`) |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| Lead 1 | `I32545` | `I11048.AG.TW` | Focal Rostovka gr. 5 | M | `0.49×` | `2` | `0.9741` | `0.9771` | `99.53% (108,274)` | `99.97% (102,529)` | `144.1 (42.8)` cM | `G2a1` (`247.8×`) |
| Lead 1 | `I20305` | `I20305.AG` | Focal Tatarka b. 3 | M | `0.17×` | `2` | `0.8526` | `0.8554` | `99.85% (71,429)` | `99.99% (58,390)` | `165.2 (47.0)` cM | `C4b1` (`205.1×`) |
| Lead 1 | `I20549` | `I20549.AG` | Focal Tatarka b. 55 | F | `0.33×` | `2` | `0.9386` | `0.9354` | `99.86% (84,591)` | `99.97% (76,109)` | `213.2 (62.8)` cM | `Z1a1a` (`520.8×`) |
| Lead 1 | `I10998` | `I10998.AG` | Focal Tatarka b. 26 | F | `0.34×` | `2` | `0.9130` | `0.9059` | `99.79% (69,051)` | `99.98% (61,691)` | `201.1 (54.6)` cM | **`C4b1`** (`579.4×`) ★ |
| Lead 1 | `I20547` | `I20547.AG` | Focal Tatarka b. 27A | F | `0.04×` | `2` | `0.4566`† | `0.4615`† | `99.88% (23,546)` | `99.98% (13,306)` | `185.6 (61.2)` cM | `D4e4` (`270.9×`) |
| Lead 1 | `I23448` | `I23448.AG` | Control Ogonyok Belkachi | M | `0.41×` | `2` | `0.8810` | `0.8636` | `99.82% (59,440)` | `99.99% (53,202)` | `25.8 (0.0)` cM | `D3` (`270.5×`) |
| Lead 1 | `I20309` | `I20309.AG` | Control Sosnoviy Mys-2 | M | `0.28×` | `2` | `0.9065` | `0.9009` | `99.84% (79,873)` | `99.98% (68,934)` | `64.1 (15.1)` cM | `A12a` (`349.2×`) |
| Lead 1 | `I20528` | `I20528.AG` | Control Chuiya Sakha BA | F | `0.08×` | `2` | `0.6125`† | `0.5998`† | `99.89% (38,355)` | `99.98% (25,299)` | `76.5 (13.5)` cM | `A12a` (`108.4×`) |
| Lead 1 | `I33398` | `I11049.AG.TW` | Control Rostovka gr. 7 | M | `0.10×` | `2` | `0.8125` | `0.8272` | `99.37% (54,171)` | `99.98% (44,867)` | `66.3 (30.9)` cM | `R1a1a` (`68.6×`) |
| Lead 2 | `KK1` | `KK1.SG` | Focal Kotias Meso WGS | M | `12.37×` | `7` | `0.9931` | `0.9939` | `99.72% (109,743)` | `99.94% (108,707)` | `64.3 (0.0)` cM | `H13c` (`255.9×`) |
| Lead 2 | `NEO281` | `NEO281.SG` | Focal Kotias Meso WGS | M | `3.98×` | `7` | `0.9632` | `0.9659` | `98.73% (112,555)` | `99.95% (103,720)` | `108.4 (31.1)` cM | `H13c` (`291.3×`) |
| Lead 2 | `SATP` | `SATP.SG` | Control Satsurblia UP | M | `1.05×` | `7` | `0.9366` | `0.9444` | `98.85% (82,526)` | `99.98% (77,774)` | `135.9 (19.6)` cM | `K3` (`89.7×`) |
| Lead 2 | `NEO283` | `NEO283.SG` | Control Kotias UP | F | `0.73×` | `7` | `0.8334` | `0.8497` | `99.16% (63,934)` | `99.93% (56,811)` | `112.9 (43.6)` cM | `U4'9` (`35.2×`) |

†Below pre-registered `chr3_GP99 >= 0.70` imputation floor (`I20547` kept outside promoted links; `I20528`'s `>= 12 cM` tracts checked against the same raw BAMs in [outputs/lead1/stage3_negctrl_raw_verification.tsv](outputs/lead1/stage3_negctrl_raw_verification.tsv)). ★Previously blank (`..`) in AADR v66.p1; attached via [outputs/supplemental_lineages.tsv](outputs/supplemental_lineages.tsv). Full QC metrics: [outputs/lead1/stage3_bam_imputation_qc.tsv](outputs/lead1/stage3_bam_imputation_qc.tsv), [outputs/lead2/stage3_bam_imputation_qc.tsv](outputs/lead2/stage3_bam_imputation_qc.tsv).

---

## 2. Lead 1 — Seima-Turbino (`Rostovka ↔ Tatarka-Hill`, `1,210.5 km`)

![Lead 1 Seima-Turbino diploid validation](figures/study65_lead1_seima_turbino_diploid.png)

### Cross-Site Resolution (`I32545 × Tatarka-Hill` Withheld)

Although Rostovka grave 5 (`I32545` = `I11048.AG.TW`) shares `56.17–71.72 cM >= 12 cM` (`4–5` tracts) with `I20305`, `I20549`, and `I10998`, every cross-site pair falls below the **`85.95 cM >= 12 cM`** (`5` tracts, `sum >= 16 = 73.11 cM`, `max = 22.06 cM`) observed between `I32545` and `I20528` (*Chuiya*, Sakha Republic, **`3,280.4 km`** east of Rostovka). Because `I20528` has only `0.08×` genome coverage (`chr3_GP99 = 0.6125 < 0.70`), direct read checks on the same BAMs ([outputs/lead1/stage3_negctrl_raw_verification.tsv](outputs/lead1/stage3_negctrl_raw_verification.tsv)) test whether raw evidence backs the five `>= 12 cM` imputed intervals: across `13,899` jointly confident homozygous sites (`GP >= 0.99`), only `17` opposing homozygotes appear—all on one chromosome 2 tract (`chr2:73.63–90.92 cM`, `17/3,960` OH, `R_tv = 0.601`), with `0` OH across `chr17:53.55–75.61 cM` (`0/3,423`, `R_tv = 0.472`), `chr18:89.83–106.84 cM` (`0/1,623`, `R_tv = 0.507`), `chr9:130.26–147.01 cM` (`0/2,319`, `R_tv = 0.636`), and `chr2:211.88–224.72 cM` (`0/2,574`, `R_tv = 0.421`), against `0.798` genome-wide. Because both imputed genotypes and raw ratios derive from the same reads, they support excess local similarity while leaving exact tract boundaries and phase uncertain.

Wave 5's `chr3` cross-site signal (`I32545 × I20305`: `chr3:79.36–95.48`, `16.13 cM`; `I32545 × I20549`: `chr3:86.27–96.45`, `10.18 cM`) also overlaps `I32545`'s own `chr3` ROH (`7.98 cM` overlap with `I20305`, leaving `8.15 cM` non-ROH; `8.95 cM` overlap with `I20549`, leaving `1.23 cM` non-ROH). Fitting a discrete-generation Wright-Fisher coalescent model to raw-BAM `hapROH` ([outputs/stage3_small_deme_ne_calibration.tsv](outputs/stage3_small_deme_ne_calibration.tsv)) gives `MLE Ne = 289` (`95% CI 188–481`) for `I32545`, `Ne = 205` (`170–253`) across Tatarka-Hill, and `Ne = 407` (`244–748`) for Chuiya `I20528`. Under `Ne = 407`, an unrelated contemporaneous pair (`t >= 4` generations) carries an expected `84.1 cM >= 12 cM` (`4.6` tracts), aligning directly with the `85.95 cM` Chuiya observation—so high background sharing within a small pan-Siberian `Yakutia_LNBA` founder deme offers a viable explanation for the Rostovka–Tatarka-Hill comparisons, even though a single distant control cannot define a population maximum or rule out closer relatives. Male `chrX` (`ancIBD_chrX = 0.0 cM` for `I32545 × I20305`) and `chrY` (`N-CTS1223` vs. `N-CTS6967`, `jaccard = 0.152`, `612` vs. `108` unique derived SNPs) also show divergence across distinct lineages.

### Within-Site Tatarka-Hill Pedigree Rescue & `I10998.AG` mtDNA Recovery

In contrast, the three high-coverage Tatarka-Hill burials exceed both the `85.95 cM` Chuiya comparison (`3.4–4.2×`) and the `165.9 cM` `Ne = 205` constant-deme expectation (`1.8–2.2×`), with `112.6–151.9 cM >= 20 cM` and strong `ancIBD_chrX` sharing (`20.6–33.6 cM`):

| Pair | `ancIBD >=8` (`>=12`) | `>=12` non-ROH (`>=20`) | `n >=12` (`max`) | `ancIBD_chrX` | `GP99` OH (`>=12` tr) | Raw `R_tv` in/out | Raw `>=2×` TV `IBS0` in/out | Disposition |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `I20305 × I20549` | `501.0 (363.5)` cM | `331.6 (112.6)` cM | `20 (48.8)` | `33.6 cM` | `5/69,217` | `0.586 / 0.787` | `4.23% / 10.25%` | Promoted (refines Study 64) |
| **`I10998 × I20305`** | **`485.3 (316.9)` cM** | **`307.9 (151.9)` cM** | **`16 (38.7)`** | **`20.6 cM`** | **`40/55,643`** | **`0.597 / 0.793`** | **`4.19% / 10.97%`** | **Promoted (NEW diploid rescue + 0-diff `C4b1` mt)** |
| `I10998 × I20549` | `463.9 (294.5)` cM | `280.6 (113.6)` cM | `16 (30.2)` | `20.7 cM` | `20/64,970` | `0.595 / 0.786` | `2.45% / 9.02%` | Promoted (refines Study 64) |
| `I10998 × I20547`† | `361.2 (233.6)` cM | `211.2 (46.1)` cM | `15 (23.3)` | `86.7 cM` | — | `0.552 / 0.795` | `3.37% / 12.10%` | Context only (`I20547` `GP99 = 0.457 < 0.70`) |
| `I20547 × I20549`† | `323.3 (170.9)` cM | `165.7 (89.1)` cM | `10 (24.0)` | `41.9 cM` | — | `0.583 / 0.809` | `5.29% / 11.96%` | Context only (`I20547` `GP99 = 0.457 < 0.70`) |
| `I20305 × I20547`† | `234.2 (107.2)` cM | `107.2 (0.0)` cM | `7 (16.7)` | `20.6 cM` | — | `0.585 / 0.801` | `8.54% / 14.43%` | Context only (`I20547` `GP99 = 0.457 < 0.70`) |
| `I32545 × I20528` (ctrl) | `114.4 (86.0)` cM | `86.0 (22.1)` cM | `5 (22.1)` | `0.0 cM` | `17/13,899` | See tract ratios above | `3.05% / 9.16%` | Low-depth comparison, 3,280.4 km |
| `I32545 × I10998` (focal) | `121.7 (71.7)` cM | `65.7 (0.0)` cM | `5 (17.1)` | `15.4 cM` | `2/13,246` | `0.582 / 0.800` | `2.08% / 8.60%` | Withheld (below Chuiya observation) |
| `I32545 × I20549` (focal) | `132.8 (63.6)` cM | `63.6 (21.0)` cM | `4 (21.0)` | `16.8 cM` | `33/14,300` | `0.555 / 0.802` | `1.94% / 8.43%` | Withheld (below Chuiya observation) |
| `I32545 × I20305` (focal) | `179.0 (56.2)` cM | `48.2 (0.0)` cM | `4 (16.1)` | `0.0 cM` | `2/8,876` | `0.557 / 0.812` | `2.79% / 9.93%` | Withheld (below Chuiya observation) |

The [Chuiya read check](CHUIYA.md) gives the counts and marker filters behind the `≥2×` column. The control uses the pileup map and rounded genetic boundaries, while the focal comparisons use the imputation grid and physical boundaries.

Note on `I20547.AG`: raw-BAM `R_tv` (`0.552–0.585` inside vs. `0.795–0.809` outside) and `>= 2×` TV `IBS0` (`3.37–8.54%` vs. `11.96–14.43%`) support close membership of `I20547.AG` in the Tatarka-Hill family (notably `86.7 cM` `chrX` with `I10998.AG`), yet `I20547.AG` stays outside promoted diploid links strictly under the pre-registered `chr3_GP99 >= 0.70` floor.

For `I10998.AG`, whose AADR v66.p1 mitochondrial field is blank (`..`), `165,244` NUMT-filtered MT reads (`579.4×` mean depth, `98.58% >= 2×`) recover **`C4b1`** (`HaploGrep 3 phylotree-rcrs@17.3`, `Q = 0.9649`, `38` found clade polymorphisms). Base-by-base comparison against `I20305.AG` (`205.1×`, `C4b1`) across `16,252` shared `>= 3×` bases yields **`0` clean differences** ([outputs/lead1/stage3_mt_pairwise_diffs.tsv](outputs/lead1/stage3_mt_pairwise_diffs.tsv)), including shared local private mutation `16390A`, indicating a direct maternal relationship between `I10998.AG` and `I20305.AG`.

---

## 3. Lead 2 — Kotias Klde Mesolithic CHG (`KK1.SG × NEO281.SG`, `~9,678 BP`)

![Lead 2 Kotias Klde imputation-free WGS and diploid audit](figures/study65_lead2_kotias_klde_diploid.png)

### Imputation-Free Direct Diploid WGS Findings & Symmetric-Depth Correction

Because `KK1.SG` (`12.37×` chr22) and `NEO281.SG` (`3.98×` chr22) are multi-x shotgun genomes from a `~9,678 BP` CHG lineage absent from `1000 Genomes`, direct diploid calling from raw `MQ >= 30`, `BQ >= 30`, `7 bp` end-masked allele counts provides an imputation-free primary test ([outputs/lead2/stage3_direct_diploid_king_ibs0.tsv](outputs/lead2/stage3_direct_diploid_king_ibs0.tsv), [outputs/lead2/stage3_direct_diploid_windows.tsv](outputs/lead2/stage3_direct_diploid_windows.tsv)).

- **Methodological note on `GQ` het-ascertainment bias:** An initial `DP >= 4, GQ >= 20` filter created severe heterozygous ascertainment bias at moderate depth (a `2,2` heterozygote passes `GQ >= 20`, whereas a `4,0` homozygote yields `GQ = 12 < 20`), inflating apparent heterozygosity and `phi_KING` across all pairs including controls. Replacing it with **symmetric depth filtering (`DP >= 6, 8, 10, 12`, `min_gq = 0`)** restores symmetric heterozygosity (`22.66%` in `KK1`, `23.78%` in `NEO281` at `DP >= 6`) and unbiased `KING-robust` estimates.
- **Wave 5 `chr4` and `chr18` pseudo-haploid spans break apart cleanly:** At symmetric `DP >= 6`, `S64_chr4:48–213 cM` (`165 cM`) carries `190/5,537` (`3.431%`) all-SNP `IBS0` (`37/1,080 = 3.426%` TV, `phi = +0.0276`), and `S64_chr18:0.6–92 cM` (`92 cM`) carries `98/2,938` (`3.336%`) all-SNP `IBS0` (`22/550 = 4.000%` TV, `phi = +0.0486`).
- **Eleven localized `8.2–15.1 cM` haplotypes are genuinely shared diploid IBD1:** Across all `11` density-filtered `ancIBD >= 8 cM` tracts (`sum >= 8 = 112.79 cM`, `sum >= 12 = 39.38 cM` across `3` tracts with `0.0 cM` ROH overlap: `chr2:183.3–198.4` [`15.10 cM`], `chr4:50.8–62.9` [`12.15 cM`], `chr12:109.0–121.1` [`12.13 cM`]; `0.0 cM >= 16 cM`), direct diploid `DP >= 6` `IBS0` drops **`13.5×`** relative to the genome outside tracts (`13/4,156 = 0.313%` vs. `4,993/118,100 = 4.228%`; TV `3/826 = 0.363%` vs. `1,005/21,674 = 4.637%`) while local `phi_KING` jumps from `+0.0024` outside to `+0.2222` (`DP >= 8` inside `>= 12 cM`: **`0/269 = 0.000%` `IBS0`**, `0/44` TV, **`phi_KING = +0.2571`**).
- **Genome-wide kinship and uniparental divergence weigh against close pedigree kinship:** Across all `122,256` `DP >= 6` sites, `KK1 × NEO281` gives `phi_KING = +0.00984` all-SNP and **`-0.01883` transversions** (`22,500` sites; `DP >= 8`: `+0.01153` all-SNP, `-0.03214` TV). Male `ancIBD_chrX >= 8 cM = 0.0 cM` (hemizygous `chrX_R_tv = 0.6505`, matching `NEO281 × SATP = 0.6524`, with one short `~10 cM` dip at `X:104–116 cM`), `chrY` separates into `J2a1` (`KK1`, `1,652` derived SNPs) vs. `J2b` (`NEO281`, `1,620` derived SNPs; `657` shared, `jaccard = 0.2516`), and full `14,135 bp` `>= 3×` mitogenome alignment shows both `H13c` carriers share local private mutation `16129A` but diverge by **`1` coding substitution (`10289:G->A` in `KK1`)** plus `9420.1ACA` in `NEO281`.

### Coalescent Small-Deme Calibration (`Ne ≈ 407`) & Why `SATP` Shows `0 cM >= 12`

Because `SATP.SG` (*Satsurblia*, `11461–11225 calBCE`) predates `KK1`/`NEO281` by `~3,600 yr` (`~125` generations) and `NEO283.SG` (*Kotias Klde* UP) predates them by `~15,800 yr` (`~550` generations), neither control can serve as a contemporaneous small-deme IBD ceiling: even inside a single constant `Ne = 407` deme, `125` generations of recombination reduces expected `>= 12 cM` sharing to `0.000 cM` ([outputs/stage3_small_deme_ne_calibration.tsv](outputs/stage3_small_deme_ne_calibration.tsv)). Fitting the exact discrete-generation Wright-Fisher coalescent to raw-BAM `hapROH` yields:

| Cohort / Calibration | `hapROH` bins `[4–8, 8–12, 12–20, >=20]` | `MLE Ne` (`95% CI`) | `dt` (gens) | Unrelated 4-pair `E[>=4]` | `E[>=8]` (`n`) | `E[>=12]` (`n`) | `E[>=16]` (`n`) | `P(N_12 >= 3)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `KK1` only | `[9, 1, 0, 0]` | `532 (304–1,073)` | `0` | `278.4 cM` | `117.2 (9.0)` | `64.4 (3.53)` | `39.3 (1.70)` | `0.685` |
| `KK1 + NEO281` (joint Meso) | `[22, 2, 2, 0]` | `407 (280–612)` | `0` | `362.6 cM` | `153.0 (11.8)` | `84.2 (4.61)` | `51.4 (2.22)` | `0.839` |
| `KK1 + NEO281` (`100 yr` offset) | `[22, 2, 2, 0]` | `407 (280–612)` | `3.5` | `334.5 cM` | `128.1 (10.5)` | `63.3 (3.69)` | `34.5 (1.59)` | `0.714` |
| `KK1 + NEO281` vs. `SATP` (`3,600 yr`) | `[22, 2, 2, 0]` | `407 (280–612)` | `125` | `7.8 cM` | `0.0 (0.0)` | `0.0 (0.00)` | `0.0 (0.00)` | `0.000` |
| **Observed `KK1 × NEO281`** | — | — | — | **`262.7 cM`** | **`112.8 (11)`** | **`39.4 (3)`** | **`0.0 (0)`** | — |

Observed `KK1 × NEO281` IBD sits at or below the unrelated small-deme expectation at every length threshold (`4`, `8`, `12`, and `16 cM`). Two uncalibrated methods over-called on `KK1 × NEO281` for known architectural reasons documented in the audit TSVs: (1) unphased Cotterman HMMs using global `1000G` allele frequencies (`uhmm_ge8 = 492.6 cM`; raw-GL uHMM) inflate apparent IBD1 on populations strongly drifted from `1000G`; and (2) the generic Mendelian degree simulator (`stage3_pedigree_posterior.tsv`, `6th(0.412)`) assumed a mild background prior (`sim_p95_sum8 = 21.8 cM`), whereas the actual Mesolithic CHG band has `E[sum >= 8] = 117–153 cM`. Combining unbiased `phi_KING`, zero `>= 16 cM` tracts, `0 cM` `ancIBD_chrX`, `1` coding `MT` difference, and `hapROH` `Ne = 407` calibration resolves `KK1.SG × NEO281.SG` cleanly as small-deme Mesolithic CHG endogamy without adding a measured network link.

---

## 4. Network Exports & Reproducibility

- **Evidence layer:** [outputs/evidence_layer.jsonl](outputs/evidence_layer.jsonl) (`map_id = grch37_1240k_std`, `3 person_check`, `52` density-filtered `ancIBD >= 12 cM` links across `3` high-coverage Tatarka-Hill pairs: `I10998.AG × I20305.AG` [`16` tracts, newly promoted from `recorded`], `I20305.AG × I20549.AG` [`20` tracts], `I10998.AG × I20549.AG` [`16` tracts]).
- **Supplemental lineage recovery:** [outputs/supplemental_lineages.tsv](outputs/supplemental_lineages.tsv) (`I10998.AG -> mt = C4b1`, `ERR14936915`, `579.4×`, `Q = 0.9649`, `HIGH`).
- **Verification:** Run `python3 65_seima_turbino_kotias_klde_stage3/verify.py` to validate all TSV schemas, provenance checksums, concordance gates, unbiased symmetric-DP invariants, coalescent `Ne` calibration rows, exported evidence JSONL, supplemental mtDNA schema, and figure files.
