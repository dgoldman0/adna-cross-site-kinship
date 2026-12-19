# Pilot 1: Viking-Age North Sea, Baltic & North Atlantic Cross-Site Kinship Screen

**Manuscript:** [`paper/paper.pdf`](paper/paper.pdf) ([`paper/paper.tex`](paper/paper.tex))

This study evaluates an ascertainment-invariant cross-site kinship and pseudo-haploid IBD1 screening pipeline across `1,090` unique ancient individuals (`+ 12` same-individual library duplicates; `600–1250 CE`, `624` below `600,000` 1240k SNPs) spanning `13` publications, `227` localities, and `16` European and North Atlantic countries in public `AADR v66.p1` (`2M.geno.zst`). Pre-registered inclusion criteria, confounders, and validation gates are documented in [`DESIGN.md`](DESIGN.md).

## 1. Stage 2 Screen & Validation Gates (`535,547` Cross-Site Pairs)

[`stage2_cross_site_p0_and_phmm_screen.py`](stage2_cross_site_p0_and_phmm_screen.py) computes heterozygosity-normalized pairwise mismatch $R_{ij}$ across `1,115,442` autosomal SNPs (masking `chr6` MHC `25–35 Mb` and `chr8p23` `7–13 Mb`), double-centers each pair against empirical distant cross-site baselines ($R_{\mathrm{dc}}$), standardizes calibrated $Z$-scores ($Z_{\mathrm{all}}, Z_{\mathrm{tv}}$) to unit distant median absolute deviation ($\mathrm{SD} = 1.013$), and evaluates all candidates, known relatives, and negative controls with a $0.75\,e_0$ two-state pseudo-haploid IBD1 HMM (all SNPs and transversions only) plus alt/ref allele-sharing symmetry checks.

| Gate | Metric | Result (in-sample calibration cohort) | Status |
|---|---|---|---|
| **Gate 1** (`12` same-individual duplicates) | Median $R_{\mathrm{dc,all}}$ / $R_{\mathrm{dc,tv}}$ | `0.5053` / `0.4971` (theoretical `0.500`) | **PASS** |
| **Gate 2** (`68` AADR published relatives) | Annotated kin recovered | `68 / 68` (`59 / 59` at `ov >= 10k`) | **PASS** |
| **Gate 3a** (`200` distant high-cov negative controls) | Flagged controls | `0 / 200` (max $Z_{\mathrm{all}} = 2.84$, max $\mathrm{LLR}_{\mathrm{all}} = 9.49$) | **PASS** |
| **Gate 3b** (`200` distant low-cov negative controls) | Flagged controls | `0 / 200` (max $Z_{\mathrm{all}} = 3.06$, max $\mathrm{LLR}_{\mathrm{all}} = 8.65$) | **PASS** |
| **Gate 3c** (`200` same-country cross-site controls) | Flagged controls | `0 / 200` (max $Z_{\mathrm{all}} = 2.82$, max $\mathrm{LLR}_{\mathrm{all}} = 9.68$) | **PASS** |

## 2. Bonferroni Cross-Site Results (`5` Tier 1 Calls + `8` Tier 2 Triggers)

Out of `535,547` cross-site pairs, `13` clear $Z_{\mathrm{all}} \ge 4.43$ and $Z_{\mathrm{tv}} \ge 2.0$ ([`outputs/bonferroni_cross_site_discoveries.tsv`](outputs/bonferroni_cross_site_discoveries.tsv)). Requiring the transversion IBD1 HMM ($\mathrm{LLR}_{\mathrm{all}} \ge 10.0$, $\mathrm{LLR}_{\mathrm{tv}} \ge 3.5$, symmetric sharing, and $\ge 20\text{ cM}$ segments on both all SNPs and transversions) retains **`5` biological kinships (`5 / 5` in-sample; prospective generalization requires held-out testing)** in `TIER1_BONF_HMM` and partitions all `8` contamination, reference-bias, and regional-drift triggers into `TIER2_BONF_KIN`:

| Pair | Geographic Link (km) | Joint SNPs | $R_{\mathrm{dc,all}}$ | $Z_{\mathrm{all}} / Z_{\mathrm{tv}}$ | $\mathrm{LLR}_{\mathrm{all}} / \mathrm{LLR}_{\mathrm{tv}}$ | Tier & Outcome |
|---|---|---:|---:|---:|---:|---|
| `VK144.SG × VK279.SG` | Oxford–Galgedil (`868`) | `89,935` | `0.875` | `22.8 / 13.4` | `+54.1 / +10.8` | **Tier 1** (published Viking control) |
| `VK342.SG × VK527.SG` | Öland–Skomsta (`336`) | `331,319` | `0.957` | `14.4 / 7.9` | `+60.7 / +23.4` | **Tier 1** (published Viking control) |
| `VK183.SG × VK187.SG` | Greenland Eastern Settlement (`25`) | `164,551` | `0.942` | `14.3 / 9.0` | `+58.0 / +21.7` | **Tier 1** (published Viking control) |
| `VK342.SG × VK517.SG` | Öland–Skomsta (`336`) | `326,551` | `0.970` | `10.1 / 4.5` | `+31.4 / +27.8` | **Tier 1** (published Viking control) |
| **`VK20.SG × wes056.SG`** | **Staraya Ladoga–Västerhus (`1,002`)** | **`249,985`** | **`0.971`** | **`8.7 / 5.2`** | **`+17.5 / +7.2`** | **Tier 1 (novel cross-study, Mendelian-supported)** |
| `PCA0333.SG × PCA0386.SG` | Ostrów Lednicki–Santok (`135`) | `4,236` | `0.799` | `8.1 / 3.9` | `+4.4 / +0.9` | **Tier 2** (contamination artifact) |
| `PCA0238.SG × PCA0244.SG` | Poznań-Śródka–Rumin (`87`) | `7,911` | `0.898` | `5.6 / 2.6` | `+9.8 / +1.6` | **Tier 2** (reference bias, `8.8×` asymmetry) |
| `PCA0238.SG × PCA0246.SG` | Poznań-Śródka–Rumin (`87`) | `7,078` | `0.904` | `4.9 / 2.5` | `+0.7 / +0.2` | **Tier 2** (reference bias) |
| `VK475.SG × CGG_2_017694.SG` | Gotland–Lithuania (`331`) | `254,257` | `0.980` | `5.9 / 4.4` | `-2.5 / -0.2` | **Tier 2** (regional drift) |
| Three Gotland pairs | Fröjel–Kopparsvik (`33`) | `131k–178k` | `0.978–0.982` | `4.7–5.0 / 2.3–2.6` | `[-1.4, 1.8] / [-2.2, -0.5]` | **Tier 2** (local drift) |
| `VK160.SG × PCA0137.SG` | Vologda–Niemcza (`1,521`) | `171,164` | `0.981` | `4.6 / 2.5` | `+3.3 / -3.6` | **Tier 2** (regional drift) |

![Viking-Age Cross-Site Kinship Screen](figures/fig1_viking_cross_site_pilot.png)

## 3. Discovery 1: Staraya Ladoga `VK20` × Västerhus `kindred-1` (`1,002 km`)

Raw public BAMs for **`VK20`** (`PRJEB37976` / `ERR4059487`, `GRCh37`, `0.57×`, `12.98%` 5′ C→T, `65.7 bp`, `X/aut = 0.449`, `0.70%` male `chrX` TV contamination, `ROH >= 8 cM = 18.0 cM`), **`wes056`** ("Lady 56", `PRJEB57364` / `ERR10643317`, MapDamage-rescaled `GRCh38` lifted 1-to-1 `+`-strand to `GRCh37` at `99.90%` / `0.9989–0.9996` `REF/ALT` match, `~4.9×`, `ROH = 0.0 cM`), and `wes056`'s Västerhus `kindred-1` nuclear family (`PRJEB87513`, Krzewińska et al. 2026 *Science Advances*, `hs37d5`: mother **`mbv111`**, father **`mbv190`**, full brother **`mbv250`**) were validated with [`stage3_cluster1_bam_validation.py`](stage3_cluster1_bam_validation.py), [`stage3_kindred1_mendelian_validation.py`](stage3_kindred1_mendelian_validation.py), and [`stage3_postprocess_and_redteam_verification.py`](stage3_postprocess_and_redteam_verification.py):

| `kindred-1` Member | Role & Clean QC (`X/aut`, `chrX` contam) | `ancIBD` Autosomal (`>= 8 cM`) | `EUR`-GP (`>= 8 cM`) | `chr14` | `chr22` | `chrX` | Raw-BAM IBS0 (in / out) |
|---|---|---:|---:|---:|---:|---:|---|
| **`mbv111`** | Mother (`F`, `1.02`, `0.88×/0.76×`, `9.05%` C→T) | **`316.5 cM`** (`336.8` unmasked) | **`330.0 cM`** | `64.3 cM` | `25.3 cM` | `53.7 cM` | `5.53% / 17.55%` (`chr14`) |
| **`wes056`** | Proband / Lady 56 (`F`, `4.9×`, `3,475 cM` to `mbv111`) | **`225.2 cM`** maternal (`252.2` total) | **`218.2 cM`** | `64.3 cM` | `19.8 cM` | `45.5 cM` | `4.38% / 11.16%` (autosomal, TV ratio `0.756`) |
| **`mbv250`** | Full brother (`M`, `0.530`, `20×`, `0.633%` contam) | Anchor slices | — | `33.3 cM` | `0.0 cM` | `51.7 cM` | **`0.24% / 21.44%`** (`chrX`, **`89×`** collapse, `99.76%` match across `13,307` SNPs) |
| **`mbv190`** | Father (`M`, `0.515`, `16×`, `0.670%` contam) | Anchor slices | — | `0.0 cM` | `0.0 cM` | `0.0 cM` | `22.14% / 21.73%` (`chrX` control; `0.000` vs `wes056`) |
| **`mbv190`** | Father on `chr1:175.4–193.4 Mb` (`15.1 cM`) | Direct `chr1q` slice | — | — | — | — | **`0.12% / 14.65%`** (`chr1q`, **`119×`** collapse) |

- **Mendelian nesting & paternal `chr1q` separation:** Every major maternal segment in `wes056` and `mbv250` nests inside mother `mbv111`'s longer segments (`chr14`: `64.3 → 64.3 / 33.3 cM`; `chr3`: `52.4 → 42.9 cM`; `chr9`: `27.7 → 17.8 cM`; `chr22`: `25.3 → 19.8 / 0 cM`; `chrX`: `53.7 → 51.7 / 45.5 cM` sharing the same `123,487,392 bp` breakpoint). Separately, Mendelian trio phasing plus direct raw-BAM pileup of father `mbv190` indicates that `wes056`'s `15.12 cM` `chr1q` tract was transmitted paternally by `mbv190` (`119×` raw `IBS0` collapse), reflecting distant Scandinavian–Baltic background IBD on the paternal side (alongside `6.66 cM` shared between `mbv111` and `mbv190` on `chr14`).
- **Upgraded full + half collateral pedigree posterior ([`c1_upgraded_pedigree_posterior.tsv`](outputs/c1_upgraded_pedigree_posterior.tsv)):** Clean non-MHC, non-pericentromeric autosomal IBD1 places **`VK20 × mbv111`** at **3rd–4th degree** (`56.8%` 3rd degree, `41.8%` 4th degree, `1.5%` 5th degree; `98.5%` combined 3rd–4th degree) and shifts daughter **`VK20 × wes056`** (maternal-only clean tracts) one generation to **4th–5th degree** (`67.1%` 4th degree, `16.8%` 5th degree, `15.3%` 3rd degree). Transmission of `53.73 cM` on `chrX` fixes entry through `VK20`'s mother with zero consecutive male-to-male steps, alongside distinct mtDNA haplogroups (`H6c` vs `V`).

## 4. Discovery 2 & Forensic Benchmark: Early-Medieval Poland (`PRJEB48333`)

All five Polish male BAMs (`PRJEB48333`, Stolarek et al. 2023 *Genome Biology*, callable euchromatic `X/aut = 0.508–0.560` across clean males, `0.675` in `PCA0386`) plus `3` within-study negative controls were validated via [`stage3_clusters2_3_polish_validation.py`](stage3_clusters2_3_polish_validation.py) and [`stage3_postprocess_and_redteam_verification.py`](stage3_postprocess_and_redteam_verification.py):

- **Unannotated Rumin full brothers (`PCA0244 × PCA0246`, `0.13× / 0.11×`):** Unannotated in AADR `v66.p1` and Stolarek et al. (`Table S1`, retained in `Table S6`) because Rumin's `3` surviving genomes prevented site-stratified `READ` normalization from separating the pair. Multiple lines of evidence support **first-degree full-brother** kinship: raw damage-stratified $R_{\mathrm{tv}} = 0.758 \pm 0.018$, `ancIBD = 2,087.3 cM`, `1000G EUR`-AF GP-Cotterman **`2,776.7 cM` (`2,176.2 cM IBD1 + 600.6 cM IBD2`, $\mathrm{LLR} = +10,534$)**, high 22-chromosome dosage variance ($\mathrm{sd} = 0.070$) spanning discrete `IBD0` (`chr11/15/22`), `IBD1` (`chr1`), and `IBD2` (`chr3/13/14`) chromosomes, near-complete `chrX` haploid sharing (`ancIBD 64.2 cM`, `GP99 IBS0 = 0.006–0.013`), matching `mt V1a1`, and compatible `Y R1a1a`.
- **Cluster 2 cross-site pairs (`PCA0238 × PCA0244/0246`, `87 km`, `0.064×`):** Rejected by the fixed Stage 2 transversion HMM (`LLR_tv = 1.63 / 0.21`, `8.8×` reference-bias asymmetry on `7,078–7,911` overlapping SNPs; Polish vs. pan-Viking baseline offset is `0.35%`). Flat 22-chromosome dosage profiles ($\mathrm{sd} = 0.025$) and modest `EUR`-GP totals (`11.0 cM` and `75.6 cM`, overlapping `0.064×` negative control `PCA0238 × PCA0333` at `34.2 cM`, whereas cleaner controls yield `0.0 cM`). Close kinship is unsupported, while `0.064×` lacks power to separate distant 5th–6th-degree sharing from noise.
- **Cluster 3 contamination audit (`PCA0333 × PCA0386`, `135 km`):** Rejected by the Stage 2 transversion HMM (`LLR_tv = 0.91`), carrying Stolarek et al. `Table S1` contamination flags (`25%` `schmutzi` mtDNA in `PCA0333`; `3.83% ± 2.06%` `ANGSD` `chrX` in `PCA0386`). Uniform 22-chromosome depression near `0.81` ($\mathrm{sd} = 0.024$, zero `IBD0` chromosomes, uniform `GP99 IBS0 = 0.010`), uniform `chrX` depression (`0.150`), and reversion to unrelated mismatch on `PCA0333` deaminated reads ($R_{\mathrm{tv}} = 1.31 \pm 0.22$) identify cross-sample bleeding or shared reference-biased library contamination rather than biological kinship.

## 5. Reproducibility

Run `python3 verify.py` locally (`< 2 s`) to validate all Stage 1–2 gates (including Gate 3c), Tier 1 call consistency, Cluster 1 + `kindred-1` Mendelian nesting (including father `mbv190` `chr1q` raw collapse and `chrX` contamination), Polish full-brother and contamination benchmarks, publication figures, compiled manuscript artifacts, SHA-256 provenance manifests, and public-repository hygiene.
