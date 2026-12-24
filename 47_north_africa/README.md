# Study 47 — North Africa, Canary Islands Amazigh & Medieval Christian Nubia (`47_north_africa`)

**Main result.** Extending our `19`-panel network across the two largest unowned North and Northeast African cohorts in public `AADR v66.p1` adds **`112` disjoint focal profiles** across two standalone panels—**Substudy 47A (`maghreb_canaries`, `47` focal profiles)** and **Substudy 47B (`nubia_kulubnarti`, `65` focal profiles)**—with **zero duplicate-skeleton holds** (three low-coverage `< 22`-autosome holds in 47A reflect missing small-chromosome overlap rather than re-sequenced skeletons), `6/7` Kerkouene seam controls and `13/15` Kulubnarti archive controls recovered (including `1/1` cross-cemetery control between the island `21-S-46` and mainland `21-R-2` cemeteries), and three distinct biological and methodological findings:

1. **Pre-Hispanic Canary Islands Amazigh kinship vs. insular bottleneck (`47A`):** All `21` unowned Canary Islands and `17` Moroccan profiles carry untreated (`ds.minus`/`ss.minus`) libraries, so transversion and substitution-balance checks are mandatory. On Gran Canaria (`884–1022 calCE`, *Rodríguez-Varela et al. Curr Biol 2017*), unannotated `gun005.SG × gun008.SG` (`mt = H2a` vs. `L3b1a`) rises above island background (`r = 0.862 / 0.851`, `z = 16.17 / 11.02`, `20/20` forward and reverse stability, `56.41 cM` 4-way pHMM across `chr2` and `chr6`, `4/6` substitution classes balanced, `GK onlyAB_2 +208.5 / +89.3 LL`, `22/22` LOCO), withheld from `panel.jsonl` only because `r11_excess = -0.93` on its `86`-TV-site priority window against Mediterranean references. On El Hierro (`Punta Azul`, `1225–1397 calCE`, *Serrano et al. Nat Commun 2023*), low-overlap (`5.5k–9.0k` SNP) `CAN.001 × CAN.004` (`r = 0.761 / 0.738`, `GK onlyAB_1 +137.8 / +45.9 LL`, `22/22` LOCO) and `CAN.003` form a genome-level three-person cluster whose elevation reflects close within-cave kinship overlaid on El Hierro's documented small-island bottleneck; by contrast, `CAN.042 × gun011` (`Cascajo` × `Tenerife`, `440 yr` apart, `0.0 cM` 4-way) illustrates four-century Tenerife insular drift rather than direct kinship.
2. **Pleistocene reference-drift calibration at Taforalt Cave, Morocco (`47A`):** `TAF012.AG × TAF014.AG` (`~12,500 BCE`, *van de Loosdrecht et al. Science 2018*) scores `GK onlyAB_1 (+1,263.6 / +621.6 LL)` when evaluated against Holocene Mediterranean references (`sub_genome_med = 0.773`) solely because Iberomaurusian foragers carry deep Paleolithic divergence relative to Mediterranean farmers. Under `Adaptive Kinship`, their genome-wide mismatch ratio adjusts to `0.916` (`z = 3.61 / 3.47`) while still retaining `20/20` stability and `70.42 cM` 4-way (`chr11: 46.1 cM`, `chr1: 24.3 cM`, `5/6` sub classes, `both_alleles_excess = 1`), aligning with distant/endogamous Pleistocene band sharing rather than a first-degree link.
3. **Expanded Kulubnarti Christian Nubian kindreds (`47B`, `Sirak et al. Nat Commun 2021`):** All `65` focal burials (`711–960 CE`, all UDG-treated, `0` identity holds) yield `4` high-overlap reproducible `12 cM` panel links (`20/20` stability; `15` total arms in `evidence.jsonl`), recover `13/15` archive controls including the cross-cemetery pair `I17450 (21-S-46) × I19015 (21-R-2)`, and add unannotated `21-S-46` distant relatives: `I18521 × I18522` (`17.32 cM` 4-way on `chr17`, with transversion unordered trios `{I18507, I18521, I18522}` uniquely centering `I18522:separate_2_3`, `n_within_2ll = 1`, TV gain `+4.95 LL`, all-marker gain `+13.93 LL`, expanding the kindred to four people) and `I18518 × I6336` (`31.34 cM` 4-way on `chr10`, `5/6` substitution classes balanced, `z = 5.45 / 4.55`), alongside an all-marker single-segment lead `I6324 × I6336` (`28.21 cM` on `chr2`, `20/20` stability, weak TV support `+0.02 LL`).

![Study 47 summary figure](figures/study47_north_africa.png)

---

## 1. Cohort Summary & Control Calibration

Cohort boundaries follow [`DESIGN.md`](DESIGN.md) (`AADR v66.p1`, ownership disjoint from `genetic-networks` release `cd1cc150...`). Note that public `AADR v66.p1` contains zero Iron Age, Roman, or Medieval Moroccan genomes, zero Libyan genomes (*Salem et al. Nature 2025* Takarkori remains outside AADR `v66.p1`), and only two passing ancient Egyptian genomes (`Abusir el-Meleq` and Old Kingdom `Nuwayrat`, both already owned in existing panels and included here as read-only anchors in 47B).

| Substudy | Focal (`total`) | Countries (`focal`) | Untreated (`minus`) | Scored pairs | Identity holds | Controls triggered | Reproducible `12 cM` links | `panel.jsonl` digest |
|---|---:|---|---:|---:|---:|---:|---:|---|
| **47A `maghreb_canaries`** | `47` (`122`) | Canary Is. `21`, Morocco `17`, Tunisia `8`, Algeria `1` | `38` | `7,089` | `3` (sparse `<22` chr, `0` dups) | `6/7` seam (`0` focal pass-QA) | `0` (`3` arms) | `c6fc3916...` |
| **47B `nubia_kulubnarti`** | `65` (`107`) | Sudan (`Kulubnarti 21-S-46` `39`, `21-R-2` `26`) | `0` | `5,493` | `0` | `13/15` focal (`1/1` cross-cem.) | `4` (`15` arms) | `45196ffe...` |

In 47A, the three pairs logged in [`maghreb_canaries/outputs/identity.tsv`](maghreb_canaries/outputs/identity.tsv) (`CAN.012 × ktg001`, `CAN.030 × ktg001`, `CAN.030 × CAN.034`) have `20–21/22` observed autosomes and unrelated medians (`0.94–1.22`); they reflect sparse marker overlap rather than duplicate skeletons. The two AADR focal family members in Morocco and Tenerife (`TAF011` and `gun012`) failed AADR quality assessment (`Questionable` / `CRITICAL`, [`maghreb_canaries/outputs/excluded.tsv`](maghreb_canaries/outputs/excluded.tsv)).

---

## 2. Headline Unannotated Leads Across Both Substudies

| Substudy | Pair | Site (`date gap`) | Overlap (`TV`) | Adaptive `r` (`z / z_tv`) | Stability | `4-way` cM (`sub`) | `GK` (`LLR all / TV`) | LOCO | Interpretation & caveat |
|---|---|---|---:|---:|---:|---:|---|---:|---|
| **47A** | `gun005 × gun008` | Gran Canaria (`0 yr`) | 72,051 (`18,320`) | 0.862 (`16.2 / 11.0`) | 20/20 | `56.4` (`4/6`) | `onlyAB_2` (`+208.5 / +89.3`) | 22/22 | Above-background Gran Canaria relative (`H2a` vs `L3b1a`); `r11 = -0.93` on 86-TV window holds it out of `panel.jsonl`. |
| **47A** | `CAN.001 × CAN.004` | Punta Azul, El Hierro (`0 yr`) | 8,991 (`2,243`) | 0.761 (`12.8 / 7.4`) | NA | `0.0` (`-`) | `onlyAB_1` (`+137.8 / +45.9`) | 22/22 | Low-overlap 1st-degree/bottleneck pair inside 3-person El Hierro cluster (`CAN.001/003/004`; trio TV gain `+35.0`). |
| **47A** | `TAF012 × TAF014` | Taforalt Cave, Morocco (`0 yr`) | 145,473 (`33,610`) | 0.916 (`3.6 / 3.5`) | 20/20 | `70.4` (`5/6`) | `onlyAB_1`* (`+1263 / +622`) | 22/22 | *Mediterranean-ref `GK` inflated by Paleolithic drift (`gmed = 0.773`); adaptive `r = 0.916` + `chr11`/`chr1` tracts indicate distant/endogamous sharing. |
| **47A** | `CAN.042 × gun011` | Cascajo × Tenerife (`440 yr`) | 62,699 (`14,119`) | 0.961 (`4.4 / 3.5`) | NA | `0.0` (`-`) | `onlyAB_3` (`+50.9 / +20.4`) | 22/22 | Rejected as direct kinship: `440 yr` chronological gap + `0.0 cM` 4-way reflect Tenerife insular drift. |
| **47B** | `I18521 × I18522` | Kulubnarti `21-S-46` (`0 yr`) | 89,873 (`18,018`) | 0.942 (`7.0 / 4.2`) | NA | `17.3` (`3/6`) | `onlyAB_4` (`+16.3 / +4.7`) | 22/8 | Expands `I17449–I18507–I18522` to 4 people; TV trio uniquely centers `I18522:separate_2_3` (`n_within_2ll = 1`). |
| **47B** | `I18518 × I6336` | Kulubnarti `21-S-46` (`0 yr`) | 119,001 (`23,647`) | 0.957 (`5.4 / 4.5`) | NA | `31.3` (`5/6`) | `onlyAB_4` (`+14.7 / +0.2`) | 22/17 | Localized `chr10:139–171 cM` 4-way tract (`5/6` sub) joining `I18518` to the `I6336` kindred. |
| **47B** | `I6324 × I6336` | Kulubnarti `21-S-46` (`0 yr`) | 210,676 (`42,979`) | 0.959 (`5.8 / 3.0`) | 20/20 | `28.2` (`2/6`) | `onlyAB_4` (`+36.3 / +0.0`) | 22/14 | Single-segment `chr2` all-marker lead (`20/20` votes, weak TV LLR); retained as exploratory distant lead. |

---

## 3. Stage 3 Raw-BAM Diploid Validation (`14` Genomes, `GLIMPSE2` + `ancIBD v0.8` + Raw-BAM Pileups)

To separate biological kinship from insular and Pleistocene founder endogamy without relying on pseudo-haploid `AADR` calls, [`stage3_bam_validation.py`](stage3_bam_validation.py) imputed **`14` public-ENA/SRA genomes** via AWS S3 aligned `SRA Normalized` mirrors (`3.49 GB` total transfer; [`outputs/stage3_provenance.tsv`](outputs/stage3_provenance.tsv)), damage-aware terminal BQ masking (`7 bp` non-UDG, `2 bp` UDG), `GLIMPSE2_phase_avx512`, official `ancIBD v0.8` (`min_cm = 4.0`, `IBD2 = True`, `>= 220 SNPs/cM`), Bayes-ratio diploid `GP-ROH`, phase-free `GP-Cotterman`, and imputation-free raw-BAM `R_tv` / `>= 2× IBS0` ([`outputs/stage3_qc_and_roh.tsv`](outputs/stage3_qc_and_roh.tsv), [`outputs/stage3_pair_summary.tsv`](outputs/stage3_pair_summary.tsv), [`outputs/stage3_tract_audit.tsv`](outputs/stage3_tract_audit.tsv)). All `14` genomes matched their `AADR v66.p1` transversion genotypes (`GP >= 0.99` TV concordance `99.74%–99.98%`), and none of the `57` cross-region negative pairs reached `>= 12 cM`.

![Study 47 Stage 3 raw-BAM diploid validation](figures/study47_stage3_bam_validation.png)

| Module | Pair (`class`) | `ancIBD >= 4 / >= 8 / >= 12 cM` (`max`) | Raw `R_tv` | Raw `2× IBS0` | Interpretation & `evidence.jsonl` status |
|---|---|---|---:|---:|---|
| **1A Canaries** | `gun005 × gun008` (lead) | `55 (380.1)` / `15 (169.4)` / `6 (85.5)` (`15.2 cM`) | `0.8212` | `0.1340` | `5.5×–10.4×` above Tenerife inter-island controls (`36.5–69.4 cM` `>= 4`, `0` `>= 12`, `R_tv = 0.939–0.941`), with raw-BAM-supported `chr10` (`14.8 cM`, `R_tv = 0.263`, `IBD2 = +2.1`) and `chr15` (`8.1 cM`, `IBD2 = +13.6`) tracts. Many `4–15 cM` segments plus `50–87 cM` ROH point to multi-path Gran Canaria founder/community kinship rather than a single 2nd-degree path; added to `maghreb_canaries/outputs/evidence.jsonl` as `lead` (`panel.jsonl` kept at `0` links). |
| **1C Nubia** | `I18509 × I6324` (`1.0d` ctrl) | `105 (1,757.5)` / `67 (1,558.7)` / `50 (1,398.3)` (`79.7 cM`) | `0.7321` | `0.1074` | Archive positive control recovered (`3/3` archive controls: `I18525 × I6336 = 1,077.0 cM`, `I18507 × I18522 = 452.9 cM` `>= 8 cM`). |
| **1C Nubia** | `I6324 × I6336` (lead) | `37 (468.6)` / `22 (390.2)` / `17 (340.5)` (`31.3 cM`) | `0.9289` | `0.1708` | Ranks above all `22` `21-S-46` background pairs (`max 166.7 cM` `>= 8`, `IBS0 = 0.180–0.196`); recovers Stage 2 `chr2: 201–228 cM` (`27.3 cM`, `IBD1 LLR = +66.9`, raw `R_tv = 0.624`) plus `4` further `22–31 cM` tracts linking `F_I18509` and `F_I17481`; added to `evidence.jsonl` as `lead`. |
| **1C Nubia** | `I18521 × I18522` (lead) | `51 (474.5)` / `17 (292.1)` / `11 (227.2)` (`36.5 cM`) | `0.9069` | `0.1688` | Above all `22` cemetery background pairs on `ancIBD` and raw-BAM `IBS0`/`R_tv`; supports expanding `F_I17449` to four burials; added to `evidence.jsonl` as `lead`. |
| **1C Nubia** | `I18518 × I6336` (lead) | `47 (411.7)` / `18 (254.5)` / `10 (171.3)` (`25.9 cM`) | `0.9170` | `0.1738` | Above all `22` background pairs; recovers Stage 2 `chr10: 148–174 cM` (`25.9 cM`, `IBD1 LLR = +28.4`, `IBD2 = +11.8`, raw `R_tv = 0.559`); added to `evidence.jsonl` as `lead`. |
| **1D Taforalt** | `TAF012 × TAF014` (lead) | `91 (900.1)` / `28 (564.3)` / `18 (470.7)` (`54.1 cM`) | `0.6554` | `0.0859` | Low raw `>= 2×` TV heterozygosity (`0.078–0.102`) and heavy sharing in same-cave controls (`TAF009 × TAF012 = 499.0 cM`, `R_tv = 0.700`; `TAF009 × TAF014 = 199.8 cM`, `R_tv = 0.718`) indicate deep Pleistocene small-band endogamy with moderate closer sharing (`TAF012 × TAF014`); kept out of Holocene pedigree arms. |

*Stage 3 calibration note for `1C_kulubnarti`:* Several Kulubnarti burials carry long individual ROH (`I18507`: `197.6 cM`, `I18522`: `192.3 cM`, `I6336`: `174.1 cM` `>= 4 cM`, `max 57.0 cM`), and `0.33–0.49×` capture Nubian `chr3_GP99` sits at `0.29–0.44` (vs. `0.65–0.74` for `I6324`/`I6336`), so inference rests on their separation above all `22` within-cemetery background pairs on both `ancIBD` and imputation-free raw-BAM `IBS0`/`R_tv`.

---

## 4. Uniparental Comparison Against the `19`-Panel Network & Reference Tree Extension

Projecting both focal panels against the `6,088`-profile `19`-panel release (`cd1cc150...`) via [`lineages.py`](lineages.py) yields:
- **`47A maghreb_canaries`:** `574` branch matches (`561` within `180 yr`, `33` exact `<= 180 yr`, e.g., Gran Canaria `CAN.018` `R-M269` and indigenous Maghreb `E-M78 / E-L19 / U6a / M1b` lineages; [`maghreb_canaries/outputs/lineage_matches.tsv`](maghreb_canaries/outputs/lineage_matches.tsv)).
- **`47B nubia_kulubnarti`:** `2,520` branch matches (`2,471` within `180 yr`, `35` exact `<= 180 yr`, including West Eurasian-derived paternal clades `J-M92` and `J-P58` alongside East African `E-V32 / E-V6` and maternal `L0a1a1 / L2a1d1 / U5b2b5`; [`nubia_kulubnarti/outputs/lineage_matches.tsv`](nubia_kulubnarti/outputs/lineage_matches.tsv)).
- **Monotonic reference tree extension:** [`outputs/trees.tsv`](outputs/trees.tsv) extends the `19`-panel tree monotonically from `4,983` to **`5,033` nodes (`+50`)**.

---

## 5. Reproducibility & Verification

```bash
python3 -B 47_north_africa/verify.py --builder ../genetic-network-discovery
```
