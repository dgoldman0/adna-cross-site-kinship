# Study 70 — Non-European Ancient-to-Modern Mesoscale Continuity, Diploid ROH Calibration, Y-DNA Projection & ROH-Anchored Haplotype Probing (`70_non_european_mesoscale`)

## Takeaway

**The sequencing follow-up strengthens the regional result in Guangxi and changes the interpretation in Brazil.** The woman buried at Huaqiao in Guangxi (NL26, 1437–1625 cal CE) had unusually close matches to two modern Miao participants on chromosome 20. A genome-wide scan found shorter segments with both people and additional sharing with other Miao participants. The Brazilian burial from Sambaqui do Limão (EPS001, 1442–1616 cal CE) showed sharing across the Americas, with no corresponding segment at the original Maya match. None of the three original intervals passed the test for a single intact modern chromosome copy.

Phase 1 compared 2,413 ancient profiles with 3,282 public modern genomes from the Allen Ancient DNA Resource (AADR v66.p1). Removing 139 technical replicates and 22 close relatives left 3,121 modern participants for population analyses. The study covered Africa and the Indian Ocean, South and Central Asia, East and Southeast Asia, and the Americas and Oceania. The [population contrasts](outputs/module1_f4_contrasts.tsv), [ancestry models](outputs/module1_nnls_models.tsv) and [Y-chromosome comparisons](outputs/module4_ydna_ancient_modern.tsv) provide the regional context. The initial genome-wide screen covered 600,897 pairs. A second scan compared 200,074 pairs in shorter windows.

## Phase 2. Testing the three candidates against the original reads

The initial screen found three intervals in which the ancient alleles rarely disagreed with the modern participant at sites where both modern copies were alike. Each participant ranked first for that interval among 3,143 modern genomes after removal of technical duplicates. We then tested sites where the two modern chromosome copies **differed**. If the whole interval survived on one copy, that copy should consistently carry the ancient allele.

The participant identifiers refer to the Human Genome Diversity Project (HGDP). Physical positions use megabases (Mb) on the GRCh37 human reference. The table gives differences divided by the number of comparable transversions, a class of variants less affected by damage at the ends of ancient DNA fragments. We selected the better copy once per full interval in each phase estimate. Strong support required at most 1.5% differences where both copies agree and at most 5% where they differ, with [coverage and consistency requirements](DESIGN.md#tests-and-decisions). All three had enough data.

| Burial and modern participant | Interval on GRCh37 | Both modern copies agree | Copies differ, phased with 1000 Genomes | Copies differ, phased with the 3,121 modern participants alone |
|---|---|---:|---:|---:|
| Huaqiao NL26 and Miao `HGDP01197` | Chromosome 20, 10.05–15.69 Mb | 3/333 | 27/68 | 30/68 |
| Huaqiao NL26 and Miao `HGDP01196` | Chromosome 20, 15.07–19.88 Mb | 2/333 | 16/52 | 25/52 |
| Sambaqui do Limão EPS001 and Maya `HGDP00868` | Chromosome 8, 75.16–88.19 Mb | 1/373 | 4/43 | 16/43 |

The genome-wide method, ancIBD, estimates whether two people inherited a segment from a common ancestor. Its model allows uncertainty about which copy carries each allele. It found segments of **7.12 and 6.96 centimorgans (cM)** covering 82.8% and 82.5% of the respective Guangxi intervals. Four of NL26's six additional calls of at least 8 cM involved three other Miao participants. These observations support shared regional ancestry. The genetic data do not determine NL26's ethnic identity or the location of a particular crossover.

At the [boundaries of the two called segments](outputs/p2_cores.tsv), none of 268 and 269 transversions opposed the ancient allele where both modern copies agreed. Where the copies differed, the closer copy disagreed at 17 of 45 sites on the left and 12 of 44 on the right with reference-assisted phase. Using only study participants to estimate phase raised these counts to 20 and 21. This comparison uses the narrower segments. The table above gives the [original intervals](outputs/p2_loci.tsv).

In Brazil, the genome-wide scan found **27 segments of at least 8 cM with 20 of 64 participants from the Americas** and none with the other 128 participants. These calls occupied 17 distinct spans. The original 8 cM chromosome 8 interval had no overlapping call with the Maya participant. This comparison cannot date the similarity to the first settlement of the Americas. In an exploratory check excluding regions with gaps of at least 1 Mb between markers, five of six Guangxi calls and 19 of 27 Brazilian calls remained.

![Fixed chromosome copies across the three candidate intervals](figures/study70_reads_and_phase.png)

*The Phase 2 figure ([PDF](figures/study70_reads_and_phase.pdf)) follows one copy across each interval and its flanks. The curves use all informative typed variants. The counts on the right use transversions only. In the first comparison, both phasing methods find the same sharp change in which copy fits. In the Brazilian comparison the methods disagree over much of the right side of the interval.*

The [direct observations and regional rankings](outputs/p2_loci.tsv) and [genome-wide comparisons](outputs/p2_regions.tsv) address different questions. See the [read audit, interpretation and reproduction instructions](PHASE2.md) for the seven neighboring burials, the handling of imputed differences, the known long-segment control and the limitations of short segments.

## Phase 1 overview

![Study 70 4-panel summary](figures/study70_non_european_mesoscale.png)

*The Phase 1 figure ([PDF](figures/study70_non_european_mesoscale.pdf)) summarizes the initial comparisons. Panel A compares the total length of runs of homozygosity in modern genomes. Panels B and C show population contrasts and ancestry models. Panel D compares the archived chromosome 20 profile of Huaqiao NL26 with modern participants and Huatuyan NL18. The darker band marks the overlap of the two selected windows. The profiles alone cannot identify a crossover.*

---

## Module 0 — Modern `.DG` Hygiene & Cross-Consortium Deduplication

All public `AADR v66.p1` modern `.DG` genomes (`Date mean BP = 0`, `ASSESSMENT = Pass`, `>= 500,000` autosomal `1240k` SNPs, present in `2M.geno.zst`; `n = 3,282`) were audited across `120k` transversions ([module0_modern_qc_and_dedup.tsv](outputs/module0_modern_qc_and_dedup.tsv), [module0_modern_close_pairs.tsv](outputs/module0_modern_close_pairs.tsv)).

- **`139` cross-consortium technical duplicates dropped (`concordance = 0.9995–0.99998`):** Predominantly `SGDP` genomes re-sequenced from `HGDP` or `1000 Genomes` cell lines (for example `HG02783.DG = S_Punjabi-2.DG`, `HG01846.DG = S_Kinh-2.DG`, `HG03085.DG = S_Mende-2.DG`, `A_Dai-5.DG = HGDP01307.DG`, `Mandenka-4.DG = HGDP01284.DG`, and Study 52's `S_BedouinB-1/2 = HGDP00616/650`), leaving **`3,143` unique modern diploid individuals**.
- **`22` close biological kin excluded from population allele-frequency cores (`10` first-degree, `22` second-degree pairs logged across `ASW`, `STU`, `GIH`, `LWK`/`Luhya`, `ACB`, `Karitiana`):** Leaving **`3,121` unrelated individuals** across `105` modern strata (`93` non-European + `12` Study 52 / Eurasian reference strata) for Modules 1 and 2, while retaining all `3,143` non-duplicate moderns for direct haplotype probing in Modules 3, 3B, and 3C.
- **Cross-panel genotype concordance:** Merging `2,413` ancient profiles from `genetic-networks` `fefae2d7` (including Poseidon cohorts *Sirak 2026* Colombia and *Feldman 2026* Oceania) onto the `1,243,531`-SNP `2M` autosomal grid achieved `1.00000` concordance across `5/5` overlapping `AADR` control profiles (up to `1,163,642` shared sites).

---

## Module 2 — Global Non-European Diploid ROH / Endogamy Benchmark

Sliding-window diploid ROH (`1.0 cM` window, `0.25 cM` step, `>= 150` SNPs, `het <= 0.015`, merging gaps `<= 0.5 cM`) was computed directly from `2M` `0/1/2` diploid genotypes across all `3,143` non-duplicate modern `.DG` individuals and summarized over the `3,121`-individual unrelated core across `105` strata ([module2_modern_roh_summary.tsv](outputs/module2_modern_roh_summary.tsv), [module2_modern_roh_individuals.tsv](outputs/module2_modern_roh_individuals.tsv)).

- **Calibration against Study 52 Beagle `GP-ROH`:** Every Levant/Arabian calibration group aligns within `2–4 cM` of Study 52's imputed diploid medians: `Mod_Calib_Palestinian` `30.25 cM` (vs `32.6 cM`), `Mod_Calib_Druze` `65.62 cM` (vs `63.5 cM`), `Mod_Calib_BedouinA` `101.75 cM` (vs `106.2 cM`), `Mod_Calib_BedouinB` `134.75 cM` (vs `136.7 cM`), and `Mod_Ref_CEU` `0.00 cM`.
- **Global bottleneck and consanguinity stratification:**
  - `HIGH_FOUNDER_OR_ENDOGAMY` (`median ROH >= 100 cM`): `Surui` (`449.8`), `Karitiana` (`311.0`), `Kusunda` (`265.3`), `Pamiri` (`198.0`), `Kenya_Somali` (`190.0`, `n=1`), `Pima` (`158.0`), `KhomaniSan` (`143.0`), `Dusun` (`129.1`), `Balochi` (`127.8`), `Atayal` (`126.0`, `n=1`), `Kalash` (`109.0`), `Makrani` (`106.3`), plus `BedouinB`/`BedouinA`.
  - `MODERATE_ROH` (`30–100 cM`): `Mixe` (`98.5`), `Piapoco` (`77.0`), `Igorot` (`70.6`), `Papuan` (`58.0`), `Saharawi` (`57.8`), `JuHoan` (`57.6`), `Lahu` (`50.9`), `Yakut` (`48.5`), `Mozabite` (`43.0`), `Brahui` (`39.0`), `STU` (`35.6`), `She` (`35.0`), `Sindhi` (`33.5`), `Hazara` (`33.3`), `Herero` (`31.1`), `Iranian` (`30.6`).
  - `LOW_ROH` (`< 30 cM`): Large pan-regional cohorts including `Miao` (`16.8`), `PJL` (`14.1`), `PUR` (`12.3`), `CLM` (`10.0`), `GIH` (`5.5`), `ITU` (`4.8`), `PEL` (`4.0`), `Mayan` (`4.0`), `CDX` (`2.0`), and `0.0 cM` medians across `LWK`, `YRI`, `ESN`, `GWD`, `MSL`, `CHB`, `CHS`, `JPT`, `KHV`, `BEB`, `MXL`, `ACB`, and `ASW`.

---

## Module 1 — Transversion-Replicated `f4`, `outgroup-f3` & Ancient-Anchored `NNLS`

We evaluated `1,738` outgroup-$f_3$ pairs ([module1_outgroup_f3.tsv](outputs/module1_outgroup_f3.tsv)), `82` pre-registered `5 cM` block-jackknife `f4` contrasts ([module1_f4_contrasts.tsv](outputs/module1_f4_contrasts.tsv)), and `80` `22`-chunk jackknife transversion-only `NNLS` models ([module1_nnls_models.tsv](outputs/module1_nnls_models.tsv)). Study 52's calibration anchors reproduce verbatim: `f4(Mbuti, TellElHesi_Ottoman; Palestinian, BedouinB)` yields `TV Z = +19.75` (Study 52: `+19.7`), and `Syria_Umayyad_715CE` yields `TV Z = +15.95` (Study 52: `+16.2`).

| Corridor | Key Contrast / Model | TV Statistic (`5 cM` BJ / `22`-chunk NNLS) | Interpretation |
|---|---|---|---|
| **A. Africa & Indian Ocean** | `Swahili_Mtwapa_vs_Tanzania` (`GIH` / `Iranian`) | `Z_tv = +25.64` / `+23.39` | Steep north–south Eurasian cline inside coastal Swahili: Kenyan `Mtwapa` (`1250–1740 CE`) models as `24%` Eurasian (`22.9% GIH + 1.3% Iranian`) + `52.8% PastoralN` + `23.1%` Bantu/local, vs Tanzanian Swahili (`83.4%` local Kenyan + `12.7% PastoralN` + `4.0%` Eurasian). |
| **A. Africa & Indian Ocean** | `Swahili_Mtwapa` (`Iranian > BedouinB`, `> GIH`, `BantuKE > YRI`) | `Z_tv = +2.60`, `+2.09`, `+4.93` | Aligns with Persian/Indian Ocean contact over Arabian `BedouinB` and eastern Bantu (`BantuKenya`) over West African `YRI`. |
| **A. Africa & Indian Ocean** | `Makwasinyi_1800CE` (`PastoralN > BantuKE`) & `Makrani` (`LWK > YRI`) | `Z_tv = +9.72`; `Z_tv = +14.11` | Inland Kenyan `Makwasinyi` (`1746–1877 CE`) retains substantial `PastoralN`; Pakistani `Makrani` (`7.5% ± 0.3%` African in NNLS vs `3.3–3.8%` in Balochi/Brahui/Sindhi) strongly favors East African `LWK` over `YRI`. |
| **A. Africa & Indian Ocean** | `Kulubnarti_711_960CE` (`Somali > LWK`, `Dinka > YRI`, `BedouinA > Mozabite`) | `Z_tv = +26.55`, `+12.36`, `+21.93` | Christian Nubian continuity with Cushitic/Nilotic Northeast Africa and Levantine/Arabian rather than Maghrebi admixture. |
| **B. South/Central Asia** | `Swat_Hist_Med` vs `Swat_IA` (`Pathan` symmetry; `BMAC`/`EA`/`Irula`) | `Z_tv = -0.26` (`Pathan`); `-2.18` / `+2.10` / `+2.05` | Strong `Swat_IA → Swat_Historic_Med → Pathan` continuity (`~24–29% BMAC`, `~20–23% Steppe`, `~49–54% Irula/AASI`), with modest post-IA drift away from `BMAC` toward East Asia/AASI. |
| **B. South/Central Asia** | `Roopkund_A_800CE` (`GIH > PJL`, `> ITU`) & `Roopkund_B_1800CE` (`Crete > Iranian`, `> Druze`) | `Z_tv = +7.17`, `+3.19`; `+6.90`, `+6.50` | `Roopkund_A` (`13.8% BMAC + 14.8% Steppe + 69.5% Irula`) closely matches modern `Mod_India_GIH` (`16.1/13.0/68.8%`); `Roopkund_B` aligns with East Mediterranean (`Greek_Crete`/`TSI`); `BEB` carries `14.6% ± 1.7%` Tibetan/EA ancestry vs `2.0%` in `GIH/ITU/STU`. |
| **B. South/Central Asia** | `KazakhKhanate_1750CE` (`Kyrgyz > Hazara`) & `Kyrgyzstan_Med` (`Kyrgyz > Pamiri`) | `Z_tv = +8.72`; `+14.50` | Early Modern Central Asian steppe burials align with modern `Kyrgyz` (`61%` East Eurasian + `18–22%` Steppe + `14–17%` BMAC). |
| **C. SW China, East & SE Asia** | `Huatuyan_1550CE` (`CDX > KHV`), `Dasongshan_1500CE` (`Miao > CDX`) | `Z_tv = +5.88`; `+2.62` (`all +4.81`) | Ming-era Guangxi (`65%` Yellow River + `35%` pre-500 CE Guangxi) favors `CDX` over `KHV`; Ming-era Guizhou (`76%` Yellow River + `24%` Guangxi) mirrors modern `Miao` (`75.4% / 24.3%`). |
| **C. SW China, East & SE Asia** | `Nagabaka_to1808CE` (`Jomon > Kofun`, `JPT > CHB`); `LogCoffin` (`CDX > Cambodian`); `Hanben` (`Ami > CHS`) | `Z_tv = +25.55`, `+28.46`; `+8.77`; `+14.50` | `1808 CE` Miyako Island Okinawa retains `44.7% ± 0.7%` Jomon ancestry (`vs 10.4%` in mainland `JPT`); `Dong Son` favors `KHV > CHS` (`+3.39`); `Yi`/`Naxi`/`Tu` carry `13.9–14.7%` Tibetan ancestry. |
| **D. Americas & Oceania** | `CLM` (`Muisca > Maya/Peru/Taíno/Checua`), `PEL` (`Peru > Muisca/Maya`), `PUR` (`Taíno > Cuba Pre-Ceramic`), `Mayan` (`Chichén Itzá > Mex-Other`) | `Z_tv = +4.30..+5.39`, `+11.08`, `+2.19`, `+12.61` | Admixed Latin American and Caribbean cohorts preserve local pre-contact Indigenous ancestry (`CLM` favors *Sirak 2026* `Muisca` over Pre-Ceramic `Checua` `+3.87` and outside regions `+4.30..+5.39`); `1820 CE` `Catoctin Furnace` (`89.5% Afr + 9.0% Eur + 1.5% Indig`) favors `YRI > Kongo` (`+4.91`). |
| **D. Americas & Oceania** | `PNG_SouthCoast_1430_1900CE` (`Papuan > Nasioi`), `Guam_Latte` (`Ami > Papuan`) | `Z_tv = +17.97`; `+36.24` | `Nebira`/`Eriama` PNG models as `46.2% Hanben + 46.3% Papuan + 7.5% Australian`; `Guam_Latte` is `98.5% ± 0.4%` `Taiwan_Hanben`. |

---

## Modules 3, 3B & 3C — Direct Ancient-to-Modern IBD & ROH-Anchored Haplotype Probing

### Module 3 (`Adaptive Kinship 0.2.0` Regional Screen)
Across `5` regional partitions (`600,897` scorable ancient×modern pairs; `105/121` embedded ancient controls triggered; `0` `Mod_Ref_CEU` false positives; [module3_partition_summary.tsv](outputs/module3_partition_summary.tsv), [module3_diploid_oh_audit.tsv](outputs/module3_diploid_oh_audit.tsv)):
- `0` genome-wide triggers in `A_Africa_IndianOcean` (`97,929` pairs), `B_South_Central_Asia` (`125,550`), `C_East_SE_Asia` (`29,211`), and `D1_Americas_Post1000CE` (`325,765`).
- `12` genome-wide triggers in `D2_Oceania_Post500CE` (`22,442` pairs), all involving `B_Australian-3/4.DG` × `1100 CE` Aboriginal Australians (`MH6`, `MH8`, `PA86`, `WLH4`, `WPAH4`) inside a predominantly Papuan/Austronesian panel (an unrepresented-ancestry artifact). Unthinned diploid opposing-homozygote auditing rejected `12/12` (`in_tv_oh = 3.27%–5.91%`, `status = asymmetric`), leaving `0` supported close-degree genome-wide ancient×modern matches.

### Module 3B (Exhaustive `1400–1900 CE` Sliding-Window OH Scan)
Scanning every post-`1400 CE` high-coverage burial (`385` burials across `200,074` pairs including `192,355` non-European, `7,680` `CEU` negative controls, and `39` Study 52 calibration pairs; `>= 10 cM` sliding windows, `all_OH <= 1.2%`, `TV_OH <= 1.2%`, `mod_het >= 5%`, excluding MHC; [module3b_exhaustive_oh_summary.tsv](outputs/module3b_exhaustive_oh_summary.tsv), [module3b_exhaustive_oh_tracts.tsv](outputs/module3b_exhaustive_oh_tracts.tsv)):
- **`0 / 7,680` `CEU` negative-control false positives** and **`0` hits** in Africa (`31,668` pairs), South/Central Asia (`15,200`), and Oceania (`6,650`).
- **Beringian founder caveat in Americas (`D1`, `124,872` pairs):** `55` `10–12 cM` windows passed (`16` touching `HIGH_FOUNDER_OR_ENDOGAMY` `Karitiana`/`Surui`/`Pima`, plus `39` pan-American pairs linking `1500–1850 CE` Argentina to `PEL`/`Mayan`/`MXL`/`CLM`/`PUR` concentrated in low-recombination/structural intervals such as `chr8p23.1` and `chr16` pericentromeric LD where baseline Americas `out_tv_oh` drops to `4.7–6.5%`), showing why diploid phasing or ROH-anchored empirical global ranking is required in bottlenecked Americas cohorts.
- **Southwest China.** Among 13,965 comparisons, two overlapping 10 cM windows on chromosome 20 stood out. The archived alleles of the woman buried at Huaqiao differed from those of two modern Miao participants at 3 of 399 and 2 of 359 comparable transversions. The [screening table](outputs/module3b_exhaustive_oh_tracts.tsv) uses `PASS_ZERO_OH_TRACT` for a low rate of differences. Both windows contain differences.

### Module 3C. Screening for matches within ancient runs of homozygosity
Within a run of homozygosity (ROH), a person's two chromosome copies are very similar. A single allele sampled from an ancient genome then gives a more consistent picture of either copy than it would in a region where the copies often differ. The initial screen used only sites where the modern copies agreed. [Phase 2](PHASE2.md) examines sites where those copies differ.

We used `hapROH` with the 1000 Genomes reference to identify long runs in the [18-person panel](outputs/module3c_haproh_targets_summary.tsv), including the Study 52 calibration samples. We tested each of the [136 runs of at least 8 cM](outputs/module3c_roh_blocks_audited.tsv) against 3,143 modern genomes after removing technical duplicates. A window needed at least 80 comparable transversions. The mismatch rate had to be at most 1.2% at transversions, at most one fifth of the global median at transversions and at most 1.5% overall. Modern heterozygosity had to reach 4%. The screen excluded the major histocompatibility complex.

Three of the 427,448 comparisons passed. In each interval one person ranked first among 3,143 modern participants and was the only person below the 1.2% transversion cutoff. These are descriptive ranks in a search over many overlapping windows. The [hit table](outputs/module3c_roh_anchored_modern_hits.tsv) records the full intervals. The [local profiles](outputs/module3c_top_hits_2mb_profiles.tsv) also show narrower regions where the counts fall to zero.

| Ancient Burial (Site, Date) | Official `hapROH` Block | Modern Match (`Stratum`, `ROH`) | Hit Interval (`cM` / `Mb`) | `TV OH` (`k/n`) vs Corridor Median | Empirical Global Rank & Controls |
|---|---|---|---|---|---|
| `HuaqiaoNL26.AG` (*Huaqiao Caves*, Lihu Yaozu Town, Guangxi; `1505 CE`, `200.9 cM` ROH) | `chr20:25.57–47.95 cM` (`9.14–22.33 Mb`, **`22.37 cM`**) | **`HGDP01197.DG`** (`Mod_China_Miao`, `LOW_ROH 16.8 cM`, `het 17.9%`) | `27.57–37.57 cM` (`10.05–15.69 Mb`, `10.00 cM`) | `4/375` (`1.07%`; `0/251` across `11–15 Mb`) vs `9.21%` | The three lowest mismatch rates were in the Miao sample. |
| `HuaqiaoNL26.AG` (same `22.37 cM` `chr20` ROH block) | `chr20:25.57–47.95 cM` (`9.14–22.33 Mb`, **`22.37 cM`**) | **`HGDP01196.DG`** (`Mod_China_Miao`, `LOW_ROH 16.8 cM`, `het 16.0%`) | `35.57–45.57 cM` (`15.07–19.88 Mb`, `10.00 cM`) | `3/374` (`0.80%`; `1/337 = 0.30%` on `15.6–19.9 Mb`, `0/298` on `16–20 Mb`) vs `7.58%` | The second lowest rate was 3.29% in the Dai sample. The two Miao windows overlap by 2 cM. |
| `EPS001.AG` (*Sambaqui do Limão*, associated with Tupiguarani pottery, Espírito Santo, Brazil; `1491 CE`, `565.9 cM` ROH) | `chr8:77.71–105.94 cM` (`59.70–95.04 Mb`, `28.23 cM`) | **`HGDP00868.DG`** (`Mod_Mexico_Mayan`, `LOW_ROH 4.0 cM`, `het 13.2%`) | `93.71–101.71 cM` (`75.16–88.19 Mb`, `8.00 cM`) | `1/426` (`0.23%`) vs `6.82%` | The eight lowest rates were in participants from the Americas. The age of this similarity remains open. |

---

## Module 4 — Tree-Projected Y-DNA Continuity (`Yleaf YFull 14`)

Projecting `643` non-European modern `.DG` Y calls against `5,290` ancient Y calls in `genetic-networks` `fefae2d7` (`trees.tsv` + `lineages.jsonl` + `y_crosswalk.tsv`; [module4_ydna_corridor_summary.tsv](outputs/module4_ydna_corridor_summary.tsv), [module4_ydna_ancient_modern.tsv](outputs/module4_ydna_ancient_modern.tsv)) yields `422` ancient-to-modern continuity records (`102` exact same-corridor terminal matches; `632` same-corridor direct descendant links at `depth > 4`):

- **Corridor A (`99` modern / `75` ancient projected, `7` exact, `26` descendant):** `HYR002.AG` (`-320 CE` Hyrax Hill Kenya, `E-Y17344`, depth `26` → `Mod_Kenya_LWK:2`); `I8802.AG` (`939 CE` Kenya, `E-Y27258`, depth `25` → `Mod_Kenya_LWK:1`); `NGO001.AG` (`1751 CE` DRC, `E-M191`, depth `25` → `ESN:2, LWK:1, ACB:1, YRI:1`); `KIN002.AG` (`1749 CE` Kindoki DRC) and `I13872.AG` (`1800 CE` Makwasinyi Kenya, `E-M4232`, depth `22` → `YRI:2`).
- **Corridor B (`110` modern / `241` ancient projected, `31` exact, `68` descendant):** `I8245.AG` (`-247 CE` Swat, `R-Y28600`, depth `38` → `Mod_India_ITU:1`); `I12462.AG` (`-900 CE` Swat, `R-Y1334`, depth `34` → `10` South Asians across `PJL/ITU/GIH/STU/BEB`); `I12968.AG` (`-900 CE` Swat, `R-Y8763`, depth `30` → `Mod_India_Irula:1`); `I3406.AG` (`934 CE` `Roopkund_A`, `J-Y9346`, depth `28` → `PJL:2, GIH:1`); `I1805.AG` (`1568 CE` Pakistan, `R-Z93`, depth `30`).
- **Corridor C (`126` modern / `144` ancient projected, `29` exact, `82` descendant):** `QLSZ3.AG` (`-325 CE` Tibet, `O-CTS5308`, depth `30` → `CHB:1`); `YPN009.SG` (`325 CE` *Log Coffin* Thailand) + `C3447_C5186.AG` (`-34 CE` Tibet, `O-CTS4658`, depth `29` → `Mod_Myanmar_Burmese:1`); `BalongKD10.AG` (`461 CE` Guangxi) + `I2731.AG` (`-1734 CE` Vietnam, `O-M1283`, depth `26` → `Mod_Vietnam_KHV:1`); `C3428.AG` (`1309 CE` Tibet, `O-M1706`, depth `25` → `JPT:5, CHB:4, CHS:4, CDX:1`).
- **Corridor D (`180` modern / `666` ancient projected, `35` exact, `456` descendant):** `I1400.AG` (`1345 CE` Machu Picchu), `I2537.AG` (`1305 CE` Pica Ocho Chile), and `TW008.SG` (`929 CE` Tiwanaku Bolivia) all share `Q-Z5910` (depth `33`) with `4` living `Mod_Peru_PEL` men; `I42319.TW` (`1250 CE` Argentina) + `YCH012.AG` (`990 CE` Mexico) share `Q-Z19432` (depth `30`) with `3` `PEL` men; `I8096.AG` (`1825 CE` Catoctin Furnace, `R-L21`, depth `37`) records European paternal admixture inside an enslaved African American burial.

---

## Reproducibility and provenance

- **Input checksums:** Tracked in [outputs/inputs.tsv](outputs/inputs.tsv) (`AADR v66.p1` `doi:10.7910/DVN/FFIDCW` + `genetic-networks` `fefae2d7`).
- **Scripts:** [run_modules_0_1_2_4.py](run_modules_0_1_2_4.py), [run_module4_ydna.py](run_module4_ydna.py), [run_module3_ancient_modern_ibd.py](run_module3_ancient_modern_ibd.py), [run_module3b_recent_exhaustive_oh.py](run_module3b_recent_exhaustive_oh.py), [run_module3c_roh_anchored_probes.py](run_module3c_roh_anchored_probes.py), [run_module3c_followup_profiles.py](run_module3c_followup_profiles.py), [make_figure.py](make_figure.py).
- **Offline verification:** Run `python3 70_non_european_mesoscale/verify.py`.
- [Phase 2 methods, public alignment sources and reproduction commands](PHASE2.md) cover Huaqiao, Huatuyan and Sambaqui do Limão. The [source table](outputs/p2_sources.tsv) gives the nine nuclear accessions. No additional regional alignments enter these tests.
