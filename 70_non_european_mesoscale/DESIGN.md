# Study 70 — Non-European Ancient-to-Modern Mesoscale Continuity, Endogamy Trajectories, Uniparental Lineages & Direct IBD Screening (`70_non_european_mesoscale`)

## 1. Scientific Scope & Rationale

Within `genetic-networks` release `fefae2d7` (`43` primary panels, `11` evidence layers, `13,955` historical profiles, `670` directed `parent_child` arms), systematic ancient-to-modern mesoscale continuity work has focused on West Eurasia (the medieval Jewish network and Study 52's Levant–Palestinian–Arabian transect). Meanwhile, our expanded non-European panels contain hundreds of post-`500 CE` through `1890 CE` burials alongside **`~2,770` high-coverage (`>= 500k` SNPs, `Pass`) public non-European modern diploid `.DG` genomes** already present in `AADR v66.p1` `2M.geno.zst` (plus `1,417` modern Y-DNA terminal haplogroup calls).

Study 70 performs a **100% zero-download (`0 GB`), on-disk Phase 1** mesoscale ancient-to-modern synthesis across four understudied non-European corridors:

| Corridor | Ancient Panels & Key Historical Strata (`fefae2d7`) | Modern `.DG` Comparators (`AADR v66.p1`) | Core Questions |
|---|---|---|---|
| **A. Africa & Indian Ocean Swahili Coast** | `swahili_coast` (`Mtwapa` `1250–1740 CE`, `Makwasinyi` `1746–1877 CE`, `Manda`, `Songo Mnara`), `nubia_kulubnarti` (`711–960 CE`), `sub_saharan_africa` (`Kindoki` DRC `1743–1810 CE`, `Rupert's Valley` St. Helena `1890 CE`, `Shum Laka`, Kenya PN/IA, Southern African forager/Bantu) | Kenya (`LWK`, `BantuKenya`, `Luhya`, `Luo`, `Masai`, `Kenya_Somali`), West/Central/South Africa (`YRI`, `ESN`, `GWD`, `MSL`, `Mandenka`, `Biaka`, `Mbuti`, `Kongo`, `Ju_hoan_North`, `BantuSA`, `Herero`, `Khomani_San`, `Mozabite`), Indian Ocean (`Makrani`, `Balochi`, `Brahui`, `Iranian`, `BedouinA/B`, `GIH`, `PJL`) | Swahili Afro-Persian-Indian continuity vs. inland Kenya (`Makwasinyi`), Kingdom of Kongo (`Kindoki`), liberated Africans (`St. Helena`), Nubia (`Kulubnarti`), Makrani East-vs-West African polarity, and `1743–1890 CE` direct IBD |
| **B. South Asia, Himalayas & Central Asia** | `south_asia_himalayas` (`Swat_IA` vs. Medieval `Udegram`/`Barikot` `0–1345 CE`, `Roopkund_A` `722–1000 CE`, `Roopkund_B` `1650–1826 CE`, Nepal `Chokhopani`/`Mebrak`/`Samdzong`), `central_asia_bmac_steppe` (`BMAC/Oxus`, `Saka/Wusun/Kangju`, Early Modern `Kuygenzhar` `1706–1798 CE`, `Turasu` `1099–1811 CE`, `Olon-Dov`) | Pakistan (`PJL`, `Punjabi`, `Pathan`, `Kalash`, `Burusho`, `Balochi`, `Brahui`, `Makrani`, `Sindhi`, `Hazara`), India/Bangladesh/Sri Lanka (`GIH`, `ITU`, `STU`, `BEB`, `Irula`, `Brahmin`), Central Asia / East Med (`Tajik_Pamiri`, `Kyrgyz`, `Iranian`, `Greek_Crete`, `TSI`) | `BMAC → Swat_IA → Swat_Medieval → Modern` trajectory; exact subcontinent placement of `Roopkund_A` and East Med placement of `Roopkund_B`; Early Modern Kazakh/Kyrgyz continuity (`Kuygenzhar`/`Turasu`) & direct IBD |
| **C. SW China, Tibet, East Asia & Mainland SE Asia** | `east_asia_tibet_sw` (`Longsangquduo`/`Latuotanggu` Tibet `1027–1325 CE`, `Qulongsazha`, `Huatuyan` Guangxi `1517–1572 CE`, `Dasongshan` Guizhou `1500 CE`, `Dadunzi` Yunnan to `1805 CE`), `dulan` (`642–820 CE`), `east_asia_plains_ne_jp_kr` (`Yellow River`, `Xingfulindai` `1100 CE`, `Jomon`/`Kofun`, `Nagabaka` Okinawa to `1808 CE`), `mainland_se_asia` (`Log Coffin`, Vietnam), `Taiwan Blihun/Hanben` (`93–715 CE`) | `27` ethnic `.DG` groups: `CHB`, `CHS`, `Han`, `CDX`, `Dai`, `Miao`, `She`, `Tujia`, `Yi`, `Naxi`, `China_Lahu`, `Tu`, `Uyghur`, `Mongola`, `Xibo`, `Daur`, `Hezhen`, `Oroqen`, `JPT`, `Japanese`, `KHV`, `Kinh_Vietnamese`, `Cambodian`, `Thai`, `Burmese`, `Ami`, `Atayal` | Fine-scale ethnic continuity from `1500–1808 CE` Guangxi/Guizhou/Yunnan/Tibet/Okinawa & `Log Coffin` Thailand across `27` living East/SE Asian populations + direct `1500–1823 CE` IBD |
| **D. Indigenous Americas & Remote Oceania** | `americas` (`Nueva Esperanza`/`Tibanica` Muisca Colombia `0–1450 CE` incl. *Sirak 2026*, `Checua`, `Chichén Itzá` Maya `623–1092 CE`, `Central/South Mexico`, `Peru Andes`, `La Caleta`/`Canimar Abajo` Caribbean `649–1486 CE`, `Brazil`, `Catoctin Furnace` `1812–1825 CE`), `oceania_isea`/`oceania_australia_ext`/`pacific` (`Nebira` PNG `1430–1740 CE`, `Sigatoka` Fiji, `Blihun/Hanben` Taiwan, `Guam/Saipan` `1242–1632 CE`, `Vanuatu`) | `PEL`, `Quechua`, `CLM`, `Piapoco`, `MXL`, `Mayan`, `Pima`, `Mixe`, `Nahua`, `Mexico_Zapotec`, `PUR`, `Karitiana`, `Surui`, `ACB`, `ASW`, `Papuan`, `Nasioi`, `Ami`, `Atayal`, `Igorot`, `Dusun`, `Australian`, `Maori` (+ `IBS`, `YRI` anchors) | Regional Indigenous ancestry specificity inside admixed `CLM`, `PEL`, `MXL`, `PUR` (`f4` local vs. non-local Indigenous anchors); `Catoctin Furnace` African origin polarity; `Nebira` PNG / `Hanben` Taiwan continuity; founder-calibrated direct IBD |

---

## 2. Pre-Registered Modules, Controls & Guardrails

### Module 0 — Modern `.DG` QC, Technical-Duplicate & Close-Kin Deduplication Gate
1. Include public `AADR v66.p1` modern `.DG` genomes (`Date mean in BP = 0`, `ASSESSMENT = Pass`, `>= 500,000` autosomal `1240k` SNPs, present in `2M.geno.zst`).
2. Within every modern group (and across overlapping country/consortium groups such as `SGDP` vs. `HGDP`/`1000G`), compute pairwise autosomal diploid IBS/concordance across `100k` transversions:
   - Drop cross-consortium **technical replicates** (`conc >= 0.990`, e.g., `SGDP = HGDP` duplicates as found in Study 52 `S_BedouinB-1/2`).
   - Identify within-group **close biological kin pairs** (`p0` / `IBS0` below empirical within-population threshold, or `KING phi >= 0.0625`), constructing a greedy maximum **unrelated core** per modern population for all population allele-frequency statistics (`f3`, `f4`, `NNLS`, ROH summaries) while preserving all non-duplicate modern individuals for direct ancient-to-modern kinship/IBD scanning.

### Module 1 — Transversion-Replicated `5 cM` Block-Jackknife `outgroup-f3`, `f4` & Ancient-Anchored `NNLS`
1. Stream all selected `AADR v66.p1` modern and ancient genomes once from read-only `2M.geno.zst` (`1,243,531` autosomal SNPs; `~255k` strict transversions). For non-AADR Poseidon cohorts in Corridor D (*Sirak 2026* Colombia `Tibanica`/`Nueva Esperanza`, *Feldman 2026* Oceania), merge cleanly from read-only `public-13706.npz` mapped to the exact `2M` SNP grid (`~711k` shared sites, verified via overlapping AADR allele concordance `>= 0.999`).
2. Compute both **all-SNP** and **transversion-only (`tv`)** weighted `5 cM` block-jackknife statistics:
   - **Outgroup-$f_3$:** `f3(Outgroup; Modern_Unrel, Ancient_Stratum)` using `Mbuti` for Corridors B/C/D and `Chimp`/deep `Ju_hoan_North` (plus `Mbuti` / `Han` symmetry checks) for Corridor A.
   - **Hypothesis-driven $f_4$ symmetry contrasts** (pre-registered per corridor: Swahili/Makrani/Kindoki/St. Helena/Kulubnarti; Swat IA→Med, `Roopkund_A`/`B`, Early Modern Steppe; `Huatuyan`/`Dasongshan`/`Nagabaka`/`Log Coffin`/Tibet; Latin American & Caribbean local-vs-non-local Indigenous specificity, `Catoctin Furnace`, `Nebira`/`Hanben`).
   - **Ancient-anchored constrained `NNLS`** (`22`-chunk jackknife SEs, transversion-only primary) decomposing every modern stratum (and selected individual ancient strata) into biologically interpretable regional sources.
3. **Positive controls:** Include Study 52's `Mod_Palestinian`, `Mod_BedouinB`, and `Mod_Druze` calibration check (`Mod_BedouinB` vs `Mod_Palestinian` on `Umayyad/Tell el-Hesi`, and `ROH` medians) to verify metric reproducibility.

### Module 2 — Global Non-European Diploid ROH / Endogamy Benchmark
1. Directly from diploid `0/1/2` `2M` genotypes across all unrelated non-European modern `.DG` genomes (plus Study 52 calibration groups `Mod_Palestinian`, `Mod_Druze`, `Mod_BedouinA`, `Mod_BedouinB`, `Mod_CEU`), call diploid runs of homozygosity (`>= 4 cM`, `>= 8 cM`, `>= 12 cM`, `>= 20 cM`) using sliding genetic-map windows (`1.0 cM` step `0.25 cM`, `>= 150` called SNPs/window, heterozygous fraction `<= 0.015`, merging adjacent gaps `<= 0.5 cM`).
2. Validate calibration directly against Study 52's diploid `GP-ROH` medians (`Mod_Palestinian ≈ 32.6 cM`, `Mod_Druze ≈ 63.5 cM`, `Mod_BedouinA ≈ 106.2 cM`, `Mod_BedouinB ≈ 136.7 cM`, `Mod_CEU ≈ 5–15 cM`).
3. Classify every modern group by endogamy/bottleneck tier (`LOW_ROH < 30 cM`, `MODERATE_ROH 30–100 cM`, `HIGH_FOUNDER_OR_ENDOGAMY >= 100 cM`) to guard Module 3 against small-deme founder IBD mirages.

### Module 3 — Direct Ancient-to-Modern `Adaptive Kinship 0.4.0` + Local-Peer `4`-Way pHMM IBD Screen
1. Within each of the 4 corridors, assemble a unified regional cohort pairing **all post-`500 CE` ancient burials (`>= 100,000` autosomal SNPs; prioritizing `1200–1890 CE`)** with **all deduplicated regional modern `.DG` genomes** plus embedded **ancient within-panel positive controls** (`>= 5` verified `genetic-networks` `12 cM` pairs per corridor) and **cross-continental negative controls** (`10` `Mod_CEU` / out-of-region `.DG` genomes).
2. Run `Adaptive Kinship 0.4.0` (`regional_fit` / `screen` + `stability`, `OPENBLAS_NUM_THREADS=16 OMP_NUM_THREADS=16` on `geekom`, `nice -n 15`) per corridor (`all` SNPs + transversion verification) to surface any ancient × modern pair with elevated genome-wide sharing (`trigger == 1` or top `z_tv >= 4.0` & `ratio_tv <= 0.97` with `>= 50k` shared SNPs).
3. Run targeted **local ancestry-matched peer `4`-way pHMM + `6`-class substitution balance + `22`-chromosome LOCO + `Genetic Kinship`** (`stage2_validate.py`) on every candidate ancient × modern pair passing the prescreen, strictly enforcing:
   - `0` cross-continental negative control false positives (`>= 12 cM` zero-null `4`-way).
   - Founder-ROH calibration: any pair touching a `HIGH_FOUNDER_OR_ENDOGAMY` modern group (`median ROH >= 100 cM`, e.g., `Karitiana`, `Surui`, `Pima`, `Papuan`, `Nasioi`, `Kalash`, `Ju_hoan_North`, `Mbuti`, `Biaka`) is explicitly benchmarked against the empirical modern×modern and cross-site ancient×modern sharing distribution of that isolate before attributing shared tracts to recent genealogical kinship vs. shared ancestral bottleneck.

### Module 4 — Tree-Projected Y-DNA Ancient-to-Modern Continuity
1. Project all `1,417` modern `.DG` `YFull` terminal haplogroup strings from `AADR v66.p1` onto `genetic-networks` `fefae2d7`'s `Yleaf YFull 14` reference tree (`trees.tsv`) alongside all `5,270` projected ancient Y calls.
2. Quantify exact-branch and direct ancestor–descendant Y continuity within each of the 4 non-European corridors, flagging exact terminal matches (`<= 1,500 yr` and deeper clades) and auditing whether any exact-Y ancient×modern pair shows elevated autosomal sharing in Module 3.

---

## 3. Compute, Disk & Approval Bounds

- **Phase 1 (on-disk, pre-approved):**
  - Network download: **`0 GB`** (uses read-only `2M.geno.zst`, `PUB.anno`, `PUB.snp`, `PUB.ind`, `public-13706.npz`, and `genetic-networks/releases/fefae2d7` already on `geekom`).
  - Temp disk: **`< 1.0 GB`** (compact regional `.npz` working caches in `~/adna-cross-site-kinship/70_non_european_mesoscale/work/`).
  - Wall-clock on `geekom`: `~2 min` for Module 0 + Module 1 + Module 2 + Module 4 (`16`-thread NumPy/OpenBLAS streaming `2M.geno.zst` once), plus `~6–10 min` for Module 3 (`4` regional `Adaptive Kinship 0.4.0` screens + targeted `stage2_validate.py` on candidates). Total `< 15 min`.
- **Phase 2 (optional raw-BAM diploid `GLIMPSE2`/`ancIBD` follow-up):** Out of scope for Phase 1. If Module 3 surfaces concrete non-founder ancient-to-modern leads or pivotal `1500–1890 CE` burials warranting `4–8+ cM` diploid phasing, we will query ENA/AWS S3 run sizes and ask for explicit approval before downloading any sequencing reads.

## Phase 2. Can a single chromosome copy account for each of the three Phase 1 matches?

The primary comparisons freeze the three intervals in
[the original hit table](outputs/module3c_roh_anchored_modern_hits.tsv).
Use their recorded genetic coordinates on the Phase 1 map for discovery
checks and the reported physical endpoints on GRCh37 for comparisons
between maps. The two 10 cM Huaqiao intervals overlap by 2 cM. Neither
the overlap nor a change in best match identifies a crossover. The Brazilian
interval is 8 cM. All three were selected on low opposing homozygosity.
Reusing the same people's reads is a check on the measurement. It supplies
no independent replication of the selection or a date for shared ancestry.

### Samples and controls

* Use the individually identified nuclear alignments of Huaqiao NL26,
  Huatuyan NL02, NL06, NL11, NL17, NL18, NL19, NL21 and Sambaqui do Limão
  EPS001. Check published size and MD5, record SHA-256, verify GRCh37,
  check archive identifiers against distinct Study 64 and 50 master IDs,
  and compare each file with its own and the other eight archived profiles
  using directly covered transversions. Show the neighboring burials
  separately. Several are relatives. Each is a comparator, never an
  independent vote. NL18 has overlapping parental homozygosity.
* Retain only Phase 1 unrelated core members in the Miao, Dai (HGDP),
  She, Tujia, Han (HGDP), Lahu, Yi, Naxi, Maya, Pima, Karitiana, Suruí,
  Piapoco, Mixe, Nahua, Zapotec and Quechua strata. Use the first ten
  Sardinians and ten Yoruba (HGDP) by identifier as distant controls.
  Check disjointness with the 1000 Genomes reference. Add HGDP00623
  and the Study 52 Tell el-Hesi I11095 checkpoint as a positive control
  for recovery of the chromosome 13 tract spanning 74.11–99.32 Mb.
  Require an overlapping call of at least 12 cM before interpreting
  genome-wide absence. Audit typed-site preservation (at least 99.5%).
* Use Study 52's Beagle workflow for moderns, without ancient genotypes.
  For a second phase estimate on chromosomes 8 and 20, use directly typed
  genotypes from the larger Phase 1 unrelated core without a reference
  panel. Keep sites with matching positions and alleles. Allow either
  whole-copy orientation. Compare each modern copy with the ancient calls
  at typed heterozygotes, including a separate transversion comparison.
  A switch of favored copy within a tract can also be phasing error.

### Tests and decisions

1. Before imputation, mask seven terminal bases on untreated libraries
   and at least two on others (seven for appreciable residual damage).
   Exclude duplicate, secondary, supplementary and low mapping quality
   reads. Use mapping and base qualities of at least 30 for direct counts.
   Compare the observed ancient alleles with each modern copy on the
   full interval, in 1 Mb bins and in flanks. Use one observation per
   site (a majority, excluding ties). Report mismatches at transversions
   using both modern homozygotes and informative heterozygotes separately.
   Compare the same interval against regional peers. Examine each of the
   seven Huatuyan burials against both Miao participants at the same loci.
   Sparse or heterozygous neighbors cannot be excluded by a single
   discordant read.
2. Impute the two focal individuals, one genome at a time, with GLIMPSE2
   and the 1000 Genomes Phase 3 reference. Only interpret short segments
   when at least 65% of called sites have genotype probability at least
   0.99 and high-confidence homozygotes agree with the archived
   transversions at least 99% of the time. Report missingness. Direct
   counts remain primary in the event of reference bias.
3. Scan all 22 autosomes with ancIBD for both focal people against the
   modern panel. Tabulate calls from 4 cM, flag density below 220 sites
   per cM, and prioritize calls of at least 8 cM. Examine opposing
   homozygotes at probability 0.99 and raw transversion support inside
   and outside each candidate. Use genomic controls and regional ranks.
   Outside the ancient homozygous regions, heterozygosity can mask real
   sharing. Analyze overlapping calls once per pair and locus.
4. For a fixed candidate, require at least 80 directly compared modern
   homozygous transversions and 20 heterozygous transversions, at most
   1.5% opposite homozygotes and at most 5% mismatches to one fixed
   modern copy at heterozygous transversions in both phase estimates
   for strong raw support. Require agreement in direction on all SNPs.
   Report separately whether an eligible ancIBD call covers at least
   half the candidate. Show partial support, phase instability and
   failure to meet coverage separately. No threshold establishes a
   pedigree, ethnicity, travel route, founder date or exact recombination
   boundary. No kinship registry changes are part of these tests.

The sequencing follow-up uses raw and phased evidence. The Phase 1
population and Adaptive Kinship screens remain fixed. Track new scripts,
tables, plots and checks separately. Keep compact per-sample likelihood,
genotype and pileup checkpoints with input identities for reuse.

