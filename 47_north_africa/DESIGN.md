# Study 47 Pre-Registration: North Africa, Canary Islands Amazigh & Medieval Christian Nubia (`47_north_africa`)

**Directory:** `47_north_africa/`
**Date frozen:** `2026-12-23` (prior to autosomal scoring)
**Public genotype archive:** `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`, read-only `2M` matrix)
**Registry ownership pin:** `genetic-networks` immutable 19-panel release `cd1cc150202b1515f8860c976a29541755f3b283436b996a08c0a5ac684f043a`
**Toolkit pin:** `Genetic Network Discovery` (`0637720`)

---

## 1. Motivation & Two-Substudy Design

Across the `19`-panel `6,088`-profile `genetic-networks` release, African representation was limited to `45` coastal Punic/Roman Tunisian and Algerian burials (`punic_greek_med`, `roman_anatolia`, `mediterranean`), `2` Egyptian burials (`Abusir el-Meleq`, `Nuwayrat`), and `2` Canary Islands comparators. Public `AADR v66.p1` contains zero Iron Age, Roman, or Medieval Moroccan genomes and zero Libyan genomes (*Salem et al. Nature 2025* Takarkori remains outside AADR `v66.p1`), leaving two clearly bounded, disjoint African cohorts ready for immediate kinship screening and portable panel construction:

### Substudy 47A — Maghreb Prehistory & Pre-Hispanic Canary Islands Amazigh (`47_north_africa/maghreb_canaries/`)
1. **Focal cohort (`~48` unowned ancient profiles, `>= 10,000` autosomal 1240k SNPs, `Pass` / `PROVISIONAL_PASS`, non-damage-restricted primary assay per `Master ID`, disjoint from all `19` regional panels and active `jewish` roots/arms):**
   - All ancient **Morocco** burials (`Taforalt Cave` Epipaleolithic and Moroccan Neolithic caves: *van de Loosdrecht 2018*, *Fregel 2018*, *Simões 2023*),
   - All unowned ancient **Canary Islands** Amazigh (Guanche) burials (`335–1413 CE`, *Serrano et al. Nat Commun 2023* [`PROVISIONAL_PASS`, coded under `Spain` / `..` in AADR] plus *Rodríguez-Varela et al. Curr Biol 2017*),
   - All unowned prehistoric **Tunisia** and **Algeria** burials (`<= 950 BCE`, *Lipson et al. Nature 2025*: `Dukanet el Ketif`, `Djebba`, `Hergla`, `Afalou`), keeping a clean chronological boundary against `punic_greek_med` (`950–201 BCE`).
2. **Read-only anchors & background:**
   - `maghreb_seam_anchor`: Owned Punic/Roman `Tunisia` and `Algeria` burials (`>= 50,000` SNPs, `punic_greek_med` / `roman_anatolia` / `mediterranean`).
   - `ref_bg`: `30` high-coverage UDG-treated `Pass` unrelated West Mediterranean (`Spain`, `Portugal`, `Italy`, `>= 300,000` SNPs) burials spanning Neolithic through Roman periods to orient indigenous Maghreb vs. European farmer/Mediterranean ancestry axes.
3. **Untreated-library (`ds.minus` / `ss.minus`) safeguard:** Because all Moroccan and Canary Islands libraries in `AADR v66.p1` are untreated (`ds.minus` or `ss.minus`), every triggered or scoped pair must replicate on transversions (`ratio_tv <= 0.95`, `z_tv >= 2.0`), pass `6`-class substitution symmetry (`both_alleles`), and be evaluated against UDG-treated Maghreb/Mediterranean references plus pair-specific nearest-ancestry checks.

### Substudy 47B — Medieval Christian Nubia: Kulubnarti, Sudan (`47_north_africa/nubia_kulubnarti/`)
1. **Focal cohort (`65` unowned `Pass` ancient profiles, all UDG-treated, `711–960 CE`, `>= 10,000` SNPs):**
   - All `Sirak et al. Nat Commun 2021` Christian-period Nubian burials across the island cemetery `Kulubnarti 21-S-46` (`39`) and mainland cemetery `Kulubnarti 21-R-2` (`26`), including `22` archive-annotated family relationships as built-in empirical controls.
2. **Read-only anchors & background:**
   - `nile_anchor`: Owned ancient `Egypt` burials (`Abusir el-Meleq`, `Nuwayrat`).
   - `ref_bg`: `40` high-coverage UDG-treated `Pass` unrelated genomes split `20` ancient East Africa (`Kenya`, `Tanzania`, `Ethiopia`, `>= 100,000` SNPs) + `20` ancient Levant/Near East (`Lebanon`, `Israel`, `Jordan`, `Iran`, `>= 300,000` SNPs) spanning both sides of the Nubian admixture cline.

---

## 2. Pre-Registered Screening, Validation & Export Rules (Shared Across 47A & 47B)

1. **22-autosome duplicate-skeleton guard (`outputs/identity.tsv`):** Flag any pair with `< 22` observed autosomes, `max_chr_ratio <= 0.65`, or (`median_chr_ratio <= 0.58` and `>= 20/22` autosomes `<= 0.65`) as `hold` before kinship interpretation.
2. **Primary adaptive screen (`03_adaptive_kinship`):** Full all-pairs 3-fold `cross_fit` + `regional_fit` (`r <= 0.95`, `z >= 4.43`, `z_tv >= 2.0`), paired with `20`-seed forward and reverse stability (`schedule_replay`) across all triggers, all archive controls, and relaxed cross-site/cross-cemetery/cross-publication leads (`z >= 3.5`, `z_tv >= 2.0`).
3. **Pseudo-haploidized Stage-2 multi-method validation:** Decode all single-allele and pseudo-haploidized diploid `.SG` genomes (fixed seed `2026` on heterozygous calls so no shotgun burial is silently dropped) through ungated 4-way pHMM (`>= 12 cM`), `pedigree_model` (`all_c10` / `tv_c6`), `Genetic Kinship` pairwise degree ladder (`all` & `tv`), 22-chromosome LOCO jackknife, `6`-class substitution audit (genome-wide and inside `common_4way` tracts), nearest-ancestry peer sensitivity checks on cross-site leads, and 152-history unordered trios (`fit_unordered_trio`).
4. **Standalone panel export:** Export disjoint `focal` profiles to `outputs/panel.jsonl` (`min_cm="4"`, schema 1, `12 cM` reproducible links passing `both_alleles_excess == 1`, `date_gap <= 100 yr`, `all_obs < all_exp`, `tv_obs < tv_exp`, and non-held) plus `outputs/evidence.jsonl` and `outputs/clusters.tsv`, preserving `jewish.jsonl` `review` fields on any passive `jewish`-only comparator.
5. **Novelty & Stage 3 rule:** Check every unannotated cross-site or cross-cemetery hit against duplicate-skeleton criteria, `AADR` `Family relations`, and source publications (`Fregel 2018`, `Simões 2023`, `Serrano 2023`, `Sirak 2021`) before claiming novelty; flag moderate cross-site hits for optional Stage 3 review rather than downloading raw BAMs automatically.
