# Study 17 Pre-Registration: Swahili Coast & Post-0 CE East Africa (`17_east_africa/swahili_coast`)

**Directory:** `17_east_africa/swahili_coast/`
**Date frozen:** `2026-12-24` (prior to autosomal scoring)
**Public genotype archive:** `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`, read-only `2M` matrix)
**Registry ownership pin:** `genetic-networks` immutable 26-panel release `d149e9c352d16064bcd1be39a5c7b49091a1bb405d7d447d692cfa22ad037003`
**Toolkit pin:** `Genetic Network Discovery` (`0f04e5c`)

---

## 1. Scientific Motivation & Mtwapa Concentration Guard

Across the `26`-panel `8,104`-profile `genetic-networks` release, every post-0 CE `Pass` cohort across the Levant, Arabia, Egypt, Maghreb, and Nubia is already represented except the medieval Swahili Coast and post-0 CE East Africa (`Kenya` and `Tanzania`). As framed in [`README.md`](README.md), the core methodological question is whether genuine recent kinship between coastal Swahili towns (`Mtwapa`, `Manda`, `Faza`, `Kilwa`, `Songo Mnara`, `Lindi`, `Zanzibar`, `Pemba`) and inland Kenyan/Tanzanian sites (`Makwasinyi`, Rift Valley, Western Kenya) can be separated cleanly from:
1. Broadly shared Afro-Persian-Indian coastal admixture along the Indian Ocean corridor (*Brielle et al. Nature 2023*), and
2. Heavy sampling concentration at `Mtwapa` (`~40%` of post-0 CE coastal profiles), which could pull global PCA/SVD axes toward Mtwapa family structure and distort expected sharing among smaller coastal towns.

---

## 2. Pre-Registered Cohort Inclusion, Anchors & Background

1. **Focal cohort (`swahili_coast`, unowned `Pass` / `PROVISIONAL_PASS` post-0 CE Kenya + Tanzania profiles):**
   - Political entity in `{Kenya, Tanzania}`, `Date mean <= 1950 BP` (`> 50 BP`, excluding modern), `>= 10,000` autosomal `1240K` SNPs, `Assessment` in `{Pass, PROVISIONAL_PASS}`, non-damage-restricted primary assay per `Individual ID` (keeping the highest-SNP `Pass` assay where technical replicates exist, e.g., `I0589.AG` over `I0589.SG` and `I1048.AG` over `I1048.SG`), disjoint from all `26` existing regional panels and active `jewish` roots/arms.
   - Excludes AADR `Questionable` / `CRITICAL` / `PROVISIONAL_CRITICAL` / `PROVISIONAL_QUESTIONABLE` rows (including contaminated Brielle et al. relatives `I19394.AG`, `I19419.AG`, `I19549.AG`, `I19398.AG`, `I17403.AG`), damage-restricted libraries (`I19398_d.AG`), and `< 10,000`-SNP burials, logging every exclusion in `outputs/excluded.tsv`.
2. **Read-only Indian Ocean / Red Sea seam anchors (`indian_ocean_anchor`):**
   - Owned high-coverage burials from `middle_east` (`Yemen` Soqotra plus `Iran` `>= 100,000` SNPs, up to `20`) and `nubia_kulubnarti` (`Sudan` `>= 200,000` SNPs, up to `15`) to check for any cross-panel Indian Ocean / Northeast African kinship seam and orient the West Asian / Northeast African poles.
3. **Admixture-spanning background references (`ref_bg`):**
   - Unrelated UDG-treated `Pass` pre-0 CE East African burials (`Kenya`, `Tanzania`, `Ethiopia`, `>= 50,000` SNPs, up to `35`) PLUS unrelated UDG-treated `Pass` ancient Iranian / South Asian (`Iran`, `Pakistan`, `>= 200,000` SNPs, up to `20`) references so both African and West/South Asian poles of Swahili coastal ancestry are represented in the adaptive background fit.

---

## 3. Pre-Registered Screening, Sensitivity & Export Rules

1. **22-autosome duplicate-skeleton guard (`outputs/identity.tsv`):** Flag any pair with `< 22` observed autosomes, `max_chr_ratio <= 0.65`, or (`median_chr_ratio <= 0.58` and `>= 20/22` autosomes `<= 0.65`) as `hold`.
2. **Primary adaptive screen (`03_adaptive_kinship`):** Full all-pairs 3-fold `cross_fit` + `regional_fit` (`r <= 0.95`, `z >= 4.43`, `z_tv >= 2.0`), paired with `20`-seed forward and reverse stability (`schedule_replay`) across all triggers, all archive controls, and relaxed cross-site/cross-publication leads (`z >= 3.5`, `z_tv >= 2.0`).
3. **Mtwapa-balanced sensitivity audit (`outputs/mtwapa_sensitivity.tsv`):** Re-run the adaptive background fit (`cross_fit`) excluding all but `8` unrelated high-coverage `Mtwapa` burials so every cross-town coastal and inland pair is checked with and without Mtwapa site dominance.
4. **Stage-2 multi-method audit (`outputs/distant_leads.tsv`):** Evaluate unannotated focal leads and any cross-site (`>= 10 km`) candidate via ungated `4`-way pHMM (`>= 12 cM`), `pedigree_model` (`all_c10` / `tv_c6`), `Genetic Kinship` pairwise ladder (`all` & `tv`), `22`-chromosome LOCO jackknife, `6`-class substitution balance (explicitly auditing any `ds.minus` library), and `152`-history unordered trios (`fit_unordered_trio`).
5. **Standalone panel & tree extension:** Export disjoint `focal` profiles to `outputs/panel.jsonl` (`schema: 1`, `GRCh37`, `min_cm="4"`, `12 cM` reproducible links passing `both_alleles_excess == 1`, `date_gap <= 100 yr`, `all_obs < all_exp`, `tv_obs < tv_exp`, and non-held), `outputs/evidence.jsonl`, `outputs/clusters.tsv`, `outputs/lineage_matches.tsv`, and monotonic `outputs/trees.tsv` extending the pinned `26`-panel release (`5,581` nodes).
