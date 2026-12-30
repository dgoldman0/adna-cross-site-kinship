# Study 75 Design — Atlas-Wide Sex-Biased Local-Combination Exogamy and Regional Mobility Benchmark

## 1. Scientific Question & Motivation

[Study 74](../74_pedigree_pattern_transmission/README.md) evaluated `86` ancient mother–father couples and observed an exploratory maternal excess in site-rare (`< 10%`) `1–2.5 cM` `local_combination`s inside patrilocal cemeteries (`5.17` vs. `4.14` across `29` call-fraction-matched couples, `Wilcoxon posterior p = 0.026`, unadjusted), alongside no uniform sex asymmetry on Carpathian multi-chromosome biographies or outside-Europe Study 73 rare markers.

That exploratory result poses a clean, testable population-level question: **Across all `164` cemeteries in the frozen `Genetic Pattern Atlas` with at least `5` genetically sexed males and `5` females (`4,647` individuals; `86` sites with `>= 8 M` and `>= 8 F`, `3,496` individuals), do autosomal site-rare `1–2.5 cM` `local_combination`s and Study 73 regional lineage markers reliably detect sex-biased residence and exogamy—and does any signal persist after removing close relatives buried in the same cemetery?**

Specifically, Study 75 separates two distinct biological mechanisms that are conflated in raw cemetery totals:
1. **Mechanism A — Co-burial of close kin (`all_burials`):** In a patrilocal cemetery with multi-generation male lineages, related men share haplotypes with multiple relatives in the same ground, pushing male-carried patterns above a `< 10%` site-frequency cutoff while unrelated marrying-in women carry site-rare combinations.
2. **Mechanism B — Exogamous marriage-network breadth beyond sampled `>= 12 cM` kinship (`leave_component_out` & `one_rep_per_component`):** If women marry in from a broader catchment of neighboring settlements than men—even within the same broad regional ancestry pool where `chrX`-vs.-autosome ancestry shows no contrast—then strictly unrelated women (`1` representative per IBD/pedigree connected component) should still exhibit higher site-rare `local_combination` load and higher pairwise `F–F` vs. `M–M` pattern dissimilarity than unrelated men.

Study 75 benchmarks both layers against **pre-registered documented ground-truth cemeteries** (`10` patrilocal controls, `2` matrilocal/maternal-line opposite controls, `5` bilateral/urban controls) and against **independent uniparental (`H_mt - H_Y`) and IBD-kinship (`ibd_mm - ibd_ff`) patrilocality metrics** across all eligible cemeteries, while checking **two negative-control pattern sets** (`common >= 25%` `local_combination`s and Study 73 `deep_ooa_or_pre_lgm` clusters) to verify zero residual coverage or sex scoring bias.

---

## 2. Frozen Public Inputs & Pins

All inputs are read-only, CLI-parameterized, and SHA-256 verified at startup (identical frozen pins to Studies 73 and 74):

| Input | Pinned Identifier / SHA-256 |
|---|---|
| `atlas-catalog` store manifest (`manifest.json`) | `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41` |
| `genetic-networks` release (`COLLECTION` / `checksums.tsv`) | `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b` |
| 45-panel genotype bundle (`merge_manifest.tsv`) | `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33` |
| Bundle `panel.tsv` | `2ef43b5927511c870bd68a6b56a82037a7723942233d4c96e307359027ee9302` |
| Bundle `markers.snp` | `8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0` |
| Study 73 `all_rare_haplotypes.tsv` | `66fc51eb0dd8132f3e15233e789d3fc1d1ca7335d76172a4f6d9986ac30d2c58` |
| Locked `genetic-pattern-atlas` code snapshot (`git archive`) | `bbc951afdfa756861258fd918d681be1f94588ba` |

---

## 3. Cohort Definition, Site Eligibility & Pre-Registered Control Cemeteries

1. **Sex-typed universe:** All individuals in `atlas-catalog` (`13,152`) with unambiguous genetic sex (`M` or `F`) from bundle `panel.tsv` falling back to `regional_annotations.tsv` (`n = 11,671`: `6,275` M, `5,396` F).
2. **Site eligibility:** Group individuals by canonical site label (`merged.jsonl` `site`, fallback `panel.tsv` `site`).
   - **Primary atlas cohort:** All cemeteries with `n_M >= 5` AND `n_F >= 5` (`n = 164` sites, `4,647` individuals).
   - **High-power subset:** Cemeteries with `n_M >= 8` AND `n_F >= 8` (`n = 86` sites, `3,496` individuals).
   - **Held-out split sensitivity:** All cemeteries with `n_M >= 5` AND `n_F >= 5` strictly inside `fit + reference` (excluding `catalog` discovery genomes).
   - **Component-deduplicated cohort:** Construct connected biological-kinship components uniting all measured IBD links (`kind == "link"`), accepted pedigree arms (`parent_child`, `full_sibling`, `recorded`, `screen_segment`, excluding `hold`), and `atlas-catalog` `family_unit` memberships. Within each cemetery, select at most `1` male and `1` female per component (first by highest mean locus `call_fraction`, breaking ties lexicographically by `master_id`) for the `one_rep_per_component` test, AND evaluate all individuals using strictly **leave-component-out** site frequencies (`lfo`).
3. **Pre-registered ground-truth control cemeteries** (selected strictly from published literature and Studies 17, 34, 54, 66, 67 prior to scoring):
   - **Documented patrilocal / male-continuity controls (`n = 10` sites, `1,158` individuals):** `Mödling-An der Goldenen Stiege` (`171 M, 147 F`), `Rákóczifalva-Bagi-földek` (`170 M, 134 F`), `Niederwünsch` (`65 M, 82 F`), `Leobersdorf` (`52 M, 50 F`), `Csokorgasse` (`37 M, 34 F`), `Kunszállás-Fülöpjakab` (`21 M, 31 F`), `Leubingen-1` (`22 M, 18 F`), `Steuden` (`16 M, 15 F`), `Aghitu-3` (`16 M, 9 F`), and `Koszyce-3` (`8 M, 7 F`).
   - **Documented matrilocal / maternal-line opposite controls (`n = 2` sites, `141` individuals):** `Winterbourne Kingston` (`31 M, 21 F`, Iron Age matrilocal kindred, *Cassidy et al. 2025*) and `Çatalhöyük` (`48 M, 41 F`, Early Neolithic maternal-line co-burial, *Yüncü et al. 2025*).
   - **Documented bilateral / multi-patriline / urban-cosmopolitan controls (`n = 5` sites, `235` individuals):** `Polgár-Basatanya` (`14 M, 14 F`, Copper Age multi-patriline), `Isola Sacra` (`7 M, 11 F`, Imperial Roman port), `Mtwapa` (`14 M, 12 F`, cosmopolitan Swahili port), `St Rombout's` (`23 M, 17 F`, medieval urban Mechelen), and `Cambridgeshire` (`54 M, 58 F`, pooled regional medieval cemeteries).

---

## 4. Pre-Registered Pattern Layers, Metrics & Statistical Controls

All `919` `local_combination` chains and all `3,204` Study 73 rare haplotypes are scored across all `13,152` individuals via the exact frozen `catalog`-only models (`fit_short_ld_two_copy`, `fit_rare_cluster`, `fit_chain_model`) used in Study 74. Every individual-by-locus metric requires `call_fraction >= 0.50` (`callable`), normalized by the individual's count of callable loci in that set (`rate` = binary flags per 100 callable loci; `post_rate` = mean two-copy posterior per 100 callable loci) to eliminate variable-denominator bias.

### Four Pattern Sets Tested Per Cemetery

1. **`site_rare_lc` (primary local-exogamy observable):** `local_combination` chains with `< 10%` carriage at the site, computed three ways to separate co-burial kin clustering from true exogamy without lumping unrelated in-laws together: (i) `all_burials` frequency, (ii) **leave-direct-kin-out (`lfo_kin`)** excluding only the individual and their direct measured genetic relatives (measured IBD link, pedigree arm, or shared `family_unit`—preserving unrelated in-laws in the site background), and (iii) **leave-component-out (`lfo_comp`)** excluding the individual's entire connected pedigree component (requiring `>= 5` callable excluded-set-outside individuals at the site). Also evaluated at `< 5%` and `< 15%` sensitivity thresholds.
2. **`site_rare_s73` & `outside_region_s73` (long-distance / regional-lineage observables):** Study 73 `regional_lineage_marker` (`452` markers) restricted to (a) `< 10%` within-site carriage (`lfo`), and (b) markers whose peak region differs from the burial's geographic region (`12`-region Study 73 partition).
3. **`pairwise_dissim_lc` (kin-free group-breadth observable):** Among strictly unrelated males (`M–M`, different IBD/pedigree components) vs. strictly unrelated females (`F–F`, different components) at the site, compare mean pairwise `local_combination` dissimilarity (`1 - cosine` similarity of centered carrier posteriors across jointly callable `cf >= 0.50` loci), testing `D_FF - D_MM > 0` (women drawn from a broader pool than men) via within-site sex-label permutation (`1,000` draws).
4. **Negative-control null pattern sets (`common_lc_ge25pct` & `deep_ooa_s73`):** `local_combination`s with `>= 25%` site carriage and Study 73's `2,103` `deep_ooa_or_pre_lgm` clusters. Neither reflects recent local marriage networks; any systematic `F - M` shift on these sets flags residual coverage/assay confounding.

### Coverage, Assay & Kinship Controls Within Every Cemetery

1. **Within-site OLS covariate adjustment:** Regress individual score `y_i` on `is_female + mean_cf_i + assay_cat_i + tv_only_guard_i`, yielding `beta_female`, standard error, and `t`-statistic.
2. **Greedy 1-to-1 `call_fraction`-matched M–F pairs:** Within each site, greedily pair each female with the closest-`cf` male sharing the same `tv_only_guard` status and `|cf_F - cf_M| <= 0.05` (matching without replacement, sorted deterministically), giving a distribution-free paired `F - M` difference (`matched_diff`) that cannot be driven by preservation gaps.
3. **Cross-site meta-analysis & external benchmark correlation:**
   - Pool site-level `F - M` estimates across the `10` patrilocal controls, `2` matrilocal controls, `5` bilateral/urban controls, all `164` sites, all `86` high-power sites, `12` macro-regions, and `7` European horizons using inverse-variance weighted meta-analysis and exact sign / Wilcoxon signed-rank tests across independent sites (each site counts once!).
   - Correlate site-level `F - M` (`site_rare_lc_all`, `site_rare_lc_lfo`, `one_rep_per_component`, `D_FF - D_MM`, `outside_region_s73`) against two independent external residence metrics:
     - **Uniparental patrilocality index (`H_mt - H_Y`):** Unbiased Nei diversity `H = (n / (n - 1)) * (1 - sum(p_k^2))` of macro/terminal `mt` haplogroups vs. `Y` haplogroups across all sites with `>= 5` Y calls and `>= 5` mt calls (computed both on all burials and on `1` rep per IBD component!).
     - **Within-site IBD kinship sex asymmetry (`ibd_mm_rate - ibd_ff_rate`):** Fraction of within-site male–male pairs sharing a measured IBD link or pedigree arm minus the corresponding female–female fraction.

---

## 5. Pre-Registered Decision & Verification Criteria

All checks are audited automatically in `verify.py`:

1. **Negative-control calibration check:** Pooled `F - M` effect across all `164` sites on `deep_ooa_s73` and `common_lc_ge25pct` (under OLS coverage adjustment and 1-to-1 `cf` matching) must remain tightly centered near zero (`|pooled_mean_diff| < 0.15` flags per 100 loci and non-significant or tiny relative to primary signal), confirming no systemic sex scoring artifact.
2. **Primary efficacy benchmark:** Report explicitly whether `site_rare_lc` separates the `10` patrilocal controls from the `2` matrilocal and `5` bilateral controls and correlates positively with `H_mt - H_Y` and `ibd_mm - ibd_ff` across all eligible sites—**separately** for `all_burials` (Mechanism A + B) and `leave_component_out` / `one_rep_per_component` / `D_FF - D_MM` (Mechanism B alone). A signal that holds in `all_burials` but collapses under `one_rep_per_component` is reported plainly as co-burial kin clustering rather than kin-free exogamy detection.
3. **Held-out split & UDG sensitivity check:** Verify whether pooled patrilocal effects retain direction when restricted strictly to `fit + reference` individuals and when comparing `UDG = treated` vs. `UDG = minus` sites.
4. **Byte-identical determinism:** Primary run (`--workers 8`) and repeat run (`--workers 4`) on `geekom` produce byte-identical TSV and JSON outputs across every tracked file.

---

## 6. Limits & Negative Evidence

- **Uniparental resolution noise:** Automated Y and mtDNA strings in `regional_annotations.tsv` vary in phylogenetic depth by coverage (`R1b` vs. `R1b1a1b...`), so `H_mt - H_Y` is computed both on normalized terminal labels and on 3-character clade prefixes as a sensitivity check.
- **Small per-site samples (`n_M = 5..7`):** Single-site estimates in small cemeteries carry wide sampling variance; individual sites are interpreted only inside pooled control sets, horizon summaries, or cross-site rank correlations.
- **Null and contrary sites preserved:** Every one of the `164` eligible cemeteries—including patrilocal controls showing zero or inverted signal and matrilocal controls failing to invert—is preserved verbatim in `outputs/site_sex_mobility.tsv`.
