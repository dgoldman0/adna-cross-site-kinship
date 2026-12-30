# Study 74 Design — Pedigree Transmission, Multi-Chromosome Dissolution, and Sex-Biased Entry of Autosomal Patterns and Biographies

## 1. Scientific Question & Scope

The `Genetic Pattern Atlas` has cataloged `3,131` rare-marker clusters (`3,204` two-copy haplotypes, classified in [Study 73](../73_regional_lineage_markers/README.md) into `452` held-out-replicated regional lineage markers, `2,103` deep Out-of-Africa/pre-LGM blocks, `125` structural blocks, `333` diffuse haplotypes, and `191` unreplicated nominations), `935` `1–2.5 cM` `local_combination` chains, `13,801` `0.5 cM` `short_ld` templates, `14,766` copy-resolved `ibd_clade` cores, and `28` complete empirical multi-chromosome pattern biographies wired into the cumulative pattern history graph (`f7734405...`).

Those biographies describe population-level trajectories across five historical periods, using one representative per family. Standing inside real ancient families lets us test four person-centered questions that population summaries alone cannot answer:

1. **Physical Mendelian transmission & trans-phase chimera audit (Module 1):** On `621` directed ancient parent–child pairs (`140` complete mother–father–child trios, `6` sex-unannotated two-parent trios, `445` full-sibling pairs) — `100%` strictly held out from `catalog` pattern discovery (`619` `fit×fit`, `2` `reference×reference`, `0` `catalog`) — do catalogued `rare_pair` clusters, `local_combination` chains, and `short_ld` templates transmit vertically at Mendelian expectations (`T_0 << T_1 < T_2`, above matched same-site unrelated pairs)? When both well-observed parents are non-carriers (`P <= 0.05`), how often does a child still register as a carrier (`T_0`), directly measuring false-positive calling, UDG-damage artifacts, or *trans*-phase assembly from opposite parents?
2. **Empirical Mendelian dissolution of the `28` multi-chromosome biographies (Module 2):** Across `621` directed parent–child pairs, `445` full-sibling pairs, `153` three-generation chains (`grandparent -> parent -> child`), and `38` four-generation chains (`ggp -> gp -> p -> c`), how many chromosomes of a named `12`- or `16`-chromosome biography survive intact from parent to child, across siblings from the same two parents, and across `1 -> 2 -> 3` generations? In particular, inside the densely sampled Early Medieval Carpathian Basin pedigrees (`Rákóczifalva` `163` directed PC pairs, `Mödling` `101`, `Kunszállás-Fülöpjakab` `36`, `Leobersdorf` `32`), how does the `16`-chromosome Carpathian biography (`hpat_685c92bd9ef3`) and persistent global biography (`hpat_e7a7b55f1bc9`) behave across real generations?
3. **Sex-biased entry & parental chromosome labeling (Module 3):** Across `86` distinct complete mother–father couples (`140` trios) and `592` sex-resolved directed parent–child pairs (`297` mother→child, `295` father→child), do incoming multi-chromosome biographies (including the Carpathian `16`-chromosome pattern and its Siberian vs. Northeast Asian chr 20/21 branch clusters) and site-locally rare / outside-region autosomal lineage markers enter patrilocal cemeteries preferentially through marrying-in mothers or resident fathers? Inside each trio child, how many carried local patterns can be uniquely assigned to a paternal vs. maternal copy?
4. **Cross-scale physical integrity along shared `ibd_clade` cores (Module 4):** Across the `552` directed parent–child pairs and full-sibling pairs sharing an identical `6–12 cM` `ibd_clade` core, how often do relatives concordantly retain interior `contains_scale` `short_ld` templates vs. diverge on `flank_short_ld_left` / `flank_short_ld_right` flanking templates (detecting meiotic decoupling outside the shared core), and how cleanly do interior/flanking patterns separate the paternal vs. maternal parental copies inside children whose parents carry distinct `ibd_clade` cores?

This study operates strictly read-only on public paleogenomic archives and leaves the evolving `genetic-pattern-atlas` repository untouched.

---

## 2. Frozen Public Inputs & Pins

All inputs are passed via CLI arguments or environment variables (no hardcoded private paths) and verified by SHA-256 before scoring:

| Input | Pinned Identifier / SHA-256 |
|---|---|
| `atlas-catalog` store manifest (`manifest.json`) | `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41` |
| Cumulative biography history graph (`graph.json`) | `f77344056d877460301d2c17b28b0122cee5df5254a5ff83a65c8658a02c0f6f` |
| Biography history manifest (`biography_history_manifest.json`) | `c290c5830b5ef8208582f269c50a17c5cc34191166d847cbe8498ffc2c556aba` |
| Empirical biographies archive (`pattern_lives.json`) | `c741fd49bbc06e897d87bde45ece96a08e1e58ff03691c0e6dbf7ba759bd4a59` |
| `genetic-networks` release (`COLLECTION` / `checksums.tsv`) | `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b` |
| 45-panel genotype bundle (`merge_manifest.tsv`) | `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33` |
| Bundle `panel.tsv` | `2ef43b5927511c870bd68a6b56a82037a7723942233d4c96e307359027ee9302` |
| Bundle `markers.snp` | `8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0` |
| Study 73 `all_rare_haplotypes.tsv` | `66fc51eb0dd8132f3e15233e789d3fc1d1ca7335d76172a4f6d9986ac30d2c58` |
| Locked `genetic-pattern-atlas` code snapshot (`git archive`) | `bbc951afdfa756861258fd918d681be1f94588ba` |

---

## 3. Cohort Inclusion, Pedigree Extraction & Split-Isolation Rules

1. **Canonical individual universe:** All `13,152` dated biological individuals (`master_id`) in `atlas-catalog/store/person_registry.jsonl.gz` (`8,273` `catalog`, `2,810` `fit`, `2,069` `reference`).
2. **Pedigree arm extraction (`5b5f6c49` release):** Parse all `kind == "arm"` records across `evidence/*.jsonl` and the `45` primary panel JSONL files, reconciling `genetic_id -> master_id` via `merged.jsonl`:
   - **Directed `parent -> child` (`n = 621`):** `evidence == "parent_child"` with `parent` explicitly equal to `a` or `b`, where both `parent` and `child` belong to `atlas-catalog`. Verify `0` directed cycles, `0` children with `> 2` parents, `0` opposite-direction conflicts, and `0` same-sex two-parent conflicts.
   - **Verified `full_sibling` (`n = 445`):** `source` containing `"full_sibling"` or `"VERIFIED_FULL_SIB"` where both individuals belong to `atlas-catalog`.
   - **Nuclear trios (`n = 146` total; `140` sex-resolved M+F across `86` distinct couples; `35` multi-child M+F families covering `89` children; `6` sex-unannotated two-parent trios at BeiQian, Els Masos, Lucena, and Medvyn):** Sex resolved first from verified bundle `panel.tsv` (`sex` in `{"M", "F"}`), falling back to `regional_annotations.tsv` (`M`/`F`). Sex-unannotated trios enter sex-agnostic Mendelian checks (Module 1) and are excluded from M-vs-F comparisons (Module 3).
   - **Multi-generation chains:** All directed paths `grandparent -> parent -> child` (`n = 153`) and `great-grandparent -> grandparent -> parent -> child` (`n = 38`) inside the `621`-edge DAG.
   - **Half-sibling / single-shared-parent pairs (`n = 50` maternal, `82` paternal):** Pairs of children sharing a known mother or father who are not in the verified `full_sibling` set (retained as a descriptive sensitivity check alongside full siblings).
3. **Strict discovery-vs-pedigree isolation:** Verify that `0` of `621` directed parent–child pairs and `0` of `445` full-sibling pairs lie in `catalog` (`619` `fit×fit` + `2` `reference×reference` for directed PC; `441` `fit×fit` + `4` `reference×reference` for full siblings). Every pattern model (two-copy rare cluster EM, `short_ld` two-copy EM, `local_combination` chain HMM) is fitted strictly on the `8,273` `catalog` individuals via frozen `pattern_atlas.research.evolution.build_evolution_state`, ensuring zero pedigree leakage into parameter estimation.
4. **Matched same-site unrelated baseline:** For every site contributing at least one directed parent–child pair, construct a deterministic baseline of unrelated pairs from the exact same site (`fit` + `reference` + `catalog` excluding any pair linked by a directed PC, undirected PC, full-sibling, or measured IBD edge in `merged.jsonl` or sharing a `family_unit` in `person_registry.jsonl.gz`), matched on site and reported both overall and stratified by `UDG` class (`udg_minus` vs `udg_treated`).

---

## 4. Pre-Registered Metrics, Thresholds & Statistical Tests

### Carrier, Non-Carrier, and Abstention Definitions

Consistent with `pattern_atlas.research.measurements.member_flags` and `PATTERN_LIVES_DESIGN.md`:
- **Pattern universe scored across all `13,152` individuals:**
  - All `3,204` rare-cluster haplotypes (`3,131` clusters, keyed to Study 73 primary classes: `regional_lineage_marker` [`452`, of which `123` Tier-1], `deep_ooa_or_pre_lgm` [`2,103`], `structural_or_pericentromeric` [`125`], `pan_continental_diffuse` [`333`], `regional_unreplicated` [`191`]).
  - All `935` `local_combination` chains (all `935` in `atlas-catalog` outside masked `chr6` MHC / `chr8p23`).
  - All `132` distinct constituents of the `28` empirical biographies (`73` rare clusters, `54` `local_combination`s, `5` `short_ld` templates), verified against the cumulative biography history graph (`f7734405...`).
  - All `short_ld` windows appearing on `contains_scale`, `flank_short_ld_left`, or `flank_short_ld_right` edges of `ibd_clade` cores carried by pedigree individuals (Module 4).
- **Carrier flag (`flag`):**
  - `local_combination` and `short_ld`: `measured` (`o_mat`) and `P >= 0.80`.
  - `rare_pair`: `measured` and (`P >= 0.80` OR `n_minor_obs >= 2`). For strict Mendelian trans-phase audits in Module 1, we additionally report the pure posterior rule (`P >= 0.80`) and pure direct-minor-call rule (`n_minor_obs >= 2`) separately.
- **Confident non-carrier (`non_carrier`):** `measured`, `call_fraction >= 0.50`, `P <= 0.05`, and (for `rare_pair`) `n_minor_obs == 0`. Requiring `call_fraction >= 0.50` prevents sparse unobserved genomes from masquerading as confident non-carriers.
- **Ambiguous / low-coverage abstention:** Any observation with `call_fraction < 0.50` (when defining confident non-carriers or high-coverage transmission strata) or `0.05 < P < 0.80` (without `n_minor_obs >= 2`) is counted explicitly as `ambiguous` / `unpowered` and never collapsed into a negative call.

### Module 1 — Trio & Pair Mendelian Transmission and Trans-Phase Chimera Audit

Across all `146` two-parent trios (`140` M+F + `6` unannotated) and all `621` directed parent–child pairs, evaluated separately by pattern tier (`rare_pair` `m = 2`, `rare_pair` `m >= 3`, `local_combination`, `short_ld` biography members) and Study 73 class (`regional_lineage_marker`, `deep_ooa_or_pre_lgm`, `structural_or_pericentromeric`), and stratified by `call_fraction >= 0.50` and `UDG` class (`treated` vs `minus`):

1. **Trio conditional child carrier rates (`T_0`, `T_1`, `T_2`):**
   - `T_0` (`0` carrier parents: both parents `non_carrier`, child `call_fraction >= 0.50`): rate of child `flag == 1`. Directly measures false-positive calling, UDG artifacts, or *trans*-phase assembly from two non-carrier parents carrying complementary single alleles. For `rare_pair`, decompose `T_0` into cases where neither parent had any minor call (`0+0`) vs. at least one parent carried a single minor call (`1+0` or `1+1` *trans*-assembly candidates!).
   - `T_1` (`1` carrier parent: one parent `flag == 1`, other parent `non_carrier`, child `call_fraction >= 0.50`): rate of child `flag == 1` (plus continuous mean child `P`). Compare directly against the theoretical heterozygous Mendelian expectation (`0.50` for rare single-copy haplotypes; `1 / (2 - pi)` accounting for homozygosity, attenuated only by child marker call rate) and against the matched same-site unrelated carrier rate `U_site`.
   - `T_2` (`2` carrier parents: both parents `flag == 1`, child `call_fraction >= 0.50`): rate of child `flag == 1` (theoretical `>= 0.75`).
2. **Pairwise vertical concordance (`621` directed PC pairs) & sibling concordance (`445` full-sibling pairs):**
   - Conditional probability `P(child_flag | parent_flag, child_cf >= 0.50)` vs. matched same-site unrelated pairs `P(B_flag | A_flag, B_cf >= 0.50)`.
   - Exact McNemar / binomial comparison of `T_1` vs. `U_site` and `T_0` vs. `T_1` vs. `T_2`, plus family-clustered bootstrap `95%` intervals (resampling nuclear families / pedigree components rather than individual loci or trios).

### Module 2 — Empirical Mendelian Dissolution of the `28` Multi-Chromosome Biographies

Load all `28` empirical biography definitions (`25` `biographies:Global`, `3` `biographies:WestEurasia`) directly from the verified cumulative history graph (`f7734405...`). For every pedigree individual, count `n_measured`, `n_flagged`, and the exact set of flagged chromosomes on each biography:

1. **Parent → child chromosome retention (`621` PC pairs):** Whenever a parent has `n_flagged >= 2` (and separately `>= 4`), measure:
   - Fraction of parent's flagged chromosomes retained in the child among those measured in the child (`shared_chroms / parent_flagged_measured_in_child`).
   - Fraction of children still clearing the biography thresholds (`>= 2` and `>= 4` chromosomes) when the parent cleared them.
   - Expected Mendelian retention under independent unlinked chromosome segregation (`0.5 * (1 + pi_site)` adjusted for child callability) vs. observed retention, testing whether cross-chromosome co-inheritance exceeds independent assortment (which occurs only when the *other* parent also comes from the same ancestry pool, i.e., assortative mating / shared cemetery population structure — directly testable in our `140` M+F trios by contrasting endogamous couples where both parents carry `>= 2` loci against mixed couples where one parent carries `>= 2` and the other carries `0`!).
2. **Full-sibling constellation divergence (`445` sibling pairs):** For pairs where at least one sibling clears `>= 2` (or `>= 4`) chromosomes, compute chromosome-set Jaccard overlap, symmetric difference, and the discordance rate (one sibling meets `>= 2` or `>= 4` while their full sibling does not).
3. **Multi-generation dissolution (`153` 3-gen chains, `38` 4-gen chains):** Track the ancestor's exact flagged chromosome set from generation `G0 -> G1 -> G2 -> G3`:
   - Report step-by-step retention (`G0 -> G1`, `G0 -> G2`, `G0 -> G3`) against geometric `0.5^g` single-parent dilution plus cemetery background.
   - Count chains where the ancestor's `>= 4`-chromosome constellation drops below `>= 2` by `G2`/`G3` while at least one individual constituent chromosome from `G0` remains physically present in `G2`/`G3` (empirical family-level witness to *dissolution without extinction*).
4. **Carpathian Avar focal deep dive (`hpat_685c92bd9ef3` and `hpat_e7a7b55f1bc9`):** Tabulate family-by-family and site-by-site transmission across the four dense Avar cemeteries (`Rákóczifalva`, `Mödling`, `Kunszállás-Fülöpjakab`, `Leobersdorf`), contrasting `Leobersdorf`/`Kunszállás`/`Rákóczifalva` with European-ancestry neighbor `Mödling`.

### Module 3 — Sex-Biased Entry & Parental Chromosome Labeling

1. **Primary independent-couple test (`n = 86` distinct M+F couples, counting each couple once so multi-child couples never inflate significance):**
   - For each pattern set below, count discordant couples `(father_carries, mother_absent)` vs. `(mother_carries, father_absent)` — requiring **coverage-matched eligibility** (both father and mother `measured` with `call_fraction >= 0.50` at the locus, or `>= 75%` of biography loci measured in both parents) and reporting mean father vs. mother `snps_1240k` alongside every test to guard against sex-linked preservation/coverage bias!
   - **Pre-registered test panels:**
     - **Panel 3A (Carpathian Avar biographies inside the 4 major Avar cemeteries):** `hpat_685c92bd9ef3` (`>= 2` and `>= 4` chroms, plus total flagged chromosome difference `n_father - n_mother`), `hpat_e7a7b55f1bc9`, and the Siberian chr 20 (`rcl_4ef5e5240f14fac0`) vs. Northeast Asian chr 21 (`rcl_dced8c105a7e93c5`) branch clusters (`08_persistence_and_branching.md` / `09_who_carries_the_patterns.md`).
     - **Panel 3B (Exogamy test — site-locally rare & outside-region patterns in patrilocal cemeteries):** Across documented patrilocal multi-family cemeteries (`Rákóczifalva`, `Mödling`, `Leobersdorf`, `Kunszállás`, `Niederwünsch`, `Leubingen-1`, `Koszyce-3`), compare mother-only vs. father-only carriage of:
       1. Study 73 `regional_lineage_marker`s whose peak region is **outside** `Europe_and_PonticSteppe` (e.g., `East_SE_Asia`, `Siberia_FarEast`, `CentralAsia_Steppe_Xinjiang`, `Anatolia_Aegean`, `South_Caucasus`, `North_Africa_Canaries`).
       2. Any Study 73 `regional_lineage_marker` or `local_combination` that is locally rare (`< 10%` carriage in the cemetery's own individuals, `n_site_carriers <= 5` or `< 10%`).
       Evaluate paired father-minus-mother excess per couple via exact two-sided Wilcoxon signed-rank and sign tests (plus couple-level permutation controlling for coverage difference).
     - **Panel 3C (Wider `592` sex-resolved directed PC pairs):** Check concordance of mother→child vs. father→child transmission rates (`T_mat` vs. `T_pat`) across all `592` pairs to verify that autosomal transmission itself is symmetric (`T_mat ≈ T_pat`) once carriage is conditioned on (a positive control against algorithmic sex bias!).
2. **Parental chromosome labeling inside trio children (`140` M+F trios):**
   - For every child, classify each carried pattern (`rare_pair` + `local_combination` + biography constituent) as: `paternal_only` (`father flag == 1, mother non_carrier`), `maternal_only` (`mother flag == 1, father non_carrier`), `both_parents`, `neither_parent` (trans/error audit), or `unassigned_parent_missing_or_ambiguous`.
   - Report the fraction of a child's carried regional lineage markers and biography loci that gain unambiguous parent-of-origin labels without diploid phasing, and identify concrete children carrying **distinct regional/biography streams on paternal vs. maternal chromosomes**.

### Module 4 — Cross-Scale `ibd_clade` Core × Interior vs. Flanking Integrity

Using `person_pattern_incidences.jsonl.gz` and `pattern_edges.jsonl.gz` from `atlas-catalog` (`fit` split, `552` directed PC pairs sharing `>= 1` identical `ibd_clade` vertex):
1. **Interior vs. flanking retention along shared cores:** For every `(parent, child)` pair (and separately `(sib1, sib2)` pair) sharing an `ibd_clade` core `V`, score all `short_ld` vertices attached to `V` by `contains_scale` (interior) vs. `flank_short_ld_left` / `flank_short_ld_right` (flanking) using exact catalog-fitted `two_copy_carrier_posterior` (requiring both parent and child `call_fraction >= 0.50` at the window):
   - Compare parent→child concordance `P(child_flag | parent_flag)` on **interior** `contains_scale` templates vs. **flanking** `flank_short_ld_*` templates vs. **unshared control** `ibd_clade` cores on other chromosomes where parent and child do *not* share the `ibd_clade` vertex!
   - **Pre-registered prediction:** Interior `contains_scale` concordance on a shared `ibd_clade` core will sit near `1.0` (physically hitchhiking on the identical transmitted `6–12 cM` segment), flanking `flank_short_ld_*` concordance will sit measurably lower (reflecting meiotic crossovers outside the core boundary), and unshared loci will sit near `~0.50` + background.
2. **Parental copy separation via `ibd_clade` cross-scale edges:** Across `140` M+F trios, identify children carrying at least one `ibd_clade` core shared exclusively with the father's side (`father_has & not mother_has`) and at least one shared exclusively with the mother's side (`mother_has & not father_has`), and measure the concordance of interior `contains_scale` and flanking templates with the transmitting parent vs. the non-transmitting parent.

---

## 5. Pre-Registered Positive Controls, Confound Audits & Verification Criteria

All six criteria must pass before accepting results (audited automatically in `verify.py`):

1. **Zero-leakage & DAG integrity control:** `0` directed cycles, `0` children with `> 2` parents, `0` same-sex two-parent conflicts, `0` directed PC or full-sibling pairs in `catalog` (`619` `fit` + `2` `reference` = `621` directed PC; `441` `fit` + `4` `reference` = `445` full siblings).
2. **Study 73 & biography parity control:** Exact match to all `3,204` Study 73 rare-cluster haplotypes (`452` `regional_lineage_marker`, `123` Tier-1) and all `28` empirical biographies (`132` distinct constituents) loaded from the pinned cumulative history graph (`f7734405...`).
3. **Mendelian ordering control (Module 1):** Across high-coverage (`cf >= 0.50`) informative trios on `regional_lineage_marker` (`m >= 3`) and `local_combination` tiers, `T_0 < U_site < T_1 < T_2`, with `T_1` close to `0.50` (specifically `0.40 <= T_1 <= 0.65` for rare `< 5%` haplotypes) and `T_0 < 0.05`. Any violation in `UDG = minus` vs. `UDG = treated` or `m = 2` vs. `m >= 3` is flagged explicitly rather than smoothed over.
4. **Autosomal sex-symmetry sanity control (Module 3):** Conditional autosomal transmission rates `P(child_flag | parent_flag, other_parent_non_carrier)` must not differ systematically between mothers and fathers (`|T_mat - T_pat| < 0.05` globally), confirming that any father-vs-mother carriage asymmetry in Panel 3A/3B reflects parental carriage/marriage structure rather than a transmission-scoring bias.
5. **Cross-scale physical hierarchy control (Module 4):** On shared `ibd_clade` cores in directed PC pairs, interior `contains_scale` concordance must exceed flanking `flank_short_ld_*` concordance, which in turn must exceed unshared-chromosome concordance (`C_interior > C_flank > C_unshared`).
6. **Byte-identical determinism:** Primary run (`--workers 8`) and repeat run (`--workers 4`) on `geekom` produce byte-identical outputs across every tracked TSV and JSON file, with `inputs.tsv` logging exact SHA-256 digests of all frozen inputs.

---

## 6. Limits & Negative Evidence

- **Pseudohaploidy & partial callability:** Sparse ancient genomes attenuate posterior probabilities (`P >= 0.80`), lowering raw retention rates relative to complete diploid genomes. Every transmission rate therefore reports both raw all-observed counts and high-call-fraction (`cf >= 0.50`) denominators, plus the continuous mean posterior `E[P_child]`, keeping `ambiguous` and `unobserved` loci explicitly distinct from confident non-carriers.
- **Geographic skew of ancient pedigrees:** Because `346` of `621` directed parent–child pairs (`55.7%`) lie in `carpathian_migration` and `72` (`11.6%`) in `slavic_period`, sex-biased entry results (Module 3) are stratified by cemetery and social regime rather than extrapolated as a global universal. Small non-European pedigree cohorts (`east_asia_tibet_sw`, `east_asia_plains_ne_jp_kr`, `siberia_far_east`, `pacific`, `south_asia_himalayas`) are reported individually with raw `k/n` counts and never pooled silently into European totals.
- **Non-significance and negative findings preserved:** Non-significant sex asymmetries, low-power cemeteries, trans-phase `T_0` anomalies, and unresolved sibling/hub cases are retained verbatim in tracked output TSVs and reported explicitly in `README.md`.

## 7. Post-Initial-Run Diagnostic Addendum

The initial byte-identical primary (`--workers 8`) and repeat (`--workers 4`) runs exposed two informative physical discrepancies against the naive diploid pre-registered expectations in Section 5, plus one metadata completeness issue:

1. **Pseudohaploid single-copy attenuation (Control 3):** While strict Mendelian ordering (`T_0 < U_site < T_1 < T_2`, `T_0 = 0.00213 < 0.05`) held across every tier, `T_1` on `study73_regional` (`0.2123`) fell below the naive diploid `[0.40, 0.65]` interval because pseudohaploid random-read drawing samples the transmitted haplotype at probability `0.5` per marker (giving theoretical `T_1_pseudo(m) = 0.5 * (1 - (1 + m) * 2^{-m})` under the `>= 2` minor-call rule: `0.125` at `m = 2`, rising toward `0.50` at `m >= 8`). We retain the original naive diploid check as a recorded failure (`c3_naive_diploid_040_065_s73_regional = false`) and add `outputs/module1b_pseudohaploid_curve.tsv` plus a `(1+0)` vs `(1+1)` parent minor-call split to test the exact pseudohaploid law directly across `m_obs = 2, 3, 4, 5, 6–7, >= 8`.
2. **One-meiosis vs. multi-meiosis flanking linkage (Control 5):** On 1-generation directed parent–child pairs, shared `ibd_clade` cores strongly outperformed unshared cores (`0.2748` / `0.2858` vs `0.1945`), and trio parental separation favored the transmitting parent (`0.2534` vs `0.2010`), yet flanking templates (`0–2.5+ cM`) matched interior concordance (`0.2858` vs `0.2748`) because a single meiosis averages `100 cM` between crossovers (`~97.5%` linkage at `2.5 cM`). We retain the original 1-generation check (`c5_1gen_pc_interior_gt_flank_prereg = false`) and extend Module 4 with 2-meiosis (`grandparent -> grandchild`, `111` pairs) and multi-meiosis (`distant_ped_shared_core`, non-first-degree pedigree relatives) strata to test where flanking recombination begins to peel below interior concordance.
3. **Call-fraction coverage matching & 3-generation `hi_cf` stratification:** Because `panel.tsv` leaves `snps_1240k` blank on AADR records, Module 3's `cov_matched` filter is updated to match couples on actual locus `call_fraction` (`|cf_f - cf_m| <= 0.10`), and Module 2 adds `c3_ret_g1_hi_cf` / `c3_ret_g2_hi_cf` (`cf >= 0.50`) alongside all-observed 3-generation retention.
