# Study 73 Design — Separating Regional Autosomal Lineage Markers from Out-of-Africa and Structural Blocks

## 1. Scientific Question & Scope

The `Genetic Pattern Atlas` biographies audit (`BIOGRAPHIES.md`, revision `22b4e6b272020d68c4c9e78d002176834b626201`) found that `1,537` of `1,903` catalog-nominated rare-cluster haplotypes (`1,092` of `1,386` inside `WestEurasia`) replicate as deeply persistent across millennia in held-out ancient families. Subsequent carrier mapping ([`paper2/research/09_who_carries_the_patterns.md`](../paper2/research/09_who_carries_the_patterns.md)) showed that multi-millennial persistence on a single chromosome conflates four biologically and methodologically distinct phenomena:

1. **Pericentromeric and low-recombination structural blocks** (e.g., `chr16` `rcl_cdc6304067ed8d6f`, spanning `34.32–48.11 Mb` across the chromosome 16 centromere/heterochromatin gap), where suppressed recombination preserves multi-marker blocks indefinitely.
2. **Deep Out-of-Africa and pre-LGM (`> 20 ka`) ancestral haplotypes** (e.g., `chr10` `rcl_c0320066f77f841e`, carried by `51.1%` of callable Sub-Saharan Africans and already present in `~45.9 ka` Ranis and Zlatý kůň), where persistence reflects ancient polymorphism shared across continents rather than a post-glacial regional founder.
3. **European-weighted rarity ascertainment (`< 3%` pooled reference MAF):** Because Europe and the Pontic Steppe represent `60.1%` (`1,243 / 2,069`) of the `reference` split, alleles common inside smaller non-European regions (`< 3%` of `reference`) pass the global `< 3%` threshold while Europe-private alleles above `5.0%` are excluded.
4. **Genuine regional post-LGM / Holocene lineage markers ("mini-Y" candidates):** Non-centromeric, normal-recombination rare clusters absent from pre-LGM outgroups and from Eurasian-shared Out-of-Africa polymorphism that persist across millennia within a specific geographic region or corridor.

**Primary goal:** Classify all `3,204` rare-cluster haplotypes (`3,131` connected clusters) in the frozen `atlas-catalog` across all `13,152` dated individuals using exact coverage-unbiased **two-copy EM** (`pattern_atlas.models.recognition`), strictly separating `catalog` discovery (`8,273` individuals) from held-out `fit + reference` family-representative validation (`3,915` representatives; `1,853` `fit_only` sensitivity), to produce an audited global catalog of regional autosomal lineage markers across `12` geographic regions and `7` European archaeological horizons.

This study operates strictly read-only on public paleogenomic inputs and feeds both [`72_ancient_migration_links`](../72_ancient_migration_links/README.md) (excluding structural/Out-of-Africa lookalikes from migration inference) and the proposed autosomal branching study (`AUTOSOMAL_BRANCHES_DESIGN.md`).

## 2. Frozen Public Inputs & Pins

All inputs are passed via CLI arguments or environment variables (no hardcoded local paths):

| Input | Pinned Identifier / SHA-256 |
|---|---|
| `atlas-catalog` store manifest | `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41` |
| `genetic-networks` release (`COLLECTION`) | `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b` |
| 45-panel genotype bundle (`merge_manifest.tsv`) | `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33` |
| `biographies.json` replication anchor | `e047ea7d69f3f4c062f26f483cb6ae1d0d4fcb5c3e25474b6078aace79003ff7` |

All `3,131` connected rare-marker clusters (`8,425` transversion marker columns across autosomes 1–22, excluding `chr6` MHC `25–35 Mb` and `chr8p23` `7–13 Mb` as frozen in `atlas-catalog`) are extracted with `extract_rare_clusters(store)` and fitted strictly on `catalog` (`fit_rare_cluster(..., max_k=2)`), yielding `3,204` rare haplotypes (`3,058` `K = 1`, `73` `K = 2`).

## 3. Geographic Partition (12 Global Regions + 7 European Horizons)

All `13,152` dated individuals are assigned deterministically to one of `12` mutually exclusive geographic regions derived from verified `panel.tsv` `country` and `owning_panel` fields (medieval burials in Germany, Spain, and the United Kingdom are grouped geographically into `Europe_and_PonticSteppe`; dedicated Jewish-cohort enrichment and IBD-core precursor analyses remain out of scope here):

1. `Europe_and_PonticSteppe` (`8,190`: `4,954 cat / 1,991 fit / 1,245 ref`)
2. `Americas` (`1,076`: `724 / 155 / 197`)
3. `CentralAsia_Steppe_Xinjiang` (`920`: `647 / 118 / 155`)
4. `East_SE_Asia` (`722`: `485 / 139 / 98`)
5. `Anatolia_Aegean` (`438`: `311 / 52 / 75`)
6. `South_Caucasus` (`430`: `281 / 70 / 79`)
7. `Siberia_FarEast` (`370`: `221 / 86 / 63`)
8. `Oceania_Pacific_ISEA` (`320`: `155 / 123 / 42`)
9. `Levant_NearEast_Iran` (`246`: `170 / 29 / 47`)
10. `SubSaharan_Nubia_Swahili` (`185`: `142 / 12 / 31`)
11. `South_Asia_Himalayas` (`173`: `118 / 29 / 26`)
12. `North_Africa_Canaries` (`82`: `65 / 6 / 11`)

For markers whose primary region is `Europe_and_PonticSteppe`, a secondary within-Europe audit classifies horizon concentration across `7` archaeological strata: `Paleo_Meso_HG`, `Neolithic_CA`, `Steppe_BronzeAge`, `IronAge_NW_Balkans`, `Roman_Punic_Greek_Med`, `Carpathian_Migration`, and `Slavic_Viking_Medieval_NW`.

## 4. Pre-Registered Classification Hierarchy & Thresholds

Every one of the `3,204` rare haplotypes is evaluated strictly on `catalog` for nomination and independently checked on held-out `fit + reference` family representatives (`3,915` people; plus `fit_only` `1,853` as a secondary check). Per-individual carriage uses exact two-copy posterior `P(Z >= 1)` (`confident carrier` defined as `P >= 0.80`), and regional/era chromosome frequencies use frozen-theta two-copy EM (`pi_EM`, matching `_em_era_freq` in `audits/biographies.py`).

### Step A — Structural, Pericentromeric, and Recombination-Desert Gate (`structural_or_pericentromeric`)

Computed strictly from the GRCh37 genetic/physical map (`markers.snp`) and fixed coordinates (independent of carrier data):

- **Centromere / heterochromatin proximity (`flag_pericentromeric`):** Cluster overlaps or lies within `±3.0 Mb` of the chromosome's GRCh37 centromere/heterochromatin gap (`> 1.5 Mb` low-recombination physical gap in `markers.snp`, e.g., `chr1:121.3–144.6 Mb`, `chr9:39.1–71.0 Mb`, `chr16:35.2–46.5 Mb`; or within `3.0 Mb` of the proximal p-arm start on acrocentric `chr13`, `14`, `15`, `21`, `22`), or spans the gap directly.
- **Known structural inversion (`flag_known_inversion`):** Overlaps the GRCh37 `chr17q21.31` (`MAPT/KANSL1`) inversion interval (`chr17:43.5–45.0 Mb`). (`chr6` MHC and `chr8p23` are already masked in `atlas-catalog`.)
- **Map-measured recombination desert (`flag_recomb_desert`):** Either (i) the local recombination rate across a `±1.0 Mb` physical window around the cluster midpoint in `markers.snp` is `< 0.20 cM/Mb`, or (ii) the cluster physical span is `>= 500 kb` with internal rate `span_cm / (span_bp / 1e6) < 0.25 cM/Mb`.

Any haplotype triggering `flag_pericentromeric`, `flag_known_inversion`, or `flag_recomb_desert` is assigned `primary_class = structural_or_pericentromeric`. (Its regional/temporal metrics are still retained in full in the output ledger.)

### Step B — Deep Out-of-Africa / Pre-LGM Ancestral Gate (`deep_ooa_or_pre_lgm`)

Among non-structural haplotypes, a haplotype is classified as `deep_ooa_or_pre_lgm` if it triggers either criterion on `catalog` (with held-out confirmation logged separately):

- **B1 (`flag_ooa_shared`):** `SubSaharan_Nubia_Swahili` two-copy EM frequency `pi_cat_SSA >= 0.03` (or `>= 2` confident `catalog` SSA carriers) **AND** non-SSA (`all 11 other regions combined`) two-copy EM frequency `pi_cat_nonSSA >= 0.005` with `>= 3` confident `catalog` non-SSA carriers. *(Crucially, strictly Africa-private haplotypes with `pi_cat_nonSSA < 0.005` or `< 3` non-SSA carriers do **not** trigger B1 and remain eligible as genuine `SubSaharan_Nubia_Swahili` regional lineage markers.)*
- **B2 (`flag_pre_lgm`):** Present before the Last Glacial Maximum (`mean_ce < -18,000`, i.e., `> 20 ka`) in `catalog` (or `catalog + reference` out-of-fit context—we record `flag_pre_lgm_cat` strictly on `catalog` for nomination and `flag_pre_lgm_any` across all splits for transparency), defined as `>= 2` confident (`P >= 0.80`) pre-LGM carriers OR `>= 1` confident pre-LGM carrier with `>= 2` minor allele calls. Primary class assignment uses `flag_pre_lgm_cat` for strict split isolation, with `pre_lgm_heldout_only` flagged explicitly if a marker appears pre-LGM only in held-out individuals (`n_pre_lgm_held >= 1` with `>= 2` minor calls).

### Step C — Regional Lineage Marker Nomination & Held-Out Replication (`regional_lineage_marker`)

Among remaining haplotypes (non-structural, non-OOA-shared, non-pre-LGM on `catalog`):

1. **Power gate (`underpowered_sparse`):** Require `cat_exp_chroms >= 10.0` and `held_exp_chroms >= 5.0` (matching `BIOGRAPHIES.md` archetype eligibility) plus at least `3` confident `catalog` carriers globally (`>= 2` if peaking in `North_Africa_Canaries`). Haplotypes below this floor are recorded as `underpowered_sparse` (never conflated with negative regional evidence).
2. **Peak-region nomination (`catalog`):** Identify the single region $R^*$ maximizing two-copy EM frequency `pi_cat(R)` among regions with `>= 3` confident `catalog` carriers (`>= 2` for `North_Africa_Canaries`). Nominate as a regional candidate if:
   - `pi_cat(R*) >= 0.01`, **AND**
   - `enrichment_cat = pi_cat(R*) / max(pi_cat(not R*), 1e-4) >= 5.0`, **OR** (`R* == Europe_and_PonticSteppe` and `share_conf_cat(R*) >= 0.80` with `enrichment_cat >= 3.0`, accounting for Europe's `60%` sample share).
   - Non-nominated powered haplotypes are recorded as `pan_continental_diffuse`.
3. **Held-out validation (`fit + reference` family representatives, `3,915` people):** A `catalog`-nominated candidate replicates as `regional_lineage_marker` if in the exact same region $R^*$:
   - `pi_held(R*) >= 0.005`,
   - `n_conf_held(R*) >= 2` (or `>= 1` for `North_Africa_Canaries` where `n_held = 17`), **AND**
   - `enrichment_held = pi_held(R*) / max(pi_held(not R*), 1e-4) >= 2.5` (or `share_conf_held(R*) >= 0.65` for `Europe_and_PonticSteppe`).
   - Nominated candidates failing held-out replication are recorded explicitly as `regional_unreplicated`.
4. **Tiering inside `regional_lineage_marker`:**
   - **Tier 1 (`tier1_mini_y`):** Replicated `regional_lineage_marker`, `m >= 3` markers, zero pre-LGM held-out carriers (`pre_lgm_held_minor2 == 0`), AND multi-millennial held-out temporal span inside or anchored to $R^*$ (`held_span_yr >= 2,000` OR replicated `deep_persistent` in `BIOGRAPHIES.md`).
   - **Tier 2 (`tier2_regional`):** All other replicated `regional_lineage_marker` haplotypes (including `m = 2` regional markers and younger `< 2,000`-yr Holocene/island founder lineages).

### Step D — Orthogonal Ascertainment & Persistence Annotations

Every haplotype across all classes is tagged with:
- `bio_deep_persistent_global` / `bio_deep_persistent_we`: exact reproduction of `BIOGRAPHIES.md`'s `deep_persistent` nomination and held-out replication (`1,903 → 1,537` global; `1,386 → 1,092` WestEurasia).
- `ascertainment_class`:
  - `regionally_common_pooled_rare`: `pi_cat(R*) >= 0.05` (admitted below `3%` pooled `reference` MAF because $R^*$ is a minority of the `60.1%`-European `reference` panel).
  - `regionally_rare`: `pi_cat(R*) < 0.05` (genuinely rare even inside its peak region).
- `ref_max_maf`, `ref_median_maf`, `local_cm_per_mb`, `span_bp`, `span_cm`, `fit_only_enrichment`, earliest and latest held-out carrier ID/country/date.

## 5. Pre-Registered Positive Controls & Verification Criteria

The pipeline and `verify.py` must verify all five assertions before accepting results:

1. **Exact `biographies.json` parity:** Total rare haplotypes `= 3,204`, global `deep_persistent` `= 1,903` catalog-nominated / `1,537` held-out replicated, WestEurasia `deep_persistent` `= 1,386` / `1,092`.
2. **Structural control:** `chr16` `rcl_cdc6304067ed8d6f:h1` (`16` markers across chr16 centromere) classifies as `structural_or_pericentromeric` (`flag_pericentromeric = 1`, `flag_recomb_desert = 1`); any `chr17q21.31` cluster triggers `flag_known_inversion = 1`.
3. **Deep Out-of-Africa / pre-LGM control:** `chr10` `rcl_c0320066f77f841e:h1` classifies as `deep_ooa_or_pre_lgm` (`flag_ooa_shared = 1`, `flag_pre_lgm_cat = 1`, `flag_pericentromeric = 0`).
4. **Regional lineage controls:** Americas-exclusive Holocene clusters (`rcl_b61c16b0f72a6a52:h1`, `rcl_9e9d471ea40c50db:h1`) classify as `regional_lineage_marker` (`Americas`), and Africa-private Holocene clusters (`rcl_6ee0dcf87b91a2e7:h1`) classify as `regional_lineage_marker` (`SubSaharan_Nubia_Swahili`) rather than `deep_ooa_or_pre_lgm`.
5. **Determinism & accounting:** Two independent runs with different worker counts (`--workers 8` and `--workers 4`) produce byte-identical TSV and JSON outputs; class counts sum strictly to `3,204` (`1,537` for the global `deep_persistent` stratum and `1,092` for WestEurasia).

## 6. Limits & Negative Evidence

- Classification uses unphased `1240K` pseudohaploid/diploid ancient calls; two-copy EM removes era/coverage bias in frequency estimation, yet single-chromosome phase and uninterrupted single-founder descent remain untested without phased diploid sequences or the branching test in `AUTOSOMAL_BRANCHES_DESIGN.md`.
- Absence of `regional_lineage_marker` hits in a small region (`North_Africa_Canaries`, `South_Asia_Himalayas`, `Levant_NearEast_Iran`) reflects the `catalog` discovery floor (`>= 4` matches per site half) and held-out sample depth rather than absence of regional haplotypes in living or unsampled ancient populations.
- `regional_unreplicated` and `underpowered_sparse` rows are preserved in `outputs/all_rare_haplotypes.tsv` alongside accepted markers so survey denominators stay auditable.
