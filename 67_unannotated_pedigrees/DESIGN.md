# Study 67 — Atlas-Wide Unannotated First-Degree Pedigree Reconstruction (`67_unannotated_pedigrees`)

## 1. Scientific Motivation & Scope

As of `genetic-networks` release `0974284a9c9df601ad31f48300975ce74960f6c7f20a62426494767354c661af` (`43` primary panels + `10` `role: evidence` layers, `13,955` historical people, `3,856` measured linked pairs), Study 66 Track A audited all `452` explicitly directed `AADR v66.p1` `Family relations` parent–child pairs (`389` directed `parent_child` arms in `pedigrees.jsonl`). Because Track A scoped strictly to pre-existing explicit `AADR` parent–child strings on the `41`-panel release, **`3,534` measured linked pairs (`91.6%`)** plus **`871` additional `AADR` `1.*d` pairs** (`147` explicit `(orderUnknown)` / Track B parent–child strings, `309` generic `1.0d` strings, and `435` explicit sibling strings) remain unscreened by `Adaptive Kinship 0.4.0` `first_degree_review`.

That gap falls disproportionately on **Poseidon / non-AADR panels**, **Study 64 global regions**, **Study 66 Track B historical panels**, and **AADR studies that omitted `Family relations` tags**:
- `slavic_period`: Niederwünsch (`261` unoriented links), Velim (`24`), Steuden (`23`), Obermöllern (`20`)
- `oceania_isea`: Sigatoka Sand Dunes, Fiji (`32`)
- `south_caucasus`: Aghitu-3 Cave, Armenia (`29`) & Georgian Bronze/Iron sites
- `east_asia_plains_ne_jp_kr` & `east_asia_tibet_sw`: BeiQian (`27`), Xingyi, Qulongsazha, Zongri (`75` total)
- `siberia_far_east`: Nepluyevsky, Okunevo, Ust'-Belaya, Boismana-2 (`81` total)
- `late_medieval_early_modern_europe` & `balkans_adriatic_ia`: Faroe Islands Sandoy Church 2 (`22`), Slovenia Dolge njive (`18`)
- Unannotated or `(orderUnknown)` first-degree clusters in `central_europe_steppe_ba` (Koszyce-3, Leubingen-1, Aesch, Lech Valley), `central_europe_neolithic_ca` (Polgár, Niedertiefenbach), `pontic_volga_steppe_ba` (Ekaterinovskiy-Mys), `iron_age_nw_europe` (Winterborne Kingston, Hallstatt Jura), `roman_iberia` (Cortijo Coracho), `americas` (La Caleta, Jabuticabeira II, Marín), `jewish` (Erfurt), `sub_saharan_africa` (Shum Laka), and `carpathian_migration`.

Study 67 executes a **zero-download (`0 GB`) on-disk genotype-driven first-degree discovery and pedigree orientation campaign** across the entire `43`-panel atlas.

---

## 2. Pre-Registered Cohort Inclusion, Controls & Duplicate Guard

1. **Candidate Pair Universe (`outputs/candidate_queue.tsv`):**
   - Start from the union of: (a) all `3,856` measured linked pairs in `genetic-networks` release `0974284a` `merged.jsonl`, and (b) all `AADR v66.p1` `1.*d` pairs (including `1.0d`, `1.5d`, `father-son(orderUnknown)`, `mother-daughter(orderUnknown)`, `Parent-offspring(orderUnknown)`, and Track B explicit parent–child strings) where both individuals are genotyped in the `43`-panel bundle (`13,948` profiles).
   - **Exclude:**
     - All `39` reviewed identity/bleed `hold` pairs in `pedigrees.jsonl` (fail-closed duplicate/bleed guard).
     - All `452` pairs already adjudicated in Study 66 Module A1 (`module_a1_final_disposition.tsv`), except `24` randomly stratified **positive parent–child calibration controls** (`PC_CTRL`) and `24` **positive full-sibling calibration controls** (`SIB_CTRL`) carried forward as built-in scoring anchors.
   - **Close-kin screening gate (to separate 1st-degree candidates from clearly distant 3rd–5th-degree links before HMM review):**
     - Nominate for `Adaptive Kinship 0.4.0` `first_degree_review` EVERY non-held, non-S66 pair meeting **any** of:
       1. Global OOF-SVD ratio `r_all <= 0.87` (generously capturing the `~0.75` 1st-degree peak plus high-damage/low-coverage tails and the lower edge of 2nd-degree `~0.875` as an internal negative-control boundary);
       2. Any `AADR` `1.*d` annotation (generic `1.0d`, `(orderUnknown)`, sibling, or Track B explicit PC) regardless of `r_all`;
       3. Any `Adaptive Kinship` global `adj_ratio_all <= 0.87` OR `adj_ratio_tv <= 0.87` OR `reason != 0` (dense-family `unstable_prediction` hold like KFJ);
       4. All `65` candidate pairs touching Study 66 Track B panels (`late_medieval_early_modern_europe`, `balkans_adriatic_ia`) unconditionally.
2. **Duplicate-Skeleton & High-ROH Guard:**
   - Any pair flagged `check_identity` or showing `raw_ov_all < 10,000` / `adj_ratio_all <= 0.60` without prior duplicate clearance is audited on `22`-autosome mismatch ratios before any kinship call.
   - Every candidate classified as `SIBLING_OR_ROH_REVIEW`, `AMBIGUOUS_WEAK`, or showing elevated `mean_p2 >= 0.05` with `delta_all > -2.3` (or belonging to known small-deme/endogamous cohorts such as Guam, Sigatoka, Shum Laka, Siberia, Tibet, Americas) undergoes **official `hapROH` (`1000g1240khdf5`) + `adaptive_kinship 0.4.0 --roh` masking replay** before disposition.
3. **Transversion Replication & Classification Gates (`first_degree_review`):**
   - **Verified Parent–Child (`VERIFIED_PC`):**
     - **Strong (`PC_STRONG`):** Both `all` and `tv` conditional, `all_delta < -2.3`, `tv_delta < -2.3`, `all_mean_p2 < 0.10`, `tv_mean_p2 < 0.10` (either unmasked or after official `hapROH` `--roh` masking).
     - **TV-strong / damage-sensitive (`PC_TV_STRONG`):** `tv_delta < -2.3`, `all_delta < 0` or sensitivity (`high`/`err2`) flips `< 0`, `tv_mean_p2 < 0.08`, and `UDG = minus` or local background compression (`bg_all < 0.92`).
     - **Dense-family hold resolved (`PC_LOCO_RESOLVED`):** `unstable_prediction` (`reason != 0`) resolved cleanly via 22-chromosome LOCO `genetic_kinship.experimental.Comparison` (`stable_preference`, `0/22` LOCO flips on both `all` and `tv`), mirroring Study 66's KFJ resolution.
   - **Verified Full Siblings (`VERIFIED_FULL_SIB`):**
     - `all_delta > +10.0`, `tv_delta > +10.0`, `all_mean_p2 >= 0.10`, `tv_mean_p2 >= 0.10` (persisting after `--roh` masking if ROH-checked), separating genuine full siblings (`IBD2` present) from 2nd-degree pairs (`NON_PC_DEG2_CANDIDATE`: `delta > +10`, `mean_p2 < 0.10`).
   - **Caveated / Ambiguous (`LOW_TV_CAVEAT` / `UNRESOLVED_1D`):** Pairs with `< 5,000` TV markers, `tv_delta` in `[-2.3, +2.3]`, or persistent high founder endogamy after ROH masking fail closed out of strict Tier-1 promotion.

---

## 3. Pre-Registered Orientation Hierarchy & Identifiability Bounds

Identifying that `(A, B)` is `parent_child` does **not** identify who is the parent. Direction (`parent -> child`) is promoted to **Tier 1 (`PROMOTE_DIRECTED_PC`)** ONLY when supported by at least one **independent, airtight biological or autosomal orientation channel** with **zero conflicts** across all other channels:

1. **Channel A — Unconfounded 22-Chromosome LOCO Autosomal Pedigree Comparisons (`genetic_kinship.experimental.Comparison`):**
   - For every `VERIFIED_PC` pair `(A, B)` sharing a connected component with at least one other genotyped relative `C`, test the complete **23-model unconfounded pedigree set** (including `coparents`, `parent_sibs`, `half_sibs`, `avuncular`, `grand_mid`, `sep_2`, `sep_3`, `branch_1_2`, `parent_3rd`, AND `c_unrelated` guard hypotheses from Study 66).
   - Require `status == "stable_preference"` (`0/22` LOCO flips on BOTH `all` and `tv`, with `all_gap >= 3.0` and `tv_gap >= 2.0`, and zero disagreement across multiple 3rd relatives `C`).
2. **Channel B — Airtight Mendelian Graph Constraints (Combined `Study 66 + Study 67` Pedigree Graph):**
   - **Full-sibling parent triangle:** If `(B, C)` is `VERIFIED_FULL_SIB` (`IBD2`-supported) AND `(A, B)` is `VERIFIED_PC` AND `(A, C)` is `VERIFIED_PC` (with no parental consanguinity ROH conflict), then `A -> B` and `A -> C` are forced.
   - **Unique-parent saturation (`<= 1` father, `<= 1` mother, `<= 2` parents):** Once `P -> X` is Tier-1 locked (or inherited from Study 66's `389` directed arms), any second same-sex `VERIFIED_PC` edge `(X, Y)` forces `X -> Y`; once `X` has two locked opposite-sex parents, every remaining `VERIFIED_PC` edge on `X` forces `X -> Y`.
   - **Anchored `grand_mid` chain:** If 22-chr LOCO `grand_mid_B` (`0/22` LOCO) locks `B` as middle generation between `A` and `C`, and `A -> B` is Tier-1 locked, then `B -> C` is forced (and symmetrically `C -> B` forces `B -> A`).
3. **Channel C — Opposite-Sex Mendelian mtDNA Exclusion (`father -> daughter` Proof ONLY):**
   - For a `VERIFIED_PC` opposite-sex pair `(M, F)` where BOTH carry high-confidence projected mtDNA branches on `PhyloTree RSRS 17.2` (excluding `WangHofmanováNature2025`'s corrupted AADR mtDNA column), a **strict mtDNA branch conflict** rules out `mother (F) -> son (M)` and proves **`father (M) -> daughter (F)`**.
   - **Critical asymmetry guardrail:** An `exact` or `nested` mtDNA match on an unannotated `(M, F)` pair does **NOT** prove `mother -> son` by itself (a father and daughter in a village or founder cemetery can share common mtDNA through the daughter's mother). Matching mtDNA may only corroborate an independent Channel A/B/D orientation, or remain undirected (`UNORIENTED_PC_DYAD`).
4. **Channel D — Osteological Age-at-Death & Non-Overlapping Direct Radiocarbon:**
   - **Infant/child impossibility:** If `A` has verified osteological `age_max_yr < 12` (`infant`/`child`) and `B` is an adult (`age_min_yr >= 15`), `A` cannot be `B`'s parent ⇒ **`B -> A`**.
   - **Direct non-overlapping C14 (`>= 3σ`):** Only where direct bone radiocarbon dates (outside known riverine FRE / coastal MRE sites) strictly separate `birth_late(parent) < birth_early(child)` with non-overlapping `2σ` intervals.
5. **Global Graph & Biological Integrity Gates (Fail-Closed):**
   - Across the **combined `Study 66 + Study 67` directed graph**:
     - `0` directed cycles (strict DAG);
     - `0` nodes with `> 2` parents, `> 1` father, or `> 1` mother;
     - `0` maternal mtDNA transmission conflicts (outside `WangHofmanováNature2025`);
     - `0` paternal Y-DNA transmission conflicts on `father -> son` edges (any Y conflict is flagged and held for forensic inspection rather than promoted);
     - `0` contradictions with existing `389` directed arms in `genetic-networks` release `0974284a`.
   - Verified parent–child pairs lacking a Tier-1 orientation channel remain explicitly recorded as **verified undirected parent–child (`VERIFIED_PC_UNORIENTED`)** — never guessed from alphabetical ID order or common founder mtDNA.

---

## 4. Compute Architecture & Registry Export Boundaries

- **Zero downloads (`0 GB`), `< 1 GB` temp disk:**
  - `41`-panel candidate pairs (`~98.3%` of pool) execute on `geekom` (`nice -n 15`, `OPENBLAS_NUM_THREADS=16`, ROCm GPU backend) reusing existing read-only `Adaptive Kinship 0.4.0` global caches (`public-13706.npz`, `fit-040.npz`; `0` bytes newly cached on `/`).
  - Track B `43`-panel pairs (`late_medieval_early_modern_europe`, `balkans_adriatic_ia`) run `hapROH` first on linked Track B genomes, then execute a single in-RAM `43`-panel (`13,948`-profile) `Adaptive Kinship 0.4.0` pass (`--moments None --fit-cache None`, `0` bytes temp cache) outputting both `original` and `--roh` masked results.
- **Map-safe `canonical-registry-v1` `role: evidence` export:**
  - Export all strictly promoted Tier-1 directed `parent_child` arms (that do not already exist in `0974284a` and respect `genetic-networks` `maps.tsv` active-map boundaries) into `outputs/evidence_layer.jsonl` (`kind: "evidence_layer"`, `schema: 1`, `build: "GRCh37"`, `min_cm: "4"`, `map_id: "grch37_1240k_std"`), alongside full machine-readable TSVs for every scored pair, every `VERIFIED_FULL_SIB` pair, every `VERIFIED_PC_UNORIENTED` pair, `hapROH` replays, LOCO comparisons, expanded non-European/Poseidon cemetery dossiers, figures, and standalone `verify.py`.
