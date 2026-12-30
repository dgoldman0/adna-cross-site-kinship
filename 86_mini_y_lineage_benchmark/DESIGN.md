# Study 86. Head-to-Head Benchmark of Autosomal "Mini-Y" Rare Haplotypes vs. Regional Single Rare SNPs, Standard IBD, and PCA for Pedigree Sorting and Deep Cross-Site Lineage Tracing

Registered before running any pedigree scoring, flanking-IBS calculation, or
cross-site lineage tracing. [Study 73](../73_regional_lineage_markers/README.md)
cataloged `452` held-out-replicated regional rare haplotypes (`123` Tier-1
`m >= 3` "mini-Y" markers), [Study 74](../74_pedigree_pattern_transmission/README.md)
verified their exact pseudohaploid Mendelian physics across `621` held-out
parent–child pairs and `140` nuclear trios, and [Study 85](../85_outlier_source_attribution/README.md)
showed that for blind genome-wide `n = 1` source naming, unfiltered single rare
SNPs (`AllRare`) plus common transversions (`CommonTV`) beat sparse mini-Ys,
while mini-Ys outperform single rare SNPs on `< 1 cM` foreign-tract precision
under `>= 0.5%` per-site error.

Neither Study 73, Study 74, nor Study 85 tested the core operational lineage
promise of autosomal mini-Ys directly against fair regional single-SNP,
standard `>= 12 cM` IBD, and `PC1..PC10` competitors:

- **Track 1 (Pedigree Lineage Tracking, Parent-of-Origin & Out-Marriage Sorting):**
  Inside `621` real held-out parent–child pairs, `140` sex-resolved nuclear
  trios (`86` couples), `445` full siblings, `153` three-generation chains, and
  `38` four-generation chains (`0` discovery leakage), do mini-Ys beat
  `catalog`-matched regional single rare SNPs, `>= 12 cM` IBD, and `PC1..PC10`
  on Mendelian signal-to-noise (`T_1 / T_0`), carrier-parent dropout,
  multi-generation continuity, discordant-parent parent-of-origin precision,
  and out-marriage sorting under real ancient calls and realistic noise?
- **Track 2 (Deep Cross-Site Lineage Tracing Past the `>= 12 cM` IBD Horizon):**
  Across `1,853` strictly held-out deduplicated `fit_only` nuclear-family
  representatives (`~1.72M` pairs; cross-site pairs stratified by `Δt`:
  `0–500`, `500–2,000`, `2,000–5,000`, and `>= 5,000` years), do shared mini-Ys
  link genuine ancient regional lineages past the `>= 12 cM` IBD horizon with
  higher regional purity and stronger **independent local (`0.05–1.5 cM`)
  flanking haplotype-sharing excess** (above `PC1..PC10`-matched regional peers
  and distant-chromosome controls) than fair `catalog`-matched regional single
  rare SNPs—including in the quadrant where **both `>= 12 cM` IBD and global
  PCA fail** (admixed descendants linked to distant ancestral source carriers)?

## Pinned public inputs and zero-leakage split isolation

All computations run read-only on the frozen 45-panel archive verified by
`pattern_atlas.research.inputs.load_catalog`:

- **Catalog store (`atlas-catalog`):** manifest SHA-256
  `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41` (`3,131`
  connected `rare_pair` clusters across `8,425` transversions).
- **Genetic Networks collection:** `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b`
  (`merged.jsonl` verified `>= 12 cM` IBD graph and `kind == "arm"` directed
  pedigree records).
- **Genotype bundle:** `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33`
  (`13,152` dated biological individuals: `2,069` `reference`, `8,273`
  `catalog`, `1,853` deduplicated `fit_only` family representatives).
- **Discovery toolkit:** `adaptive_kinship 0.5.0`, `genetic_kinship 0.2.6`,
  `genetic_network 0.9.0`, `pattern_atlas 0.1.0`.

**Zero-leakage rules:**

1. `reference` (`2,069` people) determines `< 3%` MAF transversion eligibility
   (`65,451` sites) and fits the independent `10`-PC ridge PCA basis
   (`fit_loco_pca`).
2. `catalog` (`8,273` people) fits **every** haplotype model (`fit_rare_cluster`),
   regional frequency (`fit_two_copy_em`), OOA/pre-LGM exclusion, and regional
   nomination threshold (`>= 5×` enrichment over rest-of-catalog, `>= 4.0`
   expected copies in peak region among all `12` `REGIONS_12`). Study 73's
   held-out-replicated list is never used for marker selection (overlap is
   logged descriptively only).
3. Track 1 evaluates strictly on the `621` directed parent–child pairs (`619`
   `fit`, `2` `reference`, `0` `catalog`), `140` M+F nuclear trios (`86`
   independent couples), `445` full siblings, `153` 3-generation chains, `38`
   4-generation chains, and `18,503` unrelated same-site controls.
4. Track 2 evaluates strictly on the `1,853` deduplicated `fit_only` nuclear
   family representatives (`0` `catalog`, `0` `reference`, `1` person per
   nuclear family).

## Competing marker systems (fairly matched on `catalog`)

Every lineage-marker family is selected by identical GRCh37 structural masks
(excluding pericentromeric windows, `< 0.20 cM/Mb` recombination deserts, and
`chr17q21.31` inversion) and identical `catalog`-only regional nomination rules
across all `12` global regions (`REGIONS_12`):

1. **`MiniY_All` (`catalog`-only regional rare clusters):** Connected
   `rare_pair` haplotypes (`m >= 2`) passing structural, non-OOA (`pi_ssa >= 0.02`
   and `pi_nonssa >= 0.01`), non-pre-LGM (`exp_prelgm >= 1.0` and `pi_prelgm >= 0.02`),
   and `>= 5×` peak-region enrichment (`>= 4.0` expected `catalog` copies).
   Called in held-out individuals under both **strict multi-allele coherence**
   (`P_carrier >= 0.80` and `>= 2` observed minor alleles — exact Study 74 rule)
   and **probabilistic posterior** (`P_carrier >= 0.80`, allowing `1`-minor
   partial evidence where cluster background is near zero).
2. **`MiniY_Tier1` (`m >= 3` multi-marker subset of `MiniY_All`):** Strict
   `>= 3`-marker regional clusters (called with `P >= 0.80` and `>= 2` minor
   alleles).
3. **`RegRareSNP_All` and `RegRareSNP_Matched` (fair regional single-SNP
   competitors):** From all `65,451` `< 3%` reference transversions, apply the
   exact same coordinate structural mask, `catalog`-only OOA/pre-LGM exclusion,
   and `>= 5×` peak-region enrichment (`>= 4.0` observed minor calls in peak
   region on `catalog`). `RegRareSNP_Matched` selects 1-to-1 within
   `(chromosome, peak_region)` the closest single rare SNP by `catalog`
   global minor-allele frequency to each `MiniY_All` haplotype (giving exact
   count, region, chromosome, and frequency parity!).
4. **`MatchedRareSNP`:** Unfiltered non-atlas `< 3%` transversions matched
   1-to-1 within chromosome on reference MAF and call rate to `MiniY_All`
   (control for rarity without regional selection).
5. **`Standard IBD (>= 12 cM)`:** Exact verified links in `merged.jsonl`
   (recording pair presence, `max_cm`, `sum_cm`, and external cross-site
   regional links).
6. **`Standard PCA (PC1..PC10)`:** Ridge-projected `10`-PC coordinates (global
   Euclidean distance, East-Eurasian projection axis, and couple ancestry
   difference `||PC_F - PC_M||`).

## Perturbation stress ladder (Tracks 1 and 2)

Both tracks are evaluated on **untouched real ancient genotypes (`clean`)** and
under three realistic perturbations applied identically to all genotype arrays
before calling:

1. `clean`: untouched ancient pseudohaploid calls.
2. `err_0.5%`: independent symmetric allele flip at `0.5%` of called sites.
3. `err_1.0%`: independent symmetric allele flip at `1.0%` of called sites.
4. `batch_0.5%`: fixed random `0.5%` of sites genome-wide receive a `25%`
   minor-allele error bias (modeling isolated capture/reference mismapping).

## Track 1: Pedigree lineage tracking, parent-of-origin, and out-marriage sorting

- **Module 1A (Mendelian fidelity & multi-generation continuity):**
  Across the `146` trios (`140` M+F), `621` directed parent–child pairs, `445`
  full siblings, `153` 3-generation chains, `38` 4-generation chains, and
  `18,503` unrelated same-site pairs (`cf >= 0.50` observable), compute:
  - `T_0` (both parents called non-carrier, child called carrier), `T_1` (1
    carrier parent), `T_2` (2 carrier parents), **`T_1 / T_0` Mendelian
    signal-to-noise ratio**, **`T_1 / UNREL_cond`** kinship lift, and
    **apparent carrier-parent dropout** (`both parents NC | child carrier`).
  - Empirical `UDG = minus` vs. `UDG = treated` `T_0` comparison on real trios.
  - **3-generation continuity (`153` chains):** Given `G0` (grandparent) and
    `G2` (grandchild) both called carriers, fraction where connecting parent
    `G1` is also observed carrying (`G1_carrier | G0 & G2`), contrasted with
    `G2` carrier rate when `G0 = 0` and `G1 = 0`.
  - Family-clustered bootstrap (`1,000` resamples over connected pedigree
    components) for 95% confidence intervals.
- **Module 1B (Parent-of-origin precision & recall on discordant-ancestry trios):**
  In the `140` sex-resolved M+F trios (`86` couples), for every child-carried
  marker assign `paternal_only`, `maternal_only`, `both_parents`, `neither`, or
  `unassigned`. On discordant-ancestry couples (specifically couples where
  `|EA_proj(father) - EA_proj(mother)| >= 5.0` PC units, plus a broader
  `|PC_F - PC_M|` discordance stratum), validate non-European / East-Eurasian
  `paternal_only` vs. `maternal_only` calls directly against the independent
  `PC1..PC10` East-Eurasian parent ranking—reporting **precision** (fraction
  matching the higher-East-Eurasian parent), **children labeled** (recall),
  and **comparison to external `>= 12 cM` IBD parent-exclusive links** and
  **global parental PCA (`ΔPC`)**.
- **Module 1C (Out-marriage & cemetery boundary sorting):**
  Across the `86` independent couples and major cemeteries (`Rákóczifalva`,
  `Mödling`, `Leobersdorf`, `Kunszállás`, `Niederwünsch`, `Leubingen-1`),
  compare couple assortative-mating correlation `r(father, mother)`,
  high-discordance couple detection (`AUC` vs. top-quartile `||PC_F - PC_M||`),
  site-boundary separation (`Leobersdorf` vs. `Mödling`, 20 km apart), and
  paternal-vs.-maternal carrier asymmetry across `MiniY`, `RegRareSNP`, `IBD`,
  and `PCA`.

## Track 2: Deep cross-site lineage tracing past the `>= 12 cM` IBD horizon

Evaluated strictly on the `1,853` held-out `fit_only` deduplicated nuclear
family representatives (`1,715,878` pairs total; cross-site pairs only,
requiring distinct `site` strings):

- **Module 2A (Time-depth horizon & regional lineage purity):**
  Stratify cross-site pairs by calendar time gap `Δt ∈ {0–500, 500–2,000,
  2,000–5,000, >= 5,000}` years and by `IBD >= 12 cM` presence vs. absence.
  Compare `Standard IBD (>= 12 cM)`, `MiniY_All` (`>= 2` minor), `MiniY_Tier1`
  (`m >= 3`, `>= 2` minor), `MiniY_Post` (`P >= 0.80` any minor count),
  `RegRareSNP_Matched`, `RegRareSNP_All`, `MatchedRareSNP`, and `PCA`
  nearest-neighbor pairs (matched to the exact same pair budget as `MiniY_All`)
  on:
  1. Number of linked cross-site pairs beyond the `>= 12 cM` IBD horizon (`0`
     IBD edge in `merged.jsonl`).
  2. **Regional lineage purity (`PPV`):** fraction of marker-sharing pairs
     where both individuals belong to the marker's nominated `catalog` region
     (or same `REGIONS_12` / 4-way macro-region), evaluated under `clean`,
     `err_0.5%`, `err_1.0%`, `batch_0.5%`, and real `UDG = minus` pairs.
- **Module 2B (Independent physical validation via `0.05–4.0 cM` flanking
  haplotype sharing past the IBD horizon):**
  For cross-site `fit_only` pairs separated by `Δt >= 500 yr` with **zero
  `>= 12 cM` IBD** that share a `MiniY_All`, `MiniY_Tier1`, `RegRareSNP_Matched`,
  or `MatchedRareSNP` marker at position `x`:
  - Mask out the marker interval itself (`[start_cm - 0.05, end_cm + 0.05]`).
  - Measure independent **flanking common-TV IBS** AND **flanking rare-TV
    minor-allele co-sharing** in three distance rings:
    `near (0.05–0.5 cM)`, `mid (0.5–1.5 cM)`, and `far (1.5–4.0 cM)`.
  - Subtract the exact mean of **ancestry-matched (`PC1..PC10` nearest-neighbor)
    control pairs** drawn from the exact same `(region_1, region_2, Δt_bin)`
    stratum who do **not** share the marker at position `x`, AND verify against
    a **distant-chromosome null** (measuring the exact same sharing pairs at a
    random matched window on a different chromosome!).
  - Compute paired bootstrap `z`-scores and 95% CIs across markers/pairs under
    `clean`, `err_0.5%`, `err_1.0%`, and `batch_0.5%`.
- **Module 2C (The "Beyond BOTH IBD and Global PCA" admixed-descendant
  quadrant):**
  Restrict to cross-regional pairs with **zero `>= 12 cM` IBD**, `Δt >= 500 yr`,
  and **large global PC distance** (specifically linking `Europe_and_PonticSteppe`
  burials—such as Carpathian Avars, Steppe Bronze Age, or Migration-period
  Europeans—to non-European ancient carriers `500–6,000` years earlier). Test
  whether European carriers of a shared non-European `MiniY` vs.
  `RegRareSNP_Matched` exhibit higher independent `PC1..PC10` source-axis
  ancestry than same-site non-carriers, exhibit local `0.05–1.5 cM` flanking
  segment-sharing excess with the distant ancient carrier, and retain purity
  under `0.5%–1.0%` error and `batch_0.5%`. Log top concrete cross-millennial
  lineage dossiers in `outputs/track2_deep_lineage_dossiers.tsv`.

## Pre-registered controls, decision criteria, and reproducibility

- **Positive controls:**
  1. Track 1 (`clean`): `MiniY_All` and `RegRareSNP_Matched` both satisfy
     `T_0 < UNREL_cond < T_1 < T_2` on the `146` real trios.
  2. Track 2 (`clean`): `Standard IBD (>= 12 cM)` achieves `>= 90%` same-region
     purity at `Δt <= 500 yr` and drops by `>= 90%` in cross-site link density
     past `Δt >= 2,000 yr`.
- **Null controls:**
  1. Track 1 shuffled-parent null: permuting parents within site collapses
     `T_1 / T_0` toward `1.0` and discordant-PC parent-of-origin precision to
     `~50%`.
  2. Track 2 distant-chromosome flanking null: evaluating marker-sharing pairs
     on a mismatched chromosome yields `~0.0` excess over PC-matched peers.
- **Decision criteria:**
  - **Track 1 (`T1_pass`):** `MiniY` demonstrates an operational advantage over
    `RegRareSNP_Matched` if on `clean` OR realistic noise (`err_0.5%`,
    `err_1.0%`, `batch_0.5%`): (a) `MiniY_All` or `MiniY_Tier1` achieves
    `>= 2.0×` higher Mendelian `T_1 / T_0` AND `<= 0.5×` apparent carrier-parent
    dropout, OR (b) on discordant-ancestry real trios, `MiniY` beats
    `RegRareSNP_Matched` by `>= +10.0 pp` in parent-of-origin precision (paired
    95% lower bound `> 0`) while labeling `>= 20%` of discordant-parent
    children.
  - **Track 2 (`T2_pass`):** `MiniY` demonstrates an operational advantage past
    the `>= 12 cM` IBD horizon (`Δt >= 500 yr`, `0` IBD) if on `clean` OR
    realistic noise (`err_0.5%`, `err_1.0%`, `batch_0.5%`): (a) `MiniY_All` or
    `MiniY_Tier1` exceeds `RegRareSNP_Matched` by `>= +10.0 pp` in same-region
    or peak-region lineage purity (`PPV`), AND (b) `MiniY`-sharing pairs show
    significant local `0.05–1.5 cM` flanking haplotype-sharing excess over
    PC-matched peers (`z >= 3.0`, exceeding both the distant-chromosome null
    and `RegRareSNP_Matched`).
- **Determinism & verification:** Primary (`12` workers) and replay (`8`
  workers) runs on `geekom` must match byte-for-byte across every output TSV
  (`cmp` exit `0`), accompanied by synthetic unit tests (`test_mini_y.py`) and
  standalone stdlib `verify.py`.
